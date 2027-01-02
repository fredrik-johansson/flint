/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "fmpz.h"
#include "fmpq.h"
#include "mpoly.h"
#include "n_poly.h"
#include "nmod_mpoly.h"
#include "fmpz_mpoly.h"
#include "fmpz_mpoly_factor.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mpoly.h"

#define FCTX(ctx) ((const fmpz_mpoly_ctx_struct *) GR_MPOLY_MCTX(ctx))

/* Z = A times the lcm L of its denominators */
static void
_fmpz_mpoly_set_gr_fmpq_den(fmpz_mpoly_t Z, fmpz_t L, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    const fmpq * Ac = A->coeffs;
    slong i, N = mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(ctx));
    fmpz_t t;

    fmpz_one(L);
    fmpz_init(t);

    for (i = 0; i < A->length; i++)
        fmpz_lcm(L, L, fmpq_denref(Ac + i));

    fmpz_mpoly_fit_length_reset_bits(Z, A->length, A->bits, FCTX(ctx));
    for (i = 0; i < A->length; i++)
    {
        fmpz_divexact(t, L, fmpq_denref(Ac + i));
        fmpz_mul(Z->coeffs + i, fmpq_numref(Ac + i), t);
    }
    mpoly_copy_monomials(Z->exps, A->exps, A->length, N);
    _fmpz_mpoly_set_length(Z, A->length, FCTX(ctx));

    fmpz_clear(t);
}

/* The variables other than the one eliminated are packed into one variable t
   by Kronecker substitution (mpoly/resultant_kronecker.c), and the resultant
   is taken over (t, y) by a dense bivariate algorithm. The dense form holds
   lenA times tlenA entries for A, and the resultant needs npoints evaluation
   points, one per coefficient of its dense box; these bound what the
   conversion can cost. They are also what keeps the size arithmetic from
   overflowing, which is why the comparisons are made in double. They are
   lower over Z: the multimodular algorithm holds the residues of every prime
   at once, so its working space is a multiple of the number of points rather
   than of the input alone. */
#define BIVARIATE_MAX_AREA 4294967296.0     /* 2^32 */
#define BIVARIATE_MAX_POINTS 4294967296.0
#define BIVARIATE_MAX_AREA_FMPZ 1073741824.0     /* 2^30 */
#define BIVARIATE_MAX_POINTS_FMPZ 268435456.0    /* 2^28 */

/* Below this many points, evaluation and interpolation are done point by
   point rather than through a product tree. */
#define TREE_CUTOFF 24

/* The distinct points of a finite field F, or of a field of characteristic
   zero: the integers 0, 1, 2, ... below the characteristic p, and beyond p,
   in a field of degree d > 1 over its prime field, the sums of
   digit_j gen^j over the base p digits of the index. */
typedef struct
{
    ulong p;            /* 0 where the integers are all distinct */
    slong d;
    ulong card;         /* the number of points, UWORD_MAX if more */
    gr_ptr gpow;        /* gen^j, j < d, when d > 1 */
}
_points_struct;

static int
_points_init(_points_struct * P, gr_ctx_t F)
{
    fmpz_t q;
    slong d;
    int status = GR_SUCCESS;

    P->p = 0;
    P->d = 1;
    P->card = UWORD_MAX;
    P->gpow = NULL;

    if (gr_ctx_is_finite(F) != T_TRUE)
        return (gr_ctx_is_finite_characteristic(F) == T_FALSE) ? GR_SUCCESS : GR_UNABLE;

    fmpz_init(q);
    if (gr_ctx_cardinality_fmpz(q, F) != GR_SUCCESS)
    {
        fmpz_clear(q);
        return GR_UNABLE;
    }
    if (fmpz_abs_fits_ui(q))
        P->card = fmpz_get_ui(q);

    if (gr_ctx_fq_degree(&d, F) == GR_SUCCESS && d > 1)
    {
        if (gr_ctx_fq_prime(q, F) != GR_SUCCESS)
        {
            fmpz_clear(q);
            return GR_UNABLE;
        }
        P->p = fmpz_abs_fits_ui(q) ? fmpz_get_ui(q) : 0;
        if (P->p != 0)
        {
            slong j, sz = F->sizeof_elem;
            P->d = d;
            P->gpow = gr_heap_init_vec(d, F);
            status |= gr_one(P->gpow, F);
            if (d > 1)
                status |= gr_gen(GR_ENTRY(P->gpow, 1, sz), F);
            for (j = 2; j < d; j++)
                status |= gr_mul(GR_ENTRY(P->gpow, j, sz), GR_ENTRY(P->gpow, j - 1, sz), GR_ENTRY(P->gpow, 1, sz), F);
        }
    }
    else
    {
        /* a prime field */
        P->p = P->card;
        if (P->p == UWORD_MAX)
            P->p = 0;
    }

    fmpz_clear(q);
    return status;
}

static void
_points_clear(_points_struct * P, gr_ctx_t F)
{
    if (P->gpow != NULL)
        gr_heap_clear_vec(P->gpow, P->d, F);
}

/* x = the point of index i < P->card */
static int
_points_get(gr_ptr x, ulong i, const _points_struct * P, gr_ctx_t F)
{
    int status = GR_SUCCESS;

    if (P->d == 1 || i < P->p)
    {
        status |= gr_set_ui(x, i, F);
    }
    else
    {
        gr_ptr t;
        slong j, sz = F->sizeof_elem;

        GR_TMP_INIT(t, F);
        status |= gr_zero(x, F);
        for (j = 0; j < P->d && i != 0; j++)
        {
            ulong r = i % P->p;
            i = i / P->p;
            if (r != 0)
            {
                status |= gr_mul_ui(t, GR_ENTRY(P->gpow, j, sz), r, F);
                status |= gr_add(x, x, t, F);
            }
        }
        GR_TMP_CLEAR(t, F);
    }

    return status;
}

/* ys[i] = poly(xs[i]) for i < n, with the product tree of the xs when n is
   large enough */
static int
_eval_vec(gr_ptr ys, gr_srcptr poly, slong plen, gr_srcptr xs,
                    const gr_ptr * tree, slong n, gr_ctx_t F)
{
    if (tree != NULL)
        return _gr_poly_evaluate_vec_fast_precomp(ys, poly, plen, tree, n, F);
    else
        return _gr_poly_evaluate_vec_iter(ys, poly, plen, xs, n, F);
}

/* res_y(A, B) for dense bivariate A, B over the field F, as arrays of
   lengths lenA >= lenB >= 1 of polynomials in x with nonzero leading
   entries, the resultant being known to have length at most rlen in x: by
   evaluation at rlen points where neither leading coefficient vanishes, the
   univariate resultants there, and interpolation. Returns GR_UNABLE when F
   is too small to provide the points. */
static int
_gr_poly_bivar_resultant_eval(gr_poly_t res, const gr_poly_struct * A,
                        slong lenA, const gr_poly_struct * B, slong lenB,
                        slong rlen, gr_ctx_t F)
{
    _points_struct P;
    const gr_poly_struct * lcA = A + lenA - 1;
    const gr_poly_struct * lcB = B + lenB - 1;
    slong i, j, k, n, ncand, nbad, blenA, blenB, sz = F->sizeof_elem;
    gr_ptr xs, cand, va, vb, ya, yb, vr, w;
    gr_ptr * tree = NULL;
    int status = GR_SUCCESS;

    FLINT_ASSERT(lenA >= lenB && lenB >= 1);

    if (lenB == 1)
    {
        gr_poly_t b;
        /* a shallow copy of B[0] */
        *b = *B;
        return gr_poly_pow_ui(res, b, lenA - 1, F);
    }

    blenA = blenB = 0;
    for (i = 0; i < lenA; i++)
        blenA = FLINT_MAX(blenA, A[i].length);
    for (i = 0; i < lenB; i++)
        blenB = FLINT_MAX(blenB, B[i].length);

    n = (lenB - 1) * (blenA - 1) + (lenA - 1) * (blenB - 1) + 1;
    n = FLINT_MIN(n, rlen);
    n = FLINT_MAX(n, 1);

    status = _points_init(&P, F);
    if (status != GR_SUCCESS)
    {
        _points_clear(&P, F);
        return GR_UNABLE;
    }

    nbad = (lcA->length - 1) + (lcB->length - 1);
    if ((ulong) n > P.card)
    {
        _points_clear(&P, F);
        return GR_UNABLE;
    }
    ncand = FLINT_MIN((ulong) (n + nbad), P.card);

    xs = gr_heap_init_vec(n, F);

    /* the first n candidates where both leading coefficients are nonzero */
    if (nbad == 0)
    {
        for (i = 0; i < n; i++)
            status |= _points_get(GR_ENTRY(xs, i, sz), i, &P, F);
    }
    else
    {
        gr_ptr la, lb;
        gr_ptr * ctree = NULL;

        cand = gr_heap_init_vec(ncand, F);
        la = gr_heap_init_vec(2 * ncand, F);
        lb = GR_ENTRY(la, ncand, sz);

        for (i = 0; i < ncand; i++)
            status |= _points_get(GR_ENTRY(cand, i, sz), i, &P, F);

        if (ncand >= TREE_CUTOFF)
        {
            ctree = _gr_poly_tree_alloc(ncand, F);
            status |= _gr_poly_tree_build(ctree, cand, ncand, F);
        }
        status |= _eval_vec(la, lcA->coeffs, lcA->length, cand, ctree, ncand, F);
        status |= _eval_vec(lb, lcB->coeffs, lcB->length, cand, ctree, ncand, F);
        if (ctree != NULL)
            _gr_poly_tree_free(ctree, ncand, F);

        for (i = k = 0; i < ncand && k < n && status == GR_SUCCESS; i++)
        {
            if (gr_is_zero(GR_ENTRY(la, i, sz), F) == T_FALSE &&
                gr_is_zero(GR_ENTRY(lb, i, sz), F) == T_FALSE)
            {
                gr_swap(GR_ENTRY(xs, k, sz), GR_ENTRY(cand, i, sz), F);
                k++;
            }
        }

        gr_heap_clear_vec(cand, ncand, F);
        gr_heap_clear_vec(la, 2 * ncand, F);

        if (k < n)
            status |= GR_UNABLE;
    }

    _points_clear(&P, F);

    if (status != GR_SUCCESS)
    {
        gr_heap_clear_vec(xs, n, F);
        return GR_UNABLE;
    }

    if (n >= TREE_CUTOFF)
    {
        tree = _gr_poly_tree_alloc(n, F);
        status |= _gr_poly_tree_build(tree, xs, n, F);
    }

    /* the values of the coefficients, va[j*n + i] = A[j](xs[i]) */
    va = gr_heap_init_vec((lenA + lenB) * n, F);
    vb = GR_ENTRY(va, lenA * n, sz);
    for (j = 0; j < lenA; j++)
        status |= _eval_vec(GR_ENTRY(va, j * n, sz), A[j].coeffs, A[j].length, xs, tree, n, F);
    for (j = 0; j < lenB; j++)
        status |= _eval_vec(GR_ENTRY(vb, j * n, sz), B[j].coeffs, B[j].length, xs, tree, n, F);

    /* the resultants at the points */
    ya = gr_heap_init_vec(lenA + lenB, F);
    yb = GR_ENTRY(ya, lenA, sz);
    vr = gr_heap_init_vec(2 * n, F);
    w = GR_ENTRY(vr, n, sz);

    for (i = 0; i < n && status == GR_SUCCESS; i++)
    {
        for (j = 0; j < lenA; j++)
            gr_swap(GR_ENTRY(ya, j, sz), GR_ENTRY(va, j * n + i, sz), F);
        for (j = 0; j < lenB; j++)
            gr_swap(GR_ENTRY(yb, j, sz), GR_ENTRY(vb, j * n + i, sz), F);
        status |= _gr_poly_resultant(GR_ENTRY(vr, i, sz), ya, lenA, yb, lenB, F);
    }

    gr_heap_clear_vec(ya, lenA + lenB, F);
    gr_heap_clear_vec(va, (lenA + lenB) * n, F);

    /* interpolation */
    gr_poly_fit_length(res, n, F);
    if (status == GR_SUCCESS)
    {
        if (tree != NULL)
        {
            status |= _gr_poly_interpolation_weights(w, tree, n, F);
            status |= _gr_poly_interpolate_fast_precomp(res->coeffs, vr, tree, w, n, F);
        }
        else
        {
            status |= _gr_poly_interpolate_newton(res->coeffs, xs, vr, n, F);
        }
    }
    _gr_poly_set_length(res, n, F);
    _gr_poly_normalise(res, F);

    if (tree != NULL)
        _gr_poly_tree_free(tree, n, F);
    gr_heap_clear_vec(vr, 2 * n, F);
    gr_heap_clear_vec(xs, n, F);

    return status;
}

/* The dense bivariate kernels. */
enum
{
    KERNEL_NONE,
    KERNEL_NMOD,        /* _n_bpoly_mod_resultant_len */
    KERNEL_FMPZ,        /* _fmpz_bpoly_resultant_len */
    KERNEL_FIELD        /* _gr_poly_bivar_resultant_eval */
};

static int
_kernel(gr_ctx_t F)
{
    if (F->which_ring == GR_CTX_FMPZ)
        return KERNEL_FMPZ;

    if (gr_ctx_is_field(F) != T_TRUE)
        return KERNEL_NONE;

    if (F->which_ring == GR_CTX_NMOD)
        return KERNEL_NMOD;

    /* the characteristic zero fields other than Q are left to the PRS for
       now: without a modular algorithm, interpolation over them suffers the
       growth of the coefficients */
    if (gr_ctx_is_finite(F) == T_TRUE)
        return KERNEL_FIELD;

    return KERNEL_NONE;
}

/* Whether the dense algorithm over a field other than nmod is expected to
   be faster than the subresultant PRS. Its evaluation and interpolation go
   through product trees, at several times the cost per point of the
   geometric progressions of the nmod algorithm, so it needs larger inputs.
   Measured over a 100-bit prime field, GF(1009^3), GF(3^9) in the Zech
   representation and GF(p^2) for a 100-bit p, on random inputs in boxes of
   degree 4 to 20 with 4 to 80 terms: with two variables it is ahead, by up
   to a factor 100 on the larger inputs, once both inputs have at least
   FIELD_MIN_TERMS terms, the resultant at least FIELD_MIN_POINTS points and
   their product reaches FIELD_MIN_WORK, the misses costing up to a factor 3
   over the small fields where the PRS is slower. With more variables packed
   into t it loses to the sparse PRS over the fields of multiprecision
   elements in every case measured (by 2.6 to 100 times), and over the fields
   of single-word elements it wins only on inputs dense in their boxes, which
   the rule of nmod_mpoly/resultant.c picks out with a base raised by
   FIELD_LOG_MARGIN. As in that rule, a sparse input is not expanded into a
   box far larger than itself. */
#define FIELD_MIN_TERMS 5
#define FIELD_MIN_POINTS 60
#define FIELD_MIN_WORK 1200
#define FIELD_LOG_MARGIN 6.0
#define FIELD_FREE_AREA 67108864.0      /* 2^26 */
#define FIELD_MAX_EXPANSION 64.0
#define KRONECKER_TERMS_SCALE 6.0
#define KRONECKER_LOG_BASE 5.5
#define KRONECKER_POINTS_POWER 0.5
#define KRONECKER_FILL_POWER 16.0

static int
_field_kronecker_cutoff(const mpoly_resultant_kronecker_t K, slong Alen,
                                        slong Blen, gr_ctx_t F)
{
    double areaA = (double) K->lenA * K->tlenA;
    double areaB = (double) K->lenB * K->tlenB;
    double T = FLINT_MIN(Alen, Blen);

    if (areaA > FIELD_FREE_AREA && areaA > FIELD_MAX_EXPANSION * Alen)
        return 0;

    if (areaB > FIELD_FREE_AREA && areaB > FIELD_MAX_EXPANSION * Blen)
        return 0;

    if (T < FIELD_MIN_TERMS)
        return 0;

    if (K->nused >= 2)
    {
        slong L = FLINT_MIN(K->lenA, K->lenB);

        if (F->which_ring == GR_CTX_FMPZ_MOD || F->which_ring == GR_CTX_FQ)
            return 0;

        return (L - 2)*log(T*T/KRONECKER_TERMS_SCALE)
                + KRONECKER_FILL_POWER*log(K->nterms/K->npoints) >=
                 KRONECKER_LOG_BASE + FIELD_LOG_MARGIN
                    + KRONECKER_POINTS_POWER*log(K->npoints);
    }

    return K->npoints >= FIELD_MIN_POINTS && T * K->npoints >= FIELD_MIN_WORK;
}

/* the packed form of A: an array of len polynomials in t indexed by the
   degree in y */
static int
_kronecker_pack(gr_poly_struct * Ab, const gr_mpoly_t A, slong len,
          int isB, const mpoly_resultant_kronecker_t K, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * F = GR_MPOLY_CCTX(ctx);
    slong i, * ey, * et, * tlen, sz = F->sizeof_elem;
    int status = GR_SUCCESS;

    ey = (slong *) flint_malloc((2*A->length + len)*sizeof(slong));
    et = ey + A->length;
    tlen = et + A->length;

    mpoly_resultant_kronecker_pack(ey, et, A->exps, A->length, A->bits, isB,
                                                  K, GR_MPOLY_MCTX(ctx));
    for (i = 0; i < len; i++)
        tlen[i] = 0;
    for (i = 0; i < A->length; i++)
        tlen[ey[i]] = FLINT_MAX(tlen[ey[i]], et[i] + 1);

    for (i = 0; i < len; i++)
    {
        gr_poly_init2(Ab + i, tlen[i], F);
        status |= _gr_vec_zero(Ab[i].coeffs, tlen[i], F);
        Ab[i].length = tlen[i];
    }

    for (i = 0; i < A->length; i++)
        status |= gr_set(GR_ENTRY(Ab[ey[i]].coeffs, et[i], sz),
                                    GR_ENTRY(A->coeffs, i, sz), F);

    flint_free(ey);
    return status;
}

/* moves the coefficients of r into R */
static void
_kronecker_unpack(gr_mpoly_t R, gr_poly_t r,
          const mpoly_resultant_kronecker_t K, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * F = GR_MPOLY_CCTX(ctx);
    slong i, k, N, len, sz = F->sizeof_elem;

    len = 0;
    for (i = 0; i < r->length; i++)
        len += (gr_is_zero(GR_ENTRY(r->coeffs, i, sz), F) != T_TRUE);

    gr_mpoly_fit_length_reset_bits(R, len, K->Rbits, ctx);
    N = mpoly_words_per_exp(K->Rbits, GR_MPOLY_MCTX(ctx));

    k = 0;
    for (i = 0; i < r->length; i++)
    {
        if (gr_is_zero(GR_ENTRY(r->coeffs, i, sz), F) == T_TRUE)
            continue;

        gr_swap(GR_ENTRY(R->coeffs, k, sz), GR_ENTRY(r->coeffs, i, sz), F);
        mpoly_resultant_kronecker_unpack(R->exps + N*k, i, K, GR_MPOLY_MCTX(ctx));
        k++;
    }

    _gr_mpoly_set_length(R, len, ctx);
    gr_mpoly_sort_terms(R, ctx);
}

/* res_var(A, B) through Kronecker substitution and a dense bivariate
   algorithm. Returns GR_UNABLE, leaving R untouched, when the substitution
   does not apply, when the sizes are beyond the limits above, when there is
   no dense algorithm over the ring, or when check_cutoff is set and the
   dense algorithm is not expected to be faster than the subresultants. */
int
_gr_mpoly_resultant_kronecker(gr_mpoly_t R, const gr_mpoly_t A,
           const gr_mpoly_t B, slong var, int check_cutoff,
           gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * F = GR_MPOLY_CCTX(ctx);
    mpoly_resultant_kronecker_t K;
    gr_poly_struct * Ab, * Bb;
    gr_poly_t res;
    slong i;
    double max_area, max_points;
    int kernel, swapped, success = 0, status = GR_SUCCESS;

    if (A->length == 0 || B->length == 0)
        return GR_UNABLE;

    kernel = _kernel(F);
    if (kernel == KERNEL_NONE)
        return GR_UNABLE;

    mpoly_resultant_kronecker_init(K, GR_MPOLY_NVARS(ctx));

    max_area = (kernel == KERNEL_FMPZ) ? BIVARIATE_MAX_AREA_FMPZ : BIVARIATE_MAX_AREA;
    max_points = (kernel == KERNEL_FMPZ) ? BIVARIATE_MAX_POINTS_FMPZ : BIVARIATE_MAX_POINTS;

    if (!mpoly_resultant_kronecker_set(K, A->exps, A->length, A->bits,
                       B->exps, B->length, B->bits, var,
                       max_points, GR_MPOLY_MCTX(ctx)))
        goto cleanup_K;

    if ((double) K->lenA * K->tlenA > max_area ||
        (double) K->lenB * K->tlenB > max_area)
        goto cleanup_K;

    if (check_cutoff &&
        !((kernel == KERNEL_FMPZ) ?
            _fmpz_mpoly_resultant_kronecker_cutoff(K, A->length, B->length) :
          (kernel == KERNEL_NMOD) ?
            _nmod_mpoly_resultant_kronecker_cutoff(K, A->length, B->length) :
            _field_kronecker_cutoff(K, A->length, B->length, F)))
        goto cleanup_K;

    Ab = flint_malloc((K->lenA + K->lenB) * sizeof(gr_poly_struct));
    Bb = Ab + K->lenA;
    gr_poly_init(res, F);

    status |= _kronecker_pack(Ab, A, K->lenA, 0, K, ctx);
    status |= _kronecker_pack(Bb, B, K->lenB, 1, K, ctx);

    swapped = (K->lenA < K->lenB);
    if (swapped)
        FLINT_SWAP(gr_poly_struct *, Ab, Bb);

    /* the packed forms are working copies, which the algorithms may modify;
       the box of the resultant is smaller than the bound the algorithms
       read off the degrees in t when the bounds of K are of weight above 0 */
    if (status == GR_SUCCESS)
    {
        slong lenA = swapped ? K->lenB : K->lenA;
        slong lenB = swapped ? K->lenA : K->lenB;

        if (kernel == KERNEL_NMOD)
        {
            FLINT_ASSERT(sizeof(gr_poly_struct) == sizeof(n_poly_struct));
            success = _n_bpoly_mod_resultant_len((n_poly_struct *) res,
                    (const n_poly_struct *) Ab, lenA,
                    (const n_poly_struct *) Bb, lenB,
                    (slong) K->npoints, NMOD_CTX(F));
        }
        else if (kernel == KERNEL_FMPZ)
        {
            FLINT_ASSERT(sizeof(gr_poly_struct) == sizeof(fmpz_poly_struct));
            success = _fmpz_bpoly_resultant_len((fmpz_poly_struct *) res,
                    (fmpz_poly_struct *) Ab, lenA,
                    (fmpz_poly_struct *) Bb, lenB, (slong) K->npoints, 1);
        }
        else
        {
            success = (_gr_poly_bivar_resultant_eval(res, Ab, lenA, Bb, lenB,
                                    (slong) K->npoints, F) == GR_SUCCESS);
        }

        /* res(A, B) = (-1)^(deg A deg B) res(B, A) */
        if (success && swapped && ((K->lenA | K->lenB) & 1) == 0)
            success = (gr_poly_neg(res, res, F) == GR_SUCCESS);
    }

    if (swapped)
        FLINT_SWAP(gr_poly_struct *, Ab, Bb);

    if (success)
        _kronecker_unpack(R, res, K, ctx);

    /* the algorithms leave their working copies, and the unpacking the
       result, in no normalised state */
    res->length = 0;
    gr_poly_clear(res, F);
    for (i = 0; i < K->lenA + K->lenB; i++)
    {
        Ab[i].length = 0;
        gr_poly_clear(Ab + i, F);
    }
    flint_free(Ab);

cleanup_K:

    mpoly_resultant_kronecker_clear(K);

    return success ? GR_SUCCESS : GR_UNABLE;
}

int
gr_mpoly_resultant_kronecker(gr_mpoly_t R, const gr_mpoly_t A,
           const gr_mpoly_t B, slong var, gr_mpoly_ctx_t ctx)
{
    if (var < 0 || var >= GR_MPOLY_NVARS(ctx))
        return GR_DOMAIN;

    return _gr_mpoly_resultant_kronecker(R, A, B, var, 0, ctx);
}

/* the subresultant PRS on the univariate forms */
static int
_gr_mpoly_resultant_prs(gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B,
                                        slong var, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_univar_t Ax, Bx;
    gr_mpoly_t T;
    int status = GR_SUCCESS;

    gr_mpoly_univar_init(Ax, ctx);
    gr_mpoly_univar_init(Bx, ctx);
    gr_mpoly_init(T, ctx);

    status |= gr_mpoly_to_univar(Ax, A, var, ctx);
    status |= gr_mpoly_to_univar(Bx, B, var, ctx);
    if (status == GR_SUCCESS)
        status = gr_mpoly_univar_resultant(T, Ax, Bx, ctx);
    if (status == GR_SUCCESS)
        gr_mpoly_swap(R, T, ctx);

    gr_mpoly_univar_clear(Ax, ctx);
    gr_mpoly_univar_clear(Bx, ctx);
    gr_mpoly_clear(T, ctx);

    return status;
}

/* the degree of A in x_var if it fits a slong (with exponents of any size;
   mpoly_degree_si requires all the degrees to fit) */
static int
_degree_si_checked(slong * d, const mpoly_ctx_t mctx, const ulong * exps,
                        slong len, flint_bitcnt_t bits, slong var)
{
    if (bits <= FLINT_BITS)
    {
        *d = mpoly_degree_si(exps, len, bits, var, mctx);
        return 1;
    }
    else
    {
        fmpz_t e;
        int fits;
        fmpz_init(e);
        mpoly_degree_fmpz(e, exps, len, bits, var, mctx);
        fits = fmpz_fits_si(e);
        *d = fits ? fmpz_get_si(e) : 0;
        fmpz_clear(e);
        return fits;
    }
}

/* over K = Frac(D) (gr_ctx_fraction_domain): res(A, B) =
   res(dA A, dB B) / (dA^deg B dB^deg A) with dA A and dB B over D */
static int
_mpoly_clear_den(gr_mpoly_t a, gr_ptr d, const gr_mpoly_t A, gr_mpoly_ctx_t dctx, gr_mpoly_ctx_t ctx)
{
    slong N = mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(ctx));
    int status;

    gr_mpoly_fit_length_reset_bits(a, A->length, A->bits, dctx);
    status = _gr_vec_get_fraction_common(a->coeffs, d, A->coeffs, A->length, GR_MPOLY_CCTX(ctx));
    mpoly_copy_monomials(a->exps, A->exps, A->length, N);
    _gr_mpoly_set_length(a, A->length, dctx);
    return status;
}

int
_gr_mpoly_resultant_clear_den(gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B,
                                        slong var, int check_cutoff, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    gr_ctx_struct * D = gr_ctx_fraction_domain(K);
    gr_mpoly_ctx_t dctx;
    gr_mpoly_t a, b, r;
    gr_ptr dA, dB;
    slong degA, degB, i, N;
    int status;

    if (D == NULL)
        return GR_UNABLE;
    if (!_degree_si_checked(&degA, GR_MPOLY_MCTX(ctx), A->exps, A->length, A->bits, var) ||
        !_degree_si_checked(&degB, GR_MPOLY_MCTX(ctx), B->exps, B->length, B->bits, var))
        return GR_UNABLE;

    /* (measured over Q(t) and Frac(Z[x]) in two variables: from degree 2
       in var, total degree 4 some 8 times faster than the subresultants
       over the field; 40% slower in degree 1) */
    if (check_cutoff && FLINT_MIN(degA, degB) < 2)
        return GR_UNABLE;

    gr_mpoly_ctx_init(dctx, D, GR_MPOLY_NVARS(ctx), GR_MPOLY_MCTX(ctx)->ord);
    gr_mpoly_init(a, dctx);
    gr_mpoly_init(b, dctx);
    gr_mpoly_init(r, dctx);
    GR_TMP_INIT2(dA, dB, D);

    status = _mpoly_clear_den(a, dA, A, dctx, ctx);
    status |= _mpoly_clear_den(b, dB, B, dctx, ctx);
    if (status == GR_SUCCESS)
        status = gr_mpoly_resultant(r, a, b, var, dctx);
    if (status == GR_SUCCESS)
    {
        status |= gr_pow_ui(dA, dA, FLINT_MAX(degB, 0), D);
        status |= gr_pow_ui(dB, dB, FLINT_MAX(degA, 0), D);
        status |= gr_mul(dA, dA, dB, D);

        N = mpoly_words_per_exp(r->bits, GR_MPOLY_MCTX(ctx));
        gr_mpoly_fit_length_reset_bits(R, r->length, r->bits, ctx);
        for (i = 0; i < r->length && status == GR_SUCCESS; i++)
            status |= gr_set_fraction(GR_ENTRY(R->coeffs, i, K->sizeof_elem),
                            GR_ENTRY(r->coeffs, i, D->sizeof_elem), dA, K);
        mpoly_copy_monomials(R->exps, r->exps, r->length, N);
        _gr_mpoly_set_length(R, r->length, ctx);
    }

    GR_TMP_CLEAR2(dA, dB, D);
    gr_mpoly_clear(a, dctx);
    gr_mpoly_clear(b, dctx);
    gr_mpoly_clear(r, dctx);
    gr_mpoly_ctx_clear(dctx);
    return status;
}

int
gr_mpoly_resultant(gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B,
                                        slong var, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);

    if (var < 0 || var >= GR_MPOLY_NVARS(ctx))
        return GR_DOMAIN;

    if (cctx->which_ring == GR_CTX_FMPQ)
    {
        /* res(A, B) = res(LA A, LB B) / (LA^deg B LB^deg A) */
        fmpz_mpoly_t ZA, ZB, ZR;
        fmpz_t LA, LB, t;
        slong degA, degB;
        int ok;

        fmpz_mpoly_init(ZA, FCTX(ctx));
        fmpz_mpoly_init(ZB, FCTX(ctx));
        fmpz_mpoly_init(ZR, FCTX(ctx));
        fmpz_init(LA);
        fmpz_init(LB);
        fmpz_init(t);

        _fmpz_mpoly_set_gr_fmpq_den(ZA, LA, A, ctx);
        _fmpz_mpoly_set_gr_fmpq_den(ZB, LB, B, ctx);
        ok = _degree_si_checked(&degA, GR_MPOLY_MCTX(ctx), ZA->exps, ZA->length, ZA->bits, var) &&
             _degree_si_checked(&degB, GR_MPOLY_MCTX(ctx), ZB->exps, ZB->length, ZB->bits, var) &&
             fmpz_mpoly_resultant(ZR, ZA, ZB, var, FCTX(ctx));

        if (ok)
        {
            slong i, N = mpoly_words_per_exp(ZR->bits, GR_MPOLY_MCTX(ctx));
            fmpq * Rc;

            fmpz_pow_ui(LA, LA, FLINT_MAX(degB, 0));
            fmpz_pow_ui(LB, LB, FLINT_MAX(degA, 0));
            fmpz_mul(t, LA, LB);

            gr_mpoly_fit_length_reset_bits(R, ZR->length, ZR->bits, ctx);
            Rc = R->coeffs;
            for (i = 0; i < ZR->length; i++)
                fmpq_set_fmpz_frac(Rc + i, ZR->coeffs + i, t);
            mpoly_copy_monomials(R->exps, ZR->exps, ZR->length, N);
            _gr_mpoly_set_length(R, ZR->length, ctx);
        }

        fmpz_mpoly_clear(ZA, FCTX(ctx));
        fmpz_mpoly_clear(ZB, FCTX(ctx));
        fmpz_mpoly_clear(ZR, FCTX(ctx));
        fmpz_clear(LA);
        fmpz_clear(LB);
        fmpz_clear(t);

        return ok ? GR_SUCCESS : GR_UNABLE;
    }

    if (gr_ctx_fraction_domain(cctx) != NULL &&
        _gr_mpoly_resultant_clear_den(R, A, B, var, 1, ctx) == GR_SUCCESS)
        return GR_SUCCESS;

    if (_gr_mpoly_resultant_kronecker(R, A, B, var, 1, ctx) == GR_SUCCESS)
        return GR_SUCCESS;

    /* outside integral domains the subresultant algorithm is not valid:
       univariate inputs by gr_poly_resultant, others not */
    if (gr_ctx_is_integral_domain(cctx) != T_TRUE)
    {
        gr_poly_t a, b;
        gr_ptr r;
        int status;

        if (gr_mpoly_is_gr_poly(A, var, ctx) != T_TRUE ||
            gr_mpoly_is_gr_poly(B, var, ctx) != T_TRUE)
            return GR_UNABLE;

        gr_poly_init(a, cctx);
        gr_poly_init(b, cctx);
        GR_TMP_INIT(r, cctx);
        status = gr_mpoly_get_gr_poly(a, A, var, ctx);
        status |= gr_mpoly_get_gr_poly(b, B, var, ctx);
        if (status == GR_SUCCESS)
            status = gr_poly_resultant(r, a, b, cctx);
        if (status == GR_SUCCESS)
            status = gr_mpoly_set_scalar(R, r, ctx);
        GR_TMP_CLEAR(r, cctx);
        gr_poly_clear(a, cctx);
        gr_poly_clear(b, cctx);
        return status;
    }

    return _gr_mpoly_resultant_prs(R, A, B, var, ctx);
}

/*
    The discriminant with respect to x = x_var, with the conventions of
    mpoly_univar_discriminant: (-1)^(n(n-1)/2) lc(A)^(n-m-2) res(A, A'),
    n = deg A, m = deg A' (m = n - 1 unless the characteristic divides n),
    the power of lc(A) being an exact division when n - m - 2 < 0; 0 for
    A = 0 or A' = 0, 1/a^2 for a constant a, and 1 in degree 1. The
    resultant is that of gr_mpoly_resultant.
*/
int
gr_mpoly_discriminant(gr_mpoly_t D, const gr_mpoly_t A, slong var,
                                                gr_mpoly_ctx_t ctx)
{
    gr_mpoly_t Ad, lc, T;
    slong n, m, e;
    ulong un;
    int status = GR_SUCCESS;

    if (var < 0 || var >= GR_MPOLY_NVARS(ctx))
        return GR_DOMAIN;

    if (A->length == 0)
        return gr_mpoly_zero(D, ctx);

    if (!_degree_si_checked(&n, GR_MPOLY_MCTX(ctx), A->exps, A->length, A->bits, var))
        return GR_UNABLE;

    if (n == 0)
    {
        /* 1/a^2 */
        gr_mpoly_init(T, ctx);
        status |= gr_mpoly_one(T, ctx);
        status |= gr_mpoly_divides(T, T, A, ctx);
        if (status == GR_SUCCESS)
            status |= gr_mpoly_mul(D, T, T, ctx);
        gr_mpoly_clear(T, ctx);
        /* (GR_DOMAIN: 1/a^2 is not in the ring) */
        return status;
    }

    if (n == 1)
        return gr_mpoly_one(D, ctx);

    gr_mpoly_init(Ad, ctx);
    gr_mpoly_init(lc, ctx);
    gr_mpoly_init(T, ctx);

    status |= gr_mpoly_derivative(Ad, A, var, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;

    if (Ad->length == 0)
    {
        status |= gr_mpoly_zero(D, ctx);
        goto cleanup;
    }

    _degree_si_checked(&m, GR_MPOLY_MCTX(ctx), Ad->exps, Ad->length, Ad->bits, var);
    un = n;
    status |= gr_mpoly_get_coeff_vars_ui(lc, A, &var, &un, 1, ctx);
    status |= gr_mpoly_resultant(T, A, Ad, var, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;

    e = n - m - 2;
    if (e > 0)
    {
        status |= gr_mpoly_pow_ui(lc, lc, e, ctx);
        status |= gr_mpoly_mul(T, T, lc, ctx);
    }
    else if (e < 0)
    {
        if (e < -1)
            status |= gr_mpoly_pow_ui(lc, lc, -e, ctx);
        status |= gr_mpoly_divexact(T, T, lc, ctx);
        if (status == GR_DOMAIN)
            status = GR_UNABLE;
    }

    if (status == GR_SUCCESS && ((un * (un - 1) / 2) & 1))
        status |= gr_mpoly_neg(T, T, ctx);

    if (status == GR_SUCCESS)
        gr_mpoly_swap(D, T, ctx);

cleanup:
    gr_mpoly_clear(Ad, ctx);
    gr_mpoly_clear(lc, ctx);
    gr_mpoly_clear(T, ctx);
    return status;
}
