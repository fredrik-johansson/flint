/*
    Copyright (C) 2020, 2025 Fredrik Johansson
    Copyright (C) 2025 Andrii Yanovets
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpq.h"
#include "mpoly.h"
#include "gr_vec.h"
#include "gr_mpoly.h"

/*
    Groebner bases by Buchberger's algorithm, in two normalisations that
    share everything else:

    monic (over a field): the S-polynomials have the cofactors 1/lc, the
    reductions divide over the field, and the polynomials are kept monic;

    fraction-free (over an integral domain with gcd, the basis being one of
    the ideal over the fraction field): the S-polynomials have the
    cofactors lcm(lc f, lc g)/lc, the reductions are pseudo-divisions, and
    the polynomials are kept primitive with canonical leading coefficients.
*/

#define MONIC 0
#define PRIMITIVE 1

#define CCTX(ctx) GR_MPOLY_CCTX(ctx)
#define ENTRY(G, i) ((G)->entries + (i))

int
gr_mpoly_primitive_part(gr_mpoly_t res, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = CCTX(ctx);
    gr_ptr c, t, u;
    int status = GR_SUCCESS;

    if (A->length == 0)
        return gr_mpoly_zero(res, ctx);

    if (res != A)
        status |= gr_mpoly_set(res, A, ctx);

    GR_TMP_INIT3(c, t, u, cctx);

    /* res / c with c the content times the unit making the leading
       coefficient canonical, in one pass */
    status |= _gr_vec_content(c, res->coeffs, res->length, cctx);
    status |= gr_divexact(t, res->coeffs, c, cctx);
    status |= gr_canonical_associate(t, u, t, cctx);
    if (status == GR_SUCCESS && gr_is_one(u, cctx) != T_TRUE)
    {
        status |= gr_inv(u, u, cctx);
        status |= gr_mul(c, c, u, cctx);
    }

    if (status == GR_SUCCESS && gr_is_one(c, cctx) != T_TRUE)
        status |= _gr_vec_divexact_scalar(res->coeffs, res->coeffs, res->length, c, cctx);

    GR_TMP_CLEAR3(c, t, u, cctx);
    return status;
}

static int
_normalise(gr_mpoly_t res, const gr_mpoly_t A, int mode, gr_mpoly_ctx_t ctx)
{
    if (A->length == 0)
        return gr_mpoly_zero(res, ctx);

    if (mode == MONIC)
        return gr_mpoly_make_monic(res, A, ctx);
    else
        return gr_mpoly_primitive_part(res, A, ctx);
}

static int
_spoly(gr_mpoly_t res, const gr_mpoly_t f, const gr_mpoly_t g, int mode,
                                                        gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = CCTX(ctx);
    slong i, n = GR_MPOLY_NVARS(ctx);
    fmpz * ef, * eg;
    fmpz ** pf, ** pg;
    gr_ptr c, d, L;
    gr_mpoly_t T, U;
    int status = GR_SUCCESS;

    if (f->length == 0 || g->length == 0)
        return gr_mpoly_zero(res, ctx);

    ef = _fmpz_vec_init(n);
    eg = _fmpz_vec_init(n);
    pf = flint_malloc(sizeof(fmpz *) * FLINT_MAX(n, 1));
    pg = flint_malloc(sizeof(fmpz *) * FLINT_MAX(n, 1));
    for (i = 0; i < n; i++)
    {
        pf[i] = ef + i;
        pg[i] = eg + i;
    }
    GR_TMP_INIT3(c, d, L, cctx);
    gr_mpoly_init(T, ctx);
    gr_mpoly_init(U, ctx);

    /* the cofactor monomials lcm(lm f, lm g)/lm */
    gr_mpoly_get_term_exp_fmpz(pf, f, 0, ctx);
    gr_mpoly_get_term_exp_fmpz(pg, g, 0, ctx);
    for (i = 0; i < n; i++)
    {
        if (fmpz_cmp(ef + i, eg + i) >= 0)
        {
            fmpz_sub(eg + i, ef + i, eg + i);
            fmpz_zero(ef + i);
        }
        else
        {
            fmpz_sub(ef + i, eg + i, ef + i);
            fmpz_zero(eg + i);
        }
    }

    if (mode == MONIC)
    {
        status |= gr_inv(c, f->coeffs, cctx);
        status |= gr_inv(d, g->coeffs, cctx);
    }
    else
    {
        /* L = lcm(lc f, lc g), c = L/lc f, d = L/lc g */
        if (gr_lcm(L, f->coeffs, g->coeffs, cctx) != GR_SUCCESS)
        {
            status |= gr_gcd(L, f->coeffs, g->coeffs, cctx);
            status |= gr_divexact(L, g->coeffs, L, cctx);
            status |= gr_mul(L, L, f->coeffs, cctx);
        }
        status |= gr_divexact(c, L, f->coeffs, cctx);
        status |= gr_divexact(d, L, g->coeffs, cctx);
    }

    status |= gr_mpoly_set_coeff_scalar_fmpz(T, c, ef, ctx);
    status |= gr_mpoly_mul(T, T, f, ctx);
    status |= gr_mpoly_set_coeff_scalar_fmpz(U, d, eg, ctx);
    status |= gr_mpoly_mul(U, U, g, ctx);
    status |= gr_mpoly_sub(res, T, U, ctx);

    gr_mpoly_clear(T, ctx);
    gr_mpoly_clear(U, ctx);
    GR_TMP_CLEAR3(c, d, L, cctx);
    flint_free(pf);
    flint_free(pg);
    _fmpz_vec_clear(ef, n);
    _fmpz_vec_clear(eg, n);
    return status;
}

int
gr_mpoly_spoly(gr_mpoly_t res, const gr_mpoly_t f, const gr_mpoly_t g,
                                                        gr_mpoly_ctx_t ctx)
{
    int mode = (gr_ctx_is_field(CCTX(ctx)) == T_TRUE) ? MONIC : PRIMITIVE;
    return _spoly(res, f, g, mode, ctx);
}

int
gr_mpoly_spoly_fraction_free(gr_mpoly_t res, const gr_mpoly_t f,
                                    const gr_mpoly_t g, gr_mpoly_ctx_t ctx)
{
    return _spoly(res, f, g, PRIMITIVE, ctx);
}

/* res = the normalised remainder of f modulo the divisors B[0], ...,
   B[len-1]; Q is a workspace */
static int
_reduction(gr_mpoly_t res, const gr_mpoly_t f, const gr_mpoly_struct * B,
                slong len, gr_mpoly_vec_t Q, int mode, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_vec_t BB;
    int status = GR_SUCCESS;

    /* a shallow vector of the divisors */
    BB->entries = (gr_mpoly_struct *) B;
    BB->length = BB->alloc = len;

    if (len == 0)
    {
        status |= gr_mpoly_set(res, f, ctx);
    }
    else if (mode == MONIC)
    {
        status |= gr_mpoly_divrem_ideal(Q, res, f, BB, ctx);
    }
    else
    {
        gr_ptr scale;
        GR_TMP_INIT(scale, CCTX(ctx));
        status |= gr_mpoly_quasidivrem_ideal(scale, Q, res, f, BB, ctx);
        GR_TMP_CLEAR(scale, CCTX(ctx));
    }

    if (status == GR_SUCCESS)
        status |= _normalise(res, res, mode, ctx);

    return status;
}

int
gr_mpoly_reduction_monic_part(gr_mpoly_t res, const gr_mpoly_t f,
                                const gr_mpoly_vec_t I, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_vec_t Q;
    int status;
    gr_mpoly_vec_init(Q, 0, ctx);
    status = _reduction(res, f, I->entries, I->length, Q, MONIC, ctx);
    gr_mpoly_vec_clear(Q, ctx);
    return status;
}

int
gr_mpoly_reduction_primitive_part(gr_mpoly_t res, const gr_mpoly_t f,
                                const gr_mpoly_vec_t I, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_vec_t Q;
    int status;
    gr_mpoly_vec_init(Q, 0, ctx);
    status = _reduction(res, f, I->entries, I->length, Q, PRIMITIVE, ctx);
    gr_mpoly_vec_clear(Q, ctx);
    return status;
}

/* G = the distinct nonzero normalised entries of F */
static int
_vec_set_unique(gr_mpoly_vec_t G, const gr_mpoly_vec_t F, int mode,
                                                        gr_mpoly_ctx_t ctx)
{
    slong i, j, len;
    int status = GR_SUCCESS;

    if (G != F)
        status |= gr_mpoly_vec_set(G, F, ctx);
    len = G->length;

    for (i = 0; i < len && status == GR_SUCCESS; i++)
    {
        if (ENTRY(G, i)->length == 0)
        {
            gr_mpoly_swap(ENTRY(G, i), ENTRY(G, len - 1), ctx);
            len--;
            i--;
        }
        else
        {
            status |= _normalise(ENTRY(G, i), ENTRY(G, i), mode, ctx);
            for (j = 0; j < i; j++)
            {
                truth_t eq = gr_mpoly_equal(ENTRY(G, i), ENTRY(G, j), ctx);
                if (eq == T_TRUE)
                {
                    status |= gr_mpoly_zero(ENTRY(G, i), ctx);
                    gr_mpoly_swap(ENTRY(G, i), ENTRY(G, len - 1), ctx);
                    len--;
                    i--;
                    break;
                }
            }
        }
    }

    gr_mpoly_vec_set_length(G, len, ctx);
    return status;
}

int
gr_mpoly_vec_set_monic_unique(gr_mpoly_vec_t G, const gr_mpoly_vec_t F,
                                                        gr_mpoly_ctx_t ctx)
{
    return _vec_set_unique(G, F, MONIC, ctx);
}

int
gr_mpoly_vec_set_primitive_unique(gr_mpoly_vec_t G, const gr_mpoly_vec_t F,
                                                        gr_mpoly_ctx_t ctx)
{
    return _vec_set_unique(G, F, PRIMITIVE, ctx);
}

/* Buchberger's algorithm: a version of GROEBNERNEW2 (Becker and
   Weispfenning, p. 232), with the Gebauer-Moeller criteria and the degree
   strategy for the selection of pairs (from the typed fmpz_mpoly and
   fmpz_mod_mpoly versions). */

typedef struct
{
    slong a;
    slong b;
}
_pair_t;

typedef struct
{
    _pair_t * pairs;
    slong length;
    slong alloc;
}
_pairs_struct;

typedef _pairs_struct _pairs_t[1];

static void
_pairs_append(_pairs_t vec, slong i, slong j)
{
    if (vec->length + 1 > vec->alloc)
    {
        vec->alloc = FLINT_MAX(vec->length + 1, 2 * vec->alloc);
        vec->pairs = flint_realloc(vec->pairs, vec->alloc * sizeof(_pair_t));
    }
    vec->pairs[vec->length].a = i;
    vec->pairs[vec->length].b = j;
    vec->length++;
}

/* the pair whose lcm(lm f, lm g) has the smallest total degree (with the
   lex comparison breaking ties for lex, the first otherwise): pure lex
   comparison blows up on some lex systems */
static _pair_t
_select_pop_pair(_pairs_t pairs, const ulong * exp, slong nvars,
                                                        gr_mpoly_ctx_t ctx)
{
    slong len = pairs->length, choice = 0;
    _pair_t result;

    if (len > 1)
    {
        slong i, j, a, b;
        ulong * lcm, * best_lcm;
        ulong l, total;
        int best, lex = (GR_MPOLY_MCTX(ctx)->ord == ORD_LEX);

        lcm = flint_malloc(sizeof(ulong) * (nvars + 1));
        best_lcm = flint_malloc(sizeof(ulong) * (nvars + 1));
        for (i = 0; i <= nvars; i++)
            best_lcm[i] = UWORD_MAX;

        for (i = 0; i < len; i++)
        {
            a = pairs->pairs[i].a;
            b = pairs->pairs[i].b;
            total = 0;
            best = 1;

            for (j = 0; j < nvars; j++)
            {
                l = FLINT_MAX(exp[a * nvars + j], exp[b * nvars + j]);
                lcm[j] = l;
                total += l;
            }

            if (total > best_lcm[nvars])
            {
                best = 0;
            }
            else if (total == best_lcm[nvars] && lex)
            {
                for (j = 0; j < nvars; j++)
                {
                    if (lcm[j] > best_lcm[j]) { best = 0; break; }
                    if (lcm[j] < best_lcm[j]) break;
                }
            }
            else if (total == best_lcm[nvars])
            {
                best = 0;
            }

            if (best)
            {
                for (j = 0; j < nvars; j++)
                    best_lcm[j] = lcm[j];
                best_lcm[nvars] = total;
                choice = i;
            }
        }

        flint_free(lcm);
        flint_free(best_lcm);
    }

    result = pairs->pairs[choice];
    pairs->pairs[choice] = pairs->pairs[pairs->length - 1];
    pairs->length--;
    return result;
}

/* whether the polynomial is within the limits of length and of the height
   of the coefficients (gr_height_bits, no limit where the ring defines no
   height) */
static int
_within_limits(const gr_mpoly_t poly, slong poly_len_limit,
                            slong poly_bits_limit, gr_mpoly_ctx_t ctx)
{
    slong bits;

    if (poly->length > poly_len_limit)
        return 0;

    if (poly_bits_limit != WORD_MAX &&
        _gr_vec_height_bits(&bits, poly->coeffs, poly->length, CCTX(ctx)) == GR_SUCCESS &&
        bits > poly_bits_limit)
        return 0;

    return 1;
}

static int
monomial_divides(const ulong * a, const ulong * b, slong nvars)
{
    slong i;
    for (i = 0; i < nvars; i++)
        if (a[i] > b[i])
            return 0;
    return 1;
}

static int
monomial_disjoint(const ulong * a, const ulong * b, slong nvars)
{
    slong i;
    for (i = 0; i < nvars; i++)
        if (a[i] && b[i])
            return 0;
    return 1;
}

static void
monomial_lcm(ulong * out, const ulong * a, const ulong * b, slong nvars)
{
    slong i;
    for (i = 0; i < nvars; i++)
        out[i] = FLINT_MAX(a[i], b[i]);
}

static int
monomial_equal(const ulong * a, const ulong * b, slong nvars)
{
    slong i;
    for (i = 0; i < nvars; i++)
        if (a[i] != b[i])
            return 0;
    return 1;
}

/* the leading exponents, 0 if they do not fit a ulong */
static int
_lead_exp_ui(ulong * exp, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    if (A->bits > FLINT_BITS &&
        !mpoly_term_exp_fits_ui(A->exps, A->bits, 0, GR_MPOLY_MCTX(ctx)))
        return 0;

    gr_mpoly_get_term_exp_ui(exp, A, 0, ctx);
    return 1;
}

/* When a new polynomial h (index ih) joins the basis, the basis elements
   whose leading monomials lm(h) divides are redundant as candidates for
   new pairs: remove them from G_active (the pairs already formed stay, and
   the polynomials stay in G for the reductions). */
static void
_filter_redundant(slong * G_active, slong * G_active_len, slong ih,
                                            const ulong * exp, slong nvars)
{
    const ulong * mh = exp + ih * nvars;
    slong i, len = 0;

    for (i = 0; i < *G_active_len; i++)
        if (!monomial_divides(mh, exp + G_active[i] * nvars, nvars))
            G_active[len++] = G_active[i];

    *G_active_len = len;
}

/* The Gebauer-Moeller update (Becker and Weispfenning, p. 230) of the pair
   set B for a new polynomial ih: the new pairs (ih, ig) that survive the
   chain criterion and the product criterion, and the removal of the old
   pairs (ig1, ig2) with lm(h) | lcm(lm ig1, lm ig2) unless an lcm with h
   equals that lcm. */
static void
_update_pairs(const slong * G_active, slong G_active_len, _pairs_t B,
                            slong ih, const ulong * exp, slong nvars)
{
    const ulong * mh = exp + ih * nvars;
    ulong * lcm_hg, * lcm_tmp;
    slong * D_ig;
    slong D_len = 0, i, k;
    int dominated;

    lcm_hg = flint_malloc(FLINT_MAX(nvars, 1) * sizeof(ulong));
    lcm_tmp = flint_malloc(FLINT_MAX(nvars, 1) * sizeof(ulong));
    D_ig = flint_malloc((G_active_len + 1) * sizeof(slong));

    /* the chain criterion: (h, g) is dominated by a pair (h, p), p
       accepted or not yet visited, with lcm(h, p) | lcm(h, g); coprime
       pairs are accepted here and removed below */
    for (i = 0; i < G_active_len; i++)
    {
        slong ig = G_active[i];
        const ulong * mg = exp + ig * nvars;

        if (!monomial_disjoint(mh, mg, nvars))
        {
            monomial_lcm(lcm_hg, mh, mg, nvars);
            dominated = 0;

            for (k = 0; k < D_len && !dominated; k++)
            {
                monomial_lcm(lcm_tmp, mh, exp + D_ig[k] * nvars, nvars);
                if (monomial_divides(lcm_tmp, lcm_hg, nvars))
                    dominated = 1;
            }

            for (k = i + 1; k < G_active_len && !dominated; k++)
            {
                monomial_lcm(lcm_tmp, mh, exp + G_active[k] * nvars, nvars);
                if (monomial_divides(lcm_tmp, lcm_hg, nvars))
                    dominated = 1;
            }

            if (dominated)
                continue;
        }

        D_ig[D_len++] = ig;
    }

    /* the old pairs made redundant by h */
    {
        slong new_len = 0;

        for (k = 0; k < B->length; k++)
        {
            const ulong * mg1 = exp + B->pairs[k].a * nvars;
            const ulong * mg2 = exp + B->pairs[k].b * nvars;

            monomial_lcm(lcm_hg, mg1, mg2, nvars);

            if (monomial_divides(mh, lcm_hg, nvars))
            {
                monomial_lcm(lcm_tmp, mg1, mh, nvars);
                if (!monomial_equal(lcm_tmp, lcm_hg, nvars))
                {
                    monomial_lcm(lcm_tmp, mg2, mh, nvars);
                    if (!monomial_equal(lcm_tmp, lcm_hg, nvars))
                        continue;
                }
            }

            B->pairs[new_len++] = B->pairs[k];
        }

        B->length = new_len;
    }

    /* the new pairs, less the coprime ones (the product criterion) */
    for (i = 0; i < D_len; i++)
        if (!monomial_disjoint(mh, exp + D_ig[i] * nvars, nvars))
            _pairs_append(B, ih, D_ig[i]);

    flint_free(D_ig);
    flint_free(lcm_hg);
    flint_free(lcm_tmp);
}

static int
_buchberger(gr_mpoly_vec_t G, const gr_mpoly_vec_t F,
    slong ideal_len_limit, slong poly_len_limit, slong poly_bits_limit,
    int mode, gr_mpoly_ctx_t ctx)
{
    _pairs_t B;
    gr_mpoly_t h;
    gr_mpoly_vec_t Q;
    slong * G_active;
    ulong * exp;
    slong i, ih, G_active_len, alloc, nvars = GR_MPOLY_NVARS(ctx);
    _pair_t pair;
    int status;

    status = _vec_set_unique(G, F, mode, ctx);
    if (status != GR_SUCCESS)
        return status;

    if (G->length <= 1)
        return GR_SUCCESS;

    if (G->length >= ideal_len_limit)
        return GR_UNABLE;

    for (i = 0; i < G->length; i++)
        if (!_within_limits(ENTRY(G, i), poly_len_limit, poly_bits_limit, ctx))
            return GR_UNABLE;

    /* the leading exponents, for the criteria */
    alloc = G->length + 16;
    exp = flint_malloc(alloc * FLINT_MAX(nvars, 1) * sizeof(ulong));
    for (i = 0; i < G->length; i++)
    {
        if (!_lead_exp_ui(exp + i * nvars, ENTRY(G, i), ctx))
        {
            flint_free(exp);
            return GR_UNABLE;
        }
    }

    /* the indices of the current basis in G, in increasing order */
    G_active = flint_malloc(alloc * sizeof(slong));
    G_active_len = 0;

    B->pairs = NULL;
    B->length = B->alloc = 0;
    gr_mpoly_init(h, ctx);
    gr_mpoly_vec_init(Q, 0, ctx);

    G_active[G_active_len++] = 0;
    for (i = 1; i < G->length; i++)
    {
        _update_pairs(G_active, G_active_len, B, i, exp, nvars);
        _filter_redundant(G_active, &G_active_len, i, exp, nvars);
        G_active[G_active_len++] = i;
    }

    while (B->length != 0)
    {
        pair = _select_pop_pair(B, exp, nvars, ctx);

        status |= _spoly(h, ENTRY(G, pair.a), ENTRY(G, pair.b), mode, ctx);
        status |= _reduction(h, h, G->entries, G->length, Q, mode, ctx);
        if (status != GR_SUCCESS)
            break;

        if (h->length != 0)
        {
            if (G->length >= ideal_len_limit ||
                !_within_limits(h, poly_len_limit, poly_bits_limit, ctx))
            {
                status = GR_UNABLE;
                break;
            }

            ih = G->length;
            if (ih >= alloc)
            {
                alloc = FLINT_MAX(2 * alloc, ih + 1);
                exp = flint_realloc(exp, alloc * FLINT_MAX(nvars, 1) * sizeof(ulong));
                G_active = flint_realloc(G_active, alloc * sizeof(slong));
            }

            if (!_lead_exp_ui(exp + ih * nvars, h, ctx))
            {
                status = GR_UNABLE;
                break;
            }

            gr_mpoly_vec_fit_length(G, ih + 1, ctx);
            gr_mpoly_vec_set_length(G, ih + 1, ctx);
            gr_mpoly_swap(ENTRY(G, ih), h, ctx);

            _update_pairs(G_active, G_active_len, B, ih, exp, nvars);
            _filter_redundant(G_active, &G_active_len, ih, exp, nvars);
            G_active[G_active_len++] = ih;
        }
    }

    /* compact G to the active basis; G_active[i] >= i as the indices
       increase. Not after a limit was hit: an element is dropped from the
       active basis as soon as a new one has a dividing leading monomial,
       while the pair that would make it redundant may still be pending,
       so only all of G is known to generate the ideal. */
    if (status == GR_SUCCESS)
    {
        for (i = 0; i < G_active_len; i++)
            gr_mpoly_swap(ENTRY(G, i), ENTRY(G, G_active[i]), ctx);
        gr_mpoly_vec_set_length(G, G_active_len, ctx);
    }

    gr_mpoly_vec_clear(Q, ctx);
    gr_mpoly_clear(h, ctx);
    flint_free(B->pairs);
    flint_free(G_active);
    flint_free(exp);

    return status;
}

/* Z = L A with L the lcm of the denominators of A over Q, the contexts
   having the same monomial format */
static void
_fmpq_to_fmpz(gr_mpoly_t Z, const gr_mpoly_t A, gr_mpoly_ctx_t zctx,
                                                        gr_mpoly_ctx_t ctx)
{
    const fmpq * a = A->coeffs;
    fmpz * z;
    fmpz_t L, t;
    slong i, N = mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(ctx));

    fmpz_init_set_ui(L, 1);
    fmpz_init(t);
    for (i = 0; i < A->length; i++)
        fmpz_lcm(L, L, fmpq_denref(a + i));

    gr_mpoly_fit_length_reset_bits(Z, A->length, A->bits, zctx);
    z = Z->coeffs;
    for (i = 0; i < A->length; i++)
    {
        fmpz_divexact(t, L, fmpq_denref(a + i));
        fmpz_mul(z + i, fmpq_numref(a + i), t);
    }
    mpoly_copy_monomials(Z->exps, A->exps, A->length, N);
    _gr_mpoly_set_length(Z, A->length, zctx);

    fmpz_clear(L);
    fmpz_clear(t);
}

static void
_fmpz_to_fmpq(gr_mpoly_t A, const gr_mpoly_t Z, gr_mpoly_ctx_t ctx,
                                                        gr_mpoly_ctx_t zctx)
{
    const fmpz * z = Z->coeffs;
    fmpq * a;
    slong i, N = mpoly_words_per_exp(Z->bits, GR_MPOLY_MCTX(zctx));

    gr_mpoly_fit_length_reset_bits(A, Z->length, Z->bits, ctx);
    a = A->coeffs;
    for (i = 0; i < Z->length; i++)
    {
        fmpz_set(fmpq_numref(a + i), z + i);
        fmpz_one(fmpq_denref(a + i));
    }
    mpoly_copy_monomials(A->exps, Z->exps, Z->length, N);
    _gr_mpoly_set_length(A, Z->length, ctx);
}

/* Over Q: the primitive integer polynomials, the fraction-free algorithm
   over Z (several times faster than dividing over Q), and back, made monic
   in the monic normalisation */
static int
_buchberger_fmpq(gr_mpoly_vec_t G, const gr_mpoly_vec_t F,
    slong ideal_len_limit, slong poly_len_limit, slong poly_bits_limit,
    int mode, gr_mpoly_ctx_t ctx)
{
    gr_ctx_t ZZ;
    gr_mpoly_ctx_t zctx;
    gr_mpoly_vec_t ZF, ZG;
    slong i, n = F->length;
    int status = GR_SUCCESS, status2;

    gr_ctx_init_fmpz(ZZ);
    gr_mpoly_ctx_init(zctx, ZZ, GR_MPOLY_NVARS(ctx), GR_MPOLY_MCTX(ctx)->ord);
    gr_mpoly_vec_init(ZF, n, zctx);
    gr_mpoly_vec_init(ZG, 0, zctx);

    for (i = 0; i < n; i++)
        _fmpq_to_fmpz(ENTRY(ZF, i), ENTRY(F, i), zctx, ctx);

    status2 = GR_SUCCESS;
    if (status == GR_SUCCESS)
        status2 = _buchberger(ZG, ZF, ideal_len_limit, poly_len_limit,
                                            poly_bits_limit, PRIMITIVE, zctx);

    /* the basis so far, also when a limit was reached */
    if (status == GR_SUCCESS && (status2 == GR_SUCCESS || status2 == GR_UNABLE))
    {
        gr_mpoly_vec_fit_length(G, ZG->length, ctx);
        gr_mpoly_vec_set_length(G, ZG->length, ctx);
        for (i = 0; i < ZG->length && status == GR_SUCCESS; i++)
        {
            _fmpz_to_fmpq(ENTRY(G, i), ENTRY(ZG, i), ctx, zctx);
            if (mode == MONIC)
                status |= gr_mpoly_make_monic(ENTRY(G, i), ENTRY(G, i), ctx);
        }
    }

    gr_mpoly_vec_clear(ZF, zctx);
    gr_mpoly_vec_clear(ZG, zctx);
    gr_mpoly_ctx_clear(zctx);
    gr_ctx_clear(ZZ);

    return (status != GR_SUCCESS) ? status : status2;
}

int
gr_mpoly_buchberger_naive_with_limits(gr_mpoly_vec_t G, const gr_mpoly_vec_t F,
    slong ideal_len_limit, slong poly_len_limit, slong poly_bits_limit,
    gr_mpoly_ctx_t ctx)
{
    if (gr_ctx_is_field(CCTX(ctx)) != T_TRUE)
        return GR_UNABLE;

    if (CCTX(ctx)->which_ring == GR_CTX_FMPQ)
        return _buchberger_fmpq(G, F, ideal_len_limit, poly_len_limit,
                                            poly_bits_limit, MONIC, ctx);

    return _buchberger(G, F, ideal_len_limit, poly_len_limit,
                                            poly_bits_limit, MONIC, ctx);
}

int
gr_mpoly_buchberger_naive(gr_mpoly_vec_t G, const gr_mpoly_vec_t F,
                                                        gr_mpoly_ctx_t ctx)
{
    return gr_mpoly_buchberger_naive_with_limits(G, F, WORD_MAX, WORD_MAX, WORD_MAX, ctx);
}

int
gr_mpoly_buchberger_naive_fraction_free_with_limits(gr_mpoly_vec_t G,
    const gr_mpoly_vec_t F,
    slong ideal_len_limit, slong poly_len_limit, slong poly_bits_limit,
    gr_mpoly_ctx_t ctx)
{
    if (CCTX(ctx)->which_ring == GR_CTX_FMPQ)
        return _buchberger_fmpq(G, F, ideal_len_limit, poly_len_limit,
                                            poly_bits_limit, PRIMITIVE, ctx);

    return _buchberger(G, F, ideal_len_limit, poly_len_limit,
                                            poly_bits_limit, PRIMITIVE, ctx);
}

int
gr_mpoly_buchberger_naive_fraction_free(gr_mpoly_vec_t G, const gr_mpoly_vec_t F,
                                                        gr_mpoly_ctx_t ctx)
{
    return gr_mpoly_buchberger_naive_fraction_free_with_limits(G, F,
                                        WORD_MAX, WORD_MAX, WORD_MAX, ctx);
}

/* Predicates and autoreduction, over the fraction field: dividing over a
   field, pseudo-dividing and keeping primitive parts otherwise */

static int
_mode(gr_mpoly_ctx_t ctx)
{
    return (gr_ctx_is_field(CCTX(ctx)) == T_TRUE) ? MONIC : PRIMITIVE;
}

truth_t
gr_mpoly_vec_is_groebner(const gr_mpoly_vec_t G, const gr_mpoly_vec_t F,
                                                        gr_mpoly_ctx_t ctx)
{
    slong i, j, len = G->length;
    gr_mpoly_t h;
    gr_mpoly_vec_t Q;
    int mode = _mode(ctx), status = GR_SUCCESS;
    truth_t result = T_TRUE;

    gr_mpoly_init(h, ctx);
    gr_mpoly_vec_init(Q, 0, ctx);

    for (i = 0; i < len && result == T_TRUE; i++)
    {
        for (j = i + 1; j < len && result == T_TRUE; j++)
        {
            status |= _spoly(h, ENTRY(G, i), ENTRY(G, j), mode, ctx);
            status |= _reduction(h, h, G->entries, len, Q, mode, ctx);
            if (status != GR_SUCCESS)
                result = T_UNKNOWN;
            else if (h->length != 0)
                result = T_FALSE;
        }
    }

    if (F != NULL)
    {
        for (i = 0; i < F->length && result == T_TRUE; i++)
        {
            status |= _reduction(h, ENTRY(F, i), G->entries, len, Q, mode, ctx);
            if (status != GR_SUCCESS)
                result = T_UNKNOWN;
            else if (h->length != 0)
                result = T_FALSE;
        }
    }

    gr_mpoly_vec_clear(Q, ctx);
    gr_mpoly_clear(h, ctx);
    return result;
}

/* B = the entries of G other than the one with index i */
static void
_others(gr_mpoly_struct * B, const gr_mpoly_vec_t G, slong i)
{
    slong j;
    for (j = 0; j < i; j++)
        B[j] = G->entries[j];
    for (j = i + 1; j < G->length; j++)
        B[j - 1] = G->entries[j];
}

truth_t
gr_mpoly_vec_is_autoreduced(const gr_mpoly_vec_t G, gr_mpoly_ctx_t ctx)
{
    slong i, len = G->length;
    gr_mpoly_struct * B;
    gr_mpoly_t h;
    gr_mpoly_vec_t Q;
    int mode = _mode(ctx), status;
    truth_t result = T_TRUE;

    if (len == 0)
        return T_TRUE;

    B = flint_malloc(sizeof(gr_mpoly_struct) * len);
    gr_mpoly_init(h, ctx);
    gr_mpoly_vec_init(Q, 0, ctx);

    for (i = 0; i < len && result == T_TRUE; i++)
    {
        _others(B, G, i);
        status = _reduction(h, ENTRY(G, i), B, len - 1, Q, mode, ctx);
        if (status != GR_SUCCESS)
            result = T_UNKNOWN;
        else if (h->length == 0)
            result = T_FALSE;
        else
        {
            truth_t eq = gr_mpoly_equal(h, ENTRY(G, i), ctx);
            if (eq != T_TRUE)
                result = (eq == T_FALSE) ? T_FALSE : T_UNKNOWN;
        }
    }

    gr_mpoly_vec_clear(Q, ctx);
    gr_mpoly_clear(h, ctx);
    flint_free(B);
    return result;
}

/* G = the normalised, distinct nonzero entries of Gin, ordered as the
   typed versions leave them */
static int
_autoreduction_prepare(gr_mpoly_vec_t G, const gr_mpoly_vec_t Gin, int mode,
                                                        gr_mpoly_ctx_t ctx)
{
    slong i, j;
    int status = GR_SUCCESS;

    if (G != Gin)
        status |= gr_mpoly_vec_set(G, Gin, ctx);

    for (i = 0; i < G->length; i++)
        status |= _normalise(ENTRY(G, i), ENTRY(G, i), mode, ctx);

    for (i = 0; i < G->length && status == GR_SUCCESS; i++)
    {
        if (ENTRY(G, i)->length == 0)
        {
            gr_mpoly_swap(ENTRY(G, i), ENTRY(G, G->length - 1), ctx);
            gr_mpoly_vec_set_length(G, G->length - 1, ctx);
            i--;
        }
        else
        {
            for (j = i + 1; j < G->length; j++)
            {
                if (gr_mpoly_equal(ENTRY(G, i), ENTRY(G, j), ctx) == T_TRUE)
                {
                    gr_mpoly_swap(ENTRY(G, j), ENTRY(G, G->length - 1), ctx);
                    gr_mpoly_vec_set_length(G, G->length - 1, ctx);
                    j--;
                }
            }
        }
    }

    return status;
}

int
gr_mpoly_vec_autoreduction(gr_mpoly_vec_t G, const gr_mpoly_vec_t Gin,
                                                        gr_mpoly_ctx_t ctx)
{
    slong i;
    gr_mpoly_struct * B;
    gr_mpoly_t h;
    gr_mpoly_vec_t Q;
    int mode = _mode(ctx), status, changed;

    status = _autoreduction_prepare(G, Gin, mode, ctx);
    if (status != GR_SUCCESS || G->length < 2)
        return status;

    B = flint_malloc(sizeof(gr_mpoly_struct) * G->length);
    gr_mpoly_init(h, ctx);
    gr_mpoly_vec_init(Q, 0, ctx);

    /* reduce each element by the others until nothing changes */
    while (G->length >= 2 && status == GR_SUCCESS)
    {
        changed = 0;

        for (i = 0; i < G->length && status == GR_SUCCESS; i++)
        {
            _others(B, G, i);
            status |= _reduction(h, ENTRY(G, i), B, G->length - 1, Q, mode, ctx);
            if (status != GR_SUCCESS)
                break;

            if (gr_mpoly_equal(h, ENTRY(G, i), ctx) != T_TRUE)
            {
                changed = 1;
                gr_mpoly_swap(h, ENTRY(G, i), ctx);
            }

            if (ENTRY(G, i)->length == 0)
            {
                gr_mpoly_swap(ENTRY(G, i), ENTRY(G, G->length - 1), ctx);
                gr_mpoly_vec_set_length(G, G->length - 1, ctx);
                i--;
            }
        }

        if (!changed)
            break;
    }

    gr_mpoly_vec_clear(Q, ctx);
    gr_mpoly_clear(h, ctx);
    flint_free(B);
    return status;
}

int
gr_mpoly_vec_autoreduction_groebner(gr_mpoly_vec_t G, const gr_mpoly_vec_t Gin,
                                                        gr_mpoly_ctx_t ctx)
{
    slong i, j, nvars = GR_MPOLY_NVARS(ctx);
    gr_mpoly_struct * B;
    gr_mpoly_t h;
    gr_mpoly_vec_t Q;
    fmpz * e1, * e2;
    fmpz ** p1, ** p2;
    int mode = _mode(ctx), status;

    status = _autoreduction_prepare(G, Gin, mode, ctx);
    if (status != GR_SUCCESS || G->length <= 1)
        return status;

    /* remove the elements whose leading monomials are divisible by that of
       another */
    e1 = _fmpz_vec_init(nvars);
    e2 = _fmpz_vec_init(nvars);
    p1 = flint_malloc(sizeof(fmpz *) * FLINT_MAX(nvars, 1));
    p2 = flint_malloc(sizeof(fmpz *) * FLINT_MAX(nvars, 1));
    for (i = 0; i < nvars; i++)
    {
        p1[i] = e1 + i;
        p2[i] = e2 + i;
    }

    for (i = 0; i < G->length; i++)
    {
        gr_mpoly_get_term_exp_fmpz(p1, ENTRY(G, i), 0, ctx);
        for (j = 0; j < G->length; j++)
        {
            slong k;

            if (i == j)
                continue;

            gr_mpoly_get_term_exp_fmpz(p2, ENTRY(G, j), 0, ctx);
            for (k = 0; k < nvars; k++)
                if (fmpz_cmp(e2 + k, e1 + k) > 0)
                    break;

            if (k == nvars)
            {
                gr_mpoly_swap(ENTRY(G, i), ENTRY(G, G->length - 1), ctx);
                gr_mpoly_vec_set_length(G, G->length - 1, ctx);
                i--;
                break;
            }
        }
    }

    _fmpz_vec_clear(e1, nvars);
    _fmpz_vec_clear(e2, nvars);
    flint_free(p1);
    flint_free(p2);

    /* reduce each element by the others once (the leading monomials no
       longer change) */
    if (G->length >= 2)
    {
        B = flint_malloc(sizeof(gr_mpoly_struct) * G->length);
        gr_mpoly_init(h, ctx);
        gr_mpoly_vec_init(Q, 0, ctx);

        for (i = 0; i < G->length && status == GR_SUCCESS; i++)
        {
            _others(B, G, i);
            status |= _reduction(h, ENTRY(G, i), B, G->length - 1, Q, mode, ctx);
            gr_mpoly_swap(h, ENTRY(G, i), ctx);

            if (ENTRY(G, i)->length == 0)
            {
                gr_mpoly_swap(ENTRY(G, i), ENTRY(G, G->length - 1), ctx);
                gr_mpoly_vec_set_length(G, G->length - 1, ctx);
                i--;
            }
        }

        gr_mpoly_vec_clear(Q, ctx);
        gr_mpoly_clear(h, ctx);
        flint_free(B);
    }

    return status;
}
