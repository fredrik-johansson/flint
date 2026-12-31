/*
    Copyright (C) 2018, 2020 Daniel Schultz
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_mat.h"
#include "mpoly.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mpoly.h"

/*
    Composition B(C_1, ..., C_n), after the typed nmod_mpoly and fmpz_mpoly
    versions of Daniel Schultz: substitutions by monomials (times scalars)
    as a matrix acting on the exponents, renamings of the variables term by
    term, and otherwise a Horner scheme (or a sum of the terms in a
    geobucket).
*/

/* exps(A) = M exps(B), the last row of M marking substitutions by zero;
   with c != NULL, each coefficient is also multiplied by the product of
   c_j^e_j over the exponents e_j of the term (c_j = NULL meaning 1) */
static int
_compose_mat_scaled(gr_mpoly_t A, const gr_mpoly_t B, const fmpz_mat_struct * M,
                    gr_srcptr * c, gr_mpoly_ctx_t ctxB, gr_mpoly_ctx_t ctxAC)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctxB);
    slong sz = cctx->sizeof_elem;
    mpoly_ctx_struct * mB = GR_MPOLY_MCTX(ctxB);
    mpoly_ctx_struct * mA = GR_MPOLY_MCTX(ctxAC);
    slong i, j, AN, Blen = B->length;
    flint_bitcnt_t vbits, Bbits = B->bits;
    slong BN = mpoly_words_per_exp(Bbits, mB);
    fmpz * u, * v, * e;
    gr_ptr t;
    int status = GR_SUCCESS;

    FLINT_ASSERT(A != B);
    FLINT_ASSERT(fmpz_mat_nrows(M) == mA->nfields + 1);
    FLINT_ASSERT(fmpz_mat_ncols(M) == mB->nfields);

    u = _fmpz_vec_init(mB->nfields);
    v = _fmpz_vec_init(mA->nfields + 1);
    e = (c != NULL) ? _fmpz_vec_init(mB->nvars) : NULL;
    GR_TMP_INIT(t, cctx);

    gr_mpoly_fit_length_reset_bits(A, Blen, MPOLY_MIN_BITS, ctxAC);
    A->length = 0;
    for (i = 0; i < Blen && status == GR_SUCCESS; i++)
    {
        gr_ptr Ac;

        mpoly_unpack_vec_fmpz(u, B->exps + BN*i, Bbits, mB->nfields, 1);
        fmpz_mat_mul_fmpz_vec(v, M, u, fmpz_mat_ncols(M));
        if (!fmpz_is_zero(v + mA->nfields))
            continue;
        vbits = _fmpz_vec_max_bits(v, mA->nfields);
        vbits = mpoly_fix_bits(vbits + 1, mA);
        gr_mpoly_fit_length_fit_bits(A, A->length + 1, vbits, ctxAC);
        Ac = GR_ENTRY(A->coeffs, A->length, sz);
        status |= gr_set(Ac, GR_ENTRY(B->coeffs, i, sz), cctx);

        if (c != NULL)
        {
            mpoly_get_monomial_ffmpz(e, B->exps + BN*i, Bbits, mB);
            for (j = 0; j < mB->nvars; j++)
            {
                if (c[j] == NULL || fmpz_is_zero(e + j))
                    continue;
                status |= gr_pow_fmpz(t, c[j], e + j, cctx);
                status |= gr_mul(Ac, Ac, t, cctx);
            }

            if (gr_is_zero(Ac, cctx) == T_TRUE)
                continue;
        }

        AN = mpoly_words_per_exp(A->bits, mA);
        mpoly_pack_vec_fmpz(A->exps + AN*A->length, v, A->bits, mA->nfields, 1);
        A->length++;
    }

    GR_TMP_CLEAR(t, cctx);
    _fmpz_vec_clear(u, mB->nfields);
    _fmpz_vec_clear(v, mA->nfields + 1);
    if (e != NULL)
        _fmpz_vec_clear(e, mB->nvars);

    gr_mpoly_sort_terms(A, ctxAC);
    status |= gr_mpoly_combine_like_terms(A, ctxAC);
    return status;
}

int
_gr_mpoly_compose_mat(gr_mpoly_t A, const gr_mpoly_t B, const fmpz_mat_struct * M,
                            gr_mpoly_ctx_t ctxB, gr_mpoly_ctx_t ctxAC)
{
    return _compose_mat_scaled(A, B, M, NULL, ctxB, ctxAC);
}

/* the matrix of the substitution by the monomials C_i (zero for C_i = 0),
   and their coefficients, if every C_i has at most one term */
static int
_monomial_mat(fmpz_mat_t M, gr_srcptr * c, gr_mpoly_struct * const * C,
                                    gr_mpoly_ctx_t ctxB, gr_mpoly_ctx_t ctxAC)
{
    mpoly_ctx_struct * mB = GR_MPOLY_MCTX(ctxB);
    mpoly_ctx_struct * mA = GR_MPOLY_MCTX(ctxAC);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctxB);
    slong i;

    fmpz_mat_zero(M);
    for (i = 0; i < mB->nvars; i++)
    {
        if (C[i]->length > 1)
            return 0;

        if (C[i]->length == 0)
        {
            mpoly_compose_mat_fill_column(M, NULL, 0, i, mB, mA);
            c[i] = NULL;
        }
        else
        {
            mpoly_compose_mat_fill_column(M, C[i]->exps, C[i]->bits, i, mB, mA);
            c[i] = (gr_is_one(C[i]->coeffs, cctx) == T_TRUE) ? NULL : C[i]->coeffs;
        }
    }

    return 1;
}

/* B(x_1, ..., x_n) at x_i = y_c[i] (or x_i = 0 when c[i] < 0): a renaming
   of the variables, term by term */
int
gr_mpoly_compose_gr_mpoly_gen(gr_mpoly_t A, const gr_mpoly_t B,
                const slong * c, gr_mpoly_ctx_t ctxB, gr_mpoly_ctx_t ctxAC)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctxB);
    slong sz = cctx->sizeof_elem;
    slong i, v, Blen = B->length;
    slong nB = GR_MPOLY_NVARS(ctxB), nA = GR_MPOLY_NVARS(ctxAC);
    gr_mpoly_t T;
    int monotone, small, status = GR_SUCCESS;

    if (Blen == 0)
        return gr_mpoly_zero(A, ctxAC);

    /* an injective order-preserving renaming between contexts with the
       same ordering keeps the terms sorted and distinct */
    monotone = (GR_MPOLY_MCTX(ctxB)->ord == GR_MPOLY_MCTX(ctxAC)->ord);
    for (v = 0; v < nB && monotone; v++)
        if (c[v] < 0 || (v > 0 && c[v] <= c[v - 1]))
            monotone = 0;

    gr_mpoly_init(T, ctxAC);
    gr_mpoly_fit_length(T, Blen, ctxAC);

    small = (B->bits <= FLINT_BITS);

    if (small)
    {
        ulong * eB = FLINT_ARRAY_ALLOC(nB + nA, ulong);
        ulong * eA = eB + nB;

        for (i = 0; i < Blen && small; i++)
        {
            int zero = 0;

            gr_mpoly_get_term_exp_ui(eB, B, i, ctxB);
            for (v = 0; v < nA; v++)
                eA[v] = 0;
            for (v = 0; v < nB; v++)
            {
                if (eB[v] != 0)
                {
                    if (c[v] < 0)
                        zero = 1;
                    else if (eA[c[v]] + eB[v] < eB[v])
                        small = 0;  /* a sum overflows: redo with fmpz */
                    else
                        eA[c[v]] += eB[v];
                }
            }

            if (!zero && small)
                status |= gr_mpoly_push_term_scalar_ui(T, GR_ENTRY(B->coeffs, i, sz), eA, ctxAC);
        }

        flint_free(eB);

        if (!small)
            status |= gr_mpoly_zero(T, ctxAC);
    }

    if (!small)
    {
        fmpz * eB = _fmpz_vec_init(nB + nA);
        fmpz * eA = eB + nB;
        fmpz ** pB = FLINT_ARRAY_ALLOC(nB, fmpz *);

        for (v = 0; v < nB; v++)
            pB[v] = eB + v;

        for (i = 0; i < Blen; i++)
        {
            int zero = 0;

            gr_mpoly_get_term_exp_fmpz(pB, B, i, ctxB);
            _fmpz_vec_zero(eA, nA);
            for (v = 0; v < nB; v++)
            {
                if (!fmpz_is_zero(eB + v))
                {
                    if (c[v] < 0)
                        zero = 1;
                    else
                        fmpz_add(eA + c[v], eA + c[v], eB + v);
                }
            }

            if (!zero)
                status |= gr_mpoly_push_term_scalar_fmpz(T, GR_ENTRY(B->coeffs, i, sz), eA, ctxAC);
        }

        _fmpz_vec_clear(eB, nB + nA);
        flint_free(pB);
    }

    if (!monotone)
    {
        gr_mpoly_sort_terms(T, ctxAC);
        status |= gr_mpoly_combine_like_terms(T, ctxAC);
    }

    gr_mpoly_swap(A, T, ctxAC);
    gr_mpoly_clear(T, ctxAC);

    return status;
}

/* X^e, refusing (GR_UNABLE) exponents beyond an slong for polynomials of
   several terms, as the typed compositions did: the power, though perhaps
   computable in positive characteristic, would be huge */
static int
_pow(gr_mpoly_t A, const gr_mpoly_t X, const fmpz_t e, gr_mpoly_ctx_t ctx)
{
    if (!fmpz_fits_si(e) && X->length > 1)
        return GR_UNABLE;
    return gr_mpoly_pow_fmpz(A, X, e, ctx);
}

/* a geobucket: bucket i holds at most 4^(i+1) terms */
#define GB_MAX 32

typedef struct
{
    gr_mpoly_struct polys[GB_MAX];
    gr_mpoly_struct temps[GB_MAX];
    slong length;
}
_gb_struct;

static slong
_gb_index(slong len)
{
    slong i = 0;
    while (i < GB_MAX - 1 && len > (WORD(4) << (2 * i)))
        i++;
    return i;
}

static void
_gb_init(_gb_struct * G, gr_mpoly_ctx_t ctx)
{
    slong i;
    for (i = 0; i < GB_MAX; i++)
    {
        gr_mpoly_init(G->polys + i, ctx);
        gr_mpoly_init(G->temps + i, ctx);
    }
    G->length = 0;
}

static void
_gb_clear(_gb_struct * G, gr_mpoly_ctx_t ctx)
{
    slong i;
    for (i = 0; i < GB_MAX; i++)
    {
        gr_mpoly_clear(G->polys + i, ctx);
        gr_mpoly_clear(G->temps + i, ctx);
    }
}

static int
_gb_add(_gb_struct * G, gr_mpoly_t P, gr_mpoly_ctx_t ctx)
{
    slong i = _gb_index(P->length);
    int status = GR_SUCCESS;

    for ( ; i >= G->length; G->length++)
        status |= gr_mpoly_zero(G->polys + G->length, ctx);

    status |= gr_mpoly_add(G->temps + i, G->polys + i, P, ctx);
    gr_mpoly_swap(G->polys + i, G->temps + i, ctx);

    while (i + 1 < GB_MAX && _gb_index(G->polys[i].length) > i)
    {
        if (i + 1 >= G->length)
        {
            status |= gr_mpoly_zero(G->polys + i + 1, ctx);
            G->length = i + 2;
        }
        status |= gr_mpoly_add(G->temps + i + 1, G->polys + i + 1, G->polys + i, ctx);
        gr_mpoly_swap(G->polys + i + 1, G->temps + i + 1, ctx);
        status |= gr_mpoly_zero(G->polys + i, ctx);
        i++;
    }

    return status;
}

static int
_gb_empty(gr_mpoly_t A, _gb_struct * G, gr_mpoly_ctx_t ctx)
{
    slong i;
    int status = gr_mpoly_zero(A, ctx);

    for (i = 0; i < G->length; i++)
    {
        status |= gr_mpoly_add(G->temps + i, A, G->polys + i, ctx);
        gr_mpoly_swap(A, G->temps + i, ctx);
    }

    G->length = 0;
    return status;
}

/* B(C) as the sum of its terms, each a product of powers (if every C_i
   is a monomial times a scalar, term by term on the exponents) */
int
gr_mpoly_compose_gr_mpoly_geobucket(gr_mpoly_t A, const gr_mpoly_t B,
        gr_mpoly_struct * const * C, gr_mpoly_ctx_t ctxB, gr_mpoly_ctx_t ctxAC)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctxB);
    slong sz = cctx->sizeof_elem;
    slong i, j, nvars = GR_MPOLY_NVARS(ctxB);
    gr_mpoly_t U, V, W;
    _gb_struct * G;
    fmpz * e;
    int status = GR_SUCCESS;

    if (B->length == 0)
        return gr_mpoly_zero(A, ctxAC);

    {
        fmpz_mat_t M;
        gr_srcptr * c = FLINT_ARRAY_ALLOC(FLINT_MAX(nvars, 1), gr_srcptr);
        int mono;

        fmpz_mat_init(M, GR_MPOLY_MCTX(ctxAC)->nfields + 1, GR_MPOLY_MCTX(ctxB)->nfields);
        mono = _monomial_mat(M, c, C, ctxB, ctxAC);
        if (mono)
        {
            gr_srcptr * cc = NULL;

            for (i = 0; i < nvars; i++)
                if (c[i] != NULL)
                    cc = c;

            if (A == B)
            {
                gr_mpoly_t T;
                gr_mpoly_init(T, ctxAC);
                status = _compose_mat_scaled(T, B, M, cc, ctxB, ctxAC);
                gr_mpoly_swap(A, T, ctxAC);
                gr_mpoly_clear(T, ctxAC);
            }
            else
            {
                status = _compose_mat_scaled(A, B, M, cc, ctxB, ctxAC);
            }
        }
        fmpz_mat_clear(M);
        flint_free(c);
        if (mono)
            return status;
    }

    gr_mpoly_init(U, ctxAC);
    gr_mpoly_init(V, ctxAC);
    gr_mpoly_init(W, ctxAC);
    G = flint_malloc(sizeof(_gb_struct));
    _gb_init(G, ctxAC);
    e = _fmpz_vec_init(nvars);

    for (i = 0; i < B->length && status == GR_SUCCESS; i++)
    {
        status |= gr_mpoly_set_scalar(U, GR_ENTRY(B->coeffs, i, sz), ctxAC);
        mpoly_get_monomial_ffmpz(e, B->exps + mpoly_words_per_exp(B->bits,
                        GR_MPOLY_MCTX(ctxB))*i, B->bits, GR_MPOLY_MCTX(ctxB));
        for (j = 0; j < nvars && status == GR_SUCCESS; j++)
        {
            if (fmpz_is_zero(e + j))
                continue;
            status |= _pow(V, C[j], e + j, ctxAC);
            status |= gr_mpoly_mul(W, U, V, ctxAC);
            gr_mpoly_swap(U, W, ctxAC);
        }
        status |= _gb_add(G, U, ctxAC);
    }

    if (status == GR_SUCCESS)
        status |= _gb_empty(A, G, ctxAC);

    gr_mpoly_clear(U, ctxAC);
    gr_mpoly_clear(V, ctxAC);
    gr_mpoly_clear(W, ctxAC);
    _gb_clear(G, ctxAC);
    flint_free(G);
    _fmpz_vec_clear(e, nvars);

    return status;
}

/* A = A X^pow */
static int
_pmul(gr_mpoly_t A, const gr_mpoly_t X, const fmpz_t pow, gr_mpoly_t T,
                                                        gr_mpoly_ctx_t ctx)
{
    ulong p;
    int status = GR_SUCCESS;

    FLINT_ASSERT(fmpz_sgn(pow) > 0);

    if (!fmpz_fits_si(pow))
    {
        status |= _pow(T, X, pow, ctx);
        status |= gr_mpoly_mul(A, A, T, ctx);
        return status;
    }

    p = fmpz_get_ui(pow);

    if (X->length <= WORD(2) || (slong) (A->length / p) < X->length)
    {
        status |= gr_mpoly_pow_ui(T, X, p, ctx);
        status |= gr_mpoly_mul(A, A, T, ctx);
    }
    else
    {
        while (p >= 1 && status == GR_SUCCESS)
        {
            status |= gr_mpoly_mul(T, A, X, ctx);
            gr_mpoly_swap(A, T, ctx);
            p--;
        }
    }

    return status;
}

typedef struct
{
    slong f;
    slong r;
    slong v_var;
    fmpz_t v_exp;
    int ret;
}
_horner_entry;

/*
    B(C) by a Horner scheme. Written recursively, HornerForm(f) returns
    eval(f) if f is simple, and otherwise, for a variable v and the smallest
    nonzero exponent e of v in f, writes f = q v^e + r with r free of v and
    returns HornerForm(q) C_v^e + HornerForm(r). The recursion is run with
    an explicit stack, as its depth may be the length of B.
*/
int
gr_mpoly_compose_gr_mpoly_horner(gr_mpoly_t A, const gr_mpoly_t B,
        gr_mpoly_struct * const * C, gr_mpoly_ctx_t ctxB, gr_mpoly_ctx_t ctxAC)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctxB);
    slong sz = cctx->sizeof_elem;
    int status = GR_SUCCESS;
    int ret;
    slong nvars = GR_MPOLY_NVARS(ctxB);
    slong i, j, k, cur, next, f, r, f_prev, r_prev, v;
    slong sp, rp;
    _horner_entry * stack;
    gr_mpoly_struct * regs;
    gr_mpoly_t temp;
    slong * rtypes;
    ulong totalcounts, maxcounts;
    ulong * counts;
    slong Blen = B->length;
    slong * Blist;
    gr_srcptr Bcoeff = B->coeffs;
    flint_bitcnt_t Bbits = B->bits;
    slong BN = mpoly_words_per_exp(Bbits, GR_MPOLY_MCTX(ctxB));
    fmpz * Buexp;
    fmpz * mdegs;
    fmpz_t score, tz;

    if (Blen < 1)
        return gr_mpoly_zero(A, ctxAC);

    if (nvars < 1)
        return gr_mpoly_set_scalar(A, Bcoeff, ctxAC);

    FLINT_ASSERT(A != B);

    fmpz_init(score);
    fmpz_init(tz);

    Buexp = _fmpz_vec_init(nvars*Blen);
    for (i = 0; i < Blen; i++)
        mpoly_get_monomial_ffmpz(Buexp + nvars*i, B->exps + BN*i, Bbits, GR_MPOLY_MCTX(ctxB));

    counts = FLINT_ARRAY_ALLOC(nvars, ulong);
    mdegs = _fmpz_vec_init(nvars);

    sp = -WORD(1);
    stack = FLINT_ARRAY_ALLOC(nvars*(Blen + 1), _horner_entry);
    Blist = FLINT_ARRAY_ALLOC(Blen, slong);

    rp = 0;
    rtypes = FLINT_ARRAY_ALLOC(nvars + 1, slong);
    regs = FLINT_ARRAY_ALLOC(nvars, gr_mpoly_struct);
    for (i = 0; i < nvars; i++)
        gr_mpoly_init(regs + i, ctxAC);
    gr_mpoly_init(temp, ctxAC);

    /* polynomials are stored as linked lists */
    for (i = 0; i + 1 < Blen; i++)
        Blist[i] = i + 1;
    Blist[i] = -WORD(1);

    sp++;
    fmpz_init((stack + sp)->v_exp);
    (stack + sp)->ret = 0;
    (stack + sp)->f = 0;

HornerForm:

    f = (stack + sp)->f;

    FLINT_ASSERT(f != -WORD(1));

    /* the number of terms containing each variable */
    for (i = 0; i < nvars; i++)
    {
        counts[i] = 0;
        fmpz_set_si(mdegs + i, -WORD(1));
    }

    for (j = f; j != -WORD(1); j = Blist[j])
    {
        for (i = 0; i < nvars; i++)
        {
            if (!fmpz_is_zero(Buexp + nvars*j + i))
            {
                counts[i]++;
                if (fmpz_sgn(mdegs + i) < 0 ||
                    fmpz_cmp(mdegs + i, Buexp + nvars*j + i) > 0)
                {
                    fmpz_set(mdegs + i, Buexp + nvars*j + i);
                }
            }
        }
    }

    totalcounts = 0;
    maxcounts = 0;
    v = -WORD(1);
    for (i = 0; i < nvars; i++)
    {
        maxcounts = FLINT_MAX(maxcounts, counts[i]);
        totalcounts += counts[i];
        if (counts[i] != 0)
            v = i;
    }

    /* simple cases */
    if (totalcounts == 0)
    {
        FLINT_ASSERT(Blist[f] == -WORD(1));
        rtypes[rp] = f;
        goto HornerFormReturn;
    }
    else if (totalcounts == 1)
    {
        status |= _pow(regs + rp, C[v], Buexp + nvars*f + v, ctxAC);
        status |= gr_mpoly_mul_scalar(regs + rp, regs + rp, GR_ENTRY(Bcoeff, f, sz), ctxAC);

        if (Blist[f] != -WORD(1))
        {
            /* the second term is a scalar */
            FLINT_ASSERT(fmpz_is_zero(Buexp + nvars*Blist[f] + v));
            status |= gr_mpoly_set_scalar(temp, GR_ENTRY(Bcoeff, Blist[f], sz), ctxAC);
            status |= gr_mpoly_add(regs + rp, regs + rp, temp, ctxAC);
        }

        rtypes[rp] = -WORD(1);

        goto HornerFormReturn;
    }

    /* the best power to pull out */
    k = 0;
    if (maxcounts == 1)
    {
        fmpz_set_si(score, -WORD(1));
        for (i = 0; i < nvars; i++)
        {
            if (counts[i] == 1 && (fmpz_sgn(score) < 0 ||
                                   fmpz_cmp(mdegs + i, score) < 0))
            {
                fmpz_set(score, mdegs + i);
                k = i;
            }
        }
    }
    else
    {
        fmpz_zero(score);
        for (i = 0; i < nvars; i++)
        {
            if (counts[i] > 1)
            {
                fmpz_mul_ui(tz, mdegs + i, counts[i] - 1);
                if (fmpz_cmp(tz, score) > 0)
                {
                    fmpz_swap(score, tz);
                    k = i;
                }
            }
        }
    }

    (stack + sp)->v_var = k;
    fmpz_set((stack + sp)->v_exp, mdegs + k);

    /* split f = q v^e + r, then f = q */
    r = -WORD(1);
    cur = f;
    f_prev = -WORD(1);
    r_prev = -WORD(1);
    while (cur != -WORD(1))
    {
        next = Blist[cur];
        if (fmpz_is_zero(Buexp + nvars*cur + k))
        {
            if (f_prev == -WORD(1))
                f = Blist[cur];
            else
                Blist[f_prev] = Blist[cur];

            if (r_prev == -WORD(1))
                r = cur;
            else
                Blist[r_prev] = cur;

            Blist[cur] = -WORD(1);
            r_prev = cur;
        }
        else
        {
            fmpz_sub(Buexp + nvars*cur + k, Buexp + nvars*cur + k, mdegs + k);
            f_prev = cur;
        }
        cur = next;
    }
    (stack + sp)->r = r;

    /* the quotient */
    sp++;
    fmpz_init((stack + sp)->v_exp);
    (stack + sp)->ret = 1;
    (stack + sp)->f = f;
    goto HornerForm;

HornerForm1:

    /* the remainder */
    r = (stack + sp)->r;
    if (r != -WORD(1))
    {
        rp++;
        sp++;
        fmpz_init((stack + sp)->v_exp);
        (stack + sp)->ret = 2;
        (stack + sp)->f = r;
        goto HornerForm;

HornerForm2:

        if (rtypes[rp - 1] == -WORD(1) && rtypes[rp] == -WORD(1))
        {
            /* quotient and remainder polynomials */
            status |= _pmul(regs + rp - 1, C[(stack + sp)->v_var],
                                        (stack + sp)->v_exp, temp, ctxAC);
            status |= gr_mpoly_add(temp, regs + rp - 1, regs + rp, ctxAC);
            gr_mpoly_swap(temp, regs + rp - 1, ctxAC);
        }
        else if (rtypes[rp - 1] == -WORD(1) && rtypes[rp] != -WORD(1))
        {
            /* quotient a polynomial, remainder a scalar */
            status |= _pmul(regs + rp - 1, C[(stack + sp)->v_var],
                                        (stack + sp)->v_exp, temp, ctxAC);
            status |= gr_mpoly_set_scalar(temp, GR_ENTRY(Bcoeff, rtypes[rp], sz), ctxAC);
            status |= gr_mpoly_add(regs + rp - 1, regs + rp - 1, temp, ctxAC);
        }
        else if (rtypes[rp - 1] != -WORD(1) && rtypes[rp] == -WORD(1))
        {
            /* quotient a scalar, remainder a polynomial */
            status |= _pow(temp, C[(stack + sp)->v_var],
                                                (stack + sp)->v_exp, ctxAC);
            status |= gr_mpoly_mul_scalar(temp, temp, GR_ENTRY(Bcoeff, rtypes[rp - 1], sz), ctxAC);
            status |= gr_mpoly_add(regs + rp - 1, temp, regs + rp, ctxAC);
        }
        else
        {
            FLINT_ASSERT(0);    /* handled by the simple cases */
        }
        rp--;
    }
    else
    {
        /* remainder zero, quotient a polynomial */
        FLINT_ASSERT(rtypes[rp] == -WORD(1));
        status |= _pmul(regs + rp, C[(stack + sp)->v_var],
                                        (stack + sp)->v_exp, temp, ctxAC);
    }

    rtypes[rp] = -WORD(1);

HornerFormReturn:

    if (status != GR_SUCCESS)
    {
        while (sp >= 0)
        {
            fmpz_clear((stack + sp)->v_exp);
            sp--;
        }

        goto cleanup;
    }

    ret = (stack + sp)->ret;
    fmpz_clear((stack + sp)->v_exp);
    sp--;
    if (ret == 1) goto HornerForm1;
    if (ret == 2) goto HornerForm2;

    FLINT_ASSERT(rp == 0);
    FLINT_ASSERT(sp == -WORD(1));

    if (rtypes[rp] == -WORD(1))
        gr_mpoly_swap(A, regs + rp, ctxAC);
    else
        status |= gr_mpoly_set_scalar(A, GR_ENTRY(Bcoeff, rtypes[rp], sz), ctxAC);

cleanup:

    for (i = 0; i < nvars; i++)
        gr_mpoly_clear(regs + i, ctxAC);
    gr_mpoly_clear(temp, ctxAC);

    fmpz_clear(score);
    fmpz_clear(tz);
    _fmpz_vec_clear(mdegs, nvars);
    _fmpz_vec_clear(Buexp, nvars*Blen);
    flint_free(counts);
    flint_free(stack);
    flint_free(Blist);
    flint_free(rtypes);
    flint_free(regs);

    return status;
}

/* B(C): term by term on the exponents if every C_i is zero or a monomial
   (times a scalar), else Horner */
int
gr_mpoly_compose_gr_mpoly(gr_mpoly_t A, const gr_mpoly_t B,
        gr_mpoly_struct * const * C, gr_mpoly_ctx_t ctxB, gr_mpoly_ctx_t ctxAC)
{
    slong i;

    FLINT_ASSERT(A != B);

    if (B->length == 0)
        return gr_mpoly_zero(A, ctxAC);

    for (i = 0; i < GR_MPOLY_NVARS(ctxB); i++)
        if (C[i]->length > 1)
            return gr_mpoly_compose_gr_mpoly_horner(A, B, C, ctxB, ctxAC);

    return gr_mpoly_compose_gr_mpoly_geobucket(A, B, C, ctxB, ctxAC);
}

/* whether the power poly^e (length len) could not be allocated */
static int
_pow_fmpz_infeasible(slong len, const fmpz_t e)
{
    ulong limit = (ulong) (WORD_MAX) / (ulong) (2*sizeof(fmpz));
    return len >= 2 && fmpz_cmp_ui(e, limit/(ulong) len) >= 0;
}

/*
    B(C_1(t), ..., C_n(t)) as a univariate polynomial: the powers C_i^(2^j)
    for the bits j of the degree of B in x_i, and for each term the product
    of those for the bits of its exponents
*/
int
gr_mpoly_compose_gr_poly(gr_poly_t A, const gr_mpoly_t B,
                    gr_poly_struct * const * C, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong sz = cctx->sizeof_elem;
    flint_bitcnt_t bits = B->bits;
    slong i, k, N, nvars = mctx->nvars, entries, k_len, Blen = B->length;
    ulong l;
    fmpz * degrees;
    slong * offs;
    ulong * masks;
    flint_bitcnt_t * bitcounts;
    gr_poly_struct * powers;
    gr_poly_t t, t2;
    int status = GR_SUCCESS;
    TMP_INIT;

    if (Blen == 0)
        return gr_poly_zero(A, cctx);

    TMP_START;
    bitcounts = TMP_ARRAY_ALLOC(nvars, flint_bitcnt_t);
    degrees = TMP_ARRAY_ALLOC(nvars, fmpz);
    for (i = 0; i < nvars; i++)
        fmpz_init(degrees + i);
    mpoly_degrees_ffmpz(degrees, B->exps, Blen, bits, mctx);

    entries = 0;
    for (i = 0; i < nvars; i++)
    {
        if (_pow_fmpz_infeasible(C[i]->length, degrees + i))
        {
            status = GR_UNABLE;
            goto cleanup;
        }

        bitcounts[i] = fmpz_bits(degrees + i);
        entries += bitcounts[i];
    }

    offs = TMP_ARRAY_ALLOC(entries, slong);
    masks = TMP_ARRAY_ALLOC(entries, ulong);
    powers = TMP_ARRAY_ALLOC(entries, gr_poly_struct);

    N = mpoly_words_per_exp(bits, mctx);

    /* bit masks for each power of two of each variable */
    k = 0;
    for (i = 0; i < nvars; i++)
    {
        slong off, shift;

        if (bits <= FLINT_BITS)
            mpoly_gen_offset_shift_sp(&off, &shift, i, bits, mctx);
        else
        {
            off = mpoly_gen_offset_mp(i, bits, mctx);
            shift = 0;
        }

        for (l = 0; l < bitcounts[i]; l++)
        {
            if (bits <= FLINT_BITS)
            {
                offs[k] = off;
                masks[k] = UWORD(1) << (shift + l);
            }
            else
            {
                offs[k] = off + (l / FLINT_BITS);
                masks[k] = UWORD(1) << (l % FLINT_BITS);
            }
            gr_poly_init(powers + k, cctx);
            if (l == 0)
                status |= gr_poly_set(powers + k, C[i], cctx);
            else
                status |= gr_poly_mul(powers + k, powers + k - 1, powers + k - 1, cctx);
            k++;
        }
    }
    k_len = k;

    /* the sum of the terms */
    gr_poly_init(t, cctx);
    gr_poly_init(t2, cctx);
    status |= gr_poly_zero(A, cctx);
    for (i = 0; i < Blen && status == GR_SUCCESS; i++)
    {
        status |= gr_poly_set_scalar(t, GR_ENTRY(B->coeffs, i, sz), cctx);
        for (k = 0; k < k_len; k++)
        {
            if ((B->exps[N*i + offs[k]] & masks[k]) != WORD(0))
            {
                status |= gr_poly_mul(t2, t, powers + k, cctx);
                gr_poly_swap(t, t2, cctx);
            }
        }
        status |= gr_poly_add(A, A, t, cctx);
    }
    gr_poly_clear(t, cctx);
    gr_poly_clear(t2, cctx);

    for (k = 0; k < k_len; k++)
        gr_poly_clear(powers + k, cctx);

cleanup:
    for (i = 0; i < nvars; i++)
        fmpz_clear(degrees + i);
    TMP_END;

    return status;
}
