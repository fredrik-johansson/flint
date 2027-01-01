/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Polynomial rings built recursively from gr_poly and gr_mpoly rings
    (R = K[y][x], K[y, z][x, w], ...): the elements as polynomials over the
    ground ring K in all the variables, the outer ones first (most
    significant in lex order), so that GCDs and factorizations are computed
    by the multivariate algorithms over K. The units of R are those of K,
    so the factorizations are the same; the results are made canonical in
    R afterwards (their leading coefficients in the orderings of R).
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "mpoly.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_generic.h"
#include "gr_mpoly.h"

static int
_is_nested(gr_ctx_t R)
{
    return R->which_ring == GR_CTX_GR_POLY || R->which_ring == GR_CTX_GR_MPOLY;
}

slong
_gr_ctx_nested_poly_nvars(gr_ctx_struct ** ground, gr_ctx_t R)
{
    slong n = 0;

    while (1)
    {
        if (R->which_ring == GR_CTX_GR_POLY)
        {
            n += 1;
            R = POLYNOMIAL_ELEM_CTX(R);
        }
        else if (R->which_ring == GR_CTX_GR_MPOLY)
        {
            n += GR_MPOLY_NVARS(R);
            R = GR_MPOLY_CCTX(R);
        }
        else
        {
            break;
        }
    }

    if (ground != NULL)
        *ground = R;

    return n;
}

/* appends to B the terms of x in R (the variables of R from offset on,
   exp[0 .. offset) set by the caller) */
static int
_to_flat(gr_mpoly_t B, gr_srcptr x, gr_ctx_t R, slong offset, ulong * exp,
                                                        gr_mpoly_ctx_t fctx)
{
    int status = GR_SUCCESS;
    slong i;

    if (R->which_ring == GR_CTX_GR_POLY)
    {
        const gr_poly_struct * p = x;
        gr_ctx_struct * C = POLYNOMIAL_ELEM_CTX(R);
        slong sz = C->sizeof_elem;

        for (i = p->length - 1; i >= 0 && status == GR_SUCCESS; i--)
        {
            gr_srcptr c = GR_ENTRY(p->coeffs, i, sz);
            if (gr_is_zero(c, C) == T_TRUE)
                continue;
            exp[offset] = i;
            status |= _to_flat(B, c, C, offset + 1, exp, fctx);
        }
    }
    else if (R->which_ring == GR_CTX_GR_MPOLY)
    {
        const gr_mpoly_struct * p = x;
        gr_ctx_struct * C = GR_MPOLY_CCTX(R);
        slong sz = C->sizeof_elem, n = GR_MPOLY_NVARS(R);

        if (p->bits > FLINT_BITS)
            return GR_UNABLE;

        for (i = 0; i < p->length && status == GR_SUCCESS; i++)
        {
            gr_mpoly_get_term_exp_ui(exp + offset, p, i, R);
            status |= _to_flat(B, GR_ENTRY(p->coeffs, i, sz), C, offset + n, exp, fctx);
        }
    }
    else
    {
        status |= gr_mpoly_push_term_scalar_ui(B, x, exp, fctx);
    }

    return status;
}

int
_gr_nested_get_flat(gr_mpoly_t B, gr_srcptr x, gr_ctx_t R, gr_mpoly_ctx_t fctx)
{
    ulong * exp;
    int status;

    exp = flint_calloc(FLINT_MAX(GR_MPOLY_NVARS(fctx), 1), sizeof(ulong));
    status = gr_mpoly_zero(B, fctx);
    status |= _to_flat(B, x, R, 0, exp, fctx);
    gr_mpoly_sort_terms(B, fctx);
    flint_free(exp);

    return status;
}

/* x in R from the terms lo .. hi - 1 of the flat B (in lex order, with
   the exponents E, n per term), which agree in the variables before
   offset */
static int
_from_flat(gr_ptr x, gr_ctx_t R, const gr_mpoly_t B, const ulong * E,
        slong n, slong lo, slong hi, slong offset, gr_mpoly_ctx_t fctx)
{
    int status = GR_SUCCESS;
    slong i, j, k;

    if (R->which_ring == GR_CTX_GR_POLY)
    {
        gr_poly_struct * p = x;
        gr_ctx_struct * C = POLYNOMIAL_ELEM_CTX(R);
        slong sz = C->sizeof_elem, len;

        if (lo >= hi)
            return gr_poly_zero(p, C);

        len = E[n * lo + offset] + 1;
        gr_poly_fit_length(p, len, C);
        status |= _gr_vec_zero(p->coeffs, len, C);
        _gr_poly_set_length(p, len, C);

        for (j = lo; j < hi && status == GR_SUCCESS; j = k)
        {
            ulong e = E[n * j + offset];
            for (k = j + 1; k < hi && E[n * k + offset] == e; k++)
                ;
            status |= _from_flat(GR_ENTRY(p->coeffs, e, sz), C, B, E, n, j, k,
                                                        offset + 1, fctx);
        }

        _gr_poly_normalise(p, C);
    }
    else if (R->which_ring == GR_CTX_GR_MPOLY)
    {
        gr_mpoly_struct * p = x;
        gr_ctx_struct * C = GR_MPOLY_CCTX(R);
        slong sz = C->sizeof_elem, m = GR_MPOLY_NVARS(R);

        status |= gr_mpoly_zero(p, R);

        for (j = lo; j < hi && status == GR_SUCCESS; j = k)
        {
            for (k = j + 1; k < hi; k++)
            {
                for (i = 0; i < m; i++)
                    if (E[n * k + offset + i] != E[n * j + offset + i])
                        break;
                if (i < m)
                    break;
            }

            _gr_mpoly_push_exp_ui(p, E + n * j + offset, R);
            status |= _from_flat(GR_ENTRY(p->coeffs, p->length - 1, sz), C,
                                    B, E, n, j, k, offset + m, fctx);
        }

        gr_mpoly_sort_terms(p, R);
    }
    else
    {
        if (lo >= hi)
            status |= gr_zero(x, R);
        else
            status |= gr_set(x, GR_ENTRY(B->coeffs, lo, R->sizeof_elem), R);
    }

    return status;
}

int
_gr_nested_set_flat(gr_ptr x, gr_ctx_t R, const gr_mpoly_t B, gr_mpoly_ctx_t fctx)
{
    slong i, n = GR_MPOLY_NVARS(fctx);
    ulong * E;
    int status;

    E = flint_malloc(FLINT_MAX(n * B->length, 1) * sizeof(ulong));
    if (B->bits <= FLINT_BITS)
    {
        for (i = 0; i < B->length; i++)
            gr_mpoly_get_term_exp_ui(E + n * i, B, i, fctx);
        status = _from_flat(x, R, B, E, n, 0, B->length, 0, fctx);
    }
    else
    {
        status = GR_UNABLE;
    }
    flint_free(E);

    return status;
}

/* the flat ring of R, over its ground ring */
static void
_flat_ctx_init(gr_mpoly_ctx_t fctx, gr_ctx_t R)
{
    gr_ctx_struct * K;
    slong n = _gr_ctx_nested_poly_nvars(&K, R);
    gr_mpoly_ctx_init(fctx, K, n, ORD_LEX);
}

/* the element of the ground ring of R which is the constant x of R (a unit) */
static int
_get_constant(gr_ptr c, gr_srcptr x, gr_ctx_t R, gr_mpoly_ctx_t fctx)
{
    gr_mpoly_t T;
    int status;

    gr_mpoly_init(T, fctx);
    status = _gr_nested_get_flat(T, x, R, fctx);
    if (status == GR_SUCCESS)
    {
        if (T->length == 1 && mpoly_monomial_is_zero(T->exps,
                        mpoly_words_per_exp(T->bits, GR_MPOLY_MCTX(fctx))))
            status = gr_set(c, T->coeffs, GR_MPOLY_CCTX(fctx));
        else if (T->length == 0)
            status = gr_zero(c, GR_MPOLY_CCTX(fctx));
        else
            status = GR_UNABLE;
    }
    gr_mpoly_clear(T, fctx);

    return status;
}

/* x = the constant c of R */
static int
_set_constant(gr_ptr x, gr_srcptr c, gr_ctx_t R, gr_mpoly_ctx_t fctx)
{
    gr_mpoly_t T;
    int status;

    gr_mpoly_init(T, fctx);
    status = gr_mpoly_set_scalar(T, c, fctx);
    status |= _gr_nested_set_flat(x, R, T, fctx);
    gr_mpoly_clear(T, fctx);

    return status;
}

/*
    The factorization of x in the (nested) polynomial ring R: c an element
    of the ground ring, the factors elements of R, made canonical in R.
*/
static int
_factor_nested(gr_ptr c, gr_ptr fac, slong * nfac, fmpz_vec_t exp,
                            gr_srcptr x, int flags, gr_ctx_t R)
{
    gr_mpoly_ctx_t fctx;
    gr_ctx_struct * K;
    gr_mpoly_t B;
    gr_mpoly_vec_t ffac;
    gr_ptr u, v, w;
    slong i, sz = R->sizeof_elem;
    int status;

    _flat_ctx_init(fctx, R);
    K = GR_MPOLY_CCTX(fctx);
    gr_mpoly_init(B, fctx);
    gr_mpoly_vec_init(ffac, 0, fctx);
    u = gr_heap_init(R);
    v = gr_heap_init(K);
    w = gr_heap_init(K);

    status = _gr_nested_get_flat(B, x, R, fctx);
    if (status == GR_SUCCESS)
        status = gr_mpoly_factor(c, ffac, exp, B, flags, fctx);

    if (status == GR_SUCCESS)
    {
        gr_vec_struct * F = fac;
        gr_vec_set_length(F, ffac->length, R);

        for (i = 0; i < ffac->length && status == GR_SUCCESS; i++)
        {
            gr_ptr f = GR_ENTRY(F->entries, i, sz);

            status |= _gr_nested_set_flat(f, R, ffac->entries + i, fctx);
            /* f u canonical in R, c / u^e */
            status |= gr_canonical_associate(f, u, f, R);
            status |= _get_constant(v, u, R, fctx);
            status |= gr_pow_fmpz(w, v, exp->entries + i, K);
            status |= gr_div(c, c, w, K);
        }

        *nfac = ffac->length;
    }

    gr_heap_clear(u, R);
    gr_heap_clear(v, K);
    gr_heap_clear(w, K);
    gr_mpoly_vec_clear(ffac, fctx);
    gr_mpoly_clear(B, fctx);
    gr_mpoly_ctx_clear(fctx);

    return status;
}

int
gr_mpoly_factor_nested(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp,
        const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_ctx_t fctx;
    gr_ptr cK;
    slong n;
    int status;

    if (!_is_nested(GR_MPOLY_CCTX(ctx)))
        return gr_mpoly_factor_generic(c, fac, exp, A, flags, ctx);

    _flat_ctx_init(fctx, ctx);
    cK = gr_heap_init(GR_MPOLY_CCTX(fctx));

    status = _factor_nested(cK, (gr_vec_struct *) fac, &n, exp, A, flags, ctx);
    if (status == GR_SUCCESS)
    {
        fac->length = n;
        status = _set_constant(c, cK, GR_MPOLY_CCTX(ctx), fctx);
    }

    gr_heap_clear(cK, GR_MPOLY_CCTX(fctx));
    gr_mpoly_ctx_clear(fctx);

    return status;
}

int
_gr_poly_factor_nested(gr_ptr c, gr_vec_t fac, fmpz_vec_t exp,
        gr_srcptr pol, int flags, gr_ctx_t cctx)
{
    gr_ctx_t Pol;
    gr_mpoly_ctx_t fctx;
    gr_ptr cK;
    slong n;
    int status;

    if (!_is_nested(cctx))
        return gr_generic_poly_factor(c, fac, exp, pol, flags, cctx);

    if (((const gr_poly_struct *) pol)->length == 0)
        return GR_DOMAIN;

    gr_ctx_init_gr_poly(Pol, cctx);
    _flat_ctx_init(fctx, Pol);
    cK = gr_heap_init(GR_MPOLY_CCTX(fctx));

    status = _factor_nested(cK, fac, &n, exp, pol, flags, Pol);
    if (status == GR_SUCCESS)
        status = _set_constant(c, cK, Pol, fctx);

    gr_heap_clear(cK, GR_MPOLY_CCTX(fctx));
    gr_mpoly_ctx_clear(fctx);
    gr_ctx_clear(Pol);

    return status;
}

int
gr_mpoly_factor_method(gr_mpoly_t c, gr_vec_t fac, fmpz_vec_t exp,
        const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx)
{
    gr_ptr t;
    int status;

    t = gr_heap_init(GR_MPOLY_CCTX(ctx));
    status = gr_mpoly_factor(t, (gr_mpoly_vec_struct *) fac, exp, A, flags, ctx);
    if (status == GR_SUCCESS)
        status = gr_mpoly_set_scalar(c, t, ctx);
    gr_heap_clear(t, GR_MPOLY_CCTX(ctx));

    return status;
}

int
gr_mpoly_gcd_cofactors_nested(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_ctx_t fctx;
    gr_ctx_struct * K;
    gr_mpoly_t FA, FB, FG, FAbar, FBbar;
    gr_ptr u, v;
    int status;

    if (!_is_nested(GR_MPOLY_CCTX(ctx)))
        return gr_mpoly_gcd_cofactors_generic(G, Abar, Bbar, A, B, ctx);

    _flat_ctx_init(fctx, ctx);
    K = GR_MPOLY_CCTX(fctx);
    gr_mpoly_init(FA, fctx);
    gr_mpoly_init(FB, fctx);
    gr_mpoly_init(FG, fctx);
    gr_mpoly_init(FAbar, fctx);
    gr_mpoly_init(FBbar, fctx);
    u = gr_heap_init(ctx);
    v = gr_heap_init(K);

    status = _gr_nested_get_flat(FA, A, ctx, fctx);
    status |= _gr_nested_get_flat(FB, B, ctx, fctx);

    if (status == GR_SUCCESS)
        status = gr_mpoly_gcd_cofactors(FG, (Abar != NULL) ? FAbar : NULL,
                                (Bbar != NULL) ? FBbar : NULL, FA, FB, fctx);

    if (status == GR_SUCCESS)
    {
        /* G canonical in the ring of ctx, G = u G_flat */
        status |= _gr_nested_set_flat(G, ctx, FG, fctx);
        status |= gr_mpoly_canonical_associate(G, u, G, ctx);
        status |= _get_constant(v, u, ctx, fctx);
        if (Abar != NULL || Bbar != NULL)
            status |= gr_inv(v, v, K);
        if (Abar != NULL)
        {
            status |= gr_mpoly_mul_scalar(FAbar, FAbar, v, fctx);
            status |= _gr_nested_set_flat(Abar, ctx, FAbar, fctx);
        }
        if (Bbar != NULL)
        {
            status |= gr_mpoly_mul_scalar(FBbar, FBbar, v, fctx);
            status |= _gr_nested_set_flat(Bbar, ctx, FBbar, fctx);
        }
    }

    gr_heap_clear(u, ctx);
    gr_heap_clear(v, K);
    gr_mpoly_clear(FA, fctx);
    gr_mpoly_clear(FB, fctx);
    gr_mpoly_clear(FG, fctx);
    gr_mpoly_clear(FAbar, fctx);
    gr_mpoly_clear(FBbar, fctx);
    gr_mpoly_ctx_clear(fctx);

    return status;
}

int
_gr_poly_gcd_nested(gr_ptr G, slong * lenG, gr_srcptr A, slong lenA,
                        gr_srcptr B, slong lenB, gr_ctx_t cctx)
{
    gr_ctx_t Pol;
    gr_mpoly_ctx_t fctx;
    gr_mpoly_t FA, FB, FG;
    gr_poly_t a, b, g;
    int status;

    if (!_is_nested(cctx))
        return _gr_poly_gcd_generic(G, lenG, A, lenA, B, lenB, cctx);

    gr_ctx_init_gr_poly(Pol, cctx);
    _flat_ctx_init(fctx, Pol);
    gr_mpoly_init(FA, fctx);
    gr_mpoly_init(FB, fctx);
    gr_mpoly_init(FG, fctx);
    gr_poly_init(g, cctx);

    /* shallow polynomials on the input vectors */
    a->coeffs = (gr_ptr) A;
    a->length = lenA;
    a->alloc = lenA;
    b->coeffs = (gr_ptr) B;
    b->length = lenB;
    b->alloc = lenB;

    status = _gr_nested_get_flat(FA, a, Pol, fctx);
    status |= _gr_nested_get_flat(FB, b, Pol, fctx);
    if (status == GR_SUCCESS)
        status = gr_mpoly_gcd(FG, FA, FB, fctx);
    if (status == GR_SUCCESS)
        status = _gr_nested_set_flat(g, Pol, FG, fctx);

    if (status == GR_SUCCESS && g->length <= FLINT_MIN(lenA, lenB))
    {
        _gr_vec_swap(G, g->coeffs, g->length, cctx);
        *lenG = g->length;
        /* g now holds the old entries of G */
        g->length = 0;
    }
    else
    {
        /* the generic algorithm where the flat one does not apply */
        status = _gr_poly_gcd_generic(G, lenG, A, lenA, B, lenB, cctx);
    }

    gr_poly_clear(g, cctx);
    gr_mpoly_clear(FA, fctx);
    gr_mpoly_clear(FB, fctx);
    gr_mpoly_clear(FG, fctx);
    gr_mpoly_ctx_clear(fctx);
    gr_ctx_clear(Pol);

    return status;
}
