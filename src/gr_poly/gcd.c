/*
    Copyright (C) 2011 William Hart
    Copyright (C) 2012 Andres Goens
    Copyright (C) 2013 Mike Hansen
    Copyright (C) 2020, 2025 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "gr_poly.h"

/* todo: tuning (these match _gr_poly_resultant) */
#define GR_POLY_GCD_HGCD_CUTOFF 200
#define GR_POLY_GCD_HGCD_INNER_CUTOFF 100

/* assumes lenA >= lenB >= 1, and both A and B have nonzero leading
   coefficient */
/* over K = Frac(R): the gcd over R of the numerators (the caller makes
   it canonical); assumes lenA >= lenB >= 1 */
int
_gr_poly_gcd_clear_den(gr_ptr G, slong * lenG, gr_srcptr A, slong lenA, gr_srcptr B, slong lenB, gr_ctx_t ctx)
{
    gr_ctx_struct * R = gr_ctx_fraction_domain(ctx);
    gr_ptr a, b, g, d, one;
    slong i, len, szR, sz = ctx->sizeof_elem;
    int status;

    if (R == NULL)
        return GR_UNABLE;

    szR = R->sizeof_elem;
    a = gr_heap_init_vec(lenA, R);
    b = gr_heap_init_vec(lenB, R);
    g = gr_heap_init_vec(lenB, R);
    GR_TMP_INIT2(d, one, R);

    status = _gr_vec_get_fraction_common(a, d, A, lenA, ctx);
    status |= _gr_vec_get_fraction_common(b, d, B, lenB, ctx);
    status |= gr_one(one, R);
    if (status == GR_SUCCESS)
        status = _gr_poly_gcd(g, &len, a, lenA, b, lenB, R);
    if (status == GR_SUCCESS)
    {
        for (i = 0; i < len && status == GR_SUCCESS; i++)
            status |= gr_set_fraction(GR_ENTRY(G, i, sz), GR_ENTRY(g, i, szR), one, ctx);
        *lenG = len;
    }

    GR_TMP_CLEAR2(d, one, R);
    gr_heap_clear_vec(a, lenA, R);
    gr_heap_clear_vec(b, lenB, R);
    gr_heap_clear_vec(g, lenB, R);
    return status;
}

int
_gr_poly_gcd_generic(gr_ptr G, slong * lenG, gr_srcptr A, slong lenA, gr_srcptr B, slong lenB, gr_ctx_t ctx)
{
    /* (also for rings pretending to be fields: the algorithms propagate
       the failure to invert a zero divisor) */
    /* over a fraction field without a gcd method of its own, the gcd over
       the domain of the numerators (measured over Frac(Z[x]): 2 times
       faster in degree 1, 27 times in degree 9) */
    if (gr_ctx_fraction_domain(ctx) != NULL &&
        _gr_poly_gcd_clear_den(G, lenG, A, lenA, B, lenB, ctx) == GR_SUCCESS)
        return GR_SUCCESS;

    if (gr_ctx_is_pretend_field(ctx) == T_TRUE)
    {
        /* Over finite fields, the half-gcd algorithm is used above a
           cutoff (as in _gr_poly_resultant; tuning is ring-dependent and
           rings should overload this method to use their own cutoffs).
           Over other fields it is not used by default: coefficient
           growth (exact fields) or numerical stability (approximate
           fields) may make the Euclidean algorithm preferable. */
        if (FLINT_MIN(lenA, lenB) >= GR_POLY_GCD_HGCD_CUTOFF && gr_ctx_is_finite(ctx) == T_TRUE)
            return _gr_poly_gcd_hgcd(G, lenG, A, lenA, B, lenB, GR_POLY_GCD_HGCD_INNER_CUTOFF, GR_POLY_GCD_HGCD_CUTOFF, ctx);
        else
            return _gr_poly_gcd_euclidean(G, lenG, A, lenA, B, lenB, ctx);
    }
    else if (gr_ctx_is_unique_factorization_domain(ctx) == T_TRUE)
    {
        return _gr_poly_gcd_subresultant(G, lenG, A, lenA, B, lenB, ctx);
    }
    else
    {
        *lenG = 0;
        return GR_UNABLE;
    }
}

int
gr_poly_gcd_wrapper(gr_method_poly_gcd_op gcd_impl, int canonicalise_unit, gr_poly_t G, const gr_poly_t A,
                        const gr_poly_t B, gr_ctx_t ctx)
{
    slong lenA = A->length, lenB = B->length, lenG;
    slong sz = ctx->sizeof_elem;
    gr_ptr g;
    int status;

    if (A->length == 0 && B->length == 0)
        return gr_poly_zero(G, ctx);

    if (A->length == 0)
        return canonicalise_unit ? gr_poly_canonical_associate(G, NULL, B, ctx) : gr_set(G, B, ctx);

    if (B->length == 0)
        return canonicalise_unit ? gr_poly_canonical_associate(G, NULL, A, ctx) : gr_set(G, A, ctx);

    if (A->length < B->length)
        return gr_poly_gcd_wrapper(gcd_impl, canonicalise_unit, G, B, A, ctx);

    if (gr_is_zero(GR_ENTRY(A->coeffs, A->length - 1, sz), ctx) != T_FALSE ||
        gr_is_zero(GR_ENTRY(B->coeffs, B->length - 1, sz), ctx) != T_FALSE)
    {
        return GR_UNABLE;
    }

    /* lenA >= lenB >= 1 */
    if (G == A || G == B)
    {
        g = flint_malloc(FLINT_MIN(lenA, lenB) * sz);
        _gr_vec_init(g, FLINT_MIN(lenA, lenB), ctx);
    }
    else
    {
        gr_poly_fit_length(G, FLINT_MIN(lenA, lenB), ctx);
        g = G->coeffs;
    }

    status = gcd_impl(g, &lenG, A->coeffs, lenA, B->coeffs, lenB, ctx);

    if (G == A || G == B)
    {
        _gr_vec_clear(G->coeffs, G->alloc, ctx);
        flint_free(G->coeffs);
        G->coeffs = g;
        G->alloc = FLINT_MIN(lenA, lenB);
        G->length = FLINT_MIN(lenA, lenB);
    }
    _gr_poly_set_length(G, lenG, ctx);

    if (status == GR_SUCCESS && lenG != 0 && canonicalise_unit)
    {
        status = gr_poly_canonical_associate(G, NULL, G, ctx);
    }

    return status;
}


int
gr_poly_gcd(gr_poly_t G, const gr_poly_t A,
                        const gr_poly_t B, gr_ctx_t ctx)
{
    return gr_poly_gcd_wrapper((gr_method_poly_gcd_op) _gr_poly_gcd, 1, G, A, B, ctx);
}

