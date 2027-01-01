/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "mpoly.h"
#include "gr_poly.h"
#include "gr_mpoly.h"

/* whether A involves no variable other than x_var (exactly, the exponents
   being known) */
truth_t
gr_mpoly_is_gr_poly(const gr_mpoly_t A, slong var, gr_mpoly_ctx_t ctx)
{
    if (var < 0 || var >= GR_MPOLY_NVARS(ctx))
        return T_FALSE;

    return mpoly_is_poly(A->exps, A->length, A->bits, var, GR_MPOLY_MCTX(ctx)) ? T_TRUE : T_FALSE;
}

/* B = A as a polynomial in x_var over the coefficient ring; GR_DOMAIN if A
   involves another variable, GR_UNABLE if its degree does not fit a slong */
int
gr_mpoly_get_gr_poly(gr_poly_t B, const gr_mpoly_t A, slong var,
                                                    gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, N, off, shift, sz = cctx->sizeof_elem;
    slong Blen;
    ulong mask;
    int status = GR_SUCCESS;

    if (gr_mpoly_is_gr_poly(A, var, ctx) != T_TRUE)
        return GR_DOMAIN;

    if (A->length == 0)
        return gr_poly_zero(B, cctx);

    if (A->bits > FLINT_BITS)
    {
        fmpz_t e;
        int fits;

        fmpz_init(e);
        gr_mpoly_degree_fmpz(e, A, var, ctx);
        fits = fmpz_fits_si(e);
        fmpz_clear(e);
        if (!fits)
            return GR_UNABLE;

        N = mpoly_words_per_exp(A->bits, mctx);
        status = gr_poly_zero(B, cctx);
        for (i = 0; i < A->length && status == GR_SUCCESS; i++)
            status |= gr_poly_set_coeff_scalar(B,
                    mpoly_get_monomial_var_exp_si(A->exps + N*i, var, A->bits, mctx),
                    GR_ENTRY(A->coeffs, i, sz), cctx);
        return status;
    }

    N = mpoly_words_per_exp_sp(A->bits, mctx);
    mpoly_gen_offset_shift_sp(&off, &shift, var, A->bits, mctx);
    mask = (-UWORD(1)) >> (FLINT_BITS - A->bits);

    /* the terms come in decreasing degree in x_var */
    Blen = ((A->exps[off] >> shift) & mask) + 1;
    for (i = 1; i < A->length; i++)
        Blen = FLINT_MAX(Blen, (slong) ((A->exps[N*i + off] >> shift) & mask) + 1);

    gr_poly_fit_length(B, Blen, cctx);
    status |= _gr_vec_zero(B->coeffs, Blen, cctx);
    for (i = 0; i < A->length; i++)
    {
        slong k = (A->exps[N*i + off] >> shift) & mask;
        status |= gr_set(GR_ENTRY(B->coeffs, k, sz), GR_ENTRY(A->coeffs, i, sz), cctx);
    }
    _gr_poly_set_length(B, Blen, cctx);
    _gr_poly_normalise(B, cctx);

    return status;
}

/* A = B(x_var) */
int
gr_mpoly_set_gr_poly(gr_mpoly_t A, const gr_poly_t B, slong var,
                                                    gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong nvars = GR_MPOLY_NVARS(ctx), i, sz = cctx->sizeof_elem;
    ulong * exp;
    int status = GR_SUCCESS;

    if (var < 0 || var >= nvars)
        return GR_DOMAIN;

    exp = flint_calloc(nvars, sizeof(ulong));
    status |= gr_mpoly_zero(A, ctx);
    for (i = B->length - 1; i >= 0 && status == GR_SUCCESS; i--)
    {
        gr_srcptr c = GR_ENTRY(B->coeffs, i, sz);
        truth_t z = gr_is_zero(c, cctx);
        if (z == T_TRUE)
            continue;
        exp[var] = i;
        status |= gr_mpoly_push_term_scalar_ui(A, c, exp, ctx);
    }
    flint_free(exp);

    /* the terms were pushed in decreasing degree, which is the order in
       every monomial ordering for a single variable */
    if (status == GR_SUCCESS && gr_mpoly_is_canonical(A, ctx) != T_TRUE)
    {
        gr_mpoly_sort_terms(A, ctx);
        status |= gr_mpoly_combine_like_terms(A, ctx);
    }

    return status;
}
