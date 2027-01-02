/*
    Copyright (C) 2020 Daniel Schultz
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "mpoly.h"
#include "gr_vec.h"
#include "gr_mpoly.h"

int
gr_mpoly_deflate(gr_mpoly_t A, const gr_mpoly_t B, const fmpz * shift,
    const fmpz * stride, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    flint_bitcnt_t bits = B->bits;
    slong NA = mpoly_words_per_exp(bits, mctx);
    int status = GR_SUCCESS;

    if (B->length == 0)
        return gr_mpoly_zero(A, ctx);

    if (A == B)
    {
        slong new_alloc = NA * A->length;
        ulong * texps = flint_malloc(new_alloc * sizeof(ulong));
        mpoly_monomials_deflate(texps, bits, B->exps, B->bits, B->length, shift, stride, mctx);
        flint_free(A->exps);
        A->exps = texps;
        A->bits = bits;
        A->exps_alloc = new_alloc;
    }
    else
    {
        gr_mpoly_fit_length_reset_bits(A, B->length, bits, ctx);
        status |= _gr_vec_set(A->coeffs, B->coeffs, B->length, GR_MPOLY_CCTX(ctx));
        mpoly_monomials_deflate(A->exps, bits, B->exps, B->bits, B->length, shift, stride, mctx);
        _gr_mpoly_set_length(A, B->length, ctx);
    }

    if (mctx->ord != ORD_LEX)
        gr_mpoly_sort_terms(A, ctx);

    return status;
}

int
gr_mpoly_inflate(gr_mpoly_t A, const gr_mpoly_t B, const fmpz * shift,
    const fmpz * stride, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    int have_zero_stride;
    slong j;
    slong Abits;
    slong nvars = mctx->nvars;
    fmpz * exps;
    int status = GR_SUCCESS;
    TMP_INIT;

    if (B->length == 0)
        return gr_mpoly_zero(A, ctx);

    TMP_START;
    exps = TMP_ALLOC(nvars * sizeof(fmpz));
    for (j = 0; j < nvars; j++)
        fmpz_init(exps + j);

    /* quick and safe bound on bits required */
    mpoly_degrees_ffmpz(exps, B->exps, B->length, B->bits, mctx);
    have_zero_stride = 0;
    for (j = 0; j < nvars; j++)
    {
        have_zero_stride |= fmpz_is_zero(stride + j);
        fmpz_mul(exps + j, exps + j, stride + j);
        fmpz_add(exps + j, exps + j, shift + j);
    }
    Abits = mpoly_exp_bits_required_ffmpz(exps, mctx);
    Abits = mpoly_fix_bits(Abits, mctx);

    for (j = 0; j < nvars; j++)
        fmpz_clear(exps + j);
    TMP_END;

    if (A == B)
    {
        slong NA = mpoly_words_per_exp(Abits, mctx);
        slong exps_alloc = NA * B->length;
        ulong * texps = flint_malloc(exps_alloc * sizeof(ulong));
        mpoly_monomials_inflate(texps, Abits, B->exps, B->bits, B->length, shift, stride, mctx);
        flint_free(A->exps);
        A->exps = texps;
        A->bits = Abits;
        A->exps_alloc = exps_alloc;
    }
    else
    {
        gr_mpoly_fit_length_reset_bits(A, B->length, Abits, ctx);
        status |= _gr_vec_set(A->coeffs, B->coeffs, B->length, GR_MPOLY_CCTX(ctx));
        mpoly_monomials_inflate(A->exps, Abits, B->exps, B->bits, B->length, shift, stride, mctx);
        _gr_mpoly_set_length(A, B->length, ctx);
    }

    if (have_zero_stride || mctx->ord != ORD_LEX)
    {
        gr_mpoly_sort_terms(A, ctx);
        if (have_zero_stride)
            status |= gr_mpoly_combine_like_terms(A, ctx);
    }

    return status;
}

/* The monomial of highest degree dividing every term of A, times c;
   M and A may alias, c must not be a coefficient of M. */
static int
_gr_mpoly_monomial_content_times(gr_mpoly_t M, const gr_mpoly_t A, gr_srcptr c, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    flint_bitcnt_t Abits = A->bits;
    fmpz * minAfields, * min_degs;
    slong i, n = mctx->nfields + mctx->nvars;
    int status;
    TMP_INIT;

    TMP_START;

    /* single-word fields: the minimum of the packed monomials, unpacked
       (the total degree field of a degree ordering is recomputed) */
    if (Abits <= FLINT_BITS)
    {
        slong N = mpoly_words_per_exp_sp(Abits, mctx);
        ulong mask = mpoly_overflow_mask_sp(Abits);
        ulong * mn = TMP_ALLOC((N + mctx->nvars) * sizeof(ulong));
        ulong * ev = mn + N;

        /* from the last (smallest) monomial, which is often the minimum;
           stopping once the minimum is 1 */
        mpoly_monomial_set(mn, A->exps + N * (A->length - 1), N);
        for (i = 0; i < A->length - 1; i++)
        {
            if ((i & 7) == 0 && mpoly_monomial_is_zero(mn, N))
                break;
            mpoly_monomial_min(mn, mn, A->exps + N * i, Abits, N, mask);
        }
        mpoly_get_monomial_ui(ev, mn, Abits, mctx);

        gr_mpoly_fit_length_reset_bits(M, 1, Abits, ctx);
        mpoly_set_monomial_ui(M->exps, ev, Abits, mctx);
        if (c == NULL)
            status = gr_one(M->coeffs, GR_MPOLY_CCTX(ctx));
        else
            status = gr_set(M->coeffs, c, GR_MPOLY_CCTX(ctx));
        _gr_mpoly_set_length(M, gr_is_zero(M->coeffs, GR_MPOLY_CCTX(ctx)) != T_TRUE, ctx);
        TMP_END;
        return status;
    }

    /* the field-wise minimum, unpacked to the minimum exponents */
    minAfields = TMP_ALLOC(n * sizeof(fmpz));
    min_degs = minAfields + mctx->nfields;
    for (i = 0; i < n; i++)
        fmpz_init(minAfields + i);
    mpoly_min_fields_fmpz(minAfields, A->exps, A->length, Abits, mctx);
    mpoly_get_monomial_ffmpz_unpacked_ffmpz(min_degs, minAfields, mctx);

    gr_mpoly_fit_length_reset_bits(M, 1, Abits, ctx);
    mpoly_set_monomial_ffmpz(M->exps, min_degs, Abits, mctx);
    if (c == NULL)
        status = gr_one(M->coeffs, GR_MPOLY_CCTX(ctx));
    else
        status = gr_set(M->coeffs, c, GR_MPOLY_CCTX(ctx));
    /* (one is zero in the zero ring) */
    _gr_mpoly_set_length(M, gr_is_zero(M->coeffs, GR_MPOLY_CCTX(ctx)) != T_TRUE, ctx);

    for (i = 0; i < n; i++)
        fmpz_clear(minAfields + i);
    TMP_END;

    return status;
}

int
gr_mpoly_monomial_content(gr_mpoly_t M, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    if (A->length == 0)
        return gr_mpoly_zero(M, ctx);

    return _gr_mpoly_monomial_content_times(M, A, NULL, ctx);
}

int
gr_mpoly_term_content(gr_mpoly_t M, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    gr_ptr c;
    int status;

    if (A->length == 0)
        return gr_mpoly_zero(M, ctx);

    /* over a field, the canonical gcd of nonzero coefficients is one */
    if (gr_ctx_is_field(cctx) == T_TRUE)
        return _gr_mpoly_monomial_content_times(M, A, NULL, ctx);

    GR_TMP_INIT(c, cctx);
    status = _gr_vec_content(c, A->coeffs, A->length, cctx);
    if (status == GR_SUCCESS)
        status = _gr_mpoly_monomial_content_times(M, A, c, ctx);
    GR_TMP_CLEAR(c, cctx);

    return status;
}

void
gr_mpoly_deflation(fmpz * shift, fmpz * stride, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    mpoly_monomials_deflation(shift, stride, A->exps, A->bits, A->length, GR_MPOLY_MCTX(ctx));
}
