/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "mpoly.h"
#include "gr_mpoly.h"

static void
_check_index(slong i, slong len, const char * fn)
{
    if ((ulong) i >= (ulong) len)
        flint_throw(FLINT_ERROR, "%s: index out of range", fn);
}

/* term i of A as a polynomial, or with monomial set its monomial with
   coefficient one */
static int
_gr_mpoly_get_term(gr_mpoly_t M, const gr_mpoly_t A, slong i, int monomial, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    flint_bitcnt_t bits = A->bits;
    slong N = mpoly_words_per_exp(bits, GR_MPOLY_MCTX(ctx));
    int status;

    if (M == A)
    {
        gr_mpoly_t T;
        gr_mpoly_init(T, ctx);
        status = _gr_mpoly_get_term(T, A, i, monomial, ctx);
        gr_mpoly_swap(M, T, ctx);
        gr_mpoly_clear(T, ctx);
        return status;
    }

    gr_mpoly_fit_length_reset_bits(M, 1, bits, ctx);
    mpoly_monomial_set(M->exps, A->exps + N * i, N);
    if (monomial)
        status = gr_one(M->coeffs, cctx);
    else
        status = gr_set(M->coeffs, GR_ENTRY(A->coeffs, i, cctx->sizeof_elem), cctx);
    /* (one is zero in the zero ring) */
    _gr_mpoly_set_length(M, gr_is_zero(M->coeffs, cctx) != T_TRUE, ctx);
    return status;
}

int
gr_mpoly_get_term(gr_mpoly_t M, const gr_mpoly_t A, slong i, gr_mpoly_ctx_t ctx)
{
    _check_index(i, A->length, "gr_mpoly_get_term");
    return _gr_mpoly_get_term(M, A, i, 0, ctx);
}

int
gr_mpoly_get_term_monomial(gr_mpoly_t M, const gr_mpoly_t A, slong i, gr_mpoly_ctx_t ctx)
{
    _check_index(i, A->length, "gr_mpoly_get_term_monomial");
    return _gr_mpoly_get_term(M, A, i, 1, ctx);
}

void
gr_mpoly_set_term_exp_ui(gr_mpoly_t A, slong i, const ulong * exp, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    flint_bitcnt_t bits;

    _check_index(i, A->length, "gr_mpoly_set_term_exp_ui");
    bits = mpoly_fix_bits(mpoly_exp_bits_required_ui(exp, mctx), mctx);
    gr_mpoly_fit_length_fit_bits(A, A->length, bits, ctx);
    mpoly_set_monomial_ui(A->exps + mpoly_words_per_exp(A->bits, mctx) * i, exp, A->bits, mctx);
}

void
gr_mpoly_set_term_exp_fmpz(gr_mpoly_t A, slong i, fmpz * const * exp, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    flint_bitcnt_t bits;

    _check_index(i, A->length, "gr_mpoly_set_term_exp_fmpz");
    bits = mpoly_fix_bits(mpoly_exp_bits_required_pfmpz(exp, mctx), mctx);
    gr_mpoly_fit_length_fit_bits(A, A->length, bits, ctx);
    mpoly_set_monomial_pfmpz(A->exps + mpoly_words_per_exp(A->bits, mctx) * i, exp, A->bits, mctx);
}
