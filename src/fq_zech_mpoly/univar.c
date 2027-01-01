/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "fq_zech.h"
#include "mpoly.h"
#include "fq_zech_mpoly.h"
#include "gr_view.h"

void fq_zech_mpoly_univar_init(fq_zech_mpoly_univar_t A,
                                                 const fq_zech_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    A->coeffs = NULL;
    A->exps = NULL;
    A->alloc = 0;
    A->length = 0;
}


void fq_zech_mpoly_univar_clear(fq_zech_mpoly_univar_t A,
                                                 const fq_zech_mpoly_ctx_t ctx)
{
    slong i;
    for (i = A->alloc - 1; i >= 0; i--)
    {
        fq_zech_mpoly_clear(A->coeffs + i, ctx);
        fmpz_clear(A->exps + i);
    }

    if (A->coeffs)
        flint_free(A->coeffs);

    if (A->exps)
        flint_free(A->exps);
}


void fq_zech_mpoly_univar_fit_length(fq_zech_mpoly_univar_t A,
                                   slong length, const fq_zech_mpoly_ctx_t ctx)
{
    slong i;
    slong old_alloc = A->alloc;
    slong new_alloc = FLINT_MAX(length, 2*A->alloc);

    if (length > old_alloc)
    {
        if (old_alloc == 0)
        {
            A->exps = (fmpz *) flint_malloc(new_alloc*sizeof(fmpz));
            A->coeffs = (fq_zech_mpoly_struct *) flint_malloc(
                                       new_alloc*sizeof(fq_zech_mpoly_struct));
        }
        else
        {
            A->exps = (fmpz *) flint_realloc(A->exps, new_alloc*sizeof(fmpz));
            A->coeffs = (fq_zech_mpoly_struct *) flint_realloc(A->coeffs,
                                       new_alloc*sizeof(fq_zech_mpoly_struct));
        }

        for (i = old_alloc; i < new_alloc; i++)
        {
            fmpz_init(A->exps + i);
            fq_zech_mpoly_init(A->coeffs + i, ctx);
        }
        A->alloc = new_alloc;
    }
}

int fq_zech_mpoly_univar_degree_fits_si(const fq_zech_mpoly_univar_t A, const fq_zech_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    return A->length == 0 || fmpz_fits_si(A->exps + 0);
}

slong fq_zech_mpoly_univar_get_term_exp_si(fq_zech_mpoly_univar_t A, slong i, const fq_zech_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    FLINT_ASSERT((ulong)i < (ulong)A->length);
    return fmpz_get_si(A->exps + i);
}

void fq_zech_mpoly_univar_assert_canonical(fq_zech_mpoly_univar_t A,
                                                 const fq_zech_mpoly_ctx_t ctx)
{
    slong i;

    for (i = 0; i + 1 < A->length; i++)
    {
        if (fmpz_cmp(A->exps + i, A->exps + i + 1) <= 0
            || fmpz_sgn(A->exps + i) < 0
            || fmpz_sgn(A->exps + i + 1) < 0)
        {
            flint_throw(FLINT_ERROR, "Univariate polynomial exponents out of order");
        }
    }

    for (i = 0; i < A->length; i++)
        fq_zech_mpoly_assert_canonical(A->coeffs + i, ctx);
}

void fq_zech_mpoly_univar_print_pretty(const fq_zech_mpoly_univar_t A,
                                const char ** x, const fq_zech_mpoly_ctx_t ctx)
{
    slong i;
    if (A->length == 0)
        flint_printf("0");
    for (i = 0; i < A->length; i++)
    {
        if (i != 0)
            flint_printf("+");
        flint_printf("(");
        fq_zech_mpoly_print_pretty(A->coeffs + i,x,ctx);
        flint_printf(")*X^");
        fmpz_print(A->exps + i);
    }
}

/* conversions through the gr_mpoly ones: the polynomials and univariates
   have the single-alloc layout */

void fq_zech_mpoly_to_univar(fq_zech_mpoly_univar_t A, const fq_zech_mpoly_t B,
                                      slong var, const fq_zech_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_univar_t U;
    gr_mpoly_t Bv;

    _fq_zech_mpoly_gr_view(gctx, cctx, ctx);
    _gr_mpoly_shallow_from_single_alloc(Bv, B, gctx);
    gr_mpoly_univar_init(U, gctx);
    _gr_mpoly_univar_swap_single_alloc(U, A, gctx);
    GR_MUST_SUCCEED(gr_mpoly_to_univar(U, Bv, var, gctx));
    _gr_mpoly_univar_swap_single_alloc(U, A, gctx);
    gr_mpoly_univar_clear(U, gctx);
}

void fq_zech_mpoly_from_univar_bits(fq_zech_mpoly_t A, flint_bitcnt_t Abits,
      const fq_zech_mpoly_univar_t B, slong var, const fq_zech_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_univar_t Bv;
    gr_mpoly_t a;

    _fq_zech_mpoly_gr_view(gctx, cctx, ctx);
    _gr_mpoly_univar_shallow_from_single_alloc(Bv, B, gctx);
    gr_mpoly_init(a, gctx);
    _gr_mpoly_swap_single_alloc(a, A, gctx);
    GR_MUST_SUCCEED(_gr_mpoly_from_univar(a, Abits, Bv, var, gctx));
    _gr_mpoly_swap_single_alloc(a, A, gctx);
    gr_mpoly_clear(a, gctx);
    _gr_mpoly_univar_shallow_clear(Bv, gctx);
}

void fq_zech_mpoly_from_univar(fq_zech_mpoly_t A, const fq_zech_mpoly_univar_t B,
                                      slong var, const fq_zech_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_univar_t Bv;
    gr_mpoly_t a;

    _fq_zech_mpoly_gr_view(gctx, cctx, ctx);
    _gr_mpoly_univar_shallow_from_single_alloc(Bv, B, gctx);
    gr_mpoly_init(a, gctx);
    _gr_mpoly_swap_single_alloc(a, A, gctx);
    GR_MUST_SUCCEED(gr_mpoly_from_univar(a, Bv, var, gctx));
    _gr_mpoly_swap_single_alloc(a, A, gctx);
    gr_mpoly_clear(a, gctx);
    _gr_mpoly_univar_shallow_clear(Bv, gctx);
}
