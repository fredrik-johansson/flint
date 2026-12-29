/*
    Copyright (C) 2017 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "mpoly.h"
#include "fmpz_mpoly.h"
#include "gr_mpoly.h"

/* These functions are wrappers of the gr_mpoly ones: polynomials and
   univariates are converted to the gr_mpoly layout and back without
   copying terms. */

#define GR_VIEW(gctx, cctx, ctx) \
    gr_ctx_t cctx; \
    gr_mpoly_ctx_t gctx; \
    _gr_mpoly_ctx_view_fmpz_mpoly(gctx, cctx, ctx)

void fmpz_mpoly_univar_set_coeff_ui(fmpz_mpoly_univar_t A, ulong e, const fmpz_mpoly_t c, const fmpz_mpoly_ctx_t ctx)
{
    gr_mpoly_univar_t U;
    gr_mpoly_t cv;
    fmpz_mpoly_t t;
    GR_VIEW(gctx, cctx, ctx);

    /* c may be a coefficient of A, whose array is replaced */
    fmpz_mpoly_init(t, ctx);
    fmpz_mpoly_set(t, c, ctx);
    _gr_mpoly_shallow_from_single_alloc(cv, t, gctx);
    gr_mpoly_univar_init(U, gctx);
    _gr_mpoly_univar_swap_single_alloc(U, A, gctx);
    GR_MUST_SUCCEED(gr_mpoly_univar_set_coeff_ui(U, e, cv, gctx));
    _gr_mpoly_univar_swap_single_alloc(U, A, gctx);
    gr_mpoly_univar_clear(U, gctx);
    fmpz_mpoly_clear(t, ctx);
}

/* the coefficients of A are made with the bits of B */
void fmpz_mpoly_to_univar(fmpz_mpoly_univar_t A, const fmpz_mpoly_t B, slong var, const fmpz_mpoly_ctx_t ctx)
{
    gr_mpoly_univar_t U;
    gr_mpoly_t Bv;
    GR_VIEW(gctx, cctx, ctx);

    _gr_mpoly_shallow_from_single_alloc(Bv, B, gctx);
    gr_mpoly_univar_init(U, gctx);
    _gr_mpoly_univar_swap_single_alloc(U, A, gctx);
    GR_MUST_SUCCEED(gr_mpoly_to_univar(U, Bv, var, gctx));
    _gr_mpoly_univar_swap_single_alloc(U, A, gctx);
    gr_mpoly_univar_clear(U, gctx);
}

void _fmpz_mpoly_from_univar(fmpz_mpoly_t A, flint_bitcnt_t Abits, const fmpz_mpoly_univar_t B, slong var, const fmpz_mpoly_ctx_t ctx)
{
    gr_mpoly_univar_t Bv;
    gr_mpoly_t a;
    GR_VIEW(gctx, cctx, ctx);

    _gr_mpoly_univar_shallow_from_single_alloc(Bv, B, gctx);
    gr_mpoly_init(a, gctx);
    _gr_mpoly_swap_single_alloc(a, A, gctx);
    GR_MUST_SUCCEED(_gr_mpoly_from_univar(a, Abits, Bv, var, gctx));
    _gr_mpoly_swap_single_alloc(a, A, gctx);
    gr_mpoly_clear(a, gctx);
    _gr_mpoly_univar_shallow_clear(Bv, gctx);
}

void fmpz_mpoly_from_univar(fmpz_mpoly_t A, const fmpz_mpoly_univar_t B, slong var, const fmpz_mpoly_ctx_t ctx)
{
    gr_mpoly_univar_t Bv;
    gr_mpoly_t a;
    GR_VIEW(gctx, cctx, ctx);

    _gr_mpoly_univar_shallow_from_single_alloc(Bv, B, gctx);
    gr_mpoly_init(a, gctx);
    _gr_mpoly_swap_single_alloc(a, A, gctx);
    GR_MUST_SUCCEED(gr_mpoly_from_univar(a, Bv, var, gctx));
    _gr_mpoly_swap_single_alloc(a, A, gctx);
    gr_mpoly_clear(a, gctx);
    _gr_mpoly_univar_shallow_clear(Bv, gctx);
}

void fmpz_mpoly_univar_init(fmpz_mpoly_univar_t A, const fmpz_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    A->coeffs = NULL;
    A->exps = NULL;
    A->alloc = 0;
    A->length = 0;
}

void fmpz_mpoly_univar_clear(fmpz_mpoly_univar_t A, const fmpz_mpoly_ctx_t ctx)
{
    slong i;
    for (i = 0; i < A->alloc; i++)
    {
        fmpz_mpoly_clear(A->coeffs + i, ctx);
        fmpz_clear(A->exps + i);
    }

    if (A->coeffs)
        flint_free(A->coeffs);

    if (A->exps)
        flint_free(A->exps);
}

void fmpz_mpoly_univar_fit_length(fmpz_mpoly_univar_t A,
                                      slong length, const fmpz_mpoly_ctx_t ctx)
{
    slong i;
    slong old_alloc = A->alloc;
    slong new_alloc = FLINT_MAX(length, 2*A->alloc);

    if (length > old_alloc)
    {
        if (old_alloc == 0)
        {
            A->exps = (fmpz *) flint_malloc(new_alloc*sizeof(fmpz));
            A->coeffs = (fmpz_mpoly_struct *) flint_malloc(
                                          new_alloc*sizeof(fmpz_mpoly_struct));
        }
        else
        {
            A->exps = (fmpz *) flint_realloc(A->exps, new_alloc*sizeof(fmpz));
            A->coeffs = (fmpz_mpoly_struct *) flint_realloc(A->coeffs,
                                          new_alloc*sizeof(fmpz_mpoly_struct));
        }

        for (i = old_alloc; i < new_alloc; i++)
        {
            fmpz_init(A->exps + i);
            fmpz_mpoly_init(A->coeffs + i, ctx);
        }
        A->alloc = new_alloc;
    }
}

int fmpz_mpoly_univar_degree_fits_si(const fmpz_mpoly_univar_t A, const fmpz_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    return A->length == 0 || fmpz_fits_si(A->exps + 0);
}

slong fmpz_mpoly_univar_get_term_exp_si(fmpz_mpoly_univar_t A, slong i, const fmpz_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    FLINT_ASSERT((ulong)i < (ulong)A->length);
    return fmpz_get_si(A->exps + i);
}

void fmpz_mpoly_univar_assert_canonical(fmpz_mpoly_univar_t A, const fmpz_mpoly_ctx_t ctx)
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
        fmpz_mpoly_assert_canonical(A->coeffs + i, ctx);
}

void fmpz_mpoly_univar_print_pretty(const fmpz_mpoly_univar_t A,
                                   const char ** x, const fmpz_mpoly_ctx_t ctx)
{
    slong i;
    if (A->length == 0)
        flint_printf("0");
    for (i = 0; i < A->length; i++)
    {
        if (i != 0)
            flint_printf("+");
        flint_printf("(");
        fmpz_mpoly_print_pretty(A->coeffs + i,x,ctx);
        flint_printf(")*X^");
        fmpz_print(A->exps + i);
    }
}

#define COEFF(A, i) ((void*)(A->coeffs + (i)*R->elem_size))

static void mpoly_univar_set_fmpz_mpoly_univar(
    mpoly_univar_t A,
    mpoly_void_ring_t R,
    const fmpz_mpoly_univar_t B,
    const fmpz_mpoly_ctx_t ctx)
{
    slong i;

    mpoly_univar_fit_length(A, B->length, R);
    A->length = B->length;

    for (i = B->length - 1; i >= 0; i--)
    {
        fmpz_set(A->exps + i, B->exps + i);
        fmpz_mpoly_set(COEFF(A, i), B->coeffs + i, ctx);
    }
}

static void mpoly_univar_swap_fmpz_mpoly_univar(
    mpoly_univar_t A,
    mpoly_void_ring_t R,
    fmpz_mpoly_univar_t B,
    const fmpz_mpoly_ctx_t ctx)
{
    slong i;

    mpoly_univar_fit_length(A, B->length, R);
    fmpz_mpoly_univar_fit_length(B, A->length, ctx);

    for (i = FLINT_MAX(A->length, B->length) - 1; i >= 0; i--)
    {
        fmpz_swap(A->exps + i, B->exps + i);
        fmpz_mpoly_swap(COEFF(A, i), B->coeffs + i, ctx);
    }

    FLINT_SWAP(slong, A->length, B->length);
}

void fmpz_mpoly_univar_pseudo_rem(
    fmpz_mpoly_univar_t rx,
    const fmpz_mpoly_univar_t ax,
    const fmpz_mpoly_univar_t bx,
    const fmpz_mpoly_ctx_t ctx)
{
    mpoly_void_ring_t R;
    mpoly_univar_t Ax, Bx, Cx;

    if (bx->length < 1)
        flint_throw(FLINT_DIVZERO, "fmpz_mpoly_univar_pseudo_rem: division by zero");

    mpoly_void_ring_init_fmpz_mpoly_ctx(R, ctx);
    mpoly_univar_init(Ax, R);
    mpoly_univar_init(Bx, R);
    mpoly_univar_init(Cx, R);
    mpoly_univar_set_fmpz_mpoly_univar(Ax, R, ax, ctx);

    if (ax->length >= 1 && fmpz_cmp(ax->exps + 0, bx->exps + 0) >= 0)
    {
        slong i;
        fmpz_t delta;

        fmpz_init(delta);
        fmpz_sub(delta, ax->exps + 0, bx->exps + 0);
        fmpz_add_ui(delta, delta, 1);

        mpoly_univar_set_fmpz_mpoly_univar(Bx, R, bx, ctx);
        /* prem(A, B) = (-1)^(deg A - deg B + 1) prem(A, -B) */
        mpoly_univar_prem(Ax, Bx, Cx, R);
        if (fmpz_is_odd(delta))
            for (i = 0; i < Ax->length; i++)
                fmpz_mpoly_neg(COEFF(Ax, i), COEFF(Ax, i), ctx);

        fmpz_clear(delta);
    }

    mpoly_univar_swap_fmpz_mpoly_univar(Ax, R, rx, ctx);

    mpoly_univar_clear(Ax, R);
    mpoly_univar_clear(Bx, R);
    mpoly_univar_clear(Cx, R);
}

int fmpz_mpoly_univar_pseudo_gcd(
    fmpz_mpoly_univar_t gx,
    const fmpz_mpoly_univar_t ax,
    const fmpz_mpoly_univar_t bx,
    const fmpz_mpoly_ctx_t ctx)
{
    int success;
    mpoly_void_ring_t R;
    mpoly_univar_t Ax, Bx, Gx;

    mpoly_void_ring_init_fmpz_mpoly_ctx(R, ctx);
    mpoly_univar_init(Ax, R);
    mpoly_univar_init(Bx, R);
    mpoly_univar_init(Gx, R);
    mpoly_univar_set_fmpz_mpoly_univar(Ax, R, ax, ctx);
    mpoly_univar_set_fmpz_mpoly_univar(Bx, R, bx, ctx);

    success = mpoly_univar_pseudo_gcd_ducos(Gx, Ax, Bx, R);

    if (success)
        mpoly_univar_swap_fmpz_mpoly_univar(Gx, R, gx, ctx);

    mpoly_univar_clear(Ax, R);
    mpoly_univar_clear(Bx, R);
    mpoly_univar_clear(Gx, R);

    return success;
}

int fmpz_mpoly_univar_resultant(
    fmpz_mpoly_t d,
    const fmpz_mpoly_univar_t ax,
    const fmpz_mpoly_univar_t bx,
    const fmpz_mpoly_ctx_t ctx)
{
    int success;
    mpoly_void_ring_t R;
    mpoly_univar_t Ax, Bx;

    mpoly_void_ring_init_fmpz_mpoly_ctx(R, ctx);
    mpoly_univar_init(Ax, R);
    mpoly_univar_init(Bx, R);
    mpoly_univar_set_fmpz_mpoly_univar(Ax, R, ax, ctx);
    mpoly_univar_set_fmpz_mpoly_univar(Bx, R, bx, ctx);

    success = mpoly_univar_resultant(d, Ax, Bx, R);

    mpoly_univar_clear(Ax, R);
    mpoly_univar_clear(Bx, R);

    return success;
}

int fmpz_mpoly_univar_discriminant(
    fmpz_mpoly_t d,
    const fmpz_mpoly_univar_t fx,
    const fmpz_mpoly_ctx_t ctx)
{
    int success;
    mpoly_void_ring_t R;
    mpoly_univar_t Fx;

    mpoly_void_ring_init_fmpz_mpoly_ctx(R, ctx);
    mpoly_univar_init(Fx, R);
    mpoly_univar_set_fmpz_mpoly_univar(Fx, R, fx, ctx);

    success = mpoly_univar_discriminant(d, Fx, R);

    mpoly_univar_clear(Fx, R);

    return success;
}
