/*
    Copyright (C) 2019 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "fq_nmod.h"
#include "n_poly.h"
#include "mpoly.h"
#include "fq_nmod_mpoly.h"
#include "gr_mpoly.h"

/* These functions are wrappers of the gr_mpoly ones over the packed fq_nmod
   ring: fq_nmod_mpoly_struct and fq_nmod_mpoly_univar_struct have the gr_mpoly layout,
   except that coeffs_alloc counts words, d per coefficient. */

#define GR_VIEW(gctx, cctx, ctx) \
    gr_ctx_t cctx; \
    gr_mpoly_ctx_t gctx; \
    slong d = fq_nmod_ctx_degree((ctx)->fqctx); \
    _gr_mpoly_ctx_view_fq_nmod_mpoly(gctx, cctx, ctx)

#define GR_UNIVAR(A) ((gr_mpoly_univar_struct *) (A))
#define GR_POLY(A) ((gr_mpoly_struct *) (A))

/* in place, polynomials and the coefficients of univariates */
#define TO_GR(A) _gr_mpoly_from_fq_nmod_mpoly_inplace((void *) (A), 1, d)
#define FROM_GR(A) _gr_mpoly_to_fq_nmod_mpoly_inplace((void *) (A), 1, d)
#define TO_GR_U(A) _gr_mpoly_from_fq_nmod_mpoly_inplace((void *) (A)->coeffs, (A)->alloc, d)
#define FROM_GR_U(A) _gr_mpoly_to_fq_nmod_mpoly_inplace((void *) (A)->coeffs, (A)->alloc, d)

/* read-only views of inputs, which may be shared with other threads: the
   coefficient structs of a univariate input are copied to V (of length
   B->length) */
static void
_shallow_univar(gr_mpoly_univar_t res, gr_mpoly_struct * V,
                                    const fq_nmod_mpoly_univar_t B, slong d)
{
    slong i;
    for (i = 0; i < B->length; i++)
        _gr_mpoly_shallow_from_fq_nmod_mpoly(V + i, B->coeffs + i, d);
    res->coeffs = V;
    res->exps = B->exps;
    res->alloc = B->length;
    res->length = B->length;
}

void fq_nmod_mpoly_univar_init(fq_nmod_mpoly_univar_t A, const fq_nmod_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    A->coeffs = NULL;
    A->exps = NULL;
    A->alloc = 0;
    A->length = 0;
}

void fq_nmod_mpoly_univar_clear(fq_nmod_mpoly_univar_t A, const fq_nmod_mpoly_ctx_t ctx)
{
    GR_VIEW(gctx, cctx, ctx);
    TO_GR_U(A);
    gr_mpoly_univar_clear(GR_UNIVAR(A), gctx);
}

void fq_nmod_mpoly_univar_fit_length(fq_nmod_mpoly_univar_t A, slong length, const fq_nmod_mpoly_ctx_t ctx)
{
    GR_VIEW(gctx, cctx, ctx);
    TO_GR_U(A);
    gr_mpoly_univar_fit_length(GR_UNIVAR(A), length, gctx);
    FROM_GR_U(A);
}

void fq_nmod_mpoly_univar_set_coeff_ui(fq_nmod_mpoly_univar_t A, ulong e, const fq_nmod_mpoly_t c, const fq_nmod_mpoly_ctx_t ctx)
{
    /* c may be a coefficient of A, which is converted with A */
    int c_in_A = (c >= A->coeffs && c < A->coeffs + A->alloc);
    gr_mpoly_struct cv[1];
    const gr_mpoly_struct * cg = (const gr_mpoly_struct *) c;
    GR_VIEW(gctx, cctx, ctx);
    TO_GR_U(A);
    if (!c_in_A)
    {
        _gr_mpoly_shallow_from_fq_nmod_mpoly(cv, c, d);
        cg = cv;
    }
    GR_MUST_SUCCEED(gr_mpoly_univar_set_coeff_ui(GR_UNIVAR(A), e, cg, gctx));
    FROM_GR_U(A);
}

/* the coefficients of A are made with the bits of B */
void fq_nmod_mpoly_to_univar(fq_nmod_mpoly_univar_t A, const fq_nmod_mpoly_t B, slong var, const fq_nmod_mpoly_ctx_t ctx)
{
    /* B may be a coefficient of A, which is converted with A */
    int B_in_A = (B >= A->coeffs && B < A->coeffs + A->alloc);
    gr_mpoly_struct Bv[1];
    const gr_mpoly_struct * Bg = (const gr_mpoly_struct *) B;
    GR_VIEW(gctx, cctx, ctx);
    TO_GR_U(A);
    if (!B_in_A)
    {
        _gr_mpoly_shallow_from_fq_nmod_mpoly(Bv, B, d);
        Bg = Bv;
    }
    GR_MUST_SUCCEED(gr_mpoly_to_univar(GR_UNIVAR(A), Bg, var, gctx));
    FROM_GR_U(A);
}

void _fq_nmod_mpoly_from_univar(fq_nmod_mpoly_t A, flint_bitcnt_t Abits, const fq_nmod_mpoly_univar_t B, slong var, const fq_nmod_mpoly_ctx_t ctx)
{
    /* A may be a coefficient of B, which is then converted in place */
    int A_in_B = (A >= B->coeffs && A < B->coeffs + B->alloc);
    gr_mpoly_univar_t Bv;
    gr_mpoly_struct * V;
    const gr_mpoly_univar_struct * Bg = GR_UNIVAR(B);
    GR_VIEW(gctx, cctx, ctx);
    V = A_in_B ? NULL : flint_malloc(FLINT_MAX(B->length, 1) * sizeof(gr_mpoly_struct));
    if (A_in_B)
        TO_GR_U(B);     /* which converts A */
    else
        TO_GR(A);
    if (!A_in_B)
    {
        _shallow_univar(Bv, V, B, d);
        Bg = Bv;
    }
    GR_MUST_SUCCEED(_gr_mpoly_from_univar(GR_POLY(A), Abits, Bg, var, gctx));
    if (A_in_B)
        FROM_GR_U(B);
    else
        FROM_GR(A);
    flint_free(V);
}

void fq_nmod_mpoly_from_univar(fq_nmod_mpoly_t A, const fq_nmod_mpoly_univar_t B, slong var, const fq_nmod_mpoly_ctx_t ctx)
{
    /* A may be a coefficient of B, which is then converted in place */
    int A_in_B = (A >= B->coeffs && A < B->coeffs + B->alloc);
    gr_mpoly_univar_t Bv;
    gr_mpoly_struct * V;
    const gr_mpoly_univar_struct * Bg = GR_UNIVAR(B);
    GR_VIEW(gctx, cctx, ctx);
    V = A_in_B ? NULL : flint_malloc(FLINT_MAX(B->length, 1) * sizeof(gr_mpoly_struct));
    if (A_in_B)
        TO_GR_U(B);     /* which converts A */
    else
        TO_GR(A);
    if (!A_in_B)
    {
        _shallow_univar(Bv, V, B, d);
        Bg = Bv;
    }
    GR_MUST_SUCCEED(gr_mpoly_from_univar(GR_POLY(A), Bg, var, gctx));
    if (A_in_B)
        FROM_GR_U(B);
    else
        FROM_GR(A);
    flint_free(V);
}

int fq_nmod_mpoly_univar_degree_fits_si(const fq_nmod_mpoly_univar_t A,
                                                 const fq_nmod_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    return A->length == 0 || fmpz_fits_si(A->exps + 0);
}

slong fq_nmod_mpoly_univar_get_term_exp_si(fq_nmod_mpoly_univar_t A, slong i,
                                                 const fq_nmod_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    FLINT_ASSERT(i < (ulong)A->length);
    return fmpz_get_si(A->exps + i);
}

void fq_nmod_mpoly_univar_assert_canonical(fq_nmod_mpoly_univar_t A,
                                                 const fq_nmod_mpoly_ctx_t ctx)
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
        fq_nmod_mpoly_assert_canonical(A->coeffs + i, ctx);
}

void fq_nmod_mpoly_univar_print_pretty(const fq_nmod_mpoly_univar_t A,
                                const char ** x, const fq_nmod_mpoly_ctx_t ctx)
{
    slong i;
    if (A->length == 0)
        flint_printf("0");
    for (i = 0; i < A->length; i++)
    {
        if (i != 0)
            flint_printf("+");
        flint_printf("(");
        fq_nmod_mpoly_print_pretty(A->coeffs + i,x,ctx);
        flint_printf(")*X^");
        fmpz_print(A->exps + i);
    }
}

#define COEFF(A, i) ((void*)(A->coeffs + (i)*R->elem_size))

static void mpoly_univar_set_fq_nmod_mpoly_univar(
    mpoly_univar_t A,
    mpoly_void_ring_t R,
    const fq_nmod_mpoly_univar_t B,
    const fq_nmod_mpoly_ctx_t ctx)
{
    slong i;

    mpoly_univar_fit_length(A, B->length, R);
    A->length = B->length;

    for (i = B->length - 1; i >= 0; i--)
    {
        fmpz_set(A->exps + i, B->exps + i);
        fq_nmod_mpoly_set(COEFF(A, i), B->coeffs + i, ctx);
    }
}

static void mpoly_univar_swap_fq_nmod_mpoly_univar(
    mpoly_univar_t A,
    mpoly_void_ring_t R,
    fq_nmod_mpoly_univar_t B,
    const fq_nmod_mpoly_ctx_t ctx)
{
    slong i;

    mpoly_univar_fit_length(A, B->length, R);
    fq_nmod_mpoly_univar_fit_length(B, A->length, ctx);

    for (i = FLINT_MAX(A->length, B->length) - 1; i >= 0; i--)
    {
        fmpz_swap(A->exps + i, B->exps + i);
        fq_nmod_mpoly_swap(COEFF(A, i), B->coeffs + i, ctx);
    }

    FLINT_SWAP(slong, A->length, B->length);
}

int fq_nmod_mpoly_univar_pseudo_gcd(
    fq_nmod_mpoly_univar_t gx,
    const fq_nmod_mpoly_univar_t ax,
    const fq_nmod_mpoly_univar_t bx,
    const fq_nmod_mpoly_ctx_t ctx)
{
    int success;
    mpoly_void_ring_t R;
    mpoly_univar_t Ax, Bx, Gx;

    mpoly_void_ring_init_fq_nmod_mpoly_ctx(R, ctx);
    mpoly_univar_init(Ax, R);
    mpoly_univar_init(Bx, R);
    mpoly_univar_init(Gx, R);
    mpoly_univar_set_fq_nmod_mpoly_univar(Ax, R, ax, ctx);
    mpoly_univar_set_fq_nmod_mpoly_univar(Bx, R, bx, ctx);

    success = mpoly_univar_pseudo_gcd_ducos(Gx, Ax, Bx, R);

    if (success)
        mpoly_univar_swap_fq_nmod_mpoly_univar(Gx, R, gx, ctx);

    mpoly_univar_clear(Ax, R);
    mpoly_univar_clear(Bx, R);
    mpoly_univar_clear(Gx, R);

    return success;
}

int fq_nmod_mpoly_univar_resultant(
    fq_nmod_mpoly_t d,
    const fq_nmod_mpoly_univar_t ax,
    const fq_nmod_mpoly_univar_t bx,
    const fq_nmod_mpoly_ctx_t ctx)
{
    int success;
    mpoly_void_ring_t R;
    mpoly_univar_t Ax, Bx;

    mpoly_void_ring_init_fq_nmod_mpoly_ctx(R, ctx);
    mpoly_univar_init(Ax, R);
    mpoly_univar_init(Bx, R);
    mpoly_univar_set_fq_nmod_mpoly_univar(Ax, R, ax, ctx);
    mpoly_univar_set_fq_nmod_mpoly_univar(Bx, R, bx, ctx);

    success = mpoly_univar_resultant(d, Ax, Bx, R);

    mpoly_univar_clear(Ax, R);
    mpoly_univar_clear(Bx, R);

    return success;
}

int fq_nmod_mpoly_univar_discriminant(
    fq_nmod_mpoly_t d,
    const fq_nmod_mpoly_univar_t fx,
    const fq_nmod_mpoly_ctx_t ctx)
{
    int success;
    mpoly_void_ring_t R;
    mpoly_univar_t Fx;

    mpoly_void_ring_init_fq_nmod_mpoly_ctx(R, ctx);
    mpoly_univar_init(Fx, R);
    mpoly_univar_set_fq_nmod_mpoly_univar(Fx, R, fx, ctx);

    success = mpoly_univar_discriminant(d, Fx, R);

    mpoly_univar_clear(Fx, R);

    return success;
}
