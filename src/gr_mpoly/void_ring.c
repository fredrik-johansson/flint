/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* The ring of gr_mpolys as an mpoly_void_ring, for the generic univariate
   algorithms of the mpoly module (pseudo-GCD, resultant, discriminant).
   The void ring functions return no status, so failures are or-ed into
   the status field of the _gr_mpoly_void_ctx, which callers check. */

#include "fmpz.h"
#include "mpoly.h"
#include "gr_mpoly.h"

#define VCTX(c) ((_gr_mpoly_void_ctx_struct *) (c))
#define GCTX(c) (VCTX(c)->ctx)
#define STATUS(c) (VCTX(c)->status)

static void _init(void * a, const void * c) { gr_mpoly_init(a, GCTX(c)); }
static void _clear(void * a, const void * c) { gr_mpoly_clear(a, GCTX(c)); }
static int _is_zero(const void * a, const void * c) { return gr_mpoly_is_zero(a, GCTX(c)) == T_TRUE; }
static void _zero(void * a, const void * c) { STATUS(c) |= gr_mpoly_zero(a, GCTX(c)); }
static void _one(void * a, const void * c) { STATUS(c) |= gr_mpoly_one(a, GCTX(c)); }
static void _set_fmpz(void * a, const fmpz_t b, const void * c) { STATUS(c) |= gr_mpoly_set_fmpz(a, b, GCTX(c)); }
static void _set(void * a, const void * b, const void * c) { STATUS(c) |= gr_mpoly_set(a, b, GCTX(c)); }
static void _swap(void * a, void * b, const void * c) { gr_mpoly_swap(a, b, GCTX(c)); }
static void _neg(void * a, const void * b, const void * c) { STATUS(c) |= gr_mpoly_neg(a, b, GCTX(c)); }
static void _add(void * a, const void * b, const void * d, const void * c) { STATUS(c) |= gr_mpoly_add(a, b, d, GCTX(c)); }
static void _sub(void * a, const void * b, const void * d, const void * c) { STATUS(c) |= gr_mpoly_sub(a, b, d, GCTX(c)); }
static void _mul(void * a, const void * b, const void * d, const void * c) { STATUS(c) |= gr_mpoly_mul(a, b, d, GCTX(c)); }
static void _mul_fmpz(void * a, const void * b, const fmpz_t d, const void * c) { STATUS(c) |= gr_mpoly_mul_fmpz(a, b, d, GCTX(c)); }

static void
_divexact(void * a, const void * b, const void * d, const void * c)
{
    STATUS(c) |= gr_mpoly_divides(a, b, d, GCTX(c));
}

static int
_divides(void * a, const void * b, const void * d, const void * c)
{
    int status = gr_mpoly_divides(a, b, d, GCTX(c));

    if (status == GR_SUCCESS)
        return 1;
    if (status != GR_DOMAIN)
        STATUS(c) |= status;
    return 0;
}

static int
_pow_fmpz(void * a, const void * b, const fmpz_t e, const void * c)
{
    int status = gr_mpoly_pow_fmpz(a, b, e, GCTX(c));

    if (status == GR_SUCCESS)
        return 1;
    if (status != GR_UNABLE)
        STATUS(c) |= status;
    return 0;
}

static slong _length(const void * a, const void * FLINT_UNUSED(c)) { return ((const gr_mpoly_struct *) a)->length; }

void
_gr_mpoly_void_ring_init(mpoly_void_ring_t R, _gr_mpoly_void_ctx_t vctx, gr_mpoly_ctx_t ctx)
{
    vctx->ctx = ctx;
    vctx->status = GR_SUCCESS;

    R->elem_size = sizeof(gr_mpoly_struct);
    R->ctx = vctx;
    R->init = _init;
    R->clear = _clear;
    R->is_zero = _is_zero;
    R->zero = _zero;
    R->one = _one;
    R->set_fmpz = _set_fmpz;
    R->set = _set;
    R->swap = _swap;
    R->neg = _neg;
    R->add = _add;
    R->sub = _sub;
    R->mul = _mul;
    R->mul_fmpz = _mul_fmpz;
    R->divexact = _divexact;
    R->divides = _divides;
    R->pow_fmpz = _pow_fmpz;
    R->length = _length;
}

/* the univariate forms share their layout up to the order of fields */
static void
_swap_univar(gr_mpoly_univar_t A, mpoly_univar_t B)
{
    FLINT_SWAP(void *, *(void **) &A->coeffs, *(void **) &B->coeffs);
    FLINT_SWAP(fmpz *, A->exps, B->exps);
    FLINT_SWAP(slong, A->alloc, B->alloc);
    FLINT_SWAP(slong, A->length, B->length);
}

/* A nonzero multiple of the GCD of A and B (both nonzero) over the
   fraction field of the coefficients, by the subresultant algorithm of
   Ducos, which divides exactly in the coefficient ring. */
int
gr_mpoly_univar_pseudo_gcd(gr_mpoly_univar_t G, const gr_mpoly_univar_t A,
                    const gr_mpoly_univar_t B, gr_mpoly_ctx_t ctx)
{
    mpoly_void_ring_t R;
    _gr_mpoly_void_ctx_t vctx;
    mpoly_univar_t Ax, Bx, Gx;
    gr_mpoly_univar_t T;
    int success, status = GR_SUCCESS;

    /* the subresultant algorithms divide exactly, which is not unique
       outside integral domains (over Z/8 the quotients are not) */
    if (gr_ctx_is_integral_domain(GR_MPOLY_CCTX(ctx)) != T_TRUE)
        return GR_UNABLE;

    _gr_mpoly_void_ring_init(R, vctx, ctx);
    mpoly_univar_init(Ax, R);
    mpoly_univar_init(Bx, R);
    mpoly_univar_init(Gx, R);

    /* the algorithm takes its inputs by value, the first of the larger
       degree */
    if (A->length > 0 && B->length > 0 && fmpz_cmp(A->exps + 0, B->exps + 0) < 0)
        FLINT_SWAP(const gr_mpoly_univar_struct *, A, B);

    gr_mpoly_univar_init(T, ctx);
    status |= gr_mpoly_univar_set(T, A, ctx);
    _swap_univar(T, Ax);
    status |= gr_mpoly_univar_set(T, B, ctx);
    _swap_univar(T, Bx);
    gr_mpoly_univar_clear(T, ctx);

    success = (status == GR_SUCCESS) && mpoly_univar_pseudo_gcd_ducos(Gx, Ax, Bx, R);
    status |= vctx->status;

    if (status == GR_SUCCESS && !success)
        status = GR_UNABLE;

    if (status == GR_SUCCESS)
    {
        slong i, j;

        _swap_univar(G, Gx);

        /* the result may hold zero coefficients */
        for (i = j = 0; i < G->length; i++)
        {
            if (G->coeffs[i].length == 0)
                continue;
            if (i != j)
            {
                gr_mpoly_swap(G->coeffs + j, G->coeffs + i, ctx);
                fmpz_swap(G->exps + j, G->exps + i);
            }
            j++;
        }
        G->length = j;
    }

    mpoly_univar_clear(Ax, R);
    mpoly_univar_clear(Bx, R);
    mpoly_univar_clear(Gx, R);

    return status;
}

/* the discriminant d (in the coefficient ring of the univariate) of A, by
   the subresultant algorithm of Ducos, with the conventions of
   mpoly_univar_discriminant */
int
gr_mpoly_univar_discriminant(gr_mpoly_t d, const gr_mpoly_univar_t A,
                                                gr_mpoly_ctx_t ctx)
{
    mpoly_void_ring_t R;
    _gr_mpoly_void_ctx_t vctx;
    mpoly_univar_t Ax;
    gr_mpoly_univar_t T;
    int success, status = GR_SUCCESS;

    /* the subresultant algorithms divide exactly, which is not unique
       outside integral domains (over Z/8 the quotients are not) */
    if (gr_ctx_is_integral_domain(GR_MPOLY_CCTX(ctx)) != T_TRUE)
        return GR_UNABLE;

    _gr_mpoly_void_ring_init(R, vctx, ctx);
    mpoly_univar_init(Ax, R);

    gr_mpoly_univar_init(T, ctx);
    status |= gr_mpoly_univar_set(T, A, ctx);
    _swap_univar(T, Ax);
    gr_mpoly_univar_clear(T, ctx);

    success = (status == GR_SUCCESS) && mpoly_univar_discriminant(d, Ax, R);
    status |= vctx->status;

    if (status == GR_SUCCESS && !success)
        status = GR_UNABLE;

    mpoly_univar_clear(Ax, R);

    return status;
}

/* the resultant r (in the coefficient ring of the univariates) of A and B,
   by the subresultant algorithm of Ducos */
int
gr_mpoly_univar_resultant(gr_mpoly_t r, const gr_mpoly_univar_t A,
                    const gr_mpoly_univar_t B, gr_mpoly_ctx_t ctx)
{
    mpoly_void_ring_t R;
    _gr_mpoly_void_ctx_t vctx;
    mpoly_univar_t Ax, Bx;
    gr_mpoly_univar_t T;
    int success, status = GR_SUCCESS;

    /* the subresultant algorithms divide exactly, which is not unique
       outside integral domains (over Z/8 the quotients are not) */
    if (gr_ctx_is_integral_domain(GR_MPOLY_CCTX(ctx)) != T_TRUE)
        return GR_UNABLE;

    _gr_mpoly_void_ring_init(R, vctx, ctx);
    mpoly_univar_init(Ax, R);
    mpoly_univar_init(Bx, R);

    gr_mpoly_univar_init(T, ctx);
    status |= gr_mpoly_univar_set(T, A, ctx);
    _swap_univar(T, Ax);
    status |= gr_mpoly_univar_set(T, B, ctx);
    _swap_univar(T, Bx);
    gr_mpoly_univar_clear(T, ctx);

    success = (status == GR_SUCCESS) && mpoly_univar_resultant(r, Ax, Bx, R);
    status |= vctx->status;

    if (status == GR_SUCCESS && !success)
        status = GR_UNABLE;

    mpoly_univar_clear(Ax, R);
    mpoly_univar_clear(Bx, R);

    return status;
}
