/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Kernel methods of the fmpz ring. fmpz_mpoly_ctx_struct is just an
   mpoly_ctx_t, so the context casts directly; the polynomials are
   converted to the fmpz_mpoly layout without copying any data. */

#include "fmpz_mpoly.h"
#include "gr_mpoly.h"

#define FCTX(ctx) ((const fmpz_mpoly_ctx_struct *) GR_MPOLY_MCTX(ctx))

typedef void (*_fmpz_mpoly_binary_func)(fmpz_mpoly_t, const fmpz_mpoly_t, const fmpz_mpoly_t, const fmpz_mpoly_ctx_t);
typedef int (*_fmpz_mpoly_binary_func_int)(fmpz_mpoly_t, const fmpz_mpoly_t, const fmpz_mpoly_t, const fmpz_mpoly_ctx_t);

/* Calls func or ifunc with A, B, C in the fmpz_mpoly layout; returns the
   int result of ifunc, or 1 for func. */
static int
_fmpz_binary(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx,
    _fmpz_mpoly_binary_func func, _fmpz_mpoly_binary_func_int ifunc)
{
    fmpz_mpoly_t T, Bv, Cv;
    int res = 1;

    _gr_mpoly_shallow_to_fmpz_mpoly(Bv, B, ctx);
    _gr_mpoly_shallow_to_fmpz_mpoly(Cv, C, ctx);
    fmpz_mpoly_init(T, FCTX(ctx));

    /* If A is not an input, its storage is reused for the result. */
    if (A != B && A != C)
        _gr_mpoly_swap_fmpz_mpoly(A, T, ctx);

    if (func != NULL)
        func(T, Bv, Cv, FCTX(ctx));
    else
        res = ifunc(T, Bv, Cv, FCTX(ctx));

    _gr_mpoly_swap_fmpz_mpoly(A, T, ctx);
    fmpz_mpoly_clear(T, FCTX(ctx));

    return res;
}

int
_gr_fmpz_mpoly_add(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
{
    _fmpz_binary(A, B, C, ctx, fmpz_mpoly_add, NULL);
    return GR_SUCCESS;
}

int
_gr_fmpz_mpoly_sub(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
{
    _fmpz_binary(A, B, C, ctx, fmpz_mpoly_sub, NULL);
    return GR_SUCCESS;
}

int
_gr_fmpz_mpoly_mul(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
{
    _fmpz_binary(A, B, C, ctx, fmpz_mpoly_mul, NULL);
    return GR_SUCCESS;
}

int
_gr_fmpz_mpoly_divides(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    /* fmpz_mpoly_divides throws on division by zero */
    if (B->length == 0)
        return gr_mpoly_divides(Q, A, B, ctx);

    return _fmpz_binary(Q, A, B, ctx, NULL, fmpz_mpoly_divides) ? GR_SUCCESS : GR_DOMAIN;
}
