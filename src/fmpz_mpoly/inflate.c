/*
    Copyright (C) 2018 Daniel Schultz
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
#include "fmpz_mpoly.h"
#include "gr_mpoly.h"

void fmpz_mpoly_inflate(fmpz_mpoly_t A, const fmpz_mpoly_t B, const fmpz * shift, const fmpz * stride, const fmpz_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_t a, b;
    slong hi;

    _gr_mpoly_ctx_view_fmpz_mpoly(gctx, cctx, ctx);
    /* the coefficients of A from hi on stay demoted */
    hi = FLINT_MAX(A->length, B->length);
    gr_mpoly_init(a, gctx);
    _gr_mpoly_swap_fmpz_mpoly(a, A, gctx);
    if ((const void *) A == (const void *) B)
    {
        GR_MUST_SUCCEED(gr_mpoly_inflate(a, a, shift, stride, gctx));
    }
    else
    {
        _gr_mpoly_shallow_from_fmpz_mpoly(b, B, gctx);
        GR_MUST_SUCCEED(gr_mpoly_inflate(a, b, shift, stride, gctx));
    }
    _gr_mpoly_swap_fmpz_mpoly_bounded(a, A, hi, gctx);
    gr_mpoly_clear(a, gctx);
}
