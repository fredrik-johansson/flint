/*
    Copyright (C) 2020 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz_mpoly.h"
#include "gr_mpoly.h"

void
fmpz_mpoly_symmetric_gens(fmpz_mpoly_t res, ulong k, slong * vars, slong n, const fmpz_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_t r;

    _gr_mpoly_ctx_view_fmpz_mpoly(gctx, cctx, ctx);
    gr_mpoly_init(r, gctx);
    GR_MUST_SUCCEED(gr_mpoly_symmetric_gens(r, k, vars, n, gctx));
    _gr_mpoly_swap_fmpz_mpoly(r, res, gctx);
    gr_mpoly_clear(r, gctx);
}

void
fmpz_mpoly_symmetric(fmpz_mpoly_t res, ulong k, const fmpz_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_t r;

    _gr_mpoly_ctx_view_fmpz_mpoly(gctx, cctx, ctx);
    gr_mpoly_init(r, gctx);
    GR_MUST_SUCCEED(gr_mpoly_symmetric(r, k, gctx));
    _gr_mpoly_swap_fmpz_mpoly(r, res, gctx);
    gr_mpoly_clear(r, gctx);
}
