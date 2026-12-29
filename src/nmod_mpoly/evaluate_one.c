/*
    Copyright (C) 2018-2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "nmod.h"
#include "fmpz.h"
#include "n_poly.h"
#include "mpoly.h"
#include "nmod_mpoly.h"
#include "gr_mpoly.h"

void nmod_mpoly_evaluate_one_ui(nmod_mpoly_t A, const nmod_mpoly_t B,
                              slong var, ulong val, const nmod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;

    _gr_mpoly_ctx_view_nmod_mpoly(gctx, cctx, ctx);
    NMOD_RED(val, val, ctx->mod);
    GR_MUST_SUCCEED(gr_mpoly_evaluate_one((gr_mpoly_struct *) A, (const gr_mpoly_struct *) B, var, &val, gctx));
}
