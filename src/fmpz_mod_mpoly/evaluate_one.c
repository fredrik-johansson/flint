/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz_mod.h"
#include "mpoly.h"
#include "fmpz_mod_mpoly.h"
#include "gr_mpoly.h"

void fmpz_mod_mpoly_evaluate_one_fmpz(fmpz_mod_mpoly_t A,
                           const fmpz_mod_mpoly_t B, slong var, const fmpz_t val,
                                                const fmpz_mod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    fmpz_t t;

    _gr_mpoly_ctx_view_fmpz_mod_mpoly(gctx, cctx, ctx);
    fmpz_init(t);
    fmpz_mod_set_fmpz(t, val, ctx->ffinfo);
    GR_MUST_SUCCEED(gr_mpoly_evaluate_one((gr_mpoly_struct *) A, (const gr_mpoly_struct *) B, var, t, gctx));
    fmpz_clear(t);
}
