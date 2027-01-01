/*
    Copyright (C) 2020, 2021 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_mod.h"
#include "mpoly.h"
#include "fmpz_mod_mpoly.h"
#include "gr_mpoly.h"

void fmpz_mod_mpoly_evaluate_all_fmpz(
    fmpz_t eval,
    const fmpz_mod_mpoly_t A,
    fmpz * const * vals,
    const fmpz_mod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    slong i, nvars = ctx->minfo->nvars;
    fmpz * t;

    if (A->length == 0)
    {
        fmpz_zero(eval);
        return;
    }

    t = _fmpz_vec_init(nvars);
    for (i = 0; i < nvars; i++)
        fmpz_mod_set_fmpz(t + i, vals[i], ctx->ffinfo);

    _gr_mpoly_ctx_view_fmpz_mod_mpoly(gctx, cctx, ctx);
    GR_MUST_SUCCEED(gr_mpoly_evaluate(eval, (const gr_mpoly_struct *) A, t, gctx));

    _fmpz_vec_clear(t, nvars);
}
