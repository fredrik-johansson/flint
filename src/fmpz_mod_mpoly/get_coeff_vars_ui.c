/*
    Copyright (C) 2021 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "mpoly.h"
#include "fmpz_mod_mpoly.h"
#include "gr_mpoly.h"

/* the only failure is a variable out of range */
static void
_check(int status)
{
    if (status != GR_SUCCESS)
        flint_throw(FLINT_ERROR, "fmpz_mod_mpoly_get_coeff_vars_ui: variable out of range");
}

void fmpz_mod_mpoly_get_coeff_vars_ui(
    fmpz_mod_mpoly_t C,
    const fmpz_mod_mpoly_t A,
    const slong * vars,
    const ulong * exps,
    slong length,
    const fmpz_mod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;

    _gr_mpoly_ctx_view_fmpz_mod_mpoly(gctx, cctx, ctx);
    _check(gr_mpoly_get_coeff_vars_ui((gr_mpoly_struct *) C,
                (const gr_mpoly_struct *) A, vars, exps, length, gctx));
}
