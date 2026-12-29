/*
    Copyright (C) 2020 Daniel Schultz
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz_mod_mpoly.h"
#include "gr_mpoly.h"

/* Returns 0 only if the result would be too large. */
int fmpz_mod_mpoly_pow_ui(fmpz_mod_mpoly_t A, const fmpz_mod_mpoly_t B, ulong k, const fmpz_mod_mpoly_ctx_t ctx)
{
    int status;
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;

    _gr_mpoly_ctx_view_fmpz_mod_mpoly(gctx, cctx, ctx);
    status = gr_mpoly_pow_ui((gr_mpoly_struct *) A, (const gr_mpoly_struct *) B, k, gctx);
    GR_MUST_SUCCEED(status & ~GR_UNABLE);
    return status == GR_SUCCESS;
}
