/*
    Copyright (C) 2021 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz_mpoly.h"
#include "gr_mpoly.h"

/* the generic discriminant, through the Kronecker resultant */
int fmpz_mpoly_discriminant(fmpz_mpoly_t R, const fmpz_mpoly_t A,
                                         slong var, const fmpz_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_t a, r;
    int status;

    _gr_mpoly_ctx_view_fmpz_mpoly(gctx, cctx, ctx);
    _gr_mpoly_shallow_from_fmpz_mpoly(a, A, gctx);
    gr_mpoly_init(r, gctx);
    status = gr_mpoly_discriminant(r, a, var, gctx);
    if (status == GR_SUCCESS)
        _gr_mpoly_swap_fmpz_mpoly(r, R, gctx);
    gr_mpoly_clear(r, gctx);
    return status == GR_SUCCESS;
}
