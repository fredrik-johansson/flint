/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/


#include "nmod_mpoly.h"
#include "gr_mpoly.h"

int nmod_mpoly_sqrt_heap(nmod_mpoly_t Q, const nmod_mpoly_t A,
                                                    const nmod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;

    if ((ctx->mod.n % 2) == 0 && ctx->mod.n != 2)
        flint_throw(FLINT_IMPINV, "nmod_mpoly_sqrt_heap: "
                    "cannot compute sqrt modulo %wd*%wd", 2, ctx->mod.n/2);

    _gr_mpoly_ctx_view_nmod_mpoly(gctx, cctx, ctx);
    GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));

    if (gr_mpoly_sqrt((gr_mpoly_struct *) Q, (const gr_mpoly_struct *) A,
                                                        gctx) != GR_SUCCESS)
    {
        nmod_mpoly_zero(Q, ctx);
        return 0;
    }

    return 1;
}
