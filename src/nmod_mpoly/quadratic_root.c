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

int nmod_mpoly_quadratic_root(
    nmod_mpoly_t Q,
    const nmod_mpoly_t A,
    const nmod_mpoly_t B,
    const nmod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;

    if (nmod_mpoly_is_zero(A, ctx))
        return nmod_mpoly_sqrt(Q, B, ctx);

    _gr_mpoly_ctx_view_nmod_mpoly(gctx, cctx, ctx);
    GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));

    if (gr_mpoly_quadratic_root((gr_mpoly_struct *) Q, (const gr_mpoly_struct *) A,
                            (const gr_mpoly_struct *) B, gctx) != GR_SUCCESS)
    {
        nmod_mpoly_zero(Q, ctx);
        return 0;
    }

    return 1;
}
