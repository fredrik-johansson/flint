/*
    Copyright (C) 2018 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "nmod_poly.h"
#include "mpoly.h"
#include "nmod_mpoly.h"
#include "gr_mpoly.h"

int nmod_mpoly_compose_nmod_poly(nmod_poly_t A,
                        const nmod_mpoly_t B, nmod_poly_struct * const * C,
                                                    const nmod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;

    _gr_mpoly_ctx_view_nmod_mpoly(gctx, cctx, ctx);

    /* nmod_poly_struct begins as gr_poly_struct */
    return gr_mpoly_compose_gr_poly((gr_poly_struct *) A,
                    (const gr_mpoly_struct *) B, (gr_poly_struct * const *) C,
                                                        gctx) == GR_SUCCESS;
}
