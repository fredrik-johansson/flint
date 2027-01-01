/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "gr_mpoly.h"

/* A = B / lc(B) */
int
gr_mpoly_make_monic(gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    gr_ptr c;
    int status;

    if (B->length == 0)
        return GR_DOMAIN;

    GR_TMP_INIT(c, cctx);
    status = gr_inv(c, B->coeffs, cctx);
    if (status == GR_SUCCESS)
        status = gr_mpoly_mul_scalar(A, B, c, ctx);
    GR_TMP_CLEAR(c, cctx);
    return status;
}
