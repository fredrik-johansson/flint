/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "gr_view.h"

int fq_zech_mpoly_pow_ui(fq_zech_mpoly_t A, const fq_zech_mpoly_t B,
                                        ulong k, const fq_zech_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_t a, b;
    int alias = (A == B), status;
    slong oldlen;

    _fq_zech_mpoly_gr_view(gctx, cctx, ctx);
    _fq_zech_mpoly_gr_in(b, B, gctx);
    oldlen = _fq_zech_mpoly_gr_out_start(a, A, alias, gctx);
    status = gr_mpoly_pow_ui(a, b, k, gctx);
    _fq_zech_mpoly_gr_out_finish(a, A, alias, oldlen, gctx);
    return status == GR_SUCCESS;
}
