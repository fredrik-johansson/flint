/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "gr_view.h"

void fq_zech_mpoly_mul_johnson(fq_zech_mpoly_t A, const fq_zech_mpoly_t B,
                         const fq_zech_mpoly_t C, const fq_zech_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_t a, b, c;
    int alias = (A == B || A == C);
    slong oldlen;

    _fq_zech_mpoly_gr_view(gctx, cctx, ctx);
    _fq_zech_mpoly_gr_in(b, B, gctx);
    _fq_zech_mpoly_gr_in(c, C, gctx);
    oldlen = _fq_zech_mpoly_gr_out_start(a, A, alias, gctx);
    GR_MUST_SUCCEED(gr_mpoly_mul_heap(a, b, c, gctx));
    _fq_zech_mpoly_gr_out_finish(a, A, alias, oldlen, gctx);
}
