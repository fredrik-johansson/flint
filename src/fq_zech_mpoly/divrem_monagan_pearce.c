/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "gr_view.h"

void fq_zech_mpoly_divrem_monagan_pearce(fq_zech_mpoly_t Q, fq_zech_mpoly_t R,
                         const fq_zech_mpoly_t A, const fq_zech_mpoly_t B,
                                                 const fq_zech_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_t q, r, a, b;
    int qalias = (Q == A || Q == B), ralias = (R == A || R == B);
    slong qoldlen, roldlen;

    if (B->length == 0)
        flint_throw(FLINT_DIVZERO, "Divide by zero in fq_zech_mpoly_divrem_monagan_pearce");

    _fq_zech_mpoly_gr_view(gctx, cctx, ctx);
    _fq_zech_mpoly_gr_in(a, A, gctx);
    _fq_zech_mpoly_gr_in(b, B, gctx);
    qoldlen = _fq_zech_mpoly_gr_out_start(q, Q, qalias, gctx);
    roldlen = _fq_zech_mpoly_gr_out_start(r, R, ralias, gctx);
    GR_MUST_SUCCEED(gr_mpoly_divrem_heap(q, r, a, b, gctx));
    _fq_zech_mpoly_gr_out_finish(q, Q, qalias, qoldlen, gctx);
    _fq_zech_mpoly_gr_out_finish(r, R, ralias, roldlen, gctx);
}
