/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "gr_view.h"

int fq_zech_mpoly_divides_monagan_pearce(fq_zech_mpoly_t Q,
                        const fq_zech_mpoly_t A, const fq_zech_mpoly_t B,
                                                 const fq_zech_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_t q, a, b;
    int alias = (Q == A || Q == B), status;
    slong oldlen;

    if (B->length == 0)
        flint_throw(FLINT_DIVZERO, "Divide by zero in fq_zech_mpoly_divides_monagan_pearce");

    _fq_zech_mpoly_gr_view(gctx, cctx, ctx);
    _fq_zech_mpoly_gr_in(a, A, gctx);
    _fq_zech_mpoly_gr_in(b, B, gctx);
    oldlen = _fq_zech_mpoly_gr_out_start(q, Q, alias, gctx);
    status = gr_mpoly_divides_heap(q, a, b, gctx);
    if (status == GR_DOMAIN)
        GR_MUST_SUCCEED(gr_mpoly_zero(q, gctx));
    else
        GR_MUST_SUCCEED(status);
    _fq_zech_mpoly_gr_out_finish(q, Q, alias, oldlen, gctx);

    return status == GR_SUCCESS;
}
