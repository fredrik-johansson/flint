/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/


#include "fq_nmod.h"
#include "fq_nmod_mpoly.h"
#include "gr_mpoly.h"

int fq_nmod_mpoly_sqrt_heap(fq_nmod_mpoly_t Q, const fq_nmod_mpoly_t A,
                                                 const fq_nmod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    slong d = fq_nmod_ctx_degree(ctx->fqctx);
    int aliased = ((const void *) Q == (const void *) A);
    gr_mpoly_struct A_view[1];
    const gr_mpoly_struct * A_gr = (const gr_mpoly_struct *) A;
    int status;

    _gr_mpoly_ctx_view_fq_nmod_mpoly(gctx, cctx, ctx);
    _gr_mpoly_from_fq_nmod_mpoly_inplace(Q, 1, d);
    if (!aliased)
    {
        _gr_mpoly_shallow_from_fq_nmod_mpoly(A_view, A, d);
        A_gr = A_view;
    }
    status = gr_mpoly_sqrt((gr_mpoly_struct *) Q, A_gr, gctx);
    _gr_mpoly_to_fq_nmod_mpoly_inplace(Q, 1, d);

    if (status != GR_SUCCESS)
    {
        fq_nmod_mpoly_zero(Q, ctx);
        return 0;
    }

    return 1;
}
