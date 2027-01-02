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

int fq_nmod_mpoly_quadratic_root(
    fq_nmod_mpoly_t Q,
    const fq_nmod_mpoly_t A,
    const fq_nmod_mpoly_t B,
    const fq_nmod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    slong d = fq_nmod_ctx_degree(ctx->fqctx);
    int status;
    gr_mpoly_struct A_view[1], B_view[1];
    const gr_mpoly_struct * A_gr = (const gr_mpoly_struct *) A;
    const gr_mpoly_struct * B_gr = (const gr_mpoly_struct *) B;

    _gr_mpoly_ctx_view_fq_nmod_mpoly(gctx, cctx, ctx);

    /* the output in place, the other inputs by read-only views (the
       inputs may be shared with other threads) */
    _gr_mpoly_from_fq_nmod_mpoly_inplace(Q, 1, d);
    if ((const void *) A != (const void *) Q)
    {
        _gr_mpoly_shallow_from_fq_nmod_mpoly(A_view, A, d);
        A_gr = A_view;
    }
    if ((const void *) B != (const void *) Q)
    {
        _gr_mpoly_shallow_from_fq_nmod_mpoly(B_view, B, d);
        B_gr = B_view;
    }

    status = gr_mpoly_quadratic_root((gr_mpoly_struct *) Q, A_gr, B_gr, gctx);

    _gr_mpoly_to_fq_nmod_mpoly_inplace(Q, 1, d);

    if (status != GR_SUCCESS)
    {
        fq_nmod_mpoly_zero(Q, ctx);
        return 0;
    }

    return 1;
}
