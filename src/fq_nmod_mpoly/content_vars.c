/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fq_nmod.h"
#include "mpoly.h"
#include "fq_nmod_mpoly.h"
#include "gr_mpoly.h"

int fq_nmod_mpoly_content_vars(
    fq_nmod_mpoly_t g,
    const fq_nmod_mpoly_t A,
    slong * vars, slong num_vars,
    const fq_nmod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    slong i, d = fq_nmod_ctx_degree(ctx->fqctx);
    gr_mpoly_t a;
    int status;

    for (i = 0; i < num_vars; i++)
        if ((ulong) vars[i] >= (ulong) ctx->minfo->nvars)
            flint_throw(FLINT_ERROR, "fq_nmod_mpoly_content_vars: variable out of range");

    _gr_mpoly_ctx_view_fq_nmod_mpoly(gctx, cctx, ctx);

    if ((const void *) g == (const void *) A)
    {
        _gr_mpoly_from_fq_nmod_mpoly_inplace(g, 1, d);
        status = gr_mpoly_content_vars((gr_mpoly_struct *) g,
                            (const gr_mpoly_struct *) g, vars, num_vars, gctx);
    }
    else
    {
        _gr_mpoly_shallow_from_fq_nmod_mpoly(a, A, d);
        _gr_mpoly_from_fq_nmod_mpoly_inplace(g, 1, d);
        status = gr_mpoly_content_vars((gr_mpoly_struct *) g, a, vars, num_vars, gctx);
    }
    _gr_mpoly_to_fq_nmod_mpoly_inplace(g, 1, d);

    return status == GR_SUCCESS;
}
