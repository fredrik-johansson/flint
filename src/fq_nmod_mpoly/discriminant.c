/*
    Copyright (C) 2021 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fq_nmod.h"
#include "fq_nmod_mpoly.h"
#include "gr_mpoly.h"

/* the generic discriminant, through the Kronecker resultant */
int fq_nmod_mpoly_discriminant(fq_nmod_mpoly_t R, const fq_nmod_mpoly_t A,
                                     slong var, const fq_nmod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    slong d = fq_nmod_ctx_degree(ctx->fqctx);
    gr_mpoly_t a;
    const gr_mpoly_struct * ap;
    int status;

    _gr_mpoly_ctx_view_fq_nmod_mpoly(gctx, cctx, ctx);

    _gr_mpoly_from_fq_nmod_mpoly_inplace(R, 1, d);
    if ((const void *) A == (const void *) R)
        ap = (const gr_mpoly_struct *) R;
    else
    {
        _gr_mpoly_shallow_from_fq_nmod_mpoly(a, A, d);
        ap = a;
    }

    status = gr_mpoly_discriminant((gr_mpoly_struct *) R, ap, var, gctx);
    _gr_mpoly_to_fq_nmod_mpoly_inplace(R, 1, d);

    return status == GR_SUCCESS;
}
