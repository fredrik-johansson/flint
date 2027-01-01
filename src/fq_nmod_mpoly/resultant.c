/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fq_nmod.h"
#include "fq_nmod_mpoly.h"
#include "gr_mpoly.h"

int fq_nmod_mpoly_resultant(fq_nmod_mpoly_t R, const fq_nmod_mpoly_t A,
           const fq_nmod_mpoly_t B, slong var, const fq_nmod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    slong d = fq_nmod_ctx_degree(ctx->fqctx);
    gr_mpoly_t a, b;
    const gr_mpoly_struct * ap, * bp;
    int status;

    _gr_mpoly_ctx_view_fq_nmod_mpoly(gctx, cctx, ctx);

    /* R is converted in place; an input aliased with it is read there */
    _gr_mpoly_from_fq_nmod_mpoly_inplace(R, 1, d);

    if ((const void *) A == (const void *) R)
        ap = (const gr_mpoly_struct *) R;
    else
    {
        _gr_mpoly_shallow_from_fq_nmod_mpoly(a, A, d);
        ap = a;
    }

    if ((const void *) B == (const void *) R)
        bp = (const gr_mpoly_struct *) R;
    else
    {
        _gr_mpoly_shallow_from_fq_nmod_mpoly(b, B, d);
        bp = b;
    }

    status = gr_mpoly_resultant((gr_mpoly_struct *) R, ap, bp, var, gctx);
    _gr_mpoly_to_fq_nmod_mpoly_inplace(R, 1, d);

    return status == GR_SUCCESS;
}
