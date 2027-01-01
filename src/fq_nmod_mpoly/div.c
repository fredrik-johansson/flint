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

/* The generic division (3 to 10 times faster than the typed code it
   replaced, which went through the heap with the remainder). Q is
   converted in place; an input aliased with it is read there. */
void fq_nmod_mpoly_div(fq_nmod_mpoly_t Q, const fq_nmod_mpoly_t A,
                        const fq_nmod_mpoly_t B, const fq_nmod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    slong d = fq_nmod_ctx_degree(ctx->fqctx);
    gr_mpoly_t a, b;
    const gr_mpoly_struct * ap, * bp;
    int status;

    if (fq_nmod_mpoly_is_zero(B, ctx))
        flint_throw(FLINT_DIVZERO, "fq_nmod_mpoly_div: divide by zero");

    _gr_mpoly_ctx_view_fq_nmod_mpoly(gctx, cctx, ctx);

    _gr_mpoly_from_fq_nmod_mpoly_inplace(Q, 1, d);
    if ((const void *) A == (const void *) Q)
        ap = (const gr_mpoly_struct *) Q;
    else
    {
        _gr_mpoly_shallow_from_fq_nmod_mpoly(a, A, d);
        ap = a;
    }
    if ((const void *) B == (const void *) Q)
        bp = (const gr_mpoly_struct *) Q;
    else
    {
        _gr_mpoly_shallow_from_fq_nmod_mpoly(b, B, d);
        bp = b;
    }

    status = gr_mpoly_div((gr_mpoly_struct *) Q, ap, bp, gctx);
    _gr_mpoly_to_fq_nmod_mpoly_inplace(Q, 1, d);
    GR_MUST_SUCCEED(status);
}

void fq_nmod_mpoly_div_monagan_pearce(fq_nmod_mpoly_t Q, const fq_nmod_mpoly_t A,
                        const fq_nmod_mpoly_t B, const fq_nmod_mpoly_ctx_t ctx)
{
    fq_nmod_mpoly_div(Q, A, B, ctx);
}
