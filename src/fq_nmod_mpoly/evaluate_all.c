/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fq_nmod.h"
#include "n_poly.h"
#include "mpoly.h"
#include "fq_nmod_mpoly.h"
#include "gr_mpoly.h"

void fq_nmod_mpoly_evaluate_all_fq_nmod(fq_nmod_t ev, const fq_nmod_mpoly_t A,
                  fq_nmod_struct * const * vals, const fq_nmod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_t B;
    slong i, d = fq_nmod_ctx_degree(ctx->fqctx), nvars = ctx->minfo->nvars;
    ulong * t;

    if (A->length == 0)
    {
        fq_nmod_zero(ev, ctx->fqctx);
        return;
    }

    t = FLINT_ARRAY_ALLOC(d * (nvars + 1), ulong);
    for (i = 0; i < nvars; i++)
        n_fq_set_fq_nmod(t + d * i, vals[i], ctx->fqctx);

    _gr_mpoly_ctx_view_fq_nmod_mpoly(gctx, cctx, ctx);
    _gr_mpoly_shallow_from_fq_nmod_mpoly(B, A, d);
    GR_MUST_SUCCEED(gr_mpoly_evaluate(t + d * nvars, B, t, gctx));
    n_fq_get_fq_nmod(ev, t + d * nvars, ctx->fqctx);

    flint_free(t);
}
