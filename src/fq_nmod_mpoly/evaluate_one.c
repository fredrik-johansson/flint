/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fq_nmod.h"
#include "n_poly.h"
#include "mpoly.h"
#include "fq_nmod_mpoly.h"
#include "gr_mpoly.h"

void fq_nmod_mpoly_evaluate_one_fq_nmod(fq_nmod_mpoly_t A,
                           const fq_nmod_mpoly_t B, slong var, const fq_nmod_t val,
                                                 const fq_nmod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    slong d = fq_nmod_ctx_degree(ctx->fqctx);
    ulong * t;
    int aliased = (A == B);
    gr_mpoly_struct B_view[1];
    const gr_mpoly_struct * B_gr = (const gr_mpoly_struct *) B;

    _gr_mpoly_ctx_view_fq_nmod_mpoly(gctx, cctx, ctx);
    t = FLINT_ARRAY_ALLOC(d, ulong);
    n_fq_set_fq_nmod(t, val, ctx->fqctx);

    _gr_mpoly_from_fq_nmod_mpoly_inplace(A, 1, d);
    if (!aliased)
    {
        _gr_mpoly_shallow_from_fq_nmod_mpoly(B_view, B, d);
        B_gr = B_view;
    }
    GR_MUST_SUCCEED(gr_mpoly_evaluate_one((gr_mpoly_struct *) A, B_gr, var, t, gctx));
    _gr_mpoly_to_fq_nmod_mpoly_inplace(A, 1, d);

    flint_free(t);
}
