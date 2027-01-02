/*
    Copyright (C) 2020 Daniel Schultz
    Copyright (C) 2026 Fredrik Johansson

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

void fq_nmod_mpoly_term_content(fq_nmod_mpoly_t M, const fq_nmod_mpoly_t A, const fq_nmod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    slong d = fq_nmod_ctx_degree(ctx->fqctx);
    int aliased = ((const void *) M == (const void *) A);
    gr_mpoly_struct A_view[1];
    const gr_mpoly_struct * A_gr = (const gr_mpoly_struct *) A;

    _gr_mpoly_ctx_view_fq_nmod_mpoly(gctx, cctx, ctx);
    _gr_mpoly_from_fq_nmod_mpoly_inplace(M, 1, d);
    if (!aliased)
    {
        _gr_mpoly_shallow_from_fq_nmod_mpoly(A_view, A, d);
        A_gr = A_view;
    }
    GR_MUST_SUCCEED(gr_mpoly_monomial_content((gr_mpoly_struct *) M, A_gr, gctx));
    _gr_mpoly_to_fq_nmod_mpoly_inplace(M, 1, d);
}
