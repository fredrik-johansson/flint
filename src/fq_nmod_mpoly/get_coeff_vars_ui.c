/*
    Copyright (C) 2019 Daniel Schultz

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

/* the only failure is a variable out of range */
static void
_check(int status)
{
    if (status != GR_SUCCESS)
        flint_throw(FLINT_ERROR, "fq_nmod_mpoly_get_coeff_vars_ui: variable out of range");
}

void fq_nmod_mpoly_get_coeff_vars_ui(
    fq_nmod_mpoly_t C,
    const fq_nmod_mpoly_t A,
    const slong * vars,
    const ulong * exps,
    slong length,
    const fq_nmod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_t B;
    slong d = fq_nmod_ctx_degree(ctx->fqctx);

    _gr_mpoly_ctx_view_fq_nmod_mpoly(gctx, cctx, ctx);

    if (C == A)
    {
        _gr_mpoly_from_fq_nmod_mpoly_inplace(C, 1, d);
        _check(gr_mpoly_get_coeff_vars_ui((gr_mpoly_struct *) C,
                (const gr_mpoly_struct *) C, vars, exps, length, gctx));
    }
    else
    {
        _gr_mpoly_shallow_from_fq_nmod_mpoly(B, A, d);
        _gr_mpoly_from_fq_nmod_mpoly_inplace(C, 1, d);
        _check(gr_mpoly_get_coeff_vars_ui((gr_mpoly_struct *) C,
                                        B, vars, exps, length, gctx));
    }

    _gr_mpoly_to_fq_nmod_mpoly_inplace(C, 1, d);
}
