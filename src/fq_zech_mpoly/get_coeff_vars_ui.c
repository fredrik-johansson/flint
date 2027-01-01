/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fq_zech.h"
#include "mpoly.h"
#include "fq_zech_mpoly.h"
#include "gr_mpoly.h"

/* the only failure is a variable out of range */
static void
_check(int status)
{
    if (status != GR_SUCCESS)
        flint_throw(FLINT_ERROR, "fq_zech_mpoly_get_coeff_vars_ui: variable out of range");
}

/* fq_zech_mpoly has the single-alloc layout of fmpz_mpoly */
void fq_zech_mpoly_get_coeff_vars_ui(fq_zech_mpoly_t C, const fq_zech_mpoly_t A,
                         const slong * vars, const ulong * exps, slong length,
                                                const fq_zech_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_t a, b;

    _gr_ctx_init_fq_zech_from_ref(cctx, ctx->fqctx);
    _gr_mpoly_ctx_init_view(gctx, cctx, ctx->minfo);
    _gr_mpoly_shallow_from_single_alloc(b, A, gctx);

    if (C == A)
    {
        gr_mpoly_init(a, gctx);
        _check(gr_mpoly_get_coeff_vars_ui(a, b, vars, exps, length, gctx));
        _gr_mpoly_swap_single_alloc(a, C, gctx);
        gr_mpoly_clear(a, gctx);
    }
    else
    {
        slong oldlen = C->length;
        _gr_mpoly_shallow_from_single_alloc(a, C, gctx);
        _check(gr_mpoly_get_coeff_vars_ui(a, b, vars, exps, length, gctx));
        _gr_mpoly_swap_single_alloc_bounded(a, C, oldlen, gctx);
    }
}
