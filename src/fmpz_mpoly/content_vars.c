/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "mpoly.h"
#include "fmpz_mpoly.h"
#include "gr_mpoly.h"

static int
_content(fmpz_mpoly_t g, const fmpz_mpoly_t A, const slong * vars,
                            slong num_vars, const fmpz_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_t a, b;
    int status;

    _gr_mpoly_ctx_view_fmpz_mpoly(gctx, cctx, ctx);
    _gr_mpoly_shallow_from_fmpz_mpoly(b, A, gctx);
    gr_mpoly_init(a, gctx);
    status = gr_mpoly_content_vars(a, b, vars, num_vars, gctx);
    if (status == GR_SUCCESS)
        _gr_mpoly_swap_fmpz_mpoly(a, g, gctx);
    gr_mpoly_clear(a, gctx);

    return status == GR_SUCCESS;
}

/* the content with respect to x_0, ..., x_{num_vars - 1} */
int fmpz_mpolyl_content(
    fmpz_mpoly_t g,
    const fmpz_mpoly_t A,
    slong num_vars,
    const fmpz_mpoly_ctx_t ctx)
{
    slong i, * vars = FLINT_ARRAY_ALLOC(FLINT_MAX(num_vars, 1), slong);
    int success;

    for (i = 0; i < num_vars; i++)
        vars[i] = i;
    success = _content(g, A, vars, num_vars, ctx);
    flint_free(vars);

    return success;
}

int fmpz_mpoly_content_vars(
    fmpz_mpoly_t g,
    const fmpz_mpoly_t A,
    slong * vars, slong num_vars,
    const fmpz_mpoly_ctx_t ctx)
{
    slong i;

    for (i = 0; i < num_vars; i++)
        if ((ulong) vars[i] >= (ulong) ctx->minfo->nvars)
            flint_throw(FLINT_ERROR, "fmpz_mpoly_content_vars: variable out of range");

    return _content(g, A, vars, num_vars, ctx);
}
