/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_mpoly_factor.h"
#include "fmpz_vec.h"
#include "gr_mpoly.h"

int fmpz_mpoly_factor_squarefree(
    fmpz_mpoly_factor_t f,
    const fmpz_mpoly_t A,
    const fmpz_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_t GA;
    gr_mpoly_vec_t fac;
    fmpz_vec_t exp;
    slong i;
    int status;

    _gr_mpoly_ctx_view_fmpz_mpoly(gctx, cctx, ctx);
    gr_mpoly_vec_init(fac, 0, gctx);
    fmpz_vec_init(exp, 0);

    _gr_mpoly_shallow_from_fmpz_mpoly(GA, A, gctx);
    status = _gr_mpoly_factor_separable(f->constant, fac, exp, GA, 0, gctx);

    if (status == GR_SUCCESS)
    {
        fmpz_mpoly_factor_fit_length(f, fac->length, ctx);
        f->num = fac->length;
        for (i = 0; i < fac->length; i++)
        {
            _gr_mpoly_swap_fmpz_mpoly(fac->entries + i, f->poly + i, gctx);
            fmpz_swap(f->exp + i, exp->entries + i);
        }
    }

    gr_mpoly_vec_clear(fac, gctx);
    fmpz_vec_clear(exp);
    gr_ctx_clear(cctx);

    FLINT_ASSERT(status != GR_SUCCESS || fmpz_mpoly_factor_matches(A, f, ctx));
    return status == GR_SUCCESS;
}
