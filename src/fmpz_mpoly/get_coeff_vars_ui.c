/*
    Copyright (C) 2018 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "mpoly.h"
#include "fmpz_mpoly.h"
#include "gr_mpoly.h"

/* the only failure is a variable out of range */
static void
_check(int status)
{
    if (status != GR_SUCCESS)
        flint_throw(FLINT_ERROR, "fmpz_mpoly_get_coeff_vars_ui: variable out of range");
}

void fmpz_mpoly_get_coeff_vars_ui(fmpz_mpoly_t C, const fmpz_mpoly_t A,
                         const slong * vars, const ulong * exps, slong length,
                                                    const fmpz_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_t a, b;

    _gr_mpoly_ctx_view_fmpz_mpoly(gctx, cctx, ctx);
    _gr_mpoly_shallow_from_fmpz_mpoly(b, A, gctx);

    if (C == A)
    {
        gr_mpoly_init(a, gctx);
        _check(gr_mpoly_get_coeff_vars_ui(a, b, vars, exps, length, gctx));
        _gr_mpoly_swap_fmpz_mpoly(a, C, gctx);
        gr_mpoly_clear(a, gctx);
    }
    else
    {
        /* work in the memory of C, whose coefficients past its old length
           are zero; afterwards a holds the stale header of C */
        slong oldlen = C->length;
        _gr_mpoly_shallow_from_fmpz_mpoly(a, C, gctx);
        _check(gr_mpoly_get_coeff_vars_ui(a, b, vars, exps, length, gctx));
        _gr_mpoly_swap_fmpz_mpoly_bounded(a, C, oldlen, gctx);
    }
}
