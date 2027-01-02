/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz_mpoly.h"
#include "fmpz_mpoly_q.h"

/* below this many terms in the shorter input, the gcd alone and exact
   divisions, which are then cheap; above, the gcd with its cofactors,
   which saves the divisions */
#define COFACTOR_CUTOFF 16

int
_fmpz_mpoly_q_gcd_cofactors(fmpz_mpoly_t g, fmpz_mpoly_t xbar, fmpz_mpoly_t ybar,
        const fmpz_mpoly_t x, const fmpz_mpoly_t y, const fmpz_mpoly_ctx_t ctx)
{
    if (FLINT_MIN(x->length, y->length) < COFACTOR_CUTOFF)
    {
        fmpz_mpoly_gcd_assert_successful(g, x, y, ctx);

        if (fmpz_mpoly_is_one(g, ctx))
            return 1;

        _fmpz_mpoly_q_mpoly_divexact(xbar, x, g, ctx);
        _fmpz_mpoly_q_mpoly_divexact(ybar, y, g, ctx);
        return 0;
    }

    if (!fmpz_mpoly_gcd_cofactors(g, xbar, ybar, x, y, ctx))
        flint_throw(FLINT_ERROR, "fmpz_mpoly_gcd_cofactors failed\n");

    return fmpz_mpoly_is_one(g, ctx);
}
