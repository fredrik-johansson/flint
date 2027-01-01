/*
    Copyright (C) 2021 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpq_mpoly.h"

/* disc(c Z) = c^(2n - 2) disc(Z) for the content c and the primitive part Z
   of degree n, the latter by fmpz_mpoly_discriminant (the Kronecker
   resultant) */
int fmpq_mpoly_discriminant(fmpq_mpoly_t R, const fmpq_mpoly_t A,
                                     slong var, const fmpq_mpoly_ctx_t ctx)
{
    int success;

    success = fmpz_mpoly_discriminant(R->zpoly, A->zpoly, var, ctx->zctx);

    if (success && !fmpz_mpoly_is_zero(A->zpoly, ctx->zctx))
    {
        fmpz_t t;
        fmpz_init(t);
        fmpz_mpoly_degree_fmpz(t, A->zpoly, var, ctx->zctx);
        fmpz_mul_2exp(t, t, 1);
        fmpz_sub_ui(t, t, 2);
        success = fmpq_pow_fmpz(R->content, A->content, t);
        fmpz_clear(t);
    }
    else
    {
        fmpq_zero(R->content);
    }

    fmpq_mpoly_reduce(R, ctx);

    return success;
}
