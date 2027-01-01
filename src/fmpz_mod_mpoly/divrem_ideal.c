/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/
#include "fmpz_mod_mpoly.h"
#include "gr_mpoly.h"

#define GP(A) ((gr_mpoly_struct *) (A))
#define GS(A) ((const gr_mpoly_struct *) (A))

void fmpz_mod_mpoly_divrem_ideal(fmpz_mod_mpoly_struct ** Q, fmpz_mod_mpoly_t R,
                const fmpz_mod_mpoly_t A, fmpz_mod_mpoly_struct * const * B,
                slong len, const fmpz_mod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_vec_struct GB[1], GQ[1];
    gr_mpoly_struct * T;
    slong i;
    int status;
    TMP_INIT;

    _gr_mpoly_ctx_view_fmpz_mod_mpoly(gctx, cctx, ctx);

    /* shallow copies of the divisors, and of the quotients, which are
       computed in their own memory and moved back */
    TMP_START;
    T = TMP_ARRAY_ALLOC(2 * FLINT_MAX(len, 1), gr_mpoly_struct);
    GB->entries = T;
    GQ->entries = T + len;
    GB->alloc = GB->length = GQ->alloc = GQ->length = len;
    for (i = 0; i < len; i++)
    {
        GB->entries[i] = *GS(B[i]);
        GQ->entries[i] = *GS(Q[i]);
    }

    status = gr_mpoly_divrem_ideal(GQ, GP(R), GS(A), GB, gctx);

    for (i = 0; i < len; i++)
        *GP(Q[i]) = GQ->entries[i];
    TMP_END;

    if (status != GR_SUCCESS)
    {
        for (i = 0; i < len; i++)
            if (fmpz_mod_mpoly_is_zero(B[i], ctx))
                flint_throw(FLINT_DIVZERO, "fmpz_mod_mpoly_divrem_ideal: divide by zero");
        flint_throw(FLINT_IMPINV, "fmpz_mod_mpoly_divrem_ideal: leading coefficient is not invertible");
    }
}

void fmpz_mod_mpoly_divrem_ideal_monagan_pearce(fmpz_mod_mpoly_struct ** Q,
                fmpz_mod_mpoly_t R, const fmpz_mod_mpoly_t A,
                fmpz_mod_mpoly_struct * const * B, slong len,
                const fmpz_mod_mpoly_ctx_t ctx)
{
    fmpz_mod_mpoly_divrem_ideal(Q, R, A, B, len, ctx);
}
