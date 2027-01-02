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

/* The heap algorithm of Monagan and Pearce: the generic heap division. */
int fmpz_mod_mpoly_divides_monagan_pearce(fmpz_mod_mpoly_t Q,
                const fmpz_mod_mpoly_t A, const fmpz_mod_mpoly_t B,
                const fmpz_mod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    int status;

    if (fmpz_mod_mpoly_is_zero(B, ctx))
    {
        if (!fmpz_mod_mpoly_is_zero(A, ctx) &&
            !fmpz_is_one(fmpz_mod_mpoly_ctx_modulus(ctx)))
        {
            flint_throw(FLINT_DIVZERO, "fmpz_mod_mpoly_divides_monagan_pearce: divide by zero");
        }
        fmpz_mod_mpoly_zero(Q, ctx);
        return 1;
    }

    /* as nmod_mpoly_divides: the leading coefficient of B must be a unit
       (else the generic division reports GR_DOMAIN, which also means that
       B does not divide A) */
    {
        fmpz_t g;
        int unit;
        fmpz_init(g);
        fmpz_gcd(g, B->coeffs + 0, fmpz_mod_mpoly_ctx_modulus(ctx));
        unit = fmpz_is_one(g);
        fmpz_clear(g);
        if (!unit)
            flint_throw(FLINT_IMPINV, "fmpz_mod_mpoly_divides_monagan_pearce: leading coefficient is not invertible");
    }

    _gr_mpoly_ctx_view_fmpz_mod_mpoly(gctx, cctx, ctx);
    status = gr_mpoly_divides_heap(GP(Q), GS(A), GS(B), gctx);
    if (status == GR_SUCCESS)
        return 1;
    fmpz_mod_mpoly_zero(Q, ctx);
    if (status == GR_DOMAIN)
        return 0;
    flint_throw(FLINT_ERROR, "fmpz_mod_mpoly_divides_monagan_pearce: unable to divide");
}
