/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/
#include "fmpz.h"
#include "fmpz_mod_mpoly.h"
#include "gr_mpoly.h"

#define GP(A) ((gr_mpoly_struct *) (A))
#define GS(A) ((const gr_mpoly_struct *) (A))

static void
_check(int status, const fmpz_mod_mpoly_t B, const fmpz_mod_mpoly_ctx_t ctx)
{
    fmpz_t g;
    int unit;

    if (status == GR_SUCCESS)
        return;
    if (fmpz_mod_mpoly_is_zero(B, ctx))
        flint_throw(FLINT_DIVZERO, "fmpz_mod_mpoly_div: divide by zero");
    fmpz_init(g);
    fmpz_gcd(g, B->coeffs + 0, fmpz_mod_mpoly_ctx_modulus(ctx));
    unit = fmpz_is_one(g);
    fmpz_clear(g);
    if (!unit)
        flint_throw(FLINT_IMPINV, "fmpz_mod_mpoly_div: leading coefficient is not invertible");
    flint_throw(FLINT_ERROR, "fmpz_mod_mpoly_div: unable to divide");
}

void fmpz_mod_mpoly_div(fmpz_mod_mpoly_t Q, const fmpz_mod_mpoly_t A,
                const fmpz_mod_mpoly_t B, const fmpz_mod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;

    if (fmpz_is_one(fmpz_mod_mpoly_ctx_modulus(ctx)))
    {
        fmpz_mod_mpoly_zero(Q, ctx);
        return;
    }

    _gr_mpoly_ctx_view_fmpz_mod_mpoly(gctx, cctx, ctx);
    _check(gr_mpoly_div(GP(Q), GS(A), GS(B), gctx), B, ctx);
}

void fmpz_mod_mpoly_div_monagan_pearce(fmpz_mod_mpoly_t Q, const fmpz_mod_mpoly_t A,
                const fmpz_mod_mpoly_t B, const fmpz_mod_mpoly_ctx_t ctx)
{
    fmpz_mod_mpoly_div(Q, A, B, ctx);
}
