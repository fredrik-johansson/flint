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

/* Johnson's heap algorithm: the generic heap multiplication. */
void fmpz_mod_mpoly_mul_johnson(fmpz_mod_mpoly_t A, const fmpz_mod_mpoly_t B,
                const fmpz_mod_mpoly_t C, const fmpz_mod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;

    _gr_mpoly_ctx_view_fmpz_mod_mpoly(gctx, cctx, ctx);
    GR_MUST_SUCCEED(gr_mpoly_mul_heap(GP(A), GS(B), GS(C), gctx));
}
