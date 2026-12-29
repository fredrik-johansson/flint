/*
    Copyright (C) 2020 Daniel Schultz
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_mod_mpoly.h"
#include "gr_mpoly.h"

/* Returns 0 if k does not fit an slong and B has more than one term. */
int fmpz_mod_mpoly_pow_fmpz(fmpz_mod_mpoly_t A, const fmpz_mod_mpoly_t B, const fmpz_t k, const fmpz_mod_mpoly_ctx_t ctx)
{
    int status;
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;

    if (fmpz_sgn(k) < 0)
        flint_throw(FLINT_ERROR, "fmpz_mod_mpoly_pow_fmpz: power is negative");

    /* callers use the failure on huge powers of polynomials as a
       feasibility test (the gr version can do some, by splitting the
       exponent in powers of the characteristic) */
    if (!fmpz_fits_si(k) && B->length > 1)
        return 0;

    _gr_mpoly_ctx_view_fmpz_mod_mpoly(gctx, cctx, ctx);
    status = gr_mpoly_pow_fmpz((gr_mpoly_struct *) A, (const gr_mpoly_struct *) B, k, gctx);
    GR_MUST_SUCCEED(status & ~GR_UNABLE);
    return status == GR_SUCCESS;
}
