/*
    Copyright (C) 2019 Daniel Schultz
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fq_nmod.h"
#include "fq_nmod_mpoly.h"
#include "gr_mpoly.h"

/* Returns 0 if k does not fit an slong and B has more than one term. */
int fq_nmod_mpoly_pow_fmpz(fq_nmod_mpoly_t A, const fq_nmod_mpoly_t B, const fmpz_t k, const fq_nmod_mpoly_ctx_t ctx)
{
    int status;
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    slong d = fq_nmod_ctx_degree(ctx->fqctx);
    int aliased = ((const void *) A == (const void *) B);
    gr_mpoly_struct B_view[1];
    const gr_mpoly_struct * B_gr = (const gr_mpoly_struct *) B;

    if (fmpz_sgn(k) < 0)
        flint_throw(FLINT_ERROR, "fq_nmod_mpoly_pow_fmpz: power is negative");

    /* callers use the failure on huge powers of polynomials as a
       feasibility test (the gr version can do some, by splitting the
       exponent in powers of the characteristic) */
    if (!fmpz_fits_si(k) && B->length > 1)
        return 0;

    _gr_mpoly_ctx_view_fq_nmod_mpoly(gctx, cctx, ctx);
    _gr_mpoly_from_fq_nmod_mpoly_inplace(A, 1, d);
    if (!aliased)
    {
        _gr_mpoly_shallow_from_fq_nmod_mpoly(B_view, B, d);
        B_gr = B_view;
    }
    status = gr_mpoly_pow_fmpz((gr_mpoly_struct *) A, B_gr, k, gctx);
    _gr_mpoly_to_fq_nmod_mpoly_inplace(A, 1, d);
    GR_MUST_SUCCEED(status & ~GR_UNABLE);
    return status == GR_SUCCESS;
}
