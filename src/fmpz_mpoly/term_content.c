/*
    Copyright (C) 2017 Daniel Schultz
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "mpoly.h"
#include "fmpz_mpoly.h"
#include "gr_mpoly.h"

void fmpz_mpoly_term_content(fmpz_mpoly_t M, const fmpz_mpoly_t A, const fmpz_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_t a, b;
    slong hi;
    fmpz_t g;

    /* over the integers, the term content includes the content */
    fmpz_init(g);
    _fmpz_vec_content(g, A->coeffs, A->length);

    _gr_mpoly_ctx_view_fmpz_mpoly(gctx, cctx, ctx);
    /* the coefficients of M from hi on stay demoted */
    hi = FLINT_MAX(M->length, 1);
    gr_mpoly_init(a, gctx);
    _gr_mpoly_swap_fmpz_mpoly(a, M, gctx);
    if (M == A)
    {
        GR_MUST_SUCCEED(gr_mpoly_term_content(a, a, gctx));
    }
    else
    {
        _gr_mpoly_shallow_from_fmpz_mpoly(b, A, gctx);
        GR_MUST_SUCCEED(gr_mpoly_term_content(a, b, gctx));
    }
    _gr_mpoly_swap_fmpz_mpoly_bounded(a, M, hi, gctx);
    gr_mpoly_clear(a, gctx);

    if (M->length == 1)
        fmpz_swap(M->coeffs, g);

    fmpz_clear(g);
}
