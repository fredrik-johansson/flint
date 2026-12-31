/*
    Copyright (C) 2018 Daniel Schultz
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_mat.h"
#include "mpoly.h"
#include "fmpz_mpoly.h"
#include "gr_mpoly.h"

/* evaluate B(x_1,...,x_n) at x_i = y_c[i], y_j are vars of ctxAC (or
   x_i = 0 when c[i] < 0): a renaming of the variables */
void fmpz_mpoly_compose_fmpz_mpoly_gen(fmpz_mpoly_t A,
                             const fmpz_mpoly_t B, const slong * c,
                     const fmpz_mpoly_ctx_t ctxB, const fmpz_mpoly_ctx_t ctxAC)
{
    gr_ctx_t cB, cAC;
    gr_mpoly_ctx_t gB, gAC;
    gr_mpoly_t a, b;

    _gr_mpoly_ctx_view_fmpz_mpoly(gB, cB, ctxB);
    _gr_mpoly_ctx_view_fmpz_mpoly(gAC, cAC, ctxAC);

    _gr_mpoly_shallow_from_fmpz_mpoly(b, B, gB);
    gr_mpoly_init(a, gAC);
    GR_MUST_SUCCEED(gr_mpoly_compose_gr_mpoly_gen(a, b, c, gB, gAC));
    _gr_mpoly_swap_fmpz_mpoly(a, A, gAC);
    gr_mpoly_clear(a, gAC);
}
