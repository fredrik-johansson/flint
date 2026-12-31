/*
    Copyright (C) 2020 Daniel Schultz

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

/* essentially exps(A) = M*exps(B) */
void _fmpz_mpoly_compose_mat(
    fmpz_mpoly_t A,
    const fmpz_mpoly_t B,
    const fmpz_mat_t M,
    const fmpz_mpoly_ctx_t ctxB,
    const fmpz_mpoly_ctx_t ctxAC)
{
    gr_ctx_t cB, cAC;
    gr_mpoly_ctx_t gB, gAC;
    gr_mpoly_t a, b;

    _gr_mpoly_ctx_view_fmpz_mpoly(gB, cB, ctxB);
    _gr_mpoly_ctx_view_fmpz_mpoly(gAC, cAC, ctxAC);

    _gr_mpoly_shallow_from_fmpz_mpoly(b, B, gB);
    gr_mpoly_init(a, gAC);
    GR_MUST_SUCCEED(_gr_mpoly_compose_mat(a, b, M, gB, gAC));
    _gr_mpoly_swap_fmpz_mpoly(a, A, gAC);
    gr_mpoly_clear(a, gAC);
}
