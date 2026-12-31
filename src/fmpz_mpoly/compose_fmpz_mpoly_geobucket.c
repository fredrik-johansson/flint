/*
    Copyright (C) 2018 Daniel Schultz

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

int fmpz_mpoly_compose_fmpz_mpoly_geobucket(fmpz_mpoly_t A,
                     const fmpz_mpoly_t B, fmpz_mpoly_struct * const * C,
                     const fmpz_mpoly_ctx_t ctxB, const fmpz_mpoly_ctx_t ctxAC)
{
    gr_ctx_t cB, cAC;
    gr_mpoly_ctx_t gB, gAC;
    slong i, n = ctxB->minfo->nvars;
    gr_mpoly_t a, b;
    gr_mpoly_struct * Cs, ** Cp;
    int status;

    _gr_mpoly_ctx_view_fmpz_mpoly(gB, cB, ctxB);
    _gr_mpoly_ctx_view_fmpz_mpoly(gAC, cAC, ctxAC);

    /* read-only views of the inputs; the result into a new polynomial,
       as A may be one of the C[i] */
    Cs = FLINT_ARRAY_ALLOC(n, gr_mpoly_struct);
    Cp = FLINT_ARRAY_ALLOC(n, gr_mpoly_struct *);
    for (i = 0; i < n; i++)
    {
        _gr_mpoly_shallow_from_fmpz_mpoly(Cs + i, C[i], gAC);
        Cp[i] = Cs + i;
    }
    _gr_mpoly_shallow_from_fmpz_mpoly(b, B, gB);

    gr_mpoly_init(a, gAC);
    status = gr_mpoly_compose_gr_mpoly_geobucket(a, b, Cp, gB, gAC);
    if (status == GR_SUCCESS)
        _gr_mpoly_swap_fmpz_mpoly(a, A, gAC);
    gr_mpoly_clear(a, gAC);

    flint_free(Cs);
    flint_free(Cp);

    return status == GR_SUCCESS;
}
