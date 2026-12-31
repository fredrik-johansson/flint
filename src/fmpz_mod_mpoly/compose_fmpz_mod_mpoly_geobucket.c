/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz_mat.h"
#include "mpoly.h"
#include "fmpz_mod_mpoly.h"
#include "gr_mpoly.h"

int fmpz_mod_mpoly_compose_fmpz_mod_mpoly_geobucket(fmpz_mod_mpoly_t A,
            const fmpz_mod_mpoly_t B, fmpz_mod_mpoly_struct * const * C,
       const fmpz_mod_mpoly_ctx_t ctxB, const fmpz_mod_mpoly_ctx_t ctxAC)
{
    gr_ctx_t cB, cAC;
    gr_mpoly_ctx_t gB, gAC;

    _gr_mpoly_ctx_view_fmpz_mod_mpoly(gB, cB, ctxB);
    _gr_mpoly_ctx_view_fmpz_mod_mpoly(gAC, cAC, ctxAC);

    return gr_mpoly_compose_gr_mpoly_geobucket((gr_mpoly_struct *) A,
                (const gr_mpoly_struct *) B, (gr_mpoly_struct * const *) C,
                                                    gB, gAC) == GR_SUCCESS;
}
