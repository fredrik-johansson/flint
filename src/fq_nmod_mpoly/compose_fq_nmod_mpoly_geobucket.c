/*
    Copyright (C) 2018 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz_mat.h"
#include "fq_nmod.h"
#include "mpoly.h"
#include "fq_nmod_mpoly.h"
#include "gr_mpoly.h"

int fq_nmod_mpoly_compose_fq_nmod_mpoly_geobucket(fq_nmod_mpoly_t A,
            const fq_nmod_mpoly_t B, fq_nmod_mpoly_struct * const * C,
          const fq_nmod_mpoly_ctx_t ctxB, const fq_nmod_mpoly_ctx_t ctxAC)
{
    gr_ctx_t cB, cAC;
    gr_mpoly_ctx_t gB, gAC;
    slong d = fq_nmod_ctx_degree(ctxB->fqctx);
    slong i, n = ctxB->minfo->nvars;
    gr_mpoly_t b;
    gr_mpoly_struct * Cs, ** Cp;
    int status;

    _gr_mpoly_ctx_view_fq_nmod_mpoly(gB, cB, ctxB);
    _gr_mpoly_ctx_view_fq_nmod_mpoly(gAC, cAC, ctxAC);

    /* read-only views of the inputs, then A converted in place */
    Cs = FLINT_ARRAY_ALLOC(n, gr_mpoly_struct);
    Cp = FLINT_ARRAY_ALLOC(n, gr_mpoly_struct *);
    for (i = 0; i < n; i++)
    {
        _gr_mpoly_shallow_from_fq_nmod_mpoly(Cs + i, C[i], d);
        Cp[i] = Cs + i;
    }
    _gr_mpoly_shallow_from_fq_nmod_mpoly(b, B, d);

    _gr_mpoly_from_fq_nmod_mpoly_inplace(A, 1, d);
    status = gr_mpoly_compose_gr_mpoly_geobucket((gr_mpoly_struct *) A, b, Cp, gB, gAC);
    _gr_mpoly_to_fq_nmod_mpoly_inplace(A, 1, d);

    flint_free(Cs);
    flint_free(Cp);

    return status == GR_SUCCESS;
}
