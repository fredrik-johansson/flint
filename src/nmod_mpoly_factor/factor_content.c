/*
    Copyright (C) 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "nmod.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "nmod_mpoly_factor.h"
#include "gr_mpoly.h"

/* the content factorization of the generic gr_mpoly factorization: the
   factors are primitive with respect to each variable */
int nmod_mpoly_factor_content(
    nmod_mpoly_factor_t f,
    const nmod_mpoly_t A,
    const nmod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_vec_t fac;
    fmpz_vec_t exp;
    ulong c;
    slong i;
    int status;

    _gr_mpoly_ctx_view_nmod_mpoly(gctx, cctx, ctx);
    GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));

    gr_mpoly_vec_init(fac, 0, gctx);
    fmpz_vec_init(exp, 0);

    status = _gr_mpoly_factor_content(&c, fac, exp,
                                (const gr_mpoly_struct *) A, gctx);

    if (status == GR_SUCCESS)
    {
        nmod_mpoly_factor_fit_length(f, fac->length, ctx);
        f->constant = c;
        f->num = fac->length;
        for (i = 0; i < fac->length; i++)
        {
            nmod_mpoly_swap(f->poly + i, (nmod_mpoly_struct *) (fac->entries + i), ctx);
            fmpz_swap(f->exp + i, exp->entries + i);
        }
    }

    gr_mpoly_vec_clear(fac, gctx);
    fmpz_vec_clear(exp);

    FLINT_ASSERT(status != GR_SUCCESS || nmod_mpoly_factor_matches(A, f, ctx));
    return status == GR_SUCCESS;
}
