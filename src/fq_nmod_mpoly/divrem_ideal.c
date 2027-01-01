/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fq_nmod.h"
#include "fq_nmod_mpoly.h"
#include "gr_mpoly.h"

/* The generic ideal division (1.1 to 3 times faster than the typed code it
   replaced). The outputs are converted in place; the inputs are read
   through shallow views, or in place where they are aliased with R. */
void fq_nmod_mpoly_divrem_ideal(fq_nmod_mpoly_struct ** Q, fq_nmod_mpoly_t R,
        const fq_nmod_mpoly_t A, fq_nmod_mpoly_struct * const * B, slong len,
        const fq_nmod_mpoly_ctx_t ctx)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    slong d = fq_nmod_ctx_degree(ctx->fqctx);
    gr_mpoly_vec_struct GB[1], GQ[1];
    gr_mpoly_struct * T;
    gr_mpoly_t a;
    const gr_mpoly_struct * ap;
    slong i;
    int status;
    TMP_INIT;

    for (i = 0; i < len; i++)
        if (fq_nmod_mpoly_is_zero(B[i], ctx))
            flint_throw(FLINT_DIVZERO, "fq_nmod_mpoly_divrem_ideal: divide by zero");

    _gr_mpoly_ctx_view_fq_nmod_mpoly(gctx, cctx, ctx);

    TMP_START;
    T = TMP_ARRAY_ALLOC(2 * FLINT_MAX(len, 1), gr_mpoly_struct);
    GB->entries = T;
    GQ->entries = T + len;
    GB->alloc = GB->length = GQ->alloc = GQ->length = len;

    _gr_mpoly_from_fq_nmod_mpoly_inplace(R, 1, d);
    for (i = 0; i < len; i++)
    {
        if ((const void *) B[i] == (const void *) R)
            GB->entries[i] = *(const gr_mpoly_struct *) R;
        else
            _gr_mpoly_shallow_from_fq_nmod_mpoly(GB->entries + i, B[i], d);
        _gr_mpoly_from_fq_nmod_mpoly_inplace(Q[i], 1, d);
        GQ->entries[i] = *(gr_mpoly_struct *) Q[i];
    }
    if ((const void *) A == (const void *) R)
        ap = (const gr_mpoly_struct *) R;
    else
    {
        _gr_mpoly_shallow_from_fq_nmod_mpoly(a, A, d);
        ap = a;
    }

    status = gr_mpoly_divrem_ideal(GQ, (gr_mpoly_struct *) R, ap, GB, gctx);

    for (i = 0; i < len; i++)
    {
        *(gr_mpoly_struct *) Q[i] = GQ->entries[i];
        _gr_mpoly_to_fq_nmod_mpoly_inplace(Q[i], 1, d);
    }
    _gr_mpoly_to_fq_nmod_mpoly_inplace(R, 1, d);
    TMP_END;

    GR_MUST_SUCCEED(status);
}

void fq_nmod_mpoly_divrem_ideal_monagan_pearce(fq_nmod_mpoly_struct ** Q,
        fq_nmod_mpoly_t R, const fq_nmod_mpoly_t A,
        fq_nmod_mpoly_struct * const * B, slong len,
        const fq_nmod_mpoly_ctx_t ctx)
{
    fq_nmod_mpoly_divrem_ideal(Q, R, A, B, len, ctx);
}
