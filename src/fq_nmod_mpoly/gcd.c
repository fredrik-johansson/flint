/*
    Copyright (C) 2019-2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "longlong.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "fq_nmod.h"
#include "fq_nmod_poly.h"
#include "n_poly.h"
#include "mpoly.h"
#include "fq_nmod_mpoly.h"
#include "fq_nmod_mpoly_factor.h"
#include "gr_mpoly.h"

/* The generic gcd of gr_mpoly over the packed fq_nmod ring; with a single
   algorithm (for the algorithm-specific functions), that one. */
int _fq_nmod_mpoly_gcd_algo(
    fq_nmod_mpoly_t G,
    fq_nmod_mpoly_t Abar,
    fq_nmod_mpoly_t Bbar,
    const fq_nmod_mpoly_t A,
    const fq_nmod_mpoly_t B,
    const fq_nmod_mpoly_ctx_t ctx,
    unsigned int algo)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    slong deg;
    int alias_A, alias_B, status;
    gr_mpoly_struct A_view[1], B_view[1];
    const gr_mpoly_struct * A_gr = (const gr_mpoly_struct *) A;
    const gr_mpoly_struct * B_gr = (const gr_mpoly_struct *) B;
    /* the bits of the typed algorithms, which callers rely on (G in the
       smaller bits of the inputs, the cofactors in those of A and B) */
    flint_bitcnt_t gbits = FLINT_MIN(A->bits, B->bits), abits = A->bits, bbits = B->bits;

    FLINT_ASSERT(!fq_nmod_mpoly_is_zero(A, ctx));
    FLINT_ASSERT(!fq_nmod_mpoly_is_zero(B, ctx));

    _gr_mpoly_ctx_view_fq_nmod_mpoly(gctx, cctx, ctx);

    deg = fq_nmod_ctx_degree(ctx->fqctx);
    alias_A = (A == G || A == Abar || A == Bbar);
    alias_B = (B == G || B == Abar || B == Bbar);

    _gr_mpoly_from_fq_nmod_mpoly_inplace(G, 1, deg);
    if (Abar != NULL)
        _gr_mpoly_from_fq_nmod_mpoly_inplace(Abar, 1, deg);
    if (Bbar != NULL)
        _gr_mpoly_from_fq_nmod_mpoly_inplace(Bbar, 1, deg);
    /* the inputs that are not outputs by read-only views (they may be
       shared with other threads) */
    if (!alias_A)
    {
        _gr_mpoly_shallow_from_fq_nmod_mpoly(A_view, A, deg);
        A_gr = A_view;
    }
    if (!alias_B)
    {
        _gr_mpoly_shallow_from_fq_nmod_mpoly(B_view, B, deg);
        B_gr = B_view;
    }

    status = _gr_mpoly_gcd_cofactors_algo((gr_mpoly_struct *) G,
                (gr_mpoly_struct *) Abar, (gr_mpoly_struct *) Bbar,
                A_gr, B_gr, algo, gctx);

    if (Bbar != NULL)
        _gr_mpoly_to_fq_nmod_mpoly_inplace(Bbar, 1, deg);
    if (Abar != NULL)
        _gr_mpoly_to_fq_nmod_mpoly_inplace(Abar, 1, deg);
    _gr_mpoly_to_fq_nmod_mpoly_inplace(G, 1, deg);

    if (status == GR_SUCCESS)
    {
        int ok = 1;
        if (G->bits != gbits)
            ok &= fq_nmod_mpoly_repack_bits_inplace(G, gbits, ctx);
        if (Abar != NULL && Abar->bits != abits)
            ok &= fq_nmod_mpoly_repack_bits_inplace(Abar, abits, ctx);
        if (Bbar != NULL && Bbar->bits != bbits)
            ok &= fq_nmod_mpoly_repack_bits_inplace(Bbar, bbits, ctx);
        FLINT_ASSERT(ok);
        (void) ok;
    }

    return status == GR_SUCCESS;
}


int fq_nmod_mpoly_gcd(
    fq_nmod_mpoly_t G,
    const fq_nmod_mpoly_t A,
    const fq_nmod_mpoly_t B,
    const fq_nmod_mpoly_ctx_t ctx)
{
    if (fq_nmod_mpoly_is_zero(A, ctx))
    {
        if (fq_nmod_mpoly_is_zero(B, ctx))
            fq_nmod_mpoly_zero(G, ctx);
        else
            fq_nmod_mpoly_make_monic(G, B, ctx);
        return 1;
    }

    if (fq_nmod_mpoly_is_zero(B, ctx))
    {
        fq_nmod_mpoly_make_monic(G, A, ctx);
        return 1;
    }

    return _fq_nmod_mpoly_gcd_algo(G, NULL, NULL, A, B, ctx, MPOLY_GCD_USE_ALL);
}
