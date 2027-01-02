/*
    Copyright (C) 2018 - 2020 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "thread_pool.h"
#include "thread_support.h"
#include "nmod.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "fq_nmod.h"
#include "mpoly.h"
#include "fq_zech.h"
#include "fq_zech_poly.h"
#include "n_poly.h"
#include "nmod_mpoly.h"
#include "gr_mpoly.h"
#include "fq_nmod_mpoly.h"
#include "nmod_mpoly_factor.h"

/* The generic gcd of gr_mpoly, also for the algorithm-specific functions
   (algo is used only for the subresultants, see
   _gr_mpoly_gcd_cofactors_algo). The modulus is assumed prime. */
int _nmod_mpoly_gcd_algo(
    nmod_mpoly_t G,
    nmod_mpoly_t Abar,
    nmod_mpoly_t Bbar,
    const nmod_mpoly_t A,
    const nmod_mpoly_t B,
    const nmod_mpoly_ctx_t ctx,
    unsigned int algo)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    /* the bits of the typed algorithms, which callers rely on (G in the
       smaller bits of the inputs, the cofactors in those of A and B) */
    flint_bitcnt_t gbits = FLINT_MIN(A->bits, B->bits), abits = A->bits, bbits = B->bits;

    FLINT_ASSERT(!nmod_mpoly_is_zero(A, ctx));
    FLINT_ASSERT(!nmod_mpoly_is_zero(B, ctx));

    _gr_mpoly_ctx_view_nmod_mpoly(gctx, cctx, ctx);
    GR_MUST_SUCCEED(gr_ctx_set_is_field(cctx, T_TRUE));

    {
        int ok = 1;

        if (_gr_mpoly_gcd_cofactors_algo((gr_mpoly_struct *) G,
                (gr_mpoly_struct *) Abar, (gr_mpoly_struct *) Bbar,
                (const gr_mpoly_struct *) A, (const gr_mpoly_struct *) B,
                algo, gctx) != GR_SUCCESS)
            return 0;

        if (G->bits != gbits)
            ok &= nmod_mpoly_repack_bits_inplace(G, gbits, ctx);
        if (Abar != NULL && Abar->bits != abits)
            ok &= nmod_mpoly_repack_bits_inplace(Abar, abits, ctx);
        if (Bbar != NULL && Bbar->bits != bbits)
            ok &= nmod_mpoly_repack_bits_inplace(Bbar, bbits, ctx);
        FLINT_ASSERT(ok);
        (void) ok;

        return 1;
    }
}

int nmod_mpoly_gcd(
    nmod_mpoly_t G,
    const nmod_mpoly_t A,
    const nmod_mpoly_t B,
    const nmod_mpoly_ctx_t ctx)
{
    if (nmod_mpoly_is_zero(A, ctx))
    {
        if (nmod_mpoly_is_zero(B, ctx))
            nmod_mpoly_zero(G, ctx);
        else
            nmod_mpoly_make_monic(G, B, ctx);
        return 1;
    }

    if (nmod_mpoly_is_zero(B, ctx))
    {
        nmod_mpoly_make_monic(G, A, ctx);
        return 1;
    }

    return _nmod_mpoly_gcd_algo(G, NULL, NULL, A, B, ctx, MPOLY_GCD_USE_ALL);
}
