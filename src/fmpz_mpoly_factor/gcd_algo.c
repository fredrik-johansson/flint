/*
    Copyright (C) 2018-2021 Daniel Schultz

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "mpoly.h"
#include "fmpz_mpoly_factor.h"
#include "gr_mpoly.h"

int _fmpz_mpoly_gcd_algo(
    fmpz_mpoly_t G,
    fmpz_mpoly_t Abar,
    fmpz_mpoly_t Bbar,
    const fmpz_mpoly_t A,
    const fmpz_mpoly_t B,
    const fmpz_mpoly_ctx_t ctx,
    unsigned int algo)
{
    gr_ctx_t cctx;
    gr_mpoly_ctx_t gctx;
    gr_mpoly_t a, b, g, ab, bb;
    int status, reuse_G, reuse_Abar, reuse_Bbar;
    slong small;

    flint_bitcnt_t gbits = FLINT_MIN(A->bits, B->bits), abits = A->bits, bbits = B->bits;

    FLINT_ASSERT(!fmpz_mpoly_is_zero(A, ctx));
    FLINT_ASSERT(!fmpz_mpoly_is_zero(B, ctx));

    _gr_mpoly_ctx_view_fmpz_mpoly(gctx, cctx, ctx);

    _gr_mpoly_shallow_from_fmpz_mpoly(a, A, gctx);
    _gr_mpoly_shallow_from_fmpz_mpoly(b, B, gctx);
    gr_mpoly_init(g, gctx);
    gr_mpoly_init(ab, gctx);
    gr_mpoly_init(bb, gctx);

    /* Reuse the memory of the outputs that alias no input. Moving it back
       clears the coefficients up to the allocation (the fmpz_mpoly layout
       wants them demoted), so only for allocations of about the size of
       the inputs. */
    small = 16 + 2 * (A->length + B->length);
    reuse_G = (G != A && G != B && G->alloc <= small);
    reuse_Abar = (Abar != NULL && Abar != A && Abar != B && Abar->alloc <= small);
    reuse_Bbar = (Bbar != NULL && Bbar != A && Bbar != B && Bbar->alloc <= small);
    if (reuse_G)
        _gr_mpoly_swap_fmpz_mpoly(g, G, gctx);
    if (reuse_Abar)
        _gr_mpoly_swap_fmpz_mpoly(ab, Abar, gctx);
    if (reuse_Bbar)
        _gr_mpoly_swap_fmpz_mpoly(bb, Bbar, gctx);

    /* all algorithms: the generic gcd of gr_mpoly (multimodular, with
       Brown's, Zippel's and Hensel's images, or Berlekamp-Massey); for a
       single MPOLY_GCD_USE_* bit that algorithm alone, 0 where it fails */
    status = _gr_mpoly_gcd_cofactors_algo(g, (Abar != NULL) ? ab : NULL,
                (Bbar != NULL) ? bb : NULL, a, b, algo, gctx);

    /* the outputs, which may alias the inputs, are written last (on
       failure, those swapped in above go back, with whatever value) */
    if (status == GR_SUCCESS || reuse_G)
        _gr_mpoly_swap_fmpz_mpoly(g, G, gctx);
    if (Abar != NULL && (status == GR_SUCCESS || reuse_Abar))
        _gr_mpoly_swap_fmpz_mpoly(ab, Abar, gctx);
    if (Bbar != NULL && (status == GR_SUCCESS || reuse_Bbar))
        _gr_mpoly_swap_fmpz_mpoly(bb, Bbar, gctx);

    /* the bits of the typed algorithms, which callers rely on (G in the
       smaller bits of the inputs, the cofactors in those of A and B) */
    if (status == GR_SUCCESS)
    {
        int ok = 1;
        if (G->bits != gbits)
            ok &= fmpz_mpoly_repack_bits_inplace(G, gbits, ctx);
        if (Abar != NULL && Abar->bits != abits)
            ok &= fmpz_mpoly_repack_bits_inplace(Abar, abits, ctx);
        if (Bbar != NULL && Bbar->bits != bbits)
            ok &= fmpz_mpoly_repack_bits_inplace(Bbar, bbits, ctx);
        FLINT_ASSERT(ok);
        (void) ok;
    }

    gr_mpoly_clear(g, gctx);
    gr_mpoly_clear(ab, gctx);
    gr_mpoly_clear(bb, gctx);

    return status == GR_SUCCESS;
}
