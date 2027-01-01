/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "helpers.h"

/* gcd and gcd_cofactors of a g, b g: g divides the gcd, the gcd is monic
   and equals the gcd over fq_nmod_mpoly, and the cofactors multiply back;
   in place too */
TEST_FUNCTION_START(fq_zech_mpoly_gcd, state)
{
    slong i;

    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        fq_zech_mpoly_ctx_t ctx;
        fq_nmod_mpoly_ctx_t nctx;
        fq_zech_mpoly_t a, b, g, G, Abar, Bbar, t;
        fq_nmod_mpoly_t A, B, GG;
        ulong e = n_randint(state, 5) ? 1 + n_randint(state, 6) : 30;
        int ok, which = n_randint(state, 3);

        _zech_ctx_rand(ctx, state, 4);
        _zech_nctx(nctx, ctx);
        fq_zech_mpoly_init(a, ctx);
        fq_zech_mpoly_init(b, ctx);
        fq_zech_mpoly_init(g, ctx);
        fq_zech_mpoly_init(G, ctx);
        fq_zech_mpoly_init(Abar, ctx);
        fq_zech_mpoly_init(Bbar, ctx);
        fq_zech_mpoly_init(t, ctx);
        fq_nmod_mpoly_init(A, nctx);
        fq_nmod_mpoly_init(B, nctx);
        fq_nmod_mpoly_init(GG, nctx);

        _zech_rand(a, state, n_randint(state, 15), e, ctx);
        _zech_rand(b, state, n_randint(state, 15), e, ctx);
        _zech_rand(g, state, 1 + n_randint(state, 8), e, ctx);
        fq_zech_mpoly_mul(a, a, g, ctx);
        fq_zech_mpoly_mul(b, b, g, ctx);
        _fq_zech_mpoly_get_fq_nmod_mpoly(A, nctx, a, ctx);
        _fq_zech_mpoly_get_fq_nmod_mpoly(B, nctx, b, ctx);

        if (which == 0)
            ok = fq_zech_mpoly_gcd(G, a, b, ctx);
        else
        {
            fq_zech_mpoly_set(G, which == 1 ? a : b, ctx);
            ok = fq_zech_mpoly_gcd(G, which == 1 ? G : a, which == 1 ? b : G, ctx);
        }
        ZECH_CHECK(ok, "gcd failed");
        fq_zech_mpoly_assert_canonical(G, ctx);

        ok = fq_nmod_mpoly_gcd(GG, A, B, nctx);
        ZECH_CHECK(ok && _zech_equal_nmod(G, ctx, GG, nctx), "gcd against fq_nmod");

        if (!fq_zech_mpoly_is_zero(G, ctx))
        {
            ZECH_CHECK(fq_zech_mpoly_divides(t, G, g, ctx), "g divides the gcd");
            fq_zech_mpoly_make_monic(t, G, ctx);
            ZECH_CHECK(fq_zech_mpoly_equal(t, G, ctx), "gcd monic");
        }

        ok = fq_zech_mpoly_gcd_cofactors(G, Abar, Bbar, a, b, ctx);
        ZECH_CHECK(ok, "gcd_cofactors failed");
        fq_zech_mpoly_assert_canonical(G, ctx);
        fq_zech_mpoly_assert_canonical(Abar, ctx);
        fq_zech_mpoly_assert_canonical(Bbar, ctx);
        ZECH_CHECK(_zech_equal_nmod(G, ctx, GG, nctx), "gcd_cofactors gcd");
        fq_zech_mpoly_mul(t, G, Abar, ctx);
        ZECH_CHECK(fq_zech_mpoly_equal(t, a, ctx), "G Abar = a");
        fq_zech_mpoly_mul(t, G, Bbar, ctx);
        ZECH_CHECK(fq_zech_mpoly_equal(t, b, ctx), "G Bbar = b");

        fq_zech_mpoly_clear(a, ctx);
        fq_zech_mpoly_clear(b, ctx);
        fq_zech_mpoly_clear(g, ctx);
        fq_zech_mpoly_clear(G, ctx);
        fq_zech_mpoly_clear(Abar, ctx);
        fq_zech_mpoly_clear(Bbar, ctx);
        fq_zech_mpoly_clear(t, ctx);
        fq_nmod_mpoly_clear(A, nctx);
        fq_nmod_mpoly_clear(B, nctx);
        fq_nmod_mpoly_clear(GG, nctx);
        fq_zech_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
