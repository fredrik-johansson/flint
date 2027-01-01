/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "helpers.h"

/* powers by pow_ui and pow_rmul agree with fq_nmod_mpoly, in place and
   not */
TEST_FUNCTION_START(fq_zech_mpoly_pow, state)
{
    slong i;

    for (i = 0; i < 50 * flint_test_multiplier(); i++)
    {
        fq_zech_mpoly_ctx_t ctx;
        fq_nmod_mpoly_ctx_t nctx;
        fq_zech_mpoly_t a, c;
        fq_nmod_mpoly_t A, C;
        ulong k = n_randint(state, 8);
        int which = n_randint(state, 2), ok;

        _zech_ctx_rand(ctx, state, 3);
        _zech_nctx(nctx, ctx);
        fq_zech_mpoly_init(a, ctx);
        fq_zech_mpoly_init(c, ctx);
        fq_nmod_mpoly_init(A, nctx);
        fq_nmod_mpoly_init(C, nctx);

        _zech_rand(a, state, n_randint(state, 8), n_randint(state, 5) ? 5 : 200, ctx);
        _fq_zech_mpoly_get_fq_nmod_mpoly(A, nctx, a, ctx);

        fq_nmod_mpoly_pow_ui(C, A, k, nctx);
        fq_zech_mpoly_set(c, a, ctx);
        ok = fq_zech_mpoly_pow_ui(c, which ? c : a, k, ctx);
        fq_zech_mpoly_assert_canonical(c, ctx);
        ZECH_CHECK(ok && _zech_equal_nmod(c, ctx, C, nctx), "pow_ui");

        fq_zech_mpoly_set(c, a, ctx);
        fq_zech_mpoly_pow_rmul(c, which ? c : a, k, ctx);
        fq_zech_mpoly_assert_canonical(c, ctx);
        ZECH_CHECK(_zech_equal_nmod(c, ctx, C, nctx), "pow_rmul");

        fq_zech_mpoly_clear(a, ctx);
        fq_zech_mpoly_clear(c, ctx);
        fq_nmod_mpoly_clear(A, nctx);
        fq_nmod_mpoly_clear(C, nctx);
        fq_zech_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
