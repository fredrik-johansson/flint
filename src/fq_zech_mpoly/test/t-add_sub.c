/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "helpers.h"

/* addition, subtraction, negation and constants agree with fq_nmod_mpoly,
   in place and not */
TEST_FUNCTION_START(fq_zech_mpoly_add_sub, state)
{
    slong i;

    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        fq_zech_mpoly_ctx_t ctx;
        fq_nmod_mpoly_ctx_t nctx;
        fq_zech_mpoly_t a, b, c;
        fq_nmod_mpoly_t A, B, C;
        fq_zech_t z;
        fq_nmod_t Z;
        ulong e = _zech_expbound(state), u = n_randtest(state);
        int which = n_randint(state, 3);

        _zech_ctx_rand(ctx, state, 4);
        _zech_nctx(nctx, ctx);
        fq_zech_mpoly_init(a, ctx);
        fq_zech_mpoly_init(b, ctx);
        fq_zech_mpoly_init(c, ctx);
        fq_nmod_mpoly_init(A, nctx);
        fq_nmod_mpoly_init(B, nctx);
        fq_nmod_mpoly_init(C, nctx);
        fq_zech_init(z, ctx->fqctx);
        fq_nmod_init(Z, nctx->fqctx);

        _zech_rand(a, state, n_randint(state, 30), e, ctx);
        _zech_rand(b, state, n_randint(state, 30), e, ctx);
        _zech_rand(c, state, 5, 5, ctx);
        fq_zech_rand(z, state, ctx->fqctx);
        fq_zech_get_fq_nmod(Z, z, ctx->fqctx);
        _fq_zech_mpoly_get_fq_nmod_mpoly(A, nctx, a, ctx);
        _fq_zech_mpoly_get_fq_nmod_mpoly(B, nctx, b, ctx);

        fq_nmod_mpoly_add(C, A, B, nctx);
        if (which == 0)
            fq_zech_mpoly_add(c, a, b, ctx);
        else
        {
            fq_zech_mpoly_set(c, which == 1 ? a : b, ctx);
            fq_zech_mpoly_add(c, which == 1 ? c : a, which == 1 ? b : c, ctx);
        }
        fq_zech_mpoly_assert_canonical(c, ctx);
        ZECH_CHECK(_zech_equal_nmod(c, ctx, C, nctx), "add");

        fq_nmod_mpoly_sub(C, A, B, nctx);
        if (which == 0)
            fq_zech_mpoly_sub(c, a, b, ctx);
        else
        {
            fq_zech_mpoly_set(c, which == 1 ? a : b, ctx);
            fq_zech_mpoly_sub(c, which == 1 ? c : a, which == 1 ? b : c, ctx);
        }
        fq_zech_mpoly_assert_canonical(c, ctx);
        ZECH_CHECK(_zech_equal_nmod(c, ctx, C, nctx), "sub");

        fq_nmod_mpoly_neg(C, A, nctx);
        fq_zech_mpoly_set(c, a, ctx);
        fq_zech_mpoly_neg(c, which ? c : a, ctx);
        fq_zech_mpoly_assert_canonical(c, ctx);
        ZECH_CHECK(_zech_equal_nmod(c, ctx, C, nctx), "neg");

        fq_nmod_mpoly_sub_fq_nmod(C, A, Z, nctx);
        fq_zech_mpoly_set(c, a, ctx);
        fq_zech_mpoly_sub_fq_zech(c, which ? c : a, z, ctx);
        fq_zech_mpoly_assert_canonical(c, ctx);
        ZECH_CHECK(_zech_equal_nmod(c, ctx, C, nctx), "sub_fq_zech");

        /* constants */
        fq_zech_mpoly_set_fq_zech(c, z, ctx);
        fq_nmod_mpoly_set_fq_nmod(C, Z, nctx);
        fq_zech_mpoly_assert_canonical(c, ctx);
        ZECH_CHECK(_zech_equal_nmod(c, ctx, C, nctx), "set_fq_zech");
        ZECH_CHECK(fq_zech_mpoly_is_fq_zech(c, ctx), "is_fq_zech");
        ZECH_CHECK(fq_zech_mpoly_is_zero(c, ctx) == fq_zech_is_zero(z, ctx->fqctx), "is_zero");
        ZECH_CHECK(fq_zech_mpoly_is_one(c, ctx) == fq_zech_is_one(z, ctx->fqctx), "is_one");
        ZECH_CHECK(fq_zech_mpoly_is_fq_zech(a, ctx) == fq_nmod_mpoly_is_fq_nmod(A, nctx), "is_fq_zech of a");
        ZECH_CHECK(fq_zech_mpoly_is_zero(a, ctx) == fq_nmod_mpoly_is_zero(A, nctx), "is_zero of a");
        ZECH_CHECK(fq_zech_mpoly_is_one(a, ctx) == fq_nmod_mpoly_is_one(A, nctx), "is_one of a");

        fq_zech_mpoly_set_ui(c, u, ctx);
        fq_nmod_mpoly_set_ui(C, u, nctx);
        ZECH_CHECK(_zech_equal_nmod(c, ctx, C, nctx), "set_ui");
        fq_zech_mpoly_one(c, ctx);
        ZECH_CHECK(fq_zech_mpoly_is_one(c, ctx), "one");
        fq_zech_mpoly_zero(c, ctx);
        ZECH_CHECK(fq_zech_mpoly_is_zero(c, ctx) && fq_zech_mpoly_length(c, ctx) == 0, "zero");

        /* the generators */
        {
            slong v = n_randint(state, ctx->minfo->nvars);
            fq_zech_mpoly_gen(c, v, ctx);
            fq_nmod_mpoly_gen(C, v, nctx);
            ZECH_CHECK(_zech_equal_nmod(c, ctx, C, nctx), "gen");
        }

        ZECH_CHECK(fq_zech_mpoly_equal(a, b, ctx) == fq_nmod_mpoly_equal(A, B, nctx), "equal");

        fq_zech_clear(z, ctx->fqctx);
        fq_nmod_clear(Z, nctx->fqctx);
        fq_zech_mpoly_clear(a, ctx);
        fq_zech_mpoly_clear(b, ctx);
        fq_zech_mpoly_clear(c, ctx);
        fq_nmod_mpoly_clear(A, nctx);
        fq_nmod_mpoly_clear(B, nctx);
        fq_nmod_mpoly_clear(C, nctx);
        fq_zech_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
