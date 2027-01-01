/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "helpers.h"

/* scalar multiplication, scalar addmul and monic parts agree with
   fq_nmod_mpoly, in place and not */
TEST_FUNCTION_START(fq_zech_mpoly_scalar, state)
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
        ulong e = _zech_expbound(state);
        int which = n_randint(state, 2);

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
        if (n_randint(state, 5))
            fq_zech_rand(z, state, ctx->fqctx);
        else
            fq_zech_zero(z, ctx->fqctx);
        fq_zech_get_fq_nmod(Z, z, ctx->fqctx);
        _fq_zech_mpoly_get_fq_nmod_mpoly(A, nctx, a, ctx);
        _fq_zech_mpoly_get_fq_nmod_mpoly(B, nctx, b, ctx);

        fq_nmod_mpoly_scalar_mul_fq_nmod(C, A, Z, nctx);
        fq_zech_mpoly_set(c, a, ctx);
        fq_zech_mpoly_scalar_mul_fq_zech(c, which ? c : a, z, ctx);
        fq_zech_mpoly_assert_canonical(c, ctx);
        ZECH_CHECK(_zech_equal_nmod(c, ctx, C, nctx), "scalar_mul_fq_zech");

        fq_nmod_mpoly_scalar_addmul_fq_nmod(C, A, B, Z, nctx);
        fq_zech_mpoly_set(c, a, ctx);
        fq_zech_mpoly_scalar_addmul_fq_zech(c, which ? c : a, b, z, ctx);
        fq_zech_mpoly_assert_canonical(c, ctx);
        ZECH_CHECK(_zech_equal_nmod(c, ctx, C, nctx), "scalar_addmul_fq_zech");

        if (a->length > 0)
        {
            fq_nmod_mpoly_make_monic(C, A, nctx);
            fq_zech_mpoly_set(c, a, ctx);
            fq_zech_mpoly_make_monic(c, which ? c : a, ctx);
            fq_zech_mpoly_assert_canonical(c, ctx);
            ZECH_CHECK(_zech_equal_nmod(c, ctx, C, nctx), "make_monic");
        }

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
