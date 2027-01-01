/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "helpers.h"

/* sorting and combining shuffled and split terms, repacking, truncation,
   and the conversions to and from fq_nmod_mpoly */
TEST_FUNCTION_START(fq_zech_mpoly_terms, state)
{
    slong i, j;

    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        fq_zech_mpoly_ctx_t ctx;
        fq_nmod_mpoly_ctx_t nctx;
        fq_zech_mpoly_t a, b;
        fq_nmod_mpoly_t A;
        slong N, len;
        flint_bitcnt_t bits;

        _zech_ctx_rand(ctx, state, 4);
        _zech_nctx(nctx, ctx);
        fq_zech_mpoly_init(a, ctx);
        fq_zech_mpoly_init(b, ctx);
        fq_nmod_mpoly_init(A, nctx);

        _zech_rand(a, state, n_randint(state, 30), _zech_expbound(state), ctx);

        /* round trip through fq_nmod_mpoly */
        _fq_zech_mpoly_get_fq_nmod_mpoly(A, nctx, a, ctx);
        fq_nmod_mpoly_assert_canonical(A, nctx);
        _fq_zech_mpoly_set_fq_nmod_mpoly(b, ctx, A, nctx);
        ZECH_CHECK(fq_zech_mpoly_equal(a, b, ctx), "fq_nmod round trip");

        /* b: the terms of a shuffled, each term split into two summands
           (c = c1 + c2) when there is room */
        len = a->length;
        N = mpoly_words_per_exp(a->bits, ctx->minfo);
        fq_zech_mpoly_fit_length_reset_bits(b, 2 * len, a->bits, ctx);
        for (j = 0; j < len; j++)
        {
            fq_zech_struct * c1 = b->coeffs + 2 * j;
            fq_zech_struct * c2 = b->coeffs + 2 * j + 1;
            fq_zech_rand(c1, state, ctx->fqctx);
            fq_zech_sub(c2, a->coeffs + j, c1, ctx->fqctx);
            mpoly_monomial_set(b->exps + N * (2 * j), a->exps + N * j, N);
            mpoly_monomial_set(b->exps + N * (2 * j + 1), a->exps + N * j, N);
        }
        _fq_zech_mpoly_set_length(b, 2 * len, ctx);
        for (j = 2 * len - 1; j > 0; j--)
        {
            slong k = n_randint(state, j + 1);
            fq_zech_swap(b->coeffs + j, b->coeffs + k, ctx->fqctx);
            mpoly_monomial_swap(b->exps + N * j, b->exps + N * k, N);
        }
        fq_zech_mpoly_sort_terms(b, ctx);
        fq_zech_mpoly_combine_like_terms(b, ctx);
        fq_zech_mpoly_assert_canonical(b, ctx);
        ZECH_CHECK(fq_zech_mpoly_equal(a, b, ctx), "sort and combine");

        /* repack to more bits and back */
        fq_zech_mpoly_set(b, a, ctx);
        bits = mpoly_fix_bits(a->bits + n_randint(state, 2 * FLINT_BITS), ctx->minfo);
        ZECH_CHECK(fq_zech_mpoly_repack_bits_inplace(b, bits, ctx), "repack up");
        fq_zech_mpoly_assert_canonical(b, ctx);
        ZECH_CHECK(fq_zech_mpoly_equal(a, b, ctx), "repacked");
        ZECH_CHECK(fq_zech_mpoly_repack_bits_inplace(b, a->bits, ctx), "repack down");
        ZECH_CHECK(fq_zech_mpoly_equal(a, b, ctx) && b->bits == a->bits, "repacked back");

        /* truncation keeps the leading terms */
        fq_zech_mpoly_set(b, a, ctx);
        j = n_randint(state, len + 2);
        fq_zech_mpoly_truncate(b, j, ctx);
        fq_zech_mpoly_assert_canonical(b, ctx);
        ZECH_CHECK(b->length == FLINT_MIN(j, len), "truncate length");
        {
            slong k;
            for (k = 0; k < b->length; k++)
                ZECH_CHECK(fq_zech_equal(b->coeffs + k, a->coeffs + k, ctx->fqctx) &&
                    mpoly_monomial_equal(b->exps + N * k, a->exps + N * k, N), "truncate terms");
        }

        fq_zech_mpoly_clear(a, ctx);
        fq_zech_mpoly_clear(b, ctx);
        fq_nmod_mpoly_clear(A, nctx);
        fq_zech_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
