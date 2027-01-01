/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fq_nmod_mpoly_factor.h"

/* The algorithm-specific factoring functions run the generic core (the
   algorithm argument is ignored): they agree with fq_nmod_mpoly_factor on
   products of random polynomials. */
TEST_FUNCTION_START(fq_nmod_mpoly_factor_algorithms, state)
{
    slong i, j;

    for (i = 0; i < 20 * flint_test_multiplier(); i++)
    {
        fq_nmod_mpoly_ctx_t ctx;
        fq_nmod_mpoly_t a, t;
        fq_nmod_mpoly_factor_t f, g;
        int ok;

        fq_nmod_mpoly_ctx_init_rand(ctx, state, 4, 2 + n_randint(state, FLINT_BITS - 2), 3);

        fq_nmod_mpoly_init(a, ctx);
        fq_nmod_mpoly_init(t, ctx);
        fq_nmod_mpoly_factor_init(f, ctx);
        fq_nmod_mpoly_factor_init(g, ctx);

        fq_nmod_mpoly_one(a, ctx);
        for (j = n_randint(state, 4); j >= 0; j--)
        {
            fq_nmod_mpoly_randtest_bound(t, state, 1 + n_randint(state, 6), 2 + n_randint(state, 5), ctx);
            fq_nmod_mpoly_mul(a, a, t, ctx);
        }

        ok = fq_nmod_mpoly_factor(f, a, ctx);
        fq_nmod_mpoly_factor_sort(f, ctx);
        fq_nmod_mpoly_factor_expand(t, f, ctx);
        if (!ok || !fq_nmod_mpoly_equal(t, a, ctx))
        {
            flint_printf("FAIL: fq_nmod_mpoly_factor\n");
            fflush(stdout);
            flint_abort();
        }

        ok = fq_nmod_mpoly_factor_wang(g, a, ctx);
        fq_nmod_mpoly_factor_sort(g, ctx);
        if (!ok || fq_nmod_mpoly_factor_cmp(f, g, ctx) != 0)
        {
            flint_printf("FAIL: fq_nmod_mpoly_factor_wang\n");
            fflush(stdout);
            flint_abort();
        }

        ok = fq_nmod_mpoly_factor_zassenhaus(g, a, ctx);
        fq_nmod_mpoly_factor_sort(g, ctx);
        if (!ok || fq_nmod_mpoly_factor_cmp(f, g, ctx) != 0)
        {
            flint_printf("FAIL: fq_nmod_mpoly_factor_zassenhaus\n");
            fflush(stdout);
            flint_abort();
        }

        ok = fq_nmod_mpoly_factor_zippel(g, a, ctx);
        fq_nmod_mpoly_factor_sort(g, ctx);
        if (!ok || fq_nmod_mpoly_factor_cmp(f, g, ctx) != 0)
        {
            flint_printf("FAIL: fq_nmod_mpoly_factor_zippel\n");
            fflush(stdout);
            flint_abort();
        }

        fq_nmod_mpoly_factor_clear(f, ctx);
        fq_nmod_mpoly_factor_clear(g, ctx);
        fq_nmod_mpoly_clear(a, ctx);
        fq_nmod_mpoly_clear(t, ctx);
        fq_nmod_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
