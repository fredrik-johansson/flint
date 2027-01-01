/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpq_mpoly.h"

/* The algorithm-specific GCD functions are wrappers of the generic GCD
   (gr_mpoly_gcd, tested on its own): they agree with fmpq_mpoly_gcd, which
   the gcd divides the inputs and is divisible by a known common factor;
   in place too. */
TEST_FUNCTION_START(fmpq_mpoly_gcd_algorithms, state)
{
    slong i;

    for (i = 0; i < 50 * flint_test_multiplier(); i++)
    {
        fmpq_mpoly_ctx_t ctx;
        fmpq_mpoly_t a, b, t, g, h, q;
        ulong e = n_randint(state, 4) ? 2 + n_randint(state, 8) : 2 + n_randint(state, 60);
        int ok;

        fmpq_mpoly_ctx_init_rand(ctx, state, 5);

        fmpq_mpoly_init(a, ctx);
        fmpq_mpoly_init(b, ctx);
        fmpq_mpoly_init(t, ctx);
        fmpq_mpoly_init(g, ctx);
        fmpq_mpoly_init(h, ctx);
        fmpq_mpoly_init(q, ctx);

        fmpq_mpoly_randtest_bound(a, state, n_randint(state, 20), 1 + n_randint(state, 100), e, ctx);
        fmpq_mpoly_randtest_bound(b, state, n_randint(state, 20), 1 + n_randint(state, 100), e, ctx);
        fmpq_mpoly_randtest_bound(t, state, 1 + n_randint(state, 10), 1 + n_randint(state, 100), e, ctx);
        fmpq_mpoly_mul(a, a, t, ctx);
        fmpq_mpoly_mul(b, b, t, ctx);

        ok = fmpq_mpoly_gcd(g, a, b, ctx);
        fmpq_mpoly_assert_canonical(g, ctx);
        if (!ok || (!fmpq_mpoly_is_zero(g, ctx) &&
                    (!fmpq_mpoly_divides(q, a, g, ctx) || !fmpq_mpoly_divides(q, b, g, ctx) ||
                     (!fmpq_mpoly_is_zero(t, ctx) && !fmpq_mpoly_divides(q, g, t, ctx)))))
        {
            flint_printf("FAIL: fmpq_mpoly_gcd\n");
            fflush(stdout);
            flint_abort();
        }

        if (!fmpq_mpoly_is_zero(a, ctx) && !fmpq_mpoly_is_zero(b, ctx))
        {

            ok = fmpq_mpoly_gcd_brown(h, a, b, ctx);
            fmpq_mpoly_assert_canonical(h, ctx);
            if (!ok || !fmpq_mpoly_equal(h, g, ctx))
            {
                flint_printf("FAIL: fmpq_mpoly_gcd_brown\n");
                fflush(stdout);
                flint_abort();
            }

            ok = fmpq_mpoly_gcd_hensel(h, a, b, ctx);
            fmpq_mpoly_assert_canonical(h, ctx);
            if (!ok || !fmpq_mpoly_equal(h, g, ctx))
            {
                flint_printf("FAIL: fmpq_mpoly_gcd_hensel\n");
                fflush(stdout);
                flint_abort();
            }

            ok = fmpq_mpoly_gcd_zippel(h, a, b, ctx);
            fmpq_mpoly_assert_canonical(h, ctx);
            if (!ok || !fmpq_mpoly_equal(h, g, ctx))
            {
                flint_printf("FAIL: fmpq_mpoly_gcd_zippel\n");
                fflush(stdout);
                flint_abort();
            }

            ok = fmpq_mpoly_gcd_zippel2(h, a, b, ctx);
            fmpq_mpoly_assert_canonical(h, ctx);
            if (!ok || !fmpq_mpoly_equal(h, g, ctx))
            {
                flint_printf("FAIL: fmpq_mpoly_gcd_zippel2\n");
                fflush(stdout);
                flint_abort();
            }

            /* in place */
            fmpq_mpoly_set(h, a, ctx);
            ok = fmpq_mpoly_gcd_zippel2(h, h, b, ctx);
            if (!ok || !fmpq_mpoly_equal(h, g, ctx))
            {
                flint_printf("FAIL: aliasing\n");
                fflush(stdout);
                flint_abort();
            }
        }

        fmpq_mpoly_clear(a, ctx);
        fmpq_mpoly_clear(b, ctx);
        fmpq_mpoly_clear(t, ctx);
        fmpq_mpoly_clear(g, ctx);
        fmpq_mpoly_clear(h, ctx);
        fmpq_mpoly_clear(q, ctx);
        fmpq_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
