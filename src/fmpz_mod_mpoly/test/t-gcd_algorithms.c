/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz_mod_mpoly.h"

/* The algorithm-specific GCD functions are wrappers of the generic GCD
   (gr_mpoly_gcd, tested on its own): they agree with fmpz_mod_mpoly_gcd, which
   the gcd divides the inputs and is divisible by a known common factor;
   in place too. */
TEST_FUNCTION_START(fmpz_mod_mpoly_gcd_algorithms, state)
{
    slong i;

    for (i = 0; i < 50 * flint_test_multiplier(); i++)
    {
        fmpz_mod_mpoly_ctx_t ctx;
        fmpz_mod_mpoly_t a, b, t, g, h, q;
        ulong e = n_randint(state, 4) ? 2 + n_randint(state, 8) : 2 + n_randint(state, 60);
        int ok;

        fmpz_mod_mpoly_ctx_init_rand_bits_prime(ctx, state, 5, 2 + n_randint(state, 200));

        fmpz_mod_mpoly_init(a, ctx);
        fmpz_mod_mpoly_init(b, ctx);
        fmpz_mod_mpoly_init(t, ctx);
        fmpz_mod_mpoly_init(g, ctx);
        fmpz_mod_mpoly_init(h, ctx);
        fmpz_mod_mpoly_init(q, ctx);

        fmpz_mod_mpoly_randtest_bound(a, state, n_randint(state, 20), e, ctx);
        fmpz_mod_mpoly_randtest_bound(b, state, n_randint(state, 20), e, ctx);
        fmpz_mod_mpoly_randtest_bound(t, state, 1 + n_randint(state, 10), e, ctx);
        fmpz_mod_mpoly_mul(a, a, t, ctx);
        fmpz_mod_mpoly_mul(b, b, t, ctx);

        ok = fmpz_mod_mpoly_gcd(g, a, b, ctx);
        fmpz_mod_mpoly_assert_canonical(g, ctx);
        if (!ok || (!fmpz_mod_mpoly_is_zero(g, ctx) &&
                    (!fmpz_mod_mpoly_divides(q, a, g, ctx) || !fmpz_mod_mpoly_divides(q, b, g, ctx) ||
                     (!fmpz_mod_mpoly_is_zero(t, ctx) && !fmpz_mod_mpoly_divides(q, g, t, ctx)))))
        {
            flint_printf("FAIL: fmpz_mod_mpoly_gcd\n");
            fflush(stdout);
            flint_abort();
        }

        if (!fmpz_mod_mpoly_is_zero(a, ctx) && !fmpz_mod_mpoly_is_zero(b, ctx))
        {

            ok = fmpz_mod_mpoly_gcd_brown(h, a, b, ctx);
            fmpz_mod_mpoly_assert_canonical(h, ctx);
            if (!ok || !fmpz_mod_mpoly_equal(h, g, ctx))
            {
                flint_printf("FAIL: fmpz_mod_mpoly_gcd_brown\n");
                fflush(stdout);
                flint_abort();
            }

            ok = fmpz_mod_mpoly_gcd_hensel(h, a, b, ctx);
            fmpz_mod_mpoly_assert_canonical(h, ctx);
            if (!ok || !fmpz_mod_mpoly_equal(h, g, ctx))
            {
                flint_printf("FAIL: fmpz_mod_mpoly_gcd_hensel\n");
                fflush(stdout);
                flint_abort();
            }

            ok = fmpz_mod_mpoly_gcd_zippel(h, a, b, ctx);
            fmpz_mod_mpoly_assert_canonical(h, ctx);
            if (!ok || !fmpz_mod_mpoly_equal(h, g, ctx))
            {
                flint_printf("FAIL: fmpz_mod_mpoly_gcd_zippel\n");
                fflush(stdout);
                flint_abort();
            }

            ok = fmpz_mod_mpoly_gcd_zippel2(h, a, b, ctx);
            fmpz_mod_mpoly_assert_canonical(h, ctx);
            if (!ok || !fmpz_mod_mpoly_equal(h, g, ctx))
            {
                flint_printf("FAIL: fmpz_mod_mpoly_gcd_zippel2\n");
                fflush(stdout);
                flint_abort();
            }

            /* in place */
            fmpz_mod_mpoly_set(h, a, ctx);
            ok = fmpz_mod_mpoly_gcd_zippel2(h, h, b, ctx);
            if (!ok || !fmpz_mod_mpoly_equal(h, g, ctx))
            {
                flint_printf("FAIL: aliasing\n");
                fflush(stdout);
                flint_abort();
            }
        }

        fmpz_mod_mpoly_clear(a, ctx);
        fmpz_mod_mpoly_clear(b, ctx);
        fmpz_mod_mpoly_clear(t, ctx);
        fmpz_mod_mpoly_clear(g, ctx);
        fmpz_mod_mpoly_clear(h, ctx);
        fmpz_mod_mpoly_clear(q, ctx);
        fmpz_mod_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
