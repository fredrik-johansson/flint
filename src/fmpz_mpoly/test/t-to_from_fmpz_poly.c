/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "mpoly.h"
#include "fmpz_poly.h"
#include "fmpz_mpoly.h"

TEST_FUNCTION_START(fmpz_mpoly_to_from_fmpz_poly, state)
{
    slong i;

    for (i = 0; i < 200 * flint_test_multiplier(); i++)
    {
        fmpz_mpoly_ctx_t ctx;
        fmpz_mpoly_t a, b, g;
        fmpz_poly_t p, q;
        slong var, shift, shift2;

        fmpz_mpoly_ctx_init_rand(ctx, state, 4);
        if (ctx->minfo->nvars < 1)
        {
            fmpz_mpoly_ctx_clear(ctx);
            continue;
        }

        fmpz_mpoly_init(a, ctx);
        fmpz_mpoly_init(b, ctx);
        fmpz_mpoly_init(g, ctx);
        fmpz_poly_init(p);
        fmpz_poly_init(q);

        var = n_randint(state, ctx->minfo->nvars);
        fmpz_poly_randtest(p, state, n_randint(state, 20), 1 + n_randint(state, 100));
        shift = n_randint(state, 50);

        /* a = p(x_var) x_var^shift, built independently */
        fmpz_mpoly_set_fmpz_poly(a, p, var, ctx);
        fmpz_mpoly_gen(g, var, ctx);
        fmpz_mpoly_pow_ui(g, g, shift, ctx);
        fmpz_mpoly_mul(a, a, g, ctx);

        fmpz_mpoly_from_fmpz_poly(b, p, shift, var, ctx);
        fmpz_mpoly_assert_canonical(b, ctx);
        if (!fmpz_mpoly_equal(a, b, ctx))
            TEST_FUNCTION_FAIL("from_fmpz_poly\n");

        /* back: q x^shift2 = a with shift2 the valuation of a */
        fmpz_mpoly_to_fmpz_poly(q, &shift2, a, var, ctx);
        if (fmpz_poly_is_zero(p))
        {
            if (!fmpz_poly_is_zero(q) || shift2 != 0)
                TEST_FUNCTION_FAIL("to_fmpz_poly of zero\n");
        }
        else
        {
            slong v = 0;
            while (fmpz_is_zero(p->coeffs + v))
                v++;
            fmpz_poly_shift_right(p, p, v);
            if (!fmpz_poly_equal(p, q) || shift2 != shift + v)
                TEST_FUNCTION_FAIL("to_fmpz_poly\n");
        }

        fmpz_mpoly_clear(a, ctx);
        fmpz_mpoly_clear(b, ctx);
        fmpz_mpoly_clear(g, ctx);
        fmpz_poly_clear(p);
        fmpz_poly_clear(q);
        fmpz_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
