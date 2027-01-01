/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "gr_mpoly.h"

/* the elementary symmetric polynomials: prod_i (1 + t x_i) = sum_k e_k t^k,
   checked by evaluating at random points of Z; is_square on squares */
TEST_FUNCTION_START(gr_mpoly_symmetric, state)
{
    slong iter;

    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t ZZ;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t e, P, T;
        slong nvars = 1 + n_randint(state, 6), n, i, k;
        slong vars[8];
        fmpz * x;
        fmpz_t v, t, s, prod;

        gr_ctx_init_fmpz(ZZ);
        gr_mpoly_ctx_init(ctx, ZZ, nvars, mpoly_ordering_randtest(state));
        gr_mpoly_init(e, ctx);
        gr_mpoly_init(P, ctx);
        gr_mpoly_init(T, ctx);
        x = _fmpz_vec_init(nvars);
        fmpz_init(v);
        fmpz_init(t);
        fmpz_init(s);
        fmpz_init(prod);

        /* n distinct variables in a random order */
        n = n_randint(state, nvars + 1);
        for (i = 0; i < nvars; i++)
            vars[i] = i;
        for (i = nvars - 1; i > 0; i--)
        {
            slong j = n_randint(state, i + 1);
            FLINT_SWAP(slong, vars[i], vars[j]);
        }

        for (i = 0; i < nvars; i++)
            fmpz_set_si(x + i, (slong) n_randint(state, 21) - 10);
        fmpz_set_si(t, (slong) n_randint(state, 7) - 3);

        /* sum_k e_k(x) t^k */
        fmpz_zero(s);
        for (k = 0; k <= n + 1; k++)
        {
            fmpz_t tk;
            GR_MUST_SUCCEED(gr_mpoly_symmetric_gens(e, k, vars, n, ctx));
            fmpz_bin_uiui(v, n, k);
            if (gr_mpoly_is_canonical(e, ctx) != T_TRUE ||
                (k <= n && fmpz_cmp_si(v, e->length) != 0) || (k > n && e->length != 0))
            {
                flint_printf("FAIL: e_%wd in %wd variables: %wd terms\n", k, n, e->length);
                flint_abort();
            }
            GR_MUST_SUCCEED(gr_mpoly_evaluate(v, e, x, ctx));
            fmpz_init(tk);
            fmpz_pow_ui(tk, t, k);
            fmpz_addmul(s, v, tk);
            fmpz_clear(tk);
        }

        fmpz_one(prod);
        for (i = 0; i < n; i++)
        {
            fmpz_mul(v, t, x + vars[i]);
            fmpz_add_ui(v, v, 1);
            fmpz_mul(prod, prod, v);
        }
        if (!fmpz_equal(s, prod))
        {
            flint_printf("FAIL: sum of e_k t^k\n");
            flint_abort();
        }

        /* all variables; e_k^2 is a square, and e_1 (with n >= 1) not */
        k = n_randint(state, nvars + 1);
        GR_MUST_SUCCEED(gr_mpoly_symmetric(e, k, ctx));
        GR_MUST_SUCCEED(gr_mpoly_mul(P, e, e, ctx));
        if (gr_mpoly_is_square(P, ctx) != T_TRUE)
        {
            flint_printf("FAIL: is_square\n");
            flint_abort();
        }
        GR_MUST_SUCCEED(gr_mpoly_symmetric(e, 1, ctx));
        if (gr_mpoly_is_square(e, ctx) != T_FALSE)
        {
            flint_printf("FAIL: e_1 is not a square\n");
            flint_abort();
        }

        _fmpz_vec_clear(x, nvars);
        fmpz_clear(v);
        fmpz_clear(t);
        fmpz_clear(s);
        fmpz_clear(prod);
        gr_mpoly_clear(e, ctx);
        gr_mpoly_clear(P, ctx);
        gr_mpoly_clear(T, ctx);
        gr_mpoly_ctx_clear(ctx);
        gr_ctx_clear(ZZ);
    }

    TEST_FUNCTION_END(state);
}
