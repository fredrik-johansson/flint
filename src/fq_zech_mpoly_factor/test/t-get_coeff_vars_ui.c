/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fq_zech.h"
#include "mpoly.h"
#include "fq_zech_mpoly.h"

/* fq_zech_mpoly has no test module of its own: this checks
   fq_zech_mpoly_get_coeff_vars_ui, f = sum_j C_j x_v^j over the
   coefficients C_j of x_v^j, in place and not */
TEST_FUNCTION_START(fq_zech_mpoly_get_coeff_vars_ui, state)
{
    slong i, j, k;

    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        fq_zech_mpoly_ctx_t ctx;
        fq_zech_mpoly_t f, g, h, m, t;
        fq_zech_t c;
        slong nvars, len, var;
        ulong e, expbound;
        ulong primes[] = {2, 3, 5, 7, 101};
        ulong q = primes[n_randint(state, 5)];

        nvars = 1 + n_randint(state, 4);
        fq_zech_mpoly_ctx_init_deg(ctx, nvars, mpoly_ordering_randtest(state),
                                   q, 1 + n_randint(state, q < 100 ? 3 : 1));
        fq_zech_mpoly_init(f, ctx);
        fq_zech_mpoly_init(g, ctx);
        fq_zech_mpoly_init(h, ctx);
        fq_zech_mpoly_init(m, ctx);
        fq_zech_mpoly_init(t, ctx);
        fq_zech_init(c, ctx->fqctx);

        /* f from random terms, some with large exponents */
        expbound = n_randint(state, 4) ? 1 + n_randint(state, 8) : 1000;
        len = n_randint(state, 30);
        fq_zech_mpoly_zero(f, ctx);
        for (j = 0; j < len; j++)
        {
            fq_zech_rand(c, state, ctx->fqctx);
            fq_zech_mpoly_set_fq_zech(m, c, ctx);
            for (k = 0; k < nvars; k++)
            {
                fq_zech_mpoly_gen(t, k, ctx);
                fq_zech_mpoly_pow_ui(t, t, n_randint(state, expbound), ctx);
                fq_zech_mpoly_mul(m, m, t, ctx);
            }
            fq_zech_mpoly_add(f, f, m, ctx);
        }

        var = n_randint(state, nvars);
        fq_zech_mpoly_zero(h, ctx);
        for (e = 0; e < expbound; e++)
        {
            if (n_randint(state, 2))
            {
                fq_zech_mpoly_get_coeff_vars_ui(g, f, &var, &e, 1, ctx);
            }
            else
            {
                fq_zech_mpoly_set(g, f, ctx);
                fq_zech_mpoly_get_coeff_vars_ui(g, g, &var, &e, 1, ctx);
            }
            fq_zech_mpoly_assert_canonical(g, ctx);

            if (fq_zech_mpoly_degree_si(g, var, ctx) > 0)
            {
                flint_printf("FAIL: coefficient involves the variable\n");
                flint_abort();
            }

            fq_zech_mpoly_gen(t, var, ctx);
            fq_zech_mpoly_pow_ui(t, t, e, ctx);
            fq_zech_mpoly_mul(t, t, g, ctx);
            fq_zech_mpoly_add(h, h, t, ctx);
        }

        if (!fq_zech_mpoly_equal(f, h, ctx))
        {
            flint_printf("FAIL: sum of the coefficients\n");
            fflush(stdout);
            flint_abort();
        }

        fq_zech_clear(c, ctx->fqctx);
        fq_zech_mpoly_clear(f, ctx);
        fq_zech_mpoly_clear(g, ctx);
        fq_zech_mpoly_clear(h, ctx);
        fq_zech_mpoly_clear(m, ctx);
        fq_zech_mpoly_clear(t, ctx);
        fq_zech_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
