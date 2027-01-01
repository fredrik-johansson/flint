/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "helpers.h"

/* to_univar and back, the term accessors of the univariate form, and
   degree_fits_si */
TEST_FUNCTION_START(fq_zech_mpoly_univar, state)
{
    slong i, j;

    for (i = 0; i < 100 * flint_test_multiplier(); i++)
    {
        fq_zech_mpoly_ctx_t ctx;
        fq_zech_mpoly_t a, b, c, t;
        fq_zech_mpoly_univar_t U;
        slong var;

        _zech_ctx_rand(ctx, state, 4);
        fq_zech_mpoly_init(a, ctx);
        fq_zech_mpoly_init(b, ctx);
        fq_zech_mpoly_init(c, ctx);
        fq_zech_mpoly_init(t, ctx);
        fq_zech_mpoly_univar_init(U, ctx);

        _zech_rand(a, state, n_randint(state, 30), _zech_expbound(state), ctx);
        var = n_randint(state, ctx->minfo->nvars);

        fq_zech_mpoly_to_univar(U, a, var, ctx);
        fq_zech_mpoly_univar_assert_canonical(U, ctx);
        ZECH_CHECK(fq_zech_mpoly_univar_degree_fits_si(U, ctx), "degree_fits_si");

        if (n_randint(state, 2))
            fq_zech_mpoly_from_univar(b, U, var, ctx);
        else
            fq_zech_mpoly_from_univar_bits(b, a->bits, U, var, ctx);
        fq_zech_mpoly_assert_canonical(b, ctx);
        ZECH_CHECK(fq_zech_mpoly_equal(a, b, ctx), "from_univar");

        /* a = sum of c_j x^e_j */
        fq_zech_mpoly_zero(b, ctx);
        for (j = 0; j < fq_zech_mpoly_univar_length(U, ctx); j++)
        {
            slong e = fq_zech_mpoly_univar_get_term_exp_si(U, j, ctx);
            fq_zech_mpoly_univar_get_term_coeff(c, U, j, ctx);
            ZECH_CHECK(c->length > 0 && fq_zech_mpoly_degree_si(c, var, ctx) == 0, "term coefficient");
            fq_zech_mpoly_gen(t, var, ctx);
            fq_zech_mpoly_pow_ui(t, t, e, ctx);
            fq_zech_mpoly_mul(t, t, c, ctx);
            fq_zech_mpoly_add(b, b, t, ctx);
            if (j > 0)
                ZECH_CHECK(e < fq_zech_mpoly_univar_get_term_exp_si(U, j - 1, ctx), "term exponents decrease");
        }
        ZECH_CHECK(fq_zech_mpoly_equal(a, b, ctx), "sum of the terms");

        if (fq_zech_mpoly_univar_length(U, ctx) > 0)
        {
            fq_zech_mpoly_univar_get_term_coeff(b, U, 0, ctx);
            fq_zech_mpoly_univar_swap_term_coeff(c, U, 0, ctx);
            ZECH_CHECK(fq_zech_mpoly_equal(b, c, ctx), "swap_term_coeff");
        }

        fq_zech_mpoly_univar_clear(U, ctx);
        fq_zech_mpoly_clear(a, ctx);
        fq_zech_mpoly_clear(b, ctx);
        fq_zech_mpoly_clear(c, ctx);
        fq_zech_mpoly_clear(t, ctx);
        fq_zech_mpoly_ctx_clear(ctx);
    }

    TEST_FUNCTION_END(state);
}
