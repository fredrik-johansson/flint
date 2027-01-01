/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mpoly.h"
#include "tca.h"

/*
    The modular gcds over the tca fields (through the flat fields of the
    towers of the coefficients), compared with the subresultants and
    Brown's algorithm over the field; without the size cutoffs and with
    small primes in part of the iterations.
*/

/* a random constant: small integer combination of some of 1, sqrt(2),
   sqrt(3), 2^(1/3), i, pi, sqrt(pi) */
static void
_tg_const(gr_ptr c, flint_rand_t state, gr_srcptr gens, slong ngens, gr_ctx_t K)
{
    gr_ptr t;
    slong j;
    GR_TMP_INIT(t, K);
    GR_MUST_SUCCEED(gr_set_si(c, (slong) n_randint(state, 7) - 3, K));
    for (j = 0; j < ngens; j++)
    {
        if (n_randint(state, 2))
            continue;
        GR_MUST_SUCCEED(gr_mul_si(t, GR_ENTRY(gens, j, K->sizeof_elem), (slong) n_randint(state, 5) - 2, K));
        GR_MUST_SUCCEED(gr_add(c, c, t, K));
    }
    GR_TMP_CLEAR(t, K);
}

TEST_FUNCTION_START(tca_gcd_modular, state)
{
    gr_ctx_t QQ;
    slong iter;

    gr_ctx_init_fmpq(QQ);

    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        gr_ctx_t K;
        gr_ptr gens;
        slong ngens, i, j, which = n_randint(state, 5);
        int small = n_randint(state, 3) == 0;

        gr_ctx_init_tca(K, QQ, 0);
        gens = gr_heap_init_vec(3, K);

        /* the generators of the coefficients */
        switch (which)
        {
            case 0:
                GR_MUST_SUCCEED(gr_set_ui(gens, 2, K));
                GR_MUST_SUCCEED(gr_sqrt(gens, gens, K));
                ngens = 1;
                break;
            case 1:
                GR_MUST_SUCCEED(gr_set_ui(gens, 2, K));
                GR_MUST_SUCCEED(gr_sqrt(gens, gens, K));
                GR_MUST_SUCCEED(gr_set_ui(GR_ENTRY(gens, 1, K->sizeof_elem), 3, K));
                GR_MUST_SUCCEED(gr_sqrt(GR_ENTRY(gens, 1, K->sizeof_elem), GR_ENTRY(gens, 1, K->sizeof_elem), K));
                GR_MUST_SUCCEED(gr_i(GR_ENTRY(gens, 2, K->sizeof_elem), K));
                ngens = 3;
                break;
            case 2:
                GR_MUST_SUCCEED(gr_set_ui(gens, 2, K));
                GR_MUST_SUCCEED(gr_set_str(gens, "2^(1/3)", K));
                ngens = 1;
                break;
            case 3:
                GR_MUST_SUCCEED(gr_pi(gens, K));
                ngens = 1;
                break;
            default:
                GR_MUST_SUCCEED(gr_pi(gens, K));
                GR_MUST_SUCCEED(gr_sqrt(GR_ENTRY(gens, 1, K->sizeof_elem), gens, K));
                GR_MUST_SUCCEED(gr_set_ui(GR_ENTRY(gens, 2, K->sizeof_elem), 2, K));
                GR_MUST_SUCCEED(gr_sqrt(GR_ENTRY(gens, 2, K->sizeof_elem), GR_ENTRY(gens, 2, K->sizeof_elem), K));
                ngens = 3;
                break;
        }

        _gr_mpoly_flat_gcd_cutoffs = n_randint(state, 2);
        _gr_mpoly_flat_gcd_prime_bits = small ? 12 + n_randint(state, 8) : 0;

        /* univariate */
        {
            gr_poly_t a, b, g, ga, gb, d, d2;
            gr_ptr c;

            gr_poly_init(a, K);
            gr_poly_init(b, K);
            gr_poly_init(g, K);
            gr_poly_init(ga, K);
            gr_poly_init(gb, K);
            gr_poly_init(d, K);
            gr_poly_init(d2, K);
            c = gr_heap_init(K);

            for (i = 0; i < 1 + (slong) n_randint(state, 4); i++)
            {
                _tg_const(c, state, gens, ngens, K);
                GR_MUST_SUCCEED(gr_poly_set_coeff_scalar(g, i, c, K));
            }
            for (i = 0; i < 1 + (slong) n_randint(state, 4); i++)
            {
                _tg_const(c, state, gens, ngens, K);
                GR_MUST_SUCCEED(gr_poly_set_coeff_scalar(a, i, c, K));
            }
            for (i = 0; i < 1 + (slong) n_randint(state, 4); i++)
            {
                _tg_const(c, state, gens, ngens, K);
                GR_MUST_SUCCEED(gr_poly_set_coeff_scalar(b, i, c, K));
            }
            GR_MUST_SUCCEED(gr_poly_mul(ga, g, a, K));
            GR_MUST_SUCCEED(gr_poly_mul(gb, g, b, K));

            if (gr_poly_gcd(d, ga, gb, K) == GR_SUCCESS &&
                gr_poly_gcd_wrapper((gr_method_poly_gcd_op) _gr_poly_gcd_subresultant, 1, d2, ga, gb, K) == GR_SUCCESS &&
                gr_poly_equal(d, d2, K) == T_FALSE)
            {
                flint_printf("FAIL: univariate gcd (%wd)\n", which);
                flint_printf("ga = "); gr_poly_print(ga, K); flint_printf("\n");
                flint_printf("gb = "); gr_poly_print(gb, K); flint_printf("\n");
                flint_printf("d = "); gr_poly_print(d, K); flint_printf("\n");
                flint_printf("d2 = "); gr_poly_print(d2, K); flint_printf("\n");
                flint_abort();
            }

            gr_poly_clear(a, K);
            gr_poly_clear(b, K);
            gr_poly_clear(g, K);
            gr_poly_clear(ga, K);
            gr_poly_clear(gb, K);
            gr_poly_clear(d, K);
            gr_poly_clear(d2, K);
            gr_heap_clear(c, K);
        }

        /* bivariate, with the cofactors */
        if (n_randint(state, 2))
        {
            gr_mpoly_ctx_t ctx;
            gr_mpoly_t a, b, g, h, h2, abar, bbar, t;
            gr_ptr c;
            ulong e[2];

            gr_mpoly_ctx_init(ctx, K, 2, mpoly_ordering_randtest(state));
            gr_mpoly_init(a, ctx);
            gr_mpoly_init(b, ctx);
            gr_mpoly_init(g, ctx);
            gr_mpoly_init(h, ctx);
            gr_mpoly_init(h2, ctx);
            gr_mpoly_init(abar, ctx);
            gr_mpoly_init(bbar, ctx);
            gr_mpoly_init(t, ctx);
            c = gr_heap_init(K);

            for (j = 0; j < 3; j++)
            {
                gr_mpoly_struct * P = (j == 0) ? g : ((j == 1) ? a : b);
                for (i = 0; i < 1 + (slong) n_randint(state, 4); i++)
                {
                    e[0] = n_randint(state, 3);
                    e[1] = n_randint(state, 3);
                    _tg_const(c, state, gens, ngens, K);
                    GR_MUST_SUCCEED(gr_mpoly_set_coeff_scalar_ui(P, c, e, ctx));
                }
            }
            GR_MUST_SUCCEED(gr_mpoly_mul(a, a, g, ctx));
            GR_MUST_SUCCEED(gr_mpoly_mul(b, b, g, ctx));

            if (gr_mpoly_gcd_cofactors(h, abar, bbar, a, b, ctx) == GR_SUCCESS)
            {
                GR_MUST_SUCCEED(gr_mpoly_mul(t, h, abar, ctx));
                if (gr_mpoly_equal(t, a, ctx) == T_FALSE)
                {
                    flint_printf("FAIL: cofactor\n");
                    flint_abort();
                }
                GR_MUST_SUCCEED(gr_mpoly_mul(t, h, bbar, ctx));
                if (gr_mpoly_equal(t, b, ctx) == T_FALSE)
                {
                    flint_printf("FAIL: cofactor\n");
                    flint_abort();
                }
                if (gr_mpoly_gcd_cofactors_generic(h2, NULL, NULL, a, b, ctx) == GR_SUCCESS &&
                    gr_mpoly_equal(h, h2, ctx) == T_FALSE)
                {
                    flint_printf("FAIL: bivariate gcd (%wd)\n", which);
                    flint_printf("a = "); gr_mpoly_print_pretty(a, ctx); flint_printf("\n");
                    flint_printf("b = "); gr_mpoly_print_pretty(b, ctx); flint_printf("\n");
                    flint_printf("h = "); gr_mpoly_print_pretty(h, ctx); flint_printf("\n");
                    flint_printf("h2 = "); gr_mpoly_print_pretty(h2, ctx); flint_printf("\n");
                    flint_abort();
                }
            }

            gr_mpoly_clear(a, ctx);
            gr_mpoly_clear(b, ctx);
            gr_mpoly_clear(g, ctx);
            gr_mpoly_clear(h, ctx);
            gr_mpoly_clear(h2, ctx);
            gr_mpoly_clear(abar, ctx);
            gr_mpoly_clear(bbar, ctx);
            gr_mpoly_clear(t, ctx);
            gr_heap_clear(c, K);
            gr_mpoly_ctx_clear(ctx);
        }

        _gr_mpoly_flat_gcd_cutoffs = 1;
        _gr_mpoly_flat_gcd_prime_bits = 0;

        gr_heap_clear_vec(gens, 3, K);
        gr_ctx_clear(K);
    }

    gr_ctx_clear(QQ);

    TEST_FUNCTION_END(state);
}
