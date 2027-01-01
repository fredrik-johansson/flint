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

    /* a step assumed irreducible which is not: the roots r of x^4 + 4 pi^4
       = (x^2 + 2 pi x + 2 pi^2)(x^2 - 2 pi x + 2 pi^2), adjoined as a
       dynamic step of degree 4 (the factoring degree limit of the root
       finding being low); the gcds of A = y^2 + 2 pi y + 2 pi^2 and
       B = (y - r)(y + 1) (y - r times x + 1 in two variables) are those over the field
       of r, whichever factor r is a root of */
    {
        gr_ctx_t C, Pol;
        gr_mpoly_ctx_t ctx;
        gr_mpoly_t A, B, G, E, X, Y, T;
        gr_poly_t a, b, g, e;
        gr_ptr pi, r, t;
        gr_vec_t roots;
        fmpz_vec_t mult;
        slong k;

        _gr_mpoly_flat_gcd_cutoffs = 0;
        gr_ctx_init_tca(C, QQ, 0);
        GR_MUST_SUCCEED(tca_ctx_set_option(C, GR_TOWER_OPT_ROOTS_FACTOR_DEGREE_LIMIT, 1));
        gr_ctx_init_gr_poly(Pol, C);
        GR_TMP_INIT3(pi, r, t, C);
        gr_vec_init(roots, 0, C);
        fmpz_vec_init(mult, 0);

        GR_MUST_SUCCEED(gr_pi(pi, C));
        {
            gr_poly_t p;
            gr_poly_init(p, C);
            GR_MUST_SUCCEED(gr_pow_ui(t, pi, 4, C));
            GR_MUST_SUCCEED(gr_mul_ui(t, t, 4, C));
            GR_MUST_SUCCEED(gr_poly_set_coeff_si(p, 4, 1, C));
            GR_MUST_SUCCEED(gr_poly_set_coeff_scalar(p, 0, t, C));
            GR_MUST_SUCCEED(gr_poly_roots(roots, mult, p, 0, C));
            gr_poly_clear(p, C);
        }
        if (roots->length != 4)
        {
            flint_printf("FAIL: roots of x^4 + 4 pi^4\n");
            flint_abort();
        }
        GR_MUST_SUCCEED(tca_ctx_set_option(C, GR_TOWER_OPT_ROOTS_FACTOR_DEGREE_LIMIT,
            gr_tower_option_default(GR_TOWER_OPT_ROOTS_FACTOR_DEGREE_LIMIT)));

        gr_mpoly_ctx_init(ctx, C, 2, ORD_LEX);
        gr_mpoly_init(A, ctx); gr_mpoly_init(B, ctx); gr_mpoly_init(G, ctx);
        gr_mpoly_init(E, ctx); gr_mpoly_init(X, ctx); gr_mpoly_init(Y, ctx);
        gr_mpoly_init(T, ctx);
        gr_poly_init(a, C); gr_poly_init(b, C); gr_poly_init(g, C); gr_poly_init(e, C);

        for (k = 0; k < 4; k++)
        {
            truth_t in1;

            GR_MUST_SUCCEED(gr_set(r, gr_vec_entry_ptr(roots, k, C), C));

            /* whether r is a root of the first factor */
            /* one variable */
            GR_MUST_SUCCEED(gr_mul(t, pi, pi, C));
            GR_MUST_SUCCEED(gr_mul_ui(t, t, 2, C));
            GR_MUST_SUCCEED(gr_poly_set_coeff_scalar(a, 0, t, C));
            GR_MUST_SUCCEED(gr_mul_ui(t, pi, 2, C));
            GR_MUST_SUCCEED(gr_poly_set_coeff_scalar(a, 1, t, C));
            GR_MUST_SUCCEED(gr_poly_set_coeff_si(a, 2, 1, C));
            GR_MUST_SUCCEED(gr_neg(t, r, C));
            GR_MUST_SUCCEED(gr_poly_zero(b, C));
            GR_MUST_SUCCEED(gr_poly_set_coeff_scalar(b, 0, t, C));
            GR_MUST_SUCCEED(gr_poly_set_coeff_si(b, 1, 1, C));
            GR_MUST_SUCCEED(gr_poly_set(e, b, C));
            {
                /* b = (y - r)(y + 1) */
                gr_poly_t u;
                gr_poly_init(u, C);
                GR_MUST_SUCCEED(gr_poly_set_coeff_si(u, 0, 1, C));
                GR_MUST_SUCCEED(gr_poly_set_coeff_si(u, 1, 1, C));
                GR_MUST_SUCCEED(gr_poly_mul(b, b, u, C));
                gr_poly_clear(u, C);
            }
            GR_MUST_SUCCEED(gr_poly_gcd(g, a, b, C));
            /* t = r^2 + 2 pi r + 2 pi^2 */
            {
                gr_ptr u;
                GR_TMP_INIT(u, C);
                GR_MUST_SUCCEED(gr_mul(t, r, r, C));
                GR_MUST_SUCCEED(gr_mul(u, pi, r, C));
                GR_MUST_SUCCEED(gr_mul_ui(u, u, 2, C));
                GR_MUST_SUCCEED(gr_add(t, t, u, C));
                GR_MUST_SUCCEED(gr_mul(u, pi, pi, C));
                GR_MUST_SUCCEED(gr_mul_ui(u, u, 2, C));
                GR_MUST_SUCCEED(gr_add(t, t, u, C));
                GR_TMP_CLEAR(u, C);
            }
            in1 = gr_is_zero(t, C);
            if (in1 == T_UNKNOWN)
            {
                flint_printf("FAIL: zero test\n");
                flint_abort();
            }

            if (in1 != T_TRUE)
                GR_MUST_SUCCEED(gr_poly_one(e, C));
            if (gr_poly_equal(g, e, C) != T_TRUE)
            {
                flint_printf("FAIL: gcd over a reducible step (root %wd)\n", k);
                flint_abort();
            }

            /* two variables: A (x + 1), B (x + 1) */
            GR_MUST_SUCCEED(gr_mpoly_gen(X, 0, ctx));
            GR_MUST_SUCCEED(gr_mpoly_gen(Y, 1, ctx));
            GR_MUST_SUCCEED(gr_mpoly_mul(A, Y, Y, ctx));
            GR_MUST_SUCCEED(gr_mul_ui(t, pi, 2, C));
            GR_MUST_SUCCEED(gr_mpoly_mul_scalar(T, Y, t, ctx));
            GR_MUST_SUCCEED(gr_mpoly_add(A, A, T, ctx));
            GR_MUST_SUCCEED(gr_mul(t, pi, pi, C));
            GR_MUST_SUCCEED(gr_mul_ui(t, t, 2, C));
            GR_MUST_SUCCEED(gr_mpoly_set_scalar(T, t, ctx));
            GR_MUST_SUCCEED(gr_mpoly_add(A, A, T, ctx));
            GR_MUST_SUCCEED(gr_mpoly_set_scalar(T, r, ctx));
            GR_MUST_SUCCEED(gr_mpoly_sub(B, Y, T, ctx));
            GR_MUST_SUCCEED(gr_mpoly_one(T, ctx));
            GR_MUST_SUCCEED(gr_mpoly_add(T, X, T, ctx));
            if (in1 == T_TRUE)
                GR_MUST_SUCCEED(gr_mpoly_mul(E, B, T, ctx));
            else
                GR_MUST_SUCCEED(gr_mpoly_set(E, T, ctx));
            GR_MUST_SUCCEED(gr_mpoly_mul(A, A, T, ctx));
            GR_MUST_SUCCEED(gr_mpoly_mul(B, B, T, ctx));
            GR_MUST_SUCCEED(gr_mpoly_gcd(G, A, B, ctx));
            if (gr_mpoly_equal(G, E, ctx) != T_TRUE)
            {
                flint_printf("FAIL: bivariate gcd over a reducible step (root %wd)\n", k);
                flint_printf("G = "); gr_mpoly_print_pretty(G, ctx); flint_printf("\n");
                flint_printf("E = "); gr_mpoly_print_pretty(E, ctx); flint_printf("\n");
                flint_abort();
            }
        }

        /* with Gamma(1/5), which is not known to be transcendental, let
           alone independent of pi: the generic algorithms (zero tests
           decided numerically), not the modular one, which would assume
           the independence */
        {
            GR_MUST_SUCCEED(gr_set_ui(t, 1, C));
            GR_MUST_SUCCEED(gr_div_ui(t, t, 5, C));
            GR_MUST_SUCCEED(gr_gamma(t, t, C));
            GR_MUST_SUCCEED(gr_mul(t, t, pi, C));
            GR_MUST_SUCCEED(gr_mpoly_set_scalar(T, t, ctx));
            GR_MUST_SUCCEED(gr_mpoly_gen(Y, 1, ctx));
            GR_MUST_SUCCEED(gr_mpoly_gen(X, 0, ctx));
            GR_MUST_SUCCEED(gr_mpoly_sub(E, Y, T, ctx));        /* y - Gamma(1/5) pi */
            GR_MUST_SUCCEED(gr_mpoly_add(E, E, X, ctx));        /* x + y - Gamma(1/5) pi */
            GR_MUST_SUCCEED(gr_mpoly_one(A, ctx));
            GR_MUST_SUCCEED(gr_mpoly_add(A, A, Y, ctx));
            GR_MUST_SUCCEED(gr_mpoly_mul(A, A, E, ctx));
            GR_MUST_SUCCEED(gr_mpoly_add(B, Y, T, ctx));
            GR_MUST_SUCCEED(gr_mpoly_mul(B, B, E, ctx));
            GR_MUST_SUCCEED(gr_mpoly_gcd(G, A, B, ctx));
            if (gr_mpoly_equal(G, E, ctx) != T_TRUE)
            {
                flint_printf("FAIL: gcd with Gamma(1/5)\n");
                flint_printf("G = "); gr_mpoly_print_pretty(G, ctx); flint_printf("\n");
                flint_abort();
            }
        }

        gr_mpoly_clear(A, ctx); gr_mpoly_clear(B, ctx); gr_mpoly_clear(G, ctx);
        gr_mpoly_clear(E, ctx); gr_mpoly_clear(X, ctx); gr_mpoly_clear(Y, ctx);
        gr_mpoly_clear(T, ctx);
        gr_poly_clear(a, C); gr_poly_clear(b, C); gr_poly_clear(g, C); gr_poly_clear(e, C);
        gr_mpoly_ctx_clear(ctx);
        gr_vec_clear(roots, C);
        fmpz_vec_clear(mult);
        GR_TMP_CLEAR3(pi, r, t, C);
        gr_ctx_clear(Pol);
        gr_ctx_clear(C);
        _gr_mpoly_flat_gcd_cutoffs = 1;
    }

    gr_ctx_clear(QQ);

    TEST_FUNCTION_END(state);
}
