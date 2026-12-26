/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "arb_poly.h"
#include "acb_poly.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"

/* arb_hypgeom_gamma_{upper,lower}_series against the acb versions, and
   the derivative of the regularized = 2 forms against the closed forms
   d/dz z^(-s) Gamma(s, z) = -z^(-s-1) (s Gamma(s, z) + z^s e^(-z)),
   d/dz gamma*(s, z) = -z^(-s-1) (s P(s, z) - z^s e^(-z) / Gamma(s)) */
TEST_FUNCTION_START(arb_hypgeom_gamma_incomplete_series, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_poly_t h, g;
        acb_poly_t H, G;
        arb_t s, d, t, u;
        acb_t S;
        slong n, prec, k;
        int upper, reg;

        arb_poly_init(h); arb_poly_init(g);
        acb_poly_init(H); acb_poly_init(G);
        arb_init(s); arb_init(d); arb_init(t); arb_init(u);
        acb_init(S);

        prec = 32 + n_randint(state, 200);
        n = 1 + n_randint(state, 6);
        upper = n_randint(state, 2);
        reg = n_randint(state, 3);

        arb_set_si(s, (slong) n_randint(state, 40) - 10);
        arb_mul_2exp_si(s, s, -(slong) n_randint(state, 3));
        /* h = h0 + x + ..., h0 > 0 */
        arb_poly_randtest(h, state, 1 + n_randint(state, 5), prec, 4);
        arb_set_ui(t, 1 + n_randint(state, 30));
        arb_mul_2exp_si(t, t, -2);
        arb_poly_set_coeff_arb(h, 0, t);
        arb_poly_set_coeff_si(h, 1, 1);

        if (upper)
            arb_hypgeom_gamma_upper_series(g, s, h, reg, n, prec);
        else
            arb_hypgeom_gamma_lower_series(g, s, h, reg, n, prec);

        acb_poly_set_arb_poly(H, h);
        acb_set_arb(S, s);
        if (upper)
            acb_hypgeom_gamma_upper_series(G, S, H, reg, n, prec);
        else
            acb_hypgeom_gamma_lower_series(G, S, H, reg, n, prec);

        for (k = 0; k < n; k++)
        {
            acb_t c;
            arb_t a;
            acb_init(c); arb_init(a);
            acb_poly_get_coeff_acb(c, G, k);
            arb_poly_get_coeff_arb(a, g, k);
            if (!arb_overlaps(a, acb_realref(c)))
            {
                flint_printf("FAIL: against acb\n");
                flint_printf("upper = %d, reg = %d, n = %wd, k = %wd\n", upper, reg, n, k);
                flint_printf("s = "); arb_printd(s, 20); flint_printf("\n");
                flint_printf("h = "); arb_poly_printd(h, 20); flint_printf("\n");
                flint_printf("g = "); arb_poly_printd(g, 20); flint_printf("\n");
                flint_printf("G = "); acb_poly_printd(G, 20); flint_printf("\n");
                flint_abort();
            }
            acb_clear(c); arb_clear(a);
        }

        /* the first derivative of the regularized = 2 forms in z at
           h0, with h = h0 + x (the coefficient of x is the derivative) */
        if (reg == 2 && n >= 2 && h->length == 2)
        {
            arb_poly_get_coeff_arb(t, h, 0);
            /* z^s e^(-z) */
            arb_pow(u, t, s, prec);
            arb_neg(d, t);
            arb_exp(d, d, prec);
            arb_mul(u, u, d, prec);
            if (upper)
            {
                arb_hypgeom_gamma_upper(d, s, t, 0, prec);
                arb_mul(d, d, s, prec);
                arb_add(d, d, u, prec);
            }
            else
            {
                arb_hypgeom_gamma_lower(d, s, t, 1, prec);
                arb_mul(d, d, s, prec);
                arb_rgamma(acb_realref(S), s, prec);
                arb_mul(u, u, acb_realref(S), prec);
                arb_sub(d, d, u, prec);
            }
            arb_add_ui(u, s, 1, prec);
            arb_neg(u, u);
            arb_pow(u, t, u, prec);
            arb_mul(d, d, u, prec);
            arb_neg(d, d);

            arb_poly_get_coeff_arb(u, g, 1);
            if (!arb_overlaps(u, d))
            {
                flint_printf("FAIL: derivative, regularized = 2\n");
                flint_printf("upper = %d, n = %wd\n", upper, n);
                flint_printf("s = "); arb_printd(s, 20); flint_printf("\n");
                flint_printf("h0 = "); arb_printd(t, 20); flint_printf("\n");
                flint_printf("u = "); arb_printd(u, 20); flint_printf("\n");
                flint_printf("d = "); arb_printd(d, 20); flint_printf("\n");
                flint_abort();
            }
        }

        arb_poly_clear(h); arb_poly_clear(g);
        acb_poly_clear(H); acb_poly_clear(G);
        arb_clear(s); arb_clear(d); arb_clear(t); arb_clear(u);
        acb_clear(S);
    }

    TEST_FUNCTION_END(state);
}
