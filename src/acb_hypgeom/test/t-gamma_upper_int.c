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
#include "arb.h"
#include "acb.h"
#include "acb_hypgeom.h"

/* Gamma(s, x) for integers s = n >= 1 and half-integers s = n + 1/2 and
   exact x > 0 (the terminating expansion, gamma_int_sum, and erfc with the
   recurrence, gamma_half_erfc, in gamma_incomplete.c): the recurrence
   Gamma(s + 1, x) = s Gamma(s, x) + x^s e^(-x), Gamma(s, x) + gamma(s, x)
   = Gamma(s), Q(s, x) = Gamma(s, x) / Gamma(s) and the other regularized
   functions, against s as a tiny ball (the general code), with the
   accuracy of exact input; for s = 1/2 also a ball x */
TEST_FUNCTION_START(acb_hypgeom_gamma_upper_int, state)
{
    slong iter;

    for (iter = 0; iter < 2000 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t s, s1, z, a, b, c, d, t;
        slong prec, n;
        int half, reg;

        acb_init(s); acb_init(s1); acb_init(z);
        acb_init(a); acb_init(b); acb_init(c); acb_init(d); acb_init(t);

        prec = 2 + n_randint(state, 1000);
        n = 1 + n_randint(state, n_randint(state, 2) ? 70 : 2 * prec + 10);

        arb_randtest(acb_realref(z), state, 1 + n_randint(state, 200), 1 + n_randint(state, 12));
        arb_abs(acb_realref(z), acb_realref(z));
        arb_get_mid_arb(acb_realref(z), acb_realref(z));
        if (arb_is_zero(acb_realref(z)))
            arb_one(acb_realref(z));

        half = n_randint(state, 2);
        acb_set_si(s, n);
        if (half)
        {
            n = FLINT_MIN(n, 20) - 1;
            acb_set_si(s, 2 * n + 1);
            acb_mul_2exp_si(s, s, -1);
            if (n == 0 && n_randint(state, 2))
            {
                /* (a ball inside x > 0) */
                arb_get_mag_lower(arb_radref(acb_realref(z)), acb_realref(z));
                mag_mul_2exp_si(arb_radref(acb_realref(z)), arb_radref(acb_realref(z)), -1 - (slong) n_randint(state, prec + 10));
            }
        }
        acb_add_ui(s1, s, 1, 64);

        acb_hypgeom_gamma_upper(a, s, z, 0, prec);
        acb_hypgeom_gamma_upper(b, s1, z, 0, prec);

        /* the recurrence */
        acb_pow(t, z, s, prec + 30);
        acb_neg(c, z);
        acb_exp(c, c, prec + 30);
        acb_mul(t, t, c, prec + 30);
        acb_mul(c, a, s, prec + 30);
        acb_add(c, c, t, prec + 30);

        if (!acb_overlaps(b, c) || !acb_is_real(a) || !acb_is_real(b))
        {
            flint_printf("FAIL: recurrence\n\n");
            flint_printf("prec = %wd, n = %wd, half = %d\n\nz = ", prec, n, half); acb_printd(z, 30);
            flint_printf("\n\na = "); acb_printd(a, 30);
            flint_printf("\n\nb = "); acb_printd(b, 30);
            flint_printf("\n\nc = "); acb_printd(c, 30); flint_printf("\n\n");
            flint_abort();
        }

        /* exact input: the accuracy of the result */
        if (prec >= 16 && acb_is_exact(z) && acb_rel_accuracy_bits(a) < prec - 8)
        {
            flint_printf("FAIL: accuracy\n\n");
            flint_printf("prec = %wd, n = %wd, half = %d\n\nz = ", prec, n, half); acb_printd(z, 30);
            flint_printf("\n\na = "); acb_printd(a, 30); flint_printf("\n\n");
            flint_abort();
        }

        /* the general code with a ball s */
        acb_set(t, s);
        mag_set_ui_2exp_si(arb_radref(acb_realref(t)), 1, -prec - 100);
        acb_hypgeom_gamma_upper(c, t, z, 0, prec);

        if (!acb_overlaps(a, c))
        {
            flint_printf("FAIL: ball s\n\n");
            flint_printf("prec = %wd, n = %wd, half = %d\n\nz = ", prec, n, half); acb_printd(z, 30);
            flint_printf("\n\na = "); acb_printd(a, 30);
            flint_printf("\n\nc = "); acb_printd(c, 30); flint_printf("\n\n");
            flint_abort();
        }

        /* the regularized functions, upper and lower, against the ball s */
        for (reg = 0; reg <= 2; reg++)
        {
            acb_set(t, s);
            mag_set_ui_2exp_si(arb_radref(acb_realref(t)), 1, -prec - 100);
            acb_hypgeom_gamma_upper(b, s, z, reg, prec);
            acb_hypgeom_gamma_upper(c, t, z, reg, prec);
            acb_hypgeom_gamma_lower(d, s, z, reg, prec);
            acb_hypgeom_gamma_lower(t, t, z, reg, prec);
            if (!acb_overlaps(b, c) || !acb_overlaps(d, t))
            {
                flint_printf("FAIL: regularized %d\n\n", reg);
                flint_printf("prec = %wd, s = ", prec); acb_printd(s, 10);
                flint_printf("\n\nz = "); acb_printd(z, 30);
                flint_printf("\n\nb = "); acb_printd(b, 30);
                flint_printf("\n\nc = "); acb_printd(c, 30);
                flint_printf("\n\nd = "); acb_printd(d, 30);
                flint_printf("\n\nt = "); acb_printd(t, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        /* Q and the lower function */
        acb_hypgeom_gamma_upper(c, s, z, 1, prec);
        acb_hypgeom_gamma_lower(d, s, z, 0, prec);
        acb_gamma(t, s, prec + 30);
        acb_mul(b, c, t, prec + 30);
        acb_sub(t, t, d, prec + 30);

        if (!acb_overlaps(b, a) || !acb_overlaps(t, a))
        {
            flint_printf("FAIL: Q, lower\n\n");
            flint_printf("prec = %wd, n = %wd, half = %d\n\nz = ", prec, n, half); acb_printd(z, 30);
            flint_printf("\n\na = "); acb_printd(a, 30);
            flint_printf("\n\nb = "); acb_printd(b, 30);
            flint_printf("\n\nt = "); acb_printd(t, 30); flint_printf("\n\n");
            flint_abort();
        }

        acb_clear(s); acb_clear(s1); acb_clear(z);
        acb_clear(a); acb_clear(b); acb_clear(c); acb_clear(d); acb_clear(t);
    }

    TEST_FUNCTION_END(state);
}
