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

/* Gamma(n, x) for integers n >= 1 and exact x > 0 (the terminating
   expansion, gamma_int_sum in gamma_incomplete.c): the recurrence
   Gamma(n + 1, x) = n Gamma(n, x) + x^n e^(-x), Gamma(n, x) + gamma(n, x)
   = Gamma(n) and Q(n, x) = Gamma(n, x) / Gamma(n), against s as a tiny
   ball around n (the general code), with the accuracy of exact input */
TEST_FUNCTION_START(acb_hypgeom_gamma_upper_int, state)
{
    slong iter;

    for (iter = 0; iter < 2000 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t s, s1, z, a, b, c, d, t;
        slong prec, n;

        acb_init(s); acb_init(s1); acb_init(z);
        acb_init(a); acb_init(b); acb_init(c); acb_init(d); acb_init(t);

        prec = 2 + n_randint(state, 1000);
        n = 1 + n_randint(state, n_randint(state, 2) ? 70 : 2 * prec + 10);

        arb_randtest(acb_realref(z), state, 1 + n_randint(state, 200), 1 + n_randint(state, 12));
        arb_abs(acb_realref(z), acb_realref(z));
        arb_get_mid_arb(acb_realref(z), acb_realref(z));
        if (arb_is_zero(acb_realref(z)))
            arb_one(acb_realref(z));

        acb_set_si(s, n);
        acb_set_si(s1, n + 1);

        acb_hypgeom_gamma_upper(a, s, z, 0, prec);
        acb_hypgeom_gamma_upper(b, s1, z, 0, prec);

        /* the recurrence */
        acb_pow_si(t, z, n, prec + 30);
        acb_neg(c, z);
        acb_exp(c, c, prec + 30);
        acb_mul(t, t, c, prec + 30);
        acb_mul_si(c, a, n, prec + 30);
        acb_add(c, c, t, prec + 30);

        if (!acb_overlaps(b, c) || !acb_is_real(a) || !acb_is_real(b))
        {
            flint_printf("FAIL: recurrence\n\n");
            flint_printf("prec = %wd, n = %wd\n\nz = ", prec, n); acb_printd(z, 30);
            flint_printf("\n\na = "); acb_printd(a, 30);
            flint_printf("\n\nb = "); acb_printd(b, 30);
            flint_printf("\n\nc = "); acb_printd(c, 30); flint_printf("\n\n");
            flint_abort();
        }

        /* exact input: the accuracy of the result */
        if (prec >= 16 && acb_rel_accuracy_bits(a) < prec - 8)
        {
            flint_printf("FAIL: accuracy\n\n");
            flint_printf("prec = %wd, n = %wd\n\nz = ", prec, n); acb_printd(z, 30);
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
            flint_printf("prec = %wd, n = %wd\n\nz = ", prec, n); acb_printd(z, 30);
            flint_printf("\n\na = "); acb_printd(a, 30);
            flint_printf("\n\nc = "); acb_printd(c, 30); flint_printf("\n\n");
            flint_abort();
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
            flint_printf("prec = %wd, n = %wd\n\nz = ", prec, n); acb_printd(z, 30);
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
