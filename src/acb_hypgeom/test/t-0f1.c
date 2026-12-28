/*
    Copyright (C) 2015 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "acb.h"
#include "acb_hypgeom.h"

TEST_FUNCTION_START(acb_hypgeom_0f1, state)
{
    slong iter;

    for (iter = 0; iter < 2000 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t a, z, w1, w2;
        slong prec1, prec2;
        int regularized, ebits;

        acb_init(a);
        acb_init(z);
        acb_init(w1);
        acb_init(w2);

        prec1 = 2 + n_randint(state, 700);
        prec2 = 2 + n_randint(state, 700);

        if (n_randint(state, 5) == 0)
            ebits = 100;
        else
            ebits = 10;

        acb_randtest_param(a, state, 1 + n_randint(state, 1000), 1 + n_randint(state, ebits));
        acb_randtest_param(z, state, 1 + n_randint(state, 1000), 1 + n_randint(state, ebits));
        acb_randtest(w1, state, 1 + n_randint(state, 1000), 1 + n_randint(state, ebits));
        acb_randtest(w2, state, 1 + n_randint(state, 1000), 1 + n_randint(state, ebits));
        regularized = n_randint(state, 2);

        switch (n_randint(state, 3))
        {
            case 0:
                acb_hypgeom_0f1_asymp(w1, a, z, regularized, prec1);
                break;
            case 1:
                acb_hypgeom_0f1_direct(w1, a, z, regularized, prec1);
                break;
            default:
                acb_hypgeom_0f1(w1, a, z, regularized, prec1);
        }

        switch (n_randint(state, 3))
        {
            case 0:
                acb_hypgeom_0f1_asymp(w2, a, z, regularized, prec2);
                break;
            case 1:
                acb_hypgeom_0f1_direct(w2, a, z, regularized, prec2);
                break;
            default:
                acb_hypgeom_0f1(w2, a, z, regularized, prec2);
        }

        if (!acb_overlaps(w1, w2))
        {
            flint_printf("FAIL: consistency\n\n");
            flint_printf("regularized = %d\n\n", regularized);
            flint_printf("a = "); acb_printd(a, 30); flint_printf("\n\n");
            flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
            flint_printf("w1 = "); acb_printd(w1, 30); flint_printf("\n\n");
            flint_printf("w2 = "); acb_printd(w2, 30); flint_printf("\n\n");
            flint_abort();
        }

        acb_clear(a);
        acb_clear(z);
        acb_clear(w1);
        acb_clear(w2);
    }

    /* large parameters and arguments (the dispatch between the series
       and the Bessel functions): consistency with a higher precision,
       accuracy where there are no zeros (a, z > 0), containment of
       the value at the midpoint for ball input, and a few evaluations
       above 8192 bits (z exact, the Bessel function at the exact
       square root) */
    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t a, z, am, zm, w1, w2;
        slong prec, ea, ez;
        int regularized, ka, kz, ball;
        arb_t t, c, s;
        mag_t r;

        acb_init(a); acb_init(z); acb_init(am); acb_init(zm);
        acb_init(w1); acb_init(w2);
        arb_init(t); arb_init(c); arb_init(s);
        mag_init(r);

        if (iter < 5)
        {
            prec = 8200 + n_randint(state, 800);
            ea = n_randint(state, 8) - 4;
            ez = n_randint(state, 14) - 4;
        }
        else
        {
            prec = 30 + n_randint(state, 600);
            ea = n_randint(state, 49) - 8;
            ez = n_randint(state, 49) - 8;
        }

        regularized = n_randint(state, 2);
        ball = (iter >= 5) && n_randint(state, 3) == 0;
        ka = n_randint(state, 3);
        kz = n_randint(state, 3);

        /* a, z = (1 + u) 2^e, positive, negative or complex */
        arb_urandom(t, state, prec);
        arb_add_ui(t, t, 1, prec);
        arb_mul_2exp_si(t, t, ea);
        if (ka == 2)
        {
            arb_urandom(c, state, 30);
            arb_mul_ui(c, c, 6, 30);
            arb_sub_ui(c, c, 3, 30);
            arb_sin_cos(s, c, c, prec);
            arb_mul(acb_realref(a), t, c, prec);
            arb_mul(acb_imagref(a), t, s, prec);
        }
        else
        {
            arb_set(acb_realref(a), t);
            if (ka == 1)
                acb_neg(a, a);
        }

        arb_urandom(t, state, prec);
        arb_add_ui(t, t, 1, prec);
        arb_mul_2exp_si(t, t, ez);
        if (kz == 2)
        {
            arb_urandom(c, state, 30);
            arb_mul_ui(c, c, 6, 30);
            arb_sub_ui(c, c, 3, 30);
            arb_sin_cos(s, c, c, prec);
            arb_mul(acb_realref(z), t, c, prec);
            arb_mul(acb_imagref(z), t, s, prec);
        }
        else
        {
            arb_set(acb_realref(z), t);
            if (kz == 1)
                acb_neg(z, z);
        }

        acb_get_mid(a, a);
        acb_get_mid(z, z);
        acb_set(am, a);
        acb_set(zm, z);

        if (ball)
        {
            acb_get_mag(r, a);
            mag_mul_2exp_si(r, r, -prec);
            arb_add_error_mag(acb_realref(a), r);
            if (ka == 2)
                arb_add_error_mag(acb_imagref(a), r);
            acb_get_mag(r, z);
            mag_mul_2exp_si(r, r, -prec);
            arb_add_error_mag(acb_realref(z), r);
            if (kz == 2)
                arb_add_error_mag(acb_imagref(z), r);
        }

        acb_hypgeom_0f1(w1, a, z, regularized, prec);
        acb_hypgeom_0f1(w2, am, zm, regularized, prec + 30 + n_randint(state, 100));

        if (!acb_overlaps(w1, w2) || (!ball && ka == 0 && kz == 0
            && acb_rel_accuracy_bits(w1) < prec - 16))
        {
            flint_printf("FAIL: large parameters\n\n");
            flint_printf("prec = %wd, regularized = %d\n\n", prec, regularized);
            flint_printf("a = "); acb_printd(a, 30); flint_printf("\n\n");
            flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
            flint_printf("w1 = "); acb_printd(w1, 30); flint_printf("\n\n");
            flint_printf("w2 = "); acb_printd(w2, 30); flint_printf("\n\n");
            flint_abort();
        }

        acb_clear(a); acb_clear(z); acb_clear(am); acb_clear(zm);
        acb_clear(w1); acb_clear(w2);
        arb_clear(t); arb_clear(c); arb_clear(s);
        mag_clear(r);
    }

    TEST_FUNCTION_END(state);
}
