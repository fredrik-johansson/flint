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
#include "acb.h"
#include "acb_hypgeom.h"

/* random exact x = 2^e (1 + u) e^(i theta), e in [lo, hi], real with
   probability 1/3 */
static void
rand_point(acb_t x, flint_rand_t state, slong lo, slong hi, slong prec)
{
    arb_t u, th;
    arb_init(u);
    arb_init(th);
    arb_urandom(u, state, prec);
    arb_add_ui(u, u, 1, prec);
    arb_mul_2exp_si(u, u, lo + (slong) n_randint(state, hi - lo + 1));
    if (n_randint(state, 3) == 0)
    {
        acb_set_arb(x, u);
        if (n_randint(state, 2))
            acb_neg(x, x);
    }
    else
    {
        arb_urandom(th, state, 53);
        arb_mul_2exp_si(th, th, 1);
        arb_sub_ui(th, th, 1, 53);
        arb_const_pi(acb_realref(x), 53);
        arb_mul(th, th, acb_realref(x), 53);
        arb_sin_cos(acb_imagref(x), acb_realref(x), th, 53);
        acb_mul_arb(x, x, u, prec);
    }
    acb_get_mid(x, x);
    acb_set_round(x, x, prec);
    acb_get_mid(x, x);
    arb_clear(u);
    arb_clear(th);
}

TEST_FUNCTION_START(acb_hypgeom_bessel_hankel, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t nu, z, h1, h2, j, y, t;
        slong prec, wp, hi;
        double loss;

        acb_init(nu); acb_init(z); acb_init(h1); acb_init(h2);
        acb_init(j); acb_init(y); acb_init(t);

        prec = 2 + n_randint(state, 400);
        hi = n_randint(state, 4) ? 6 : 80;
        rand_point(nu, state, -4, hi, prec);
        rand_point(z, state, -4, hi, prec);
        if (n_randint(state, 8) == 0)
            acb_set_si(nu, (slong) n_randint(state, 21) - 10);

        acb_hypgeom_bessel_h1(h1, nu, z, prec);
        acb_hypgeom_bessel_h2(h2, nu, z, prec);

        /* the reference: J +- i Y at a precision that absorbs the
           cancellation where that is cheap, and otherwise
           H1 + H2 = 2 J */
        loss = 2.885 * fabs(arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
        if (loss < 4 * prec + 100)
        {
            wp = 2 * prec + 60 + (slong) loss;
            acb_hypgeom_bessel_jy(j, y, nu, z, wp);

            acb_mul_onei(t, y);
            acb_add(t, j, t, wp);
            if (!acb_overlaps(h1, t))
            {
                flint_printf("FAIL: H1\n\n");
                flint_printf("prec = %wd\n\n", prec);
                flint_printf("nu = "); acb_printd(nu, 30); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                flint_printf("h1 = "); acb_printd(h1, 30); flint_printf("\n\n");
                flint_printf("t = "); acb_printd(t, 30); flint_printf("\n\n");
                flint_abort();
            }

            /* accuracy for exact input */
            if (prec >= 16 && acb_rel_accuracy_bits(h1) < prec - 16
                && acb_rel_accuracy_bits(t) >= wp - 64)
            {
                flint_printf("FAIL: accuracy of H1\n\n");
                flint_printf("prec = %wd, acc = %wd\n\n", prec, acb_rel_accuracy_bits(h1));
                flint_printf("nu = "); acb_printd(nu, 30); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                flint_printf("h1 = "); acb_printd(h1, 30); flint_printf("\n\n");
                flint_abort();
            }

            acb_div_onei(t, y);
            acb_add(t, j, t, wp);
            if (!acb_overlaps(h2, t))
            {
                flint_printf("FAIL: H2\n\n");
                flint_printf("prec = %wd\n\n", prec);
                flint_printf("nu = "); acb_printd(nu, 30); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                flint_printf("h2 = "); acb_printd(h2, 30); flint_printf("\n\n");
                flint_printf("t = "); acb_printd(t, 30); flint_printf("\n\n");
                flint_abort();
            }
        }
        else
        {
            acb_hypgeom_bessel_j(j, nu, z, prec + 30);
            acb_mul_2exp_si(j, j, 1);
            acb_add(t, h1, h2, prec + 30);
            if (!acb_overlaps(t, j))
            {
                flint_printf("FAIL: H1 + H2 = 2 J\n\n");
                flint_printf("prec = %wd\n\n", prec);
                flint_printf("nu = "); acb_printd(nu, 30); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                flint_printf("h1 = "); acb_printd(h1, 30); flint_printf("\n\n");
                flint_printf("h2 = "); acb_printd(h2, 30); flint_printf("\n\n");
                flint_printf("2j = "); acb_printd(j, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(nu); acb_clear(z); acb_clear(h1); acb_clear(h2);
        acb_clear(j); acb_clear(y); acb_clear(t);
    }

    /* at 2048 bits, where the integration first runs without the
       quadrature and K(-+iz) follows: |nu| ~ |z| ~ 3 prec, complex (the
       Gaussian series does not reach the precision), and nu of many
       bits far beyond z (K first) */
    {
        acb_t nu, z, h1, h2, j, y, t;
        slong i, prec = 2048, wp = 2 * 2048 + 3000;

        acb_init(nu); acb_init(z); acb_init(h1); acb_init(h2);
        acb_init(j); acb_init(y); acb_init(t);

        for (i = 0; i < 2; i++)
        {
            if (i == 0)
            {
                acb_set_d_d(nu, 4823.8365653874, 3494.703404687008);
                acb_set_d_d(z, 1847.4693533950247, 4862.978512960008);
            }
            else
            {
                acb_set_d_d(nu, 12819.75, 9287.5);
                acb_set_d_d(z, 153.25, 404.0);
                acb_const_pi(t, prec + 10);
                acb_mul_2exp_si(t, t, -10);
                acb_add(nu, nu, t, prec + 10);
                acb_add(z, z, t, prec + 10);
                acb_get_mid(nu, nu);
                acb_get_mid(z, z);
            }

            acb_hypgeom_bessel_h1(h1, nu, z, prec);
            acb_hypgeom_bessel_h2(h2, nu, z, prec);
            acb_hypgeom_bessel_jy(j, y, nu, z, wp);

            acb_mul_onei(t, y);
            acb_add(t, j, t, wp);
            if (!acb_overlaps(h1, t) || acb_rel_accuracy_bits(h1) < prec - 16)
            {
                flint_printf("FAIL: H1 at high precision (i = %wd)\n\n", i);
                flint_printf("h1 = "); acb_printd(h1, 30); flint_printf("\n\n");
                flint_printf("t = "); acb_printd(t, 30); flint_printf("\n\n");
                flint_abort();
            }

            acb_div_onei(t, y);
            acb_add(t, j, t, wp);
            if (!acb_overlaps(h2, t) || acb_rel_accuracy_bits(h2) < prec - 16)
            {
                flint_printf("FAIL: H2 at high precision (i = %wd)\n\n", i);
                flint_printf("h2 = "); acb_printd(h2, 30); flint_printf("\n\n");
                flint_printf("t = "); acb_printd(t, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(nu); acb_clear(z); acb_clear(h1); acb_clear(h2);
        acb_clear(j); acb_clear(y); acb_clear(t);
    }

    TEST_FUNCTION_END(state);
}
