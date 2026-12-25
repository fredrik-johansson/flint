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
#include "acb_hypgeom/impl.h"

/* the expansion of the incomplete gamma functions at the end point z,
   for large s and z = s (1 + d e^(i theta)) many saddle widths from s,
   directly against the integration (or the series and the 2F0
   expansion) at a higher precision */
TEST_FUNCTION_START(acb_hypgeom_gamma_incomplete_endpoint, state)
{
    slong iter, succ = 0;

    for (iter = 0; iter < 300 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t s, z, r1, r2, u;
        arb_t th;
        slong prec, e;
        int ok, upper;

        acb_init(s); acb_init(z); acb_init(r1); acb_init(r2); acb_init(u);
        arb_init(th);

        prec = 32 + n_randint(state, 1200);
        upper = n_randint(state, 2);

        /* |s| ~ 2^e, 6 <= e <= 300, real (of either sign) or complex */
        e = 6 + n_randint(state, 295);
        arb_urandom(acb_realref(s), state, prec);
        arb_add_ui(acb_realref(s), acb_realref(s), 1, prec);
        if (n_randint(state, 2))
        {
            arb_urandom(acb_imagref(s), state, prec);
            arb_sub_ui(acb_imagref(s), acb_imagref(s), n_randint(state, 2), prec);
            arb_mul_2exp_si(acb_imagref(s), acb_imagref(s), 2);
        }
        if (n_randint(state, 4) == 0)
            acb_neg(s, s);
        acb_mul_2exp_si(s, s, e);

        /* z = s (1 + d e^(i theta)), d in [1/16, 2) */
        arb_urandom(th, state, 53);
        arb_mul_2exp_si(th, th, 1);
        arb_sub_ui(th, th, 1, 53);
        arb_const_pi(acb_realref(u), 53);
        arb_mul(th, th, acb_realref(u), 53);
        arb_sin_cos(acb_imagref(u), acb_realref(u), th, 53);
        arb_urandom(th, state, 53);
        arb_mul_2exp_si(th, th, 1);
        arb_add_ui(th, th, 0, 53);
        arb_set_d(acb_realref(r1), 0.0625);
        arb_add(th, th, acb_realref(r1), 53);
        acb_mul_arb(u, u, th, 53);
        acb_add_ui(u, u, 1, 53);
        acb_mul(z, s, u, prec);

        acb_get_mid(s, s);
        acb_get_mid(z, z);
        acb_set_round(s, s, prec);
        acb_set_round(z, z, prec);
        acb_get_mid(s, s);
        acb_get_mid(z, z);

        ok = _acb_hypgeom_gamma_incomplete_endpoint(r1, s, z, upper, prec);

        if (ok)
        {
            succ++;

            /* (independently: by the integration along the planned
               contour, or by the series and the 2F0 expansion) */
            if (!_acb_hypgeom_gamma_incomplete_integration(r2, s, z, upper, prec + 30))
            {
                if (upper)
                    acb_hypgeom_gamma_upper_nointegration(r2, s, z, 0, prec + 30);
                else
                    acb_hypgeom_gamma_lower_nointegration(r2, s, z, 0, prec + 30);
            }

            if (!acb_overlaps(r1, r2))
            {
                flint_printf("FAIL: overlap\n\n");
                flint_printf("upper = %d, prec = %wd\n\n", upper, prec);
                flint_printf("s = "); acb_printd(s, 30); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
                flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
                flint_abort();
            }

            /* (the expansion should not lose more than the cancellation
               of Gamma(s) - Gamma(s, z) for the lower function) */
            if (upper && acb_rel_accuracy_bits(r1) < prec - 10)
            {
                flint_printf("FAIL: accuracy\n\n");
                flint_printf("prec = %wd, acc = %wd\n\n", prec, acb_rel_accuracy_bits(r1));
                flint_printf("s = "); acb_printd(s, 30); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(s); acb_clear(z); acb_clear(r1); acb_clear(r2); acb_clear(u);
        arb_clear(th);
    }

    /* (the expansion applies in most of these cases) */
    if (succ < 100 * 0.1 * flint_test_multiplier())
    {
        flint_printf("FAIL: applicable in only %wd cases\n\n", succ);
        flint_abort();
    }

    /* short data (binary splitting of the sum), many terms */
    for (iter = 0; iter < 30 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t s, z, r1, r2;
        slong prec, e;
        int ok, upper;

        acb_init(s); acb_init(z); acb_init(r1); acb_init(r2);

        prec = 1000 + n_randint(state, 2000);
        upper = n_randint(state, 2);
        e = 8 + n_randint(state, 30);

        /* s = 2^e (8 + m1 + i m2) / 8 + 1/4, z = 2^e (8 + k1 + i k2) / 8 + 3/8 */
        arb_set_si(acb_realref(s), 8 + (slong) n_randint(state, 16) - 8);
        arb_set_si(acb_imagref(s), (n_randint(state, 2) ? 0 : (slong) n_randint(state, 9) - 4));
        acb_mul_2exp_si(s, s, e - 3);
        arb_set_d(acb_realref(r1), 0.25);
        arb_add(acb_realref(s), acb_realref(s), acb_realref(r1), ARF_PREC_EXACT);
        arb_set_si(acb_realref(z), 8 + (slong) n_randint(state, 24) - 4);
        arb_set_si(acb_imagref(z), (slong) n_randint(state, 17) - 8);
        acb_mul_2exp_si(z, z, e - 3);
        arb_set_d(acb_realref(r1), 0.375);
        arb_add(acb_realref(z), acb_realref(z), acb_realref(r1), ARF_PREC_EXACT);

        ok = _acb_hypgeom_gamma_incomplete_endpoint(r1, s, z, upper, prec);

        if (ok)
        {
            if (upper)
                acb_hypgeom_gamma_upper_nointegration(r2, s, z, 0, prec + 30);
            else
                acb_hypgeom_gamma_lower_nointegration(r2, s, z, 0, prec + 30);

            if (!acb_overlaps(r1, r2))
            {
                flint_printf("FAIL: overlap (short data)\n\n");
                flint_printf("upper = %d, prec = %wd\n\n", upper, prec);
                flint_printf("s = "); acb_printd(s, 30); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
                flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
                flint_abort();
            }

            if (upper && acb_rel_accuracy_bits(r1) < prec - 10)
            {
                flint_printf("FAIL: accuracy (short data)\n\n");
                flint_printf("prec = %wd, acc = %wd\n\n", prec, acb_rel_accuracy_bits(r1));
                flint_printf("s = "); acb_printd(s, 30); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(s); acb_clear(z); acb_clear(r1); acb_clear(r2);
    }

    TEST_FUNCTION_END(state);
}
