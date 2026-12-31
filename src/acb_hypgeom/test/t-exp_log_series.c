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

/* The saddle-point series of exp_log_series.c (wherever it applies)
   against the quadrature alone, through the integration functions of
   1F1, U and 2F1 with large real and complex parameters. */

/* x = (k + f) prec, f = q / 8 for a small random q */
static void
els_rnd_param(acb_t x, flint_rand_t state, slong prec, slong kmax, int cplx)
{
    arb_set_si(acb_realref(x), (slong) n_randint(state, 2 * kmax + 1) - kmax);
    arb_mul_si(acb_realref(x), acb_realref(x), prec, prec);
    arb_add_si(acb_realref(x), acb_realref(x), (slong) n_randint(state, 8), prec);
    arb_mul_2exp_si(acb_realref(x), acb_realref(x), -3);
    if (cplx)
    {
        arb_set_si(acb_imagref(x), (slong) n_randint(state, 2 * kmax + 1) - kmax);
        arb_mul_si(acb_imagref(x), acb_imagref(x), prec, prec);
        arb_mul_2exp_si(acb_imagref(x), acb_imagref(x), -3);
    }
    else
        arb_zero(acb_imagref(x));
}

TEST_FUNCTION_START(acb_hypgeom_exp_log_series, state)
{
    slong iter, nused = 0, count0;

    count0 = _acb_hypgeom_exp_log_series_count();

    for (iter = 0; iter < 60 * flint_test_multiplier(); iter++)
    {
        acb_t a, b, c, z, r0, r1;
        slong prec, used;
        int fn, cplx, regularized;

        acb_init(a); acb_init(b); acb_init(c); acb_init(z); acb_init(r0); acb_init(r1);

        fn = n_randint(state, 3);
        cplx = n_randint(state, 3) == 0;
        regularized = n_randint(state, 2);
        /* (mostly at precisions where the series is used by default; also
           below, where it is forced) */
        prec = n_randint(state, 4) ? 384 + n_randint(state, 400) : 64 + n_randint(state, 300);

        /* parameters from about 4 to 30 prec (in eighths) */
        if (fn == 0)
        {
            /* 1F1(a, b, z), b > a > 0 mostly */
            els_rnd_param(a, state, prec, 200, cplx);
            acb_abs(acb_realref(r0), a, prec);
            acb_set_arb(a, acb_realref(r0));
            acb_get_mid(a, a);
            els_rnd_param(b, state, prec, 200, 0);
            acb_abs(acb_realref(r0), b, prec);
            acb_set_arb(b, acb_realref(r0));
            acb_add(b, b, a, prec);
            acb_get_mid(b, b);
            els_rnd_param(z, state, prec, 200, cplx);
        }
        else if (fn == 1)
        {
            /* U(a, b, z), Re(z) > 0 */
            els_rnd_param(a, state, prec, 200, cplx);
            acb_abs(acb_realref(r0), a, prec);
            acb_set_arb(a, acb_realref(r0));
            acb_get_mid(a, a);
            els_rnd_param(b, state, prec, 200, 0);
            els_rnd_param(z, state, prec, 200, cplx);
            arb_abs(acb_realref(z), acb_realref(z));
            arb_add_ui(acb_realref(z), acb_realref(z), prec, prec);
        }
        else
        {
            /* 2F1(a, b; c; z), c > a, b > 0 mostly, z of moderate size */
            els_rnd_param(a, state, prec, 120, 0);
            acb_abs(acb_realref(r0), a, prec);
            acb_set_arb(a, acb_realref(r0));
            els_rnd_param(b, state, prec, 120, cplx);
            acb_abs(acb_realref(r0), b, prec);
            acb_set_arb(b, acb_realref(r0));
            els_rnd_param(c, state, prec, 120, 0);
            acb_abs(acb_realref(r0), c, prec);
            acb_set_arb(c, acb_realref(r0));
            acb_add(c, c, a, prec);
            acb_add(c, c, b, prec);
            acb_get_mid(a, a);
            acb_get_mid(b, b);
            acb_get_mid(c, c);
            acb_set_d_d(z, (double) n_randint(state, 33) / 8.0 - 3.0,
                cplx ? (double) n_randint(state, 17) / 16.0 - 0.5 : 0.0);
        }

        _acb_hypgeom_exp_log_series_set_mode(-1);
        if (fn == 0)
            acb_hypgeom_1f1_integration(r0, a, b, z, regularized, prec);
        else if (fn == 1)
            acb_hypgeom_u_integration(r0, a, b, z, prec);
        else
            acb_hypgeom_2f1_integration(r0, a, b, c, z, regularized, prec);

        _acb_hypgeom_exp_log_series_set_mode((prec < 384) ? 1 : 0);
        used = _acb_hypgeom_exp_log_series_count();
        if (fn == 0)
            acb_hypgeom_1f1_integration(r1, a, b, z, regularized, prec);
        else if (fn == 1)
            acb_hypgeom_u_integration(r1, a, b, z, prec);
        else
            acb_hypgeom_2f1_integration(r1, a, b, c, z, regularized, prec);
        used = _acb_hypgeom_exp_log_series_count() - used;
        _acb_hypgeom_exp_log_series_set_mode(0);
        nused += (used > 0);

        /* the results agree, and the series reaches the accuracy of the
           quadrature (up to a few bits) */
        if (!acb_overlaps(r0, r1) || (acb_is_finite(r0) && acb_rel_accuracy_bits(r0) > 20
            && acb_rel_accuracy_bits(r1) < acb_rel_accuracy_bits(r0) - 12))
        {
            flint_printf("FAIL: series against quadrature\n\n");
            flint_printf("fn = %d, prec = %wd, regularized = %d, used = %wd\n\n", fn, prec, regularized, used);
            flint_printf("a = "); acb_printd(a, 30); flint_printf("\n\n");
            flint_printf("b = "); acb_printd(b, 30); flint_printf("\n\n");
            flint_printf("c = "); acb_printd(c, 30); flint_printf("\n\n");
            flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
            flint_printf("r0 = "); acb_printd(r0, 30); flint_printf("\n\n");
            flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
            flint_abort();
        }

        acb_clear(a); acb_clear(b); acb_clear(c); acb_clear(z); acb_clear(r0); acb_clear(r1);
    }

    /* (the series must have been used in a fair share of the cases) */
    if (nused < 10 * flint_test_multiplier())
    {
        flint_printf("FAIL: the series was used in %wd cases (%wd segments)\n",
            nused, _acb_hypgeom_exp_log_series_count() - count0);
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}
