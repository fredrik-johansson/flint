/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "test_helpers.h"
#include "acb.h"
#include "acb_hypgeom.h"

/* The jets of H1, H2 against the jets of J +- i Y at a precision raised
   by the cancellation, and the value against acb_hypgeom_bessel_h1/h2;
   accuracy where H is recessive (where J +- i Y cancels). */
TEST_FUNCTION_START(acb_hypgeom_bessel_hankel_jet, state)
{
    slong iter;

    for (iter = 0; iter < 300 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_ptr h, j, y;
        acb_t nu, z, v;
        slong nl, zl, n, i, prec, wp;
        int which;
        double zi;

        nl = 1 + n_randint(state, 4);
        zl = 1 + n_randint(state, 4);
        n = nl * zl;
        prec = 32 + n_randint(state, 200);
        which = 1 + n_randint(state, 2);

        h = _acb_vec_init(n);
        j = _acb_vec_init(n);
        y = _acb_vec_init(n);
        acb_init(nu); acb_init(z); acb_init(v);

        /* nu and z exact, of few bits, |z| in [1/4, 64] */
        acb_set_si_si(nu, (slong) n_randint(state, 41) - 20, (slong) n_randint(state, 9) - 4);
        acb_mul_2exp_si(nu, nu, -2);
        do {
            acb_set_si_si(z, (slong) n_randint(state, 257) - 128, (slong) n_randint(state, 257) - 128);
            acb_mul_2exp_si(z, z, -1);
        } while (acb_contains_zero(z));

        if (which == 1)
            acb_hypgeom_bessel_h1_jet(h, nu, z, nl, zl, prec);
        else
            acb_hypgeom_bessel_h2_jet(h, nu, z, nl, zl, prec);

        /* J +- i Y with the cancellation */
        zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
        wp = prec + 20 + (slong) (2.9 * fabs(zi));
        acb_hypgeom_bessel_j_jet(j, nu, z, nl, zl, wp);
        acb_hypgeom_bessel_y_jet(y, nu, z, nl, zl, wp);
        for (i = 0; i < n; i++)
        {
            if (which == 1)
                acb_mul_onei(y + i, y + i);
            else
                acb_div_onei(y + i, y + i);
            acb_add(j + i, j + i, y + i, wp);
        }

        for (i = 0; i < n; i++)
        {
            if (!acb_overlaps(h + i, j + i))
            {
                flint_printf("FAIL: overlap with J +- i Y\n\n");
                flint_printf("which = %d, prec = %wd, nl = %wd, zl = %wd, i = %wd\n", which, prec, nl, zl, i);
                flint_printf("nu = "); acb_printd(nu, 20); flint_printf("\n");
                flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                flint_printf("h = "); acb_printd(h + i, 20); flint_printf("\n");
                flint_printf("t = "); acb_printd(j + i, 20); flint_printf("\n\n");
                flint_abort();
            }
        }

        if (which == 1)
            acb_hypgeom_bessel_h1(v, nu, z, prec);
        else
            acb_hypgeom_bessel_h2(v, nu, z, prec);

        if (!acb_overlaps(v, h))
        {
            flint_printf("FAIL: overlap with the value\n\n");
            flint_printf("nu = "); acb_printd(nu, 20); flint_printf("\n");
            flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
            flint_abort();
        }

        /* (where H is recessive the value is accurate to the precision) */
        if ((which == 1) ? (zi > 4.0) : (zi < -4.0))
        {
            if (acb_rel_accuracy_bits(h) < prec - 30)
            {
                flint_printf("FAIL: accuracy where H is recessive\n\n");
                flint_printf("which = %d, prec = %wd\n", which, prec);
                flint_printf("nu = "); acb_printd(nu, 20); flint_printf("\n");
                flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                flint_printf("h = "); acb_printd(h, 20); flint_printf("\n\n");
                flint_abort();
            }
        }

        _acb_vec_clear(h, n);
        _acb_vec_clear(j, n);
        _acb_vec_clear(y, n);
        acb_clear(nu); acb_clear(z); acb_clear(v);
    }

    TEST_FUNCTION_END(state);
}
