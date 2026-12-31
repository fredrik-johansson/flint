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
#include "acb_poly.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/* Y_n and K_n of integer order by the limit formulas directly
   (bessel_int_order.c): K_n against the series of K_0F1 with the order as
   a series, and both against the recurrence F_(n-1) -+ F_(n+1) =
   +-(2n/z) F_n, for orders of either sign and complex z (also tiny z,
   where the finite sum dominates, and balls) */
TEST_FUNCTION_START(acb_hypgeom_bessel_yk_int_limit, state)
{
    slong iter;

    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t nu, z, a, b, c, t;
        acb_poly_t nux, zx, rx;
        slong n, prec;
        int kind, scaled, k;

        acb_init(nu); acb_init(z); acb_init(a); acb_init(b); acb_init(c); acb_init(t);
        acb_poly_init(nux); acb_poly_init(zx); acb_poly_init(rx);

        prec = 2 + n_randint(state, 600);
        n = n_randint(state, n_randint(state, 4) == 0 ? 2000 : 70);
        if (n_randint(state, 4) == 0)
            n = -n;
        kind = n_randint(state, 2) ? ACB_HYPGEOM_KIND_BESSEL_Y : ACB_HYPGEOM_KIND_BESSEL_K;
        scaled = (kind == ACB_HYPGEOM_KIND_BESSEL_K) && n_randint(state, 2);

        acb_randtest(z, state, 1 + n_randint(state, 200), 1 + n_randint(state, 8));
        if (n_randint(state, 4) == 0)
            acb_mul_2exp_si(z, z, -(slong) n_randint(state, 40));
        if (n_randint(state, 2))
            arb_zero(acb_imagref(z));
        if (n_randint(state, 4) == 0)
        {
            mag_t r;
            mag_init(r);
            acb_get_mag(r, z);
            mag_mul_2exp_si(r, r, -(slong) (prec + n_randint(state, 20)));
            acb_add_error_mag(z, r);
            mag_clear(r);
        }

        for (k = -1; k <= 1; k++)
        {
            acb_set_si(nu, n + k);
            if (!_acb_hypgeom_bessel_yk_int_limit(k == -1 ? a : (k == 0 ? b : c), kind, scaled, nu, z, prec))
                acb_indeterminate(k == -1 ? a : (k == 0 ? b : c));
        }

        /* K: against the series in the order */
        if (kind == ACB_HYPGEOM_KIND_BESSEL_K && FLINT_ABS(n) <= 100)
        {
            acb_poly_set_coeff_si(nux, 0, n);
            acb_poly_set_coeff_si(nux, 1, 1);
            acb_poly_set_acb(zx, z);
            acb_hypgeom_bessel_k_0f1_series(rx, nux, zx, scaled, 1, prec + 20);
            acb_poly_get_coeff_acb(t, rx, 0);
            if (!acb_overlaps(t, b))
            {
                flint_printf("FAIL: K against the series\n\n");
                flint_printf("n = %wd, scaled = %d, prec = %wd\n\n", n, scaled, prec);
                flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                flint_printf("b = "); acb_printd(b, 30); flint_printf("\n\n");
                flint_printf("t = "); acb_printd(t, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        /* Y_(n-1) + Y_(n+1) = (2n/z) Y_n, K_(n+1) - K_(n-1) = (2n/z) K_n */
        if (kind == ACB_HYPGEOM_KIND_BESSEL_Y)
            acb_add(t, a, c, prec);
        else
            acb_sub(t, c, a, prec);
        acb_mul_si(b, b, 2 * n, prec);
        acb_div(b, b, z, prec);
        if (!acb_overlaps(t, b))
        {
            flint_printf("FAIL: recurrence\n\n");
            flint_printf("kind = %d, n = %wd, scaled = %d, prec = %wd\n\n", kind, n, scaled, prec);
            flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
            flint_printf("t = "); acb_printd(t, 30); flint_printf("\n\n");
            flint_printf("b = "); acb_printd(b, 30); flint_printf("\n\n");
            flint_abort();
        }

        acb_clear(nu); acb_clear(z); acb_clear(a); acb_clear(b); acb_clear(c); acb_clear(t);
        acb_poly_clear(nux); acb_poly_clear(zx); acb_poly_clear(rx);
    }

    TEST_FUNCTION_END(state);
}
