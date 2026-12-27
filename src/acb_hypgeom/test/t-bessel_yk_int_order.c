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

/* Y_n and K_n of large integer order with |z|^2 << n from the truncated
   finite sum, against the integration */
TEST_FUNCTION_START(acb_hypgeom_bessel_yk_int_order, state)
{
    slong iter, succ = 0;

    for (iter = 0; iter < 200 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t nu, z, r1, r2, t;
        fmpz_t n;
        slong prec, e, ez;
        int kind, scaled, ok;

        acb_init(nu); acb_init(z); acb_init(r1); acb_init(r2); acb_init(t);
        fmpz_init(n);

        prec = 2 + n_randint(state, 600);
        kind = n_randint(state, 2) ? ACB_HYPGEOM_KIND_BESSEL_Y : ACB_HYPGEOM_KIND_BESSEL_K;
        scaled = (kind == ACB_HYPGEOM_KIND_BESSEL_K) && n_randint(state, 2);

        /* n of e bits, |z| ~ 2^ez with 2 ez + 2 <= e */
        e = 7 + n_randint(state, 300);
        fmpz_randbits(n, state, e);
        if (fmpz_cmp_ui(n, 64) < 0)
            fmpz_set_ui(n, 64 + n_randint(state, 100));
        if (n_randint(state, 4) == 0)
            fmpz_neg(n, n);
        acb_set_fmpz(nu, n);

        ez = n_randint(state, (e - 2) / 2);
        arb_urandom(acb_realref(z), state, prec);
        arb_add_ui(acb_realref(z), acb_realref(z), 1, prec);
        if (n_randint(state, 2))
        {
            arb_urandom(acb_imagref(z), state, prec);
            arb_sub_ui(acb_imagref(z), acb_imagref(z), n_randint(state, 2), prec);
            if (n_randint(state, 4) == 0)
                arb_neg(acb_realref(z), acb_realref(z));
        }
        else if (n_randint(state, 4) == 0)
            arb_neg(acb_realref(z), acb_realref(z));   /* on the cut */
        acb_mul_2exp_si(z, z, ez - 2);
        acb_get_mid(z, z);
        acb_set_round(z, z, prec);
        acb_get_mid(z, z);

        ok = _acb_hypgeom_bessel_yk_int_order(r1, kind, scaled, nu, z, prec);

        if (ok)
        {
            succ++;

            if (kind == ACB_HYPGEOM_KIND_BESSEL_Y)
                acb_hypgeom_bessel_y_integration(r2, nu, z, prec + 20);
            else
            {
                acb_hypgeom_bessel_k_integration(r2, nu, z, prec + 20);
                if (scaled)
                {
                    acb_exp(t, z, prec + 20);
                    acb_mul(r2, r2, t, prec + 20);
                }
            }

            if (!acb_overlaps(r1, r2))
            {
                flint_printf("FAIL: overlap\n\n");
                flint_printf("kind = %d, scaled = %d, prec = %wd\n\n", kind, scaled, prec);
                flint_printf("nu = "); acb_printd(nu, 30); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
                flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
                flint_abort();
            }

            /* on the cut, the imaginary part 2 (-1)^n J_n(x) of Y_n(-x)
               and -pi I_n(x) of K_n(-x) (checked against mpmath for
               n = 100, 101), to its own accuracy */
            if (arb_is_zero(acb_imagref(z)) && arb_is_negative(acb_realref(z)) && !scaled)
            {
                acb_neg(t, z);
                if (kind == ACB_HYPGEOM_KIND_BESSEL_Y)
                {
                    acb_hypgeom_bessel_j(t, nu, t, prec + 20);
                    acb_mul_2exp_si(t, t, 1);
                    if (fmpz_is_odd(n))
                        acb_neg(t, t);
                }
                else
                {
                    acb_hypgeom_bessel_i(t, nu, t, prec + 20);
                    acb_neg(t, t);
                    arb_const_pi(acb_realref(r2), prec + 20);
                    acb_mul_arb(t, t, acb_realref(r2), prec + 20);
                }

                if (!arb_overlaps(acb_imagref(r1), acb_realref(t))
                    || arb_rel_accuracy_bits(acb_imagref(r1)) < prec - 10)
                {
                    flint_printf("FAIL: imaginary part on the cut\n\n");
                    flint_printf("kind = %d, prec = %wd\n\n", kind, prec);
                    flint_printf("nu = "); acb_printd(nu, 30); flint_printf("\n\n");
                    flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                    flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
                    flint_printf("t = "); acb_printd(t, 30); flint_printf("\n\n");
                    flint_abort();
                }
            }

            if (acb_rel_accuracy_bits(r1) < prec - 10)
            {
                flint_printf("FAIL: accuracy\n\n");
                flint_printf("kind = %d, prec = %wd, acc = %wd\n\n", kind, prec, acb_rel_accuracy_bits(r1));
                flint_printf("nu = "); acb_printd(nu, 30); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(nu); acb_clear(z); acb_clear(r1); acb_clear(r2); acb_clear(t);
        fmpz_clear(n);
    }

    if (succ < 50 * 0.1 * flint_test_multiplier())
    {
        flint_printf("FAIL: applicable in only %wd cases\n\n", succ);
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}
