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

/* the bit-burst algorithm for the Bessel functions (used from high
   precision), directly at modest precision against the other methods */
TEST_FUNCTION_START(acb_hypgeom_bessel_bb, state)
{
    slong iter, succ = 0;

    for (iter = 0; iter < 200 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t nu, z, r1, r2;
        slong prec, zbits, e;
        int ok, kind, scaled;

        acb_init(nu); acb_init(z); acb_init(r1); acb_init(r2);

        prec = 64 + n_randint(state, 1000);
        zbits = 2 + n_randint(state, 2 * prec);

        switch (n_randint(state, 4))
        {
            case 0: kind = ACB_HYPGEOM_KIND_BESSEL_J; break;
            case 1: kind = ACB_HYPGEOM_KIND_BESSEL_Y; break;
            case 2: kind = ACB_HYPGEOM_KIND_BESSEL_I; break;
            default: kind = ACB_HYPGEOM_KIND_BESSEL_K; break;
        }
        scaled = (kind == ACB_HYPGEOM_KIND_BESSEL_I || kind == ACB_HYPGEOM_KIND_BESSEL_K)
            && n_randint(state, 2);

        /* nu of few bits, real or complex, of either sign */
        arb_set_si(acb_realref(nu), (slong) n_randint(state, 2001) - 1000);
        if (n_randint(state, 3) == 0)
            arb_set_si(acb_imagref(nu), (slong) n_randint(state, 201) - 100);
        acb_mul_2exp_si(nu, nu, -(slong) n_randint(state, 4));
        if (n_randint(state, 4) == 0)
            acb_mul_2exp_si(nu, nu, n_randint(state, 20));

        /* z of many bits, |z| from 2^-8 to 2^30 */
        e = (slong) n_randint(state, 39) - 8;

        /* or a large real order m 2^(b-1) + 1/2 (m <= 1000, b from 60 to
           109), with |z| from about 1 to a few times nu (the starting
           point then needs more bits, relative to the scale |z| / |nu|
           of the function for |z| << |nu|) */
        if (n_randint(state, 8) == 0)
        {
            slong b = 60 + n_randint(state, 50);

            acb_zero(nu);
            arb_set_ui(acb_realref(nu), 1 + n_randint(state, 1000));
            arb_mul_2exp_si(acb_realref(nu), acb_realref(nu), b);
            arb_add_ui(acb_realref(nu), acb_realref(nu), 1, ARF_PREC_EXACT);
            arb_mul_2exp_si(acb_realref(nu), acb_realref(nu), -1);
            e = b + 12 - (slong) n_randint(state, b + 12);
        }
        arb_urandom(acb_realref(z), state, zbits);
        arb_urandom(acb_imagref(z), state, zbits);
        mag_zero(arb_radref(acb_realref(z)));
        mag_zero(arb_radref(acb_imagref(z)));
        if (n_randint(state, 2))
            arb_neg(acb_realref(z), acb_realref(z));
        if (n_randint(state, 2))
            arb_neg(acb_imagref(z), acb_imagref(z));
        if (n_randint(state, 4) == 0)
            arb_zero(acb_imagref(z));
        else if (n_randint(state, 4) == 0)
            arb_mul_2exp_si(acb_imagref(z), acb_imagref(z), -(slong) n_randint(state, 40));
        acb_mul_2exp_si(z, z, e);

        ok = _acb_hypgeom_bessel_bb(r1, kind, scaled, nu, z, prec);

        if (ok)
        {
            succ++;

            if (kind == ACB_HYPGEOM_KIND_BESSEL_J)
                acb_hypgeom_bessel_j(r2, nu, z, prec);
            else if (kind == ACB_HYPGEOM_KIND_BESSEL_Y)
                acb_hypgeom_bessel_y(r2, nu, z, prec);
            else if (kind == ACB_HYPGEOM_KIND_BESSEL_I)
            {
                if (scaled)
                    acb_hypgeom_bessel_i_scaled(r2, nu, z, prec);
                else
                    acb_hypgeom_bessel_i(r2, nu, z, prec);
            }
            else
            {
                if (scaled)
                    acb_hypgeom_bessel_k_scaled(r2, nu, z, prec);
                else
                    acb_hypgeom_bessel_k(r2, nu, z, prec);
            }

            if (!acb_overlaps(r1, r2) || acb_rel_accuracy_bits(r1) < prec - 12)
            {
                flint_printf("FAIL: overlap or accuracy\n\n");
                flint_printf("kind = %d, scaled = %d, prec = %wd\n\n", kind, scaled, prec);
                flint_printf("nu = "); acb_printd(nu, 30); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
                flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(nu); acb_clear(z); acb_clear(r1); acb_clear(r2);
    }

    if (succ == 0)
    {
        flint_printf("FAIL: no successful evaluation\n");
        flint_abort();
    }

    /* the dispatch at 60000 bits, where the candidates of the bit-burst
       algorithm skip the shortcuts for small and large z (J_(41/4) at z ~
       10^6 takes it, the others the series or the expansion), against
       45000 bits */
    if (flint_test_multiplier() >= 10)
    {
        acb_t nu, z, r1, r2;
        arb_t t;
        slong i, prec1 = 60000, prec2 = 45000;

        acb_init(nu); acb_init(z); acb_init(r1); acb_init(r2);
        arb_init(t);
        acb_set_ui(nu, 41);
        acb_mul_2exp_si(nu, nu, -2);

        for (i = 0; i < 4; i++)
        {
            int kind = (i & 1) ? ACB_HYPGEOM_KIND_BESSEL_K : ACB_HYPGEOM_KIND_BESSEL_J;

            arb_const_pi(t, prec1 + 10);
            arb_mul_2exp_si(t, t, -10);
            arb_add_ui(t, t, 1, prec1 + 10);
            acb_set_arb(z, t);
            acb_mul_ui(z, z, (i < 2) ? 3 : 1000000, prec1);
            acb_get_mid(z, z);

            if (kind == ACB_HYPGEOM_KIND_BESSEL_J)
            {
                acb_hypgeom_bessel_j(r1, nu, z, prec1);
                acb_hypgeom_bessel_j(r2, nu, z, prec2);
            }
            else
            {
                acb_hypgeom_bessel_k(r1, nu, z, prec1);
                acb_hypgeom_bessel_k(r2, nu, z, prec2);
            }

            if (!acb_overlaps(r1, r2) || acb_rel_accuracy_bits(r1) < prec1 - 12)
            {
                flint_printf("FAIL: high precision (i = %wd)\n\n", i);
                flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
                flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(nu); acb_clear(z); acb_clear(r1); acb_clear(r2);
        arb_clear(t);
    }

    /* J and Y in the band of the turning point at high precision (the
       start values by the recurrence in the order, bessel_bb.c): nu =
       450000 + 1/4, z = 0.93 nu and 1.05 nu of few bits and of full
       precision, at 20000 and 24000 bits (different shifts of the
       order) */
    if (flint_test_multiplier() >= 10)
    {
        acb_t nu, z, r1, r2;
        arb_t t;
        slong i, prec1 = 20000, prec2 = 24000;

        acb_init(nu); acb_init(z); acb_init(r1); acb_init(r2);
        arb_init(t);
        acb_set_ui(nu, 1800001);
        acb_mul_2exp_si(nu, nu, -2);

        for (i = 0; i < 8; i++)
        {
            int kind = (i & 1) ? ACB_HYPGEOM_KIND_BESSEL_Y : ACB_HYPGEOM_KIND_BESSEL_J;

            /* z = 0.93 nu or 1.05 nu, plus pi / 2^20 for full precision */
            acb_mul_ui(z, nu, (i & 2) ? 105 : 93, prec2);
            acb_div_ui(z, z, 100, 30);
            acb_get_mid(z, z);
            if (i & 4)
            {
                arb_const_pi(t, prec2 + 10);
                arb_mul_2exp_si(t, t, -20);
                arb_add(acb_realref(z), acb_realref(z), t, prec2 + 10);
                acb_get_mid(z, z);
            }

            if (kind == ACB_HYPGEOM_KIND_BESSEL_J)
            {
                acb_hypgeom_bessel_j(r1, nu, z, prec1);
                acb_hypgeom_bessel_j(r2, nu, z, prec2);
            }
            else
            {
                acb_hypgeom_bessel_y(r1, nu, z, prec1);
                acb_hypgeom_bessel_y(r2, nu, z, prec2);
            }

            if (!acb_overlaps(r1, r2) || acb_rel_accuracy_bits(r1) < prec1 - 12
                || acb_rel_accuracy_bits(r2) < prec2 - 12)
            {
                flint_printf("FAIL: turning point band (i = %wd)\n\n", i);
                flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
                flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(nu); acb_clear(z); acb_clear(r1); acb_clear(r2);
        arb_clear(t);
    }

    /* the same with nu and z of full precision, below 20 prec (no
       bit-burst algorithm with nu of many bits): nu = 120000.25 +
       pi / 2^20, z = 1.085 nu + e / 2^20 */
    if (flint_test_multiplier() >= 10)
    {
        acb_t nu, z, r1, r2;
        arb_t t;
        slong i, prec1 = 20000, prec2 = 24000;

        acb_init(nu); acb_init(z); acb_init(r1); acb_init(r2);
        arb_init(t);

        arb_const_pi(t, prec2 + 40);
        arb_mul_2exp_si(t, t, -20);
        arb_set_d(acb_realref(nu), 120000.25);
        arb_add(acb_realref(nu), acb_realref(nu), t, prec2 + 40);
        acb_get_mid(nu, nu);
        acb_mul_ui(z, nu, 1085, prec2 + 40);
        acb_div_ui(z, z, 1000, prec2 + 40);
        arb_const_e(t, prec2 + 40);
        arb_mul_2exp_si(t, t, -20);
        arb_add(acb_realref(z), acb_realref(z), t, prec2 + 40);
        acb_get_mid(z, z);

        for (i = 0; i < 2; i++)
        {
            if (i == 0)
            {
                acb_hypgeom_bessel_j(r1, nu, z, prec1);
                acb_hypgeom_bessel_j(r2, nu, z, prec2);
            }
            else
            {
                acb_hypgeom_bessel_y(r1, nu, z, prec1);
                acb_hypgeom_bessel_y(r2, nu, z, prec2);
            }

            if (!acb_overlaps(r1, r2) || acb_rel_accuracy_bits(r1) < prec1 - 12
                || acb_rel_accuracy_bits(r2) < prec2 - 12)
            {
                flint_printf("FAIL: turning point band, full precision (i = %wd)\n\n", i);
                flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
                flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(nu); acb_clear(z); acb_clear(r1); acb_clear(r2);
        arb_clear(t);
    }

    TEST_FUNCTION_END(state);
}
