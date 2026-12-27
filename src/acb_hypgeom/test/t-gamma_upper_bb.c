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

/* the bit-burst algorithm for Gamma(s, z) and gamma(s, z) (used from high
   precision), directly at modest precision against the other methods */
TEST_FUNCTION_START(acb_hypgeom_gamma_upper_bb, state)
{
    slong iter, succ = 0;

    for (iter = 0; iter < 200 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t s, z, r1, r2;
        slong prec, zbits, e;
        int ok, upper;

        acb_init(s); acb_init(z); acb_init(r1); acb_init(r2);

        prec = 64 + n_randint(state, 1500);
        zbits = 2 + n_randint(state, 2 * prec);

        /* s of few bits, real or complex, of either sign */
        arb_set_si(acb_realref(s), (slong) n_randint(state, 2001) - 1000);
        if (n_randint(state, 2))
            arb_set_si(acb_imagref(s), (slong) n_randint(state, 201) - 100);
        acb_mul_2exp_si(s, s, -(slong) n_randint(state, 4));

        /* z of many bits, |z| from 2^-8 to 2^30 */
        e = (slong) n_randint(state, 39) - 8;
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

        /* (and the lower function, from gamma(s, z_0)) */
        upper = n_randint(state, 2);
        if (upper)
            ok = _acb_hypgeom_gamma_upper_bb(r1, s, z, prec);
        else
            ok = _acb_hypgeom_gamma_lower_bb(r1, s, z, prec);

        if (ok)
        {
            succ++;
            if (upper)
                acb_hypgeom_gamma_upper(r2, s, z, 0, prec);
            else
                acb_hypgeom_gamma_lower(r2, s, z, 0, prec);

            if (!acb_overlaps(r1, r2) || acb_rel_accuracy_bits(r1) < prec - 12)
            {
                flint_printf("FAIL: overlap or accuracy\n\n");
                flint_printf("upper = %d, prec = %wd\n\n", upper, prec);
                flint_printf("s = "); acb_printd(s, 30); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
                flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(s); acb_clear(z); acb_clear(r1); acb_clear(r2);
    }

    if (succ == 0)
    {
        flint_printf("FAIL: no successful evaluation\n");
        flint_abort();
    }

    /* the dispatch at 60000 bits, where the candidates of the bit-burst
       algorithm skip the shortcuts for small and large z (and take the
       series and the expansion there after the estimates), against 45000
       bits */
    if (flint_test_multiplier() >= 10)
    {
        acb_t s, z, r1, r2;
        arb_t t;
        slong i, prec1 = 60000, prec2 = 45000;

        acb_init(s); acb_init(z); acb_init(r1); acb_init(r2);
        arb_init(t);
        acb_set_ui(s, 41);
        acb_mul_2exp_si(s, s, -2);

        for (i = 0; i < 2; i++)
        {
            arb_const_pi(t, prec1 + 10);
            arb_mul_2exp_si(t, t, -10);
            arb_add_ui(t, t, 1, prec1 + 10);
            acb_set_arb(z, t);
            if (i == 0)
                acb_div_ui(z, z, 1000, prec1);
            else
                acb_mul_ui(z, z, 1000000, prec1);
            acb_get_mid(z, z);

            acb_hypgeom_gamma_upper(r1, s, z, 0, prec1);
            acb_hypgeom_gamma_upper(r2, s, z, 0, prec2);

            if (!acb_overlaps(r1, r2) || acb_rel_accuracy_bits(r1) < prec1 - 12)
            {
                flint_printf("FAIL: high precision (i = %wd)\n\n", i);
                flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
                flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(s); acb_clear(z); acb_clear(r1); acb_clear(r2);
        arb_clear(t);
    }

    TEST_FUNCTION_END(state);
}
