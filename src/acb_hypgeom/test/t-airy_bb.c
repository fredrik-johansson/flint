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

/* the Airy functions by the Bessel functions of order 1/3 and their
   bit-burst algorithm (used from high precision), directly at modest
   precision against acb_hypgeom_airy */
TEST_FUNCTION_START(acb_hypgeom_airy_bb, state)
{
    slong iter, succ = 0;

    for (iter = 0; iter < 300 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_struct r1[4], r2[4];
        acb_ptr p1[4], p2[4];
        acb_t z;
        slong prec, zbits, i, lz;
        int ok, exact;

        acb_init(z);
        for (i = 0; i < 4; i++)
        {
            acb_init(r1 + i);
            acb_init(r2 + i);
            p1[i] = n_randint(state, 3) ? r1 + i : NULL;
            p2[i] = (p1[i] == NULL) ? NULL : r2 + i;
        }

        prec = 64 + n_randint(state, 1000);
        zbits = 2 + n_randint(state, 2 * prec);

        arb_urandom(acb_realref(z), state, zbits);
        mag_zero(arb_radref(acb_realref(z)));
        arb_mul_2exp_si(acb_realref(z), acb_realref(z), (slong) n_randint(state, 16) - 4);
        if (n_randint(state, 2))
            arb_neg(acb_realref(z), acb_realref(z));
        exact = n_randint(state, 4) != 0;
        if (!exact)
            mag_set_ui_2exp_si(arb_radref(acb_realref(z)), 1, -(slong) n_randint(state, 2 * prec));

        ok = _acb_hypgeom_airy_bb(p1[0], p1[1], p1[2], p1[3], z, prec);
        acb_hypgeom_airy(p2[0], p2[1], p2[2], p2[3], z, prec);

        lz = FLINT_MAX(arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(z))), 0);

        if (ok)
        {
            succ++;

            for (i = 0; i < 4; i++)
            {
                if (p1[i] == NULL)
                    continue;

                if (!acb_overlaps(r1 + i, r2 + i)
                    || (exact && acb_rel_accuracy_bits(r1 + i) < FLINT_MIN(acb_rel_accuracy_bits(r2 + i), prec) - 2 * lz - 20))
                {
                    flint_printf("FAIL: overlap or accuracy (i = %wd)\n\n", i);
                    flint_printf("prec = %wd\n\n", prec);
                    flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                    flint_printf("r1 = "); acb_printd(r1 + i, 30); flint_printf("\n\n");
                    flint_printf("r2 = "); acb_printd(r2 + i, 30); flint_printf("\n\n");
                    flint_abort();
                }
            }
        }

        /* the automatic function with an output aliasing z */
        if (p1[0] != NULL)
        {
            acb_set(r1, z);
            acb_hypgeom_airy(r1, p1[1], p1[2], p1[3], r1, prec);
            if (!acb_overlaps(r1, r2))
            {
                flint_printf("FAIL: aliasing\n\n");
                flint_abort();
            }
        }

        acb_clear(z);
        for (i = 0; i < 4; i++)
        {
            acb_clear(r1 + i);
            acb_clear(r2 + i);
        }
    }

    if (succ == 0)
    {
        flint_printf("FAIL: no successful evaluation\n");
        flint_abort();
    }

    /* the dispatch at 60000 bits (Ai(500), Ai(-900) of full precision takes the
       bit-burst algorithm with all four functions) against 50000 bits */
    if (flint_test_multiplier() >= 10)
    {
        acb_t z, a1, b1, c1, d1, a2, b2, c2, d2;
        arb_t t;
        slong i, prec1 = 60000, prec2 = 50000;

        acb_init(z); acb_init(a1); acb_init(b1); acb_init(c1); acb_init(d1);
        acb_init(a2); acb_init(b2); acb_init(c2); acb_init(d2);
        arb_init(t);

        for (i = 0; i < 2; i++)
        {
            arb_const_pi(t, prec1 + 10);
            arb_mul_2exp_si(t, t, -10);
            arb_add_ui(t, t, 1, prec1 + 10);
            acb_set_arb(z, t);
            acb_mul_si(z, z, (i == 0) ? 500 : -900, prec1);
            acb_get_mid(z, z);

            acb_hypgeom_airy(a1, b1, c1, d1, z, prec1);
            acb_hypgeom_airy(a2, b2, c2, d2, z, prec2);

            if (!acb_overlaps(a1, a2) || !acb_overlaps(b1, b2) || !acb_overlaps(c1, c2) || !acb_overlaps(d1, d2)
                || acb_rel_accuracy_bits(a1) < prec1 - 40 || acb_rel_accuracy_bits(d1) < prec1 - 40)
            {
                flint_printf("FAIL: high precision (i = %wd)\n\n", i);
                flint_printf("a1 = "); acb_printd(a1, 30); flint_printf("\n\n");
                flint_printf("a2 = "); acb_printd(a2, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(z); acb_clear(a1); acb_clear(b1); acb_clear(c1); acb_clear(d1);
        acb_clear(a2); acb_clear(b2); acb_clear(c2); acb_clear(d2);
        arb_clear(t);
    }

    TEST_FUNCTION_END(state);
}
