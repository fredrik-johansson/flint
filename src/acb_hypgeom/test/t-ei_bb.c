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
#include "fmpq.h"
#include "arb.h"
#include "acb.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/* Ei(x), x > 0, and the lower gamma function on the negative real axis by
   the bit-burst algorithm (_acb_hypgeom_ei_bb,
   _acb_hypgeom_gamma_lower_negaxis_bb), against the series and the
   expansion of acb_hypgeom_ei and arb_hypgeom_1f1, with the accuracy of
   exact input */
TEST_FUNCTION_START(acb_hypgeom_ei_bb, state)
{
    slong iter;

    for (iter = 0; iter < 500 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t x, r1;
        acb_t z, r2;
        slong prec;
        int ok;

        arb_init(x);
        arb_init(r1);
        acb_init(z);
        acb_init(r2);

        prec = 2 + n_randint(state, n_randint(state, 4) ? 300 : 3000);

        arb_randtest(x, state, 1 + n_randint(state, 2 * prec + 100), 1 + n_randint(state, 11));
        arb_abs(x, x);
        arb_get_mid_arb(x, x);
        if (n_randint(state, 4) == 0)
        {
            /* near the zero of Ei */
            arb_set_str(x, "0.37250741078136663446", prec + 20);
            arb_get_mid_arb(x, x);
        }

        ok = _acb_hypgeom_ei_bb(r1, x, prec);

        if (ok)
        {
            acb_set_arb(z, x);
            acb_hypgeom_ei(r2, z, prec);

            if (!arb_overlaps(r1, acb_realref(r2)) || arb_rel_accuracy_bits(r1) < prec - 4)
            {
                flint_printf("FAIL\n\n");
                flint_printf("prec = %wd\n\nx = ", prec); arb_printd(x, 30);
                flint_printf("\n\nr1 = "); arb_printd(r1, 30);
                flint_printf("\n\nr2 = "); acb_printd(r2, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        arb_clear(x);
        arb_clear(r1);
        acb_clear(z);
        acb_clear(r2);
    }

    /* h(w) = int_0^w t^(a-1) e^t dt along the negative real axis
       (_acb_hypgeom_gamma_lower_negaxis_bb) against w^a / a 1F1(a; a + 1;
       w) */
    for (iter = 0; iter < 500 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t w, r1, r2, t, u;
        fmpq_t a;
        slong prec;
        int ok;

        arb_init(w); arb_init(r1); arb_init(r2); arb_init(t); arb_init(u);
        fmpq_init(a);

        prec = 2 + n_randint(state, n_randint(state, 4) ? 300 : 2000);
        fmpq_set_si(a, 1 + n_randint(state, 20), 1 + n_randint(state, 6));

        arb_randtest(w, state, 1 + n_randint(state, 2 * prec + 100), 1 + n_randint(state, 10));
        arb_abs(w, w);
        arb_get_mid_arb(w, w);

        ok = _acb_hypgeom_gamma_lower_negaxis_bb(r1, a, w, prec);

        if (ok)
        {
            arb_set_fmpq(t, a, prec + 30);
            arb_add_ui(u, t, 1, prec + 30);
            arb_hypgeom_1f1(r2, t, u, w, 0, prec + 30);
            arb_pow(u, w, t, prec + 30);
            arb_mul(r2, r2, u, prec + 30);
            arb_div(r2, r2, t, prec + 30);

            if (!arb_overlaps(r1, r2) || arb_rel_accuracy_bits(r1) < prec - 4)
            {
                flint_printf("FAIL: negative axis\n\n");
                flint_printf("prec = %wd, a = ", prec); fmpq_print(a);
                flint_printf("\n\nw = "); arb_printd(w, 30);
                flint_printf("\n\nr1 = "); arb_printd(r1, 30);
                flint_printf("\n\nr2 = "); arb_printd(r2, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        arb_clear(w); arb_clear(r1); arb_clear(r2); arb_clear(t); arb_clear(u);
        fmpq_clear(a);
    }

    TEST_FUNCTION_END(state);
}
