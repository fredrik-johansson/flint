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
#include "arb_hypgeom.h"

/* the functions of a rational order against those of the order as a
   ball to twice the precision */
TEST_FUNCTION_START(arb_hypgeom_bessel_fmpq, state)
{
    slong iter;

    for (iter = 0; iter < 2000 * 0.1 * flint_test_multiplier(); iter++)
    {
        arb_t nu, z, r1, r2;
        fmpq_t q;
        slong prec;
        int kind;

        arb_init(nu); arb_init(z); arb_init(r1); arb_init(r2);
        fmpq_init(q);

        fmpq_set_si(q, (slong) n_randint(state, 80) - 40, 1 + n_randint(state, 12));
        prec = 2 + n_randint(state, n_randint(state, 8) == 0 ? 3000 : 400);
        kind = n_randint(state, 6);

        arb_randtest(z, state, 2 + n_randint(state, 200), 4);
        if (n_randint(state, 4) != 0)
            arb_abs(z, z);
        if (n_randint(state, 2))
            arb_get_mid_arb(z, z);
        arb_set_fmpq(nu, q, 2 * prec + 100);

        switch (kind)
        {
            case 0: arb_hypgeom_bessel_j_fmpq(r1, q, z, prec); arb_hypgeom_bessel_j(r2, nu, z, prec); break;
            case 1: arb_hypgeom_bessel_y_fmpq(r1, q, z, prec); arb_hypgeom_bessel_y(r2, nu, z, prec); break;
            case 2: arb_hypgeom_bessel_i_fmpq(r1, q, z, prec); arb_hypgeom_bessel_i(r2, nu, z, prec); break;
            case 3: arb_hypgeom_bessel_i_scaled_fmpq(r1, q, z, prec); arb_hypgeom_bessel_i_scaled(r2, nu, z, prec); break;
            case 4: arb_hypgeom_bessel_k_fmpq(r1, q, z, prec); arb_hypgeom_bessel_k(r2, nu, z, prec); break;
            default: arb_hypgeom_bessel_k_scaled_fmpq(r1, q, z, prec); arb_hypgeom_bessel_k_scaled(r2, nu, z, prec); break;
        }

        if (!arb_overlaps(r1, r2)
            || (arb_is_finite(r2) && arb_rel_accuracy_bits(r2) > 10
                && arb_rel_accuracy_bits(r1) < FLINT_MIN(arb_rel_accuracy_bits(r2), prec) - 10))
        {
            flint_printf("FAIL: %s\n\n", arb_overlaps(r1, r2) ? "accuracy" : "overlap");
            flint_printf("kind = %d, prec = %wd\n\n", kind, prec);
            flint_printf("nu = "); fmpq_print(q); flint_printf("\n\n");
            flint_printf("z = "); arb_printd(z, 30); flint_printf("\n\n");
            flint_printf("r1 = "); arb_printd(r1, 30); flint_printf("\n\n");
            flint_printf("r2 = "); arb_printd(r2, 30); flint_printf("\n\n");
            flint_abort();
        }

        /* aliasing of the result with z */
        arb_set(r2, z);
        switch (kind)
        {
            case 0: arb_hypgeom_bessel_j_fmpq(r2, q, r2, prec); break;
            case 1: arb_hypgeom_bessel_y_fmpq(r2, q, r2, prec); break;
            case 2: arb_hypgeom_bessel_i_fmpq(r2, q, r2, prec); break;
            case 3: arb_hypgeom_bessel_i_scaled_fmpq(r2, q, r2, prec); break;
            case 4: arb_hypgeom_bessel_k_fmpq(r2, q, r2, prec); break;
            default: arb_hypgeom_bessel_k_scaled_fmpq(r2, q, r2, prec); break;
        }
        if (!arb_equal(r1, r2) && !(arb_is_finite(r1) == 0 && arb_is_finite(r2) == 0))
        {
            flint_printf("FAIL: aliasing\n\n");
            flint_abort();
        }

        arb_clear(nu); arb_clear(z); arb_clear(r1); arb_clear(r2);
        fmpq_clear(q);
    }

    TEST_FUNCTION_END(state);
}
