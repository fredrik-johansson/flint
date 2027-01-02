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
#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/* the fixed-point kernel of the sum of arb_hypgeom_sum_fmpq_arb for a
   complex z against the rectangular splitting in balls at a higher
   precision, and its radius against that of the
   rectangular splitting at the same precision and 2^-prec sum |t_k|
   (unlike the latter, the kernel is not exact for exact dyadic data;
   for inexact z its majorant sum k |t_k| of the derivative may lose
   log2 N bits to the propagation of the radius in ball arithmetic, in
   alternating series) */
TEST_FUNCTION_START(acb_hypgeom_sum_fmpq_acb_fxrs, state)
{
    slong iter, succ = 0;

    for (iter = 0; iter < 3000 * 0.1 * flint_test_multiplier(); iter++)
    {
        fmpq a[3], b[3];
        acb_t z, s1, s2, s3;
        slong alen, blen, N, prec, i;
        int reciprocal, ok, bad;

        alen = n_randint(state, 3);
        blen = n_randint(state, 4);
        prec = 2 + n_randint(state, 1100);
        N = n_randint(state, 400);
        if (n_randint(state, 20) == 0)
        {
            prec = 2 + n_randint(state, 8000);
            N = n_randint(state, 3000);
        }
        reciprocal = (alen > blen) && n_randint(state, 2);

        for (i = 0; i < 3; i++)
        {
            fmpq_init(a + i);
            fmpq_init(b + i);
            fmpq_set_si(a + i, (slong) n_randint(state, 200) - 100, 1 + n_randint(state, 12));
            fmpq_set_si(b + i, (slong) n_randint(state, 200) - 100, 1 + n_randint(state, 12));
            /* (b not a nonpositive integer) */
            if (fmpz_is_one(fmpq_denref(b + i)) && fmpz_sgn(fmpq_numref(b + i)) <= 0)
                fmpq_set_si(b + i, 1 + n_randint(state, 50), 1);
        }
        if (blen >= 1 && n_randint(state, 2))
            fmpq_one(b + blen - 1);

        acb_init(z); acb_init(s1); acb_init(s2); acb_init(s3);

        acb_randtest(z, state, 1 + n_randint(state, 2 * prec + 10), 1 + n_randint(state, 8));
        if (n_randint(state, 4) == 0)
            arb_zero(acb_imagref(z));
        if (n_randint(state, 2))
            acb_get_mid(z, z);

        ok = _acb_hypgeom_sum_fmpq_acb_fxrs(s1, a, alen, b, blen, z, reciprocal, N, prec);

        if (ok)
        {
            succ++;
            _acb_hypgeom_sum_fmpq_acb_rs_balls(s2, a, alen, b, blen, z, reciprocal, N, prec + 100);
            _acb_hypgeom_sum_fmpq_acb_rs_balls(s3, a, alen, b, blen, z, reciprocal, N, prec);

            /* the radius against that of the rectangular splitting and
               2^-prec sum |t_k| */
            {
                arb_t t, u, T, za;
                slong k;
                arb_init(t); arb_init(u); arb_init(T); arb_init(za);
                acb_abs(za, z, 30);
                arb_one(t);
                arb_zero(T);
                for (k = 0; k < N; k++)
                {
                    arb_abs(u, t);
                    arb_add(T, T, u, 30);
                    for (i = 0; i < alen; i++)
                    {
                        arb_set_fmpq(u, a + i, 30);
                        arb_add_ui(u, u, k, 30);
                        arb_mul(t, t, u, 30);
                    }
                    for (i = 0; i < blen; i++)
                    {
                        arb_set_fmpq(u, b + i, 30);
                        arb_add_ui(u, u, k, 30);
                        arb_div(t, t, u, 30);
                    }
                    if (reciprocal)
                        arb_div(t, t, za, 30);
                    else
                        arb_mul(t, t, za, 30);
                }
                arb_mul_2exp_si(T, T, -prec);
                arb_get_mag(arb_radref(u), T);
                mag_add(arb_radref(u), arb_radref(u), arb_radref(acb_realref(s3)));
                mag_add(arb_radref(u), arb_radref(u), arb_radref(acb_imagref(s3)));
                mag_mul_2exp_si(arb_radref(u), arb_radref(u), 4
                    + (acb_is_exact(z) ? 0 : (slong) FLINT_BIT_COUNT(N)));
                bad = arb_is_finite(T) && (mag_cmp(arb_radref(acb_realref(s1)), arb_radref(u)) > 0
                    || mag_cmp(arb_radref(acb_imagref(s1)), arb_radref(u)) > 0);
                arb_clear(t); arb_clear(u); arb_clear(T); arb_clear(za);
            }

            if (!acb_overlaps(s1, s2) || bad)
            {
                flint_printf("FAIL: %s\n\n", acb_overlaps(s1, s2) ? "accuracy" : "overlap");
                flint_printf("alen = %wd, blen = %wd, N = %wd, prec = %wd, reciprocal = %d\n\n", alen, blen, N, prec, reciprocal);
                for (i = 0; i < alen; i++) { flint_printf("a = "); fmpq_print(a + i); flint_printf("\n"); }
                for (i = 0; i < blen; i++) { flint_printf("b = "); fmpq_print(b + i); flint_printf("\n"); }
                flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                flint_printf("s1 = "); acb_printd(s1, 30); flint_printf("\n\n");
                flint_printf("s2 = "); acb_printd(s2, 30); flint_printf("\n\n");
                flint_printf("s3 = "); acb_printd(s3, 30); flint_printf("\n\n");
                flint_abort();
            }
        }

        for (i = 0; i < 3; i++)
        {
            fmpq_clear(a + i);
            fmpq_clear(b + i);
        }
        acb_clear(z); acb_clear(s1); acb_clear(s2); acb_clear(s3);
    }

    if (succ == 0)
    {
        flint_printf("FAIL: no successful evaluation\n");
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}
