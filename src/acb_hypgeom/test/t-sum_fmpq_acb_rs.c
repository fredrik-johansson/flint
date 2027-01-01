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
#include "fmpq_vec.h"
#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/* _acb_hypgeom_sum_fmpq_acb_rs against the forward recurrence: random
   rational parameters, complex z (or 1/z) with or without a radius;
   overlap, also with the sum at a corner of the ball of z (at the edge
   of the output ball; a radius too small misses it) */
TEST_FUNCTION_START(_acb_hypgeom_sum_fmpq_acb_rs, state)
{
    slong iter;

    for (iter = 0; iter < 2000 * 0.1 * flint_test_multiplier(); iter++)
    {
        fmpq * c;
        acb_ptr ca;
        acb_t z, w, s1, s2, t;
        slong alen, blen, N, prec, i;
        int reciprocal;

        alen = n_randint(state, 4);
        blen = n_randint(state, 4);
        N = n_randint(state, n_randint(state, 2) ? 30 : 600);
        prec = 2 + n_randint(state, 600);
        reciprocal = n_randint(state, 2);

        c = _fmpq_vec_init(alen + blen);
        ca = _acb_vec_init(alen + blen);
        acb_init(z); acb_init(w); acb_init(s1); acb_init(s2); acb_init(t);

        for (i = 0; i < alen + blen; i++)
        {
            fmpz_randtest(fmpq_numref(c + i), state, 1 + n_randint(state, 20));
            fmpz_randtest_not_zero(fmpq_denref(c + i), state, 1 + n_randint(state, 12));
            fmpz_abs(fmpq_denref(c + i), fmpq_denref(c + i));
            fmpq_canonicalise(c + i);
            /* no poles among the lower parameters */
            if (i >= alen && fmpz_is_one(fmpq_denref(c + i)) && fmpz_sgn(fmpq_numref(c + i)) <= 0)
                fmpq_set_si(c + i, 1, 3);
        }

        acb_randtest(z, state, 1 + n_randint(state, 400), 1 + n_randint(state, 8));
        if (reciprocal && acb_contains_zero(z))
            acb_set_si_si(z, 3, -2);
        if (n_randint(state, 2))
            acb_get_mid(z, z);

        _acb_hypgeom_sum_fmpq_acb_rs(s1, c, alen, c + alen, blen, z, reciprocal, N, prec);

        for (i = 0; i < alen + blen; i++)
            acb_set_fmpq(ca + i, c + i, 2 * prec + 100);

        /* the forward sum, without the factor 1/k! (the b contain no 1) */
        if (reciprocal)
            acb_inv(w, z, 2 * prec + 100);
        else
            acb_set(w, z);
        acb_hypgeom_pfq_sum_forward(s2, t, ca, alen, ca + alen, blen, w, N, 2 * prec + 100);

        if (!acb_overlaps(s1, s2))
        {
            flint_printf("FAIL: overlap\n\n");
            flint_printf("alen = %wd, blen = %wd, N = %wd, prec = %wd, reciprocal = %d\n\n", alen, blen, N, prec, reciprocal);
            _fmpq_vec_print(c, alen + blen); flint_printf("\n\n");
            flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
            flint_printf("s1 = "); acb_printd(s1, 30); flint_printf("\n\n");
            flint_printf("s2 = "); acb_printd(s2, 30); flint_printf("\n\n");
            flint_abort();
        }

        /* at a corner of the ball of z */
        if (!acb_is_exact(z) && acb_is_finite(z))
        {
            arf_set_mag(arb_midref(acb_imagref(w)), arb_radref(acb_realref(z)));
            arf_add(arb_midref(acb_realref(w)), arb_midref(acb_realref(z)), arb_midref(acb_imagref(w)), ARF_PREC_EXACT, ARF_RND_DOWN);
            arf_set_mag(arb_midref(acb_imagref(w)), arb_radref(acb_imagref(z)));
            arf_sub(arb_midref(acb_imagref(w)), arb_midref(acb_imagref(z)), arb_midref(acb_imagref(w)), ARF_PREC_EXACT, ARF_RND_DOWN);
            mag_zero(arb_radref(acb_realref(w)));
            mag_zero(arb_radref(acb_imagref(w)));

            if (!reciprocal || !acb_contains_zero(w))
            {
                if (reciprocal)
                    acb_inv(w, w, 2 * prec + 100);
                acb_hypgeom_pfq_sum_forward(s2, t, ca, alen, ca + alen, blen, w, N, 2 * prec + 100);

                if (!acb_overlaps(s1, s2))
                {
                    flint_printf("FAIL: overlap at a corner\n\n");

                    flint_printf("alen = %wd, blen = %wd, N = %wd, prec = %wd, reciprocal = %d\n\n", alen, blen, N, prec, reciprocal);
                    flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                    flint_printf("s1 = "); acb_printd(s1, 30); flint_printf("\n\n");
                    flint_printf("s2 = "); acb_printd(s2, 30); flint_printf("\n\n");
                    flint_abort();
                }
            }
        }

        _fmpq_vec_clear(c, alen + blen);
        _acb_vec_clear(ca, alen + blen);
        acb_clear(z); acb_clear(w); acb_clear(s1); acb_clear(s2); acb_clear(t);
    }

    TEST_FUNCTION_END(state);
}
