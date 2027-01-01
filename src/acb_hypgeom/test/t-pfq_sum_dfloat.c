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
#include "dfloat.h"

/* a parameter: random with few bits and possibly a radius, or a
   full-precision value of moderate size, optionally near a negative
   integer, real or complex */
static void
randparam(acb_t x, flint_rand_t state, int real)
{
    switch (n_randint(state, 4))
    {
        case 0:
            acb_randtest(x, state, 1 + n_randint(state, 100), 1 + n_randint(state, 6));
            break;
        case 1:
            acb_set_si(x, (slong) n_randint(state, 40) - 20);
            arb_set_d(acb_imagref(x), (double) n_randint(state, 1000) / 64.0 - 8.0);
            if (n_randint(state, 2))
                arb_add_error_2exp_si(acb_realref(x), -(slong) n_randint(state, 100));
            break;
        case 2:
            /* near a negative integer */
            acb_set_si(x, -(slong) n_randint(state, 30));
            {
                arb_t e;
                arb_init(e);
                arb_set_ui(e, 1 + n_randint(state, 100));
                arb_sqrt(e, e, 200);
                arb_mul_2exp_si(e, e, -(slong) n_randint(state, 60));
                if (n_randint(state, 2))
                    arb_neg(e, e);
                arb_add(acb_realref(x), acb_realref(x), e, 200);
                arb_clear(e);
            }
            break;
        default:
            acb_set_ui(x, 1 + n_randint(state, 200));
            acb_sqrt(x, x, 200);
            if (n_randint(state, 2))
                acb_neg(x, x);
            arb_set_ui(acb_imagref(x), n_randint(state, 50));
            arb_sqrt(acb_imagref(x), acb_imagref(x), 200);
    }

    if (real)
        arb_zero(acb_imagref(x));
}

TEST_FUNCTION_START(_acb_hypgeom_pfq_sum_dfloat, state)
{
    slong iter, used = 0;

    for (iter = 0; iter < 2000 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_ptr a, b;
        acb_t z, s1, s2, t1, t2;
        slong i, p, q, n, prec;
        int real, ok;

        p = n_randint(state, 4);
        q = n_randint(state, 4);
        n = n_randint(state, 300);
        prec = 30 + n_randint(state, 70);
        real = n_randint(state, 2);

        acb_init(z);
        acb_init(s1);
        acb_init(s2);
        acb_init(t1);
        acb_init(t2);

        a = _acb_vec_init(p);
        b = _acb_vec_init(q);

        for (i = 0; i < p; i++)
            randparam(a + i, state, real);
        for (i = 0; i < q; i++)
            randparam(b + i, state, real);

        if (n_randint(state, 4) == 0)
        {
            acb_randtest(z, state, 1 + n_randint(state, 100), 1 + n_randint(state, 12));
        }
        else
        {
            acb_set_ui(z, 1 + n_randint(state, 1000));
            acb_sqrt(z, z, 200);
            arb_set_si(acb_imagref(z), (slong) n_randint(state, 20) - 10);
            acb_mul_2exp_si(z, z, (slong) n_randint(state, 30) - 15);
            if (n_randint(state, 2))
                acb_neg(z, z);
            if (n_randint(state, 4) == 0)
                arb_add_error_2exp_si(acb_realref(z), -(slong) n_randint(state, 100));
        }
        if (real)
            arb_zero(acb_imagref(z));

        acb_randtest(s2, state, 1 + n_randint(state, 500), 1 + n_randint(state, 5));
        acb_randtest(t2, state, 1 + n_randint(state, 500), 1 + n_randint(state, 5));

        ok = _acb_hypgeom_pfq_sum_dfloat(s2, t2, a, p, b, q, z, n, prec);

        if (ok)
        {
            used++;

            acb_hypgeom_pfq_sum_forward(s1, t1, a, p, b, q, z, n, 300);

            if (!acb_overlaps(s1, s2) || !acb_overlaps(t1, t2))
            {
                flint_printf("FAIL: overlap\n\n");
                flint_printf("p = %wd, q = %wd, n = %wd, prec = %wd\n\n", p, q, n, prec);
                for (i = 0; i < p; i++)
                {
                    flint_printf("a[%wd] = ", i); acb_printn(a + i, 30, 0); flint_printf("\n");
                }
                for (i = 0; i < q; i++)
                {
                    flint_printf("b[%wd] = ", i); acb_printn(b + i, 30, 0); flint_printf("\n");
                }
                flint_printf("z = "); acb_printn(z, 30, 0); flint_printf("\n\n");
                flint_printf("s1 = "); acb_printn(s1, 30, 0); flint_printf("\n\n");
                flint_printf("s2 = "); acb_printn(s2, 30, 0); flint_printf("\n\n");
                flint_printf("t1 = "); acb_printn(t1, 30, 0); flint_printf("\n\n");
                flint_printf("t2 = "); acb_printn(t2, 30, 0); flint_printf("\n\n");
                flint_abort();
            }

            /* about as accurate as the ball arithmetic at the same
               precision, for exact input */
            if (prec <= 80)
            {
                int exact = acb_is_exact(z);

                for (i = 0; exact && i < p; i++)
                    exact = acb_is_exact(a + i);
                for (i = 0; exact && i < q; i++)
                    exact = acb_is_exact(b + i);

                if (exact)
                {
                    acb_hypgeom_pfq_sum_forward(s1, t1, a, p, b, q, z, n, prec);

                    if (acb_is_finite(s1) && !acb_contains_zero(s1) && acb_rel_accuracy_bits(s1) > 10
                        && acb_rel_accuracy_bits(s2) < FLINT_MIN(acb_rel_accuracy_bits(s1), prec - 8) - 4)
                    {
                        flint_printf("FAIL: accuracy\n\n");
                        flint_printf("p = %wd, q = %wd, n = %wd, prec = %wd\n\n", p, q, n, prec);
                        for (i = 0; i < p; i++)
                        {
                            flint_printf("a[%wd] = ", i); acb_printn(a + i, 30, 0); flint_printf("\n");
                        }
                        for (i = 0; i < q; i++)
                        {
                            flint_printf("b[%wd] = ", i); acb_printn(b + i, 30, 0); flint_printf("\n");
                        }
                        flint_printf("z = "); acb_printn(z, 30, 0); flint_printf("\n\n");
                        flint_printf("s1 = "); acb_printn(s1, 30, 0); flint_printf("\n\n");
                        flint_printf("s2 = "); acb_printn(s2, 30, 0); flint_printf("\n\n");
                        flint_abort();
                    }
                }
            }
        }

        _acb_vec_clear(a, p);
        _acb_vec_clear(b, q);

        acb_clear(z);
        acb_clear(s1);
        acb_clear(s2);
        acb_clear(t1);
        acb_clear(t2);
    }

    /* A terminating sum whose last denominator vanishes (only the next
       term has the pole): s finite, equal to the forward recurrence, in
       dfloat and nfloat; the sum of the singular case of Gamma(-n, z),
       which had given nan + 0i */
    for (iter = 0; iter < 200 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_struct a[1], b[2];
        acb_t z, s1, s2, t1, t2;
        slong n, prec, kern;
        int ok;

        acb_init(a); acb_init(b); acb_init(b + 1);
        acb_init(z); acb_init(s1); acb_init(s2); acb_init(t1); acb_init(t2);

        n = 6 + n_randint(state, 40);
        acb_set_si(a, -n - (slong) n_randint(state, 3));
        acb_set_si(b, 1 - n);
        acb_one(b + 1);
        arb_set_d(acb_realref(z), (double) n_randint(state, 400) / 16.0 - 12.5);
        arb_set_d(acb_imagref(z), n_randint(state, 2) ? (double) n_randint(state, 400) / 16.0 - 12.5 : 0.0);

        for (kern = 0; kern < 2; kern++)
        {
            prec = (kern == 0) ? 64 : 128 + n_randint(state, 64);
            if (kern == 0)
                ok = _acb_hypgeom_pfq_sum_dfloat(s1, t1, a, 1, b, 2, z, n, prec);
            else
                ok = _acb_hypgeom_pfq_sum_nfloat(s1, t1, a, 1, b, 2, z, n, prec);
            acb_hypgeom_pfq_sum_forward(s2, t2, a, 1, b, 2, z, n, prec + 64);

            if (ok && (!acb_is_finite(s1) || !acb_overlaps(s1, s2)))
            {
                flint_printf("FAIL: terminating sum with a vanishing last denominator (%wd)\n\n", kern);
                flint_printf("n = %wd, z = ", n); acb_printn(z, 30, 0); flint_printf("\n\n");
                flint_printf("s1 = "); acb_printn(s1, 30, 0); flint_printf("\n\n");
                flint_printf("s2 = "); acb_printn(s2, 30, 0); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(a); acb_clear(b); acb_clear(b + 1);
        acb_clear(z); acb_clear(s1); acb_clear(s2); acb_clear(t1); acb_clear(t2);
    }

    /* (where the double-double arithmetic is available) */
    if (used == 0 && dfloat_is_supported())
    {
        flint_printf("FAIL: never used\n");
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}
