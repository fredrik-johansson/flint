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
#include "acb_hypgeom/impl.h"

/* a parameter: random with few bits and possibly a radius, or a
   full-precision value of moderate size, optionally near a negative
   integer, real or complex */
static void
randparam_bgs(acb_t x, flint_rand_t state, int real)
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

TEST_FUNCTION_START(_acb_hypgeom_pfq_sum_bgs, state)
{
    slong iter, used = 0;

    for (iter = 0; iter < 300 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_ptr a, b;
        acb_t z, s1, s2, t1, t2;
        slong i, p, q, n, prec;
        int real, ok;

        p = n_randint(state, 5);
        q = n_randint(state, 5);
        n = n_randint(state, (n_randint(state, 4) == 0) ? 3000 : 300);
        prec = 30 + n_randint(state, (n_randint(state, 4) == 0) ? 3000 : 600);
        real = n_randint(state, 2);

        acb_init(z);
        acb_init(s1);
        acb_init(s2);
        acb_init(t1);
        acb_init(t2);

        a = _acb_vec_init(p);
        b = _acb_vec_init(q);

        for (i = 0; i < p; i++)
            randparam_bgs(a + i, state, real);
        for (i = 0; i < q; i++)
            randparam_bgs(b + i, state, real);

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

        ok = _acb_hypgeom_pfq_sum_bgs(s2, t2, a, p, b, q, z, n, prec);

        if (ok)
        {
            used++;

            acb_hypgeom_pfq_sum_forward(s1, t1, a, p, b, q, z, n, prec + 200);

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
               precision, for exact input (the extrapolation losses are
               covered by the working precision) */
            if (1)
            {
                int exact = acb_is_exact(z);

                for (i = 0; exact && i < p; i++)
                    exact = acb_is_exact(a + i);
                for (i = 0; exact && i < q; i++)
                    exact = acb_is_exact(b + i);

                /* with inexact input, the effect of the radii is
                   bounded separately; allow some looseness */
                {
                    slong tol = exact ? 4 : 12;

                    acb_hypgeom_pfq_sum_forward(s1, t1, a, p, b, q, z, n, prec);

                    if (acb_is_finite(s1) && !acb_contains_zero(s1) && acb_rel_accuracy_bits(s1) > 10
                        && acb_rel_accuracy_bits(s2) < FLINT_MIN(acb_rel_accuracy_bits(s1), prec - 8) - tol)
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
                        flint_printf("acc %wd %wd\n", acb_rel_accuracy_bits(s1), acb_rel_accuracy_bits(s2));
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

    if (used == 0)
    {
        flint_printf("FAIL: never used\n");
        flint_abort();
    }

    /* the jets: sum_(k<n) t_k(e) mod e^m, t_(k+1) = t_k w / (b + k + beta e),
       against rectangular splitting */
    used = 0;
    for (iter = 0; iter < 200 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t b, beta, w;
        acb_ptr r1, r2;
        slong m, n, prec, j;

        acb_init(b); acb_init(beta); acb_init(w);
        m = 1 + n_randint(state, 4);
        n = 16 + n_randint(state, 600);
        prec = 64 + n_randint(state, 1500);
        r1 = _acb_vec_init(m);
        r2 = _acb_vec_init(m);

        acb_set_si(b, (slong) n_randint(state, 60) - 20);
        arb_set_d(acb_imagref(b), (double) n_randint(state, 4000) / 64.0 - 30.0);
        if (n_randint(state, 2))
            arb_set_d(acb_realref(b), (double) n_randint(state, 4000) / 128.0 - 10.0);
        if (n_randint(state, 4) == 0)
            arb_zero(acb_imagref(b));
        acb_set_si(beta, 1 + n_randint(state, 3));
        if (n_randint(state, 2))
            acb_neg(beta, beta);
        acb_urandom(w, state, prec + 20);
        acb_mul_2exp_si(w, w, n_randint(state, 9));
        acb_get_mid(w, w);
        if (n_randint(state, 2))
            arb_zero(acb_imagref(w));

        if (_acb_hypgeom_pfq_jet_bgs_sum(r2, b, beta, w, n, m, prec))
        {
            used++;
            if (_acb_hypgeom_pfq_jet_rs_sum(r1, NULL, NULL, 0, b, beta, 1, w, n, m, prec + 20))
            {
                for (j = 0; j < m; j++)
                {
                    if (!acb_overlaps(r1 + j, r2 + j))
                    {
                        flint_printf("FAIL: jet\n\n");
                        flint_printf("n = %wd, m = %wd, prec = %wd, j = %wd\n\n", n, m, prec, j);
                        flint_printf("b = "); acb_printd(b, 30); flint_printf("\n\n");
                        flint_printf("beta = "); acb_printd(beta, 30); flint_printf("\n\n");
                        flint_printf("w = "); acb_printd(w, 30); flint_printf("\n\n");
                        flint_printf("r1 = "); acb_printd(r1 + j, 30); flint_printf("\n\n");
                        flint_printf("r2 = "); acb_printd(r2 + j, 30); flint_printf("\n\n");
                        flint_abort();
                    }
                }
            }
        }

        _acb_vec_clear(r1, m);
        _acb_vec_clear(r2, m);
        acb_clear(b); acb_clear(beta); acb_clear(w);
    }

    if (used == 0)
    {
        flint_printf("FAIL: jet never used\n");
        flint_abort();
    }

    /* jets with p upper and q lower parameters (p + q <= 3), against
       rectangular splitting */
    used = 0;
    for (iter = 0; iter < 200 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_struct a[3], alpha[3], b[3], beta[3];
        acb_t w;
        acb_ptr r1, r2;
        slong m, n, prec, j, p, q;

        q = 1 + n_randint(state, 3);
        p = n_randint(state, 4 - q);
        if (p >= q)
            p = q - 1;
        for (j = 0; j < 3; j++)
        {
            acb_init(a + j); acb_init(alpha + j); acb_init(b + j); acb_init(beta + j);
        }
        acb_init(w);
        m = 1 + n_randint(state, 4);
        n = 16 + n_randint(state, 600);
        prec = 64 + n_randint(state, 1000);
        r1 = _acb_vec_init(m);
        r2 = _acb_vec_init(m);

        for (j = 0; j < p + q; j++)
        {
            acb_ptr x = (j < p) ? a + j : b + j - p;
            acb_ptr y = (j < p) ? alpha + j : beta + j - p;
            arb_set_d(acb_realref(x), (double) n_randint(state, 4000) / 128.0 - 10.0);
            if (n_randint(state, 2))
                arb_set_d(acb_imagref(x), (double) n_randint(state, 4000) / 64.0 - 30.0);
            acb_set_si(y, n_randint(state, 3));
            if (n_randint(state, 2))
                acb_neg(y, y);
        }
        acb_urandom(w, state, prec + 20);
        acb_mul_2exp_si(w, w, n_randint(state, 7));
        acb_get_mid(w, w);
        if (n_randint(state, 2))
            arb_zero(acb_imagref(w));

        if (_acb_hypgeom_pfq_jet_bgs_sum_pq(r2, a, alpha, p, b, beta, q, w, n, m, prec))
        {
            used++;
            if (_acb_hypgeom_pfq_jet_rs_sum(r1, a, alpha, p, b, beta, q, w, n, m, prec + 20))
            {
                for (j = 0; j < m; j++)
                {
                    if (!acb_overlaps(r1 + j, r2 + j))
                    {
                        flint_printf("FAIL: jet (p, q)\n\n");
                        flint_printf("p = %wd, q = %wd, n = %wd, m = %wd, prec = %wd, j = %wd\n\n", p, q, n, m, prec, j);
                        flint_printf("w = "); acb_printd(w, 30); flint_printf("\n\n");
                        flint_printf("r1 = "); acb_printd(r1 + j, 30); flint_printf("\n\n");
                        flint_printf("r2 = "); acb_printd(r2 + j, 30); flint_printf("\n\n");
                        flint_abort();
                    }
                }
            }
        }

        _acb_vec_clear(r1, m);
        _acb_vec_clear(r2, m);
        for (j = 0; j < 3; j++)
        {
            acb_clear(a + j); acb_clear(alpha + j); acb_clear(b + j); acb_clear(beta + j);
        }
        acb_clear(w);
    }

    if (used == 0)
    {
        flint_printf("FAIL: jet (p, q) never used\n");
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}
