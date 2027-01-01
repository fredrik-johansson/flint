/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "test_helpers.h"
#include "acb.h"
#include "acb_hypgeom.h"

static void
pfq_sum_check(acb_srcptr a, slong p, acb_srcptr b, slong q, const acb_t z, slong n, slong prec)
{
    acb_t s, t, sr, tr, u, tk;
    mag_t m, mx, r;
    slong k, j;

    acb_init(s); acb_init(t); acb_init(sr); acb_init(tr); acb_init(u); acb_init(tk);
    mag_init(m); mag_init(mx); mag_init(r);

    acb_hypgeom_pfq_sum(s, t, a, p, b, q, z, n, prec);
    acb_hypgeom_pfq_sum_forward(sr, tr, a, p, b, q, z, n, 2 * prec + 300);

    mag_zero(mx);
    acb_one(tk);
    for (k = 0; k < n; k++)
    {
        acb_get_mag(m, tk);
        mag_max(mx, mx, m);
        for (j = 0; j < p; j++)
        {
            acb_add_ui(u, a + j, k, 64);
            acb_mul(tk, tk, u, 64);
        }
        for (j = 0; j < q; j++)
        {
            acb_add_ui(u, b + j, k, 64);
            acb_div(tk, tk, u, 64);
        }
        acb_mul(tk, tk, z, 64);
    }

    if (!acb_overlaps(s, sr) || !acb_overlaps(t, tr))
    {
        flint_printf("FAIL: overlap, prec = %wd, n = %wd\n\n", prec, n);
        flint_printf("s = "); acb_printd(s, 30); flint_printf("\n\n");
        flint_printf("sr = "); acb_printd(sr, 30); flint_printf("\n\n");
        flint_abort();
    }

    /* |err| <= 2^(12 - prec) max |t_k| */
    mag_hypot(r, arb_radref(acb_realref(s)), arb_radref(acb_imagref(s)));
    mag_mul_2exp_si(m, mx, 12 - prec);
    if (mag_is_finite(mx) && mag_cmp(r, m) > 0)
    {
        flint_printf("FAIL: accuracy, prec = %wd, n = %wd, p = %wd, q = %wd\n\n", prec, n, p, q);
        for (j = 0; j < p; j++) { flint_printf("a = "); acb_printd(a + j, 30); flint_printf("\n"); }
        for (j = 0; j < q; j++) { flint_printf("b = "); acb_printd(b + j, 30); flint_printf("\n"); }
        flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
        flint_printf("rad = %g, max |t_k| = %g\n\n", mag_get_d(r), mag_get_d(mx));
        flint_abort();
    }

    acb_clear(s); acb_clear(t); acb_clear(sr); acb_clear(tr); acb_clear(u); acb_clear(tk);
    mag_clear(m); mag_clear(mx); mag_clear(r);
}

/* The accuracy of acb_hypgeom_pfq_sum (see pfq_sum.c): with exact input,
   s has an error of at most about 2^-prec max_k |t_k|, whichever kernel
   it takes; checked with a margin of 12 bits (at most 9 observed), and
   the containment against the forward sum at a higher precision.  0F1,
   1F1, 2F1, 1F2 and 2F0 with real and complex, short and full-length
   parameters and z. */
TEST_FUNCTION_START(acb_hypgeom_pfq_sum_accuracy, state)
{
    slong iter;

    for (iter = 0; iter < 300 * 0.1 * flint_test_multiplier(); iter++)
    {
        static const slong precs[] = { 64, 96, 128, 192, 256, 512, 1024 };
        acb_ptr a, b;
        acb_t z, s, t, sr, tr, u, tk;
        mag_t m, mx, r;
        slong prec, n, j, p, q;
        int fam, cz, cpar, longpar, longz;

        a = _acb_vec_init(2);
        b = _acb_vec_init(3);
        acb_init(z); acb_init(s); acb_init(t); acb_init(sr); acb_init(tr); acb_init(u); acb_init(tk);
        mag_init(m); mag_init(mx); mag_init(r);

        prec = precs[n_randint(state, 7)];
        fam = n_randint(state, 5);
        cz = n_randint(state, 2);
        cpar = n_randint(state, 3) == 0;
        longpar = n_randint(state, 4) == 0;
        longz = n_randint(state, 2);
        p = (fam == 0) ? 0 : (fam == 1 || fam == 3) ? 1 : 2;
        q = (fam == 3) ? 3 : (fam == 4) ? 1 : 2;

        for (j = 0; j < p; j++)
        {
            arb_set_d(acb_realref(a + j), (double) n_randint(state, 4000) / 16.0 - 50.0 + 0.125);
            arb_set_d(acb_imagref(a + j), cpar ? (double) n_randint(state, 400) / 8.0 - 25.0 : 0.0);
        }
        for (j = 0; j < q - 1; j++)
        {
            arb_set_d(acb_realref(b + j), (double) n_randint(state, 4000) / 16.0 - 30.0 + 0.375);
            arb_set_d(acb_imagref(b + j), cpar ? (double) n_randint(state, 400) / 8.0 - 25.0 : 0.0);
        }
        acb_one(b + q - 1);
        if (longpar)
        {
            for (j = 0; j < p; j++)
            {
                acb_const_pi(u, prec);
                acb_mul_2exp_si(u, u, -4);
                acb_add(a + j, a + j, u, prec);
                acb_get_mid(a + j, a + j);
            }
            for (j = 0; j < q - 1; j++)
            {
                acb_const_pi(u, prec);
                acb_mul_2exp_si(u, u, -5);
                acb_add(b + j, b + j, u, prec);
                acb_get_mid(b + j, b + j);
            }
        }
        {
            double zz, ang;
            zz = (fam == 2) ? 0.9 * n_randint(state, 1000) / 1000.0
               : (fam == 4) ? 1.0 / (64.0 * (1 + n_randint(state, 100)))
               : ldexp(1.0 + n_randint(state, 1000) / 1000.0, (int) n_randint(state, 9));
            ang = cz ? (double) n_randint(state, 6283) / 1000.0 : (n_randint(state, 2) ? 0.0 : 3.14159265358979);
            arb_set_d(acb_realref(z), zz * cos(ang));
            arb_set_d(acb_imagref(z), cz ? zz * sin(ang) : 0.0);
            if (longz)
            {
                acb_const_pi(u, prec);
                acb_mul_2exp_si(u, u, -20);
                acb_add(z, z, u, prec);
                acb_get_mid(z, z);
            }
        }

        n = acb_hypgeom_pfq_choose_n(a, p, b, q, z, prec);
        if (fam == 4)
            n = FLINT_MIN(n, 20 + n_randint(state, 20));

        if (n >= 2 && n <= 3000)
            pfq_sum_check(a, p, b, q, z, n, prec);

        _acb_vec_clear(a, 2);
        _acb_vec_clear(b, 3);
        acb_clear(z); acb_clear(s); acb_clear(t); acb_clear(sr); acb_clear(tr); acb_clear(u); acb_clear(tk);
        mag_clear(m); mag_clear(mx); mag_clear(r);
    }

    /* The cases of the review of 1 Jan: p = q with parameters of the
       form k/4 in (1/4, 4) at |z| ~ 0.2 to 0.6, for the rational
       rectangular splitting (which had lowered its precision for the
       later terms by |z|^k alone, not k^(sum a - sum b)); and z^k / (b)_k
       with Re(b) in (-n, 0) and a small imaginary part, a factor close to
       zero inside the range (bgs had lost some 30 bits) */
    for (iter = 0; iter < 100 * 0.1 * flint_test_multiplier(); iter++)
    {
        static const slong precs[] = { 256, 512, 1024, 2048 };
        acb_ptr a, b;
        acb_t z;
        slong prec, n, j, p, q;

        a = _acb_vec_init(3);
        b = _acb_vec_init(3);
        acb_init(z);
        prec = precs[n_randint(state, 4)];

        if (n_randint(state, 2))
        {
            p = 2 + n_randint(state, 2);
            q = p;
            for (j = 0; j < p; j++)
                acb_set_d(a + j, (1 + n_randint(state, 15)) / 4.0);
            for (j = 0; j < q - 1; j++)
                acb_set_d(b + j, (1 + n_randint(state, 7)) / 4.0);
            acb_one(b + q - 1);
            acb_set_d(z, (n_randint(state, 2) ? 1 : -1) * (0.2 + 0.4 * n_randint(state, 1000) / 1000.0));
            n = acb_hypgeom_pfq_choose_n(a, p, b, q, z, prec);
        }
        else
        {
            p = 0;
            q = 1;
            n = 200 + n_randint(state, 600);
            acb_set_d_d(b, -(double) (50 + n_randint(state, n - 100)) - 0.125, 1.0 + n_randint(state, 64) / 16.0);
            acb_set_d(z, 10.0 + n_randint(state, 4000) / 100.0);
        }

        if (n >= 2 && n <= 3000)
            pfq_sum_check(a, p, b, q, z, n, prec);

        _acb_vec_clear(a, 3);
        _acb_vec_clear(b, 3);
        acb_clear(z);
    }

    TEST_FUNCTION_END(state);
}
