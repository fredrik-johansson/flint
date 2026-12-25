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

static int
jet_exp(acb_t res, const acb_t x, void * param, slong prec)
{
    acb_mul(res, x, (acb_srcptr) param, prec);
    acb_exp(res, res, prec);
    return 1;
}

static int
jet_bessel_j(acb_t res, const acb_t x, void * param, slong prec)
{
    acb_hypgeom_bessel_j(res, x, (acb_srcptr) param, prec);
    return acb_is_finite(res);
}

/* sup |J_nu(z)| over the ball nu, from the integral representation */
static int
jet_bessel_j_bound(mag_t M, const acb_t x, void * param)
{
    mag_t Dz, Dnu;
    int ok;
    mag_init(Dz); mag_init(Dnu);
    ok = _acb_hypgeom_bessel_integration_bounds(M, Dz, Dnu, 0, x, (acb_srcptr) param);
    mag_clear(Dz); mag_clear(Dnu);
    return ok;
}

TEST_FUNCTION_START(acb_hypgeom_jet_dft, state)
{
    slong iter;

    /* exp(a x): c_k = a^k e^(a x0) / k! */
    for (iter = 0; iter < 200 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_ptr c;
        acb_t a, x0, t, u;
        mag_t R;
        slong len = 1 + n_randint(state, 10), prec = 32 + n_randint(state, 300), k;

        c = _acb_vec_init(len);
        acb_init(a); acb_init(x0); acb_init(t); acb_init(u);
        mag_init(R);

        acb_randtest(a, state, 1 + n_randint(state, 100), 3);
        acb_randtest(x0, state, 1 + n_randint(state, 100), 3);
        acb_get_mid(a, a);
        acb_get_mid(x0, x0);
        mag_one(R);

        if (!_acb_hypgeom_jet_dft(c, jet_exp, NULL, a, x0, R, len, prec))
        {
            flint_printf("FAIL: jet_dft (exp) failed\n");
            flint_abort();
        }

        acb_mul(u, a, x0, prec + 30);
        acb_exp(u, u, prec + 30);
        for (k = 0; k < len; k++)
        {
            if (!acb_overlaps(c + k, u) || (acb_rel_accuracy_bits(u) > prec - 20
                && !acb_is_zero(u) && acb_rel_accuracy_bits(c + k) < prec - 40 - 2 * len))
            {
                flint_printf("FAIL: exp jet\n\nlen = %wd, prec = %wd, k = %wd\n", len, prec, k);
                flint_printf("a = "); acb_printd(a, 20); flint_printf("\n");
                flint_printf("x0 = "); acb_printd(x0, 20); flint_printf("\n");
                flint_printf("c = "); acb_printd(c + k, 20); flint_printf("\n");
                flint_printf("u = "); acb_printd(u, 20); flint_printf("\n");
                flint_abort();
            }
            acb_mul(u, u, a, prec + 30);
            acb_div_ui(u, u, k + 1, prec + 30);
        }

        _acb_vec_clear(c, len);
        acb_clear(a); acb_clear(x0); acb_clear(t); acb_clear(u);
        mag_clear(R);
    }

    /* Y_n(z) = (dJ_nu / dnu at nu = n + (-1)^n dJ_nu / dnu at nu = -n) / pi */
    for (iter = 0; iter < 100 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_ptr c1, c2;
        acb_t z, x0, y, t;
        mag_t R;
        slong n = n_randint(state, 30), prec = 32 + n_randint(state, 200), len = 2 + n_randint(state, 3);

        c1 = _acb_vec_init(len);
        c2 = _acb_vec_init(len);
        acb_init(z); acb_init(x0); acb_init(y); acb_init(t);
        mag_init(R);

        acb_set_ui(z, 1 + n_randint(state, 1000));
        acb_mul_2exp_si(z, z, -(slong) n_randint(state, 6));
        if (n_randint(state, 2))
        {
            arb_set_ui(acb_imagref(z), 1 + n_randint(state, 100));
            arb_mul_2exp_si(acb_imagref(z), acb_imagref(z), -3);
        }
        mag_one(R);

        acb_set_si(x0, n);
        if (!_acb_hypgeom_jet_dft(c1, jet_bessel_j, jet_bessel_j_bound, z, x0, R, len, prec))
        {
            flint_printf("FAIL: jet_dft (J) failed\n");
            flint_abort();
        }
        acb_set_si(x0, -n);
        if (!_acb_hypgeom_jet_dft(c2, jet_bessel_j, jet_bessel_j_bound, z, x0, R, len, prec))
        {
            flint_printf("FAIL: jet_dft (J) failed\n");
            flint_abort();
        }

        if (n % 2)
            acb_sub(t, c1 + 1, c2 + 1, prec);
        else
            acb_add(t, c1 + 1, c2 + 1, prec);
        acb_const_pi(y, prec);
        acb_div(t, t, y, prec);

        acb_set_si(x0, n);
        acb_hypgeom_bessel_y(y, x0, z, prec);

        /* also c_0 = J_n(z) */
        acb_hypgeom_bessel_j(x0, x0, z, prec);

        if (!acb_overlaps(t, y) || !acb_overlaps(c1, x0)
            || (acb_rel_accuracy_bits(y) > prec / 2 && acb_rel_accuracy_bits(t) < prec / 2 - 30))
        {
            flint_printf("FAIL: Y_n from the nu-derivatives of J\n\nn = %wd, prec = %wd\n", n, prec);
            flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
            flint_printf("t = "); acb_printd(t, 20); flint_printf("\n");
            flint_printf("y = "); acb_printd(y, 20); flint_printf("\n");
            flint_abort();
        }

        _acb_vec_clear(c1, len);
        _acb_vec_clear(c2, len);
        acb_clear(z); acb_clear(x0); acb_clear(y); acb_clear(t);
        mag_clear(R);
    }

    TEST_FUNCTION_END(state);
}
