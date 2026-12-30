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

/* The Bessel functions and the incomplete gamma functions, values and
   jets in the order, at orders exactly at or extremely close to the
   integers (either sign): nu = n (1 + d) or n + d with d = 2^-(p/2),
   2^-p, 2^-2p and 2^-(4p + 50) at the precision p (also times i or 3 + 5i), which take the
   parameters with more bits than the working precision near the poles
   of Gamma.  The results overlap with those at a higher precision, are
   finite where those are, and are accurate to within a few bits of the
   precision (relative to the largest coefficient for the jets) unless
   that higher precision is no more accurate.  (Found: J_nu(n/2), nu =
   -10^6 (1 + 2^-128), at 128 bits to 35 bits; the jet of gamma*(s, 100),
   s = -10^4 - 2^-158, nan; gamma*(-100, 100) and P(-100, 100) nan.) */

static void
ni_eval(acb_ptr r, int kind, const acb_t x, const acb_t z, slong len, slong prec)
{
    if (len == 0)
    {
        if (kind == 0) acb_hypgeom_bessel_j(r, x, z, prec);
        else if (kind == 1) acb_hypgeom_bessel_y(r, x, z, prec);
        else if (kind == 2) acb_hypgeom_bessel_i(r, x, z, prec);
        else if (kind == 3) acb_hypgeom_bessel_k(r, x, z, prec);
        else if (kind == 4) acb_hypgeom_gamma_upper(r, x, z, 0, prec);
        else if (kind == 5) acb_hypgeom_gamma_upper(r, x, z, 1, prec);
        else if (kind == 6) acb_hypgeom_gamma_lower(r, x, z, 1, prec);
        else acb_hypgeom_gamma_lower(r, x, z, 2, prec);
    }
    else
    {
        if (kind == 0) acb_hypgeom_bessel_j_jet(r, x, z, len, 1, prec);
        else if (kind == 1) acb_hypgeom_bessel_y_jet(r, x, z, len, 1, prec);
        else if (kind == 2) acb_hypgeom_bessel_i_jet(r, x, z, len, 1, prec);
        else if (kind == 3) acb_hypgeom_bessel_k_jet(r, x, z, len, 1, prec);
        else if (kind == 4) acb_hypgeom_gamma_upper_jet(r, x, z, len, 1, 0, prec);
        else if (kind == 5) acb_hypgeom_gamma_upper_jet(r, x, z, len, 1, 1, prec);
        else if (kind == 6) acb_hypgeom_gamma_lower_jet(r, x, z, len, 1, 1, prec);
        else acb_hypgeom_gamma_lower_jet(r, x, z, len, 1, 2, prec);
    }
}

/* the largest radius against the largest midpoint, in bits (the
   accuracy relative to the scale of the coefficients) */
static slong
ni_acc(acb_srcptr r, slong n)
{
    mag_t a, b, t;
    slong k, acc;

    mag_init(a); mag_init(b); mag_init(t);
    for (k = 0; k < n; k++)
    {
        mag_hypot(t, arb_radref(acb_realref(r + k)), arb_radref(acb_imagref(r + k)));
        mag_max(a, a, t);
        acb_get_mag(t, r + k);
        mag_max(b, b, t);
    }
    if (mag_is_zero(a))
        acc = WORD_MAX;
    else if (!mag_is_finite(a) || mag_is_zero(b))
        acc = -WORD_MAX;
    else
    {
        mag_div(t, b, a);
        acc = mag_is_finite(t) ? MAG_EXP(t) - 1 : WORD_MAX;
    }
    mag_clear(a); mag_clear(b); mag_clear(t);
    return acc;
}

TEST_FUNCTION_START(acb_hypgeom_near_integer, state)
{
    slong iter;

    for (iter = 0; iter < 400 * 0.1 * flint_test_multiplier(); iter++)
    {
        static const slong ns[8] = { 0, 1, 2, 3, 17, 100, 1000, 100000 };
        acb_ptr r1, r2;
        acb_t x, z, d;
        slong prec, prec2, len, n, L, acc1, acc2, k;
        int kind, type, rel, ok;
        double a;

        prec = 32 + n_randint(state, 300);
        prec2 = prec + 60 + n_randint(state, 60);
        kind = n_randint(state, 8);
        len = n_randint(state, 2) ? 0 : 1 + n_randint(state, 3);
        L = FLINT_MAX(len, 1);
        r1 = _acb_vec_init(L);
        r2 = _acb_vec_init(L);
        acb_init(x); acb_init(z); acb_init(d);

        n = ns[n_randint(state, 8)];
        if (n_randint(state, 2))
            n = -n;
        type = n_randint(state, 5);
        rel = n_randint(state, 2) && n != 0;

        /* d */
        acb_one(d);
        if (type == 0)
            acb_mul_2exp_si(d, d, -prec / 2);
        else if (type == 1)
            acb_mul_2exp_si(d, d, -prec);
        else if (type == 2)
            acb_mul_2exp_si(d, d, -2 * prec);
        else if (type == 3)
            acb_mul_2exp_si(d, d, -4 * prec - 50);
        else
            acb_zero(d);
        if (n_randint(state, 2))
            acb_neg(d, d);
        /* (also complex offsets: i d, (3 + 5i) d) */
        if (n_randint(state, 3) == 0)
            acb_mul_onei(d, d);
        else if (n_randint(state, 4) == 0)
        {
            acb_t u;
            acb_init(u);
            acb_set_si_si(u, 3, 5);
            acb_mul(d, d, u, ARF_PREC_EXACT);
            acb_clear(u);
        }
        if (rel)
            acb_mul_si(d, d, n, ARF_PREC_EXACT);
        acb_set_si(x, n);
        acb_add(x, x, d, ARF_PREC_EXACT);

        /* z: from 1/100 to 10 |n| (or 30), real or complex */
        a = (n == 0 ? 3.0 : (double) FLINT_ABS(n)) * ldexp(1.0 + n_randint(state, 64) / 64.0, (int) n_randint(state, 10) - 6);
        if (n_randint(state, 2))
            acb_set_d(z, a);
        else
            acb_set_d_d(z, a * 0.8, a * 0.6);

        ni_eval(r1, kind, x, z, len, prec);
        ni_eval(r2, kind, x, z, len, prec2);

        ok = 1;
        for (k = 0; k < L; k++)
            if (!acb_overlaps(r1 + k, r2 + k))
                ok = 0;
        if (!ok)
        {
            flint_printf("FAIL: overlap\n\n");
            flint_printf("kind = %d, len = %wd, prec = %wd, n = %wd, type = %d, rel = %d\n", kind, len, prec, n, type, rel);
            flint_printf("x = "); acb_printd(x, 30); flint_printf("\nz = "); acb_printd(z, 20); flint_printf("\n");
            for (k = 0; k < L; k++)
            {
                acb_printd(r1 + k, 20); flint_printf("\n");
                acb_printd(r2 + k, 20); flint_printf("\n");
            }
            flint_abort();
        }

        /* (gamma(s, z) at the poles: indeterminate, at both precisions) */
        acc1 = ni_acc(r1, L);
        acc2 = ni_acc(r2, L);
        if (acc1 < prec - 30 && acc2 >= acc1 + 50)
        {
            flint_printf("FAIL: accuracy\n\n");
            flint_printf("kind = %d, len = %wd, prec = %wd, n = %wd, type = %d, rel = %d, acc = %wd, %wd\n",
                kind, len, prec, n, type, rel, acc1, acc2);
            flint_printf("x = "); acb_printd(x, 30); flint_printf("\nz = "); acb_printd(z, 20); flint_printf("\n");
            for (k = 0; k < L; k++)
            {
                acb_printd(r1 + k, 20); flint_printf("\n");
                acb_printd(r2 + k, 20); flint_printf("\n");
            }
            flint_abort();
        }

        _acb_vec_clear(r1, L);
        _acb_vec_clear(r2, L);
        acb_clear(x); acb_clear(z); acb_clear(d);
    }

    TEST_FUNCTION_END(state);
}
