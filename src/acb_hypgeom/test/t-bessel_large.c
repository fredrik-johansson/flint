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

/* The public Bessel and incomplete gamma functions with the order and
   the argument both of size 2^100 to 2^500 (the saddle-point kernel in
   frames, the expansions and the recurrences in the order), real and
   complex, at ratios z / nu across the range, near the turning point
   z = nu + O(nu^(1/3)) (and z = i nu for I and K): the results are
   finite, overlap at two precisions, and satisfy the Wronskians
   W(J, Y) = 2 / (pi z), W(K, I) = 1 / z, the recurrence
   Gamma(s + 1, z) = s Gamma(s, z) + z^s e^-z and the sum
   gamma(s, z) + Gamma(s, z) = Gamma(s).  Where no zero is near (complex
   data off the oscillatory lines), the accuracy is close to the
   precision. */

static double
lrnd(flint_rand_t state)
{
    return n_randint(state, 20001) / 10000.0 - 1.0;
}

static void
bl_fail(const char * what, const acb_t nu, const acb_t z, slong prec, const acb_t a, const acb_t b)
{
    flint_printf("FAIL: %s\n\nprec = %wd\nnu = ", what, prec);
    acb_printd(nu, 20); flint_printf("\nz = "); acb_printd(z, 20);
    flint_printf("\na = "); acb_printd(a, 20); flint_printf("\nb = "); acb_printd(b, 20);
    flint_printf("\n\n");
    flint_abort();
}

TEST_FUNCTION_START(acb_hypgeom_bessel_large, state)
{
    slong iter;

    for (iter = 0; iter < 100 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t nu, nu1, z, t, u, v, j0, j1, y0, y1, i0, i1, k0, k1, g0, g1, gl, ga;
        slong prec, prec2, e;
        int real, type, zreal, off;

        acb_init(nu); acb_init(nu1); acb_init(z); acb_init(t); acb_init(u); acb_init(v);
        acb_init(j0); acb_init(j1); acb_init(y0); acb_init(y1);
        acb_init(i0); acb_init(i1); acb_init(k0); acb_init(k1);
        acb_init(g0); acb_init(g1); acb_init(gl); acb_init(ga);

        prec = 32 + n_randint(state, 170);
        prec2 = prec + 20 + n_randint(state, 60);
        e = 100 + n_randint(state, 401);
        real = n_randint(state, 2);
        type = n_randint(state, 4);

        /* nu = (1 + x/2 + y i/4) 2^e, a short exact number */
        arb_set_d(acb_realref(nu), 1.0 + 0.5 * (n_randint(state, 1025) / 1024.0));
        arb_set_d(acb_imagref(nu), real ? 0.0 : 0.25 * lrnd(state));
        acb_mul_2exp_si(nu, nu, e);
        acb_add_ui(nu1, nu, 1, 2 * e + prec2);

        if (type == 0)
        {
            /* z = r nu, r from 1/8 to 4 */
            arb_set_d(acb_realref(t), ldexp(1.0 + n_randint(state, 1024) / 1024.0, (int) n_randint(state, 6) - 3));
            arb_zero(acb_imagref(t));
            acb_mul(z, nu, t, 2 * e + prec2);
        }
        else if (type == 1)
        {
            /* z = nu + d nu^(1/3), |d| <= 8 */
            arb_set_d(acb_realref(t), 8.0 * lrnd(state));
            arb_zero(acb_imagref(t));
            acb_mul_2exp_si(t, t, e / 3);
            acb_add(z, nu, t, 2 * e + prec2);
        }
        else if (type == 2)
        {
            /* z = i nu (1 + d nu^(-2/3)) */
            arb_set_d(acb_realref(t), 8.0 * lrnd(state));
            arb_zero(acb_imagref(t));
            acb_mul_2exp_si(t, t, e / 3);
            acb_add(z, nu, t, 2 * e + prec2);
            acb_mul_onei(z, z);
        }
        else
        {
            /* z = r e^(i th) nu */
            arb_set_d(acb_realref(t), ldexp(1.0 + n_randint(state, 1024) / 1024.0, (int) n_randint(state, 6) - 3));
            arb_set_d(acb_imagref(t), lrnd(state));
            acb_mul(z, nu, t, 2 * e + prec2);
        }

        /* (the argument rounded to a short exact number) */
        acb_set_round(z, z, e + 30);
        acb_get_mid(z, z);
        zreal = acb_is_real(z);

        acb_hypgeom_bessel_jy(j0, y0, nu, z, prec);
        acb_hypgeom_bessel_jy(j1, y1, nu1, z, prec);
        acb_hypgeom_bessel_i(i0, nu, z, prec);
        acb_hypgeom_bessel_i(i1, nu1, z, prec);
        acb_hypgeom_bessel_k(k0, nu, z, prec);
        acb_hypgeom_bessel_k(k1, nu1, z, prec);
        acb_hypgeom_gamma_upper(g0, nu, z, 0, prec);
        acb_hypgeom_gamma_upper(g1, nu1, z, 0, prec);
        acb_hypgeom_gamma_lower(gl, nu, z, 0, prec);

        if (!acb_is_finite(j0) || !acb_is_finite(y0) || !acb_is_finite(i0) || !acb_is_finite(k0)
            || !acb_is_finite(g0) || !acb_is_finite(gl))
            bl_fail("not finite", nu, z, prec, j0, k0);

        /* W(J, Y) = J_nu Y_nu+1 - J_nu+1 Y_nu = -2 / (pi z) */
        acb_mul(t, j0, y1, prec);
        acb_submul(t, j1, y0, prec);
        acb_const_pi(u, prec);
        acb_mul(u, u, z, prec);
        acb_inv(u, u, prec);
        acb_mul_si(u, u, -2, prec);
        if (!acb_overlaps(t, u))
            bl_fail("W(J, Y)", nu, z, prec, t, u);

        /* W(K, I) = I_nu K_nu+1 + I_nu+1 K_nu = 1 / z */
        acb_mul(t, i0, k1, prec);
        acb_addmul(t, i1, k0, prec);
        acb_inv(u, z, prec);
        if (!acb_overlaps(t, u))
            bl_fail("W(K, I)", nu, z, prec, t, u);

        /* Gamma(s + 1, z) = s Gamma(s, z) + z^s e^-z */
        acb_pow(u, z, nu, prec + e);
        acb_neg(v, z);
        acb_exp(v, v, prec + e);
        acb_mul(u, u, v, prec);
        acb_addmul(u, nu, g0, prec);
        if (!acb_overlaps(u, g1))
            bl_fail("Gamma recurrence", nu, z, prec, u, g1);

        /* gamma(s, z) + Gamma(s, z) = Gamma(s) */
        acb_add(t, gl, g0, prec);
        acb_gamma(ga, nu, prec);
        if (!acb_overlaps(t, ga))
            bl_fail("gamma + Gamma", nu, z, prec, t, ga);

        /* the same at another precision */
        acb_hypgeom_bessel_j(t, nu, z, prec2);
        if (!acb_overlaps(t, j0))
            bl_fail("J at two precisions", nu, z, prec, t, j0);
        acb_hypgeom_bessel_y(t, nu, z, prec2);
        if (!acb_overlaps(t, y0))
            bl_fail("Y at two precisions", nu, z, prec, t, y0);
        acb_hypgeom_bessel_k(t, nu, z, prec2);
        if (!acb_overlaps(t, k0))
            bl_fail("K at two precisions", nu, z, prec, t, k0);
        acb_hypgeom_gamma_upper(t, nu, z, 0, prec2);
        if (!acb_overlaps(t, g0))
            bl_fail("Gamma at two precisions", nu, z, prec, t, g0);

        /* the accuracy away from zeros: complex order or argument, not
           on the turning lines (where J, Y, I oscillate for real data) */
        off = !real || (!zreal && type == 3);
        if (off)
        {
            slong m = prec - 30;
            if (acb_rel_accuracy_bits(k0) < m)
                bl_fail("K accuracy", nu, z, prec, k0, k0);
            if (acb_rel_accuracy_bits(g0) < m)
                bl_fail("Gamma accuracy", nu, z, prec, g0, g0);
            if (!real && (acb_rel_accuracy_bits(j0) < m || acb_rel_accuracy_bits(y0) < m))
                bl_fail("J, Y accuracy", nu, z, prec, j0, y0);
        }

        acb_clear(nu); acb_clear(nu1); acb_clear(z); acb_clear(t); acb_clear(u); acb_clear(v);
        acb_clear(j0); acb_clear(j1); acb_clear(y0); acb_clear(y1);
        acb_clear(i0); acb_clear(i1); acb_clear(k0); acb_clear(k1);
        acb_clear(g0); acb_clear(g1); acb_clear(gl); acb_clear(ga);
    }

    TEST_FUNCTION_END(state);
}
