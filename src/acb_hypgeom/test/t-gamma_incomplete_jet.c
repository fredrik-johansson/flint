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
#include "acb_poly.h"
#include "acb_hypgeom.h"

/* Checks of the Cartesian jets of the incomplete gamma functions:

   * dGamma(s, z)/ds at s = 1 is e^(-z) log z + E_1(z);
   * Gamma(s + 1, z) = s Gamma(s, z) + z^s e^(-z) as series in s;
   * Q + P = 1 and Gamma(s, z) + gamma(s, z) = Gamma(s) as series in s;
   * the coefficients in z against acb_hypgeom_gamma_upper_series and
     acb_hypgeom_gamma_lower_series;
   * a jet on balls contains the jet at a point of the balls;
   * two precisions overlap. */

static void
randdata(acb_t s, acb_t z, flint_rand_t state, slong prec)
{
    slong e;

    acb_randtest(s, state, 2 + n_randint(state, 100), 4);
    acb_randtest(z, state, 2 + n_randint(state, 100), 4);
    if (n_randint(state, 2))
        arb_zero(acb_imagref(s));
    if (n_randint(state, 2))
        arb_zero(acb_imagref(z));
    if (n_randint(state, 4) == 0)
        acb_set_si(s, -(slong) n_randint(state, 6));
    /* some larger arguments */
    e = n_randint(state, 8);
    if (n_randint(state, 3) == 0)
        acb_mul_2exp_si(z, z, e);
    if (n_randint(state, 3) == 0)
        acb_mul_2exp_si(s, s, e);
    acb_get_mid(s, s);
    acb_get_mid(z, z);
    if (acb_is_zero(z))
        acb_one(z);
}

static int
ok_jet(acb_srcptr a, slong len)
{
    return _acb_vec_is_finite(a, len);
}

TEST_FUNCTION_START(acb_hypgeom_gamma_incomplete_jet, state)
{
    slong iter;

    for (iter = 0; iter < 300 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t s, z, t, u, s1;
        acb_ptr A, B, C, D;
        acb_poly_t P, Z;
        slong sl, zl, prec, prec2, j, k;
        int reg, upper;

        acb_init(s); acb_init(z); acb_init(t); acb_init(u); acb_init(s1);
        acb_poly_init(P); acb_poly_init(Z);

        prec = 32 + n_randint(state, 200);
        prec2 = prec + 50;
        sl = 1 + n_randint(state, 5);
        zl = 1 + n_randint(state, 4);
        reg = n_randint(state, 3);
        upper = n_randint(state, 2);

        A = _acb_vec_init(sl * zl);
        B = _acb_vec_init(sl * zl);
        C = _acb_vec_init(sl + 1);
        D = _acb_vec_init(sl + 1);

        randdata(s, z, state, prec);

        /* the closed form at s = 1 */
        if (iter % 7 == 0)
        {
            acb_one(s);
            acb_hypgeom_gamma_upper_jet(C, s, z, 2, 1, 0, prec);
            acb_neg(t, z);
            acb_exp(t, t, prec);
            acb_log(u, z, prec);
            acb_mul(t, t, u, prec);
            acb_hypgeom_expint(u, s, z, prec);
            acb_add(t, t, u, prec);
            if (ok_jet(C, 2) && !acb_overlaps(C + 1, t))
            {
                flint_printf("FAIL: d/ds at s = 1\n");
                flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                acb_printd(C + 1, 20); flint_printf("\n");
                acb_printd(t, 20); flint_printf("\n");
                flint_abort();
            }
        }

        /* two precisions */
        if (upper)
        {
            acb_hypgeom_gamma_upper_jet(A, s, z, sl, zl, reg, prec);
            acb_hypgeom_gamma_upper_jet(B, s, z, sl, zl, reg, prec2);
        }
        else
        {
            acb_hypgeom_gamma_lower_jet(A, s, z, sl, zl, reg, prec);
            acb_hypgeom_gamma_lower_jet(B, s, z, sl, zl, reg, prec2);
        }
        for (k = 0; k < sl * zl; k++)
        {
            if (!acb_overlaps(A + k, B + k))
            {
                flint_printf("FAIL: overlap\n");
                flint_printf("upper = %d, reg = %d, sl = %wd, zl = %wd, k = %wd\n", upper, reg, sl, zl, k);
                flint_printf("s = "); acb_printd(s, 20); flint_printf("\n");
                flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                acb_printd(A + k, 20); flint_printf("\n");
                acb_printd(B + k, 20); flint_printf("\n");
                flint_abort();
            }
        }

        /* the coefficients in z at j = 0 */
        if (zl > 1 && ok_jet(A, sl * zl))
        {
            acb_poly_set_coeff_acb(Z, 0, z);
            acb_poly_set_coeff_si(Z, 1, 1);
            if (upper)
                acb_hypgeom_gamma_upper_series(P, s, Z, reg, zl, prec2);
            else
                acb_hypgeom_gamma_lower_series(P, s, Z, reg, zl, prec2);
            for (k = 0; k < zl; k++)
            {
                acb_poly_get_coeff_acb(t, P, k);
                if (!acb_overlaps(t, A + k))
                {
                    flint_printf("FAIL: z coefficients\n");
                    flint_printf("upper = %d, reg = %d, k = %wd\n", upper, reg, k);
                    flint_printf("s = "); acb_printd(s, 20); flint_printf("\n");
                    flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                    acb_printd(A + k, 20); flint_printf("\n");
                    acb_printd(t, 20); flint_printf("\n");
                    flint_abort();
                }
            }
        }

        /* Gamma(s + 1, z) = (s + e) Gamma(s, z) + z^(s + e) e^(-z) */
        if (upper && reg == 0)
        {
            acb_add_ui(s1, s, 1, prec);
            acb_hypgeom_gamma_upper_jet(C, s1, z, sl, 1, 0, prec);
            acb_hypgeom_gamma_upper_jet(D, s, z, sl, 1, 0, prec);
            /* (s + e) D */
            for (j = sl - 1; j >= 0; j--)
            {
                acb_mul(t, D + j, s, prec);
                if (j > 0)
                    acb_add(t, t, D + j - 1, prec);
                acb_swap(D + j, t);
            }
            /* + z^s e^(-z) (log z)^j / j! */
            acb_pow(t, z, s, prec);
            acb_neg(u, z);
            acb_exp(u, u, prec);
            acb_mul(t, t, u, prec);
            acb_log(u, z, prec);
            for (j = 0; j < sl; j++)
            {
                acb_add(D + j, D + j, t, prec);
                acb_mul(t, t, u, prec);
                acb_div_ui(t, t, j + 1, prec);
            }
            for (j = 0; j < sl; j++)
            {
                if (!acb_overlaps(C + j, D + j))
                {
                    flint_printf("FAIL: recurrence in s\n");
                    flint_printf("j = %wd\n", j);
                    flint_printf("s = "); acb_printd(s, 20); flint_printf("\n");
                    flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                    acb_printd(C + j, 20); flint_printf("\n");
                    acb_printd(D + j, 20); flint_printf("\n");
                    flint_abort();
                }
            }
        }

        /* Gamma(s, z) + gamma(s, z) = Gamma(s) */
        if (reg == 0 && !(acb_is_int(s) && arb_is_nonpositive(acb_realref(s))))
        {
            acb_hypgeom_gamma_upper_jet(C, s, z, sl, 1, 0, prec);
            acb_hypgeom_gamma_lower_jet(D, s, z, sl, 1, 0, prec);
            _acb_vec_add(C, C, D, sl, prec);
            {
                acb_ptr h = _acb_vec_init(2);
                acb_set(h, s);
                acb_one(h + 1);
                _acb_poly_gamma_series(D, h, 2, sl, prec);
                _acb_vec_clear(h, 2);
            }
            for (j = 0; j < sl; j++)
            {
                if (!acb_overlaps(C + j, D + j))
                {
                    flint_printf("FAIL: Gamma(s, z) + gamma(s, z) = Gamma(s)\n");
                    flint_printf("j = %wd\n", j);
                    flint_printf("s = "); acb_printd(s, 20); flint_printf("\n");
                    flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                    acb_printd(C + j, 20); flint_printf("\n");
                    acb_printd(D + j, 20); flint_printf("\n");
                    flint_abort();
                }
            }
        }

        /* Q + P = 1 */
        if (reg == 1)
        {
            acb_hypgeom_gamma_upper_jet(C, s, z, sl, 1, 1, prec);
            acb_hypgeom_gamma_lower_jet(D, s, z, sl, 1, 1, prec);
            for (j = 0; j < sl; j++)
            {
                acb_add(t, C + j, D + j, prec);
                if (j == 0)
                    acb_sub_ui(t, t, 1, prec);
                if (!acb_contains_zero(t))
                {
                    flint_printf("FAIL: Q + P = 1\n");
                    flint_printf("j = %wd\n", j);
                    flint_printf("s = "); acb_printd(s, 20); flint_printf("\n");
                    flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                    acb_printd(C + j, 20); flint_printf("\n");
                    acb_printd(D + j, 20); flint_printf("\n");
                    flint_abort();
                }
            }
        }

        /* a jet on balls contains the jet at a point */
        if (n_randint(state, 2))
        {
            acb_t sb, zb, sp, zp;
            mag_t r;

            acb_init(sb); acb_init(zb); acb_init(sp); acb_init(zp);
            mag_init(r);

            mag_set_ui_2exp_si(r, 1, -10 - (slong) n_randint(state, 40));
            acb_set(sb, s);
            acb_set(zb, z);
            arb_add_error_mag(acb_realref(sb), r);
            if (!arb_is_zero(acb_imagref(s)))
                arb_add_error_mag(acb_imagref(sb), r);
            arb_add_error_mag(acb_realref(zb), r);

            /* a point of the balls */
            acb_set(sp, s);
            acb_set(zp, z);
            mag_mul_2exp_si(r, r, -1);
            arf_set_mag(arb_midref(acb_imagref(u)), r);
            arb_add_arf(acb_realref(sp), acb_realref(sp), arb_midref(acb_imagref(u)), ARF_PREC_EXACT);
            arb_sub_arf(acb_realref(zp), acb_realref(zp), arb_midref(acb_imagref(u)), ARF_PREC_EXACT);

            if (upper)
            {
                acb_hypgeom_gamma_upper_jet(A, sb, zb, sl, zl, reg, prec);
                acb_hypgeom_gamma_upper_jet(B, sp, zp, sl, zl, reg, prec);
            }
            else
            {
                acb_hypgeom_gamma_lower_jet(A, sb, zb, sl, zl, reg, prec);
                acb_hypgeom_gamma_lower_jet(B, sp, zp, sl, zl, reg, prec);
            }
            for (k = 0; k < sl * zl; k++)
            {
                if (!acb_overlaps(A + k, B + k))
                {
                    flint_printf("FAIL: balls\n");
                    flint_printf("upper = %d, reg = %d, sl = %wd, zl = %wd, k = %wd\n", upper, reg, sl, zl, k);
                    flint_printf("s = "); acb_printd(sb, 20); flint_printf("\n");
                    flint_printf("z = "); acb_printd(zb, 20); flint_printf("\n");
                    acb_printd(A + k, 20); flint_printf("\n");
                    acb_printd(B + k, 20); flint_printf("\n");
                    flint_abort();
                }
            }

            acb_clear(sb); acb_clear(zb); acb_clear(sp); acb_clear(zp);
            mag_clear(r);
        }

        _acb_vec_clear(A, sl * zl);
        _acb_vec_clear(B, sl * zl);
        _acb_vec_clear(C, sl + 1);
        _acb_vec_clear(D, sl + 1);
        acb_clear(s); acb_clear(z); acb_clear(t); acb_clear(u); acb_clear(s1);
        acb_poly_clear(P); acb_poly_clear(Z);
    }

    TEST_FUNCTION_END(state);
}
