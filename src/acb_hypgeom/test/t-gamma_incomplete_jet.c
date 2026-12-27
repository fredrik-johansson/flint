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
#include "acb_poly.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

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

/* the reference for large data: the DFT of the values of Gamma(s, z) */
static int
ref_eval(acb_t res, const acb_t s, void * param, slong prec)
{
    acb_hypgeom_gamma_upper(res, s, (acb_srcptr) param, 0, prec);
    return acb_is_finite(res);
}

static int
ref_bound(mag_t M, const acb_t s, void * param)
{
    mag_t D;
    int ok;
    mag_init(D);
    ok = _acb_hypgeom_gamma_incomplete_integration_bounds(M, D, s, (acb_srcptr) param, 1);
    mag_clear(D);
    return ok && mag_is_finite(M);
}

static int
ref_eval_lower(acb_t res, const acb_t s, void * param, slong prec)
{
    acb_hypgeom_gamma_lower(res, s, (acb_srcptr) param, 0, prec);
    return acb_is_finite(res);
}

static int
ref_bound_lower(mag_t M, const acb_t s, void * param)
{
    mag_t D;
    int ok;
    mag_init(D);
    ok = _acb_hypgeom_gamma_incomplete_integration_bounds(M, D, s, (acb_srcptr) param, 0);
    mag_clear(D);
    return ok && mag_is_finite(M);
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

    /* large data (the expansion at the end point, the series from the
       start near the saddle point, or the DFT): against the DFT of the
       values */
    for (iter = 0; iter < 30 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t s, z;
        acb_ptr A, B;
        mag_t R;
        slong len, prec, k;
        double sa, ph, q;

        acb_init(s); acb_init(z);
        mag_init(R);
        len = 1 + n_randint(state, 5);
        prec = 64 + n_randint(state, 600);
        A = _acb_vec_init(len);
        B = _acb_vec_init(len);

        sa = ldexp(1.0 + n_randint(state, 1000) / 1000.0, 6 + n_randint(state, 34));
        ph = (n_randint(state, 2) ? 0.0 : (n_randint(state, 1000) / 1000.0 - 0.5));
        /* (half of the time near the saddle point z = s, where the
           series from the start applies) */
        if (n_randint(state, 2))
            q = 0.2 + n_randint(state, 400) / 100.0;
        else
            q = 0.85 + n_randint(state, 300) / 1000.0;
        acb_set_d_d(s, sa * cos(ph), sa * sin(ph));
        acb_set_d_d(z, q * sa, (n_randint(state, 2) ? 0.0 : 0.3 * q * sa * (n_randint(state, 100) / 50.0 - 1.0)));

        acb_hypgeom_gamma_upper_jet(A, s, z, len, 1, 0, prec);

        mag_set_d(R, 0.0625);
        if (_acb_hypgeom_jet_dft(B, ref_eval, ref_bound, (void *) z, s, R, len, prec + 20))
        {
            for (k = 0; k < len; k++)
            {
                if (!acb_overlaps(A + k, B + k))
                {
                    flint_printf("FAIL: large data\n");
                    flint_printf("len = %wd, prec = %wd, k = %wd\n", len, prec, k);
                    flint_printf("s = "); acb_printd(s, 20); flint_printf("\n");
                    flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                    acb_printd(A + k, 20); flint_printf("\n");
                    acb_printd(B + k, 20); flint_printf("\n");
                    flint_abort();
                }
            }
        }

            /* the series from the start by itself, where it applies */
            if (_acb_hypgeom_gamma_incomplete_integration_jet(A, s, z, len, prec))
            {
                for (k = 0; k < len; k++)
                {
                    if (!acb_overlaps(A + k, B + k))
                    {
                        flint_printf("FAIL: large data (integration jet)\n");
                        flint_printf("len = %wd, prec = %wd, k = %wd\n", len, prec, k);
                        flint_printf("s = "); acb_printd(s, 20); flint_printf("\n");
                        flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                        acb_printd(A + k, 20); flint_printf("\n");
                        acb_printd(B + k, 20); flint_printf("\n");
                        flint_abort();
                    }
                }
            }

        _acb_vec_clear(A, len);
        _acb_vec_clear(B, len);
        acb_clear(s); acb_clear(z);
        mag_clear(R);
    }

    /* s of many bits, 2^e (11/8 + 3i j/8) + 1/4, z ~ 13 s: the asymptotic
       series with s as a series (it needed s of at most 64 bits, and the
       working precision lacked the bits of the exponent (s - 1) log z) */
    for (iter = 0; iter < 2 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t s, z, t;
        acb_ptr A, B;
        slong k, len = 1 + n_randint(state, 3), prec = 2000 + n_randint(state, 2000);

        acb_init(s); acb_init(z); acb_init(t);
        A = _acb_vec_init(len);
        B = _acb_vec_init(len);

        acb_set_si_si(s, 11, 3 * n_randint(state, 2));
        acb_mul_2exp_si(s, s, 100 + n_randint(state, 200));
        acb_set_d(t, 0.25);
        acb_add(s, s, t, ARF_PREC_EXACT);
        acb_mul_ui(z, s, 13, ARF_PREC_EXACT);
        acb_set_round(z, z, 12);
        if (n_randint(state, 2))
        {
            arb_const_pi(acb_realref(t), prec + 20);
            arb_mul_2exp_si(acb_realref(t), acb_realref(t), -10);
            arb_add_ui(acb_realref(t), acb_realref(t), 1, prec + 20);
            arb_zero(acb_imagref(t));
            acb_mul(z, z, t, prec + 20);
        }
        acb_get_mid(z, z);

        acb_hypgeom_gamma_upper_jet(A, s, z, len, 1, 0, prec);
        acb_hypgeom_gamma_upper_jet(B, s, z, len, 1, 0, prec / 2);
        for (k = 0; k < len; k++)
        {
            if (!acb_overlaps(A + k, B + k) || acb_rel_accuracy_bits(A + k) < prec - 20)
            {
                flint_printf("FAIL: s of many bits\n");
                flint_printf("len = %wd, prec = %wd, k = %wd\n", len, prec, k);
                flint_printf("s = "); acb_printd(s, 20); flint_printf("\n");
                acb_printd(A + k, 20); flint_printf("\n");
                acb_printd(B + k, 20); flint_printf("\n");
                flint_abort();
            }
        }

        _acb_vec_clear(A, len);
        _acb_vec_clear(B, len);
        acb_clear(s); acb_clear(z); acb_clear(t);
    }

    /* rational s of up to 2^70 and short z: the lower function for z
       below s, where P is small (it took two terms of the series, the
       number chosen from the exponent of z alone, and fell to 1 - Q), and
       the upper one near the saddle point z ~ s (the binary splitting
       of the series for rational s), against the DFT of the values,
       with the accuracy */
    for (iter = 0; iter < 10 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t s, z;
        acb_ptr A, B;
        mag_t R;
        slong len, prec, k;
        int upper = n_randint(state, 2);
        double q;

        acb_init(s); acb_init(z);
        mag_init(R);
        len = 1 + n_randint(state, 4);
        prec = 64 + n_randint(state, 400);
        A = _acb_vec_init(len);
        B = _acb_vec_init(len);

        acb_set_ui(s, 1 + n_randint(state, 1000));
        acb_mul_2exp_si(s, s, n_randint(state, 70));
        arb_set_d(acb_imagref(s), 0.25);
        arb_add(acb_realref(s), acb_realref(s), acb_imagref(s), ARF_PREC_EXACT);
        arb_zero(acb_imagref(s));
        /* (a third of the time complex, for the lower function: the
           series by itself) */
        if (!upper && n_randint(state, 3) == 0)
        {
            arb_mul_2exp_si(acb_imagref(s), acb_realref(s), -4 - (slong) n_randint(state, 10));
            arb_set_round(acb_imagref(s), acb_imagref(s), 20);
            arb_get_mid_arb(acb_imagref(s), acb_imagref(s));
        }
        if (upper)
            q = 0.9 + n_randint(state, 200) / 1000.0;
        else
            q = 0.05 + n_randint(state, 900) / 1000.0;
        arb_set_d(acb_realref(z), q);
        arb_mul(acb_realref(z), acb_realref(z), acb_realref(s), 20);
        acb_get_mid(z, z);
        if (acb_is_zero(z))
            acb_one(z);

        if (upper)
            acb_hypgeom_gamma_upper_jet(A, s, z, len, 1, 0, prec);
        else
            acb_hypgeom_gamma_lower_jet(A, s, z, len, 1, 0, prec);

        mag_set_d(R, 0.0625);
        if (_acb_hypgeom_jet_dft(B, upper ? ref_eval : ref_eval_lower,
                upper ? ref_bound : ref_bound_lower, (void *) z, s, R, len, prec + 20))
        {
            for (k = 0; k < len; k++)
            {
                if (!acb_overlaps(A + k, B + k) || acb_rel_accuracy_bits(A + k) < prec - 30)
                {
                    flint_printf("FAIL: rational s, %s\n", upper ? "upper" : "lower");
                    flint_printf("len = %wd, prec = %wd, k = %wd\n", len, prec, k);
                    flint_printf("s = "); acb_printd(s, 20); flint_printf("\n");
                    flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                    acb_printd(A + k, 20); flint_printf("\n");
                    acb_printd(B + k, 20); flint_printf("\n");
                    flint_abort();
                }
            }
        }

        _acb_vec_clear(A, len);
        _acb_vec_clear(B, len);
        acb_clear(s); acb_clear(z);
        mag_clear(R);
    }

    /* the lower function for z of many bits at high precision (by the
       bit-burst algorithm, from gamma(s, z_0) below s, else as Gamma(s) -
       Gamma(s, z)): gamma + Gamma = Gamma(s) */
    for (iter = 0; iter < 1 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t s, z, t;
        acb_ptr A, B, G, h;
        slong k, len = 1 + n_randint(state, 3), prec = 20000 + n_randint(state, 2000);

        acb_init(s); acb_init(z); acb_init(t);
        A = _acb_vec_init(len);
        B = _acb_vec_init(len);
        G = _acb_vec_init(len);
        h = _acb_vec_init(2);

        acb_set_d(t, 0.25);
        if (n_randint(state, 2))
        {
            /* z beyond s: Gamma(s) - Gamma(s, z) */
            acb_set_ui(s, 1 + n_randint(state, 100));
            acb_add(s, s, t, ARF_PREC_EXACT);
            acb_mul_ui(z, s, 1 + n_randint(state, 30), ARF_PREC_EXACT);
            acb_mul_2exp_si(z, z, 4 + n_randint(state, 8));
        }
        else
        {
            /* z below s, where P is small: the steps from gamma(s, z_0) */
            acb_set_ui(s, 1000 + n_randint(state, 10000));
            acb_add(s, s, t, ARF_PREC_EXACT);
            acb_mul_ui(z, s, 1 + n_randint(state, 20), ARF_PREC_EXACT);
            acb_mul_2exp_si(z, z, -4);
        }
        arb_const_pi(acb_realref(t), prec + 20);
        arb_mul_2exp_si(acb_realref(t), acb_realref(t), -10);
        arb_add_ui(acb_realref(t), acb_realref(t), 1, prec + 20);
        arb_zero(acb_imagref(t));
        acb_mul(z, z, t, prec + 20);
        acb_get_mid(z, z);

        acb_hypgeom_gamma_lower_jet(A, s, z, len, 1, 0, prec);
        acb_hypgeom_gamma_upper_jet(B, s, z, len, 1, 0, prec);
        acb_set(h, s);
        acb_one(h + 1);
        _acb_poly_gamma_series(G, h, 2, len, prec + 20);
        _acb_vec_add(B, B, A, len, prec + 20);
        for (k = 0; k < len; k++)
        {
            if (!acb_overlaps(B + k, G + k) || acb_rel_accuracy_bits(A + k) < prec - 30)
            {
                flint_printf("FAIL: lower, z of many bits\n");
                flint_printf("len = %wd, prec = %wd, k = %wd\n", len, prec, k);
                flint_printf("s = "); acb_printd(s, 20); flint_printf("\n");
                flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                acb_printd(A + k, 20); flint_printf("\n");
                acb_printd(B + k, 20); flint_printf("\n");
                acb_printd(G + k, 20); flint_printf("\n");
                flint_abort();
            }
        }

        _acb_vec_clear(A, len);
        _acb_vec_clear(B, len);
        _acb_vec_clear(G, len);
        _acb_vec_clear(h, 2);
        acb_clear(s); acb_clear(z); acb_clear(t);
    }

    TEST_FUNCTION_END(state);
}
