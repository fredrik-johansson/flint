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
#include "acb_calc.h"
#include "acb_hypgeom.h"
#include "fmpq.h"
#include "acb_hypgeom/exp_log_chord.h"
#include "acb_hypgeom/chord_impl.h"

/* Taylor chords for the exp-log integrals by binary splitting
   (exp_log_chord.c) against the integral of
   F(s) = exp(g1 s + sum_j mu_j (log(1 + s / d_j) - s / d_j)) by
   acb_calc_integrate, on |s| <= R/4 with |d_j| > R. */

typedef struct
{
    int nt;
    acb_srcptr mu;
    acb_srcptr d;
    const acb_struct * g1;
}
elc_param_t;

static int
elc_integrand(acb_ptr res, const acb_t s, void * param, slong order, slong prec)
{
    const elc_param_t * P = param;
    acb_t t, u, v;
    int j;

    acb_init(t);
    acb_init(u);
    acb_init(v);
    acb_mul(u, P->g1, s, prec);
    for (j = 0; j < P->nt; j++)
    {
        acb_div(t, s, P->d + j, prec);
        acb_add_ui(v, t, 1, prec);
        if (order != 0 && !arb_is_positive(acb_realref(v)))
        {
            acb_indeterminate(u);
            break;
        }
        acb_log(v, v, prec);
        acb_sub(v, v, t, prec);
        acb_addmul(u, P->mu + j, v, prec);
    }
    acb_exp(res, u, prec);
    acb_clear(t);
    acb_clear(u);
    acb_clear(v);
    return 0;
}

static void
elc_fmpq_set_d(fmpq_t q, double x)
{
    arf_t t;
    arf_init(t);
    arf_set_d(t, x);
    arf_get_fmpq(q, t);
    arf_clear(t);
}

static double
elc_rnd(flint_rand_t state)
{
    return n_randint(state, 20001) / 10000.0 - 1.0;
}

/* a complex number of magnitude about 2^(e0 ... e1), exactly a pair of
   doubles */
static cd
elc_rand_cd(flint_rand_t state, int e0, int e1)
{
    double m = ldexp(1.0 + n_randint(state, 1000) / 1000.0, e0 + (int) n_randint(state, e1 - e0 + 1));
    double th = n_randint(state, 4) ? 3.2 * elc_rnd(state) : 1.5707963267948966 * n_randint(state, 4);
    return cd_make(ldexp(round(ldexp(m * cos(th), 40)), -40), ldexp(round(ldexp(m * sin(th), 40)), -40));
}

/* Re of the exponent at s, in doubles */
static double
elc_re_d(int nt, const cd * mu, const cd * d, cd g1, cd s)
{
    cd e = cd_mul(g1, s), x, l;
    int j;
    for (j = 0; j < nt; j++)
    {
        x = cd_div(s, d[j]);
        l = cd_add(cd_make(1.0, 0.0), x);
        l = cd_make(log(cd_abs(l)), atan2(l.im, l.re));
        e = cd_add(e, cd_mul(mu[j], cd_sub(l, x)));
    }
    return e.re;
}

TEST_FUNCTION_START(acb_hypgeom_exp_log_chord, state)
{
    slong iter, planned = 0;

    /* exact data, on [-R y, R y] */
    for (iter = 0; iter < 100 * 0.1 * flint_test_multiplier(); iter++)
    {
        fmpq qmu[2 * ELC_MAXTERMS], qw[2 * ELC_MAXTERMS], qbe[2 * ELC_MAXTERMS], qlam[2], qy[2], qt[2];
        acb_ptr mu, d;
        acb_t g1, sa, sb, pref, res, ref, t, R;
        cd mud[ELC_MAXTERMS], dd[ELC_MAXTERMS], g1d, yd;
        elc_param_t P;
        double top, logtol, cost;
        slong prec, e;
        int nt, j, ok;

        for (j = 0; j < 2 * ELC_MAXTERMS; j++)
        {
            fmpq_init(qmu + j); fmpq_init(qw + j); fmpq_init(qbe + j);
        }
        fmpq_init(qlam); fmpq_init(qlam + 1); fmpq_init(qy); fmpq_init(qy + 1); fmpq_init(qt); fmpq_init(qt + 1);
        mu = _acb_vec_init(ELC_MAXTERMS);
        d = _acb_vec_init(ELC_MAXTERMS);
        acb_init(g1); acb_init(sa); acb_init(sb); acb_init(pref); acb_init(res); acb_init(ref); acb_init(t); acb_init(R);

        prec = 32 + n_randint(state, 600);
        nt = n_randint(state, 4);
        e = (slong) n_randint(state, 7) - 3;
        acb_one(R);
        acb_mul_2exp_si(R, R, e);

        /* in the normalized variable: d_j, g1, y; then w_j = d_j be_j R,
           lambda = (g1 - sum_j mu_j / d_j) / R */
        for (j = 0; j < nt; j++)
        {
            mud[j] = elc_rand_cd(state, -2, 9);
            do
                dd[j] = elc_rand_cd(state, 0, 2);
            while (!(cd_abs(dd[j]) > 1.01));
            dd[j] = cd_make(ldexp(round(ldexp(dd[j].re, 12)), -12), ldexp(round(ldexp(dd[j].im, 12)), -12));
            mud[j] = cd_make(ldexp(round(ldexp(mud[j].re, 8)), -8), ldexp(round(ldexp(mud[j].im, 8)), -8));
            fmpq_set_si(qbe + 2 * j, n_randint(state, 2) ? 1 : -2 - (slong) n_randint(state, 3), 1);
            fmpq_set_si(qbe + 2 * j + 1, n_randint(state, 2) ? 0 : 1, 1);
        }
        g1d = n_randint(state, 4) ? elc_rand_cd(state, -2, 10) : cd_make(0.0, 0.0);
        g1d = cd_make(ldexp(round(ldexp(g1d.re, 8)), -8), ldexp(round(ldexp(g1d.im, 8)), -8));
        yd = cd_make(0.25 * (0.01 + 0.99 * n_randint(state, 1001) / 1000.0), 0.0);
        yd = cd_mul(yd, cd_expi(3.2 * elc_rnd(state)));
        yd = cd_make(ldexp(round(ldexp(yd.re, 20)), -20), ldexp(round(ldexp(yd.im, 20)), -20));
        if (cd_abs(yd) == 0.0)
            yd = cd_make(0.01, 0.0);

        elc_fmpq_set_d(qlam, g1d.re);
        elc_fmpq_set_d(qlam + 1, g1d.im);
        for (j = 0; j < nt; j++)
        {
            fmpq dq[2];
            fmpq_init(dq); fmpq_init(dq + 1);
            elc_fmpq_set_d(qmu + 2 * j, mud[j].re);
            elc_fmpq_set_d(qmu + 2 * j + 1, mud[j].im);
            elc_fmpq_set_d(dq, dd[j].re);
            elc_fmpq_set_d(dq + 1, dd[j].im);
            sdt_gq_div(qt, qmu + 2 * j, dq);
            fmpq_sub(qlam, qlam, qt);
            fmpq_sub(qlam + 1, qlam + 1, qt + 1);
            sdt_gq_mul(qw + 2 * j, dq, qbe + 2 * j);
            if (e >= 0)
            {
                fmpq_mul_2exp(qw + 2 * j, qw + 2 * j, e);
                fmpq_mul_2exp(qw + 2 * j + 1, qw + 2 * j + 1, e);
            }
            else
            {
                fmpq_div_2exp(qw + 2 * j, qw + 2 * j, -e);
                fmpq_div_2exp(qw + 2 * j + 1, qw + 2 * j + 1, -e);
            }
            acb_set_d_d(mu + j, mud[j].re, mud[j].im);
            acb_set_d_d(d + j, dd[j].re, dd[j].im);
            fmpq_clear(dq); fmpq_clear(dq + 1);
        }
        if (e >= 0)
        {
            fmpq_div_2exp(qlam, qlam, e);
            fmpq_div_2exp(qlam + 1, qlam + 1, e);
        }
        else
        {
            fmpq_mul_2exp(qlam, qlam, -e);
            fmpq_mul_2exp(qlam + 1, qlam + 1, -e);
        }
        elc_fmpq_set_d(qy, yd.re);
        elc_fmpq_set_d(qy + 1, yd.im);
        acb_set_d_d(g1, g1d.re, g1d.im);
        acb_set_d_d(sb, yd.re, yd.im);
        acb_neg(sa, sb);

        top = fmax(fmax(elc_re_d(nt, mud, dd, g1d, yd), elc_re_d(nt, mud, dd, g1d, cd_neg(yd))), 0.0);
        logtol = -(prec + 4) * 0.6931471805599453 + top + log(2.0 * cd_abs(yd)) + e * 0.6931471805599453;
        acb_one(pref);

        ok = _acb_hypgeom_exp_log_chord_bs(res, &cost, nt, qmu, qw, qbe, qlam, e, qy, pref, 0.0, logtol, INFINITY, prec);
        if (ok == 1)
        {
            planned++;
            P.nt = nt;
            P.mu = mu;
            P.d = d;
            P.g1 = g1;
            {
                mag_t tol;
                mag_init(tol);
                mag_set_d(tol, exp(logtol - 20.0 - e * 0.6931471805599453));
                acb_calc_integrate(ref, elc_integrand, &P, sa, sb, prec + 30, tol, NULL, prec + 60);
                mag_clear(tol);
            }
            acb_mul(ref, ref, R, prec + 60);

            if (!acb_overlaps(res, ref))
            {
                flint_printf("FAIL (overlap)\n\n");
                flint_printf("prec = %wd, nt = %d, e = %wd\n", prec, nt, e);
                flint_printf("res = "); acb_printd(res, 30); flint_printf("\n\n");
                flint_printf("ref = "); acb_printd(ref, 30); flint_printf("\n\n");
                flint_abort();
            }
            {
                mag_t er;
                mag_init(er);
                mag_hypot(er, arb_radref(acb_realref(res)), arb_radref(acb_imagref(res)));
                if (mag_get_d_log2_approx(er) > (logtol / 0.6931471805599453) + 4)
                {
                    flint_printf("FAIL (accuracy)\n\n");
                    flint_printf("prec = %wd, nt = %d, e = %wd\n", prec, nt, e);
                    flint_printf("log2 err = %g, log2 tol = %g\n", mag_get_d_log2_approx(er), logtol / 0.6931471805599453);
                    flint_abort();
                }
                mag_clear(er);
            }
        }

        for (j = 0; j < 2 * ELC_MAXTERMS; j++)
        {
            fmpq_clear(qmu + j); fmpq_clear(qw + j); fmpq_clear(qbe + j);
        }
        fmpq_clear(qlam); fmpq_clear(qlam + 1); fmpq_clear(qy); fmpq_clear(qy + 1); fmpq_clear(qt); fmpq_clear(qt + 1);
        _acb_vec_clear(mu, ELC_MAXTERMS);
        _acb_vec_clear(d, ELC_MAXTERMS);
        acb_clear(g1); acb_clear(sa); acb_clear(sb); acb_clear(pref); acb_clear(res); acb_clear(ref); acb_clear(t); acb_clear(R);
    }

    if (planned < 1)
    {
        flint_printf("FAIL (no plans)\n");
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}
