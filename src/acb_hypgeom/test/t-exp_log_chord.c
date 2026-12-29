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
#include "acb_hypgeom/exp_log_chord.h"

/* Taylor chords for the exp-log integrals (exp_log_chord.c) against the
   integral of F(s) = exp(g1 s + sum_j mu_j (log(1 + s / d_j) - s / d_j))
   by acb_calc_integrate, on |s| <= 1/16 with |d_j| > 1 (R = 1). */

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

    for (iter = 0; iter < 200 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_ptr mu, d, mu0, d0;
        acb_t g1, g2, sa, sb, pref, res, ref, g10, t;
        cd mud[ELC_MAXTERMS], dd[ELC_MAXTERMS], g1d, g2d, sad, sbd;
        elc_param_t P;
        elc_plan pl;
        double top, logtol;
        slong prec;
        int nt, j, ball;
        mag_t r;

        mu = _acb_vec_init(ELC_MAXTERMS);
        d = _acb_vec_init(ELC_MAXTERMS);
        mu0 = _acb_vec_init(ELC_MAXTERMS);
        d0 = _acb_vec_init(ELC_MAXTERMS);
        acb_init(g1); acb_init(g2); acb_init(sa); acb_init(sb); acb_init(pref);
        acb_init(res); acb_init(ref); acb_init(g10); acb_init(t);
        mag_init(r);

        prec = 32 + n_randint(state, 400);
        nt = n_randint(state, 4);
        for (j = 0; j < nt; j++)
        {
            mud[j] = elc_rand_cd(state, -2, 9);
            do
                dd[j] = elc_rand_cd(state, 0, 2);
            while (!(cd_abs(dd[j]) > 1.01));
        }
        g1d = n_randint(state, 4) ? elc_rand_cd(state, -2, 10) : cd_make(0.0, 0.0);
        /* (the quadratic kernel: g2 = -sum_j mu_j / (2 d_j^2)) */
        g2d = cd_make(0.0, 0.0);
        for (j = 0; j < nt; j++)
            g2d = cd_sub(g2d, cd_scale(cd_div(mud[j], cd_mul(dd[j], dd[j])), 0.5));

        /* the ends, in |s| <= 1/16 */
        sad = cd_scale(cd_expi(3.2 * elc_rnd(state)), 0.0625 * n_randint(state, 1001) / 1000.0);
        sbd = cd_scale(cd_expi(3.2 * elc_rnd(state)), 0.0625 * n_randint(state, 1001) / 1000.0);
        sad = cd_make(ldexp(round(ldexp(sad.re, 30)), -30), ldexp(round(ldexp(sad.im, 30)), -30));
        sbd = cd_make(ldexp(round(ldexp(sbd.re, 30)), -30), ldexp(round(ldexp(sbd.im, 30)), -30));
        if (cd_abs(cd_sub(sbd, sad)) == 0.0)
            sbd = cd_add(sad, cd_make(0.01, 0.0));

        /* the tolerance relative to the largest of the integrand at the
           ends and the centre */
        top = fmax(fmax(elc_re_d(nt, mud, dd, g1d, sad), elc_re_d(nt, mud, dd, g1d, sbd)), 0.0);
        logtol = -(prec + 4) * 0.6931471805599453 + top + log(cd_abs(cd_sub(sbd, sad)));

        for (j = 0; j < nt; j++)
        {
            acb_set_d_d(mu + j, mud[j].re, mud[j].im);
            acb_set_d_d(d + j, dd[j].re, dd[j].im);
        }
        acb_set_d_d(g1, g1d.re, g1d.im);
        acb_set_d_d(sa, sad.re, sad.im);
        acb_set_d_d(sb, sbd.re, sbd.im);
        acb_one(pref);
        _acb_vec_set(mu0, mu, nt);
        _acb_vec_set(d0, d, nt);
        acb_set(g10, g1);

        /* (sometimes inexact data) */
        ball = (n_randint(state, 4) == 0);
        if (ball)
        {
            mag_set_ui_2exp_si(r, 1, -prec - (slong) n_randint(state, 20));
            for (j = 0; j < nt; j++)
            {
                acb_add_error_mag(mu + j, r);
                acb_add_error_mag(d + j, r);
            }
            acb_add_error_mag(g1, r);
        }

        /* g2 from the data */
        acb_zero(g2);
        for (j = 0; j < nt; j++)
        {
            acb_sqr(t, d + j, prec + 64);
            acb_div(t, mu + j, t, prec + 64);
            acb_sub(g2, g2, t, prec + 64);
        }
        acb_mul_2exp_si(g2, g2, -1);

        if (_acb_hypgeom_exp_log_chord_plan(&pl, nt, mud, dd, g1d, g2d, sad, sbd, 1.0, 0.0, logtol, 4 * prec + 256))
        {
            int ok;

            planned++;
            ok = _acb_hypgeom_exp_log_chord(res, &pl, nt, mu, d, g1, g2, sa, sb, pref);

            /* the reference, at the point data */
            P.nt = nt;
            P.mu = mu0;
            P.d = d0;
            P.g1 = g10;
            {
                mag_t tol;
                mag_init(tol);
                mag_set_d(tol, exp(logtol - 20.0));
                acb_calc_integrate(ref, elc_integrand, &P, sa, sb, prec + 30, tol, NULL, prec + 60);
                mag_clear(tol);
            }

            if (ok && !acb_overlaps(res, ref))
            {
                flint_printf("FAIL (overlap)\n\n");
                flint_printf("prec = %wd, nt = %d, mode = %d, K = %wd, ball = %d\n", prec, nt, pl.mode, pl.K, ball);
                for (j = 0; j < nt; j++)
                    flint_printf("mu = %g %g, d = %g %g\n", mud[j].re, mud[j].im, dd[j].re, dd[j].im);
                flint_printf("g1 = %g %g, sa = %g %g, sb = %g %g\n", g1d.re, g1d.im, sad.re, sad.im, sbd.re, sbd.im);
                flint_printf("res = "); acb_printd(res, 30); flint_printf("\n\n");
                flint_printf("ref = "); acb_printd(ref, 30); flint_printf("\n\n");
                flint_abort();
            }

            /* the error within the tolerance (with a margin for the ball) */
            if (ok && acb_is_finite(ref))
            {
                mag_t e;
                mag_init(e);
                mag_hypot(e, arb_radref(acb_realref(res)), arb_radref(acb_imagref(res)));
                if (mag_get_d_log2_approx(e) > (logtol / 0.6931471805599453) + 4 + (ball ? 30 : 0))
                {
                    flint_printf("FAIL (accuracy)\n\n");
                    flint_printf("prec = %wd, nt = %d, mode = %d, K = %wd, ball = %d\n", prec, nt, pl.mode, pl.K, ball);
                    flint_printf("log2 err = %g, log2 tol = %g\n", mag_get_d_log2_approx(e), logtol / 0.6931471805599453);
                    flint_printf("res = "); acb_printd(res, 30); flint_printf("\n\n");
                    flint_abort();
                }
                mag_clear(e);
            }
        }

        _acb_vec_clear(mu, ELC_MAXTERMS);
        _acb_vec_clear(d, ELC_MAXTERMS);
        _acb_vec_clear(mu0, ELC_MAXTERMS);
        _acb_vec_clear(d0, ELC_MAXTERMS);
        acb_clear(g1); acb_clear(g2); acb_clear(sa); acb_clear(sb); acb_clear(pref);
        acb_clear(res); acb_clear(ref); acb_clear(g10); acb_clear(t);
        mag_clear(r);
    }

    if (planned < 1)
    {
        flint_printf("FAIL (no plans)\n");
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}
