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
#include "acb_hypgeom/sd.h"

/* Taylor chords (sd_chord.c) against the integral of exp(phi(w) - c)
   along the chord by acb_calc_integrate. */

typedef struct
{
    const acb_struct * alpha;
    int sym;
    const acb_struct * nu;
    const acb_struct * c;
}
chord_param_t;

/* exp(alpha e^w + beta e^(-w) - nu w - c) */
static int
chord_integrand(acb_ptr res, const acb_t w, void * param, slong order, slong prec)
{
    const chord_param_t * P = param;
    acb_t t, u;

    acb_init(t);
    acb_init(u);
    acb_exp(t, w, prec);
    acb_mul(u, P->alpha, t, prec);
    if (P->sym)
    {
        acb_inv(t, t, prec);
        acb_submul(u, P->alpha, t, prec);
    }
    acb_submul(u, P->nu, w, prec);
    acb_sub(u, u, P->c, prec);
    acb_exp(res, u, prec);
    acb_clear(t);
    acb_clear(u);
    return 0;
}

static double
chord_rnd(flint_rand_t state)
{
    return n_randint(state, 20001) / 10000.0 - 1.0;
}

/* a complex number of magnitude about 2^(e0 ... e1), exactly a pair of
   doubles */
static cd
chord_rand_cd(flint_rand_t state, int e0, int e1)
{
    double m = ldexp(1.0 + n_randint(state, 1000) / 1000.0, e0 + (int) n_randint(state, e1 - e0 + 1));
    double th = n_randint(state, 4) ? 3.2 * chord_rnd(state) : 1.5707963267948966 * n_randint(state, 4);
    return cd_make(m * cos(th), m * sin(th));
}

/* phi(w) in double precision */
static cd
chord_phi_d(cd al, cd be, cd nu, cd w)
{
    return cd_sub(cd_add(cd_mul(al, cd_exp(w)), cd_mul(be, cd_exp(cd_neg(w)))), cd_mul(nu, w));
}

TEST_FUNCTION_START(acb_hypgeom_sd_chord, state)
{
    slong iter, planned = 0;

    for (iter = 0; iter < 150 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t alpha, nu, c, wa, wb, res, ref, alpha0, nu0;
        chord_param_t P;
        cd al, be, nud, wc, dir, wad, wbd, cd0;
        double hl, logtol, top;
        sd_chord_plan pl;
        slong prec;
        int sym, ball;
        mag_t r;

        acb_init(alpha); acb_init(nu); acb_init(c); acb_init(wa); acb_init(wb);
        acb_init(res); acb_init(ref); acb_init(alpha0); acb_init(nu0);
        mag_init(r);

        prec = 32 + n_randint(state, 400);
        sym = n_randint(state, 2);
        al = chord_rand_cd(state, -2, 10);
        be = sym ? cd_neg(al) : cd_make(0.0, 0.0);
        nud = n_randint(state, 4) ? chord_rand_cd(state, -2, 10) : cd_make(0.0, 0.0);

        /* the centre, the direction and the half-length (|y| <= 1/16 at
           the ends) */
        wc = cd_make(3.0 * chord_rnd(state), 3.0 * chord_rnd(state));
        dir = cd_expi(3.2 * chord_rnd(state));
        hl = 0.06 * (0.01 + 0.99 * n_randint(state, 1001) / 1000.0);
        wad = cd_sub(wc, cd_scale(dir, hl));
        wbd = cd_add(wc, cd_scale(dir, hl));

        /* the normalisation c = phi(w_c), rounded; the tolerance relative
           to the largest of the integrand at the ends and the centre */
        cd0 = chord_phi_d(al, be, nud, wc);
        top = fmax(fmax(chord_phi_d(al, be, nud, wad).re, chord_phi_d(al, be, nud, wbd).re), cd0.re) - cd0.re;
        logtol = -(prec + 4) * 0.6931471805599453 + top + log(2 * hl);

        acb_set_d_d(alpha, al.re, al.im);
        acb_set_d_d(nu, nud.re, nud.im);
        acb_set_d_d(c, cd0.re, cd0.im);
        acb_set_d_d(wa, wad.re, wad.im);
        acb_set_d_d(wb, wbd.re, wbd.im);
        acb_set(alpha0, alpha);
        acb_set(nu0, nu);

        /* (sometimes inexact parameters) */
        ball = (n_randint(state, 4) == 0);
        if (ball)
        {
            mag_set_ui_2exp_si(r, 1, -prec - (slong) n_randint(state, 20));
            acb_add_error_mag(alpha, r);
            acb_add_error_mag(nu, r);
        }

        if (_sd_chord_plan(&pl, al, be, nud, cd0, wad, wbd, logtol, 4 * prec + 256))
        {
            int ok;

            planned++;
            ok = _sd_chord_integral(res, &pl, alpha, sym, nu, wa, wb, c);

            /* the reference, at the point parameters */
            P.alpha = alpha0;
            P.sym = sym;
            P.nu = nu0;
            P.c = c;
            {
                mag_t tol;
                mag_init(tol);
                mag_set_d(tol, exp(logtol - 20.0));
                acb_calc_integrate(ref, chord_integrand, &P, wa, wb, prec + 30, tol, NULL, prec + 60);
                mag_clear(tol);
            }

            if (!ok || !acb_overlaps(res, ref))
            {
                flint_printf("FAIL (overlap)\n\n");
                flint_printf("iter = %wd, prec = %wd, sym = %d, ball = %d, ok = %d\n", iter, prec, sym, ball, ok);
                flint_printf("mode = %d, flip = %d, K = %wd, wp = %wd, rho = %g\n", pl.mode, pl.flip, pl.K, pl.wp, pl.rho);
                flint_printf("alpha = "); acb_printd(alpha, 20); flint_printf("\n");
                flint_printf("nu = "); acb_printd(nu, 20); flint_printf("\n");
                flint_printf("wa = "); acb_printd(wa, 20); flint_printf("\n");
                flint_printf("wb = "); acb_printd(wb, 20); flint_printf("\n");
                flint_printf("res = "); acb_printd(res, 30); flint_printf("\n");
                flint_printf("ref = "); acb_printd(ref, 30); flint_printf("\n");
                flint_abort();
            }

            /* the tolerance (with some slack), for exact parameters */
            if (!ball)
            {
                mag_t e;
                mag_init(e);
                mag_hypot(e, arb_radref(acb_realref(res)), arb_radref(acb_imagref(res)));
                if (mag_cmp_2exp_si(e, (slong) floor(logtol / 0.6931471805599453) + 12) > 0)
                {
                    flint_printf("FAIL (accuracy)\n\n");
                    flint_printf("iter = %wd, prec = %wd, sym = %d, logtol = %g\n", iter, prec, sym, logtol);
                    flint_printf("mode = %d, flip = %d, K = %wd, wp = %wd, rho = %g\n", pl.mode, pl.flip, pl.K, pl.wp, pl.rho);
                    flint_printf("alpha = "); acb_printd(alpha, 20); flint_printf("\n");
                    flint_printf("nu = "); acb_printd(nu, 20); flint_printf("\n");
                    flint_printf("wa = "); acb_printd(wa, 20); flint_printf("\n");
                    flint_printf("wb = "); acb_printd(wb, 20); flint_printf("\n");
                    flint_printf("res = "); acb_printd(res, 30); flint_printf("\n");
                    flint_abort();
                }
                mag_clear(e);
            }
        }

        acb_clear(alpha); acb_clear(nu); acb_clear(c); acb_clear(wa); acb_clear(wb);
        acb_clear(res); acb_clear(ref); acb_clear(alpha0); acb_clear(nu0);
        mag_clear(r);
    }

    /* an integral through the chords (from 2048 bits): H1 with complex
       nu and z about 2p, against -(2i/pi) e^(-pi i nu/2) K(-iz) */
    {
        acb_t nu, z, h, k, t;
        slong prec = 2048;

        acb_init(nu); acb_init(z); acb_init(h); acb_init(k); acb_init(t);
        acb_set_d_d(nu, 4824.0 + 0.25, 3495.0 + 0.5);
        acb_set_d_d(z, 1847.0 + 0.75, 4863.0 + 0.125);
        acb_hypgeom_bessel_h1_integration(h, nu, z, prec);
        acb_mul_onei(t, z);
        acb_neg(t, t);
        acb_hypgeom_bessel_k(k, nu, t, prec + 64);
        acb_mul_2exp_si(t, nu, -1);
        acb_neg(t, t);
        acb_exp_pi_i(t, t, prec + 64 + 2 * 3495);
        acb_mul(k, k, t, prec + 64);
        acb_const_pi(t, prec + 64);
        acb_div(k, k, t, prec + 64);
        acb_mul_2exp_si(k, k, 1);
        acb_mul_onei(k, k);
        acb_neg(k, k);

        if (!acb_overlaps(h, k) || acb_rel_accuracy_bits(h) < prec - 30)
        {
            flint_printf("FAIL (H1)\n\n");
            flint_printf("h = "); acb_printd(h, 30); flint_printf("\n");
            flint_printf("k = "); acb_printd(k, 30); flint_printf("\n");
            flint_abort();
        }

        acb_clear(nu); acb_clear(z); acb_clear(h); acb_clear(k); acb_clear(t);
    }

    if (planned < 10 * 0.1 * flint_test_multiplier())
    {
        flint_printf("FAIL (too few plans: %wd)\n", planned);
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}
