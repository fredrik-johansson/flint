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
#include "acb_hypgeom/sd.h"

/* The saddle-point series of sd_series.c against the quadrature of
   sd_integrate.c along the same contours, for the symmetric kernel
   with exact parameters (moderate and, with frames, large). */

static double
sds_frnd(flint_rand_t state)
{
    return n_randint(state, 20001) / 10000.0 - 1.0;
}

TEST_FUNCTION_START(acb_hypgeom_sd_series, state)
{
    slong iter, nseries = 0, nbig = 0;

    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        acb_t alpha, nu, r0, r1;
        sd_problem P;
        sd_work W;
        sd_contour C;
        sd_end a, b;
        slong prec = 30 + n_randint(state, 400), e;
        double s, tol = prec * 0.6931471805599453 + 12.0;
        int ok0, ok1, real = n_randint(state, 3) == 0;

        acb_init(alpha); acb_init(nu); acb_init(r0); acb_init(r1);

        /* sizes from about prec / 2 to 300 prec, occasionally 2^44 to 2^60 */
        s = prec * exp(log(600.0) * n_randint(state, 1000) / 1000.0) / 2.0;
        acb_set_d_d(alpha, s * sds_frnd(state), real ? 0.0 : s * sds_frnd(state));
        if (real)
            acb_mul_onei(alpha, alpha);
        acb_set_d_d(nu, s * sds_frnd(state), (real || n_randint(state, 2)) ? 0.0 : s * sds_frnd(state));
        if (n_randint(state, 8) == 0)
        {
            e = 44 + n_randint(state, 17);
            acb_mul_2exp_si(alpha, alpha, e - (slong) log2(s));
            acb_mul_2exp_si(nu, nu, e - (slong) log2(s));
        }

        a = sd_end_make(n_randint(state, 2) ? SD_PLUS : SD_MINUS, (int) n_randint(state, 3) - 1);
        do {
            b = sd_end_make(n_randint(state, 2) ? SD_PLUS : SD_MINUS, (int) n_randint(state, 3) - 1);
        } while (a.type == b.type && a.k == b.k);

        if (_acb_hypgeom_sd_problem_init(&P, alpha, 1, nu, NULL, tol, tol, 16.0))
        {
            _acb_hypgeom_sd_work_init(&W, &P);
            if (_acb_hypgeom_sd_plan(&C, &W, &P, a, b, 1))
            {
                /* (also the expansions at rational points, forced at
                   low precision) */
                _acb_hypgeom_sd_series_set_rational_mode(n_randint(state, 3));
                ok1 = _acb_hypgeom_sd_series(r1, &C, &P, alpha, nu, prec, 1e300);
                _acb_hypgeom_sd_series_set_rational_mode(0);
                if (ok1)
                {
                    nseries++;
                    nbig += C.big;
                    ok0 = _acb_hypgeom_sd_integrate(r0, &C, &P, alpha, nu, prec);

                    /* the results agree; the series reaches the accuracy
                       of the quadrature, up to the tolerance relative to
                       the L1 norm (a few bits), where that is meaningful
                       (not if the integral cancels against its L1 norm) */
                    if (ok0 && (!acb_overlaps(r0, r1)
                        || (acb_rel_accuracy_bits(r0) > 20 &&
                            acb_rel_accuracy_bits(r1) < FLINT_MIN(prec, acb_rel_accuracy_bits(r0)) - 12)))
                    {
                        flint_printf("FAIL: series against quadrature\n\n");
                        flint_printf("prec = %wd, ends (%d, %d), (%d, %d), big = %d\n",
                            prec, a.type, a.k, b.type, b.k, C.big);
                        flint_printf("alpha = "); acb_printd(alpha, 30); flint_printf("\n");
                        flint_printf("nu = "); acb_printd(nu, 30); flint_printf("\n");
                        flint_printf("r0 = "); acb_printd(r0, 30); flint_printf("\n");
                        flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n");
                        flint_abort();
                    }
                }
                _acb_hypgeom_sd_contour_clear(&C);
            }
            _acb_hypgeom_sd_work_clear(&W);
        }

        acb_clear(alpha); acb_clear(nu); acb_clear(r0); acb_clear(r1);
    }

    /* (the series must have been used in a fair share of the cases) */
    if (nseries < 30 * flint_test_multiplier())
    {
        flint_printf("FAIL: the series was used in %wd cases (%wd with frames)\n", nseries, nbig);
        flint_abort();
    }

    /* close to a turning point (nu ~ z = 2 alpha), where the Gaussian
       series does not reach the precision and the cubic kernel of
       sd_cubic.c applies (exact parameters, also complex), for the
       contours of H1, J and H2 */
    nseries = 0;
    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        acb_t alpha, nu, r0, r1;
        sd_problem P;
        sd_work W;
        sd_contour C;
        sd_end a, b;
        slong prec = 30 + n_randint(state, 450);
        double x, delta, tol = prec * 0.6931471805599453 + 12.0;
        int ok0, ok1, kind = n_randint(state, 3), cplx = n_randint(state, 4) == 0;

        acb_init(alpha); acb_init(nu); acb_init(r0); acb_init(r1);

        x = prec * (1.0 + n_randint(state, 600) / 10.0);
        delta = 0.04 * sds_frnd(state);
        acb_set_d_d(alpha, x / 2, cplx ? 0.01 * x * sds_frnd(state) : 0.0);
        acb_set_d_d(nu, x * (1.0 - delta), cplx ? 0.01 * x * sds_frnd(state) : 0.0);

        if (kind == 0)
        {
            a = sd_end_make(SD_MINUS, 0);
            b = sd_end_make(SD_PLUS, 0);
        }
        else if (kind == 1)
        {
            a = sd_end_make(SD_PLUS, -1);
            b = sd_end_make(SD_PLUS, 0);
        }
        else
        {
            a = sd_end_make(SD_PLUS, -1);
            b = sd_end_make(SD_MINUS, 0);
        }

        if (_acb_hypgeom_sd_problem_init(&P, alpha, 1, nu, NULL, tol, tol, 16.0))
        {
            _acb_hypgeom_sd_work_init(&W, &P);
            if (_acb_hypgeom_sd_plan(&C, &W, &P, a, b, 1))
            {
                ok1 = _acb_hypgeom_sd_series(r1, &C, &P, alpha, nu, prec, 1e300);
                if (ok1)
                {
                    nseries++;
                    ok0 = _acb_hypgeom_sd_integrate(r0, &C, &P, alpha, nu, prec);

                    if (ok0 && (!acb_overlaps(r0, r1)
                        || (acb_rel_accuracy_bits(r0) > 20 &&
                            acb_rel_accuracy_bits(r1) < FLINT_MIN(prec, acb_rel_accuracy_bits(r0)) - 12)))
                    {
                        flint_printf("FAIL: series against quadrature near a turning point\n\n");
                        flint_printf("prec = %wd, kind = %d\n", prec, kind);
                        flint_printf("alpha = "); acb_printd(alpha, 30); flint_printf("\n");
                        flint_printf("nu = "); acb_printd(nu, 30); flint_printf("\n");
                        flint_printf("r0 = "); acb_printd(r0, 30); flint_printf("\n");
                        flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n");
                        flint_abort();
                    }
                }
                _acb_hypgeom_sd_contour_clear(&C);
            }
            _acb_hypgeom_sd_work_clear(&W);
        }

        acb_clear(alpha); acb_clear(nu); acb_clear(r0); acb_clear(r1);
    }

    /* (the cubic kernel applies in most of these cases) */
    if (nseries < 40 * flint_test_multiplier())
    {
        flint_printf("FAIL: the series near turning points was used in %wd cases\n", nseries);
        flint_abort();
    }

    /* the kernel alpha e^w - nu w with a starting point (the incomplete
       gamma functions: alpha = -1, nu = -s, from Log z to the valley of
       the upper or of the lower function), real and complex s and z
       near the transition z ~ s, where the piece from the start is
       expanded at the nearest saddle */
    nseries = 0;
    for (iter = 0; iter < 100 * flint_test_multiplier(); iter++)
    {
        acb_t s, z, alpha, nu, start, r0, r1;
        sd_problem P;
        sd_work W;
        sd_contour C;
        slong prec = 30 + n_randint(state, 600);
        double sz, delta, ci, zi, tol = prec * 0.6931471805599453 + 12.0;
        int ok0, ok1, target = n_randint(state, 2) ? SD_PLUS : SD_LINEAR;

        acb_init(s); acb_init(z); acb_init(alpha); acb_init(nu); acb_init(start);
        acb_init(r0); acb_init(r1);

        sz = prec * exp(log(300.0) * n_randint(state, 1000) / 1000.0);
        delta = (n_randint(state, 2) ? 0.02 : 0.2) * sds_frnd(state);
        ci = n_randint(state, 3) ? 0.0 : sds_frnd(state);
        zi = n_randint(state, 4) ? 0.0 : 0.05 * sds_frnd(state);
        acb_set_d_d(s, floor(sz), floor(ci * sz));
        acb_set_d_d(z, floor(sz * (1.0 + delta)), floor((ci + zi) * sz));
        acb_set_si(alpha, -1);
        acb_neg(nu, s);
        acb_log(start, z, prec + 60);

        if (_acb_hypgeom_sd_problem_init(&P, alpha, 0, nu, start, tol, tol, 16.0))
        {
            _acb_hypgeom_sd_work_init(&W, &P);
            if (_acb_hypgeom_sd_plan(&C, &W, &P, sd_end_make(SD_START, 0), sd_end_make(target, 0), 0))
            {
                ok1 = _acb_hypgeom_sd_series(r1, &C, &P, alpha, nu, prec, 1e300);
                if (ok1)
                {
                    nseries++;
                    ok0 = _acb_hypgeom_sd_integrate(r0, &C, &P, alpha, nu, prec);

                    if (ok0 && (!acb_overlaps(r0, r1)
                        || (acb_rel_accuracy_bits(r0) > 20 &&
                            acb_rel_accuracy_bits(r1) < FLINT_MIN(prec, acb_rel_accuracy_bits(r0)) - 12)))
                    {
                        flint_printf("FAIL: series against quadrature from a starting point\n\n");
                        flint_printf("prec = %wd, target = %d\n", prec, target);
                        flint_printf("s = "); acb_printd(s, 30); flint_printf("\n");
                        flint_printf("z = "); acb_printd(z, 30); flint_printf("\n");
                        flint_printf("r0 = "); acb_printd(r0, 30); flint_printf("\n");
                        flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n");
                        flint_abort();
                    }
                }
                _acb_hypgeom_sd_contour_clear(&C);
            }
            _acb_hypgeom_sd_work_clear(&W);
        }

        acb_clear(s); acb_clear(z); acb_clear(alpha); acb_clear(nu); acb_clear(start);
        acb_clear(r0); acb_clear(r1);
    }

    if (nseries < 40 * flint_test_multiplier())
    {
        flint_printf("FAIL: the series from a starting point was used in %wd cases\n", nseries);
        flint_abort();
    }

    /* the series along the contours known in advance (_acb_hypgeom_sd_series_line)
       against the planned contours, for alpha real or imaginary and nu
       real: the configurations of K and I (alpha = -+ i z / 2) and of J
       (alpha = z / 2, nu > z), with the ends in either order and the
       other ends declined */
    nseries = 0;
    for (iter = 0; iter < 200 * flint_test_multiplier(); iter++)
    {
        acb_t alpha, nu, r0, r1;
        sd_problem P;
        sd_work W;
        sd_contour C;
        sd_end a, b;
        slong prec = 30 + n_randint(state, 800);
        double s, zd, nud, tol = prec * 0.6931471805599453 + 12.0;
        int cfg = n_randint(state, 4), ok0, ok1;

        acb_init(alpha); acb_init(nu); acb_init(r0); acb_init(r1);

        s = prec * exp(log(400.0) * n_randint(state, 1000) / 1000.0) / 4.0;
        zd = s * (0.01 + n_randint(state, 1000) / 400.0);
        nud = s * (n_randint(state, 2001) / 1000.0 - 1.0);
        if (cfg == 2)
            nud = fabs(nud) + zd * (1.0 + n_randint(state, 100) / 50.0);
        acb_set_d(nu, nud);
        acb_set_d(alpha, zd);
        if (n_randint(state, 2))
            acb_mul_2exp_si(alpha, alpha, -(slong) n_randint(state, 6));
        acb_set_round(alpha, alpha, 20 + n_randint(state, 60));
        acb_set_round(nu, nu, 20 + n_randint(state, 60));
        acb_get_mid(alpha, alpha);     /* (exact parameters of few bits) */
        acb_get_mid(nu, nu);

        if (cfg == 0)
        {
            acb_div_onei(alpha, alpha);
            a = sd_end_make(SD_MINUS, 0); b = sd_end_make(SD_PLUS, -1);
        }
        else if (cfg == 1)
        {
            acb_mul_onei(alpha, alpha);
            a = sd_end_make(SD_PLUS, -1); b = sd_end_make(SD_PLUS, 0);
        }
        else if (cfg == 2)
        {
            a = sd_end_make(SD_PLUS, -1); b = sd_end_make(SD_PLUS, 0);
        }
        else
        {
            if (n_randint(state, 2))
                acb_mul_onei(alpha, alpha);
            if (n_randint(state, 2))
                acb_neg(alpha, alpha);
            a = sd_end_make(n_randint(state, 2) ? SD_PLUS : SD_MINUS, (int) n_randint(state, 3) - 1);
            do {
                b = sd_end_make(n_randint(state, 2) ? SD_PLUS : SD_MINUS, (int) n_randint(state, 3) - 1);
            } while (a.type == b.type && a.k == b.k);
        }
        acb_mul_2exp_si(alpha, alpha, -1);
        if (n_randint(state, 2))
        {
            sd_end t = a; a = b; b = t;
        }

        _acb_hypgeom_sd_series_set_rational_mode(n_randint(state, 3));
        ok1 = _acb_hypgeom_sd_series_line(r1, alpha, nu, a, b, prec);
        _acb_hypgeom_sd_series_set_rational_mode(0);
        if (ok1 && _acb_hypgeom_sd_problem_init(&P, alpha, 1, nu, NULL, tol, tol, 16.0))
        {
            nseries++;
            _acb_hypgeom_sd_work_init(&W, &P);
            if (_acb_hypgeom_sd_plan(&C, &W, &P, a, b, 1))
            {
                ok0 = _acb_hypgeom_sd_series(r0, &C, &P, alpha, nu, prec, 1e300)
                    || _acb_hypgeom_sd_integrate(r0, &C, &P, alpha, nu, prec);

                if (ok0 && (!acb_overlaps(r0, r1) || acb_rel_accuracy_bits(r1) < prec - 12))
                {
                    flint_printf("FAIL: series along the line against the planned contour\n\n");
                    flint_printf("prec = %wd, ends (%d, %d), (%d, %d)\n", prec, a.type, a.k, b.type, b.k);
                    flint_printf("alpha = "); acb_printd(alpha, 30); flint_printf("\n");
                    flint_printf("nu = "); acb_printd(nu, 30); flint_printf("\n");
                    flint_printf("r0 = "); acb_printd(r0, 30); flint_printf("\n");
                    flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n");
                    flint_abort();
                }
                _acb_hypgeom_sd_contour_clear(&C);
            }
            _acb_hypgeom_sd_work_clear(&W);
        }

        acb_clear(alpha); acb_clear(nu); acb_clear(r0); acb_clear(r1);
    }

    if (nseries < 10 * flint_test_multiplier())
    {
        flint_printf("FAIL: the series along the line was used in %wd cases\n", nseries);
        flint_abort();
    }

    /* inexact alpha and nu (planned contours and the lines): the
       result contains the series at an exact point of the balls, and
       overlaps the quadrature on the balls */
    nseries = 0;
    for (iter = 0; iter < 150 * flint_test_multiplier(); iter++)
    {
        acb_t alpha, nu, r0, r1, r2, ap, np;
        sd_problem P;
        sd_work W;
        sd_contour C;
        sd_end a, b;
        slong prec = 30 + n_randint(state, 500), q;
        double s, tol = prec * 0.6931471805599453 + 12.0;
        int line = n_randint(state, 2), cfg = n_randint(state, 3), ok1, ok2, k;
        mag_t m;
        arf_t x;

        acb_init(alpha); acb_init(nu); acb_init(r0); acb_init(r1); acb_init(r2);
        acb_init(ap); acb_init(np);
        mag_init(m);
        arf_init(x);

        s = prec * exp(log(300.0) * n_randint(state, 1000) / 1000.0) / 2.0;
        if (line)
        {
            /* K (alpha = -i z / 2), I (i z / 2), J (z / 2, nu > z) */
            double zd = s * (0.05 + n_randint(state, 1000) / 400.0);
            double nud = s * n_randint(state, 1001) / 1000.0;
            if (cfg == 2)
                nud += zd * (1.0 + n_randint(state, 100) / 50.0);
            acb_set_d(nu, nud);
            acb_set_d(alpha, zd / 2);
            if (cfg == 0)
            {
                acb_div_onei(alpha, alpha);
                a = sd_end_make(SD_MINUS, 0); b = sd_end_make(SD_PLUS, -1);
            }
            else
            {
                if (cfg == 1)
                    acb_mul_onei(alpha, alpha);
                a = sd_end_make(SD_PLUS, -1); b = sd_end_make(SD_PLUS, 0);
            }
        }
        else
        {
            acb_set_d_d(alpha, s * sds_frnd(state), s * sds_frnd(state));
            acb_set_d_d(nu, s * sds_frnd(state), n_randint(state, 2) ? 0.0 : s * sds_frnd(state));
            a = sd_end_make(n_randint(state, 2) ? SD_PLUS : SD_MINUS, (int) n_randint(state, 3) - 1);
            do {
                b = sd_end_make(n_randint(state, 2) ? SD_PLUS : SD_MINUS, (int) n_randint(state, 3) - 1);
            } while (a.type == b.type && a.k == b.k);
        }

        /* relative radii 2^-q, q from prec/4 to 3 prec/2 */
        q = prec / 4 + n_randint(state, 5 * prec / 4 + 1);
        acb_get_mag(m, alpha);
        mag_mul_2exp_si(m, m, -q);
        if (!arb_is_zero(acb_realref(alpha)))
            arb_add_error_mag(acb_realref(alpha), m);
        if (!arb_is_zero(acb_imagref(alpha)))
            arb_add_error_mag(acb_imagref(alpha), m);
        acb_get_mag(m, nu);
        mag_mul_2exp_si(m, m, -q);
        if (n_randint(state, 2))
        {
            arb_add_error_mag(acb_realref(nu), m);
            if (!arb_is_zero(acb_imagref(nu)))
                arb_add_error_mag(acb_imagref(nu), m);
        }

        /* an exact point of the balls */
        acb_set(ap, alpha);
        acb_set(np, nu);
        for (k = 0; k < 4; k++)
        {
            arb_ptr y = (k == 0) ? acb_realref(ap) : (k == 1) ? acb_imagref(ap)
                : (k == 2) ? acb_realref(np) : acb_imagref(np);
            arf_set_mag(x, arb_radref(y));
            arf_mul_si(x, x, (slong) n_randint(state, 2001) - 1000, 64, ARF_RND_DOWN);
            arf_div_ui(x, x, 1000, 64, ARF_RND_DOWN);
            arf_add(arb_midref(y), arb_midref(y), x, ARF_PREC_EXACT, ARF_RND_DOWN);
            mag_zero(arb_radref(y));
        }

        if (line)
        {
            ok1 = _acb_hypgeom_sd_series_line(r1, alpha, nu, a, b, prec);
            ok2 = ok1 && _acb_hypgeom_sd_series_line(r2, ap, np, a, b, prec + 20);
        }
        else
            ok1 = ok2 = 0;

        if (_acb_hypgeom_sd_problem_init(&P, alpha, 1, nu, NULL, tol, tol, 16.0))
        {
            _acb_hypgeom_sd_work_init(&W, &P);
            if (_acb_hypgeom_sd_plan(&C, &W, &P, a, b, 1))
            {
                if (!line)
                {
                    ok1 = _acb_hypgeom_sd_series(r1, &C, &P, alpha, nu, prec, 1e300);
                    ok2 = ok1 && _acb_hypgeom_sd_series(r2, &C, &P, ap, np, prec + 20, 1e300);
                }

                if (ok1)
                {
                    nseries++;
                    if ((ok2 && !acb_overlaps(r1, r2))
                        || (_acb_hypgeom_sd_integrate(r0, &C, &P, alpha, nu, prec)
                            && (!acb_overlaps(r0, r1)
                                || (acb_rel_accuracy_bits(r0) > 20 &&
                                    acb_rel_accuracy_bits(r1) < FLINT_MIN(prec, acb_rel_accuracy_bits(r0)) - 12))))
                    {
                        flint_printf("FAIL: inexact parameters (line = %d)\n\n", line);
                        flint_printf("prec = %wd, ends (%d, %d), (%d, %d)\n", prec, a.type, a.k, b.type, b.k);
                        flint_printf("alpha = "); acb_printd(alpha, 30); flint_printf("\n");
                        flint_printf("nu = "); acb_printd(nu, 30); flint_printf("\n");
                        flint_printf("r0 = "); acb_printd(r0, 30); flint_printf("\n");
                        flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n");
                        flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n");
                        flint_abort();
                    }
                }
                _acb_hypgeom_sd_contour_clear(&C);
            }
            _acb_hypgeom_sd_work_clear(&W);
        }

        acb_clear(alpha); acb_clear(nu); acb_clear(r0); acb_clear(r1); acb_clear(r2);
        acb_clear(ap); acb_clear(np);
        mag_clear(m);
        arf_clear(x);
    }

    if (nseries < 15 * flint_test_multiplier())
    {
        flint_printf("FAIL: the series on balls was used in %wd cases\n", nseries);
        flint_abort();
    }

    /* The rational point for parameters near 2^500 has a denominator of
       about 1000 bits; the precision of the steps of its sum came from
       doubles which overflowed (63 bits at 8192 bits). */
    {
        acb_t nu, z, r;
        slong prec = 8192;

        acb_init(nu); acb_init(z); acb_init(r);
        /* nu = 2^500 (11 + 5i)/8 + 1/4, z = 2^256 (13 - 3i)/8 + 3/8 */
        acb_set_si_si(nu, 11, 5);
        acb_mul_2exp_si(nu, nu, 497);
        arb_set_d(acb_imagref(r), 0.25);
        arb_add(acb_realref(nu), acb_realref(nu), acb_imagref(r), ARF_PREC_EXACT);
        acb_set_si_si(z, 13, -3);
        acb_mul_2exp_si(z, z, 253);
        arb_set_d(acb_imagref(r), 0.375);
        arb_add(acb_realref(z), acb_realref(z), acb_imagref(r), ARF_PREC_EXACT);

        _acb_hypgeom_sd_series_set_rational_mode(1);
        acb_hypgeom_bessel_j_integration(r, nu, z, prec);
        _acb_hypgeom_sd_series_set_rational_mode(0);

        if (acb_rel_accuracy_bits(r) < prec - 30)
        {
            flint_printf("FAIL: rational point with large parameters\n\n");
            flint_printf("acc = %wd\n\n", acb_rel_accuracy_bits(r));
            flint_abort();
        }

        acb_clear(nu); acb_clear(z); acb_clear(r);
    }

    /* Complex data near the turning point at high precision: the series
       at the turning point by binary splitting over the Gaussian
       integers.  nu = 2^18 (11 + 3i)/8 + 1/4, z = nu - 141 - 1/4
       (2 nu^(1/3) ~ 141), against the value at low precision (1.4 s; on
       the other side, z = nu + 141 - 1/4, 2.8 s). */
    {
        acb_t nu, z, r, s;
        slong prec = 20500, j;

        acb_init(nu); acb_init(z); acb_init(r); acb_init(s);

        for (j = -1; j <= -1; j += 2)
        {
            acb_set_si_si(nu, 11, 3);
            acb_mul_2exp_si(nu, nu, 15);
            arb_set_d(acb_imagref(r), 0.25);
            arb_add(acb_realref(nu), acb_realref(nu), acb_imagref(r), ARF_PREC_EXACT);
            acb_add_si(z, nu, 141 * j, ARF_PREC_EXACT);
            arb_sub(acb_realref(z), acb_realref(z), acb_imagref(r), ARF_PREC_EXACT);

            acb_hypgeom_bessel_j_integration(r, nu, z, prec);
            acb_hypgeom_bessel_j(s, nu, z, 256);

            if (acb_rel_accuracy_bits(r) < prec - 30 || !acb_overlaps(r, s))
            {
                flint_printf("FAIL: complex data near the turning point\n\n");
                flint_printf("j = %wd, acc = %wd\n\n", j, acb_rel_accuracy_bits(r));
                flint_printf("r = "); acb_printn(r, 50, 0); flint_printf("\n\n");
                flint_printf("s = "); acb_printn(s, 50, 0); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(nu); acb_clear(z); acb_clear(r); acb_clear(s);
    }

    TEST_FUNCTION_END(state);
}
