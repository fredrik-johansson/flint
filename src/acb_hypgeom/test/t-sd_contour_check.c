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

/* The planned contours as chains (_acb_hypgeom_sd_contour_check, sd_bound.c): every
   contour that _acb_hypgeom_sd_plan returns runs from its start to its end, with
   exact joins, for the Bessel-type kernel between two valleys and for
   the kernel of the incomplete gamma function from a starting point,
   with parameters of moderate size, with frames forced, and with large
   parameters (frames with rel = 1), including the routes through the
   linear valley (pieces divided by 1 - q); and the check rejects the
   same contour with a piece reversed, a piece missing, a join moved, or
   the other end. */

static double
crnd(flint_rand_t state)
{
    return n_randint(state, 20001) / 10000.0 - 1.0;
}

static void
crand_large(acb_t x, flint_rand_t state, slong e, int real)
{
    arb_set_d(acb_realref(x), (n_randint(state, 2) ? 1 : -1) * (0.5 + 0.5 * fabs(crnd(state))));
    arb_set_d(acb_imagref(x), real ? 0.0 : crnd(state));
    acb_mul_2exp_si(x, x, e);
}

TEST_FUNCTION_START(acb_hypgeom_sd_contour_check, state)
{
    slong iter, nplan = 0, ngeom = 0, nstart = 0, nbig = 0, njoin = 0;

    for (iter = 0; iter < 2000 * flint_test_multiplier(); iter++)
    {
        acb_t alpha, nu, start;
        sd_problem P;
        sd_work W;
        sd_contour C, D;
        sd_end a, b, b2;
        double tol;
        slong prec = 30 + n_randint(state, 500);
        int sym = n_randint(state, 3) != 0, frames = n_randint(state, 4) == 0, i, j, geom, finite;
        int size = n_randint(state, 4);

        acb_init(alpha); acb_init(nu); acb_init(start);
        tol = prec * 0.6931471805599453 + 12.0;

        if (size < 3)
        {
            double s = exp(log(1e5) * n_randint(state, 1000) / 1000.0);
            acb_set_d_d(alpha, s * crnd(state), n_randint(state, 3) ? s * crnd(state) : 0.0);
            s = exp(log(1e5) * n_randint(state, 1000) / 1000.0);
            acb_set_d_d(nu, s * crnd(state), n_randint(state, 3) ? s * crnd(state) : 0.0);
            /* (near a double saddle, nu = +- 2 alpha) */
            if (sym && n_randint(state, 4) == 0)
            {
                acb_mul_2exp_si(nu, alpha, 1);
                arb_mul_2exp_si(acb_realref(start), acb_realref(alpha), -(slong) n_randint(state, 30));
                acb_add(nu, nu, start, 53);
                acb_get_mid(nu, nu);
            }
        }
        else
        {
            slong e = 44 + n_randint(state, 300);
            int real = n_randint(state, 2);
            crand_large(alpha, state, e, real);
            crand_large(nu, state, e + 1 + (slong) n_randint(state, 7) - 3, real);
        }

        if (sym)
        {
            a = sd_end_make(n_randint(state, 2) ? SD_PLUS : SD_MINUS, (int) n_randint(state, 3) - 1);
            do {
                b = sd_end_make(n_randint(state, 2) ? SD_PLUS : SD_MINUS, (int) n_randint(state, 5) - 2);
            } while (a.type == b.type && a.k == b.k);
        }
        else
        {
            acb_set_si(alpha, -1);
            acb_set_d_d(start, log(1e4) * (n_randint(state, 1000) / 500.0), 2.5 * crnd(state));
            a = sd_end_make(SD_START, 0);
            b = sd_end_make(n_randint(state, 2) ? SD_PLUS : SD_LINEAR, 0);
        }

        if (_acb_hypgeom_sd_problem_init_frames(&P, alpha, sym, nu, sym ? NULL : start, tol, tol, 16.0, frames))
        {
            _acb_hypgeom_sd_work_init(&W, &P);

            if (_acb_hypgeom_sd_plan(&C, &W, &P, a, b, n_randint(state, 2)))
            {
                nplan++;
                nstart += !sym;
                nbig += C.big;
                geom = 0;
                for (i = 0; i < C.npieces; i++)
                    geom |= C.piece[i].geom;
                ngeom += geom;

                if (!_acb_hypgeom_sd_contour_check(&C, &P, &W, a, b))
                {
                    flint_printf("FAIL: planned contour rejected\n");
                    flint_printf("sym = %d, ends (%d, %d), (%d, %d), npieces = %d\n",
                        sym, a.type, a.k, b.type, b.k, C.npieces);
                    flint_printf("alpha = "); acb_printd(alpha, 20); flint_printf("\n");
                    flint_printf("nu = "); acb_printd(nu, 20); flint_printf("\n");
                    flint_abort();
                }

                /* the other end */
                b2 = b;
                if (b2.type == SD_PLUS || b2.type == SD_MINUS)
                {
                    b2.k += 1 + (int) n_randint(state, 2);
                    if (b2.type == a.type && b2.k == a.k)
                        b2.k++;
                }
                else
                    b2 = sd_end_make(SD_PLUS, 0);
                if (_acb_hypgeom_sd_contour_check(&C, &P, &W, a, b2))
                {
                    flint_printf("FAIL: accepted with the end (%d, %d) for (%d, %d)\n",
                        b2.type, b2.k, b.type, b.k);
                    flint_abort();
                }

                /* a piece reversed */
                D = C;
                i = n_randint(state, C.npieces);
                D.piece[i].sign = -D.piece[i].sign;
                if (_acb_hypgeom_sd_contour_check(&D, &P, &W, a, b))
                {
                    flint_printf("FAIL: accepted with the piece %d reversed\n", i);
                    flint_abort();
                }

                /* a piece missing */
                if (C.npieces > 1)
                {
                    D = C;
                    i = n_randint(state, C.npieces);
                    for (j = i; j + 1 < D.npieces; j++)
                        D.piece[j] = D.piece[j + 1];
                    D.npieces--;
                    if (_acb_hypgeom_sd_contour_check(&D, &P, &W, a, b))
                    {
                        flint_printf("FAIL: accepted without the piece %d\n", i);
                        flint_abort();
                    }
                }

                /* a join moved (a finite end of a piece with at least two
                   vertices, its last vertex nudged) */
                D = C;
                finite = 0;
                for (i = 0; i < D.npieces && !finite; i++)
                {
                    sd_piece * pc = D.piece + i;
                    int t = pc->end[1].type;
                    if (t != SD_PLUS && t != SD_MINUS && t != SD_LINEAR && pc->npts >= 2)
                    {
                        cd * pts = flint_malloc(sizeof(cd) * pc->npts);
                        for (j = 0; j < pc->npts; j++)
                            pts[j] = pc->pts[j];
                        pts[pc->npts - 1].re = nextafter(pts[pc->npts - 1].re, 1e300);
                        pc->pts = pts;
                        finite = 1;
                        njoin++;
                        if (_acb_hypgeom_sd_contour_check(&D, &P, &W, a, b))
                        {
                            flint_printf("FAIL: accepted with the join of the piece %d moved\n", i);
                            flint_abort();
                        }
                        flint_free(pts);
                    }
                }

                _acb_hypgeom_sd_contour_clear(&C);
            }

            _acb_hypgeom_sd_work_clear(&W);
        }

        acb_clear(alpha); acb_clear(nu); acb_clear(start);
    }

    /* (coverage: contours of all kinds were checked) */
    if (flint_test_multiplier() >= 1 && (nplan < 1000 || nstart < 100 || nbig < 50 || ngeom < 5 || njoin < 40))
    {
        flint_printf("FAIL: coverage: %wd contours, %wd from a starting point, %wd with frames, "
            "%wd with geom pieces, %wd joins\n", nplan, nstart, nbig, ngeom, njoin);
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}
