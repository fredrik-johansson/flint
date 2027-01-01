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
#include "acb_calc/impl.h"
#include "dfloat.h"

typedef struct { double A, B; } tgl_data;

/* log M(X) = A + B log X */
static double
tgl_logM(double X, void * vd)
{
    const tgl_data * D = vd;
    return D->A + D->B * log(X);
}

/* The rule of index i on the chord [a, b] for exp(c0 + c1 w + c2 w^2),
   in ball arithmetic from the cached nodes */
static void
tgl_rule(acb_t res, acb_srcptr coef, const acb_t a, const acb_t b, slong i, slong prec)
{
    arb_srcptr x, w;
    acb_t m, h, t, u, v;
    slong n = _acb_calc_gl_steps[i], k, sgn;

    _acb_calc_gl_nodes(&x, &w, i, prec);
    acb_init(m); acb_init(h); acb_init(t); acb_init(u); acb_init(v);
    acb_add(m, a, b, prec);
    acb_mul_2exp_si(m, m, -1);
    acb_sub(h, b, a, prec);
    acb_mul_2exp_si(h, h, -1);
    acb_zero(res);

    for (k = 0; k < (n + 1) / 2; k++)
    {
        for (sgn = 1; sgn >= -1; sgn -= 2)
        {
            if (sgn == -1 && 2 * k + 1 == n)
                break;
            /* t = m + sgn x_k h */
            acb_mul_arb(t, h, x + k, prec);
            if (sgn == -1)
                acb_neg(t, t);
            acb_add(t, t, m, prec);
            /* exp(c0 + c1 t + c2 t^2) */
            acb_mul(u, coef + 2, t, prec);
            acb_add(u, u, coef + 1, prec);
            acb_mul(u, u, t, prec);
            acb_add(u, u, coef + 0, prec);
            acb_exp(u, u, prec);
            acb_mul_arb(u, u, w + k, prec);
            acb_add(res, res, u, prec);
        }
    }
    acb_mul(res, res, h, prec);

    acb_clear(m); acb_clear(h); acb_clear(t); acb_clear(u); acb_clear(v);
}

/* The Gauss-Legendre building blocks of gl_choose.c and gl_exp.c: the
   choice of the rule against a direct search, the error bound against
   the actual error of the rule, and the rule in dfloat arithmetic
   against ball arithmetic. */
TEST_FUNCTION_START(acb_calc_gl, state)
{
    slong iter;
    static const double Xs[] = { 1.25, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 24.0, 1e2, 1e3 };
    slong nX = sizeof(Xs) / sizeof(double);

    /* the choice */
    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        tgl_data D;
        double logh, logtol, n, X = 0.0, best = INFINITY, need, rho, bX = 0.0;
        slong ix, imax;
        int gi, j;

        D.A = (double) n_randint(state, 2000) / 10.0 - 100.0;
        D.B = (double) n_randint(state, 100) / 10.0;
        logh = (double) n_randint(state, 100) / 10.0 - 5.0;
        logtol = -(double) n_randint(state, 20000) / 10.0;
        imax = n_randint(state, ACB_CALC_GL_STEPS);

        n = _acb_calc_gl_nodes_est(&X, Xs, nX, tgl_logM, &D, logh, logtol, 0.5, 0);

        for (ix = 0; ix < nX; ix++)
        {
            rho = Xs[ix] + sqrt(Xs[ix] * Xs[ix] - 1.0);
            need = log(64.0 / 15.0) + tgl_logM(Xs[ix], &D) + logh - log(rho - 1.0) - logtol + 0.5;
            need = 0.5 * (need / log(rho) + 1.0);
            if (need < best)
            {
                best = need;
                bX = Xs[ix];
            }
        }

        if (!(n == best) || !(X == bX))
        {
            flint_printf("FAIL: nodes_est %g %g against %g %g\n\n", n, X, best, bX);
            flint_abort();
        }

        gi = _acb_calc_gl_rule_index(n, imax);
        for (j = 0; j <= imax; j++)
            if (_acb_calc_gl_steps[j] >= n)
                break;
        if ((j > imax && gi != -1) || (j <= imax && gi != j))
        {
            flint_printf("FAIL: rule_index\n\n");
            flint_abort();
        }
    }

    /* the error bound and the dfloat rule, for exp(p(w)) on [a, b] */
    for (iter = 0; iter < 200 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_ptr coef;
        acb_t a, b, r1, r2, ref, t;
        mag_t err, M, ah, R;
        arb_t x;
        double X;
        slong i, prec;
        int N;

        coef = _acb_vec_init(3);
        acb_init(a); acb_init(b); acb_init(r1); acb_init(r2); acb_init(ref); acb_init(t);
        mag_init(err); mag_init(M); mag_init(ah); mag_init(R);
        arb_init(x);

        i = n_randint(state, ACB_CALC_GL_DFLOAT_STEPS);
        acb_set_d_d(a, (double) n_randint(state, 200) / 100.0 - 1.0, (double) n_randint(state, 200) / 100.0 - 1.0);
        acb_set_d_d(t, (double) n_randint(state, 200) / 100.0 + 0.01, (double) n_randint(state, 200) / 100.0 - 1.0);
        acb_add(b, a, t, 53);
        acb_set_d_d(coef + 0, (double) n_randint(state, 100) / 10.0 - 5.0, (double) n_randint(state, 100) / 10.0);
        acb_set_d_d(coef + 1, (double) n_randint(state, 100) / 10.0 - 5.0, (double) n_randint(state, 100) / 10.0 - 5.0);
        acb_set_d_d(coef + 2, (double) n_randint(state, 40) / 10.0 - 2.0, (double) n_randint(state, 40) / 10.0 - 2.0);

        /* the rule in ball arithmetic, and a reference by a rule with
           more nodes, with its bound: both enclose the integral */
        tgl_rule(r1, coef, a, b, i, 128);

        {
            /* M = sup |exp(p)| on the disk of radius ah X around the
               midpoint: by |p| <= |c0| + |c1| r + |c2| r^2, r = |m| + ah X */
            acb_t m;
            acb_init(m);
            X = 1.5;
            acb_sub(t, b, a, 53);
            acb_get_mag(ah, t);
            mag_mul_2exp_si(ah, ah, -1);
            acb_add(m, a, b, 53);
            acb_mul_2exp_si(m, m, -1);
            acb_get_mag(R, m);
            mag_set_d(M, X);
            mag_mul(M, M, ah);
            mag_add(R, R, M);
            acb_get_mag(M, coef + 2);
            mag_mul(M, M, R);
            acb_get_mag(err, coef + 1);
            mag_add(M, M, err);
            mag_mul(M, M, R);
            acb_get_mag(err, coef + 0);
            mag_add(M, M, err);
            mag_exp(M, M);
            acb_clear(m);
        }
        _acb_calc_gl_error_bound(err, M, ah, X, _acb_calc_gl_steps[i]);

        tgl_rule(ref, coef, a, b, FLINT_MIN(i + 6, ACB_CALC_GL_DFLOAT_STEPS + 2), 192);
        {
            mag_t e2;
            mag_init(e2);
            _acb_calc_gl_error_bound(e2, M, ah, X, _acb_calc_gl_steps[FLINT_MIN(i + 6, ACB_CALC_GL_DFLOAT_STEPS + 2)]);
            acb_add_error_mag(ref, e2);
            mag_clear(e2);
        }

        acb_set(r2, r1);
        acb_add_error_mag(r2, err);
        if (!acb_overlaps(r2, ref))
        {
            flint_printf("FAIL: error bound, rule %wd\n\n", i);
            flint_printf("r1 = "); acb_printd(r1, 20); flint_printf("\n\n");
            flint_printf("ref = "); acb_printd(ref, 20); flint_printf("\n\n");
            flint_abort();
        }

        if (dfloat_is_supported())
        {
            void * scratch;
            double are, aim, bre, bim;

            N = 1 + n_randint(state, 4);
            prec = 53 * N - 20;
            scratch = flint_malloc(ACB_CALC_GL_DFLOAT_SCRATCH(N));
            are = arf_get_d(arb_midref(acb_realref(a)), ARF_RND_NEAR);
            aim = arf_get_d(arb_midref(acb_imagref(a)), ARF_RND_NEAR);
            bre = arf_get_d(arb_midref(acb_realref(b)), ARF_RND_NEAR);
            bim = arf_get_d(arb_midref(acb_imagref(b)), ARF_RND_NEAR);
            _acb_calc_gl_exp_poly_dfloat(r2, coef, 3, are, aim, bre, bim, i, N, scratch);
            tgl_rule(r1, coef, a, b, i, prec + 64);

            if (!acb_overlaps(r1, r2))
            {
                flint_printf("FAIL: dfloat rule, N = %d, rule %wd\n\n", N, i);
                flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
                flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
                flint_abort();
            }
            flint_free(scratch);
        }

        _acb_vec_clear(coef, 3);
        acb_clear(a); acb_clear(b); acb_clear(r1); acb_clear(r2); acb_clear(ref); acb_clear(t);
        mag_clear(err); mag_clear(M); mag_clear(ah); mag_clear(R);
        arb_clear(x);
    }

    TEST_FUNCTION_END(state);
}
