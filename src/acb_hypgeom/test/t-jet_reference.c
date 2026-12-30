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
#include "acb_hypgeom/impl.h"

/*
    The public parameter jets (in the order of J, Y, I, K and in s of
    Gamma(s, z), gamma(s, z)) on random data of all sizes against the
    reference _acb_hypgeom_jet_dft, which takes 2 len values on a circle of
    radius r < R and bounds the aliasing by Cauchy with a bound M for |F| on
    the disk of radius R; also the accuracy of the jets against the scale M
    R^-k of the coefficients; and the jets in the order at integers against
    Y_n = (dJ/dnu (n) + (-1)^n dJ/dnu (-n)) / pi and K_n = (-1)^(n-1)
    (dI/dnu (n) + dI/dnu (-n)) / 2.
*/

#define KIND_GU 10
#define KIND_GL 11

typedef struct
{
    int kind;
    acb_srcptr z;
}
jr_param;

static int
jr_eval(acb_t res, const acb_t x, void * param, slong prec)
{
    const jr_param * p = param;

    if (p->kind == ACB_HYPGEOM_KIND_BESSEL_J)
        acb_hypgeom_bessel_j(res, x, p->z, prec);
    else if (p->kind == ACB_HYPGEOM_KIND_BESSEL_Y)
        acb_hypgeom_bessel_y(res, x, p->z, prec);
    else if (p->kind == ACB_HYPGEOM_KIND_BESSEL_I)
        acb_hypgeom_bessel_i(res, x, p->z, prec);
    else if (p->kind == ACB_HYPGEOM_KIND_BESSEL_K)
        acb_hypgeom_bessel_k(res, x, p->z, prec);
    else if (p->kind == KIND_GU)
        acb_hypgeom_gamma_upper(res, x, p->z, 0, prec);
    else
        acb_hypgeom_gamma_lower(res, x, p->z, 0, prec);

    return acb_is_finite(res);
}

static int
jr_bound(mag_t M, const acb_t x, void * param)
{
    const jr_param * p = param;
    mag_t a, b;
    int ok;

    mag_init(a);
    mag_init(b);
    if (p->kind == KIND_GU || p->kind == KIND_GL)
        ok = _acb_hypgeom_gamma_incomplete_integration_bounds(M, a, x, p->z, p->kind == KIND_GU);
    else
        ok = _acb_hypgeom_bessel_integration_bounds(M, a, b, p->kind, x, p->z);
    mag_clear(a);
    mag_clear(b);
    return ok && mag_is_finite(M);
}

static void
jr_public_jet(acb_ptr res, int kind, const acb_t x, const acb_t z, slong len, slong prec)
{
    if (kind == ACB_HYPGEOM_KIND_BESSEL_J)
        acb_hypgeom_bessel_j_jet(res, x, z, len, 1, prec);
    else if (kind == ACB_HYPGEOM_KIND_BESSEL_Y)
        acb_hypgeom_bessel_y_jet(res, x, z, len, 1, prec);
    else if (kind == ACB_HYPGEOM_KIND_BESSEL_I)
        acb_hypgeom_bessel_i_jet(res, x, z, len, 1, prec);
    else if (kind == ACB_HYPGEOM_KIND_BESSEL_K)
        acb_hypgeom_bessel_k_jet(res, x, z, len, 1, prec);
    else if (kind == KIND_GU)
        acb_hypgeom_gamma_upper_jet(res, x, z, len, 1, 0, prec);
    else
        acb_hypgeom_gamma_lower_jet(res, x, z, len, 1, 0, prec);
}

/* a dyadic number of 2^e1 .. 2^e2 in magnitude with a few bits */
static double
jr_rand_size(flint_rand_t state, slong e1, slong e2)
{
    double m = 1.0 + n_randint(state, 64) / 64.0;
    return ldexp(m, e1 + (slong) n_randint(state, e2 - e1 + 1));
}

TEST_FUNCTION_START(acb_hypgeom_jet_reference, state)
{
    slong iter;

    for (iter = 0; iter < 200 * 0.1 * flint_test_multiplier(); iter++)
    {
        static const int kinds[6] = { ACB_HYPGEOM_KIND_BESSEL_J, ACB_HYPGEOM_KIND_BESSEL_Y,
            ACB_HYPGEOM_KIND_BESSEL_I, ACB_HYPGEOM_KIND_BESSEL_K, KIND_GU, KIND_GL };
        acb_t x, z, xb;
        acb_ptr A, B;
        mag_t R, M, t;
        jr_param p;
        slong len, prec, k;
        double xr, xi, za, th;
        int gamma, large;

        acb_init(x); acb_init(z); acb_init(xb);
        mag_init(R); mag_init(M); mag_init(t);

        p.kind = kinds[n_randint(state, 6)];
        gamma = (p.kind == KIND_GU || p.kind == KIND_GL);
        len = 1 + n_randint(state, 5);
        prec = 32 + n_randint(state, n_randint(state, 4) ? 400 : 1500);
        A = _acb_vec_init(len);
        B = _acb_vec_init(len);

        /* the order or s: up to 2^12, a quarter of the time up to 2^24,
           and an eighth of the time from 2^100 to 2^500, with z of the
           size of the order or near the turning point (where a Gamma jet
           at s ~ -1.4 10^58, an integer, overflowed an slong, and a J jet
           at that order came out at the scale of Y) */
        large = n_randint(state, 8) == 0;
        if (large)
            xr = jr_rand_size(state, 100, 500);
        else
            xr = jr_rand_size(state, -3, n_randint(state, 4) ? 12 : 24);
        if (n_randint(state, 3) == 0)
            xr = -xr;
        xi = n_randint(state, 3) ? 0.0 : xr * (n_randint(state, 200) / 100.0 - 1.0);
        if (gamma && xr < 0.0 && xr > -0.75 && xi == 0.0)
            xr += 1.0;
        acb_set_d_d(x, xr, xi);

        /* z: 2^-4 .. 2^12, or near the order */
        za = jr_rand_size(state, -4, 12);
        if (n_randint(state, 3) == 0)
            za = hypot(xr, xi) * (0.5 + n_randint(state, 100) / 100.0) + 0.1;
        if (large)
        {
            za = hypot(xr, xi) * ldexp(1.0 + n_randint(state, 64) / 64.0, (int) n_randint(state, 7) - 3);
            if (n_randint(state, 3) == 0)
                za = hypot(xr, xi) * (1.0 + (n_randint(state, 200) / 100.0 - 1.0) * 8.0 * pow(hypot(xr, xi), -2.0 / 3.0));
        }
        th = n_randint(state, 2) ? 0.0 : (n_randint(state, 200) / 100.0 - 1.0) * 3.0;
        acb_set_d_d(z, za * cos(th), za * sin(th));
        p.z = z;

        jr_public_jet(A, p.kind, x, z, len, prec);

        /* the reference on the disk of radius 1/16 (1/2 for real gamma
           data far from the poles) */
        mag_set_ui_2exp_si(R, 1, -4);

        /* the scale of the coefficients: M R^-k; the reference only where
           M / |F(x)| is not huge (the samples need the bits of that ratio:
           J_(-113664)(0.32) ~ 2^(-2 10^6) at the integer order, 2^(+2
           10^6) on the circle) */
        acb_set(xb, x);
        arb_add_error_mag(acb_realref(xb), R);
        arb_add_error_mag(acb_imagref(xb), R);
        if (!jr_bound(M, xb, &p))
            mag_inf(M);
        {
            acb_t v;
            mag_t vm;
            acb_init(v);
            mag_init(vm);
            jr_eval(v, x, &p, 64);
            acb_get_mag_lower(vm, v);
            if (mag_is_finite(M) && !mag_is_zero(vm))
            {
                mag_div(vm, M, vm);
                if (mag_cmp_2exp_si(vm, 2 * prec + 100) > 0)
                    mag_inf(M);
            }
            else
                mag_inf(M);
            acb_clear(v);
            mag_clear(vm);
        }

        if (mag_is_finite(M) && _acb_hypgeom_jet_dft(B, jr_eval, jr_bound, &p, x, R, len, prec + 20))
        {

            for (k = 0; k < len; k++)
            {
                int bad = !acb_overlaps(A + k, B + k);

                /* the accuracy: within 2^-(prec - 40) of the scale */
                if (!bad && mag_is_finite(M) && acb_is_finite(B + k))
                {
                    mag_mul_2exp_si(t, M, -prec + 40 + 4 * k);
                    if (mag_cmp(arb_radref(acb_realref(A + k)), t) > 0
                        || mag_cmp(arb_radref(acb_imagref(A + k)), t) > 0)
                    {
                        /* (only where the reference itself is that good) */
                        if (mag_cmp(arb_radref(acb_realref(B + k)), t) <= 0
                            && mag_cmp(arb_radref(acb_imagref(B + k)), t) <= 0)
                            bad = 2;
                    }
                }

                if (bad)
                {
                    flint_printf("FAIL: %s\n", bad == 1 ? "overlap" : "accuracy");
                    flint_printf("kind = %d, len = %wd, prec = %wd, k = %wd\n", p.kind, len, prec, k);
                    flint_printf("x = "); acb_printd(x, 20); flint_printf("\n");
                    flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                    flint_printf("M = "); mag_printd(M, 10); flint_printf("\n");
                    flint_printf("A = "); acb_printd(A + k, 20); flint_printf("\n");
                    flint_printf("B = "); acb_printd(B + k, 20); flint_printf("\n");
                    flint_abort();
                }
            }
        }

        _acb_vec_clear(A, len);
        _acb_vec_clear(B, len);
        acb_clear(x); acb_clear(z); acb_clear(xb);
        mag_clear(R); mag_clear(M); mag_clear(t);
    }

    /* Y_n and K_n from the jets of J and I at -n and n */
    for (iter = 0; iter < 100 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t x, z, u, v, w;
        acb_ptr A, B;
        slong n, prec;
        double za, th;
        int yk = n_randint(state, 2);

        acb_init(x); acb_init(z); acb_init(u); acb_init(v); acb_init(w);
        A = _acb_vec_init(2);
        B = _acb_vec_init(2);

        prec = 32 + n_randint(state, n_randint(state, 4) ? 400 : 2000);
        n = n_randint(state, 4) ? n_randint(state, 20) : n_randint(state, 3000);
        za = jr_rand_size(state, -4, 12);
        if (n_randint(state, 3) == 0)
            za = n * (0.5 + n_randint(state, 100) / 100.0) + 0.1;
        th = n_randint(state, 2) ? 0.0 : (n_randint(state, 200) / 100.0 - 1.0) * 3.0;
        acb_set_d_d(z, za * cos(th), za * sin(th));

        acb_set_si(x, n);
        if (yk == 0)
            acb_hypgeom_bessel_j_jet(A, x, z, 2, 1, prec);
        else
            acb_hypgeom_bessel_i_jet(A, x, z, 2, 1, prec);
        acb_set_si(x, -n);
        if (yk == 0)
            acb_hypgeom_bessel_j_jet(B, x, z, 2, 1, prec);
        else
            acb_hypgeom_bessel_i_jet(B, x, z, 2, 1, prec);

        if (yk == 0)
        {
            /* (A_1 + (-1)^n B_1) / pi */
            if (n & 1)
                acb_sub(u, A + 1, B + 1, prec);
            else
                acb_add(u, A + 1, B + 1, prec);
            acb_const_pi(w, prec);
            acb_div(u, u, w, prec);
            acb_set_si(x, n);
            acb_hypgeom_bessel_y(v, x, z, prec);
        }
        else
        {
            /* (-1)^(n-1) (A_1 + B_1) / 2 */
            acb_add(u, A + 1, B + 1, prec);
            acb_mul_2exp_si(u, u, -1);
            if (!(n & 1))
                acb_neg(u, u);
            acb_set_si(x, n);
            acb_hypgeom_bessel_k(v, x, z, prec);
        }

        if (!acb_overlaps(u, v))
        {
            flint_printf("FAIL: %s from the jets at -n, n\n", yk == 0 ? "Y_n" : "K_n");
            flint_printf("n = %wd, prec = %wd\n", n, prec);
            flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
            flint_printf("u = "); acb_printd(u, 20); flint_printf("\n");
            flint_printf("v = "); acb_printd(v, 20); flint_printf("\n");
            flint_abort();
        }

        _acb_vec_clear(A, 2);
        _acb_vec_clear(B, 2);
        acb_clear(x); acb_clear(z); acb_clear(u); acb_clear(v); acb_clear(w);
    }

    TEST_FUNCTION_END(state);
}
