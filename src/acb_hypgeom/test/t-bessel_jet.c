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
#include "acb_hypgeom/sd.h"
#include "acb_hypgeom/impl.h"

/* The jets at nu = 1/2 against the closed forms as power series in the
   argument (DLMF 10.15.3, 10.15.4, 10.38.6, 10.38.7):

   J_(1/2)(x) = (2/(pi x))^(1/2) sin x,
   dJ/dnu = (2/(pi x))^(1/2) (Ci(2x) sin x - Si(2x) cos x),
   Y_(1/2)(x) = -(2/(pi x))^(1/2) cos x,
   dY/dnu = (2/(pi x))^(1/2) (Ci(2x) cos x + (Si(2x) - pi) sin x),
   I_(1/2)(x) = (2/(pi x))^(1/2) sinh x,
   dI/dnu = -(2 pi x)^(-1/2) (E1(2x) e^x + Ei(2x) e^-x),
   K_(1/2)(x) = (pi/(2x))^(1/2) e^-x,
   dK/dnu = (pi/(2x))^(1/2) E1(2x) e^x. */
static void
closed_forms(acb_poly_t f0, acb_poly_t f1, int kind, const acb_t x0, slong len, slong prec)
{
    acb_poly_t x, x2, r, s, c, ci, si, e1, ei, ep, em;
    acb_t t;

    acb_poly_init(x); acb_poly_init(x2); acb_poly_init(r); acb_poly_init(s); acb_poly_init(c);
    acb_poly_init(ci); acb_poly_init(si); acb_poly_init(e1); acb_poly_init(ei);
    acb_poly_init(ep); acb_poly_init(em);
    acb_init(t);

    acb_poly_set_coeff_acb(x, 0, x0);
    acb_poly_set_coeff_si(x, 1, 1);
    acb_poly_scalar_mul_2exp_si(x2, x, 1);

    /* r = (2 / (pi x))^(1/2) */
    acb_const_pi(t, prec);
    acb_mul_2exp_si(t, t, -1);
    acb_poly_scalar_mul(r, x, t, prec);
    acb_poly_rsqrt_series(r, r, len, prec);

    if (kind == 0 || kind == 1)
    {
        acb_poly_sin_cos_series(s, c, x, len, prec);
        acb_hypgeom_ci_series(ci, x2, len, prec);
        acb_hypgeom_si_series(si, x2, len, prec);
        if (kind == 0)
        {
            acb_poly_mullow(f0, r, s, len, prec);
            acb_poly_mullow(f1, ci, s, len, prec);
            acb_poly_mullow(ep, si, c, len, prec);
            acb_poly_sub(f1, f1, ep, prec);
        }
        else
        {
            acb_poly_mullow(f0, r, c, len, prec);
            acb_poly_neg(f0, f0);
            acb_poly_mullow(f1, ci, c, len, prec);
            acb_const_pi(t, prec);
            acb_poly_set_acb(ep, t);
            acb_poly_sub(ep, si, ep, prec);
            acb_poly_mullow(ep, ep, s, len, prec);
            acb_poly_add(f1, f1, ep, prec);
        }
        acb_poly_mullow(f1, f1, r, len, prec);
    }
    else
    {
        acb_zero(t);
        acb_hypgeom_gamma_upper_series(e1, t, x2, 0, len, prec);
        acb_poly_exp_series(ep, x, len, prec);
        acb_poly_neg(em, x);
        acb_poly_exp_series(em, em, len, prec);

        if (kind == 2)
        {
            acb_hypgeom_ei_series(ei, x2, len, prec);
            acb_poly_sub(f0, ep, em, prec);
            acb_poly_scalar_mul_2exp_si(f0, f0, -1);
            acb_poly_mullow(f0, f0, r, len, prec);
            acb_poly_mullow(f1, e1, ep, len, prec);
            acb_poly_mullow(ei, ei, em, len, prec);
            acb_poly_add(f1, f1, ei, prec);
            /* -(2 pi x)^(-1/2) = -r / 2 */
            acb_poly_mullow(f1, f1, r, len, prec);
            acb_poly_scalar_mul_2exp_si(f1, f1, -1);
            acb_poly_neg(f1, f1);
        }
        else
        {
            /* (pi / (2x))^(1/2) = (pi / 2) r */
            acb_const_pi(t, prec);
            acb_mul_2exp_si(t, t, -1);
            acb_poly_scalar_mul(r, r, t, prec);
            acb_poly_mullow(f0, r, em, len, prec);
            acb_poly_mullow(f1, e1, ep, len, prec);
            acb_poly_mullow(f1, f1, r, len, prec);
        }
    }

    acb_poly_clear(x); acb_poly_clear(x2); acb_poly_clear(r); acb_poly_clear(s); acb_poly_clear(c);
    acb_poly_clear(ci); acb_poly_clear(si); acb_poly_clear(e1); acb_poly_clear(ei);
    acb_poly_clear(ep); acb_poly_clear(em);
    acb_clear(t);
}

/* the reference for the jets in the order near the turning point: the
   DFT of the values (_acb_hypgeom_jet_dft) */
typedef struct
{
    int kind;
    acb_srcptr z;
}
band_param;

static int
band_eval(acb_t res, const acb_t nu, void * param, slong prec)
{
    const band_param * p = param;
    if (p->kind == 0)
        acb_hypgeom_bessel_j(res, nu, p->z, prec);
    else
        acb_hypgeom_bessel_y(res, nu, p->z, prec);
    return acb_is_finite(res);
}

static int
band_bound(mag_t M, const acb_t nu, void * param)
{
    const band_param * p = param;
    mag_t a, b;
    int ok;
    mag_init(a); mag_init(b);
    ok = _acb_hypgeom_bessel_integration_bounds(M, a, b,
        p->kind == 0 ? ACB_HYPGEOM_KIND_BESSEL_J : ACB_HYPGEOM_KIND_BESSEL_Y, nu, p->z);
    mag_clear(a); mag_clear(b);
    return ok;
}

/* the values of J, Y, I, K (by the kind code) for the DFT reference */
static int
any_eval(acb_t res, const acb_t nu, void * param, slong prec)
{
    const band_param * p = param;
    if (p->kind == ACB_HYPGEOM_KIND_BESSEL_J)
        acb_hypgeom_bessel_j(res, nu, p->z, prec);
    else if (p->kind == ACB_HYPGEOM_KIND_BESSEL_Y)
        acb_hypgeom_bessel_y(res, nu, p->z, prec);
    else if (p->kind == ACB_HYPGEOM_KIND_BESSEL_I)
        acb_hypgeom_bessel_i(res, nu, p->z, prec);
    else
        acb_hypgeom_bessel_k(res, nu, p->z, prec);
    return acb_is_finite(res);
}

static int
any_bound(mag_t M, const acb_t nu, void * param)
{
    const band_param * p = param;
    mag_t a, b;
    int ok;
    mag_init(a); mag_init(b);
    ok = _acb_hypgeom_bessel_integration_bounds(M, a, b, p->kind, nu, p->z);
    mag_clear(a); mag_clear(b);
    return ok && mag_is_finite(M);
}

TEST_FUNCTION_START(acb_hypgeom_bessel_jet, state)
{
    slong iter;

    for (iter = 0; iter < 200 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_ptr res;
        acb_t nu, x0, t;
        acb_poly_t f0, f1;
        slong prec = 32 + n_randint(state, 200), z_len = 1 + n_randint(state, 6), nu_len = 1 + n_randint(state, 3), k, j;
        int kind = n_randint(state, 4);

        res = _acb_vec_init(nu_len * z_len);
        acb_init(nu); acb_init(x0); acb_init(t);
        acb_poly_init(f0); acb_poly_init(f1);

        acb_set_d(nu, 0.5);
        acb_set_ui(x0, 1 + n_randint(state, 200));
        acb_mul_2exp_si(x0, x0, -(slong) n_randint(state, 4));

        if (kind == 0)
            acb_hypgeom_bessel_j_jet(res, nu, x0, nu_len, z_len, prec);
        else if (kind == 1)
            acb_hypgeom_bessel_y_jet(res, nu, x0, nu_len, z_len, prec);
        else if (kind == 2)
            acb_hypgeom_bessel_i_jet(res, nu, x0, nu_len, z_len, prec);
        else
            acb_hypgeom_bessel_k_jet(res, nu, x0, nu_len, z_len, prec);

        closed_forms(f0, f1, kind, x0, z_len, prec + 30);

        for (j = 0; j < FLINT_MIN(nu_len, 2); j++)
        {
            for (k = 0; k < z_len; k++)
            {
                acb_poly_get_coeff_acb(t, j ? f1 : f0, k);

                if (!acb_overlaps(res + j * z_len + k, t)
                    || (acb_rel_accuracy_bits(t) > prec / 2 && !acb_contains_zero(t)
                        && acb_rel_accuracy_bits(res + j * z_len + k) < prec / 2 - 30))
                {
                    flint_printf("FAIL: kind %d, j = %wd, k = %wd, nu_len = %wd, z_len = %wd, prec = %wd\n\n",
                        kind, j, k, nu_len, z_len, prec);
                    flint_printf("x0 = "); acb_printd(x0, 20); flint_printf("\n\n");
                    flint_printf("res = "); acb_printd(res + j * z_len + k, 20); flint_printf("\n\n");
                    flint_printf("t = "); acb_printd(t, 20); flint_printf("\n\n");
                    flint_abort();
                }
            }
        }

        _acb_vec_clear(res, nu_len * z_len);
        acb_clear(nu); acb_clear(x0); acb_clear(t);
        acb_poly_clear(f0); acb_poly_clear(f1);
    }

    /* random data: enclosures for balls (against a point inside at a
       higher precision), the contiguous relation in the order, and the
       z-direction of J against acb_hypgeom_bessel_j_series */
    for (iter = 0; iter < 100 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_ptr r1, r2, rm, rp;
        acb_t nu, z, nu2, z2, t, u;
        acb_poly_t zp, sp;
        slong prec = 32 + n_randint(state, 150), z_len = 1 + n_randint(state, 4),
            nu_len = 1 + n_randint(state, 3), j, k;
        int kind = n_randint(state, 4);

        r1 = _acb_vec_init(nu_len * z_len);
        r2 = _acb_vec_init(nu_len * z_len);
        rm = _acb_vec_init(nu_len);
        rp = _acb_vec_init(nu_len);
        acb_init(nu); acb_init(z); acb_init(nu2); acb_init(z2); acb_init(t); acb_init(u);
        acb_poly_init(zp); acb_poly_init(sp);

        /* nu: up to 2^12, sometimes huge; z with Re z > 0 */
        arb_set_si(acb_realref(nu), (slong) n_randint(state, 400) - 100);
        arb_set_si(acb_imagref(nu), n_randint(state, 3) ? 0 : (slong) n_randint(state, 40) - 20);
        acb_mul_2exp_si(nu, nu, (slong) n_randint(state, 8) - 3);
        if (n_randint(state, 8) == 0)
            acb_mul_2exp_si(nu, nu, 100 + n_randint(state, 200));
        /* (sometimes near an integer: n +- 2^-e) */
        if (n_randint(state, 8) == 0)
        {
            arb_set_si(acb_realref(t), n_randint(state, 2) ? 1 : -1);
            arb_mul_2exp_si(acb_realref(t), acb_realref(t), -5 - (slong) n_randint(state, 76));
            arb_set_si(acb_realref(nu), (slong) n_randint(state, 41) - 20);
            arb_add(acb_realref(nu), acb_realref(nu), acb_realref(t), ARF_PREC_EXACT);
            arb_zero(acb_realref(t));
        }
        acb_get_mag(arb_radref(acb_realref(t)), nu);
        arb_set_ui(acb_realref(z), 1 + n_randint(state, 400));
        arb_set_si(acb_imagref(z), n_randint(state, 2) ? 0 : (slong) n_randint(state, 400) - 200);
        acb_mul_2exp_si(z, z, (slong) n_randint(state, 8) - 4);
        if (n_randint(state, 2) && mag_cmp_2exp_si(arb_radref(acb_realref(t)), 20) > 0)
        {
            /* near the turning point */
            acb_mul_2exp_si(t, nu, -6);
            acb_get_mid(u, nu);
            acb_add(z, u, z, ARF_PREC_EXACT);
            if (arb_is_nonpositive(acb_realref(z)))
                acb_neg(z, z);
        }
        mag_zero(arb_radref(acb_realref(t)));

        acb_set(nu2, nu);
        acb_set(z2, z);
        if (n_randint(state, 2))
        {
            mag_set_ui_2exp_si(arb_radref(acb_realref(nu)), 1, -(slong) n_randint(state, 2 * prec) - 4);
            mag_set_ui_2exp_si(arb_radref(acb_realref(z)), 1, -(slong) n_randint(state, 2 * prec) - 4);
            mag_set_ui_2exp_si(arb_radref(acb_imagref(z)), 1, -(slong) n_randint(state, 2 * prec) - 4);
        }

        if (kind == 0)
        {
            acb_hypgeom_bessel_j_jet(r1, nu, z, nu_len, z_len, prec);
            acb_hypgeom_bessel_j_jet(r2, nu2, z2, nu_len, z_len, prec + 40);
        }
        else if (kind == 1)
        {
            acb_hypgeom_bessel_y_jet(r1, nu, z, nu_len, z_len, prec);
            acb_hypgeom_bessel_y_jet(r2, nu2, z2, nu_len, z_len, prec + 40);
        }
        else if (kind == 2)
        {
            acb_hypgeom_bessel_i_jet(r1, nu, z, nu_len, z_len, prec);
            acb_hypgeom_bessel_i_jet(r2, nu2, z2, nu_len, z_len, prec + 40);
        }
        else
        {
            acb_hypgeom_bessel_k_jet(r1, nu, z, nu_len, z_len, prec);
            acb_hypgeom_bessel_k_jet(r2, nu2, z2, nu_len, z_len, prec + 40);
        }

        for (j = 0; j < nu_len * z_len; j++)
        {
            if (!acb_overlaps(r1 + j, r2 + j))
            {
                flint_printf("FAIL: overlap, kind %d, j = %wd, nu_len = %wd, z_len = %wd, prec = %wd\n\n",
                    kind, j, nu_len, z_len, prec);
                flint_printf("nu = "); acb_printd(nu, 20); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 20); flint_printf("\n\n");
                flint_printf("r1 = "); acb_printd(r1 + j, 20); flint_printf("\n\n");
                flint_printf("r2 = "); acb_printd(r2 + j, 20); flint_printf("\n\n");
                flint_abort();
            }
        }

        /* F(nu - 1) +- F(nu + 1) = +- (2 / z)(nu + e) F(nu), in e */
        acb_sub_ui(t, nu2, 1, prec + 400);
        acb_add_ui(u, nu2, 1, prec + 400);
        if (kind == 0)
        {
            acb_hypgeom_bessel_j_jet(rm, t, z2, nu_len, 1, prec);
            acb_hypgeom_bessel_j_jet(rp, u, z2, nu_len, 1, prec);
        }
        else if (kind == 1)
        {
            acb_hypgeom_bessel_y_jet(rm, t, z2, nu_len, 1, prec);
            acb_hypgeom_bessel_y_jet(rp, u, z2, nu_len, 1, prec);
        }
        else if (kind == 2)
        {
            acb_hypgeom_bessel_i_jet(rm, t, z2, nu_len, 1, prec);
            acb_hypgeom_bessel_i_jet(rp, u, z2, nu_len, 1, prec);
        }
        else
        {
            acb_hypgeom_bessel_k_jet(rm, t, z2, nu_len, 1, prec);
            acb_hypgeom_bessel_k_jet(rp, u, z2, nu_len, 1, prec);
        }

        for (j = 0; j < nu_len; j++)
        {
            /* lhs: rm -+ rp; rhs: (2 / z)(nu r2[j] + r2[j - 1]) */
            if (kind <= 1)
                acb_add(t, rm + j, rp + j, prec);
            else
                acb_sub(t, rm + j, rp + j, prec);
            acb_mul(u, nu2, r2 + j * z_len, prec);
            if (j > 0)
                acb_add(u, u, r2 + (j - 1) * z_len, prec);
            acb_mul_2exp_si(u, u, 1);
            acb_div(u, u, z2, prec);
            if (kind == 3)
                acb_neg(u, u);

            if (!acb_overlaps(t, u))
            {
                flint_printf("FAIL: contiguous, kind %d, j = %wd, nu_len = %wd, prec = %wd\n\n",
                    kind, j, nu_len, prec);
                flint_printf("nu = "); acb_printd(nu2, 20); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z2, 20); flint_printf("\n\n");
                flint_printf("lhs = "); acb_printd(t, 20); flint_printf("\n\n");
                flint_printf("rhs = "); acb_printd(u, 20); flint_printf("\n\n");
                flint_abort();
            }
        }

        if (kind == 0 && z_len > 1 && mag_cmp_2exp_si(arb_radref(acb_realref(nu)), 0) < 0)
        {
            acb_get_mag(arb_radref(acb_realref(t)), nu2);
            if (mag_cmp_2exp_si(arb_radref(acb_realref(t)), 30) < 0)
            {
                acb_poly_set_coeff_acb(zp, 0, z2);
                acb_poly_set_coeff_si(zp, 1, 1);
                acb_hypgeom_bessel_j_series(sp, nu2, zp, z_len, prec);

                for (k = 0; k < z_len; k++)
                {
                    acb_poly_get_coeff_acb(t, sp, k);
                    if (!acb_overlaps(t, r2 + k))
                    {
                        flint_printf("FAIL: series, k = %wd, z_len = %wd, prec = %wd\n\n", k, z_len, prec);
                        flint_printf("nu = "); acb_printd(nu2, 20); flint_printf("\n\n");
                        flint_printf("z = "); acb_printd(z2, 20); flint_printf("\n\n");
                        flint_printf("jet = "); acb_printd(r2 + k, 20); flint_printf("\n\n");
                        flint_printf("series = "); acb_printd(t, 20); flint_printf("\n\n");
                        flint_abort();
                    }
                }
            }
            mag_zero(arb_radref(acb_realref(t)));
        }

        _acb_vec_clear(r1, nu_len * z_len);
        _acb_vec_clear(r2, nu_len * z_len);
        _acb_vec_clear(rm, nu_len);
        _acb_vec_clear(rp, nu_len);
        acb_clear(nu); acb_clear(z); acb_clear(nu2); acb_clear(z2); acb_clear(t); acb_clear(u);
        acb_poly_clear(zp); acb_poly_clear(sp);
    }

    /* large orders and arguments (the saddle-point series in series
       arithmetic): the value, two precisions, the contiguous relation */
    for (iter = 0; iter < 30 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_ptr r1, r2, rm, rp;
        acb_t nu, z, t, u, v;
        slong prec = 64 + n_randint(state, 500), len = 1 + n_randint(state, 5), j;
        int kind = n_randint(state, 4);
        static const double ratios[] = { 0.3, 0.7, 1.5, 3.0 };

        r1 = _acb_vec_init(len);
        r2 = _acb_vec_init(len);
        rm = _acb_vec_init(len);
        rp = _acb_vec_init(len);
        acb_init(nu); acb_init(z); acb_init(t); acb_init(u); acb_init(v);

        acb_set_ui(nu, 8192 + n_randint(state, 1 << 20));
        if (n_randint(state, 2))
            acb_mul_2exp_si(nu, nu, -(slong) n_randint(state, 3));
        acb_set_d(z, ratios[n_randint(state, 4)] * (1.0 + 0.1 * n_randint(state, 5)));
        acb_mul(z, z, nu, 53);
        arf_set_round(arb_midref(acb_realref(z)), arb_midref(acb_realref(z)), 30, ARF_RND_DOWN);
        mag_zero(arb_radref(acb_realref(z)));
        if (n_randint(state, 3) == 0)
        {
            arb_mul_2exp_si(acb_imagref(z), acb_realref(z), -2);
            if (n_randint(state, 2))
                arb_neg(acb_imagref(z), acb_imagref(z));
        }

#define JET(r, n, w, p) \
    do { if (kind == 0) acb_hypgeom_bessel_j_jet(r, n, w, len, 1, p); \
         else if (kind == 1) acb_hypgeom_bessel_y_jet(r, n, w, len, 1, p); \
         else if (kind == 2) acb_hypgeom_bessel_i_jet(r, n, w, len, 1, p); \
         else acb_hypgeom_bessel_k_jet(r, n, w, len, 1, p); } while (0)

        /* (also the expansions at rational points, step by step or by
           binary splitting, forced at low precision) */
        _acb_hypgeom_sd_series_set_rational_mode(n_randint(state, 3));
        JET(r1, nu, z, prec);
        JET(r2, nu, z, prec + 60);
        acb_sub_ui(t, nu, 1, prec);
        JET(rm, t, z, prec);
        acb_add_ui(t, nu, 1, prec);
        JET(rp, t, z, prec);
        _acb_hypgeom_sd_series_set_rational_mode(0);

        if (kind == 0) acb_hypgeom_bessel_j(v, nu, z, prec + 30);
        else if (kind == 1) acb_hypgeom_bessel_y(v, nu, z, prec + 30);
        else if (kind == 2) acb_hypgeom_bessel_i(v, nu, z, prec + 30);
        else acb_hypgeom_bessel_k(v, nu, z, prec + 30);

        for (j = 0; j < len; j++)
        {
            if (kind <= 1)
                acb_add(t, rm + j, rp + j, prec);
            else
                acb_sub(t, rm + j, rp + j, prec);
            acb_mul(u, nu, r1 + j, prec);
            if (j > 0)
                acb_add(u, u, r1 + j - 1, prec);
            acb_mul_2exp_si(u, u, 1);
            acb_div(u, u, z, prec);
            if (kind == 3)
                acb_neg(u, u);

            if (!acb_overlaps(r1 + j, r2 + j) || !acb_overlaps(t, u)
                || (j == 0 && !acb_overlaps(r1, v))
                || (j == 0 && acb_rel_accuracy_bits(v) > prec && acb_rel_accuracy_bits(r1) < prec - 30))
            {
                flint_printf("FAIL: large, kind %d, j = %wd, len = %wd, prec = %wd\n\n", kind, j, len, prec);
                flint_printf("nu = "); acb_printd(nu, 20); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 20); flint_printf("\n\n");
                flint_printf("r1 = "); acb_printd(r1 + j, 20); flint_printf("\n\n");
                flint_printf("r2 = "); acb_printd(r2 + j, 20); flint_printf("\n\n");
                flint_printf("v = "); acb_printd(v, 20); flint_printf("\n\n");
                flint_printf("lhs = "); acb_printd(t, 20); flint_printf("\n\n");
                flint_printf("rhs = "); acb_printd(u, 20); flint_printf("\n\n");
                flint_abort();
            }
        }
#undef JET

        _acb_vec_clear(r1, len);
        _acb_vec_clear(r2, len);
        _acb_vec_clear(rm, len);
        _acb_vec_clear(rp, len);
        acb_clear(nu); acb_clear(z); acb_clear(t); acb_clear(u); acb_clear(v);
    }

    /* J, Y, K for large |z| against small |nu| (the Hankel expansion with
       the order as a series), and for small |z| (the series, with Y and
       K from J and I at -+nu, also at integer orders): the value, two
       precisions, the contiguous relation */
    for (iter = 0; iter < 30 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_ptr r1, r2, rm, rp;
        acb_t nu, z, t, u, v;
        slong prec = 32 + n_randint(state, 2000), len = 1 + n_randint(state, 5), j;
        int kind = n_randint(state, 3);

        r1 = _acb_vec_init(len);
        r2 = _acb_vec_init(len);
        rm = _acb_vec_init(len);
        rp = _acb_vec_init(len);
        acb_init(nu); acb_init(z); acb_init(t); acb_init(u); acb_init(v);

        acb_set_si(nu, (slong) n_randint(state, 161) - 80);
        acb_mul_2exp_si(nu, nu, -2);
        if (n_randint(state, 4) == 0)
            arb_set_si(acb_imagref(nu), (slong) n_randint(state, 9) - 4);
        acb_set_ui(z, 1 + n_randint(state, 1000));
        acb_mul_2exp_si(z, z, (slong) n_randint(state, 24) - 10);
        if (n_randint(state, 3) == 0)
            arb_set_si(acb_imagref(z), (slong) n_randint(state, 2001) - 1000);

#define JET(r, n, w, p) \
    do { if (kind == 0) acb_hypgeom_bessel_j_jet(r, n, w, len, 1, p); \
         else if (kind == 1) acb_hypgeom_bessel_y_jet(r, n, w, len, 1, p); \
         else acb_hypgeom_bessel_k_jet(r, n, w, len, 1, p); } while (0)

        JET(r1, nu, z, prec);
        JET(r2, nu, z, prec + 60);
        acb_sub_ui(t, nu, 1, prec);
        JET(rm, t, z, prec);
        acb_add_ui(t, nu, 1, prec);
        JET(rp, t, z, prec);
#undef JET
        if (kind == 0) acb_hypgeom_bessel_j(v, nu, z, prec + 30);
        else if (kind == 1) acb_hypgeom_bessel_y(v, nu, z, prec + 30);
        else acb_hypgeom_bessel_k(v, nu, z, prec + 30);

        for (j = 0; j < len; j++)
        {
            if (kind <= 1)
                acb_add(t, rm + j, rp + j, prec);
            else
                acb_sub(t, rm + j, rp + j, prec);
            acb_mul(u, nu, r1 + j, prec);
            if (j > 0)
                acb_add(u, u, r1 + j - 1, prec);
            acb_mul_2exp_si(u, u, 1);
            acb_div(u, u, z, prec);
            if (kind == 2)
                acb_neg(u, u);

            if (!acb_overlaps(r1 + j, r2 + j) || !acb_overlaps(t, u)
                || (j == 0 && !acb_overlaps(r1, v))
                || (acb_rel_accuracy_bits(r1 + j) < prec - 40 && acb_rel_accuracy_bits(r2 + j) > prec + 20))
            {
                flint_printf("FAIL: Hankel/series, kind %d, j = %wd, len = %wd, prec = %wd\n\n", kind, j, len, prec);
                flint_printf("nu = "); acb_printd(nu, 20); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 20); flint_printf("\n\n");
                flint_printf("r1 = "); acb_printd(r1 + j, 20); flint_printf("\n\n");
                flint_printf("r2 = "); acb_printd(r2 + j, 20); flint_printf("\n\n");
                flint_printf("v = "); acb_printd(v, 20); flint_printf("\n\n");
                flint_printf("lhs = "); acb_printd(t, 20); flint_printf("\n\n");
                flint_printf("rhs = "); acb_printd(u, 20); flint_printf("\n\n");
                flint_abort();
            }
        }

        _acb_vec_clear(r1, len);
        _acb_vec_clear(r2, len);
        _acb_vec_clear(rm, len);
        _acb_vec_clear(rp, len);
        acb_clear(nu); acb_clear(z); acb_clear(t); acb_clear(u); acb_clear(v);
    }

    /* power series in both: the contiguous relation, composition, and
       J against the constant-order code */
    for (iter = 0; iter < 100 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_poly_t nu, z, num, nup, F, Fm, Fp, y, A, B, t, u;
        acb_ptr v;
        slong prec = 32 + n_randint(state, 150), len = 1 + n_randint(state, 5), k;
        int kind = n_randint(state, 4);

        acb_poly_init(nu); acb_poly_init(z); acb_poly_init(num); acb_poly_init(nup);
        acb_poly_init(F); acb_poly_init(Fm); acb_poly_init(Fp); acb_poly_init(y);
        acb_poly_init(A); acb_poly_init(B); acb_poly_init(t); acb_poly_init(u);
        v = _acb_vec_init(len);

        /* nu(0) in [-6, 6] + small i, z(0) with Re > 0 */
        acb_poly_randtest(nu, state, 1 + n_randint(state, 4), prec, 2);
        acb_poly_randtest(z, state, 1 + n_randint(state, 4), prec, 2);
        acb_poly_fit_length(nu, 1); acb_poly_fit_length(z, 1);
        arb_set_si(acb_realref(nu->coeffs), (slong) n_randint(state, 49) - 24);
        arb_mul_2exp_si(acb_realref(nu->coeffs), acb_realref(nu->coeffs), -2);
        arb_set_si(acb_imagref(nu->coeffs), (slong) n_randint(state, 5) - 2);
        arb_mul_2exp_si(acb_imagref(nu->coeffs), acb_imagref(nu->coeffs), -2);
        arb_set_ui(acb_realref(z->coeffs), 1 + n_randint(state, 40));
        arb_mul_2exp_si(acb_realref(z->coeffs), acb_realref(z->coeffs), -2);
        arb_set_si(acb_imagref(z->coeffs), (slong) n_randint(state, 9) - 4);
        if (nu->length == 0) _acb_poly_set_length(nu, 1);
        if (z->length == 0) _acb_poly_set_length(z, 1);
        _acb_poly_normalise(nu);
        _acb_poly_normalise(z);

#define SERIES(r, n, w, l, p) \
    do { if (kind == 0) acb_hypgeom_bessel_j_series2(r, n, w, l, p); \
         else if (kind == 1) acb_hypgeom_bessel_y_series2(r, n, w, l, p); \
         else if (kind == 2) acb_hypgeom_bessel_i_series2(r, n, w, l, p); \
         else acb_hypgeom_bessel_k_series2(r, n, w, l, p); } while (0)

        SERIES(F, nu, z, len, prec);

        /* F(nu - 1) +- F(nu + 1) = +- (2 nu / z) F */
        acb_poly_add_si(num, nu, -1, prec);
        acb_poly_add_si(nup, nu, 1, prec);
        SERIES(Fm, num, z, len, prec);
        SERIES(Fp, nup, z, len, prec);
        if (kind <= 1)
            acb_poly_add(A, Fm, Fp, prec);
        else
            acb_poly_sub(A, Fm, Fp, prec);
        acb_poly_div_series(t, nu, z, len, prec);
        acb_poly_mullow(B, t, F, len, prec);
        acb_poly_scalar_mul_2exp_si(B, B, 1);
        if (kind == 3)
            acb_poly_neg(B, B);

        if (!acb_poly_overlaps(A, B))
        {
            flint_printf("FAIL: series contiguous, kind %d, len %wd, prec %wd\n\n", kind, len, prec);
            flint_printf("nu = "); acb_poly_printd(nu, 15); flint_printf("\n\n");
            flint_printf("z = "); acb_poly_printd(z, 15); flint_printf("\n\n");
            flint_printf("A = "); acb_poly_printd(A, 15); flint_printf("\n\n");
            flint_printf("B = "); acb_poly_printd(B, 15); flint_printf("\n\n");
            flint_abort();
        }

        /* F(nu(y), z(y)) = F(nu, z) o y, y(0) = 0 */
        acb_poly_randtest(y, state, 1 + n_randint(state, 4), prec, 2);
        acb_poly_set_coeff_si(y, 0, 0);
        acb_poly_compose_series(t, nu, y, len, prec);
        acb_poly_compose_series(u, z, y, len, prec);
        SERIES(A, t, u, len, prec);
        acb_poly_compose_series(B, F, y, len, prec);

        if (!acb_poly_overlaps(A, B))
        {
            flint_printf("FAIL: series composition, kind %d, len %wd, prec %wd\n\n", kind, len, prec);
            flint_printf("nu = "); acb_poly_printd(nu, 15); flint_printf("\n\n");
            flint_printf("z = "); acb_poly_printd(z, 15); flint_printf("\n\n");
            flint_printf("y = "); acb_poly_printd(y, 15); flint_printf("\n\n");
            flint_printf("A = "); acb_poly_printd(A, 15); flint_printf("\n\n");
            flint_printf("B = "); acb_poly_printd(B, 15); flint_printf("\n\n");
            flint_abort();
        }

        /* series2 with a zero order coefficient (the jet route) against
           the z-series functions (for J the generic constant-order code) */
        if (len >= 2)
        {
            acb_ptr w = _acb_vec_init(2);
            acb_set(w, nu->coeffs);
            if (kind == 0)
            {
                _acb_hypgeom_bessel_j_series2(v, w, 2, z->coeffs, z->length, len, prec);
                acb_hypgeom_bessel_j_series(A, nu->coeffs, z, len, prec);
            }
            else if (kind == 1)
            {
                _acb_hypgeom_bessel_y_series2(v, w, 2, z->coeffs, z->length, len, prec);
                acb_hypgeom_bessel_y_series(A, nu->coeffs, z, len, prec);
            }
            else if (kind == 2)
            {
                _acb_hypgeom_bessel_i_series2(v, w, 2, z->coeffs, z->length, len, prec);
                acb_hypgeom_bessel_i_series(A, nu->coeffs, z, len, prec);
            }
            else
            {
                _acb_hypgeom_bessel_k_series2(v, w, 2, z->coeffs, z->length, len, prec);
                acb_hypgeom_bessel_k_series(A, nu->coeffs, z, len, prec);
            }
            for (k = 0; k < len; k++)
            {
                acb_poly_get_coeff_acb(w + 1, A, k);
                if (!acb_overlaps(v + k, w + 1))
                {
                    flint_printf("FAIL: series routes, kind %d, k = %wd, len %wd, prec %wd\n\n", kind, k, len, prec);
                    flint_printf("nu = "); acb_poly_printd(nu, 15); flint_printf("\n\n");
                    flint_printf("z = "); acb_poly_printd(z, 15); flint_printf("\n\n");
                    flint_abort();
                }
            }
            _acb_vec_clear(w, 2);
        }
#undef SERIES

        acb_poly_clear(nu); acb_poly_clear(z); acb_poly_clear(num); acb_poly_clear(nup);
        acb_poly_clear(F); acb_poly_clear(Fm); acb_poly_clear(Fp); acb_poly_clear(y);
        acb_poly_clear(A); acb_poly_clear(B); acb_poly_clear(t); acb_poly_clear(u);
        _acb_vec_clear(v, len);
    }

    /* near the turning point (cubic pieces in series arithmetic in the
       order, sd_cubic.c): against the DFT of the values */
    for (iter = 0; iter < 6 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t nu, z;
        acb_ptr A, B;
        mag_t R;
        band_param p;
        slong len, prec, k;
        double nd, d;
        int kind;

        acb_init(nu); acb_init(z);
        mag_init(R);
        len = 1 + n_randint(state, 5);
        prec = 64 + n_randint(state, 400);
        kind = n_randint(state, 2);
        A = _acb_vec_init(len);
        B = _acb_vec_init(len);

        nd = ldexp(1.0 + n_randint(state, 1000) / 1000.0, 13 + n_randint(state, 28));
        d = (n_randint(state, 1200) / 100.0 - 6.0) * cbrt(nd);
        acb_set_d(nu, floor(nd) + 0.25 * n_randint(state, 4));
        acb_set_d(z, nd + d);

        if (kind == 0)
            acb_hypgeom_bessel_j_jet(A, nu, z, len, 1, prec);
        else
            acb_hypgeom_bessel_y_jet(A, nu, z, len, 1, prec);

        p.kind = kind;
        p.z = z;
        mag_set_d(R, 0.25 * cbrt(nd));
        if (_acb_hypgeom_jet_dft(B, band_eval, band_bound, &p, nu, R, len, prec + 20))
        {
            for (k = 0; k < len; k++)
            {
                if (!acb_overlaps(A + k, B + k))
                {
                    flint_printf("FAIL: turning point\n");
                    flint_printf("kind = %d, len = %wd, prec = %wd, k = %wd\n", kind, len, prec, k);
                    flint_printf("nu = "); acb_printd(nu, 20); flint_printf("\n");
                    flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                    acb_printd(A + k, 20); flint_printf("\n");
                    acb_printd(B + k, 20); flint_printf("\n");
                    flint_abort();
                }
            }
        }

        _acb_vec_clear(A, len);
        _acb_vec_clear(B, len);
        acb_clear(nu); acb_clear(z);
        mag_clear(R);
    }

    /* Y and K for an order large against the argument (the finite sums
       by the reflection formula): against the DFT of the values */
    for (iter = 0; iter < 30 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t nu, z;
        acb_ptr A, B;
        mag_t R;
        band_param p;
        slong len, prec, k;
        double nr, ni, za, th;
        static const double fracs[6] = { 0.0, 0.5, 0.25, 0.0625, 0.9375, 0.001 };

        acb_init(nu); acb_init(z);
        mag_init(R);
        len = 1 + n_randint(state, 5);
        prec = 32 + n_randint(state, 600);
        p.kind = n_randint(state, 2) ? ACB_HYPGEOM_KIND_BESSEL_Y : ACB_HYPGEOM_KIND_BESSEL_K;
        A = _acb_vec_init(len);
        B = _acb_vec_init(len);

        nr = ldexp(1.0 + n_randint(state, 1000) / 1000.0, 4 + n_randint(state, 16));
        ni = n_randint(state, 3) ? 0.0 : nr * 0.05 * (n_randint(state, 100) / 50.0 - 1.0);
        acb_set_d_d(nu, floor(nr) + fracs[n_randint(state, 6)], ni);
        za = 0.5 * sqrt(nr) * (n_randint(state, 100) / 100.0) + 0.01;
        th = n_randint(state, 2) ? 0.0 : (n_randint(state, 100) / 100.0 - 0.5) * 3.0;
        /* (real data up to z = 0.85 nu: all the terms of the finite sum) */
        if (n_randint(state, 2))
        {
            za = 0.85 * nr * (n_randint(state, 100) / 100.0) + 0.01;
            th = 0.0;
            ni = 0.0;
            acb_set_d(nu, floor(nr) + fracs[n_randint(state, 6)]);
        }
        acb_set_d_d(z, za * cos(th), za * sin(th));
        p.z = z;

        if (p.kind == ACB_HYPGEOM_KIND_BESSEL_Y)
            acb_hypgeom_bessel_y_jet(A, nu, z, len, 1, prec);
        else
            acb_hypgeom_bessel_k_jet(A, nu, z, len, 1, prec);

        mag_set_d(R, 0.0625);
        if (_acb_hypgeom_jet_dft(B, any_eval, any_bound, &p, nu, R, len, prec + 20))
        {
            for (k = 0; k < len; k++)
            {
                if (!acb_overlaps(A + k, B + k) || acb_rel_accuracy_bits(A + k) < prec - 30)
                {
                    flint_printf("FAIL: large order, small argument\n");
                    flint_printf("kind = %d, len = %wd, prec = %wd, k = %wd\n", p.kind, len, prec, k);
                    flint_printf("nu = "); acb_printd(nu, 20); flint_printf("\n");
                    flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                    acb_printd(A + k, 20); flint_printf("\n");
                    acb_printd(B + k, 20); flint_printf("\n");
                    flint_abort();
                }
            }
        }

        _acb_vec_clear(A, len);
        _acb_vec_clear(B, len);
        acb_clear(nu); acb_clear(z);
        mag_clear(R);
    }

    /* the integration jets with the pieces without a series by the
       quadrature in series arithmetic: against the DFT of the values */
    for (iter = 0; iter < 20 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t nu, z;
        acb_ptr A, B;
        mag_t R;
        band_param p;
        slong len, prec, k;
        double nd, ni, zr, zi;
        static const int kinds[4] = { ACB_HYPGEOM_KIND_BESSEL_J, ACB_HYPGEOM_KIND_BESSEL_Y,
            ACB_HYPGEOM_KIND_BESSEL_I, ACB_HYPGEOM_KIND_BESSEL_K };

        acb_init(nu); acb_init(z);
        mag_init(R);
        len = 1 + n_randint(state, 5);
        prec = 32 + n_randint(state, 400);
        p.kind = kinds[n_randint(state, 4)];
        A = _acb_vec_init(len);
        B = _acb_vec_init(len);

        nd = ldexp(1.0 + n_randint(state, 1000) / 1000.0, 3 + n_randint(state, n_randint(state, 2) ? 20 : 60));
        ni = n_randint(state, 3) ? 0.0 : nd * (n_randint(state, 100) / 100.0 - 0.5) * 0.3;
        zr = nd * (0.2 + n_randint(state, 300) / 100.0);
        zi = n_randint(state, 2) ? 0.0 : zr * (n_randint(state, 200) / 100.0 - 1.0);
        acb_set_d_d(nu, floor(nd) + 0.25 * n_randint(state, 4), ni);
        acb_set_d_d(z, zr, zi);
        p.z = z;

        if (_acb_hypgeom_bessel_integration_jet_quad(A, p.kind, nu, z, len, prec, 1))
        {
            mag_set_d(R, 0.0625);
            if (_acb_hypgeom_jet_dft(B, any_eval, any_bound, &p, nu, R, len, prec + 20))
            {
                for (k = 0; k < len; k++)
                {
                    if (!acb_overlaps(A + k, B + k))
                    {
                        flint_printf("FAIL: integration jet with quadrature\n");
                        flint_printf("kind = %d, len = %wd, prec = %wd, k = %wd\n", p.kind, len, prec, k);
                        flint_printf("nu = "); acb_printd(nu, 20); flint_printf("\n");
                        flint_printf("z = "); acb_printd(z, 20); flint_printf("\n");
                        acb_printd(A + k, 20); flint_printf("\n");
                        acb_printd(B + k, 20); flint_printf("\n");
                        flint_abort();
                    }
                }
            }
        }

        _acb_vec_clear(A, len);
        _acb_vec_clear(B, len);
        acb_clear(nu); acb_clear(z);
        mag_clear(R);
    }

    TEST_FUNCTION_END(state);
}
