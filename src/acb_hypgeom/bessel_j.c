/*
    Copyright (C) 2014-2015, 2025 Fredrik Johansson
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Fable 5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/*
Bound |J^{(d)}_nu(z)|, or |J_nu(z)| itself with d = 0.
*/
void
acb_hypgeom_bessel_j_deriv_bound(mag_t res, const acb_t nu, const acb_t z, ulong d)
{
    if (!acb_is_int(nu))
    {
        /* Not implemented here: acb_hypgeom_bessel_j evaluates at the
           midpoint of z with a derivative bound obtained from the
           differential equation, or integrates on the input balls.
           For higher derivatives we could use
                |J^{(d)}_n(z)| <= max(|J_{n-d}(z)|, ..., |J_{n+d}(z)|). */
        mag_inf(res);
        return;
    }

    mag_t bound, t, u, x, y, zlow;

    mag_init(bound);
    mag_init(t);
    mag_init(u);
    mag_init(x);
    mag_init(y);
    mag_init(zlow);

    arb_get_mag(x, acb_realref(z));
    arb_get_mag(y, acb_imagref(z));
    acb_get_mag_lower(zlow, z);

    /* |J^{(d)}_n(x)| <= exp(|im(z)|). */
    mag_exp(bound, y);

    /* |n| is something reasonable, do something less generic */
    if (arf_cmpabs_2exp_si(arb_midref(acb_realref(nu)), 30) < 0)
    {
        slong n;

        n = arf_get_si(arb_midref(acb_realref(nu)), ARF_RND_DOWN);
        n = FLINT_ABS(n);

        /*
        Small |z| bound.
        [DLMF 10.14.4] For real n >= -0.5, complex z:

            |J_n(z)| <= (|z/2|^n / n!) exp(|im(z)|)

        Analogously for d = 1:

            |J'_0(z)| <= (|z|/2) exp(|im(z)|)
            |J'_1(z)| <= (1/2) exp(|im(z)|)
            |J'_n(z)| <= (|z|^(n-1) / (2^n * (n-1)!)) exp(|im(z)|)

        TODO: generalize to higher derivatives.
        */
        if (d == 0)
        {
            mag_hypot(t, x, y);
            mag_mul_2exp_si(t, t, -1);
            mag_pow_ui(t, t, n);
            mag_rfac_ui(u, n);
            mag_mul(t, t, u);
            if (mag_cmp_2exp_si(t, 0) < 0)
                mag_mul(bound, bound, t);
        }
        else if (d == 1)
        {
            if (n == 1)
            {
                mag_mul_2exp_si(bound, bound, -1);
            }
            else
            {
                mag_hypot(t, x, y);

                if (n == 0)
                    mag_mul_2exp_si(t, t, -1);
                else
                {
                    mag_pow_ui(t, t, n - 1);
                    mag_mul_2exp_si(t, t, -n);
                    mag_rfac_ui(u, n - 1);
                    mag_mul(t, t, u);
                }

                if (mag_cmp_2exp_si(t, 0) < 0)
                    mag_mul(bound, bound, t);
            }
        }

        /*
        For integer n,

            |J^{(d)}_n(z)| <= C_{d,n} * cosh(im(z)) / sqrt(2/(pi |z|))

        for some C_{d,n} >= 1.

        Proving tight explicit bounds for C_{d,n} is an open problem:
        https://mathoverflow.net/questions/485404

        However, we can brute force some reasonable bounds for small n, d
        which are most commonly needed. TODO: extend this table.
        */
        if (n <= 16 && d <= 16)
        {
            /* sqrt(2/pi) + 0.0001 */
            double Csq2pi = 0.798;

            static const float Cbound[] = {
                1.077,   /* n = 0 */
                1.035,   /* n = 1 */
                1.089,   /* n = 2 */
                1.131,   /* n = 3 */
                1.167,   /* n = 4 */
                1.197,   /* n = 5 */
                1.223,   /* n = 6 */
                1.247,   /* n = 7 */
                1.269,   /* n = 8 */
                1.288,   /* n = 9 */
                1.306,   /* n = 10 */
                1.323,   /* n = 11 */
                1.339,   /* n = 12 */
                1.354,   /* n = 13 */
                1.368,   /* n = 14 */
                1.382,   /* n = 15 */
                1.394,   /* n = 16 */
            };

            if (d == 0)
                Csq2pi *= Cbound[n];
            else if (n == 0 && d == 1)
                Csq2pi *= Cbound[1];

            mag_rsqrt(t, zlow);
            mag_set_d(u, Csq2pi);
            mag_mul(t, t, u);
            mag_cosh(u, y);
            mag_mul(t, t, u);
            mag_min(bound, bound, t);
        }
        else if (mag_is_zero(y))
        {
            /* Landau: |J^{(d)}_n(x)| <= 0.786 |x|^(-1/3) */
            mag_inv(t, zlow);
            mag_root(t, t, 3);
            mag_mul_ui(t, t, 13186892);
            mag_mul_2exp_si(t, t, -24);
            mag_min(bound, bound, t);
        }

        /* Landau:
            |J_n(x)| <= 0.675 |n|^(-1/3)
            |J^{(d)}_n(x)| <= 0.675 max(0, |n|-d)^(-1/3)
        */
        if (mag_is_zero(y) && d < (ulong) n)
        {
            mag_set_ui_lower(t, n - d);
            mag_inv(t, t);
            mag_root(t, t, 3);
            mag_mul_ui(t, t, 11324621);
            mag_mul_2exp_si(t, t, -24);
            mag_min(bound, bound, t);
        }
    }

    mag_set(res, bound);

    mag_clear(bound);
    mag_clear(t);
    mag_clear(u);
    mag_clear(x);
    mag_clear(y);
    mag_clear(zlow);
}

static int
_acb_hypgeom_bessel_j_is_real(const acb_t nu, const acb_t z)
{
    if (acb_is_int(nu))
    {
        if (arb_is_zero(acb_imagref(z)))
            return 1;
        if (arb_is_zero(acb_realref(z)))
            return arf_is_int_2exp_si(arb_midref(acb_realref(nu)), 1);
    }

    return 0;
}

static int
_acb_hypgeom_bessel_j_is_imag(const acb_t nu, const acb_t z)
{
    if (acb_is_int(nu) && arb_is_zero(acb_realref(z)))
        return !arf_is_int_2exp_si(arb_midref(acb_realref(nu)), 1);
    else
        return 0;
}

/* Bound propagated error for |J_n(z)| when evaluating at mid(z). */
static void
_acb_hypgeom_bessel_j_prop_error(mag_t re, mag_t im, const acb_t nu, const acb_t z)
{
    mag_t err, rad;

    mag_init(err);
    mag_init(rad);

    acb_hypgeom_bessel_j_deriv_bound(err, nu, z, 1);

    if (!mag_is_finite(err))
    {
        mag_inf(re);
        mag_inf(im);
    }
    else
    {
        mag_hypot(rad, arb_radref(acb_realref(z)), arb_radref(acb_imagref(z)));
        mag_mul(err, err, rad);

        if (_acb_hypgeom_bessel_j_is_real(nu, z))
        {
            mag_set(re, err);
            mag_zero(im);
        }
        else if (_acb_hypgeom_bessel_j_is_imag(nu, z))
        {
            mag_zero(re);
            mag_set(im, err);
        }
        else
        {
            mag_set(re, err);
            mag_set(im, err);
        }
    }

    mag_clear(err);
    mag_clear(rad);
}

/* assumes no aliasing */
/* (+/- iz)^(-1/2-v) * z^v * exp(+/- iz) */
static void
acb_hypgeom_bessel_j_asymp_prefactors_fallback(acb_t Ap, acb_t Am, acb_t C,
    const acb_t nu, const acb_t z, slong prec)
{
    acb_t t, u, v;

    acb_init(t);
    acb_init(u);
    acb_init(v);

    /* v = -1/2-nu */
    acb_one(v);
    acb_mul_2exp_si(v, v, -1);
    acb_add(v, v, nu, prec);
    acb_neg(v, v);

    acb_mul_onei(t, z);  /* t = iz */
    acb_neg(u, t);       /* u = -iz */

    /* Ap, Am = (+/- iz)^(-1/2-nu) */
    acb_pow(Ap, t, v, prec);
    acb_pow(Am, u, v, prec);

    /* Ap, Am *= exp(+/- iz) */
    acb_exp_invexp(u, v, t, _acb_hypgeom_exp_prec(acb_imagref(z), prec));
    acb_mul(Ap, Ap, u, prec);
    acb_mul(Am, Am, v, prec);

    /* z^nu */
    acb_pow(t, z, nu, prec);
    acb_mul(Ap, Ap, t, prec);
    acb_mul(Am, Am, t, prec);

    /* (2 pi)^(-1/2) */
    acb_const_pi(C, prec);
    acb_mul_2exp_si(C, C, 1);
    acb_rsqrt(C, C, prec);

    acb_clear(t);
    acb_clear(u);
    acb_clear(v);
}

/* max(0, e) with |x| < 2^e (WORD_MAX / 4 if not finite or huge) */
static slong
_bessel_abs_exp(const acb_t x)
{
    mag_t m;
    slong e;

    mag_init(m);
    acb_get_mag(m, x);
    if (mag_cmp_2exp_si(m, 0) <= 0)
        e = 0;
    else if (mag_is_inf(m) || mag_cmp_2exp_si(m, WORD_MAX / 8) >= 0)
        e = WORD_MAX / 4;
    else
        e = MAG_EXP(m);
    mag_clear(m);
    return e;
}

/* Which branch of Log(+-iz) relative to Log(z): z^nu (iz)^(-nu) =
   exp(pi i nu (-1/2 + 2 e1)) and z^nu (-iz)^(-nu) = exp(pi i nu (1/2 - 2 e2))
   with e1 = [arg(z) > pi/2] and e2 = [arg(z) <= -pi/2]; returns 0 if
   undecided for the ball z. */
static int
_bessel_asymp_branches(int * e1, int * e2, const acb_t z)
{
    const arb_struct * x = acb_realref(z);
    const arb_struct * y = acb_imagref(z);

    if (arb_is_negative(x) && arb_is_nonnegative(y))
        *e1 = 1;
    else if (arb_is_nonnegative(x) || arb_is_negative(y))
        *e1 = 0;
    else
        return 0;

    if (arb_is_nonpositive(x) && arb_is_negative(y))
        *e2 = 1;
    else if (arb_is_positive(x) || arb_is_nonnegative(y))
        *e2 = 0;
    else
        return 0;

    return 1;
}

static void
acb_hypgeom_bessel_j_asymp_prefactors(acb_t Ap, acb_t Am, acb_t C,
    const acb_t nu, const acb_t z, slong prec)
{
    acb_t t, u, v;
    int e1, e2;

    if (arb_is_positive(acb_realref(z))
        && _bessel_abs_exp(z) < 16 * prec + 4096
        && _bessel_abs_exp(nu) < 16 * prec + 4096)
    {
        slong wp;

        acb_init(t);
        acb_init(u);

        /* -(2nu+1)/4 * pi + z, to the working precision after the binary
           point (the bits of |z| and |nu| cancel in the exponential) */
        wp = prec + 16 + _bessel_abs_exp(z) + _bessel_abs_exp(nu);
        acb_mul_2exp_si(t, nu, 1);
        acb_add_ui(t, t, 1, wp);
        acb_mul_2exp_si(t, t, -2);
        acb_neg(t, t);
        acb_const_pi(u, wp);
        acb_mul(t, t, u, wp);
        acb_add(t, t, z, wp);
        acb_mul_onei(t, t);
        acb_exp_invexp(Ap, Am, t, _acb_hypgeom_exp_prec(acb_imagref(z), prec));

        /* (2 pi z)^(-1/2) */
        acb_const_pi(C, prec);
        acb_mul_2exp_si(C, C, 1);
        acb_mul(C, C, z, prec);
        acb_rsqrt(C, C, prec);

        acb_clear(t);
        acb_clear(u);
        return;
    }

    if (!_bessel_asymp_branches(&e1, &e2, z))
    {
        acb_hypgeom_bessel_j_asymp_prefactors_fallback(Ap, Am, C, nu, z, prec);
        return;
    }

    /* The phases separately, with the exact reduction of nu and of z
       (z - (2 nu + 1) pi / 4 at the working precision loses the bits of
       |z| and |nu|): Ap = (iz)^(-1/2) exp(iz) exp(pi i nu (-1/2 + 2 e1)),
       Am = (-iz)^(-1/2) exp(-iz) exp(pi i nu (1/2 - 2 e2)); for
       Re(z) > 0 (e1 = e2 = 0) this is exp(+-i(z - (2 nu + 1) pi / 4))
       (2 pi z)^(-1/2) (2 pi)^(1/2). */
    acb_init(t);
    acb_init(u);
    acb_init(v);

    acb_mul_onei(t, z);
    acb_exp_invexp(Ap, Am, t, _acb_hypgeom_exp_prec(acb_imagref(z), prec));

    /* u = nu / 2; 3u exactly for exact nu */
    acb_mul_2exp_si(u, nu, -1);
    if (e1)
    {
        acb_mul_2exp_si(v, u, 1);
        acb_add(v, v, u, FLINT_MAX(prec, acb_bits(u) + 8));
    }
    else
        acb_neg(v, u);
    acb_exp_pi_i(v, v, prec);
    acb_mul(Ap, Ap, v, prec);

    if (e2)
    {
        acb_mul_2exp_si(v, u, 1);
        acb_add(v, v, u, FLINT_MAX(prec, acb_bits(u) + 8));
        acb_neg(v, v);
    }
    else
        acb_set(v, u);
    acb_exp_pi_i(v, v, prec);
    acb_mul(Am, Am, v, prec);

    acb_rsqrt(v, t, prec);
    acb_mul(Ap, Ap, v, prec);
    acb_neg(t, t);
    acb_rsqrt(v, t, prec);
    acb_mul(Am, Am, v, prec);

    /* (2 pi)^(-1/2) */
    acb_const_pi(C, prec);
    acb_mul_2exp_si(C, C, 1);
    acb_rsqrt(C, C, prec);

    acb_clear(t);
    acb_clear(u);
    acb_clear(v);
}

void
acb_hypgeom_bessel_j_asymp(acb_t res, const acb_t nu, const acb_t z, slong prec)
{
    acb_t A1, A2, C, U1, U2, s, t, u;
    int is_real, is_imag;

    /* zero at -inf and +inf when nu is finite */
    if (acb_is_finite(nu) && !acb_is_finite(z) &&
        acb_is_real(z) && !acb_contains_zero(z))
    {
        acb_zero(res);
        return;
    }

    acb_init(A1);
    acb_init(A2);
    acb_init(C);
    acb_init(U1);
    acb_init(U2);
    acb_init(s);
    acb_init(t);
    acb_init(u);

    is_imag = 0;
    is_real = acb_is_real(nu) && acb_is_real(z)
        && (acb_is_int(nu) || arb_is_positive(acb_realref(z)));

    if (!is_real && arb_is_zero(acb_realref(z)) && acb_is_int(nu))
    {
        acb_mul_2exp_si(t, nu, -1);

        if (acb_is_int(t))
            is_real = 1;
        else
            is_imag = 1;
    }

    acb_hypgeom_bessel_j_asymp_prefactors(A1, A2, C, nu, z, prec);

    /* todo: if Ap ~ 2^a and Am = 2^b and U1 ~ U2 ~ 1, change precision? */

    if (!acb_is_finite(A1) || !acb_is_finite(A2) || !acb_is_finite(C))
    {
        acb_indeterminate(res);
    }
    else
    {
        /* s = 1/2 + nu */
        acb_one(s);
        acb_mul_2exp_si(s, s, -1);
        acb_add(s, s, nu, prec);

        /* t = 1 + 2 nu */
        acb_mul_2exp_si(t, nu, 1);
        acb_add_ui(t, t, 1, prec);

        acb_mul_onei(u, z);
        acb_mul_2exp_si(u, u, 1);

        /* (for real nu and z > 0, the two terms are complex conjugates:
           one expansion) */
        if (acb_is_real(nu) && acb_is_real(z) && arb_is_positive(acb_realref(z)))
        {
            acb_neg(u, u);
            acb_hypgeom_u_asymp(U1, s, t, u, -1, prec);
            acb_mul(res, A1, U1, prec);
            arb_mul_2exp_si(acb_realref(res), acb_realref(res), 1);
            arb_zero(acb_imagref(res));
            acb_mul(res, res, C, prec);
        }
        else
        {
            acb_hypgeom_u_asymp(U2, s, t, u, -1, prec);
            acb_neg(u, u);
            acb_hypgeom_u_asymp(U1, s, t, u, -1, prec);

            acb_mul(res, A1, U1, prec);
            acb_addmul(res, A2, U2, prec);
            acb_mul(res, res, C, prec);
        }

        if (is_real)
            arb_zero(acb_imagref(res));
        if (is_imag)
            arb_zero(acb_realref(res));
    }

    acb_clear(A1);
    acb_clear(A2);
    acb_clear(C);
    acb_clear(U1);
    acb_clear(U2);
    acb_clear(s);
    acb_clear(t);
    acb_clear(u);
}

/* about log2 |x| (a large negative value for zero) */
static slong
_exp_est(const arf_t x)
{
    if (arf_is_zero(x) || !arf_is_finite(x))
        return -(WORD(1) << 24);
    return arf_abs_bound_lt_2exp_si(x);
}

slong
_acb_hypgeom_large_order_extra_bits(const acb_t nu, const acb_t z)
{
    slong en, ez;
    double lz;

    en = FLINT_MAX(_exp_est(arb_midref(acb_realref(nu))),
                   _exp_est(arb_midref(acb_imagref(nu))));
    if (en < 4)
        return 0;
    en = FLINT_MIN(en, WORD(1) << 24);

    ez = FLINT_MAX(_exp_est(arb_midref(acb_realref(z))),
                   _exp_est(arb_midref(acb_imagref(z))));
    ez = FLINT_MAX(FLINT_MIN(ez, WORD(1) << 24), -(WORD(1) << 24));

    /* |log z| + log |nu| + 4, in units of ln 2 (at most 2^25 + 6) */
    lz = FLINT_ABS(ez) + en + 6.0;
    return en + 1 + (slong) ceil(log2(lz)) + 4;
}

/* rgamma(t, 1 + nu) at wp bits, from or into the cache rg (see impl.h):
   for nu = -nu_0 with 1/Gamma(1 + nu_0) cached, by 1/Gamma(1 - nu_0) =
   sin(pi nu_0) / (pi nu_0 / Gamma(1 + nu_0)) (the Stirling series at a
   complex order costs about as much as the sum of the series: Y_nu(z),
   nu ~ 2^18 (11 + 3i) / 8, z ~ nu + 2 nu^(1/3), at 10^5 bits took two) */
static void
_bessel_rgamma1(acb_t t, const acb_t b0, const acb_t nu, slong wp, _acb_hypgeom_bessel_rg_struct * rg)
{
    if (rg != NULL && rg->wp >= wp && acb_is_exact(nu) && !acb_is_zero(nu))
    {
        acb_t u;
        acb_init(u);
        acb_neg(u, nu);
        if (acb_equal(u, &rg->nu))
        {
            /* sin(pi nu_0) / (pi nu_0 rg) */
            acb_sin_pi(t, u, wp);
            acb_const_pi(u, wp);
            acb_mul(u, u, &rg->nu, wp);
            acb_mul(u, u, &rg->rg, wp);
            acb_div(t, t, u, wp);
            acb_clear(u);
            return;
        }
        acb_clear(u);
    }

    acb_rgamma(t, b0, wp);

    if (rg != NULL && acb_is_exact(nu) && wp > rg->wp)
    {
        acb_set(&rg->nu, nu);
        acb_set(&rg->rg, t);
        rg->wp = wp;
    }
}

static void
_acb_hypgeom_bessel_j_0f1_rg(acb_t res, const acb_t nu, const acb_t z, slong prec, slong prec2,
    _acb_hypgeom_bessel_rg_struct * rg);

static void
_acb_hypgeom_bessel_j_0f1(acb_t res, const acb_t nu, const acb_t z, slong prec, slong prec2)
{
    _acb_hypgeom_bessel_j_0f1_rg(res, nu, z, prec, prec2, NULL);
}

static void
_acb_hypgeom_bessel_j_0f1_rg(acb_t res, const acb_t nu, const acb_t z, slong prec, slong prec2,
    _acb_hypgeom_bessel_rg_struct * rg)
{
    acb_struct b[2];
    acb_t w, c, t;

    if (acb_is_int(nu) && arb_is_negative(acb_realref(nu)))
    {
        acb_init(t);
        acb_neg(t, nu);

        _acb_hypgeom_bessel_j_0f1(res, t, z, prec, prec2);

        acb_mul_2exp_si(t, t, -1);
        if (!acb_is_int(t))
            acb_neg(res, res);

        acb_clear(t);
        return;
    }

    acb_init(b + 0);
    acb_init(b + 1);
    acb_init(w);
    acb_init(c);
    acb_init(t);

    acb_one(b + 1);

    /* (z/2)^nu / gamma(nu+1), with guard bits for large |nu| */
    {
        slong wp = _BESSEL_ORDER_WP(prec, nu, z);

        /* (nu + 1 exactly for exact nu: near a pole of Gamma, nu ~ -n
           (1 + 2^-128) at 128 bits, the rounding of nu + 1 lost the bits
           of the distance to the pole) */
        acb_add_ui(b + 0, nu, 1, FLINT_MAX(wp, acb_bits(nu) + 2));
        acb_mul_2exp_si(c, z, -1);
        acb_pow(c, c, nu, wp);
        _bessel_rgamma1(t, b + 0, nu, wp, rg);
        acb_mul(c, t, c, prec);
        acb_add_ui(b + 0, nu, 1, FLINT_MAX(FLINT_MAX(prec2, wp), acb_bits(nu) + 2));
    }

    /* -z^2/4 */
    acb_mul(w, z, z, prec2);
    acb_mul_2exp_si(w, w, -2);
    acb_neg(w, w);

    acb_hypgeom_pfq_direct(t, NULL, 0, b, 2, w, -1, prec2);

    acb_mul(res, t, c, prec);

    acb_clear(b + 0);
    acb_clear(b + 1);
    acb_clear(w);
    acb_clear(c);
    acb_clear(t);
}

void
acb_hypgeom_bessel_j_0f1(acb_t res, const acb_t nu, const acb_t z, slong prec)
{
    _acb_hypgeom_bessel_j_0f1(res, nu, z, prec, prec);
}

/* Re log Gamma(x + iy), approximately (to a few units for |x + iy| >= 10
   by the leading terms of Stirling's formula, after shifting the
   argument up for small |x + iy|; for estimates only) */
static double
_re_lgamma_approx(double x, double y)
{
    double r = 0.0;

    if (y == 0.0 && x > 0.0)
        return lgamma(x);

    while (hypot(x, y) < 10.0)
    {
        r -= 0.5 * log(x * x + y * y);
        x += 1.0;
    }

    /* Re((w - 1/2) log w - w) + log(2 pi)/2 */
    return r + (x - 0.5) * 0.5 * log(x * x + y * y) - y * atan2(y, x) - x
        + 0.9189385332046727;
}

static void
acb_hypgeom_bessel_j_transition(acb_t res, const acb_t nu, const acb_t z, slong prec,
    _acb_hypgeom_bessel_rg_struct * rg)
{
    slong prec2;
    double a, b, zz;
    slong cancellation;

    /* All terms are positive, so no cancellation */
    if (arb_is_zero(acb_realref(z)) && (acb_is_int(nu) || (acb_is_real(nu) && arb_is_positive(acb_realref(nu)))))
    {
        acb_hypgeom_bessel_j_0f1(res, nu, z, prec);
        return;
    }

    a = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_DOWN);
    b = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_DOWN);
    zz = sqrt(a * a + b * b);

    /* If nu > |z|^2/4, there is no significant cancellation. */
    if (acb_is_real(nu) && arf_cmpabs_2exp_si(arb_midref(acb_realref(nu)), 20) < 64)
    {
        double nn;
        nn = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_DOWN);

        if (nn > zz * zz * 0.25)
        {
            acb_hypgeom_bessel_j_0f1(res, nu, z, prec);
            return;
        }
    }

    /* Estimate cancellation as (|x|-im(|x|)) * (1/log(2)) bits, and
       for large nu, as the growth of the terms (z^2/4)^k / (k! (nu+1)_k)
       of the 0F1 series up to their peak (a few bits extra for the
       oscillation) */
    cancellation = (zz - fabs(b)) * 1.44269504088896;
    {
        double nr = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_DOWN);
        double ni = arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_DOWN);
        double nn = hypot(nr, ni);
        /* (kp in a form without cancellation for |nu| >> |z|) */
        double kp = 0.5 * zz * zz / (sqrt(nn * nn + zz * zz) + nn), growth = 0.0, r, sum = 0.0;
        slong k, kmax;

        /* the peak: beyond the near-pole of (nu+1)_k for negative Re nu
           (where the terms grow again, to a size that matters only if
           |z| is not small compared to |nu|) */
        int pole = (nr < 0.0 && zz > -0.5 * nr);
        double kmaxd = kp + 2.0 + (pole ? 2.0 * (-nr) : 0.0);

        /* (also for |nu| or |z| beyond 10^15, and kp < 1, where the
           terms decrease from the first: Y_nu(z) by J_-nu for nu ~ 2^100,
           z ~ 2^40 of full length otherwise ran at 5 prec, 4.2 s at 10^5
           bits; and from the closed form of the growth for a peak beyond
           20000 terms: J_nu(z) for nu ~ 2^60, z ~ 2^40 otherwise ran at
           4 prec + 600 bits, which had taken minutes at 2 10^5 bits) */
        if (nn < 1e300 && zz < 1e300 && nn >= 2.0
            && (kmaxd < 20000.0 || (!pole && kmaxd < 1e15)))
        {
            double lnu, anu, first;

            if (kmaxd < 20000.0)
            {
                kmax = (slong) kmaxd;
                for (k = 0; k < kmax; k++)
                {
                    r = log(0.25 * zz * zz) - log((k + 1.0) * hypot(nr + 1.0 + k, ni));
                    sum += r;
                    growth = FLINT_MAX(growth, sum);
                }
            }
            else
            {
                /* the terms grow up to about kp: log of the term there
                   relative to the first, sum_(k<K) log(|z|^2/4 /
                   ((k+1) |nu+1+k|)), at the integers around kp */
                double K, g;
                for (K = floor(kp); K <= floor(kp) + 1.0; K += 1.0)
                {
                    g = K * log(0.25 * zz * zz) - lgamma(K + 1.0)
                        - (_re_lgamma_approx(nr + 1.0 + K, ni) - _re_lgamma_approx(nr + 1.0, ni));
                    growth = FLINT_MAX(growth, g);
                }
            }

            /* the peak term relative to the function: the sum of the
               series is J / [(z/2)^nu / Gamma(nu+1)], where (for
               Re nu >= 0) |J| is about e^{|Im z|} in the oscillatory
               region and e^{Re xi} beyond the turning point, with the
               exponent xi of the Debye approximation (there the
               alternating series loses twice the growth of its
               terms); otherwise |J| is about the first term.
               log |Gamma(nu+1)| by Stirling's formula */
            lnu = log(nn);
            anu = atan2(ni, nr);
            first = nr * log(0.5 * zz) - ni * atan2(b, a)
                - ((nr + 0.5) * lnu - ni * anu - nr) - 0.9189385332;
            if (nr >= 0.0)
            {
                double lj = fabs(b);
                if (nn > zz)
                    lj = fmin(lj, _acb_hypgeom_bessel_debye_re(nr, ni, a, b));
                growth += FLINT_MAX(first - lj, 0.0);
            }
            /* (with a margin of one percent: the estimate is of leading order) */
            growth = growth * 1.457 + 10.0;

            /* (real z and real nu with nu + 1 + k < 0 up to beyond the
               peak: the terms (-z^2/4)^k / (k! (nu+1)_k) are all
               positive, nothing cancels; J_-nu for nu ~ 2^60, z ~ 2^40
               in Y otherwise ran at 3.5 prec) */
            if (b == 0.0 && ni == 0.0 && nr + 1.0 + kmaxd < 0.0)
                growth = 10.0;

            cancellation = FLINT_MIN(cancellation, growth);
        }
    }
    cancellation = FLINT_MIN(cancellation, 4 * prec);
    cancellation = FLINT_MAX(cancellation, 0);

    prec2 = prec + 5 + cancellation;

    if (acb_is_exact(nu) && acb_is_exact(z))
    {
        _acb_hypgeom_bessel_j_0f1_rg(res, nu, z, prec, prec2, rg);
    }
    else
    {
        mag_t aerr, berr;
        acb_t t;

        mag_init(aerr);
        mag_init(berr);

        _acb_hypgeom_bessel_j_prop_error(aerr, berr, nu, z);

        /* Propagated error implemented for this nu. */
        if (mag_is_finite(aerr) && mag_is_finite(berr))
        {
            acb_init(t);
            acb_get_mid(t, z);

            _acb_hypgeom_bessel_j_0f1(res, nu, t, prec, prec2);

            arb_add_error_mag(acb_realref(res), aerr);
            arb_add_error_mag(acb_imagref(res), berr);
            acb_clear(t);
        }
        else  /* Propagated error not implemented */
        {
            slong acc = acb_rel_accuracy_bits(z);

            prec2 = FLINT_MIN(prec2, acc);
            prec2 = FLINT_MAX(prec2, prec);

            _acb_hypgeom_bessel_j_0f1(res, nu, z, prec, prec2);
        }

        mag_clear(aerr);
        mag_clear(berr);
    }
}

/* whether the asymptotic expansions at infinity are expected to reach
   prec bits: their error is about e^{-2 sqrt(|z| (|z| - 2 |nu|))} (and
   they diverge before reaching any accuracy for |nu| comparable to |z|) */
int
_acb_hypgeom_bessel_asymp_converges(const acb_t nu, const acb_t z, slong prec)
{
    double zn, num;

    if (!acb_is_finite(nu) || !acb_is_finite(z))
        return 0;

    zn = hypot(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR),
               arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
    num = hypot(arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR),
                arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR));

    /* (|z| >= 2^64: the series of the expansion converges at once,
       unless |nu| is as large) */
    if (!(zn < 1.8e19))
        return !(num < 1e300) || zn > 2.2 * num;
    return zn > 2.2 * num && 2.885 * sqrt(zn * (zn - 2.0 * num)) - 10.0 >= (double) prec;
}

void
acb_hypgeom_bessel_j_nointegration(acb_t res, const acb_t nu, const acb_t z, slong prec)
{
    _acb_hypgeom_bessel_j_nointegration_rg(res, nu, z, prec, NULL);
}

void
_acb_hypgeom_bessel_j_nointegration_rg(acb_t res, const acb_t nu, const acb_t z, slong prec,
    _acb_hypgeom_bessel_rg_struct * rg)
{
    if (!acb_is_finite(nu) || !acb_is_finite(z))
    {
        /* Some infinities */
        if (acb_is_real(nu) && acb_is_finite(nu) &&
            acb_is_real(z) && (mag_is_finite(arb_radref(acb_realref(z))) && arf_is_inf(arb_midref(acb_realref(z)))))
            acb_zero(res);
        else
            acb_indeterminate(res);
    }
    else
    {
        mag_t zmag;

        mag_init(zmag);
        acb_get_mag(zmag, z);

        if (mag_cmp_2exp_si(zmag, 3) < 0)
        {
            acb_hypgeom_bessel_j_0f1(res, nu, z, prec);
        }
        else
        {
            acb_t t;
            acb_init(t);

            /* For small nu, the asymptotic series can be used roughly when
               [(1+log(2))/log(2) = 2.44269504088896] * z > p
               We are a bit more conservative and use the factor 2; for
               larger nu, the expansion must also be expected to converge. */

            if ((mag_cmp_2exp_si(zmag, 64) >= 0 || 2 * mag_get_d(zmag) >= prec)
                    && _acb_hypgeom_bessel_asymp_converges(nu, z, prec))
                acb_hypgeom_bessel_j_asymp(t, nu, z, prec);
            else
                acb_hypgeom_bessel_j_transition(t, nu, z, prec, rg);

#if 0
            flint_printf("T: "); acb_printd(t, 10); flint_printf("\n");
#endif

            /* If the enclosure is terrible, try bounding |J_nu(z)|
               directly. TODO: cleaner way to do this (detect
               wide intervals a priori?) */
            if (acb_rel_accuracy_bits(t) < 1)
            {
                mag_t M;
                int real, imag;

                mag_init(M);

                acb_hypgeom_bessel_j_deriv_bound(M, nu, z, 0);

#if 0
                flint_printf("M: "); mag_printd(M, 10); flint_printf("\n");
#endif

                if (mag_is_finite(M))
                {
                    real = _acb_hypgeom_bessel_j_is_real(nu, z);
                    imag = _acb_hypgeom_bessel_j_is_imag(nu, z);

                    acb_zero(res);
                    if (real)
                        arb_add_error_mag(acb_realref(res), M);
                    else if (imag)
                        arb_add_error_mag(acb_imagref(res), M);
                    else
                        acb_add_error_mag(res, M);

                    if (acb_is_finite(t))
                    {
                        arb_intersection(acb_realref(t), acb_realref(t), acb_realref(res), prec);
                        arb_intersection(acb_imagref(t), acb_imagref(t), acb_imagref(res), prec);
                    }
                    else
                    {
                        acb_set(t, res);
                    }
                }

                mag_clear(M);
            }

            acb_swap(res, t);
            acb_clear(t);
        }

        mag_clear(zmag);
    }
}
