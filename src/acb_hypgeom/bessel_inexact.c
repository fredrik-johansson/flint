/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Fable 5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* The routes of the Bessel dispatcher (bessel.c) for inexact input. */

#include "acb_hypgeom/bessel_impl.h"

/* an upper bound for the absolute value of e^{-z} (scaled I) or e^{z}
   (scaled K) over the ball z */
static void
scale_factor_bound(mag_t bound, int kind, const acb_t z)
{
    arb_t r;

    arb_init(r);
    if (kind == KIND_I)
        arb_neg(r, acb_realref(z));
    else
        arb_set(r, acb_realref(z));
    arb_exp(r, r, MAG_BITS);
    arb_get_mag(bound, r);
    arb_clear(r);
}

/* the radius of an enclosure, as a single magnitude */
static void
enclosure_rad(mag_t r, const acb_t x)
{
    mag_hypot(r, arb_radref(acb_realref(x)), arb_radref(acb_imagref(x)));
}

/* replace best by cand if cand is more informative */
void
_acb_hypgeom_bessel_keep_best(acb_t best, slong * best_acc, const acb_t cand)
{
    slong a;

    if (!acb_is_finite(cand))
        return;

    a = acb_rel_accuracy_bits(cand);

    if (a > *best_acc)
    {
        acb_set(best, cand);
        *best_acc = a;
        return;
    }

    /* the relative accuracy is degenerate for an enclosure straddling
       zero; since every candidate encloses the same value, the tighter
       one is more informative: decide on the radius whenever neither
       candidate has a relative digit */
    if (a <= 0 && *best_acc <= 0)
    {
        mag_t rc, rb;
        mag_init(rc);
        mag_init(rb);
        enclosure_rad(rc, cand);
        enclosure_rad(rb, best);
        if (!acb_is_finite(best) || mag_cmp(rc, rb) < 0)
        {
            acb_set(best, cand);
            *best_acc = a;
        }
        mag_clear(rc);
        mag_clear(rb);
    }
}

/* the propagated error sup |dF/dz| rz + sup |dF/dnu| rnu (for the
   scaled functions, e^{-+z} F has z-derivative e^{-+z} (F' -+ F)) */
static void
propagated_error(mag_t err, const mag_t Dz, const mag_t Dnu, const mag_t M,
    int kind, int scaled, const acb_t nu, const acb_t z)
{
    mag_t rr, D;

    mag_init(rr);
    mag_init(D);
    mag_zero(err);

    if (!acb_is_exact(z))
    {
        mag_set(D, Dz);
        if (scaled)
            mag_add(D, D, M);
        enclosure_rad(rr, z);
        mag_mul(rr, rr, D);
        mag_add(err, err, rr);
    }

    if (!acb_is_exact(nu))
    {
        enclosure_rad(rr, nu);
        mag_mul(rr, rr, Dnu);
        mag_add(err, err, rr);
    }

    if (scaled)
    {
        scale_factor_bound(rr, kind, z);
        mag_mul(err, err, rr);
    }

    mag_clear(rr);
    mag_clear(D);
}

/* Evaluation at the input midpoints (at precision mprec) with the
   propagated error sup |dF/dz| rz + sup |dF/dnu| rnu added from the
   bounds along the steepest-descent contour; res is set to the
   enclosure, or to an indeterminate value on failure, and *mid_failed
   is set if the midpoint value has no relative accuracy (then neither
   has anything else). */
void
_acb_hypgeom_bessel_inexact_midpoint_route(acb_t res, int * mid_failed, int kind, int scaled,
    const acb_t nu, const acb_t z, slong mprec)
{
    _acb_hypgeom_bessel_note('p', mprec);

    mag_t Dz, Dnu, M, err;
    acb_t numid, zmid;

    mag_init(Dz);
    mag_init(Dnu);
    mag_init(M);
    mag_init(err);
    acb_init(numid);
    acb_init(zmid);

    acb_get_mid(numid, nu);
    acb_get_mid(zmid, z);

    /* (scaled functions with both inputs inexact: the function at the
       midpoint of nu on the ball z, whose methods see the derivative of
       the scaled function, e^(-+z) (F' -+ F), plus the error from nu;
       the bound (|F'| + |F|) for the former from the contour loses the
       cancellation of F' and F, log2 |z| bits for e^(-x) I_nu(x) at
       large x) */
    if (scaled && !acb_is_exact(z) && !acb_is_exact(nu))
    {
        _acb_hypgeom_bessel_disp(res, kind, scaled, numid, z, mprec);
        *mid_failed = !acb_is_finite(res) || acb_rel_accuracy_bits(res) <= 0;

        if (!*mid_failed && _acb_hypgeom_bessel_integration_bounds(M, Dz, Dnu, kind, nu, z))
        {
            enclosure_rad(err, nu);
            mag_mul(err, err, Dnu);
            scale_factor_bound(M, kind, z);
            mag_mul(err, err, M);
            acb_add_error_mag(res, err);
        }
        else
            acb_indeterminate(res);
    }
    else
    {
        _acb_hypgeom_bessel_disp(res, kind, scaled, numid, zmid, mprec);

        *mid_failed = !acb_is_finite(res) || acb_rel_accuracy_bits(res) <= 0;

        if (!*mid_failed && _acb_hypgeom_bessel_integration_bounds(M, Dz, Dnu, kind, nu, z))
        {
            propagated_error(err, Dz, Dnu, M, kind, scaled, nu, z);
            acb_add_error_mag(res, err);
        }
        else
            acb_indeterminate(res);
    }

    mag_clear(Dz);
    mag_clear(Dnu);
    mag_clear(M);
    mag_clear(err);
    acb_clear(numid);
    acb_clear(zmid);
}

/* Real nu and positive z, for I and K: the functions are monotone in
   both variables [DLMF 10.37]: I_nu(x) is increasing in x and
   decreasing in nu >= 0, and K_nu(x) is decreasing in x, even in nu and
   increasing in nu >= 0; so is e^x K_nu(x) = int_0^inf e^(-x (cosh t - 1))
   cosh(nu t) dt.  (e^(-x) I_nu(x) is not monotone in x: only with an
   exact z.)  The range of the function over the input box is then the
   interval between its values at two corners, which are computed with
   exact input: the optimal enclosure, whatever the size of the box.
   The corners are rounded outwards to mprec bits. */
int
_acb_hypgeom_bessel_inexact_monotone_applicable(int kind, int scaled, const acb_t nu, const acb_t z)
{
    if (kind != KIND_I && kind != KIND_K)
        return 0;
    if (!acb_is_real(nu) || !acb_is_real(z) || !arb_is_positive(acb_realref(z)))
        return 0;
    if (kind == KIND_I && !arb_is_nonnegative(acb_realref(nu)))
        return 0;
    if (kind == KIND_I && scaled && !acb_is_exact(z))
        return 0;
    return 1;
}

int
_acb_hypgeom_bessel_inexact_monotone_route(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong mprec, slong prec)
{
    _acb_hypgeom_bessel_note('m', mprec);

    arf_t nl, nh, zl, zh;
    acb_t a, b, lo, hi;
    mag_t t;
    int ok, pass;

    arf_init(nl); arf_init(nh); arf_init(zl); arf_init(zh);
    acb_init(a); acb_init(b); acb_init(lo); acb_init(hi);

    arb_get_lbound_arf(zl, acb_realref(z), mprec);
    arb_get_ubound_arf(zh, acb_realref(z), mprec);
    arb_get_lbound_arf(nl, acb_realref(nu), mprec);
    arb_get_ubound_arf(nh, acb_realref(nu), mprec);

    if (kind == KIND_K)
    {
        /* |nu| */
        if (arf_sgn(nh) < 0)
        {
            arf_swap(nl, nh);
            arf_neg(nl, nl);
            arf_neg(nh, nh);
        }
        else if (arf_sgn(nl) < 0)
        {
            arf_neg(nl, nl);
            arf_max(nh, nh, nl);
            arf_zero(nl);
        }
    }

    ok = arf_sgn(zl) > 0 && arf_sgn(nl) >= 0 && arf_is_finite(zh) && arf_is_finite(nh);

    mag_init(t);

    /* (once more with the full precision if the range is narrower
       than the accuracy of the input suggests) */
    for (pass = 0; pass < 2 && ok; pass++)
    {
        /* the largest value: I at (nl, zh), K at (nh, zl) */
        arb_set_arf(acb_realref(a), (kind == KIND_I) ? nl : nh);
        arb_set_arf(acb_realref(b), (kind == KIND_I) ? zh : zl);
        _acb_hypgeom_bessel_disp(hi, kind, scaled, a, b, mprec);
        arb_set_arf(acb_realref(a), (kind == KIND_I) ? nh : nl);
        arb_set_arf(acb_realref(b), (kind == KIND_I) ? zl : zh);
        _acb_hypgeom_bessel_disp(lo, kind, scaled, a, b, mprec);

        ok = acb_is_finite(lo) && acb_is_finite(hi);
        if (ok)
        {
            arb_union(acb_realref(res), acb_realref(lo), acb_realref(hi), mprec);
            arb_zero(acb_imagref(res));
        }

        mag_add(t, arb_radref(acb_realref(lo)), arb_radref(acb_realref(hi)));
        mag_mul_2exp_si(t, t, 3);
        if (mprec >= prec || !ok || mag_cmp(t, arb_radref(acb_realref(res))) <= 0)
            break;
        mprec = prec;
    }

    mag_clear(t);

    if (!ok)
        acb_indeterminate(res);

    arf_clear(nl); arf_clear(nh); arf_clear(zl); arf_clear(zh);
    acb_clear(a); acb_clear(b); acb_clear(lo); acb_clear(hi);
    return ok;
}

/* a bound for |J_nu(z)| or |I_nu(z)| (or e^(-z) I_nu(z)) for nu in the
   box nub with Re(nu) >= 0 and z in its ball, Re(z) > 0: the smaller of
   the bounds from Schlafli's and from Poisson's integrals (see below) */
static void
ji_bound_right(mag_t M, int kind, int scaled, const acb_t nub, const acb_t z)
{
    mag_t A, t, u;
    acb_t w, v;
    arb_t x, y;
    arf_t xl;

    mag_init(A); mag_init(t); mag_init(u);
    acb_init(w); acb_init(v);
    arb_init(x); arb_init(y);
    arf_init(xl);

    /* Schlafli */
    arb_get_lbound_arf(xl, acb_realref(z), 30);
    arb_set_arf(x, xl);                               /* Re z, below */
    arb_get_lbound_arf(xl, acb_realref(nub), 30);
    arb_add_arf(x, x, xl, 30);
    arb_const_pi(y, 30);
    arb_mul(x, x, y, 30);
    arb_get_mag_lower(t, x);
    mag_one(u);
    mag_div(A, u, t);                                 /* 1 / (pi (Re z + Re nu)) */

    arb_get_mag(t, acb_imagref(nub));
    arf_set_mag(xl, t);
    arb_set_arf(x, xl);
    arb_mul(x, x, y, 30);                             /* pi |Im nu| */
    arb_cosh(y, x, 30);
    arb_get_mag(u, y);                                /* cosh(pi Im nu) */

    if (kind == KIND_J)
    {
        mag_mul(A, A, u);
        arb_get_mag(t, acb_imagref(z));
        arf_set_mag(xl, t);
        arb_add_arf(x, x, xl, 30);
        arb_cosh(y, x, 30);
        arb_get_mag(t, y);
        mag_add(A, A, t);
    }
    else
    {
        if (scaled)
            mag_one(t);
        else
        {
            arb_exp(y, acb_realref(z), 30);
            arb_get_mag(t, y);
        }
        mag_add(A, A, t);
        mag_mul(A, A, u);
    }

    /* Poisson */
    acb_mul_2exp_si(w, z, -1);
    acb_pow(w, w, nub, 30);
    acb_get_mag(M, w);
    arb_set_d(x, 0.5);
    arb_add(x, x, acb_realref(nub), 30);
    arb_gamma(y, x, 30);
    arb_get_mag(t, y);
    mag_mul(M, M, t);
    arb_add_ui(x, acb_realref(nub), 1, 30);
    arb_rgamma(y, x, 30);
    arb_get_mag(t, y);
    mag_mul(M, M, t);
    acb_set_d(v, 0.5);
    acb_add(v, v, nub, 30);
    acb_rgamma(v, v, 30);
    acb_get_mag(t, v);
    mag_mul(M, M, t);
    if (kind == KIND_J)
    {
        arb_get_mag(t, acb_imagref(z));
        mag_exp(t, t);
        mag_mul(M, M, t);
    }
    else if (!scaled)
    {
        arb_exp(y, acb_realref(z), 30);
        arb_get_mag(t, y);
        mag_mul(M, M, t);
    }

    mag_min(M, M, A);

    mag_clear(A); mag_clear(t); mag_clear(u);
    acb_clear(w); acb_clear(v);
    arb_clear(x); arb_clear(y);
    arf_clear(xl);
}

/* the same for a box nub anywhere, by the recurrences
   J_nu = (2 (nu + 1) / z) J_{nu+1} - J_{nu+2},
   I_nu = (2 (nu + 1) / z) I_{nu+1} + I_{nu+2}
   from the boxes shifted to the right half plane (not too far) */
static void
ji_bound(mag_t M, int kind, int scaled, const acb_t nub, const acb_t z)
{
    arf_t lo;
    slong n, j;

    if (arb_is_nonnegative(acb_realref(nub)))
    {
        ji_bound_right(M, kind, scaled, nub, z);
        return;
    }

    arf_init(lo);
    arb_get_lbound_arf(lo, acb_realref(nub), 30);
    arf_neg(lo, lo);
    arf_ceil(lo, lo);

    if (arf_cmp_si(lo, 40) > 0)
        mag_inf(M);
    else
    {
        mag_t M1, M2, c;
        acb_t s, q;

        mag_init(M1); mag_init(M2); mag_init(c);
        acb_init(s); acb_init(q);

        n = arf_get_si(lo, ARF_RND_CEIL);

        acb_add_si(s, nub, n + 1, 60);
        ji_bound_right(M2, kind, scaled, s, z);
        acb_add_si(s, nub, n, 60);
        ji_bound_right(M1, kind, scaled, s, z);

        /* M1, M2: for nub + j + 1 and nub + j + 2 */
        for (j = n - 1; j >= 0; j--)
        {
            acb_add_si(s, nub, j + 1, 60);
            acb_mul_2exp_si(s, s, 1);
            acb_div(q, s, z, 30);
            acb_get_mag(c, q);
            mag_mul(c, c, M1);
            mag_add(c, c, M2);
            mag_set(M2, M1);
            mag_set(M1, c);
        }

        mag_set(M, M1);

        mag_clear(M1); mag_clear(M2); mag_clear(c);
        acb_clear(s); acb_clear(q);
    }

    arf_clear(lo);
}

/* An inexact nu, cheaply.  The functions are entire in the order: with
   M a bound for |F(nu', z)| on the disk |nu' - m| <= R around the
   midpoint m of nu, for z in its ball, Cauchy's estimates give
   |F''| <= 2 M / (R - rho)^2 on the disk of radius rho, and so for nu
   in its ball (of radius r) and a step h,

       |F(nu, z) - F(m, z)| <= r |F'(m, z)| + r^2 M / (R - r)^2,
       |F'(m, z)| <= |F(m + h, z) - F(m, z)| / h + h M / (R - h)^2.

   The functions F(m, z) and F(m + h, z) are enclosed on the ball z by
   the methods for an exact order.  With h well below R and r well
   below h, the bound is r |F'(m, z)| up to terms of higher order: of
   the size of the true variation, even with a poor M.  For a wider
   ball nu, the estimate of the first order r M / (R - r) is used.
   The bounds for |F| are those of the integral representations, for
   Re(z) > 0 [DLMF 10.9.4, 10.9.6, 10.32.2, 10.32.4, 10.32.9]:

       |J_nu(z)| <= cosh(|Im z| + pi |Im nu|) + cosh(pi Im nu) / (pi (Re z + Re nu)),
       |I_nu(z)| <= cosh(pi Im nu) (e^(Re z) + 1 / (pi (Re z + Re nu)))

   (Re(nu) >= 0: the integrals of Schlafli's type, with sinh t >= t
   and cosh t >= t; other orders by the recurrences, see ji_bound),
   which are of the right size where the argument dominates,

       |J_nu(z)|, |I_nu(z)| <= |(z/2)^nu| E Gamma(Re nu + 1/2)
                                / (|Gamma(nu + 1/2)| Gamma(Re nu + 1)),

   E = e^|Im z| and e^(Re z) respectively (Poisson's integral), which
   is where the order dominates, and

       |K_nu(z)| <= K_{|Re nu|}(Re z),
       |Y_nu(z)| <= cosh(|Im z| + pi |Im nu|)
                    + (2 / pi) (1 + cosh(pi Im nu)) e^(Re z) K_{|Re nu|}(Re z)

   (for Y [DLMF 10.9.3], with e^(sigma t) <= 2 cosh(sigma t) and
   sinh t >= cosh t - 1).

   Between these regimes the bounds are poor, which matters for wide
   balls only: the result is checked by the caller, which then turns
   to the bounds along the steepest-descent contours. */
int
_acb_hypgeom_bessel_inexact_midpoint_route_cauchy(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z,
    double num, double zn, slong mprec)
{
    _acb_hypgeom_bessel_note('c', mprec);

    mag_t r, R, M, A, t, u, h, hlo;
    acb_t numid, nub, w, v, dd;
    arb_t x, y;
    arf_t xl;
    double Rd;
    slong k = 12;
    int status = 0;
    int ok, second;

    acb_indeterminate(res);

    if (acb_is_exact(nu) || !arb_is_positive(acb_realref(z)))
        return 0;

    mag_init(r); mag_init(R); mag_init(M); mag_init(A); mag_init(t); mag_init(u); mag_init(h); mag_init(hlo);
    acb_init(numid); acb_init(nub); acb_init(w); acb_init(v); acb_init(dd);
    arb_init(x); arb_init(y);
    arf_init(xl);

    acb_get_mid(numid, nu);

    /* R: a power of two of the size of the inverse logarithmic
       derivative */
    Rd = fmin(0.25, 1.0 / (1.0 + fabs(log(2.0 * (num + 1.0)) - log(fmax(zn, 1e-300)))));
    ok = (Rd > 1e-30);
    if (ok)
        mag_set_ui_2exp_si(R, 1, (slong) floor(log2(Rd)));
    enclosure_rad(r, nu);
    mag_mul_2exp_si(t, r, 2);
    ok = ok && (mag_cmp(t, R) <= 0);

    /* the disk, in a box */
    acb_set(nub, numid);
    arb_add_error_mag(acb_realref(nub), R);
    arb_add_error_mag(acb_imagref(nub), R);

    if (ok && (kind == KIND_K || kind == KIND_Y))
    {
        /* K_{sigma}(x) at the largest |Re nu'| and the smallest Re z */
        arb_get_mag(t, acb_realref(nub));
        arf_set_mag(xl, t);
        arb_set_arf(acb_realref(w), xl);
        arb_zero(acb_imagref(w));
        arb_get_lbound_arf(xl, acb_realref(z), 30);
        arb_set_arf(acb_realref(v), xl);
        arb_zero(acb_imagref(v));
        ok = arf_sgn(xl) > 0;
        if (ok)
        {
            _acb_hypgeom_bessel_disp(w, KIND_K, scaled || kind == KIND_Y, w, v, 30);
            ok = acb_is_finite(w);
            acb_get_mag(M, w);
        }

        if (ok && kind == KIND_Y)
        {
            /* cosh(|Im z| + pi |Im nu|) + (2 / pi) (1 + cosh(pi Im nu)) e^x K_sigma(x) */
            arb_const_pi(y, 30);
            arb_get_mag(t, acb_imagref(nub));
            arf_set_mag(xl, t);
            arb_mul_arf(x, y, xl, 30);
            arb_cosh(y, x, 30);
            arb_get_mag(u, y);
            mag_add_ui(u, u, 1);
            mag_mul(M, M, u);
            mag_set_d(u, 0.6367);          /* 2 / pi */
            mag_mul(M, M, u);
            arb_get_mag(t, acb_imagref(z));
            arf_set_mag(xl, t);
            arb_add_arf(x, x, xl, 30);
            arb_cosh(y, x, 30);
            arb_get_mag(t, y);
            mag_add(M, M, t);
        }
    }
    else if (ok)
        ji_bound(M, kind, scaled, nub, z);

    if (ok && mag_is_finite(M))
    {
        _acb_hypgeom_bessel_disp(res, kind, scaled, numid, z, mprec);

        /* The step: a power of two, with h M / R^2 small compared to
           |F| / R (for a poor M, a smaller step: the difference then
           has fewer bits, but its error is multiplied by r / h), and
           8 r at least (so that the radii of the two values, which
           are multiplied by r / h, do no harm); R / 4 at most. */
        second = 0;
        if (acb_is_finite(res))
        {
            k = 12;

            acb_get_mag_lower(t, res);
            if (!mag_is_zero(t))
            {
                mag_div(u, M, t);
                mag_div(u, u, R);
                arf_set_mag(xl, u);
                k = 4 + arf_abs_bound_lt_2exp_si(xl);
                k = FLINT_MAX(k, 12);
                k = FLINT_MIN(k, 4 * mprec + 1000);
            }
            mag_mul_2exp_si(h, R, -k);
            mag_mul_2exp_si(t, r, 3);
            if (mag_cmp(t, h) > 0)
            {
                arf_set_mag(xl, t);
                mag_set_ui_2exp_si(h, 1, arf_abs_bound_lt_2exp_si(xl));
            }
            mag_mul_2exp_si(t, R, -2);
            second = (mag_cmp(h, t) <= 0);
        }

        if (second)
        {
            /* the second point m' = m + h, rounded: with the bounds
               hlo <= |m' - m| <= h */
            slong wp2 = mprec + k + 200;

            arf_set_mag(xl, h);
            arb_add_arf(acb_realref(w), acb_realref(numid), xl, wp2);
            arb_set(acb_imagref(w), acb_imagref(numid));
            acb_get_mid(w, w);
            acb_sub(dd, w, numid, wp2);
            acb_get_mag(h, dd);
            acb_get_mag_lower(hlo, dd);
            mag_mul_2exp_si(t, R, -2);
            second = !mag_is_zero(hlo) && (mag_cmp(h, t) <= 0);
            if (second)
                acb_set(numid, w);
        }

        if (second)
        {
            /* (its error is multiplied by r / h: fewer bits will do) */
            {
                slong p2 = mprec;

                if (!mag_is_zero(r))
                {
                    arf_set_mag(xl, r);
                    p2 = arf_abs_bound_lt_2exp_si(xl);
                    arf_set_mag(xl, hlo);
                    p2 = mprec - (arf_abs_bound_lt_2exp_si(xl) - p2) + 20;
                    p2 = FLINT_MAX(p2, 40);
                    p2 = FLINT_MIN(p2, mprec);
                }
                _acb_hypgeom_bessel_disp(w, kind, scaled, numid, z, p2);
            }
            acb_sub(w, w, res, mprec);
            acb_get_mag(A, w);
            mag_div(A, A, hlo);
            mag_mul(A, A, r);                 /* the term of the first order */
            mag_sub_lower(t, R, h);
            mag_mul(t, t, t);
            mag_div(u, M, t);
            mag_mul(u, u, h);
            mag_mul(u, u, r);
            mag_sub_lower(t, R, r);
            mag_mul(t, t, t);
            mag_div(t, M, t);
            mag_mul(t, t, r);
            mag_mul(t, t, r);
            mag_add(u, u, t);                 /* the terms with M */
            mag_add(M, A, u);
            /* (about as good as possible: the terms with M are small) */
            mag_mul_2exp_si(u, u, 2);
            status = (mag_cmp(u, A) <= 0) ? 2 : 1;
        }
        else
        {
            /* r M / (R - r) */
            mag_sub_lower(t, R, r);
            mag_mul(M, M, r);
            mag_div(M, M, t);
            status = 1;
        }

        if (acb_is_finite(res) && mag_is_finite(M))
            acb_add_error_mag(res, M);
        else
        {
            acb_indeterminate(res);
            status = 0;
        }
    }

    mag_clear(r); mag_clear(R); mag_clear(M); mag_clear(A); mag_clear(t); mag_clear(u); mag_clear(h); mag_clear(hlo);
    acb_clear(numid); acb_clear(nub); acb_clear(w); acb_clear(v); acb_clear(dd);
    arb_clear(x); arb_clear(y);
    arf_clear(xl);
    return status;
}

/* An inexact nu: whether an enclosure res of the function on the input
   balls is about as good as possible, that is, whether its radius is
   at most 2^bits times r |dF/dnu| at the midpoints, the radius of the
   image of the ball nu to the first order.  The derivative is estimated
   from below by a difference quotient with a step h between r and the
   scale on which the function varies, with one more function value at
   a low precision (plain: by the series or the expansion without more
   ado).  (An estimate: it decides whether to look for a better
   enclosure, nothing else.) */
int
_acb_hypgeom_bessel_inexact_nu_enclosure_is_tight(const acb_t res, int kind, int scaled, const acb_t nu,
    const acb_t z, double num, double zn, int real_case, int bits, int plain)
{
    acb_t nu2, zm, w;
    mag_t r, h, u, v;
    arf_t x;
    double Rd;
    slong e;
    int tight = 0;

    if (!acb_is_finite(res) || acb_is_exact(nu))
        return 0;

    Rd = fmin(0.25, 1.0 / (1.0 + fabs(log(2.0 * (num + 1.0)) - log(fmax(zn, 1e-300)))));
    if (!(Rd > 1e-30))
        return 0;

    acb_init(nu2); acb_init(zm); acb_init(w);
    mag_init(r); mag_init(h); mag_init(u); mag_init(v);
    arf_init(x);

    /* h = 2^e: 2^(-14) of the scale, and 2^6 r at least */
    e = (slong) floor(log2(Rd)) - 14;
    enclosure_rad(r, nu);
    mag_mul_2exp_si(u, r, 6);
    mag_set_ui_2exp_si(h, 1, e);
    if (mag_cmp(u, h) > 0)
    {
        arf_set_mag(x, u);
        e = arf_abs_bound_lt_2exp_si(x);
        mag_set_ui_2exp_si(h, 1, e);
    }

    /* (the midpoint plus h, with the bits that this takes, unless the
       step is negligible compared to the order: an exact sum with an
       order such as 10^(-10^13) + 10^13 i would need 10^14 bits, which
       overflow the shifts of the arithmetic on 32-bit systems) */
    if (e <= (slong) floor(log2(Rd)) - 4)
    {
        arf_srcptr m = arb_midref(acb_realref(nu));
        slong E = arf_is_zero(m) ? e : arf_abs_bound_lt_2exp_si(m);

        if (E > e + 4000)
            goto cleanup;

        acb_get_mid(nu2, nu);
        acb_get_mid(zm, z);
        arf_set_mag(x, h);
        arb_add_arf(acb_realref(nu2), acb_realref(nu2), x, FLINT_MAX(E - e, 0) + 128);

        if (plain)
        {
            _acb_hypgeom_bessel_method_nointegration(w, kind, scaled, nu2, zm, 50);
            if (!acb_is_finite(w) || acb_rel_accuracy_bits(w) < 30)
                plain = 0;
        }
        if (!plain)
            _acb_hypgeom_bessel_disp(w, kind, scaled, nu2, zm, 40);

        if (acb_is_finite(w))
        {
            acb_sub(w, w, res, 60);
            if (real_case)
            {
                arb_get_mag_lower(v, acb_realref(w));
                mag_set(u, arb_radref(acb_realref(res)));
            }
            else
            {
                acb_get_mag_lower(v, w);
                enclosure_rad(u, res);
            }
            /* rad <= 2^bits r |w - res| / h */
            mag_mul_lower(v, v, r);
            mag_mul_2exp_si(v, v, bits - e);
            tight = (mag_cmp(u, v) <= 0);
        }
    }

cleanup:
    acb_clear(nu2); acb_clear(zm); acb_clear(w);
    mag_clear(r); mag_clear(h); mag_clear(u); mag_clear(v);
    arf_clear(x);

    return tight;
}

/* Evaluation at the midpoint of z for exact nu, with the propagated
   error r sup |g'| bounded through the differential equation.  The
   function g (J, Y, I, K, or e^{sigma z} times I or K with sigma = -1,
   +1 for the scaled functions) satisfies

       g'' = a g' - b g,    a = 2 sigma - 1/z,
                            b = 1 - nu^2/z^2             (J, Y)
                            b = sigma^2 - 1 - nu^2/z^2 - sigma/z      (I, K)

   (sigma = 0 for the functions which are not scaled)

   so that v = (g, c g') for a constant c > 0 satisfies v' = A v with
   A = [[0, 1/c], [-c b, a]], and along the segment from the midpoint
   m to any point of the ball (of radius r)

       |v(z)| <= |v(m)| exp(r L),   L^2 = 1/c^2 + c^2 sup |b|^2 + sup |a|^2,

   whence |g'(z)| <= sqrt(|g(m)|^2 / c^2 + |g'(m)|^2) exp(r L).  The
   derivative at the midpoint is obtained from one more function value,
   g' = -+g_{nu+1} + (nu/z + sigma) g.  The constant c balances the two
   components (c ~ |b|^(-1/2)), and is increased where |g'| is small
   compared to |g| as far as the exponential factor allows.  This
   costs little more than the evaluation at the midpoint, and the
   bound is within a small factor of |g'(m)| unless the ball is so
   wide that nothing can be said anyway (or unless g' nearly vanishes
   at the midpoint).  Returns 0 if not applicable, and 2 if the bound
   is within a factor four of r |g'(m)|, so that the enclosure is about
   as good as possible; *mid_failed is set if the midpoint value has no
   relative accuracy. */
static int
ode_nu_out_of_range(const acb_t nu)
{
    return (arf_cmpabs_2exp_si(arb_midref(acb_realref(nu)), -1000) < 0
            && !arb_is_zero(acb_realref(nu)))
        || (arf_cmpabs_2exp_si(arb_midref(acb_imagref(nu)), -1000) < 0
            && !arb_is_zero(acb_imagref(nu)))
        || arf_cmpabs_2exp_si(arb_midref(acb_realref(nu)), 1000) > 0
        || arf_cmpabs_2exp_si(arb_midref(acb_imagref(nu)), 1000) > 0;
}

/* the segments must not cross the branch cut */
static int
ode_segments_ok(int kind, const acb_t nu, const acb_t z)
{
    return arb_is_positive(acb_realref(z)) || !arb_contains_zero(acb_imagref(z))
        || ((kind == KIND_J || kind == KIND_I) && acb_is_int(nu));
}

static int
ode_applicable(int kind, const acb_t nu, const acb_t z)
{
    /* (nu + 1 must be exact) */
    if (!acb_is_exact(nu) || acb_bits(nu) > 1000 || ode_nu_out_of_range(nu))
        return 0;

    return ode_segments_ok(kind, nu, z);
}

/* Also for a narrow ball nu, with z inexact (the value at the midpoint
   of z on the ball nu, and nu + 1 with the same radius; the bound of the
   coefficients is over both balls): used for the scaled functions, whose
   derivative e^(-+z) (F' -+ F) the bounds from the contour do not see
   (see midpoint_route). */
static int
ode_applicable_nu_ball(int kind, const acb_t nu, const acb_t z)
{
    if (acb_is_exact(nu) || acb_is_exact(z) || acb_rel_one_accuracy_bits(nu) < 16
        || ode_nu_out_of_range(nu) || acb_contains_int(nu))
        return 0;

    return ode_segments_ok(kind, nu, z);
}

/* g'(m) to lp bits from an enclosure g0 of g(m) and one more function
   value, g' = -+g_{nu+1} + (nu/z + sigma) g (plain: by the series or
   the expansion without more ado, where the caller knows that these
   are cheap).  For Y and K at an integer order, whose limit formulas
   are expensive at any precision, g_{nu+1} is obtained from the
   Wronskians [DLMF 10.5.2, 10.28.2]

       J_{nu+1} Y_nu - J_nu Y_{nu+1} = 2 / (pi z),
       I_nu K_{nu+1} + I_{nu+1} K_nu = 1 / z

   (which also hold for e^(-z) I and e^z K) unless J_nu(m) or I_nu(m)
   is too small for that. */
static void
ode_derivative(acb_t g1, int kind, int scaled, const acb_t nu, const acb_t zm,
    const acb_t g0, slong lp, int plain)
{
    acb_t nu1, t, u;
    int sigma = scaled ? ((kind == KIND_I) ? -1 : 1) : 0;
    int done = 0;

    acb_init(nu1);
    acb_init(t);
    acb_init(u);

    /* (exactly, unless the real part of nu is so small that this takes
       more than a few thousand bits: then a ball, on which the function
       is evaluated as well) */
    if (arf_is_zero(arb_midref(acb_realref(nu)))
            || arf_cmpabs_2exp_si(arb_midref(acb_realref(nu)), -4000) >= 0)
        acb_add_ui(nu1, nu, 1, ARF_PREC_EXACT);
    else
        acb_add_ui(nu1, nu, 1, lp + 64);

    if ((kind == KIND_Y || kind == KIND_K) && acb_is_int(nu))
    {
        int other = (kind == KIND_Y) ? KIND_J : KIND_I;
        slong wp = lp + 20;

        _acb_hypgeom_bessel_disp(t, other, scaled, nu, zm, wp);
        _acb_hypgeom_bessel_disp(u, other, scaled, nu1, zm, wp);

        if (kind == KIND_Y)
        {
            /* (J_{nu+1} Y_nu - 2 / (pi z)) / J_nu */
            acb_mul(g1, u, g0, wp);
            acb_const_pi(u, wp);
            acb_mul(u, u, zm, wp);
            acb_mul_2exp_si(u, u, -1);
            acb_inv(u, u, wp);
            acb_sub(g1, g1, u, wp);
        }
        else
        {
            /* (1 / z - I_{nu+1} K_nu) / I_nu */
            acb_mul(g1, u, g0, wp);
            acb_inv(u, zm, wp);
            acb_sub(g1, u, g1, wp);
        }
        acb_div(g1, g1, t, wp);

        done = acb_is_finite(g1) && acb_rel_accuracy_bits(g1) >= 8;
    }

    if (!done && plain)
    {
        _acb_hypgeom_bessel_method_nointegration(g1, kind, scaled, nu1, zm, lp + 10);
        if (!acb_is_finite(g1) || acb_rel_accuracy_bits(g1) < 4)
            plain = 0;
    }
    if (!done && !plain)
        _acb_hypgeom_bessel_disp(g1, kind, scaled, nu1, zm, lp);
    if (kind != KIND_I)
        acb_neg(g1, g1);
    acb_div(t, nu, zm, lp);
    acb_add_si(t, t, sigma, lp);
    acb_addmul(g1, t, g0, lp);

    acb_clear(nu1);
    acb_clear(t);
    acb_clear(u);
}

/* Whether an enclosure res of the function on the ball z (with an
   exact nu) is about as good as possible: its radius is at most 2^bits
   times r |g'(m)|, the radius of the image of the ball to the first
   order.  This costs one function value at a low precision. */
int
_acb_hypgeom_bessel_inexact_ode_enclosure_is_tight(const acb_t res, int kind, int scaled, const acb_t nu,
    const acb_t z, double zn, int real_case, int bits, int plain)
{
    acb_t zm, g1;
    mag_t r, u, v;
    int tight = 0;

    if (!acb_is_finite(res) || !ode_applicable(kind, nu, z))
        return 0;

    acb_init(zm); acb_init(g1);
    mag_init(r); mag_init(u); mag_init(v);

    acb_get_mid(zm, z);
    ode_derivative(g1, kind, scaled, nu, zm, res, 20 + (slong) log2(2.0 + zn), plain);

    if (acb_is_finite(g1))
    {
        acb_get_mag_lower(v, g1);
        enclosure_rad(r, z);
        mag_mul_lower(v, v, r);
        mag_mul_2exp_si(v, v, bits);
        if (real_case)
            mag_set(u, arb_radref(acb_realref(res)));
        else
            enclosure_rad(u, res);
        tight = (mag_cmp(u, v) <= 0);
    }

    acb_clear(zm); acb_clear(g1);
    mag_clear(r); mag_clear(u); mag_clear(v);

    return tight;
}

/* The same without evaluating anything, for J and Y with real nu >= 0
   and z beyond the turning point: there the functions oscillate with
   the amplitudes M of the function and N of its derivative,

       M^2 = 2 / (pi sqrt(z^2 - nu^2)),   N^2 = 2 sqrt(z^2 - nu^2) / (pi z^2)

   to leading order [DLMF 10.18(iii)], and g'^2 / N^2 = 1 - g^2 / M^2:
   close to a zero of the function (|g| <= M / 2) the derivative is of
   the size of N, and the enclosure is as good as possible if its
   radius is within the given number of bits of r N.  (An estimate: it
   decides whether to look for a better enclosure, nothing else.) */
int
_acb_hypgeom_bessel_inexact_oscillatory_enclosure_is_tight(const acb_t res, int kind, double nr, double zr,
    const acb_t z, int real_case, int bits)
{
    double s, M, N, rad, r, top;

    if (!real_case || !(kind == KIND_J || kind == KIND_Y) || !acb_is_finite(res)
        || !(nr >= 0.0 && zr > 0.0 && zr >= nr + cbrt(nr) && zr < 1e100))
        return 0;

    s = sqrt((zr - nr) * (zr + nr));
    M = sqrt(0.6366197723675814 / s);
    N = sqrt(0.6366197723675814 * s) / zr;

    rad = mag_get_d(arb_radref(acb_realref(res)));
    r = mag_get_d(arb_radref(acb_realref(z)));
    top = fabs(arf_get_d(arb_midref(acb_realref(res)), ARF_RND_UP)) + rad;

    return top <= 0.5 * M && rad <= ldexp(0.5 * r * N, bits);
}

int
_acb_hypgeom_bessel_inexact_midpoint_route_ode(acb_t res, int * mid_failed, int kind, int scaled,
    const acb_t nu, const acb_t z, double zn, slong mprec)
{
    _acb_hypgeom_bessel_note('e', mprec);

    acb_t zm, g1, a, b, t;
    mag_t r, G0, G1, Q, L, cu, cl, u, v;
    double c, c0, c1, cap, Qd, rd, G0d, G1d;
    slong lp;
    int sigma, ok = 0, pass;

    if (!ode_applicable(kind, nu, z) && !(scaled && ode_applicable_nu_ball(kind, nu, z)))
        return 0;

    acb_init(zm); acb_init(g1);
    acb_init(a); acb_init(b); acb_init(t);
    mag_init(r); mag_init(G0); mag_init(G1); mag_init(Q); mag_init(L);
    mag_init(cu); mag_init(cl); mag_init(u); mag_init(v);

    sigma = scaled ? ((kind == KIND_I) ? -1 : 1) : 0;
    lp = 20 + (slong) log2(2.0 + zn);

    acb_get_mid(zm, z);

    /* The value at the midpoint: the error of the result will be
       r |g'(m)| at least, so that the first attempt of the methods for
       exact input will do wherever its error is small compared to
       that (close to a zero of the function, it does not have the
       relative accuracy which those methods aim at: there is no need
       to repeat it with more bits); otherwise once more, to the
       relative accuracy which is needed. */
    for (pass = 0; pass < 2; pass++)
    {
        /* (with an inexact nu, the value at the midpoint of z is the
           enclosure for the ball nu, which must be about as good as
           possible itself: no slack; e^z K_24.98(19.2) with both radii
           ~2^-28 at 64 bits came out with a relative radius of 2^-5
           from the first attempt, the attainable being 2^-28) */
        if (pass == 0)
            _acb_hypgeom_bessel_slack(res, kind, scaled, nu, zm, mprec, acb_is_exact(nu) ? mprec : 0);

        *mid_failed = !acb_is_finite(res) || acb_rel_accuracy_bits(res) <= 0;
        ok = 0;

        if (*mid_failed)
        {
            if (pass == 0 && acb_is_finite(res))
            {
                _acb_hypgeom_bessel_disp(res, kind, scaled, nu, zm, mprec);
                continue;
            }
            goto cleanup;
        }

        /* g'(m) */
        ode_derivative(g1, kind, scaled, nu, zm, res, lp, 0);

        if (!acb_is_finite(g1))
            goto cleanup;

        acb_get_mag(G0, res);
        acb_get_mag(G1, g1);

        /* a and b on the ball */
        acb_inv(t, z, lp);
        acb_set_si(a, 2 * sigma);
        acb_sub(a, a, t, lp);
        acb_mul(b, nu, t, lp);
        acb_mul(b, b, b, lp);
        acb_neg(b, b);
        if (kind == KIND_J || kind == KIND_Y)
            acb_add_ui(b, b, 1, lp);
        else if (sigma == 1)
            acb_sub(b, b, t, lp);
        else if (sigma == -1)
            acb_add(b, b, t, lp);
        else
            acb_sub_ui(b, b, 1, lp);

        acb_get_mag(Q, b);
        enclosure_rad(r, z);

        Qd = mag_get_d(Q);
        rd = mag_get_d(r);
        G0d = mag_get_d(G0);
        G1d = mag_get_d(G1);

        c0 = (Qd > 0.0) ? 1.0 / sqrt(Qd) : 1e100;
        c1 = (G1d > 0.0) ? 8.0 * G0d / G1d : 1e100;
        cap = (rd * Qd > 0.0) ? 0.125 / (rd * Qd) : 1e100;
        c = fmax(c0, fmin(c1, cap));

        if (!(c >= 1e-100 && c <= 1e100) || !mag_is_finite(Q))
            goto cleanup;

        mag_set_d(cu, c);
        mag_set_d_lower(cl, c);

        /* L */
        mag_mul(u, cu, Q);
        mag_mul(L, u, u);
        mag_one(u);
        mag_div(u, u, cl);
        mag_mul(v, u, u);
        mag_add(L, L, v);
        acb_get_mag(v, a);
        mag_mul(v, v, v);
        mag_add(L, L, v);
        mag_sqrt(L, L);

        /* sqrt(G0^2 / c^2 + G1^2) exp(r L) r */
        mag_mul(u, u, G0);
        mag_hypot(u, u, G1);
        mag_mul(L, L, r);
        mag_exp(L, L);
        mag_mul(u, u, L);
        mag_mul(u, u, r);

        if (!mag_is_finite(u))
            goto cleanup;

        /* (the error of the value at the midpoint: at most a quarter
           of the bound, or as small as the precision allows) */
        enclosure_rad(v, res);
        mag_mul_2exp_si(v, v, 2);
        if (pass == 0 && mag_cmp(v, u) > 0 && acb_rel_accuracy_bits(res) < mprec - 8)
        {
            slong need;
            arf_t x;

            arf_init(x);
            acb_get_mag(v, res);
            mag_div(v, v, u);
            arf_set_mag(x, v);
            need = arf_abs_bound_lt_2exp_si(x) + 4;
            arf_clear(x);

            _acb_hypgeom_bessel_slack(res, kind, scaled, nu, zm, mprec,
                acb_is_exact(nu) ? FLINT_MAX(mprec - 8 - need, 0) : 0);
            continue;
        }

        acb_add_error_mag(res, u);
        acb_get_mag_lower(v, g1);
        mag_mul_lower(v, v, r);
        mag_mul_2exp_si(v, v, 2);
        ok = (mag_cmp(u, v) <= 0) ? 2 : 1;
        break;
    }

cleanup:
    acb_clear(zm); acb_clear(g1);
    acb_clear(a); acb_clear(b); acb_clear(t);
    mag_clear(r); mag_clear(G0); mag_clear(G1); mag_clear(Q); mag_clear(L);
    mag_clear(cu); mag_clear(cl); mag_clear(u); mag_clear(v);

    return ok;
}
