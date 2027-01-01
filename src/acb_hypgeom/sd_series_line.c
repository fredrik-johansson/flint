/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* The saddle-point series: contours known in advance for a real saddle. */

#include "acb_hypgeom/sd_series_impl.h"

/* Contours known in advance for a real saddle *****************************/

/*
    For alpha real or imaginary and nu real (the Bessel functions of real
    order and real or imaginary argument), A^2 = nu^2 - 4 alpha^2 is real.
    Where A^2 > 0, the descent paths of a saddle w_s are known without
    planning, since phi(w_s + u) - c = P(u) = A (cosh u - 1) + nu (sinh u - u):

    - for A < 0 and |A| > |nu|, the horizontal line w_s + u, u real, from
      a valley SD_MINUS to a valley SD_PLUS: in s = tanh(u/2) it is the
      segment (-1, 1) of the series; g(u) = -P(u) is convex (g'' >=
      (|A| - |nu|) cosh u), so that the tail beyond U = 2 atanh V is at
      most e^-g(U) / g'(U) on each side (with g of -u on the left);

    - for A > 0, the vertical segment w_s + i y, |y| <= pi, in s = i t
      the whole imaginary axis, where |e^P| = exp(-2 A t^2 / (1 + t^2)),
      so that the part beyond |t| = V is at most 2 pi exp(-2 A V^2 / (1 +
      V^2)); and from its ends w_s +- i pi the horizontal rays in the
      direction of the sign of nu (to the right for nu = 0), on which
      Re P = -A (cosh v + 1) - |nu| (sinh |v| + |v|) <= -2A - A v^2 / 2,
      so that the two rays contribute at most 2 e^(-2A) sqrt(pi / (2A)).

    - for A < 0 with |A| < nu, alpha > 0 and nu > 0 (Y and the Hankel
      functions of real order nu > x = 2 alpha > 0, below the turning
      point: the half case): the contour of H1 (H2) from the valley
      SD_MINUS(0) to SD_PLUS(0) (SD_PLUS(-1)) runs along the real line
      through the dominant saddle w_s, on to the lower saddle w_2 = w_s +
      u2, u2 = 2 atanh(|A| / nu), and from there vertically to w_2 +- i pi
      and along the horizontal ray to the right.  On the left, g = -P is
      convex as before; on (0, u2), g' = 2 sinh(u/2) (|A| cosh(u/2) - nu
      sinh(u/2)) > 0, so that |e^P| <= e^-g(U) on [U, u2]; on the vertical
      segment Re phi <= phi(w_2) (sinh(Re w_2) > 0), and on the ray Re phi
      decreases from below phi(w_2) at a rate of at least nu.  So the part
      of the contour beyond U is at most e^-g(U) (u2 - U + pi + 1/nu),
      which is added to the real and imaginary parts (the integral along
      the line is real; the rest is not).

    These are the contours of I and K for real order nu >= 0 and argument
    x > 0 and of J for real order nu > x > 0 (and the half case).  The integral is taken from
    the valley a to the valley b if the contour joins them, and 0 is
    returned otherwise (or if the series does not reach the precision).
    With Im w_s = m pi / 2, e^c = e^(Re c) e^(-i pi nu m / 2), so that the
    result is real up to that phase and a factor i for the vertical
    segment (_acb_hypgeom_sd_series_line_real).
*/

typedef struct
{
    double aA, anu, adl, nu, dl;
    int vertical;
    int half;       /* the contour of Y below the turning point (see below) */
    double u2;      /* there, the lower saddle at u2 = 2 atanh(|A| / nu) */
}
sdl_ctx;

/* sinh x - x for real x, without cancellation for small |x| */
static double
_sd_sinh_minus_d(double x)
{
    double x2, t, s;
    int k;

    if (fabs(x) >= 0.5)
        return sinh(x) - x;

    /* x^3/3! + x^5/5! + ... (|x| < 1/2: below 2^-60 relative after
       the 10th term) */
    x2 = x * x;
    t = x * x2 / 6.0;
    s = t;
    for (k = 2; k <= 10; k++)
    {
        t *= x2 / ((2.0 * k) * (2.0 * k + 1.0));
        s += t;
    }
    return s;
}

/* the log of the tails beyond V, relative to |e^c| (nu and delta
   signed; anu = |nu|, adl = |delta|) */
static double
sdl_log_tails(const sdl_ctx * c, double V)
{
    double aA = c->aA;

    if (c->vertical)
    {
        if (!(aA > c->adl))
            return HUGE_VAL;
        return _acb_hypgeom_sd_logaddexp(log(2.0 * SD_PI) - 2.0 * aA * V * V / (1.0 + V * V),
            log(2.0 * sqrt(SD_PI / (2.0 * (aA - c->adl)))) - 2.0 * aA + c->adl);
    }
    else
    {
        /* (cosh U - 1 and sinh U - U without cancellation: V is as
           small as 2^-50 for large |A|) */
        double U = 2.0 * atanh(V), sh = sinh(U), ch = cosh(U), h, chm1, shmu, g, dg, res = -HUGE_VAL;
        int side;

        h = sinh(0.5 * U);
        chm1 = 2.0 * h * h;
        shmu = _sd_sinh_minus_d(U);

        for (side = 0; side < 2; side++)
        {
            double sn = side ? -c->nu : c->nu, sd = side ? -c->dl : c->dl;
            g = aA * chm1 - sn * shmu - sd * sh;
            dg = aA * sh - sn * chm1 - sd * ch;
            if (side == 0 && c->half)
            {
                /* (the rest of the contour from U, see the half case) */
                if (!(U < c->u2))
                    return HUGE_VAL;
                res = _acb_hypgeom_sd_logaddexp(res, -g + log(c->u2 - U + SD_PI + 1.0 / c->anu));
                continue;
            }
            if (!(dg > 0.0))
                return HUGE_VAL;
            res = _acb_hypgeom_sd_logaddexp(res, -g - log(dg));
        }
        return res;
    }
}

static double
sdl_log_bound_cb(const void * vctx, double K, double r, double V)
{
    const sdl_ctx * c = vctx;
    double t = _acb_hypgeom_sd_series_log_trunc(c->aA * (1.0 - SDS_SLACK), c->anu * (1.0 + SDS_SLACK), c->adl * (1.0 + SDS_SLACK), K, r, V);
    if (t == HUGE_VAL)
        return t;
    return _acb_hypgeom_sd_logaddexp(t, sdl_log_tails(c, V));
}

/* the index of the valley at height y: SD_PLUS(k) if cos(arg alpha + y)
   < 0, SD_MINUS(k) if cos(arg alpha - y) > 0 (with a margin), else -1e9 */
static int
sdl_valley(int type, double y, double aarg)
{
    double k;

    if (type == SD_PLUS)
    {
        if (!(cos(aarg + y) < -0.2))
            return -1000000000;
        k = floor((y - SD_PI + aarg) / (2.0 * SD_PI) + 0.5);
    }
    else
    {
        if (!(cos(aarg - y) > 0.2))
            return -1000000000;
        k = floor((y - aarg) / (2.0 * SD_PI) + 0.5);
    }
    return (fabs(k) < 1e6) ? (int) k : -1000000000;
}

static int
sdl_match(sd_end e, int type, int k)
{
    return e.type == type && e.k == k;
}

/* A = +- sqrt(nu^2 - 4 alpha^2) (sign: + for the vertical segment),
   |A|, A^2 and log |z_s|, |z_s| = |nu + A| / (2 |alpha|) = 2 |alpha| / |nu - A|
   (whichever does not cancel), for alpha real or imaginary and nu real */
static int
sdl_A_lq(arb_t A, arb_t aA, arb_t A2, arb_t lq, const acb_t alpha, const acb_t nu,
    int vertical, int alpha_real, double nud, double Ad, slong prec)
{
    arb_t t, u;
    int ok = 0;

    arb_init(t);
    arb_init(u);

    arb_mul(A2, acb_realref(nu), acb_realref(nu), prec);
    if (alpha_real)
        arb_mul(u, acb_realref(alpha), acb_realref(alpha), prec);
    else
    {
        arb_mul(u, acb_imagref(alpha), acb_imagref(alpha), prec);
        arb_neg(u, u);
    }
    arb_submul_ui(A2, u, 4, prec);
    if (!arb_is_positive(A2))
        goto cleanup;
    arb_sqrt(aA, A2, prec);
    arb_set(A, aA);
    if (!vertical)
        arb_neg(A, A);

    arb_hypot(u, acb_realref(alpha), acb_imagref(alpha), prec);
    arb_mul_2exp_si(u, u, 1);
    if (fabs(nud + (vertical ? Ad : -Ad)) >= fabs(nud - (vertical ? Ad : -Ad)))
    {
        arb_add(t, acb_realref(nu), A, prec);
        arb_abs(t, t);
        arb_div(lq, t, u, prec);
    }
    else
    {
        arb_sub(t, acb_realref(nu), A, prec);
        arb_abs(t, t);
        arb_div(lq, u, t, prec);
    }
    arb_log(lq, lq, prec);
    ok = arb_is_finite(lq);

cleanup:
    arb_clear(t);
    arb_clear(u);
    return ok;
}

int
_acb_hypgeom_sd_series_line_real_impl(arb_t res, mag_t imerr, int * m, int * imag, const acb_t alpha, const acb_t nu,
    sd_end a, sd_end b, slong prec)
{
    double ar, ai, aarg, aabs, nud, A2, Ad, y = 0.0, wre = 0.0, mag, r, V, lead, target;
    int sA, kk, vertical = 0, sign = 0, found = 0, nusign = 1, half = 0;
    slong K, wp, mm = 0;
    sdl_ctx ctx;

    if (!acb_is_real(nu) || !acb_is_finite(alpha) || !acb_is_finite(nu))
        return 0;
    if (!arb_is_zero(acb_realref(alpha)) && !arb_is_zero(acb_imagref(alpha)))
        return 0;
    if ((a.type != SD_PLUS && a.type != SD_MINUS) || (b.type != SD_PLUS && b.type != SD_MINUS))
        return 0;

    ar = arf_get_d(arb_midref(acb_realref(alpha)), ARF_RND_NEAR);
    ai = arf_get_d(arb_midref(acb_imagref(alpha)), ARF_RND_NEAR);
    nud = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR);
    aabs = hypot(ar, ai);
    aarg = atan2(ai, ar);
    if (!(aabs > 0.0) || !(aabs < 1e300) || !(fabs(nud) < 1e300))
        return 0;

    /* A^2 = nu^2 - 4 alpha^2, with alpha^2 = +- |alpha|^2 */
    A2 = nud * nud - 4.0 * ((ai == 0.0) ? aabs * aabs : -aabs * aabs);
    if (!(A2 > 1e-6 * (nud * nud + aabs * aabs)))
        return 0;
    Ad = sqrt(A2);
    /* (where the search for K fails, as measured: see
       _acb_hypgeom_sd_series_cost_quick, here with a margin of 10 percent; the
       failed search costs as much as the series at 64 bits) */
    {
        double q = fabs(nud) / Ad;
        /* (no margin below 128 bits, where the failed search for K
           costs as much as the quadrature: K_{100 + 1/3}(110) at 30
           bits, 146 us against 60) */
        if (!(Ad >= ((prec < 128) ? 1.0 : 0.9) * (2.2 + 1.9 * q + 0.95 * q * q) * (prec + 12.0)))
            return 0;
    }
    if (!(4.0 * Ad > 0.3 * prec))
        return 0;

    /* the saddles e^(w_s) = (nu + A) / (2 alpha), A = +- sqrt(A^2), on the
       lines Im w = y = arg(nu + A) - arg(alpha) + 2 pi k, a multiple of
       pi/2; the sign of nu + A from nu - A (the larger in absolute value)
       if they differ much: (nu + A)(nu - A) = 4 alpha^2 */
    for (sA = -1; sA <= 1 && !found; sA += 2)
    {
        double A = sA * Ad, yb;

        if (fabs(nud + A) >= fabs(nud - A))
            nusign = (nud + A > 0.0) ? 1 : -1;
        else
            nusign = (((ai == 0.0) ? 1.0 : -1.0) * (nud - A) > 0.0) ? 1 : -1;
        wre = log(fabs(nud + A) >= fabs(nud - A) ? fabs(nud + A) / (2.0 * aabs) : 2.0 * aabs / fabs(nud - A));
        yb = ((nusign > 0) ? 0.0 : SD_PI) - aarg;

        vertical = (A > 0.0);

        /* the half case (exact alpha > 0 and nu > 0, |A| < nu): H1 or H2
           through the dominant saddle on the real line; (with binary
           splitting at a rational point, the planned contour costs less
           from about 8000 bits: Y_nu(13 nu / 256), nu ~ 2^32 or 2^64:
           1000 bits 440, 590 -> 150, 90 us; 4096 bits 1.9, 1.7 -> 1.4,
           0.7 ms; 8192 bits 4.8, 3.8 -> 5.8, 2.8 ms; 16384 bits 15, 11 ->
           31, 14 ms) */
        if (!vertical && imerr != NULL && ai == 0.0 && ar > 0.0 && nud > 0.0
            && Ad < nud * (1.0 - 1e-6) && acb_is_exact(alpha) && acb_is_exact(nu)
            && fabs(yb) < 1e-9
            && (prec < 6000 || _acb_hypgeom_sd_series_rational_choice(alpha, nu, prec, 1) == 0))
        {
            int kl = sdl_valley(SD_MINUS, 0.0, aarg);
            int k0 = sdl_valley(SD_PLUS, SD_PI, aarg), k1 = sdl_valley(SD_PLUS, -SD_PI, aarg);

            y = 0.0;
            if (sdl_match(a, SD_MINUS, kl) && (sdl_match(b, SD_PLUS, k0) || sdl_match(b, SD_PLUS, k1)))
                found = 1, sign = 1, half = 1;
            else if (sdl_match(b, SD_MINUS, kl) && (sdl_match(a, SD_PLUS, k0) || sdl_match(a, SD_PLUS, k1)))
                found = 1, sign = -1, half = 1;
            continue;
        }

        /* (|A| > |nu|: certain for imaginary alpha, where
           A^2 = nu^2 + 4 |alpha|^2, also when the doubles do not show
           it, for |nu| much larger than |alpha|) */
        if (!vertical && !(Ad > fabs(nud) * (1.0 + 1e-6)) && !(ai != 0.0 && Ad >= fabs(nud)))
            continue;

        for (kk = -3; kk <= 3 && !found; kk++)
        {
            y = yb + 2.0 * SD_PI * kk;

            if (!vertical)
            {
                int kl = sdl_valley(SD_MINUS, y, aarg), kr = sdl_valley(SD_PLUS, y, aarg);
                if (sdl_match(a, SD_MINUS, kl) && sdl_match(b, SD_PLUS, kr))
                    found = 1, sign = 1;
                else if (sdl_match(b, SD_MINUS, kl) && sdl_match(a, SD_PLUS, kr))
                    found = 1, sign = -1;
            }
            else
            {
                /* the rays in the direction of the sign of nu */
                int type = (nud >= 0.0) ? SD_PLUS : SD_MINUS, kb, kt;
                kb = sdl_valley(type, y - SD_PI, aarg);
                kt = sdl_valley(type, y + SD_PI, aarg);
                if (kb != kt && kb > -1000000000 && kt > -1000000000)
                {
                    if (sdl_match(a, type, kb) && sdl_match(b, type, kt))
                        found = 1, sign = 1;
                    else if (sdl_match(b, type, kb) && sdl_match(a, type, kt))
                        found = 1, sign = -1;
                }
            }
        }
    }

    if (!found)
        return 0;

    mm = (slong) floor(2.0 * y / SD_PI + 0.5);
    if (!(fabs(2.0 * y / SD_PI - mm) < 1e-9))
        return 0;

    {
        acb_t A, S, nuc, dlc, ka, am, nm, Ab;
        arb_t t, u, U, g, dg, sh, ch, v, aA, c, lq, aAb, A2b, lqb, Gb, Gc;
        fmpq_t q, kq, nq, Aq, dq;
        mag_t err, e1, tau;
        slong bpr;
        int ok = 0, side, rat;
        int inexact = !acb_is_exact(alpha) || !acb_is_exact(nu);
        double dld = 0.0;

        acb_init(A); acb_init(S); acb_init(nuc); acb_init(dlc); acb_init(ka);
        acb_init(am); acb_init(nm); acb_init(Ab);
        arb_init(t); arb_init(u); arb_init(U); arb_init(g); arb_init(dg); arb_init(sh); arb_init(ch);
        arb_init(v); arb_init(aA); arb_init(c); arb_init(lq);
        arb_init(aAb); arb_init(A2b); arb_init(lqb); arb_init(Gb); arb_init(Gc);
        mag_init(tau);

        /* (inexact alpha and nu: the series at the midpoints, the bounds
           on the balls, and the propagated error as in _acb_hypgeom_sd_series_piece) */
        acb_get_mid(am, alpha);
        acb_get_mid(nm, nu);
        fmpq_init(q); fmpq_init(kq); fmpq_init(nq); fmpq_init(Aq); fmpq_init(dq);
        mag_init(err); mag_init(e1);

        /* the expansion point: the saddle, or, for alpha and nu of few
           bits at high precision, w~ = log q + i m pi / 2 with a
           rational q > 0 near |z_s| (sd_rational.c): with kappa =
           alpha i^m (real), A = phi''(w~) = kappa (q - (-1)^m / q) and
           delta = phi'(w~) = kappa (q + (-1)^m / q) - nu, which the
           convergent makes |delta| <= 1/4 or so */
        rat = (inexact || half) ? 0 : _acb_hypgeom_sd_series_rational_choice(alpha, nu, prec, 1);
        if (rat)
        {
            arb_t z0, xs;
            arb_init(z0);
            arb_init(xs);

            acb_mul_i_pow_si(ka, alpha, mm);
            arf_get_fmpq(kq, arb_midref(acb_realref(ka)));
            arf_get_fmpq(nq, arb_midref(acb_realref(nu)));

            /* |z_s| and xs = |kappa| (1 + 1/|z_s|^2) (|d delta / dq|);
               |z_s| as a ball accurate to 2^-64 / xs, so that the
               convergent gives |delta| <= 1/4 also for large alpha and
               nu (a double approximation of |z_s| would leave delta of
               the size of 2^-53 xs) */
            {
                slong zp = 64 + 2 * (slong) log2(fabs(nud) + Ad + 2.0);
                if (sdl_A_lq(g, dg, sh, ch, alpha, nu, vertical, ai == 0.0, nud, Ad, zp))
                    arb_exp(z0, ch, zp);
                else
                    arb_indeterminate(z0);
            }
            arb_one(xs);
            arb_div(xs, xs, z0, 64);
            arb_sqr(xs, xs, 64);
            arb_add_ui(xs, xs, 1, 64);
            arb_abs(t, acb_realref(ka));
            arb_mul(xs, xs, t, 64);
            if (!_acb_hypgeom_sd_rational_convergent(q, z0, xs))
                rat = 0;
            if (rat)
            {
                fmpq_inv(Aq, q);
                if (mm % 2 != 0)
                    fmpq_neg(Aq, Aq);
                fmpq_add(dq, q, Aq);
                fmpq_sub(Aq, q, Aq);
                fmpq_mul(Aq, Aq, kq);
                fmpq_mul(dq, dq, kq);
                fmpq_sub(dq, dq, nq);
                if ((fmpq_sgn(Aq) > 0) != vertical || fmpq_is_zero(Aq))
                    rat = 0;
                else
                {
                    Ad = fabs(fmpq_get_d(Aq));
                    dld = fmpq_get_d(dq);
                    wre = log(fmpq_get_d(q));
                }
            }
            arb_clear(z0);
            arb_clear(xs);
        }

        /* the plan: K, r, V, with the tolerance relative to e^c as for a
           piece (the first term is b_1 sqrt(pi)) */
        ctx.aA = Ad;
        ctx.anu = fabs(nud);
        ctx.adl = fabs(dld);
        ctx.nu = nud;
        ctx.dl = dld;
        ctx.vertical = vertical;
        ctx.half = half;
        ctx.u2 = half ? 2.0 * atanh(Ad / fabs(nud)) : 0.0;
        lead = 0.5 * log(2.0 / Ad) + 0.5 * log(SD_PI);
        target = lead - (prec + 5.0) * SD_LN2 - log(8.0);
        K = _acb_hypgeom_sd_series_choose(&r, &V, sdl_log_bound_cb, &ctx,
            4.0 / 3.0 * fabs(nud) * (1.0 + SDS_SLACK), 2.0 * Ad * (1.0 - SDS_SLACK), 4.0 * Ad * (1.0 - SDS_SLACK),
            0.97, target, 8 * prec + 200);
        if (K == 0)
            goto cleanup;

        /* (close to the boundary of the region where the series applies,
           near a turning point, the number of terms grows steeply as r
           approaches V; at high precision the planned contour, with the
           series at the turning point, then costs less: J_nu(nu - 2048
           nu^(1/3)), nu ~ 2^32, 10^5 bits: K = 3.4 prec, 3.3 -> 2.1 s;
           at K = 1.6 to 2.6 prec the two are within 25%; from 20000
           bits, as measured: from SD_TURN_PREC, J_nu, nu ~ 2^14 11/8, at
           4096 bits 1.7 times slower) */
        if (prec >= 20000 && K > 3 * prec)
            goto cleanup;

        /* (the absolute error of c = A - nu log|z|, of size up to mag, is
           the relative error of e^c) */
        mag = Ad + fabs(nud) * fabs(wre) + 2.0;
        wp = prec + 10 + (slong) log2(mag) + 2 * FLINT_BIT_COUNT(K);

        acb_set_arb(nuc, acb_realref(nm));

        if (rat)
        {
            /* A, delta, and log q */
            arb_set_fmpq(acb_realref(A), Aq, wp + 10);
            arb_abs(aA, acb_realref(A));
            arb_set_fmpq(acb_realref(dlc), dq, wp + 10);
            arb_set_fmpq(lq, q, wp + 10);
            arb_log(lq, lq, wp + 10);
        }
        else
        {
            if (!sdl_A_lq(acb_realref(A), aA, t, lq, am, nm, vertical, ai == 0.0, nud, Ad, wp + 10))
                goto cleanup;
        }

        /* c = A - nu log |z| */
        arb_mul(t, lq, acb_realref(nm), wp + 10);
        arb_sub(c, acb_realref(A), t, wp);

        /* on the balls: |A|, the derivatives of Re c, and of log b_1 */
        if (inexact)
        {
            acb_t da, dn, h;

            acb_init(da); acb_init(dn); acb_init(h);
            if (!sdl_A_lq(acb_realref(Ab), aAb, A2b, lqb, alpha, nu, vertical, ai == 0.0, nud, Ad, 64))
            {
                acb_clear(da); acb_clear(dn); acb_clear(h);
                goto cleanup;
            }
            acb_sub(da, alpha, am, 64);
            acb_sub(dn, nu, nm, 64);

            /* (A(p) - A(m)) A = nu d nu - 4 alpha d alpha (real) */
            acb_mul(h, alpha, da, 64);
            acb_mul_2exp_si(h, h, 2);
            acb_neg(h, h);
            acb_addmul(h, nu, dn, 64);
            arb_div(g, acb_realref(h), acb_realref(Ab), 64);
            arb_get_mag(e1, g);
            mag_hypot(err, arb_radref(acb_realref(nu)), arb_radref(acb_imagref(nu)));
            _acb_hypgeom_sd_series_inexact_tau(tau, A, nm, e1, err, K);

            /* Gamma_b = -(A(p) - A(m)) / (2A) */
            arb_div(Gb, acb_realref(h), A2b, 64);
            arb_mul_2exp_si(Gb, Gb, -1);
            arb_neg(Gb, Gb);

            /* Re (c(p) - c(m)) in Re (2 sinh(w_s) d alpha) - log |z_s| d nu,
               w_s = log |z_s| + i m pi / 2 */
            arb_set(acb_realref(h), lqb);
            arb_const_pi(acb_imagref(h), 64);
            arb_mul_si(acb_imagref(h), acb_imagref(h), mm, 64);
            arb_mul_2exp_si(acb_imagref(h), acb_imagref(h), -1);
            acb_sinh(h, h, 64);
            acb_mul(h, h, da, 64);
            acb_mul_2exp_si(h, h, 1);
            arb_set(Gc, acb_realref(h));
            arb_submul(Gc, lqb, acb_realref(dn), 64);

            acb_clear(da); acb_clear(dn); acb_clear(h);
        }
        else
        {
            arb_set(acb_realref(Ab), acb_realref(A));
            arb_set(aAb, aA);
        }

        /* (the contour: |A| > |nu + delta| for the convexity on the line,
           |A| > |delta| for the rays) */
        arb_add(t, acb_realref(nu), acb_realref(dlc), 30);
        arb_abs(t, vertical ? acb_realref(dlc) : t);
        arb_sub(t, aAb, t, 30);
        if (!half && !arb_is_positive(t))
            goto cleanup;

        /* the normalized series and E1 + E3 */
        if (rat)
        {
            fmpzi_t ai_, ni_, ci_;
            fmpz_t D;

            fmpzi_init(ai_); fmpzi_init(ni_); fmpzi_init(ci_);
            fmpz_init(D);
            fmpz_lcm(D, fmpq_denref(Aq), fmpq_denref(nq));
            fmpz_lcm(D, D, fmpq_denref(dq));
            fmpz_divexact(fmpzi_realref(ai_), D, fmpq_denref(Aq));
            fmpz_mul(fmpzi_realref(ai_), fmpzi_realref(ai_), fmpq_numref(Aq));
            fmpz_divexact(fmpzi_realref(ni_), D, fmpq_denref(nq));
            fmpz_mul(fmpzi_realref(ni_), fmpzi_realref(ni_), fmpq_numref(nq));
            fmpz_divexact(fmpzi_realref(ci_), D, fmpq_denref(dq));
            fmpz_mul(fmpzi_realref(ci_), fmpzi_realref(ci_), fmpq_numref(dq));
            _acb_hypgeom_sd_series_sum_rational(S, ai_, ni_, ci_, D, K,
                FLINT_MIN(wp, prec + 14 + 2 * FLINT_BIT_COUNT(K)), rat == 2);
            fmpzi_clear(ai_); fmpzi_clear(ni_); fmpzi_clear(ci_);
            fmpz_clear(D);
        }
        else
        {
            _acb_hypgeom_sd_series_sum(S, A, nuc, K, FLINT_MIN(wp, prec + 14 + 2 * FLINT_BIT_COUNT(K)));
        }
        if (!acb_is_finite(S))
            goto cleanup;
        {
            acb_t nub;
            acb_init(nub);
            acb_set_arb(nub, acb_realref(nu));
            ok = _acb_hypgeom_sd_series_bound_trunc(err, Ab, nub, rat ? dlc : NULL, K, r, V);
            acb_clear(nub);
            if (!ok)
                goto cleanup;
            ok = 0;
        }
        arb_set(res, acb_realref(S));   /* (the value is real) */
        arb_add_error_mag(res, tau);

        /* times sqrt(2 pi / |A|) (b_1 sqrt(pi), b_1 = sqrt(2/|A|) along
           the contour from its first end: 1 (horizontal) or i (vertical)),
           and e^(Gamma_b) */
        arb_const_pi(t, wp);
        arb_div(t, t, aA, wp);
        arb_mul_2exp_si(t, t, 1);
        arb_sqrt(t, t, wp);
        arb_mul(res, res, t, wp);
        if (inexact)
        {
            arb_exp(t, Gb, wp);
            arb_mul(res, res, t, wp);
        }

        /* + sqrt(2 pi / |A|) (E1 + E3) on the balls */
        arb_const_pi(t, 30);
        arb_div(t, t, aAb, 30);
        arb_mul_2exp_si(t, t, 1);
        arb_sqrt(t, t, 30);
        arb_get_mag(e1, t);
        mag_mul(err, err, e1);
        arb_add_error_mag(res, err);

        /* the rest, relative to |e^c| (g is computed to an absolute
           accuracy of about 2^-30, its terms being of the size of |A| and
           |nu|: an error of 1 in g is a factor e in the bound) */
        bpr = 30 + (slong) log2(fabs(nud) + Ad + 2.0);
        mag_zero(err);
        arb_set_d(v, V);
        if (vertical)
        {
            /* 2 pi exp(-2 |A| V^2 / (1 + V^2))
               + 2 e^(-2|A| + |delta|) sqrt(pi / (2 (|A| - |delta|))) */
            arb_mul(u, v, v, bpr);
            arb_add_ui(g, u, 1, bpr);
            arb_div(u, u, g, bpr);
            arb_mul(u, u, aAb, bpr);
            arb_mul_2exp_si(u, u, 1);
            arb_neg(u, u);
            arb_exp(u, u, bpr);
            arb_const_pi(g, bpr);
            arb_mul_2exp_si(g, g, 1);
            arb_mul(u, u, g, bpr);
            arb_get_mag(e1, u);
            mag_add(err, err, e1);
            arb_abs(dg, acb_realref(dlc));
            arb_sub(g, aAb, dg, bpr);
            arb_mul_2exp_si(g, g, 1);
            arb_const_pi(u, bpr);
            arb_div(g, u, g, bpr);
            arb_sqrt(g, g, bpr);
            arb_mul_2exp_si(u, aAb, 1);
            arb_sub(u, dg, u, bpr);
            arb_exp(u, u, bpr);
            arb_mul(u, u, g, bpr);
            arb_mul_2exp_si(u, u, 1);
            arb_get_mag(e1, u);
            mag_add(err, err, e1);
        }
        else
        {
            /* on each side e^-g(U) / g'(U), U = 2 atanh V,
               g = |A| (cosh U - 1) -+ nu (sinh U - U) -+ delta sinh U,
               g' = |A| sinh U -+ nu (cosh U - 1) -+ delta cosh U */
            arb_atanh(U, v, bpr);
            arb_mul_2exp_si(U, U, 1);
            arb_sinh_cosh(sh, ch, U, bpr);
            for (side = 0; side < 2; side++)
            {
                arb_t dd;
                arb_init(dd);
                arb_set_round(t, acb_realref(nu), bpr);
                arb_set_round(dd, acb_realref(dlc), bpr);
                if (side)
                {
                    arb_neg(t, t);
                    arb_neg(dd, dd);
                }
                arb_sub_ui(u, ch, 1, bpr);
                arb_mul(g, aAb, u, bpr);
                arb_mul(dg, aAb, sh, bpr);
                arb_submul(dg, t, u, bpr);
                arb_submul(dg, dd, ch, bpr);
                arb_sub(u, sh, U, bpr);
                arb_submul(g, t, u, bpr);
                arb_submul(g, dd, sh, bpr);
                arb_clear(dd);
                if (side == 0 && half)
                {
                    /* e^-g(U) (u2 - U + pi + 1/nu), for U < u2 =
                       2 atanh(|A| / nu) */
                    arb_div(u, aAb, acb_realref(nu), bpr);
                    arb_atanh(u, u, bpr);
                    arb_mul_2exp_si(u, u, 1);
                    arb_sub(u, u, U, bpr);
                    if (!arb_is_positive(u))
                        goto cleanup;
                    arb_const_pi(dg, bpr);
                    arb_add(u, u, dg, bpr);
                    arb_inv(dg, acb_realref(nu), bpr);
                    arb_add(u, u, dg, bpr);
                    arb_neg(g, g);
                    arb_exp(g, g, bpr);
                    arb_mul(g, g, u, bpr);
                    arb_get_mag(e1, g);
                    mag_add(err, err, e1);
                    mag_set(imerr, e1);
                    continue;
                }
                if (!arb_is_positive(dg))
                    goto cleanup;
                arb_neg(g, g);
                arb_exp(g, g, bpr);
                arb_div(g, g, dg, bpr);
                arb_get_mag(e1, g);
                mag_add(err, err, e1);
            }
        }
        arb_add_error_mag(res, err);

        arb_exp(t, c, wp);
        arb_mul(res, res, t, prec + 10);
        if (half)
        {
            /* the part of the rest that is not real, times |e^c| */
            arb_get_mag(e1, t);
            mag_mul(imerr, imerr, e1);
        }
        if (inexact)
        {
            arb_exp(t, Gc, wp);
            arb_mul(res, res, t, prec + 10);
        }
        if (sign < 0)
            arb_neg(res, res);

        /* e^(i Im c) = e^(-i nu y), y = m pi / 2 */
        *m = (int) mm;
        *imag = vertical;
        ok = arb_is_finite(res);

cleanup:
        acb_clear(A); acb_clear(S); acb_clear(nuc); acb_clear(dlc); acb_clear(ka);
        acb_clear(am); acb_clear(nm); acb_clear(Ab);
        arb_clear(t); arb_clear(u); arb_clear(U); arb_clear(g); arb_clear(dg); arb_clear(sh); arb_clear(ch);
        arb_clear(v); arb_clear(aA); arb_clear(c); arb_clear(lq);
        arb_clear(aAb); arb_clear(A2b); arb_clear(lqb); arb_clear(Gb); arb_clear(Gc);
        mag_clear(tau);
        fmpq_clear(q); fmpq_clear(kq); fmpq_clear(nq); fmpq_clear(Aq); fmpq_clear(dq);
        mag_clear(err); mag_clear(e1);
        return ok;
    }
}

int
_acb_hypgeom_sd_series_line_real(arb_t res, int * m, int * imag, const acb_t alpha, const acb_t nu,
    sd_end a, sd_end b, slong prec)
{
    return _acb_hypgeom_sd_series_line_real_impl(res, NULL, m, imag, alpha, nu, a, b, prec);
}
