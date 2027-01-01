/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Fable 5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* The cost model of the Bessel dispatcher (bessel.c), in double precision. */

#include "acb_hypgeom/bessel_impl.h"

/* log Gamma(x) for x > 0, roughly (these estimates are evaluated on
   every call of the functions, so that their cost matters at low
   precision) */
static double
d_lgamma(double x)
{
    if (x < 8.0)
        return lgamma(x);
    return (x - 0.5) * log(x) - x + 0.9189385332046727 + 1.0 / (12.0 * x);
}

/* Re log Gamma(x + iy), roughly: Stirling's formula after shifting the
   argument to the right.  For x < 1/2, the reflection formula without
   the factor pi / sin(pi (x + iy)) unless regularize is zero: with
   regularize set, this is the size of Gamma away from its poles and
   zeros, which is what matters for the terms of a series at (or near)
   an integer order. */
static double
d_lgamma_re(double x, double y, int regularize)
{
    double s = 0.0, r2;

    if (x < 0.5)
    {
        s = -d_lgamma_re(1.0 - x, -y, 0);
        if (!regularize || fabs(y) > 0.5)
        {
            double sn = sin(3.14159265358979323846 * x);
            double ay = 3.14159265358979323846 * fabs(y);
            /* log |sin(pi (x + iy))| */
            s += 1.1447298858494002
                - ((ay > 20.0) ? ay - 0.6931471805599453
                               : 0.5 * log(fmax(sn * sn + sinh(ay) * sinh(ay), 1e-300)));
        }
        return s;
    }

    if (y == 0.0)
        return d_lgamma(x);

    while (x < 8.0)
    {
        s -= 0.5 * log(x * x + y * y);
        x += 1.0;
    }

    r2 = x * x + y * y;
    return s + (x - 0.5) * 0.5 * log(r2) - y * atan2(y, x) - x
        + 0.9189385332046727 + x / (12.0 * r2);
}

double
_acb_hypgeom_d_lgamma_re(double x, double y, int regularize)
{
    return d_lgamma_re(x, y, regularize);
}

/* Re(xi), xi = s - nu log((nu + s) / w), s = sqrt(nu^2 - w^2) on the
   branch continuous with s = nu at w = 0: the exponent of the
   leading-order (Debye) approximations, J_nu(w) ~ e^xi for |nu| > |w|
   and of size e^|Re xi| in the oscillatory region, Y_nu(w) of size
   e^|Re xi|, and I_nu(z) ~ e^xi, K_nu(z) ~ e^-xi with w = iz. */
double
_acb_hypgeom_bessel_debye_re(double nr, double ni, double wr, double wi)
{
    double qr, qi, m, sr, si, ur, ui, d;

    qr = (nr - ni) * (nr + ni) - (wr - wi) * (wr + wi);
    qi = 2.0 * (nr * ni - wr * wi);
    m = hypot(qr, qi);
    sr = sqrt(0.5 * fmax(m + qr, 0.0));
    si = sqrt(0.5 * fmax(m - qr, 0.0));
    if (qi < 0.0)
        si = -si;
    if (sr * nr + si * ni < 0.0)
    {
        sr = -sr;
        si = -si;
    }

    ur = nr + sr;
    ui = ni + si;
    m = hypot(ur, ui);
    if (!(m > 0.0))
        return sr;

    d = atan2(ui, ur) - atan2(wi, wr);
    if (d > 3.14159265358979323846)
        d -= 6.283185307179586;
    if (d < -3.14159265358979323846)
        d += 6.283185307179586;

    return sr - (nr * (log(m) - log(hypot(wr, wi))) - ni * d);
}

/* Re(eta), eta = s + nu log(z / (nu + s)), s = sqrt(nu^2 + z^2) with
   Re(s) >= 0: I_nu(z) ~ e^eta and K_nu(z) ~ e^(-eta) (up to algebraic
   factors) for Re(nu) >= 0 and |arg(z) - arg(nu)| < pi / 2 [DLMF
   10.41(iv)], which includes z > 0 with any order in the right
   half-plane and on the imaginary axis: K_{i tau}(x) is of the size
   e^(-pi tau / 2) for x <= tau.  (This is Re(xi) + pi Im(nu) / 2 with
   the xi above at w = i z, where the difference of the arguments in
   xi is not reduced.) */
double
_acb_hypgeom_bessel_debye_eta_re(double nr, double ni, double zr, double zi)
{
    double qr, qi, m, sr, si, ur, ui;

    qr = (nr - ni) * (nr + ni) + (zr - zi) * (zr + zi);
    qi = 2.0 * (nr * ni + zr * zi);
    m = hypot(qr, qi);
    sr = sqrt(0.5 * fmax(m + qr, 0.0));
    si = sqrt(0.5 * fmax(m - qr, 0.0));
    if (qi < 0.0)
        si = -si;

    ur = nr + sr;
    ui = ni + si;
    m = hypot(ur, ui);
    if (!(m > 0.0))
        return sr;

    return sr + nr * (log(hypot(zr, zi)) - log(m)) - ni * (atan2(zi, zr) - atan2(ui, ur));
}

/* The cancellation (in bits) of the series 0F1(nu + 1; -z^2/4) of J_nu(z)
   in the implementation of J (acb_hypgeom_bessel_j_nointegration), from
   nu = nr + ni i, z = a + b i (rounded down): the classical estimate
   (|z| - |Im z|) / log 2, and for larger orders the growth of the terms
   to their peak, with the size of J against the first term; shared with
   the estimates of the dispatcher (series_cancellation) */
double
_acb_hypgeom_bessel_j_series_loss(double nr, double ni, double a, double b)
{
    slong cancellation, k, kmax;
    double zz = sqrt(a * a + b * b), nn = hypot(nr, ni);
    double kp, kmaxd, growth = 0.0, r, sum = 0.0;
    int pole;

    /* the classical estimate (|z| - |Im z|) / log 2 bits, and for
       larger orders the growth of the terms (z^2/4)^k / (k! (nu+1)_k)
       of the 0F1 series up to their peak (a few bits extra for the
       oscillation) */
    cancellation = (zz - fabs(b)) * 1.44269504088896;

    /* (kp in a form without cancellation for |nu| >> |z|) */
    kp = 0.5 * zz * zz / (sqrt(nn * nn + zz * zz) + nn);

    /* the peak: beyond the near-pole of (nu+1)_k for negative Re nu
       (where the terms grow again, to a size that matters only if
       |z| is not small compared to |nu|) */
    pole = (nr < 0.0 && zz > -0.5 * nr);
    kmaxd = kp + 2.0 + (pole ? 2.0 * (-nr) : 0.0);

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
                    - (d_lgamma_re(nr + 1.0 + K, ni, 0) - d_lgamma_re(nr + 1.0, ni, 0));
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

    return (double) cancellation;
}

/* log of the absolute value of the k-th term (z/2)^(2k +- nu) /
   (k! Gamma(k +- nu + 1)) of the series for J and I (sign = 1) or of
   the series with -nu which Y and K also need (sign = -1) */
static double
series_log_term(const bessel_model * B, double k, int sign)
{
    return 2.0 * k * B->lz + sign * (B->nr * B->lz - B->ni * B->az) - d_lgamma(k + 1.0)
        - d_lgamma_re(k + 1.0 + sign * B->nr, sign * B->ni, 1);
}

/* x - y for logarithms x, y which may be large (|nu| log |nu| for large
   orders): less the rounding errors of their evaluation in double
   precision, which are not cancellation */
static double
_log_diff(double x, double y)
{
    return x - y - 1e-13 * (fabs(x) + fabs(y));
}

/* The cancellation (in bits) which the series must absorb through its
   working precision: the largest term relative to the function, whose
   size is estimated by the Debye approximations (so that this also
   accounts for J being exponentially small beyond the turning point,
   where the alternating series loses twice the growth of its terms,
   and for the series of K and Y with large orders, which do not cancel
   as long as their terms decrease). */
static double
series_cancellation(int kind, bessel_model * B)
{
    double zre = fabs(B->zr), zim = fabs(B->zi), num = B->num, zn = B->zn;
    double cancel, lmax, lfun, x;

    /* the classical estimates: the terms grow to about e^|z|, while J
       and Y are of size e^|Im z|, I of size e^|Re z| and K of size
       e^(-Re z) */
    if (kind == KIND_K)
        cancel = 1.45 * (zn + B->zr);
    else
        cancel = 1.45 * (zn - ((kind == KIND_I) ? zre : zim));

    B->cancel_pos = B->cancel_neg = cancel;

    /* (the terms of the series for J and I decrease from the first one) */
    if ((kind == KIND_J || kind == KIND_I) && B->nser < 1.0 && B->nr >= 0.0)
        return 0.0;

    /* J of a large real order below the turning point at real z: the
       growth of the terms to the peak at K = nser and the size of J
       relative to the first term, in forms without the cancellation of
       the terms of size nu log nu in double precision (the general
       estimate below lost the difference: J_nu(z) for nu ~ 2^60, z ~ 2^40
       got 0 for about 6.4 10^5 bits, and took the series, minutes at 2
       10^5 bits) */
    if (kind == KIND_J && B->ni == 0.0 && B->zi == 0.0 && B->nr >= 1e6 && zn < num
        && num < 1e300 && zn > 1e-300)
    {
        double a = num + 1.0, K = floor(B->nser + 0.5), G, L, t, u1;

        /* G = 2 K log|z/2| - lgamma(K + 1) - (lgamma(a + K) - lgamma(a)),
           the difference by Stirling's formula */
        G = 2.0 * K * B->lz - d_lgamma(K + 1.0)
            - ((a + K - 0.5) * log1p(K / a) + K * log(a) - K
                + 1.0 / (12.0 * (a + K)) - 1.0 / (12.0 * a));
        G = fmax(G, 0.0);

        /* log(J / first term) ~ nu (sqrt(1 - t^2) - 1 - log((1 + sqrt(1 -
           t^2)) / 2)), t = |z| / nu, from the Debye approximation */
        t = zn / num;
        u1 = -t * t / (1.0 + sqrt(1.0 - t * t));   /* sqrt(1 - t^2) - 1 */
        L = num * (u1 - log1p(0.5 * u1));

        return fmax(1.465 * (G - L) + 6.0, 0.0);
    }

    /* (these are accurate for small orders; the estimates below are
       for Re(nu) >= 0, and have only been validated for orders close
       to the real axis, and for I and K with complex orders where
       there is eta) */
    if (num <= 2.0 || B->nr < 0.0 || (fabs(B->ni) > 0.05 * num && !B->have_eta)
        || !(num < 1e100 && zn < 1e100 && zn > 1e-100))
    {
        /* (J where the terms decrease from the first (the peak index
           nser below 1): the estimate of its implementation, which the
           series then takes the precision from; J_nu(z) for nu ~ 2^16
           to 2^40 and z ~ 2^8 with random phases (Re nu < 0 or far off
           the axis) had been 2 to 3.9 times slower by the classical
           estimate here.  Not beyond: there the implementation takes
           the expansion for large z, and its estimate without the size
           of J for Re nu < 0 took the series where the expansion or
           the integration cost less, J_nu(z) for nu ~ 16, z ~ 4096 at
           53 bits 3.5 times slower) */
        if (kind == KIND_J && B->nser < 1.0)
        {
            if ((B->zr == 0.0 && (B->intorder || (B->ni == 0.0 && B->nr > 0.0)))
                || (B->ni == 0.0 && B->nr > 0.25 * zn * zn))
                return 0.0;
            return fmax(_acb_hypgeom_bessel_j_series_loss(B->nr, B->ni, B->zr, B->zi), 0.0);
        }

        /* (Y at noninteger order: from J_nu and J_{-nu}, each series
           with its own cancellation, as below; with the classical
           estimate, Y_nu(13 nu / 16), nu = 2^17 (11 + 3i) / 8 + 1/4, at
           33220 bits took the series at 166000 bits, 4.3 s, against
           0.9 s at 33245 bits, which lose 20) */
        /* (and where the terms of both series decrease from the first
           ones, as for K below, without the classical estimate for each:
           Y_nu(z), nu ~ 2^40 e^(0.85i), z ~ 2^20 e^(-1.2i), at 53 bits took
           the integration, 350 us, for a series estimate of about 10^5
           bits, against 20 us by the series; not for huge orders, where
           sin(pi nu) does not come out finite and the series fails) */
        if (kind == KIND_Y && !B->intorder)
        {
            if (B->nr >= 0.0 && num > 2.0 && num < 1e15 && B->nser < 1.0 && zn < 0.5 * num)
                B->cancel_pos = B->cancel_neg = fmin(cancel, 1.45 * (zn + zim) * zn / num + 10.0);
            return 0.0;
        }

        /* (K with |z| < |nu| / 2, Re(nu) >= 0: the terms of both series
           decrease from the first ones, and K ~ Gamma(nu) (z/2)^(-nu) / 2
           is the size of the first term of the series with -nu, up to
           e^(+-z); K_nu(z) at nu ~ 2^40 (complex), |z| ~ 2^8 at 53 bits
           took the integration, 180 us, for an estimate of 511 bits
           against 20 us by the series at 120 bits) */
        if (kind == KIND_K && B->nr >= 0.0 && num > 2.0 && B->nser < 1.0
            && zn < 0.5 * num && !B->intorder)
            return fmin(cancel, 1.45 * (zn + B->zr) * zn / num + 10.0);

        if ((kind == KIND_J || kind == KIND_I) && B->nser >= 1.0 && num < 1e15)
        {
            double growth = 2.0 * B->nser * B->lz - d_lgamma(B->nser + 1.0)
                - (d_lgamma(B->nser + num + 1.0) - d_lgamma(num + 1.0));
            /* (at a complex order with negative real part, in place of
               the classical estimate, which does not apply there: the
               terms of size e^growth can cancel to about e^-growth
               relative to the first one; I_nu(x), nu ~ -96893 - 68432i,
               x ~ 11492, lost 720 bits for a growth of 397 bits, the
               classical estimate being 0, and took 2.3 ms against 0.9;
               nu ~ -1.4 10^8 + 3.6 10^8 i, z ~ 85700 e^(-0.24i): 17
               bits for a growth of 4, the classical estimate 3500) */
            if (B->nr < 0.0 && B->ni != 0.0)
                cancel = 2.9 * growth + 10.0;
            else
                cancel = fmin(cancel, 1.45 * growth + 10.0);
        }

        /* (and J below the turning point, where the sum is small
           compared to its first term: J ~ e^Re(xi) by the Debye
           approximation, also for complex orders, against the first
           term (z/2)^nu / Gamma(nu + 1): J_nu(13 nu / 16), nu = 2^20 (11 +
           3i) / 8 + 1/4, at 10^5 bits took the series at 433000 bits for
           an estimate of 333000 bits, which fell short, and then at
           866000 bits, 80 s) */
        if (kind == KIND_J && B->nr >= 0.0 && num > zn && B->xi != 0.0 && B->xi > -1e15)
        {
            double lf = _log_diff(B->xi, series_log_term(B, 0.0, 1));
            if (lf < 0.0)
                cancel -= 1.45 * lf;
        }

        /* (the same for I at a complex order outside the domain of
           eta: I ~ e^(xi +- pi Im(nu) / 2), + for arg z <= pi/2, as in
           asymp_model; I_nu(z) at nu ~ 2^24 (0.66 + 0.75i), z ~ 2^16
           (0.35 - 0.94i) at 53 bits: the series lost 125 bits for an
           estimate of 71, and with the second attempt took 220 us
           against 140 us by the integration) */
        if (kind == KIND_I && B->nr >= 0.0 && num > zn && B->xi != 0.0 && B->xi > -1e15
            && B->ni != 0.0)
        {
            double lI = B->xi + ((B->az <= 1.5707963267948966)
                ? 1.5707963267948966 : -1.5707963267948966) * B->ni;
            double lf = _log_diff(lI, series_log_term(B, 0.0, 1));
            if (lf < 0.0)
                cancel -= 1.45 * lf;
        }

        return fmax(cancel, 0.0);
    }

    x = B->xi;

    /* the largest term of the series with +nu: the first one or the one
       at the peak */
    lmax = series_log_term(B, 0.0, 1);
    if (B->nser >= 1.0)
        lmax = fmax(lmax, series_log_term(B, B->nser, 1));

    /* (a complex order: the ratio of the terms is |z|^2 / (4 k |k +- nu|),
       which can cross 1 three times, and not where it does for a real
       order: the largest term on a grid, refined; not if the ratio is
       below 1 from the first term on, since k |k + nu| increases and
       k |k - nu| >= |Im(nu)|) */
    if (B->have_eta && B->ni != 0.0)
    {
        int sign, i, bi;
        double kmax = 1.5 * (num + zn) + 10.0, lo, hi, best;

        for (sign = 1; sign >= -1; sign -= 2)
        {
            if (sign == -1 && kind != KIND_K)
                break;

            if (zn * zn < 4.0 * ((sign == 1) ? hypot(1.0 + B->nr, B->ni) : fabs(B->ni)))
                continue;

            bi = 0;
            best = -INFINITY;
            for (i = 0; i <= 24; i++)
            {
                double v = series_log_term(B, kmax * (i / 24.0) * (i / 24.0), sign);

                if (v > best)
                {
                    best = v;
                    bi = i;
                }
            }

            lo = kmax * (FLINT_MAX(bi - 1, 0) / 24.0) * (FLINT_MAX(bi - 1, 0) / 24.0);
            hi = kmax * (FLINT_MIN(bi + 1, 24) / 24.0) * (FLINT_MIN(bi + 1, 24) / 24.0);
            for (i = 0; i < 8; i++)
            {
                double m1 = lo + (hi - lo) / 3.0, m2 = hi - (hi - lo) / 3.0;

                if (series_log_term(B, m1, sign) < series_log_term(B, m2, sign))
                    lo = m1;
                else
                    hi = m2;
            }

            lmax = fmax(lmax, fmax(best, series_log_term(B, 0.5 * (lo + hi), sign)));
        }
    }

    if (B->have_eta)
    {
        if (kind == KIND_I)
        {
            lfun = B->eta;
        }
        else
        {
            double s = sqrt(num * num + zn * zn);

            lmax = fmax(lmax, series_log_term(B, 0.0, -1));
            if (zn >= 0.5 * num)
                lmax = fmax(lmax, series_log_term(B, 0.5 * (num + s), -1));
            if (zn < num)
                lmax = fmax(lmax, series_log_term(B, 0.5 * zn * zn / (num + sqrt(num * num - zn * zn)), -1));

            /* (I_{-nu} - I_nu = (2 / pi) sin(pi nu) K_nu) */
            lfun = -B->eta + fmax(3.14159265358979323846 * fabs(B->ni) - 0.6931471805599453, 0.0);
        }
    }
    else if (kind == KIND_J || kind == KIND_I)
    {
        lfun = (num > zn) ? x : fabs(x);
    }
    else
    {
        /* the series with -nu: the terms decrease from the first one
           while k (|nu| - k) > |z|^2 / 4, and peak again beyond k = |nu| */
        double s = sqrt(num * num + zn * zn);

        lmax = fmax(lmax, series_log_term(B, 0.0, -1));
        /* (for |z| < |nu|/2, the terms near k = |nu| are smaller than
           the first one by a factor below (e^2/16)^|nu|, up to the
           distance of nu to the integers; this also avoids evaluating
           lgamma at k + 1 - nu in double precision, where that difference
           is lost for large |nu|) */
        if (zn >= 0.5 * num)
            lmax = fmax(lmax, series_log_term(B, 0.5 * (num + s), -1));
        if (zn < num)
            lmax = fmax(lmax, series_log_term(B, 0.5 * zn * zn / (num + sqrt(num * num - zn * zn)), -1));

        if (kind == KIND_K)
            lfun = (B->zr >= 0.0) ? -x : fabs(x);
        else
            lfun = fabs(x);

        /* (the combination of the two series is divided by sin(pi nu),
           which is large for complex orders: that is not cancellation) */
        lfun += fmax(3.14159265358979323846 * fabs(B->ni) - 0.6931471805599453, 0.0);

        /* Y at noninteger order is computed from J_nu and J_{-nu} by an
           implementation which raises the precision of each series by
           its own cancellation, and there is none between the two:
           nothing to add to the working precision (the two amounts
           enter the cost) */
        if (kind == KIND_Y && !B->intorder)
        {
            double lpos = series_log_term(B, 0.0, 1);
            if (B->nser >= 1.0)
                lpos = fmax(lpos, series_log_term(B, B->nser, 1));
            B->cancel_pos = fmax(1.45 * _log_diff(lpos, ((num > zn) ? x : fabs(x))) + 6.0, 0.0);
            B->cancel_neg = fmax(1.45 * _log_diff(lmax, lfun) + 6.0, 0.0);
            return 0.0;
        }
    }

    /* (the estimates are of leading order: a margin of one percent
       costs less than a second attempt) */
    return fmax(1.465 * _log_diff(lmax, lfun) + 6.0, 0.0);
}

/* The number of terms of the series for J and I needed at the working
   precision wp: beyond the peak at nser, until the terms have decreased
   by wp bits.  The ratio of consecutive terms at the index k is
   |z|^2 / (4 k (k + |nu|)), and the terms decrease by about half the
   log of the ratio at the last index per term on average. */
static double
series_terms(const bessel_model * B, slong wp)
{
    double num = B->num, zn = B->zn, N, r, bits = 0.6931471805599453 * (double) wp;
    int i;

    if (!(num < 1e300 && zn < 1e300 && zn > 1e-300))
        return 1.4 * zn + (double) wp / 10.0 + 10.0;

    N = B->nser + 10.0 + 0.25 * (double) wp;
    for (i = 0; i < 2; i++)
    {
        /* (in logarithms: |nu| and |z| may be large) */
        r = log(4.0 * N) + log(N + num) - 2.0 * log(zn);
        N = B->nser + 2.0 + 2.0 * bits / fmax(r, 0.05);
    }

    return N + 5.0;
}

/* Rough cost estimates (in microseconds on a typical machine; only the
   ratios matter) of the series at the working precision wp, of the
   asymptotic expansions, and of the integration at precision prec: per
   descent path from a saddle, in N-fold double precision up to N = 4,
   and from there on growing with the exponent 1.6 up to about 1000
   bits and 2.7 beyond (measured up to 10000 bits; the number of nodes
   grows with the precision).  The cost per term of the series grows
   slowly with the precision (measured: like its cube root for real and
   its square root for complex arguments, up to some thousand bits).
   With exact nu and z of few bits the series are summed by binary
   splitting, and a term costs less at a high working precision
   (measured from 400 to 140000 bits, for series of up to 10^5 terms:
   0.3 to 1.8 microseconds, a half to a fifth of the other estimate;
   for real z, measured again from 4600 to 272000 bits with up to
   2 10^5 terms, J near its turning point: 0.44 to 0.92 microseconds,
   flat beyond 70000 bits). */
static double
series_term_cost(const bessel_model * B, double wp)
{
    double c = B->real ? 0.07 * cbrt(wp) : 0.03 * sqrt(wp);

    /* (beyond some 70000 bits, the scalar operations of the rectangular
       splitting dominate, about 4e-5 wp us per term: Y_nu(z), nu ~
       1.5 10^9, z ~ nu / 17 of full length, by the series with -nu of
       1.4 10^6 terms at 10^5 and 2 10^5 bits, 2.6 and 17 s, which were
       estimated as 1.2 s and taken over the integration; for complex
       arguments the scalar operations are on complex numbers, some four
       times as much: J_nu(z), nu ~ 1.4 10^9 of full length, |z| ~ nu/22,
       arg z ~ 1.07, at 332193 bits, 2.1 10^6 terms at 1.36 10^6 bits,
       estimated at 50 s and over 600 s, against 157 s by the integration) */
    c = fmax(c, (B->real ? 4e-5 : 1.6e-4) * wp);

    /* (not the limit formulas of Y and K at integer orders) */
    if (B->shortin && B->hp && !B->intorder)
        c = fmin(c, B->real ? fmin(0.3 + 0.0025 * sqrt(wp), 1.0) : 0.35 + 0.006 * sqrt(wp));

    return c;
}

double
_acb_hypgeom_bessel_model_series_cost(int kind, const bessel_model * B, slong wp)
{
    double terms, c, per_term;

    /* Up to about 200 bits (where the integration runs in N-fold double
       precision), simpler estimates which were tuned there: ~1.4 |z| +
       wp/10 terms, plus ~|nu| for Y and K when |z| is not small
       compared to |nu| and for the limit formula at integer order. */
    if (!B->hp)
    {
        double p = (double) wp + ((kind == KIND_Y && !B->intorder) ? B->cancel_pos : 0.0);

        terms = 1.4 * B->zn + p / 10.0 + 10.0;
        /* (far fewer where |nu| damps the terms) */
        if (B->num > B->zn)
            terms = fmin(terms, series_terms(B, (slong) p));
        if ((kind == KIND_Y || kind == KIND_K) && B->zn > 0.5 * B->num)
            terms += 1.5 * B->num;
        /* (K at a complex order: the two series in full, I_nu and I_-nu
           with their prefactors) */
        if (kind == KIND_K && B->ni != 0.0 && !B->intorder)
            terms *= 2.0;
        c = terms * (0.3 + 0.001 * p);
        if (B->intorder)
            c += 10.0 + 0.1 * p + 2.0 * (1.4 * B->zn + 10.0) * (0.3 + 0.001 * p);
        return c;
    }

    terms = series_terms(B, wp);
    per_term = series_term_cost(B, (double) wp);

    if (kind == KIND_Y && !B->intorder)
    {
        /* the series for J_nu and J_{-nu}, each at the precision raised
           by its cancellation; the terms of the second start decreasing
           at about (|nu| + sqrt(|nu|^2 + |z|^2)) / 2 if |z| is not
           small compared to |nu| */
        /* (the terms of each series until they are below its own
           working precision: Y_nu(z), nu ~ 1.55 10^6 of full length, z ~
           0.4 nu e^(-1.33i), at 33220 bits, 223000 terms at 158000 bits
           for J_nu alone, estimated with the terms for 33220 bits as 2 s,
           over 120 s, against 3.4 s by the integration) */
        double tpos, tneg;

        tpos = series_terms(B, wp + (slong) fmin(B->cancel_pos, 1e9));
        tneg = (series_terms(B, wp + (slong) fmin(B->cancel_neg, 1e9)) - B->nser)
            + ((B->zn > 0.5 * B->num)
                ? 0.5 * (B->num + sqrt(B->num * B->num + B->zn * B->zn)) : 0.0);
        return 4.0 + 0.02 * (double) wp * fmin(log2(2.0 + B->num), 40.0)
            + tpos * series_term_cost(B, (double) wp + B->cancel_pos)
            + tneg * series_term_cost(B, (double) wp + B->cancel_neg);
    }

    /* Y and K need the series with -nu as well, which has ~|nu| more
       terms before they start decreasing when |z| is not small compared
       to |nu| (the limit formula at integer order has a sum of |nu| terms) */
    if (kind == KIND_Y || kind == KIND_K)
    {
        terms *= 2.0;
        if (B->zn > 0.5 * B->num)
            terms += 1.5 * B->num;
    }

    /* (the prefactor: a power and a gamma function; the latter at a
       complex order otherwise by the Stirling series with its Bernoulli numbers,
       measured for |nu| ~ 1.5 10^6: 0.23, 1.0, 9.1 s at 10^5, 2 10^5,
       5 10^5 bits) */
    c = 2.0 + 0.01 * (double) wp * fmin(log2(2.0 + B->num), 40.0) + terms * per_term;
    if (B->ni != 0.0 && wp > 20000)
    {
        /* (exact orders of few bits and moderate size: binary splitting
           over Z[i], 0.12 s at 10^5 bits; see gamma_fmpqi.c) */
        if (B->shortin && fabs(B->ni) <= 0.2 * wp && fabs(B->nr) + 1.0 <= 2.0 * wp)
            c += 1.2e5 * pow((double) wp / 1e5, 1.1);
        else
            c += 2.5e5 * pow((double) wp / 1e5, 2.3);
    }
    /* (the limit formula: a finite sum of |nu| terms as well) */
    if (B->intorder)
        c += 10.0 + 0.1 * (double) wp + 2.0 * (1.4 * B->zn + 10.0 + B->num) * per_term;
    return c;
}

/* the same as asymp_log_term for a complex order nr + i ni:
   prod_{j <= k} |4 nu^2 - (2j-1)^2|
     = 4^k |Gamma(k + 1/2 + nu) Gamma(k + 1/2 - nu) / (Gamma(1/2 + nu) Gamma(1/2 - nu))| */
static double
asymp_log_term_complex(double k, double nr, double ni, double zn)
{
    if (k <= 0.0)
        return 0.0;

    return k * 1.3862943611198906
        + d_lgamma_re(k + 0.5 + nr, ni, 0) + d_lgamma_re(k + 0.5 - nr, -ni, 0)
        - d_lgamma_re(0.5 + nr, ni, 0) - d_lgamma_re(0.5 - nr, -ni, 0)
        - d_lgamma(k + 1.0) - k * log(8.0 * zn);
}

/* log of the absolute value of the k-th term
   prod_{j <= k} (4 nu^2 - (2j-1)^2) / (k! (8z)^k) of the asymptotic
   expansions */
static double
asymp_log_term(double k, double num, double zn)
{
    double v;

    if (k <= 0.0)
        return 0.0;
    if (k < num)
        v = d_lgamma(num + k + 0.5) - d_lgamma(num - k + 0.5);
    else
        v = d_lgamma(num + k + 0.5) + d_lgamma(k - num + 0.5);
    return v - d_lgamma(k + 1.0) - k * log(2.0 * zn);
}

/* The asymptotic expansions sum_k a_k / (c z)^k: for large orders, the
   terms first grow, up to the index k1 = sqrt(|z|^2 + |nu|^2) - |z| (to
   about e^(|nu|^2 / (2 |z|)) if |nu| is small compared to |z|); they
   are smallest (about e^(-2|z|) for small orders) at the index
   k2 = sqrt(|z|^2 + |nu|^2) + |z|.  The sum is the function divided by
   its leading behaviour e^(+-iz) or e^(+-z), of size e^(-+d) with
   d = |Re xi| - |Im z| (|Re z| for I): 0 on the real axis, where the
   expansions lose the growth of their terms to cancellation, and more
   than that off the axis for the component with the small sum.  For K,
   the sum is of size e^(Re z - Re xi), which on the positive real axis
   is the size of the largest term (the terms have the same sign: no
   cancellation).  The error bounds of the implementation exceed the
   first omitted term by a factor of about e^(|nu|^2 / |z|), and need
   |z| > |nu| for K; the number of terms is limited to 50 + 10 times
   the working precision. */
static void
asymp_model_sum(bessel_model * B, int kind)
{
    double num = B->num, zn = B->zn, s, peak, low, lsum;
    /* The error bound of U(a, b, w) (acb_hypgeom_u_asymp) has the factor
       exp(2 rho C1 / |w|), rho ~ |nu|^2, |w| = 2 |z|, with C1 = 1 for
       Re(w) >= 0 and C1 = pi/2 otherwise.  The part of the function that
       dominates has Re(w) < 0 for J and Y off the real line (w = 2iz,
       Im(z) > 0), for I off the imaginary axis (w = -2z) and for K in
       the left half-plane: J_{10^5}(10^5 (1 + i)) reaches 1101 bits, and
       the estimate with C1 = 1 was about 59600.  The expansion of I
       reaches less still, as if C1 were 3.2 to 4.1 (measured for |nu| =
       10^3 and 10^4, |z| = 1.5 to 3 |nu|, arg(z) = 0 to 76 degrees): 3.6. */
    double C1 = (kind == KIND_J || kind == KIND_Y) ? ((B->zi != 0.0) ? 1.5707963267948966 : 1.0)
        : (kind == KIND_I) ? ((B->zr != 0.0) ? 3.6 : 1.0)
        : ((B->zr < 0.0) ? 1.5707963267948966 : 1.0);

    /* (the exponent of the size of I and K: +-eta for a complex order
       where it applies, which xi misses by pi |Im(nu)| / 2 (see
       _acb_hypgeom_bessel_debye_eta_re): K at nu ~ (3.3 - 8.8 i) 10^4,
       |z| ~ 9 10^10, a cancellation of 2 10^5 bits by xi, where there is
       none, and the expansion at 664 bits for 128, 4 times the time) */
    double xk = ((kind == KIND_K || kind == KIND_I) && B->have_eta) ? B->eta : B->xi;
    /* (and that of the leading exponentials of the expansions: e^(+-z)
       for I, and for J and Y e^(+-i omega), omega = z - (nu + 1/2) pi / 2,
       of size e^|Im(z) - pi Im(nu) / 2|: with |Im(z)| alone, the factor
       e^(pi |Im(nu)| / 2) looked like a cancellation of 3 10^6 bits for
       J at nu ~ (-0.53 + 1.4 i) 10^6, |z| ~ 5.6 10^9, and the expansion
       ran at 732 bits for 128 after a first attempt at 141 bits) */
    double wim = (kind == KIND_I) ? B->zr : B->zi - 1.5707963267948966 * B->ni;
    /* (and xi for I is that of J at w = iz: I = e^(-+ i pi nu / 2)
       J(+-iz) for arg(z) <= pi/2 and > pi/2, of size e^(|Re xi| +-
       pi Im(nu) / 2); I at nu ~ (1.0 + 1.2 i) 10^6, z ~ (0.4 - 1.0 i)
       10^12 at 53 bits: a cancellation of 2.6 10^6 bits by |xi| alone,
       and the integration, 0.17 ms against 16 us by the expansion) */
    double xs = fabs(xk);
    if (kind == KIND_I && !B->have_eta)
        xs += ((B->az <= 1.5707963267948966) ? 1.5707963267948966 : -1.5707963267948966) * B->ni;

    B->apen = 0.0;
    B->apeak = 0.0;

    /* (of no use for small |z|, and not needed where the simpler
       criterion is used and fails) */
    if (zn < 4.0 || (!B->hp && !(zn > 1.9 * num + 2.0)))
    {
        B->aloss = 0.0;
        B->areach = 0.0;
        return;
    }

    if (num <= 2.0)
    {
        B->aloss = 0.0;
        B->areach = 2.885 * zn;
        return;
    }

    if (!(num < 1e15 && zn < 1e15) || (kind == KIND_K && zn < num))
    {
        /* (for large |z| far beyond |nu|, the terms grow up to the index
           about t/2, t = |nu|^2 / |z|, to about e^(t/2), and the error
           bound has the factor e^(C1 t), both large for |nu| = 2^256,
           |z| = 2^500: from logarithms, as |nu|^2 can overflow) */
        double lt = 2.0 * log(num) - log(zn);

        B->aloss = 0.0;
        B->areach = 0.0;
        if (zn > 16.0 * num && lt < 34.0)
        {
            double t = exp(lt);

            if (kind == KIND_K)
                lsum = fmin(B->zr - xk, 0.5 * t);
            else
                lsum = -fabs(xs - fabs(wim));
            B->apen = 1.45 * C1 * t;
            B->apeak = 1.45 * 0.5 * t;
            B->aloss = 1.45 * fmax(0.5 * t - lsum, 0.0);
            B->areach = fmax(1.45 * (lsum + 2.0 * zn) - B->apen, 0.0);
        }
        return;
    }

    /* (complex orders: the terms grow while |k^2 - nu^2| > 2 |z| k,
       roughly, that is, outside the roots k1 < k2 of
       k^4 - (2 Re(nu^2) + 4 |z|^2) k^2 + |nu|^4; with no real roots,
       they grow throughout.  J_{1000 i}(2000) reaches 1614 bits, not the
       2.885 |z| of real orders.) */
    if (fabs(B->ni) > 0.05 * num)
    {
        double Bq, disc, k1, k2;

        B->apen = 1.45 * C1 * num * num / zn;
        Bq = 2.0 * (B->nr - B->ni) * (B->nr + B->ni) + 4.0 * zn * zn;
        disc = 0.25 * Bq * Bq - num * num * num * num;

        if (!(Bq > 0.0) || !(disc >= 0.0))
        {
            B->aloss = B->apeak = 0.72 * num * num / zn;
            B->areach = 0.0;
            return;
        }

        k2 = sqrt(0.5 * Bq + sqrt(disc));
        k1 = num * num / k2;
        peak = fmax(asymp_log_term_complex(k1, B->nr, B->ni, zn), 0.0);
        low = asymp_log_term_complex(k2, B->nr, B->ni, zn);

        if (kind == KIND_K)
            lsum = fmin(B->zr - xk, peak);
        else
            lsum = -fabs(xs - fabs(wim));

        B->apeak = 1.45 * peak;
        B->aloss = 1.45 * fmax(peak - lsum, 0.0);
        B->areach = fmax(1.45 * (lsum - low) - B->apen, 0.0);
        return;
    }

    B->apen = 1.45 * C1 * num * num / zn;

    s = sqrt(zn * zn + num * num);
    peak = fmax(asymp_log_term(num * num / (s + zn), num, zn), 0.0);
    low = asymp_log_term(s + zn, num, zn);

    if (kind == KIND_K)
        lsum = fmin(B->zr - xk, peak);
    else
        lsum = -fabs(xs - fabs(wim));

    B->apeak = 1.45 * peak;
    B->aloss = 1.45 * fmax(peak - lsum, 0.0);
    B->areach = 1.45 * (lsum - low) - B->apen;
}

/* The expansions of J and Y are multiplied by e^(+-i (z - (2 nu + 1)
   pi / 4)), whose argument is rounded at the working precision: this
   loses log2 |Re z| bits (53 for J_0(10^15), whose expansion has seven
   terms at 333 bits). */
static void
asymp_model(bessel_model * B, int kind)
{
    asymp_model_sum(B, kind);
    B->asumloss = B->aloss;

    if ((kind == KIND_J || kind == KIND_Y) && fabs(B->zr) > 2.0 && fabs(B->zr) < 1e300)
        B->aloss += log2(fabs(B->zr));
}

/* whether the asymptotic expansion reaches wp bits, with a number of
   guard bits which is not out of proportion */
int
_acb_hypgeom_bessel_model_asymp_converges(const bessel_model * B, slong wp)
{
    /* (the simpler criterion: beyond the turning point region,
       empirically from |z| ~ 1.9 |nu|, where the error is about
       e^(-2 |z|)) */
    if (!B->hp)
        return B->zn > 1.9 * B->num + 2.0 && 2.885 * B->zn >= (double) wp + 3.0;

    return B->areach >= (double) wp + 3.0 && B->aloss <= 3.0 * (double) wp + 100.0;
}

/* the number of terms of the expansion for wp bits: the implementation
   adds terms until they are smaller than the unit roundoff at its
   working precision (wp + aloss bits) divided by the factor in the
   error bound, that is, from the peak until the terms have decreased by
   apeak + wp + aloss + apen bits (by bisection) */
static double
asymp_terms(const bessel_model * B, slong wp)
{
    double num = B->num, zn = B->zn, bits = (double) wp + B->aloss + B->apen + B->apeak;
    double s, lo, hi, target;
    int i;

    if (num > 2.0 && !(num < 1e15 && zn < 1e15) && 2.0 * log(num) - log(zn) > 0.0)
    {
        /* (large |z| and |nu| with t = |nu|^2 / |z| > 1: the terms are
           about (t/2)^k / k! for k much smaller than |nu|; from the peak
           at t/2 down by bits, by bisection) */
        double lt2 = 2.0 * log(num) - log(zn) - 0.6931471805599453, pk;

        if (!(lt2 < 34.0))
            return 1e15;
        lo = fmax(exp(lt2), 1.0);
        pk = lo * lt2 - d_lgamma(lo + 1.0);
        target = fmax(pk, 0.0) - 0.6931471805599453 * bits;
        hi = 4.0 * lo + 2.0 * bits + 10.0;
        for (i = 0; i < 40; i++)
        {
            double mid = 0.5 * (lo + hi);
            if (mid * lt2 - d_lgamma(mid + 1.0) > target)
                lo = mid;
            else
                hi = mid;
        }
        return hi;
    }

    if (num <= 2.0 || !(num < 1e15 && zn < 1e15))
    {
        /* n! / (2 |z|)^n = 2^(-bits): at most 0.4 terms per bit, fewer
           for large |z| */
        double n = 0.4 * bits;

        if (zn < 1e300)
            for (i = 0; i < 3; i++)
                n = fmin(0.6931471805599453 * bits / fmax(1.0 - log((n + 1.0) / (2.0 * zn)), 1.0), 0.4 * bits);
        return n;
    }

    s = sqrt(zn * zn + num * num);
    lo = num * num / (s + zn);
    hi = s + zn;
    target = fmax(asymp_log_term(lo, num, zn), 0.0) - 0.6931471805599453 * bits;

    lo = fmax(lo, 1.0);
    for (i = 0; i < 7; i++)
    {
        double mid = sqrt(lo * hi);
        if (asymp_log_term(mid, num, zn) > target)
            lo = mid;
        else
            hi = mid;
    }

    return hi;
}

/* the precision at which to evaluate the expansion for wp bits: with
   guard bits for its cancellation, and large enough for the number of
   terms to be allowed */
slong
_acb_hypgeom_bessel_model_asymp_prec(const bessel_model * B, slong wp)
{
    double p = (double) wp + fmin(B->aloss, 3.0 * (double) wp + 100.0);

    if (B->num > 2.0)
        p = fmax(p, fmin(0.11 * asymp_terms(B, wp) + 20.0, 4.0 * (double) wp + 100.0));

    return (slong) p;
}

/* whether an attempt t of the expansion at the precision ap with exact
   input fell short of acc by more than its own cancellation explains:
   then the expansion stops at its smallest term (the estimate of its
   reach is optimistic for some complex data: J_nu(z), nu ~ 2^17 (11 +
   3i) / 8, z ~ 1.6 nu, reaches 85000 bits, estimated 302000; 11264 +
   3072i at z = 15000 + 9000i nothing, estimated 14000), and another
   attempt at a higher precision gets no further (Y there at 10^5 bits
   tried it twice, 25 of 49 s) */
int
_acb_hypgeom_bessel_model_asymp_truncated(const acb_t t, const bessel_model * B, int inexact, slong acc, slong ap)
{
    slong ta;
    if (inexact)
        return 0;
    ta = acb_rel_accuracy_bits(t);
    return ta < acc && (double) ap - fmin(B->aloss, 1e9) - (double) ta > 60.0;
}

/* The cost of a term of the expansion at wpe bits (measured up to 30000
   bits: it grows linearly with the precision up to some hundred bits,
   like its square root up to some thousand, and slowly from there). */
double
_acb_hypgeom_bessel_model_asymp_term_cost(double wpe)
{
    return (wpe < 350.0) ? 0.0024 * wpe
        : (wpe < 3500.0) ? 0.045 * sqrt(wpe) : 2.66 * pow(wpe / 3500.0, 0.15);
}

/* A half-integer order (exact, not an integer): the expansions terminate
   after |nu| + 1/2 terms and are exact (the functions are elementary).
   The number of bits by which their largest term exceeds the sum, as in
   asymp_model but with the largest of the terms that there are. */
int
_acb_hypgeom_bessel_model_half_order(const acb_t nu)
{
    return acb_is_exact(nu) && arb_is_zero(acb_imagref(nu))
        && arf_is_int_2exp_si(arb_midref(acb_realref(nu)), -1)
        && !arf_is_int(arb_midref(acb_realref(nu)));
}

double
_acb_hypgeom_bessel_model_half_order_loss(const bessel_model * B, int kind)
{
    double num = B->num, zn = B->zn, s, k1, peak, lsum;

    s = sqrt(zn * zn + num * num);
    k1 = fmin(num * num / (s + zn), num - 0.5);
    peak = fmax(asymp_log_term(k1, num, zn), 0.0);

    if (kind == KIND_K)
        lsum = (B->zi == 0.0 && B->zr > 0.0) ? peak : fmin(B->zr - B->xi, peak);
    else
        lsum = -fabs(fabs(B->xi) - fabs((kind == KIND_I) ? B->zr : B->zi));

    if (num <= 2.0)
        lsum = fmin(lsum, 0.0);

    return 1.45 * fmax(peak - lsum, 0.0);
}

/* the cost of the expansion for wp bits (two expansions except for K) */
double
_acb_hypgeom_bessel_model_asymp_cost(int kind, const bessel_model * B, slong wp)
{
    double N, wpe;

    if (!B->hp)
    {
        double t = fmin(B->num * B->num / B->zn, 1e9);

        /* (|z| far beyond |nu|^2 and the precision: the terms decrease
           by about 2 |z| / k from the first, and a few of them do; the
           whole evaluation takes a few microseconds, which matters
           against the estimate of the integration; from twice |nu|^2 +
           wp: K at 128 bits 4 to 6 us for |nu| = 10 to 3 10^4 and |z| =
           2 to 64 times |nu|^2 + wp, estimated as 12 to 31 units here and
           52 by the formula below, against which the integration took
           over at 22 to 26 us) */
        if (B->zn >= 2.0 * (B->num * B->num + (double) wp + 1.0))
        {
            double n0 = 0.6931471805599453 * (double) wp / log(2.0 * B->zn / ((double) wp + B->num * B->num + 1.0)) + 3.0;
            return 3.0 + n0 * (0.3 + 0.001 * (double) wp);
        }

        /* (up to 96 bits with the loss to the cancellation, none for K,
           the sums in double-double arithmetic, _acb_hypgeom_pfq_sum_dfloat:
           measured with |nu| = 10 to 1000,
           |z| = 10 |nu|, 0.085 us per term for K, 0.23 for I and 0.33
           for J and Y, which take two complex sums and the phase; for K
           at the precision of the direct call, asymp_prec) */
        if (((kind == KIND_K) ? (double) _acb_hypgeom_bessel_model_asymp_prec(B, wp)
                : (double) wp + ((B->aloss > 0.0) ? B->aloss : 0.72 * t)) <= 96.0)
            return (kind == KIND_K) ? 1.0 + 0.085 * (0.4 * (double) wp + 1.4 * t)
                 : (kind == KIND_I) ? 2.0 + 0.23 * (0.4 * (double) wp + 1.4 * t)
                 : 3.0 + 0.33 * (0.4 * (double) wp + 1.4 * t);

        /* (where the terms grow far beyond the sum, the expansion runs at
           the precision raised by that and has as many more terms:
           J_nu(z), nu ~ 5900 (-0.36 + 0.93 i), |z| ~ 8.6 10^4, at 138
           bits, 1343 terms at 694 bits, 1.37 ms, estimated as 476 units
           (0.25 ms) by the formula alone against 800 for the
           integration, which takes 0.2 ms) */
        {
            double c = 30.0 + (0.4 * (double) wp + 1.4 * t) * (0.3 + 0.001 * ((double) wp + 0.72 * t));

            if (B->aloss > 16.0 && kind != KIND_K)
            {
                double wpa = (double) wp + fmin(B->aloss, 3.0 * (double) wp + 100.0);
                c = fmax(c, 30.0 + asymp_terms(B, wp) * (0.3 + 0.001 * wpa));
            }

            return c;
        }
    }

    N = asymp_terms(B, wp);
    wpe = fmax((double) wp + B->aloss, 0.11 * N);

    /* (measured with |nu| = 2 prec, |z| = 2 to 8 |nu|, 1024 and 4096
       bits, against the expansion: with exact nu and z of few bits, summed
       by binary splitting, 0.2 to 0.45 of the estimate at 1000 to 4000
       bits for J and K (not for I: 1.7 times the estimate at 4096 bits,
       |z| = 2 |nu|).  With full-precision nu and z it is 1.3 to 2.4 times it, but
       raising it sends J and Y at |z| = 2 |nu| and 4096 bits to the
       integration, 6 to 10 times slower on a first call with the
       quadrature nodes: left as it is.) */
    {
        /* (with short input above 4096 bits, 0.34 to 0.41 of the
           estimate, measured for J at 10^4 and 33333 bits: the factor
           is not extrapolated beyond 4096 bits, but rises to 0.38 by
           10^4 bits; J_{10^5}(10^5 (1 + i)) at 33333 bits took the
           expansion, 1.6 s, for the series, 0.11 s) */
        double f = 1.0;

        if (B->shortin && kind != KIND_I)
        {
            if (wpe <= 4096.0)
                f = fmin(1.0, 0.4 * pow(1024.0 / wpe, 0.4));
            else
                f = 0.23 + 0.15 * fmin(1.0, log(wpe / 4096.0) / log(10000.0 / 4096.0));
        }
        /* (measured against the integration, whose estimate is within
           a factor two of its cost, at 2048 to 33220 bits for |nu| =
           2^10 to 2^17 and |z| = 2 to 13 |nu|: complex input costs about
           three times real input for J, Y and K (two complex expansions
           for J and Y, which take one with an imaginary argument for
           real input; for I the estimate fits), and input of full length
           grows faster with the precision than the term cost above, by
           about (wp / 8192)^0.65 from 8192 bits (0.6 us per unit for
           short and 2.3 for full-length real input at 33220 bits; 2.6
           and 5.5 for complex input), and complex input of full length
           costs 1.5 times real input at 2048 bits, 2.3 times from 8192
           bits (Y_nu(13 nu), nu ~ 2^17 (11 + 3i) / 8, at 8192 bits took
           the expansion, 136 ms, for 50 ms by the integration; I_nu(13
           nu), nu ~ 2^17 11 / 8 of full length, at 33220 bits, 0.76 s
           against 0.33 s) */
        if (!B->real && kind != KIND_I)
            f *= B->shortin ? 3.0 : fmin(2.3, 1.5 * pow(fmax((double) wp / 2048.0, 1.0), 0.3));
        if (!B->shortin && wp > 8192)
            f *= pow((double) wp / 8192.0, 0.65);

        return 5.0 + (N + 20.0) * f * _acb_hypgeom_bessel_model_asymp_term_cost(wpe) * ((kind == KIND_K) ? 0.45 : 1.0);
    }
}

static void
model_init(bessel_model * B, int kind, const acb_t nu, const acb_t z,
    int real_case, int intorder, slong goal, int asymp);

void
_acb_hypgeom_bessel_model_init(bessel_model * B, int kind, const acb_t nu, const acb_t z,
    int real_case, int intorder, slong goal)
{
    model_init(B, kind, nu, z, real_case, intorder, goal, 1);
}

/* The cancellation of the 0F1 series of J_nu(z) or I_nu(z) (kind J or I;
   Y and K take those at +- nu), as the dispatcher estimates it, for the
   jets (bessel_jet.c) */
double
_acb_hypgeom_bessel_model_series_loss(int kind, const acb_t nu, const acb_t z, slong prec)
{
    bessel_model B;

    /* (Re(nu) < 0, where the dispatcher reflects to -nu and the model
       is not calibrated (its growth takes |nu| for nu): the classical
       (|z| - |Im z|) / log 2 for J, (|z| - |Re z|) / log 2 for I; the
       model gave 10600 bits for J_-1000(10^4) against some 14400, and
       the jet of Y_1000(10^4) at 33220 bits fell short, 40 times slower) */
    if (arf_sgn(arb_midref(acb_realref(nu))) < 0)
    {
        double zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
        double zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
        return (hypot(zr, zi) - ((kind == KIND_J) ? fabs(zi) : fabs(zr))) * 1.4426950408889634;
    }

    model_init(&B, kind, nu, z, _acb_hypgeom_bessel_model_real_case(kind, nu, z), acb_is_int(nu), prec, 0);
    return B.cancel;
}

static void
model_init(bessel_model * B, int kind, const acb_t nu, const acb_t z,
    int real_case, int intorder, slong goal, int asymp)
{
    B->hp = (goal > 200);
    B->nr = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR);
    B->ni = arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR);
    B->zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    B->zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    B->num = hypot(B->nr, B->ni);
    B->zn = hypot(B->zr, B->zi);
    B->real = real_case;
    B->intorder = intorder;
    B->shortin = acb_is_exact(nu) && acb_is_exact(z) && acb_bits(nu) <= 64 && acb_bits(z) <= 64;
    B->hbits = (acb_is_exact(nu) && acb_is_exact(z)) ? FLINT_MAX(acb_bits(nu), acb_bits(z)) : WORD_MAX;
    /* (in the form without cancellation: for nu ~ 2^100, z ~ 2^60 the
       difference gave 0 terms, and the series was taken, 2-60 s at 10^5
       bits against 0.2-0.6 s by the integration) */
    B->nser = 0.5 * B->zn * B->zn / ((B->num + 1.0) + sqrt((B->num + 1.0) * (B->num + 1.0) + B->zn * B->zn));
    B->lz = log(0.5 * B->zn);
    B->az = (B->zi == 0.0 && B->zr > 0.0) ? 0.0 : atan2(B->zi, B->zr);
    B->xi = 0.0;
    if (B->num > 2.0 && B->num < 1e100 && B->zn < 1e100 && B->zn > 1e-100
        && !((kind == KIND_J || kind == KIND_I) && B->nser < 1.0 && B->zn < 4.0))
    {
        if (kind == KIND_J || kind == KIND_Y)
            B->xi = _acb_hypgeom_bessel_debye_re(B->nr, B->ni, B->zr, B->zi);
        else
            B->xi = _acb_hypgeom_bessel_debye_re(B->nr, B->ni, -B->zi, B->zr);
    }

    /* (I and K with a complex order in the domain of eta) */
    B->have_eta = 0;
    B->eta = 0.0;
    if ((kind == KIND_I || kind == KIND_K) && B->ni != 0.0 && B->nr >= 0.0 && B->zr > 0.0
        && B->nr * B->zr + B->ni * B->zi >= 0.0
        && B->num > 2.0 && B->num < 1e100 && B->zn < 1e100 && B->zn > 1e-100
        && !(kind == KIND_I && B->nser < 1.0 && B->zn < 4.0))
    {
        B->eta = _acb_hypgeom_bessel_debye_eta_re(B->nr, B->ni, B->zr, B->zi);
        B->have_eta = 1;
    }

    B->cancel = series_cancellation(kind, B);

    /* Y at a noninteger order close to an integer:
       (J_nu cos(pi nu) - J_{-nu}) / sin(pi nu) loses the bits by which
       sin(pi nu) is small */
    if (kind == KIND_Y && !intorder && fabs(B->ni) < 0.25 && B->num < 1e15)
    {
        double d = fabs(B->nr - floor(B->nr + 0.5));
        d = hypot(d, B->ni);
        if (d < 0.25)
            B->cancel += fmin(-log2(fmax(3.2 * d, 1e-300)), 1000.0);
    }

    if (asymp)
        asymp_model(B, kind);
}

/* the cancellation of the series for J_nu(z) (which Y also takes), as
   estimated for the model B of the kind */
double
_acb_hypgeom_bessel_model_j_cancellation(int kind, const bessel_model * B, const acb_t nu, const acb_t z,
    int real_case, slong goal)
{
    bessel_model BJ;

    if (kind == KIND_J)
        return B->cancel;
    _acb_hypgeom_bessel_model_init(&BJ, KIND_J, nu, z, real_case, 0, goal);
    return fmax(B->cancel, BJ.cancel);
}

/* |phi''| = |sqrt(nu^2 -+ z^2)| at the saddles of the integrals (at the
   midpoints), for the cost of the saddle-point series (sd_series.c; for
   inexact nu and z at the midpoints, with the propagated error) */
double
_acb_hypgeom_bessel_model_saddle_curvature(int kind, const acb_t nu, const acb_t z)
{
    double nr, ni, zr, zi, ar, ai;

    nr = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR);
    ni = arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR);
    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);

    if (!(fabs(nr) + fabs(ni) + fabs(zr) + fabs(zi) < 1e150))
        return 0.0;

    ar = (zr - zi) * (zr + zi);
    ai = 2.0 * zr * zi;
    if (kind == KIND_J || kind == KIND_Y)
    {
        ar = -ar;
        ai = -ai;
    }
    ar += (nr - ni) * (nr + ni);
    ai += 2.0 * nr * ni;

    return sqrt(hypot(ar, ai));
}

/* absA: _acb_hypgeom_bessel_model_saddle_curvature(); realz: z real and positive (with nu real, a
   contour known in advance); inexact: inexact nu or z */
double
_acb_hypgeom_bessel_model_integration_cost(int kind, const bessel_model * B, double absA, slong prec, double other, int realz, int inexact)
{
    double num = B->num, zn = B->zn;
    int real = B->real;
    double bits = (double) prec + 12.0 + log2(2.0 + zn + num), c, cq;
    int npaths;

    c = _acb_hypgeom_sd_quad_path_cost(bits);

    /* one saddle for K and for J, I in the monotone regime; two for
       the oscillatory functions (one with real variables, where the
       contributions are complex conjugates, and one for J and I where
       the contribution e^(-|Re xi|) of the second is negligible
       compared to e^(|Re xi|)) */
    if (kind == KIND_K)
        npaths = 2;
    else if (kind == KIND_Y || zn > num)
        npaths = (real || (B->hp && kind != KIND_Y && 2.9 * fabs(B->xi) > bits + 20.0)) ? 2 : 4;
    else
        npaths = 2;

    /* The quadrature nodes are computed on the first call at each
       precision, at several times the cost of an integral (measured:
       10 ms at 300 bits, 60 ms at 1000, 1.1 s at 3333, 14 s at 10000),
       and cached.  A tenth of this is counted, as for the integrals of
       the hypergeometric functions (_acb_hypgeom_est_integration_cost):
       the series are preferred for a single evaluation, and the
       integration if it is much faster. */
    cq = npaths * c;
    if (bits > 4 * 53)
        cq += 0.1 * 60000.0 * pow(bits / 1024.0, 2.6);

    /* per saddle (two paths): the planning of the contour and the
       expansion in place of the quadrature, where that matters (its
       estimate takes from a few microseconds to some hundred at
       thousands of bits, and is only computed if a cheap lower bound
       for it leaves the integration a chance against the other
       methods, of cost other); the expansion needs no nodes */
    /* the saddle-point series (sd_series.c), whose arithmetic is real
       where phi'' is: I and K, and J and Y for |nu| > |z| (real input);
       with exact real input, I, K, and J for |nu| > |z| go along a
       contour known in advance, which needs no planning */
    {
        int realA = real && (kind == KIND_I || kind == KIND_K || num > zn);
        int known = realz && realA && kind != KIND_Y;
        /* (planning, measured: the contour in double precision, the
           choice of the number of terms and the bounds; for inexact
           input the series in ball arithmetic costs about 1.4 times as
           much) */
        double plan = known ? 10.0 : 120.0 + 0.35 * bits;
        double inex = inexact ? 1.4 : 1.0;

        /* (exact data of few bits: the series runs at a rational point
           near the saddle, from 2000 bits for real phi'' and 8000 for
           complex (sdl_rational_choice in sd_series.c), which the model
           of the steps at full precision does not see: measured, 1.3
           times faster at 4096 bits, 2.7 at 16384, 4.5 at 65536 (real),
           and the integration was not taken where it costs less: K_nu(z),
           nu ~ 1.44 10^6, z ~ 0.81 nu, at 10^5 bits 6.0 s by the series
           against 1.0 s, I at 33220 bits 0.26 against 0.15 s; only for
           |nu| >= 4 prec, as measured: I_nu(13 nu), nu ~ 90000, at 33220
           bits took 0.09 s that way, 0.037 by the expansion; not for Y
           below the turning point, whose contour has a piece left to the
           quadrature, which the estimate of the series does not see:
           Y_nu(0.81 nu (1 + pi 2^-10)), nu ~ 1.44 10^6, at 10^5 bits, took
           over 120 s for the start of the bit-burst algorithm; but for
           |z| < |nu|/2, where the contour has no such piece: Y_nu(nu/17),
           nu ~ 1.5 10^9, at 2 10^5 bits, 1.2 s, after the series for 2 s) */
        if (!inexact && B->hbits <= prec / 16 && num >= 4.0 * prec
            && !(kind == KIND_Y && zn < num && zn >= 0.5 * num))
        {
            if (realA && prec >= 2048)
                inex = pow(prec / 2048.0, -0.43);
            else if (!realA && prec >= 8192)
                inex = pow(prec / 8192.0, -0.6);
        }

        /* (the search for the number of terms in _acb_hypgeom_sd_series_cost costs
           about 20 us, as much as the series at 64 bits: a quick
           estimate where the contour is known) */
        if (known)
            cq = fmin(cq, npaths * 0.5 * (plan + inex * _acb_hypgeom_sd_series_cost_quick(absA, num / fmax(absA, 1e-300), realA, prec)));
        /* (the planned series is not used up to 128 bits, see
           bessel_integral; and below 192 bits not counted for Y below the
           turning point, whose contour has a piece left to the quadrature:
           Y_nu(z), nu ~ 2^40, z ~ 2^24, at 140 bits would take 0.26 ms
           against 0.04 ms by the series in z) */
        else if (prec < 129 || (prec < 192 && kind == KIND_Y && zn < num))
            ;
        else if (absA > 0.0
            && npaths * 0.5 * (plan + fmin(inex, 1.0) * _acb_hypgeom_sd_series_cost_lower(absA, realA, prec))
                < fmin(other, cq))
            cq = fmin(cq, npaths * 0.5 * (plan + inex * _acb_hypgeom_sd_series_cost(absA, num / absA, realA, prec)));

        /* near a turning point (|z| close to |nu|), the series with the
           cubic kernel (sd_cubic.c, exact parameters), where the
           Gaussian one does not apply */
        if (!inexact)
        {
            double cc = npaths * 0.5 * (plan + 50.0 + _acb_hypgeom_sd_cubic_cost_est(absA, num, prec));

            if (cc < cq && !(4.0 * absA > 0.3 * prec
                    && _acb_hypgeom_sd_series_cost(absA, num / fmax(absA, 1e-300), realA, prec) < INFINITY))
                cq = cc;
        }
    }

    return cq;
}

/* the expected cost of the series and expansions until success at the
   goal precision: the cheaper of the asymptotic expansion, where it
   converges, and the series at the precision raised by its
   cancellation; infinite where neither applies.  Also sets
   *asymp_first to whether the expansion is the cheaper one. */
double
_acb_hypgeom_bessel_model_first_cost(int * asymp_first, int kind, const bessel_model * B,
    int series_plausible, slong goal)
{
    double ca = INFINITY, cs = INFINITY;
    slong swp = goal + 30 + (slong) fmin(B->cancel, 1e9);
    int conv = _acb_hypgeom_bessel_model_asymp_converges(B, goal);

    /* (the series has at least nser terms and the expansion at least
       0.35 per bit: there is often no need to count them) */
    if (B->hp && series_plausible && conv
        && 1.2 * B->nser * series_term_cost(B, (double) swp)
            > 4.0 * (5.0 + (0.4 * ((double) goal + 30.0 + B->aloss + B->apen + B->apeak) + 20.0)
                * 0.0024 * ((double) goal + 30.0 + B->aloss)))
        series_plausible = 0;

    if (series_plausible)
        cs = 1.2 * _acb_hypgeom_bessel_model_series_cost(kind, B, swp);
    /* (a lower bound: the cost per term of the expansion grows only
       like wp^0.15 from some thousand bits, asymp_term_cost; with
       0.02 sqrt(wp) the expansion was not considered for J_(1/4)(z ~
       2^20) at 4 10^5 bits, which took the series, 2.4 s against 0.14) */
    if (conv && (!B->hp || 5.0 + (0.35 * ((double) goal + 30.0) + 20.0)
            * fmin(0.02 * sqrt((double) goal + 30.0), _acb_hypgeom_bessel_model_asymp_term_cost((double) goal + 30.0)) < cs))
        ca = _acb_hypgeom_bessel_model_asymp_cost(kind, B, goal + 30);

    *asymp_first = (ca <= cs) && (ca < INFINITY);
    return fmin(ca, cs);
}

/* whether the integration can be attempted at all (the contours are
   planned in double precision: nu and z must be in the range of
   doubles, with a margin) */
int
_acb_hypgeom_bessel_model_integration_applicable(const acb_t nu, const acb_t z)
{
    return arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), 900) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_imagref(z)), 900) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_realref(nu)), 900) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_imagref(nu)), 900) < 0
        && !(arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), -900) < 0
             && arf_cmpabs_2exp_si(arb_midref(acb_imagref(z)), -900) < 0);
}

/* Heuristic estimate of the relative accuracy attainable from inexact
   input balls: the relative condition numbers are roughly
   |z| + |nu| + 1 with respect to z and |nu| (1 + |log(2(|nu|+1)/|z|)|)
   with respect to nu (for small |nu|, the accuracy of nu is counted
   relative to 1: the functions are not sensitive to the relative
   error of an order close to zero).  Near a negative integer -n at distance d (except
   for K, which is even in nu), J_nu ~ (-1)^n J_n + O(d) Y_n and similarly
   for Y and I, so the condition number with respect to nu can grow by a
   factor up to min(1/d, |Y_n / J_n|), where |Y_n / J_n| is roughly
   (2n / (e|z|))^(2n) for n > |z|.  This is only used to decide when to
   stop trying harder; it does not affect the correctness of the
   enclosure. */
slong
_acb_hypgeom_bessel_attainable_accuracy(int kind, int scaled, const acb_t nu, const acb_t z,
    double num, double zn, slong prec)
{
    slong acc = prec, t;

    if (!acb_is_exact(z))
    {
        /* (the relative condition number in z, |z F' / F| ~ |z| + |nu|;
           for K scaled by e^z and I scaled by e^(-z) in the right
           half-plane, where the factor cancels the exponential, |z| |sqrt(1 + nu^2 / z^2)
           - 1| = |nu|^2 / (|z| + sqrt(|z|^2 + |nu|^2)), plus the 1/2 of
           z^(-1/2): e^(-x) I_nu(x) at nu ~ 1.3 10^6, x ~ 1.4 10^12 lost
           41 bits on the balls, which this target accepted) */
        double lc = log2(1.0 + zn + num);

        if (scaled && (kind == KIND_K || (kind == KIND_I && arb_is_positive(acb_realref(z)))))
            lc = log2(1.5 + num * num / (zn + sqrt(zn * zn + num * num)));

        t = acb_rel_accuracy_bits(z);
        if (t > 0)
            t -= (slong) fmin(lc, 1e6);
        acc = FLINT_MIN(acc, t);
    }

    if (!acb_is_exact(nu))
    {
        double lc;

        /* (|d log F / d nu| ~ log(2 |nu| / |z|) for |z| < |nu| + 1, and
           asinh(|nu| / |z|) beyond, which is |nu| / |z| for |z| >> |nu|:
           the logarithm alone, log(|z| / (2 |nu|)), took K_nu(z) at
           |nu| ~ 1.5 10^6, |z| ~ 7 10^9 to lose 24 bits, against 8) */
        if ((kind == KIND_I || kind == KIND_K) && zn >= num + 1.0
                && arb_is_positive(acb_realref(z)))
            /* (I and K in the right half-plane, which do not oscillate:
               |nu| asinh(|nu| / |z|) alone, |nu|^2 / |z| for |z| >> |nu|,
               where the oscillatory J and Y have the phase, ~ |nu|) */
            lc = log2(1.0 + num * asinh(num / zn));
        else
            lc = log2(1.0 + num * (1.0 + ((zn < num + 1.0)
                ? fabs(log(2.0 * (num + 1.0)) - log(fmax(zn, 1e-300)))
                : asinh(num / zn))));

        if (kind != KIND_K && arf_cmp_si(arb_midref(acb_realref(nu)), 0) < 0)
        {
            double n, d, lpole;
            arf_t u, v;

            arf_init(u);
            arf_init(v);

            /* distance of the midpoint to the nearest integer, exactly */
            arf_set_round(u, arb_midref(acb_realref(nu)), 53, ARF_RND_NEAR);
            n = -arf_get_d(u, ARF_RND_NEAR);
            arf_floor(u, arb_midref(acb_realref(nu)));
            arf_sub(v, arb_midref(acb_realref(nu)), u, 53, ARF_RND_NEAR);
            d = arf_get_d(v, ARF_RND_NEAR);
            d = fmin(d, 1.0 - d);
            d = fmax(d, fabs(arf_get_d(arb_midref(acb_imagref(nu)), ARF_RND_NEAR)));

            arf_clear(u);
            arf_clear(v);

            n = floor(n + 0.5);
            lpole = 2.0 * n * log2(fmax(2.0 * n / (2.718281828 * fmax(zn, 1e-300)), 1.0));
            if (d > 0.0)
                lpole = fmin(lpole, -log2(d));
            lpole = fmax(lpole, 0.0);
            lc = fmax(lc, log2(num) + lpole) + 1.0;
        }

        t = acb_rel_one_accuracy_bits(nu);
        if (t > 0)
            t -= (slong) FLINT_MIN(lc, 1e6);
        acc = FLINT_MIN(acc, t);
    }

    return acc;
}

/* the function is real for real nu on the nonnegative real z-axis, and
   for integer nu on the whole real axis (J and I); the computed
   imaginary part is then a ball around the exact value 0 */
int
_acb_hypgeom_bessel_model_real_case(int kind, const acb_t nu, const acb_t z)
{
    if (!acb_is_real(nu) || !acb_is_real(z))
        return 0;
    return arb_is_nonnegative(acb_realref(z))
        || ((kind == KIND_J || kind == KIND_I) && acb_is_int(nu));
}

/* Whether the bit-burst algorithm is expected to be the cheapest at
   exact nu and exact z of many bits, by the estimates of the dispatch
   below, with the costs of the other methods multiplied by fother (for
   the jets, bessel_jet.c) */
int
_acb_hypgeom_bessel_bb_better(int kind, const acb_t nu, const acb_t z, slong prec, double fother)
{
    bessel_model B;
    double zn, num, c_first, c_int;
    int asymp_first, intorder, series_plausible, int_ok;

    if (prec < BESSEL_BB_PREC || !acb_is_exact(nu) || !acb_is_exact(z)
        || acb_contains_zero(z) || !acb_is_finite(nu) || !acb_is_finite(z))
        return 0;

    if (_acb_hypgeom_bessel_bb_transition(kind, nu, z, prec))
        return 1;

    zn = ACB_HYPGEOM_ABS_D(z);
    num = ACB_HYPGEOM_ABS_D(nu);
    if (!isfinite(zn) || !isfinite(num) || zn > 1e300 || num > 1e300 || zn < 1e-300)
        return 0;

    intorder = (kind == KIND_Y || kind == KIND_K) && acb_contains_int(nu);
    _acb_hypgeom_bessel_model_init(&B, kind, nu, z, _acb_hypgeom_bessel_model_real_case(kind, nu, z), intorder, prec);
    series_plausible = (B.nser <= 10.0 * (16.0 * (double) prec + 480.0))
                        && ((intorder ? num : 0.0) <= 20.0 * (double) prec + 20000.0);
    int_ok = _acb_hypgeom_bessel_model_integration_applicable(nu, z);
    c_first = _acb_hypgeom_bessel_model_first_cost(&asymp_first, kind, &B, series_plausible, prec);
    c_int = _acb_hypgeom_bessel_model_integration_cost(kind, &B, _acb_hypgeom_bessel_model_saddle_curvature(kind, nu, z), prec, c_first,
        acb_is_real(z) && arb_is_positive(acb_realref(z)), 0);

    return _acb_hypgeom_bessel_bb_better_est(prec, c_first, asymp_first, int_ok ? c_int : INFINITY,
        kind, _acb_hypgeom_bessel_bb_rfac(kind, nu, z), fother);
}

/* The estimates of the dispatch below for exact nu, z, for the jets
   (bessel_jet.c), which take the route the values would take: the cost
   of the series or the expansion (*c_first; *asymp_first if the
   expansion), and of the integration (*c_int, infinite where it does not
   apply); 0 if there are none */
int
_acb_hypgeom_bessel_costs(double * c_first, int * asymp_first, double * c_int,
    int kind, const acb_t nu, const acb_t z, slong prec)
{
    bessel_model B;
    double zn, num;
    int intorder, series_plausible;

    if (!acb_is_exact(nu) || !acb_is_exact(z)
        || acb_contains_zero(z) || !acb_is_finite(nu) || !acb_is_finite(z))
        return 0;

    zn = ACB_HYPGEOM_ABS_D(z);
    num = ACB_HYPGEOM_ABS_D(nu);
    if (!isfinite(zn) || !isfinite(num) || zn > 1e300 || num > 1e300 || zn < 1e-300)
        return 0;

    intorder = (kind == KIND_Y || kind == KIND_K) && acb_contains_int(nu);
    _acb_hypgeom_bessel_model_init(&B, kind, nu, z, _acb_hypgeom_bessel_model_real_case(kind, nu, z), intorder, prec);
    series_plausible = (B.nser <= 10.0 * (16.0 * (double) prec + 480.0))
                        && ((intorder ? num : 0.0) <= 20.0 * (double) prec + 20000.0);
    *c_first = _acb_hypgeom_bessel_model_first_cost(asymp_first, kind, &B, series_plausible, prec);
    *c_int = _acb_hypgeom_bessel_model_integration_applicable(nu, z) ? _acb_hypgeom_bessel_model_integration_cost(kind, &B, _acb_hypgeom_bessel_model_saddle_curvature(kind, nu, z),
        prec, *c_first, acb_is_real(z) && arb_is_positive(acb_realref(z)), 0) : INFINITY;
    return 1;
}
