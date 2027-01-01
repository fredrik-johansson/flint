/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Saddle-point series for the integrals of exp(phi(w)) along the
    steepest-descent contours of sd_plan.c, with O(1) operations per
    term: the Gaussian-factored P-recursive series of the saddle-point
    paper, in the variable s = tanh(u/2).

    Let w_s be a simple saddle, c = phi(w_s), A = phi''(w_s).  With
    a = alpha e^w_s, b = beta e^-w_s (a - b = nu at the saddle),

        phi(w_s + u) - c = a (e^u - 1 - u) + b (e^-u - 1 + u)
                         = A (cosh u - 1) + nu (sinh u - u),

    which depends on A and nu only, for every kernel.  With e^u =
    (1 + s) / (1 - s) and du = 2 ds / (1 - s^2),

        e^(phi - c) dw = 2 e^(2 A s^2) rho(s) ds,

        log rho = 2 A s^4 / (1 - s^2) + nu (2 s / (1 - s^2) - 2 atanh s)
                  - log(1 - s^2),

    where rho is analytic in |s| < 1, rho(0) = 1, and rho'/rho = N / D
    with D = (1 - s^2)^2, N = 2 s + 4 nu s^2 + (8 A - 2) s^3 - 4 A s^5,
    so that (Lemma 3.6 of the paper, draft of 1 Jan 2027)

        (k + 1) rho_(k+1) = 2 k rho_(k-1) + 4 nu rho_(k-2) + (1 - k) rho_(k-3)
                            + 4 A (2 rho_(k-3) - rho_(k-5)).

    Along the line s = e^(i theta) t, t real, with A e^(2 i theta) =
    -|A|, the Gaussian is exp(-Lambda t^2 / 2), Lambda = 4 |A|, and
    integrating the Taylor polynomial of rho of degree K - 1 = 2J - 1
    against it on the whole line gives

        e^c b_1 sqrt(pi) S_J,   S_J = sum_(j < J) rho_(2j) (2j - 1)!! (-1/(4A))^j,

    b_1 = sqrt(-2/A) = e^(i theta) sqrt(2/|A|), oriented along the
    outgoing descent path.  Term by term this is the expansion of Debye
    type of the same integral in powers of 1/A (in the steepest-descent
    variable tau with P(u) = -tau^2, whose coefficients need a reversion
    of O(n^2) operations), with O(1) operations per term instead; in the
    variable tau it converges up to the other saddles, here up to the
    singularities s = +-1 of the variable, so that the series needs a
    larger |A| / prec for the same accuracy (about Lambda >= 8 to 20
    prec, depending on |nu / A|).  Where it does not reach the
    precision, the quadrature is used, which in that range costs no
    more than the expansion in tau would.

    Error bound (Theorem 3.3 of the paper, with t real).  For
    0 < V < r < 1 with Lambda r^2 > K - 1 and

        M >= max_(|s| = r) |rho(s)|,
        log M <= -log(1 - r^2) + 2 |A| r^4 / (1 - r^2)
                 + |nu| (4 r^3 / 3 + 2 r^5 / (1 - r^2))

    (term by term: 2 s / (1 - s^2) - 2 atanh s = sum over odd k >= 3 of
    2 (1 - 1/k) s^k), the integral over the segment |t| <= V, plus that
    of the Taylor polynomial over |t| > V, differs from b_1 sqrt(pi) S_J
    e^c by at most |e^c| b_1 sqrt(pi) (E1 + E3) with E1, E3 of the
    theorem.  The integral over the rest of the contour, from the ends
    W = w_s + 2 atanh(+-V e^(i theta)) of the segment to the valleys
    (a segment to a vertex of the planned polygon, the rest of the
    polygon and its tail), is bounded by sd_bound.c (the term E2 of the
    theorem); the contour is the one planned, up to the part between
    W and that vertex, and the integrand is entire.  The attainable
    accuracy is about exp(-c Lambda) for a constant c > 0 as long as
    the saddle is well separated from the other saddles (near a
    turning point, where A is small compared to |nu|^(2/3), the series
    does not reach the precision; the series with a cubic kernel of
    sd_cubic.c then applies to exact parameters, where it is expected to
    cost less than the quadrature, and otherwise the planner leaves the
    piece to the quadrature).

    What is rigorous and what is not.  The number of terms, r, V and
    the vertices where the polygon takes over are chosen in double
    precision so that the bound comes out below the tolerance; the
    bound is then computed in arb and mag arithmetic from enclosures
    of the saddle, A and c, and is valid whatever these choices.  The
    recurrence runs at a working precision which decreases with the
    size of the terms (heuristically; the result is an enclosure
    whatever the precision).

    This is implemented for the symmetric kernel alpha (e^w - e^-w) -
    nu w (Bessel functions) without a starting point, with parameters
    given as balls, and for the kernel of the incomplete gamma function
    with a starting point and exact parameters.  At low
    precision the sum runs in double-double or nfloat arithmetic with
    a priori error bounds (see sds_sum_dw and sds_sum_nf).
*/

#include <math.h>
#include <string.h>
#include "acb.h"
#include "acb_poly.h"
#include "gr.h"
#include "nfloat.h"
#include "dfloat.h"
#include "fmpq.h"
#include "fmpzi.h"
#include "fmpz_mat.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/sd.h"
#include "acb_hypgeom/sd_series_impl.h"

/* whether to expand at a rational point (0: no; 1: step by step;
   2: binary splitting), for exact alpha and nu of height h, and real or
   complex data.  (Measured, step by step against the sum with the
   full-precision A: real, equal at 1024 to 2048 bits, 1.3 times faster
   at 4096, 2.7 at 16384 and 4.5 at 65536; complex (Gaussian rationals),
   1.3 to 1.4 times slower at 1024 to 4096 bits, 1.1 times faster at
   8192, 2 at 16384.  Binary splitting overtakes the steps from about
   80000 bits for parameters of few bits, and from about 8000 h bits.) */
/* (for testing: 0 automatic, -1 never, 1 or 2 always; per thread) */
static FLINT_TLS_PREFIX int _sd_series_rational_mode = 0;

void
_acb_hypgeom_sd_series_set_rational_mode(int mode)
{
    _sd_series_rational_mode = mode;
}

int
_acb_hypgeom_sd_series_get_rational_mode(void)
{
    return _sd_series_rational_mode;
}

int
_acb_hypgeom_sd_series_rational_choice(const acb_t alpha, const acb_t nu, slong prec, int real)
{
    slong h;

    if (_sd_series_rational_mode != 0)
        return FLINT_MAX(_sd_series_rational_mode, 0);
    if (prec < (real ? 2000 : 8000))
        return 0;
    h = FLINT_MAX(_acb_hypgeom_sd_rational_height(arb_midref(acb_realref(alpha))),
                  _acb_hypgeom_sd_rational_height(arb_midref(acb_imagref(alpha))));
    h = FLINT_MAX(h, _acb_hypgeom_sd_rational_height(arb_midref(acb_realref(nu))));
    /* (binary splitting multiplies 7 x 6 matrices whose entries grow
       by about 10 h bits per step of the series, against a gain of some
       tens of bits: J_{3 2^62}(3 2^98) with h = 102, at 332193 bits, took
       20 s by binary splitting and 9.4 s step by step) */
    /* (measured for J at a rational point below the turning point,
       h = 23 to 63: binary splitting 1.2 to 2.5 times faster from about
       3000 h bits; J_nu(nu/17), nu ~ 1.5 10^9 at 2 10^5 bits, 1.0 s
       against 1.9 s) */
    /* (for a complex piece, as for J and Y above the turning point, the
       binary splitting over Z[i] costs about twice as much as step by
       step at 10^5 bits and 1.2 to 1.3 times at 2 10^5 bits, h = 30 to
       55: J_nu(13 nu / 11), nu = 2^32 11/8 + 1/4, at 10^5 bits 3.3 s
       against 1.7 s; the threshold is raised fourfold there) */
    if (!real)
    {
        if (prec >= 320000 && (prec >= 32000 * h || (h <= 64 && prec >= 12000 * h)))
            return 2;
    }
    else if (prec >= 80000 && (prec >= 8000 * h || (h <= 64 && prec >= 3000 * h)))
        return 2;
    if (h <= prec / 16)
        return 1;
    return 0;
}

/* planning in double precision **********************************************/

double
_acb_hypgeom_sd_series_logM(double aA, double anu, double adl, double r)
{
    double q = 1.0 - r * r;
    return -log(q) + 2.0 * aA * r * r * r * r / q
        + anu * (4.0 / 3.0 * r * r * r + 2.0 * r * r * r * r * r / q)
        + 2.0 * adl * r / q;
}

/* log (E1 + E3) of Theorem 3.3, given log M, or +inf if the constraints
   0 < V < r < 1, Lam r^2 > K fail:

       E1 = M (K-1)!! / ((1 - V/r) (Lam r^2)^(K/2)),
       E3 = 2 K M / sqrt(2 pi) (e^(-W^2/2) / W + Rh e^(-Rh^2/2) / (Rh^2 - K + 1)),

   W = sqrt(Lam) V, Rh = sqrt(Lam) r. */
double
_acb_hypgeom_sd_series_log_e13_d(double logM, double Lam, double K, double r, double V)
{
    double W, Rh2, Rh, E1, E3, t1, t2;

    W = sqrt(Lam) * V;
    Rh2 = Lam * r * r;
    Rh = sqrt(Rh2);

    if (!(0.0 < V && V < r && r < 1.0 && Rh2 > K - 1 + 1.0))
        return HUGE_VAL;

    E1 = logM + lgamma(K + 1) - 0.5 * K * log(2.0) - lgamma(0.5 * K + 1)
        - log1p(-V / r) - 0.5 * K * log(Rh2);

    t1 = -0.5 * W * W - log(W);
    t2 = log(Rh) - 0.5 * Rh2 - log(Rh2 - K + 1);
    E3 = logM + log(2.0 * K / sqrt(2 * SD_PI)) + _acb_hypgeom_sd_logaddexp(t1, t2);

    return _acb_hypgeom_sd_logaddexp(E1, E3);
}

/* log of b_1 sqrt(pi) (E1 + E3), relative to |e^c|, or +inf if the
   constraints fail */
double
_acb_hypgeom_sd_series_log_trunc(double aA, double anu, double adl, double K, double r, double V)
{
    return 0.5 * log(2.0 * SD_PI / aA)
        + _acb_hypgeom_sd_series_log_e13_d(_acb_hypgeom_sd_series_logM(aA, anu, adl, r), 4.0 * aA, K, r, V);
}

/* P(s) = 2 A s^2 / (1 - s^2) + nu (2 s / (1 - s^2) - log((1 + s) / (1 - s))) */
cd
_acb_hypgeom_sd_series_P(cd A, cd nu, cd s)
{
    cd s2 = cd_mul(s, s), q = cd_sub(cd_make(1.0, 0.0), s2), iq, l, t;
    double d = q.re * q.re + q.im * q.im;
    cd num, den;

    iq = cd_make(q.re / d, -q.im / d);
    if (cd_abs(s) < 0.25)
    {
        /* 2 s / (1 - s^2) - 2 atanh s = sum_(k >= 1) 2 (1 - 1/(2k+1)) s^(2k+1),
           without the cancellation of the two terms (for large nu, |s| is
           as small as 2^-50); |s|^2 <= 1/16: 16 terms for 2^-64 */
        cd p = s;
        int k;

        t = cd_make(0.0, 0.0);
        for (k = 1; k <= 16; k++)
        {
            p = cd_mul(p, s2);
            t = cd_add(t, cd_scale(p, 2.0 - 2.0 / (2.0 * k + 1.0)));
        }
    }
    else
    {
        num = cd_add(cd_make(1.0, 0.0), s);
        den = cd_sub(cd_make(1.0, 0.0), s);
        d = den.re * den.re + den.im * den.im;
        t = cd_mul(num, cd_make(den.re / d, -den.im / d));
        l = cd_make(log(cd_abs(t)), cd_arg(t));
        t = cd_sub(cd_scale(cd_mul(s, iq), 2.0), l);
    }
    return cd_add(cd_scale(cd_mul(cd_mul(A, s2), iq), 2.0), cd_mul(nu, t));
}

/* an estimate of the log of the integral of |e^(phi - c)| beyond the
   two ends of the segment |t| <= V (e: e^(i theta)) */
static double
sds_log_rest(cd A, cd nu, cd e, double V)
{
    double aA = cd_abs(A), res = -HUGE_VAL;
    int side;

    for (side = 0; side < 2; side++)
    {
        cd s = cd_scale(e, side ? V : -V), q;
        double g = _acb_hypgeom_sd_series_P(A, nu, s).re;

        q = cd_sub(cd_make(1.0, 0.0), cd_mul(s, s));
        res = _acb_hypgeom_sd_logaddexp(res, g + log(2.0 / cd_abs(q)) - log(4.0 * aA * V));
    }

    return res;
}

static double
sds_log_bound(cd A, cd nu, double adl, cd e, double K, double r, double V)
{
    double t = _acb_hypgeom_sd_series_log_trunc(cd_abs(A) * (1.0 - SDS_SLACK), cd_abs(nu) * (1.0 + SDS_SLACK), adl, K, r, V);
    if (t == HUGE_VAL)
        return t;
    return _acb_hypgeom_sd_logaddexp(t, sds_log_rest(A, nu, e, V));
}

/* The minimum over r, V of a log bound f(K, r, V) for K terms,
   approximately, for log M ~ c3 r^3 + c4 r^4 at small r: r from the
   stationary point of the main part of log E1 (4 c4 r^4 + 3 c3 r^3 = K),
   then V in (0, min(Vmax, 0.97 r)) by a golden-section search (E1
   increases with V; E3 and the tails decrease). */
static double
sds_best_rv(double * rbest, double * Vbest, _sd_series_logb_func fb, const void * ctx,
    double c3, double c4, double Lam, double K, double Vmax)
{
    double r, f, df, lo, hi, x1, x2, f1, f2;
    int it;

    /* Newton from above for g(r) = (4 c4 r^4 + 3 c3 r^3) / (1 - r^2)^2 - K
       (r d/dr log M = K, where the factor (1 - r^2)^-2 models the
       denominators of log M; within a few bits of the best r) */
    /* (starting from the smaller of the roots of the two terms alone,
       which is above the root of their sum and within a factor 2^(1/3)
       of it: Newton then converges in a few steps, also where c3 and c4
       are very different in size, as for |nu| = |A| = 10^77) */
    r = fmin(pow(K / (4.0 * c4 + 1e-300), 0.25), pow(K / (3.0 * c3 + 1e-300), 1.0 / 3.0));
    r = fmin(r, 0.97);
    for (it = 0; it < 12; it++)
    {
        double q = 1.0 - r * r, N = 4.0 * c4 * r * r * r * r + 3.0 * c3 * r * r * r;

        f = N / (q * q) - K;
        df = (16.0 * c4 * r * r * r + 9.0 * c3 * r * r) / (q * q) + 4.0 * r * N / (q * q * q);
        if (!(df > 0.0))
            break;
        r = r - f / df;
        if (!(r > 0.0))
            return HUGE_VAL;
        if (fabs(f) < 1e-6 * K)
            break;
    }
    /* (E1 also needs Lambda r^2 > K - 1, and 1 - r^2 not too small) */
    r = fmax(r, sqrt((K + 1.0) / Lam));
    r = fmin(r, 0.97);

    /* golden section on V */
    lo = 0.0;
    hi = fmin(Vmax, 0.995 * r);
    x1 = hi - 0.618 * (hi - lo);
    x2 = lo + 0.618 * (hi - lo);
    f1 = fb(ctx, K, r, x1);
    f2 = fb(ctx, K, r, x2);
    for (it = 0; it < 10; it++)
    {
        if (f1 <= f2)
        {
            hi = x2;
            x2 = x1; f2 = f1;
            x1 = hi - 0.618 * (hi - lo);
            f1 = fb(ctx, K, r, x1);
        }
        else
        {
            lo = x1;
            x1 = x2; f1 = f2;
            x2 = lo + 0.618 * (hi - lo);
            f2 = fb(ctx, K, r, x2);
        }
    }

    *rbest = r;
    if (f1 <= f2)
    {
        *Vbest = x1;
        return f1;
    }
    *Vbest = x2;
    return f2;
}

/* The least even K (up to about 3%, with r, V) whose bound f is below
   e^target; 0 if none <= Kmax (see sds_best_rv for c3, c4).  The bound as a function of K decreases
   to a minimum (the attainable accuracy) and then increases. */
slong
_acb_hypgeom_sd_series_choose(double * rbest, double * Vbest, _sd_series_logb_func fb, const void * ctx,
    double c3, double c4, double Lam, double Vmax, double target, slong Kmax)
{
    double r, V, est, bits = -target / SD_LN2, b;
    slong lo, hi, K, tol;

    /* initial estimate (residual of order 3): K = 6 p log(2) / log(Lambda / K) */
    est = fmax(bits, 2.0);
    for (K = 0; K < 3; K++)
        est = 6.0 * bits * SD_LN2 / log(fmax(Lam / est, 7.4));
    est = fmax(est, 2.0);
    est = fmin(est, (double) Kmax);

    hi = 2 * (slong) (est / 2.0 + 0.5);
    hi = FLINT_MAX(hi, 2);
    b = sds_best_rv(&r, &V, fb, ctx, c3, c4, Lam, hi, Vmax);

    if (!(b <= target))
    {
        /* near the attainable accuracy: bracket the minimum of the
           bound in K and find it by a golden-section search */
        slong a = 2 * (slong) (0.35 * hi), c = 2 * (slong) (1.4 * hi / 2.0 + 1), x1, x2;
        double fc, f1, f2;

        a = FLINT_MAX(a, 2);
        c = FLINT_MIN(c, Kmax);
        if (c <= hi)
            return 0;
        fc = sds_best_rv(&r, &V, fb, ctx, c3, c4, Lam, c, Vmax);
        /* (the minimum is between a and c unless the bound still
           decreases at c) */
        while (fc < b && c < Kmax)
        {
            a = hi;
            hi = c; b = fc;
            c = FLINT_MIN(2 * ((c * 3 / 2) / 2 + 1), Kmax);
            fc = sds_best_rv(&r, &V, fb, ctx, c3, c4, Lam, c, Vmax);
            if (b <= target)
                break;
        }

        if (!(b <= target))
        {
            x1 = 2 * ((c - (slong) (0.618 * (c - a))) / 2);
            x2 = 2 * ((a + (slong) (0.618 * (c - a))) / 2);
            f1 = sds_best_rv(&r, &V, fb, ctx, c3, c4, Lam, x1, Vmax);
            f2 = sds_best_rv(&r, &V, fb, ctx, c3, c4, Lam, x2, Vmax);
            while (c - a > 4 && !(f1 <= target) && !(f2 <= target))
            {
                if (f1 <= f2)
                {
                    c = x2;
                    x2 = x1; f2 = f1;
                    x1 = 2 * ((c - (slong) (0.618 * (c - a))) / 2);
                    f1 = sds_best_rv(&r, &V, fb, ctx, c3, c4, Lam, x1, Vmax);
                }
                else
                {
                    a = x1;
                    x1 = x2; f1 = f2;
                    x2 = 2 * ((a + (slong) (0.618 * (c - a))) / 2);
                    f2 = sds_best_rv(&r, &V, fb, ctx, c3, c4, Lam, x2, Vmax);
                }
            }
            if (f1 <= target)
                hi = x1;
            else if (f2 <= target)
                hi = x2;
            else
                return 0;
            b = target;
        }
    }

    /* the least passing K below hi */
    lo = hi;
    while (1)
    {
        if (lo <= 2)
        {
            lo = 0;
            break;
        }
        lo = 2 * ((lo * 3 / 4) / 2);
        lo = FLINT_MAX(lo, 2);
        if (!(sds_best_rv(&r, &V, fb, ctx, c3, c4, Lam, lo, Vmax) <= target))
            break;
        hi = lo;
    }

    tol = FLINT_MAX(2, hi / 32);
    while (hi - lo > tol)
    {
        K = 2 * ((lo + hi) / 4);
        if (K <= lo)
            break;
        if (sds_best_rv(&r, &V, fb, ctx, c3, c4, Lam, K, Vmax) <= target)
            hi = K;
        else
            lo = K;
    }

    sds_best_rv(rbest, Vbest, fb, ctx, c3, c4, Lam, hi, Vmax);
    return hi;
}

/* the log bound of a piece, as a callback for the search */
typedef struct
{
    cd A, nu, e;
    double adl;
}
sds_ctx;

static double
sds_log_bound_cb(const void * vctx, double K, double r, double V)
{
    const sds_ctx * c = vctx;
    return sds_log_bound(c->A, c->nu, c->adl, c->e, K, r, V);
}

static slong
sds_choose(double * rbest, double * Vbest, cd A, cd nu, double adl, cd e, double target, slong Kmax, double Vmax)
{
    sds_ctx c;
    double aA = cd_abs(A) * (1.0 - SDS_SLACK), anu = cd_abs(nu) * (1.0 + SDS_SLACK);

    c.A = A; c.nu = nu; c.e = e; c.adl = adl;
    return _acb_hypgeom_sd_series_choose(rbest, Vbest, sds_log_bound_cb, &c,
        4.0 / 3.0 * anu, 2.0 * aA, 4.0 * aA, Vmax, target, Kmax);
}

/* Cost estimate in microseconds on a typical machine (in the units of
   _acb_hypgeom_sd_quad_cost, against which it is compared): planning, the saddle
   and the bounds, and K steps of the recurrence, in double-double
   arithmetic (wp <= 110, K <= 200), nfloat (wp <= 256) or ball
   arithmetic, real or complex according to A and nu; fitted to the
   measured ratios to the quadrature for 64 <= wp <= 8192. */
/* the cubic kernel (sd_cubic.c): relative to sds_cost at the working
   precision, times the square of the ratio of the working precision with
   the loss to it (fitted to the measured ratios to the quadrature for
   256 <= prec <= 4096, conservatively at high precision) */
#define SDC_COSTF 2.2

double
_acb_hypgeom_sd_series_cost0(slong K, slong wp, int real)
{
    double p = (double) wp, step;

    if (wp <= 110 && K <= 200)
        return 30.0 + (double) K * (real ? 0.12 : 0.15);

    if (wp <= 256)
        return 40.0 + (double) K * (real ? 0.2 : 0.4);

    step = 0.7 * (0.4 + 1.7 * pow(p / 4096.0, 1.33));
    if (!real)
        step *= 3.0;

    return (real ? 42.0 : 63.0) + 0.014 * p + (double) K * step;
}

/* The sum of the Gaussian series (_acb_hypgeom_sd_series_sum) alone, as measured
   for 128 <= wp <= 4000 and 100 <= K <= 3000 against the quadrature
   (the steps after the first thousand cost less, at the precision
   lowered with the size of the terms; complex steps cost 2.8 times as
   much).  _acb_hypgeom_sd_series_cost0 is the earlier estimate, relative to which the
   costs of the cubic kernel and of the series at an end point were
   fitted. */
static double
sds_cost(slong K, slong wp, int real)
{
    double p = (double) wp, step;

    if (wp <= 110 && K <= 200)
        return 30.0 + (double) K * (real ? 0.12 : 0.15);

    if (wp <= 256)
        return 40.0 + (double) K * (real ? 0.38 : 0.75);

    step = 0.5 + 1.5 * pow(p / 4096.0, 1.54);
    if (K > 1000)
        step *= pow(1000.0 / (double) K, 0.25);
    if (!real)
        step *= 2.8;

    return (real ? 42.0 : 63.0) + 0.014 * p + (double) K * step;
}

double
_acb_hypgeom_sd_series_sum_cost(slong K, slong wp, int real)
{
    return _acb_hypgeom_sd_series_cost0(K, wp, real);
}

/* a lower bound for _acb_hypgeom_sd_series_cost, at no cost (with the factor 0.7
   in place of 0.55 it was above _acb_hypgeom_sd_series_cost by up to 18 percent for
   |nu| / |A| < 0.3, |A| from 10 to 10^4 times the precision: from 256
   to 10^5 bits, 0.82 to 0.88 times it with the factor 0.7 at
   |nu| / |A| = 0.001, from 1024 bits; J_nu(13 nu), nu ~ 2^17 11/8, at
   8192 bits took the expansion, 28 ms, for 17 ms by the integration) */
double
_acb_hypgeom_sd_series_cost_lower(double absA, int real, slong prec)
{
    double K;

    if (!(absA > 0.0) || !(4.0 * absA > 0.3 * prec))
        return INFINITY;
    K = 0.55 * 6.0 * prec * SD_LN2 / log(fmax(4.0 * absA / prec, 7.4));
    return sds_cost((slong) K, prec + 40, real);
}

/* a quick estimate (without the search for K), for contours known in
   advance (_acb_hypgeom_sd_series_line), with q = |nu| / |A|.  Where the series does
   not reach the precision, the planned contour follows, at the cost of
   the quadrature and its nodes (computed on the first use at each
   precision: a second at 4000 bits), so the estimate must say where it
   applies.  The least |A| for which the search for K succeeds, measured
   from 64 to 4096 bits (I and K: q < 1, from 2.4 prec at q = 0.1 to 4.9
   prec at q = 0.99; J: from 5.0 prec at q = 1 to 35 prec at q = 5),
   is within 5 percent below (2.2 + 1.9 q + 0.95 q^2) (prec + 12). */
double
_acb_hypgeom_sd_series_cost_quick(double absA, double q, int real, slong prec)
{
    /* K / prec measured along the real line (I and K at 333 and 1000
       bits) at q = 0.1 as a function of f = |A| / (T (prec + 12)),
       T the threshold below; it grows by about a quarter towards q = 1,
       and decreases like 1 / log(|A| / prec) beyond f = 10 */
    static const double fs[6] = { 1.0, 1.2, 1.5, 2.0, 4.0, 10.0 };
    static const double ks[6] = { 1.82, 1.38, 1.13, 0.94, 0.715, 0.555 };
    double K, T, f, g;
    int i;

    T = 2.2 + 1.9 * q + 0.95 * q * q;
    if (!(absA > 0.0) || !(absA < 1e300) || !(q < 1e100)
        || !(absA >= T * (prec + 12.0)))
        return INFINITY;

    f = absA / (T * (prec + 12.0));
    if (f >= 10.0)
        g = ks[5] * log(96.0) / log(9.6 * f);
    else
    {
        for (i = 0; f > fs[i + 1]; i++) ;
        g = ks[i] + (ks[i + 1] - ks[i]) * log(f / fs[i]) / log(fs[i + 1] / fs[i]);
    }

    K = prec * g * (1.0 + 0.25 * (FLINT_MIN(q, 1.0) - 0.1));
    return sds_cost((slong) K, prec + 40, real);
}

double
_acb_hypgeom_sd_series_cost(double absA, double q, int real, slong prec)
{
    double r, V, Lam = 4.0 * absA, target;
    slong K;
    cd A, nu, e;

    if (!(absA > 0.0) || !(q < 1e300) || !(absA < 1e300))
        return INFINITY;
    /* (a quick exit: the series needs Lambda > K) */
    if (!(Lam > 0.3 * prec))
        return INFINITY;

    /* a real model problem: the rest is estimated along the real line */
    A = cd_make(-absA, 0.0);
    nu = cd_make(q * absA, 0.0);
    e = cd_make(1.0, 0.0);
    target = -(prec + 8.0) * SD_LN2 + 0.5 * log(2.0 * SD_PI / absA);
    K = sds_choose(&r, &V, A, nu, 0.0, e, target, 8 * prec + 200, 1.0);
    if (K == 0)
        return INFINITY;

    return sds_cost(K, prec + 40, real);
}

/* a quick estimate of the cost of the series with the cubic kernel
   (sd_cubic.c) near a turning point, for exact parameters, without the
   plan: K and the loss as measured for |z| = 20 prec, as functions of
   the closeness t = |A|^2 / (2 |nu|^2) / 0.09 to the turning point
   (|A|^2 = |z^2 - nu^2| for the Bessel functions): K = prec (1.8 - 0.9 t),
   loss = prec min(1, 1.2 t).  Infinite where the plan does not succeed
   (_acb_hypgeom_sd_cubic_plan finds no K, with the segment limited by the planned
   contour), as measured from 1024 to 4096 bits: on both sides of the
   turning point for |nu| >= 12 prec and |A|^2 >= 0.12 |nu| prec, that is
   |z - nu| >= 0.06 prec (the least |A| / prec grows from 1 at
   |nu| = 12 prec to 3 at 80 prec); below 12 prec on one side at most,
   and nowhere below 6 prec.  (Otherwise the integration falls back to
   the quadrature, at many times this estimate.) */
/* For |nu| far beyond the precision, the series with the cubic kernel
   converges at about (2/15) log(|nu| / K) + 1/6 per term (from
   |rho_k| <= M r^-k with log M ~ 2 |nu| r^5 at the best r and the moments
   ~ (k / (3|c|))^(k/3)), also at the turning point itself: the least K
   with K ((2/15) log(|nu| / K) + 1/6) >= bits log 2, or a large value
   where that is not below 2 prec (the measured cases below). */
slong
_acb_hypgeom_sd_cubic_K_est(double anu, slong prec)
{
    double b = (prec + 10.0) * 0.6931471805599453, K = 0.5 * prec, rate;
    int i;

    if (!(anu > 0.0) || !(anu < 1e300))
        return 8 * prec;
    for (i = 0; i < 4; i++)
    {
        rate = (2.0 / 15.0) * log(anu / K) + 1.0 / 6.0;
        if (!(rate > 0.3))
            return 8 * prec;
        K = b / rate + 10.0;
    }
    if (!(K < 2.0 * prec))
        return 8 * prec;
    return (slong) K;
}

double
_acb_hypgeom_sd_cubic_cost_est(double absA, double anu, slong prec)
{
    double t, K, loss;

    if (!(anu > 0.0) || !(absA >= 0.0) || !(anu < 1e300))
        return INFINITY;

    /* (|nu| far beyond the precision: also close to the turning point;
       the loss as measured at |nu| = 20 prec) */
    if (anu >= 1000.0 * prec && absA * absA < 0.18 * anu * anu)
    {
        K = (double) _acb_hypgeom_sd_cubic_K_est(anu, prec);
        if (K < 2.0 * prec)
        {
            t = fmin(1.0, absA * absA / (2.0 * anu * anu) / 0.09);
            loss = prec * fmin(1.0, 1.2 * t);
            return SDC_COSTF * _acb_hypgeom_sd_series_cost0((slong) K, prec + 40, 0)
                * pow((prec + 40 + loss) / (prec + 40.0), 2) + 150.0;
        }
    }

    if (!(anu >= 12.0 * prec))
        return INFINITY;
    /* (closer to the turning point: from the estimate of K, if the
       series reaches the precision at all) */
    if (!(absA * absA >= 0.12 * anu * prec))
    {
        K = (double) _acb_hypgeom_sd_cubic_K_est(anu, prec);
        if (!(K < 2.0 * prec))
            return INFINITY;
        return SDC_COSTF * _acb_hypgeom_sd_series_cost0((slong) K, prec + 40, 0) + 150.0;
    }
    t = fmin(1.0, absA * absA / (2.0 * anu * anu) / 0.09);
    K = prec * (1.8 - 0.9 * t);
    loss = prec * fmin(1.0, 1.2 * t);
    /* (measured against the integration of J, 1024 to 4096 bits, |nu|
       from 12 to 80 prec: right within a factor 1.4 at 1024 bits and
       from 40 prec, but low by up to 3 (median) at 12 prec and 4096
       bits, where K and the loss grow faster: the factor below) */
    return (1.0 + 0.5 * fmax(0.0, log2(prec / 1024.0)) * fmax(0.0, 40.0 * prec / anu - 1.0))
        * (SDC_COSTF * _acb_hypgeom_sd_series_cost0((slong) K, prec + 40, 0)
            * pow((prec + 40 + loss) / (prec + 40.0), 2) + 150.0);
}

/* tanh(u/2) = (e^u - 1) / (e^u + 1), also for tiny |u| (as small as
   2^-250 for large parameters) */
cd
_acb_hypgeom_sd_series_tanh_half(cd u)
{
    if (cd_abs(u) < 1e-3)
    {
        /* v - v^3/3 + 2 v^5/15 - 17 v^7/315, v = u/2 */
        cd v = cd_scale(u, 0.5), v2 = cd_mul(v, v);
        return cd_mul(v, cd_add(cd_make(1.0, 0.0), cd_mul(v2, cd_add(cd_make(-1.0 / 3.0, 0.0),
            cd_mul(v2, cd_add(cd_make(2.0 / 15.0, 0.0), cd_scale(v2, -17.0 / 315.0)))))));
    }
    else
    {
        cd ex = cd_scale(cd_expi(u.im), exp(u.re));
        cd num = cd_sub(ex, cd_make(1.0, 0.0)), den = cd_add(ex, cd_make(1.0, 0.0));
        double dd = den.re * den.re + den.im * den.im;
        return cd_mul(num, cd_make(den.re / dd, -den.im / dd));
    }
}

/* the bits of the exact parameters for the computations in double
   precision of the plan which need them: their sizes as numbers of bits
   and their magnitudes (a parameter 2^500 has one bit, but the saddles
   can be 2^-170 apart) */
slong
_acb_hypgeom_sd_series_param_bits(const sd_problem * P)
{
    slong e = 0, f;
    int i;

    for (i = 0; i < 2; i++)
    {
        acb_srcptr x = i ? P->xal : P->xnu;
        mag_t m;

        f = acb_bits(x);
        e = FLINT_MAX(e, f);
        mag_init(m);
        acb_get_mag(m, x);
        if (mag_is_finite(m) && mag_cmp_2exp_si(m, 0) > 0)
            e = FLINT_MAX(e, (slong) fmin(mag_get_d_log2_approx(m) + 1.0, 100000.0));
        mag_clear(m);
    }
    return FLINT_MIN(e, 4000);
}

/* the midpoint of x as a complex double */
cd
_acb_hypgeom_sd_series_acb_get_cd2(const acb_t x)
{
    return cd_make(arf_get_d(arb_midref(acb_realref(x)), ARF_RND_NEAR),
        arf_get_d(arb_midref(acb_imagref(x)), ARF_RND_NEAR));
}

/* phi'' at the saddle of a piece (the vertex mid), as a double for the
   plan.  For large parameters (frames), the doubles of the frame give
   phi'' only to about 2^-53 |nu| in absolute terms, which is no accuracy
   at all close to a turning point (|A| << |nu|): there A = +- sqrt(nu^2 -
   4 alpha^2) of the symmetric kernel from the exact parameters, with the
   sign of the saddle w = log((nu + A) / (2 alpha)) closer to the vertex.
   (A double approximation of A to some bits is all that is needed: the
   series uses A in ball arithmetic, see _acb_hypgeom_sd_series_saddle_sym.)

   For a piece through a degenerate saddle of the plan standing for a
   pair of close saddles (pc->pair), the saddle is the higher of the two
   (Re phi), or with lower the lower one, for any size of the
   parameters, and A is phi'' there.  The
   (absolute) position of the saddle is set in ws: the vertex, or for a
   pair the saddle; also relative to the frame in wsr. */
cd
_acb_hypgeom_sd_series_mid_d2(cd * ws, cd * wsr, const sd_problem * P, const sd_piece * pc, int mid, int lower)
{
    cd phi, d1, d2;

    _acb_hypgeom_sd_phi(&phi, &d1, &d2, P, pc->fr, pc->pts[mid]);
    *ws = cd_add(pc->fr->w0, pc->pts[mid]);
    *wsr = pc->pts[mid];

    if ((P->big || pc->pair) && P->sym && P->xal != NULL && P->xnu != NULL
        && acb_is_finite(P->xal) && acb_is_finite(P->xnu))
    {
        acb_t A, t, u, w;
        slong e, wp;
        cd w0 = cd_add(pc->fr->w0, pc->pts[mid]), Ad, best = d2, wbest = w0;
        double dbest = HUGE_VAL, kbest = 0.0;
        int sgn, sbest = 0;

        acb_init(A); acb_init(t); acb_init(u); acb_init(w);

        e = _acb_hypgeom_sd_series_param_bits(P);
        wp = 2 * e + 128;
        acb_mul(t, P->xnu, P->xnu, wp);
        acb_mul(u, P->xal, P->xal, wp);
        acb_mul_2exp_si(u, u, 2);
        acb_sub(t, t, u, wp);
        acb_sqrt(A, t, wp);

        Ad.re = arf_get_d(arb_midref(acb_realref(A)), ARF_RND_NEAR);
        Ad.im = arf_get_d(arb_midref(acb_imagref(A)), ARF_RND_NEAR);

        /* z1 = (nu + A) / (2 alpha) = 2 alpha / (nu - A), from the larger
           of nu +- A; the saddles are log z1 (for +A) and -log z1 (for -A),
           up to multiples of 2 pi i */
        acb_add(t, P->xnu, A, wp);
        acb_sub(w, P->xnu, A, wp);
        acb_mul_2exp_si(u, P->xal, 1);
        /* (to the full precision: log z1 can be as small as 2^-170) */
        if (arf_cmpabs(arb_midref(acb_realref(t)), arb_midref(acb_realref(w))) >= 0
            || arf_cmpabs(arb_midref(acb_imagref(t)), arb_midref(acb_imagref(w))) >= 0)
            acb_div(t, t, u, wp);
        else
            acb_div(t, u, w, wp);

        if (acb_is_finite(A) && isfinite(Ad.re) && isfinite(Ad.im)
            && acb_is_finite(t) && !acb_contains_zero(t))
        {
            acb_log(w, t, wp);

            /* (for a pair: Re phi at the saddles +-L + 2 pi i k, with
               phi(L) = nu (tanh L - L) at the saddle L, as phi is odd) */
            if (pc->pair)
            {
                cd L = cd_make(arf_get_d(arb_midref(acb_realref(w)), ARF_RND_NEAR),
                    arf_get_d(arb_midref(acb_imagref(w)), ARF_RND_NEAR)), phL, tl;

                if (cd_abs(L) < 0.05)
                {
                    /* tanh L - L = -L^3/3 + 2 L^5/15 - 17 L^7/315 + ... */
                    cd L2 = cd_mul(L, L), L3 = cd_mul(L2, L);
                    tl = cd_mul(L3, cd_add(cd_make(-1.0 / 3.0, 0.0),
                        cd_mul(L2, cd_add(cd_make(2.0 / 15.0, 0.0),
                        cd_mul(L2, cd_add(cd_make(-17.0 / 315.0, 0.0), cd_scale(L2, 62.0 / 2835.0)))))));
                }
                else
                {
                    /* (tanh L = 1 - 2 / (e^(2L) + 1)) */
                    cd e2 = cd_exp(cd_scale(L, 2.0));
                    tl = cd_sub(cd_sub(cd_make(1.0, 0.0), cd_div(cd_make(2.0, 0.0), cd_add(e2, cd_make(1.0, 0.0)))), L);
                }
                phL = cd_mul(P->nu, tl);
                dbest = -HUGE_VAL;
                for (sgn = 1; sgn >= -1; sgn -= 2)
                {
                    double k, h;

                    d1 = cd_scale(L, sgn);
                    k = floor((w0.im - d1.im) / (2.0 * SD_PI) + 0.5);
                    d1.im += 2.0 * SD_PI * k;
                    /* Re(sgn phi(L) - 2 pi i k nu) */
                    h = sgn * phL.re + 2.0 * SD_PI * k * P->nu.im;
                    if (lower)
                        h = -h;
                    if (h > dbest)
                    {
                        dbest = h;
                        best = (sgn == 1) ? Ad : cd_neg(Ad);
                        wbest = d1;
                        sbest = sgn;
                        kbest = k;
                    }
                }
                if (isfinite(dbest) && fabs(kbest) < 1e15)
                {
                    d2 = best;
                    *ws = wbest;
                    /* (relative to the frame, without the rounding of the
                       doubles: the saddles can be 2^-170 apart) */
                    if (sbest < 0)
                        acb_neg(w, w);
                    acb_const_pi(t, wp);
                    acb_mul_onei(t, t);
                    acb_mul_si(t, t, 2 * (slong) kbest, wp);
                    acb_add(w, w, t, wp);
                    if (pc->fr->rel)
                        acb_sub(w, w, &pc->fr->base, wp);
                    *wsr = cd_make(arf_get_d(arb_midref(acb_realref(w)), ARF_RND_NEAR),
                        arf_get_d(arb_midref(acb_imagref(w)), ARF_RND_NEAR));
                }
            }
            else
            {
                for (sgn = 1; sgn >= -1; sgn -= 2)
                {
                    double dist, k;

                    d1.re = sgn * arf_get_d(arb_midref(acb_realref(w)), ARF_RND_NEAR);
                    d1.im = sgn * arf_get_d(arb_midref(acb_imagref(w)), ARF_RND_NEAR);
                    k = floor((w0.im - d1.im) / (2.0 * SD_PI) + 0.5);
                    d1.im += 2.0 * SD_PI * k;
                    dist = cd_abs(cd_sub(d1, w0));
                    if (dist < dbest)
                    {
                        dbest = dist;
                        best = (sgn == 1) ? Ad : cd_neg(Ad);
                    }
                }
                d2 = best;
            }
        }

        acb_clear(A); acb_clear(t); acb_clear(u); acb_clear(w);
    }

    return d2;
}

/* the valley direction of c s^3 (arg s = (pi - arg c + 2 pi m) / 3)
   closest to the direction d */
static cd
sds_cubic_valley_dir(cd c, cd d)
{
    double best = -HUGE_VAL, a0 = (SD_PI - cd_arg(c)) / 3.0, ad = cd_abs(d);
    cd e = cd_make(1.0, 0.0);
    int m;

    for (m = 0; m < 3; m++)
    {
        cd v = cd_expi(a0 + 2.0 * SD_PI * m / 3.0);
        double dot = (ad > 0.0) ? (v.re * d.re + v.im * d.im) / ad : 0.0;
        if (dot > best)
        {
            best = dot;
            e = v;
        }
    }
    return e;
}

/* The index of the saddle among the vertices of a piece: pc->mid for
   the two descent paths of a simple saddle joined into one piece, and
   otherwise (a piece through a saddle which continues to another
   saddle, as between the two real saddles of J and Y for real nu > z)
   the interior vertex of largest Re phi, if phi' vanishes there to the
   accuracy of the doubles; -1 if there is none. */
int
_acb_hypgeom_sd_series_mid(const sd_problem * P, const sd_piece * pc)
{
    cd phi, d1, d2;
    double best = -HUGE_VAL;
    int j, jb = -1;

    if (pc->mid >= 0)
        return pc->mid;

    for (j = 1; j + 1 < pc->npts; j++)
    {
        _acb_hypgeom_sd_phi(&phi, &d1, &d2, P, pc->fr, pc->pts[j]);
        if (phi.re > best)
        {
            best = phi.re;
            jb = j;
        }
    }

    if (jb < 0)
        return -1;

    _acb_hypgeom_sd_phi(&phi, &d1, &d2, P, pc->fr, pc->pts[jb]);
    if (!(cd_abs(d1) * cd_abs(d1) <= 1e-12 * cd_abs(d2) * (1.0 + cd_abs(pc->pts[jb]))))
        return -1;

    return jb;
}

/* (see sd.h) */
int
_acb_hypgeom_sd_turning_ok(const sd_problem * P, slong prec)
{
    slong lim = prec / 64;
    acb_t d;
    int ok, k;

    /* (Gaussian rational data too: the binary splitting over Gaussian
       integers, sdc_sum_turning_bs_complex) */
    if (prec < SD_TURN_PREC || !P->sym || P->xal == NULL || P->xnu == NULL
        || !acb_is_exact(P->xal) || !acb_is_exact(P->xnu)
        || acb_is_zero(P->xnu)
        || arf_bits(arb_midref(acb_realref(P->xal))) > lim
        || arf_bits(arb_midref(acb_imagref(P->xal))) > lim
        || arf_bits(arb_midref(acb_realref(P->xnu))) > lim
        || arf_bits(arb_midref(acb_imagref(P->xnu))) > lim)
        return 0;

    acb_init(d);
    ok = 1;
    for (k = 0; k < 2 && ok; k++)
    {
        acb_mul_2exp_si(d, P->xal, 1);
        if (k)
            acb_neg(d, d);
        acb_sub(d, d, P->xnu, 2 * lim + 64);
        ok = acb_is_exact(d) && arf_bits(arb_midref(acb_realref(d))) <= lim
            && arf_bits(arb_midref(acb_imagref(d))) <= lim;
    }
    acb_clear(d);
    return ok;
}

/* The cost (microseconds, measured at 33220 and 10^5 bits) of the series
   at the turning point by binary splitting: per term and bit of the
   data, 0.55 with the linear term in rho and 1.3 with the Airy kernel,
   plus for the latter Ai and Ai' by 0F1 at the precision raised by
   their cancellation (sd_cubic.c) */
static double
sds_turning_cost(const sdc_plan * cub, const sd_problem * P, slong prec)
{
    double lb = (double) arf_bits(arb_midref(acb_realref(P->xnu))) + 3.0;

    if (!cub->airy)
        return 0.55 * cub->K * lb + 1000.0;
    else
    {
        double X = 2.0 * cd_abs(cub->dl) / cbrt(4.0 * cd_abs(cub->nu));
        double wa = prec + fmin((4.0 / 3.0) * pow(X, 1.5) / SD_LN2, 4.0 * prec);
        return 1.3 * cub->K * lb + 0.0135 * pow(wa, 1.5) + 1000.0;
    }
}

/* (the ends W = w_0 + 2 atanh(sW) of the segment, where the rest of
   the contour begins, beyond the saddles, at 1.5 times their distance
   in s (once with the Airy kernel, or beyond the saddle of the kernel
   on its path), and the integrand there below the tolerance, in double
   precision: with the linear term in rho, the paths are those of c s^3,
   which for large |dl| can leave the integrand large on the rest of the
   contour, as where the contour continues to the higher saddle) */
static int
sds_turning_check(const sdc_plan * cub, const sd_problem * P, const sd_piece * pc,
    cd wsr, cd w0, double hw0, double logtol)
{
    int side;
    cd hs = cd_scale(cd_sub(wsr, w0), 0.5), p1, p2, p3;
    double ds = cd_abs(hs) * (1.0 + cd_abs(hs) * cd_abs(hs));   /* |tanh| <= this */

    /* (with the Airy kernel, a path through a saddle of the kernel has
       its end beyond that saddle, imin; a ray, beyond the distance of the
       saddles) */
    for (side = 0; side < 2; side++)
        if (!(cub->airy && cub->imin[side] > 1)
            && !(cd_abs(cub->sW[side]) >= (cub->airy ? 1.0 : 1.5) * ds))
            return 0;
    for (side = 0; side < 2; side++)
    {
        cd sw = cub->sW[side], u, W;
        /* 2 atanh s = log((1 + s) / (1 - s)) */
        u = cd_div(cd_make(1.0 + sw.re, sw.im), cd_make(1.0 - sw.re, -sw.im));
        u = cd_make(log(cd_abs(u)), cd_arg(u));
        W = cd_add(w0, u);
        _acb_hypgeom_sd_phi(&p1, &p2, &p3, P, pc->fr, W);
        if (!(p1.re - hw0 <= logtol + 10.0))
            return 0;
    }
    return 1;
}

/* The cubic series at the turning point w_0 = pi i k of the symmetric
   kernel (phi''(w_0) = 0) next to a pair of close saddles, in place of
   the series at the saddle w_s: with A = 0, the same nu and the linear
   term dl = phi'(w_0) = (-1)^k 2 alpha - nu (sd_cubic.c), all of whose
   coefficients are rational for rational alpha and nu, so that the sum
   runs by binary splitting (at w_s, A = sqrt(nu^2 - 4 alpha^2) is
   irrational).  For exact real alpha and nu, and dl, of few bits at high
   precision (w_0 and the vertices relative to the base point of the
   frame, if any; *w0r likewise).  The tolerance is moved from
   e^(phi(w_s)) to e^(phi(w_0)); the valleys of the cubic term are found
   from the directions of w_0 to the vertices beyond the saddles, and
   Vmax from the distances of the vertices to w_0 as in _acb_hypgeom_sd_series_prepare.
   Returns 0 if this does not apply or the plan fails. */
static int
sds_prepare_turning(sdc_plan * cub, cd * w0r, const sd_problem * P, const sd_piece * pc,
    cd wsr, double logtol, slong prec)
{
    double kd, ext[2] = { 0.0, 0.0 }, Vmax, hw0;
    slong k;
    cd w0, wa, c3, e, e0, ph, ph0, p1, p2, dl;
    acb_t d;
    int mid = _acb_hypgeom_sd_series_mid(P, pc), jj;

    /* (a piece from valley to valley: not one which continues to
       another saddle, whose end the series does not reach) */
    if (mid < 1 || mid > pc->npts - 2 || !(pc->pair || pc->mid >= 0) || !_acb_hypgeom_sd_turning_ok(P, prec))
        return 0;

    /* (w0 relative to the frame) */
    wa = pc->fr->rel ? cd_add(wsr, pc->fr->w0) : wsr;
    kd = floor(wa.im / SD_PI + 0.5);
    if (!(fabs(kd) < 1e6))
        return 0;
    k = (slong) kd;
    w0 = cd_make(0.0, SD_PI * kd);
    if (!(cd_abs(cd_sub(wa, w0)) < 0.25))
        return 0;
    if (pc->fr->rel)
        w0 = cd_sub(w0, pc->fr->w0);

    acb_init(d);
    acb_mul_2exp_si(d, P->xal, 1);
    if (k & 1)
        acb_neg(d, d);
    acb_sub(d, d, P->xnu, ARF_PREC_EXACT);
    dl = cd_make(arf_get_d(arb_midref(acb_realref(d)), ARF_RND_NEAR),
                 arf_get_d(arb_midref(acb_imagref(d)), ARF_RND_NEAR));
    acb_clear(d);

    /* (the valleys from the directions of w_0 to the first vertices on
       each side at 8 times the scale 2 |c|^(-1/3) of the cubic term in w
       and 3 times the distance of the saddles, or the last ones) */
    c3 = cd_scale(P->nu, 4.0 / 3.0);
    {
        double L = fmax(16.0 * pow(cd_abs(c3), -1.0 / 3.0), 3.0 * cd_abs(cd_sub(wsr, w0)));
        int side, step;
        cd dir[2];

        for (side = 0; side < 2; side++)
        {
            step = side ? 1 : -1;
            for (jj = mid + step; jj + step >= 0 && jj + step < pc->npts; jj += step)
                if (cd_abs(cd_sub(pc->pts[jj], w0)) >= L)
                    break;
            dir[side] = cd_sub(pc->pts[jj], w0);
        }
        e0 = sds_cubic_valley_dir(c3, dir[0]);
        e = sds_cubic_valley_dir(c3, dir[1]);
    }
    if (e.re == e0.re && e.im == e0.im)
        return 0;

    for (jj = 0; jj < pc->npts; jj++)
        if (jj != mid)
            ext[jj > mid] = fmax(ext[jj > mid], cd_abs(cd_sub(pc->pts[jj], w0)));
    Vmax = tanh(fmin(ext[0], ext[1]));

    /* the tolerance relative to e^(phi(w_0)) */
    _acb_hypgeom_sd_phi(&ph, &p1, &p2, P, pc->fr, wsr);
    _acb_hypgeom_sd_phi(&ph0, &p1, &p2, P, pc->fr, w0);
    hw0 = ph0.re;
    ph.re -= hw0;
    if (!isfinite(ph.re))
        return 0;
    logtol += ph.re;

    /* both kernels: c s^3 with the linear term in rho, and the Airy
       kernel 2 dl s + c s^3, whose binary splitting costs about twice
       as much per term (sd_cubic.c); the cheaper that passes the checks
       (sds_turning_check, sds_turning_cost) */
    {
        sdc_plan pls[2];
        int mode, ok[2] = { 0, 0 };

        for (mode = 0; mode < 2; mode++)
        {
            memset(pls + mode, 0, sizeof(sdc_plan));
            ok[mode] = _acb_hypgeom_sd_cubic_plan(pls + mode, cd_make(0.0, 0.0), P->nu, dl, mode, cd_sub(wsr, w0), e, e0, 0,
                logtol, Vmax, 8 * prec + 200)
                && sds_turning_check(pls + mode, P, pc, wsr, w0, hw0, logtol);
            if (!ok[mode])
                _acb_hypgeom_sd_cubic_clear(pls + mode);
        }
        if (ok[0] && ok[1])
        {
            mode = (sds_turning_cost(pls + 0, P, prec) <= sds_turning_cost(pls + 1, P, prec)) ? 0 : 1;
            _acb_hypgeom_sd_cubic_clear(pls + 1 - mode);
        }
        else if (ok[0] || ok[1])
            mode = ok[1];
        else
            return 0;
        *cub = pls[mode];
    }

    cub->turn = 1;
    cub->turn_k = k;
    cub->turn_h = ph.re;
    *w0r = w0;
    return 1;
}

int
_acb_hypgeom_sd_series_prepare(sds_plan * pl, const sd_problem * P, const sd_piece * pc, double logL,
    slong prec, slong wp, int check, double maxcost, int rat, int exact)
{
    cd phi, d1, d2, e, e0, dir, ws, wsr, w0t;
    double absA, tol, lead, top = pc->top, ctop = pc->c.re, g[2], lE, Vmax;
    int side, iter, mid = _acb_hypgeom_sd_series_mid(P, pc), npts = pc->npts, real, degenerate, pair, turn;

    pl->rat = 0;
    pl->quad = 0;
    if (pl->cub != NULL)
    {
        _acb_hypgeom_sd_cubic_clear(pl->cub);
        flint_free(pl->cub);
        pl->cub = NULL;
    }

    /* a piece estimated to be below the tolerance is only bounded:
       sel[i] marks it for the quadrature (which bounds it as such) */
    tol = logL - ctop - (prec + 5.0) * SD_LN2;
    if (tol > -12.0 && !check)
    {
        pl->K = -1;
        pl->cost = 15.0;
        return 1;
    }
    if (tol > -12.0)
    {
        lE = _acb_hypgeom_sd_logaddexp(pc->logtail[0], pc->logtail[1]);
        for (iter = 0; iter + 1 < npts; iter++)
            lE = _acb_hypgeom_sd_logaddexp(lE, _acb_hypgeom_sd_panel(g, P, pc->fr, pc->pts[iter], pc->pts[iter + 1], top));
        if (lE <= tol)
        {
            pl->K = 0;
            pl->prec = 2;
            pl->cost = 15.0;
            return 1;
        }
    }

    if (mid < 1 || mid > npts - 2)
    {
        /* a piece without a saddle (such as the short piece which joins
           two frames next to a saddle, for large parameters): left to
           the quadrature, at a cost estimated from its length in units
           of the scale |phi''|^(-1/2) of the integrand at its ends */
        double len = 0.0, sc = 0.0;
        int jj;

        for (jj = 0; jj + 1 < npts; jj++)
            len += cd_abs(cd_sub(pc->pts[jj + 1], pc->pts[jj]));
        for (jj = 0; jj < npts; jj += FLINT_MAX(npts - 1, 1))
        {
            _acb_hypgeom_sd_phi(&phi, &d1, &d2, P, pc->fr, pc->pts[jj]);
            sc = fmax(sc, sqrt(cd_abs(d2)) + cd_abs(d1) / fmax(1.0, sqrt(cd_abs(d2))));
        }
        if (!(len * sc < 1e300))
            return 0;
        pl->K = 0;
        pl->prec = prec;
        pl->quad = 1;
        pl->cost = 15.0 + _acb_hypgeom_sd_quad_cost(prec + 17.0) * fmin(1.0, len * sc + 0.01);
        return 1;
    }

    _acb_hypgeom_sd_phi(&phi, &d1, &d2, P, pc->fr, pc->pts[mid]);
    pl->lower = 0;
    d2 = _acb_hypgeom_sd_series_mid_d2(&ws, &wsr, P, pc, mid, 0);
    absA = cd_abs(d2);
    if (!(absA < 1e300))
        return 0;

    /* (a degenerate saddle, A = 0 to the accuracy of the doubles: only
       the cubic kernel, from the in- and outgoing directions of the
       piece in the valleys of the cubic term) */
    e0 = cd_make(0.0, 0.0);
    degenerate = 0;
    if (!(absA > 1e-300) || absA < 1e-6 * pow(4.0 * P->anu / 3.0, 2.0 / 3.0))
    {
        cd c3 = cd_scale(P->nu, 4.0 / 3.0);
        degenerate = 1;

        if (!P->sym || !exact || P->anu == 0.0)
            return 0;
        e = sds_cubic_valley_dir(c3, cd_sub(pc->pts[mid + 1], pc->pts[mid]));
        e0 = sds_cubic_valley_dir(c3, cd_sub(pc->pts[mid - 1], pc->pts[mid]));
        if (e.re == e0.re && e.im == e0.im)
            return 0;
    }
    else if (pc->pair)
    {
        /* (a pair of close saddles: the cubic kernel at the higher one,
           from the valley of the cubic term in which the piece starts
           to the one in which it ends) */
        cd c3 = cd_scale(P->nu, 4.0 / 3.0);

        if (!P->sym || !exact || P->anu == 0.0)
            return 0;
        e = sds_cubic_valley_dir(c3, cd_sub(pc->pts[mid + 1], pc->pts[mid]));
        e0 = sds_cubic_valley_dir(c3, cd_sub(pc->pts[mid - 1], pc->pts[mid]));
        if (e.re == e0.re && e.im == e0.im)
            return 0;

        /* (at the lower saddle if its descent paths lead to the two
           valleys, as for J, so that the contour does not pass the
           higher one) */
        {
            cd wsl, wsrl, Al = _acb_hypgeom_sd_series_mid_d2(&wsl, &wsrl, P, pc, mid, 1);
            if (_acb_hypgeom_sd_cubic_reaches(Al, P->nu, e, e0))
            {
                pl->lower = 1;
                d2 = Al;
                absA = cd_abs(d2);
                ws = wsl;
                wsr = wsrl;
            }
        }
    }
    else
    /* e^(i theta): A e^(2 i theta) = -|A|, along the outgoing path */
    {
        double th = 0.5 * (SD_PI - cd_arg(d2));
        e = cd_expi(th);
        dir = cd_sub(pc->pts[mid + 1], pc->pts[mid]);
        if (e.re * dir.re + e.im * dir.im < 0.0)
            e = cd_neg(e);
        e0 = cd_neg(e);
    }

    /* the tolerance relative to e^c; the first term is b_1 sqrt(pi), or
       for the cubic kernel about 2 Gamma(1/3) / 3^(1/2) |c|^(-1/3) (the
       smaller of the two: close to a turning point, the Gaussian scale
       |A|^(-1/2) exceeds the cubic one) */
    lead = 0.5 * log(2.0 / fmax(absA, 1e-300)) + 0.5 * log(SD_PI);
    if (P->anu > 0.0)
        lead = fmin(lead, log(3.1) - log(4.0 * P->anu / 3.0) / 3.0);
    /* (for a pair, relative to e^c at the saddle, which is higher than
       the vertex by sh) */
    {
        double sh = 0.0;
        if (pc->pair && !degenerate)
        {
            cd ph, p1, p2;
            _acb_hypgeom_sd_phi(&ph, &p1, &p2, P, pc->fr, wsr);
            sh = ph.re - top;
        }
        tol = fmax(lead, logL - ctop - sh) - (prec + 5.0) * SD_LN2;
        /* (at the lower saddle, the polygon of the piece passes the
           higher one, but the contour of the series does not) */
        if (pc->pair && !degenerate && pl->lower)
            tol = lead - (prec + 5.0) * SD_LN2;
    }
    tol = fmin(tol, lead - 4.0 * SD_LN2);
    pl->prec = (slong) ((lead - tol) / SD_LN2) + 1;
    pl->logtol = tol - log(8.0);
    real = (P->nu.im == 0.0) && (fabs(d2.im) <= 1e-10 * absA);

    /* the segment must end close to the polygon on both sides, where
       the descent path has been traced to the depth of the tolerance:
       V <= tanh(f d) for the distance d of the farthest vertex on the
       shorter side, with f = 1 (the Gaussian factor needs more depth
       than the quadrature; the segment from W back to that vertex
       stays close to the descent path), or f = 0.65 with frames (where
       the bound for a longer segment is not sharp) */
    {
        double ext[2] = { 0.0, 0.0 };
        int jj;

        for (jj = 0; jj < npts; jj++)
            if (jj != mid)
                ext[jj > mid] = fmax(ext[jj > mid], cd_abs(cd_sub(pc->pts[jj], wsr)));
        Vmax = tanh((P->big ? 0.65 : 1.0) * fmin(ext[0], ext[1]));

        /* (a piece through the saddle which continues to another saddle:
           the segment ends before it, |s| < tanh(d/2) for its distance d,
           so that the ends W stay on the side of the contour; otherwise
           W can pass the other saddle and come out on a path to another
           valley, close to a turning point, where the two are close) */
        if (pc->mid < 0)
        {
            for (jj = 0; jj < 2; jj++)
            {
                cd pe = pc->pts[jj ? npts - 1 : 0], ph, p1, p2;

                _acb_hypgeom_sd_phi(&ph, &p1, &p2, P, pc->fr, pe);
                if (cd_abs(p1) * cd_abs(p1) <= 1e-12 * cd_abs(p2) * (1.0 + cd_abs(pe)))
                    Vmax = fmin(Vmax, 0.9 * tanh(0.5 * ext[jj]));
            }
        }
    }

    /* (at a rational point, |delta| <= SDS_RAT_DELTA; rat holds the
       choices for real and for complex data) */
    pl->rat = real ? (rat & 3) : (rat >> 2);
    pl->K = 0;
    /* (below 128 bits, not under the threshold of _acb_hypgeom_sd_series_cost_quick,
       where the search for K mostly fails and costs a quarter of the
       quadrature: K_{100 + 1/3}(110) at 30 bits) */
    pair = pc->pair && !degenerate;
    if (!degenerate && !pair && 4.0 * absA > 0.3 * prec && !(prec < 128 && absA < (2.2 + 1.9 * fmin(cd_abs(P->nu) / absA, 1.0)
            + 0.95 * fmin(cd_abs(P->nu) / absA, 1.0) * fmin(cd_abs(P->nu) / absA, 1.0)) * (prec + 12.0)))
        pl->K = sds_choose(&pl->r, &pl->V, d2, P->nu, (pl->rat ? SDS_RAT_DELTA : 0.0) + pl->jadl, e, pl->logtol, 8 * pl->prec + 200, Vmax);

    turn = 0;
    if (pl->K != 0)
    {
        pl->cost = sds_cost(pl->K, wp - (prec - pl->prec), real);

        /* (at high precision, for exact rational data near a turning
           point: the series at the turning point if it is expected to
           cost less; the Gaussian series at a rational point step by
           step costs about 4e-4 us per term and bit, which sds_cost,
           fitted below 4000 bits, overestimates) */
        if (pl->rat != 2 && P->sym && exact && P->anu != 0.0 && pl->prec >= SD_TURN_PREC)
        {
            double cg = (pl->rat == 1) ? 4e-4 * pl->K * (double) (wp - (prec - pl->prec)) : pl->cost;
            sdc_plan * cub = flint_calloc(1, sizeof(sdc_plan));

            if (sds_prepare_turning(cub, &w0t, P, pc, wsr, pl->logtol, pl->prec)
                && sds_turning_cost(cub, P, pl->prec) < cg)
            {
                pl->cub = cub;
                turn = 1;
            }
            else
            {
                _acb_hypgeom_sd_cubic_clear(cub);
                flint_free(cub);
            }
        }

        if (!turn && pl->cost > maxcost)
            return 0;
    }

    if (pl->K == 0 || turn)
    {
        /* close to a turning point: the cubic kernel (exact parameters
           of moderate size); its target is for 2 (E1 + E3), relative to
           e^c, as above with the factor 8 of the Gaussian series */
        if (!P->sym || !exact || P->anu == 0.0)
            return 0;
        if (!turn)
            pl->cub = flint_calloc(1, sizeof(sdc_plan));
        /* (at high precision, for exact rational data: at the turning
           point next to the saddle, by binary splitting) */
        if (turn || sds_prepare_turning(pl->cub, &w0t, P, pc, wsr, pl->logtol, pl->prec))
        {
            /* (a merged piece, see sds_merge_turning: not where the
               Gaussian series at the higher saddle, as the pieces would
               have it, is expected to cost less, by a margin for the
               accuracy of the estimates: saddles well apart; pair = 3
               when the pieces have failed) */
            if (pc->pair == 2)
            {
                double th = 0.5 * (SD_PI - cd_arg(d2)), rg, Vg, cg;
                cd eg = cd_expi(th);
                slong Kg;

                dir = cd_sub(pc->pts[mid + 1], pc->pts[mid]);
                if (eg.re * dir.re + eg.im * dir.im < 0.0)
                    eg = cd_neg(eg);
                Kg = (4.0 * absA > 0.3 * prec) ? sds_choose(&rg, &Vg, d2, P->nu, (rat & 3) ? SDS_RAT_DELTA : 0.0,
                    eg, pl->logtol, 8 * pl->prec + 200, Vmax) : 0;
                cg = (Kg == 0) ? HUGE_VAL : ((rat & 3) == 2) ? 0.0
                    : ((rat & 3) == 1) ? 4e-4 * Kg * (double) (wp - (prec - pl->prec))
                    : sds_cost(Kg, wp - (prec - pl->prec), real);
                if (1.5 * cg < sds_turning_cost(pl->cub, P, pl->prec))
                {
                    _acb_hypgeom_sd_cubic_clear(pl->cub);
                    flint_free(pl->cub);
                    pl->cub = NULL;
                    return 0;
                }
            }
            d2 = cd_make(0.0, 0.0);
            wsr = w0t;
        }
        else
        {
            _acb_hypgeom_sd_cubic_clear(pl->cub);
            /* (a merged piece only for that, see sds_merge_turning) */
            if (pc->pair == 2 || pc->pair == 3)
            {
                flint_free(pl->cub);
                pl->cub = NULL;
                return 0;
            }
            /* (not planned if the cost with K terms, as measured or as
               estimated for large |nu|, and without the loss, exceeds the
               quadrature, or the quick estimate exceeds it by far) */
            if (SDC_COSTF * _acb_hypgeom_sd_series_cost0(FLINT_MIN((slong) (0.9 * pl->prec), _acb_hypgeom_sd_cubic_K_est(P->anu, pl->prec)),
                    wp - (prec - pl->prec), 0) + 150.0 > maxcost
                || _acb_hypgeom_sd_cubic_cost_est(absA, P->anu, pl->prec) > 1.5 * maxcost
                || !_acb_hypgeom_sd_cubic_plan(pl->cub, d2, P->nu, cd_make(0.0, 0.0), 0, cd_make(0.0, 0.0), e, e0, pair ? (pl->lower ? 2 : 1) : 0,
                    pl->logtol, Vmax, 8 * pl->prec + 200))
            {
                _acb_hypgeom_sd_cubic_clear(pl->cub);
                flint_free(pl->cub);
                pl->cub = NULL;
                return 0;
            }
        }
        pl->K = pl->cub->K;
        pl->r = pl->cub->r;
        pl->rat = 0;
        /* the bits lost in the sum (estimated in double precision) */
        {
            acb_t Ad, nd;
            acb_init(Ad); acb_init(nd);
            acb_set_d_d(Ad, d2.re, d2.im);
            acb_set_d_d(nd, P->nu.re, P->nu.im);
            pl->cub->loss = _acb_hypgeom_sd_cubic_loss(pl->cub, Ad, nd);
            /* (at the turning point, where the result is smaller than
               the first term by e^(Re phi(w_s) - Re phi(w_0))) */
            if (pl->cub->turn && !pl->cub->airy && pl->cub->turn_h < 0.0)
                pl->cub->loss += (slong) (-pl->cub->turn_h / SD_LN2) + 1;
            acb_clear(Ad); acb_clear(nd);
        }
        /* (two recurrences and the sum of K complex terms at the
           working precision plus the loss, the Airy functions, and the
           tracing and bounds; see SDC_COSTF; at the turning point by
           binary splitting, sds_turning_cost) */
        if (pl->cub->turn)
            pl->cost = sds_turning_cost(pl->cub, P, pl->prec);
        else
        {
            double w0 = wp - (prec - pl->prec), w1 = w0 + pl->cub->loss;
            pl->cost = SDC_COSTF * _acb_hypgeom_sd_series_cost0(pl->K, w0, 0) * (w1 / w0) * (w1 / w0) + 150.0;
        }
        if (pl->cost > maxcost)
            return 0;
    }

    /* on each side, the first vertex at least as far from the saddle as
       the end W of the segment (|W - w_s| = 2 |atanh(V)|), or the last
       vertex: the rest of the contour is bounded along the segment from
       W to that vertex and the polygon from there */
    for (side = 0; side < 2; side++)
    {
        int jj, step = side ? 1 : -1;
        double dW = 2.0 * atanh(pl->V);
        cd uW = cd_make(0.0, 0.0), ctr = wsr;

        /* (the cubic kernel: |W - w_s| = |2 atanh(sW)|) */
        if (pl->cub != NULL)
        {
            cd sw = pl->cub->sW[side];

            if (cd_abs(sw) < 0.25)
            {
                /* 2 atanh s = 2 (s + s^3/3 + s^5/5 + ...), without the
                   cancellation in log((1 + s)/(1 - s)) for small |s|
                   (as small as 2^-60 for large |nu|) */
                cd s2 = cd_mul(sw, sw), p = sw, a = sw;
                int k;
                for (k = 1; k <= 16; k++)
                {
                    p = cd_mul(p, s2);
                    a = cd_add(a, cd_scale(p, 1.0 / (2 * k + 1)));
                }
                uW = cd_scale(a, 2.0);
            }
            else
            {
                cd q = cd_mul(cd_make(1.0 + sw.re, sw.im), cd_make(1.0 - sw.re, sw.im));
                double d2q = (1.0 - sw.re) * (1.0 - sw.re) + sw.im * sw.im;
                /* (1 + s) / (1 - s) = (1 + s) conj(1 - s) / |1 - s|^2 */
                uW = cd_make(log(cd_abs(q) / d2q), cd_arg(q));
            }
            dW = cd_abs(uW);

            /* (at the turning point, the distances from the saddle vertex
               of the piece, from which the polygon goes out: the end W
               lies beyond the saddle, away from w_0) */
            if (pl->cub->turn)
            {
                ctr = pc->pts[mid];
                dW = cd_abs(cd_sub(cd_add(wsr, uW), ctr));
            }
        }

        for (jj = mid + step; jj >= 0 && jj < npts; jj += step)
            if (cd_abs(cd_sub(pc->pts[jj], ctr)) >= dW)
                break;
        if (jj < 0 || jj >= npts)
            jj -= step;
        if (jj == mid)
            return 0;

        pl->j[side] = jj;
    }

    return 1;
}

/* rigorous parts **********************************************************/

/* The saddle near the double w0, A = phi''(w_s) and c = phi(w_s) for
   the kernel alpha (e^w - e^-w) - nu w: with z = e^(w_s), alpha z^2 -
   nu z + alpha = 0 (phi' = 0), so that z = (nu + A) / (2 alpha) =
   2 alpha / (nu - A) for A = sqrt(nu^2 - 4 alpha^2) = alpha (z - 1/z)
   = phi''(w_s), whichever of the two forms does not cancel, the sign
   of A as in the double A0, w_s = log z + 2 pi i k for the k which
   matches w0 (certified by the distance, compared with the spacing
   2 pi of the branches), and c = alpha (z - 1/z) - nu w_s = A - nu w_s.
   For the kernel alpha e^w - nu w (sym = 0), z = nu / alpha and
   A = alpha z = nu, with the same c. */
int
_acb_hypgeom_sd_series_saddle_sym(acb_t w, acb_t A, acb_t c, const acb_t alpha, int sym, const acb_t nu,
    cd w0, cd A0, slong wp)
{
    acb_t t, u;
    arb_t pi;
    double ar, ai, wi, kk;
    int ok = 0;

    acb_init(t); acb_init(u);
    arb_init(pi);

    /* (the kernel alpha e^w - nu w: z = nu / alpha, A = alpha z = nu) */
    if (!sym)
    {
        acb_set(A, nu);
        acb_div(t, nu, alpha, wp);
        goto have_z;
    }

    acb_mul(t, nu, nu, wp);
    acb_mul(u, alpha, alpha, wp);
    acb_mul_2exp_si(u, u, 2);
    acb_sub(t, t, u, wp);
    acb_sqrt(A, t, wp);

    ar = arf_get_d(arb_midref(acb_realref(A)), ARF_RND_NEAR);
    ai = arf_get_d(arb_midref(acb_imagref(A)), ARF_RND_NEAR);
    if (ar * A0.re + ai * A0.im < 0.0)
        acb_neg(A, A);

    acb_mul_2exp_si(u, alpha, 1);
    acb_add(t, nu, A, wp);
    acb_sub(w, nu, A, wp);
    if (arf_cmpabs(arb_midref(acb_realref(t)), arb_midref(acb_realref(w))) >= 0
        && arf_cmpabs(arb_midref(acb_imagref(t)), arb_midref(acb_imagref(w))) >= 0)
        acb_div(t, t, u, wp);
    else
        acb_div(t, u, w, wp);

have_z:
    if (!acb_is_finite(t) || acb_contains_zero(t))
        goto cleanup;

    acb_log(w, t, wp);
    wi = arf_get_d(arb_midref(acb_imagref(w)), ARF_RND_NEAR);
    kk = floor((w0.im - wi) / (2.0 * SD_PI) + 0.5);
    if (!(fabs(kk) < 1e15))
        goto cleanup;
    if (kk != 0.0)
    {
        arb_const_pi(pi, wp);
        arb_set_d(acb_realref(t), 2.0 * kk);
        arb_addmul(acb_imagref(w), pi, acb_realref(t), wp);
    }

    /* the saddle of the contour */
    arb_set_d(acb_realref(t), w0.re);
    arb_set_d(acb_imagref(t), w0.im);
    acb_sub(t, t, w, 60);
    acb_mul_2exp_si(t, t, 20);
    arb_set_d(acb_realref(u), 1.0 + fabs(w0.re) + fabs(w0.im));
    arb_zero(acb_imagref(u));
    acb_get_mag(arb_radref(acb_realref(t)), t);
    acb_get_mag_lower(arb_radref(acb_imagref(t)), u);
    if (mag_cmp(arb_radref(acb_realref(t)), arb_radref(acb_imagref(t))) > 0)
        goto cleanup;

    acb_mul(c, nu, w, wp);
    acb_sub(c, A, c, wp);
    ok = acb_is_finite(c);

cleanup:
    acb_clear(t); acb_clear(u);
    arb_clear(pi);
    return ok;
}
