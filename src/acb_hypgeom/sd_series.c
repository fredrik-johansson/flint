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
    so that (Lemma 3.1 of the paper)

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

    Error bound (Theorem 3.1 of the paper, with t real).  For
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
    nu w with exact parameters and without a starting point.  At low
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

/* (bits of the terms kept by sds_sum beyond which they are kept in a
   ring and summed forward) */
#define SDS_SUM_MAXBITS 2e9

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
_sd_series_set_rational_mode(int mode)
{
    _sd_series_rational_mode = mode;
}

static int
sdl_rational_choice(const acb_t alpha, const acb_t nu, slong prec, int real)
{
    slong h;

    if (_sd_series_rational_mode != 0)
        return FLINT_MAX(_sd_series_rational_mode, 0);
    if (prec < (real ? 2000 : 8000))
        return 0;
    h = FLINT_MAX(_sd_rational_height(arb_midref(acb_realref(alpha))),
                  _sd_rational_height(arb_midref(acb_imagref(alpha))));
    h = FLINT_MAX(h, _sd_rational_height(arb_midref(acb_realref(nu))));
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

/* the plan for one piece */
typedef struct
{
    slong K;              /* number of terms of rho (even), or 0 for a piece
                             estimated to be below the tolerance, which is
                             left to the quadrature (-1: not yet checked) */
    double r, V;
    int j[2];             /* the vertices beyond which the polygon is only bounded */
    double logtol;        /* log of the tolerance, relative to e^c */
    slong prec;           /* relative precision needed for this piece */
    double cost;
    int rat;              /* expand at a Gaussian rational point near the
                             saddle (1: step by step, 2: binary splitting) */
    sdc_plan * cub;       /* or the cubic kernel (sd_cubic.c), if not NULL */
    int quad;             /* a piece without a saddle, left to the
                             quadrature (K = 0), with its cost in cost */
    int start;            /* the piece from the starting point (sds_piece_start), */
    cd ws, d;             /* with the saddle and the direction of the line, */
    slong loss;           /* and the bits lost in the sum */
    int lower;            /* for a pair of saddles: at the lower one */
    double jadl;          /* for jets in nu (_sd_series_jet): the radius of
                             the disk in nu, as a linear term in the bound
                             (0 for values) */
}
sds_plan;

/* allows for the difference between phi'' at the double saddle and at
   the true saddle (checked by the caller) */
#define SDS_SLACK 2e-6

/* the largest |phi'| at a rational point near a saddle */
#define SDS_RAT_DELTA 0.5

/* planning in double precision **********************************************/

static double
sds_logM(double aA, double anu, double adl, double r)
{
    double q = 1.0 - r * r;
    return -log(q) + 2.0 * aA * r * r * r * r / q
        + anu * (4.0 / 3.0 * r * r * r + 2.0 * r * r * r * r * r / q)
        + 2.0 * adl * r / q;
}

/* log (E1 + E3) of Theorem 3.1, given log M, or +inf if the constraints
   0 < V < r < 1, Lam r^2 > K fail:

       E1 = M (K-1)!! / ((1 - V/r) (Lam r^2)^(K/2)),
       E3 = 2 K M / sqrt(2 pi) (e^(-W^2/2) / W + Rh e^(-Rh^2/2) / (Rh^2 - K + 1)),

   W = sqrt(Lam) V, Rh = sqrt(Lam) r. */
double
_sd_series_log_e13_d(double logM, double Lam, double K, double r, double V)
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
    E3 = logM + log(2.0 * K / sqrt(2 * SD_PI)) + _sd_logaddexp(t1, t2);

    return _sd_logaddexp(E1, E3);
}

/* log of b_1 sqrt(pi) (E1 + E3), relative to |e^c|, or +inf if the
   constraints fail */
static double
sds_log_trunc(double aA, double anu, double adl, double K, double r, double V)
{
    return 0.5 * log(2.0 * SD_PI / aA)
        + _sd_series_log_e13_d(sds_logM(aA, anu, adl, r), 4.0 * aA, K, r, V);
}

/* P(s) = 2 A s^2 / (1 - s^2) + nu (2 s / (1 - s^2) - log((1 + s) / (1 - s))) */
static cd
sds_P(cd A, cd nu, cd s)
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
        double g = sds_P(A, nu, s).re;

        q = cd_sub(cd_make(1.0, 0.0), cd_mul(s, s));
        res = _sd_logaddexp(res, g + log(2.0 / cd_abs(q)) - log(4.0 * aA * V));
    }

    return res;
}

static double
sds_log_bound(cd A, cd nu, double adl, cd e, double K, double r, double V)
{
    double t = sds_log_trunc(cd_abs(A) * (1.0 - SDS_SLACK), cd_abs(nu) * (1.0 + SDS_SLACK), adl, K, r, V);
    if (t == HUGE_VAL)
        return t;
    return _sd_logaddexp(t, sds_log_rest(A, nu, e, V));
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
_sd_series_choose(double * rbest, double * Vbest, _sd_series_logb_func fb, const void * ctx,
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
    return _sd_series_choose(rbest, Vbest, sds_log_bound_cb, &c,
        4.0 / 3.0 * anu, 2.0 * aA, 4.0 * aA, Vmax, target, Kmax);
}

/* Cost estimate in microseconds on a typical machine (in the units of
   _sd_quad_cost, against which it is compared): planning, the saddle
   and the bounds, and K steps of the recurrence, in double-double
   arithmetic (wp <= 110, K <= 200), nfloat (wp <= 256) or ball
   arithmetic, real or complex according to A and nu; fitted to the
   measured ratios to the quadrature for 64 <= wp <= 8192. */
/* the cubic kernel (sd_cubic.c): relative to sds_cost at the working
   precision, times the square of the ratio of the working precision with
   the loss to it (fitted to the measured ratios to the quadrature for
   256 <= prec <= 4096, conservatively at high precision) */
#define SDC_COSTF 2.2

static double
sds_cost0(slong K, slong wp, int real)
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

/* The sum of the Gaussian series (_sd_series_sum) alone, as measured
   for 128 <= wp <= 4000 and 100 <= K <= 3000 against the quadrature
   (the steps after the first thousand cost less, at the precision
   lowered with the size of the terms; complex steps cost 2.8 times as
   much).  sds_cost0 is the earlier estimate, relative to which the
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
_sd_series_sum_cost(slong K, slong wp, int real)
{
    return sds_cost0(K, wp, real);
}

/* a lower bound for _sd_series_cost, at no cost (with the factor 0.7
   in place of 0.55 it was above _sd_series_cost by up to 18 percent for
   |nu| / |A| < 0.3, |A| from 10 to 10^4 times the precision: from 256
   to 10^5 bits, 0.82 to 0.88 times it with the factor 0.7 at
   |nu| / |A| = 0.001, from 1024 bits; J_nu(13 nu), nu ~ 2^17 11/8, at
   8192 bits took the expansion, 28 ms, for 17 ms by the integration) */
double
_sd_series_cost_lower(double absA, int real, slong prec)
{
    double K;

    if (!(absA > 0.0) || !(4.0 * absA > 0.3 * prec))
        return INFINITY;
    K = 0.55 * 6.0 * prec * SD_LN2 / log(fmax(4.0 * absA / prec, 7.4));
    return sds_cost((slong) K, prec + 40, real);
}

/* a quick estimate (without the search for K), for contours known in
   advance (_sd_series_line), with q = |nu| / |A|.  Where the series does
   not reach the precision, the planned contour follows, at the cost of
   the quadrature and its nodes (computed on the first use at each
   precision: a second at 4000 bits), so the estimate must say where it
   applies.  The least |A| for which the search for K succeeds, measured
   from 64 to 4096 bits (I and K: q < 1, from 2.4 prec at q = 0.1 to 4.9
   prec at q = 0.99; J: from 5.0 prec at q = 1 to 35 prec at q = 5),
   is within 5 percent below (2.2 + 1.9 q + 0.95 q^2) (prec + 12). */
double
_sd_series_cost_quick(double absA, double q, int real, slong prec)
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
_sd_series_cost(double absA, double q, int real, slong prec)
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
   (_sd_cubic_plan finds no K, with the segment limited by the planned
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
_sd_cubic_K_est(double anu, slong prec)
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
_sd_cubic_cost_est(double absA, double anu, slong prec)
{
    double t, K, loss;

    if (!(anu > 0.0) || !(absA >= 0.0) || !(anu < 1e300))
        return INFINITY;

    /* (|nu| far beyond the precision: also close to the turning point;
       the loss as measured at |nu| = 20 prec) */
    if (anu >= 1000.0 * prec && absA * absA < 0.18 * anu * anu)
    {
        K = (double) _sd_cubic_K_est(anu, prec);
        if (K < 2.0 * prec)
        {
            t = fmin(1.0, absA * absA / (2.0 * anu * anu) / 0.09);
            loss = prec * fmin(1.0, 1.2 * t);
            return SDC_COSTF * sds_cost0((slong) K, prec + 40, 0)
                * pow((prec + 40 + loss) / (prec + 40.0), 2) + 150.0;
        }
    }

    if (!(anu >= 12.0 * prec))
        return INFINITY;
    /* (closer to the turning point: from the estimate of K, if the
       series reaches the precision at all) */
    if (!(absA * absA >= 0.12 * anu * prec))
    {
        K = (double) _sd_cubic_K_est(anu, prec);
        if (!(K < 2.0 * prec))
            return INFINITY;
        return SDC_COSTF * sds_cost0((slong) K, prec + 40, 0) + 150.0;
    }
    t = fmin(1.0, absA * absA / (2.0 * anu * anu) / 0.09);
    K = prec * (1.8 - 0.9 * t);
    loss = prec * fmin(1.0, 1.2 * t);
    /* (measured against the integration of J, 1024 to 4096 bits, |nu|
       from 12 to 80 prec: right within a factor 1.4 at 1024 bits and
       from 40 prec, but low by up to 3 (median) at 12 prec and 4096
       bits, where K and the loss grow faster: the factor below) */
    return (1.0 + 0.5 * fmax(0.0, log2(prec / 1024.0)) * fmax(0.0, 40.0 * prec / anu - 1.0))
        * (SDC_COSTF * sds_cost0((slong) K, prec + 40, 0)
            * pow((prec + 40 + loss) / (prec + 40.0), 2) + 150.0);
}

/* tanh(u/2) = (e^u - 1) / (e^u + 1), also for tiny |u| (as small as
   2^-250 for large parameters) */
static cd
sds_tanh_half(cd u)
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
static slong
sds_param_bits(const sd_problem * P)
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
static cd
sd_acb_get_cd2(const acb_t x)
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
   series uses A in ball arithmetic, see sds_saddle_sym.)

   For a piece through a degenerate saddle of the plan standing for a
   pair of close saddles (pc->pair), the saddle is the higher of the two
   (Re phi), or with lower the lower one, for any size of the
   parameters, and A is phi'' there.  The
   (absolute) position of the saddle is set in ws: the vertex, or for a
   pair the saddle; also relative to the frame in wsr. */
static cd
sds_mid_d2(cd * ws, cd * wsr, const sd_problem * P, const sd_piece * pc, int mid, int lower)
{
    cd phi, d1, d2;

    _sd_phi(&phi, &d1, &d2, P, pc->fr, pc->pts[mid]);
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

        e = sds_param_bits(P);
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
static int
sds_mid(const sd_problem * P, const sd_piece * pc)
{
    cd phi, d1, d2;
    double best = -HUGE_VAL;
    int j, jb = -1;

    if (pc->mid >= 0)
        return pc->mid;

    for (j = 1; j + 1 < pc->npts; j++)
    {
        _sd_phi(&phi, &d1, &d2, P, pc->fr, pc->pts[j]);
        if (phi.re > best)
        {
            best = phi.re;
            jb = j;
        }
    }

    if (jb < 0)
        return -1;

    _sd_phi(&phi, &d1, &d2, P, pc->fr, pc->pts[jb]);
    if (!(cd_abs(d1) * cd_abs(d1) <= 1e-12 * cd_abs(d2) * (1.0 + cd_abs(pc->pts[jb]))))
        return -1;

    return jb;
}

/* (see sd.h) */
int
_sd_turning_ok(const sd_problem * P, slong prec)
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
        _sd_phi(&p1, &p2, &p3, P, pc->fr, W);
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
   Vmax from the distances of the vertices to w_0 as in sds_prepare.
   Returns 0 if this does not apply or the plan fails. */
static int
sds_prepare_turning(sdc_plan * cub, cd * w0r, const sd_problem * P, const sd_piece * pc,
    cd wsr, double logtol, slong prec)
{
    double kd, ext[2] = { 0.0, 0.0 }, Vmax, hw0;
    slong k;
    cd w0, wa, c3, e, e0, ph, ph0, p1, p2, dl;
    acb_t d;
    int mid = sds_mid(P, pc), jj;

    /* (a piece from valley to valley: not one which continues to
       another saddle, whose end the series does not reach) */
    if (mid < 1 || mid > pc->npts - 2 || !(pc->pair || pc->mid >= 0) || !_sd_turning_ok(P, prec))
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
    _sd_phi(&ph, &p1, &p2, P, pc->fr, wsr);
    _sd_phi(&ph0, &p1, &p2, P, pc->fr, w0);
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
            ok[mode] = _sd_cubic_plan(pls + mode, cd_make(0.0, 0.0), P->nu, dl, mode, cd_sub(wsr, w0), e, e0, 0,
                logtol, Vmax, 8 * prec + 200)
                && sds_turning_check(pls + mode, P, pc, wsr, w0, hw0, logtol);
            if (!ok[mode])
                _sd_cubic_clear(pls + mode);
        }
        if (ok[0] && ok[1])
        {
            mode = (sds_turning_cost(pls + 0, P, prec) <= sds_turning_cost(pls + 1, P, prec)) ? 0 : 1;
            _sd_cubic_clear(pls + 1 - mode);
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

static int
sds_prepare(sds_plan * pl, const sd_problem * P, const sd_piece * pc, double logL,
    slong prec, slong wp, int check, double maxcost, int rat, int exact)
{
    cd phi, d1, d2, e, e0, dir, ws, wsr, w0t;
    double absA, tol, lead, top = pc->top, ctop = pc->c.re, g[2], lE, Vmax;
    int side, iter, mid = sds_mid(P, pc), npts = pc->npts, real, degenerate, pair, turn;

    pl->rat = 0;
    pl->quad = 0;
    if (pl->cub != NULL)
    {
        _sd_cubic_clear(pl->cub);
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
        lE = _sd_logaddexp(pc->logtail[0], pc->logtail[1]);
        for (iter = 0; iter + 1 < npts; iter++)
            lE = _sd_logaddexp(lE, _sd_panel(g, P, pc->fr, pc->pts[iter], pc->pts[iter + 1], top));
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
            _sd_phi(&phi, &d1, &d2, P, pc->fr, pc->pts[jj]);
            sc = fmax(sc, sqrt(cd_abs(d2)) + cd_abs(d1) / fmax(1.0, sqrt(cd_abs(d2))));
        }
        if (!(len * sc < 1e300))
            return 0;
        pl->K = 0;
        pl->prec = prec;
        pl->quad = 1;
        pl->cost = 15.0 + _sd_quad_cost(prec + 17.0) * fmin(1.0, len * sc + 0.01);
        return 1;
    }

    _sd_phi(&phi, &d1, &d2, P, pc->fr, pc->pts[mid]);
    pl->lower = 0;
    d2 = sds_mid_d2(&ws, &wsr, P, pc, mid, 0);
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
            cd wsl, wsrl, Al = sds_mid_d2(&wsl, &wsrl, P, pc, mid, 1);
            if (_sd_cubic_reaches(Al, P->nu, e, e0))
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
            _sd_phi(&ph, &p1, &p2, P, pc->fr, wsr);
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

                _sd_phi(&ph, &p1, &p2, P, pc->fr, pe);
                if (cd_abs(p1) * cd_abs(p1) <= 1e-12 * cd_abs(p2) * (1.0 + cd_abs(pe)))
                    Vmax = fmin(Vmax, 0.9 * tanh(0.5 * ext[jj]));
            }
        }
    }

    /* (at a rational point, |delta| <= SDS_RAT_DELTA; rat holds the
       choices for real and for complex data) */
    pl->rat = real ? (rat & 3) : (rat >> 2);
    pl->K = 0;
    /* (below 128 bits, not under the threshold of _sd_series_cost_quick,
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
                _sd_cubic_clear(cub);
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
                    _sd_cubic_clear(pl->cub);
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
            _sd_cubic_clear(pl->cub);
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
            if (SDC_COSTF * sds_cost0(FLINT_MIN((slong) (0.9 * pl->prec), _sd_cubic_K_est(P->anu, pl->prec)),
                    wp - (prec - pl->prec), 0) + 150.0 > maxcost
                || _sd_cubic_cost_est(absA, P->anu, pl->prec) > 1.5 * maxcost
                || !_sd_cubic_plan(pl->cub, d2, P->nu, cd_make(0.0, 0.0), 0, cd_make(0.0, 0.0), e, e0, pair ? (pl->lower ? 2 : 1) : 0,
                    pl->logtol, Vmax, 8 * pl->prec + 200))
            {
                _sd_cubic_clear(pl->cub);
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
            pl->cub->loss = _sd_cubic_loss(pl->cub, Ad, nd);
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
            pl->cost = SDC_COSTF * sds_cost0(pl->K, w0, 0) * (w1 / w0) * (w1 / w0) + 150.0;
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
static int
sds_saddle_sym(acb_t w, acb_t A, acb_t c, const acb_t alpha, int sym, const acb_t nu,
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

/* Rigorous.  E >= E1 + E3 of Theorem 3.1 for K terms and the exact
   numbers r, V, with log M and Lam in the given balls (E1 and E3 are
   increasing in M; the balls are evaluated as such).  Returns 0 unless
   0 < V < r < 1 and Lam r^2 > K - 1 are certified. */
int
_sd_series_e13(arb_t E, const arb_t logM, const arb_t Lam, slong K, double r, double V, slong prec)
{
    arb_t R, Vb, q, t, u, Rh2, W, Rh;
    int ok = 0;

    if (!(0.0 < V && V < r && r < 1.0) || K < 2 || (K & 1))
        return 0;

    arb_init(R); arb_init(Vb); arb_init(q); arb_init(t); arb_init(u);
    arb_init(Rh2); arb_init(W); arb_init(Rh);

    arb_set_d(R, r);
    arb_set_d(Vb, V);

    arb_mul(Rh2, R, R, prec);
    arb_mul(Rh2, Rh2, Lam, prec);            /* Lam r^2 */
    arb_sub_ui(q, Rh2, K - 1, prec);         /* Rh^2 - K + 1 */
    if (!arb_is_positive(q) || !arb_is_finite(logM))
        goto cleanup;

    /* log E1 = log M + log (K-1)!! - log(1 - V/r) - (K/2) log(Lam r^2) */
    arb_set_ui(t, K + 1);
    arb_lgamma(E, t, prec);
    arb_set_ui(t, K / 2 + 1);
    arb_lgamma(t, t, prec);
    arb_sub(E, E, t, prec);
    arb_const_log2(t, prec);
    arb_mul_ui(t, t, K / 2, prec);
    arb_sub(E, E, t, prec);
    arb_div(t, Vb, R, prec);
    arb_sub_ui(t, t, 1, prec);
    arb_neg(t, t);
    arb_log(t, t, prec);
    arb_sub(E, E, t, prec);
    arb_log(t, Rh2, prec);
    arb_mul_ui(t, t, K / 2, prec);
    arb_sub(E, E, t, prec);
    arb_add(E, E, logM, prec);
    arb_exp(E, E, prec);

    /* E3 = 2 K M / sqrt(2 pi) (e^(-W^2/2) / W + Rh e^(-Rh^2/2) / (Rh^2 - K + 1)) */
    arb_sqrt(u, Lam, prec);
    arb_mul(W, u, Vb, prec);
    arb_mul(Rh, u, R, prec);
    arb_mul(t, W, W, prec);
    arb_mul_2exp_si(t, t, -1);
    arb_neg(t, t);
    arb_exp(t, t, prec);
    arb_div(t, t, W, prec);
    arb_mul_2exp_si(u, Rh2, -1);
    arb_neg(u, u);
    arb_exp(u, u, prec);
    arb_mul(u, u, Rh, prec);
    arb_div(u, u, q, prec);
    arb_add(t, t, u, prec);
    arb_exp(u, logM, prec);
    arb_mul(t, t, u, prec);
    arb_mul_ui(t, t, 2 * K, prec);
    arb_const_pi(u, prec);
    arb_mul_2exp_si(u, u, 1);
    arb_rsqrt(u, u, prec);
    arb_mul(t, t, u, prec);

    arb_add(E, E, t, prec);
    ok = arb_is_finite(E);

cleanup:
    arb_clear(R); arb_clear(Vb); arb_clear(q); arb_clear(t); arb_clear(u);
    arb_clear(Rh2); arb_clear(W); arb_clear(Rh);
    return ok;
}

/* Rigorous.  err >= E1 + E3 (relative to the normalized integral) for
   the series of a piece: log M from the moduli of the balls A, nu (and
   delta, if not NULL: the term 2 |delta| r / (1 - r^2)), and
   Lam = 4 |A|. */
static int
sds_bound_trunc(mag_t err, const acb_t A, const acb_t nu, const acb_t delta, slong K, double r, double V)
{
    arb_t Lam, aA, anu, R, q, logM, t, u, E;
    slong prec = 64;
    int ok;

    if (!(0.0 < V && V < r && r < 1.0))
        return 0;

    arb_init(Lam); arb_init(aA); arb_init(anu); arb_init(R);
    arb_init(q); arb_init(logM); arb_init(t); arb_init(u); arb_init(E);

    acb_abs(aA, A, prec);
    acb_abs(anu, nu, prec);
    arb_mul_2exp_si(Lam, aA, 2);
    arb_set_d(R, r);

    /* log M = -log(1 - r^2) + 2|A| r^4/(1 - r^2) + |nu| (4r^3/3 + 2r^5/(1 - r^2)) */
    arb_mul(q, R, R, prec);
    arb_sub_ui(q, q, 1, prec);
    arb_neg(q, q);
    arb_log(logM, q, prec);
    arb_neg(logM, logM);
    arb_pow_ui(t, R, 4, prec);
    arb_mul(t, t, aA, prec);
    arb_mul_2exp_si(t, t, 1);
    arb_div(t, t, q, prec);
    arb_add(logM, logM, t, prec);
    arb_pow_ui(t, R, 3, prec);
    arb_mul_ui(t, t, 4, prec);
    arb_div_ui(t, t, 3, prec);
    arb_pow_ui(u, R, 5, prec);
    arb_mul_2exp_si(u, u, 1);
    arb_div(u, u, q, prec);
    arb_add(t, t, u, prec);
    arb_addmul(logM, t, anu, prec);
    if (delta != NULL)
    {
        acb_abs(t, delta, prec);
        arb_mul(t, t, R, prec);
        arb_mul_2exp_si(t, t, 1);
        arb_div(t, t, q, prec);
        arb_add(logM, logM, t, prec);
    }

    ok = _sd_series_e13(E, logM, Lam, K, r, V, prec);
    if (ok)
    {
        arb_get_mag(err, E);
        ok = mag_is_finite(err);
    }

    arb_clear(Lam); arb_clear(aA); arb_clear(anu); arb_clear(R);
    arb_clear(q); arb_clear(logM); arb_clear(t); arb_clear(u); arb_clear(E);
    return ok;
}

/* Rigorous.  err >= the integral of |exp(phi - c)| over a path from the
   ball W to the valley at the given end of the piece: the segment from
   W to the vertex j, and the polygon from there with its tail
   (_sd_bound_end); with frames, the segment from the midpoint of W,
   and a disk around it for the radius. */
static int
sds_bound_rest(mag_t err, const sd_problem * P, const sd_piece * pc,
    const acb_t alpha, const acb_t nu, const acb_t W, const acb_t c, int j, int end, double logtol)
{
    acb_t b;
    mag_t t;
    int ok;

    acb_init(b);
    mag_init(t);

    _sd_piece_vertex(b, pc, j);

    if (!P->big)
    {
        _sd_bound_segment(err, 1, alpha, P->sym, nu, W, b, c, P->bprec);
    }
    else
    {
        acb_t m;
        mag_t r;

        acb_init(m);
        mag_init(r);
        acb_get_mid(m, W);
        mag_hypot(r, arb_radref(acb_realref(W)), arb_radref(acb_imagref(W)));
        _sd_bound_disk(t, alpha, P->sym, nu, m, r, c, P->bprec);
        mag_mul(t, t, r);
        _sd_bound_segment(err, 1, alpha, P->sym, nu, m, b, c, P->bprec);
        mag_add(err, err, t);
        acb_clear(m);
        mag_clear(r);
    }

    ok = _sd_bound_end(t, alpha, P->sym, nu, pc, c, j, end, P->lin_dir, P, logtol);
    mag_add(err, err, t);

    acb_clear(b);
    mag_clear(t);
    return ok && mag_is_finite(err);
}

/* log2 of a majorant of the solutions of the recurrence started from
   rho_0 = 1, |rho_k| <= m_k with

       (k + 1) m_(k+1) = 2 |delta| m_k + 2k m_(k-1) + (4 |nu| + 2 |delta|) m_(k-2)
                         + |1 - k| m_(k-3) + 4 |A| (2 m_(k-3) + m_(k-5)),

   (delta = 0 except at a point near the saddle, sd_rational.c), which
   also bounds (up to the shape of the start) how an error made at step
   k grows: by about m_k' / m_k at step k' */
void
_sd_series_majorant(double * lm, double aA, double anu, double adl, slong K)
{
    double m[6], sc = 0.0, t;
    slong k, i;

    for (i = 0; i < 6; i++)
        m[i] = 0.0;
    m[5] = 1.0;                    /* m[5] = m_k, m[4] = m_(k-1), ... */
    lm[0] = 0.0;

    for (k = 0; k + 1 < K; k++)
    {
        t = (2.0 * adl * m[5] + 2.0 * k * m[4] + (4.0 * anu + 2.0 * adl) * m[3] + fabs(1.0 - k) * m[2]
            + 4.0 * aA * (2.0 * m[2] + m[0])) / (k + 1.0);
        for (i = 0; i < 5; i++)
            m[i] = m[i + 1];
        m[5] = t;
        /* (rescaled to m_k = 1 when it exceeds 1: one step multiplies by
           up to 4 |nu|, which can be 2^500 or more) */
        if (t > 1.0 && t < HUGE_VAL)
        {
            for (i = 0; i < 6; i++)
                m[i] /= t;
            sc += log2(t);
        }
        lm[k + 1] = (t > 0.0) ? sc + log2(m[5]) : -1e300;
    }
}

/* log2 (2j - 1)!! */
static double
lfac_dfac(slong j)
{
    return (j <= 0) ? 0.0 : (lgamma(2.0 * j + 1.0) - lgamma(j + 1.0)) / SD_LN2 - j;
}

/* An upper bound (by a few bits) for log2 of the size of the terms of
   step k of the recurrence, from the sizes 2^lr[j] of the earlier
   coefficients: only the working precision of the step depends on it
   (the balls, or the error majorant, carry the error), so no logarithm
   is computed per step.  lnu4 = log2(4 |nu|), laA4 = log2(4 |A|),
   laA8 = log2(8 |A|). */
static double
sds_ilog2_up(ulong n)
{
    return (n == 0) ? -1e300 : (double) FLINT_BIT_COUNT(n);
}

static double
sds_step_log2(const double * lr, slong k, double lnu4, double laA4, double laA8)
{
    double t, l1k;

    l1k = sds_ilog2_up(FLINT_ABS(1 - k));
    l1k = FLINT_MAX(l1k, laA8) + 1.0;

    t = FLINT_MAX(lr[k - 1] + sds_ilog2_up(2 * k), lr[k - 2] + lnu4);
    t = FLINT_MAX(t, lr[k - 3] + l1k);
    t = FLINT_MAX(t, lr[k - 5] + laA4);

    /* (four terms; the division by k + 1 >= 2^(bits(k + 1) - 1)) */
    return t + 2.0 - (double) (FLINT_BIT_COUNT(k + 1) - 1);
}

/* S = sum_(j < K/2) rho_(2j) (2j-1)!! x^j, x = -1/(4A), to an absolute
   accuracy of about 2^-wp (the first term is 1).

   The recurrence and the Horner scheme run on exact midpoints, and the
   error is bounded separately in mag arithmetic, with |.| of complex
   numbers (rectangular balls would grow by up to sqrt(2) at each
   multiplication by a complex number): with e_k >= |rho~_k - rho_k|,

       (k + 1) e_(k+1) <= 2k e_(k-1) + 4 |nu| e_(k-2) + |1 - k| e_(k-3)
                          + 4 |A| (2 e_(k-3) + e_(k-5))
                          + 4 rad(A) |2 rho~_(k-3) - rho~_(k-5)| + 4 rad(nu) |rho~_(k-2)|
                          + (k + 1) (rounding error of the step),

   (|A|, |nu| from above), and likewise for the Horner scheme.

   An error at the step k (about 2^-cur times the size of the terms of
   the step) reaches the sum by a factor of about
   max_(k' > k) m_k' c_k' / m_k (m: the majorant above, c_k = (k-1)!!
   |x|^(k/2)): the working precision is lowered accordingly (a
   heuristic; the result is an enclosure whatever the precision). */
static void
sds_sum(acb_t S, const acb_t A, const acb_t nu, slong K, slong wp)
{
#define RH(i) (big ? rho + (((i) + 8) & 7) : rho + (i))
#define EH(i) (big ? e + (((i) + 8) & 7) : e + (i))
    acb_ptr rho;
    acb_t a4, n4, x, t, u;
    mag_ptr e;
    mag_t rA, rnu, rx, aA4, anu4, ax, m, tm, em;
    double * lm, * smax, * lr;
    slong k, J = K / 2, cur;
    double lx, aA, anu, lnu4, laA4, laA8;
    int big;
    acb_t w, xb;

    /* (for long sums at high precision, the terms rho_k in a ring of
       eight and the sum forward, in ball arithmetic: the Horner scheme
       keeps all K terms, some GB for K ~ 50000 at 332193 bits) */
    big = (double) (K + 5) * (double) wp > SDS_SUM_MAXBITS;
    rho = _acb_vec_init(big ? 8 : K + 5);
    e = _mag_vec_init(big ? 8 : K + 5);
    if (!big)
    {
        rho += 5;                 /* rho[-5..-1] = 0 */
        e += 5;
    }
    lm = flint_malloc(sizeof(double) * (K + 1));
    smax = flint_malloc(sizeof(double) * (K + 2));
    lr = flint_malloc(sizeof(double) * (K + 6));
    lr += 5;
    acb_init(a4); acb_init(n4); acb_init(x); acb_init(t); acb_init(u);
    mag_init(rA); mag_init(rnu); mag_init(rx); mag_init(aA4); mag_init(anu4);
    mag_init(ax); mag_init(m); mag_init(tm); mag_init(em);

    /* midpoints and radii of 4A, 4nu, x */
    acb_get_mid(a4, A);
    acb_mul_2exp_si(a4, a4, 2);
    acb_get_mid(n4, nu);
    acb_mul_2exp_si(n4, n4, 2);
    mag_hypot(rA, arb_radref(acb_realref(A)), arb_radref(acb_imagref(A)));
    mag_mul_2exp_si(rA, rA, 2);
    mag_hypot(rnu, arb_radref(acb_realref(nu)), arb_radref(acb_imagref(nu)));
    mag_mul_2exp_si(rnu, rnu, 2);
    acb_get_mag(aA4, a4);
    mag_add(aA4, aA4, rA);        /* 4|A| from above */
    acb_get_mag(anu4, n4);
    mag_add(anu4, anu4, rnu);     /* 4|nu| from above */

    acb_mul_2exp_si(x, A, 2);
    acb_inv(x, x, wp);
    acb_neg(x, x);
    mag_hypot(rx, arb_radref(acb_realref(x)), arb_radref(acb_imagref(x)));
    mag_zero(arb_radref(acb_realref(x)));
    mag_zero(arb_radref(acb_imagref(x)));
    acb_get_mag(ax, x);
    mag_add(ax, ax, rx);          /* |x| from above */

    aA = 0.25 * mag_get_d(aA4);
    anu = 0.25 * mag_get_d(anu4);
    lx = log2(mag_get_d(ax));
    lnu4 = (anu > 0.0) ? log2(4.0 * anu) : -1e300;
    laA4 = (aA > 0.0) ? log2(4.0 * aA) : -1e300;
    laA8 = laA4 + 1.0;

    /* the majorant and the suffix maxima of m_k' c_k' (even k') */
    _sd_series_majorant(lm, aA, anu, 0.0, K);
    smax[K] = smax[K + 1] = -1e300;
    for (k = K - 1; k >= 0; k--)
    {
        double v = -1e300;
        if (k % 2 == 0)
            v = lm[k] + lfac_dfac(k / 2) + (k / 2) * lx;
        smax[k] = FLINT_MAX(v, smax[k + 1]);
    }

    for (k = -5; k <= 0; k++)
        lr[k] = -1e300;
    lr[0] = 0.0;
    acb_one(RH(0));

    if (big)
    {
        acb_init(w);
        acb_init(xb);
        acb_one(w);
        acb_one(S);               /* rho_0 = 1, exact */
        acb_set(xb, x);
        acb_add_error_mag(xb, rx);
    }

    for (k = 0; k + 1 < K - 1; k++)
    {
        double lsum;

        /* the size of the terms of the step, and the precision for it */
        lsum = sds_step_log2(lr, k, lnu4, laA4, laA8);
        if (lsum < -1e100 || smax[k + 1] < -1e100 || lm[k + 1] < -1e100)
            cur = 64;
        else
            cur = wp + (slong) ceil(FLINT_MIN(lsum + smax[k + 1] - lm[k + 1], 0.0)) + 4;
        cur = FLINT_MAX(cur, 64);
        cur = FLINT_MIN(cur, wp);

        /* (k+1) rho_(k+1) = 2k rho_(k-1) + 4nu rho_(k-2) + (1-k) rho_(k-3)
                            + 4A (2 rho_(k-3) - rho_(k-5)), on midpoints */
        acb_mul_2exp_si(u, RH(k - 3), 1);
        acb_sub(u, u, RH(k - 5), cur);
        acb_mul(RH(k + 1), u, a4, cur);
        acb_addmul(RH(k + 1), RH(k - 2), n4, cur);
        acb_mul_si(t, RH(k - 1), 2 * k, cur);
        acb_add(RH(k + 1), RH(k + 1), t, cur);
        acb_mul_si(t, RH(k - 3), 1 - k, cur);
        acb_add(RH(k + 1), RH(k + 1), t, cur);
        acb_div_ui(RH(k + 1), RH(k + 1), k + 1, cur);

        /* the error: rounding of this step ... */
        mag_hypot(em, arb_radref(acb_realref(RH(k + 1))), arb_radref(acb_imagref(RH(k + 1))));
        mag_zero(arb_radref(acb_realref(RH(k + 1))));
        mag_zero(arb_radref(acb_imagref(RH(k + 1))));
        mag_mul_ui(em, em, k + 1);

        /* ... the radii of A and nu ... */
        acb_get_mag(m, u);
        mag_addmul(em, m, rA);
        acb_get_mag(m, RH(k - 2));
        mag_addmul(em, m, rnu);

        /* ... and the propagated errors */
        mag_mul_ui(tm, EH(k - 1), 2 * k);
        mag_add(em, em, tm);
        mag_addmul(em, EH(k - 2), anu4);
        mag_mul_ui(tm, EH(k - 3), FLINT_ABS(1 - k));
        mag_add(em, em, tm);
        mag_mul_2exp_si(tm, EH(k - 3), 1);
        mag_add(tm, tm, EH(k - 5));
        mag_addmul(em, tm, aA4);
        mag_div_ui(EH(k + 1), em, k + 1);

        acb_get_mag(m, RH(k + 1));
        lr[k + 1] = mag_is_zero(m) ? -1e300 : mag_get_d_log2_approx(m);

        /* (forward: S += rho_(2j) (2j-1)!! x^j, the coefficient w at the
           precision of the largest later term, the term at its own) */
        if (big && (k + 1) % 2 == 0)
        {
            slong j = (k + 1) / 2, p2, pw;
            double lt = lr[k + 1] + lfac_dfac(j) + j * lx;

            pw = wp + (slong) ceil(FLINT_MIN(smax[k + 1], 0.0)) + 4;
            pw = FLINT_MIN(FLINT_MAX(pw, 64), wp);
            p2 = wp + (slong) ceil(FLINT_MIN(lt, 0.0)) + 4;
            p2 = FLINT_MIN(FLINT_MAX(p2, 64), wp);

            acb_mul(w, w, xb, pw);
            acb_mul_ui(w, w, 2 * j - 1, pw);
            acb_set(t, RH(k + 1));
            acb_add_error_mag(t, EH(k + 1));
            acb_mul(t, t, w, p2);
            acb_add(S, S, t, wp);
        }
    }

    /* Horner on midpoints, with the error eS:
       S_k = S_(k+1) x (2k+1) + rho_(2k),
       eS_k <= (eS_(k+1) |x| + |S~_(k+1)| rad(x)) (2k+1) + e_(2k) + rounding;
       the step j at the precision of the size of the term rho_(2j) c_(2j)
       relative to the first (1), or of the largest later term */
    if (big)
        goto forward_done;

    acb_set(S, rho + 2 * (J - 1));
    mag_set(em, e + 2 * (J - 1));
    {
        double ltmax = -1e300;

        for (k = J - 2; k >= 0; k--)
        {
            slong p2;
            double lt = lr[2 * k + 2] + lfac_dfac(k + 1) + (k + 1) * lx;

            ltmax = FLINT_MAX(ltmax, lt);
            lt = FLINT_MAX(ltmax, lr[2 * k] + lfac_dfac(k) + k * lx);
            p2 = wp + (slong) ceil(FLINT_MIN(lt, 0.0)) + 4;
            p2 = FLINT_MAX(p2, 64);
            p2 = FLINT_MIN(p2, wp);

            acb_get_mag(m, S);
            mag_mul(tm, em, ax);
            mag_addmul(tm, m, rx);
            mag_mul_ui(em, tm, 2 * k + 1);
            mag_add(em, em, e + 2 * k);

            acb_mul(S, S, x, p2);
            acb_mul_ui(S, S, 2 * k + 1, p2);
            acb_add(S, S, rho + 2 * k, p2);

            mag_hypot(tm, arb_radref(acb_realref(S)), arb_radref(acb_imagref(S)));
            mag_add(em, em, tm);
            mag_zero(arb_radref(acb_realref(S)));
            mag_zero(arb_radref(acb_imagref(S)));
        }
    }

    acb_add_error_mag(S, em);

forward_done:
    if (big)
    {
        acb_clear(w);
        acb_clear(xb);
        _mag_vec_clear(e, 8);
        _acb_vec_clear(rho, 8);
    }
    else
    {
        _mag_vec_clear(e - 5, K + 5);
        _acb_vec_clear(rho - 5, K + 5);
    }
    flint_free(lm);
    flint_free(smax);
    flint_free(lr - 5);
    acb_clear(a4); acb_clear(n4); acb_clear(x); acb_clear(t); acb_clear(u);
    mag_clear(rA); mag_clear(rnu); mag_clear(rx); mag_clear(aA4); mag_clear(anu4);
    mag_clear(ax); mag_clear(m); mag_clear(tm); mag_clear(em);
}
#undef RH
#undef EH

/* The same with real A and nu, in ball arithmetic (which has no
   wrapping effect for real numbers): the radii of the terms carry the
   error. */
static void
sds_sum_real(arb_t S, const arb_t A, const arb_t nu, slong K, slong wp)
{
#define RH(i) (big ? rho + (((i) + 8) & 7) : rho + (i))
    arb_ptr rho;
    arb_t a4, n4, x, t, u;
    slong * wpk;
    double * lm, * smax, * lr;
    slong k, J = K / 2, cur;
    double lx, aA, anu, ltmax, lnu4, laA4, laA8;
    mag_t m;
    int big;
    arb_t w;

    /* (the ring of terms and the forward sum for long sums, see sds_sum) */
    big = (double) (K + 5) * (double) wp > SDS_SUM_MAXBITS;
    rho = _arb_vec_init(big ? 8 : K + 5);
    if (!big)
        rho += 5;                 /* rho[-5..-1] = 0 */
    wpk = flint_malloc(sizeof(slong) * (K + 1));
    lm = flint_malloc(sizeof(double) * (K + 1));
    smax = flint_malloc(sizeof(double) * (K + 2));
    lr = flint_malloc(sizeof(double) * (K + 6));
    lr += 5;
    arb_init(a4); arb_init(n4); arb_init(x); arb_init(t); arb_init(u);
    mag_init(m);

    arb_mul_2exp_si(a4, A, 2);
    arb_mul_2exp_si(n4, nu, 2);
    arb_inv(x, a4, wp);
    arb_neg(x, x);

    arb_get_mag(m, A);
    aA = mag_get_d(m);
    arb_get_mag(m, nu);
    anu = mag_get_d(m);
    arb_get_mag(m, x);
    lx = log2(mag_get_d(m));
    lnu4 = (anu > 0.0) ? log2(4.0 * anu) : -1e300;
    laA4 = (aA > 0.0) ? log2(4.0 * aA) : -1e300;
    laA8 = laA4 + 1.0;

    _sd_series_majorant(lm, aA, anu, 0.0, K);
    smax[K] = smax[K + 1] = -1e300;
    for (k = K - 1; k >= 0; k--)
    {
        double v = -1e300;
        if (k % 2 == 0)
            v = lm[k] + lfac_dfac(k / 2) + (k / 2) * lx;
        smax[k] = FLINT_MAX(v, smax[k + 1]);
    }

    for (k = -5; k <= 0; k++)
        lr[k] = -1e300;
    lr[0] = 0.0;
    arb_one(RH(0));
    wpk[0] = wp;

    if (big)
    {
        arb_init(w);
        arb_one(w);
        arb_one(S);
    }

    for (k = 0; k + 1 < K - 1; k++)
    {
        double lsum;

        lsum = sds_step_log2(lr, k, lnu4, laA4, laA8);
        if (lsum < -1e100 || smax[k + 1] < -1e100 || lm[k + 1] < -1e100)
            cur = 64;
        else
            cur = wp + (slong) ceil(FLINT_MIN(lsum + smax[k + 1] - lm[k + 1], 0.0)) + 4;
        cur = FLINT_MAX(cur, 64);
        cur = FLINT_MIN(cur, wp);

        arb_mul_2exp_si(u, RH(k - 3), 1);
        arb_sub(u, u, RH(k - 5), cur);
        arb_mul(RH(k + 1), u, a4, cur);
        arb_addmul(RH(k + 1), RH(k - 2), n4, cur);
        arb_addmul_si(RH(k + 1), RH(k - 1), 2 * k, cur);
        arb_addmul_si(RH(k + 1), RH(k - 3), 1 - k, cur);
        arb_div_ui(RH(k + 1), RH(k + 1), k + 1, cur);
        wpk[k + 1] = cur;

        lr[k + 1] = arf_is_zero(arb_midref(RH(k + 1))) ? -1e300
            : (double) arf_abs_bound_lt_2exp_si(arb_midref(RH(k + 1)));

        if (big && (k + 1) % 2 == 0)
        {
            slong j = (k + 1) / 2, p2, pw;
            double lt = lr[k + 1] + lfac_dfac(j) + j * lx;

            pw = wp + (slong) ceil(FLINT_MIN(smax[k + 1], 0.0)) + 4;
            pw = FLINT_MIN(FLINT_MAX(pw, 64), wp);
            p2 = wp + (slong) ceil(FLINT_MIN(lt, 0.0)) + 4;
            p2 = FLINT_MIN(FLINT_MAX(p2, 64), wp);

            arb_mul(w, w, x, pw);
            arb_mul_ui(w, w, 2 * j - 1, pw);
            arb_mul(t, RH(k + 1), w, p2);
            arb_add(S, S, t, wp);
        }
    }

    /* Horner, at the precision of the size of the term or of the
       largest later term */
    ltmax = -1e300;
    if (!big)
        arb_set(S, rho + 2 * (J - 1));
    for (k = big ? -1 : J - 2; k >= 0; k--)
    {
        slong p2;
        double lt = lr[2 * k + 2] + lfac_dfac(k + 1) + (k + 1) * lx;

        ltmax = FLINT_MAX(ltmax, lt);
        lt = FLINT_MAX(ltmax, lr[2 * k] + lfac_dfac(k) + k * lx);
        p2 = wp + (slong) ceil(FLINT_MIN(lt, 0.0)) + 4;
        p2 = FLINT_MAX(p2, 64);
        p2 = FLINT_MIN(p2, wp);

        arb_mul(S, S, x, p2);
        arb_mul_ui(S, S, 2 * k + 1, p2);
        arb_add(S, S, rho + 2 * k, p2);
    }

    flint_free(wpk);
    flint_free(lm);
    flint_free(smax);
    flint_free(lr - 5);
    if (big)
    {
        arb_clear(w);
        _arb_vec_clear(rho, 8);
    }
    else
        _arb_vec_clear(rho - 5, K + 5);
    arb_clear(a4); arb_clear(n4); arb_clear(x); arb_clear(t); arb_clear(u);
    mag_clear(m);
}
#undef RH

/* The same at low precision in nfloat arithmetic with P = 64 n bits
   (n words), on midpoints, with the error bounded a priori: the
   operations of the default mode err by at most 2 ulp (sums) or 1 ulp
   (products, the division by an integer), and ulp(y) <= 2^(1-P) |y|.
   One step of the recurrence (about ten operations on numbers bounded
   by the size T of its terms, complex numbers as pairs) then errs by
   at most C 2^-P T / (k + 1) with C = 48 (real) or 160 (complex), and
   a step of the Horner scheme by at most 24 (real) or 80 (complex)
   times 2^-P times the size of its terms.  Magnitudes are bounded by
   2^e for an exponent e (|y| < 2^e).  Returns 0 (S undefined) if an
   operation fails (out of the exponent range). */

#define SDS_NF_MAXLIMBS 4

static void
sds_nf_mag(mag_t m, nfloat_srcptr x)
{
    if (NFLOAT_IS_ZERO(x))
        mag_zero(m);
    else
    {
        mag_one(m);
        mag_mul_2exp_si(m, m, NFLOAT_EXP(x));
    }
}

/* |re| + |im| from above */
static void
sds_nf_cmag(mag_t m, nfloat_srcptr re, nfloat_srcptr im, int real)
{
    sds_nf_mag(m, re);
    if (!real && !NFLOAT_IS_ZERO(im))
    {
        mag_t t;
        mag_init(t);
        sds_nf_mag(t, im);
        mag_add(m, m, t);
        mag_clear(t);
    }
}

static int
sds_sum_nf(acb_t S, const acb_t A, const acb_t nu, slong K, slong nlimbs)
{
    gr_ctx_t ctx;
    gr_ptr re, im, a4r, a4i, n4r, n4i, xr, xi, ur, ui, vr, vi, t1, t2, Sr, Si;
    mag_ptr e;
    mag_t rA, rnu, rx, aA4, anu4, ax, m, tm, em, T, ulp;
    arf_t f;
    acb_t a4, n4, x;
    slong k, J = K / 2, sz;
    int status = GR_SUCCESS, real, ok = 0;
    double C;

    real = acb_is_real(A) && acb_is_real(nu);
    C = real ? 48.0 : 160.0;

    if (nfloat_ctx_init(ctx, nlimbs * FLINT_BITS, 0) != GR_SUCCESS)
        return 0;
    sz = ctx->sizeof_elem;

    re = flint_malloc(sz * (K + 5));
    im = flint_malloc(sz * (K + 5));
    GR_TMP_INIT_VEC(a4r, 14, ctx);
    a4i = GR_ENTRY(a4r, 1, sz); n4r = GR_ENTRY(a4r, 2, sz); n4i = GR_ENTRY(a4r, 3, sz);
    xr = GR_ENTRY(a4r, 4, sz); xi = GR_ENTRY(a4r, 5, sz); ur = GR_ENTRY(a4r, 6, sz);
    ui = GR_ENTRY(a4r, 7, sz); vr = GR_ENTRY(a4r, 8, sz); vi = GR_ENTRY(a4r, 9, sz);
    t1 = GR_ENTRY(a4r, 10, sz); t2 = GR_ENTRY(a4r, 11, sz); Sr = GR_ENTRY(a4r, 12, sz);
    Si = GR_ENTRY(a4r, 13, sz);

    e = _mag_vec_init(K + 5);
    mag_init(rA); mag_init(rnu); mag_init(rx); mag_init(aA4); mag_init(anu4);
    mag_init(ax); mag_init(m); mag_init(tm); mag_init(em); mag_init(T); mag_init(ulp);
    arf_init(f);
    acb_init(a4); acb_init(n4); acb_init(x);

    /* ulp factor 2^-P */
    mag_one(ulp);
    mag_mul_2exp_si(ulp, ulp, -nlimbs * FLINT_BITS);

#define RHO_R(i) GR_ENTRY(re, (i) + 5, sz)
#define RHO_I(i) GR_ENTRY(im, (i) + 5, sz)

    for (k = -5; k < K; k++)
    {
        status |= nfloat_zero(RHO_R(k), ctx);
        status |= nfloat_zero(RHO_I(k), ctx);
    }

    /* 4A, 4nu, x = -1/(4A) as nfloat, the radii (with the rounding of
       the conversion: at most 1 ulp) and the moduli from above */
    acb_mul_2exp_si(a4, A, 2);
    acb_mul_2exp_si(n4, nu, 2);
    acb_inv(x, a4, nlimbs * FLINT_BITS + 10);
    acb_neg(x, x);

    status |= nfloat_set_arf(a4r, arb_midref(acb_realref(a4)), ctx);
    status |= nfloat_set_arf(a4i, arb_midref(acb_imagref(a4)), ctx);
    status |= nfloat_set_arf(n4r, arb_midref(acb_realref(n4)), ctx);
    status |= nfloat_set_arf(n4i, arb_midref(acb_imagref(n4)), ctx);
    status |= nfloat_set_arf(xr, arb_midref(acb_realref(x)), ctx);
    status |= nfloat_set_arf(xi, arb_midref(acb_imagref(x)), ctx);
    if (status != GR_SUCCESS)
        goto cleanup;

    mag_hypot(rA, arb_radref(acb_realref(a4)), arb_radref(acb_imagref(a4)));
    sds_nf_cmag(m, a4r, a4i, 0);
    mag_addmul(rA, m, ulp);
    mag_mul_2exp_si(tm, rA, 1);
    mag_add(rA, rA, tm);            /* (2 ulp per part, generously) */
    mag_hypot(rnu, arb_radref(acb_realref(n4)), arb_radref(acb_imagref(n4)));
    sds_nf_cmag(m, n4r, n4i, 0);
    mag_mul(tm, m, ulp);
    mag_mul_2exp_si(tm, tm, 2);
    mag_add(rnu, rnu, tm);
    mag_hypot(rx, arb_radref(acb_realref(x)), arb_radref(acb_imagref(x)));
    sds_nf_cmag(m, xr, xi, 0);
    mag_mul(tm, m, ulp);
    mag_mul_2exp_si(tm, tm, 2);
    mag_add(rx, rx, tm);

    /* (tight upper bounds: these multiply the propagated error at
       every step, so that a factor of 2 would compound) */
    acb_get_mag(aA4, a4);
    mag_add(aA4, aA4, rA);
    acb_get_mag(anu4, n4);
    mag_add(anu4, anu4, rnu);
    acb_get_mag(ax, x);
    mag_add(ax, ax, rx);

    status |= nfloat_one(RHO_R(0), ctx);

    for (k = 0; k + 1 < K - 1; k++)
    {
        mag_ptr ek = e + k + 5;

        /* u = 2 rho_(k-3) - rho_(k-5) */
        status |= nfloat_mul_2exp_si(t1, RHO_R(k - 3), 1, ctx);
        status |= nfloat_sub(ur, t1, RHO_R(k - 5), ctx);
        if (!real)
        {
            status |= nfloat_mul_2exp_si(t1, RHO_I(k - 3), 1, ctx);
            status |= nfloat_sub(ui, t1, RHO_I(k - 5), ctx);
        }

        /* v = u 4A + rho_(k-2) 4nu */
        if (real)
        {
            status |= nfloat_mul(vr, ur, a4r, ctx);
            status |= nfloat_mul(t1, RHO_R(k - 2), n4r, ctx);
            status |= nfloat_add(vr, vr, t1, ctx);
        }
        else
        {
            status |= nfloat_mul(vr, ur, a4r, ctx);
            status |= nfloat_mul(t1, ui, a4i, ctx);
            status |= nfloat_sub(vr, vr, t1, ctx);
            status |= nfloat_mul(vi, ur, a4i, ctx);
            status |= nfloat_mul(t1, ui, a4r, ctx);
            status |= nfloat_add(vi, vi, t1, ctx);
            status |= nfloat_mul(t1, RHO_R(k - 2), n4r, ctx);
            status |= nfloat_mul(t2, RHO_I(k - 2), n4i, ctx);
            status |= nfloat_sub(t1, t1, t2, ctx);
            status |= nfloat_add(vr, vr, t1, ctx);
            status |= nfloat_mul(t1, RHO_R(k - 2), n4i, ctx);
            status |= nfloat_mul(t2, RHO_I(k - 2), n4r, ctx);
            status |= nfloat_add(t1, t1, t2, ctx);
            status |= nfloat_add(vi, vi, t1, ctx);
        }

        /* + 2k rho_(k-1) + (1-k) rho_(k-3), / (k+1) */
        status |= gr_mul_si(t1, RHO_R(k - 1), 2 * k, ctx);
        status |= nfloat_add(vr, vr, t1, ctx);
        status |= gr_mul_si(t1, RHO_R(k - 3), 1 - k, ctx);
        status |= nfloat_add(vr, vr, t1, ctx);
        status |= nfloat_div_ui(RHO_R(k + 1), vr, k + 1, ctx);
        if (!real)
        {
            status |= gr_mul_si(t1, RHO_I(k - 1), 2 * k, ctx);
            status |= nfloat_add(vi, vi, t1, ctx);
            status |= gr_mul_si(t1, RHO_I(k - 3), 1 - k, ctx);
            status |= nfloat_add(vi, vi, t1, ctx);
            status |= nfloat_div_ui(RHO_I(k + 1), vi, k + 1, ctx);
        }

        if (status != GR_SUCCESS)
            goto cleanup;

        /* the size T of the terms: |4A| (2|rho_(k-3)| + |rho_(k-5)|)
           + |4nu| |rho_(k-2)| + 2k |rho_(k-1)| + |1-k| |rho_(k-3)| */
        sds_nf_cmag(m, RHO_R(k - 3), RHO_I(k - 3), real);
        mag_mul_2exp_si(tm, m, 1);
        sds_nf_cmag(em, RHO_R(k - 5), RHO_I(k - 5), real);
        mag_add(tm, tm, em);           /* |u| from above */
        mag_mul(T, tm, aA4);
        mag_mul(em, tm, rA);           /* the radius of A */
        mag_mul_ui(tm, m, FLINT_ABS(1 - k));
        mag_add(T, T, tm);
        sds_nf_cmag(m, RHO_R(k - 2), RHO_I(k - 2), real);
        mag_addmul(T, m, anu4);
        mag_addmul(em, m, rnu);        /* the radius of nu */
        sds_nf_cmag(m, RHO_R(k - 1), RHO_I(k - 1), real);
        mag_mul_ui(tm, m, 2 * k);
        mag_add(T, T, tm);

        /* rounding: C 2^-P T */
        mag_mul(tm, T, ulp);
        mag_mul_ui(tm, tm, (ulong) C);
        mag_add(em, em, tm);

        /* propagated errors */
        mag_mul_ui(tm, ek - 1, 2 * k);
        mag_add(em, em, tm);
        mag_addmul(em, ek - 2, anu4);
        mag_mul_ui(tm, ek - 3, FLINT_ABS(1 - k));
        mag_add(em, em, tm);
        mag_mul_2exp_si(tm, ek - 3, 1);
        mag_add(tm, tm, ek - 5);
        mag_addmul(em, tm, aA4);
        mag_div_ui(ek + 1, em, k + 1);
    }

    /* Horner on midpoints with the error eS */
    status |= nfloat_set(Sr, RHO_R(2 * (J - 1)), ctx);
    status |= nfloat_set(Si, RHO_I(2 * (J - 1)), ctx);
    mag_set(em, e + 2 * (J - 1) + 5);

    for (k = J - 2; k >= 0; k--)
    {
        /* eS <- (eS |x| + |S| rad(x)) (2k+1) + e_(2k) + rounding */
        sds_nf_cmag(m, Sr, Si, real);
        mag_mul(tm, em, ax);
        mag_addmul(tm, m, rx);
        mag_mul_ui(em, tm, 2 * k + 1);
        mag_add(em, em, e + 2 * k + 5);

        /* T = |S| |x| (2k+1) + |rho_(2k)| */
        mag_mul(T, m, ax);
        mag_mul_ui(T, T, 2 * k + 1);
        sds_nf_cmag(m, RHO_R(2 * k), RHO_I(2 * k), real);
        mag_add(T, T, m);
        mag_mul(tm, T, ulp);
        mag_mul_ui(tm, tm, real ? 24 : 80);
        mag_add(em, em, tm);

        if (real)
        {
            status |= nfloat_mul(t1, Sr, xr, ctx);
            status |= gr_mul_ui(t1, t1, 2 * k + 1, ctx);
            status |= nfloat_add(Sr, t1, RHO_R(2 * k), ctx);
        }
        else
        {
            status |= nfloat_mul(t1, Sr, xr, ctx);
            status |= nfloat_mul(t2, Si, xi, ctx);
            status |= nfloat_sub(ur, t1, t2, ctx);
            status |= nfloat_mul(t1, Sr, xi, ctx);
            status |= nfloat_mul(t2, Si, xr, ctx);
            status |= nfloat_add(ui, t1, t2, ctx);
            status |= gr_mul_ui(ur, ur, 2 * k + 1, ctx);
            status |= gr_mul_ui(ui, ui, 2 * k + 1, ctx);
            status |= nfloat_add(Sr, ur, RHO_R(2 * k), ctx);
            status |= nfloat_add(Si, ui, RHO_I(2 * k), ctx);
        }
    }

    if (status != GR_SUCCESS)
        goto cleanup;

    status |= nfloat_get_arf(f, Sr, ctx);
    arb_set_arf(acb_realref(S), f);
    status |= nfloat_get_arf(f, Si, ctx);
    arb_set_arf(acb_imagref(S), f);
    if (real)
        arb_zero(acb_imagref(S));
    acb_add_error_mag(S, em);
    ok = (status == GR_SUCCESS) && acb_is_finite(S);

#undef RHO_R
#undef RHO_I

cleanup:
    flint_free(re);
    flint_free(im);
    GR_TMP_CLEAR_VEC(a4r, 14, ctx);
    _mag_vec_clear(e, K + 5);
    mag_clear(rA); mag_clear(rnu); mag_clear(rx); mag_clear(aA4); mag_clear(anu4);
    mag_clear(ax); mag_clear(m); mag_clear(tm); mag_clear(em); mag_clear(T); mag_clear(ulp);
    arf_clear(f);
    acb_clear(a4); acb_clear(n4); acb_clear(x);
    gr_ctx_clear(ctx);
    return ok;
}

/* The same in double-double arithmetic (about 106 bits), with the
   algorithms of Joldes, Muller and Popescu (2017) and their proven
   bounds a priori (u = 2^-53): AccurateDWPlusDW within 3u^2/(1 - 4u)
   of |a + b|, DWTimesDW1 within 7u^2, the product with a double
   (DWTimesFP3) within 2u^2, the quotient by a double (DWDivFP3) within
   3u^2.  To stay in the range of doubles, the recurrence is rescaled
   exactly by a power of two 2^s close to sqrt(4 |A|): y_k = rho_k 2^-sk,
   so that y_(2j) is about the term j of the sum divided by (2j-1)!!;
   with K <= 200 the values stay within [2^-650, 2^10] unless the sum
   is badly conditioned, and the function gives up (returns 0) if any
   nonzero value leaves [2^-700, 2^700] or |A| > 2^78 (2^s <= 2^40), so
   that the products of the values with the coefficients (at least
   2^-6s) stay above 2^-969 where the error-free transformations need
   no underflow, except for products of values which have cancelled
   to below that.  A step of the recurrence then errs by at most
   C u^2 T (C = 40 real, 120 complex) for the size T of its terms, and
   a step of the Horner scheme by 16 (real) or 48 (complex) times u^2
   times the size of its terms, plus an absolute 2^-1000 per step for
   the products which may underflow (at most a few 2^-1074 each, and
   multiplied by less than 2^90 before the next step).  The error
   majorant is computed in double arithmetic from nonnegative numbers,
   with fewer than 2^7 operations per step, and multiplied by
   1 + 2^-45 at each step, which makes it an upper bound (as for the
   radii of dfloat), and the 2^-1000 also keeps it away from subnormal
   numbers. */

typedef struct { double hi, lo; } sds_dw;

FLINT_FORCE_INLINE sds_dw
sds_dw_add(sds_dw a, sds_dw b)
{
    sds_dw r;
    double s, e, t, f;
    DFLOAT_TWO_SUM(s, e, a.hi, b.hi);
    DFLOAT_TWO_SUM(t, f, a.lo, b.lo);
    e += t;
    DFLOAT_FAST_TWO_SUM(s, e, s, e);
    e += f;
    DFLOAT_FAST_TWO_SUM(r.hi, r.lo, s, e);
    return r;
}

FLINT_FORCE_INLINE sds_dw
sds_dw_neg(sds_dw a)
{
    a.hi = -a.hi;
    a.lo = -a.lo;
    return a;
}

FLINT_FORCE_INLINE sds_dw
sds_dw_mul(sds_dw a, sds_dw b)
{
    sds_dw r;
    double ch, cl1, tl, cl2;
    DFLOAT_TWO_PROD(ch, cl1, a.hi, b.hi);
    tl = a.hi * b.lo;
    cl2 = fma(a.lo, b.hi, tl);
    cl1 = cl1 + cl2;
    DFLOAT_FAST_TWO_SUM(r.hi, r.lo, ch, cl1);
    return r;
}

FLINT_FORCE_INLINE sds_dw
sds_dw_mul_d(sds_dw a, double b)
{
    sds_dw r;
    double ch, cl1;
    DFLOAT_TWO_PROD(ch, cl1, a.hi, b);
    cl1 = fma(a.lo, b, cl1);
    DFLOAT_FAST_TWO_SUM(r.hi, r.lo, ch, cl1);
    return r;
}

FLINT_FORCE_INLINE sds_dw
sds_dw_div_d(sds_dw a, double b)
{
    sds_dw r;
    double th, p, d, dh, dt, tl;
    th = a.hi / b;
    DFLOAT_TWO_PROD(p, d, th, b);
    dh = a.hi - p;
    dt = dh - d;
    dt = dt + a.lo;
    tl = dt / b;
    DFLOAT_FAST_TWO_SUM(r.hi, r.lo, th, tl);
    return r;
}

FLINT_FORCE_INLINE sds_dw
sds_dw_ldexp(sds_dw a, int e)
{
    a.hi = ldexp(a.hi, e);
    a.lo = ldexp(a.lo, e);
    return a;
}

/* an upper bound for |a|, up to the factor 1 + 2^-50 absorbed by the
   slack of the majorant */
FLINT_FORCE_INLINE double
sds_dw_abs(sds_dw a)
{
    return fabs(a.hi) + fabs(a.lo);
}

/* complex double-double: (re, im) */
typedef struct { sds_dw re, im; } sds_cdw;

FLINT_FORCE_INLINE sds_cdw
sds_cdw_add(sds_cdw a, sds_cdw b)
{
    sds_cdw r;
    r.re = sds_dw_add(a.re, b.re);
    r.im = sds_dw_add(a.im, b.im);
    return r;
}

FLINT_FORCE_INLINE sds_cdw
sds_cdw_mul(sds_cdw a, sds_cdw b)
{
    sds_cdw r;
    r.re = sds_dw_add(sds_dw_mul(a.re, b.re), sds_dw_neg(sds_dw_mul(a.im, b.im)));
    r.im = sds_dw_add(sds_dw_mul(a.re, b.im), sds_dw_mul(a.im, b.re));
    return r;
}

FLINT_FORCE_INLINE sds_cdw
sds_cdw_mul_d(sds_cdw a, double b)
{
    sds_cdw r;
    r.re = sds_dw_mul_d(a.re, b);
    r.im = sds_dw_mul_d(a.im, b);
    return r;
}

FLINT_FORCE_INLINE sds_cdw
sds_cdw_ldexp(sds_cdw a, int e)
{
    a.re = sds_dw_ldexp(a.re, e);
    a.im = sds_dw_ldexp(a.im, e);
    return a;
}

FLINT_FORCE_INLINE double
sds_cdw_abs(sds_cdw a)
{
    return sds_dw_abs(a.re) + sds_dw_abs(a.im);
}

/* the double-word nearest to the midpoint of x (truncated twice), and
   an upper bound for the distance to any point of x */
static sds_dw
sds_dw_from_arb(double * err, const arb_t x)
{
    sds_dw r;
    arf_t t;
    mag_t m;

    arf_init(t);
    mag_init(m);
    r.hi = arf_get_d(arb_midref(x), ARF_RND_NEAR);
    arf_set_d(t, r.hi);
    arf_sub(t, arb_midref(x), t, ARF_PREC_EXACT, ARF_RND_DOWN);
    r.lo = arf_get_d(t, ARF_RND_NEAR);
    {
        arf_t v;
        arf_init(v);
        arf_set_d(v, r.lo);
        arf_sub(t, t, v, ARF_PREC_EXACT, ARF_RND_DOWN);
        arf_clear(v);
    }
    arf_get_mag(m, t);
    mag_add(m, m, arb_radref(x));
    *err = mag_get_d(m) * (1.0 + 1e-15);
    arf_clear(t);
    mag_clear(m);
    return r;
}

#define SDS_DW_MAXK 200
#define SDS_DW_SLACK (1.0 + 2.9e-14)     /* > 1 + 2^-45 */
#define SDS_DW_FLOOR 9.33e-302           /* 2^-1000 */
#define SDS_DW_U2 1.2325951644078310e-32 /* u^2 = 2^-106 */

FLINT_FORCE_INLINE int
sds_dw_ok(double a)
{
    a = fabs(a);
    return a == 0.0 || (a > 1.9e-211 && a < 5.3e210);   /* [2^-700, 2^700] */
}

static int
sds_sum_dw(acb_t S, const acb_t A, const acb_t nu, slong K)
{
    sds_cdw y[SDS_DW_MAXK + 6], a4, n4, x, u, v, Sm;
    double e[SDS_DW_MAXK + 6], ra, rn, rx, aa, an, ax, c2, c4, c6, T, em, mu, err1, err2, Cs, Ch;
    slong k, J = K / 2;
    int s, real, ok = 1;
    acb_t t;
    mag_t m;

    if (K > SDS_DW_MAXK || K < 4 || !dfloat_is_supported())
        return 0;

    real = acb_is_real(A) && acb_is_real(nu);
    Cs = real ? 40.0 : 120.0;
    Ch = real ? 16.0 : 48.0;

    acb_init(t);
    mag_init(m);

    /* the scale 2^s ~ sqrt(4 |A|) */
    acb_get_mag(m, A);
    if (mag_cmp_2exp_si(m, 78) > 0 || mag_cmp_2exp_si(m, -20) < 0)
    {
        ok = 0;
        goto cleanup;
    }
    s = (int) floor(0.5 * (log2(mag_get_d(m)) + 2.0) + 0.5);

    /* 4A, 4 nu 2^-3s, x 2^2s with x = -1/(4A), as double-words with the
       errors of the conversion (and the radii) */
    acb_mul_2exp_si(t, A, 2);
    a4.re = sds_dw_from_arb(&err1, acb_realref(t));
    a4.im = sds_dw_from_arb(&err2, acb_imagref(t));
    ra = (err1 + err2) * SDS_DW_SLACK;
    acb_mul_2exp_si(t, nu, 2 - 3 * s);
    n4.re = sds_dw_from_arb(&err1, acb_realref(t));
    n4.im = sds_dw_from_arb(&err2, acb_imagref(t));
    rn = (err1 + err2) * SDS_DW_SLACK;
    acb_mul_2exp_si(t, A, 2);
    acb_inv(t, t, 128);
    acb_neg(t, t);
    acb_mul_2exp_si(t, t, 2 * s);
    x.re = sds_dw_from_arb(&err1, acb_realref(t));
    x.im = sds_dw_from_arb(&err2, acb_imagref(t));
    rx = (err1 + err2) * SDS_DW_SLACK;

    /* (|z| from above, tight: these multiply the propagated error at
       every step) */
    aa = (hypot(sds_dw_abs(a4.re), sds_dw_abs(a4.im)) * (1.0 + 1e-15) + ra) * SDS_DW_SLACK;
    an = (hypot(sds_dw_abs(n4.re), sds_dw_abs(n4.im)) * (1.0 + 1e-15) + rn) * SDS_DW_SLACK;
    ax = (hypot(sds_dw_abs(x.re), sds_dw_abs(x.im)) * (1.0 + 1e-15) + rx) * SDS_DW_SLACK;
    c2 = ldexp(1.0, -2 * s);
    c4 = ldexp(1.0, -4 * s);
    c6 = ldexp(1.0, -6 * s);

    for (k = 0; k < K + 6; k++)
    {
        y[k].re.hi = y[k].re.lo = y[k].im.hi = y[k].im.lo = 0.0;
        e[k] = 0.0;
    }
#define Y(i) y[(i) + 5]
#define E(i) e[(i) + 5]
    Y(0).re.hi = 1.0;

    for (k = 0; k + 1 < K - 1; k++)
    {
        /* (k+1) y_(k+1) = 4A (2^(1-4s) y_(k-3) - 2^-6s y_(k-5)) + 4nu 2^-3s y_(k-2)
                          + 2k 2^-2s y_(k-1) + (1-k) 2^-4s y_(k-3) */
        u = sds_cdw_add(sds_cdw_ldexp(Y(k - 3), 1 - 4 * s),
                real ? (sds_cdw) { sds_dw_neg(sds_dw_ldexp(Y(k - 5).re, -6 * s)), Y(k - 5).im }
                     : (sds_cdw) { sds_dw_neg(sds_dw_ldexp(Y(k - 5).re, -6 * s)),
                                   sds_dw_neg(sds_dw_ldexp(Y(k - 5).im, -6 * s)) });
        if (real)
        {
            v.re = sds_dw_add(sds_dw_mul(u.re, a4.re), sds_dw_mul(Y(k - 2).re, n4.re));
            v.re = sds_dw_add(v.re, sds_dw_mul_d(Y(k - 1).re, 2.0 * k * c2));
            v.re = sds_dw_add(v.re, sds_dw_mul_d(Y(k - 3).re, (1.0 - k) * c4));
            v.re = sds_dw_div_d(v.re, (double) (k + 1));
            v.im.hi = v.im.lo = 0.0;
        }
        else
        {
            v = sds_cdw_add(sds_cdw_mul(u, a4), sds_cdw_mul(Y(k - 2), n4));
            v = sds_cdw_add(v, sds_cdw_mul_d(Y(k - 1), 2.0 * k * c2));
            v = sds_cdw_add(v, sds_cdw_mul_d(Y(k - 3), (1.0 - k) * c4));
            v.re = sds_dw_div_d(v.re, (double) (k + 1));
            v.im = sds_dw_div_d(v.im, (double) (k + 1));
        }
        Y(k + 1) = v;

        mu = sds_cdw_abs(v);
        if (!sds_dw_ok(v.re.hi) || !sds_dw_ok(v.im.hi) || !(mu < 6.7e270))
        {
            ok = 0;
            goto cleanup;
        }

        /* the size of the terms and the error */
        {
            double a3 = sds_cdw_abs(Y(k - 3)), a5 = sds_cdw_abs(Y(k - 5)), a2 = sds_cdw_abs(Y(k - 2)),
                a1 = sds_cdw_abs(Y(k - 1)), au;

            au = 2.0 * c4 * a3 + c6 * a5;
            T = aa * au + an * a2 + 2.0 * k * c2 * a1 + fabs(1.0 - k) * c4 * a3;
            em = Cs * SDS_DW_U2 * T + ra * au + rn * a2
                + 2.0 * k * c2 * E(k - 1) + an * E(k - 2) + fabs(1.0 - k) * c4 * E(k - 3)
                + aa * (2.0 * c4 * E(k - 3) + c6 * E(k - 5));
            em = em / (k + 1) * SDS_DW_SLACK + SDS_DW_FLOOR;
            E(k + 1) = em;
            if (!(em < 1e300))
            {
                ok = 0;
                goto cleanup;
            }
        }
    }

    /* Horner with x 2^2s: S = sum y_(2j) (2j-1)!! (x 2^2s)^j */
    Sm = Y(2 * (J - 1));
    em = E(2 * (J - 1));
    for (k = J - 2; k >= 0; k--)
    {
        double as = sds_cdw_abs(Sm);

        T = as * ax * (2 * k + 1) + sds_cdw_abs(Y(2 * k));
        em = ((em * ax + as * rx) * (2 * k + 1) + E(2 * k) + Ch * SDS_DW_U2 * T) * SDS_DW_SLACK
            + SDS_DW_FLOOR;

        if (real)
        {
            Sm.re = sds_dw_mul_d(sds_dw_mul(Sm.re, x.re), (double) (2 * k + 1));
            Sm.re = sds_dw_add(Sm.re, Y(2 * k).re);
        }
        else
        {
            Sm = sds_cdw_mul_d(sds_cdw_mul(Sm, x), (double) (2 * k + 1));
            Sm = sds_cdw_add(Sm, Y(2 * k));
        }

        if (!sds_dw_ok(Sm.re.hi) || !sds_dw_ok(Sm.im.hi) || !(em < 1e300))
        {
            ok = 0;
            goto cleanup;
        }
    }
#undef Y
#undef E

    /* S, exactly as hi + lo, with the error */
    {
        arf_t f;
        arf_init(f);
        arf_set_d(arb_midref(acb_realref(S)), Sm.re.hi);
        arf_set_d(f, Sm.re.lo);
        arf_add(arb_midref(acb_realref(S)), arb_midref(acb_realref(S)), f, ARF_PREC_EXACT, ARF_RND_DOWN);
        mag_zero(arb_radref(acb_realref(S)));
        arf_set_d(arb_midref(acb_imagref(S)), Sm.im.hi);
        arf_set_d(f, Sm.im.lo);
        arf_add(arb_midref(acb_imagref(S)), arb_midref(acb_imagref(S)), f, ARF_PREC_EXACT, ARF_RND_DOWN);
        mag_zero(arb_radref(acb_imagref(S)));
        arf_clear(f);
        mag_set_d(m, em);
        acb_add_error_mag(S, m);
        ok = acb_is_finite(S);
    }

cleanup:
    acb_clear(t);
    mag_clear(m);
    return ok;
}

static void
_sd_series_sum(acb_t S, const acb_t A, const acb_t nu, slong K, slong wp)
{
    /* at low precision in double-double arithmetic (about 106 bits,
       K <= 200) or nfloat with up to four words, when they apply */
    if (wp <= 110 && sds_sum_dw(S, A, nu, K))
        return;

    if (wp <= SDS_NF_MAXLIMBS * FLINT_BITS
        && sds_sum_nf(S, A, nu, K, (wp + FLINT_BITS - 1) / FLINT_BITS))
        return;

    if (acb_is_real(A) && acb_is_real(nu))
    {
        arb_zero(acb_imagref(S));
        sds_sum_real(acb_realref(S), acb_realref(A), acb_realref(nu), K, wp);
    }
    else
    {
        sds_sum(S, A, nu, K, wp);
    }
}

/* The series for one piece: res = the integral over the piece (in the
   order of its vertices), without the sign. */
/* The best rational approximation p/q (continued fraction convergent)
   of the dyadic number x with |x - p/q| <= tol: about half the bits of
   the rounding of x to that tolerance in each of p and q. */
static void
sds_best_approx(fmpq_t res, const arf_t x, double tol)
{
    fmpz_t P, Q, a, h0, h1, k0, k1, t, e;
    fmpq_t y;
    int it;

    fmpz_init(P); fmpz_init(Q); fmpz_init(a); fmpz_init(h0); fmpz_init(h1);
    fmpz_init(k0); fmpz_init(k1); fmpz_init(t); fmpz_init(e);
    fmpq_init(y);

    arf_get_fmpq(y, x);
    fmpz_set(P, fmpq_numref(y));
    fmpz_set(Q, fmpq_denref(y));
    /* h_(-1) = 1, h_(-2) = 0, k_(-1) = 0, k_(-2) = 1 */
    fmpz_one(h1); fmpz_zero(h0);
    fmpz_zero(k1); fmpz_one(k0);
    fmpq_set(res, y);

    for (it = 0; it < 100000 && !fmpz_is_zero(Q); it++)
    {
        fmpz_fdiv_qr(a, t, P, Q);
        fmpz_swap(P, Q);
        fmpz_swap(Q, t);
        /* h = a h1 + h0, k = a k1 + k0 */
        fmpz_addmul(h0, a, h1);
        fmpz_swap(h0, h1);
        fmpz_addmul(k0, a, k1);
        fmpz_swap(k0, k1);

        /* |y - h1/k1| <= tol */
        fmpz_mul(t, fmpq_numref(y), k1);
        fmpz_submul(t, fmpq_denref(y), h1);
        fmpz_mul(e, fmpq_denref(y), k1);
        if (fmpz_is_zero(t) || fmpz_bits(t) + 1 < fmpz_bits(e) + log2(tol) - 1)
        {
            fmpz_set(fmpq_numref(res), h1);
            fmpz_set(fmpq_denref(res), k1);
            fmpq_canonicalise(res);
            break;
        }
    }

    fmpz_clear(P); fmpz_clear(Q); fmpz_clear(a); fmpz_clear(h0); fmpz_clear(h1);
    fmpz_clear(k0); fmpz_clear(k1); fmpz_clear(t); fmpz_clear(e);
    fmpq_clear(y);
}

/* (x + i y) (u + i v) for rationals */
static void
sds_fmpq_cmul(fmpq_t rr, fmpq_t ri, const fmpq_t x, const fmpq_t y, const fmpq_t u, const fmpq_t v)
{
    fmpq_t t1, t2, t3;
    fmpq_init(t1); fmpq_init(t2); fmpq_init(t3);
    fmpq_mul(t1, x, u);
    fmpq_mul(t2, y, v);
    fmpq_mul(t3, x, v);
    fmpq_sub(t1, t1, t2);
    fmpq_mul(t2, y, u);
    fmpq_add(ri, t3, t2);
    fmpq_swap(rr, t1);
    fmpq_clear(t1); fmpq_clear(t2); fmpq_clear(t3);
}

/* A Gaussian rational point near the saddle w_s: zeta close to e^(w_s)
   with |alpha| (1 + 1/|e^w_s|^2) |zeta - e^w_s| <= 1/8 or so, and
   w~ = log zeta + 2 pi i k on the branch of w_s; then
   A = phi''(w~) = alpha (zeta - 1/zeta) and
   delta = phi'(w~) = alpha (zeta + 1/zeta) - nu, as Gaussian integers
   a, n, c over a common denominator D.  The point has few bits: zeta =
   +- r for real e^(w_s), and otherwise zeta = r (1 + i t) / (1 - i t)
   (r = 1 on the unit circle, as for J and Y of real order and argument
   beyond the turning point), with r and t the best rational
   approximations of |e^(w_s)| and tan(arg(e^(w_s)) / 2), so that D has
   about log2 |alpha| bits on the unit circle or the real line and twice
   that otherwise (the rounding to a dyadic Gaussian rational would
   give three times as many, which the binary splitting of the series
   carries in every step).  Also wt = w~, At = A, dlt = delta (balls)
   and ct = phi(w~) = A - nu w~.  Returns 0 if |delta| > SDS_RAT_DELTA. */
static int
sds_rational_point(acb_t wt, acb_t At, acb_t dlt, acb_t ct, fmpzi_t a, fmpzi_t n,
    fmpzi_t cc, fmpz_t D, const acb_t alpha, const acb_t nu, const acb_t ws, slong wp)
{
    acb_t z, t;
    arb_t v;
    fmpq_t zr_q, zi_q, ir_q, ii_q, rq, tq, u2;
    fmpq_t ar, ai, nr, ni, Ar, Ai, dr, di, u;
    double zr, zi, za, xs, tol, th;
    slong k, ep = 0, xp;
    int ok = 0;

    acb_init(z); acb_init(t);
    arb_init(v);
    fmpq_init(zr_q); fmpq_init(zi_q); fmpq_init(ir_q); fmpq_init(ii_q);
    fmpq_init(rq); fmpq_init(tq); fmpq_init(u2);
    fmpq_init(ar); fmpq_init(ai); fmpq_init(nr); fmpq_init(ni);
    fmpq_init(Ar); fmpq_init(Ai); fmpq_init(dr); fmpq_init(di); fmpq_init(u);

    /* (to some bits beyond those of the approximations below: |alpha|
       can be as large as 2^500) */
    {
        mag_t am;
        mag_init(am);
        acb_get_mag(am, alpha);
        if (mag_is_finite(am) && mag_cmp_2exp_si(am, 0) > 0)
            ep = (slong) fmin(mag_get_d_log2_approx(am) + 2.0, 1e5);
        mag_clear(am);
    }
    xp = 128 + 3 * ep;
    acb_exp(z, ws, xp);
    zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    za = hypot(zr, zi);
    xs = hypot(arf_get_d(arb_midref(acb_realref(alpha)), ARF_RND_NEAR),
               arf_get_d(arb_midref(acb_imagref(alpha)), ARF_RND_NEAR)) * (1.0 + 1.0 / (za * za));
    if (!(za > 0.0) || !(xs < 1e100) || !(za < 1e100) || !(za > 1e-100))
        goto cleanup;

    /* the relative tolerance for r and the angle */
    tol = 1.0 / (32.0 * xs * za + 1.0);

    if (fabs(zi) <= 0.25 * tol * za)
    {
        /* real: zeta = r, 1/zeta */
        sds_best_approx(zr_q, arb_midref(acb_realref(z)), tol * za);
        fmpq_zero(zi_q);
        if (fmpq_is_zero(zr_q))
            goto cleanup;
        fmpq_inv(ir_q, zr_q);
        fmpq_zero(ii_q);
    }
    else
    {
        /* r = |e^(w_s)| = e^(Re w_s), or 1 */
        if (fabs(log(za)) <= 0.25 * tol)
            fmpq_one(rq);
        else
        {
            arb_exp(v, acb_realref(ws), xp);
            sds_best_approx(rq, arb_midref(v), 0.5 * tol * za);
            if (fmpq_is_zero(rq))
                goto cleanup;
        }

        /* t = tan(theta / 2), theta = Im w_s (d theta = 2 dt / (1 + t^2)) */
        arb_mul_2exp_si(v, acb_imagref(ws), -1);
        arb_tan(v, v, xp);
        th = arf_get_d(arb_midref(v), ARF_RND_NEAR);
        if (!arb_is_finite(v) || !(fabs(th) < 1e100))
            goto cleanup;
        sds_best_approx(tq, arb_midref(v), 0.25 * tol * (1.0 + th * th));

        /* zeta = r ((1 - t^2) + 2 i t) / (1 + t^2), 1/zeta = conj(...) / r */
        fmpq_mul(u2, tq, tq);
        fmpq_one(u);
        fmpq_add(u, u, u2);          /* 1 + t^2 */
        fmpq_one(zr_q);
        fmpq_sub(zr_q, zr_q, u2);
        fmpq_div(zr_q, zr_q, u);     /* (1 - t^2) / (1 + t^2) */
        fmpq_mul_2exp(zi_q, tq, 1);
        fmpq_div(zi_q, zi_q, u);     /* 2t / (1 + t^2) */
        fmpq_div(ir_q, zr_q, rq);
        fmpq_div(ii_q, zi_q, rq);
        fmpq_neg(ii_q, ii_q);
        fmpq_mul(zr_q, zr_q, rq);
        fmpq_mul(zi_q, zi_q, rq);
    }

    arf_get_fmpq(ar, arb_midref(acb_realref(alpha)));
    arf_get_fmpq(ai, arb_midref(acb_imagref(alpha)));
    arf_get_fmpq(nr, arb_midref(acb_realref(nu)));
    arf_get_fmpq(ni, arb_midref(acb_imagref(nu)));

    /* A = alpha (zeta - 1/zeta), delta = alpha (zeta + 1/zeta) - nu */
    fmpq_sub(Ar, zr_q, ir_q);
    fmpq_sub(Ai, zi_q, ii_q);
    sds_fmpq_cmul(Ar, Ai, ar, ai, Ar, Ai);
    fmpq_add(dr, zr_q, ir_q);
    fmpq_add(di, zi_q, ii_q);
    sds_fmpq_cmul(dr, di, ar, ai, dr, di);
    fmpq_sub(dr, dr, nr);
    fmpq_sub(di, di, ni);

    if (!(hypot(fmpq_get_d(dr), fmpq_get_d(di)) <= SDS_RAT_DELTA)
        || (fmpq_is_zero(Ar) && fmpq_is_zero(Ai)))
        goto cleanup;

    /* the common denominator and the integers */
    fmpz_lcm(D, fmpq_denref(Ar), fmpq_denref(Ai));
    fmpz_lcm(D, D, fmpq_denref(nr));
    fmpz_lcm(D, D, fmpq_denref(ni));
    fmpz_lcm(D, D, fmpq_denref(dr));
    fmpz_lcm(D, D, fmpq_denref(di));
#define SDS_INT(r, q) fmpz_divexact(r, D, fmpq_denref(q)); fmpz_mul(r, r, fmpq_numref(q));
    SDS_INT(fmpzi_realref(a), Ar);
    SDS_INT(fmpzi_imagref(a), Ai);
    SDS_INT(fmpzi_realref(n), nr);
    SDS_INT(fmpzi_imagref(n), ni);
    SDS_INT(fmpzi_realref(cc), dr);
    SDS_INT(fmpzi_imagref(cc), di);
#undef SDS_INT

    arb_set_fmpq(acb_realref(At), Ar, wp);
    arb_set_fmpq(acb_imagref(At), Ai, wp);
    arb_set_fmpq(acb_realref(dlt), dr, wp);
    arb_set_fmpq(acb_imagref(dlt), di, wp);

    /* w~ = log zeta + 2 pi i k */
    arb_set_fmpq(acb_realref(z), zr_q, wp + 30);
    arb_set_fmpq(acb_imagref(z), zi_q, wp + 30);
    acb_log(wt, z, wp);
    k = (slong) floor((arf_get_d(arb_midref(acb_imagref(ws)), ARF_RND_NEAR)
            - arf_get_d(arb_midref(acb_imagref(wt)), ARF_RND_NEAR)) / (2.0 * SD_PI) + 0.5);
    if (k != 0)
    {
        arb_const_pi(acb_imagref(t), wp);
        arb_mul_si(acb_imagref(t), acb_imagref(t), 2 * k, wp);
        arb_add(acb_imagref(wt), acb_imagref(wt), acb_imagref(t), wp);
    }

    /* c = A - nu w~ */
    acb_mul(t, nu, wt, wp);
    acb_sub(ct, At, t, wp);

    ok = acb_is_finite(ct);

cleanup:
    acb_clear(z); acb_clear(t);
    arb_clear(v);
    fmpq_clear(zr_q); fmpq_clear(zi_q); fmpq_clear(ir_q); fmpq_clear(ii_q);
    fmpq_clear(rq); fmpq_clear(tq); fmpq_clear(u2);
    fmpq_clear(ar); fmpq_clear(ai); fmpq_clear(nr); fmpq_clear(ni);
    fmpq_clear(Ar); fmpq_clear(Ai); fmpq_clear(dr); fmpq_clear(di); fmpq_clear(u);
    return ok;
}

/* Inexact parameters.  For alpha, nu in balls around exact midpoints
   (am, nm), a piece through a simple saddle is
   F(p) = e^(c(p)) [b_1(p) sqrt(pi) (S_K(p) + eps_1(p)) + eps_2(p)], with
   |eps_1| <= E1 + E3 and |eps_2| <= the rest (bounded on the balls), and
   the main part changes over the balls only by the factors

       e^(c(p) - c(m)),  c(p) - c(m) in 2 sinh(w_s) d alpha - w_s d nu,
       b_1(p) / b_1(m) = e^(-(log A(p) - log A(m)) / 2),
           log A(p) - log A(m) in (nu d nu - 4 alpha d alpha) / A^2,

   (the derivatives evaluated on the balls: dc/d alpha = 2 sinh w_s and
   dc/d nu = -w_s since phi'(w_s) = 0, and A^2 = nu^2 - 4 alpha^2), and
   |S_K(p) - S_K(m)| <= sigma (|dA| + |d nu|) / r by the Cauchy estimates
   in (A, nu) on polydisks of radius r, with sigma >= |S_K - 1| on the
   polydisk of radius r + |d| around (A(m), nu(m)) from the majorant of
   the recurrence (in mag arithmetic).  This costs one series at the
   midpoint and O(K) mag operations, against a second series in ball
   arithmetic. */

/* sigma >= sum_(1 <= j < K/2) m_(2j) (2j-1)!! / (4 aAmin)^j, with the
   majorant m_k of the recurrence for |A| <= aAmax, |nu| <= anumax */
static void
sds_sup_S1(mag_t sigma, const mag_t aAmax, const mag_t aAmin, const mag_t anumax, slong K)
{
    mag_ptr m;
    mag_t t, u, a4, n4, x, f;
    slong k;

    m = _mag_vec_init(K + 6);
    m += 5;
    mag_init(t); mag_init(u); mag_init(a4); mag_init(n4); mag_init(x); mag_init(f);

    mag_mul_2exp_si(a4, aAmax, 2);
    mag_mul_2exp_si(n4, anumax, 2);
    mag_one(m + 0);

    for (k = 0; k + 1 < K; k++)
    {
        /* (k+1) m_(k+1) = 2k m_(k-1) + 4|nu| m_(k-2) + |1-k| m_(k-3) + 4|A| (2 m_(k-3) + m_(k-5)) */
        mag_mul_ui(t, m + k - 1, 2 * k);
        mag_addmul(t, m + k - 2, n4);
        mag_mul_ui(u, m + k - 3, FLINT_ABS(1 - k));
        mag_add(t, t, u);
        mag_mul_2exp_si(u, m + k - 3, 1);
        mag_add(u, u, m + k - 5);
        mag_addmul(t, u, a4);
        mag_div_ui(m + k + 1, t, k + 1);
    }

    /* x = 1 / (4 aAmin), f = (2j-1)!! x^j */
    mag_mul_2exp_si(t, aAmin, 2);
    mag_one(u);
    mag_div(x, u, t);
    mag_one(f);
    mag_zero(sigma);
    for (k = 1; 2 * k < K; k++)
    {
        mag_mul_ui(f, f, 2 * k - 1);
        mag_mul(f, f, x);
        mag_addmul(sigma, m + 2 * k, f);
    }

    _mag_vec_clear(m - 5, K + 6);
    mag_clear(t); mag_clear(u); mag_clear(a4); mag_clear(n4); mag_clear(x); mag_clear(f);
}

/* tau >= |S_K(p) - S_K(m)| for p in the balls (Am: A at the midpoint,
   dA >= |A(p) - A(m)|, dnu >= |nu(p) - nu(m)|): the least over a few
   radii r of sigma(r) (dA + dnu) / r */
static void
sds_inexact_tau(mag_t tau, const acb_t Am, const acb_t nm, const mag_t dA, const mag_t dnu, slong K)
{
    mag_t alo, ahi, anu, r, hi, lo, nhi, sig, t;
    int i;

    mag_init(alo); mag_init(ahi); mag_init(anu); mag_init(r); mag_init(hi); mag_init(lo);
    mag_init(nhi); mag_init(sig); mag_init(t);

    acb_get_mag_lower(alo, Am);
    acb_get_mag(ahi, Am);
    acb_get_mag(anu, nm);
    mag_inf(tau);

    for (i = 2; i <= 8; i += 2)
    {
        /* r = |A| / 2^i (from below: any r will do) */
        mag_mul_2exp_si(r, alo, -i);
        mag_add(t, r, dA);
        mag_add(hi, ahi, t);
        mag_sub_lower(lo, alo, t);
        if (mag_is_zero(lo))
            continue;
        mag_add(nhi, anu, r);
        mag_add(nhi, nhi, dnu);
        sds_sup_S1(sig, hi, lo, nhi, K);
        mag_add(t, dA, dnu);
        mag_mul(t, t, sig);
        mag_div(t, t, r);
        if (mag_cmp(t, tau) < 0)
            mag_set(tau, t);
    }

    mag_clear(alo); mag_clear(ahi); mag_clear(anu); mag_clear(r); mag_clear(hi); mag_clear(lo);
    mag_clear(nhi); mag_clear(sig); mag_clear(t);
}

static int
sds_piece(acb_t res, const sds_plan * pl, const sd_problem * P, const sd_piece * pc,
    const acb_t alpha, const acb_t nu, slong prec, slong wp)
{
    acb_t w, A, c, S, b1, e, t, W, dlt, am, nm, wb, Ab, cb, b1b, eb, G;
    arb_t u;
    mag_t err, e1, tau;
    cd dir, phi, d1, d2, ws, wsr;
    fmpzi_t ra, rn, rc;
    fmpz_t rD;
    int ok = 0, side, mid = sds_mid(P, pc), rat = 0;
    int inexact = !acb_is_exact(alpha) || !acb_is_exact(nu);
    slong bp = P->big ? P->bprec : 64;

    acb_init(w); acb_init(A); acb_init(c); acb_init(S);
    acb_init(b1); acb_init(e); acb_init(t); acb_init(W); acb_init(dlt);
    acb_init(am); acb_init(nm); acb_init(wb); acb_init(Ab); acb_init(cb);
    acb_init(b1b); acb_init(eb); acb_init(G);
    arb_init(u);
    mag_init(err); mag_init(e1); mag_init(tau);
    fmpzi_init(ra); fmpzi_init(rn); fmpzi_init(rc);
    fmpz_init(rD);

    _sd_phi(&phi, &d1, &d2, P, pc->fr, pc->pts[mid]);
    d2 = sds_mid_d2(&ws, &wsr, P, pc, mid, pl->lower);

    /* the cubic kernel (exact parameters): e^c 2 (S +- E1 + E3) and the rest */
    if (pl->cub != NULL)
    {
        /* (the precision raised by the bits lost in the sums, estimated
           by sds_prepare; the saddle and A to the same precision) */
        slong loss = pl->cub->loss;

        if (loss > 4 * wp + 1000)
            goto cleanup;
        if (pl->cub->turn)
        {
            /* at the turning point w = pi i k: A = 0, c = -pi i k nu,
               dl = (-1)^k 2 alpha - nu (exact) */
            slong k = pl->cub->turn_k, wq = wp + loss + 30 + sds_param_bits(P);

            acb_zero(w);
            arb_const_pi(acb_imagref(w), wq);
            arb_mul_si(acb_imagref(w), acb_imagref(w), k, wq);
            acb_zero(A);
            acb_mul(c, w, nu, wq);
            acb_neg(c, c);
            acb_mul_2exp_si(dlt, alpha, 1);
            if (k & 1)
                acb_neg(dlt, dlt);
            acb_sub(dlt, dlt, nu, wp + loss + 30);
            if (!_sd_cubic_sum(S, err, pl->cub, A, nu, dlt, wp + loss))
                goto cleanup;
        }
        else
        {
            if (!sds_saddle_sym(w, A, c, alpha, P->sym, nu, ws, d2, wp + loss + 30))
                goto cleanup;
            if (!_sd_cubic_sum(S, err, pl->cub, A, nu, NULL, wp + loss))
                goto cleanup;
        }
        acb_add_error_mag(S, err);
        acb_mul_2exp_si(S, S, 1);

        mag_zero(err);
        for (side = 0; side < 2; side++)
        {
            arb_set_d(acb_realref(t), pl->cub->sW[side].re);
            arb_set_d(acb_imagref(t), pl->cub->sW[side].im);
            acb_atanh(t, t, bp);
            acb_mul_2exp_si(t, t, 1);
            acb_add(W, w, t, bp);
            /* (the tolerance relative to e^c: at the turning point, moved
               to e^(phi(w_0)) as in the plan) */
            if (!sds_bound_rest(e1, P, pc, alpha, nu, W, c, pl->j[side], side,
                    pl->cub->turn ? pl->cub->logtol : pl->logtol))
                goto cleanup;
            mag_add(err, err, e1);
        }
        acb_add_error_mag(S, err);

        acb_exp(t, c, wp);
        acb_mul(res, S, t, wp);
        ok = acb_is_finite(res);
        goto cleanup;
    }

    /* (inexact parameters: the series at the midpoints, the bounds on
       the balls, and the factors above) */
    acb_get_mid(am, alpha);
    acb_get_mid(nm, nu);

    if (!sds_saddle_sym(w, A, c, am, P->sym, nm, ws, d2, wp + 30))
        goto cleanup;

    if (inexact)
    {
        if (!sds_saddle_sym(wb, Ab, cb, alpha, P->sym, nu, ws, d2,
                FLINT_MAX(bp, 64) + 30))
            goto cleanup;
    }

    /* or at a Gaussian rational point near it (the saddle point w is
       replaced by w~, A and c by phi''(w~) and phi(w~), with delta =
       phi'(w~) in the bound) */
    if (pl->rat && !inexact)
    {
        acb_t t2;
        acb_init(t2);
        rat = sds_rational_point(t2, A, dlt, c, ra, rn, rc, rD, alpha, nu, w, wp + 30);
        if (rat)
            acb_swap(w, t2);
        else
        {
            /* (back to the saddle) */
            if (!sds_saddle_sym(w, A, c, alpha, P->sym, nu, ws, d2, wp + 30))
            {
                acb_clear(t2);
                goto cleanup;
            }
        }
        acb_clear(t2);
    }

    /* b_1 = sqrt(-2/A), along the outgoing path */
    acb_inv(b1, A, wp);
    acb_mul_si(b1, b1, -2, wp);
    acb_sqrt(b1, b1, wp);
    dir = cd_sub(pc->pts[mid + 1], pc->pts[mid]);
    {
        double br = arf_get_d(arb_midref(acb_realref(b1)), ARF_RND_NEAR);
        double bi = arf_get_d(arb_midref(acb_imagref(b1)), ARF_RND_NEAR);
        double dot = br * dir.re + bi * dir.im;

        if (!(fabs(dot) > 0.5 * hypot(br, bi) * cd_abs(dir)))
            goto cleanup;
        if (dot < 0.0)
            acb_neg(b1, b1);
    }

    /* e = e^(i theta) = b_1 sqrt(|A| / 2) */
    acb_abs(u, A, bp);
    arb_mul_2exp_si(u, u, -1);
    arb_sqrt(u, u, bp);
    acb_mul_arb(e, b1, u, bp);

    /* the same on the balls (with the sign of the midpoint) */
    if (inexact)
    {
        acb_inv(b1b, Ab, bp);
        acb_mul_si(b1b, b1b, -2, bp);
        acb_sqrt(b1b, b1b, bp);
        acb_sub(t, b1b, b1, bp);
        acb_add(G, b1b, b1, bp);
        if (acb_contains_zero(b1b))
            goto cleanup;
        {
            mag_t m1, m2;
            mag_init(m1); mag_init(m2);
            acb_get_mag(m1, t);
            acb_get_mag(m2, G);
            if (mag_cmp(m1, m2) > 0)
                acb_neg(b1b, b1b);
            mag_clear(m1); mag_clear(m2);
        }
        acb_abs(u, Ab, bp);
        arb_mul_2exp_si(u, u, -1);
        arb_sqrt(u, u, bp);
        acb_mul_arb(eb, b1b, u, bp);
    }

    /* the normalized series and its truncation error */
    if (rat)
        _sd_series_sum_rational(S, ra, rn, rc, rD, pl->K,
            FLINT_MIN(wp, prec + 14 + 2 * (slong) FLINT_BIT_COUNT(pl->K)), pl->rat == 2);
    else
        _sd_series_sum(S, A, nm, pl->K, FLINT_MIN(wp, prec + 14 + 2 * (slong) FLINT_BIT_COUNT(pl->K)));
    if (!acb_is_finite(S))
        goto cleanup;

    if (!inexact)
    {
        if (!sds_bound_trunc(err, A, nu, rat ? dlt : NULL, pl->K, pl->r, pl->V))
            goto cleanup;
        acb_add_error_mag(S, err);

        /* times b_1 sqrt(pi) */
        arb_const_sqrt_pi(u, wp);
        acb_mul_arb(t, b1, u, wp);
        acb_mul(S, S, t, wp);
    }
    else
    {
        mag_t dA, dnu;
        acb_t g, h;

        mag_init(dA); mag_init(dnu);
        acb_init(g); acb_init(h);

        /* A(p) - A(m) in (nu d nu - 4 alpha d alpha) / A on the balls
           (a ball at the low precision bp around 0, not the difference
           of two balls, whose radii are rounding errors) */
        acb_sub(g, alpha, am, bp);
        acb_mul(g, g, alpha, bp);
        acb_mul_2exp_si(g, g, 2);
        acb_sub(h, nu, nm, bp);
        acb_mul(h, h, nu, bp);
        acb_sub(g, h, g, bp);
        acb_div(g, g, Ab, bp);
        acb_get_mag(dA, g);

        /* S_K(p) in S_K(m) +- tau */
        mag_hypot(dnu, arb_radref(acb_realref(nu)), arb_radref(acb_imagref(nu)));
        sds_inexact_tau(tau, A, nm, dA, dnu, pl->K);
        acb_add_error_mag(S, tau);

        /* times b_1(m) sqrt(pi) e^(Gamma_b), Gamma_b = -(A(p) - A(m)) / (2 A)
           on the balls */
        acb_div(g, g, Ab, bp);
        acb_mul_2exp_si(g, g, -1);
        acb_neg(g, g);
        acb_exp(g, g, wp);
        arb_const_sqrt_pi(u, wp);
        acb_mul_arb(t, b1, u, wp);
        acb_mul(t, t, g, wp);
        acb_mul(S, S, t, wp);

        /* + b_1(p) sqrt(pi) eps_1, with E1 + E3 on the balls */
        if (!sds_bound_trunc(err, Ab, nu, NULL, pl->K, pl->r, pl->V))
        {
            mag_clear(dA); mag_clear(dnu);
            acb_clear(g); acb_clear(h);
            goto cleanup;
        }
        acb_get_mag(e1, b1b);
        mag_mul(err, err, e1);
        arb_const_sqrt_pi(u, bp);
        arb_get_mag(e1, u);
        mag_mul(err, err, e1);
        acb_add_error_mag(S, err);

        /* G = c(p) - c(m) in 2 sinh(w_s) d alpha - w_s d nu on the balls */
        acb_sub(g, alpha, am, bp);
        acb_sinh(h, wb, bp);
        acb_mul_2exp_si(h, h, 1);
        acb_mul(G, h, g, bp);
        acb_sub(g, nu, nm, bp);
        acb_mul(h, wb, g, bp);
        acb_sub(G, G, h, bp);

        mag_clear(dA); mag_clear(dnu);
        acb_clear(g); acb_clear(h);
    }

    /* the rest of the contour on both sides */
    mag_zero(err);
    for (side = 0; side < 2; side++)
    {
        arb_set_d(u, side ? pl->V : -pl->V);
        acb_mul_arb(t, inexact ? eb : e, u, bp);
        acb_atanh(t, t, bp);
        acb_mul_2exp_si(t, t, 1);
        acb_add(W, inexact ? wb : w, t, bp);

        if (!sds_bound_rest(e1, P, pc, alpha, nu, W, inexact ? cb : c, pl->j[side], side, pl->logtol))
            goto cleanup;
        mag_add(err, err, e1);
    }
    acb_add_error_mag(S, err);

    acb_exp(t, c, P->big ? FLINT_MAX(wp, P->bprec) : wp);
    acb_mul(res, S, t, wp);

    /* times e^(c(p) - c(m)) */
    if (inexact)
    {
        acb_exp(t, G, wp);
        acb_mul(res, res, t, wp);
    }
    ok = acb_is_finite(res);

cleanup:
    acb_clear(w); acb_clear(A); acb_clear(c); acb_clear(S);
    acb_clear(b1); acb_clear(e); acb_clear(t); acb_clear(W); acb_clear(dlt);
    acb_clear(am); acb_clear(nm); acb_clear(wb); acb_clear(Ab); acb_clear(cb);
    acb_clear(b1b); acb_clear(eb); acb_clear(G);
    arb_clear(u);
    mag_clear(err); mag_clear(e1); mag_clear(tau);
    fmpzi_clear(ra); fmpzi_clear(rn); fmpzi_clear(rc);
    fmpz_clear(rD);
    return ok;
}

/* The piece from a starting point ****************************************/

/*
    For the kernel alpha e^w - nu w with a starting point w_0 (the
    incomplete gamma functions), the piece of the contour from w_0 to a
    valley is expanded at the nearest saddle w_s when the start is close
    to it: with s_0 = tanh((w_0 - w_s)/2) and d = +-e^(i theta) the
    direction of the Gaussian line (2 A d^2 = -2|A|) towards the valley,

        int_(w_0) e^(phi - c) dw = 2 int_(s_0)^(d oo) e^(2 A s^2) rho(s) ds
                                 = 2 sum_(k<K) rho_k m_k + 2 E + R,

        m_k = int_(s_0)^(d oo) s^k e^(2 A s^2) ds,
        m_0 = sqrt(pi) / (2 kappa) erfc(kappa s_0),   kappa = sqrt(2|A|) conj(d),
        m_k = -((k - 1) m_(k-2) + s_0^(k-1) e^(2 A s_0^2)) / (4A)

    (integration by parts; the recurrence is of first order in steps of
    two and adds terms of one sign along the line, so it is stable).  The
    Taylor polynomial is integrated along the path from s_0 to its foot
    d t_0 on the line (s_0 = d (t_0 + i y_0)), along the line to d V and
    then to d oo.  With V1 = max(|s_0|, V) < r, lambda = 2 |A|, and M as
    in Theorem 3.1 (with r),

        |E| <= M r^-K / (1 - V1/r) (Gamma((K+1)/2) / lambda^((K+1)/2)
                   + |y_0| |s_0|^K e^(lambda (y_0^2 - t_0^2)))
               + M K (e^(-lambda V^2) / (2 lambda V)
                   + r^-K Gamma((K+1)/2) / (2 lambda^((K+1)/2))),

    the truncation on the path to d V (by Cauchy; |s| <= |s_0| on the
    path to the foot, and the part along the line within the whole line) and the Taylor polynomial beyond d V (sum_(k<K)
    (t/r)^k <= K max(1, (t/r)^K)).  R is the integral of |e^(phi - c)|
    from W = w_s + 2 atanh(d V) to a vertex of the planned polygon and
    along it to the valley (sds_bound_rest).  V >= t_0 when the start
    lies ahead of the saddle on the way to the valley.
*/

typedef struct
{
    double aA, anu, t0, y0, as0, vmin;
    cd A, nu, d;
}
sds_start_ctx;

/* the effective r and V of a choice (constraints by clamping, so that
   the search sees a function of r and V) */
static void
sds_start_rv(double * r, double * V, const sds_start_ctx * c)
{
    double v1;
    *V = fmax(*V, c->vmin);
    v1 = fmax(*V, c->as0);
    *r = fmin(fmax(*r, v1 / 0.9), 0.97);
}

static double
sds_start_log_bound(const void * vctx, double K, double r, double V)
{
    const sds_start_ctx * c = vctx;
    double lM, lr, v1, lam = 2.0 * c->aA, lg, e1, e3, rest;
    cd sV, q;

    sds_start_rv(&r, &V, c);
    v1 = fmax(V, c->as0);
    if (!(V > 0.0 && v1 < r && r < 1.0))
        return HUGE_VAL;

    lM = sds_logM(c->aA * (1.0 - SDS_SLACK), c->anu * (1.0 + SDS_SLACK), 0.0, r);
    lr = log(r);
    lg = lgamma((K + 1.0) / 2.0) - (K + 1.0) / 2.0 * log(lam);
    e1 = lg;
    if (c->y0 != 0.0)
        e1 = _sd_logaddexp(e1, log(fabs(c->y0)) + K * log(c->as0) + lam * (c->y0 * c->y0 - c->t0 * c->t0));
    e1 += lM - K * lr - log1p(-v1 / r);
    e3 = lM + log(K) + _sd_logaddexp(-lam * V * V - log(2.0 * lam * V), -K * lr + lg - log(2.0));

    /* the rest beyond W (estimate, as sds_log_rest on one side) */
    sV = cd_scale(c->d, V);
    q = cd_sub(cd_make(1.0, 0.0), cd_mul(sV, sV));
    rest = sds_P(c->A, c->nu, sV).re + log(2.0 / cd_abs(q)) - log(4.0 * c->aA * V);

    return _sd_logaddexp(log(2.0) + _sd_logaddexp(e1, e3), rest);
}

static int
sds_prepare_start(sds_plan * pl, const sd_problem * P, const sd_piece * pc, double logL,
    slong prec, slong wp, double maxcost)
{
    cd z, A, ws, u0, s0, e, d, cs, off, pd = cd_make(0.0, 0.0), pd1 = cd_make(0.0, 0.0);
    double aA, lam, t0, y0, as0, lead, tol, ext, Vmax, r, V;
    int jj;
    sds_start_ctx ctx;

    pl->rat = 0;
    pl->start = 1;
    pl->K = 0;

    if (P->sym || !P->has_start || pc->npts < 2)
        return 0;

    /* (not at a precision where even two terms cost more than the quadrature) */
    if (2.0 * sds_cost0(2, wp, 0) + 100.0 > maxcost)
        return 0;

    /* the saddle e^(w_s) = nu / alpha nearest to the start (by Im w) */
    {
        double dd = P->al.re * P->al.re + P->al.im * P->al.im;
        z = cd_mul(P->nu, cd_make(P->al.re / dd, -P->al.im / dd));
    }
    ws = cd_make(log(cd_abs(z)), cd_arg(z));
    ws.im += 2.0 * SD_PI * floor((P->start.im - ws.im) / (2.0 * SD_PI) + 0.5);
    A = P->nu;
    aA = cd_abs(A);
    if (!(aA > 1e-300) || !(aA < 1e300))
        return 0;
    lam = 2.0 * aA;

    /* (the vertices of the piece relative to w_s are pts + off) */
    off = cd_sub(pc->fr->w0, ws);
    u0 = cd_sub(P->start, ws);

    /* With frames (large parameters), the doubles do not resolve the
       start relative to the saddle: u_0 = w_0 - w_s, the vertices
       relative to w_s, and phi(w_0) - c and phi'(w_0) from the exact
       parameters. */
    if (P->big)
    {
        acb_t t, u, v, wsx;
        slong xp = 2 * sds_param_bits(P) + 128;
        double kk;

        if (!pc->fr->rel || P->xstart == NULL)
            return 0;
        acb_init(t); acb_init(u); acb_init(v); acb_init(wsx);
        /* w_s = log(nu / alpha) + 2 pi i k, the branch next to the start */
        acb_div(t, P->xnu, P->xal, xp);
        acb_log(wsx, t, xp);
        kk = floor((P->start.im - arf_get_d(arb_midref(acb_imagref(wsx)), ARF_RND_NEAR)) / (2.0 * SD_PI) + 0.5);
        acb_const_pi(u, xp);
        acb_mul_onei(u, u);
        acb_mul_si(u, u, 2 * (slong) kk, xp);
        acb_add(wsx, wsx, u, xp);
        ws = sd_acb_get_cd2(wsx);
        acb_sub(u, P->xstart, wsx, xp);
        u0 = sd_acb_get_cd2(u);
        acb_sub(v, &pc->fr->base, wsx, xp);
        off = sd_acb_get_cd2(v);
        /* phi'(w_0) = alpha z - nu, phi(w_0) - c = alpha z - nu - nu u_0 */
        acb_exp(t, P->xstart, xp);
        acb_mul(t, t, P->xal, xp);
        acb_sub(t, t, P->xnu, xp);
        pd1 = sd_acb_get_cd2(t);
        acb_submul(t, P->xnu, u, xp);
        pd = sd_acb_get_cd2(t);
        acb_clear(t); acb_clear(u); acb_clear(v); acb_clear(wsx);
        if (!(cd_abs(u0) < 1e300) || !(cd_abs(off) < 1e300) || !(cd_abs(pd) < 1e300))
            return 0;
    }

    /* s_0 = tanh(u_0 / 2) = (e^u0 - 1) / (e^u0 + 1) */
    if (!(cd_abs(u0) < 3.0))
        return 0;
    s0 = sds_tanh_half(u0);
    as0 = cd_abs(s0);
    if (!(as0 < 0.9))
        return 0;

    /* e: A e^2 = -|A|; d = +-e towards the end of the piece (the last
       vertex within |u| <= 1, or else the second vertex) */
    e = cd_expi(0.5 * (SD_PI - cd_arg(A)));
    {
        int k, kb = 1;
        cd uk, sk;
        double proj;

        for (k = 1; k < pc->npts; k++)
            if (cd_abs(cd_add(pc->pts[k], off)) <= 1.0)
                kb = k;
        uk = cd_add(pc->pts[kb], off);
        sk = sds_tanh_half(uk);
        proj = e.re * (sk.re - s0.re) + e.im * (sk.im - s0.im);
        d = (proj >= 0.0) ? e : cd_neg(e);
    }
    t0 = d.re * s0.re + d.im * s0.im;            /* Re(conj(d) s_0) */
    y0 = d.re * s0.im - d.im * s0.re;            /* Im(conj(d) s_0) */

    /* the size of the integral relative to e^c: about e^(phi(w_0) - c) /
       |phi'(w_0)| from the start, plus 2 sqrt(pi / lambda) from the saddle
       if the path passes it */
    cs = cd_sub(A, cd_mul(P->nu, ws));           /* c = A - nu w_s */
    {
        cd phi, d1, d2;
        if (P->big)
        {
            phi = pd;
            d1 = pd1;
        }
        else
        {
            _sd_phi(&phi, &d1, &d2, P, pc->fr, P->start);   /* (no frames) */
            phi = cd_sub(phi, cs);
        }
        lead = phi.re - log(cd_abs(d1) + 2.0 * sqrt(lam));
        if (t0 * sqrt(lam) <= 1.0)
            lead = _sd_logaddexp(lead, log(2.0) + 0.5 * log(SD_PI / lam));
    }

    /* (logL relative to e^c; with frames, logL and the reference value
       of the piece, phi at the start, are relative to that of the
       contour) */
    tol = fmax(lead, P->big ? logL - pc->c.re + pd.re : logL - cs.re) - (prec + 5.0) * SD_LN2;
    tol = fmin(tol, lead - 4.0 * SD_LN2);
    pl->prec = (slong) ((lead - tol) / SD_LN2) + 1;
    pl->logtol = tol - log(8.0);

    /* V <= tanh of the farthest distance of the polygon from w_s */
    ext = 0.0;
    for (jj = 0; jj < pc->npts; jj++)
        ext = fmax(ext, cd_abs(cd_add(pc->pts[jj], off)));
    Vmax = tanh(ext);

    ctx.aA = aA; ctx.anu = P->anu; ctx.t0 = t0; ctx.y0 = y0; ctx.as0 = as0;
    ctx.vmin = (t0 > 0.0) ? t0 * (1.0 + 1e-6) : 0.0;
    ctx.A = A; ctx.nu = P->nu; ctx.d = d;
    if (!(ctx.vmin < 0.99 * Vmax))
        return 0;

    pl->K = _sd_series_choose(&r, &V, sds_start_log_bound, &ctx,
        4.0 / 3.0 * P->anu, 2.0 * aA, 4.0 * aA, Vmax, pl->logtol, 8 * pl->prec + 200);
    if (pl->K == 0)
        return 0;
    sds_start_rv(&r, &V, &ctx);
    pl->r = r;
    pl->V = V;

    pl->ws = ws;
    pl->d = d;

    /* the bits lost in the sum: its terms rho_k m_k are about as large as
       the Cauchy majorant M of rho at |s_0| times the integral, while the
       sum is about rho(s_0) times it (for a start ahead of the saddle;
       behind it, the terms are those of the complete series) */
    pl->loss = 0;
    if (t0 * sqrt(lam) > 1.0)
    {
        double lr0 = sds_P(A, P->nu, s0).re - cd_mul(cd_scale(A, 2.0), cd_mul(s0, s0)).re
            - log(cd_abs(cd_sub(cd_make(1.0, 0.0), cd_mul(s0, s0))));
        double lm0 = sds_logM(aA, P->anu, 0.0, fmin(as0 * 1.01, 0.97));
        if (lm0 - lr0 > 0.0)
            pl->loss = (slong) ((lm0 - lr0) / SD_LN2) + 2;
    }
    /* (with complex A, or a complex s_0 (a start off the real line for
       real A), the rectangular complex balls of the recurrences grow by
       up to sqrt(2) per multiplication relative to the values: s = 140672,
       z = 128391 - 6737i at 477 bits lost 70 bits against 43 planned) */
    {
        int cplx = (A.im != 0.0) || (fabs(s0.re) > 1e-3 * as0 && fabs(s0.im) > 1e-3 * as0);
        if (cplx)
            pl->loss += pl->K / 16 + 10;

        /* (a large loss means a start far ahead of the saddle, where the
           radius of the starting point is amplified as much and the series
           is long: left to the quadrature) */
        if (pl->loss > prec / 8 + 10 + (cplx ? pl->K / 16 + 10 : 0))
            return 0;
    }

    /* (two recurrences and the sum of K terms in ball arithmetic, the
       error function and the bounds) */
    {
        double w0 = wp - (prec - pl->prec), w1 = w0 + pl->loss;
        pl->cost = 2.0 * sds_cost0(pl->K, w0, 0) * (w1 / w0) * (w1 / w0) + 100.0;
    }
    if (pl->cost > maxcost)
        return 0;

    /* the first vertex at least as far from w_s as W, or the last one */
    {
        double dW = 2.0 * atanh(V);

        for (jj = 1; jj < pc->npts; jj++)
            if (cd_abs(cd_add(pc->pts[jj], off)) >= dW)
                break;
        if (jj >= pc->npts)
            jj = pc->npts - 1;
        pl->j[0] = pl->j[1] = jj;
    }

    /* the segment from W to that vertex must stay low (it does when the
       polygon from the start follows the line; not when the start lies
       far from it, on higher ground than the saddle) */
    {
        cd sV = cd_scale(d, V), W, b, wq, phi, d1, d2;
        cd num = cd_add(cd_make(1.0, 0.0), sV), den = cd_sub(cd_make(1.0, 0.0), sV);
        double dd = den.re * den.re + den.im * den.im, hi = -HUGE_VAL;
        int i;

        num = cd_mul(num, cd_make(den.re / dd, -den.im / dd));
        /* (relative to w_s) */
        W = cd_make(log(cd_abs(num)), cd_arg(num));   /* 2 atanh(d V) */
        if (V < 1e-3)
        {
            /* (2 (x + x^3/3 + x^5/5), without the cancellation) */
            cd x2 = cd_mul(sV, sV);
            W = cd_scale(cd_mul(sV, cd_add(cd_make(1.0, 0.0), cd_mul(x2, cd_add(cd_make(1.0 / 3.0, 0.0),
                cd_scale(x2, 0.2))))), 2.0);
        }
        b = cd_add(pc->pts[pl->j[1]], off);
        for (i = 0; i <= 8; i++)
        {
            wq = cd_add(W, cd_scale(cd_sub(b, W), i / 8.0));
            /* (in the frame of the piece: relative to its base w_0,
               with phi(w_0) - c = pd; without frames, w absolute) */
            _sd_phi(&phi, &d1, &d2, P, pc->fr, cd_sub(wq, off));
            hi = fmax(hi, P->big ? phi.re + pd.re : phi.re - cs.re);
        }
        /* (with frames, the segment can be as short as 2^-250) */
        if (!(hi + (P->big ? log(cd_abs(cd_sub(b, W)) + 1e-300) : log(1.0 + cd_abs(cd_sub(b, W))))
                <= pl->logtol + 2.0))
            return 0;
    }

    return 1;
}

/* a quick estimate of the cost of the series for the piece from a
   starting point (sds_prepare_start) at |s_0| from a saddle with |A| = |nu|
   (the kernel alpha e^w - nu w): K from the bound of a real model problem
   with the start ahead of the saddle; infinite if it does not apply */
double
_sd_series_cost_start(double absA, double as0, slong prec)
{
    sds_start_ctx ctx;
    double lam = 2.0 * absA, lead, target, r, V, loss = 0.0, w0, w1;
    slong K;

    if (!(absA > 0.0) || !(absA < 1e300) || !(as0 >= 0.0) || !(as0 < 0.9))
        return INFINITY;

    ctx.aA = ctx.anu = absA;
    ctx.t0 = as0;
    ctx.y0 = 0.0;
    ctx.as0 = as0;
    ctx.vmin = as0 * (1.0 + 1e-6);
    ctx.A = ctx.nu = cd_make(-absA, 0.0);
    ctx.d = cd_make(1.0, 0.0);

    lead = log(2.0) + _sd_logaddexp(0.5 * log(SD_PI / lam), -lam * as0 * as0 - log(2.0 * lam * as0 + 2.0 * sqrt(lam)));
    target = lead - (prec + 8.0) * SD_LN2 - log(8.0);
    K = _sd_series_choose(&r, &V, sds_start_log_bound, &ctx,
        4.0 / 3.0 * absA, 2.0 * absA, 4.0 * absA, 0.9, target, 8 * prec + 200);
    if (K == 0)
        return INFINITY;

    /* (the loss of a start ahead of the saddle, see sds_prepare_start) */
    if (as0 * sqrt(lam) > 1.0)
        loss = (sds_logM(absA, absA, 0.0, fmin(as0 * 1.01, 0.97)) + 4.0 / 3.0 * absA * as0 * as0 * as0) / SD_LN2;
    if (loss > prec / 8 + 10)
        return INFINITY;

    w0 = prec + 40.0;
    w1 = w0 + loss;
    return 2.0 * sds_cost0(K, w0, 0) * (w1 / w0) * (w1 / w0) + 100.0;
}

/* rigorous: |E| of the comment above */
static int
sds_bound_start(mag_t err, const acb_t A, const acb_t nu, const acb_t s0, const acb_t d,
    slong K, double r, double V)
{
    arb_t R, Vb, q, logM, t, u, lam, lg, t0, y0, v1, E1, E3, a;
    acb_t z;
    slong prec = 64;
    int ok = 0;

    arb_init(R); arb_init(Vb); arb_init(q); arb_init(logM); arb_init(t); arb_init(u);
    arb_init(lam); arb_init(lg); arb_init(t0); arb_init(y0); arb_init(v1);
    arb_init(E1); arb_init(E3); arb_init(a);
    acb_init(z);

    if (!(0.0 < V && V < r && r < 1.0) || K < 2)
        goto cleanup;

    arb_set_d(R, r);
    arb_set_d(Vb, V);

    /* t_0 + i y_0 = conj(d) s_0; V1 = max(|s_0|, V) */
    acb_conj(z, d);
    acb_mul(z, z, s0, prec);
    arb_set(t0, acb_realref(z));
    arb_abs(y0, acb_imagref(z));
    acb_abs(t, s0, prec);
    arb_max(v1, t, Vb, prec);
    arb_sub(t, R, v1, prec);
    if (!arb_is_positive(t))
        goto cleanup;

    /* log M (Theorem 3.1) */
    acb_abs(a, A, prec);
    arb_mul_2exp_si(lam, a, 1);
    arb_mul(q, R, R, prec);
    arb_sub_ui(q, q, 1, prec);
    arb_neg(q, q);
    arb_log(logM, q, prec);
    arb_neg(logM, logM);
    arb_pow_ui(t, R, 4, prec);
    arb_mul(t, t, a, prec);
    arb_mul_2exp_si(t, t, 1);
    arb_div(t, t, q, prec);
    arb_add(logM, logM, t, prec);
    arb_pow_ui(t, R, 3, prec);
    arb_mul_ui(t, t, 4, prec);
    arb_div_ui(t, t, 3, prec);
    arb_pow_ui(u, R, 5, prec);
    arb_mul_2exp_si(u, u, 1);
    arb_div(u, u, q, prec);
    arb_add(t, t, u, prec);
    acb_abs(u, nu, prec);
    arb_addmul(logM, t, u, prec);

    /* lg = log Gamma((K+1)/2) - ((K+1)/2) log lambda */
    arb_set_ui(t, K + 1);
    arb_mul_2exp_si(t, t, -1);
    arb_lgamma(lg, t, prec);
    arb_log(u, lam, prec);
    arb_mul(u, u, t, prec);
    arb_sub(lg, lg, u, prec);

    /* E1 = M r^-K / (1 - V1/r) (e^lg + y0 |s0|^K e^(lambda (y0^2 - t0^2))) */
    arb_exp(E1, lg, prec);
    if (!arb_is_zero(y0))
    {
        arb_mul(t, y0, y0, prec);
        arb_sqr(u, t0, prec);
        arb_sub(t, t, u, prec);
        arb_mul(t, t, lam, prec);
        arb_exp(t, t, prec);
        acb_abs(u, s0, prec);
        arb_pow_ui(u, u, K, prec);
        arb_mul(t, t, u, prec);
        arb_mul(t, t, y0, prec);
        arb_add(E1, E1, t, prec);
    }
    arb_div(t, v1, R, prec);
    arb_sub_ui(t, t, 1, prec);
    arb_neg(t, t);
    arb_div(E1, E1, t, prec);
    arb_log(t, R, prec);
    arb_mul_si(t, t, -K, prec);
    arb_add(t, t, logM, prec);
    arb_exp(t, t, prec);                  /* M r^-K */
    arb_mul(E1, E1, t, prec);

    /* E3 = M K (e^(-lambda V^2) / (2 lambda V) + r^-K e^lg / 2) */
    arb_exp(u, lg, prec);
    arb_mul(u, u, t, prec);               /* M r^-K e^lg */
    arb_mul_2exp_si(u, u, -1);
    arb_mul(E3, Vb, Vb, prec);
    arb_mul(E3, E3, lam, prec);
    arb_neg(E3, E3);
    arb_exp(E3, E3, prec);
    arb_div(E3, E3, lam, prec);
    arb_div(E3, E3, Vb, prec);
    arb_mul_2exp_si(E3, E3, -1);
    arb_exp(t, logM, prec);
    arb_mul(E3, E3, t, prec);
    arb_add(E3, E3, u, prec);
    arb_mul_ui(E3, E3, K, prec);

    arb_add(E1, E1, E3, prec);
    arb_get_mag(err, E1);
    ok = arb_is_finite(E1);

cleanup:
    arb_clear(R); arb_clear(Vb); arb_clear(q); arb_clear(logM); arb_clear(t); arb_clear(u);
    arb_clear(lam); arb_clear(lg); arb_clear(t0); arb_clear(y0); arb_clear(v1);
    arb_clear(E1); arb_clear(E3); arb_clear(a);
    acb_clear(z);
    return ok;
}

/* Binary splitting of the sum from a starting point, for real rational
   A = nu (the incomplete gamma function), s_0 and kappa.  With
   m_k = a_k m_0 + b_k E0, where a_(2j) = prod_(i<=j) -(2i-1)/(4A),
   a_(2j+1) = 0, and b_k = h_k b_(k-2) + g_k (h_k = -(k-1)/(4A),
   g_k = -s_0^(k-1)/(4A), b_0 = 0), the sum is m_0 S_X + E0 S_W with
   S_X = sum rho_(2j) a_(2j) and S_W = sum rho_k b_k.  For each parity of
   k separately (steps of two), with H_k the product of the h over that
   parity (= a_k for even k) and b_k = H_k G_k, G_k = sum_(i<=k) g_i/H_i:
   the state Z' = s_0^k (rho_k, ..., rho_(k-5)), X = H_k (rho_k, ...),
   W = b_k (rho_k, ...) steps linearly by L = T(k+1) T(k):
   Z' -> s_0^2 L Z', X -> h_(k+2) L X, W -> h_(k+2) L W - s_0/(4A) L Z',
   and S_X += X_0, S_W += W_0.  The nodes of the binary splitting are
   the integer blocks of these maps over a common denominator. */

#define SDSB_D 6

typedef struct
{
    fmpz_mat_t A, B, C;      /* Z' -> A Z', X -> B X, W -> B W + C Z' */
    fmpz_mat_t rX, rW, rC;   /* rows: S_X -> q S_X + rX X, S_W -> q S_W + rW W + rC Z' */
    fmpz_t q;
}
sdsb_node;

typedef struct
{
    fmpz_t a, d;             /* A = nu = a/d, d > 0 */
    fmpz_t P0, Q0;           /* s_0 = P0/Q0, Q0 > 0 */
    int pass;                /* parity of k */
}
sdsb_ctx;

static void
sdsb_node_init(sdsb_node * N)
{
    fmpz_mat_init(N->A, SDSB_D, SDSB_D);
    fmpz_mat_init(N->B, SDSB_D, SDSB_D);
    fmpz_mat_init(N->C, SDSB_D, SDSB_D);
    fmpz_mat_init(N->rX, 1, SDSB_D);
    fmpz_mat_init(N->rW, 1, SDSB_D);
    fmpz_mat_init(N->rC, 1, SDSB_D);
    fmpz_init(N->q);
}

static void
sdsb_node_clear(sdsb_node * N)
{
    fmpz_mat_clear(N->A);
    fmpz_mat_clear(N->B);
    fmpz_mat_clear(N->C);
    fmpz_mat_clear(N->rX);
    fmpz_mat_clear(N->rW);
    fmpz_mat_clear(N->rC);
    fmpz_clear(N->q);
}

static void
sdsb_mul(fmpz_mat_t C, const fmpz_mat_t A, const fmpz_mat_t B)
{
    if (FLINT_MIN(FLINT_ABS(fmpz_mat_max_bits(A)), FLINT_ABS(fmpz_mat_max_bits(B))) < 12000
        || !fmpz_mat_mul_fft_small(C, A, B))
        fmpz_mat_mul(C, A, B);
}

/* the leaf j: k = 2j + pass */
static void
sdsb_leaf(sdsb_node * N, slong j, const sdsb_ctx * ctx)
{
    fmpz_mat_t L, Tk, U;
    fmpz_t den, t;
    slong i, k, d = SDSB_D, k0 = 2 * j + ctx->pass;

    fmpz_mat_init(L, d, d);
    fmpz_mat_init(Tk, d, d);
    fmpz_mat_init(U, d, d);
    fmpz_init(den);
    fmpz_init(t);

    fmpz_mat_one(L);
    fmpz_one(den);
    for (k = k0; k < k0 + 2; k++)
    {
        /* (k+1) rho_(k+1) = 2k rho_(k-1) + 4 nu rho_(k-2) + (1 - k + 8A) rho_(k-3)
           - 4A rho_(k-5), times d */
        fmpz_mat_zero(Tk);
        fmpz_mul_si(fmpz_mat_entry(Tk, 0, 1), ctx->d, 2 * k);
        fmpz_mul_si(fmpz_mat_entry(Tk, 0, 2), ctx->a, 4);
        fmpz_mul_si(fmpz_mat_entry(Tk, 0, 3), ctx->d, 1 - k);
        fmpz_addmul_ui(fmpz_mat_entry(Tk, 0, 3), ctx->a, 8);
        fmpz_mul_si(fmpz_mat_entry(Tk, 0, 5), ctx->a, -4);
        for (i = 1; i < d; i++)
            fmpz_mul_ui(fmpz_mat_entry(Tk, i, i - 1), ctx->d, k + 1);
        fmpz_mat_mul(U, Tk, L);
        fmpz_mat_swap(U, L);
        fmpz_mul(den, den, ctx->d);
        fmpz_mul_ui(den, den, k + 1);
    }

    /* q = 4a Q0^2 den (made positive below):
       A = 4a P0^2 L, B = -(k0+1) d Q0^2 L, C = -P0 d Q0 L */
    fmpz_mul(t, ctx->P0, ctx->P0);
    fmpz_mul(t, t, ctx->a);
    fmpz_mul_2exp(t, t, 2);
    fmpz_mat_scalar_mul_fmpz(N->A, L, t);
    fmpz_mul(t, ctx->Q0, ctx->Q0);
    fmpz_mul(t, t, ctx->d);
    fmpz_mul_si(t, t, -(k0 + 1));
    fmpz_mat_scalar_mul_fmpz(N->B, L, t);
    fmpz_mul(t, ctx->P0, ctx->Q0);
    fmpz_mul(t, t, ctx->d);
    fmpz_neg(t, t);
    fmpz_mat_scalar_mul_fmpz(N->C, L, t);

    fmpz_mul(den, den, ctx->Q0);
    fmpz_mul(den, den, ctx->Q0);
    fmpz_mul(den, den, ctx->a);
    fmpz_mul_2exp(den, den, 2);
    if (fmpz_sgn(den) < 0)
    {
        fmpz_neg(den, den);
        fmpz_mat_neg(N->A, N->A);
        fmpz_mat_neg(N->B, N->B);
        fmpz_mat_neg(N->C, N->C);
    }

    fmpz_mat_zero(N->rX);
    fmpz_mat_zero(N->rW);
    fmpz_mat_zero(N->rC);
    fmpz_set(fmpz_mat_entry(N->rX, 0, 0), den);
    fmpz_set(fmpz_mat_entry(N->rW, 0, 0), den);
    fmpz_swap(N->q, den);

    fmpz_mat_clear(L);
    fmpz_mat_clear(Tk);
    fmpz_mat_clear(U);
    fmpz_clear(den);
    fmpz_clear(t);
}

/* N1 = N2 after N1 */
static void
sdsb_combine(sdsb_node * N1, const sdsb_node * N2)
{
    fmpz_mat_t P, Q, R;
    slong d = SDSB_D;

    fmpz_mat_init(P, d, d);
    fmpz_mat_init(Q, d, d);
    fmpz_mat_init(R, 1, d);

    /* rC = q2 rC1 + rW2 C1 + rC2 A1; rX = q2 rX1 + rX2 B1; rW = q2 rW1 + rW2 B1 */
    fmpz_mat_scalar_mul_fmpz(N1->rC, N1->rC, N2->q);
    fmpz_mat_mul(R, N2->rW, N1->C);
    fmpz_mat_add(N1->rC, N1->rC, R);
    fmpz_mat_mul(R, N2->rC, N1->A);
    fmpz_mat_add(N1->rC, N1->rC, R);
    fmpz_mat_scalar_mul_fmpz(N1->rX, N1->rX, N2->q);
    fmpz_mat_mul(R, N2->rX, N1->B);
    fmpz_mat_add(N1->rX, N1->rX, R);
    fmpz_mat_scalar_mul_fmpz(N1->rW, N1->rW, N2->q);
    fmpz_mat_mul(R, N2->rW, N1->B);
    fmpz_mat_add(N1->rW, N1->rW, R);

    /* C = B2 C1 + C2 A1; A = A2 A1; B = B2 B1 */
    sdsb_mul(P, N2->B, N1->C);
    sdsb_mul(Q, N2->C, N1->A);
    fmpz_mat_add(N1->C, P, Q);
    sdsb_mul(P, N2->A, N1->A);
    fmpz_mat_swap(N1->A, P);
    sdsb_mul(P, N2->B, N1->B);
    fmpz_mat_swap(N1->B, P);
    fmpz_mul(N1->q, N1->q, N2->q);

    fmpz_mat_clear(P);
    fmpz_mat_clear(Q);
    fmpz_mat_clear(R);
}

static void
sdsb_bsplit(sdsb_node * R, const sdsb_ctx * ctx, slong a, slong b)
{
    if (b - a == 1)
    {
        sdsb_leaf(R, a, ctx);
    }
    else
    {
        sdsb_node N2;
        slong m = a + (b - a) / 2;
        sdsb_node_init(&N2);
        sdsb_bsplit(R, ctx, a, m);
        sdsb_bsplit(&N2, ctx, m, b);
        sdsb_combine(R, &N2);
        sdsb_node_clear(&N2);
    }
}

/* y = sum_i M[i] x[i] (+ y if add) */
static void
sdsb_dot(arb_t y, int add, const fmpz_mat_t M, slong row, arb_srcptr x, slong prec)
{
    arb_dot_fmpz(y, add ? y : NULL, 0, x, 1, fmpz_mat_entry(M, row, 0), 1, SDSB_D, prec);
}

/* the sums S_X, S_W over the leaves [0, n) from the given state */
static void
sdsb_sum(arb_t SX, arb_t SW, arb_ptr Z, arb_ptr X, arb_ptr W, const sdsb_ctx * ctx, slong n, slong prec)
{
    arb_ptr Z2, X2, W2;
    arb_t Q, t;
    sdsb_node C;
    slong l, len, i, lb;

    Z2 = _arb_vec_init(SDSB_D);
    X2 = _arb_vec_init(SDSB_D);
    W2 = _arb_vec_init(SDSB_D);
    arb_init(Q); arb_init(t);
    sdsb_node_init(&C);

    arb_zero(SX);
    arb_zero(SW);
    arb_one(Q);

    sdsb_leaf(&C, n / 2, ctx);
    lb = FLINT_MAX(FLINT_ABS(fmpz_mat_max_bits(C.A)), FLINT_ABS(fmpz_mat_max_bits(C.B)));
    lb = FLINT_MAX(lb, (slong) fmpz_bits(C.q));
    lb = FLINT_MAX(lb, 1);

    for (l = 0; l < n; l += len)
    {
        len = FLINT_MAX((prec / 2 + 64) / lb, 16);
        len = FLINT_MIN(len, n - l);
        sdsb_bsplit(&C, ctx, l, l + len);

        arb_mul_fmpz(SX, SX, C.q, prec);
        sdsb_dot(SX, 1, C.rX, 0, X, prec);
        arb_mul_fmpz(SW, SW, C.q, prec);
        sdsb_dot(SW, 1, C.rW, 0, W, prec);
        sdsb_dot(SW, 1, C.rC, 0, Z, prec);
        for (i = 0; i < SDSB_D; i++)
        {
            sdsb_dot(Z2 + i, 0, C.A, i, Z, prec);
            sdsb_dot(X2 + i, 0, C.B, i, X, prec);
            sdsb_dot(W2 + i, 0, C.B, i, W, prec);
            sdsb_dot(W2 + i, 1, C.C, i, Z, prec);
        }
        _arb_vec_swap(Z, Z2, SDSB_D);
        _arb_vec_swap(X, X2, SDSB_D);
        _arb_vec_swap(W, W2, SDSB_D);
        arb_mul_fmpz(Q, Q, C.q, prec);
    }

    arb_div(SX, SX, Q, prec);
    arb_div(SW, SW, Q, prec);

    _arb_vec_clear(Z2, SDSB_D);
    _arb_vec_clear(X2, SDSB_D);
    _arb_vec_clear(W2, SDSB_D);
    arb_clear(Q); arb_clear(t);
    sdsb_node_clear(&C);
}

/* S = sum_(k<K) rho_k m_k by binary splitting, for real rational
   A = nu and s_0; m0 and E0 as in sds_sum_start.  Returns 0 if this
   does not apply. */
static int
sds_sum_start_bs(acb_t S, const acb_t A, const acb_t nu, const fmpq_t s0q,
    const acb_t m0, const acb_t E0, slong K, slong prec)
{
    sdsb_ctx ctx;
    fmpq_t q;
    arb_ptr Z, X, W;
    arb_t SX, SW, SW1, t;
    int ok;

    if (!acb_is_exact(A) || !acb_equal(A, nu) || !arb_is_zero(acb_imagref(A))
        || arb_is_zero(acb_realref(A)) || K < 4)
        return 0;

    fmpz_init(ctx.a); fmpz_init(ctx.d); fmpz_init(ctx.P0); fmpz_init(ctx.Q0);
    fmpq_init(q);
    Z = _arb_vec_init(SDSB_D);
    X = _arb_vec_init(SDSB_D);
    W = _arb_vec_init(SDSB_D);
    arb_init(SX); arb_init(SW); arb_init(SW1); arb_init(t);

    arf_get_fmpq(q, arb_midref(acb_realref(A)));
    fmpz_set(ctx.a, fmpq_numref(q));
    fmpz_set(ctx.d, fmpq_denref(q));
    fmpz_set(ctx.P0, fmpq_numref(s0q));
    fmpz_set(ctx.Q0, fmpq_denref(s0q));

    /* even k: Z' = X = e_0, W = 0 */
    ctx.pass = 0;
    _arb_vec_zero(Z, SDSB_D);
    _arb_vec_zero(X, SDSB_D);
    _arb_vec_zero(W, SDSB_D);
    arb_one(Z);
    arb_one(X);
    sdsb_sum(SX, SW, Z, X, W, &ctx, (K + 1) / 2, prec);

    /* odd k: Z' = s_0 e_1 (rho_1 = 0, rho_0 = 1), W = b_1 e_1 = -e_1/(4A) */
    ctx.pass = 1;
    _arb_vec_zero(Z, SDSB_D);
    _arb_vec_zero(X, SDSB_D);
    _arb_vec_zero(W, SDSB_D);
    arb_set_fmpq(Z + 1, s0q, prec);
    arb_mul_2exp_si(t, acb_realref(A), 2);
    arb_inv(W + 1, t, prec);
    arb_neg(W + 1, W + 1);
    sdsb_sum(t, SW1, Z, X, W, &ctx, K / 2, prec);
    arb_add(SW, SW, SW1, prec);

    acb_mul_arb(S, m0, SX, prec);
    acb_addmul_arb(S, E0, SW, prec);
    ok = acb_is_finite(S);

    fmpz_clear(ctx.a); fmpz_clear(ctx.d); fmpz_clear(ctx.P0); fmpz_clear(ctx.Q0);
    fmpq_clear(q);
    _arb_vec_clear(Z, SDSB_D);
    _arb_vec_clear(X, SDSB_D);
    _arb_vec_clear(W, SDSB_D);
    arb_clear(SX); arb_clear(SW); arb_clear(SW1); arb_clear(t);
    return ok;
}

#define SDS_START_BLOCK 256

/* sum_(k<K) rho_k m_k (ball arithmetic) */
static void
sds_sum_start(acb_t S, const acb_t A, const acb_t nu, const acb_t s0, const fmpq * s0q,
    const acb_t kappa, slong K, slong prec)
{
    acb_ptr r, m, cf;
    acb_t E0, a4, p, t, u, am;
    acb_struct m0v[1];
    slong k, i, base, len;

    /* (by binary splitting, at high precision for rational data; with
       four products of matrices per merge for s_0 != 0, one for s_0 = 0:
       Gamma(s, z) at s = 3 2^62 + 1/4, z = s - 4 s^(1/2), took 0.6 s
       step by step and 1.1 s by binary splitting at 33220 bits, 5.1 and
       4.0 s at 100000 bits, 61 and 26 s at 332193 bits) */
    if (s0q != NULL && K >= 1000 && prec >= (fmpq_is_zero(s0q) ? 20000 : 150000))
    {
        acb_t m0, e0, v, w;
        int ok;

        acb_init(m0); acb_init(e0); acb_init(v); acb_init(w);
        /* m_0 = sqrt(pi) / (2 kappa) erfc(kappa s_0), E0 = e^(2 A s_0^2) */
        acb_mul(v, kappa, s0, prec);
        acb_hypgeom_erfc(m0, v, prec);
        acb_const_pi(w, prec);
        acb_sqrt(w, w, prec);
        acb_div(w, w, kappa, prec);
        acb_mul_2exp_si(w, w, -1);
        acb_mul(m0, m0, w, prec);
        acb_mul(e0, s0, s0, prec);
        acb_mul(e0, e0, A, prec);
        acb_mul_2exp_si(e0, e0, 1);
        acb_exp(e0, e0, prec);
        ok = sds_sum_start_bs(S, A, nu, s0q, m0, e0, K, prec);
        acb_clear(m0); acb_clear(e0); acb_clear(v); acb_clear(w);
        if (ok)
            return;
    }

    /* (in blocks of SDS_START_BLOCK terms, with the last values of the
       two recurrences carried over: all K terms at full precision took
       1.6 GB for Gamma(s, z), s ~ 2^30 (11 + 3i) / 8, z ~ s + 2 s^(1/3), at
       10^5 bits) */
    r = _acb_vec_init(SDS_START_BLOCK + 6);   /* r[i + 6] = rho_(base + i) */
    m = _acb_vec_init(SDS_START_BLOCK + 2);   /* m[i + 2] = m_(base + i) */
    cf = _acb_vec_init(5);
    acb_init(E0); acb_init(a4); acb_init(p); acb_init(t); acb_init(u);
    acb_init(am); acb_init(m0v);

    /* (k+1) rho_(k+1) = 2k rho_(k-1) + 4 nu rho_(k-2) + (1 - k + 8A) rho_(k-3) - 4A rho_(k-5):
       coefficients of rho_(k-5), ..., rho_(k-1) */
    acb_mul_2exp_si(cf + 0, A, 2);
    acb_neg(cf + 0, cf + 0);
    acb_zero(cf + 1);
    acb_mul_2exp_si(cf + 3, nu, 2);
    acb_mul_2exp_si(a4, A, 3);

    /* m_0 = sqrt(pi) / (2 kappa) erfc(kappa s_0); E0 = e^(2 A s_0^2);
       m_k = -((k - 1) m_(k-2) + s_0^(k-1) E0) / (4A) */
    acb_mul(t, kappa, s0, prec);
    acb_hypgeom_erfc(m0v, t, prec);
    acb_const_pi(u, prec);
    acb_sqrt(u, u, prec);
    acb_div(u, u, kappa, prec);
    acb_mul_2exp_si(u, u, -1);
    acb_mul(m0v, m0v, u, prec);

    acb_mul(E0, s0, s0, prec);
    acb_mul(E0, E0, A, prec);
    acb_mul_2exp_si(E0, E0, 1);
    acb_exp(E0, E0, prec);
    acb_mul_2exp_si(am, A, 2);
    acb_inv(am, am, prec);
    acb_neg(am, am);                      /* -1/(4A) */
    acb_set(p, E0);                       /* s_0^(k-1) E0 */

    acb_zero(S);
    for (base = 0; base < K; base += len)
    {
        len = FLINT_MIN(SDS_START_BLOCK, K - base);

        for (i = 0; i < len; i++)
        {
            k = base + i;

            /* rho_k */
            if (k == 0)
                acb_one(r + 6);
            else
            {
                acb_set_si(cf + 2, 2 - k);
                acb_add(cf + 2, cf + 2, a4, prec);
                acb_set_si(cf + 4, 2 * (k - 1));
                acb_dot(r + i + 6, NULL, 0, cf, 1, r + i, 1, 5, prec);
                acb_div_ui(r + i + 6, r + i + 6, k, prec);
            }

            /* m_k */
            if (k == 0)
                acb_set(m + 2, m0v);
            else
            {
                if (k >= 2)
                {
                    acb_mul(p, p, s0, prec);
                    acb_mul_ui(t, m + i, k - 1, prec);
                    acb_add(t, t, p, prec);
                }
                else
                    acb_set(t, p);
                acb_mul(m + i + 2, t, am, prec);
            }
        }

        acb_dot(S, S, 0, r + 6, 1, m + 2, 1, len, prec);

        /* carry the last six rho and two m */
        for (i = 0; i < 6; i++)
            acb_swap(r + i, r + len + i);
        for (i = 0; i < 2; i++)
            acb_swap(m + i, m + len + i);
    }

    _acb_vec_clear(r, SDS_START_BLOCK + 6);
    _acb_vec_clear(m, SDS_START_BLOCK + 2);
    _acb_vec_clear(cf, 5);
    acb_clear(E0); acb_clear(a4); acb_clear(p); acb_clear(t); acb_clear(u);
    acb_clear(am); acb_clear(m0v);
}

/* The integral over the piece from the starting point: res = e^c (2 (S +- E) +- R) */
static int
sds_piece_start(acb_t res, const sds_plan * pl, const sd_problem * P, const sd_piece * pc,
    const acb_t alpha, const acb_t nu, slong prec, slong wp)
{
    acb_t w, A, c, s0, d, kappa, S, t, W, w0m;
    arb_t u;
    mag_t err, e1;
    slong bp = P->big ? P->bprec : 64;
    int ok = 0;

    acb_init(w); acb_init(A); acb_init(c); acb_init(s0); acb_init(d);
    acb_init(kappa); acb_init(S); acb_init(t); acb_init(W); acb_init(w0m);
    arb_init(u);
    mag_init(err); mag_init(e1);

    if (!sds_saddle_sym(w, A, c, alpha, 0, nu, pl->ws, P->nu, wp + pl->loss + 30))
        goto cleanup;

    /* s_0 = tanh((w_0 - w_s) / 2) at the midpoint w_0 of the start (the
       radius is allowed for below: the sum would amplify it by the bits
       it loses) */
    acb_get_mid(w0m, P->xstart);
    acb_sub(t, w0m, w, wp + pl->loss + 30);
    acb_mul_2exp_si(t, t, -1);
    acb_tanh(s0, t, wp + pl->loss + 30);

    /* d = +-e, A d^2 = -|A|, with the sign of the planned direction;
       kappa = sqrt(2 |A|) conj(d) */
    acb_abs(u, A, wp + pl->loss);
    acb_set_arb(t, u);
    acb_neg(t, t);
    acb_div(t, t, A, wp + pl->loss);
    acb_sqrt(d, t, wp + pl->loss);
    {
        double dr = arf_get_d(arb_midref(acb_realref(d)), ARF_RND_NEAR);
        double di = arf_get_d(arb_midref(acb_imagref(d)), ARF_RND_NEAR);
        double dot = dr * pl->d.re + di * pl->d.im;
        if (!(fabs(dot) > 0.5))
            goto cleanup;
        if (dot < 0.0)
            acb_neg(d, d);
    }
    arb_mul_2exp_si(u, u, 1);
    arb_sqrt(u, u, wp + pl->loss);
    acb_conj(kappa, d);
    acb_mul_arb(kappa, kappa, u, wp + pl->loss);

    /* (the exact s_0 = (alpha z_0 - nu) / (alpha z_0 + nu) for rational
       real data, for the binary splitting) */
    {
        fmpq_t q, q2, za, zq;
        int have = 0;

        fmpq_init(q); fmpq_init(q2); fmpq_init(za); fmpq_init(zq);
        if (P->xzstart != NULL && acb_is_exact(P->xzstart) && acb_is_real(P->xzstart)
            && acb_is_exact(alpha) && acb_is_real(alpha) && acb_is_exact(nu) && acb_is_real(nu))
        {
            arf_get_fmpq(zq, arb_midref(acb_realref(P->xzstart)));
            arf_get_fmpq(za, arb_midref(acb_realref(alpha)));
            fmpq_mul(za, za, zq);                   /* alpha z_0 */
            arf_get_fmpq(zq, arb_midref(acb_realref(nu)));
            fmpq_sub(q, za, zq);
            fmpq_add(q2, za, zq);
            if (!fmpq_is_zero(q2))
            {
                mag_t m1, m2;
                int close;
                fmpq_div(q, q, q2);
                /* (the same point, to the precision of the ball) */
                arb_set_fmpq(acb_realref(t), q, wp + pl->loss + 30);
                arb_zero(acb_imagref(t));
                mag_init(m1); mag_init(m2);
                acb_sub(t, t, s0, 64);
                acb_get_mag(m1, t);
                arb_set_fmpq(acb_realref(t), q, wp + pl->loss + 30);
                arb_zero(acb_imagref(t));
                acb_get_mag_lower(m2, s0);
                {
                    mag_t m3;
                    mag_init(m3);
                    mag_one(m3);
                    mag_mul_2exp_si(m3, m3, -(wp / 2));
                    mag_max(m2, m2, m3);
                    mag_clear(m3);
                }
                mag_mul_2exp_si(m2, m2, -40);
                close = mag_cmp(m1, m2) < 0;
                mag_clear(m1); mag_clear(m2);
                if (close)
                {
                    acb_set(s0, t);
                    have = 1;
                }
            }
        }
        sds_sum_start(S, A, nu, s0, have ? q : NULL, kappa, pl->K, wp + pl->loss);
        fmpq_clear(q); fmpq_clear(q2); fmpq_clear(za); fmpq_clear(zq);
    }
    if (!acb_is_finite(S))
        goto cleanup;

    if (!sds_bound_start(err, A, nu, s0, d, pl->K, pl->r, pl->V))
        goto cleanup;
    acb_add_error_mag(S, err);
    acb_mul_2exp_si(S, S, 1);

    /* the rest beyond W = w_s + 2 atanh(d V) */
    arb_set_d(u, pl->V);
    acb_mul_arb(t, d, u, bp);
    acb_atanh(t, t, bp);
    acb_mul_2exp_si(t, t, 1);
    acb_add(W, w, t, bp);
    if (!sds_bound_rest(e1, P, pc, alpha, nu, W, c, pl->j[1], 1, pl->logtol))
        goto cleanup;
    acb_add_error_mag(S, e1);

    /* the start ball: |int_(w_0)^(w_0m) e^(phi - c) dw| <= rad sup |e^(phi - c)| */
    {
        mag_t rr;
        mag_init(rr);
        mag_hypot(rr, arb_radref(acb_realref(P->xstart)), arb_radref(acb_imagref(P->xstart)));
        if (!mag_is_zero(rr))
        {
            _sd_bound_disk(e1, alpha, 0, nu, w0m, rr, c, bp);
            mag_mul(e1, e1, rr);
            acb_add_error_mag(S, e1);
        }
        mag_clear(rr);
    }

    acb_exp(t, c, wp);
    acb_mul(res, S, t, wp);
    ok = acb_is_finite(res);

cleanup:
    acb_clear(w); acb_clear(A); acb_clear(c); acb_clear(s0); acb_clear(d);
    acb_clear(kappa); acb_clear(S); acb_clear(t); acb_clear(W); acb_clear(w0m);
    arb_clear(u);
    mag_clear(err); mag_clear(e1);
    return ok;
}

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
    segment (_sd_series_line_real).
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
        return _sd_logaddexp(log(2.0 * SD_PI) - 2.0 * aA * V * V / (1.0 + V * V),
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
                res = _sd_logaddexp(res, -g + log(c->u2 - U + SD_PI + 1.0 / c->anu));
                continue;
            }
            if (!(dg > 0.0))
                return HUGE_VAL;
            res = _sd_logaddexp(res, -g - log(dg));
        }
        return res;
    }
}

static double
sdl_log_bound_cb(const void * vctx, double K, double r, double V)
{
    const sdl_ctx * c = vctx;
    double t = sds_log_trunc(c->aA * (1.0 - SDS_SLACK), c->anu * (1.0 + SDS_SLACK), c->adl * (1.0 + SDS_SLACK), K, r, V);
    if (t == HUGE_VAL)
        return t;
    return _sd_logaddexp(t, sdl_log_tails(c, V));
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

static int
sdl_series_line_real(arb_t res, mag_t imerr, int * m, int * imag, const acb_t alpha, const acb_t nu,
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
       _sd_series_cost_quick, here with a margin of 10 percent; the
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
            && (prec < 6000 || sdl_rational_choice(alpha, nu, prec, 1) == 0))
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
           on the balls, and the propagated error as in sds_piece) */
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
        rat = (inexact || half) ? 0 : sdl_rational_choice(alpha, nu, prec, 1);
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
            if (!_sd_rational_convergent(q, z0, xs))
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
        K = _sd_series_choose(&r, &V, sdl_log_bound_cb, &ctx,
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
            sds_inexact_tau(tau, A, nm, e1, err, K);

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
            _sd_series_sum_rational(S, ai_, ni_, ci_, D, K,
                FLINT_MIN(wp, prec + 14 + 2 * FLINT_BIT_COUNT(K)), rat == 2);
            fmpzi_clear(ai_); fmpzi_clear(ni_); fmpzi_clear(ci_);
            fmpz_clear(D);
        }
        else
        {
            _sd_series_sum(S, A, nuc, K, FLINT_MIN(wp, prec + 14 + 2 * FLINT_BIT_COUNT(K)));
        }
        if (!acb_is_finite(S))
            goto cleanup;
        {
            acb_t nub;
            acb_init(nub);
            acb_set_arb(nub, acb_realref(nu));
            ok = sds_bound_trunc(err, Ab, nub, rat ? dlc : NULL, K, r, V);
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
_sd_series_line_real(arb_t res, int * m, int * imag, const acb_t alpha, const acb_t nu,
    sd_end a, sd_end b, slong prec)
{
    return sdl_series_line_real(res, NULL, m, imag, alpha, nu, a, b, prec);
}

int
_sd_series_line(acb_t res, const acb_t alpha, const acb_t nu, sd_end a, sd_end b, slong prec)
{
    arb_t t;
    mag_t imerr;
    int m, imag, ok;

    arb_init(t);
    mag_init(imerr);
    ok = sdl_series_line_real(t, imerr, &m, &imag, alpha, nu, a, b, prec);
    if (ok)
    {
        acb_set_arb(res, t);
        /* (the half case: the rest of the contour, which is not real) */
        arb_add_error_mag(acb_imagref(res), imerr);
        if (imag)
            acb_mul_onei(res, res);
        if (m % 4 != 0)
        {
            acb_t u;
            acb_init(u);
            /* e^(-i pi nu m / 2) (nu m to the precision of nu: the
               reduction of the argument is exact) */
            acb_mul_si(u, nu, -m, FLINT_MAX(prec + 10, acb_bits(nu) + 20));
            acb_mul_2exp_si(u, u, -1);
            acb_exp_pi_i(u, u, prec + 10);
            acb_mul(res, res, u, prec + 10);
            acb_clear(u);
        }
        else if (m != 0)
        {
            acb_t u;
            acb_init(u);
            acb_mul_si(u, nu, -m / 2, FLINT_MAX(prec + 10, acb_bits(nu) + 20));
            acb_exp_pi_i(u, u, prec + 10);
            acb_mul(res, res, u, prec + 10);
            acb_clear(u);
        }
    }
    arb_clear(t);
    mag_clear(imerr);
    return ok;
}

static int
sd_series_impl(acb_t res, const sd_contour * C, const sd_problem * P,
    const acb_t alpha, int sym, const acb_t nu, slong prec, double maxratio, int allow_rat);

/* (at high precision, for exact rational data near a turning point:
   two consecutive pieces joined at a saddle, from a valley through the
   higher saddle to the lower one and from there to another valley, as
   for Y of real order nu > z, are merged into one piece standing for the
   pair (pair = 2 or 3: only for that), for the series at the turning point
   between the saddles, see sds_prepare_turning, or (pair = 1) for the
   cubic kernel at the higher saddle; C2 is a shallow copy of C with that
   piece, whose vertices are in *buf; returns the index of that piece, or
   -1.  With turning = 0, also where the series at the turning point does
   not apply (for the cubic kernel only). */
static int
sds_merge_turning(sd_contour * C2, cd ** buf, const sd_contour * C, const sd_problem * P, slong prec,
    int turning)
{
    int i, j, nj;

    if (C->npieces < 2 || (turning && !_sd_turning_ok(P, prec)))
        return -1;

    for (i = 0; i + 1 < C->npieces; i++)
    {
        const sd_piece * a = C->piece + i, * b = C->piece + i + 1, * jp = NULL;
        sd_piece * m;
        cd ja, jb, off = cd_make(0.0, 0.0);
        double kd;
        int ma, rel = a->fr->rel;

        /* (with frames: the short piece which joins the frames of the
           two saddles, between them) */
        nj = 0;
        if (C->big && i + 2 < C->npieces && b->npts == 2 && b->mid < 0 && !b->pair)
        {
            jp = b;
            b = C->piece + i + 2;
            nj = 1;
        }

        if (a->mid >= 0 || b->mid >= 0 || a->pair || b->pair || b->fr->rel != rel
            || (!rel && a->fr != b->fr) || (!rel && (a->cx != NULL || b->cx != NULL))
            || a->sign != b->sign || a->geom != b->geom
            || (jp != NULL && (jp->sign != a->sign || jp->geom != a->geom))
            || a->npts < 3 || b->npts < 2)
            continue;

        /* the junction (in absolute coordinates, approximately) */
        ja = a->pts[a->npts - 1];
        jb = b->pts[0];
        if (rel)
        {
            ja = cd_add(ja, a->fr->w0);
            jb = cd_add(jb, b->fr->w0);
            off = cd_sub(b->fr->w0, a->fr->w0);
        }
        if (!rel && (ja.re != jb.re || ja.im != jb.im))
            continue;
        if (rel)
        {
            double tol = 1e-9 * (cd_abs(ja) + cd_abs(cd_sub(ja, a->fr->w0)));

            if (!(cd_abs(cd_sub(ja, jb)) <= tol))
                continue;
            if (jp != NULL)
            {
                cd j0 = jp->fr->rel ? cd_add(jp->pts[0], jp->fr->w0) : jp->pts[0];
                cd j1 = jp->fr->rel ? cd_add(jp->pts[1], jp->fr->w0) : jp->pts[1];

                if (!(cd_abs(cd_sub(ja, j0)) <= tol && cd_abs(cd_sub(jb, j1)) <= tol))
                    continue;
            }
        }

        /* (the junction at a saddle close to a turning point, and an
           interior saddle in the first piece) */
        kd = floor(ja.im / SD_PI + 0.5);
        if (!(cd_abs(cd_sub(ja, cd_make(0.0, SD_PI * kd))) < 0.25))
            continue;
        ma = sds_mid(P, a);
        if (ma < 1)
            continue;

        *C2 = *C;
        *buf = flint_malloc(sizeof(cd) * (a->npts + b->npts - 1));
        for (j = 0; j < a->npts; j++)
            (*buf)[j] = a->pts[j];
        for (j = 1; j < b->npts; j++)
            (*buf)[a->npts - 1 + j] = cd_add(b->pts[j], off);

        /* (in the frame of the first piece, with its reference value;
           without frames, the higher one) */
        m = C2->piece + i;
        m->pts = *buf;
        m->npts = a->npts + b->npts - 1;
        if (!rel && b->top > a->top)
        {
            m->c = b->c;
            m->top = b->top;
        }
        m->logtail[1] = b->logtail[1];
        m->end[1] = b->end[1];
        m->mid = -1;
        m->pair = 2;
        for (j = i + 1; j + 1 + nj < C->npieces; j++)
            C2->piece[j] = C->piece[j + 1 + nj];
        C2->npieces = C->npieces - 1 - nj;
        return i;
    }
    return -1;
}

/* The expansions at Gaussian rational points can lose everything where
   the point is not close enough to the saddle for the bounds (J_nu(z)
   with nu ~ 2^500 (1 + 3/8 + 5i/8) + 1/4, z ~ 2^256 at 8192 bits: 63
   bits, and then the quadrature, 17 s instead of 23 ms, from the
   precision of the steps of the sum, sd_rational.c, now fixed): such a
   result is computed again at the saddles, as a safeguard. */
int
_sd_series(acb_t res, const sd_contour * C, const sd_problem * P,
    const acb_t alpha, int sym, const acb_t nu, slong prec, double maxratio)
{
    sd_contour C2;
    cd * buf = NULL;
    int ok, mi = -1, pass;

    /* (two pieces joined at a saddle near a turning point: first merged,
       by the series at the turning point only; then as they are; then
       merged with the cubic kernel at the saddle, which covers wider
       pairs than the planner joins, at a higher cost) */
    if (sym)
    {
        mi = sds_merge_turning(&C2, &buf, C, P, prec, 1);
        if (mi >= 0)
        {
            if (sd_series_impl(res, &C2, P, alpha, sym, nu, prec, maxratio, 1)
                && acb_rel_accuracy_bits(res) >= prec - 30)
            {
                flint_free(buf);
                return 1;
            }
        }
    }

    ok = sd_series_impl(res, C, P, alpha, sym, nu, prec, maxratio, 1);

    /* (a modest shortfall, from the rounding errors of long sums: once
       more with the missing bits, rather than the quadrature of the
       caller; J_nu(0.977 nu), nu ~ 5.8 10^6, at 50000 bits: K = 63000
       terms gave 49853 bits, and the quadrature took minutes) */
    if (ok && prec >= 4096)
    {
        slong acc = acb_rel_accuracy_bits(res);

        if (acc < prec - 30 && acc >= prec - prec / 8)
        {
            acb_t t;
            acb_init(t);
            if (sd_series_impl(t, C, P, alpha, sym, nu, prec + (prec - acc) + 32, maxratio, 1)
                && acb_rel_accuracy_bits(t) > acc)
                acb_set_round(res, t, prec);
            acb_clear(t);
        }
    }

    /* (not when the tests force the rational points) */
    if (ok && sym && _sd_series_rational_mode == 0 && acb_is_exact(alpha) && acb_is_exact(nu)
        && acb_rel_accuracy_bits(res) < prec - 30
        && (sdl_rational_choice(alpha, nu, prec, 1) | sdl_rational_choice(alpha, nu, prec, 0)))
    {
        acb_t t;
        acb_init(t);
        if (sd_series_impl(t, C, P, alpha, sym, nu, prec, maxratio, 0)
            && acb_rel_accuracy_bits(t) > acb_rel_accuracy_bits(res))
            acb_swap(res, t);
        acb_clear(t);
    }

    /* (then merged again: at the turning point without comparing with
       the Gaussian series, then with the cubic kernel at the saddle; the
       latter also where the series at the turning point does not apply,
       complex data or orders of many bits) */
    pass = 3;
    if (mi < 0 && sym && (!ok || acb_rel_accuracy_bits(res) < prec - 30))
    {
        mi = sds_merge_turning(&C2, &buf, C, P, prec, 0);
        pass = 1;
    }
    for ( ; pass >= 1 && mi >= 0 && (!ok || acb_rel_accuracy_bits(res) < prec - 30); pass -= 2)
    {
        acb_t t;
        acb_init(t);
        C2.piece[mi].pair = pass;
        if (sd_series_impl(t, &C2, P, alpha, sym, nu, prec, maxratio, 1)
            && (!ok || acb_rel_accuracy_bits(t) > acb_rel_accuracy_bits(res)))
        {
            acb_swap(res, t);
            ok = 1;
        }
        acb_clear(t);
    }
    flint_free(buf);

    return ok;
}

static int
sd_series_impl(acb_t res, const sd_contour * C, const sd_problem * P,
    const acb_t alpha, int sym, const acb_t nu, slong prec, double maxratio, int allow_rat)
{
    sds_plan pl[SD_MAXPIECES];
    acb_t sum, gsum, t;
    double cost = 0.0, qcost = 0.0, mag = 0.0, qbits;
    slong wp;
    int i, pass, ok = 1, nsel = 0, rat;
    char sel[SD_MAXPIECES];

    /* (the symmetric kernel without a starting point; the kernel
       alpha e^w - nu w with exact parameters and without frames, also
       from a starting point) */
    if (C->npieces == 0 || (sym && P->has_start)
        || (!sym && (!acb_is_exact(alpha) || !acb_is_exact(nu))))
        return 0;

    for (i = 0; i < C->npieces; i++)
    {
        pl[i].cub = NULL;
        pl[i].start = 0;
        pl[i].quad = 0;
        pl[i].jadl = 0.0;
    }

    /* for alpha and nu of few bits at high precision, the expansions at
       Gaussian rational points near the saddles (sd_rational.c); (inexact
       alpha and nu: at the midpoints, with the propagated error from the
       balls, see sds_piece) */
    rat = (!allow_rat || !sym || !acb_is_exact(alpha) || !acb_is_exact(nu)) ? 0
        : (sdl_rational_choice(alpha, nu, prec, 1) | (sdl_rational_choice(alpha, nu, prec, 0) << 2));

    /* the cancellation in c = phi(w_s) = alpha (z - 1/z) - nu w_s:
       the working precision allows for the size of the terms */
    for (i = 0; i < C->npieces; i++)
    {
        const sd_piece * pc = C->piece + i;
        int mid = sds_mid(P, pc);
        cd wm;
        if (i == 0 && P->has_start)
            wm = P->start;
        else if (mid < 0)
            continue;
        else
            wm = pc->pts[mid];
        mag = fmax(mag, P->aal * exp(fabs(wm.re)) * 2.0
            + P->anu * cd_abs(wm) + cd_abs(pc->c) + 2.0);
    }
    if (!(mag < 1e300))
    {
        ok = 0;
        goto cleanup;
    }
    wp = prec + 16 + (slong) log2(mag);
    qbits = prec + 17.0 + log2(mag);
    if (C->big)
    {
        wp = prec + 16 + (P->bprec - SD_BOUND_PREC + 50);
        qbits = prec + 30.0;
        mag = 8192.0;
    }

    for (pass = 0; pass < 2; pass++)
    {
        cost = qcost = 0.0;

        for (i = 0; i < C->npieces; i++)
        {
            if (i == 0 && P->has_start)
            {
                /* (the piece from the start, or else its quadrature) */
                if (pass == 0 && !sds_prepare_start(pl + i, P, C->piece + i, C->logL[0], prec, wp,
                        maxratio * C->npieces * _sd_quad_cost(qbits)))
                {
                    pl[i].K = 0;
                    pl[i].cost = _sd_quad_cost(qbits);
                }
                cost += pl[i].cost;
                qcost += _sd_quad_cost(qbits);
                continue;
            }

            if ((pass == 0 || pl[i].K < 0)
                && !sds_prepare(pl + i, P, C->piece + i, C->logL[0], prec, wp, pass,
                    maxratio * C->npieces * _sd_quad_cost(qbits), rat,
                    acb_is_exact(alpha) && acb_is_exact(nu)))
            {
                ok = 0;
                goto cleanup;
            }
            cost += pl[i].cost;
            qcost += pl[i].quad ? pl[i].cost
                : (pl[i].K <= 0) ? 15.0 : _sd_quad_cost(pl[i].prec + 12.0 + log2(mag));
        }

        if (cost > maxratio * qcost)
        {
            ok = 0;
            goto cleanup;
        }
    }

    acb_init(sum); acb_init(gsum); acb_init(t);

    for (i = 0; i < C->npieces && ok; i++)
    {
        const sd_piece * pc = C->piece + i;

        sel[i] = (pl[i].K == 0);
        nsel += sel[i];
        if (sel[i])
            continue;

        if (pl[i].start)
            ok = sds_piece_start(t, pl + i, P, pc, alpha, nu, pl[i].prec,
                wp - (prec - pl[i].prec) + 2 * FLINT_BIT_COUNT(pl[i].K));
        else
            ok = sds_piece(t, pl + i, P, pc, alpha, nu, pl[i].prec,
                wp - (prec - pl[i].prec) + 2 * FLINT_BIT_COUNT(pl[i].K));
        if (pc->sign < 0)
            acb_neg(t, t);
        acb_add(pc->geom ? gsum : sum, pc->geom ? gsum : sum, t, wp);
    }

    /* the pieces with the factor 1 / (1 - q), q = exp(-2 pi i sigma nu) */
    if (ok && !acb_is_zero(gsum))
    {
        acb_const_pi(t, wp);
        acb_mul(t, t, nu, wp);
        acb_mul_onei(t, t);
        acb_mul_si(t, t, (P->lin_dir.im > 0.0) ? -2 : 2, wp);
        acb_exp(t, t, wp);
        {
            mag_t qm;
            mag_init(qm);
            acb_get_mag(qm, t);
            ok = mag_cmp_2exp_si(qm, 0) < 0;
            mag_clear(qm);
        }
        acb_sub_ui(t, t, 1, wp);
        acb_neg(t, t);
        acb_div(gsum, gsum, t, wp);
        acb_add(sum, sum, gsum, wp);
    }

    if (ok && nsel > 0)
    {
        ok = _sd_integrate_pieces(t, C, P, alpha, sym, nu, P->has_start ? P->xstart : NULL, prec, sel);
        acb_add(sum, sum, t, wp);
    }

    if (ok)
    {
        acb_set(res, sum);
        ok = acb_is_finite(res);
    }

    acb_clear(sum); acb_clear(gsum); acb_clear(t);

cleanup:
    for (i = 0; i < C->npieces; i++)
    {
        if (pl[i].cub != NULL)
        {
            _sd_cubic_clear(pl[i].cub);
            flint_free(pl[i].cub);
        }
    }
    return ok;
}

/* Jets in nu ****************************************************************/

/*
    With nu = nu_0 + e and the expansion at the saddle w_s of nu_0, the
    phase is phi(w_s + u; nu) - phi(w_s; nu_0) = A (cosh u - 1)
    + nu_0 (sinh u - u) - e (w_s + u): the series of a piece is that of
    the linear term delta = -e (as at a rational point near the saddle),
    with the factor e^(-e w_s).  In s = tanh(u/2), u = 2 atanh(s) adds
    -2e / (1 - s^2) to rho'/rho, so

        (k+1) rho_(k+1) = [the recurrence of sds_sum] - 2e (rho_k - rho_(k-2))

    over C[e] / e^m (O(m) per step).  The truncation error E(e) of the
    normalized series is analytic in e and bounded on |e| <= r_e by
    sds_bound_trunc with |delta| <= r_e, and the rest of the contour by
    sds_bound_rest with nu widened to the disk; by Cauchy, a bound D on
    the disk bounds the error of coefficient k by D / r_e^k.
*/

/* S = sum_(j<K/2) rho_(2j) (2j-1)!! x^j, x = -1/(4A), as series in e
   (length m), in ball arithmetic */
static void
sds_sum_jet(acb_ptr S, const acb_t A, const acb_t nu, slong m, slong K, slong wp)
{
    acb_ptr R, u, t;
    acb_t a4, n4, x;
    slong k, J = K / 2, j;

#define RHO(kk) (R + ((kk) + 5) * m)

    R = _acb_vec_init((K + 6) * m);
    u = _acb_vec_init(m);
    t = _acb_vec_init(m);
    acb_init(a4); acb_init(n4); acb_init(x);

    acb_mul_2exp_si(a4, A, 2);
    acb_mul_2exp_si(n4, nu, 2);
    acb_one(RHO(0));

    for (k = 0; k + 1 < K - 1; k++)
    {
        acb_ptr r = RHO(k + 1);

        /* 4A (2 rho_(k-3) - rho_(k-5)) + 4 nu rho_(k-2) + 2k rho_(k-1)
           + (1 - k) rho_(k-3) */
        _acb_vec_scalar_mul_2exp_si(u, RHO(k - 3), m, 1);
        _acb_vec_sub(u, u, RHO(k - 5), m, wp);
        _acb_vec_scalar_mul(r, u, m, a4, wp);
        _acb_vec_scalar_addmul(r, RHO(k - 2), m, n4, wp);
        _acb_vec_scalar_mul_ui(t, RHO(k - 1), m, 2 * k, wp);
        _acb_vec_add(r, r, t, m, wp);
        if (k != 1)
        {
            _acb_vec_scalar_mul_ui(t, RHO(k - 3), m, FLINT_ABS(1 - k), wp);
            if (k > 1)
                _acb_vec_sub(r, r, t, m, wp);
            else
                _acb_vec_add(r, r, t, m, wp);
        }

        /* - 2e (rho_k - rho_(k-2)) */
        for (j = 1; j < m; j++)
        {
            acb_sub(x, RHO(k) + j - 1, RHO(k - 2) + j - 1, wp);
            acb_mul_2exp_si(x, x, 1);
            acb_sub(r + j, r + j, x, wp);
        }

        _acb_vec_scalar_div_ui(r, r, m, k + 1, wp);
    }

    /* Horner: S_k = S_(k+1) x (2k+1) + rho_(2k) */
    acb_mul_2exp_si(x, A, 2);
    acb_inv(x, x, wp);
    acb_neg(x, x);
    _acb_vec_set(S, RHO(2 * (J - 1)), m);
    for (k = J - 2; k >= 0; k--)
    {
        _acb_vec_scalar_mul(S, S, m, x, wp);
        _acb_vec_scalar_mul_ui(S, S, m, 2 * k + 1, wp);
        _acb_vec_add(S, S, RHO(2 * k), m, wp);
    }

#undef RHO

    _acb_vec_clear(R, (K + 6) * m);
    _acb_vec_clear(u, m);
    _acb_vec_clear(t, m);
    acb_clear(a4); acb_clear(n4); acb_clear(x);
}

/* the jet of a cubic piece (sd_cubic.c, _sd_cubic_sum_jet), as in
   sds_piece: 2 e^c e^(-e w) S at the saddle w, or at the turning point
   w_0 = pi i k (A = 0, c = phi(w_0) = -pi i k nu, dl = (-1)^k 2 alpha - nu),
   plus the rest of the contour for nu in the disk; the errors D / re^k
   with D = 2 |e^c| (err e^(re |w|) + rest) */
static int
sds_piece_jet_cubic(acb_ptr res, slong m, const mag_t re, const sds_plan * pl, const sd_problem * P,
    const sd_piece * pc, const acb_t alpha, const acb_t nu, slong wp)
{
    acb_t w, A, c, t, W, dlt, nub;
    acb_ptr S, E;
    mag_t err, e1, D, rk;
    cd phi, d1, d2, ws, wsr;
    int ok = 0, side, mid = sds_mid(P, pc);
    slong bp = P->big ? P->bprec : 64, loss = pl->cub->loss, k;

    if (loss > 4 * wp + 1000 || mid < 0)
        return 0;

    acb_init(w); acb_init(A); acb_init(c); acb_init(t); acb_init(W); acb_init(dlt); acb_init(nub);
    S = _acb_vec_init(m);
    E = _acb_vec_init(m);
    mag_init(err); mag_init(e1); mag_init(D); mag_init(rk);

    _sd_phi(&phi, &d1, &d2, P, pc->fr, pc->pts[mid]);
    d2 = sds_mid_d2(&ws, &wsr, P, pc, mid, pl->lower);

    if (pl->cub->turn)
    {
        slong kk = pl->cub->turn_k, wq = wp + loss + 30 + sds_param_bits(P);

        acb_zero(w);
        arb_const_pi(acb_imagref(w), wq);
        arb_mul_si(acb_imagref(w), acb_imagref(w), kk, wq);
        acb_zero(A);
        acb_mul(c, w, nu, wq);
        acb_neg(c, c);
        acb_mul_2exp_si(dlt, alpha, 1);
        if (kk & 1)
            acb_neg(dlt, dlt);
        acb_sub(dlt, dlt, nu, wp + loss + 30);
        if (!_sd_cubic_sum_jet(S, err, pl->cub, A, nu, dlt, m, re, wp + loss))
            goto cleanup;
    }
    else
    {
        if (!sds_saddle_sym(w, A, c, alpha, P->sym, nu, ws, d2, wp + loss + 30))
            goto cleanup;
        if (!_sd_cubic_sum_jet(S, err, pl->cub, A, nu, NULL, m, re, wp + loss))
            goto cleanup;
    }

    /* D = err e^(re |w|) (the series with the factor e^(-e w) on the disk) */
    acb_get_mag(e1, w);
    mag_mul(e1, e1, re);
    mag_exp(e1, e1);
    mag_mul(D, err, e1);

    /* times e^(-e w) */
    acb_neg(t, w);
    acb_one(E);
    for (k = 1; k < m; k++)
    {
        acb_mul(E + k, E + k - 1, t, wp);
        acb_div_ui(E + k, E + k, k, wp);
    }
    _acb_poly_mullow(res, S, m, E, m, m, wp);

    /* the rest of the contour, for nu in the disk */
    acb_set(nub, nu);
    mag_add(arb_radref(acb_realref(nub)), arb_radref(acb_realref(nub)), re);
    mag_add(arb_radref(acb_imagref(nub)), arb_radref(acb_imagref(nub)), re);
    for (side = 0; side < 2; side++)
    {
        arb_set_d(acb_realref(t), pl->cub->sW[side].re);
        arb_set_d(acb_imagref(t), pl->cub->sW[side].im);
        acb_atanh(t, t, bp);
        acb_mul_2exp_si(t, t, 1);
        acb_add(W, w, t, bp);
        if (!sds_bound_rest(e1, P, pc, alpha, nub, W, c, pl->j[side], side,
                pl->cub->turn ? pl->cub->logtol : pl->logtol))
            goto cleanup;
        /* (relative to e^c; the factor 2 below applies to the series only,
           so the rest is halved here) */
        mag_mul_2exp_si(e1, e1, -1);
        mag_add(D, D, e1);
    }

    /* times 2 e^c, with the errors 2 |e^c| D / re^k */
    acb_exp(t, c, P->big ? FLINT_MAX(wp, P->bprec) : wp);
    acb_mul_2exp_si(t, t, 1);
    _acb_vec_scalar_mul(res, res, m, t, wp);
    acb_get_mag(e1, t);
    mag_mul(D, D, e1);
    mag_one(rk);
    for (k = 0; k < m; k++)
    {
        mag_div(e1, D, rk);
        acb_add_error_mag(res + k, e1);
        mag_mul_lower(rk, rk, re);
    }

    ok = _acb_vec_is_finite(res, m);

cleanup:
    acb_clear(w); acb_clear(A); acb_clear(c); acb_clear(t); acb_clear(W); acb_clear(dlt); acb_clear(nub);
    _acb_vec_clear(S, m);
    _acb_vec_clear(E, m);
    mag_clear(err); mag_clear(e1); mag_clear(D); mag_clear(rk);
    return ok;
}

/* the jet of the piece from a starting point (exact parameters), as in
   sds_piece_start with nu = nu_0 + e at the saddle w_s and the start of
   nu_0: rho gains e^(-e u) = e^(-2 e atanh s), so the recurrence of
   sds_sum_start gets -2e (rho_k - rho_(k-2)) over C[e]/e^m and the
   moments m_k are unchanged; the bound of sds_bound_start is linear in M,
   which gains e^(2 re atanh r) on the disk |e| <= re; the piece is
   e^c e^(-e w_s) 2 S, plus the rest beyond W for nu in the disk; the
   errors D / re^k */
static int
sds_piece_jet_start(acb_ptr res, slong m, const mag_t re, const sds_plan * pl, const sd_problem * P,
    const sd_piece * pc, const acb_t alpha, const acb_t nu, slong wp)
{
    acb_t w, A, c, s0, d, kappa, t, W, w0m, nub, E0, a4, p, x;
    acb_ptr R, mo, S, E, col, cf;
    arb_t u;
    mag_t err, e1, D, rk;
    slong bp = P->big ? P->bprec : 64, K = pl->K, k, j, wq = wp + pl->loss;
    int ok = 0, s0exact = 0;
    fmpq_t s0q;

    if (K < 2)
        return 0;
    fmpq_init(s0q);

    acb_init(w); acb_init(A); acb_init(c); acb_init(s0); acb_init(d); acb_init(kappa);
    acb_init(t); acb_init(W); acb_init(w0m); acb_init(nub); acb_init(E0); acb_init(a4);
    acb_init(p); acb_init(x);
    R = _acb_vec_init((K + 5) * m);
    mo = _acb_vec_init(K);
    S = _acb_vec_init(m);
    E = _acb_vec_init(m);
    col = _acb_vec_init(K);
    cf = _acb_vec_init(5);
    arb_init(u);
    mag_init(err); mag_init(e1); mag_init(D); mag_init(rk);

    if (!sds_saddle_sym(w, A, c, alpha, 0, nu, pl->ws, P->nu, wq + 30))
        goto cleanup;

    acb_get_mid(w0m, P->xstart);
    acb_sub(t, w0m, w, wq + 30);
    acb_mul_2exp_si(t, t, -1);
    acb_tanh(s0, t, wq + 30);

    acb_abs(u, A, wq);
    acb_set_arb(t, u);
    acb_neg(t, t);
    acb_div(t, t, A, wq);
    acb_sqrt(d, t, wq);
    {
        double dr = arf_get_d(arb_midref(acb_realref(d)), ARF_RND_NEAR);
        double di = arf_get_d(arb_midref(acb_imagref(d)), ARF_RND_NEAR);
        double dot = dr * pl->d.re + di * pl->d.im;
        if (!(fabs(dot) > 0.5))
            goto cleanup;
        if (dot < 0.0)
            acb_neg(d, d);
    }
    arb_mul_2exp_si(u, u, 1);
    arb_sqrt(u, u, wq);
    acb_conj(kappa, d);
    acb_mul_arb(kappa, kappa, u, wq);

    /* (the exact s_0 = (alpha z_0 - nu) / (alpha z_0 + nu) for rational
       real data, as in sds_piece_start, so that the powers of s_0 in the
       moments are products by short numbers; and the division by the
       exact 4A = 4 nu: Gamma(s + e, z), s ~ 1.44 10^6, z ~ s - 2 s^(1/3),
       len 2, 33220 bits: 2.9 -> 2.0 s) */
    s0exact = 0;
    if (P->xzstart != NULL && acb_is_exact(P->xzstart) && acb_is_real(P->xzstart)
        && acb_is_exact(alpha) && acb_is_real(alpha) && acb_is_exact(nu) && acb_is_real(nu))
    {
        fmpq_t q2, za, zq;
        fmpq_init(q2); fmpq_init(za); fmpq_init(zq);
        arf_get_fmpq(zq, arb_midref(acb_realref(P->xzstart)));
        arf_get_fmpq(za, arb_midref(acb_realref(alpha)));
        fmpq_mul(za, za, zq);
        arf_get_fmpq(zq, arb_midref(acb_realref(nu)));
        fmpq_sub(s0q, za, zq);
        fmpq_add(q2, za, zq);
        if (!fmpq_is_zero(q2) && fmpz_bits(fmpq_denref(s0q)) + fmpz_bits(fmpq_numref(s0q)) < 8 * 64
            && fmpz_bits(fmpq_numref(q2)) + fmpz_bits(fmpq_denref(q2)) < 8 * 64)
        {
            mag_t m1, m2;
            fmpq_div(s0q, s0q, q2);
            mag_init(m1); mag_init(m2);
            arb_set_fmpq(acb_realref(t), s0q, wq + 30);
            arb_zero(acb_imagref(t));
            acb_sub(t, t, s0, 64);
            acb_get_mag(m1, t);
            acb_get_mag_lower(m2, s0);
            {
                mag_t m3;
                mag_init(m3);
                mag_one(m3);
                mag_mul_2exp_si(m3, m3, -(wq / 2));
                mag_max(m2, m2, m3);
                mag_clear(m3);
            }
            mag_mul_2exp_si(m2, m2, -40);
            if (mag_cmp(m1, m2) < 0)
            {
                arb_set_fmpq(acb_realref(s0), s0q, wq + 30);
                arb_zero(acb_imagref(s0));
                s0exact = 1;
            }
            mag_clear(m1); mag_clear(m2);
        }
        fmpq_clear(q2); fmpq_clear(za); fmpq_clear(zq);
    }

#define RHO(kk) (R + ((kk) + 5) * m)
    /* (k+1) rho_(k+1) = -4A rho_(k-5) + (1 - k + 8A) rho_(k-3) + 4 nu rho_(k-2)
       + 2k rho_(k-1) - 2e (rho_k - rho_(k-2)) */
    acb_mul_2exp_si(cf + 0, A, 2);
    acb_neg(cf + 0, cf + 0);
    acb_mul_2exp_si(cf + 3, nu, 2);
    acb_mul_2exp_si(a4, A, 3);
    acb_one(RHO(0));
    for (k = 0; k + 1 < K; k++)
    {
        acb_ptr r = RHO(k + 1);
        acb_set_si(cf + 2, 1 - k);
        acb_add(cf + 2, cf + 2, a4, wq);
        acb_set_si(cf + 4, 2 * k);
        for (j = 0; j < 5; j++)
            if (!acb_is_zero(cf + j))
                _acb_vec_scalar_addmul(r, RHO(k - 5 + j), m, cf + j, wq);
        for (j = 1; j < m; j++)
        {
            acb_sub(x, RHO(k) + j - 1, RHO(k - 2) + j - 1, wq);
            acb_mul_2exp_si(x, x, 1);
            acb_sub(r + j, r + j, x, wq);
        }
        _acb_vec_scalar_div_ui(r, r, m, k + 1, wq);
    }

    /* the moments, as in sds_sum_start */
    acb_mul(t, kappa, s0, wq);
    acb_hypgeom_erfc(mo + 0, t, wq);
    acb_const_pi(x, wq);
    acb_sqrt(x, x, wq);
    acb_div(x, x, kappa, wq);
    acb_mul_2exp_si(x, x, -1);
    acb_mul(mo + 0, mo + 0, x, wq);
    acb_mul(E0, s0, s0, wq);
    acb_mul(E0, E0, A, wq);
    acb_mul_2exp_si(E0, E0, 1);
    acb_exp(E0, E0, wq);
    /* (-4A, by which the division is cheap where A is short; else its
       inverse) */
    acb_mul_2exp_si(a4, A, 2);
    acb_neg(a4, a4);
    if (acb_bits(A) > 128)
        acb_inv(a4, a4, wq);
    acb_set(p, E0);
    for (k = 1; k < K; k++)
    {
        if (k >= 2)
        {
            if (s0exact)
            {
                acb_mul_fmpz(p, p, fmpq_numref(s0q), wq);
                acb_div_fmpz(p, p, fmpq_denref(s0q), wq);
            }
            else
                acb_mul(p, p, s0, wq);
            acb_mul_ui(t, mo + k - 2, k - 1, wq);
            acb_add(t, t, p, wq);
        }
        else
            acb_set(t, p);
        if (acb_bits(A) > 128)
            acb_mul(mo + k, t, a4, wq);
        else
            acb_div(mo + k, t, a4, wq);
    }

    for (j = 0; j < m; j++)
    {
        for (k = 0; k < K; k++)
            acb_set(col + k, RHO(k) + j);
        acb_dot(S + j, NULL, 0, col, 1, mo, 1, K, wq);
    }
#undef RHO
    if (!_acb_vec_is_finite(S, m))
        goto cleanup;

    /* the bound, times e^(2 re atanh r), and e^(re |w_s|) for e^(-e w_s) */
    if (!sds_bound_start(err, A, nu, s0, d, K, pl->r, pl->V))
        goto cleanup;
    {
        arb_t rr, rea, q;
        arb_init(rr); arb_init(rea); arb_init(q);
        arb_set_d(rr, pl->r);
        arb_atanh(rr, rr, 64);
        arf_set_mag(arb_midref(rea), re);
        arb_mul(rr, rr, rea, 64);
        arb_mul_2exp_si(rr, rr, 1);
        acb_get_mag(e1, w);
        arf_set_mag(arb_midref(q), e1);
        arb_mul(q, q, rea, 64);
        arb_add(rr, rr, q, 64);
        arb_exp(rr, rr, 64);
        arb_get_mag(e1, rr);
        arb_clear(rr); arb_clear(rea); arb_clear(q);
    }
    mag_mul(D, err, e1);
    mag_mul_2exp_si(D, D, 1);           /* 2 S */

    /* 2 S e^(-e w_s) */
    _acb_vec_scalar_mul_2exp_si(S, S, m, 1);
    acb_neg(t, w);
    acb_one(E);
    for (k = 1; k < m; k++)
    {
        acb_mul(E + k, E + k - 1, t, wp);
        acb_div_ui(E + k, E + k, k, wp);
    }
    _acb_poly_mullow(res, S, m, E, m, m, wp);

    /* the rest beyond W = w_s + 2 atanh(d V), for nu in the disk */
    acb_set(nub, nu);
    mag_add(arb_radref(acb_realref(nub)), arb_radref(acb_realref(nub)), re);
    mag_add(arb_radref(acb_imagref(nub)), arb_radref(acb_imagref(nub)), re);
    arb_set_d(u, pl->V);
    acb_mul_arb(t, d, u, bp);
    acb_atanh(t, t, bp);
    acb_mul_2exp_si(t, t, 1);
    acb_add(W, w, t, bp);
    if (!sds_bound_rest(e1, P, pc, alpha, nub, W, c, pl->j[1], 1, pl->logtol))
        goto cleanup;
    mag_add(D, D, e1);

    /* the start ball: rad sup |e^(phi - c)| on the disk around the
       midpoint, for nu in the disk */
    {
        mag_t rr;
        mag_init(rr);
        mag_hypot(rr, arb_radref(acb_realref(P->xstart)), arb_radref(acb_imagref(P->xstart)));
        if (!mag_is_zero(rr))
        {
            _sd_bound_disk(e1, alpha, 0, nub, w0m, rr, c, bp);
            mag_mul(e1, e1, rr);
            mag_add(D, D, e1);
        }
        mag_clear(rr);
    }

    /* times e^c */
    acb_exp(t, c, wp);
    _acb_vec_scalar_mul(res, res, m, t, wp);
    acb_get_mag(e1, t);
    mag_mul(D, D, e1);
    mag_one(rk);
    for (k = 0; k < m; k++)
    {
        mag_div(e1, D, rk);
        acb_add_error_mag(res + k, e1);
        mag_mul_lower(rk, rk, re);
    }

    ok = _acb_vec_is_finite(res, m);

cleanup:
    acb_clear(w); acb_clear(A); acb_clear(c); acb_clear(s0); acb_clear(d); acb_clear(kappa);
    acb_clear(t); acb_clear(W); acb_clear(w0m); acb_clear(nub); acb_clear(E0); acb_clear(a4);
    acb_clear(p); acb_clear(x);
    _acb_vec_clear(R, (K + 5) * m);
    _acb_vec_clear(mo, K);
    _acb_vec_clear(S, m);
    _acb_vec_clear(E, m);
    _acb_vec_clear(col, K);
    _acb_vec_clear(cf, 5);
    arb_clear(u);
    mag_clear(err); mag_clear(e1); mag_clear(D); mag_clear(rk);
    fmpq_clear(s0q);
    return ok;
}

/* the jet of a Gaussian piece (exact parameters, at the saddle), with
   the coefficients' error bounds from the disk |e| <= re */
static int
sds_piece_jet(acb_ptr res, slong m, const mag_t re, const sds_plan * pl, const sd_problem * P,
    const sd_piece * pc, const acb_t alpha, const acb_t nu, slong wp)
{
    acb_t w, A, c, b1, e, t, W, dl, nub, t2;
    acb_ptr S, E;
    fmpzi_t ra, rn, rc;
    fmpz_t rD;
    int rat = 0;
    arb_t u;
    mag_t err, e1, D, rk;
    cd dir, phi, d1, d2, ws, wsr;
    int ok = 0, side, mid = sds_mid(P, pc);
    slong bp = P->big ? P->bprec : 64, k;

    if (pl->quad || pl->K <= 0)
        return 0;
    if (pl->start)
        return sds_piece_jet_start(res, m, re, pl, P, pc, alpha, nu, wp);
    if (pl->cub != NULL)
        return sds_piece_jet_cubic(res, m, re, pl, P, pc, alpha, nu, wp);

    acb_init(w); acb_init(A); acb_init(c); acb_init(b1); acb_init(e);
    acb_init(t); acb_init(W); acb_init(dl); acb_init(nub); acb_init(t2);
    fmpzi_init(ra); fmpzi_init(rn); fmpzi_init(rc);
    fmpz_init(rD);
    S = _acb_vec_init(m);
    E = _acb_vec_init(m);
    arb_init(u);
    mag_init(err); mag_init(e1); mag_init(D); mag_init(rk);

    _sd_phi(&phi, &d1, &d2, P, pc->fr, pc->pts[mid]);
    d2 = sds_mid_d2(&ws, &wsr, P, pc, mid, pl->lower);

    if (!sds_saddle_sym(w, A, c, alpha, P->sym, nu, ws, d2, wp + 30))
        goto cleanup;

    /* (at a Gaussian rational point near the saddle, with delta =
       delta_0 - e: step by step, or by binary splitting) */
    acb_zero(dl);
    if (pl->rat)
    {
        rat = sds_rational_point(t2, A, dl, c, ra, rn, rc, rD, alpha, nu, w, wp + 30);
        if (rat)
            acb_swap(w, t2);
        else if (!sds_saddle_sym(w, A, c, alpha, P->sym, nu, ws, d2, wp + 30))
            goto cleanup;
        if (!rat)
            acb_zero(dl);
    }

    /* b_1 = sqrt(-2/A), along the outgoing path; e = b_1 sqrt(|A| / 2) */
    acb_inv(b1, A, wp);
    acb_mul_si(b1, b1, -2, wp);
    acb_sqrt(b1, b1, wp);
    dir = cd_sub(pc->pts[mid + 1], pc->pts[mid]);
    {
        double br = arf_get_d(arb_midref(acb_realref(b1)), ARF_RND_NEAR);
        double bi = arf_get_d(arb_midref(acb_imagref(b1)), ARF_RND_NEAR);
        double dot = br * dir.re + bi * dir.im;

        if (!(fabs(dot) > 0.5 * hypot(br, bi) * cd_abs(dir)))
            goto cleanup;
        if (dot < 0.0)
            acb_neg(b1, b1);
    }
    acb_abs(u, A, bp);
    arb_mul_2exp_si(u, u, -1);
    arb_sqrt(u, u, bp);
    acb_mul_arb(e, b1, u, bp);

    /* the series, and the truncation bound on the disk (delta = delta_0 - e) */
    if (rat)
        _sd_series_sum_rational_jet(S, m, ra, rn, rc, rD, pl->K, wp, pl->rat == 2);
    else
        sds_sum_jet(S, A, nu, m, pl->K, wp);
    if (!_acb_vec_is_finite(S, m))
        goto cleanup;
    mag_add(arb_radref(acb_realref(dl)), arb_radref(acb_realref(dl)), re);
    mag_add(arb_radref(acb_imagref(dl)), arb_radref(acb_imagref(dl)), re);
    if (!sds_bound_trunc(err, A, nu, dl, pl->K, pl->r, pl->V))
        goto cleanup;

    /* times b_1 sqrt(pi), and D = |b_1| sqrt(pi) err e^(re |w_s|) */
    arb_const_sqrt_pi(u, wp);
    acb_mul_arb(t, b1, u, wp);
    _acb_vec_scalar_mul(S, S, m, t, wp);
    acb_get_mag(D, t);
    mag_mul(D, D, err);
    acb_get_mag(e1, w);
    mag_mul(e1, e1, re);
    mag_exp(e1, e1);
    mag_mul(D, D, e1);

    /* times e^(-e w_s) */
    acb_neg(t, w);
    acb_one(E);
    for (k = 1; k < m; k++)
    {
        acb_mul(E + k, E + k - 1, t, wp);
        acb_div_ui(E + k, E + k, k, wp);
    }
    _acb_poly_mullow(res, S, m, E, m, m, wp);

    /* the rest of the contour on both sides, for nu in the disk */
    acb_set(nub, nu);
    mag_add(arb_radref(acb_realref(nub)), arb_radref(acb_realref(nub)), re);
    mag_add(arb_radref(acb_imagref(nub)), arb_radref(acb_imagref(nub)), re);
    for (side = 0; side < 2; side++)
    {
        arb_set_d(u, side ? pl->V : -pl->V);
        acb_mul_arb(t, e, u, bp);
        acb_atanh(t, t, bp);
        acb_mul_2exp_si(t, t, 1);
        acb_add(W, w, t, bp);

        if (!sds_bound_rest(e1, P, pc, alpha, nub, W, c, pl->j[side], side, pl->logtol))
            goto cleanup;
        mag_add(D, D, e1);
    }

    /* times e^c, with the errors D e^|c| / re^k */
    acb_exp(t, c, P->big ? FLINT_MAX(wp, P->bprec) : wp);
    _acb_vec_scalar_mul(res, res, m, t, wp);
    acb_get_mag(e1, t);
    mag_mul(D, D, e1);
    mag_one(rk);
    for (k = 0; k < m; k++)
    {
        mag_div(e1, D, rk);
        acb_add_error_mag(res + k, e1);
        mag_mul_lower(rk, rk, re);
    }

    ok = _acb_vec_is_finite(res, m);

cleanup:
    acb_clear(w); acb_clear(A); acb_clear(c); acb_clear(b1); acb_clear(e);
    acb_clear(t); acb_clear(W); acb_clear(dl); acb_clear(nub); acb_clear(t2);
    fmpzi_clear(ra); fmpzi_clear(rn); fmpzi_clear(rc);
    fmpz_clear(rD);
    _acb_vec_clear(S, m);
    _acb_vec_clear(E, m);
    arb_clear(u);
    mag_clear(err); mag_clear(e1); mag_clear(D); mag_clear(rk);
    return ok;
}

#define SDS_JET_QUAD_MAXPREC 1200

static int
sd_series_jet_impl(acb_ptr res, slong m, const mag_t re, const sd_contour * C, const sd_problem * P,
    const acb_t alpha, const acb_t nu, slong prec, int quad);

/* The jets, as the values (_sd_series): two pieces joined at a saddle
   near a turning point (Y of real order nu > z) merged where they fail
   as they are, beyond the depth of the lower saddle, where the Gaussian
   series at the higher one cannot reach the tolerance and the piece from
   the lower one has no saddle inside (Y_786432(780544), len 2, at 8000
   bits: 45 s by the DFT of the values) */
int
_sd_series_jet(acb_ptr res, slong m, const mag_t re, const sd_contour * C, const sd_problem * P,
    const acb_t alpha, const acb_t nu, slong prec, int quad)
{
    sd_contour C2;
    cd * buf = NULL;
    int ok, mi, pass, turning, noquad;

    ok = sd_series_jet_impl(res, m, re, C, P, alpha, nu, prec, quad);
    if (ok > 0 || !P->sym || m <= 0)
        return ok;

    /* (-1 if every attempt failed only for a piece that needs the
       quadrature where it is not allowed) */
    noquad = (ok < 0);
    turning = _sd_turning_ok(P, prec);
    mi = sds_merge_turning(&C2, &buf, C, P, prec, turning);
    ok = 0;
    for (pass = turning ? 2 : 1; pass >= 1 && mi >= 0 && ok <= 0; pass = (pass == 2) ? 3 : (pass == 3) ? 1 : 0)
    {
        C2.piece[mi].pair = pass;
        ok = sd_series_jet_impl(res, m, re, &C2, P, alpha, nu, prec, quad);
        noquad = noquad && (ok < 0);
    }
    flint_free(buf);
    return (ok > 0) ? ok : (noquad ? -1 : 0);
}

static int
sd_series_jet_impl(acb_ptr res, slong m, const mag_t re, const sd_contour * C, const sd_problem * P,
    const acb_t alpha, const acb_t nu, slong prec, int quad)
{
    sds_plan pl[SD_MAXPIECES];
    acb_ptr sum, gsum, t, q;
    acb_t nub, s;
    mag_t err, rk;
    double mag = 0.0;
    slong wp, k;
    int i, pass, ok = 1, nsel = 0, nselq = 0, nselb = 0, rat;
    char sel[SD_MAXPIECES], selq[SD_MAXPIECES], selb[SD_MAXPIECES];

    if (m <= 0)
        return 1;
    /* (the quadrature in acb arithmetic only at moderate precision:
       above about a thousand bits it costs more than the DFT of the
       values, which take other routes there; Gamma(100.25, 300.75),
       len 4: 5 against 12 ms at 1024 bits, 50 against 27 ms at 2048,
       190 against 95 ms at 4096; Y_100000(100) at 33220 bits: 476 s
       against 10 s by the 0F1 series) */
    if (prec > SDS_JET_QUAD_MAXPREC)
        quad = 0;
    if (C->npieces == 0 || (P->sym && P->has_start) || !acb_is_exact(alpha) || !acb_is_exact(nu)
        || !mag_is_finite(re) || mag_is_zero(re))
        return 0;

    for (i = 0; i < C->npieces; i++)
    {
        pl[i].cub = NULL;
        pl[i].start = 0;
        pl[i].quad = 0;
        pl[i].jadl = mag_get_d(re);
    }

    for (i = 0; i < C->npieces; i++)
    {
        const sd_piece * pc = C->piece + i;
        int mid = sds_mid(P, pc);
        cd wm;
        if (i == 0 && P->has_start)
            wm = P->start;
        else if (mid < 0)
            continue;
        else
            wm = pc->pts[mid];
        mag = fmax(mag, P->aal * exp(fabs(wm.re)) * 2.0
            + P->anu * cd_abs(wm) + cd_abs(pc->c) + 2.0);
    }
    if (!(mag >= 1.0 && mag < 1e300))
    {
        ok = 0;
        goto cleanup;
    }
    wp = prec + 16 + (slong) log2(mag) + 2 * FLINT_BIT_COUNT(m);
    if (C->big)
        wp = prec + 16 + (P->bprec - SD_BOUND_PREC + 50);

    /* (for parameters of few bits at high precision, the rational points
       with binary splitting, as for the values) */
    rat = !P->sym ? 0 : (sdl_rational_choice(alpha, nu, prec, 1) | (sdl_rational_choice(alpha, nu, prec, 0) << 2));
    /* (the piece from a starting point by sds_piece_jet_start, or else
       by the quadrature in series arithmetic, as the pieces without a
       saddle) */
    for (pass = 0; pass < 2 && ok; pass++)
        for (i = 0; i < C->npieces && ok; i++)
        {
            if (i == 0 && P->has_start)
            {
                if (pass == 0 && (!sds_prepare_start(pl + i, P, C->piece + i, C->logL[0], prec, wp, HUGE_VAL)
                                    || pl[i].K <= 0))
                {
                    pl[i].start = 0;
                    pl[i].quad = 1;
                    pl[i].K = 0;
                }
                continue;
            }
            /* (a piece for which no series applies: by the quadrature,
               as for the values) */
            if ((pass == 0 || pl[i].K < 0) && !pl[i].quad
                && !sds_prepare(pl + i, P, C->piece + i, C->logL[0], prec, wp, pass, HUGE_VAL, rat, 1))
            {
                pl[i].quad = 1;
                pl[i].K = 0;
            }
        }
    /* (pieces which need the quadrature where that is not allowed: only
       bounded, below, as the pieces below the tolerance, if the bound at
       low precision is far below the rest: the piece of Y_nu(z) of real
       nu ~ 2^100 >> z ~ 2^60 from the lower saddle, where the planned
       tolerance was not met, sent the jet at 33220 bits to the DFT, over
       two minutes) */
    nselb = 0;
    for (i = 0; i < C->npieces && ok; i++)
    {
        selb[i] = 0;
        if (pl[i].K < 0)
            ok = 0;
        else if (pl[i].quad && !quad)
        {
            selb[i] = 1;
            nselb++;
            pl[i].quad = 0;
            pl[i].K = -2;
        }
    }
    /* (and not at all, before the series, if such a piece reaches up to
       within the precision of the pieces by the series, by its top:
       J_1000.25(1164 + 60i) at 128 bits, len 2, 3.2 ms for the series
       of the other piece, for nothing) */
    if (ok && nselb > 0 && !C->big)
    {
        double tb = -HUGE_VAL, ts = -HUGE_VAL;
        for (i = 0; i < C->npieces; i++)
        {
            if (selb[i])
                tb = fmax(tb, C->piece[i].top);
            else if (pl[i].K > 0)
                ts = fmax(ts, C->piece[i].top);
        }
        if (tb > ts - (prec + 10) * SD_LN2 + 8.0)
            ok = -1;
    }
    if (ok <= 0)
        goto cleanup;

    sum = _acb_vec_init(m);
    gsum = _acb_vec_init(m);
    t = _acb_vec_init(m);
    q = _acb_vec_init(m);
    acb_init(nub); acb_init(s);
    mag_init(err); mag_init(rk);

    for (i = 0; i < C->npieces && ok; i++)
    {
        const sd_piece * pc = C->piece + i;

        selq[i] = pl[i].quad;
        nselq += selq[i];
        sel[i] = (pl[i].K == 0 && !pl[i].quad);
        nsel += sel[i];
        if (sel[i] || selq[i] || selb[i])
            continue;

        ok = sds_piece_jet(t, m, re, pl + i, P, pc, alpha, nu,
            wp - (prec - pl[i].prec) + 2 * FLINT_BIT_COUNT(pl[i].K));
        if (pc->sign < 0)
            _acb_vec_neg(t, t, m);
        if (pc->geom)
            _acb_vec_add(gsum, gsum, t, m, wp);
        else
            _acb_vec_add(sum, sum, t, m, wp);
    }

    /* the pieces with the factor 1 / (1 - q), q = exp(-+2 pi i (nu + e)) */
    if (ok && !_acb_vec_is_zero(gsum, m))
    {
        acb_const_pi(s, wp);
        acb_mul_onei(s, s);
        acb_mul_si(s, s, (P->lin_dir.im > 0.0) ? -2 : 2, wp);
        acb_mul(q, s, nu, wp);
        acb_exp(q, q, wp);
        {
            mag_t qm;
            mag_init(qm);
            acb_get_mag(qm, q);
            ok = mag_cmp_2exp_si(qm, 0) < 0;
            mag_clear(qm);
        }
        /* q = q_0 e^(s e) */
        for (k = 1; k < m; k++)
        {
            acb_mul(q + k, q + k - 1, s, wp);
            acb_div_ui(q + k, q + k, k, wp);
        }
        _acb_vec_neg(q, q, m);
        acb_add_ui(q, q, 1, wp);
        _acb_poly_inv_series(t, q, m, m, wp);
        _acb_poly_mullow(q, gsum, m, t, m, m, wp);
        _acb_vec_add(sum, sum, q, m, wp);
    }

    /* the pieces below the tolerance: bounded by the quadrature for nu
       in the disk */
    /* the pieces without a saddle: by the quadrature in series arithmetic */
    if (ok && nselq > 0)
    {
        ok = _sd_integrate_pieces_jet(t, m, re, C, P, alpha, P->sym, nu,
            P->has_start ? P->xstart : NULL, prec, selq);
        if (ok)
            _acb_vec_add(sum, sum, t, m, wp);
    }

    if (ok && nsel > 0)
    {
        acb_set(nub, nu);
        mag_add(arb_radref(acb_realref(nub)), arb_radref(acb_realref(nub)), re);
        mag_add(arb_radref(acb_imagref(nub)), arb_radref(acb_imagref(nub)), re);
        ok = _sd_integrate_pieces_bound(s, C, P, alpha, P->sym, nub, P->has_start ? P->xstart : NULL, prec, sel);
        if (ok)
        {
            acb_get_mag(err, s);
            mag_one(rk);
            for (k = 0; k < m; k++)
            {
                mag_t e1;
                mag_init(e1);
                mag_div(e1, err, rk);
                acb_add_error_mag(sum + k, e1);
                mag_mul_lower(rk, rk, re);
                mag_clear(e1);
            }
        }
    }

    /* the bounded pieces: by the quadrature at low precision with nu in
       the disk, accepted if 2^-(prec + 10) below the rest */
    if (ok && nselb > 0)
    {
        slong bp = 64;
        acb_set(nub, nu);
        mag_add(arb_radref(acb_realref(nub)), arb_radref(acb_realref(nub)), re);
        mag_add(arb_radref(acb_imagref(nub)), arb_radref(acb_imagref(nub)), re);
        ok = _sd_integrate_pieces(s, C, P, alpha, P->sym, nub, P->has_start ? P->xstart : NULL, bp, selb);
        if (ok)
        {
            mag_t lo;
            mag_init(lo);
            acb_get_mag(err, s);
            acb_get_mag_lower(lo, sum);
            mag_mul_2exp_si(lo, lo, -(prec + 10));
            ok = mag_is_finite(err) && mag_cmp(err, lo) <= 0;
            mag_clear(lo);
        }
        if (ok)
        {
            mag_one(rk);
            for (k = 0; k < m; k++)
            {
                mag_t e1;
                mag_init(e1);
                mag_div(e1, err, rk);
                acb_add_error_mag(sum + k, e1);
                mag_mul_lower(rk, rk, re);
                mag_clear(e1);
            }
        }
    }

    if (ok)
    {
        _acb_vec_set(res, sum, m);
        ok = _acb_vec_is_finite(res, m);
    }

    _acb_vec_clear(sum, m);
    _acb_vec_clear(gsum, m);
    _acb_vec_clear(t, m);
    _acb_vec_clear(q, m);
    acb_clear(nub); acb_clear(s);
    mag_clear(err); mag_clear(rk);

cleanup:
    for (i = 0; i < C->npieces; i++)
    {
        if (pl[i].cub != NULL)
        {
            _sd_cubic_clear(pl[i].cub);
            flint_free(pl[i].cub);
        }
    }
    return ok;
}
