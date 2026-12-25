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
    The saddle-point series with a cubic kernel, for saddles close to a
    turning point (where two saddles coalesce and the Gaussian kernel of
    sd_series.c degenerates).

    At a simple saddle w_s of the symmetric kernel, with A = phi''(w_s)
    and s = tanh(u/2), u = w - w_s (sd_series.c),

        e^(phi(w) - phi(w_s)) dw = 2 e^(q(s)) rho(s) ds,
        q(s) = 2 A s^2 + c s^3,   c = 4 nu / 3,
        log rho = 2 A s^4 / (1 - s^2) + nu (2s/(1 - s^2) - 2 atanh s - 4 s^3 / 3)
                  - log(1 - s^2),

    that is, the cubic term of the exponent is kept in the kernel
    instead of in rho.  Then |log rho| <= 2 |A| r^4 / (1 - r^2)
    + 2 |nu| r^5 / (1 - r^2) - log(1 - r^2) on |s| = r (the coefficients
    of nu (...) are 2 - 2/(2m+1) < 2 at s^(2m+1), m >= 2), without the
    term |nu| r^3 which limits the Gaussian series near turning points,
    and from (1 - s^2)^2 rho' = (2s + (8A - 2) s^3 + 8 nu s^4 - 4A s^5
    - 4 nu s^6) rho,

        (k + 1) rho_(k+1) = 2k rho_(k-1) + (1 - k + 8A) rho_(k-3) + 8 nu rho_(k-4)
                            - 4A rho_(k-5) - 4 nu rho_(k-6),   rho_0 = 1.

    The moments M_k = int s^k e^(q(s)) ds along a path of q from one of
    the three valleys of c s^3 to another satisfy (integration by parts)

        3c M_(k+2) = -(k M_(k-1) + 4A M_(k+1)),

    and with s = t (3c)^(-1/3) - h, h = 2A / (3c), q = q_c + t^3/3 - X t,
    q_c = (4A/3) h^2, X = 4 A^2 / (3c)^(4/3), M_0 and M_1 are Airy
    functions: over the contour C_j from the valley arg t = -pi/3 + 2 pi j/3
    to the valley arg t = pi/3 + 2 pi j/3,

        int e^(t^3/3 - X t) dt = 2 pi i w^j Ai(w^j X),
        int t e^(t^3/3 - X t) dt = -2 pi i w^(2j) Ai'(w^j X),   w = e^(2 pi i / 3).

    The integral over the piece is e^(phi(w_s)) 2 (sum_(k<K) rho_k M_k
    + E), with the error bounded along the polygonal path Gamma in s
    which the moments use: the steepest descent paths of q from the
    saddle s = 0, traced in double precision from the two descent
    directions of the Gaussian term, up to points deep in the valleys,
    and then rays in the exact valley directions.  With the part
    Gamma_V of Gamma from W_- to W_+ (the points at |s| = V) and V < r < 1,

        E1 = |int_(Gamma_V) (rho - rho_(<K)) e^q ds|
           <= M r^-K / (1 - V/r) int_(Gamma_V) |s|^K |e^q| |ds|,
        E3 = |sum_(k<K) rho_k int_(Gamma - Gamma_V) s^k e^q ds|
           <= M K int_(Gamma - Gamma_V) (1 + (|s|/r)^K) |e^q| |ds|,

    by Cauchy (|rho_k| <= M r^-k); the integrals of the sizes are bounded
    segment by segment (see "Bounds along the path" below).  The rest of
    the contour of the piece, from W_- and W_+ in the w-plane to the
    polygon, is bounded by the caller (sd_series.c) as for the Gaussian
    series.  Along Gamma the integrand |s|^K |e^q| has no cancellation
    (|s|^K is measured from the saddle, unlike an expansion at the
    turning point itself, whose bound loses about e^(|X|^(3/2)) in the
    oscillatory region).

    The plan, in double precision: the two paths (with steps that keep
    the curvature terms of the segment bounds small for the expected K,
    so that some tens of vertices suffice), then the least K (to within
    1/32) for which the bound reaches the tolerance, by regula falsi from
    an estimate, each trial with the best r near the stationary point of
    log M - K log r and the best end vertices of Gamma_V; then the bits
    lost in the sum, estimated by an emulation of the ball arithmetic
    (_sd_cubic_loss).  The series converges at about (1/3) log2(|c| r^3 / K)
    bits per term, which with |z| ~ 20 prec gives K ~ prec to 1.8 prec,
    and the sum loses from some tens of bits close to the turning point
    to about prec where the Gaussian series takes over; it is cheaper
    than the quadrature from about 500 bits (at 1000 bits by up to 4
    times, at 2000-4000 bits by 3 to 15 times).

    At the turning point itself.  For exact rational alpha and nu the
    saddles are irrational close to a turning point (A = sqrt(nu^2 -
    4 alpha^2)), but the turning point w_0 = pi i k of the symmetric
    kernel (phi''(w_0) = 0) is not: there A = 0, the coefficient of
    sinh u - u is a + b = nu + dl with dl = phi'(w_0) = (-1)^k 2 alpha
    - nu, and with the same kernel 2 A s^2 + c s^3 (A = 0, c = 4 nu / 3)
    rho gains the factor e^(2 dl s / (1 - s^2)):

        log rho = ... + 2 dl s / (1 - s^2),   |.| <= 2 |dl| r / (1 - r^2),
        (k + 1) rho_(k+1) = ... + 2 dl (rho_k + rho_(k-2)),

    all with rational coefficients, so that the sum runs by binary
    splitting as at the turning point (sdc_sum_turning_bs), with the
    same moments.  The paths are then rays from s = 0 in the valleys of
    c s^3; the sum cancels where the result is smaller than the first
    term (by e^(Re phi(w_s) - Re phi(w_0)) for the lower of two real
    saddles), which the caller adds to the loss.  The factor e^(2 |dl| r)
    in M limits this to |dl| of up to about 100 |nu|^(1/3) (within a
    few hundred widths of the turning point), which is the band where
    the series at the saddles is expensive (sd_series.c chooses).
*/

#include <math.h>
#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/sd.h"
#include "fmpz_mat.h"
#include "fmpq.h"

#define SDC_MAXPTS 4000
/* the steps of the tracing: SDC_HF times the scale L of the kernel plus
   the smaller of SDC_HG and sqrt(SDC_KCURV / K) times |s| */
#define SDC_HF 0.3
#define SDC_HG 0.1
#define SDC_KCURV 4.0

/* q and q' in double precision */
static cd
sdc_q(cd A, cd c, cd s)
{
    cd s2 = cd_mul(s, s);
    return cd_add(cd_scale(cd_mul(A, s2), 2.0), cd_mul(c, cd_mul(s2, s)));
}

static cd
sdc_dq(cd A, cd c, cd s)
{
    return cd_add(cd_scale(cd_mul(A, s), 4.0), cd_scale(cd_mul(c, cd_mul(s, s)), 3.0));
}

/* the valley index m (arg t = pi/3 + 2 pi m / 3, t ~ (3c)^(1/3) s) of
   the direction of s, or -1 if s is not within pi/6 of one */
static int
sdc_valley_index(cd c, cd s)
{
    double argcr = cd_arg(cd_scale(c, 3.0)) / 3.0, a, dm;
    int m;

    a = cd_arg(s) + argcr;
    m = (int) floor((a - SD_PI / 3.0) / (2.0 * SD_PI / 3.0) + 0.5);
    dm = a - (SD_PI / 3.0 + 2.0 * SD_PI * m / 3.0);
    if (!(fabs(dm) < SD_PI / 6.0))
        return -1;
    return ((m % 3) + 3) % 3;
}

/* Continues the steepest descent path of q in pts[0..n-1] (with Re q in
   re) from its last vertex, starting with a short step in the direction
   dir, until Re q < -depth with the cubic term dominant.  With stop !=
   NULL, the path is cut instead at its vertex closest to *stop, if that
   is within half of |*stop| (else failure).  Returns the new length, or
   0 on failure. */
static int
sdc_descend(cd * pts, double * re, int n, cd A, cd c, cd dir, double L, double beta,
    double depth, const cd * stop)
{
    cd s = pts[n - 1], g, g1, s1;
    double h, ac = cd_abs(c), aA = cd_abs(A), dbest = HUGE_VAL;
    int ibest = -1;

    if (n >= SDC_MAXPTS - 1)
        return 0;
    s = cd_add(s, cd_scale(dir, 1e-3 * L));
    pts[n] = s;
    re[n++] = sdc_q(A, c, s).re;

    while (n < SDC_MAXPTS - 1)
    {
        h = SDC_HF * L + beta * cd_abs(s);
        if (stop != NULL)
        {
            double d = cd_abs(cd_sub(s, *stop));
            if (d < dbest)
            {
                dbest = d;
                ibest = n - 1;
            }
            else if (d > dbest + 2.0 * h)
                break;
        }
        /* (Heun's method on ds/dt = -conj(q') / |q'|) */
        g = sdc_dq(A, c, s);
        if (cd_abs(g) == 0.0)
            return 0;
        g = cd_scale(cd_conj(g), -1.0 / cd_abs(g));
        s1 = cd_add(s, cd_scale(g, h));
        g1 = sdc_dq(A, c, s1);
        if (cd_abs(g1) == 0.0)
            return 0;
        g1 = cd_scale(cd_conj(g1), -1.0 / cd_abs(g1));
        s = cd_add(s, cd_scale(cd_add(g, g1), 0.5 * h));
        pts[n] = s;
        re[n++] = sdc_q(A, c, s).re;

        if (re[n - 1] < -depth && ac * cd_abs(s) > 8.0 * aA + 1e-300)
        {
            if (stop == NULL)
                return n;
            break;
        }
        if (!(re[n - 1] < 1e100) || cd_abs(s) > 1e6 * L)
            return 0;
    }
    if (stop == NULL || ibest < 0 || !(dbest <= 0.5 * cd_abs(*stop)))
        return 0;
    /* (cut at the closest vertex, then to the point itself) */
    n = ibest + 1;
    pts[n] = *stop;
    re[n++] = sdc_q(A, c, *stop).re;
    return n;
}

/* Traces the steepest descent path of q from s = 0 in the initial
   direction dir, until Re q < -depth with the cubic term dominant (or
   failure); then sets the exact valley direction of the final ray.

   With target != NULL (a pair of close saddles: the piece goes from
   the saddle s = 0 to the valley of c s^3 in the direction *target),
   dir is not used: the path starts in one of the two descent directions
   of the Gaussian term, and if neither leads to that valley, it goes
   along the descent path to the other saddle s2 = -4A/(3c) of q (which
   from the higher saddle, as chosen by the caller, is lower) and from
   there along one of its descent directions (q''(s2) = -4A). */
static int
sdc_trace(sdc_plan * pl, int side, cd dir, double depth, double Kest, const cd * target, int pair)
{
    cd A = pl->A, c = pl->c;
    double L, ac = cd_abs(c), aA = cd_abs(A), argcr, beta;
    int n = 0, m;
    cd * pts = pl->path[side];
    double * re = pl->re[side];

    /* the scale of the kernel */
    L = fmin((aA > 0.0) ? 1.0 / sqrt(4.0 * aA) : HUGE_VAL, (ac > 0.0) ? pow(ac, -1.0 / 3.0) : HUGE_VAL);
    if (!(L > 0.0) || !(L < 1e100))
        return 0;

    /* the step: a fraction of L, plus a fraction beta of |s| for which
       the curvature term K beta^2 / 8 of the segment bounds stays small */
    beta = fmin(SDC_HG, sqrt(SDC_KCURV / fmax(Kest, 1.0)));

    pts[n] = cd_make(0.0, 0.0);
    re[n++] = 0.0;

    if (target == NULL)
    {
        n = sdc_descend(pts, re, n, A, c, dir, L, beta, depth, NULL);
        if (n == 0)
            return 0;
        m = sdc_valley_index(c, pts[n - 1]);
    }
    else
    {
        int mt = sdc_valley_index(c, *target), via, j, k, nvia = (pair == 2) ? 1 : 2;
        cd g, s2, g2;

        if (mt < 0 || !(aA > 0.0))
            return 0;
        /* A s^2 < 0 along g, A d^2 > 0 along g2 */
        g = cd_expi(0.5 * (SD_PI - cd_arg(A)));
        g2 = cd_expi(-0.5 * cd_arg(A));
        s2 = cd_scale(cd_div(A, c), -4.0 / 3.0);
        m = -1;
        /* (only from the higher saddle: Re q(s2) < 0) */
        if (!(sdc_q(A, c, s2).re < 0.0))
            nvia = 1;
        for (via = 0; via < nvia && m != mt; via++)
        {
            for (j = 0; j < 2 && m != mt; j++)
            {
                cd d = j ? cd_neg(g) : g;

                n = sdc_descend(pts, re, 1, A, c, d, L, beta, depth, via ? &s2 : NULL);
                if (n == 0)
                    continue;
                if (!via)
                {
                    m = sdc_valley_index(c, pts[n - 1]);
                    continue;
                }
                for (k = 0; k < 2 && m != mt; k++)
                {
                    int n2 = sdc_descend(pts, re, n, A, c, k ? cd_neg(g2) : g2, L, beta, depth, NULL);
                    if (n2 != 0)
                    {
                        m = sdc_valley_index(c, pts[n2 - 1]);
                        if (m == mt)
                            n = n2;
                    }
                }
            }
        }
        if (m != mt)
            return 0;
    }

    if (m < 0)
        return 0;
    argcr = cd_arg(cd_scale(c, 3.0)) / 3.0;
    pl->valley[side] = m;
    pl->dir[side] = cd_expi(SD_PI / 3.0 + 2.0 * SD_PI * m / 3.0 - argcr);
    pl->npath[side] = n;
    return 1;
}

/* Bounds along the path ****************************************************

   On a segment [s0, s1] of length l, with f(t) = k log|s0 + t (s1 - s0)|
   + Re q(s0 + t (s1 - s0)) for 0 <= t <= 1,

       |f''| <= k l^2 / m^2 + l^2 (4 |A| + 6 |c| max(|s0|, |s1|))

   with m the distance of the segment from 0 ((log|s|)'' along a line is
   at most |s'|^2 / |s|^2 in absolute value, and q'' = 4A + 6cs).  So f
   lies below its chord plus 1/8 of this, and

       int |s|^k |e^q| |ds| <= l e^C (e^f1 - e^f0) / (f1 - f0)
                            <= l e^(C + max(f0, f1)) min(1, 1 / |f1 - f0|);

   also with |s|^k <= max(|s0|, |s1|)^k and the chord of Re q alone (for
   m = 0).  This is tight on segments over which the integrand changes
   by many orders of magnitude, so that the path needs few vertices.
   The plan (in double precision) and the rigorous bound use the same
   formula, the latter with upper bounds for Re q and log|s| at the
   vertices (from the rounding errors of the evaluation in double
   precision and the radii of A and c), upper bounds for the segment
   data, and a relative slack for the rounding of the formula. */

#define SDC_SEG 4      /* llen, lmx, cq, cl per segment */

/* the data of the segment [s0, s1]: the log of its length, log max|s|,
   the curvature terms l^2 (4|A| + 6|c| max|s|) / 8 and l^2 / (8 m^2)
   (HUGE_VAL for m = 0); with rig, from above */
static void
sdc_segdata(double * g, cd s0, cd s1, double aA, double ac, int rig)
{
    cd d = cd_sub(s1, s0);
    double len, a0, a1, mx, m, cr, e, dot0, dot1, n01, f = rig ? 1e-14 : 0.0;

    len = cd_abs(d) * (1.0 + f);
    a0 = cd_abs(s0);
    a1 = cd_abs(s1);
    mx = fmax(a0, a1) * (1.0 + f);

    /* the distance from 0: at least the distance from the line
       |s1 x s0| / |s1 - s0|, and the nearer end if the foot of the
       perpendicular is outside the segment */
    cr = fabs(s1.re * s0.im - s1.im * s0.re);
    e = 4.5e-16 * (fabs(s1.re * s0.im) + fabs(s1.im * s0.re));
    m = (len > 0.0) ? fmax(cr - e, 0.0) / len : 0.0;
    n01 = s0.re * s1.re + s0.im * s1.im;
    e = 1e-15 * (fabs(s0.re * s1.re) + fabs(s0.im * s1.im) + a0 * a0 + a1 * a1);
    dot0 = n01 - (s0.re * s0.re + s0.im * s0.im);   /* (s1 - s0) . s0 */
    dot1 = (s1.re * s1.re + s1.im * s1.im) - n01;   /* (s1 - s0) . s1 */
    if (dot0 > e || dot1 < -e)
        m = fmax(m, fmin(a0, a1) * (1.0 - 1e-15));
    m *= (1.0 - f);

    g[0] = log(len);
    g[1] = (mx > 0.0) ? log(mx) : -HUGE_VAL;
    g[2] = len * len * (4.0 * aA + 6.0 * ac * mx) / 8.0;
    g[3] = (m > 0.0) ? len * len / (8.0 * m * m) : HUGE_VAL;
    if (rig)
    {
        g[0] += f * (1.0 + fabs(g[0]));
        if (g[1] > -HUGE_VAL)
            g[1] += f * (1.0 + fabs(g[1]));
        g[2] *= (1.0 + 10 * f);
        g[3] *= (1.0 + 10 * f);
    }
}

/* the log of the bound for int |s|^k |e^q| |ds| over a segment, from its
   data g and the values q0, q1 of Re q and l0, l1 of log|s| at the ends
   (with a relative slack for the rounding) */
static double
sdc_seg_logb(const double * g, double q0, double q1, double l0, double l1, double k)
{
    double b, b2, F0, F1, sabs;

    b = g[0] + g[2] + fmax(q0, q1) - log(fmax(1.0, fabs(q0 - q1)));
    sabs = 1.0 + fabs(g[0]) + g[2] + fabs(q0) + fabs(q1);
    if (k > 0.0)
    {
        b += k * g[1];
        sabs += k * fabs(g[1]);
        if (g[3] < HUGE_VAL && l0 > -HUGE_VAL && l1 > -HUGE_VAL)
        {
            F0 = q0 + k * l0;
            F1 = q1 + k * l1;
            b2 = g[0] + g[2] + k * g[3] + fmax(F0, F1) - log(fmax(1.0, fabs(F0 - F1)));
            if (b2 < b)
            {
                b = b2;
                sabs += k * g[3] + k * (fabs(l0) + fabs(l1));
            }
        }
    }
    return b + 1e-12 * sabs;
}

/* C = max over t >= 0 of a1 t + a2 t^2 - (|c|/2) t^3 (from above), with
   a1 t <= (2/3) a1 sqrt(4 a1 / (3|c|)) + (|c|/4) t^3 and
   a2 t^2 <= (4/27) a2^3 / (|c|/4)^2 + (|c|/4) t^3 */
static double
sdc_ray_C(double a1, double a2, double ac)
{
    a1 = fmax(a1, 0.0);
    a2 = fmax(a2, 0.0);
    return (2.0 / 3.0) * a1 * sqrt(4.0 * a1 / (3.0 * ac)) + (64.0 / 27.0) * a2 * a2 * a2 / (ac * ac);
}

/* the log of a bound for the integral of |s|^k |e^q| over the final ray
   s_e + t d (double version of sdc_ray_bound below): the smaller of
   (|s_e| + t)^k <= 2^k (|s_e|^k + t^k) and (|s_e| + t)^k <= |s_e|^k e^(k t / |s_e|) */
static double
sdc_ray_log(cd A, cd c, cd se, cd d, double k)
{
    double a1, a2, ac = cd_abs(c), ase = cd_abs(se), q0, v1, v2;

    q0 = sdc_q(A, c, se).re;
    a1 = cd_mul(sdc_dq(A, c, se), d).re;
    a2 = cd_mul(cd_add(cd_scale(A, 2.0), cd_scale(cd_mul(c, se), 3.0)), cd_mul(d, d)).re;
    v1 = sdc_ray_C(a1, a2, ac) + k * log(2.0) + _sd_logaddexp(((ase > 0.0) ? k * log(ase) : 0.0)
            + lgamma(1.0 / 3.0) - log(3.0) - log(ac / 2.0) / 3.0,
            lgamma((k + 1.0) / 3.0) - log(3.0) - (k + 1.0) / 3.0 * log(ac / 2.0));
    if (k > 0.0 && ase > 0.0)
    {
        v2 = sdc_ray_C(a1 + k / ase, a2, ac) + k * log(ase)
            + lgamma(1.0 / 3.0) - log(3.0) - log(ac / 2.0) / 3.0;
        v1 = fmin(v1, v2);
    }
    return q0 + v1 + 1e-12 * (1.0 + fabs(q0) + fabs(v1));
}

static double
sdc_logM(double aA, double anu, double adl, double r)
{
    double q = 1.0 - r * r;
    return 2.0 * aA * r * r * r * r / q + 2.0 * anu * r * r * r * r * r / q
        + 2.0 * adl * r / q - log(q);
}

/* the path data for the plan: segments, log|s|, Re q at the vertices,
   the running maximum of |s|, and the log integrals beyond each vertex
   for k = 0 */
static void
sdc_pathdata(sdc_plan * pl)
{
    int side, i, n;
    double aA = cd_abs(pl->A), ac = cd_abs(pl->c), V;

    for (side = 0; side < 2; side++)
    {
        n = pl->npath[side];
        pl->seg[side] = flint_malloc(sizeof(double) * SDC_SEG * n);
        pl->ls[side] = flint_malloc(sizeof(double) * n);
        pl->vmax[side] = flint_malloc(sizeof(double) * n);
        pl->out0[side] = flint_malloc(sizeof(double) * n);
        V = 0.0;
        for (i = 0; i < n; i++)
        {
            double a = cd_abs(pl->path[side][i]);
            pl->ls[side][i] = (a > 0.0) ? log(a) : -HUGE_VAL;
            V = fmax(V, a);
            pl->vmax[side][i] = V;
            if (i + 1 < n)
                sdc_segdata(pl->seg[side] + SDC_SEG * i, pl->path[side][i], pl->path[side][i + 1], aA, ac, 0);
        }
        pl->out0[side][n - 1] = sdc_ray_log(pl->A, pl->c, pl->path[side][n - 1], pl->dir[side], 0.0);
        for (i = n - 2; i >= 0; i--)
            pl->out0[side][i] = _sd_logaddexp(pl->out0[side][i + 1],
                sdc_seg_logb(pl->seg[side] + SDC_SEG * i, pl->re[side][i], pl->re[side][i + 1],
                    pl->ls[side][i], pl->ls[side][i + 1], 0.0));
    }
}

/* The best bound for K: the logs of the inner integrals (|s|^K) up to
   each vertex and of the outer ones (|s|^K) beyond it, then for a few
   values of r the best end vertex of Gamma_V on each side.  The
   contribution of a side, logaddexp(e1(i), e3(i)) with e1 nondecreasing
   and e3 nonincreasing in i, is least next to the crossing, found by
   bisection. */
static double
sdc_bound_K(double * rbest, int * ibest, const sdc_plan * pl, slong K, double Vmax)
{
    double * in[2], * outK[2];
    double best = HUGE_VAL, aA = cd_abs(pl->A), anu = cd_abs(pl->nu), adl = cd_abs(pl->dl);
    double lK = log((double) K);
    int side, i, n, ib[2] = { 0, 0 };

    for (side = 0; side < 2; side++)
    {
        const double * g = pl->seg[side];
        const double * re = pl->re[side];
        const double * ls = pl->ls[side];

        n = pl->npath[side];
        in[side] = flint_malloc(sizeof(double) * n);
        outK[side] = flint_malloc(sizeof(double) * n);
        in[side][0] = -HUGE_VAL;
        for (i = 1; i < n; i++)
            in[side][i] = _sd_logaddexp(in[side][i - 1],
                sdc_seg_logb(g + SDC_SEG * (i - 1), re[i - 1], re[i], ls[i - 1], ls[i], K));
        outK[side][n - 1] = sdc_ray_log(pl->A, pl->c, pl->path[side][n - 1], pl->dir[side], K);
        for (i = n - 2; i >= 0; i--)
            outK[side][i] = _sd_logaddexp(outK[side][i + 1],
                sdc_seg_logb(g + SDC_SEG * i, re[i], re[i + 1], ls[i], ls[i + 1], K));
    }

    /* r near the stationary point of log M - K log r (with the factor
       (1 - r^2)^-2 of the denominators) */
    {
        double r0, f, df, q;
        int it, ir;

        /* (from the smaller of the roots of the dominant terms alone,
           above the root: |nu| can be large, and r small) */
        r0 = 0.5;
        if (aA > 0.0)
            r0 = fmin(r0, pow(K / (8.0 * aA), 0.25));
        if (anu > 0.0)
            r0 = fmin(r0, pow(K / (10.0 * anu), 0.2));
        if (adl > 0.0)
            r0 = fmin(r0, K / (2.0 * adl));
        r0 = fmax(r0, 1e-150);

        for (it = 0; it < 30; it++)
        {
            double r2 = r0 * r0, r3 = r2 * r0, r4 = r2 * r2, r5 = r4 * r0, rn;
            q = 1.0 - r2;
            f = (8.0 * aA * r4 + 10.0 * anu * r5 + 2.0 * adl * r0 * (1.0 + r2)) / (q * q)
                + 2.0 * r2 / q - K;
            df = (32.0 * aA * r3 + 50.0 * anu * r4 + 2.0 * adl * (1.0 + 3.0 * r2)) / (q * q)
                + 4.0 * r0 * (8.0 * aA * r4 + 10.0 * anu * r5 + 2.0 * adl * r0 * (1.0 + r2)) / (q * q * q)
                + 4.0 * r0 / (q * q);
            rn = fmin(fmax(r0 - f / df, 0.5 * r0), 0.995);
            if (fabs(rn - r0) < 1e-6 * r0)
            {
                r0 = rn;
                break;
            }
            r0 = rn;
        }

        for (ir = -2; ir <= 4; ir++)
        {
            double r = r0 * (1.0 + 0.04 * ir), lM, lr, b[2], bmax;
            int jdx[2];

            if (!(r > 0.0 && r < 0.995))
                continue;
            lM = sdc_logM(aA, anu, adl, r);
            lr = log(r);

            for (side = 0; side < 2; side++)
            {
                const double * vm = pl->vmax[side];
                int lo, hi, mid, imax, cand[2], t;
                double Vl = fmin(Vmax, 0.995 * r);

                n = pl->npath[side];
                b[side] = HUGE_VAL;
                jdx[side] = 0;

                /* the last vertex with running max |s| <= Vl */
                if (!(n > 1 && vm[1] <= Vl))
                    continue;
                lo = 1;
                hi = n - 1;
                while (lo < hi)
                {
                    mid = (lo + hi + 1) / 2;
                    if (vm[mid] <= Vl)
                        lo = mid;
                    else
                        hi = mid - 1;
                }
                imax = lo;

#define SDC_E1(i) (lM - log1p(-vm[i] / r) - K * lr + in[side][i])
#define SDC_E3(i) (lM + lK + _sd_logaddexp(pl->out0[side][i], outK[side][i] - K * lr))
                /* the first i in [1, imax] with e1 >= e3 (or imax) */
                lo = 1;
                hi = imax;
                while (lo < hi)
                {
                    mid = (lo + hi) / 2;
                    if (SDC_E1(mid) >= SDC_E3(mid))
                        hi = mid;
                    else
                        lo = mid + 1;
                }
                cand[0] = lo;
                cand[1] = FLINT_MAX(lo - 1, 1);
                for (t = 0; t < 2; t++)
                {
                    double e = _sd_logaddexp(SDC_E1(cand[t]), SDC_E3(cand[t]));
                    if (e < b[side])
                    {
                        b[side] = e;
                        jdx[side] = cand[t];
                    }
                }
#undef SDC_E1
#undef SDC_E3
            }
            /* (log 2 for the factor 2 of the integral) */
            bmax = _sd_logaddexp(b[0], b[1]) + log(2.0);
            if (bmax < best)
            {
                best = bmax;
                *rbest = r;
                ib[0] = jdx[0];
                ib[1] = jdx[1];
            }
        }
    }

    ibest[0] = ib[0];
    ibest[1] = ib[1];

    for (side = 0; side < 2; side++)
    {
        flint_free(in[side]);
        flint_free(outK[side]);
    }
    return best;
}

/* whether the two descent paths of q from the saddle s = 0 lead to the
   valleys of c s^3 in the directions e and e0 (in either order) */
int
_sd_cubic_reaches(cd A, cd nu, cd e, cd e0)
{
    cd c = cd_scale(nu, 4.0 / 3.0), g, * pts;
    double aA = cd_abs(A), ac = cd_abs(c), L, * re;
    int j, n, m[2], m1 = sdc_valley_index(c, e), m0 = sdc_valley_index(c, e0);

    if (!(aA > 0.0) || !(ac > 0.0) || m1 < 0 || m0 < 0)
        return 0;
    L = fmin(1.0 / sqrt(4.0 * aA), pow(ac, -1.0 / 3.0));
    if (!(L > 0.0) || !(L < 1e100))
        return 0;
    pts = flint_malloc(sizeof(cd) * SDC_MAXPTS);
    re = flint_malloc(sizeof(double) * SDC_MAXPTS);
    g = cd_expi(0.5 * (SD_PI - cd_arg(A)));
    for (j = 0; j < 2; j++)
    {
        pts[0] = cd_make(0.0, 0.0);
        re[0] = 0.0;
        n = sdc_descend(pts, re, 1, A, c, j ? cd_neg(g) : g, L, SDC_HG, 40.0, NULL);
        m[j] = (n == 0) ? -1 : sdc_valley_index(c, pts[n - 1]);
    }
    flint_free(pts);
    flint_free(re);
    return (m[0] == m0 && m[1] == m1) || (m[0] == m1 && m[1] == m0);
}

int
_sd_cubic_plan(sdc_plan * pl, cd A, cd nu, cd dl, cd e, cd e0, int pair, double logtol, double Vmax, slong Kmax)
{
    double depth = -logtol + 40.0, b, Kest, tdepth;
    slong K;
    int side, ib[2];

    pl->A = A;
    pl->nu = nu;
    pl->dl = dl;
    pl->turn = 0;
    pl->turn_k = 0;
    pl->turn_h = 0.0;
    pl->c = cd_scale(nu, 4.0 / 3.0);
    pl->K = 0;
    pl->logtol = logtol;
    for (side = 0; side < 2; side++)
    {
        pl->path[side] = NULL;
        pl->re[side] = NULL;
        pl->seg[side] = NULL;
        pl->ls[side] = NULL;
        pl->vmax[side] = NULL;
        pl->out0[side] = NULL;
        pl->npath[side] = 0;
    }

    if (!(cd_abs(pl->c) > 0.0) || !(Kmax > 4))
        return 0;

    /* the expected K, for the steps of the paths: about 2 depth, or more
       where the series converges more slowly than 1/2 per term, at the
       rate (2/15) log(|nu|/K) + 1/6 (see _sd_cubic_K_est) */
    {
        double anu = cd_abs(nu), rate;
        int it;
        Kest = 2.0 * depth;
        for (it = 0; it < 4 && anu > 0.0; it++)
        {
            rate = (2.0 / 15.0) * log(anu / Kest) + 1.0 / 6.0;
            if (!(rate > 0.1))
                break;
            Kest = fmax(2.0 * depth, depth / rate + 10.0);
        }
        Kest = fmin(Kest, (double) Kmax);
    }

    /* (the paths go deeper than the tolerance: the end W of Gamma_V,
       where the bounds for |s|^K inside and the rest outside cross, is
       deeper by up to K log(r / |W|) or so) */
    tdepth = 2.0 * depth;

    for (side = 0; side < 2; side++)
    {
        pl->path[side] = flint_malloc(sizeof(cd) * SDC_MAXPTS);
        pl->re[side] = flint_malloc(sizeof(double) * SDC_MAXPTS);
        /* (from the two descent directions of the Gaussian term, -e
           and e, or the given e0 and e at a degenerate saddle; for a
           pair, to the valleys in the directions e0 and e) */
        if (!sdc_trace(pl, side, side ? e : e0, tdepth, Kest,
                pair ? (side ? &e : &e0) : NULL, pair))
        return 0;
    }
    if (pl->valley[0] == pl->valley[1])
        return 0;
    sdc_pathdata(pl);

    /* the least even K (to a relative resolution of 1/32) for which the
       bound reaches the tolerance: a bracket from an estimate, then
       regula falsi on b(K) - logtol (Illinois variant), which is nearly
       linear in K */
    {
        slong Klo, Khi, Kn;
        double blo, bhi, fl, fh;
        int it, side_last = 0;

        K = FLINT_MIN(Kmax, (slong) (2.4 * (-logtol) + 20.0)) & ~WORD(1);
        K = FLINT_MAX(K, 8);
        b = sdc_bound_K(&pl->r, ib, pl, K, Vmax);
        if (b <= logtol)
        {
            Khi = K; bhi = b;
            Klo = K;
            blo = b;
            for (it = 0; it < 20 && Klo > 8; it++)
            {
                Klo = FLINT_MAX(8, (3 * Klo / 4) & ~WORD(1));
                blo = sdc_bound_K(&pl->r, ib, pl, Klo, Vmax);
                if (blo > logtol)
                    break;
                Khi = Klo; bhi = blo;
            }
            if (blo <= logtol)
            {
                Khi = Klo;
                Klo = 0;
            }
        }
        else
        {
            /* (the bound has a minimum in K, beyond which it grows: for
               large |nu|, the least K is far below the estimate above; go
               down as long as the bound decreases) */
            slong Kd = K;
            double bd = b, bn;
            int found = 0;

            for (it = 0; it < 30 && Kd > 8; it++)
            {
                slong Kn2 = FLINT_MAX(8, (3 * Kd / 4) & ~WORD(1));
                bn = sdc_bound_K(&pl->r, ib, pl, Kn2, Vmax);
                if (bn <= logtol)
                {
                    /* Kn2 succeeds; the least K is below it */
                    Khi = Kn2; bhi = bn;
                    Klo = Kn2; blo = bn;
                    for (it = 0; it < 20 && Klo > 8; it++)
                    {
                        Klo = FLINT_MAX(8, (3 * Klo / 4) & ~WORD(1));
                        blo = sdc_bound_K(&pl->r, ib, pl, Klo, Vmax);
                        if (blo > logtol)
                            break;
                        Khi = Klo; bhi = blo;
                    }
                    if (blo <= logtol)
                    {
                        Khi = Klo;
                        Klo = 0;
                    }
                    found = 1;
                    break;
                }
                if (!(bn < bd))
                    break;
                Kd = Kn2;
                bd = bn;
            }

            if (found)
                goto bracketed;

            Klo = K; blo = b;
            Khi = K;
            bhi = b;
            for (it = 0; it < 20; it++)
            {
                if (Khi >= Kmax)
                return 0;
                Khi = FLINT_MIN(Kmax, (4 * Khi / 3 + 2) & ~WORD(1));
                bhi = sdc_bound_K(&pl->r, ib, pl, Khi, Vmax);
                if (bhi <= logtol)
                    break;
                Klo = Khi; blo = bhi;
            }
            if (!(bhi <= logtol))
            return 0;
        }

bracketed:
        /* Klo fails (or 0), Khi succeeds */
        fl = blo - logtol;
        fh = bhi - logtol;
        for (it = 0; it < 30 && Klo > 0 && Khi - Klo > FLINT_MAX(2, Khi / 32); it++)
        {
            double t = (fl / (fl - fh));
            Kn = (slong) (Klo + t * (Khi - Klo));
            Kn &= ~WORD(1);
            /* (keep inside the bracket, away from the ends) */
            Kn = FLINT_MAX(Kn, Klo + FLINT_MAX(2, (Khi - Klo) / 16));
            Kn = FLINT_MIN(Kn, Khi - FLINT_MAX(2, (Khi - Klo) / 16));
            Kn &= ~WORD(1);
            if (Kn <= Klo || Kn >= Khi)
                break;
            b = sdc_bound_K(&pl->r, ib, pl, Kn, Vmax);
            if (b <= logtol)
            {
                Khi = Kn;
                fh = b - logtol;
                if (side_last == 1)
                    fl *= 0.5;
                side_last = 1;
            }
            else
            {
                Klo = Kn;
                fl = b - logtol;
                if (side_last == -1)
                    fh *= 0.5;
                side_last = -1;
            }
        }
        K = Khi;
    }
    b = sdc_bound_K(&pl->r, ib, pl, K, Vmax);
    if (!(b <= logtol))
    return 0;

    pl->K = K;
    pl->iW[0] = ib[0];
    pl->iW[1] = ib[1];
    pl->sW[0] = pl->path[0][ib[0]];
    pl->sW[1] = pl->path[1][ib[1]];
    pl->V = fmax(pl->vmax[0][ib[0]], pl->vmax[1][ib[1]]);
    return 1;
}

void
_sd_cubic_clear(sdc_plan * pl)
{
    int side;
    for (side = 0; side < 2; side++)
    {
        flint_free(pl->path[side]);
        flint_free(pl->re[side]);
        flint_free(pl->seg[side]);
        flint_free(pl->ls[side]);
        flint_free(pl->vmax[side]);
        flint_free(pl->out0[side]);
        pl->path[side] = NULL;
        pl->re[side] = NULL;
        pl->seg[side] = NULL;
        pl->ls[side] = NULL;
        pl->vmax[side] = NULL;
        pl->out0[side] = NULL;
    }
}

/* rigorous parts **********************************************************/

/* res = e^x from above (inf for a NaN, which the double arithmetic of
   the bounds may produce from inf - inf) */
static void
sdc_mag_exp_d(mag_t res, double x)
{
    mag_t t;
    if (x != x)
    {
        mag_inf(res);
        return;
    }
    mag_init(t);
    if (x >= 0.0)
    {
        mag_set_d(t, x);
        mag_exp(res, t);
    }
    else
    {
        mag_set_d_lower(t, -x);
        mag_expinv(res, t);
    }
    mag_clear(t);
}

/* res = the bound for the integral of |s|^k |e^q| over the final ray
   s_e + t d, t >= 0, where Re q(s_e + t d) = Re q(s_e) + a1 t + a2 t^2
   - |c|_eff t^3 exactly with |c|_eff = -Re(c d^3) > 0 (d is a rounded
   valley direction): with C as in sdc_ray_C (in terms of |c|_eff), the
   smaller of
       2^k (|s_e|^k G(0) + G(k)),   (|s_e| + t)^k <= 2^k (|s_e|^k + t^k),
       |s_e|^k e^(C') G(0),         (|s_e| + t)^k <= |s_e|^k e^(k t / |s_e|),
   times e^(Re q(s_e) + C), with G(j) = int t^j e^(-(|c|_eff/2) t^3) dt
   = Gamma((j+1)/3) / (3 (|c|_eff/2)^((j+1)/3)) and C' the C of a1 + k/|s_e|
   (in place of e^C; a1 + k/|s_e| is clamped at 0, not a1). */
static void
sdc_ray_C_arb(arb_t C, const arb_t a1, const arb_t a2, const arb_t ac)
{
    arb_t x;
    arb_init(x);
    arb_mul_ui(x, a1, 4, 64);
    arb_div(x, x, ac, 64);
    arb_div_ui(x, x, 3, 64);
    arb_sqrt(x, x, 64);
    arb_mul(x, x, a1, 64);
    arb_mul_ui(x, x, 2, 64);
    arb_div_ui(C, x, 3, 64);
    arb_mul(x, a2, a2, 64);
    arb_mul(x, x, a2, 64);
    arb_mul_ui(x, x, 64, 64);
    arb_div_ui(x, x, 27, 64);
    arb_div(x, x, ac, 64);
    arb_div(x, x, ac, 64);
    arb_add(C, C, x, 64);
    arb_clear(x);
}

static int
sdc_ray_bound(mag_t res, const acb_t A, const acb_t c, cd se, cd d, slong k)
{
    acb_t s, dd, t, u;
    arb_t a1, a1u, a2, ac, C, x, y, z, q0, g0;
    int ok = 0;

    acb_init(s); acb_init(dd); acb_init(t); acb_init(u);
    arb_init(a1); arb_init(a1u); arb_init(a2); arb_init(ac); arb_init(C); arb_init(x); arb_init(y);
    arb_init(z); arb_init(q0); arb_init(g0);

    arb_set_d(acb_realref(s), se.re);
    arb_set_d(acb_imagref(s), se.im);
    arb_set_d(acb_realref(dd), d.re);
    arb_set_d(acb_imagref(dd), d.im);

    /* |c|_eff = -Re(c d^3) > 0 */
    acb_mul(t, dd, dd, 64);
    acb_mul(t, t, dd, 64);
    acb_mul(t, t, c, 64);
    arb_neg(ac, acb_realref(t));
    arb_get_lbound_arf(arb_midref(ac), ac, 64);
    mag_zero(arb_radref(ac));
    if (!arb_is_positive(ac))
        goto cleanup;

    /* a1 = Re(q'(s_e) d), q' = 4 A s + 3 c s^2 */
    acb_mul(t, c, s, 64);
    acb_mul_ui(t, t, 3, 64);
    acb_addmul_ui(t, A, 4, 64);
    acb_mul(t, t, s, 64);
    acb_mul(t, t, dd, 64);
    arb_set(a1, acb_realref(t));
    /* a2 = Re((2A + 3 c s_e) d^2) */
    acb_mul(t, c, s, 64);
    acb_mul_ui(t, t, 3, 64);
    acb_addmul_ui(t, A, 2, 64);
    acb_mul(u, dd, dd, 64);
    acb_mul(t, t, u, 64);
    arb_set(a2, acb_realref(t));
    /* (max(., 0), from above; a1u: a1 from above, for C') */
    arb_get_ubound_arf(arb_midref(a1), a1, 64);
    mag_zero(arb_radref(a1));
    arb_set(a1u, a1);
    if (arb_is_negative(a1))
        arb_zero(a1);
    arb_get_ubound_arf(arb_midref(a2), a2, 64);
    mag_zero(arb_radref(a2));
    if (arb_is_negative(a2))
        arb_zero(a2);

    /* Re q(s_e) */
    acb_mul(t, s, s, 64);
    acb_mul(u, c, s, 64);
    acb_addmul_ui(u, A, 2, 64);
    acb_mul(t, t, u, 64);
    arb_set(q0, acb_realref(t));

    /* G(0) */
    arb_mul_2exp_si(ac, ac, -1);
    arb_set_ui(x, 1);
    arb_div_ui(x, x, 3, 64);
    arb_gamma(g0, x, 64);
    arb_root_ui(x, ac, 3, 64);
    arb_div(g0, g0, x, 64);
    arb_div_ui(g0, g0, 3, 64);
    arb_mul_2exp_si(ac, ac, 1);

    /* 2^k (|s_e|^k G(0) + G(k)) e^C */
    sdc_ray_C_arb(C, a1, a2, ac);
    arb_set_d(z, cd_abs(se) * (1.0 + 1e-14));      /* |s_e| from above */
    arb_pow_ui(x, z, k, 64);
    arb_mul(y, g0, x, 64);
    if (k > 0)
    {
        arb_mul_2exp_si(ac, ac, -1);
        arb_set_si(x, k + 1);
        arb_div_ui(x, x, 3, 64);
        arb_gamma(a2, x, 64);              /* (a2 no longer needed below except in C') */
        arb_log(acb_realref(u), ac, 64);
        arb_mul(acb_realref(u), acb_realref(u), x, 64);
        arb_neg(acb_realref(u), acb_realref(u));
        arb_exp(acb_realref(u), acb_realref(u), 64);
        arb_mul(a2, a2, acb_realref(u), 64);
        arb_div_ui(a2, a2, 3, 64);
        arb_add(y, y, a2, 64);
        arb_mul_2exp_si(ac, ac, 1);
        arb_mul_2exp_si(y, y, k);
    }
    arb_add(x, C, q0, 64);
    arb_exp(x, x, 64);
    arb_mul(y, y, x, 64);

    /* |s_e|^k G(0) e^C' (k > 0) */
    if (k > 0 && cd_abs(se) > 0.0)
    {
        arb_t zl, a2b;
        arb_init(zl); arb_init(a2b);
        /* (a2 again) */
        acb_mul(t, c, s, 64);
        acb_mul_ui(t, t, 3, 64);
        acb_addmul_ui(t, A, 2, 64);
        acb_mul(u, dd, dd, 64);
        acb_mul(t, t, u, 64);
        arb_get_ubound_arf(arb_midref(a2b), acb_realref(t), 64);
        if (arb_is_negative(a2b))
            arb_zero(a2b);
        arb_set_d(zl, cd_abs(se) * (1.0 - 1e-14));   /* |s_e| from below */
        arb_set_si(x, k);
        arb_div(x, x, zl, 64);
        arb_add(x, x, a1u, 64);
        arb_get_ubound_arf(arb_midref(x), x, 64);
        mag_zero(arb_radref(x));
        if (arb_is_negative(x))
            arb_zero(x);
        sdc_ray_C_arb(C, x, a2b, ac);
        arb_add(C, C, q0, 64);
        arb_exp(C, C, 64);
        arb_pow_ui(x, z, k, 64);
        arb_mul(C, C, x, 64);
        arb_mul(C, C, g0, 64);
        if (arb_is_finite(C) && (!arb_is_finite(y) || arf_cmpabs(arb_midref(C), arb_midref(y)) < 0))
            arb_set(y, C);
        arb_clear(zl); arb_clear(a2b);
    }

    arb_get_mag(res, y);
    ok = arb_is_finite(y);

cleanup:
    acb_clear(s); acb_clear(dd); acb_clear(t); acb_clear(u);
    arb_clear(a1); arb_clear(a1u); arb_clear(a2); arb_clear(ac); arb_clear(C); arb_clear(x); arb_clear(y);
    arb_clear(z); arb_clear(q0); arb_clear(g0);
    return ok;
}

/* the integrals in, out0, outK of the error bound (from above): along
   the path up to the vertex iW with |s|^K, and beyond it with 1 and
   |s|^K including the ray; the vertex values Re q from the evaluation in
   double precision with A and c rounded to doubles, plus a bound for the
   error of that, and the segment data from above */
static int
sdc_path_bounds(mag_t in, mag_t out0, mag_t outK, const sdc_plan * pl, int side,
    const acb_t A, const acb_t c, slong K)
{
    int n = pl->npath[side], iW = pl->iW[side], i, ok = 0;
    const cd * p = pl->path[side];
    double * re, * ls, * g, aA, ac, eA, ec, x, y0, y1, yK;
    cd Ad, cdd;
    mag_t m;

    mag_init(m);
    re = flint_malloc(sizeof(double) * n);
    ls = flint_malloc(sizeof(double) * n);
    g = flint_malloc(sizeof(double) * SDC_SEG);

    /* A, c as doubles, |A - A_d| <= eA, |c - c_d| <= ec, and |A|, |c| from above */
    {
        acb_t t;
        acb_init(t);
        Ad = cd_make(arf_get_d(arb_midref(acb_realref(A)), ARF_RND_NEAR),
            arf_get_d(arb_midref(acb_imagref(A)), ARF_RND_NEAR));
        cdd = cd_make(arf_get_d(arb_midref(acb_realref(c)), ARF_RND_NEAR),
            arf_get_d(arb_midref(acb_imagref(c)), ARF_RND_NEAR));
        acb_set_d_d(t, Ad.re, Ad.im);
        acb_sub(t, A, t, 64);
        acb_get_mag(m, t);
        eA = mag_get_d(m);
        acb_get_mag(m, A);
        aA = mag_get_d(m);
        acb_set_d_d(t, cdd.re, cdd.im);
        acb_sub(t, c, t, 64);
        acb_get_mag(m, t);
        ec = mag_get_d(m);
        acb_get_mag(m, c);
        ac = mag_get_d(m);
        acb_clear(t);
    }
    if (!(aA < 1e300 && ac < 1e300 && eA < 1e300 && ec < 1e300))
        goto cleanup;

    for (i = 0; i < n; i++)
    {
        double a = cd_abs(p[i]) * (1.0 + 1e-15), a2 = a * a;
        re[i] = sdc_q(Ad, cdd, p[i]).re
            + 1e-14 * (2.0 * cd_abs(Ad) * a2 + cd_abs(cdd) * a2 * a)
            + 2.0 * eA * a2 + ec * a2 * a + 1e-300;
        ls[i] = (a > 0.0) ? log(a) + 1e-15 * (1.0 + fabs(log(a))) : -HUGE_VAL;
    }

    /* in: segments 0..iW-1; out: segments iW..n-2 and the ray */
    y0 = -HUGE_VAL;
    for (i = 0; i < iW; i++)
    {
        sdc_segdata(g, p[i], p[i + 1], aA, ac, 1);
        y0 = _sd_logaddexp(y0, sdc_seg_logb(g, re[i], re[i + 1], ls[i], ls[i + 1], K));
    }
    x = y0 + 1e-13 * (n + 1) * (1.0 + fabs(y0));
    if (y0 == -HUGE_VAL)
        mag_zero(in);
    else
        sdc_mag_exp_d(in, x);

    y1 = yK = -HUGE_VAL;
    for (i = iW; i + 1 < n; i++)
    {
        sdc_segdata(g, p[i], p[i + 1], aA, ac, 1);
        y1 = _sd_logaddexp(y1, sdc_seg_logb(g, re[i], re[i + 1], ls[i], ls[i + 1], 0));
        yK = _sd_logaddexp(yK, sdc_seg_logb(g, re[i], re[i + 1], ls[i], ls[i + 1], K));
    }
    if (y1 == -HUGE_VAL)
        mag_zero(out0);
    else
        sdc_mag_exp_d(out0, y1 + 1e-13 * (n + 1) * (1.0 + fabs(y1)));
    if (yK == -HUGE_VAL)
        mag_zero(outK);
    else
        sdc_mag_exp_d(outK, yK + 1e-13 * (n + 1) * (1.0 + fabs(yK)));

    if (!sdc_ray_bound(m, A, c, p[n - 1], pl->dir[side], 0))
        goto cleanup;
    mag_add(out0, out0, m);
    if (!sdc_ray_bound(m, A, c, p[n - 1], pl->dir[side], K))
        goto cleanup;
    mag_add(outK, outK, m);
    ok = mag_is_finite(in) && mag_is_finite(out0) && mag_is_finite(outK);

cleanup:
    flint_free(re);
    flint_free(ls);
    flint_free(g);
    mag_clear(m);
    return ok;
}

/* rho_k for k < K (acb, ball arithmetic): each step one dot product
   with the coefficients -4 nu, -4A, 8 nu, 1 - k + 8A, 2 dl, 2k, 2 dl of
   rho_(k-6), ..., rho_k (dl = NULL for 0) */
static void
sdc_rho(acb_ptr rho, const acb_t A, const acb_t nu, const acb_t dl, slong K, slong prec)
{
    acb_ptr cf, r;
    acb_t a8;
    slong k, len = (dl == NULL) ? 6 : 7;

    cf = _acb_vec_init(7);
    r = _acb_vec_init(K + 6);       /* r[j + 6] = rho_j, zero for j < 0 */
    acb_init(a8);

    acb_mul_2exp_si(cf + 0, nu, 2);
    acb_neg(cf + 0, cf + 0);
    acb_mul_2exp_si(cf + 1, A, 2);
    acb_neg(cf + 1, cf + 1);
    acb_mul_2exp_si(cf + 2, nu, 3);
    acb_mul_2exp_si(a8, A, 3);
    if (dl != NULL)
    {
        acb_mul_2exp_si(cf + 4, dl, 1);
        acb_mul_2exp_si(cf + 6, dl, 1);
    }

    acb_one(r + 6);
    for (k = 0; k + 1 < K; k++)
    {
        /* (k + 1) rho_(k+1) = sum */
        acb_set_si(cf + 3, 1 - k);
        acb_add(cf + 3, cf + 3, a8, prec);
        acb_set_si(cf + 5, 2 * k);
        acb_dot(r + k + 7, NULL, 0, cf, 1, r + k, 1, len, prec);
        acb_div_ui(r + k + 7, r + k + 7, k + 1, prec);
    }
    _acb_vec_set(rho, r + 6, K);

    _acb_vec_clear(cf, 7);
    _acb_vec_clear(r, K + 6);
    acb_clear(a8);
}

/* M_0, M_1 over the contour from valley m1 to valley m2; also the
   constants u = -1/(3c), b = -4A/(3c) of the recurrence
   M_(k+2) = u k M_(k-1) + b M_(k+1) */
static void
sdc_moments01(acb_ptr M, acb_t u, acb_t b, const acb_t A, const acb_t nu, int m1, int m2, slong prec)
{
    acb_t c, cr, h, X, qc, w, ai, aip, z, t, v, I0, I1;
    int j, sgn;

    acb_init(c); acb_init(cr); acb_init(h); acb_init(X); acb_init(qc);
    acb_init(w); acb_init(ai); acb_init(aip); acb_init(z); acb_init(t); acb_init(v);
    acb_init(I0); acb_init(I1);

    acb_mul_2exp_si(c, nu, 2);
    acb_div_ui(c, c, 3, prec);            /* c = 4 nu / 3 */
    acb_mul_ui(t, c, 3, prec);
    acb_root_ui(cr, t, 3, prec);          /* (3c)^(1/3), principal */
    acb_mul_2exp_si(h, A, 1);
    acb_div(h, h, t, prec);               /* h = 2A / (3c) */
    acb_mul(X, A, A, prec);
    acb_mul_2exp_si(X, X, 2);
    acb_pow_ui(v, cr, 4, prec);
    acb_div(X, X, v, prec);               /* X = 4 A^2 / (3c)^(4/3) */
    acb_mul(qc, h, h, prec);
    acb_mul(qc, qc, A, prec);
    acb_mul_2exp_si(qc, qc, 2);
    acb_div_ui(qc, qc, 3, prec);          /* q_c = (4A/3) h^2 */

    acb_inv(u, t, prec);
    acb_neg(u, u);                        /* -1/(3c) */
    acb_mul_2exp_si(b, A, 2);
    acb_mul(b, b, u, prec);               /* -4A/(3c) */

    /* from m1 to m2 = m1 + 1: C_(m1+1); to m1 - 1: -C_(m1) */
    if (m2 == (m1 + 1) % 3)
    {
        j = m2;
        sgn = 1;
    }
    else
    {
        j = m1;
        sgn = -1;
    }

    /* w^j = e^(2 pi i j / 3) */
    acb_set_si(t, 2 * j);
    acb_div_ui(t, t, 3, prec);
    acb_exp_pi_i(w, t, prec);
    acb_mul(z, w, X, prec);
    acb_hypgeom_airy(ai, aip, NULL, NULL, z, prec);
    {
        /* (the Airy functions can lose bits to cancellation at complex
           arguments of moderate size: once more with the deficit) */
        slong acc = FLINT_MIN(acb_rel_accuracy_bits(ai), acb_rel_accuracy_bits(aip));
        if (acc < prec - 10 && acc > -10 * prec)
        {
            slong wp2 = prec + (prec - acc) + 20;
            acb_mul(z, w, X, wp2);
            acb_hypgeom_airy(ai, aip, NULL, NULL, z, wp2);
        }
    }

    /* I0 = 2 pi i w^j Ai(w^j X), I1 = -2 pi i w^(2j) Ai'(w^j X) */
    acb_const_pi(t, prec);
    acb_mul_2exp_si(t, t, 1);
    acb_mul_onei(t, t);
    if (sgn < 0)
        acb_neg(t, t);
    acb_mul(I0, t, w, prec);
    acb_mul(I0, I0, ai, prec);
    acb_mul(I1, t, w, prec);
    acb_mul(I1, I1, w, prec);
    acb_mul(I1, I1, aip, prec);
    acb_neg(I1, I1);

    /* M_0 = e^qc I0 / cr, M_1 = e^qc (I1 / cr^2 - h I0 / cr) */
    acb_exp(t, qc, prec);
    acb_div(v, I0, cr, prec);
    acb_mul(M + 0, t, v, prec);
    acb_mul(v, v, h, prec);
    acb_div(z, I1, cr, prec);
    acb_div(z, z, cr, prec);
    acb_sub(z, z, v, prec);
    acb_mul(M + 1, t, z, prec);

    acb_clear(c); acb_clear(cr); acb_clear(h); acb_clear(X); acb_clear(qc);
    acb_clear(w); acb_clear(ai); acb_clear(aip); acb_clear(z); acb_clear(t); acb_clear(v);
    acb_clear(I0); acb_clear(I1);
}

/* M_k for k < K over the contour from valley m1 to valley m2 */
static void
sdc_moments(acb_ptr M, const acb_t A, const acb_t nu, int m1, int m2, slong K, slong prec)
{
    acb_t u, b, t, uk;
    slong k;

    acb_init(u); acb_init(b); acb_init(t); acb_init(uk);

    if (K < 2)
    {
        acb_ptr T = _acb_vec_init(2);
        sdc_moments01(T, u, b, A, nu, m1, m2, prec);
        if (K == 1)
            acb_set(M, T);
        _acb_vec_clear(T, 2);
    }
    else
    {
        sdc_moments01(M, u, b, A, nu, m1, m2, prec);
        for (k = 0; k + 2 < K; k++)
        {
            /* M_(k+2) = u k M_(k-1) + b M_(k+1) */
            acb_mul(t, b, M + k + 1, prec);
            if (k >= 1)
            {
                acb_mul_ui(uk, u, k, prec);
                acb_addmul(t, uk, M + k - 1, prec);
            }
            acb_swap(M + k + 2, t);
        }
    }

    acb_clear(u); acb_clear(b); acb_clear(t); acb_clear(uk);
}

/* Binary splitting at a turning point (A = 0 exactly, nu = P/Q real
   rational).  The moments are then M_(3m) = u_m M_0, M_(3m+1) = v_m M_1,
   M_(3m+2) = 0, u_m = prod_(i<m) -(3i+1)/(4 nu), v_m = prod_(i<m)
   -(3i+2)/(4 nu), and the recurrence of rho is

       (k + 1) rho_(k+1) = 2k rho_(k-1) + (1 - k) rho_(k-3) + 8 nu rho_(k-4)
                           - 4 nu rho_(k-6),

   so that S = M_0 S_0 + M_1 S_1 with S_0 = sum rho_(3m) u_m and
   S_1 = sum rho_(3m+1) v_m, each the sum of the first component of the
   scaled state X_m = u_m (rho_(3m), ..., rho_(3m-6)) (or with v_m from
   rho_(3m+1)), which steps by integer 7 x 7 matrices (three steps of the
   recurrence) over integer denominators.  The products are exact up to
   about half the working precision in bits and then applied to the
   state in ball arithmetic.

   At the turning point w_0 with phi'(w_0) = dl = D/Q (the same series
   with the terms 2 dl (rho_k + rho_(k-2)) added to the recurrence), the
   moments are the same and the matrices gain the entries 2D; rho_1 =
   2 dl, so that the second pass starts from X = (2 dl, 1, 0, ...). */

#define SDC_BS_D 7

typedef struct
{
    fmpz_mat_t T;    /* (d+1) x d: the map of X and the row of the sum */
    fmpz_t q;
}
sdc_bs_node;

typedef struct
{
    fmpz_t P, Q, D;  /* nu = P/Q, dl = D/Q, Q > 0 */
    int pass;        /* 0: S_0 from rho_(3m); 1: S_1 from rho_(3m+1) */
}
sdc_bs_ctx;

static void
sdc_bs_node_init(sdc_bs_node * N)
{
    fmpz_mat_init(N->T, SDC_BS_D + 1, SDC_BS_D);
    fmpz_init(N->q);
}

static void
sdc_bs_node_clear(sdc_bs_node * N)
{
    fmpz_mat_clear(N->T);
    fmpz_clear(N->q);
}

/* the leaf m: X -> f L X with L = T(k+2) T(k+1) T(k) / prod (Q (k+i+1)),
   k = 3m + pass, f = -(3m + 1 + pass) Q / (4P); S += X_0 */
static void
sdc_bs_leaf(sdc_bs_node * N, slong m, const sdc_bs_ctx * ctx)
{
    fmpz_mat_t L, Tk, U;
    fmpz_t den;
    slong i, j, k, d = SDC_BS_D, k0 = 3 * m + ctx->pass;

    fmpz_mat_init(L, d, d);
    fmpz_mat_init(Tk, d, d);
    fmpz_mat_init(U, d, d);
    fmpz_init(den);

    fmpz_mat_one(L);
    fmpz_one(den);
    for (k = k0; k < k0 + 3; k++)
    {
        /* row 0: (2D, 2kQ, 2D, (1 - k) Q, 8P, 0, -4P); rows i >= 1: Q (k+1) e_(i-1) */
        fmpz_mat_zero(Tk);
        fmpz_mul_2exp(fmpz_mat_entry(Tk, 0, 0), ctx->D, 1);
        fmpz_mul_2exp(fmpz_mat_entry(Tk, 0, 2), ctx->D, 1);
        fmpz_mul_si(fmpz_mat_entry(Tk, 0, 1), ctx->Q, 2 * k);
        fmpz_mul_si(fmpz_mat_entry(Tk, 0, 3), ctx->Q, 1 - k);
        fmpz_mul_si(fmpz_mat_entry(Tk, 0, 4), ctx->P, 8);
        fmpz_mul_si(fmpz_mat_entry(Tk, 0, 6), ctx->P, -4);
        for (i = 1; i < d; i++)
            fmpz_mul_ui(fmpz_mat_entry(Tk, i, i - 1), ctx->Q, k + 1);
        fmpz_mat_mul(U, Tk, L);
        fmpz_mat_swap(U, L);
        fmpz_mul(den, den, ctx->Q);
        fmpz_mul_ui(den, den, k + 1);
    }

    /* times -(3m + 1 + pass) Q, over 4P den; (3m + 1 + pass) = k0 + 1
       divides den */
    fmpz_divexact_ui(den, den, k0 + 1);
    fmpz_mul(den, den, ctx->P);
    fmpz_mul_2exp(den, den, 2);
    if (fmpz_sgn(den) < 0)
    {
        fmpz_neg(den, den);
        fmpz_mat_neg(L, L);
    }
    fmpz_mat_scalar_mul_fmpz(L, L, ctx->Q);
    fmpz_mat_neg(L, L);

    for (i = 0; i < d; i++)
        for (j = 0; j < d; j++)
            fmpz_swap(fmpz_mat_entry(N->T, i, j), fmpz_mat_entry(L, i, j));
    for (j = 0; j < d; j++)
        fmpz_zero(fmpz_mat_entry(N->T, d, j));
    fmpz_set(fmpz_mat_entry(N->T, d, 0), den);
    fmpz_swap(N->q, den);

    fmpz_mat_clear(L);
    fmpz_mat_clear(Tk);
    fmpz_mat_clear(U);
    fmpz_clear(den);
}

/* N1 = N2 N1: T = T2 T1top, last row = q2 r1 + r2 T1top */
static void
sdc_bs_combine(sdc_bs_node * N1, const sdc_bs_node * N2)
{
    fmpz_mat_t P, R;
    slong j, d = SDC_BS_D;

    fmpz_mat_init(P, d + 1, d);
    fmpz_mat_window_init(R, N1->T, 0, 0, d, d);
    if (FLINT_MIN(FLINT_ABS(fmpz_mat_max_bits(N2->T)), FLINT_ABS(fmpz_mat_max_bits(R))) < 12000
        || !fmpz_mat_mul_fft_small(P, N2->T, R))
        fmpz_mat_mul(P, N2->T, R);
    for (j = 0; j < d; j++)
        fmpz_addmul(fmpz_mat_entry(P, d, j), N2->q, fmpz_mat_entry(N1->T, d, j));
    fmpz_mat_window_clear(R);
    fmpz_mat_swap(N1->T, P);
    fmpz_mat_clear(P);
    fmpz_mul(N1->q, N1->q, N2->q);
}

static void
sdc_bs_bsplit(sdc_bs_node * R, const sdc_bs_ctx * ctx, slong a, slong b)
{
    if (b - a == 1)
    {
        sdc_bs_leaf(R, a, ctx);
    }
    else
    {
        sdc_bs_node N2;
        slong m = a + (b - a) / 2;
        sdc_bs_node_init(&N2);
        sdc_bs_bsplit(R, ctx, a, m);
        sdc_bs_bsplit(&N2, ctx, m, b);
        sdc_bs_combine(R, &N2);
        sdc_bs_node_clear(&N2);
    }
}

/* the sum over the leaves [0, n) from X = e_0, or (2 dl, 1, 0, ...) in
   the second pass (rho_0 = 1, rho_1 = 2 dl) */
static void
sdc_bs_sum(arb_t S, const sdc_bs_ctx * ctx, slong n, slong prec)
{
    arb_ptr X, Y;
    arb_t Q, s;
    sdc_bs_node C;
    slong l, len, i, d = SDC_BS_D, lb;

    X = _arb_vec_init(d);
    Y = _arb_vec_init(d);
    arb_init(Q); arb_init(s);
    sdc_bs_node_init(&C);

    arb_one(X + ctx->pass);
    if (ctx->pass == 1 && !fmpz_is_zero(ctx->D))
    {
        arb_set_fmpz(X + 0, ctx->D);
        arb_div_fmpz(X + 0, X + 0, ctx->Q, prec);
        arb_mul_2exp_si(X + 0, X + 0, 1);
    }
    arb_zero(S);
    arb_one(Q);

    /* (the size of a leaf, for the chunks) */
    sdc_bs_leaf(&C, n / 2, ctx);
    lb = FLINT_MAX(FLINT_ABS(fmpz_mat_max_bits(C.T)), (slong) fmpz_bits(C.q));
    lb = FLINT_MAX(lb, 1);

    for (l = 0; l < n; l += len)
    {
        len = FLINT_MAX((prec / 2 + 64) / lb, 16);
        len = FLINT_MIN(len, n - l);
        sdc_bs_bsplit(&C, ctx, l, l + len);

        /* (X, S) = (T X, q S + T[d] X) */
        for (i = 0; i <= d; i++)
        {
            arb_ptr y = (i < d) ? Y + i : s;
            if (i == d)
                arb_mul_fmpz(s, S, C.q, prec);
            else
                arb_zero(y);
            arb_dot_fmpz(y, y, 0, X, 1, fmpz_mat_entry(C.T, i, 0), 1, d, prec);
        }
        arb_swap(S, s);
        _arb_vec_swap(X, Y, d);
        arb_mul_fmpz(Q, Q, C.q, prec);
    }

    arb_div(S, S, Q, prec);

    _arb_vec_clear(X, d);
    _arb_vec_clear(Y, d);
    arb_clear(Q); arb_clear(s);
    sdc_bs_node_clear(&C);
}

/* S = sum_(k < K) rho_k M_k at A = 0 for exact real rational nu and
   dl (or dl = NULL), by binary splitting; returns 0 if this does not
   apply */
static int
sdc_sum_turning_bs(acb_t S, const sdc_plan * pl, const acb_t nu, const acb_t dl, slong K, slong prec)
{
    sdc_bs_ctx ctx;
    fmpq_t q, qd;
    acb_ptr M;
    acb_t u, b;
    arb_t S0, S1;
    int ok = 0;

    if (!acb_is_exact(nu) || !arb_is_zero(acb_imagref(nu)) || arb_is_zero(acb_realref(nu))
        || arf_bits(arb_midref(acb_realref(nu))) > prec / 64)
        return 0;
    if (dl != NULL && (!acb_is_exact(dl) || !arb_is_zero(acb_imagref(dl))
        || arf_bits(arb_midref(acb_realref(dl))) > prec / 64))
        return 0;

    fmpz_init(ctx.P); fmpz_init(ctx.Q); fmpz_init(ctx.D);
    fmpq_init(q); fmpq_init(qd);
    M = _acb_vec_init(2);
    acb_init(u); acb_init(b);
    arb_init(S0); arb_init(S1);

    arf_get_fmpq(q, arb_midref(acb_realref(nu)));
    if (dl != NULL)
        arf_get_fmpq(qd, arb_midref(acb_realref(dl)));
    /* (the common denominator) */
    fmpz_lcm(ctx.Q, fmpq_denref(q), fmpq_denref(qd));
    fmpz_divexact(ctx.P, ctx.Q, fmpq_denref(q));
    fmpz_mul(ctx.P, ctx.P, fmpq_numref(q));
    fmpz_divexact(ctx.D, ctx.Q, fmpq_denref(qd));
    fmpz_mul(ctx.D, ctx.D, fmpq_numref(qd));

    ctx.pass = 0;
    sdc_bs_sum(S0, &ctx, (K + 2) / 3, prec);
    ctx.pass = 1;
    sdc_bs_sum(S1, &ctx, (K + 1) / 3, prec);

    acb_zero(u);
    sdc_moments01(M, u, b, u, nu, pl->valley[0], pl->valley[1], prec);
    acb_mul_arb(S, M + 0, S0, prec);
    acb_addmul_arb(S, M + 1, S1, prec);
    ok = acb_is_finite(S);

    fmpz_clear(ctx.P); fmpz_clear(ctx.Q); fmpz_clear(ctx.D);
    fmpq_clear(q); fmpq_clear(qd);
    _acb_vec_clear(M, 2);
    acb_clear(u); acb_clear(b);
    arb_clear(S0); arb_clear(S1);
    return ok;
}

/* The bits lost in the sum.  The terms rho_k M_k grow far beyond the
   sum (by hundreds of bits at thousands of bits of precision: the
   Cauchy majorant of rho on |s| = r is large, from the terms |A| r^4 and
   |nu| r^5, while the integrand on the path is not), and the moments are
   a recessive solution of their recurrence, so the radii in ball
   arithmetic grow relative to the terms.  The pass in ball arithmetic is
   emulated in double precision (midpoints in complex doubles, the radii
   of the real and imaginary parts as doubles as in acb, whose products of
   complex balls inflate the radii, 53-bit rounding; rescaled as the
   values grow or shrink), from M_0, M_1 at 64 bits, and the loss is
   53 + log2 rad(S) - log2 |M_0|, relative to the size of the sum
   (rho_0 = 1, the first term dominates).  This counts the loss as ball
   arithmetic incurs it, including the growth of the radii where the
   midpoints have lost all accuracy (the emulated midpoints are then
   too large, which errs on the safe side).  Heuristic: the result is an
   enclosure whatever the precision. */

typedef struct
{
    cd m;
    double rr, ri;      /* the radii of the real and imaginary parts, as in acb */
}
sdc_cb;

#define SDC_EPS 2.3e-16     /* (2^-52, with a margin) */

static sdc_cb
sdc_cb_make(cd m, double rr, double ri)
{
    sdc_cb z;
    z.m = m;
    z.rr = rr;
    z.ri = ri;
    return z;
}

static sdc_cb
sdc_cb_add(sdc_cb a, sdc_cb b)
{
    cd m = cd_add(a.m, b.m);
    return sdc_cb_make(m, a.rr + b.rr + SDC_EPS * fabs(m.re), a.ri + b.ri + SDC_EPS * fabs(m.im));
}

static sdc_cb
sdc_cb_mul(sdc_cb a, sdc_cb b)
{
    cd m = cd_mul(a.m, b.m);
    double ar = fabs(a.m.re), ai = fabs(a.m.im), br = fabs(b.m.re), bi = fabs(b.m.im);
    double rr, ri;

    /* re = ar br - ai bi, im = ar bi + ai br, each product a ball product */
    rr = ar * b.rr + br * a.rr + a.rr * b.rr + ai * b.ri + bi * a.ri + a.ri * b.ri;
    ri = ar * b.ri + bi * a.rr + a.rr * b.ri + ai * b.rr + br * a.ri + a.ri * b.rr;
    return sdc_cb_make(m, rr + 2.0 * SDC_EPS * fabs(m.re), ri + 2.0 * SDC_EPS * fabs(m.im));
}

static sdc_cb
sdc_cb_scale(sdc_cb a, double f)
{
    return sdc_cb_make(cd_scale(a.m, f), fabs(f) * a.rr, fabs(f) * a.ri);
}

/* a constant rounded to double */
static sdc_cb
sdc_cb_const(cd c)
{
    return sdc_cb_make(c, SDC_EPS * fabs(c.re), SDC_EPS * fabs(c.im));
}

static double
sdc_cb_rad(sdc_cb a)
{
    return hypot(a.rr, a.ri);
}

static double
sdc_cb_size(sdc_cb a)
{
    return cd_abs(a.m) + sdc_cb_rad(a);
}

slong
_sd_cubic_loss(const sdc_plan * pl, const acb_t A, const acb_t nu)
{
    slong K = pl->K, k, j, loss;
    acb_ptr M01;
    acb_t u, b;
    cd Ad, nd, ud, bd;
    sdc_cb * rho, * M, cn4, cn8, cA4, cA8, cd2, cu, cb, t;
    double * lsr, * lrr, sr, sm, lM0, rad, best;
    int ok = 1;

    M01 = _acb_vec_init(2);
    acb_init(u); acb_init(b);
    sdc_moments01(M01, u, b, A, nu, pl->valley[0], pl->valley[1], 64);

#define SDC_ACB_CD(z) cd_make(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR), arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR))
    Ad = SDC_ACB_CD(A);
    nd = SDC_ACB_CD(nu);
    ud = SDC_ACB_CD(u);
    bd = SDC_ACB_CD(b);

    rho = flint_malloc(sizeof(sdc_cb) * (K + 6));
    M = flint_malloc(sizeof(sdc_cb) * (K + 2));
    lsr = flint_malloc(sizeof(double) * K);     /* log2 |rho_k| (with scale) */
    lrr = flint_malloc(sizeof(double) * K);     /* log2 rad rho_k */

    cn4 = sdc_cb_const(cd_scale(nd, -4.0));
    cn8 = sdc_cb_const(cd_scale(nd, 8.0));
    cA4 = sdc_cb_const(cd_scale(Ad, -4.0));
    cA8 = sdc_cb_const(cd_scale(Ad, 8.0));
    cd2 = sdc_cb_const(cd_scale(pl->dl, 2.0));
    cu = sdc_cb_const(ud);
    cb = sdc_cb_const(bd);

    /* rho; rho[j + 6] = rho_j */
    for (j = 0; j < 6; j++)
        rho[j] = sdc_cb_make(cd_make(0.0, 0.0), 0.0, 0.0);
    rho[6] = sdc_cb_make(cd_make(1.0, 0.0), 0.0, 0.0);
    sr = 0.0;
    lsr[0] = 0.0;
    lrr[0] = -HUGE_VAL;
    for (k = 0; k + 1 < K; k++)
    {
        sdc_cb * r = rho + k;     /* r[0] = rho_(k-6), ..., r[5] = rho_(k-1), r[6] = rho_k */
        double z;

        t = sdc_cb_scale(r[5], 2.0 * k);
        t = sdc_cb_add(t, sdc_cb_mul(sdc_cb_add(sdc_cb_make(cd_make(1.0 - k, 0.0), 0.0, 0.0), cA8), r[3]));
        t = sdc_cb_add(t, sdc_cb_mul(cn8, r[2]));
        t = sdc_cb_add(t, sdc_cb_mul(cA4, r[1]));
        t = sdc_cb_add(t, sdc_cb_mul(cn4, r[0]));
        if (pl->dl.re != 0.0 || pl->dl.im != 0.0)
            t = sdc_cb_add(t, sdc_cb_mul(cd2, sdc_cb_add(r[6], r[4])));
        t = sdc_cb_scale(t, 1.0 / (k + 1));
        t.rr += SDC_EPS * fabs(t.m.re);
        t.ri += SDC_EPS * fabs(t.m.im);
        rho[k + 7] = t;

        z = sdc_cb_size(t);
        if (z > 1e100 || (z < 1e-100 && z > 0.0))
        {
            for (j = k + 1; j <= k + 7; j++)
                rho[j] = sdc_cb_scale(rho[j], 1.0 / z);
            sr += log2(z);
        }
        lsr[k + 1] = log2(cd_abs(rho[k + 7].m)) + sr;
        lrr[k + 1] = log2(sdc_cb_rad(rho[k + 7])) + sr;
    }

    /* M with the terms of the radius of the sum,
       rad(rho_k M_k) = |rho_k| rad M_k + |M_k| rad rho_k + rad rad */
    M[0] = sdc_cb_const(SDC_ACB_CD(M01));
    M[1] = sdc_cb_const(SDC_ACB_CD(M01 + 1));
#undef SDC_ACB_CD
    if (!(cd_abs(M[0].m) > 1e-300 && cd_abs(M[0].m) < 1e300 && cd_abs(M[1].m) < 1e300))
    {
        ok = 0;
        goto cleanup;
    }
    lM0 = log2(cd_abs(M[0].m));
    sm = 0.0;
    best = -HUGE_VAL;
    for (k = 0; k < K; k++)
    {
        double lm, lr;

        if (k >= 2)
        {
            /* M_k = u (k-2) M_(k-3) + b M_(k-1) */
            t = sdc_cb_mul(cb, M[k - 1]);
            if (k >= 3)
                t = sdc_cb_add(t, sdc_cb_scale(sdc_cb_mul(cu, M[k - 3]), (double) (k - 2)));
            M[k] = t;
            {
                double z = sdc_cb_size(t);
                if (z > 1e100 || (z < 1e-100 && z > 0.0))
                {
                    for (j = FLINT_MAX(k - 3, 0); j <= k; j++)
                        M[j] = sdc_cb_scale(M[j], 1.0 / z);
                    sm += log2(z);
                }
            }
        }
        lm = log2(cd_abs(M[k].m)) + sm;
        lr = log2(sdc_cb_rad(M[k])) + sm;
        best = fmax(best, lsr[k] + lr);
        best = fmax(best, lm + lrr[k]);
        best = fmax(best, lrr[k] + lr);
    }
    rad = best;

cleanup:
    if (ok && rad > -HUGE_VAL)
        loss = (slong) ceil(53.0 + rad - lM0);
    else if (ok)
        loss = 0;
    else
        loss = WORD_MAX / 4;
    loss = FLINT_MAX(loss, 0) + 10 + 2 * FLINT_BIT_COUNT(K);

    _acb_vec_clear(M01, 2);
    acb_clear(u); acb_clear(b);
    flint_free(rho); flint_free(M); flint_free(lsr); flint_free(lrr);
    return loss;
}

int
_sd_cubic_sum(acb_t S, mag_t err, const sdc_plan * pl, const acb_t A, const acb_t nu,
    const acb_t dl, slong prec)
{
    acb_ptr rho, M;
    acb_t c, t;
    arb_t lm, x;
    mag_t e1, in, out0, outK, rk, f;
    slong K = pl->K, wp;
    double r = pl->r, V;
    int side, i, ok = 0;

    rho = _acb_vec_init(K);
    M = _acb_vec_init(K);
    acb_init(c); acb_init(t);
    arb_init(lm); arb_init(x);
    mag_init(e1); mag_init(in); mag_init(out0); mag_init(outK); mag_init(rk); mag_init(f);

    acb_mul_2exp_si(c, nu, 2);
    acb_div_ui(c, c, 3, 64);

    wp = prec;

    /* (at a turning point with a rational order, at high precision: by
       binary splitting) */
    if (!(acb_is_zero(A) && K >= 1000 && prec >= 20000
            && sdc_sum_turning_bs(S, pl, nu, dl, K, wp)))
    {
        sdc_rho(rho, A, nu, dl, K, wp);
        sdc_moments(M, A, nu, pl->valley[0], pl->valley[1], K, wp);
        acb_dot(S, NULL, 0, rho, 1, M, 1, K, wp);
    }

    /* M >= sup |rho| on |s| = r */
    {
        arb_t rr, q, aA, anu;
        arb_init(rr); arb_init(q); arb_init(aA); arb_init(anu);
        arb_set_d(rr, r);
        arb_mul(q, rr, rr, 64);
        arb_sub_ui(q, q, 1, 64);
        arb_neg(q, q);                        /* 1 - r^2 */
        acb_abs(aA, A, 64);
        acb_abs(anu, nu, 64);
        arb_pow_ui(x, rr, 4, 64);
        arb_mul(x, x, aA, 64);
        arb_mul_2exp_si(lm, x, 1);
        arb_pow_ui(x, rr, 5, 64);
        arb_mul(x, x, anu, 64);
        arb_mul_2exp_si(x, x, 1);
        arb_add(lm, lm, x, 64);
        if (dl != NULL)
        {
            /* + 2 |dl| r */
            acb_abs(x, dl, 64);
            arb_mul(x, x, rr, 64);
            arb_mul_2exp_si(x, x, 1);
            arb_add(lm, lm, x, 64);
        }
        arb_div(lm, lm, q, 64);
        arb_log(x, q, 64);
        arb_sub(lm, lm, x, 64);
        arb_exp(lm, lm, 64);
        arb_get_mag(f, lm);                   /* f = M */
        arb_clear(rr); arb_clear(q); arb_clear(aA); arb_clear(anu);
    }

    mag_zero(err);
    for (side = 0; side < 2; side++)
    {
        int iW = pl->iW[side];

        /* (V: the largest |s| on Gamma_V) */
        V = 0.0;
        for (i = 0; i <= iW; i++)
            V = fmax(V, cd_abs(pl->path[side][i]) * (1.0 + 1e-14));
        if (!(V < r))
            goto cleanup;

        if (!sdc_path_bounds(in, out0, outK, pl, side, A, c, K))
            goto cleanup;

        /* r^-K */
        mag_set_d_lower(rk, r * (1.0 - 1e-15));
        mag_pow_ui_lower(rk, rk, K);

        /* E1 = M r^-K / (1 - V/r) in */
        mag_div(e1, in, rk);
        mag_mul(e1, e1, f);
        {
            mag_t d;
            mag_init(d);
            mag_set_d_lower(d, 1.0 - V / r - 1e-15);
            if (mag_is_zero(d))
            {
                mag_clear(d);
                goto cleanup;
            }
            mag_div(e1, e1, d);
            mag_clear(d);
        }
        mag_add(err, err, e1);

        /* E3 = M K (out0 + r^-K outK) */
        mag_div(outK, outK, rk);
        mag_add(out0, out0, outK);
        mag_mul(out0, out0, f);
        mag_mul_ui(out0, out0, K);
        mag_add(err, err, out0);
    }

    ok = acb_is_finite(S) && mag_is_finite(err);

cleanup:
    _acb_vec_clear(rho, K);
    _acb_vec_clear(M, K);
    acb_clear(c); acb_clear(t);
    arb_clear(lm); arb_clear(x);
    mag_clear(e1); mag_clear(in); mag_clear(out0); mag_clear(outK); mag_clear(rk); mag_clear(f);
    return ok;
}
