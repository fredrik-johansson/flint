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
    (_acb_hypgeom_sd_cubic_loss).  The series converges at about (1/3) log2(|c| r^3 / K)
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
    few hundred widths of the turning point).

    The Airy kernel.  With the linear term in the kernel instead,
    q = 2 dl s + c s^3, rho loses the factor e^(2 dl s) (its terms
    2 dl s^3 / (1 - s^2) remain): |log rho| <= ... + 2 |dl| r^3 / (1 - r^2),
    and

        (k + 1) rho_(k+1) = 2k rho_(k-1) + 6 dl rho_(k-2) + (1 - k) rho_(k-3)
                            + (8 nu - 2 dl) rho_(k-4) - 4 nu rho_(k-6),
        3c M_(k+2) = -(k M_(k-1) + 2 dl M_k),

    with M_0, M_1 the Airy functions at X = -2 dl / (3c)^(1/3) (as above,
    with X - lin / (3c)^(1/3) for a linear term lin, and q_c - lin h), and
    X^3 = -8 dl^3 / (3c) rational: Ai and Ai' are 0F1(; b; X^3 / 9) with
    b = 1/3, 2/3, 4/3, 5/3 at a rational point, by binary splitting
    (sdc_airy_rational).  The paths go from s = 0 along the ray in the
    valley direction, or through one of the saddles +-sqrt(-2 dl / (3c))
    of q, whichever has the lower maximum of Re q (sdc_trace_airy); the
    bounds take the linear term into Re q and q'.  The moments now satisfy
    a recurrence of order 3, and the sum of products of two P-recursive
    sequences runs by the bilinear binary splitting below (sdc_bsa_sum).
    It costs about twice as much per term as with the linear term in rho,
    but needs far fewer terms for large |dl|; sd_series.c plans both and
    takes the smaller K, counting the Airy kernel twice.
*/

#include <math.h>
#include "acb_poly.h"
#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/sd.h"
#include "fmpz_mat.h"
#include "fmpz_vec.h"
#include "fmpq.h"

#define SDC_MAXPTS 4000
/* the steps of the tracing: SDC_HF times the scale L of the kernel plus
   the smaller of SDC_HG and sqrt(SDC_KCURV / K) times |s| */
#define SDC_HF 0.3
#define SDC_HG 0.1
#define SDC_KCURV 4.0

/* q = lin s + 2 A s^2 + c s^3 and q' in double precision (lin = 0
   except for the Airy kernel at a turning point) */
static cd
sdc_q(cd lin, cd A, cd c, cd s)
{
    cd s2 = cd_mul(s, s);
    return cd_add(cd_mul(lin, s), cd_add(cd_scale(cd_mul(A, s2), 2.0), cd_mul(c, cd_mul(s2, s))));
}

static cd
sdc_dq(cd lin, cd A, cd c, cd s)
{
    return cd_add(lin, cd_add(cd_scale(cd_mul(A, s), 4.0), cd_scale(cd_mul(c, cd_mul(s, s)), 3.0)));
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
sdc_descend(cd * pts, double * re, int n, cd lin, cd A, cd c, cd dir, double L, double beta,
    double depth, const cd * stop)
{
    cd s = pts[n - 1], g, g1, s1;
    double h, ac = cd_abs(c), aA = cd_abs(A), al = cd_abs(lin), dbest = HUGE_VAL;
    int ibest = -1;

    if (n >= SDC_MAXPTS - 1)
        return 0;
    s = cd_add(s, cd_scale(dir, 1e-3 * L));
    pts[n] = s;
    re[n++] = sdc_q(lin, A, c, s).re;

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
        g = sdc_dq(lin, A, c, s);
        if (cd_abs(g) == 0.0)
            return 0;
        g = cd_scale(cd_conj(g), -1.0 / cd_abs(g));
        s1 = cd_add(s, cd_scale(g, h));
        g1 = sdc_dq(lin, A, c, s1);
        if (cd_abs(g1) == 0.0)
            return 0;
        g1 = cd_scale(cd_conj(g1), -1.0 / cd_abs(g1));
        s = cd_add(s, cd_scale(cd_add(g, g1), 0.5 * h));
        pts[n] = s;
        re[n++] = sdc_q(lin, A, c, s).re;

        if (re[n - 1] < -depth && ac * cd_abs(s) > 8.0 * aA + 1e-300
            && ac * cd_abs(s) * cd_abs(s) > 8.0 * al)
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
    re[n++] = sdc_q(lin, A, c, *stop).re;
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
        n = sdc_descend(pts, re, n, pl->lin, A, c, dir, L, beta, depth, NULL);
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
        if (!(sdc_q(pl->lin, A, c, s2).re < 0.0))
            nvia = 1;
        for (via = 0; via < nvia && m != mt; via++)
        {
            for (j = 0; j < 2 && m != mt; j++)
            {
                cd d = j ? cd_neg(g) : g;

                n = sdc_descend(pts, re, 1, pl->lin, A, c, d, L, beta, depth, via ? &s2 : NULL);
                if (n == 0)
                    continue;
                if (!via)
                {
                    m = sdc_valley_index(c, pts[n - 1]);
                    continue;
                }
                for (k = 0; k < 2 && m != mt; k++)
                {
                    int n2 = sdc_descend(pts, re, n, pl->lin, A, c, k ? cd_neg(g2) : g2, L, beta, depth, NULL);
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

/* The paths for the Airy kernel q = lin s + c s^3 (A = 0), from s = 0
   (the expansion point, which is not a saddle of q) to the valley of
   c s^3 in the direction e: the best of the ray from 0 in the exact
   valley direction, and the segment from 0 to one of the two saddles
   s_k = +-sqrt(-lin / (3c)) of q followed by a steepest descent path
   from s_k, by the largest Re q on the path (the ray rises to
   e^(Re(lin e) t) before the cubic term takes over, which the bounds
   pay for; through a saddle on the side of the contour, they do not),
   preferring the saddle at about the same height.  Through a saddle,
   the end W of Gamma_V lies beyond it (imin), where the descent path of
   q stays close to the contour planned through the saddle of phi.
   Steps as in sdc_descend. */
static int
sdc_trace_airy(sdc_plan * pl, int side, cd e, double depth, double Kest)
{
    cd lin = pl->lin, A = pl->A, c = pl->c, d, sk[2], * bp, * tp;
    double ac = cd_abs(c), al = cd_abs(lin), L, beta, argcr, best = HUGE_VAL, * br, * tr;
    int mt = sdc_valley_index(c, e), n, nb = 0, k, j, i, ib = 1;
    double dbest = -2.0;

    if (mt < 0 || !(ac > 0.0))
        return 0;
    L = pow(ac, -1.0 / 3.0);
    if (!(L > 0.0) || !(L < 1e100))
        return 0;
    beta = fmin(SDC_HG, sqrt(SDC_KCURV / fmax(Kest, 1.0)));
    argcr = cd_arg(cd_scale(c, 3.0)) / 3.0;
    d = cd_expi(SD_PI / 3.0 + 2.0 * SD_PI * mt / 3.0 - argcr);

    bp = flint_malloc(sizeof(cd) * SDC_MAXPTS);
    br = flint_malloc(sizeof(double) * SDC_MAXPTS);
    tp = flint_malloc(sizeof(cd) * SDC_MAXPTS);
    tr = flint_malloc(sizeof(double) * SDC_MAXPTS);

    /* the ray */
    {
        cd s = cd_make(0.0, 0.0);
        double h, mx = 0.0;

        n = 0;
        tp[n] = s;
        tr[n++] = 0.0;
        s = cd_scale(d, 1e-3 * L);
        while (n < SDC_MAXPTS - 1)
        {
            tp[n] = s;
            tr[n] = sdc_q(lin, A, c, s).re;
            mx = fmax(mx, tr[n]);
            n++;
            if (tr[n - 1] < -depth && ac * cd_abs(s) * cd_abs(s) > 8.0 * al)
                break;
            if (!(tr[n - 1] < 1e100))
            {
                n = 0;
                break;
            }
            h = SDC_HF * L + beta * cd_abs(s);
            s = cd_add(s, cd_scale(d, h));
        }
        if (n > 1 && n < SDC_MAXPTS - 1)
        {
            best = mx;
            nb = n;
            for (i = 0; i < n; i++)
            {
                bp[i] = tp[i];
                br[i] = tr[i];
            }
        }
    }

    /* through a saddle of q */
    if (al > 0.0)
    {
        cd r2 = cd_div(cd_neg(lin), cd_scale(c, 3.0));
        sk[0] = cd_scale(cd_expi(0.5 * cd_arg(r2)), sqrt(cd_abs(r2)));
        sk[1] = cd_neg(sk[0]);
        for (k = 0; k < 2; k++)
        {
            cd q2 = cd_scale(cd_mul(c, sk[k]), 6.0), g = cd_expi(0.5 * (SD_PI - cd_arg(q2)));
            double len = cd_abs(sk[k]), mx0 = 0.0;
            int nseg = (int) fmin(ceil(len / (SDC_HF * L)) + 1.0, SDC_MAXPTS / 4);

            /* the segment from 0 to s_k */
            n = 0;
            for (i = 0; i <= nseg; i++)
            {
                cd s = cd_scale(sk[k], (double) i / nseg);
                tp[n] = s;
                tr[n] = sdc_q(lin, A, c, s).re;
                mx0 = fmax(mx0, tr[n]);
                n++;
            }
            for (j = 0; j < 2; j++)
            {
                int n2 = sdc_descend(tp, tr, n, lin, A, c, j ? cd_neg(g) : g, L, beta, depth, NULL);
                double mx = mx0;

                if (n2 == 0 || sdc_valley_index(c, tp[n2 - 1]) != mt)
                    continue;
                for (i = n; i < n2; i++)
                    mx = fmax(mx, tr[i]);
                /* (against the ray also at about the same height: the
                   descent path of the saddle stays close to the contour
                   planned through the saddle of phi, so that the rest of
                   the contour, from the end of the segment to that
                   contour, stays low; against another saddle if lower,
                   or at about the same height if it lies closer to the
                   saddle of phi through which the piece goes (or to the
                   direction of the valley): from the other one, the
                   descent path passes closer to s = 0) */
                {
                    /* (closeness to the saddle of phi of the piece, if
                       given, else to the valley) */
                    cd h = (pl->shint.re != 0.0 || pl->shint.im != 0.0) ? pl->shint : d;
                    double dot = (sk[k].re * h.re + sk[k].im * h.im) / (cd_abs(sk[k]) * cd_abs(h));

                    if (ib == 1 ? !(mx < best + 1.0)
                            : !(mx < best - 1.0 || (mx < best + 1.0 && dot > dbest)))
                        continue;
                    dbest = dot;
                }
                {
                    best = mx;
                    nb = n2;
                    ib = n;
                    for (i = 0; i < n2; i++)
                    {
                        bp[i] = tp[i];
                        br[i] = tr[i];
                    }
                }
            }
        }
    }

    if (nb > 1)
    {
        for (i = 0; i < nb; i++)
        {
            pl->path[side][i] = bp[i];
            pl->re[side][i] = br[i];
        }
        pl->valley[side] = mt;
        pl->dir[side] = d;
        pl->npath[side] = nb;
        pl->imin[side] = ib;
    }

    flint_free(bp); flint_free(br); flint_free(tp); flint_free(tr);
    return nb > 1;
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
   The plan (in double precision) and the rigorous bound (in ball
   arithmetic, sdc_seg_bound_arb) use the same formula. */

#define SDC_SEG 4      /* llen, lmx, cq, cl per segment */

/* the data of the segment [s0, s1]: the log of its length, log max|s|,
   the curvature terms l^2 (4|A| + 6|c| max|s|) / 8 and l^2 / (8 m^2)
   (HUGE_VAL for m = 0), for the plan */
static void
sdc_segdata(double * g, cd s0, cd s1, double aA, double ac)
{
    cd d = cd_sub(s1, s0);
    double len, a0, a1, mx, m, cr, e, dot0, dot1, n01;

    len = cd_abs(d);
    a0 = cd_abs(s0);
    a1 = cd_abs(s1);
    mx = fmax(a0, a1);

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

    g[0] = log(len);
    g[1] = (mx > 0.0) ? log(mx) : -HUGE_VAL;
    g[2] = len * len * (4.0 * aA + 6.0 * ac * mx) / 8.0;
    g[3] = (m > 0.0) ? len * len / (8.0 * m * m) : HUGE_VAL;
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
sdc_ray_log(cd lin, cd A, cd c, cd se, cd d, double k)
{
    double a1, a2, ac = cd_abs(c), ase = cd_abs(se), q0, v1, v2;

    q0 = sdc_q(lin, A, c, se).re;
    a1 = cd_mul(sdc_dq(lin, A, c, se), d).re;
    a2 = cd_mul(cd_add(cd_scale(A, 2.0), cd_scale(cd_mul(c, se), 3.0)), cd_mul(d, d)).re;
    v1 = sdc_ray_C(a1, a2, ac) + k * log(2.0) + _acb_hypgeom_sd_logaddexp(((ase > 0.0) ? k * log(ase) : 0.0)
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
sdc_logM(double aA, double anu, double adl, int airy, double r)
{
    double q = 1.0 - r * r;
    return 2.0 * aA * r * r * r * r / q + 2.0 * anu * r * r * r * r * r / q
        + 2.0 * adl * (airy ? r * r * r : r) / q - log(q);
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
                sdc_segdata(pl->seg[side] + SDC_SEG * i, pl->path[side][i], pl->path[side][i + 1], aA, ac);
        }
        pl->out0[side][n - 1] = sdc_ray_log(pl->lin, pl->A, pl->c, pl->path[side][n - 1], pl->dir[side], 0.0);
        for (i = n - 2; i >= 0; i--)
            pl->out0[side][i] = _acb_hypgeom_sd_logaddexp(pl->out0[side][i + 1],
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
            in[side][i] = _acb_hypgeom_sd_logaddexp(in[side][i - 1],
                sdc_seg_logb(g + SDC_SEG * (i - 1), re[i - 1], re[i], ls[i - 1], ls[i], K));
        outK[side][n - 1] = sdc_ray_log(pl->lin, pl->A, pl->c, pl->path[side][n - 1], pl->dir[side], K);
        for (i = n - 2; i >= 0; i--)
            outK[side][i] = _acb_hypgeom_sd_logaddexp(outK[side][i + 1],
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
            r0 = fmin(r0, pl->airy ? pow(K / (6.0 * adl), 1.0 / 3.0) : K / (2.0 * adl));
        r0 = fmax(r0, 1e-150);

        for (it = 0; it < 30; it++)
        {
            double r2 = r0 * r0, r3 = r2 * r0, r4 = r2 * r2, r5 = r4 * r0, rn;
            /* (r d/dr of the terms of log M; for the Airy kernel
               2 adl r^3 / q in place of 2 adl r / q) */
            double fd = pl->airy ? 2.0 * adl * r3 * (3.0 - r2) : 2.0 * adl * r0 * (1.0 + r2);
            double dfd = pl->airy ? 2.0 * adl * (9.0 * r2 - 5.0 * r4) : 2.0 * adl * (1.0 + 3.0 * r2);
            q = 1.0 - r2;
            f = (8.0 * aA * r4 + 10.0 * anu * r5 + fd) / (q * q)
                + 2.0 * r2 / q - K;
            df = (32.0 * aA * r3 + 50.0 * anu * r4 + dfd) / (q * q)
                + 4.0 * r0 * (8.0 * aA * r4 + 10.0 * anu * r5 + fd) / (q * q * q)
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
            lM = sdc_logM(aA, anu, adl, pl->airy, r);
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
#define SDC_E3(i) (lM + lK + _acb_hypgeom_sd_logaddexp(pl->out0[side][i], outK[side][i] - K * lr))
                /* the first i in [imin, imax] with e1 >= e3 (or imax) */
                if (pl->imin[side] > imax)
                    continue;
                lo = FLINT_MAX(pl->imin[side], 1);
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
                cand[1] = FLINT_MAX(lo - 1, FLINT_MAX(pl->imin[side], 1));
                for (t = 0; t < 2; t++)
                {
                    double e = _acb_hypgeom_sd_logaddexp(SDC_E1(cand[t]), SDC_E3(cand[t]));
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
            bmax = _acb_hypgeom_sd_logaddexp(b[0], b[1]) + log(2.0);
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
_acb_hypgeom_sd_cubic_reaches(cd A, cd nu, cd e, cd e0)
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
        n = sdc_descend(pts, re, 1, cd_make(0.0, 0.0), A, c, j ? cd_neg(g) : g, L, SDC_HG, 40.0, NULL);
        m[j] = (n == 0) ? -1 : sdc_valley_index(c, pts[n - 1]);
    }
    flint_free(pts);
    flint_free(re);
    return (m[0] == m0 && m[1] == m1) || (m[0] == m1 && m[1] == m0);
}

int
_acb_hypgeom_sd_cubic_plan(sdc_plan * pl, cd A, cd nu, cd dl, int airy, cd shint, cd e, cd e0, int pair, double logtol,
    double Vmax, slong Kmax)
{
    double depth = -logtol + 40.0, b, Kest, tdepth;
    slong K;
    int side, ib[2];

    pl->A = A;
    pl->nu = nu;
    pl->dl = dl;
    pl->airy = airy;
    pl->shint = shint;
    pl->lin = airy ? cd_scale(dl, 2.0) : cd_make(0.0, 0.0);
    pl->turn = 0;
    pl->turn_k = 0;
    pl->turn_h = 0.0;
    pl->imin[0] = pl->imin[1] = 1;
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
       rate (2/15) log(|nu|/K) + 1/6 (see _acb_hypgeom_sd_cubic_K_est) */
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
        if (airy ? !sdc_trace_airy(pl, side, side ? e : e0, tdepth, Kest)
                 : !sdc_trace(pl, side, side ? e : e0, tdepth, Kest,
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
_acb_hypgeom_sd_cubic_clear(sdc_plan * pl)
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
sdc_ray_bound(mag_t res, const acb_t lin, const acb_t A, const acb_t c, cd se, cd d, slong k)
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

    /* a1 = Re(q'(s_e) d), q' = lin + 4 A s + 3 c s^2 */
    acb_mul(t, c, s, 64);
    acb_mul_ui(t, t, 3, 64);
    acb_addmul_ui(t, A, 4, 64);
    acb_mul(t, t, s, 64);
    if (lin != NULL)
        acb_add(t, t, lin, 64);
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
    if (lin != NULL)
        acb_addmul(t, lin, s, 64);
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
   |s|^K including the ray.  The bound of each segment is the formula of
   sdc_seg_logb (see above) in mag arithmetic, from balls for Re q and
   log|s| at the vertices (q from the balls lin, A, c at the exact
   vertices): with f the exponent (Re q, or Re q + k log|s|) at the two
   ends, the integral is at most l e^C times the mean of e^f over the
   chord, which increases with f0 and f1 and is at most
   e^(max(f0, f1)) min(1, 1 / |f1 - f0|); so it is at most l e^C
   max(e^(f0+), e^(f1+)) / max(1, |f1 - f0|-), with upper bounds f+ of
   the balls and a lower bound of |f1 - f0| over the balls.  (This was in
   double precision with slacks for the rounding, as for the plan.)  Also
   certifies the valley index of the final ray, which the moments use. */

/* res = e^x from above, for the ball x */
static void
sdc_mag_exp_arb(mag_t res, const arb_t x)
{
    arf_t u;
    mag_t t;

    if (!arb_is_finite(x))
    {
        mag_inf(res);
        return;
    }
    arf_init(u);
    mag_init(t);
    arb_get_ubound_arf(u, x, MAG_BITS);
    if (arf_sgn(u) >= 0)
    {
        arf_get_mag(t, u);
        mag_exp(res, t);
    }
    else
    {
        arf_neg(u, u);
        arf_get_mag_lower(t, u);
        mag_expinv(res, t);
    }
    arf_clear(u);
    mag_clear(t);
}

/* res = 1 / max(1, |x - y|) from above, for balls x, y */
static void
sdc_mag_inv_diff(mag_t res, const arb_t x, const arb_t y, arb_t t)
{
    arb_sub(t, x, y, 53);
    arb_get_mag_lower(res, t);
    if (mag_cmp_2exp_si(res, 0) <= 0)
        mag_one(res);
    else
        mag_inv(res, res);
}

/* whether the direction d of the final ray is certified to be in the
   valley m of (3c)^(1/3) s (principal root): Re((3c)^(1/3) d
   e^(-i (pi/3 + 2 pi m / 3))) > 0.  With the decay -Re(c d^3) > 0,
   which sdc_ray_bound certifies, d is within pi/6 of the direction of
   one valley, and those of the other two are more than pi/2 away. */
static int
sdc_valley_check(const acb_t c, cd d, int m)
{
    acb_t t, w;
    int ok;

    if (m < 0)
        return 0;

    acb_init(t); acb_init(w);
    acb_mul_ui(t, c, 3, 64);
    acb_root_ui(t, t, 3, 64);
    acb_set_si(w, -(1 + 2 * m));
    acb_div_ui(w, w, 3, 64);
    acb_exp_pi_i(w, w, 64);
    acb_mul(t, t, w, 64);
    arb_set_d(acb_realref(w), d.re);
    arb_set_d(acb_imagref(w), d.im);
    acb_mul(t, t, w, 64);
    ok = arb_is_positive(acb_realref(t));
    acb_clear(t); acb_clear(w);
    return ok;
}

static int
sdc_path_bounds(mag_t in, mag_t out0, mag_t outK, const sdc_plan * pl, int side,
    const acb_t lin, const acb_t A, const acb_t c, slong K)
{
    int n = pl->npath[side], iW = pl->iW[side], i, ok = 0;
    const cd * p = pl->path[side];
    arb_ptr re, fk;
    mag_ptr eq, ef, ab, abl;
    mag_t aA, ac, len, mx, C, eC, b0, b1, b2, t1, t2, dm;
    arb_t t, x0, y0, x1, y1, cr;
    acb_t s, v, Ar, cr3, lr;
    slong wp = 53;

    re = _arb_vec_init(n);
    fk = _arb_vec_init(n);
    eq = _mag_vec_init(n);
    ef = _mag_vec_init(n);
    ab = _mag_vec_init(n);
    abl = _mag_vec_init(n);
    mag_init(aA); mag_init(ac); mag_init(len); mag_init(mx); mag_init(C); mag_init(eC);
    mag_init(b0); mag_init(b1); mag_init(b2); mag_init(t1); mag_init(t2); mag_init(dm);
    arb_init(t); arb_init(x0); arb_init(y0); arb_init(x1); arb_init(y1); arb_init(cr);
    acb_init(s); acb_init(v); acb_init(Ar); acb_init(cr3); acb_init(lr);

    if (!sdc_valley_check(c, pl->dir[side], pl->valley[side]))
        goto cleanup;

    acb_get_mag(aA, A);
    acb_get_mag(ac, c);
    if (!mag_is_finite(aA) || !mag_is_finite(ac))
        goto cleanup;
    /* (the coefficients rounded to the working precision: cheaper
       products at the vertices) */
    acb_set_round(Ar, A, wp);
    acb_mul_2exp_si(Ar, Ar, 1);
    acb_set_round(cr3, c, wp);
    if (lin != NULL)
        acb_set_round(lr, lin, wp);

    /* at the vertices: Re q(s) = Re(lin s + 2 A s^2 + c s^3), e^(Re q),
       |s| from above and below, and Re q + K log|s|, e^(...) */
    for (i = 0; i < n; i++)
    {
        arb_set_d(acb_realref(s), p[i].re);
        arb_set_d(acb_imagref(s), p[i].im);
        acb_mul(v, cr3, s, wp);
        acb_add(v, v, Ar, wp);
        acb_mul(v, v, s, wp);
        if (lin != NULL)
            acb_add(v, v, lr, wp);
        acb_mul(v, v, s, wp);
        arb_swap(re + i, acb_realref(v));
        if (!arb_is_finite(re + i))
            goto cleanup;
        sdc_mag_exp_arb(eq + i, re + i);
        acb_abs(t, s, wp);
        arb_get_mag(ab + i, t);
        arb_get_mag_lower(abl + i, t);
        if (K > 0 && arb_is_positive(t))
        {
            arb_log(t, t, wp);
            arb_mul_si(t, t, K, wp);
            arb_add(fk + i, re + i, t, wp);
            sdc_mag_exp_arb(ef + i, fk + i);
        }
        else
        {
            arb_indeterminate(fk + i);
            mag_inf(ef + i);
        }
    }

    /* in: segments 0..iW-1; out: segments iW..n-2 and the ray */
    mag_zero(in);
    mag_zero(out0);
    mag_zero(outK);
    for (i = 0; i + 1 < n; i++)
    {
        /* l = |s1 - s0| from above (|fl(x1 - x0)| (1 + 2^-51) from
           above, rounded: at least |x1 - x0|) */
        mag_set_d(t1, fabs(p[i + 1].re - p[i].re) * (1.0 + ldexp(1.0, -51)));
        mag_set_d(t2, fabs(p[i + 1].im - p[i].im) * (1.0 + ldexp(1.0, -51)));
        mag_hypot(len, t1, t2);
        mag_max(mx, ab + i, ab + i + 1);

        /* e^C, C = l^2 (4|A| + 6|c| max|s|) / 8 */
        mag_mul(C, ac, mx);
        mag_mul_ui(C, C, 6);
        mag_mul_ui(t1, aA, 4);
        mag_add(C, C, t1);
        mag_mul(C, C, len);
        mag_mul(C, C, len);
        mag_mul_2exp_si(C, C, -3);
        mag_exp(eC, C);

        /* b0: f = Re q */
        mag_max(b0, eq + i, eq + i + 1);
        sdc_mag_inv_diff(t1, re + i, re + i + 1, t);
        mag_mul(b0, b0, t1);
        mag_mul(b0, b0, len);
        mag_mul(b0, b0, eC);

        if (i >= iW)
            mag_add(out0, out0, b0);

        if (K > 0)
        {
            /* |s|^K <= max(|s0|, |s1|)^K */
            mag_pow_ui(b1, mx, K);
            mag_mul(b1, b1, b0);

            /* f = Re q + K log|s|, curvature + K l^2 / (8 m^2), m the
               distance of the segment from 0: at least that of its line,
               |s1 x s0| / l, and min(|s0|, |s1|) if the foot of the
               perpendicular is outside the segment ((s1 - s0) . s0 > 0
               or (s1 - s0) . s1 < 0) */
            if (mag_is_finite(ef + i) && mag_is_finite(ef + i + 1))
            {
                arb_set_d(x0, p[i].re);
                arb_set_d(y0, p[i].im);
                arb_set_d(x1, p[i + 1].re);
                arb_set_d(y1, p[i + 1].im);
                arb_mul(cr, x1, y0, 2 * wp + 4);
                arb_submul(cr, y1, x0, 2 * wp + 4);
                arb_get_mag_lower(dm, cr);
                mag_div_lower(dm, dm, len);
                /* x1, y1 -> (s1 - s0); t = (s1 - s0) . s0; cr = (s1 - s0) . s1 */
                arb_sub(x1, x1, x0, wp);
                arb_sub(y1, y1, y0, wp);
                arb_mul(t, x1, x0, wp);
                arb_addmul(t, y1, y0, wp);
                arb_add(x0, x0, x1, wp);
                arb_add(y0, y0, y1, wp);
                arb_mul(cr, x1, x0, wp);
                arb_addmul(cr, y1, y0, wp);
                if (arb_is_positive(t) || arb_is_negative(cr))
                {
                    mag_min(t1, abl + i, abl + i + 1);
                    mag_max(dm, dm, t1);
                }

                if (!mag_is_zero(dm))
                {
                    mag_div(t1, len, dm);
                    mag_mul(t1, t1, t1);
                    mag_mul_ui(t1, t1, K);
                    mag_mul_2exp_si(t1, t1, -3);
                    mag_exp(t1, t1);
                    mag_mul(t1, t1, eC);
                    mag_mul(t1, t1, len);
                    mag_max(b2, ef + i, ef + i + 1);
                    mag_mul(b2, b2, t1);
                    sdc_mag_inv_diff(t1, fk + i, fk + i + 1, t);
                    mag_mul(b2, b2, t1);
                    mag_min(b1, b1, b2);
                }
            }
        }
        else
        {
            mag_set(b1, b0);
        }

        if (i < iW)
            mag_add(in, in, b1);
        else
            mag_add(outK, outK, b1);
    }

    if (!sdc_ray_bound(t1, lin, A, c, p[n - 1], pl->dir[side], 0))
        goto cleanup;
    mag_add(out0, out0, t1);
    if (!sdc_ray_bound(t1, lin, A, c, p[n - 1], pl->dir[side], K))
        goto cleanup;
    mag_add(outK, outK, t1);
    ok = mag_is_finite(in) && mag_is_finite(out0) && mag_is_finite(outK);

cleanup:
    _arb_vec_clear(re, n);
    _arb_vec_clear(fk, n);
    _mag_vec_clear(eq, n);
    _mag_vec_clear(ef, n);
    _mag_vec_clear(ab, n);
    _mag_vec_clear(abl, n);
    mag_clear(aA); mag_clear(ac); mag_clear(len); mag_clear(mx); mag_clear(C); mag_clear(eC);
    mag_clear(b0); mag_clear(b1); mag_clear(b2); mag_clear(t1); mag_clear(t2); mag_clear(dm);
    arb_clear(t); arb_clear(x0); arb_clear(y0); arb_clear(x1); arb_clear(y1); arb_clear(cr);
    acb_clear(s); acb_clear(v); acb_clear(Ar); acb_clear(cr3); acb_clear(lr);
    return ok;
}

/* 0F1(; m/3; z) = sum_k z^k / ((m/3)_k k!) for rational z = p/q and
   m = 1, 2, 4, 5, by binary splitting of the term ratio
   3p / (q (k+1) (3k+m)), with the tail after N terms bounded by
   |t_N| / (1 - |r(N)|) (the ratios decrease in modulus) */
static void
sdc_0f1_rec(fmpz_t P, fmpz_t Q, fmpz_t T, const fmpz_t p3, const fmpz_t q, slong m, slong a, slong b)
{
    if (b - a == 1)
    {
        fmpz_set(P, p3);
        fmpz_mul_si(Q, q, a + 1);
        fmpz_mul_si(Q, Q, 3 * a + m);
        fmpz_set(T, Q);
    }
    else
    {
        fmpz_t P2, Q2, T2;
        slong c = a + (b - a) / 2;
        fmpz_init(P2); fmpz_init(Q2); fmpz_init(T2);
        sdc_0f1_rec(P, Q, T, p3, q, m, a, c);
        sdc_0f1_rec(P2, Q2, T2, p3, q, m, c, b);
        fmpz_mul(T, T, Q2);
        fmpz_addmul(T, P, T2);
        fmpz_mul(P, P, P2);
        fmpz_mul(Q, Q, Q2);
        fmpz_clear(P2); fmpz_clear(Q2); fmpz_clear(T2);
    }
}

static void
sdc_0f1_bs(arb_t res, const fmpq_t z, slong m, slong prec)
{
    fmpz_t P, Q, T, p3;
    double lz, lt = 0.0, mx = 0.0;
    slong N, k;
    mag_t t, u;

    if (fmpz_is_zero(fmpq_numref(z)))
    {
        arb_one(res);
        return;
    }

    fmpz_init(p3);
    fmpz_abs(p3, fmpq_numref(z));
    lz = fmpz_dlog(p3) - fmpz_dlog(fmpq_denref(z)) + log(3.0);
    if (!(lz < 1e6))
    {
        arb_indeterminate(res);
        fmpz_clear(p3);
        return;
    }

    /* N: the terms below 2^-prec times the largest, with ratio < 1/2 */
    for (k = 0; ; k++)
    {
        double lr = lz - log((double) (k + 1)) - log(3.0 * k + m);
        lt += lr;
        mx = fmax(mx, lt);
        if (lr < -0.7 && lt < mx - (prec + 20) * 0.6931471805599453)
            break;
    }
    N = k + 1;

    fmpz_init(P); fmpz_init(Q); fmpz_init(T);
    mag_init(t); mag_init(u);
    fmpz_mul_ui(p3, fmpq_numref(z), 3);
    sdc_0f1_rec(P, Q, T, p3, fmpq_denref(z), m, 0, N);
    arb_set_fmpz(res, T);
    arb_div_fmpz(res, res, Q, prec);

    /* the tail: |t_N| / (1 - |r(N)|) with |t_N| = |P / Q| */
    mag_set_fmpz(t, P);
    mag_set_fmpz_lower(u, Q);
    mag_div(t, t, u);
    {
        fmpz_t a, b;
        fmpz_init(a); fmpz_init(b);
        fmpz_mul_si(b, fmpq_denref(z), N + 1);
        fmpz_mul_si(b, b, 3 * N + m);
        fmpz_abs(a, p3);
        mag_set_fmpz(u, a);
        {
            mag_t v;
            mag_init(v);
            mag_set_fmpz_lower(v, b);
            mag_div(u, u, v);        /* |r(N)| */
            mag_one(v);
            mag_sub_lower(u, v, u);  /* 1 - |r(N)| */
            mag_clear(v);
        }
        mag_div(t, t, u);
        fmpz_clear(a); fmpz_clear(b);
    }
    arb_add_error_mag(res, t);

    fmpz_clear(P); fmpz_clear(Q); fmpz_clear(T); fmpz_clear(p3);
    mag_clear(t); mag_clear(u);
}

/* the bits lost in the 0F1 series for Ai at |X| (at most): their terms
   reach e^((2/3) |X|^(3/2)), against e^(-(2/3) |X|^(3/2)) for Ai(X) */
static double
sdc_airy_cancel_bits(const acb_t X)
{
    mag_t m;
    double x;
    mag_init(m);
    acb_get_mag(m, X);
    x = mag_get_d(m);
    mag_clear(m);
    if (!(x < 1e100))
        return HUGE_VAL;
    return (4.0 / 3.0) * pow(x, 1.5) / 0.6931471805599453;
}

/* Ai(zeta), Ai'(zeta) for zeta = -w^j lin / (4 nu)^(1/3) (w = e^(2 pi i/3),
   computed here at the working precision), zeta^3 = 9 z, z rational:
   Ai = c1 F(2/3) - c2 zeta F(4/3), Ai' = c1 (zeta^2 / 2) F(5/3) - c2 F(1/3)
   with F(b) = 0F1(; b; z), c1 = Ai(0) = 3^(-2/3) / Gamma(2/3) and
   c2 = -Ai'(0) = 3^(-1/3) / Gamma(1/3) (and F(1/3) = F(4/3) + (9z/4) F(7/3)
   for the derivative of zeta F(4/3)); the sums by binary splitting at the
   working precision raised by the cancellation, measured and then
   repeated once if needed */
static void
sdc_airy_rational(acb_t ai, acb_t aip, int j, const acb_t lin, const acb_t nu, const fmpq_t z,
    double cancel, slong prec)
{
    arb_t f23, f43, f53, f13, c1, c2, t;
    acb_t u, v, zeta;
    slong wp = prec + 30 + (slong) fmin(cancel, 1e9), iter;

    arb_init(f23); arb_init(f43); arb_init(f53); arb_init(f13);
    arb_init(c1); arb_init(c2); arb_init(t);
    acb_init(u); acb_init(v); acb_init(zeta);

    for (iter = 0; iter < 2; iter++)
    {
        fmpq_t q;
        slong acc;

        /* zeta = -w^j lin / (4 nu)^(1/3) */
        acb_mul_2exp_si(v, nu, 2);
        acb_root_ui(v, v, 3, wp);
        acb_div(zeta, lin, v, wp);
        acb_neg(zeta, zeta);
        acb_set_si(v, 2 * j);
        acb_div_ui(v, v, 3, wp);
        acb_exp_pi_i(v, v, wp);
        acb_mul(zeta, zeta, v, wp);

        fmpq_init(q);
        sdc_0f1_bs(f23, z, 2, wp);
        sdc_0f1_bs(f43, z, 4, wp);
        sdc_0f1_bs(f53, z, 5, wp);
        sdc_0f1_bs(f13, z, 1, wp);

        /* c1 = 3^(-2/3) / Gamma(2/3), c2 = 3^(-1/3) / Gamma(1/3) */
        fmpq_set_si(q, 2, 3);
        arb_gamma_fmpq(c1, q, wp);
        arb_set_ui(t, 3);
        arb_root_ui(t, t, 3, wp);
        arb_mul(c2, c1, t, wp);
        arb_mul(c2, c2, t, wp);
        arb_inv(c1, c2, wp);                 /* 1 / (3^(2/3) Gamma(2/3)) */
        fmpq_set_si(q, 1, 3);
        arb_gamma_fmpq(c2, q, wp);
        arb_mul(c2, c2, t, wp);
        arb_inv(c2, c2, wp);                 /* 1 / (3^(1/3) Gamma(1/3)) */
        fmpq_clear(q);

        acb_mul_arb(u, zeta, f43, wp);
        acb_mul_arb(u, u, c2, wp);
        acb_neg(u, u);
        arb_mul(t, c1, f23, wp);
        acb_add_arb(ai, u, t, wp);

        acb_mul(u, zeta, zeta, wp);
        acb_mul_arb(u, u, f53, wp);
        acb_mul_arb(u, u, c1, wp);
        acb_mul_2exp_si(u, u, -1);
        arb_mul(t, c2, f13, wp);
        acb_sub_arb(aip, u, t, wp);

        acc = FLINT_MIN(acb_rel_accuracy_bits(ai), acb_rel_accuracy_bits(aip));
        if (acc >= prec || iter == 1 || acc < -10 * prec)
            break;
        wp += (prec - acc) + 20;
    }

    arb_clear(f23); arb_clear(f43); arb_clear(f53); arb_clear(f13);
    arb_clear(c1); arb_clear(c2); arb_clear(t);
    acb_clear(u); acb_clear(v); acb_clear(zeta);
}

/* M_0, M_1 over the contour from valley m1 to valley m2; also the
   constants u = -1/(3c), b = -4A/(3c) of the recurrence
   M_(k+2) = u k M_(k-1) + b M_(k+1) (+ bl M_k with the linear term of
   the kernel, lin != NULL, bl = -lin/(3c): with s = sigma - h, the
   linear coefficient in sigma is lin - 4A^2/(3c), so that X gains
   -lin/(3c)^(1/3) and q_c gains -lin h) */
static void
sdc_moments01(acb_ptr M, acb_t u, acb_t b, acb_t bl, const acb_t lin, const acb_t A, const acb_t nu,
    int m1, int m2, slong prec)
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
    if (bl != NULL)
        acb_zero(bl);
    if (lin != NULL)
    {
        acb_div(v, lin, cr, prec);
        acb_sub(X, X, v, prec);           /* X - lin / (3c)^(1/3) */
        acb_submul(qc, lin, h, prec);     /* q_c - lin h */
        if (bl != NULL)
            acb_mul(bl, lin, u, prec);    /* -lin / (3c) */
    }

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
    /* (for the Airy kernel with exact rational data, A = 0, at high
       precision: X^3 = -lin^3 / (3c) is rational, and the 0F1 series
       run by binary splitting, at the precision raised by their
       cancellation (measured: up to 4 times the precision, with fewer
       terms than acb_hypgeom_airy at the irrational point: 3 against
       7 s for X ~ -1350 at 10^5 bits)) */
    if (lin != NULL && prec >= 4000 && acb_is_zero(A) && acb_is_exact(lin) && acb_is_exact(nu)
        && sdc_airy_cancel_bits(X) < 4.0 * prec
        && arb_is_zero(acb_imagref(lin)) && arb_is_zero(acb_imagref(nu)) && !arb_is_zero(acb_realref(nu))
        && arf_bits(arb_midref(acb_realref(lin))) < prec / 16 && arf_bits(arb_midref(acb_realref(nu))) < prec / 16)
    {
        fmpq_t zq, nq;
        fmpq_init(zq); fmpq_init(nq);
        /* z = X^3 / 9 = -lin^3 / (27 c) = -lin^3 / (36 nu) */
        arf_get_fmpq(zq, arb_midref(acb_realref(lin)));
        arf_get_fmpq(nq, arb_midref(acb_realref(nu)));
        fmpq_pow_si(zq, zq, 3);
        fmpq_div(zq, zq, nq);
        {
            fmpz_t d36;
            fmpz_init_set_si(d36, -36);
            fmpq_div_fmpz(zq, zq, d36);
            fmpz_clear(d36);
        }
        sdc_airy_rational(ai, aip, j, lin, nu, zq, sdc_airy_cancel_bits(X), prec);
        fmpq_clear(zq); fmpq_clear(nq);
    }
    else
    {
        slong acc;

        acb_hypgeom_airy(ai, aip, NULL, NULL, z, prec);
        /* (the Airy functions can lose bits to cancellation at complex
           arguments of moderate size: once more with the deficit) */
        acc = FLINT_MIN(acb_rel_accuracy_bits(ai), acb_rel_accuracy_bits(aip));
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

/* sum_(k<K) rho_k M_k (the moments M_k over the contour from valley m1
   to valley m2), with rho_k a series in e of length m: for m = 1 (the
   values) each step of rho is one dot product with the coefficients
   -4 nu, -4A, 8 nu, 1 - k + 8A, 2 dl, 2k, 2 dl of rho_(k-6), ..., rho_k
   (dl = NULL for 0; for the Airy kernel (airy, A = 0), -4 nu, 0,
   8 nu - 2 dl, 1 - k, 6 dl, 2k, 0); for m > 1 with the terms
   - 2e (rho_k - rho_(k-2)) of the jets.  In blocks: rho by its recurrence
   seven terms back and the moments by theirs three back in windows, so
   that the memory is that of a block rather than of K terms at full
   precision (J of order 2^20 (11 + 3i) / 8 at the turning point, len 2,
   10^5 bits, ran out of 8 GB) */
#define SDC_STREAM_BLOCK 256

static void
sdc_sum_stream(acb_ptr S, slong m, const acb_t A, const acb_t nu, const acb_t dl, int airy,
    const acb_t lin, int m1, int m2, slong K, slong prec)
{
    acb_ptr cf, Rw, Mw, M01, T;
    acb_t a8, x, u, b, bl, uk;
    slong len, k0, k1, kk, k, n, i, j, B = SDC_STREAM_BLOCK;

    cf = _acb_vec_init(7);
    Rw = _acb_vec_init((B + 7) * m);     /* row kk - k0 + 7: rho_kk */
    Mw = _acb_vec_init(B + 3);           /* row kk - k0 + 3: M_kk */
    M01 = _acb_vec_init(2);
    T = _acb_vec_init(m);
    acb_init(a8); acb_init(x); acb_init(u); acb_init(b); acb_init(bl); acb_init(uk);

    len = (dl == NULL) ? 6 : 7;
    acb_mul_2exp_si(cf + 0, nu, 2);
    acb_neg(cf + 0, cf + 0);
    acb_mul_2exp_si(cf + 1, A, 2);
    acb_neg(cf + 1, cf + 1);
    acb_mul_2exp_si(cf + 2, nu, 3);
    acb_mul_2exp_si(a8, A, 3);
    if (dl != NULL && airy)
    {
        acb_submul_ui(cf + 2, dl, 2, prec);
        acb_mul_ui(cf + 4, dl, 6, prec);
        len = 6;
    }
    else if (dl != NULL)
    {
        acb_mul_2exp_si(cf + 4, dl, 1);
        acb_mul_2exp_si(cf + 6, dl, 1);
    }

    sdc_moments01(M01, u, b, bl, lin, A, nu, m1, m2, prec);
    _acb_vec_zero(S, m);

#define RW(kk) (Rw + ((kk) - k0 + 7) * m)
#define MW(kk) (Mw + ((kk) - k0 + 3))
    for (k0 = 0; k0 < K; k0 = k1)
    {
        k1 = FLINT_MIN(K, k0 + B);

        for (kk = k0; kk < k1; kk++)
        {
            acb_ptr t = RW(kk);

            _acb_vec_zero(t, m);
            if (kk == 0)
            {
                acb_one(t);
            }
            else
            {
                /* (k + 1) rho_(k+1) from rho_(k-6), ..., rho_k */
                k = kk - 1;
                acb_set_si(cf + 3, 1 - k);
                acb_add(cf + 3, cf + 3, a8, prec);
                acb_set_si(cf + 5, 2 * k);
                for (i = 0; i < len; i++)
                    if (!acb_is_zero(cf + i))
                        _acb_vec_scalar_addmul(t, RW(k - 6 + i), m, cf + i, prec);
                /* - 2e (rho_k - rho_(k-2)) */
                for (j = 1; j < m; j++)
                {
                    acb_sub(x, RW(k) + j - 1, RW(k - 2) + j - 1, prec);
                    acb_mul_2exp_si(x, x, 1);
                    acb_sub(t + j, t + j, x, prec);
                }
                _acb_vec_scalar_div_ui(t, t, m, k + 1, prec);
            }

            /* M_(k+2) = u k M_(k-1) + b M_(k+1) + bl M_k */
            if (kk < 2)
                acb_set(MW(kk), M01 + kk);
            else
            {
                k = kk - 2;
                acb_mul(x, b, MW(k + 1), prec);
                if (lin != NULL)
                    acb_addmul(x, bl, MW(k), prec);
                if (k >= 1)
                {
                    acb_mul_ui(uk, u, k, prec);
                    acb_addmul(x, uk, MW(k - 1), prec);
                }
                acb_swap(MW(kk), x);
            }
        }

        n = k1 - k0;
        for (j = 0; j < m; j++)
        {
            acb_dot(T + j, S + j, 0, RW(k0) + j, m, MW(k0), 1, n, prec);
            acb_swap(S + j, T + j);
        }

        /* the windows: the last seven rho and three moments */
        if (k1 < K)
        {
            for (i = 0; i < 7; i++)
                _acb_vec_swap(Rw + i * m, Rw + (n + i) * m, m);
            for (i = 0; i < 3; i++)
                acb_swap(Mw + i, Mw + n + i);
        }
    }
#undef RW
#undef MW

    _acb_vec_clear(cf, 7);
    _acb_vec_clear(Rw, (B + 7) * m);
    _acb_vec_clear(Mw, B + 3);
    _acb_vec_clear(M01, 2);
    _acb_vec_clear(T, m);
    acb_clear(a8); acb_clear(x); acb_clear(u); acb_clear(b); acb_clear(bl); acb_clear(uk);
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

/* Binary splitting for the Airy kernel q = 2 dl s + c s^3 at the turning
   point (A = 0, nu = P/Q, dl = D/Q real rational).  The moments no
   longer decouple: 4 nu M_(k+3) = -((k+1) M_k + 2 dl M_(k+1)), order 3,
   and rho has order 7, so the state of the sum is a tensor product.
   But the step is T_k (x) U_k, whose products stay Kronecker: a block
   [a, b) is A = T_(b-1) ... T_a (7 x 7, over dA), B = U_(b-1) ... U_a
   (3 x 3, over dB) and the bilinear accumulator W = sum_k A_k^T e_0 e_0^T
   B_k (7 x 3, over dA dB, with A_k, B_k the products over [a, k)), so
   that the block adds x^T W y to the sum for the states x (rho_k, ...,
   rho_(k-6)) and y (M_k, M_(k+1), M_(k+2)) at its start.  Two blocks
   combine by W = W1 dA2 dB2 + A1^T W2 B1: about 580 multiplications
   against 392 for the 7 x 7 product with the sum row at A = 0 (and 9261
   for the 21 x 21 tensor matrices). */

typedef struct
{
    fmpz_mat_t A, B, W;
    fmpz_t dA, dB;
}
sdc_bsa_node;

static void
sdc_bsa_node_init(sdc_bsa_node * N)
{
    fmpz_mat_init(N->A, 7, 7);
    fmpz_mat_init(N->B, 3, 3);
    fmpz_mat_init(N->W, 7, 3);
    fmpz_init(N->dA);
    fmpz_init(N->dB);
}

static void
sdc_bsa_node_clear(sdc_bsa_node * N)
{
    fmpz_mat_clear(N->A);
    fmpz_mat_clear(N->B);
    fmpz_mat_clear(N->W);
    fmpz_clear(N->dA);
    fmpz_clear(N->dB);
}

/* the step k: rho row (0, 2kQ, 6D, (1-k) Q, 8P - 2D, 0, -4P), shifts
   (k+1) Q, over (k+1) Q; moments (M_k, M_k+1, M_k+2) -> (M_k+1, M_k+2,
   -((k+1) Q M_k + 2D M_k+1) / (4P)), over 4P; W = dA dB e_0 e_0^T */
static void
sdc_bsa_leaf(sdc_bsa_node * N, slong k, const sdc_bs_ctx * ctx)
{
    slong i;

    fmpz_mat_zero(N->A);
    fmpz_mat_zero(N->B);
    fmpz_mat_zero(N->W);
    fmpz_mul_si(fmpz_mat_entry(N->A, 0, 1), ctx->Q, 2 * k);
    fmpz_mul_si(fmpz_mat_entry(N->A, 0, 2), ctx->D, 6);
    fmpz_mul_si(fmpz_mat_entry(N->A, 0, 3), ctx->Q, 1 - k);
    fmpz_mul_si(fmpz_mat_entry(N->A, 0, 4), ctx->P, 8);
    fmpz_submul_si(fmpz_mat_entry(N->A, 0, 4), ctx->D, 2);
    fmpz_mul_si(fmpz_mat_entry(N->A, 0, 6), ctx->P, -4);
    for (i = 1; i < 7; i++)
        fmpz_mul_si(fmpz_mat_entry(N->A, i, i - 1), ctx->Q, k + 1);
    fmpz_mul_si(N->dA, ctx->Q, k + 1);

    fmpz_mul_si(fmpz_mat_entry(N->B, 0, 1), ctx->P, 4);
    fmpz_mul_si(fmpz_mat_entry(N->B, 1, 2), ctx->P, 4);
    fmpz_mul_si(fmpz_mat_entry(N->B, 2, 0), ctx->Q, -(k + 1));
    fmpz_mul_si(fmpz_mat_entry(N->B, 2, 1), ctx->D, -2);
    fmpz_mul_si(N->dB, ctx->P, 4);

    fmpz_mul(fmpz_mat_entry(N->W, 0, 0), N->dA, N->dB);
}

/* N1 = the block N1 followed by N2 */
static void
sdc_bsa_combine(sdc_bsa_node * N1, const sdc_bsa_node * N2)
{
    fmpz_mat_t T, U, V, X;

    fmpz_mat_init(T, 7, 3);
    fmpz_mat_init(U, 7, 3);
    fmpz_mat_init(V, 7, 7);
    fmpz_mat_init(X, 3, 3);

    fmpz_mat_transpose(V, N1->A);
    fmpz_mat_mul(T, V, N2->W);
    fmpz_mat_mul(U, T, N1->B);
    fmpz_mat_scalar_mul_fmpz(N1->W, N1->W, N2->dA);
    fmpz_mat_scalar_mul_fmpz(N1->W, N1->W, N2->dB);
    fmpz_mat_add(N1->W, N1->W, U);

    if (FLINT_MIN(FLINT_ABS(fmpz_mat_max_bits(N2->A)), FLINT_ABS(fmpz_mat_max_bits(N1->A))) < 12000
        || !fmpz_mat_mul_fft_small(V, N2->A, N1->A))
        fmpz_mat_mul(V, N2->A, N1->A);
    fmpz_mat_swap(V, N1->A);
    fmpz_mat_mul(X, N2->B, N1->B);
    fmpz_mat_swap(X, N1->B);
    fmpz_mul(N1->dA, N1->dA, N2->dA);
    fmpz_mul(N1->dB, N1->dB, N2->dB);

    fmpz_mat_clear(T);
    fmpz_mat_clear(U);
    fmpz_mat_clear(V);
    fmpz_mat_clear(X);
}

static void
sdc_bsa_bsplit(sdc_bsa_node * R, const sdc_bs_ctx * ctx, slong a, slong b)
{
    if (b - a == 1)
    {
        sdc_bsa_leaf(R, a, ctx);
    }
    else
    {
        sdc_bsa_node N2;
        slong m = a + (b - a) / 2;
        sdc_bsa_node_init(&N2);
        sdc_bsa_bsplit(R, ctx, a, m);
        sdc_bsa_bsplit(&N2, ctx, m, b);
        sdc_bsa_combine(R, &N2);
        sdc_bsa_node_clear(&N2);
    }
}

/* S0, S1 with sum_(k<K) rho_k M_k = S0 M_0 + S1 M_1: in chunks of a size
   for which the integers stay at about half the precision, applied to
   the state in ball arithmetic: x = e_0, y = (M_0, M_1, M_2) as the
   coefficients of M_0 and M_1 (M_2 = -2D M_0 / (4P)) */
static void
sdc_bsa_sum(arb_t S0, arb_t S1, const sdc_bs_ctx * ctx, slong K, slong prec)
{
    arb_ptr x = _arb_vec_init(7), y = _arb_vec_init(6), t = _arb_vec_init(7), u = _arb_vec_init(6);
    arb_t s, v;
    fmpz_t d;
    sdc_bsa_node C;
    slong l, i, j, m, lb, len;

    arb_init(s); arb_init(v);
    fmpz_init(d);
    sdc_bsa_node_init(&C);

    arb_one(x + 0);
    arb_one(y + 0);
    arb_one(y + 3);
    arb_set_fmpz(y + 4, ctx->D);
    arb_div_fmpz(y + 4, y + 4, ctx->P, prec);
    arb_mul_2exp_si(y + 4, y + 4, -1);
    arb_neg(y + 4, y + 4);
    arb_zero(S0);
    arb_zero(S1);

    /* (the bits per step, from a leaf in the middle) */
    sdc_bsa_leaf(&C, K / 2, ctx);
    lb = FLINT_MAX(FLINT_ABS(fmpz_mat_max_bits(C.A)), (slong) fmpz_bits(C.dB));
    lb = FLINT_MAX(lb, 1);
    len = FLINT_MAX((prec / 2 + 64) / lb, 16);

    for (l = 0; l < K; l += m)
    {
        m = FLINT_MIN(len, K - l);
        sdc_bsa_bsplit(&C, ctx, l, l + m);
        fmpz_mul(d, C.dA, C.dB);

        /* S += x^T W y / (dA dB) */
        for (j = 0; j < 2; j++)
        {
            arb_zero(s);
            for (i = 0; i < 7; i++)
            {
                arb_dot_fmpz(v, NULL, 0, y + j, 2, fmpz_mat_entry(C.W, i, 0), 1, 3, prec);
                arb_addmul(s, v, x + i, prec);
            }
            arb_div_fmpz(s, s, d, prec);
            arb_add(j ? S1 : S0, j ? S1 : S0, s, prec);
        }
        /* x = A x / dA, y = B y / dB */
        for (i = 0; i < 7; i++)
        {
            arb_dot_fmpz(t + i, NULL, 0, x, 1, fmpz_mat_entry(C.A, i, 0), 1, 7, prec);
            arb_div_fmpz(t + i, t + i, C.dA, prec);
        }
        _arb_vec_swap(x, t, 7);
        for (j = 0; j < 2; j++)
            for (i = 0; i < 3; i++)
            {
                arb_dot_fmpz(u + 2 * i + j, NULL, 0, y + j, 2, fmpz_mat_entry(C.B, i, 0), 1, 3, prec);
                arb_div_fmpz(u + 2 * i + j, u + 2 * i + j, C.dB, prec);
            }
        _arb_vec_swap(y, u, 6);
    }

    _arb_vec_clear(x, 7); _arb_vec_clear(y, 6); _arb_vec_clear(t, 7); _arb_vec_clear(u, 6);
    arb_clear(s); arb_clear(v);
    fmpz_clear(d);
    sdc_bsa_node_clear(&C);
}

/*
    The same for Gaussian rational nu = P/Q and dl = D/Q (complex data
    near a turning point): the matrices have Gaussian integer entries,
    stored as pairs of integer matrices (real and imaginary parts) and
    multiplied by three real products, (A + iB)(C + iD) = (AC - BD)
    + i((A + B)(C + D) - AC - BD); the divisions by 4P become
    multiplications by conj(P) over the real 4 |P|^2.
*/

static void
sdcc_mat_mul_real(fmpz_mat_t C, const fmpz_mat_t A, const fmpz_mat_t B)
{
    if (FLINT_MIN(FLINT_ABS(fmpz_mat_max_bits(A)), FLINT_ABS(fmpz_mat_max_bits(B))) < 12000
        || !fmpz_mat_mul_fft_small(C, A, B))
        fmpz_mat_mul(C, A, B);
}

/* (Cr + i Ci) = (Ar + i Ai)(Br + i Bi); C not aliased with A, B */
static void
sdcc_mat_mul(fmpz_mat_t Cr, fmpz_mat_t Ci, const fmpz_mat_t Ar, const fmpz_mat_t Ai,
    const fmpz_mat_t Br, const fmpz_mat_t Bi)
{
    fmpz_mat_t T1, T2, S1, S2;

    fmpz_mat_init(T1, fmpz_mat_nrows(Ar), fmpz_mat_ncols(Br));
    fmpz_mat_init(T2, fmpz_mat_nrows(Ar), fmpz_mat_ncols(Br));
    fmpz_mat_init(S1, fmpz_mat_nrows(Ar), fmpz_mat_ncols(Ar));
    fmpz_mat_init(S2, fmpz_mat_nrows(Br), fmpz_mat_ncols(Br));
    sdcc_mat_mul_real(T1, Ar, Br);
    sdcc_mat_mul_real(T2, Ai, Bi);
    fmpz_mat_add(S1, Ar, Ai);
    fmpz_mat_add(S2, Br, Bi);
    sdcc_mat_mul_real(Ci, S1, S2);
    fmpz_mat_sub(Ci, Ci, T1);
    fmpz_mat_sub(Ci, Ci, T2);
    fmpz_mat_sub(Cr, T1, T2);
    fmpz_mat_clear(T1); fmpz_mat_clear(T2);
    fmpz_mat_clear(S1); fmpz_mat_clear(S2);
}

/* (Ar + i Ai) *= (xr + i xi) */
static void
sdcc_mat_scalar_mul(fmpz_mat_t Ar, fmpz_mat_t Ai, const fmpz_t xr, const fmpz_t xi)
{
    slong i, j;
    fmpz_t t, u;
    fmpz_init(t); fmpz_init(u);
    for (i = 0; i < fmpz_mat_nrows(Ar); i++)
        for (j = 0; j < fmpz_mat_ncols(Ar); j++)
        {
            fmpz * a = fmpz_mat_entry(Ar, i, j), * b = fmpz_mat_entry(Ai, i, j);
            fmpz_mul(t, a, xr);
            fmpz_submul(t, b, xi);
            fmpz_mul(u, a, xi);
            fmpz_addmul(u, b, xr);
            fmpz_swap(a, t);
            fmpz_swap(b, u);
        }
    fmpz_clear(t); fmpz_clear(u);
}

typedef struct
{
    fmpz_t Pr, Pi, Q, Dr, Di;   /* nu = (Pr + i Pi)/Q, dl = (Dr + i Di)/Q */
    fmpz_t P2;                  /* |P|^2 */
    int pass;
}
sdcc_ctx;

typedef struct
{
    fmpz_mat_t Tr, Ti;          /* (d+1) x d */
    fmpz_t qr, qi;              /* the Gaussian integer denominator */
}
sdcc_node;

static void
sdcc_node_init(sdcc_node * N)
{
    fmpz_mat_init(N->Tr, SDC_BS_D + 1, SDC_BS_D);
    fmpz_mat_init(N->Ti, SDC_BS_D + 1, SDC_BS_D);
    fmpz_init(N->qr);
    fmpz_init(N->qi);
}

static void
sdcc_node_clear(sdcc_node * N)
{
    fmpz_mat_clear(N->Tr);
    fmpz_mat_clear(N->Ti);
    fmpz_clear(N->qr);
    fmpz_clear(N->qi);
}

/* (ar + i ai) *= (br + i bi) */
static void
sdcc_gauss_mul(fmpz_t ar, fmpz_t ai, const fmpz_t br, const fmpz_t bi)
{
    fmpz_t t, u;
    fmpz_init(t); fmpz_init(u);
    fmpz_mul(t, ar, br);
    fmpz_submul(t, ai, bi);
    fmpz_mul(u, ar, bi);
    fmpz_addmul(u, ai, br);
    fmpz_swap(ar, t);
    fmpz_swap(ai, u);
    fmpz_clear(t); fmpz_clear(u);
}

/* as sdc_bs_leaf, with the factor -(k0 + 1) Q / (4P) over the Gaussian
   integer denominator 4P prod (Q (k + i + 1)) / (k0 + 1) */
static void
sdcc_leaf(sdcc_node * N, slong m, const sdcc_ctx * ctx)
{
    fmpz_mat_t Lr, Li, Kr, Ki, Ur, Ui;
    fmpz_t den, xr, xi;
    slong i, j, k, d = SDC_BS_D, k0 = 3 * m + ctx->pass;

    fmpz_mat_init(Lr, d, d); fmpz_mat_init(Li, d, d);
    fmpz_mat_init(Kr, d, d); fmpz_mat_init(Ki, d, d);
    fmpz_mat_init(Ur, d, d); fmpz_mat_init(Ui, d, d);
    fmpz_init(den); fmpz_init(xr); fmpz_init(xi);

    fmpz_mat_one(Lr);
    fmpz_one(den);
    for (k = k0; k < k0 + 3; k++)
    {
        /* row 0: (2D, 2kQ, 2D, (1 - k) Q, 8P, 0, -4P); rows i >= 1: Q (k+1) e_(i-1) */
        fmpz_mat_zero(Kr);
        fmpz_mat_zero(Ki);
        fmpz_mul_2exp(fmpz_mat_entry(Kr, 0, 0), ctx->Dr, 1);
        fmpz_mul_2exp(fmpz_mat_entry(Ki, 0, 0), ctx->Di, 1);
        fmpz_mul_2exp(fmpz_mat_entry(Kr, 0, 2), ctx->Dr, 1);
        fmpz_mul_2exp(fmpz_mat_entry(Ki, 0, 2), ctx->Di, 1);
        fmpz_mul_si(fmpz_mat_entry(Kr, 0, 1), ctx->Q, 2 * k);
        fmpz_mul_si(fmpz_mat_entry(Kr, 0, 3), ctx->Q, 1 - k);
        fmpz_mul_si(fmpz_mat_entry(Kr, 0, 4), ctx->Pr, 8);
        fmpz_mul_si(fmpz_mat_entry(Ki, 0, 4), ctx->Pi, 8);
        fmpz_mul_si(fmpz_mat_entry(Kr, 0, 6), ctx->Pr, -4);
        fmpz_mul_si(fmpz_mat_entry(Ki, 0, 6), ctx->Pi, -4);
        for (i = 1; i < d; i++)
            fmpz_mul_ui(fmpz_mat_entry(Kr, i, i - 1), ctx->Q, k + 1);
        sdcc_mat_mul(Ur, Ui, Kr, Ki, Lr, Li);
        fmpz_mat_swap(Ur, Lr);
        fmpz_mat_swap(Ui, Li);
        fmpz_mul(den, den, ctx->Q);
        fmpz_mul_ui(den, den, k + 1);
    }

    /* times -(k0 + 1) Q over the Gaussian 4P den; k0 + 1 divides den */
    fmpz_divexact_ui(den, den, k0 + 1);
    fmpz_mul(xr, den, ctx->Pr);
    fmpz_mul(xi, den, ctx->Pi);
    fmpz_mul_2exp(xr, xr, 2);
    fmpz_mul_2exp(xi, xi, 2);
    fmpz_mat_scalar_mul_fmpz(Lr, Lr, ctx->Q);
    fmpz_mat_scalar_mul_fmpz(Li, Li, ctx->Q);
    fmpz_mat_neg(Lr, Lr);
    fmpz_mat_neg(Li, Li);

    for (i = 0; i < d; i++)
        for (j = 0; j < d; j++)
        {
            fmpz_swap(fmpz_mat_entry(N->Tr, i, j), fmpz_mat_entry(Lr, i, j));
            fmpz_swap(fmpz_mat_entry(N->Ti, i, j), fmpz_mat_entry(Li, i, j));
        }
    for (j = 0; j < d; j++)
    {
        fmpz_zero(fmpz_mat_entry(N->Tr, d, j));
        fmpz_zero(fmpz_mat_entry(N->Ti, d, j));
    }
    fmpz_set(fmpz_mat_entry(N->Tr, d, 0), xr);
    fmpz_set(fmpz_mat_entry(N->Ti, d, 0), xi);
    fmpz_swap(N->qr, xr);
    fmpz_swap(N->qi, xi);

    fmpz_mat_clear(Lr); fmpz_mat_clear(Li);
    fmpz_mat_clear(Kr); fmpz_mat_clear(Ki);
    fmpz_mat_clear(Ur); fmpz_mat_clear(Ui);
    fmpz_clear(den); fmpz_clear(xr); fmpz_clear(xi);
}

/* N1 = N2 N1, as sdc_bs_combine */
static void
sdcc_combine(sdcc_node * N1, const sdcc_node * N2)
{
    fmpz_mat_t Pr, Pi, Rr, Ri;
    slong j, d = SDC_BS_D;

    fmpz_mat_init(Pr, d + 1, d);
    fmpz_mat_init(Pi, d + 1, d);
    fmpz_mat_window_init(Rr, N1->Tr, 0, 0, d, d);
    fmpz_mat_window_init(Ri, N1->Ti, 0, 0, d, d);
    sdcc_mat_mul(Pr, Pi, N2->Tr, N2->Ti, Rr, Ri);
    for (j = 0; j < d; j++)
    {
        /* += q2 (row d of N1) */
        fmpz_addmul(fmpz_mat_entry(Pr, d, j), N2->qr, fmpz_mat_entry(N1->Tr, d, j));
        fmpz_submul(fmpz_mat_entry(Pr, d, j), N2->qi, fmpz_mat_entry(N1->Ti, d, j));
        fmpz_addmul(fmpz_mat_entry(Pi, d, j), N2->qr, fmpz_mat_entry(N1->Ti, d, j));
        fmpz_addmul(fmpz_mat_entry(Pi, d, j), N2->qi, fmpz_mat_entry(N1->Tr, d, j));
    }
    fmpz_mat_window_clear(Rr);
    fmpz_mat_window_clear(Ri);
    fmpz_mat_swap(N1->Tr, Pr);
    fmpz_mat_swap(N1->Ti, Pi);
    fmpz_mat_clear(Pr);
    fmpz_mat_clear(Pi);
    sdcc_gauss_mul(N1->qr, N1->qi, N2->qr, N2->qi);
}

static void
sdcc_bsplit(sdcc_node * R, const sdcc_ctx * ctx, slong a, slong b)
{
    if (b - a == 1)
        sdcc_leaf(R, a, ctx);
    else
    {
        sdcc_node N2;
        slong m = a + (b - a) / 2;
        sdcc_node_init(&N2);
        sdcc_bsplit(R, ctx, a, m);
        sdcc_bsplit(&N2, ctx, m, b);
        sdcc_combine(R, &N2);
        sdcc_node_clear(&N2);
    }
}

/* y = sum_j (Tr + i Ti)[row, j] X_j for complex X = Xr + i Xi */
static void
sdcc_row_dot(acb_t y, const fmpz_mat_t Tr, const fmpz_mat_t Ti, slong row,
    arb_srcptr Xr, arb_srcptr Xi, slong d, slong prec)
{
    arb_t u;
    arb_init(u);
    arb_dot_fmpz(acb_realref(y), NULL, 0, Xr, 1, fmpz_mat_entry(Tr, row, 0), 1, d, prec);
    arb_dot_fmpz(u, NULL, 0, Xi, 1, fmpz_mat_entry(Ti, row, 0), 1, d, prec);
    arb_sub(acb_realref(y), acb_realref(y), u, prec);
    arb_dot_fmpz(acb_imagref(y), NULL, 0, Xr, 1, fmpz_mat_entry(Ti, row, 0), 1, d, prec);
    arb_dot_fmpz(u, NULL, 0, Xi, 1, fmpz_mat_entry(Tr, row, 0), 1, d, prec);
    arb_add(acb_imagref(y), acb_imagref(y), u, prec);
    arb_clear(u);
}

/* as sdc_bs_sum: the sum over the leaves [0, n) from X = e_0, or (2 dl,
   1, 0, ...) in the second pass */
static void
sdcc_sum(acb_t S, const sdcc_ctx * ctx, slong n, slong prec)
{
    arb_ptr Xr, Xi;
    acb_ptr Y;
    acb_t s, Qa;
    sdcc_node C;
    slong l, len, i, d = SDC_BS_D, lb;

    Xr = _arb_vec_init(d);
    Xi = _arb_vec_init(d);
    Y = _acb_vec_init(d);
    acb_init(s); acb_init(Qa);
    sdcc_node_init(&C);

    arb_one(Xr + ctx->pass);
    if (ctx->pass == 1)
    {
        arb_set_fmpz(Xr + 0, ctx->Dr);
        arb_div_fmpz(Xr + 0, Xr + 0, ctx->Q, prec);
        arb_mul_2exp_si(Xr + 0, Xr + 0, 1);
        arb_set_fmpz(Xi + 0, ctx->Di);
        arb_div_fmpz(Xi + 0, Xi + 0, ctx->Q, prec);
        arb_mul_2exp_si(Xi + 0, Xi + 0, 1);
    }
    acb_zero(S);
    acb_one(Qa);

    sdcc_leaf(&C, n / 2, ctx);
    lb = FLINT_MAX(FLINT_MAX(FLINT_ABS(fmpz_mat_max_bits(C.Tr)), FLINT_ABS(fmpz_mat_max_bits(C.Ti))),
        (slong) FLINT_MAX(fmpz_bits(C.qr), fmpz_bits(C.qi)));
    lb = FLINT_MAX(lb, 1);

    for (l = 0; l < n; l += len)
    {
        len = FLINT_MAX((prec / 2 + 64) / lb, 16);
        len = FLINT_MIN(len, n - l);
        sdcc_bsplit(&C, ctx, l, l + len);

        /* (X, S) = (T X, q S + T[d] X) */
        for (i = 0; i < d; i++)
            sdcc_row_dot(Y + i, C.Tr, C.Ti, i, Xr, Xi, d, prec);
        sdcc_row_dot(s, C.Tr, C.Ti, d, Xr, Xi, d, prec);
        {
            acb_t qq;
            acb_init(qq);
            acb_set_fmpz_fmpz(qq, C.qr, C.qi);
            acb_addmul(s, S, qq, prec);
            acb_mul(Qa, Qa, qq, prec);
            acb_clear(qq);
        }
        acb_swap(S, s);
        for (i = 0; i < d; i++)
        {
            arb_swap(Xr + i, acb_realref(Y + i));
            arb_swap(Xi + i, acb_imagref(Y + i));
        }
    }

    acb_div(S, S, Qa, prec);

    _arb_vec_clear(Xr, d);
    _arb_vec_clear(Xi, d);
    _acb_vec_clear(Y, d);
    acb_clear(s); acb_clear(Qa);
    sdcc_node_clear(&C);
}

/* the Airy kernel with Gaussian rational data, as sdc_bsa_*: A (7 x 7, over
   the real dA), B (3 x 3, scaled by conj(P), over the real 4 |P|^2), W
   (7 x 3) */
typedef struct
{
    fmpz_mat_t Ar, Ai, Br, Bi, Wr, Wi;
    fmpz_t dA, dBr, dBi;
}
sdcca_node;

static void
sdcca_node_init(sdcca_node * N)
{
    fmpz_mat_init(N->Ar, 7, 7); fmpz_mat_init(N->Ai, 7, 7);
    fmpz_mat_init(N->Br, 3, 3); fmpz_mat_init(N->Bi, 3, 3);
    fmpz_mat_init(N->Wr, 7, 3); fmpz_mat_init(N->Wi, 7, 3);
    fmpz_init(N->dA); fmpz_init(N->dBr); fmpz_init(N->dBi);
}

static void
sdcca_node_clear(sdcca_node * N)
{
    fmpz_mat_clear(N->Ar); fmpz_mat_clear(N->Ai);
    fmpz_mat_clear(N->Br); fmpz_mat_clear(N->Bi);
    fmpz_mat_clear(N->Wr); fmpz_mat_clear(N->Wi);
    fmpz_clear(N->dA); fmpz_clear(N->dBr); fmpz_clear(N->dBi);
}

static void
sdcca_leaf(sdcca_node * N, slong k, const sdcc_ctx * ctx)
{
    slong i;

    fmpz_mat_zero(N->Ar); fmpz_mat_zero(N->Ai);
    fmpz_mat_zero(N->Br); fmpz_mat_zero(N->Bi);
    fmpz_mat_zero(N->Wr); fmpz_mat_zero(N->Wi);
    /* rho row (0, 2kQ, 6D, (1-k) Q, 8P - 2D, 0, -4P), shifts (k+1) Q */
    fmpz_mul_si(fmpz_mat_entry(N->Ar, 0, 1), ctx->Q, 2 * k);
    fmpz_mul_si(fmpz_mat_entry(N->Ar, 0, 2), ctx->Dr, 6);
    fmpz_mul_si(fmpz_mat_entry(N->Ai, 0, 2), ctx->Di, 6);
    fmpz_mul_si(fmpz_mat_entry(N->Ar, 0, 3), ctx->Q, 1 - k);
    fmpz_mul_si(fmpz_mat_entry(N->Ar, 0, 4), ctx->Pr, 8);
    fmpz_submul_si(fmpz_mat_entry(N->Ar, 0, 4), ctx->Dr, 2);
    fmpz_mul_si(fmpz_mat_entry(N->Ai, 0, 4), ctx->Pi, 8);
    fmpz_submul_si(fmpz_mat_entry(N->Ai, 0, 4), ctx->Di, 2);
    fmpz_mul_si(fmpz_mat_entry(N->Ar, 0, 6), ctx->Pr, -4);
    fmpz_mul_si(fmpz_mat_entry(N->Ai, 0, 6), ctx->Pi, -4);
    for (i = 1; i < 7; i++)
        fmpz_mul_si(fmpz_mat_entry(N->Ar, i, i - 1), ctx->Q, k + 1);
    fmpz_mul_si(N->dA, ctx->Q, k + 1);

    /* moments: B = (0 4P 0; 0 0 4P; -(k+1)Q -2D 0) over the Gaussian 4P */
    fmpz_mul_si(fmpz_mat_entry(N->Br, 0, 1), ctx->Pr, 4);
    fmpz_mul_si(fmpz_mat_entry(N->Bi, 0, 1), ctx->Pi, 4);
    fmpz_mul_si(fmpz_mat_entry(N->Br, 1, 2), ctx->Pr, 4);
    fmpz_mul_si(fmpz_mat_entry(N->Bi, 1, 2), ctx->Pi, 4);
    fmpz_mul_si(fmpz_mat_entry(N->Br, 2, 0), ctx->Q, -(k + 1));
    fmpz_mul_si(fmpz_mat_entry(N->Br, 2, 1), ctx->Dr, -2);
    fmpz_mul_si(fmpz_mat_entry(N->Bi, 2, 1), ctx->Di, -2);
    fmpz_mul_2exp(N->dBr, ctx->Pr, 2);
    fmpz_mul_2exp(N->dBi, ctx->Pi, 2);

    fmpz_mul(fmpz_mat_entry(N->Wr, 0, 0), N->dA, N->dBr);
    fmpz_mul(fmpz_mat_entry(N->Wi, 0, 0), N->dA, N->dBi);
}

/* N1 = the block N1 followed by N2: W = W1 dA2 dB2 + A1^T W2 B1, A = A2 A1, B = B2 B1 */
static void
sdcca_combine(sdcca_node * N1, const sdcca_node * N2)
{
    fmpz_mat_t Tr, Ti, Ur, Ui, Vr, Vi, Xr, Xi;

    fmpz_mat_init(Tr, 7, 3); fmpz_mat_init(Ti, 7, 3);
    fmpz_mat_init(Ur, 7, 3); fmpz_mat_init(Ui, 7, 3);
    fmpz_mat_init(Vr, 7, 7); fmpz_mat_init(Vi, 7, 7);
    fmpz_mat_init(Xr, 3, 3); fmpz_mat_init(Xi, 3, 3);

    fmpz_mat_transpose(Vr, N1->Ar);
    fmpz_mat_transpose(Vi, N1->Ai);
    sdcc_mat_mul(Tr, Ti, Vr, Vi, N2->Wr, N2->Wi);
    sdcc_mat_mul(Ur, Ui, Tr, Ti, N1->Br, N1->Bi);
    /* W1 dA2 dB2 (dB2 a Gaussian integer) */
    fmpz_mat_scalar_mul_fmpz(N1->Wr, N1->Wr, N2->dA);
    fmpz_mat_scalar_mul_fmpz(N1->Wi, N1->Wi, N2->dA);
    sdcc_mat_scalar_mul(N1->Wr, N1->Wi, N2->dBr, N2->dBi);
    fmpz_mat_add(N1->Wr, N1->Wr, Ur);
    fmpz_mat_add(N1->Wi, N1->Wi, Ui);

    sdcc_mat_mul(Vr, Vi, N2->Ar, N2->Ai, N1->Ar, N1->Ai);
    fmpz_mat_swap(Vr, N1->Ar);
    fmpz_mat_swap(Vi, N1->Ai);
    sdcc_mat_mul(Xr, Xi, N2->Br, N2->Bi, N1->Br, N1->Bi);
    fmpz_mat_swap(Xr, N1->Br);
    fmpz_mat_swap(Xi, N1->Bi);
    fmpz_mul(N1->dA, N1->dA, N2->dA);
    sdcc_gauss_mul(N1->dBr, N1->dBi, N2->dBr, N2->dBi);

    fmpz_mat_clear(Tr); fmpz_mat_clear(Ti);
    fmpz_mat_clear(Ur); fmpz_mat_clear(Ui);
    fmpz_mat_clear(Vr); fmpz_mat_clear(Vi);
    fmpz_mat_clear(Xr); fmpz_mat_clear(Xi);
}

static void
sdcca_bsplit(sdcca_node * R, const sdcc_ctx * ctx, slong a, slong b)
{
    if (b - a == 1)
        sdcca_leaf(R, a, ctx);
    else
    {
        sdcca_node N2;
        slong m = a + (b - a) / 2;
        sdcca_node_init(&N2);
        sdcca_bsplit(R, ctx, a, m);
        sdcca_bsplit(&N2, ctx, m, b);
        sdcca_combine(R, &N2);
        sdcca_node_clear(&N2);
    }
}

/* (Gr + i Gi)[i, :] . v for a complex vector v (stride vs) of length n */
static void
sdcca_dot(acb_t y, const fmpz_mat_t Gr, const fmpz_mat_t Gi, slong i, acb_srcptr v, slong vs, slong n, slong prec)
{
    slong j;
    acb_t t;
    acb_init(t);
    acb_zero(y);
    for (j = 0; j < n; j++)
    {
        acb_set_fmpz_fmpz(t, fmpz_mat_entry(Gr, i, j), fmpz_mat_entry(Gi, i, j));
        acb_addmul(y, t, v + j * vs, prec);
    }
    acb_clear(t);
}

/* as sdc_bsa_sum: S0, S1 with sum_(k<K) rho_k M_k = S0 M_0 + S1 M_1 */
static void
sdcca_sum(acb_t S0, acb_t S1, const sdcc_ctx * ctx, slong K, slong prec)
{
    acb_ptr x = _acb_vec_init(7), y = _acb_vec_init(6), t = _acb_vec_init(7), u = _acb_vec_init(6), wy = _acb_vec_init(7);
    acb_t s, v;
    sdcca_node C;
    slong l, i, j, m, lb, len;

    acb_init(s); acb_init(v);
    sdcca_node_init(&C);

    /* x = e_0; y = (M_0, M_1, M_2) as the coefficients of M_0 and M_1,
       M_2 = -2D M_0 / (4P) = -D conj(P) M_0 / (2 |P|^2) */
    acb_one(x + 0);
    acb_one(y + 0);
    acb_one(y + 3);
    {
        fmpz_t re, im;
        fmpz_init(re); fmpz_init(im);
        /* D conj(P) = (Dr Pr + Di Pi) + i (Di Pr - Dr Pi) */
        fmpz_mul(re, ctx->Dr, ctx->Pr);
        fmpz_addmul(re, ctx->Di, ctx->Pi);
        fmpz_mul(im, ctx->Di, ctx->Pr);
        fmpz_submul(im, ctx->Dr, ctx->Pi);
        acb_set_fmpz_fmpz(y + 4, re, im);
        acb_div_fmpz(y + 4, y + 4, ctx->P2, prec);
        acb_mul_2exp_si(y + 4, y + 4, -1);
        acb_neg(y + 4, y + 4);
        fmpz_clear(re); fmpz_clear(im);
    }
    acb_zero(S0);
    acb_zero(S1);

    sdcca_leaf(&C, K / 2, ctx);
    lb = FLINT_MAX(FLINT_ABS(fmpz_mat_max_bits(C.Ar)), FLINT_ABS(fmpz_mat_max_bits(C.Ai)));
    lb = FLINT_MAX(lb, (slong) FLINT_MAX(fmpz_bits(C.dBr), fmpz_bits(C.dBi)));
    lb = FLINT_MAX(lb, 1);
    len = FLINT_MAX((prec / 2 + 64) / lb, 16);

    for (l = 0; l < K; l += m)
    {
        acb_t dB, dd;
        acb_init(dB); acb_init(dd);
        m = FLINT_MIN(len, K - l);
        sdcca_bsplit(&C, ctx, l, l + m);
        acb_set_fmpz_fmpz(dB, C.dBr, C.dBi);
        acb_mul_fmpz(dd, dB, C.dA, prec);

        /* S += x^T W y / (dA dB) */
        for (j = 0; j < 2; j++)
        {
            acb_zero(s);
            for (i = 0; i < 7; i++)
            {
                sdcca_dot(v, C.Wr, C.Wi, i, y + j, 2, 3, prec);
                acb_addmul(s, v, x + i, prec);
            }
            acb_div(s, s, dd, prec);
            acb_add(j ? S1 : S0, j ? S1 : S0, s, prec);
        }
        /* x = A x / dA, y = B y / dB */
        for (i = 0; i < 7; i++)
        {
            sdcca_dot(t + i, C.Ar, C.Ai, i, x, 1, 7, prec);
            acb_div_fmpz(t + i, t + i, C.dA, prec);
        }
        _acb_vec_swap(x, t, 7);
        for (j = 0; j < 2; j++)
            for (i = 0; i < 3; i++)
            {
                sdcca_dot(u + 2 * i + j, C.Br, C.Bi, i, y + j, 2, 3, prec);
                acb_div(u + 2 * i + j, u + 2 * i + j, dB, prec);
            }
        _acb_vec_swap(y, u, 6);
        acb_clear(dB); acb_clear(dd);
    }

    _acb_vec_clear(x, 7); _acb_vec_clear(y, 6); _acb_vec_clear(t, 7); _acb_vec_clear(u, 6); _acb_vec_clear(wy, 7);
    acb_clear(s); acb_clear(v);
    sdcca_node_clear(&C);
}

/* the turning-point sum for Gaussian rational nu and dl (dl may be NULL
   only for the kernel c s^3) */
static int
sdc_sum_turning_bs_complex(acb_t S, const sdc_plan * pl, const acb_t nu, const acb_t dl, slong K, slong prec)
{
    sdcc_ctx ctx;
    fmpq_t qr, qi, dr, di;
    fmpz_t L;
    acb_ptr M;
    acb_t u, b, A0, S0, S1;
    int ok = 0;

    if (!acb_is_exact(nu) || acb_is_zero(nu)
        || FLINT_MAX(arf_bits(arb_midref(acb_realref(nu))), arf_bits(arb_midref(acb_imagref(nu)))) > prec / 64)
        return 0;
    if (pl->airy && dl == NULL)
        return 0;
    if (dl != NULL && (!acb_is_exact(dl)
        || FLINT_MAX(arf_bits(arb_midref(acb_realref(dl))), arf_bits(arb_midref(acb_imagref(dl)))) > prec / 64))
        return 0;

    fmpz_init(ctx.Pr); fmpz_init(ctx.Pi); fmpz_init(ctx.Q); fmpz_init(ctx.Dr); fmpz_init(ctx.Di); fmpz_init(ctx.P2);
    fmpq_init(qr); fmpq_init(qi); fmpq_init(dr); fmpq_init(di);
    fmpz_init(L);
    M = _acb_vec_init(2);
    acb_init(u); acb_init(b); acb_init(A0); acb_init(S0); acb_init(S1);

    arf_get_fmpq(qr, arb_midref(acb_realref(nu)));
    arf_get_fmpq(qi, arb_midref(acb_imagref(nu)));
    if (dl != NULL)
    {
        arf_get_fmpq(dr, arb_midref(acb_realref(dl)));
        arf_get_fmpq(di, arb_midref(acb_imagref(dl)));
    }
    /* the common denominator */
    fmpz_lcm(L, fmpq_denref(qr), fmpq_denref(qi));
    fmpz_lcm(L, L, fmpq_denref(dr));
    fmpz_lcm(L, L, fmpq_denref(di));
    fmpz_set(ctx.Q, L);
#define SDCC_NUM(res, q) do { fmpz_divexact(res, ctx.Q, fmpq_denref(q)); fmpz_mul(res, res, fmpq_numref(q)); } while (0)
    SDCC_NUM(ctx.Pr, qr);
    SDCC_NUM(ctx.Pi, qi);
    SDCC_NUM(ctx.Dr, dr);
    SDCC_NUM(ctx.Di, di);
#undef SDCC_NUM
    fmpz_mul(ctx.P2, ctx.Pr, ctx.Pr);
    fmpz_addmul(ctx.P2, ctx.Pi, ctx.Pi);

    if (pl->airy)
    {
        acb_t lin;
        acb_init(lin);
        sdcca_sum(S0, S1, &ctx, K, prec);
        acb_mul_2exp_si(lin, dl, 1);
        sdc_moments01(M, u, b, NULL, lin, A0, nu, pl->valley[0], pl->valley[1], prec);
        acb_clear(lin);
    }
    else
    {
        ctx.pass = 0;
        sdcc_sum(S0, &ctx, (K + 2) / 3, prec);
        ctx.pass = 1;
        sdcc_sum(S1, &ctx, (K + 1) / 3, prec);
        sdc_moments01(M, u, b, NULL, NULL, A0, nu, pl->valley[0], pl->valley[1], prec);
    }
    acb_mul(S, M + 0, S0, prec);
    acb_addmul(S, M + 1, S1, prec);
    ok = acb_is_finite(S);

    fmpz_clear(ctx.Pr); fmpz_clear(ctx.Pi); fmpz_clear(ctx.Q); fmpz_clear(ctx.Dr); fmpz_clear(ctx.Di); fmpz_clear(ctx.P2);
    fmpq_clear(qr); fmpq_clear(qi); fmpq_clear(dr); fmpq_clear(di);
    fmpz_clear(L);
    _acb_vec_clear(M, 2);
    acb_clear(u); acb_clear(b); acb_clear(A0); acb_clear(S0); acb_clear(S1);
    return ok;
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
    acb_t u, b, A0;
    arb_t S0, S1;
    int ok = 0;

    /* (complex data: sdc_sum_turning_bs_complex) */
    if (acb_is_exact(nu) && (!arb_is_zero(acb_imagref(nu))
            || (dl != NULL && acb_is_exact(dl) && !arb_is_zero(acb_imagref(dl)))))
        return sdc_sum_turning_bs_complex(S, pl, nu, dl, K, prec);
    if (!acb_is_exact(nu) || !arb_is_zero(acb_imagref(nu)) || arb_is_zero(acb_realref(nu))
        || arf_bits(arb_midref(acb_realref(nu))) > prec / 64)
        return 0;
    if (pl->airy && dl == NULL)
        return 0;
    if (dl != NULL && (!acb_is_exact(dl) || !arb_is_zero(acb_imagref(dl))
        || arf_bits(arb_midref(acb_realref(dl))) > prec / 64))
        return 0;

    fmpz_init(ctx.P); fmpz_init(ctx.Q); fmpz_init(ctx.D);
    fmpq_init(q); fmpq_init(qd);
    M = _acb_vec_init(2);
    acb_init(u); acb_init(b); acb_init(A0);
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

    if (pl->airy)
    {
        acb_t lin;
        acb_init(lin);
        sdc_bsa_sum(S0, S1, &ctx, K, prec);
        acb_mul_2exp_si(lin, dl, 1);
        acb_zero(A0);
        sdc_moments01(M, u, b, NULL, lin, A0, nu, pl->valley[0], pl->valley[1], prec);
        acb_clear(lin);
    }
    else
    {
        ctx.pass = 0;
        sdc_bs_sum(S0, &ctx, (K + 2) / 3, prec);
        ctx.pass = 1;
        sdc_bs_sum(S1, &ctx, (K + 1) / 3, prec);

        acb_zero(A0);
        sdc_moments01(M, u, b, NULL, NULL, A0, nu, pl->valley[0], pl->valley[1], prec);
    }
    acb_mul_arb(S, M + 0, S0, prec);
    acb_addmul_arb(S, M + 1, S1, prec);
    ok = acb_is_finite(S);

    fmpz_clear(ctx.P); fmpz_clear(ctx.Q); fmpz_clear(ctx.D);
    fmpq_clear(q); fmpq_clear(qd);
    _acb_vec_clear(M, 2);
    acb_clear(u); acb_clear(b); acb_clear(A0);
    arb_clear(S0); arb_clear(S1);
    return ok;
}

/*
    The same for jets in the order (_acb_hypgeom_sd_cubic_sum_jet), with the kernel
    c s^3 (the Airy kernel stays step by step): the recurrence of rho gains
    -2e (rho_k - rho_(k-2)), so the entries of the step matrices in columns
    0 and 2 gain -2Qe and +2Qe (over the denominators Q (k+1)), and the
    products are products of matrices over Z[e] / e^m, stored as m integer
    matrices (the coefficients of e^i): by fmpz_mat_mul, m (m + 1) / 2 of
    them, or one by Kronecker substitution for large entries; the leaves
    apply the steps by their structure (a row and a shift).  The moments
    do not depend on e.  The state is a vector of series in e,
    rho_1 = 2 dl - 2e.  J_786432(786478), len 3, 33220 bits: 6 -> 4 s.
*/

typedef struct
{
    fmpz_mat_struct * c;    /* c[i]: the coefficient of e^i */
    slong m;
}
sdcj_pm_struct;

typedef sdcj_pm_struct sdcj_pm_t[1];

static void
sdcj_pm_init(sdcj_pm_t A, slong r, slong cc, slong m)
{
    slong i;
    A->m = m;
    A->c = flint_malloc(sizeof(fmpz_mat_struct) * m);
    for (i = 0; i < m; i++)
        fmpz_mat_init(A->c + i, r, cc);
}

static void
sdcj_pm_clear(sdcj_pm_t A)
{
    slong i;
    for (i = 0; i < A->m; i++)
        fmpz_mat_clear(A->c + i);
    flint_free(A->c);
}

static void
sdcj_pm_swap(sdcj_pm_t A, sdcj_pm_t B)
{
    sdcj_pm_struct t = *A;
    *A = *B;
    *B = t;
}

static slong
sdcj_pm_bits(const sdcj_pm_t A)
{
    slong i, b = 0;
    for (i = 0; i < A->m; i++)
        b = FLINT_MAX(b, FLINT_ABS(fmpz_mat_max_bits(A->c + i)));
    return b;
}

static void
sdcj_mat_mul(fmpz_mat_t C, const fmpz_mat_t A, const fmpz_mat_t B)
{
    if (FLINT_MIN(FLINT_ABS(fmpz_mat_max_bits(A)), FLINT_ABS(fmpz_mat_max_bits(B))) < 12000
        || !fmpz_mat_mul_fft_small(C, A, B))
        fmpz_mat_mul(C, A, B);
}

/* C = A B mod e^m (C not aliased) */
static void
sdcj_pm_mul(sdcj_pm_t C, const sdcj_pm_t A, const sdcj_pm_t B)
{
    slong m = C->m, i, j, k, r, cc, ba, bb, bits;

    r = fmpz_mat_nrows(C->c);
    cc = fmpz_mat_ncols(C->c);
    ba = sdcj_pm_bits(A);
    bb = sdcj_pm_bits(B);

    if (m == 1 || FLINT_MIN(ba, bb) < 3000)
    {
        fmpz_mat_t T;
        fmpz_mat_init(T, r, cc);
        for (k = 0; k < m; k++)
        {
            fmpz_mat_zero(C->c + k);
            for (i = 0; i <= k; i++)
            {
                if (fmpz_mat_is_zero(A->c + i) || fmpz_mat_is_zero(B->c + k - i))
                    continue;
                sdcj_mat_mul(T, A->c + i, B->c + k - i);
                fmpz_mat_add(C->c + k, C->c + k, T);
            }
        }
        fmpz_mat_clear(T);
        return;
    }

    /* Kronecker substitution: e = 2^bits, with bits above the size of any
       coefficient of the full product (signed) */
    {
        fmpz_mat_t Ap, Bp, Cp;
        fmpz_t x, t;
        slong inner = fmpz_mat_ncols(A->c);

        bits = ba + bb + FLINT_BIT_COUNT(inner) + FLINT_BIT_COUNT(m) + 2;
        fmpz_mat_init(Ap, r, inner);
        fmpz_mat_init(Bp, inner, cc);
        fmpz_mat_init(Cp, r, cc);
        fmpz_init(x);
        fmpz_init(t);

        for (i = 0; i < r; i++)
            for (j = 0; j < inner; j++)
                for (k = m - 1; k >= 0; k--)
                {
                    fmpz_mul_2exp(fmpz_mat_entry(Ap, i, j), fmpz_mat_entry(Ap, i, j), bits);
                    fmpz_add(fmpz_mat_entry(Ap, i, j), fmpz_mat_entry(Ap, i, j), fmpz_mat_entry(A->c + k, i, j));
                }
        for (i = 0; i < inner; i++)
            for (j = 0; j < cc; j++)
                for (k = m - 1; k >= 0; k--)
                {
                    fmpz_mul_2exp(fmpz_mat_entry(Bp, i, j), fmpz_mat_entry(Bp, i, j), bits);
                    fmpz_add(fmpz_mat_entry(Bp, i, j), fmpz_mat_entry(Bp, i, j), fmpz_mat_entry(B->c + k, i, j));
                }

        sdcj_mat_mul(Cp, Ap, Bp);

        /* the coefficients as signed residues mod 2^bits */
        for (i = 0; i < r; i++)
            for (j = 0; j < cc; j++)
            {
                fmpz_set(x, fmpz_mat_entry(Cp, i, j));
                for (k = 0; k < m; k++)
                {
                    fmpz_fdiv_r_2exp(t, x, bits);
                    if (fmpz_bits(t) == (flint_bitcnt_t) bits)   /* >= 2^(bits-1) */
                    {
                        fmpz_t h;
                        fmpz_init(h);
                        fmpz_one(h);
                        fmpz_mul_2exp(h, h, bits);
                        fmpz_sub(t, t, h);
                        fmpz_clear(h);
                    }
                    fmpz_set(fmpz_mat_entry(C->c + k, i, j), t);
                    fmpz_sub(x, x, t);
                    fmpz_fdiv_q_2exp(x, x, bits);
                }
            }

        fmpz_mat_clear(Ap);
        fmpz_mat_clear(Bp);
        fmpz_mat_clear(Cp);
        fmpz_clear(x);
        fmpz_clear(t);
    }
}

/* the non-Airy kernel: as sdc_bs_node with T over Z[e] / e^m */
typedef struct
{
    sdcj_pm_t T;    /* (d+1) x d */
    fmpz_t q;
}
sdcj_bs_node;

static void
sdcj_bs_node_init(sdcj_bs_node * N, slong m)
{
    sdcj_pm_init(N->T, SDC_BS_D + 1, SDC_BS_D, m);
    fmpz_init(N->q);
}

static void
sdcj_bs_node_clear(sdcj_bs_node * N)
{
    sdcj_pm_clear(N->T);
    fmpz_clear(N->q);
}

/* L = T(k) L for the step k (non-Airy kernel), by the structure of T(k):
   row 0 the recurrence, rows i >= 1 the shift times Q (k+1) */
static void
sdcj_apply_step(sdcj_pm_t L, slong k, const sdc_bs_ctx * ctx, fmpz * row, fmpz_t t0, fmpz_t t1, fmpz_t t3)
{
    slong c, i, j, m = L->m, d = SDC_BS_D;
    fmpz_t qk;

    fmpz_init(qk);
    fmpz_mul_ui(qk, ctx->Q, k + 1);
    fmpz_mul_2exp(t0, ctx->D, 1);           /* 2D (columns 0 and 2) */
    fmpz_mul_si(t1, ctx->Q, 2 * k);         /* 2kQ (column 1) */
    fmpz_mul_si(t3, ctx->Q, 1 - k);         /* (1 - k) Q (column 3) */

    for (c = m - 1; c >= 0; c--)
    {
        fmpz_mat_struct * Lc = L->c + c;
        /* the new row 0 of coefficient c */
        for (j = 0; j < d; j++)
        {
            fmpz * r = row + j;
            fmpz_mul(r, t0, fmpz_mat_entry(Lc, 0, j));
            fmpz_addmul(r, t1, fmpz_mat_entry(Lc, 1, j));
            fmpz_addmul(r, t0, fmpz_mat_entry(Lc, 2, j));
            fmpz_addmul(r, t3, fmpz_mat_entry(Lc, 3, j));
            fmpz_mul_2exp(qk, ctx->P, 3);
            fmpz_addmul(r, qk, fmpz_mat_entry(Lc, 4, j));
            fmpz_mul_si(qk, ctx->P, -4);
            fmpz_addmul(r, qk, fmpz_mat_entry(Lc, 6, j));
            if (c > 0)
            {
                /* -2Q e (rho_k - rho_(k-2)) */
                fmpz_mul_si(qk, ctx->Q, -2);
                fmpz_addmul(r, qk, fmpz_mat_entry(L->c + c - 1, 0, j));
                fmpz_neg(qk, qk);
                fmpz_addmul(r, qk, fmpz_mat_entry(L->c + c - 1, 2, j));
            }
        }
        /* rows i >= 1: Q (k+1) times the old row i - 1 */
        fmpz_mul_ui(qk, ctx->Q, k + 1);
        for (i = d - 1; i >= 1; i--)
            for (j = 0; j < d; j++)
                fmpz_mul(fmpz_mat_entry(Lc, i, j), fmpz_mat_entry(Lc, i - 1, j), qk);
        for (j = 0; j < d; j++)
            fmpz_swap(fmpz_mat_entry(Lc, 0, j), row + j);
    }

    fmpz_clear(qk);
}

static void
sdcj_bs_leaf(sdcj_bs_node * N, slong mm, const sdc_bs_ctx * ctx, slong m)
{
    fmpz_t den, t0, t1, t3;
    fmpz * row;
    slong i, j, k, c, d = SDC_BS_D, k0 = 3 * mm + ctx->pass;

    fmpz_init(den); fmpz_init(t0); fmpz_init(t1); fmpz_init(t3);
    row = _fmpz_vec_init(d);

    /* the top d x d block of N->T as L (row d below stays zero) */
    {
        sdcj_pm_t L;
        L->m = m;
        L->c = flint_malloc(sizeof(fmpz_mat_struct) * m);
        for (c = 0; c < m; c++)
        {
            fmpz_mat_zero(N->T->c + c);
            fmpz_mat_window_init(L->c + c, N->T->c + c, 0, 0, d, d);
        }
        for (i = 0; i < d; i++)
            fmpz_one(fmpz_mat_entry(L->c, i, i));

        fmpz_one(den);
        for (k = k0; k < k0 + 3; k++)
        {
            sdcj_apply_step(L, k, ctx, row, t0, t1, t3);
            fmpz_mul(den, den, ctx->Q);
            fmpz_mul_ui(den, den, k + 1);
        }

        /* times -(3 mm + 1 + pass) Q, over 4P den */
        fmpz_divexact_ui(den, den, k0 + 1);
        fmpz_mul(den, den, ctx->P);
        fmpz_mul_2exp(den, den, 2);
        fmpz_set(t0, ctx->Q);
        if (fmpz_sgn(den) > 0)
            fmpz_neg(t0, t0);
        else
            fmpz_neg(den, den);
        for (c = 0; c < m; c++)
        {
            for (i = 0; i < d; i++)
                for (j = 0; j < d; j++)
                    fmpz_mul(fmpz_mat_entry(L->c + c, i, j), fmpz_mat_entry(L->c + c, i, j), t0);
            fmpz_mat_window_clear(L->c + c);
        }
        flint_free(L->c);
    }

    fmpz_set(fmpz_mat_entry(N->T->c, d, 0), den);
    fmpz_swap(N->q, den);

    fmpz_clear(den); fmpz_clear(t0); fmpz_clear(t1); fmpz_clear(t3);
    _fmpz_vec_clear(row, d);
}

/* N1 = N2 N1: T = T2 T1top, last row = q2 r1 + r2 T1top */
static void
sdcj_bs_combine(sdcj_bs_node * N1, const sdcj_bs_node * N2, slong m)
{
    sdcj_pm_t P, R;
    slong j, c, d = SDC_BS_D;

    sdcj_pm_init(P, d + 1, d, m);
    R->m = m;
    R->c = flint_malloc(sizeof(fmpz_mat_struct) * m);
    for (c = 0; c < m; c++)
        fmpz_mat_window_init(R->c + c, N1->T->c + c, 0, 0, d, d);
    sdcj_pm_mul(P, N2->T, R);
    for (c = 0; c < m; c++)
    {
        fmpz_mat_window_clear(R->c + c);
        for (j = 0; j < d; j++)
            fmpz_addmul(fmpz_mat_entry(P->c + c, d, j), N2->q, fmpz_mat_entry(N1->T->c + c, d, j));
    }
    flint_free(R->c);
    sdcj_pm_swap(N1->T, P);
    sdcj_pm_clear(P);
    fmpz_mul(N1->q, N1->q, N2->q);
}

static void
sdcj_bs_bsplit(sdcj_bs_node * R, const sdc_bs_ctx * ctx, slong a, slong b, slong m)
{
    if (b - a == 1)
    {
        sdcj_bs_leaf(R, a, ctx, m);
    }
    else
    {
        sdcj_bs_node N2;
        slong mid = a + (b - a) / 2;
        sdcj_bs_node_init(&N2, m);
        sdcj_bs_bsplit(R, ctx, a, mid, m);
        sdcj_bs_bsplit(&N2, ctx, mid, b, m);
        sdcj_bs_combine(R, &N2, m);
        sdcj_bs_node_clear(&N2);
    }
}

/* res += p x mod e^m for the polynomial (A->c[k])_(i,j) (exact) and the
   series x */
static void
sdcj_entry_mul(acb_ptr res, const sdcj_pm_t A, slong i, slong j, acb_srcptr x, slong m,
    acb_ptr tmp, slong prec)
{
    slong k, l;
    for (k = 0; k < m; k++)
    {
        const fmpz * c = fmpz_mat_entry(A->c + k, i, j);
        if (fmpz_is_zero(c))
            continue;
        for (l = 0; k + l < m; l++)
        {
            acb_mul_fmpz(tmp, x + l, c, prec);
            acb_add(res + k + l, res + k + l, tmp, prec);
        }
    }
}

/* the sum over the leaves [0, n) (pass 0: X = e_0; pass 1: X = (2 dl - 2e,
   1, 0, ...)), S a series of length m */
static void
sdcj_bs_sum(acb_ptr S, const sdc_bs_ctx * ctx, slong n, slong m, slong prec)
{
    acb_ptr X, Y, s, tmp;
    arb_t Q;
    sdcj_bs_node C;
    slong l, len, i, j, d = SDC_BS_D, lb;

    X = _acb_vec_init(d * m);
    Y = _acb_vec_init(d * m);
    s = _acb_vec_init(m);
    tmp = _acb_vec_init(1);
    arb_init(Q);
    sdcj_bs_node_init(&C, m);

    acb_one(X + ctx->pass * m);
    if (ctx->pass == 1)
    {
        arb_set_fmpz(acb_realref(X), ctx->D);
        arb_div_fmpz(acb_realref(X), acb_realref(X), ctx->Q, prec);
        arb_mul_2exp_si(acb_realref(X), acb_realref(X), 1);
        if (m > 1)
            acb_set_si(X + 1, -2);
    }
    _acb_vec_zero(S, m);
    arb_one(Q);

    sdcj_bs_leaf(&C, n / 2, ctx, m);
    lb = FLINT_MAX(sdcj_pm_bits(C.T), (slong) fmpz_bits(C.q));
    lb = FLINT_MAX(lb, 1);

    for (l = 0; l < n; l += len)
    {
        len = FLINT_MAX((prec / 2 + 64) / lb, 16);
        len = FLINT_MIN(len, n - l);
        sdcj_bs_bsplit(&C, ctx, l, l + len, m);

        /* (X, S) = (T X, q S + T[d] X) */
        _acb_vec_scalar_mul_fmpz(s, S, m, C.q, prec);
        for (j = 0; j < d; j++)
            sdcj_entry_mul(s, C.T, d, j, X + j * m, m, tmp, prec);
        for (i = 0; i < d; i++)
        {
            _acb_vec_zero(Y + i * m, m);
            for (j = 0; j < d; j++)
                sdcj_entry_mul(Y + i * m, C.T, i, j, X + j * m, m, tmp, prec);
        }
        _acb_vec_swap(S, s, m);
        _acb_vec_swap(X, Y, d * m);
        arb_mul_fmpz(Q, Q, C.q, prec);
    }

    _acb_vec_scalar_div_arb(S, S, m, Q, prec);

    _acb_vec_clear(X, d * m);
    _acb_vec_clear(Y, d * m);
    _acb_vec_clear(s, m);
    _acb_vec_clear(tmp, 1);
    arb_clear(Q);
    sdcj_bs_node_clear(&C);
}

/* S (series of length m) = sum_(k < K) rho_k M_k at A = 0 for exact real
   rational nu and dl (or dl = NULL), by binary splitting; returns 0 if
   this does not apply */
static int
sdc_sum_turning_bs_jet(acb_ptr S, const sdc_plan * pl, const acb_t nu, const acb_t dl,
    slong K, slong m, slong prec)
{
    sdc_bs_ctx ctx;
    fmpq_t q, qd;
    acb_ptr M, S0, S1;
    acb_t u, b, A0;
    int ok = 0;

    if (!acb_is_exact(nu) || !arb_is_zero(acb_imagref(nu)) || arb_is_zero(acb_realref(nu))
        || arf_bits(arb_midref(acb_realref(nu))) > prec / 64)
        return 0;
    /* (the Airy kernel: step by step) */
    if (pl->airy)
        return 0;
    if (dl != NULL && (!acb_is_exact(dl) || !arb_is_zero(acb_imagref(dl))
        || arf_bits(arb_midref(acb_realref(dl))) > prec / 64))
        return 0;

    fmpz_init(ctx.P); fmpz_init(ctx.Q); fmpz_init(ctx.D);
    fmpq_init(q); fmpq_init(qd);
    M = _acb_vec_init(2);
    S0 = _acb_vec_init(m);
    S1 = _acb_vec_init(m);
    acb_init(u); acb_init(b); acb_init(A0);

    arf_get_fmpq(q, arb_midref(acb_realref(nu)));
    if (dl != NULL)
        arf_get_fmpq(qd, arb_midref(acb_realref(dl)));
    fmpz_lcm(ctx.Q, fmpq_denref(q), fmpq_denref(qd));
    fmpz_divexact(ctx.P, ctx.Q, fmpq_denref(q));
    fmpz_mul(ctx.P, ctx.P, fmpq_numref(q));
    fmpz_divexact(ctx.D, ctx.Q, fmpq_denref(qd));
    fmpz_mul(ctx.D, ctx.D, fmpq_numref(qd));

    acb_zero(A0);
    ctx.pass = 0;
    sdcj_bs_sum(S0, &ctx, (K + 2) / 3, m, prec);
    ctx.pass = 1;
    sdcj_bs_sum(S1, &ctx, (K + 1) / 3, m, prec);
    sdc_moments01(M, u, b, NULL, NULL, A0, nu, pl->valley[0], pl->valley[1], prec);
    _acb_vec_scalar_mul(S, S0, m, M + 0, prec);
    _acb_vec_scalar_addmul(S, S1, m, M + 1, prec);
    ok = _acb_vec_is_finite(S, m);

    fmpz_clear(ctx.P); fmpz_clear(ctx.Q); fmpz_clear(ctx.D);
    fmpq_clear(q); fmpq_clear(qd);
    _acb_vec_clear(M, 2);
    _acb_vec_clear(S0, m);
    _acb_vec_clear(S1, m);
    acb_clear(u); acb_clear(b); acb_clear(A0);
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
_acb_hypgeom_sd_cubic_loss(const sdc_plan * pl, const acb_t A, const acb_t nu)
{
    slong K = pl->K, k, j, loss;
    acb_ptr M01;
    acb_t u, b, bl, lin;
    cd Ad, nd, ud, bd, bld;
    sdc_cb * rho, * M, cn4, cn8, cA4, cA8, cd2, cd6, cbl, cu, cb, t;
    double * lsr, * lrr, sr, sm, lM0, rad, best;
    int ok = 1, hasdl = (pl->dl.re != 0.0 || pl->dl.im != 0.0);

    M01 = _acb_vec_init(2);
    acb_init(u); acb_init(b); acb_init(bl); acb_init(lin);
    acb_set_d_d(lin, pl->lin.re, pl->lin.im);
    sdc_moments01(M01, u, b, bl, pl->airy ? lin : NULL, A, nu, pl->valley[0], pl->valley[1], 64);

#define SDC_ACB_CD(z) cd_make(arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR), arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR))
    Ad = SDC_ACB_CD(A);
    nd = SDC_ACB_CD(nu);
    ud = SDC_ACB_CD(u);
    bd = SDC_ACB_CD(b);
    bld = SDC_ACB_CD(bl);

    rho = flint_malloc(sizeof(sdc_cb) * (K + 6));
    M = flint_malloc(sizeof(sdc_cb) * (K + 2));
    lsr = flint_malloc(sizeof(double) * K);     /* log2 |rho_k| (with scale) */
    lrr = flint_malloc(sizeof(double) * K);     /* log2 rad rho_k */

    cn4 = sdc_cb_const(cd_scale(nd, -4.0));
    cn8 = sdc_cb_const(cd_scale(nd, 8.0));
    cA4 = sdc_cb_const(cd_scale(Ad, -4.0));
    cA8 = sdc_cb_const(cd_scale(Ad, 8.0));
    cd2 = sdc_cb_const(cd_scale(pl->dl, 2.0));
    cd6 = sdc_cb_const(cd_scale(pl->dl, 6.0));
    cbl = sdc_cb_const(bld);
    /* (the Airy kernel: 8 nu - 2 dl at rho_(k-4)) */
    if (pl->airy)
        cn8 = sdc_cb_const(cd_sub(cd_scale(nd, 8.0), cd_scale(pl->dl, 2.0)));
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
        if (hasdl && pl->airy)
            t = sdc_cb_add(t, sdc_cb_mul(cd6, r[4]));
        else if (hasdl)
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
    /* (scaled by a power of two: with the Airy kernel, the moments can
       be far outside the range of doubles, as e^(q(s_k)) at a saddle) */
    sm = 0.0;
    {
        mag_t m0, m1;
        mag_init(m0); mag_init(m1);
        acb_get_mag(m0, M01);
        acb_get_mag(m1, M01 + 1);
        mag_max(m0, m0, m1);
        if (mag_is_finite(m0) && !mag_is_zero(m0) && !COEFF_IS_MPZ(*MAG_EXPREF(m0)) && FLINT_ABS(MAG_EXP(m0)) < 1000000)
        {
            slong e = MAG_EXP(m0);
            acb_mul_2exp_si(M01, M01, -e);
            acb_mul_2exp_si(M01 + 1, M01 + 1, -e);
            sm = (double) e;
        }
        mag_clear(m0); mag_clear(m1);
    }
    M[0] = sdc_cb_const(SDC_ACB_CD(M01));
    M[1] = sdc_cb_const(SDC_ACB_CD(M01 + 1));
#undef SDC_ACB_CD
    if (!(cd_abs(M[0].m) > 1e-300 && cd_abs(M[0].m) < 1e300 && cd_abs(M[1].m) < 1e300))
    {
        ok = 0;
        goto cleanup;
    }
    lM0 = log2(cd_abs(M[0].m)) + sm;
    best = -HUGE_VAL;
    for (k = 0; k < K; k++)
    {
        double lm, lr;

        if (k >= 2)
        {
            /* M_k = u (k-2) M_(k-3) + b M_(k-1) (+ bl M_(k-2)) */
            t = sdc_cb_mul(cb, M[k - 1]);
            if (pl->airy)
                t = sdc_cb_add(t, sdc_cb_mul(cbl, M[k - 2]));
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
    acb_clear(u); acb_clear(b); acb_clear(bl); acb_clear(lin);
    flint_free(rho); flint_free(M); flint_free(lsr); flint_free(lrr);
    return loss;
}

int
_acb_hypgeom_sd_cubic_sum(acb_t S, mag_t err, const sdc_plan * pl, const acb_t A, const acb_t nu,
    const acb_t dl, slong prec)
{
    acb_t c, t, lin;
    arb_t lm, x;
    mag_t e1, in, out0, outK, rk, f;
    slong K = pl->K, wp;
    double r = pl->r, V;
    int side, i, ok = 0, airy = pl->airy && dl != NULL;

    if (pl->airy && dl == NULL)
        return 0;

    acb_init(c); acb_init(t); acb_init(lin);
    if (airy)
        acb_mul_2exp_si(lin, dl, 1);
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
        sdc_sum_stream(S, 1, A, nu, dl, airy, airy ? lin : NULL,
            pl->valley[0], pl->valley[1], K, wp);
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
            /* + 2 |dl| r, or 2 |dl| r^3 for the Airy kernel */
            acb_abs(x, dl, 64);
            arb_mul(x, x, rr, 64);
            if (airy)
            {
                arb_mul(x, x, rr, 64);
                arb_mul(x, x, rr, 64);
            }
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

        if (!sdc_path_bounds(in, out0, outK, pl, side, airy ? lin : NULL, A, c, K))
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
    acb_clear(c); acb_clear(t); acb_clear(lin);
    arb_clear(lm); arb_clear(x);
    mag_clear(e1); mag_clear(in); mag_clear(out0); mag_clear(outK); mag_clear(rk); mag_clear(f);
    return ok;
}

/*
    The jet in nu of the same sum: with nu = nu_0 + e and the expansion
    point (the saddle, or the turning point) and the kernel q of nu_0,
    phi(w; nu) = phi(w; nu_0) - e w, so rho gains the factor
    e^(-e u) = e^(-2 e atanh s), which adds -2e (1 - s^2) to
    (1 - s^2)^2 rho'/rho:

        (k + 1) rho_(k+1) = [the recurrence of sdc_sum_stream] - 2e (rho_k - rho_(k-2)),

    over C[e] / e^m; the moments do not depend on e.  The bound M for
    |rho| on |s| = r gains the factor e^(2 re atanh r) for |e| <= re
    (|atanh s| <= atanh |s|), and err bounds E1 + E3 on that disk (the
    caller divides by re^k).  S[j] = sum_k rho_k[j] M_k.
*/
int
_acb_hypgeom_sd_cubic_sum_jet(acb_ptr S, mag_t err, const sdc_plan * pl, const acb_t A, const acb_t nu,
    const acb_t dl, slong m, const mag_t re, slong prec)
{
    acb_t c, lin;
    arb_t lm, y;
    mag_t e1, in, out0, outK, rk, f;
    slong K = pl->K, i;
    double r = pl->r, V;
    int side, ok = 0, airy = pl->airy && dl != NULL;

    if (pl->airy && dl == NULL)
        return 0;
    if (m <= 0)
        return 1;

    acb_init(c); acb_init(lin);
    arb_init(lm); arb_init(y);
    mag_init(e1); mag_init(in); mag_init(out0); mag_init(outK); mag_init(rk); mag_init(f);

    if (airy)
        acb_mul_2exp_si(lin, dl, 1);
    acb_mul_2exp_si(c, nu, 2);
    acb_div_ui(c, c, 3, 64);

    /* (at a turning point with a rational order, at high precision: by
       binary splitting over Z[e] / e^m) */
    if (acb_is_zero(A) && K >= 1000 && prec >= 20000
            && sdc_sum_turning_bs_jet(S, pl, nu, dl, K, m, prec))
        goto bounds;

    sdc_sum_stream(S, m, A, nu, dl, airy, airy ? lin : NULL,
        pl->valley[0], pl->valley[1], K, prec);

bounds:

    /* M >= sup |rho| on |s| = r and |e| <= re: as in _acb_hypgeom_sd_cubic_sum, times
       e^(2 re atanh r) */
    {
        arb_t rr, q, aA, anu;
        arb_init(rr); arb_init(q); arb_init(aA); arb_init(anu);
        arb_set_d(rr, r);
        arb_mul(q, rr, rr, 64);
        arb_sub_ui(q, q, 1, 64);
        arb_neg(q, q);
        acb_abs(aA, A, 64);
        acb_abs(anu, nu, 64);
        arb_pow_ui(y, rr, 4, 64);
        arb_mul(y, y, aA, 64);
        arb_mul_2exp_si(lm, y, 1);
        arb_pow_ui(y, rr, 5, 64);
        arb_mul(y, y, anu, 64);
        arb_mul_2exp_si(y, y, 1);
        arb_add(lm, lm, y, 64);
        if (dl != NULL)
        {
            acb_abs(y, dl, 64);
            arb_mul(y, y, rr, 64);
            if (airy)
            {
                arb_mul(y, y, rr, 64);
                arb_mul(y, y, rr, 64);
            }
            arb_mul_2exp_si(y, y, 1);
            arb_add(lm, lm, y, 64);
        }
        arb_div(lm, lm, q, 64);
        arb_log(y, q, 64);
        arb_sub(lm, lm, y, 64);
        /* + 2 re atanh r */
        arb_atanh(y, rr, 64);
        {
            arb_t rea;
            arb_init(rea);
            arf_set_mag(arb_midref(rea), re);
            arb_mul(y, y, rea, 64);
            arb_clear(rea);
        }
        arb_mul_2exp_si(y, y, 1);
        arb_add(lm, lm, y, 64);
        arb_exp(lm, lm, 64);
        arb_get_mag(f, lm);
        arb_clear(rr); arb_clear(q); arb_clear(aA); arb_clear(anu);
    }

    mag_zero(err);
    for (side = 0; side < 2; side++)
    {
        int iW = pl->iW[side];

        V = 0.0;
        for (i = 0; i <= iW; i++)
            V = fmax(V, cd_abs(pl->path[side][i]) * (1.0 + 1e-14));
        if (!(V < r))
            goto cleanup;

        if (!sdc_path_bounds(in, out0, outK, pl, side, airy ? lin : NULL, A, c, K))
            goto cleanup;

        mag_set_d_lower(rk, r * (1.0 - 1e-15));
        mag_pow_ui_lower(rk, rk, K);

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

        mag_div(outK, outK, rk);
        mag_add(out0, out0, outK);
        mag_mul(out0, out0, f);
        mag_mul_ui(out0, out0, K);
        mag_add(err, err, out0);
    }

    ok = _acb_vec_is_finite(S, m) && mag_is_finite(err);

cleanup:
    acb_clear(c); acb_clear(lin);
    arb_clear(lm); arb_clear(y);
    mag_clear(e1); mag_clear(in); mag_clear(out0); mag_clear(outK); mag_clear(rk); mag_clear(f);
    return ok;
}
