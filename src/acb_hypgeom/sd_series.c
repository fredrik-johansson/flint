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
    outgoing descent path (as in sd_expand.c, whose expansion this is
    term by term: both are the expansion of the same integral in powers
    of 1/A).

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
    does not reach the precision; the planner then leaves the piece to
    the quadrature).

    What is rigorous and what is not.  The number of terms, r, V and
    the vertices where the polygon takes over are chosen in double
    precision so that the bound comes out below the tolerance; the
    bound is then computed in arb and mag arithmetic from enclosures
    of the saddle, A and c, and is valid whatever these choices.  The
    recurrence runs at a working precision which decreases with the
    size of the terms (heuristically; the result is an enclosure
    whatever the precision).

    This is implemented for the symmetric kernel alpha (e^w - e^-w) -
    nu w with exact parameters and without a starting point, as
    sd_expand.c.
*/

#include <math.h>
#include "acb.h"
#include "acb_hypgeom/sd.h"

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
}
sds_plan;

/* allows for the difference between phi'' at the double saddle and at
   the true saddle (checked by the caller) */
#define SDS_SLACK 2e-6

/* planning in double precision **********************************************/

static double
sds_logM(double aA, double anu, double r)
{
    double q = 1.0 - r * r;
    return -log(q) + 2.0 * aA * r * r * r * r / q
        + anu * (4.0 / 3.0 * r * r * r + 2.0 * r * r * r * r * r / q);
}

/* log (E1 + E3) of Theorem 3.1, given log M, or +inf if the constraints
   0 < V < r < 1, Lam r^2 > K fail:

       E1 = M (K-1)!! / ((1 - V/r) (Lam r^2)^(K/2)),
       E3 = 2 K M / sqrt(2 pi) (e^(-W^2/2) / W + Rh e^(-Rh^2/2) / (Rh^2 - K + 1)),

   W = sqrt(Lam) V, Rh = sqrt(Lam) r.  (Shared with the expansions of
   I and K in arb_hypgeom/bessel_ik_saddle.c, whose log M differ.) */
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
sds_log_trunc(double aA, double anu, double K, double r, double V)
{
    return 0.5 * log(2.0 * SD_PI / aA)
        + _sd_series_log_e13_d(sds_logM(aA, anu, r), 4.0 * aA, K, r, V);
}

/* P(s) = 2 A s^2 / (1 - s^2) + nu (2 s / (1 - s^2) - log((1 + s) / (1 - s))) */
static cd
sds_P(cd A, cd nu, cd s)
{
    cd s2 = cd_mul(s, s), q = cd_sub(cd_make(1.0, 0.0), s2), iq, l, t;
    double d = q.re * q.re + q.im * q.im;
    cd num, den;

    iq = cd_make(q.re / d, -q.im / d);
    num = cd_add(cd_make(1.0, 0.0), s);
    den = cd_sub(cd_make(1.0, 0.0), s);
    d = den.re * den.re + den.im * den.im;
    t = cd_mul(num, cd_make(den.re / d, -den.im / d));
    l = cd_make(log(cd_abs(t)), cd_arg(t));
    t = cd_sub(cd_scale(cd_mul(s, iq), 2.0), l);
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
sds_log_bound(cd A, cd nu, cd e, double K, double r, double V)
{
    double t = sds_log_trunc(cd_abs(A) * (1.0 - SDS_SLACK), cd_abs(nu) * (1.0 + SDS_SLACK), K, r, V);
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

    /* Newton for g(r) = 4 c4 r^4 + 3 c3 r^3 - K from above */
    r = fmax(pow(K / (4.0 * c4 + 1e-300), 0.25), pow(K / (3.0 * c3 + 1e-300), 1.0 / 3.0));
    r = fmin(r, 0.97);
    for (it = 0; it < 8; it++)
    {
        f = 4.0 * c4 * r * r * r * r + 3.0 * c3 * r * r * r - K;
        df = 16.0 * c4 * r * r * r + 9.0 * c3 * r * r;
        if (!(df > 0.0))
            break;
        r = r - f / df;
        if (!(r > 0.0))
            return HUGE_VAL;
    }
    /* (E1 also needs Lambda r^2 > K - 1, and 1 - r^2 not too small) */
    r = fmax(r, sqrt((K + 1.0) / Lam));
    r = fmin(r, 0.97);

    /* golden section on V */
    lo = 0.0;
    hi = fmin(Vmax, 0.97 * r);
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
        double fa, fc, f1, f2;

        a = FLINT_MAX(a, 2);
        c = FLINT_MIN(c, Kmax);
        if (c <= hi)
            return 0;
        fa = sds_best_rv(&r, &V, fb, ctx, c3, c4, Lam, a, Vmax);
        fc = sds_best_rv(&r, &V, fb, ctx, c3, c4, Lam, c, Vmax);
        /* (the minimum is between a and c unless the bound still
           decreases at c) */
        while (fc < b && c < Kmax)
        {
            a = hi; fa = b;
            hi = c; b = fc;
            c = FLINT_MIN(2 * ((c * 3 / 2) / 2 + 1), Kmax);
            fc = sds_best_rv(&r, &V, fb, ctx, c3, c4, Lam, c, Vmax);
            if (b <= target)
                break;
        }
        (void) fa;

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
}
sds_ctx;

static double
sds_log_bound_cb(const void * vctx, double K, double r, double V)
{
    const sds_ctx * c = vctx;
    return sds_log_bound(c->A, c->nu, c->e, K, r, V);
}

static slong
sds_choose(double * rbest, double * Vbest, cd A, cd nu, cd e, double target, slong Kmax, double Vmax)
{
    sds_ctx c;
    double aA = cd_abs(A) * (1.0 - SDS_SLACK), anu = cd_abs(nu) * (1.0 + SDS_SLACK);

    c.A = A; c.nu = nu; c.e = e;
    return _sd_series_choose(rbest, Vbest, sds_log_bound_cb, &c,
        4.0 / 3.0 * anu, 2.0 * aA, 4.0 * aA, Vmax, target, Kmax);
}

/* Cost estimate in microseconds (as for sd_expand.c): planning, the
   saddle and the bounds, and K steps of the recurrence (with real or
   complex arithmetic, according to A and nu) at the working precision
   wp; fitted for 64 <= wp <= 8192. */
static double
sds_cost(slong K, slong wp, int real)
{
    double p = (double) wp, step;

    step = 0.4 + 1.7 * pow(p / 4096.0, 1.33);
    if (!real)
        step *= 3.0;

    return (real ? 60.0 : 90.0) + 0.02 * p + (double) K * step;
}

/* a lower bound for _sd_series_cost, at no cost */
double
_sd_series_cost_lower(double absA, int real, slong prec)
{
    double K;

    if (!(absA > 0.0) || !(4.0 * absA > 0.3 * prec))
        return INFINITY;
    K = 0.7 * 6.0 * prec * SD_LN2 / log(fmax(4.0 * absA / prec, 7.4));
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
    K = sds_choose(&r, &V, A, nu, e, target, 8 * prec + 200, 1.0);
    if (K == 0)
        return INFINITY;

    return sds_cost(K, prec + 40, real);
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

static int
sds_prepare(sds_plan * pl, const sd_problem * P, const sd_piece * pc, double logL,
    slong prec, slong wp, int check, double maxcost)
{
    cd phi, d1, d2, e, dir;
    double absA, tol, lead, top = pc->top, ctop = pc->c.re, g[2], lE, Vmax;
    int side, iter, mid = sds_mid(P, pc), npts = pc->npts, real;

    /* a piece below the tolerance is only bounded, as in sd_expand.c */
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
        return 0;

    _sd_phi(&phi, &d1, &d2, P, pc->fr, pc->pts[mid]);
    absA = cd_abs(d2);
    if (!(absA > 1e-300) || !(absA < 1e300))
        return 0;
    if (!(4.0 * absA > 0.3 * prec))
        return 0;

    /* e^(i theta): A e^(2 i theta) = -|A|, along the outgoing path */
    {
        double th = 0.5 * (SD_PI - cd_arg(d2));
        e = cd_expi(th);
        dir = cd_sub(pc->pts[mid + 1], pc->pts[mid]);
        if (e.re * dir.re + e.im * dir.im < 0.0)
            e = cd_neg(e);
    }

    /* the tolerance relative to e^c; the first term is b_1 sqrt(pi) */
    lead = 0.5 * log(2.0 / absA) + 0.5 * log(SD_PI);
    tol = fmax(lead, logL - ctop) - (prec + 5.0) * SD_LN2;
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
                ext[jj > mid] = fmax(ext[jj > mid], cd_abs(cd_sub(pc->pts[jj], pc->pts[mid])));
        Vmax = tanh((P->big ? 0.65 : 1.0) * fmin(ext[0], ext[1]));
    }

    pl->K = sds_choose(&pl->r, &pl->V, d2, P->nu, e, pl->logtol, 8 * pl->prec + 200, Vmax);
    if (pl->K == 0)
        return 0;

    pl->cost = sds_cost(pl->K, wp - (prec - pl->prec), real);
    if (pl->cost > maxcost)
        return 0;

    /* on each side, the first vertex at least as far from the saddle as
       the end W of the segment (|W - w_s| = 2 |atanh(V)|), or the last
       vertex: the rest of the contour is bounded along the segment from
       W to that vertex and the polygon from there */
    for (side = 0; side < 2; side++)
    {
        int jj, step = side ? 1 : -1;
        double dW = log((1.0 + pl->V) / (1.0 - pl->V));

        for (jj = mid + step; jj >= 0 && jj < npts; jj += step)
            if (cd_abs(cd_sub(pc->pts[jj], pc->pts[mid])) >= dW)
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
   the kernel alpha (e^w - e^-w) - nu w (see sd_expand.c). */
static int
sds_saddle(acb_t w, acb_t A, acb_t c, const acb_t alpha, const acb_t nu,
    cd w0, cd A0, slong wp)
{
    acb_t t, u;
    arb_t pi;
    double ar, ai, wi, kk;
    int ok = 0;

    acb_init(t); acb_init(u);
    arb_init(pi);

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
   the series of a piece: log M from the moduli of the balls A, nu, and
   Lam = 4 |A|. */
static int
sds_bound_trunc(mag_t err, const acb_t A, const acb_t nu, slong K, double r, double V)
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
   ball W to the valley at the given end of the piece (see sd_expand.c). */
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
        _sd_bound_segment(err, 1, alpha, 1, nu, W, b, c, P->bprec);
    }
    else
    {
        acb_t m;
        mag_t r;

        acb_init(m);
        mag_init(r);
        acb_get_mid(m, W);
        mag_hypot(r, arb_radref(acb_realref(W)), arb_radref(acb_imagref(W)));
        _sd_bound_disk(t, alpha, 1, nu, m, r, c, P->bprec);
        mag_mul(t, t, r);
        _sd_bound_segment(err, 1, alpha, 1, nu, m, b, c, P->bprec);
        mag_add(err, err, t);
        acb_clear(m);
        mag_clear(r);
    }

    ok = _sd_bound_end(t, alpha, 1, nu, pc, c, j, end, P->lin_dir, P, logtol);
    mag_add(err, err, t);

    acb_clear(b);
    mag_clear(t);
    return ok && mag_is_finite(err);
}

/* log2 of a majorant of the solutions of the recurrence started from
   rho_0 = 1, |rho_k| <= m_k with

       (k + 1) m_(k+1) = 2k m_(k-1) + 4 |nu| m_(k-2) + |1 - k| m_(k-3)
                         + 4 |A| (2 m_(k-3) + m_(k-5)),

   which also bounds (up to the shape of the start) how an error made
   at step k grows: by about m_k' / m_k at step k' */
static void
sds_majorant(double * lm, double aA, double anu, slong K)
{
    double m[6], sc = 0.0, t;
    slong k, i;

    for (i = 0; i < 6; i++)
        m[i] = 0.0;
    m[5] = 1.0;                    /* m[5] = m_k, m[4] = m_(k-1), ... */
    lm[0] = 0.0;

    for (k = 0; k + 1 < K; k++)
    {
        t = (2.0 * k * m[4] + 4.0 * anu * m[3] + fabs(1.0 - k) * m[2]
            + 4.0 * aA * (2.0 * m[2] + m[0])) / (k + 1.0);
        for (i = 0; i < 5; i++)
            m[i] = m[i + 1];
        m[5] = t;
        if (t > 1e200)
        {
            for (i = 0; i < 6; i++)
                m[i] *= 1e-200;
            sc += 200.0 * 3.321928094887362;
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
    acb_ptr rho;
    acb_t a4, n4, x, t, u;
    mag_ptr e;
    mag_t rA, rnu, rx, aA4, anu4, ax, m, tm, em;
    double * lm, * smax, * lr;
    slong k, J = K / 2, cur;
    double lx, aA, anu;

    rho = _acb_vec_init(K + 5);
    rho += 5;                     /* rho[-5..-1] = 0 */
    e = _mag_vec_init(K + 5);
    e += 5;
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

    /* the majorant and the suffix maxima of m_k' c_k' (even k') */
    sds_majorant(lm, aA, anu, K);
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
    acb_one(rho + 0);

    for (k = 0; k + 1 < K - 1; k++)
    {
        double lsum;

        /* the size of the terms of the step, and the precision for it */
        lsum = _sd_logaddexp(_sd_logaddexp(lr[k - 1] * SD_LN2 + log(2.0 * k + 1e-300),
                    lr[k - 2] * SD_LN2 + log(4.0 * anu + 1e-300)),
                _sd_logaddexp(lr[k - 3] * SD_LN2 + log(fabs(1.0 - k) + 8.0 * aA),
                    lr[k - 5] * SD_LN2 + log(4.0 * aA + 1e-300))) / SD_LN2 - log2(k + 1.0);
        if (lsum < -1e100 || smax[k + 1] < -1e100 || lm[k + 1] < -1e100)
            cur = 64;
        else
            cur = wp + (slong) ceil(FLINT_MIN(lsum + smax[k + 1] - lm[k + 1], 0.0)) + 4;
        cur = FLINT_MAX(cur, 64);
        cur = FLINT_MIN(cur, wp);

        /* (k+1) rho_(k+1) = 2k rho_(k-1) + 4nu rho_(k-2) + (1-k) rho_(k-3)
                            + 4A (2 rho_(k-3) - rho_(k-5)), on midpoints */
        acb_mul_2exp_si(u, rho + k - 3, 1);
        acb_sub(u, u, rho + k - 5, cur);
        acb_mul(rho + k + 1, u, a4, cur);
        acb_addmul(rho + k + 1, rho + k - 2, n4, cur);
        acb_mul_si(t, rho + k - 1, 2 * k, cur);
        acb_add(rho + k + 1, rho + k + 1, t, cur);
        acb_mul_si(t, rho + k - 3, 1 - k, cur);
        acb_add(rho + k + 1, rho + k + 1, t, cur);
        acb_div_ui(rho + k + 1, rho + k + 1, k + 1, cur);

        /* the error: rounding of this step ... */
        mag_hypot(em, arb_radref(acb_realref(rho + k + 1)), arb_radref(acb_imagref(rho + k + 1)));
        mag_zero(arb_radref(acb_realref(rho + k + 1)));
        mag_zero(arb_radref(acb_imagref(rho + k + 1)));
        mag_mul_ui(em, em, k + 1);

        /* ... the radii of A and nu ... */
        acb_get_mag(m, u);
        mag_addmul(em, m, rA);
        acb_get_mag(m, rho + k - 2);
        mag_addmul(em, m, rnu);

        /* ... and the propagated errors */
        mag_mul_ui(tm, e + k - 1, 2 * k);
        mag_add(em, em, tm);
        mag_addmul(em, e + k - 2, anu4);
        mag_mul_ui(tm, e + k - 3, FLINT_ABS(1 - k));
        mag_add(em, em, tm);
        mag_mul_2exp_si(tm, e + k - 3, 1);
        mag_add(tm, tm, e + k - 5);
        mag_addmul(em, tm, aA4);
        mag_div_ui(e + k + 1, em, k + 1);

        acb_get_mag(m, rho + k + 1);
        lr[k + 1] = mag_is_zero(m) ? -1e300 : mag_get_d_log2_approx(m);
    }

    /* Horner on midpoints, with the error eS:
       S_k = S_(k+1) x (2k+1) + rho_(2k),
       eS_k <= (eS_(k+1) |x| + |S~_(k+1)| rad(x)) (2k+1) + e_(2k) + rounding;
       the step j at the precision of the size of the term rho_(2j) c_(2j)
       relative to the first (1), or of the largest later term */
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

    _mag_vec_clear(e - 5, K + 5);
    flint_free(lm);
    flint_free(smax);
    flint_free(lr - 5);
    _acb_vec_clear(rho - 5, K + 5);
    acb_clear(a4); acb_clear(n4); acb_clear(x); acb_clear(t); acb_clear(u);
    mag_clear(rA); mag_clear(rnu); mag_clear(rx); mag_clear(aA4); mag_clear(anu4);
    mag_clear(ax); mag_clear(m); mag_clear(tm); mag_clear(em);
}

/* The same with real A and nu, in ball arithmetic (which has no
   wrapping effect for real numbers): the radii of the terms carry the
   error, as in _bis_generic of arb_hypgeom/bessel_ik_saddle.c. */
static void
sds_sum_real(arb_t S, const arb_t A, const arb_t nu, slong K, slong wp)
{
    arb_ptr rho;
    arb_t a4, n4, x, t, u;
    slong * wpk;
    double * lm, * smax, * lr;
    slong k, J = K / 2, cur;
    double lx, aA, anu, ltmax;
    mag_t m;

    rho = _arb_vec_init(K + 5);
    rho += 5;                     /* rho[-5..-1] = 0 */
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

    sds_majorant(lm, aA, anu, K);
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
    arb_one(rho + 0);
    wpk[0] = wp;

    for (k = 0; k + 1 < K - 1; k++)
    {
        double lsum;

        lsum = _sd_logaddexp(_sd_logaddexp(lr[k - 1] * SD_LN2 + log(2.0 * k + 1e-300),
                    lr[k - 2] * SD_LN2 + log(4.0 * anu + 1e-300)),
                _sd_logaddexp(lr[k - 3] * SD_LN2 + log(fabs(1.0 - k) + 8.0 * aA),
                    lr[k - 5] * SD_LN2 + log(4.0 * aA + 1e-300))) / SD_LN2 - log2(k + 1.0);
        if (lsum < -1e100 || smax[k + 1] < -1e100 || lm[k + 1] < -1e100)
            cur = 64;
        else
            cur = wp + (slong) ceil(FLINT_MIN(lsum + smax[k + 1] - lm[k + 1], 0.0)) + 4;
        cur = FLINT_MAX(cur, 64);
        cur = FLINT_MIN(cur, wp);

        arb_mul_2exp_si(u, rho + k - 3, 1);
        arb_sub(u, u, rho + k - 5, cur);
        arb_mul(rho + k + 1, u, a4, cur);
        arb_addmul(rho + k + 1, rho + k - 2, n4, cur);
        arb_addmul_si(rho + k + 1, rho + k - 1, 2 * k, cur);
        arb_addmul_si(rho + k + 1, rho + k - 3, 1 - k, cur);
        arb_div_ui(rho + k + 1, rho + k + 1, k + 1, cur);
        wpk[k + 1] = cur;

        lr[k + 1] = arf_is_zero(arb_midref(rho + k + 1)) ? -1e300
            : (double) arf_abs_bound_lt_2exp_si(arb_midref(rho + k + 1));
    }

    /* Horner, at the precision of the size of the term or of the
       largest later term */
    arb_set(S, rho + 2 * (J - 1));
    ltmax = -1e300;
    for (k = J - 2; k >= 0; k--)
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
    _arb_vec_clear(rho - 5, K + 5);
    arb_clear(a4); arb_clear(n4); arb_clear(x); arb_clear(t); arb_clear(u);
    mag_clear(m);
}

void
_sd_series_sum(acb_t S, const acb_t A, const acb_t nu, slong K, slong wp)
{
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
static int
sds_piece(acb_t res, const sds_plan * pl, const sd_problem * P, const sd_piece * pc,
    const acb_t alpha, const acb_t nu, slong prec, slong wp)
{
    acb_t w, A, c, S, b1, e, t, W;
    arb_t u;
    mag_t err, e1;
    cd dir, phi, d1, d2;
    int ok = 0, side, mid = sds_mid(P, pc);
    slong bp = P->big ? P->bprec : 64;

    acb_init(w); acb_init(A); acb_init(c); acb_init(S);
    acb_init(b1); acb_init(e); acb_init(t); acb_init(W);
    arb_init(u);
    mag_init(err); mag_init(e1);

    _sd_phi(&phi, &d1, &d2, P, pc->fr, pc->pts[mid]);

    if (!sds_saddle(w, A, c, alpha, nu, cd_add(pc->fr->w0, pc->pts[mid]), d2, wp + 30))
        goto cleanup;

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

    /* the normalized series and its truncation error */
    _sd_series_sum(S, A, nu, pl->K, FLINT_MIN(wp, prec + 14 + 2 * (slong) FLINT_BIT_COUNT(pl->K)));
    if (!acb_is_finite(S))
        goto cleanup;
    if (!sds_bound_trunc(err, A, nu, pl->K, pl->r, pl->V))
        goto cleanup;
    acb_add_error_mag(S, err);

    /* times b_1 sqrt(pi) */
    arb_const_sqrt_pi(u, wp);
    acb_mul_arb(t, b1, u, wp);
    acb_mul(S, S, t, wp);

    /* the rest of the contour on both sides */
    mag_zero(err);
    for (side = 0; side < 2; side++)
    {
        arb_set_d(u, side ? pl->V : -pl->V);
        acb_mul_arb(t, e, u, bp);
        acb_atanh(t, t, bp);
        acb_mul_2exp_si(t, t, 1);
        acb_add(W, w, t, bp);

        if (!sds_bound_rest(e1, P, pc, alpha, nu, W, c, pl->j[side], side, pl->logtol))
            goto cleanup;
        mag_add(err, err, e1);
    }
    acb_add_error_mag(S, err);

    acb_exp(t, c, P->big ? FLINT_MAX(wp, P->bprec) : wp);
    acb_mul(res, S, t, wp);
    ok = acb_is_finite(res);

cleanup:
    acb_clear(w); acb_clear(A); acb_clear(c); acb_clear(S);
    acb_clear(b1); acb_clear(e); acb_clear(t); acb_clear(W);
    arb_clear(u);
    mag_clear(err); mag_clear(e1);
    return ok;
}

int
_sd_series(acb_t res, const sd_contour * C, const sd_problem * P,
    const acb_t alpha, int sym, const acb_t nu, slong prec, double maxratio)
{
    sds_plan pl[SD_MAXPIECES];
    acb_t sum, gsum, t;
    double cost = 0.0, qcost = 0.0, mag = 0.0, qbits;
    slong wp;
    int i, pass, ok = 1, nsel = 0;
    char sel[SD_MAXPIECES];

    if (!sym || C->npieces == 0 || !acb_is_exact(alpha) || !acb_is_exact(nu)
        || P->has_start)
        return 0;

    /* the cancellation in c = phi(w_s) (as in sd_expand.c) */
    for (i = 0; i < C->npieces; i++)
    {
        const sd_piece * pc = C->piece + i;
        int mid = sds_mid(P, pc);
        if (mid < 0)
            continue;
        mag = fmax(mag, P->aal * exp(fabs(pc->pts[mid].re)) * 2.0
            + P->anu * cd_abs(pc->pts[mid]) + cd_abs(pc->c) + 2.0);
    }
    if (!(mag < 1e300))
        return 0;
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
            if ((pass == 0 || pl[i].K < 0)
                && !sds_prepare(pl + i, P, C->piece + i, C->logL[0], prec, wp, pass,
                    maxratio * C->npieces * _sd_quad_cost(qbits)))
                return 0;
            cost += pl[i].cost;
            qcost += (pl[i].K <= 0) ? 15.0 : _sd_quad_cost(pl[i].prec + 12.0 + log2(mag));
        }

        if (cost > maxratio * qcost)
            return 0;
    }

    acb_init(sum); acb_init(gsum); acb_init(t);

    for (i = 0; i < C->npieces && ok; i++)
    {
        const sd_piece * pc = C->piece + i;

        sel[i] = (pl[i].K == 0);
        nsel += sel[i];
        if (sel[i])
            continue;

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
        ok = _sd_integrate_pieces(t, C, P, alpha, sym, nu, NULL, prec, sel);
        acb_add(sum, sum, t, wp);
    }

    if (ok)
    {
        acb_set(res, sum);
        ok = acb_is_finite(res);
    }

    acb_clear(sum); acb_clear(gsum); acb_clear(t);
    return ok;
}
