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
    Taylor chords: the integral of exp(phi(w) - c),
    phi(w) = alpha e^w + beta e^(-w) - nu w (beta = -alpha or 0), along a
    straight chord [w_a, w_b], by a power series at its midpoint w_c, for
    the pieces of a contour where no saddle-point series reaches the
    precision (in place of the Gauss-Legendre quadrature).

    In y = e^(w - w_c) - 1 (or e^(w_c - w) - 1 with w -> -w, whichever
    makes the exactly represented exponential the larger one), with
    a = alpha e^(w_c), b = beta e^(-w_c) and n1 = nu + 1,

        e^(phi(w) - phi(w_c)) dw = F(y) dy,
        F(y) = exp(a y - b y / (1 + y)) (1 + y)^(-n1),
        log F = (a - b - n1) y + sum_(n >= 2) (-1)^n (b + n1 / n) y^n,

    a function on |y| < 1; chords are limited to |y| <= 1/16 at the ends.
    F = E g with a kernel E = exp(g1 y + g2 y^2) (the first two terms of
    log F: quadratic mode), E = exp(g1 y) (linear mode) or E = 1 (plain
    mode), and the rest g = e^h,

        quadratic: h = -b y^3 / (1+y) - n1 (log(1+y) - y + y^2/2),
        linear:    h = b y^2 / (1+y) - n1 (log(1+y) - y),
        plain:     h = a y - b y / (1+y) - n1 log(1+y),

    so that |g| <= e^(max Re h) on |y| <= rho < 1 (Re h is harmonic: its
    extremes on the disk are on the circle; bounded rigorously from
    values at the centres of arcs and bounds of h', h''), and
    (1 + y)^2 g' = P(y) g with a polynomial P:

        quadratic: P = p2 y^2 + p3 y^3,  p2 = -3b - n1, p3 = -2b - n1,
        linear:    P = r1 y + r2 y^2,    r1 = 2b + n1,  r2 = b + n1,
        plain:     P = q0 + q1 y + q2 y^2, q0 = g1, q1 = 2a - n1, q2 = a,

    so that the Taylor coefficients satisfy
    (k+1) g_(k+1) + 2k g_k + (k-1) g_(k-1) = (the coefficients of P g)_k.
    The integral over the chord is int G E dy along the straight segment
    from y_a to y_b (the function is analytic on the disk, so the
    segment may replace the image of the chord), G = sum_(k<K) g_k y^k;
    the rest, by Cauchy (|g_k| <= M_g / rho^k) and |y| <= h =
    max(|y_a|, |y_b|) on the segment, is at most

        M_g (h / rho)^K / (1 - h / rho) L max|E|,

    L the length of the segment, max|E| from the quadratic
    Re(g1 y + g2 y^2) along it (at most the larger value at the ends plus
    |g2| L^2 / 4).

    The coefficients are computed in midpoints, with the residuals of
    their equations: the error e of G solves (1+y)^2 e' = P e + eps with
    those residuals, so on |y| = r_g < 1,
    |e| <= e^(max Re h - min Re h) r_g / (1 - r_g)^2 max |eps|, whence
    sum |e_k| h^k (by Cauchy, for h < r_g).  (In ball arithmetic their
    radii would grow faster than the coefficients.)

    The integral of G E: plain, sum_k g_k (y_b^(k+1) - y_a^(k+1)) / (k+1);
    with a kernel, from the polynomial Q of the reduction
    Q' + (2 g2 y + g1) Q = G - kappa (quadratic) or Q' + g1 Q = G
    (linear), computed downwards from Q_(K-1) = 0:

        int G E dy = [Q E] + kappa M_0,  M_0 = int E dy,
        kappa = g_0 - Q_1 - g1 Q_0,

    M_0 by erfc (E(y) e^(x^2) erfc(x) at the ends, x = s (y + mu),
    s^2 = -g2, mu = g1 / (2 g2)).  (The moments int y^k E dy by their
    upward recurrence would be unstable.)  The steps of Q are also in
    midpoints: the error of a step acts as an error in g_n, which reaches
    the integral times |int y^n E dy| <= L h^n max|E|.  The working
    precision is planned from simulations of the coefficients and of Q in
    double precision (with exponents).  The coefficients are kept, or, if
    they would take too much memory, recomputed in blocks from
    checkpoints.
*/

#include <math.h>
#include "acb.h"
#include "fmpq.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/sd.h"

/* (the plain mode where the kernel would be this weak on the disk) */
#define SDT_PLAIN_BOUND 60.0
/* (the largest |y| at the ends of a chord) */
#define SDT_HMAX 0.0625
/* (the largest rho of the majorants) */
#define SDT_RHOMAX 0.6
/* (the largest number of terms planned) */
#define SDT_KMAX 10000000
/* (the coefficients of a chord all kept up to this many bits) */
#define SDT_STORE_BITS 1.0e9

static cd
sdt_expm1(cd t)
{
    if (cd_abs(t) < 1e-5)
        return cd_add(t, cd_scale(cd_mul(t, t), 0.5));
    return cd_sub(cd_exp(t), cd_make(1.0, 0.0));
}

/* log g = h(y), per mode (from log F = a y - b y / (1+y) - n1 log(1+y)):
   quadratic  h = -b y^3 / (1+y) - n1 (log(1+y) - y + y^2/2),
   linear     h = b y^2 / (1+y) - n1 (log(1+y) - y),
   plain      h = a y - b y / (1+y) - n1 log(1+y);
   |g| = e^(Re h), and Re h is harmonic in |y| < 1, so its extremes on a
   disk are on its circle */
static cd
sdt_log1p(cd y)
{
    return cd_make(0.5 * log1p(2.0 * y.re + y.re * y.re + y.im * y.im), atan2(y.im, 1.0 + y.re));
}

static double
sdt_reh(int mode, cd a, cd b, cd n1, cd y)
{
    cd l = sdt_log1p(y), u = cd_div(y, cd_add(y, cd_make(1.0, 0.0))), y2 = cd_mul(y, y), v;
    if (mode == 0)
        v = cd_add(cd_neg(cd_mul(b, cd_mul(y2, u))),
                   cd_neg(cd_mul(n1, cd_add(cd_sub(l, y), cd_scale(y2, 0.5)))));
    else if (mode == 1)
        v = cd_sub(cd_mul(b, cd_mul(y, u)), cd_mul(n1, cd_sub(l, y)));
    else
        v = cd_sub(cd_sub(cd_mul(a, y), cd_mul(b, u)), cd_mul(n1, l));
    return v.re;
}

/* estimates of the extremes of Re h on |y| = r: samples, refined by the
   parabola through the extreme sample and its neighbours, with a small
   margin */
static void
sdt_reh_range_d(double * hi, double * lo, int mode, cd a, cd b, cd n1, double r)
{
    double v[32], mx, mn, p, q, e;
    int j, jx = 0, jn = 0, N = 32;
    for (j = 0; j < N; j++)
    {
        v[j] = sdt_reh(mode, a, b, n1, cd_scale(cd_expi((2 * j + 1) * 3.141592653589793 / N), r));
        if (v[j] > v[jx]) jx = j;
        if (v[j] < v[jn]) jn = j;
    }
    /* (the vertex of the parabola through three samples) */
    p = v[(jx + N - 1) % N]; q = v[(jx + 1) % N];
    e = p + q - 2 * v[jx];
    mx = v[jx] + ((e < 0.0) ? -(q - p) * (q - p) / (8 * e) : 0.0);
    p = v[(jn + N - 1) % N]; q = v[(jn + 1) % N];
    e = p + q - 2 * v[jn];
    mn = v[jn] - ((e > 0.0) ? (q - p) * (q - p) / (8 * e) : 0.0);
    *hi = mx + 0.5 + 0.01 * fabs(mx);
    *lo = mn - 0.5 - 0.01 * fabs(mn);
}

/* complex doubles with a separate binary exponent, for the simulations
   of the recurrences in the plan: m 2^e, max(|Re m|, |Im m|) in [1/2, 1)
   (or e = SDT_ZE for zero); logs to about half a bit */
typedef struct { cd m; slong e; } sdt_x;

#define SDT_ZE (-(WORD(1) << 40))

static sdt_x
sdt_x_make(cd m, slong e)
{
    sdt_x r;
    double mx = FLINT_MAX(fabs(m.re), fabs(m.im));
    int ex;
    if (!(mx > 0.0) || !(mx < INFINITY))
    {
        r.m = cd_make(0.0, 0.0);
        r.e = SDT_ZE;
        return r;
    }
    frexp(mx, &ex);
    r.m = cd_make(ldexp(m.re, -ex), ldexp(m.im, -ex));
    r.e = e + ex;
    return r;
}

static sdt_x
sdt_x_scale(sdt_x x, cd c)
{
    if (x.e == SDT_ZE)
        return x;
    return sdt_x_make(cd_mul(x.m, c), x.e);
}

static double
sdt_x_log(sdt_x x)
{
    double mx;
    if (x.e == SDT_ZE)
        return -INFINITY;
    mx = FLINT_MAX(fabs(x.m.re), fabs(x.m.im));
    /* (log2 mx ~ 2 (mx - 1), mx in [1/2, 1)) */
    return (x.e + 2.0 * (mx - 1.0)) * SD_LN2;
}

/* sum of c_i x_i */
static sdt_x
sdt_x_lin(int n, const cd * c, const sdt_x * x)
{
    slong emax = SDT_ZE;
    cd s = cd_make(0.0, 0.0);
    int i;
    for (i = 0; i < n; i++)
        if (x[i].e > emax && (c[i].re != 0.0 || c[i].im != 0.0))
            emax = x[i].e;
    if (emax == SDT_ZE)
        return sdt_x_make(cd_make(0.0, 0.0), 0);
    for (i = 0; i < n; i++)
        if (x[i].e != SDT_ZE && x[i].e - emax > -1000)
        {
            cd t = cd_mul(c[i], x[i].m);
            s = cd_add(s, cd_make(ldexp(t.re, x[i].e - emax), ldexp(t.im, x[i].e - emax)));
        }
    return sdt_x_make(s, emax);
}

/* log x, x > 0, to about half a bit */
static double
sdt_flog(double x)
{
    int ex;
    double m = frexp(x, &ex);
    return (ex + 2.0 * (m - 1.0)) * SD_LN2;
}

/* max_i log |c_i x_i| */
static double
sdt_x_maxlog(int n, const cd * c, const sdt_x * x)
{
    double v = -INFINITY, ac;
    int i;
    for (i = 0; i < n; i++)
    {
        ac = FLINT_MAX(fabs(c[i].re), fabs(c[i].im));
        if (ac > 0.0)
            v = fmax(v, sdt_flog(ac) + sdt_x_log(x[i]));
    }
    return v;
}

typedef struct
{
    cd a, b, n1, g1, g2, ya, yb;
    double hy, L, tolc;
}
sdt_data;

/* the plan for one mode (0 quadratic, 1 linear, 2 plain): rho and K
   (from estimates of max Re h on circles), and the working precision,
   for the residuals of the coefficients and of the reduction relative
   to the tolerance (from simulations in double precision); the
   estimated cost in *cost; 0 if none. */
static int
sdt_plan_mode(sd_chord_plan * pl, double * cost, int mode, const sdt_data * D, slong wpmax)
{
    double hy = D->hy, L = D->L, lL = log(L), ag2 = cd_abs(D->g2);
    double Emax, bestK = INFINITY, bestrho = 0.0, lM = 0.0, wp;
    cd g1 = D->g1, g2 = D->g2;
    sdt_x * g;
    slong K, k;

    if (!(hy <= SDT_HMAX) || !(L > 0.0))
        return 0;

    if (mode == 0)
        Emax = fmax(cd_add(cd_mul(g1, D->ya), cd_mul(g2, cd_mul(D->ya, D->ya))).re,
                    cd_add(cd_mul(g1, D->yb), cd_mul(g2, cd_mul(D->yb, D->yb))).re) + 0.25 * ag2 * L * L;
    else if (mode == 1)
        Emax = fmax(cd_mul(g1, D->ya).re, cd_mul(g1, D->yb).re);
    else
        Emax = 0.0;

    /* rho: K from max |g| <= e^(max Re h) on |y| = rho; a grid, then
       refined about its best */
    {
        double r0 = 1.02 * hy, r1 = SDT_RHOMAX, step, base = 0.0;
        double lo, hi, rho, num, Kt;
        int j;
        if (!(r0 < r1))
            return 0;
        step = (r1 - r0) / 7;
        for (j = 0; j < 8 + 4; j++)
        {
            if (j < 8)
                rho = r0 + step * j;
            else
            {
                if (j == 8)
                    base = bestrho;
                rho = base + step * ((j < 10) ? -(j - 7) : (j - 9)) / 3.0;
                if (!(rho > r0 && rho < r1))
                    continue;
            }
            sdt_reh_range_d(&hi, &lo, mode, D->a, D->b, D->n1, rho);
            num = hi + lL + Emax - log1p(-hy / rho) - D->tolc;
            Kt = (num <= 0.0) ? 1.0 : ceil(num / log(rho / hy));
            if (Kt < bestK)
            {
                bestK = Kt;
                bestrho = rho;
                lM = hi;
            }
        }
    }

    if (!(bestK <= SDT_KMAX))
        return 0;
    K = (slong) bestK;

    {
        /* the coefficients, simulated in double precision (scaled:
           gs_k = g_k h^k), with the largest summand of each of their
           equations (for the residuals, on |y| = r_g) */
        cd c[5];
        sdt_x x[5], Q0, Q1, Q2;
        double best = -INFINITY, bestg = -INFINITY, hi, lo;
        double rg = fmin(1.25 * hy, 0.5 * (hy + bestrho)), lrg = log(rg / hy);

        g = flint_malloc(sizeof(sdt_x) * (K + 1));
        g[0] = sdt_x_make(cd_make(1.0, 0.0), 0);
        for (k = 0; k + 1 <= K; k++)
        {
            /* g_(k+1) = h / (k+1) ((P g)_k h^k - 2k g_k - (k-1) h g_(k-1)) */
            int n = 0;
            if (mode == 0)
            {
                if (k >= 2) { c[n] = cd_scale(cd_add(cd_scale(D->b, -3.0), cd_neg(D->n1)), hy * hy); x[n++] = g[k - 2]; }
                if (k >= 3) { c[n] = cd_scale(cd_add(cd_scale(D->b, -2.0), cd_neg(D->n1)), hy * hy * hy); x[n++] = g[k - 3]; }
            }
            else if (mode == 1)
            {
                if (k >= 1) { c[n] = cd_scale(cd_add(cd_scale(D->b, 2.0), D->n1), hy); x[n++] = g[k - 1]; }
                if (k >= 2) { c[n] = cd_scale(cd_add(D->b, D->n1), hy * hy); x[n++] = g[k - 2]; }
            }
            else
            {
                c[n] = g1; x[n++] = g[k];
                if (k >= 1) { c[n] = cd_scale(cd_sub(cd_scale(D->a, 2.0), D->n1), hy); x[n++] = g[k - 1]; }
                if (k >= 2) { c[n] = cd_scale(D->a, hy * hy); x[n++] = g[k - 2]; }
            }
            c[n] = cd_make(-2.0 * k, 0.0); x[n++] = g[k];
            if (k >= 1) { c[n] = cd_make(-(double) (k - 1) * hy, 0.0); x[n++] = g[k - 1]; }
            bestg = fmax(bestg, sdt_x_maxlog(n, c, x) + k * lrg);
            g[k + 1] = sdt_x_lin(n, c, x);
            g[k + 1] = sdt_x_scale(g[k + 1], cd_make(hy / (k + 1.0), 0.0));
        }

        /* e^(max Re h - min Re h) r_g / (1 - r_g)^2 / (1 - h / r_g) */
        sdt_reh_range_d(&hi, &lo, mode, D->a, D->b, D->n1, rg);
        bestg += hi - lo + log(rg) - 2.0 * log1p(-rg) - log1p(-hy / rg);

        if (mode == 2)
        {
            /* the sum of the terms g_k M_k, |M_k| <= L h^k */
            for (k = 0; k < K; k++)
                best = fmax(best, sdt_x_log(g[k]));
        }
        else
        {
            /* the reduction Q (scaled: Qs_n = Q_n h^n) in midpoints,
               driven by the coefficients; the rounding error of step n,
               relative to its largest summand (scaled), acts as an error
               in g_n, which reaches the sum times M_n,
               |M_n| <= L h^n e^Emax; (Horner adds about max |Qs_n| e^Emax) */
            Q1 = Q2 = sdt_x_make(cd_make(0.0, 0.0), 0);
            if (mode == 0)
            {
                for (k = K - 1; k >= 1; k--)
                {
                    /* 2 g2 h Qs_(k-1) = gs_k - g1 Qs_k - (k+1) Qs_(k+1) / h */
                    c[0] = cd_make(1.0, 0.0); x[0] = g[k];
                    c[1] = cd_neg(g1); x[1] = Q1;
                    c[2] = cd_make(-(double) (k + 1) / hy, 0.0); x[2] = Q2;
                    best = fmax(best, sdt_x_maxlog(3, c, x));
                    Q0 = sdt_x_lin(3, c, x);
                    Q0 = sdt_x_scale(Q0, cd_div(cd_make(1.0, 0.0), cd_scale(g2, 2.0 * hy)));
                    best = fmax(best, sdt_x_log(Q0));
                    Q2 = Q1;
                    Q1 = Q0;
                }
            }
            else
            {
                for (k = K - 1; k >= 0; k--)
                {
                    /* g1 Qs_k = gs_k - (k+1) Qs_(k+1) / h */
                    c[0] = cd_make(1.0, 0.0); x[0] = g[k];
                    c[1] = cd_make(-(double) (k + 1) / hy, 0.0); x[1] = Q1;
                    best = fmax(best, sdt_x_maxlog(2, c, x));
                    Q0 = sdt_x_lin(2, c, x);
                    Q0 = sdt_x_scale(Q0, cd_div(cd_make(1.0, 0.0), g1));
                    best = fmax(best, sdt_x_log(Q0));
                    Q1 = Q0;
                }
            }
        }

        flint_free(g);
        best = fmax(best, bestg) + lL + Emax;
        wp = (best - D->tolc) / SD_LN2 + 32.0 + log2(bestK + 1.0);
    }

    if (!(wp <= (double) wpmax))
        return 0;

    pl->K = K;
    pl->rho = bestrho;
    pl->lM = lM;
    pl->wp = FLINT_MAX((slong) wp, 32);
    pl->mode = mode;
    /* (multiplications per term: the coefficients 3, the sum 3, or the
       reduction 2 and Horner 2, the coefficients again if not kept) */
    *cost = bestK * pow(wp, 1.6) * ((mode == 2) ? 6.0 :
        (((double) K * wp <= SDT_STORE_BITS) ? 7.0 : 10.0));
    return 1;
}

int
_sd_chord_plan(sd_chord_plan * pl, cd al, cd be, cd nu, cd c, cd wa, cd wb, double logtol, slong wpmax)
{
    cd wc, a, b, phic;
    double cost, best = INFINITY;
    sd_chord_plan tmp;
    sdt_data D;
    int mode, ok = 0;

    wc = cd_scale(cd_add(wa, wb), 0.5);
    a = cd_mul(al, cd_exp(wc));
    b = cd_mul(be, cd_exp(cd_neg(wc)));
    phic = cd_sub(cd_add(a, b), cd_mul(nu, wc));

    pl->flip = (cd_abs(b) > cd_abs(a));
    if (pl->flip)
    {
        cd t = a; a = b; b = t;
        nu = cd_neg(nu);
        wa = cd_neg(wa); wb = cd_neg(wb); wc = cd_neg(wc);
    }

    D.a = a;
    D.b = b;
    D.ya = sdt_expm1(cd_sub(wa, wc));
    D.yb = sdt_expm1(cd_sub(wb, wc));
    D.n1 = cd_add(nu, cd_make(1.0, 0.0));
    D.g1 = cd_sub(cd_sub(a, b), D.n1);
    D.g2 = cd_add(b, cd_scale(D.n1, 0.5));
    D.hy = fmax(cd_abs(D.ya), cd_abs(D.yb));
    D.L = cd_abs(cd_sub(D.yb, D.ya));
    D.tolc = logtol - (phic.re - c.re);

    for (mode = 0; mode < 3; mode++)
    {
        /* (plain only where the kernel is weak on the disk) */
        if (mode == 2)
        {
            double r = 2.0 * D.hy;
            if (cd_abs(D.g1) * r + cd_abs(D.g2) * r * r > SDT_PLAIN_BOUND)
                continue;
        }
        tmp.flip = pl->flip;
        if (sdt_plan_mode(&tmp, &cost, mode, &D, wpmax) && cost < best)
        {
            best = cost;
            *pl = tmp;
            ok = 1;
        }
    }

    pl->cost = best;
    return ok;
}

/* ubound of Re(g1 y + g2 y^2) (mode 0) or Re(g1 y) (mode 1) at y */
static void
sdt_re_kernel(arf_t res, int mode, const acb_t g1, const acb_t g2, const acb_t y, slong prec)
{
    acb_t t;
    acb_init(t);
    if (mode == 0)
    {
        acb_mul(t, g2, y, prec);
        acb_add(t, t, g1, prec);
        acb_mul(t, t, y, prec);
    }
    else
        acb_mul(t, g1, y, prec);
    arb_get_ubound_arf(res, acb_realref(t), prec);
    acb_clear(t);
}

/* rigorous bounds hi >= max Re h, lo <= min Re h on |y| = r < 1 (h as
   in sdt_reh): at the centres of N arcs, with
   |f(t) - f(t0)| <= min(|f'(t0)| d + M2 d^2 / 2, r |h'|max d) for
   f(t) = Re h(r e^(it)), d = |t - t0| <= pi / N,
   |f''| <= M2 = r |h'|max + r^2 |h''|max */
static void
sdt_reh_range(arf_t hi, arf_t lo, int mode, const acb_t a, const acb_t b,
    const acb_t n1, const mag_t r)
{
    slong prec = 64, j, N;
    mag_t aa, ab, an, s, s2, s3, d1, d2, M2, t1, t2, dt, marg;
    acb_t y, y2, u, v, w, hv, hd;
    arb_t sn, cs, f;
    fmpq_t th;
    double M2d;

    mag_init(aa); mag_init(ab); mag_init(an); mag_init(s); mag_init(s2); mag_init(s3);
    mag_init(d1); mag_init(d2); mag_init(M2); mag_init(t1); mag_init(t2); mag_init(dt); mag_init(marg);
    acb_init(y); acb_init(y2); acb_init(u); acb_init(v); acb_init(w); acb_init(hv); acb_init(hd);
    arb_init(sn); arb_init(cs); arb_init(f);
    fmpq_init(th);

    acb_get_mag(aa, a);
    acb_get_mag(ab, b);
    acb_get_mag(an, n1);
    mag_one(s);
    mag_sub_lower(s, s, r);
    mag_mul_lower(s2, s, s);
    mag_mul_lower(s3, s2, s);

    /* |h'| <= d1, |h''| <= d2 on |y| <= r: from
       quadratic  h' = -b (3y^2 + 2y^3) / (1+y)^2 - n1 y^2 / (1+y),
                  h'' = -b (6y + 6y^2 + 2y^3) / (1+y)^3 - n1 (2y + y^2) / (1+y)^2,
       linear     h' = b (2y + y^2) / (1+y)^2 + n1 y / (1+y),
                  h'' = 2b / (1+y)^3 + n1 / (1+y)^2,
       plain      h' = a - b / (1+y)^2 - n1 / (1+y),
                  h'' = 2b / (1+y)^3 + n1 / (1+y)^2 */
#define TERM(res, m, c0, c1, c2, c3, den) \
    do { mag_set_ui(t1, c3); mag_mul(t1, t1, r); mag_add_ui(t1, t1, c2); mag_mul(t1, t1, r); \
         mag_add_ui(t1, t1, c1); mag_mul(t1, t1, r); mag_add_ui(t1, t1, c0); \
         mag_mul(t1, t1, m); mag_div(t1, t1, den); mag_add(res, res, t1); } while (0)
    mag_zero(d1);
    mag_zero(d2);
    if (mode == 0)
    {
        TERM(d1, ab, 0, 0, 3, 2, s2);
        TERM(d1, an, 0, 0, 1, 0, s);
        TERM(d2, ab, 0, 6, 6, 2, s3);
        TERM(d2, an, 0, 2, 1, 0, s2);
    }
    else if (mode == 1)
    {
        TERM(d1, ab, 0, 2, 1, 0, s2);
        TERM(d1, an, 0, 1, 0, 0, s);
        TERM(d2, ab, 2, 0, 0, 0, s3);
        TERM(d2, an, 1, 0, 0, 0, s2);
    }
    else
    {
        mag_set(d1, aa);
        TERM(d1, ab, 1, 0, 0, 0, s2);
        TERM(d1, an, 1, 0, 0, 0, s);
        TERM(d2, ab, 2, 0, 0, 0, s3);
        TERM(d2, an, 1, 0, 0, 0, s2);
    }
#undef TERM
    mag_mul(M2, r, d1);
    mag_mul(t1, r, r);
    mag_mul(t1, t1, d2);
    mag_add(M2, M2, t1);

    /* N: M2 (pi/N)^2 / 2 about 2 */
    M2d = mag_get_d(M2);
    N = (slong) ceil(3.2 * sqrt(M2d / 4.0));
    N = FLINT_MAX(N, 16);
    N = FLINT_MIN(N, 1024);
    mag_set_ui(dt, 4);
    mag_div_ui(dt, dt, N);     /* >= pi / N */

    /* marg: r d1 dt, or |f'(t0)| dt + M2 dt^2 / 2 */
    arf_neg_inf(hi);
    arf_pos_inf(lo);
    for (j = 0; j < N; j++)
    {
        fmpq_set_si(th, 2 * j + 1, N);
        arb_sin_cos_pi_fmpq(sn, cs, th, prec);
        arf_set_mag(arb_midref(acb_realref(w)), r);
        mag_zero(arb_radref(acb_realref(w)));
        arb_mul(acb_realref(y), cs, acb_realref(w), prec);
        arb_mul(acb_imagref(y), sn, acb_realref(w), prec);
        acb_add_ui(u, y, 1, prec);
        acb_mul(y2, y, y, prec);
        acb_log1p(v, y, prec);
        if (mode == 0)
        {
            /* h = -b y^3 / u - n1 (log1p y - y + y^2/2) */
            acb_sub(v, v, y, prec);
            acb_mul_2exp_si(w, y2, -1);
            acb_add(v, v, w, prec);
            acb_mul(v, v, n1, prec);
            acb_mul(w, y2, y, prec);
            acb_div(w, w, u, prec);
            acb_mul(w, w, b, prec);
            acb_add(hv, v, w, prec);
            acb_neg(hv, hv);
            /* h' = -b (3 y^2 + 2 y^3) / u^2 - n1 y^2 / u */
            acb_mul_2exp_si(w, y, 1);
            acb_add_ui(w, w, 3, prec);
            acb_mul(w, w, y2, prec);
            acb_div(w, w, u, prec);
            acb_div(w, w, u, prec);
            acb_mul(w, w, b, prec);
            acb_div(v, y2, u, prec);
            acb_addmul(w, v, n1, prec);
            acb_neg(hd, w);
        }
        else if (mode == 1)
        {
            /* h = b y^2 / u - n1 (log1p y - y) */
            acb_sub(v, v, y, prec);
            acb_mul(v, v, n1, prec);
            acb_div(w, y2, u, prec);
            acb_mul(w, w, b, prec);
            acb_sub(hv, w, v, prec);
            /* h' = b (2 y + y^2) / u^2 + n1 y / u */
            acb_add_ui(w, y, 2, prec);
            acb_mul(w, w, y, prec);
            acb_div(w, w, u, prec);
            acb_div(w, w, u, prec);
            acb_mul(w, w, b, prec);
            acb_div(v, y, u, prec);
            acb_addmul(w, v, n1, prec);
            acb_set(hd, w);
        }
        else
        {
            /* h = a y - b y / u - n1 log1p y */
            acb_mul(v, v, n1, prec);
            acb_div(w, y, u, prec);
            acb_mul(w, w, b, prec);
            acb_add(v, v, w, prec);
            acb_mul(hv, a, y, prec);
            acb_sub(hv, hv, v, prec);
            /* h' = a - b / u^2 - n1 / u */
            acb_inv(v, u, prec);
            acb_mul(w, v, v, prec);
            acb_mul(w, w, b, prec);
            acb_addmul(w, v, n1, prec);
            acb_sub(hd, a, w, prec);
        }

        acb_get_mag(t1, hd);
        mag_mul(t1, t1, r);
        mag_mul(t1, t1, dt);
        mag_mul(t2, M2, dt);
        mag_mul(t2, t2, dt);
        mag_mul_2exp_si(t2, t2, -1);
        mag_add(t1, t1, t2);
        mag_mul(marg, r, d1);
        mag_mul(marg, marg, dt);
        mag_min(marg, marg, t1);

        arb_set(f, acb_realref(hv));
        arb_add_error_mag(f, marg);
        if (!arb_is_finite(f))
        {
            arf_pos_inf(hi);
            arf_neg_inf(lo);
            break;
        }
        arb_get_ubound_arf(arb_midref(acb_realref(w)), f, prec);
        arf_max(hi, hi, arb_midref(acb_realref(w)));
        arb_get_lbound_arf(arb_midref(acb_realref(w)), f, prec);
        arf_min(lo, lo, arb_midref(acb_realref(w)));
    }

    mag_clear(aa); mag_clear(ab); mag_clear(an); mag_clear(s); mag_clear(s2); mag_clear(s3);
    mag_clear(d1); mag_clear(d2); mag_clear(M2); mag_clear(t1); mag_clear(t2); mag_clear(dt); mag_clear(marg);
    acb_clear(y); acb_clear(y2); acb_clear(u); acb_clear(v); acb_clear(w); acb_clear(hv); acb_clear(hd);
    arb_clear(sn); arb_clear(cs); arb_clear(f);
    fmpq_clear(th);
}

/* the next coefficient: (k+1) g_(k+1) = (P g)_k - 2k g_k - (k-1) g_(k-1),
   with the window c0..c3 = g_k .. g_(k-3) shifted; with res, in
   midpoints, the residual of the equation in res */
static void
sdt_next(acb_t c0, acb_t c1, acb_t c2, acb_t c3, acb_t gn, acb_t t, int mode,
    const acb_t pp0, const acb_t pp1, const acb_t pp2, slong k, slong wp, mag_ptr res)
{
    if (mode == 0)
    {
        acb_mul(t, pp0, c2, wp);
        acb_addmul(t, pp1, c3, wp);
    }
    else if (mode == 1)
    {
        acb_mul(t, pp0, c1, wp);
        acb_addmul(t, pp1, c2, wp);
    }
    else
    {
        acb_mul(t, pp0, c0, wp);
        acb_addmul(t, pp1, c1, wp);
        acb_addmul(t, pp2, c2, wp);
    }
    acb_submul_ui(t, c0, 2 * k, wp);
    if (k >= 1)
        acb_submul_ui(t, c1, k - 1, wp);
    acb_div_ui(gn, t, k + 1, wp);
    /* in midpoints: the residual of the equation of index k */
    if (res != NULL)
    {
        mag_hypot(res, arb_radref(acb_realref(gn)), arb_radref(acb_imagref(gn)));
        mag_mul_ui(res, res, k + 1);
        acb_get_mid(gn, gn);
    }
    acb_swap(c3, c2);
    acb_swap(c2, c1);
    acb_swap(c1, c0);
    acb_swap(c0, gn);
}

int
_sd_chord_integral(acb_t res, const sd_chord_plan * pl, const acb_t alpha, int sym,
    const acb_t nu, const acb_t wa0, const acb_t wb0, const acb_t cc)
{
    slong wp = pl->wp, K = pl->K, k, xp;
    int mode = pl->mode, ok = 0;
    acb_t A, B, N, wa, wb, wc, t, u, a, b, n1, g1, g2, ya, yb, pref;
    acb_t c0, c1, c2, c3, gn, S, Ea, Eb, PA, PB, M0, inv, pp0, pp1, pp2;
    mag_t Mg, q, err, hm, m1, m2, eacc, egacc, rk, rg;
    arf_t xa, xb;

    acb_init(A); acb_init(B); acb_init(N); acb_init(wa); acb_init(wb); acb_init(wc);
    acb_init(t); acb_init(u); acb_init(a); acb_init(b); acb_init(n1); acb_init(g1); acb_init(g2);
    acb_init(ya); acb_init(yb); acb_init(pref);
    acb_init(c0); acb_init(c1); acb_init(c2); acb_init(c3); acb_init(gn); acb_init(S);
    acb_init(Ea); acb_init(Eb); acb_init(PA); acb_init(PB); acb_init(M0); acb_init(inv);
    acb_init(pp0); acb_init(pp1); acb_init(pp2);
    mag_init(Mg); mag_init(q); mag_init(err); mag_init(hm); mag_init(m1); mag_init(m2); mag_init(eacc); mag_init(egacc); mag_init(rk); mag_init(rg);
    arf_init(xa); arf_init(xb);

    /* (w -> -w: alpha <-> beta, nu -> -nu, the integral changes sign) */
    if (pl->flip)
    {
        if (sym)
            acb_neg(A, alpha);
        else
            acb_zero(A);
        acb_set(B, alpha);
        acb_neg(N, nu);
        acb_neg(wa, wa0);
        acb_neg(wb, wb0);
    }
    else
    {
        acb_set(A, alpha);
        if (sym)
            acb_neg(B, alpha);
        else
            acb_zero(B);
        acb_set(N, nu);
        acb_set(wa, wa0);
        acb_set(wb, wb0);
    }

    /* the centre (exact if the ends are) and phi(w_c) - c, with the bits
       of the cancellation */
    acb_add(wc, wa, wb, ARF_PREC_EXACT);
    acb_mul_2exp_si(wc, wc, -1);
    /* (with the bits of the size of the terms of phi(w_c) - c) */
    {
        double lw = 0.0;
        if (acb_is_finite(wc) && acb_is_finite(cc))
        {
            double x = fabs(arf_get_d(arb_midref(acb_realref(wc)), ARF_RND_UP))
                + fabs(arf_get_d(arb_midref(acb_imagref(wc)), ARF_RND_UP));
            double ca = fabs(arf_get_d(arb_midref(acb_realref(cc)), ARF_RND_UP))
                + fabs(arf_get_d(arb_midref(acb_imagref(cc)), ARF_RND_UP));
            mag_t ma;
            mag_init(ma);
            acb_get_mag(ma, alpha);
            lw = fmax(mag_get_d_log2_approx(ma) + x * 1.4427, log2(1.0 + ca))
                + log2(2.0 + x);
            mag_clear(ma);
        }
        xp = wp + 30 + (slong) fmin(fmax(lw, 0.0), 1e6);
    }
    acb_exp(t, wc, xp);
    acb_mul(a, A, t, xp);
    acb_neg(u, wc);
    acb_exp(u, u, xp);
    acb_mul(b, B, u, xp);
    /* phi(w_c) - c: the same expression in either orientation */
    acb_add(pref, a, b, xp);
    acb_submul(pref, N, wc, xp);
    acb_sub(pref, pref, cc, xp);
    acb_exp(pref, pref, wp);

    /* y at the ends */
    acb_sub(t, wa, wc, xp);
    acb_expm1(ya, t, wp);
    acb_sub(t, wb, wc, xp);
    acb_expm1(yb, t, wp);

    acb_add_ui(n1, N, 1, wp);
    acb_sub(g1, a, b, wp);
    acb_sub(g1, g1, n1, wp);
    acb_mul_2exp_si(g2, n1, -1);
    acb_add(g2, g2, b, wp);

    /* the rest: M_g on |y| = rho, h = max |y| at the ends, q = h / rho */
    {
        mag_t rho;
        mag_init(rho);
        mag_set_d(rho, pl->rho);
        /* (rho as an exact double: use it as is; rho < 1) */
        acb_get_mag(hm, ya);
        acb_get_mag(m1, yb);
        mag_max(hm, hm, m1);
        mag_div(q, hm, rho);
        if (mag_cmp_2exp_si(q, 0) >= 0 || pl->rho >= 1.0)
        {
            mag_clear(rho);
            goto cleanup;
        }
        /* M_g = e^(max Re h) on |y| = rho */
        sdt_reh_range(xa, xb, mode, a, b, n1, rho);
        arb_set_arf(acb_realref(t), xa);
        arb_exp(acb_realref(t), acb_realref(t), MAG_BITS);
        arb_get_mag(Mg, acb_realref(t));
        /* (more terms if the bound is above the estimate of the plan) */
        if (arf_cmpabs_2exp_si(xa, 40) < 0 && arf_get_d(xa, ARF_RND_UP) > pl->lM + 2.0)
        {
            double lq = -log(mag_get_d(q));
            if (lq > 0.0)
                K += (slong) ceil((arf_get_d(xa, ARF_RND_UP) - pl->lM) / lq);
        }

        mag_clear(rho);
    }

    /* E at the ends */
    if (mode == 0)
    {
        acb_mul(t, g2, ya, wp); acb_add(t, t, g1, wp); acb_mul(t, t, ya, wp); acb_exp(Ea, t, wp);
        acb_mul(t, g2, yb, wp); acb_add(t, t, g1, wp); acb_mul(t, t, yb, wp); acb_exp(Eb, t, wp);
    }
    else if (mode == 1)
    {
        acb_mul(t, g1, ya, wp); acb_exp(Ea, t, wp);
        acb_mul(t, g1, yb, wp); acb_exp(Eb, t, wp);
    }
    else
    {
        acb_one(Ea);
        acb_one(Eb);
    }

    /* M_0 (quadratic), and the divisor of the reduction */
    if (mode == 0)
    {
        acb_t s, mu, x, e1, e2;
        slong mp;
        acb_init(s); acb_init(mu); acb_init(x); acb_init(e1); acb_init(e2);
        mp = wp + 64;
        /* s^2 = -g2, away from the branch cut of the square root */
        if (arf_sgn(arb_midref(acb_realref(g2))) > 0)
        {
            acb_sqrt(s, g2, mp);
            acb_mul_onei(s, s);
        }
        else
        {
            acb_neg(s, g2);
            acb_sqrt(s, s, mp);
        }
        acb_div(mu, g1, g2, mp);
        acb_mul_2exp_si(mu, mu, -1);
        /* the sign of s: the erfc arguments mostly in the right half-plane */
        acb_add(x, ya, mu, mp);
        acb_add(t, yb, mu, mp);
        acb_add(u, x, t, mp);
        acb_mul(u, u, s, mp);
        if (arf_sgn(arb_midref(acb_realref(u))) < 0)
            acb_neg(s, s);
        for (k = 0; k < 2; k++)
        {
            slong xb2;
            acb_add(x, k ? yb : ya, mu, mp);
            acb_mul(x, x, s, mp);
            /* E(y) exp(x^2) erfc(x), x^2 to the bits of its size */
            acb_get_mag(m1, x);
            xb2 = 2 * FLINT_MAX(mag_get_d_log2_approx(m1), 0) + 10;
            acb_mul(t, x, x, mp + xb2);
            acb_exp(t, t, mp);
            acb_hypgeom_erfc(u, x, mp);
            acb_mul(t, t, u, mp);
            acb_mul(k ? e2 : e1, t, k ? Eb : Ea, mp);
        }
        acb_sub(e1, e1, e2, mp);
        arb_const_sqrt_pi(acb_realref(t), mp);
        arb_zero(acb_imagref(t));
        acb_div(t, t, s, mp);
        acb_mul_2exp_si(t, t, -1);
        acb_mul(M0, e1, t, wp);
        acb_clear(s); acb_clear(mu); acb_clear(x); acb_clear(e1); acb_clear(e2);

        acb_mul_2exp_si(inv, g2, 1);
        acb_inv(inv, inv, wp);
    }
    else if (mode == 1)
    {
        acb_inv(inv, g1, wp);
    }

    /* the coefficients of P */
    if (mode == 0)
    {
        /* p2 = -3b - n1, p3 = -2b - n1 */
        acb_mul_ui(pp0, b, 3, wp); acb_add(pp0, pp0, n1, wp); acb_neg(pp0, pp0);
        acb_mul_2exp_si(pp1, b, 1); acb_add(pp1, pp1, n1, wp); acb_neg(pp1, pp1);
    }
    else if (mode == 1)
    {
        /* r1 = 2b + n1, r2 = b + n1 */
        acb_mul_2exp_si(pp0, b, 1); acb_add(pp0, pp0, n1, wp);
        acb_add(pp1, b, n1, wp);
    }
    else
    {
        /* q0 = g1, q1 = 2a - n1, q2 = a */
        acb_set(pp0, g1);
        acb_mul_2exp_si(pp1, a, 1); acb_sub(pp1, pp1, n1, wp);
        acb_set(pp2, a);
    }

    acb_one(c0);
    acb_zero(c1); acb_zero(c2); acb_zero(c3);
    acb_zero(S);

    /* the coefficients g_k are computed in midpoints (sdt_next): their
       error is bounded from the residuals of their equations on
       |y| = r_g, h < r_g < min(rho, 1), accumulated in egacc */
    mag_zero(eacc);
    mag_zero(egacc);
    mag_one(rk);
    mag_set_d(rg, FLINT_MIN(1.25 * mag_get_d(hm), 0.5 * (mag_get_d(hm) + pl->rho)));
    if (mag_cmp(rg, hm) <= 0 || mag_cmp_2exp_si(rg, 0) >= 0)
        goto cleanup;

    if (mode == 2)
    {
        /* plain: M_k = (y_b^(k+1) - y_a^(k+1)) / (k+1) */
        acb_set(PA, ya);
        acb_set(PB, yb);
        for (k = 0; k < K; k++)
        {
            acb_sub(t, PB, PA, wp);
            acb_div_ui(t, t, k + 1, wp);
            acb_addmul(S, c0, t, wp);
            acb_mul(PA, PA, ya, wp);
            acb_mul(PB, PB, yb, wp);
            sdt_next(c0, c1, c2, c3, gn, t, mode, pp0, pp1, pp2, k, wp, m1);
            mag_mul(m1, m1, rk);
            mag_add(egacc, egacc, m1);
            mag_mul(rk, rk, rg);
        }
    }
    else
    {
        /* the reduction Q' + (2 g2 y + g1) Q = G - kappa (quadratic) or
           Q' + g1 Q = G (linear) for G = sum_(k<K) g_k y^k, downwards,
           with Q(y_a), Q(y_b) by Horner on the way; the coefficients
           all kept, or (if they would take too much memory) in blocks
           of bs, recomputed from checkpoints of the window */
        slong bs, nck, j, n, lo, hi;
        acb_ptr ck, blk;
        acb_t Q0, Q1, Q2, Ha, Hb;
        int store = ((double) K * (double) wp <= SDT_STORE_BITS);

        bs = store ? K : FLINT_MAX(16, 2 * (slong) sqrt((double) K));
        nck = (K + bs - 1) / bs;
        ck = _acb_vec_init(4 * nck);
        blk = _acb_vec_init(bs);
        acb_init(Q0); acb_init(Q1); acb_init(Q2); acb_init(Ha); acb_init(Hb);

        for (k = 0; k < K; k++)
        {
            if (store)
                acb_set(blk + k, c0);
            else if (k % bs == 0)
            {
                acb_set(ck + 4 * (k / bs) + 0, c0);
                acb_set(ck + 4 * (k / bs) + 1, c1);
                acb_set(ck + 4 * (k / bs) + 2, c2);
                acb_set(ck + 4 * (k / bs) + 3, c3);
            }
            if (k + 1 < K)
            {
                sdt_next(c0, c1, c2, c3, gn, t, mode, pp0, pp1, pp2, k, wp, m1);
                mag_mul(m1, m1, rk);
                mag_add(egacc, egacc, m1);
                mag_mul(rk, rk, rg);
            }
        }

        /* Q_n (Q1) and Q_(n+1) (Q2), from Q_K = Q_(K-1) = 0 (quadratic)
           or Q_K = 0 (linear) */
        acb_zero(Q1); acb_zero(Q2);
        acb_zero(Ha); acb_zero(Hb);
        for (j = nck - 1; j >= 0; j--)
        {
            lo = j * bs;
            hi = FLINT_MIN(K, lo + bs);
            if (!store)
            {
                acb_set(c0, ck + 4 * j + 0);
                acb_set(c1, ck + 4 * j + 1);
                acb_set(c2, ck + 4 * j + 2);
                acb_set(c3, ck + 4 * j + 3);
                for (k = lo; k < hi; k++)
                {
                    acb_set(blk + (k - lo), c0);
                    if (k + 1 < hi)
                        sdt_next(c0, c1, c2, c3, gn, t, mode, pp0, pp1, pp2, k, wp, m1);
                }
            }

            for (n = hi - 1; n >= lo; n--)
            {
                if (mode == 0 && n == 0)
                    break;
                /* quadratic: Q_(n-1) = (g_n - g1 Q_n - (n+1) Q_(n+1)) / (2 g2),
                   linear: Q_n = (g_n - (n+1) Q_(n+1)) / g1, as a ball
                   from the exact midpoints of the earlier ones; its
                   midpoint is kept, and its radius eps acts as an error
                   of (2 g2 or g1) eps in g_n, which reaches the sum times
                   M_n, |M_n| <= L h^n max|E| (added below) */
                acb_set(t, blk + (n - lo));
                if (mode == 0)
                {
                    acb_submul(t, g1, Q1, wp);
                    acb_submul_ui(t, Q2, n + 1, wp);
                }
                else
                {
                    acb_submul_ui(t, Q1, n + 1, wp);
                }
                acb_mul(Q0, t, inv, wp);
                mag_hypot(m1, arb_radref(acb_realref(Q0)), arb_radref(acb_imagref(Q0)));
                mag_pow_ui(m2, hm, n);
                mag_mul(m1, m1, m2);
                mag_add(eacc, eacc, m1);
                acb_get_mid(Q0, Q0);
                acb_mul(Ha, Ha, ya, wp); acb_add(Ha, Ha, Q0, wp);
                acb_mul(Hb, Hb, yb, wp); acb_add(Hb, Hb, Q0, wp);
                if (mode == 0)
                {
                    acb_swap(Q2, Q1);
                    acb_swap(Q1, Q0);     /* Q1 = Q_(n-1), Q2 = Q_n */
                }
                else
                {
                    acb_swap(Q1, Q0);     /* Q1 = Q_n */
                }
            }
        }

        /* the integral: Q(y_b) E_b - Q(y_a) E_a (+ kappa M_0,
           kappa = g_0 - Q_1 - g1 Q_0 with Q1 = Q_0, Q2 = Q_1 now) */
        acb_mul(S, Hb, Eb, wp);
        acb_submul(S, Ha, Ea, wp);
        if (mode == 0)
        {
            acb_one(t);
            acb_sub(t, t, Q2, wp);
            acb_submul(t, g1, Q1, wp);
            acb_addmul(S, t, M0, wp);
        }

        _acb_vec_clear(ck, 4 * nck);
        _acb_vec_clear(blk, bs);
        acb_clear(Q0); acb_clear(Q1); acb_clear(Q2); acb_clear(Ha); acb_clear(Hb);
    }

    /* the rest, M_g q^K / (1 - q) L max|E|; the residuals of the
       reduction, (2 g2 or g1) eacc L max|E|; the coefficients: their
       error e = G~ - G solves (1+y)^2 e' = P e + eps, e(0) = 0, so
       e(y) = g(y) int_0^y eps / ((1+t)^2 g(t)) dt, and on |y| = r_g,
       |e| <= e^(max Re h - min Re h) r_g / (1 - r_g)^2 sum |eps_k| r_g^k,
       sum |e_k| h^k <= that / (1 - h / r_g), times L max|E| */
    {
        mag_t L, Em, one, m3, m4;
        mag_init(L); mag_init(Em); mag_init(one); mag_init(m3); mag_init(m4);
        mag_one(one);
        acb_sub(t, yb, ya, wp);
        acb_get_mag(L, t);

        mag_pow_ui(err, q, K);
        mag_sub_lower(m1, one, q);
        mag_div(err, err, m1);
        mag_mul(err, err, Mg);

        if (mode != 2)
        {
            if (mode == 0)
            {
                acb_get_mag(m1, g2);
                mag_mul_2exp_si(m1, m1, 1);
            }
            else
                acb_get_mag(m1, g1);
            mag_mul(m1, m1, eacc);
            mag_add(err, err, m1);
        }

        sdt_reh_range(xa, xb, mode, a, b, n1, rg);
        arf_sub(xa, xa, xb, MAG_BITS, ARF_RND_UP);
        arb_set_arf(acb_imagref(t), xa);
        arb_exp(acb_imagref(t), acb_imagref(t), MAG_BITS);
        arb_get_mag(m3, acb_imagref(t));
        mag_mul(m3, m3, rg);
        mag_sub_lower(m4, one, rg);
        mag_mul_lower(m4, m4, m4);
        mag_div(m3, m3, m4);
        mag_div(m4, hm, rg);
        mag_sub_lower(m4, one, m4);
        mag_div(m3, m3, m4);
        mag_mul(m3, m3, egacc);
        mag_add(err, err, m3);

        mag_mul(err, err, L);

        if (mode != 2)
        {
            sdt_re_kernel(xa, mode, g1, g2, ya, wp);
            sdt_re_kernel(xb, mode, g1, g2, yb, wp);
            arf_max(xa, xa, xb);
            if (mode == 0)
            {
                /* + |g2| L^2 / 4 */
                acb_get_mag(m1, g2);
                mag_mul(m1, m1, L);
                mag_mul(m1, m1, L);
                mag_mul_2exp_si(m1, m1, -2);
                arf_set_mag(xb, m1);
                arf_add(xa, xa, xb, MAG_BITS, ARF_RND_UP);
            }
            arb_set_arf(acb_realref(t), xa);
            arb_exp(acb_realref(t), acb_realref(t), MAG_BITS);
            arb_get_mag(Em, acb_realref(t));
            mag_mul(err, err, Em);
        }

        acb_add_error_mag(S, err);
        mag_clear(L); mag_clear(Em); mag_clear(one); mag_clear(m3); mag_clear(m4);
    }

    acb_mul(res, S, pref, wp);
    if (pl->flip)
        acb_neg(res, res);
    ok = acb_is_finite(res);

cleanup:
    acb_clear(A); acb_clear(B); acb_clear(N); acb_clear(wa); acb_clear(wb); acb_clear(wc);
    acb_clear(t); acb_clear(u); acb_clear(a); acb_clear(b); acb_clear(n1); acb_clear(g1); acb_clear(g2);
    acb_clear(ya); acb_clear(yb); acb_clear(pref);
    acb_clear(c0); acb_clear(c1); acb_clear(c2); acb_clear(c3); acb_clear(gn); acb_clear(S);
    acb_clear(Ea); acb_clear(Eb); acb_clear(PA); acb_clear(PB); acb_clear(M0); acb_clear(inv);
    acb_clear(pp0); acb_clear(pp1); acb_clear(pp2);
    mag_clear(Mg); mag_clear(q); mag_clear(err); mag_clear(hm); mag_clear(m1); mag_clear(m2); mag_clear(eacc); mag_clear(egacc); mag_clear(rk); mag_clear(rg);
    arf_clear(xa); arf_clear(xb);
    return ok;
}
