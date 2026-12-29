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
    Taylor chords for the exp-log integrals (exp_log_integration.c): the
    integral of exp(phi(t) - c),

        phi(t) = k + lambda t + sum_j mu_j Log(al_j + be_j t),

    over a cell [m + s_a, m + s_b] by a power series at its centre m, at
    high precision in place of the Gauss-Legendre rule.  The method is
    that of sd_chord.c (which see): with s = t - m, d_j = (al_j + be_j m) /
    be_j for the terms with be_j != 0, and the disk |s| < R free of the
    singular points and of the cuts (so that the principal logarithms
    split as Log(al_j + be_j m) + log(1 + s / d_j)),

        exp(phi(m + s) - phi(m)) = F(s) = exp(g1 s + sum_j mu_j r2(s / d_j)),
        r2(x) = log(1 + x) - x,  g1 = phi'(m),

    and in sigma = s / R (R a power of two, |sigma| < 1 on the disk),
    F = E g with a kernel E = exp(g1 sigma + g2 sigma^2) (quadratic mode,
    g2 = phi''(m) R^2 / 2), exp(g1 sigma) (linear) or 1 (plain), and
    g = e^h:

        quadratic: h = sum_j mu_j r3(x_j),  r3(x) = log(1 + x) - x + x^2/2,
        linear:    h = sum_j mu_j r2(x_j),
        plain:     h = g1 sigma + sum_j mu_j r2(x_j),

    x_j = sigma / d_j (all normalized by R).  With D = prod_j (1 + x_j),
    D g' = P g for the polynomial P = D h' (of degree at most nt + 1):

        quadratic: P = sum_j mu_j sigma^2 / d_j^3 prod_(i != j) (1 + x_i),
        linear:    P = -sum_j mu_j sigma / d_j^2 prod_(i != j) (1 + x_i),
        plain:     P = g1 D + (the linear one),

    so the Taylor coefficients satisfy
    (k+1) g_(k+1) = sum_i P_i g_(k-i) - sum_(i>=1) D_i (k+1-i) g_(k+1-i).
    The rest by Cauchy with |g| <= e^(max Re h) on |sigma| = rho; the
    coefficients and the reduction Q (Q' + (2 g2 sigma + g1) Q = G - kappa,
    or Q' + g1 Q = G) in midpoints with their residuals; the error e of
    the coefficients from D e' = P e + eps, e = g int eps / (D g), with
    |D| >= prod_j (1 - r / |d_j|) on |sigma| <= r; the precision of each
    step from its weight in the result; all as in sd_chord.c.
*/

#include <math.h>
#include "acb.h"
#include "fmpq.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/sd.h"
#include "acb_hypgeom/chord_impl.h"
#include "acb_hypgeom/exp_log_chord.h"

/* (the largest |sigma| at the ends of a chord) */
#define ELC_HMAX 0.0625
/* (the largest rho of the majorants) */
#define ELC_RHOMAX 0.6
/* (the plain mode where the kernel would be this weak on the disk) */
#define ELC_PLAIN_BOUND 60.0
/* (the largest number of terms) */
#define ELC_KMAX 10000000
/* (the coefficients of a chord all kept up to this many bits) */
#define ELC_STORE_BITS 1.0e9
/* (the levels of refinement of the arcs for the extremes of Re h) */
#define ELC_ARC_DEPTH 6

#define WMAX (ELC_MAXTERMS + 2)

/* ------------------------------------------------------------------ */
/* double precision                                                    */

/* log(1 + x) - x and log(1 + x) - x + x^2/2, for x not near -1 */
static cd
elc_r2_d(cd x)
{
    if (cd_abs(x) < 0.1)
    {
        /* -x^2/2 + x^3/3 - ... */
        cd s = cd_make(0.0, 0.0), p = cd_mul(x, x);
        int n;
        for (n = 2; n < 30; n++)
        {
            cd t = cd_scale(p, ((n % 2) ? 1.0 : -1.0) / n);
            s = cd_add(s, t);
            p = cd_mul(p, x);
        }
        return s;
    }
    else
    {
        cd l = cd_make(0.5 * log1p(2.0 * x.re + x.re * x.re + x.im * x.im), atan2(x.im, 1.0 + x.re));
        return cd_sub(l, x);
    }
}

static double
elc_reh_d(int mode, int nt, const cd * mu, const cd * d, cd g1, cd sg)
{
    cd v = cd_make(0.0, 0.0);
    int j;
    for (j = 0; j < nt; j++)
    {
        cd x = cd_div(sg, d[j]), r = elc_r2_d(x);
        if (mode == 0)
            r = cd_add(r, cd_scale(cd_mul(x, x), 0.5));
        v = cd_add(v, cd_mul(mu[j], r));
    }
    if (mode == 2)
        v = cd_add(v, cd_mul(g1, sg));
    return v.re;
}

/* estimates of the extremes of Re h on |sigma| = r */
static void
elc_reh_range_d(double * hi, double * lo, int mode, int nt, const cd * mu, const cd * d, cd g1, double r)
{
    double v[32], mx, mn, p, q, e;
    int j, jx = 0, jn = 0, N = 32;
    for (j = 0; j < N; j++)
    {
        v[j] = elc_reh_d(mode, nt, mu, d, g1, cd_scale(cd_expi((2 * j + 1) * 3.141592653589793 / N), r));
        if (v[j] > v[jx]) jx = j;
        if (v[j] < v[jn]) jn = j;
    }
    p = v[(jx + N - 1) % N]; q = v[(jx + 1) % N];
    e = p + q - 2 * v[jx];
    mx = v[jx] + ((e < 0.0) ? -(q - p) * (q - p) / (8 * e) : 0.0);
    p = v[(jn + N - 1) % N]; q = v[(jn + 1) % N];
    e = p + q - 2 * v[jn];
    mn = v[jn] - ((e > 0.0) ? (q - p) * (q - p) / (8 * e) : 0.0);
    *hi = mx + 0.5 + 0.01 * fabs(mx);
    *lo = mn - 0.5 - 0.01 * fabs(mn);
}

/* the coefficients of D = prod_j (1 + sigma / d_j) and of P = D h' */
static void
elc_poly_d(cd * D, cd * P, int * degP, int mode, int nt, const cd * mu, const cd * d, cd g1)
{
    cd Q[WMAX];
    int i, j, l;

    for (i = 0; i < WMAX; i++)
        D[i] = P[i] = cd_make(0.0, 0.0);
    D[0] = cd_make(1.0, 0.0);
    for (j = 0; j < nt; j++)
    {
        cd r = cd_div(cd_make(1.0, 0.0), d[j]);
        for (i = j + 1; i >= 1; i--)
            D[i] = cd_add(D[i], cd_mul(D[i - 1], r));
    }

    for (j = 0; j < nt; j++)
    {
        /* Q = prod_(i != j) (1 + sigma / d_i) */
        cd c, r;
        int dq = 0;
        for (i = 0; i < WMAX; i++)
            Q[i] = cd_make(0.0, 0.0);
        Q[0] = cd_make(1.0, 0.0);
        for (l = 0; l < nt; l++)
        {
            if (l == j)
                continue;
            r = cd_div(cd_make(1.0, 0.0), d[l]);
            dq++;
            for (i = dq; i >= 1; i--)
                Q[i] = cd_add(Q[i], cd_mul(Q[i - 1], r));
        }
        r = cd_div(cd_make(1.0, 0.0), d[j]);
        if (mode == 0)
        {
            /* mu_j / d_j^3 sigma^2 Q */
            c = cd_mul(mu[j], cd_mul(r, cd_mul(r, r)));
            for (i = 0; i <= dq; i++)
                P[i + 2] = cd_add(P[i + 2], cd_mul(c, Q[i]));
        }
        else
        {
            /* -mu_j / d_j^2 sigma Q */
            c = cd_neg(cd_mul(mu[j], cd_mul(r, r)));
            for (i = 0; i <= dq; i++)
                P[i + 1] = cd_add(P[i + 1], cd_mul(c, Q[i]));
        }
    }
    if (mode == 2)
        for (i = 0; i <= nt; i++)
            P[i] = cd_add(P[i], cd_mul(g1, D[i]));
    *degP = (mode == 0) ? nt + 1 : nt;
}

typedef struct
{
    int nt;
    cd mu[ELC_MAXTERMS], d[ELC_MAXTERMS];
    cd g1, g2, ya, yb;
    double hy, L, tolc;
}
elc_data;

static int
elc_plan_mode(elc_plan * pl, double * cost, int mode, const elc_data * Dt, slong wpmax)
{
    double hy = Dt->hy, L = Dt->L, lL = log(L), ag2 = cd_abs(Dt->g2);
    double Emax, bestK = INFINITY, bestrho = 0.0, lM = 0.0, wp, dmin = INFINITY;
    cd g1 = Dt->g1, g2 = Dt->g2, D[WMAX], P[WMAX];
    sdt_x * g;
    slong K, k;
    int j, degP;

    if (!(hy <= ELC_HMAX) || !(L > 0.0))
        return 0;
    for (j = 0; j < Dt->nt; j++)
        dmin = fmin(dmin, cd_abs(Dt->d[j]));

    if (mode == 0)
        Emax = fmax(cd_add(cd_mul(g1, Dt->ya), cd_mul(g2, cd_mul(Dt->ya, Dt->ya))).re,
                    cd_add(cd_mul(g1, Dt->yb), cd_mul(g2, cd_mul(Dt->yb, Dt->yb))).re) + 0.25 * ag2 * L * L;
    else if (mode == 1)
        Emax = fmax(cd_mul(g1, Dt->ya).re, cd_mul(g1, Dt->yb).re);
    else
        Emax = 0.0;

    /* rho */
    {
        double r0 = 1.02 * hy, r1 = fmin(ELC_RHOMAX, 0.95 * dmin), step, base = 0.0;
        double lo, hi, rho, num, Kt;
        int jj;
        if (!(r0 < r1))
            return 0;
        step = (r1 - r0) / 7;
        for (jj = 0; jj < 8 + 4; jj++)
        {
            if (jj < 8)
                rho = r0 + step * jj;
            else
            {
                if (jj == 8)
                    base = bestrho;
                rho = base + step * ((jj < 10) ? -(jj - 7) : (jj - 9)) / 3.0;
                if (!(rho > r0 && rho < r1))
                    continue;
            }
            elc_reh_range_d(&hi, &lo, mode, Dt->nt, Dt->mu, Dt->d, g1, rho);
            num = hi + lL + Emax - log1p(-hy / rho) - Dt->tolc;
            Kt = (num <= 0.0) ? 1.0 : ceil(num / log(rho / hy));
            if (Kt < bestK)
            {
                bestK = Kt;
                bestrho = rho;
                lM = hi;
            }
        }
    }

    if (!(bestK <= ELC_KMAX))
        return 0;
    K = (slong) bestK;

    elc_poly_d(D, P, &degP, mode, Dt->nt, Dt->mu, Dt->d, g1);

    {
        cd c[2 * WMAX + 2];
        sdt_x x[2 * WMAX + 2], Q0, Q1, Q2;
        double best = -INFINITY, bestg = -INFINITY, hi, lo, lden;
        double rg = fmin(1.25 * hy, 0.5 * (hy + bestrho)), lrg = log(rg / hy);

        g = flint_malloc(sizeof(sdt_x) * (K + 1));
        g[0] = sdt_x_make(cd_make(1.0, 0.0), 0);
        for (k = 0; k + 1 <= K; k++)
        {
            /* (k+1) gs_(k+1) = sum_i P_i h^(i+1) gs_(k-i)
                                - sum_(i>=1) D_i h^i (k+1-i) gs_(k+1-i) */
            int n = 0, i;
            for (i = 0; i <= degP && i <= k; i++)
                if (P[i].re != 0.0 || P[i].im != 0.0)
                {
                    c[n] = cd_scale(P[i], pow(hy, i + 1));
                    x[n++] = g[k - i];
                }
            for (i = 1; i <= Dt->nt && i <= k + 1; i++)
                if (D[i].re != 0.0 || D[i].im != 0.0)
                {
                    c[n] = cd_scale(D[i], -pow(hy, i) * (double) (k + 1 - i));
                    x[n++] = g[k + 1 - i];
                }
            bestg = fmax(bestg, sdt_x_maxlog(n, c, x) + k * lrg);
            g[k + 1] = sdt_x_lin(n, c, x);
            g[k + 1] = sdt_x_scale(g[k + 1], cd_make(1.0 / (k + 1.0), 0.0));
        }

        /* e^(max Re h - min Re h) r_g / prod (1 - r_g / |d_j|) / (1 - h / r_g) */
        elc_reh_range_d(&hi, &lo, mode, Dt->nt, Dt->mu, Dt->d, g1, rg);
        lden = 0.0;
        for (j = 0; j < Dt->nt; j++)
            lden += log1p(-rg / cd_abs(Dt->d[j]));
        bestg += hi - lo + log(rg) - lden - log1p(-hy / rg);

        if (mode == 2)
        {
            for (k = 0; k < K; k++)
                best = fmax(best, sdt_x_log(g[k]));
        }
        else
        {
            Q1 = Q2 = sdt_x_make(cd_make(0.0, 0.0), 0);
            if (mode == 0)
            {
                for (k = K - 1; k >= 1; k--)
                {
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
        wp = (best - Dt->tolc) / SD_LN2 + 48.0 + 2.0 * log2(bestK + 1.0);
    }

    if (!(wp <= (double) wpmax))
        return 0;

    pl->K = K;
    pl->rho = bestrho;
    pl->lM = lM;
    pl->wp = FLINT_MAX((slong) wp, 32);
    pl->mode = mode;
    /* (full products per term: the coefficients about degP + nt, the
       reduction 2 and Horner 2) */
    *cost = bestK * pow(wp, 1.6) * ((mode == 2) ? (degP + 1 + Dt->nt + 3.0)
        : (degP + 1 + Dt->nt + 4.0));
    return 1;
}

int
_acb_hypgeom_exp_log_chord_plan(elc_plan * pl, int nt, const cd * mu, const cd * d,
    cd g1, cd g2, cd sa, cd sb, double R, double phimc, double logtol, slong wpmax)
{
    elc_data Dt;
    elc_plan tmp;
    double cost, best = INFINITY;
    int j, mode, ok = 0;

    if (nt < 0 || nt > ELC_MAXTERMS || !(R > 0.0))
        return 0;

    Dt.nt = nt;
    for (j = 0; j < nt; j++)
    {
        Dt.mu[j] = mu[j];
        Dt.d[j] = cd_scale(d[j], 1.0 / R);
    }
    Dt.g1 = cd_scale(g1, R);
    Dt.g2 = cd_scale(g2, R * R);
    Dt.ya = cd_scale(sa, 1.0 / R);
    Dt.yb = cd_scale(sb, 1.0 / R);
    Dt.hy = fmax(cd_abs(Dt.ya), cd_abs(Dt.yb));
    Dt.L = cd_abs(cd_sub(Dt.yb, Dt.ya));
    /* (the integral is R times the one in sigma) */
    Dt.tolc = logtol - phimc - log(R);

    for (mode = 0; mode < 3; mode++)
    {
        if (mode == 2)
        {
            double r = 2.0 * Dt.hy;
            if (cd_abs(Dt.g1) * r + cd_abs(Dt.g2) * r * r > ELC_PLAIN_BOUND)
                continue;
        }
        /* (no quadratic kernel without curvature) */
        if (mode == 0 && !(cd_abs(Dt.g2) > 0.0))
            continue;
        if (elc_plan_mode(&tmp, &cost, mode, &Dt, wpmax) && cost < best)
        {
            best = cost;
            *pl = tmp;
            ok = 1;
        }
    }

    pl->cost = best;
    pl->logtol = logtol;
    pl->R = R;
    return ok;
}

/* ------------------------------------------------------------------ */
/* ball arithmetic                                                     */

/* h and h' at sigma (mode as above), in res and der */
static void
elc_h_acb(acb_t res, acb_t der, int mode, int nt, acb_srcptr mu, acb_srcptr d, const acb_t g1,
    const acb_t sg, slong prec)
{
    acb_t x, l, t, u;
    int j;

    acb_init(x); acb_init(l); acb_init(t); acb_init(u);
    acb_zero(res);
    acb_zero(der);
    for (j = 0; j < nt; j++)
    {
        acb_div(x, sg, d + j, prec);
        /* r2 = log1p(x) - x; r2' = -x / (1 + x) (per d) */
        acb_log1p(l, x, prec);
        acb_sub(l, l, x, prec);
        acb_add_ui(u, x, 1, prec);
        acb_div(t, x, u, prec);
        acb_neg(t, t);
        if (mode == 0)
        {
            /* r3 = r2 + x^2/2, r3' = x^2 / (1 + x) */
            acb_mul(u, x, x, prec);
            acb_mul_2exp_si(u, u, -1);
            acb_add(l, l, u, prec);
            acb_add(t, t, x, prec);
        }
        acb_addmul(res, mu + j, l, prec);
        acb_div(t, t, d + j, prec);
        acb_addmul(der, mu + j, t, prec);
    }
    if (mode == 2)
    {
        acb_addmul(res, g1, sg, prec);
        acb_add(der, der, g1, prec);
    }
    acb_clear(x); acb_clear(l); acb_clear(t); acb_clear(u);
}

/* rigorous bounds hi >= max Re h, lo <= min Re h on |sigma| = r, by
   arcs with first- and second-order margins, the arcs refined where the
   bound passes the best value found by more than half a nat (as
   sdt_reh_range in sd_chord.c); needs r < |d_j| */
static void
elc_reh_range(arf_t hi, arf_t lo, int mode, int nt, acb_srcptr mu, acb_srcptr d, const acb_t g1,
    const mag_t r)
{
    slong prec = 64, j, N, nst, alloc, lev, jj;
    mag_t d1, d2, M2, t1, t2, dt, marg, am, ad, a, s1;
    acb_t y, hv, hd;
    arb_t sn, cs, f;
    arf_t bmax, bmin, fu, fl, e;
    fmpq_t th;
    slong * st;
    int pass;

    mag_init(d1); mag_init(d2); mag_init(M2); mag_init(t1); mag_init(t2); mag_init(dt); mag_init(marg);
    mag_init(am); mag_init(ad); mag_init(a); mag_init(s1);
    acb_init(y); acb_init(hv); acb_init(hd);
    arb_init(sn); arb_init(cs); arb_init(f);
    arf_init(bmax); arf_init(bmin); arf_init(fu); arf_init(fl); arf_init(e);
    fmpq_init(th);

    arf_neg_inf(hi);
    arf_pos_inf(lo);

    /* |h'| <= d1, |h''| <= d2 on |sigma| <= r: with a = r / |d|,
       quadratic |mu| (a^2 / ((1-a) |d|), (2a + a^2) / ((1-a)^2 |d|^2)),
       linear and plain |mu| (a / ((1-a) |d|), 1 / ((1-a)^2 |d|^2)),
       plain |g1| more in d1 */
    mag_zero(d1);
    mag_zero(d2);
    for (j = 0; j < nt; j++)
    {
        acb_get_mag(am, mu + j);
        acb_get_mag_lower(ad, d + j);
        mag_div(a, r, ad);
        if (mag_cmp_2exp_si(a, 0) >= 0)
            goto cleanup;
        mag_one(s1);
        mag_sub_lower(s1, s1, a);
        if (mode == 0)
        {
            mag_mul(t1, a, a);
            mag_div(t1, t1, s1);
            mag_div(t1, t1, ad);
            mag_mul_2exp_si(t2, a, 1);
            mag_addmul(t2, a, a);
            mag_div(t2, t2, s1);
            mag_div(t2, t2, s1);
            mag_div(t2, t2, ad);
            mag_div(t2, t2, ad);
        }
        else
        {
            mag_div(t1, a, s1);
            mag_div(t1, t1, ad);
            mag_one(t2);
            mag_div(t2, t2, s1);
            mag_div(t2, t2, s1);
            mag_div(t2, t2, ad);
            mag_div(t2, t2, ad);
        }
        mag_addmul(d1, am, t1);
        mag_addmul(d2, am, t2);
    }
    if (mode == 2)
    {
        acb_get_mag(t1, g1);
        mag_add(d1, d1, t1);
    }
    mag_mul(M2, r, d1);
    mag_mul(t1, r, r);
    mag_mul(t1, t1, d2);
    mag_add(M2, M2, t1);

    N = (slong) ceil(3.2 * sqrt(mag_get_d(M2) / 4.0));
    N = FLINT_MAX(N, 16);
    N = FLINT_MIN(N, 1024);

    arf_neg_inf(bmax);
    arf_pos_inf(bmin);
    alloc = 2 * N + 64;
    st = flint_malloc(sizeof(slong) * 2 * alloc);

    for (pass = 0; pass < 2; pass++)
    {
        nst = 0;
        for (j = N - 1; j >= 0; j--)
        {
            st[2 * nst] = j;
            st[2 * nst + 1] = 0;
            nst++;
        }
        while (nst > 0)
        {
            nst--;
            jj = st[2 * nst];
            lev = st[2 * nst + 1];

            fmpq_set_si(th, 2 * jj + 1, N);
            fmpq_div_2exp(th, th, lev);
            mag_set_ui(dt, 4);
            mag_div_ui(dt, dt, N);
            mag_mul_2exp_si(dt, dt, -lev);
            arb_sin_cos_pi_fmpq(sn, cs, th, prec);
            arf_set_mag(arb_midref(f), r);
            mag_zero(arb_radref(f));
            arb_mul(acb_realref(y), cs, f, prec);
            arb_mul(acb_imagref(y), sn, f, prec);
            elc_h_acb(hv, hd, mode, nt, mu, d, g1, y, prec);

            /* margin: min(|f'(t0)| dt + M2 dt^2 / 2, r d1 dt) */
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

            if (!arb_is_finite(acb_realref(hv)) || !mag_is_finite(marg))
            {
                arf_pos_inf(hi);
                arf_neg_inf(lo);
                pass = 2;
                break;
            }

            arb_get_lbound_arf(fl, acb_realref(hv), prec);
            arb_get_ubound_arf(fu, acb_realref(hv), prec);
            arf_max(bmax, bmax, fl);
            arf_min(bmin, bmin, fu);
            if (pass == 0)
                continue;

            arb_set(f, acb_realref(hv));
            arb_add_error_mag(f, marg);
            arb_get_ubound_arf(fu, f, prec);
            arb_get_lbound_arf(fl, f, prec);
            {
                int ref;
                arf_sub(e, fu, bmax, prec, ARF_RND_UP);
                ref = (arf_cmp_2exp_si(e, -1) > 0);
                arf_sub(e, bmin, fl, prec, ARF_RND_UP);
                ref = ref || (arf_cmp_2exp_si(e, -1) > 0);
                if (ref && lev < ELC_ARC_DEPTH)
                {
                    if (nst + 2 > alloc)
                    {
                        alloc = 2 * alloc;
                        st = flint_realloc(st, sizeof(slong) * 2 * alloc);
                    }
                    st[2 * nst] = 2 * jj + 1;
                    st[2 * nst + 1] = lev + 1;
                    nst++;
                    st[2 * nst] = 2 * jj;
                    st[2 * nst + 1] = lev + 1;
                    nst++;
                    continue;
                }
            }
            arf_max(hi, hi, fu);
            arf_min(lo, lo, fl);
        }
    }
    flint_free(st);

cleanup:
    mag_clear(d1); mag_clear(d2); mag_clear(M2); mag_clear(t1); mag_clear(t2); mag_clear(dt); mag_clear(marg);
    mag_clear(am); mag_clear(ad); mag_clear(a); mag_clear(s1);
    acb_clear(y); acb_clear(hv); acb_clear(hd);
    arb_clear(sn); arb_clear(cs); arb_clear(f);
    arf_clear(bmax); arf_clear(bmin); arf_clear(fu); arf_clear(fl); arf_clear(e);
    fmpq_clear(th);
}

/* the polynomials D and P in balls (as elc_poly_d) */
static void
elc_poly_acb(acb_ptr D, acb_ptr P, int * degP, int mode, int nt, acb_srcptr mu, acb_srcptr d,
    const acb_t g1, slong prec)
{
    acb_ptr Q;
    acb_t r, c;
    int i, j, l, dq;

    Q = _acb_vec_init(WMAX);
    acb_init(r);
    acb_init(c);
    _acb_vec_zero(D, WMAX);
    _acb_vec_zero(P, WMAX);
    acb_one(D);
    for (j = 0; j < nt; j++)
    {
        acb_inv(r, d + j, prec);
        for (i = j + 1; i >= 1; i--)
            acb_addmul(D + i, D + i - 1, r, prec);
    }
    for (j = 0; j < nt; j++)
    {
        _acb_vec_zero(Q, WMAX);
        acb_one(Q);
        dq = 0;
        for (l = 0; l < nt; l++)
        {
            if (l == j)
                continue;
            acb_inv(r, d + l, prec);
            dq++;
            for (i = dq; i >= 1; i--)
                acb_addmul(Q + i, Q + i - 1, r, prec);
        }
        acb_inv(r, d + j, prec);
        acb_mul(c, r, r, prec);
        acb_mul(c, c, mu + j, prec);
        if (mode == 0)
        {
            acb_mul(c, c, r, prec);
            for (i = 0; i <= dq; i++)
                acb_addmul(P + i + 2, c, Q + i, prec);
        }
        else
        {
            for (i = 0; i <= dq; i++)
                acb_submul(P + i + 1, c, Q + i, prec);
        }
    }
    if (mode == 2)
        for (i = 0; i <= nt; i++)
            acb_addmul(P + i, g1, D + i, prec);
    *degP = (mode == 0) ? nt + 1 : nt;
    _acb_vec_clear(Q, WMAX);
    acb_clear(r);
    acb_clear(c);
}

/* the next coefficient from the window c[0..] = g_k, g_(k-1), ...
   (shifted; c[WMAX - 1] dropped); with res, in midpoints, the residual
   of the equation of index k */
static void
elc_next(acb_ptr c, acb_t t, acb_t u, acb_srcptr D, acb_srcptr P, int degP, int nt, slong k,
    slong prec, mag_ptr res)
{
    int i;

    acb_zero(t);
    for (i = 0; i <= degP && i <= k; i++)
        if (!acb_is_zero(P + i))
            acb_addmul(t, P + i, c + i, prec);
    for (i = 1; i <= nt && i <= k + 1; i++)
    {
        /* - D_i (k+1-i) g_(k+1-i), g_(k+1-i) = c[i - 1] */
        if (acb_is_zero(D + i))
            continue;
        acb_mul_ui(u, c + i - 1, k + 1 - i, prec);
        acb_submul(t, D + i, u, prec);
    }
    acb_div_ui(t, t, k + 1, prec);
    if (res != NULL)
    {
        mag_hypot(res, arb_radref(acb_realref(t)), arb_radref(acb_imagref(t)));
        mag_mul_ui(res, res, k + 1);
        acb_get_mid(t, t);
    }
    for (i = WMAX - 1; i >= 1; i--)
        acb_swap(c + i, c + i - 1);
    acb_swap(c, t);
}

/* the precision of a step of the coefficients: the summands at most
   (k + 2) max |c_i| max(1, |P_i|, |D_i|) */
static slong
elc_next_prec(acb_srcptr c, double lpd, slong k, double lw, double lc, slong wp)
{
    double lx = -1e300;
    int i;
    for (i = 0; i < WMAX; i++)
        lx = FLINT_MAX(lx, sdt_acb_log2(c + i));
    return sdt_step_prec(lx + lpd + log2(k + 2.0), lw, lc, wp);
}

/* ubound of Re(g1 y + g2 y^2) (mode 0) or Re(g1 y) (mode 1) at y */
static void
elc_re_kernel(arf_t res, int mode, const acb_t g1, const acb_t g2, const acb_t y, slong prec)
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

static int
elc_integral(acb_t res, const elc_plan * pl, int nt, acb_srcptr mu0, acb_srcptr d0,
    const acb_t g10, const acb_t g20, const acb_t sa, const acb_t sb, const acb_t pref, slong wp)
{
    slong K = pl->K, k, sp;
    int mode = pl->mode, ok = 0, degP, j;
    acb_ptr mu, d, D, P, c;
    acb_t g1, g2, ya, yb, t, u, S, Ea, Eb, PA, PB, M0, inv;
    mag_t Mg, q, err, hm, m1, m2, eacc, egacc, rk, rg, rho, L, Em, one, m3, m4, dlt, dend;
    arf_t xa, xb;
    double lgfac = 0.0, lc = 0.0, lcl = 0.0, lhh = 0.0, lrr = 0.0, lpd = 0.0;
    mag_t Rm;

    mu = _acb_vec_init(ELC_MAXTERMS);
    d = _acb_vec_init(ELC_MAXTERMS);
    D = _acb_vec_init(WMAX);
    P = _acb_vec_init(WMAX);
    c = _acb_vec_init(WMAX + 1);
    acb_init(g1); acb_init(g2); acb_init(ya); acb_init(yb); acb_init(t); acb_init(u); acb_init(S);
    acb_init(Ea); acb_init(Eb); acb_init(PA); acb_init(PB); acb_init(M0); acb_init(inv);
    mag_init(Mg); mag_init(q); mag_init(err); mag_init(hm); mag_init(m1); mag_init(m2);
    mag_init(eacc); mag_init(egacc); mag_init(rk); mag_init(rg); mag_init(rho); mag_init(L); mag_init(Em);
    mag_init(one); mag_init(m3); mag_init(m4); mag_init(Rm); mag_init(dlt); mag_init(dend);
    arf_init(xa); arf_init(xb);
    mag_one(one);

    /* normalized by R (a power of two: exact) */
    {
        slong e = (slong) floor(log2(pl->R) + 0.5);
        for (j = 0; j < nt; j++)
        {
            acb_set(mu + j, mu0 + j);
            acb_mul_2exp_si(d + j, d0 + j, -e);
        }
        acb_mul_2exp_si(g1, g10, e);
        acb_mul_2exp_si(g2, g20, 2 * e);
        acb_mul_2exp_si(ya, sa, -e);
        acb_mul_2exp_si(yb, sb, -e);
        mag_one(Rm);
        mag_mul_2exp_si(Rm, Rm, e);
    }

    /* The data as exact numbers (their midpoints): the change of the
       integral by their radii is at most max|F| (L Delta e^Delta +
       rad(ya) + rad(yb)) with max|F| <= max|E| max|g| on the chord and
       Delta >= the change of the exponent there, from
       rad(g1) h + rad(g2) h^2 (the quadratic kernel and its part in g
       are from separate data) and, with x = sigma / d_j, |x| <= h / dl,
       dl = |d_j| - rad(d_j) > h, from |r2(x)| <= |x|^2 / (2 (1 - |x|))
       and |d/dd mu r2(sigma / d)| <= |mu| h^2 / (dl^2 (dl - h)). */
    acb_get_mag(hm, ya);
    acb_get_mag(m1, yb);
    mag_max(hm, hm, m1);
    mag_hypot(dend, arb_radref(acb_realref(ya)), arb_radref(acb_imagref(ya)));
    mag_hypot(m1, arb_radref(acb_realref(yb)), arb_radref(acb_imagref(yb)));
    mag_add(dend, dend, m1);
    mag_hypot(dlt, arb_radref(acb_realref(g1)), arb_radref(acb_imagref(g1)));
    mag_mul(dlt, dlt, hm);
    if (mode == 0)
    {
        mag_hypot(m1, arb_radref(acb_realref(g2)), arb_radref(acb_imagref(g2)));
        mag_mul(m1, m1, hm);
        mag_mul(m1, m1, hm);
        mag_add(dlt, dlt, m1);
    }
    for (j = 0; j < nt; j++)
    {
        mag_hypot(m3, arb_radref(acb_realref(d + j)), arb_radref(acb_imagref(d + j)));
        acb_get_mag_lower(m2, d + j);
        mag_sub_lower(m2, m2, m3);                      /* dl */
        if (mag_cmp(m2, hm) <= 0)
            goto cleanup;
        mag_sub_lower(m4, m2, hm);                      /* dl - h */
        /* |mu| rad(d) h^2 / (dl^2 (dl - h)) */
        acb_get_mag(m1, mu + j);
        mag_mul(m1, m1, m3);
        mag_mul(m1, m1, hm);
        mag_mul(m1, m1, hm);
        mag_div(m1, m1, m2);
        mag_div(m1, m1, m2);
        mag_div(m1, m1, m4);
        mag_add(dlt, dlt, m1);
        /* rad(mu) h^2 / (2 dl (dl - h)) */
        mag_hypot(m1, arb_radref(acb_realref(mu + j)), arb_radref(acb_imagref(mu + j)));
        mag_mul(m1, m1, hm);
        mag_mul(m1, m1, hm);
        mag_div(m1, m1, m2);
        mag_div(m1, m1, m4);
        mag_mul_2exp_si(m1, m1, -1);
        mag_add(dlt, dlt, m1);
    }
    for (j = 0; j < nt; j++)
    {
        acb_get_mid(mu + j, mu + j);
        acb_get_mid(d + j, d + j);
    }
    acb_get_mid(g1, g1);
    acb_get_mid(g2, g2);
    acb_get_mid(ya, ya);
    acb_get_mid(yb, yb);

    /* the rest: M_g on |sigma| = rho, h = max |sigma| at the ends */
    mag_set_d(rho, pl->rho);
    acb_get_mag(hm, ya);
    acb_get_mag(m1, yb);
    mag_max(hm, hm, m1);
    mag_div(q, hm, rho);
    if (mag_cmp_2exp_si(q, 0) >= 0 || pl->rho >= 1.0)
        goto cleanup;
    elc_reh_range(xa, xb, mode, nt, mu, d, g1, rho);
    if (!arf_is_finite(xa))
        goto cleanup;
    arb_set_arf(acb_realref(t), xa);
    arb_exp(acb_realref(t), acb_realref(t), MAG_BITS);
    arb_get_mag(Mg, acb_realref(t));
    acb_sub(t, yb, ya, wp);
    acb_get_mag(L, t);

    /* E at the ends, max|E| */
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
    mag_one(Em);
    if (mode != 2)
    {
        elc_re_kernel(xa, mode, g1, g2, ya, wp);
        elc_re_kernel(xb, mode, g1, g2, yb, wp);
        arf_max(xa, xa, xb);
        if (mode == 0)
        {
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
    }

    /* K: at least as planned, and enough for the rigorous bound of the
       rest, R M_g q^K / (1 - q) L max|E| |pref| <= e^logtol */
    {
        double lq = -log(mag_get_d(q)), num;
        num = (mag_get_d_log2_approx(Mg) + mag_get_d_log2_approx(L) + mag_get_d_log2_approx(Em)
            + sdt_acb_log2(pref)) * SD_LN2 - log1p(-mag_get_d(q)) + log(pl->R) - pl->logtol;
        if (lq > 0.0 && num / lq < 1e7)
            K = FLINT_MAX(K, (slong) ceil(num / lq));
    }

    /* M_0 (quadratic) and the divisor of the reduction */
    if (mode == 0)
    {
        acb_t s, mu_, x, e1, e2;
        slong mp = wp + 64, xb2;
        acb_init(s); acb_init(mu_); acb_init(x); acb_init(e1); acb_init(e2);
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
        acb_div(mu_, g1, g2, mp);
        acb_mul_2exp_si(mu_, mu_, -1);
        acb_add(x, ya, mu_, mp);
        acb_add(t, yb, mu_, mp);
        acb_add(u, x, t, mp);
        acb_mul(u, u, s, mp);
        if (arf_sgn(arb_midref(acb_realref(u))) < 0)
            acb_neg(s, s);
        for (k = 0; k < 2; k++)
        {
            acb_add(x, k ? yb : ya, mu_, mp);
            acb_mul(x, x, s, mp);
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
        acb_clear(s); acb_clear(mu_); acb_clear(x); acb_clear(e1); acb_clear(e2);
        acb_mul_2exp_si(inv, g2, 1);
        acb_inv(inv, inv, wp);
    }
    else if (mode == 1)
    {
        acb_inv(inv, g1, wp);
    }

    elc_poly_acb(D, P, &degP, mode, nt, mu, d, g1, wp + 32);

    _acb_vec_zero(c, WMAX + 1);
    acb_one(c);
    acb_zero(S);

    mag_zero(eacc);
    mag_zero(egacc);
    mag_one(rk);
    mag_set_d(rg, FLINT_MIN(1.25 * mag_get_d(hm), 0.5 * (mag_get_d(hm) + pl->rho)));
    if (mag_cmp(rg, hm) <= 0 || mag_cmp(rg, rho) >= 0)
        goto cleanup;

    /* the precisions of the steps (as in sd_chord.c) */
    {
        double lE = 0.0, hi, lo, rgd = mag_get_d(rg), hd = mag_get_d(hm), lden = 0.0;
        cd mud[ELC_MAXTERMS], dd[ELC_MAXTERMS], g1d = sdt_acb_get_cd(g1);
        for (j = 0; j < nt; j++)
        {
            mud[j] = sdt_acb_get_cd(mu + j);
            dd[j] = sdt_acb_get_cd(d + j);
            lden += log2(1.0 - rgd / cd_abs(dd[j]));
        }
        if (mode != 2)
            lE = mag_get_d_log2_approx(Em);
        elc_reh_range_d(&hi, &lo, mode, nt, mud, dd, g1d, rgd);
        lgfac = (hi - lo) / SD_LN2 + log2(rgd) - lden - log2(1.0 - hd / rgd);
        lcl = lE + sdt_acb_log2(pref) + log2(pl->R) - pl->logtol / SD_LN2 + 24.0 + log2(K + 1.0);
        lc = lcl + mag_get_d_log2_approx(L);
        lhh = log2(hd);
        lrr = log2(rgd);
        lpd = 0.0;
        for (j = 0; j < WMAX; j++)
        {
            lpd = FLINT_MAX(lpd, sdt_acb_log2(P + j));
            lpd = FLINT_MAX(lpd, sdt_acb_log2(D + j));
        }
    }

    if (mode == 2)
    {
        acb_set(PA, ya);
        acb_set(PB, yb);
        for (k = 0; k < K; k++)
        {
            sp = sdt_step_prec(sdt_acb_log2(c) + (k + 1) * lhh, 0.0, lcl, wp);
            acb_sub(t, PB, PA, sp);
            acb_div_ui(t, t, k + 1, sp);
            acb_addmul(S, c, t, wp);
            acb_mul(PA, PA, ya, wp);
            acb_mul(PB, PB, yb, wp);
            sp = elc_next_prec(c, lpd, k, k * lrr + lgfac, lc, wp);
            elc_next(c, t, u, D, P, degP, nt, k, sp, m1);
            mag_mul(m1, m1, rk);
            mag_add(egacc, egacc, m1);
            mag_mul(rk, rk, rg);
        }
    }
    else
    {
        slong bs, nck, jb, n, lo, hi;
        acb_ptr ck, blk;
        acb_t Q0, Q1, Q2, Ha, Hb, yam, ybm;
        mag_t eHa, eHb, dH;
        int store = ((double) K * (double) wp <= ELC_STORE_BITS);

        bs = store ? K : FLINT_MAX(16, 2 * (slong) sqrt((double) K));
        nck = (K + bs - 1) / bs;
        ck = _acb_vec_init(WMAX * nck);
        blk = _acb_vec_init(bs);
        acb_init(Q0); acb_init(Q1); acb_init(Q2); acb_init(Ha); acb_init(Hb);
        acb_init(yam); acb_init(ybm);
        mag_init(eHa); mag_init(eHb); mag_init(dH);
        acb_get_mid(yam, ya);
        acb_get_mid(ybm, yb);

        for (k = 0; k < K; k++)
        {
            if (store)
                acb_set(blk + k, c);
            else if (k % bs == 0)
                _acb_vec_set(ck + WMAX * (k / bs), c, WMAX);
            if (k + 1 < K)
            {
                sp = elc_next_prec(c, lpd, k, k * lrr + lgfac, lc, wp);
                elc_next(c, t, u, D, P, degP, nt, k, sp, m1);
                mag_mul(m1, m1, rk);
                mag_add(egacc, egacc, m1);
                mag_mul(rk, rk, rg);
            }
        }

        acb_zero(Q1); acb_zero(Q2);
        acb_zero(Ha); acb_zero(Hb);
        for (jb = nck - 1; jb >= 0; jb--)
        {
            lo = jb * bs;
            hi = FLINT_MIN(K, lo + bs);
            if (!store)
            {
                _acb_vec_set(c, ck + WMAX * jb, WMAX);
                for (k = lo; k < hi; k++)
                {
                    acb_set(blk + (k - lo), c);
                    if (k + 1 < hi)
                    {
                        sp = elc_next_prec(c, lpd, k, k * lrr + lgfac, lc, wp);
                        elc_next(c, t, u, D, P, degP, nt, k, sp, m1);
                    }
                }
            }

            for (n = hi - 1; n >= lo; n--)
            {
                if (mode == 0 && n == 0)
                    break;
                {
                    double lx = sdt_acb_log2(blk + (n - lo));
                    lx = FLINT_MAX(lx, sdt_acb_log2(Q1) + log2(n + 2.0) + FLINT_MAX(sdt_acb_log2(g1), 0.0));
                    lx = FLINT_MAX(lx, sdt_acb_log2(Q2) + log2(n + 2.0));
                    sp = sdt_step_prec(lx, n * lhh, lc, wp);
                }
                acb_set(t, blk + (n - lo));
                if (mode == 0)
                {
                    acb_submul(t, g1, Q1, sp);
                    acb_submul_ui(t, Q2, n + 1, sp);
                }
                else
                {
                    acb_submul_ui(t, Q1, n + 1, sp);
                }
                acb_mul(Q0, t, inv, sp);
                mag_hypot(m1, arb_radref(acb_realref(Q0)), arb_radref(acb_imagref(Q0)));
                mag_pow_ui(m2, hm, n);
                mag_mul(m1, m1, m2);
                mag_add(eacc, eacc, m1);
                acb_get_mid(Q0, Q0);

                /* Horner in midpoints */
                acb_get_mag(m1, Q0);
                mag_mul_ui(m1, m1, n);
                mag_pow_ui(m2, hm, n > 0 ? n - 1 : 0);
                mag_mul(m1, m1, m2);
                mag_add(dH, dH, m1);
                sp = sdt_step_prec(FLINT_MAX(sdt_acb_log2(Ha) + lhh, sdt_acb_log2(Q0)), n * lhh, lcl, wp);
                acb_mul(Ha, Ha, yam, sp);
                acb_add(Ha, Ha, Q0, sp);
                mag_hypot(m1, arb_radref(acb_realref(Ha)), arb_radref(acb_imagref(Ha)));
                mag_pow_ui(m2, hm, n);
                mag_mul(m1, m1, m2);
                mag_add(eHa, eHa, m1);
                acb_get_mid(Ha, Ha);
                sp = sdt_step_prec(FLINT_MAX(sdt_acb_log2(Hb) + lhh, sdt_acb_log2(Q0)), n * lhh, lcl, wp);
                acb_mul(Hb, Hb, ybm, sp);
                acb_add(Hb, Hb, Q0, sp);
                mag_hypot(m1, arb_radref(acb_realref(Hb)), arb_radref(acb_imagref(Hb)));
                mag_mul(m1, m1, m2);
                mag_add(eHb, eHb, m1);
                acb_get_mid(Hb, Hb);

                if (mode == 0)
                {
                    acb_swap(Q2, Q1);
                    acb_swap(Q1, Q0);
                }
                else
                {
                    acb_swap(Q1, Q0);
                }
            }
        }

        mag_hypot(m1, arb_radref(acb_realref(ya)), arb_radref(acb_imagref(ya)));
        mag_mul(m1, m1, dH);
        mag_add(m1, m1, eHa);
        acb_add_error_mag(Ha, m1);
        mag_hypot(m1, arb_radref(acb_realref(yb)), arb_radref(acb_imagref(yb)));
        mag_mul(m1, m1, dH);
        mag_add(m1, m1, eHb);
        acb_add_error_mag(Hb, m1);

        acb_mul(S, Hb, Eb, wp);
        acb_submul(S, Ha, Ea, wp);
        if (mode == 0)
        {
            acb_one(t);
            acb_sub(t, t, Q2, wp);
            acb_submul(t, g1, Q1, wp);
            acb_addmul(S, t, M0, wp);
        }

        _acb_vec_clear(ck, WMAX * nck);
        _acb_vec_clear(blk, bs);
        acb_clear(Q0); acb_clear(Q1); acb_clear(Q2); acb_clear(Ha); acb_clear(Hb);
        acb_clear(yam); acb_clear(ybm);
        mag_clear(eHa); mag_clear(eHb); mag_clear(dH);
    }

    /* the rest, the residuals of the reduction and of the coefficients,
       times L max|E| */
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
    /* e^(max Re h - min Re h) r_g / prod (1 - r_g / |d_j|) / (1 - h / r_g) egacc */
    elc_reh_range(xa, xb, mode, nt, mu, d, g1, rg);
    arf_sub(xa, xa, xb, MAG_BITS, ARF_RND_UP);
    arb_set_arf(acb_imagref(t), xa);
    arb_exp(acb_imagref(t), acb_imagref(t), MAG_BITS);
    arb_get_mag(m3, acb_imagref(t));
    mag_mul(m3, m3, rg);
    for (j = 0; j < nt; j++)
    {
        acb_get_mag_lower(m2, d + j);
        mag_div(m4, rg, m2);
        mag_sub_lower(m4, one, m4);
        mag_div(m3, m3, m4);
    }
    mag_div(m4, hm, rg);
    mag_sub_lower(m4, one, m4);
    mag_div(m3, m3, m4);
    mag_mul(m3, m3, egacc);
    mag_add(err, err, m3);
    mag_mul(err, err, L);
    mag_mul(err, err, Em);
    /* the radii of the data */
    if (!mag_is_zero(dlt) || !mag_is_zero(dend))
    {
        /* max|g| on the chord (on |sigma| <= h) */
        elc_reh_range(xa, xb, mode, nt, mu, d, g1, hm);
        arb_set_arf(acb_realref(t), xa);
        arb_exp(acb_realref(t), acb_realref(t), MAG_BITS);
        arb_get_mag(m4, acb_realref(t));
        if (!arf_is_finite(xa))
            mag_set(m4, Mg);
        mag_exp(m1, dlt);
        mag_mul(m1, m1, dlt);
        mag_mul(m1, m1, L);
        mag_add(m1, m1, dend);
        mag_mul(m1, m1, m4);
        mag_mul(m1, m1, Em);
        mag_add(err, err, m1);
    }
    acb_add_error_mag(S, err);

    /* times R and exp(phi(m) - c) */
    acb_mul(res, S, pref, wp);
    acb_mul_2exp_si(res, res, (slong) floor(log2(pl->R) + 0.5));
    ok = acb_is_finite(res);

cleanup:
    _acb_vec_clear(mu, ELC_MAXTERMS);
    _acb_vec_clear(d, ELC_MAXTERMS);
    _acb_vec_clear(D, WMAX);
    _acb_vec_clear(P, WMAX);
    _acb_vec_clear(c, WMAX + 1);
    acb_clear(g1); acb_clear(g2); acb_clear(ya); acb_clear(yb); acb_clear(t); acb_clear(u); acb_clear(S);
    acb_clear(Ea); acb_clear(Eb); acb_clear(PA); acb_clear(PB); acb_clear(M0); acb_clear(inv);
    mag_clear(Mg); mag_clear(q); mag_clear(err); mag_clear(hm); mag_clear(m1); mag_clear(m2);
    mag_clear(eacc); mag_clear(egacc); mag_clear(rk); mag_clear(rg); mag_clear(rho); mag_clear(L); mag_clear(Em);
    mag_clear(one); mag_clear(m3); mag_clear(m4); mag_clear(Rm); mag_clear(dlt); mag_clear(dend);
    arf_clear(xa); arf_clear(xb);
    return ok;
}

int
_acb_hypgeom_exp_log_chord(acb_t res, const elc_plan * pl, int nt, acb_srcptr mu, acb_srcptr d,
    const acb_t g1, const acb_t g2, const acb_t sa, const acb_t sb, const acb_t pref)
{
    slong wp = pl->wp;
    int ok;
    mag_t r;
    double lr;

    ok = elc_integral(res, pl, nt, mu, d, g1, g2, sa, sb, pref, wp);
    if (!ok)
        return 0;

    /* (once more with the bits found missing) */
    mag_init(r);
    mag_hypot(r, arb_radref(acb_realref(res)), arb_radref(acb_imagref(res)));
    lr = mag_get_d_log2_approx(r);
    mag_clear(r);
    if (lr > pl->logtol / SD_LN2 + 4.0 && lr < 1e9)
    {
        wp += (slong) (lr - pl->logtol / SD_LN2) + 32;
        if (wp <= 2 * pl->wp + 256)
        {
            acb_t t;
            acb_init(t);
            if (elc_integral(t, pl, nt, mu, d, g1, g2, sa, sb, pref, wp))
                acb_swap(res, t);
            acb_clear(t);
        }
    }
    return ok;
}
