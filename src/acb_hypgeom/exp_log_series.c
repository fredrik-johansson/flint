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
    The saddle-point series for a piece of the path of the exp-log
    integrals (exp_log_integration.c) which passes through a saddle point:
    the counterpart of sd_series.c for the kernels of 1F1, U and 2F1.

    In the frame of the piece (t = base + delta, base an exact number close
    to the saddle point), with w_j(delta) = al_j + be_j delta,

        phi(base + delta) = k + lambda delta + sum_j mu_j Log(w_j(delta)).

    Let Q = phi''(base) / 2 = -(1/2) sum_j mu_j be_j^2 / al_j^2 and

        G(delta) = exp(phi(base + delta) - phi(base) - Q delta^2),

    so that, over the terms with mu_j and be_j nonzero (the others are
    constants), G'/G = lambda + sum_j mu_j be_j / w_j - 2 Q delta and, with
    T = prod_j al_j^2,

        Wt(delta) G' = Pt(delta) G,
        Wt = T prod_j w_j,
        Pt = (T lambda - 2 TQ delta) prod_j w_j + T sum_j mu_j be_j prod_(i != j) w_i,

    where TQ = T Q = -(1/2) sum_j mu_j be_j^2 prod_(i != j) al_i^2: the
    coefficients are polynomials in the parameters (short numbers for
    short input).  The coefficients g_k of G satisfy

        Wt_0 (k + 1) g_(k+1) = sum_i Pt_i g_(k-i) - sum_(i >= 1) Wt_i (k + 1 - i) g_(k+1-i).

    On the line delta = e u (u real, e with Re(omega) > 0, omega = -Q e^2),

        int_line delta^(2j) e^(Q delta^2) d delta = e sqrt(pi / omega) (2j - 1)!! x^j,
        x = -1 / (2 Q),

    so that the integral over the segment |delta| <= R V of the line is
    approximated by e^phi(base) e sqrt(pi / omega) sum_(j < K/2) g_(2j) (2j - 1)!! x^j.

    The error: in |delta| < R, with R at most the distance from base to
    the cut of each term (|al_j| / |be_j| if Re(al_j) > 0, and
    |Im(al_j)| / |be_j| otherwise), the principal logarithms of w_j and of
    1 + zeta_j (zeta_j = be_j delta / al_j) differ by the constant Log(al_j),
    so that log G = g1 delta + sum_j mu_j (log(1 + zeta_j) - zeta_j + zeta_j^2 / 2)
    with g1 = phi'(base), and |G| <= M on |delta| = R r with

        log M = |g1| R r + sum_j |mu_j| L3(R r |be_j / al_j|),
        L3(x) = -log(1 - x) - x - x^2 / 2 (= sum_(n >= 3) x^n / n).

    In the variable v = delta / (e R), |e^(Q delta^2)| = e^(-Lam v^2 / 2) on
    the line with Lam = 2 Re(omega) R^2, and Theorem 3.1 of the
    saddle-point paper (_acb_hypgeom_sd_series_e13; E2 is not needed: the rest of the
    path is integrated) bounds the error by |e^phi(base)| R sqrt(2 pi / Lam)
    (E1 + E3).

    The recurrence runs on exact midpoints with the error carried as a
    majorant (complex balls would inflate by up to sqrt(2) per step).
    The rest of the polygon of the piece, from its first vertex to
    W- = -e R V and from W+ = e R V to its last vertex, is integrated by
    the quadrature (_acb_hypgeom_exp_log_path).
*/

#include <math.h>
#include <string.h>
#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"
#include "acb_hypgeom/sd.h"

#define ELS_MAXT 4
#define ELS_PI 3.14159265358979323846
#define ELS_LN2 0.69314718055994530942

/* for testing (per thread; functions, since a DLL cannot export
   thread-local data): 1 uses the series wherever it applies (also below
   384 bits), -1 never; the number of segments computed by the series */
static FLINT_TLS_PREFIX int els_mode = 0;
static FLINT_TLS_PREFIX slong els_count = 0;

void
_acb_hypgeom_exp_log_series_set_mode(int mode)
{
    els_mode = mode;
}

slong
_acb_hypgeom_exp_log_series_count(void)
{
    return els_count;
}

typedef struct
{
    double c[ELS_MAXT];      /* R / |d_j| */
    double amu[ELS_MAXT];
    int nt;
    double ag1R;             /* |g1| R */
    double Lam;
}
els_ctx;

/* L3(x) = -log(1 - x) - x - x^2/2 = sum_(n >= 3) x^n / n, by its series
   for small x (the formula cancels) */
static double
els_L3(double x)
{
    if (x < 0.25)
    {
        double s = 0.0, t = x * x * x;
        int n;
        for (n = 3; n < 40; n++)
        {
            s += t / n;
            t *= x;
            if (t < 1e-17 * s)
                break;
        }
        return s;
    }
    return -log1p(-x) - x - 0.5 * x * x;
}

/* Rigorous: res >= L3(y) for 0 <= y < 1 (an upper bound y, exact):
   for y <= 1/2 by y^3/3 + y^4/4 + y^5/5 + y^6 / (6 (1 - y)) (the formula
   would cancel for small y; a looser bound such as y^3 / (3 (1 - y))
   costs tens of bits with |mu| ~ 10^4), otherwise by the formula */
static void
els_L3_arb(arb_t res, const arb_t y)
{
    arb_t t, u;
    arb_init(t);
    arb_init(u);

    if (arf_cmp_2exp_si(arb_midref(y), -1) <= 0)
    {
        arb_pow_ui(t, y, 3, 64);
        arb_div_ui(res, t, 3, 64);
        arb_mul(t, t, y, 64);
        arb_div_ui(u, t, 4, 64);
        arb_add(res, res, u, 64);
        arb_mul(t, t, y, 64);
        arb_div_ui(u, t, 5, 64);
        arb_add(res, res, u, 64);
        arb_mul(t, t, y, 64);
        arb_sub_ui(u, y, 1, 64);
        arb_neg(u, u);
        arb_mul_ui(u, u, 6, 64);
        arb_div(u, t, u, 64);
        arb_add(res, res, u, 64);
    }
    else
    {
        arb_sub_ui(t, y, 1, 128);
        arb_neg(t, t);
        arb_log(t, t, 128);
        arb_neg(res, t);
        arb_sub(res, res, y, 128);
        arb_mul(t, y, y, 128);
        arb_mul_2exp_si(t, t, -1);
        arb_sub(res, res, t, 128);
    }

    arb_get_ubound_arf(arb_midref(res), res, 64);
    mag_zero(arb_radref(res));
    arb_clear(t);
    arb_clear(u);
}

static double
els_logM(const els_ctx * C, double r)
{
    double s = C->ag1R * r, x;
    int j;

    for (j = 0; j < C->nt; j++)
    {
        x = C->c[j] * r;
        if (!(x < 1.0))
            return HUGE_VAL;
        s += C->amu[j] * els_L3(x);
    }
    return s;
}

static double
els_bound_cb(const void * vctx, double K, double r, double V)
{
    const els_ctx * C = vctx;
    double lm = els_logM(C, r);

    if (lm == HUGE_VAL)
        return HUGE_VAL;
    return _acb_hypgeom_sd_series_log_e13_d(lm, C->Lam, K, r, V);
}

static cd
els_get(const acb_t x)
{
    return cd_make(arf_get_d(arb_midref(acb_realref(x)), ARF_RND_NEAR),
        arf_get_d(arb_midref(acb_imagref(x)), ARF_RND_NEAR));
}

static cd
els_div(cd a, cd b)
{
    double d = b.re * b.re + b.im * b.im;
    return cd_make((a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d);
}

/* Rigorous: a lower bound for the distance from base (delta = 0) to the
   cut of the term with al, be (the ray where al + be delta <= 0), as
   above; 0 if none is found */
static void
els_cut_lower(arb_t res, const acb_t al, const acb_t be, slong prec)
{
    arb_t t;
    arb_init(t);

    if (arb_is_positive(acb_realref(al)))
        acb_abs(res, al, prec);
    else
        arb_abs(res, acb_imagref(al));
    acb_abs(t, be, prec);
    arb_div(res, res, t, prec);
    arb_get_lbound_arf(arb_midref(res), res, prec);
    mag_zero(arb_radref(res));
    if (arf_sgn(arb_midref(res)) < 0 || !arb_is_finite(res))
        arb_zero(res);

    arb_clear(t);
}

/* A = sum_(j < K/2) gh_(2j) (2j - 1)!! xh^j +- err, for the recurrence
   (k + 1) gh_(k+1) = sum_i p_i gh_(k-i) - sum_(i >= 1) w_i (k + 1 - i) gh_(k+1-i)
   (p: np of them, w: nw, from w_1), gh_0 = 1, on midpoints with a
   majorant of the error */
static void
els_sum(acb_t A, mag_t err, acb_srcptr p, slong np, acb_srcptr w, slong nw,
    const acb_t x, slong K, slong wp)
{
    slong L = FLINT_MAX(np, nw + 1) + 2, k, i;
    acb_ptr g, pm, wm;
    mag_ptr ge, rp, rw, ap, aw;
    mag_t t, u, s;
    acb_t v, mom;

    g = _acb_vec_init(L);
    pm = _acb_vec_init(np);
    wm = _acb_vec_init(nw + 1);
    ge = _mag_vec_init(L);
    rp = _mag_vec_init(np);
    rw = _mag_vec_init(nw + 1);
    ap = _mag_vec_init(np);
    aw = _mag_vec_init(nw + 1);
    mag_init(t); mag_init(u); mag_init(s);
    acb_init(v); acb_init(mom);

    for (i = 0; i < np; i++)
    {
        acb_get_mid(pm + i, p + i);
        mag_hypot(rp + i, arb_radref(acb_realref(p + i)), arb_radref(acb_imagref(p + i)));
        acb_get_mag(ap + i, p + i);
    }
    for (i = 1; i <= nw; i++)
    {
        acb_get_mid(wm + i, w + i - 1);
        mag_hypot(rw + i, arb_radref(acb_realref(w + i - 1)), arb_radref(acb_imagref(w + i - 1)));
        acb_get_mag(aw + i, w + i - 1);
    }

    acb_one(g + 0);
    mag_zero(ge + 0);
    acb_one(A);
    mag_zero(err);
    acb_one(mom);

    for (k = 0; k + 1 < K; k++)
    {
        slong kk = (k + 1) % L;

        acb_zero(v);
        mag_zero(s);

        for (i = 0; i < np && i <= k; i++)
        {
            slong j = (k - i) % L;
            acb_addmul(v, pm + i, g + j, wp);
            mag_mul(t, ap + i, ge + j);
            mag_add(s, s, t);
            acb_get_mag(u, g + j);
            mag_addmul(s, u, rp + i);
        }

        for (i = 1; i <= nw && i <= k + 1; i++)
        {
            slong j = (k + 1 - i) % L;
            acb_mul_ui(g + kk, g + j, k + 1 - i, wp);
            acb_submul(v, wm + i, g + kk, wp);
            mag_mul(t, aw + i, ge + j);
            acb_get_mag(u, g + j);
            mag_addmul(t, u, rw + i);
            mag_mul_ui(t, t, k + 1 - i);
            mag_add(s, s, t);
        }

        acb_div_ui(v, v, k + 1, wp);
        mag_div_ui(s, s, k + 1);
        mag_hypot(t, arb_radref(acb_realref(v)), arb_radref(acb_imagref(v)));
        mag_add(ge + kk, s, t);
        acb_get_mid(g + kk, v);

        if ((k + 1) % 2 == 0)
        {
            /* mom = (2j - 1)!! x^j for k + 1 = 2j */
            acb_mul(mom, mom, x, wp);
            acb_mul_ui(mom, mom, k, wp);
            acb_addmul(A, g + kk, mom, wp);
            acb_get_mag(t, mom);
            mag_mul(t, t, ge + kk);
            mag_add(err, err, t);
        }
    }

    mag_hypot(t, arb_radref(acb_realref(A)), arb_radref(acb_imagref(A)));
    mag_add(err, err, t);
    acb_get_mid(A, A);

    _acb_vec_clear(g, L);
    _acb_vec_clear(pm, np);
    _acb_vec_clear(wm, nw + 1);
    _mag_vec_clear(ge, L);
    _mag_vec_clear(rp, np);
    _mag_vec_clear(rw, nw + 1);
    _mag_vec_clear(ap, np);
    _mag_vec_clear(aw, nw + 1);
    mag_clear(t); mag_clear(u); mag_clear(s);
    acb_clear(v); acb_clear(mom);
}

/* log2 max_(j >= 1) m_(2j) (2j - 1)!! Lam^(-j), for the solution m of
   the recurrence with the absolute values of the coefficients in the
   variable v = delta / (e R): (k + 1) m_(k+1) = sum_i |a_i| m_(k-i)
   + sum_(i >= 1) |b_i| (k + 1 - i) m_(k+1-i), m_0 = 1, with
   |a_i| = |P_i| R^(i+1) / |W_0|, |b_i| = |W_i| R^i / |W_0|.  The rounding
   errors of the sum propagate like m (the error majorant of els_sum),
   so that this, not the Cauchy bound M, sets the working precision. */
static double
els_majorant_log2(acb_srcptr P, slong nP, acb_srcptr W, slong nW, double R, double Lam, slong K)
{
    double a[ELS_MAXT + 2], b[ELS_MAXT + 2], w0, *m, best = -HUGE_VAL, sc = 0.0, lmom = 0.0;
    slong k, i;

    w0 = cd_abs(els_get(W + 0));
    if (!(w0 > 0.0))
        return HUGE_VAL;
    for (i = 0; i < nP; i++)
        a[i] = cd_abs(els_get(P + i)) * pow(R, i + 1) / w0;
    for (i = 1; i < nW; i++)
        b[i] = cd_abs(els_get(W + i)) * pow(R, i) / w0;

    m = flint_malloc(sizeof(double) * K);
    m[0] = 1.0;
    for (k = 0; k + 1 < K; k++)
    {
        double v = 0.0;
        for (i = 0; i < nP && i <= k; i++)
            v += a[i] * m[k - i];
        for (i = 1; i < nW && i <= k + 1; i++)
            v += b[i] * (k + 1 - i) * m[k + 1 - i];
        m[k + 1] = v / (k + 1);
        if (!(m[k + 1] < 1e200))
        {
            if (!(m[k + 1] < HUGE_VAL))
            {
                flint_free(m);
                return HUGE_VAL;
            }
            for (i = 0; i <= k + 1; i++)
                m[i] *= 1e-200;
            sc += 200.0 * 3.321928094887362;
        }
        if ((k + 1) % 2 == 0)
        {
            lmom += log2((double) k) - log2(Lam);
            best = fmax(best, log2(m[k + 1]) + sc + lmom);
        }
    }
    flint_free(m);
    return best;
}

/* The same with real coefficients and x, in ball arithmetic on
   midpoints (no complex products) */
static void
els_sum_real(arb_t A, mag_t err, acb_srcptr p, slong np, acb_srcptr w, slong nw,
    const acb_t x, slong K, slong wp)
{
    slong L = FLINT_MAX(np, nw + 1) + 2, k, i;
    arb_ptr g, pm, wm;
    mag_ptr ge, rp, rw, ap, aw;
    mag_t t, u, s;
    arb_t v, mom, xr;

    g = _arb_vec_init(L);
    pm = _arb_vec_init(np);
    wm = _arb_vec_init(nw + 1);
    ge = _mag_vec_init(L);
    rp = _mag_vec_init(np);
    rw = _mag_vec_init(nw + 1);
    ap = _mag_vec_init(np);
    aw = _mag_vec_init(nw + 1);
    mag_init(t); mag_init(u); mag_init(s);
    arb_init(v); arb_init(mom); arb_init(xr);

    for (i = 0; i < np; i++)
    {
        arb_get_mid_arb(pm + i, acb_realref(p + i));
        mag_set(rp + i, arb_radref(acb_realref(p + i)));
        arb_get_mag(ap + i, acb_realref(p + i));
    }
    for (i = 1; i <= nw; i++)
    {
        arb_get_mid_arb(wm + i, acb_realref(w + i - 1));
        mag_set(rw + i, arb_radref(acb_realref(w + i - 1)));
        arb_get_mag(aw + i, acb_realref(w + i - 1));
    }
    arb_set(xr, acb_realref(x));

    arb_one(g + 0);
    mag_zero(ge + 0);
    arb_one(A);
    mag_zero(err);
    arb_one(mom);

    for (k = 0; k + 1 < K; k++)
    {
        slong kk = (k + 1) % L;

        arb_zero(v);
        mag_zero(s);

        for (i = 0; i < np && i <= k; i++)
        {
            slong j = (k - i) % L;
            arb_addmul(v, pm + i, g + j, wp);
            mag_mul(t, ap + i, ge + j);
            mag_add(s, s, t);
            arb_get_mag(u, g + j);
            mag_addmul(s, u, rp + i);
        }

        for (i = 1; i <= nw && i <= k + 1; i++)
        {
            slong j = (k + 1 - i) % L;
            arb_mul_ui(g + kk, g + j, k + 1 - i, wp);
            arb_submul(v, wm + i, g + kk, wp);
            mag_mul(t, aw + i, ge + j);
            arb_get_mag(u, g + j);
            mag_addmul(t, u, rw + i);
            mag_mul_ui(t, t, k + 1 - i);
            mag_add(s, s, t);
        }

        arb_div_ui(v, v, k + 1, wp);
        mag_div_ui(s, s, k + 1);
        mag_add(ge + kk, s, arb_radref(v));
        arb_get_mid_arb(g + kk, v);

        if ((k + 1) % 2 == 0)
        {
            arb_mul(mom, mom, xr, wp);
            arb_mul_ui(mom, mom, k, wp);
            arb_addmul(A, g + kk, mom, wp);
            arb_get_mag(t, mom);
            mag_mul(t, t, ge + kk);
            mag_add(err, err, t);
        }
    }

    mag_add(err, err, arb_radref(A));
    arb_get_mid_arb(A, A);

    _arb_vec_clear(g, L);
    _arb_vec_clear(pm, np);
    _arb_vec_clear(wm, nw + 1);
    _mag_vec_clear(ge, L);
    _mag_vec_clear(rp, np);
    _mag_vec_clear(rw, nw + 1);
    _mag_vec_clear(ap, np);
    _mag_vec_clear(aw, nw + 1);
    mag_clear(t); mag_clear(u); mag_clear(s);
    arb_clear(v); arb_clear(mom); arb_clear(xr);
}

/* res = x rounded to a multiple of 2^ex (exact) */
static void
els_round_abs(arf_t res, const arf_t x, slong ex)
{
    slong e;

    if (arf_is_zero(x))
    {
        arf_zero(res);
        return;
    }
    e = arf_abs_bound_lt_2exp_si(x);
    if (e - ex <= 0)
        arf_zero(res);
    else
        arf_set_round(res, x, e - ex, ARF_RND_NEAR);
}

/* res = the polynomial prod_(i in S) (al_i + be_i delta) (len n + 1) */
static void
els_prod(acb_ptr res, acb_srcptr al, acb_srcptr be, const int * idx, int nt, int skip, slong prec)
{
    int i, deg = 0, k;
    acb_t t;
    acb_init(t);
    acb_one(res + 0);
    for (k = 1; k <= nt; k++)
        acb_zero(res + k);
    for (i = 0; i < nt; i++)
    {
        if (i == skip)
            continue;
        for (k = deg + 1; k >= 1; k--)
        {
            acb_mul(t, res + k, al + idx[i], prec);
            acb_addmul(t, res + k - 1, be + idx[i], prec);
            acb_swap(res + k, t);
        }
        acb_mul(res + 0, res + 0, al + idx[i], prec);
        deg++;
    }
    acb_clear(t);
}

/* the plan in double precision at a point with the coefficients al:
   the terms (idx), d_j = al_j / be_j, R, Q; 0 if none applies */
static int
els_plan(els_ctx * C, int * idx, cd * dj, double * R, cd * Qd, double * mag,
    acb_srcptr mu, acb_srcptr al, acb_srcptr be, const acb_t lambda, int m)
{
    int j, nt = 0, i;

    *Qd = cd_make(0.0, 0.0);
    *R = HUGE_VAL;
    *mag = 2.0 + cd_abs(els_get(lambda));

    for (j = 0; j < m; j++)
    {
        cd aj, bj, uj;
        double cut;

        if (acb_is_zero(mu + j) || acb_is_zero(be + j))
            continue;
        aj = els_get(al + j);
        bj = els_get(be + j);
        uj = els_get(mu + j);
        if (!(cd_abs(bj) > 0.0) || !(cd_abs(aj) < 1e300) || !(cd_abs(uj) < 1e300))
            return 0;
        dj[nt] = els_div(aj, bj);
        cut = ((aj.re > 0.0) ? cd_abs(aj) : fabs(aj.im)) / cd_abs(bj);
        if (!(cut > 0.0))
            return 0;
        *R = fmin(*R, cut);
        C->amu[nt] = cd_abs(uj);
        *mag += cd_abs(uj) * (1.0 + 1.0 / cd_abs(dj[nt]));
        *Qd = cd_sub(*Qd, cd_scale(els_div(uj, cd_mul(dj[nt], dj[nt])), 0.5));
        idx[nt] = j;
        nt++;
    }

    if (nt == 0 || !(*R < 1e300))
        return 0;

    for (i = 0; i < nt; i++)
        C->c[i] = *R / cd_abs(dj[i]);
    C->nt = nt;
    return nt;
}

/* The series over the segment of the line through a point base' close
   to base (exact, of few bits), in the direction of steepest descent e
   (oriented as dir if given), with |W - base| <= Vabs for its ends W:
   res = the integral relative to e^c, Wm = base' - e R V, Wp = base' + e R V
   (exact).  The kernel is lambda t + konst + sum mu_j Log(al_j + be_j t)
   (al_j: bal_j).  Returns 0 if the series does not apply. */
int
_acb_hypgeom_exp_log_series_segment(acb_t res, acb_t Wm, acb_t Wp, const acb_t lambda,
    acb_srcptr mu, acb_srcptr bal, acb_srcptr be, const acb_t konst, const acb_t base, int m,
    const acb_t dir, double Vabs, const acb_t c, double logtol, slong prec)
{
    els_ctx C;
    cd dj[ELS_MAXT], Qd, e;
    double R, Lam, target, r, V, Vmax, lphib, mag;
    int idx[ELS_MAXT], nt, j, i, ok = 0;
    slong K, wp, wp2, k;
    acb_ptr al, Wpoly, Wt, Pt, F, ph, wh;
    acb_t eR, T, TQ, Q, omega, x, pre, g1, t, u, phib, A, S, W0, W0p, bs, konst2;
    arb_t Rb, rR, y, z, logM, Lamr, E;
    mag_t err;

    if (els_mode < 0 || m > ELS_MAXT || !(Vabs > 0.0))
        return 0;

    /* (below about 400 bits the quadrature, in N-fold double precision, is
       about as fast; measured with parameters of 5 to 20 prec) */
    if (els_mode == 0 && prec < 384)
        return 0;

    al = _acb_vec_init(m);
    for (j = 0; j < m; j++)
    {
        acb_mul(al + j, be + j, base, ARF_PREC_EXACT);
        acb_add(al + j, al + j, bal + j, ARF_PREC_EXACT);
    }

    /* the plan at base */
    nt = els_plan(&C, idx, dj, &R, &Qd, &mag, mu, al, be, lambda, m);
    Lam = (nt == 0) ? 0.0 : 2.0 * cd_abs(Qd) * R * R;
    if (nt == 0 || !(Lam > 0.3 * prec) || !(Lam < 1e100) || !acb_is_exact(base))
    {
        _acb_vec_clear(al, m);
        return 0;
    }

    acb_init(bs); acb_init(konst2); acb_init(phib); acb_init(t);

    /* A point base' close to base, of few bits, where |phi'| is at most
       about 1 / R (2 |Q| |base' - base| <= 2^-10 / R): the coefficients
       of the recurrence are then short for short parameters.
       al_j = bal_j + be_j base', konst2 = konst + lambda base'. */
    {
        slong ex = (slong) floor(log2(1.0 / (1024.0 * cd_abs(Qd) * R))) - 1;
        els_round_abs(arb_midref(acb_realref(bs)), arb_midref(acb_realref(base)), ex);
        els_round_abs(arb_midref(acb_imagref(bs)), arb_midref(acb_imagref(base)), ex);
    }
    wp2 = prec + 64 + 2 * (slong) log2(mag + 1.0);
    ok = 1;
    for (j = 0; j < m; j++)
    {
        int ex = acb_is_exact(be + j) && acb_is_exact(bal + j);
        acb_mul(al + j, be + j, bs, ex ? ARF_PREC_EXACT : wp2);
        acb_add(al + j, al + j, bal + j, ex ? ARF_PREC_EXACT : wp2);
    }
    acb_mul(konst2, lambda, bs, wp2);
    acb_add(konst2, konst2, konst, wp2);

    /* the plan at base' */
    nt = els_plan(&C, idx, dj, &R, &Qd, &mag, mu, al, be, lambda, m);
    Lam = (nt == 0) ? 0.0 : 2.0 * cd_abs(Qd) * R * R;
    if (nt == 0 || !(Lam > 0.3 * prec) || !(Lam < 1e100))
        ok = 0;

    if (ok)
    {
        e = cd_expi(0.5 * (ELS_PI - cd_arg(Qd)));
        if (dir != NULL)
        {
            cd dd = els_get(dir);
            if (e.re * dd.re + e.im * dd.im < 0.0)
                e = cd_neg(e);
        }
        Vmax = fmin((Vabs - cd_abs(cd_sub(els_get(bs), els_get(base)))) / R, 0.995);

        /* |phi'(base')| */
        {
            cd g1d = els_get(lambda);
            for (i = 0; i < nt; i++)
                g1d = cd_add(g1d, els_div(els_get(mu + idx[i]), dj[i]));
            C.ag1R = cd_abs(g1d) * R;
        }
        C.Lam = Lam;

        /* phi(base') relative to c, for the target */
        wp2 = prec + 64 + 2 * (slong) log2(mag + 1.0);
        acb_set(phib, konst2);
        for (j = 0; j < m; j++)
        {
            if (acb_is_zero(mu + j))
                continue;
            acb_log(t, al + j, wp2);
            acb_addmul(phib, mu + j, t, wp2);
        }
        acb_sub(phib, phib, c, wp2);
        lphib = arf_get_d(arb_midref(acb_realref(phib)), ARF_RND_NEAR);

        target = logtol - lphib - log(R) - 0.5 * log(2.0 * ELS_PI / Lam);

        {
            double c3 = 0.0, c4 = 0.0;
            for (i = 0; i < nt; i++)
            {
                c3 += C.amu[i] * C.c[i] * C.c[i] * C.c[i] / 3.0;
                c4 += C.amu[i] * C.c[i] * C.c[i] * C.c[i] * C.c[i] / 4.0;
            }
            K = (Vmax > 0.0) ? _acb_hypgeom_sd_series_choose(&r, &V, els_bound_cb, &C, c3, c4, Lam, Vmax, target, 8 * prec + 200) : 0;
        }

        if (K == 0 || !(lphib < 1e300) || !(lphib > -1e300) || !(target > -1e300))
            ok = 0;
    }

    if (!ok)
    {
        _acb_vec_clear(al, m);
        acb_clear(bs); acb_clear(konst2); acb_clear(phib); acb_clear(t);
        return 0;
    }

    /* the working precision of the sum: the terms are at most M */
    wp = (slong) ((-target + els_logM(&C, r)) / ELS_LN2) + 30;
    wp = FLINT_MAX(wp, 30);
    wp2 = FLINT_MAX(wp2, wp + 64 + 2 * (slong) log2(mag + 1.0));

    Wpoly = _acb_vec_init(nt + 1);
    Wt = _acb_vec_init(nt + 1);
    Pt = _acb_vec_init(nt + 2);
    F = _acb_vec_init(nt + 1);
    ph = _acb_vec_init(nt + 2);
    wh = _acb_vec_init(nt);
    acb_init(eR); acb_init(T); acb_init(TQ); acb_init(Q); acb_init(omega); acb_init(x);
    acb_init(pre); acb_init(g1); acb_init(u); acb_init(A); acb_init(S); acb_init(W0); acb_init(W0p);
    arb_init(Rb); arb_init(rR); arb_init(y); arb_init(z); arb_init(logM); arb_init(Lamr); arb_init(E);
    mag_init(err);

    /* exact: e R, r R */
    arb_set_d(Rb, R);
    acb_set_d_d(eR, e.re, e.im);
    acb_mul_arb(eR, eR, Rb, 2 * 53 + 10);
    arb_set_d(rR, r);
    arb_mul(rR, rR, Rb, 2 * 53 + 10);

    /* the disk |delta| <= r R around base' free of the cuts */
    for (i = 0; i < nt && ok; i++)
    {
        els_cut_lower(y, al + idx[i], be + idx[i], wp2);
        if (!arb_lt(rR, y))
            ok = 0;
    }

    if (ok)
    {
        /* T = prod al_j^2, W = prod w_j, TQ = -(1/2) sum mu_j be_j^2 prod_(i != j) al_i^2 */
        acb_one(T);
        for (i = 0; i < nt; i++)
        {
            acb_mul(T, T, al + idx[i], wp2);
            acb_mul(T, T, al + idx[i], wp2);
        }
        els_prod(Wpoly, al, be, idx, nt, -1, wp2);
        acb_zero(TQ);
        for (j = 0; j < nt; j++)
        {
            acb_mul(u, be + idx[j], be + idx[j], wp2);
            acb_mul(u, u, mu + idx[j], wp2);
            for (i = 0; i < nt; i++)
            {
                if (i == j)
                    continue;
                acb_mul(u, u, al + idx[i], wp2);
                acb_mul(u, u, al + idx[i], wp2);
            }
            acb_sub(TQ, TQ, u, wp2);
        }
        acb_mul_2exp_si(TQ, TQ, -1);

        /* Wt = T W; Pt = (T lambda - 2 TQ delta) W + T sum_j mu_j be_j prod_(i != j) w_i */
        for (k = 0; k <= nt; k++)
            acb_mul(Wt + k, Wpoly + k, T, wp2);
        for (k = 0; k <= nt + 1; k++)
            acb_zero(Pt + k);
        acb_mul(u, T, lambda, wp2);
        acb_mul_2exp_si(t, TQ, 1);
        for (k = 0; k <= nt; k++)
        {
            acb_addmul(Pt + k, u, Wpoly + k, wp2);
            acb_submul(Pt + k + 1, t, Wpoly + k, wp2);
        }
        for (j = 0; j < nt; j++)
        {
            els_prod(F, al, be, idx, nt, j, wp2);
            acb_mul(u, mu + idx[j], be + idx[j], wp2);
            acb_mul(u, u, T, wp2);
            for (k = 0; k < nt; k++)
                acb_addmul(Pt + k, u, F + k, wp2);
        }

        /* the scaled recurrence (gh_k = g_k W0^k): p_i = Pt_i W0^i,
           w_i = Wt_i W0^(i-1) */
        acb_set(W0, Wt + 0);
        acb_one(W0p);
        for (k = 0; k <= nt + 1; k++)
        {
            acb_mul(ph + k, Pt + k, W0p, wp2);
            if (k >= 1 && k <= nt)
            {
                acb_div(u, W0p, W0, wp2);
                acb_mul(wh + k - 1, Wt + k, u, wp2);
            }
            acb_mul(W0p, W0p, W0, wp2);
        }

        /* Q, omega = -Q e^2 (Re > 0), Lam = 2 Re(omega) R^2,
           x = -1 / (2 Q W0^2), pre = e sqrt(pi / omega) */
        acb_div(Q, TQ, T, wp2);
        acb_set_d_d(u, e.re, e.im);
        acb_mul(omega, u, u, wp2);
        acb_mul(omega, omega, Q, wp2);
        acb_neg(omega, omega);
        if (!arb_is_positive(acb_realref(omega)))
            ok = 0;
        arb_mul(Lamr, acb_realref(omega), Rb, wp2);
        arb_mul(Lamr, Lamr, Rb, wp2);
        arb_mul_2exp_si(Lamr, Lamr, 1);
        acb_mul(x, W0, W0, wp2);
        acb_mul(x, x, Q, wp2);
        acb_mul_2exp_si(x, x, 1);
        acb_inv(x, x, wp);
        acb_neg(x, x);
        acb_const_pi(pre, wp);
        acb_div(pre, pre, omega, wp);
        acb_sqrt(pre, pre, wp);
        acb_mul(pre, pre, u, wp);

        /* g1 = lambda + sum mu_j be_j / al_j at the working precision */
        acb_set(g1, lambda);
        for (i = 0; i < nt; i++)
        {
            acb_mul(u, mu + idx[i], be + idx[i], wp2);
            acb_div(u, u, al + idx[i], wp2);
            acb_add(g1, g1, u, wp2);
        }

        /* log M = |g1| R r + sum |mu_j| L3(R r |be_j / al_j|) */
        acb_abs(logM, g1, 64);
        arb_mul(logM, logM, rR, 64);
        for (i = 0; i < nt && ok; i++)
        {
            acb_abs(y, al + idx[i], 64);
            arb_get_lbound_arf(arb_midref(y), y, 64);
            mag_zero(arb_radref(y));
            acb_abs(z, be + idx[i], 64);
            arb_div(y, z, y, 64);
            arb_mul(y, y, rR, 64);
            arb_get_ubound_arf(arb_midref(y), y, 64);
            mag_zero(arb_radref(y));
            arb_sub_ui(z, y, 1, 64);
            if (!arb_is_negative(z))
                ok = 0;
            else
            {
                els_L3_arb(z, y);
                acb_abs(y, mu + idx[i], 64);
                arb_addmul(logM, y, z, 64);
            }
        }

        ok = ok && _acb_hypgeom_sd_series_e13(E, logM, Lamr, K, r, V, 64);
    }

    if (ok)
    {
        mag_t eE;
        mag_init(eE);

        /* the working precision: the target, the rounding errors of K
           steps carried to K terms, and the size of the terms of the
           majorant (planned guard bits) */
        {
            double lmaj = els_majorant_log2(Pt, nt + 2, Wt, nt + 1, R, Lam, K);
            if (lmaj < HUGE_VAL)
            {
                slong wq = (slong) (-target / ELS_LN2 + 2.0 * log2((double) K) + fmax(lmaj, 0.0)) + 15;
                wp = FLINT_MIN(wp, FLINT_MAX(wq, 30));
            }
        }

        {
            int real = arb_is_zero(acb_imagref(x));
            for (k = 0; k <= nt + 1 && real; k++)
                real = arb_is_zero(acb_imagref(ph + k));
            for (k = 0; k < nt && real; k++)
                real = arb_is_zero(acb_imagref(wh + k));
            if (real)
            {
                els_sum_real(acb_realref(A), err, ph, nt + 2, wh, nt, x, K, wp);
                arb_zero(acb_imagref(A));
            }
            else
                els_sum(A, err, ph, nt + 2, wh, nt, x, K, wp);
        }
        acb_add_error_mag(A, err);
        acb_mul(A, A, pre, wp);

        /* + R sqrt(2 pi / Lam) (E1 + E3) */
        arb_const_pi(y, 64);
        arb_mul_2exp_si(y, y, 1);
        arb_div(y, y, Lamr, 64);
        arb_sqrt(y, y, 64);
        arb_mul(y, y, Rb, 64);
        arb_mul(y, y, E, 64);
        arb_get_mag(eE, y);
        acb_add_error_mag(A, eE);
        mag_clear(eE);

        /* times e^(phi(base') - c) */
        acb_exp(t, phib, wp + 30);
        acb_mul(S, A, t, wp + 30);
        ok = acb_is_finite(S);
    }

    if (ok)
    {
        els_count++;
        acb_set(res, S);
        arb_set_d(y, V);
        acb_mul_arb(u, eR, y, 3 * 53 + 10);
        acb_sub(Wm, bs, u, ARF_PREC_EXACT);
        acb_add(Wp, bs, u, ARF_PREC_EXACT);
    }

    _acb_vec_clear(Wpoly, nt + 1);
    _acb_vec_clear(Wt, nt + 1);
    _acb_vec_clear(Pt, nt + 2);
    _acb_vec_clear(F, nt + 1);
    _acb_vec_clear(ph, nt + 2);
    _acb_vec_clear(wh, nt);
    acb_clear(eR); acb_clear(T); acb_clear(TQ); acb_clear(Q); acb_clear(omega); acb_clear(x);
    acb_clear(pre); acb_clear(g1); acb_clear(u); acb_clear(A); acb_clear(S); acb_clear(W0); acb_clear(W0p);
    arb_clear(Rb); arb_clear(rR); arb_clear(y); arb_clear(z); arb_clear(logM); arb_clear(Lamr); arb_clear(E);
    mag_clear(err);
    _acb_vec_clear(al, m);
    acb_clear(bs); acb_clear(konst2); acb_clear(phib); acb_clear(t);
    return ok;
}

int
_acb_hypgeom_exp_log_series(acb_t res, const acb_t lambda, acb_srcptr mu,
    acb_srcptr bal, acb_srcptr be, const acb_t konst, const acb_t base,
    acb_srcptr tal, const acb_t tk, const acb_t g1in, int m,
    int end0, int end1, acb_srcptr pts, slong np, const acb_t c, double logtol, slong prec)
{
    acb_t S, Wm, Wp, dir, t;
    acb_ptr left, right;
    double best = HUGE_VAL, ext0 = 0.0, ext1 = 0.0, dk;
    slong k, s = -1, a, b;
    int ok;

    if (els_mode < 0 || np < 3)
        return 0;

    /* the vertex of the polygon (in the frame) closest to base, which
       must be interior */
    for (k = 0; k < np; k++)
    {
        dk = cd_abs(els_get(pts + k));
        if (dk < best)
        {
            best = dk;
            s = k;
        }
    }
    if (s <= 0 || s >= np - 1)
        return 0;
    for (k = 0; k < np; k++)
    {
        dk = cd_abs(els_get(pts + k));
        if (k < s)
            ext0 = fmax(ext0, dk);
        else if (k > s)
            ext1 = fmax(ext1, dk);
    }

    acb_init(S); acb_init(Wm); acb_init(Wp); acb_init(dir); acb_init(t);
    acb_sub(dir, pts + s + 1, pts + s - 1, 64);

    ok = _acb_hypgeom_exp_log_series_segment(S, Wm, Wp, lambda, mu, bal, be, konst, base, m,
        dir, fmin(ext0, ext1), c, logtol, prec);

    /* the rest of the polygon (in the frame): to Wm and from Wp */
    if (ok)
    {
        double V0, V1;

        acb_sub(Wm, Wm, base, ARF_PREC_EXACT);
        acb_sub(Wp, Wp, base, ARF_PREC_EXACT);
        V0 = cd_abs(els_get(Wm));
        V1 = cd_abs(els_get(Wp));

        for (a = s - 1; a > 0; a--)
            if (cd_abs(els_get(pts + a)) >= V0)
                break;
        for (b = s + 1; b < np - 1; b++)
            if (cd_abs(els_get(pts + b)) >= V1)
                break;

        left = _acb_vec_init(a + 2);
        right = _acb_vec_init(np - b + 1);
        for (k = 0; k <= a; k++)
            acb_set(left + k, pts + k);
        acb_set(left + a + 1, Wm);
        acb_set(right + 0, Wp);
        for (k = b; k < np; k++)
            acb_set(right + k - b + 1, pts + k);

        acb_exp(t, c, prec + 30);
        acb_mul(S, S, t, prec + 30);

        ok = _acb_hypgeom_exp_log_path(t, lambda, mu, tal, be, tk, g1in, m, end0, -1,
                left, a + 2, c, logtol, prec);
        if (ok)
        {
            acb_add(S, S, t, prec + 30);
            ok = _acb_hypgeom_exp_log_path(t, lambda, mu, tal, be, tk, g1in, m, -1, end1,
                right, np - b + 1, c, logtol, prec);
            if (ok)
                acb_add(S, S, t, prec + 30);
        }

        _acb_vec_clear(left, a + 2);
        _acb_vec_clear(right, np - b + 1);
    }

    if (ok)
        acb_set(res, S);

    acb_clear(S); acb_clear(Wm); acb_clear(Wp); acb_clear(dir); acb_clear(t);
    return ok;
}

/* An estimate of the cost (microseconds, as _acb_hypgeom_est_integration_cost)
   of the integral of exp(lambda t + sum_j mu_j Log(al_j + be_j t)) with
   the series at the saddle points: for each root of phi' (a polynomial
   equation of degree at most m), Lam = 2 |phi''| R^2 / 2 with R the
   distance to the nearest singular point; the series where Lam is large
   (the number of terms and the working precision as measured: K =
   6 prec log 2 / log(Lam / prec), about 1.45 prec), the quadrature (half
   of its estimate per saddle) elsewhere, and a tenth of the quadrature
   for the rest of the path.  At most the estimate of the quadrature. */
double
_acb_hypgeom_exp_log_series_cost(const acb_t lambda, acb_srcptr mu, acb_srcptr al,
    acb_srcptr be, int m, slong prec, int real)
{
    cd lam, u[ELS_MAXT], a[ELS_MAXT], b[ELS_MAXT], N[ELS_MAXT + 1], F[ELS_MAXT + 1], roots[ELS_MAXT];
    double quad = _acb_hypgeom_est_integration_cost((double) prec, real), total, K, L;
    int j, i, k, deg, nr = 0, nt = 0;

    if (els_mode < 0 || m > ELS_MAXT
        || (els_mode == 0 && prec < 384))
        return quad;

    lam = els_get(lambda);
    for (j = 0; j < m; j++)
    {
        if (acb_is_zero(mu + j) || acb_is_zero(be + j))
            continue;
        u[nt] = els_get(mu + j);
        a[nt] = els_get(al + j);
        b[nt] = els_get(be + j);
        if (!(cd_abs(u[nt]) < 1e300) || !(cd_abs(a[nt]) < 1e300) || !(cd_abs(b[nt]) < 1e300))
            return quad;
        nt++;
    }
    if (nt == 0 || !(cd_abs(lam) < 1e300))
        return quad;

    /* N(t) = lambda prod_j w_j + sum_j mu_j be_j prod_(i != j) w_i */
    for (k = 0; k <= nt; k++)
        N[k] = cd_make(0.0, 0.0);
    for (j = -1; j < nt; j++)
    {
        cd c = (j < 0) ? lam : cd_mul(u[j], b[j]);
        int dg = 0;

        F[0] = cd_make(1.0, 0.0);
        for (i = 0; i < nt; i++)
        {
            if (i == j)
                continue;
            F[dg + 1] = cd_make(0.0, 0.0);
            for (k = dg + 1; k >= 1; k--)
                F[k] = cd_add(cd_mul(F[k], a[i]), cd_mul(F[k - 1], b[i]));
            F[0] = cd_mul(F[0], a[i]);
            dg++;
        }
        for (k = 0; k <= dg; k++)
            N[k] = cd_add(N[k], cd_mul(c, F[k]));
    }

    for (deg = nt; deg > 0 && cd_abs(N[deg]) <= 1e-14 * (cd_abs(N[0]) + cd_abs(N[1 < deg ? 1 : 0])); deg--) ;
    if (deg == 0)
        return quad;

    /* the roots, by the Durand-Kerner iteration */
    {
        cd z[ELS_MAXT], lead = N[deg];
        int it;

        for (i = 0; i < deg; i++)
            z[i] = cd_mul(cd_make(0.4, 0.9), cd_expi(2.0 * ELS_PI * i / deg));
        for (it = 0; it < 200; it++)
        {
            double change = 0.0;
            for (i = 0; i < deg; i++)
            {
                cd p = N[deg], q = cd_make(1.0, 0.0), w;
                for (k = deg - 1; k >= 0; k--)
                    p = cd_add(cd_mul(p, z[i]), N[k]);
                q = lead;
                for (k = 0; k < deg; k++)
                    if (k != i)
                        q = cd_mul(q, cd_sub(z[i], z[k]));
                if (!(cd_abs(q) > 0.0))
                    return quad;
                w = els_div(p, q);
                z[i] = cd_sub(z[i], w);
                change = fmax(change, cd_abs(w) / (1.0 + cd_abs(z[i])));
            }
            if (change < 1e-14)
                break;
        }
        for (i = 0; i < deg; i++)
            roots[nr++] = z[i];
    }

    total = 0.1 * quad;
    for (i = 0; i < nr; i++)
    {
        cd Q = cd_make(0.0, 0.0);
        double R = HUGE_VAL;

        for (j = 0; j < nt; j++)
        {
            cd w = cd_add(a[j], cd_mul(b[j], roots[i]));
            if (!(cd_abs(w) > 0.0))
                return quad;
            Q = cd_sub(Q, cd_scale(els_div(cd_mul(u[j], cd_mul(b[j], b[j])), cd_mul(w, w)), 0.5));
            R = fmin(R, cd_abs(w) / cd_abs(b[j]));
        }

        L = 2.0 * cd_abs(Q) * R * R;
        if (L >= 4.0 * (prec + 12.0) && L < 1e100)
        {
            K = 6.0 * prec * ELS_LN2 / log(fmax(L / prec, 7.4));
            total += _acb_hypgeom_sd_series_sum_cost((slong) K, (slong) (1.45 * prec + 40.0), real) + 150.0;
        }
        else
            total += 0.5 * quad;
    }

    return fmin(total, quad);
}

/* The same for a kernel given by m <= 3 terms with mu_j and the exact
   numbers al_j, be_j as (re, im) pairs of doubles (be_j = NULL: from
   bev), for the dispatchers. */
double
_acb_hypgeom_exp_log_series_cost_d(const acb_t lambda, acb_srcptr mu, const double * alri,
    const double * beri, acb_srcptr bev, int m, slong prec, int real)
{
    acb_t al[ELS_MAXT], be[ELS_MAXT];
    acb_struct alv[ELS_MAXT], bevv[ELS_MAXT];
    double c;
    int j;

    memset(alv, 0, sizeof(alv));
    memset(bevv, 0, sizeof(bevv));
    if (m > ELS_MAXT || m <= 0)
        return _acb_hypgeom_est_integration_cost((double) prec, real);

    for (j = 0; j < m; j++)
    {
        acb_init(al[j]);
        acb_init(be[j]);
        acb_set_d_d(al[j], alri[2 * j], alri[2 * j + 1]);
        if (beri != NULL && (bev == NULL || !acb_is_finite(bev + j)))
            acb_set_d_d(be[j], beri[2 * j], beri[2 * j + 1]);
        else
            acb_set(be[j], bev + j);
        alv[j] = *al[j];
        bevv[j] = *be[j];
    }
    c = _acb_hypgeom_exp_log_series_cost(lambda, mu, alv, bevv, m, prec, real);
    for (j = 0; j < m; j++)
    {
        acb_clear(al[j]);
        acb_clear(be[j]);
    }
    return c;
}
