/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* The saddle-point series: the sums and their bounds. */

#include "acb_hypgeom/sd_series_impl.h"

/* Rigorous.  E >= E1 + E3 of Theorem 3.3 for K terms and the exact
   numbers r, V, with log M and Lam in the given balls (E1 and E3 are
   increasing in M; the balls are evaluated as such).  Returns 0 unless
   0 < V < r < 1 and Lam r^2 > K - 1 are certified. */
int
_acb_hypgeom_sd_series_e13(arb_t E, const arb_t logM, const arb_t Lam, slong K, double r, double V, slong prec)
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
int
_acb_hypgeom_sd_series_bound_trunc(mag_t err, const acb_t A, const acb_t nu, const acb_t delta, slong K, double r, double V)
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

    ok = _acb_hypgeom_sd_series_e13(E, logM, Lam, K, r, V, prec);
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
   (_acb_hypgeom_sd_bound_end); with frames, the segment from the midpoint of W,
   and a disk around it for the radius. */
int
_acb_hypgeom_sd_series_bound_rest(mag_t err, const sd_problem * P, const sd_piece * pc,
    const acb_t alpha, const acb_t nu, const acb_t W, const acb_t c, int j, int end, double logtol)
{
    acb_t b;
    mag_t t;
    int ok;

    acb_init(b);
    mag_init(t);

    _acb_hypgeom_sd_piece_vertex(b, pc, j);

    if (!P->big)
    {
        _acb_hypgeom_sd_bound_segment(err, 1, alpha, P->sym, nu, W, b, c, P->bprec);
    }
    else
    {
        acb_t m;
        mag_t r;

        acb_init(m);
        mag_init(r);
        acb_get_mid(m, W);
        mag_hypot(r, arb_radref(acb_realref(W)), arb_radref(acb_imagref(W)));
        _acb_hypgeom_sd_bound_disk(t, alpha, P->sym, nu, m, r, c, P->bprec);
        mag_mul(t, t, r);
        _acb_hypgeom_sd_bound_segment(err, 1, alpha, P->sym, nu, m, b, c, P->bprec);
        mag_add(err, err, t);
        acb_clear(m);
        mag_clear(r);
    }

    ok = _acb_hypgeom_sd_bound_end(t, alpha, P->sym, nu, pc, c, j, end, P->lin_dir, P, logtol);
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
_acb_hypgeom_sd_series_majorant(double * lm, double aA, double anu, double adl, slong K)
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
    _acb_hypgeom_sd_series_majorant(lm, aA, anu, 0.0, K);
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

    _acb_hypgeom_sd_series_majorant(lm, aA, anu, 0.0, K);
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

void
_acb_hypgeom_sd_series_sum(acb_t S, const acb_t A, const acb_t nu, slong K, slong wp)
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
