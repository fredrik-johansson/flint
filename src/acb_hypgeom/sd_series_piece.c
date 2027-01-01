/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* The saddle-point series: the pieces at the saddle, at rational points and from a starting point. */

#include "acb_hypgeom/sd_series_impl.h"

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
int
_acb_hypgeom_sd_series_rational_point(acb_t wt, acb_t At, acb_t dlt, acb_t ct, fmpzi_t a, fmpzi_t n,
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
void
_acb_hypgeom_sd_series_inexact_tau(mag_t tau, const acb_t Am, const acb_t nm, const mag_t dA, const mag_t dnu, slong K)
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

int
_acb_hypgeom_sd_series_piece(acb_t res, const sds_plan * pl, const sd_problem * P, const sd_piece * pc,
    const acb_t alpha, const acb_t nu, slong prec, slong wp)
{
    acb_t w, A, c, S, b1, e, t, W, dlt, am, nm, wb, Ab, cb, b1b, eb, G;
    arb_t u;
    mag_t err, e1, tau;
    cd dir, phi, d1, d2, ws, wsr;
    fmpzi_t ra, rn, rc;
    fmpz_t rD;
    int ok = 0, side, mid = _acb_hypgeom_sd_series_mid(P, pc), rat = 0;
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

    _acb_hypgeom_sd_phi(&phi, &d1, &d2, P, pc->fr, pc->pts[mid]);
    d2 = _acb_hypgeom_sd_series_mid_d2(&ws, &wsr, P, pc, mid, pl->lower);

    /* the cubic kernel (exact parameters): e^c 2 (S +- E1 + E3) and the rest */
    if (pl->cub != NULL)
    {
        /* (the precision raised by the bits lost in the sums, estimated
           by _acb_hypgeom_sd_series_prepare; the saddle and A to the same precision) */
        slong loss = pl->cub->loss;

        if (loss > 4 * wp + 1000)
            goto cleanup;
        if (pl->cub->turn)
        {
            /* at the turning point w = pi i k: A = 0, c = -pi i k nu,
               dl = (-1)^k 2 alpha - nu (exact) */
            slong k = pl->cub->turn_k, wq = wp + loss + 30 + _acb_hypgeom_sd_series_param_bits(P);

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
            if (!_acb_hypgeom_sd_cubic_sum(S, err, pl->cub, A, nu, dlt, wp + loss))
                goto cleanup;
        }
        else
        {
            if (!_acb_hypgeom_sd_series_saddle_sym(w, A, c, alpha, P->sym, nu, ws, d2, wp + loss + 30))
                goto cleanup;
            if (!_acb_hypgeom_sd_cubic_sum(S, err, pl->cub, A, nu, NULL, wp + loss))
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
            if (!_acb_hypgeom_sd_series_bound_rest(e1, P, pc, alpha, nu, W, c, pl->j[side], side,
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

    if (!_acb_hypgeom_sd_series_saddle_sym(w, A, c, am, P->sym, nm, ws, d2, wp + 30))
        goto cleanup;

    if (inexact)
    {
        if (!_acb_hypgeom_sd_series_saddle_sym(wb, Ab, cb, alpha, P->sym, nu, ws, d2,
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
        rat = _acb_hypgeom_sd_series_rational_point(t2, A, dlt, c, ra, rn, rc, rD, alpha, nu, w, wp + 30);
        if (rat)
            acb_swap(w, t2);
        else
        {
            /* (back to the saddle) */
            if (!_acb_hypgeom_sd_series_saddle_sym(w, A, c, alpha, P->sym, nu, ws, d2, wp + 30))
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
        _acb_hypgeom_sd_series_sum_rational(S, ra, rn, rc, rD, pl->K,
            FLINT_MIN(wp, prec + 14 + 2 * (slong) FLINT_BIT_COUNT(pl->K)), pl->rat == 2);
    else
        _acb_hypgeom_sd_series_sum(S, A, nm, pl->K, FLINT_MIN(wp, prec + 14 + 2 * (slong) FLINT_BIT_COUNT(pl->K)));
    if (!acb_is_finite(S))
        goto cleanup;

    if (!inexact)
    {
        if (!_acb_hypgeom_sd_series_bound_trunc(err, A, nu, rat ? dlt : NULL, pl->K, pl->r, pl->V))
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
        _acb_hypgeom_sd_series_inexact_tau(tau, A, nm, dA, dnu, pl->K);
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
        if (!_acb_hypgeom_sd_series_bound_trunc(err, Ab, nu, NULL, pl->K, pl->r, pl->V))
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

        if (!_acb_hypgeom_sd_series_bound_rest(e1, P, pc, alpha, nu, W, inexact ? cb : c, pl->j[side], side, pl->logtol))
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
    along it to the valley (_acb_hypgeom_sd_series_bound_rest).  V >= t_0 when the start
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

    lM = _acb_hypgeom_sd_series_logM(c->aA * (1.0 - SDS_SLACK), c->anu * (1.0 + SDS_SLACK), 0.0, r);
    lr = log(r);
    lg = lgamma((K + 1.0) / 2.0) - (K + 1.0) / 2.0 * log(lam);
    e1 = lg;
    if (c->y0 != 0.0)
        e1 = _acb_hypgeom_sd_logaddexp(e1, log(fabs(c->y0)) + K * log(c->as0) + lam * (c->y0 * c->y0 - c->t0 * c->t0));
    e1 += lM - K * lr - log1p(-v1 / r);
    e3 = lM + log(K) + _acb_hypgeom_sd_logaddexp(-lam * V * V - log(2.0 * lam * V), -K * lr + lg - log(2.0));

    /* the rest beyond W (estimate, as sds_log_rest on one side) */
    sV = cd_scale(c->d, V);
    q = cd_sub(cd_make(1.0, 0.0), cd_mul(sV, sV));
    rest = _acb_hypgeom_sd_series_P(c->A, c->nu, sV).re + log(2.0 / cd_abs(q)) - log(4.0 * c->aA * V);

    return _acb_hypgeom_sd_logaddexp(log(2.0) + _acb_hypgeom_sd_logaddexp(e1, e3), rest);
}

int
_acb_hypgeom_sd_series_prepare_start(sds_plan * pl, const sd_problem * P, const sd_piece * pc, double logL,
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
    if (2.0 * _acb_hypgeom_sd_series_cost0(2, wp, 0) + 100.0 > maxcost)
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
        slong xp = 2 * _acb_hypgeom_sd_series_param_bits(P) + 128;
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
        ws = _acb_hypgeom_sd_series_acb_get_cd2(wsx);
        acb_sub(u, P->xstart, wsx, xp);
        u0 = _acb_hypgeom_sd_series_acb_get_cd2(u);
        acb_sub(v, &pc->fr->base, wsx, xp);
        off = _acb_hypgeom_sd_series_acb_get_cd2(v);
        /* phi'(w_0) = alpha z - nu, phi(w_0) - c = alpha z - nu - nu u_0 */
        acb_exp(t, P->xstart, xp);
        acb_mul(t, t, P->xal, xp);
        acb_sub(t, t, P->xnu, xp);
        pd1 = _acb_hypgeom_sd_series_acb_get_cd2(t);
        acb_submul(t, P->xnu, u, xp);
        pd = _acb_hypgeom_sd_series_acb_get_cd2(t);
        acb_clear(t); acb_clear(u); acb_clear(v); acb_clear(wsx);
        if (!(cd_abs(u0) < 1e300) || !(cd_abs(off) < 1e300) || !(cd_abs(pd) < 1e300))
            return 0;
    }

    /* s_0 = tanh(u_0 / 2) = (e^u0 - 1) / (e^u0 + 1) */
    if (!(cd_abs(u0) < 3.0))
        return 0;
    s0 = _acb_hypgeom_sd_series_tanh_half(u0);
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
        sk = _acb_hypgeom_sd_series_tanh_half(uk);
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
            _acb_hypgeom_sd_phi(&phi, &d1, &d2, P, pc->fr, P->start);   /* (no frames) */
            phi = cd_sub(phi, cs);
        }
        lead = phi.re - log(cd_abs(d1) + 2.0 * sqrt(lam));
        if (t0 * sqrt(lam) <= 1.0)
            lead = _acb_hypgeom_sd_logaddexp(lead, log(2.0) + 0.5 * log(SD_PI / lam));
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

    pl->K = _acb_hypgeom_sd_series_choose(&r, &V, sds_start_log_bound, &ctx,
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
        double lr0 = _acb_hypgeom_sd_series_P(A, P->nu, s0).re - cd_mul(cd_scale(A, 2.0), cd_mul(s0, s0)).re
            - log(cd_abs(cd_sub(cd_make(1.0, 0.0), cd_mul(s0, s0))));
        double lm0 = _acb_hypgeom_sd_series_logM(aA, P->anu, 0.0, fmin(as0 * 1.01, 0.97));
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
        pl->cost = 2.0 * _acb_hypgeom_sd_series_cost0(pl->K, w0, 0) * (w1 / w0) * (w1 / w0) + 100.0;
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
            _acb_hypgeom_sd_phi(&phi, &d1, &d2, P, pc->fr, cd_sub(wq, off));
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
   starting point (_acb_hypgeom_sd_series_prepare_start) at |s_0| from a saddle with |A| = |nu|
   (the kernel alpha e^w - nu w): K from the bound of a real model problem
   with the start ahead of the saddle; infinite if it does not apply */
double
_acb_hypgeom_sd_series_cost_start(double absA, double as0, slong prec)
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

    lead = log(2.0) + _acb_hypgeom_sd_logaddexp(0.5 * log(SD_PI / lam), -lam * as0 * as0 - log(2.0 * lam * as0 + 2.0 * sqrt(lam)));
    target = lead - (prec + 8.0) * SD_LN2 - log(8.0);
    K = _acb_hypgeom_sd_series_choose(&r, &V, sds_start_log_bound, &ctx,
        4.0 / 3.0 * absA, 2.0 * absA, 4.0 * absA, 0.9, target, 8 * prec + 200);
    if (K == 0)
        return INFINITY;

    /* (the loss of a start ahead of the saddle, see _acb_hypgeom_sd_series_prepare_start) */
    if (as0 * sqrt(lam) > 1.0)
        loss = (_acb_hypgeom_sd_series_logM(absA, absA, 0.0, fmin(as0 * 1.01, 0.97)) + 4.0 / 3.0 * absA * as0 * as0 * as0) / SD_LN2;
    if (loss > prec / 8 + 10)
        return INFINITY;

    w0 = prec + 40.0;
    w1 = w0 + loss;
    return 2.0 * _acb_hypgeom_sd_series_cost0(K, w0, 0) * (w1 / w0) * (w1 / w0) + 100.0;
}

/* rigorous: |E| of the comment above */
int
_acb_hypgeom_sd_series_bound_start(mag_t err, const acb_t A, const acb_t nu, const acb_t s0, const acb_t d,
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
int
_acb_hypgeom_sd_series_piece_start(acb_t res, const sds_plan * pl, const sd_problem * P, const sd_piece * pc,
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

    if (!_acb_hypgeom_sd_series_saddle_sym(w, A, c, alpha, 0, nu, pl->ws, P->nu, wp + pl->loss + 30))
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

    if (!_acb_hypgeom_sd_series_bound_start(err, A, nu, s0, d, pl->K, pl->r, pl->V))
        goto cleanup;
    acb_add_error_mag(S, err);
    acb_mul_2exp_si(S, S, 1);

    /* the rest beyond W = w_s + 2 atanh(d V) */
    arb_set_d(u, pl->V);
    acb_mul_arb(t, d, u, bp);
    acb_atanh(t, t, bp);
    acb_mul_2exp_si(t, t, 1);
    acb_add(W, w, t, bp);
    if (!_acb_hypgeom_sd_series_bound_rest(e1, P, pc, alpha, nu, W, c, pl->j[1], 1, pl->logtol))
        goto cleanup;
    acb_add_error_mag(S, e1);

    /* the start ball: |int_(w_0)^(w_0m) e^(phi - c) dw| <= rad sup |e^(phi - c)| */
    {
        mag_t rr;
        mag_init(rr);
        mag_hypot(rr, arb_radref(acb_realref(P->xstart)), arb_radref(acb_imagref(P->xstart)));
        if (!mag_is_zero(rr))
        {
            _acb_hypgeom_sd_bound_disk(e1, alpha, 0, nu, w0m, rr, c, bp);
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
