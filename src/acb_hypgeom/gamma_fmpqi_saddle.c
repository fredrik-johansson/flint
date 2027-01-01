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
    Gamma(s) and the jet Gamma(s + eps) for a Gaussian rational s = A/q of
    small height with large real part, by the Gaussian-factored saddle-point
    series (P3) of arb_hypgeom/gamma_fmpq_saddle.c:

        Gamma(s) = sqrt(2 pi) s^(s - 1/2) e^(-s) Gamma*(s),
        Gamma*(s) ~= A_J(s) = sum_{j<J} (2j-1)!! b_{2j} s^(-j).

    With beta_j = lambda_j (b_{2j}, b_{2j-1}, b_{2j-2}), lambda_j = (2j-1)!!/s^j,
    the step beta_{j+1} = A_j beta_j / D_j has, for s = A/q, the matrix

        A_j = [ x   y  -D ]   x = (2j+1)(2j+2) q,  y = (2j+1) A,
              [-x   0   D ]   D = (2j+2) A,
              [ x   0   0 ]

    over Z[i], and the sum adds (beta_j)_1, c_j = (D, 0, 0).  For jets, 1/s
    enters only through x: with 1/(s + eps) = (1 + tau)/s, the first column
    is x (1 + tau), so the products are 4 x 3 matrices over Z[i][tau]/tau^n
    with a Gaussian integer denominator; the tau-jet is composed with
    tau = -eps/(s + eps) at the end.

    The products are computed exactly by binary splitting in chunks of about
    half the working precision and applied to a ball state, as in the real
    case (the jet engine _arb_hypgeom_bsplit_rec_jet_eval_acb, which packs
    large entries by Kronecker substitution).

    Error bound: the truncation error E(s~) = Gamma*(s~) - A_J(s~) is
    analytic; for all s~ with |s~ - s| <= rho2 it is bounded by the bound
    of Theorem 5.7 adapted to complex s~ (see the bound below: the Gaussian and
    tail factors at Re(s) - rho2, the maximum of |g| on the Cauchy circle
    from Re(s~ psi_3), and the factor sqrt(|s~| / Re(s~))), so that the
    coefficient of eps^j of E(s + eps) is at most B / rho2^j by Cauchy's
    estimate (rho2 = 0 for the value).
*/

#include <math.h>
#include "fmpz_mat.h"
#include "fmpz_vec.h"
#include "fmpz_poly.h"
#include "fmpq.h"
#include "fmpzi.h"
#include "acb.h"
#include "acb_poly.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "arb_hypgeom/impl.h"
#include "acb_hypgeom/impl.h"

#define GQS_LN2 0.69314718055994530942

/* exact chunk products have about this times the working precision in bits
   (by the bits of the leaves, which grow: 0.35 measured best at 2.5 * 10^5
   bits), with at least this many steps (the wrapping effect, as in the
   real case) */
#define GQS_CHUNK_FRAC 0.35
#define GQS_CHUNK_MIN_LEN 32
#define GQS_PAR_BITS 200000

typedef struct
{
    const fmpzi_struct * A;
    const fmpz * q;
    slong n;
}
gqs_ctx_struct;

#define GQS_E(c, u, i, j) _ARB_HYPGEOM_BSPLIT_JET_ENTRY(c, 3, ctx->n, 2, u, i, j)

static void
gqs_leaf(fmpz * c, fmpz_t qr, fmpz_t qi, slong j, const void * vctx)
{
    const gqs_ctx_struct * ctx = vctx;
    slong u;
    fmpz_t x;

    fmpz_init(x);
    fmpz_mul_ui(x, ctx->q, 2 * j + 1);
    fmpz_mul_ui(x, x, 2 * j + 2);
    fmpz_mul_ui(qr, fmpzi_realref(ctx->A), 2 * j + 2);
    fmpz_mul_ui(qi, fmpzi_imagref(ctx->A), 2 * j + 2);

    /* first column: x (1 + tau), -x (1 + tau), x (1 + tau) */
    for (u = 0; u < FLINT_MIN(ctx->n, 2); u++)
    {
        fmpz_set(GQS_E(c, u, 0, 0), x);
        fmpz_neg(GQS_E(c, u, 1, 0), x);
        fmpz_set(GQS_E(c, u, 2, 0), x);
    }

    /* y */
    fmpz_mul_ui(GQS_E(c, 0, 0, 1), fmpzi_realref(ctx->A), 2 * j + 1);
    fmpz_mul_ui(GQS_E(c, 0, 0, 1) + 1, fmpzi_imagref(ctx->A), 2 * j + 1);
    /* -D, D */
    fmpz_neg(GQS_E(c, 0, 0, 2), qr);
    fmpz_neg(GQS_E(c, 0, 0, 2) + 1, qi);
    fmpz_set(GQS_E(c, 0, 1, 2), qr);
    fmpz_set(GQS_E(c, 0, 1, 2) + 1, qi);
    /* c = (D, 0, 0) */
    fmpz_set(GQS_E(c, 0, 3, 0), qr);
    fmpz_set(GQS_E(c, 0, 3, 0) + 1, qi);

    fmpz_clear(x);
}

/* S = A_J(s(tau)) as a jet in tau of length n */
static void
gqs_eval(acb_ptr S, const fmpqi_t s, slong J, slong n, slong prec)
{
    _arb_hypgeom_bsplit_rec_struct rec;
    gqs_ctx_struct ctx;
    acb_ptr X;

    ctx.A = fmpqi_numref(s);
    ctx.q = fmpqi_denref(s);
    ctx.n = n;

    rec.d = 3;
    rec.complex = 1;
    rec.qcomplex = 1;
    rec.sparse = 1;
    rec.chunk_min = GQS_CHUNK_MIN_LEN;
    rec.chunk_frac = GQS_CHUNK_FRAC;
    rec.par_bits = GQS_PAR_BITS;
    rec.leaf = NULL;
    rec.ctx = &ctx;
    rec.state_prec = NULL;
    rec.pctx = NULL;
    rec.m = n;
    rec.leaf_jet = gqs_leaf;

    X = _acb_vec_init(3 * n);
    acb_one(X);
    _acb_vec_zero(S, n);
    _arb_hypgeom_bsplit_rec_jet_eval_acb(X, S, &rec, J, prec);
    _acb_vec_clear(X, 3 * n);
}

/* x rounded to 24 bits, down or up */
static double
gqs_dyadic(double x, int up)
{
    int e;
    double m = frexp(x, &e);
    m = ldexp(m, 24);
    m = up ? ceil(m) : floor(m);
    return ldexp(m, e - 24);
}

/* The bound at complex points.  For s~ = sigma + i tau with |s~ - s| <= rho2
   (s the evaluation point, sigma = Re s, |Im s| <= tau), the proof of the
   real bound (Theorem 5.7) goes through with: |exp(s~ psi(v))| =
   exp(Re(s~) psi(v)) on the real line (psi is real and <= 0 there), so the
   tails and the Gaussian factors are those at sl = sigma - rho2 <= Re(s~);
   the prefactor sqrt(s~/(2 pi)) has modulus at most sqrt(A/(2 pi)),
   A = |s| + rho2, which gives the factor sqrt(A/sl) on E1 and E3 against
   the Gaussian moments at sl; and on |v| = r,
   Re(s~ psi_3(v)) <= min(sigma phi_r + (tau + rho2) c_3(r), A c_3(r)),
   with phi_r the maximum of Re psi_3 on the circle and c_3(r) =
   sum_{j>=3} r^j/j >= |psi_3(v)|.  (Corollary 2.2 of the jets notes takes
   the disk |s~ - sigma| <= tau + rho2 instead, which puts sigma - tau -
   rho2 in the Gaussian factors.) */

/* the bound, in doubles and rigorously:
   _arb_hypgeom_gamma_star_p3_log_bound_d and _arb_hypgeom_gamma_star_p3_bound_tau
   (arb_hypgeom/gamma_fmpq_saddle.c) */

/* log of the error bound for the coefficients 0 <= j < n:
   B max(1, rho2^-(n-1)) */
static double
gqs_log_err_d(double s, double tau, slong n, double K, double r, double V, double rho2)
{
    double lb = _arb_hypgeom_gamma_star_p3_log_bound_d(s, tau, rho2, K, r, V);

    if (n > 1 && rho2 < 1.0)
        lb -= (n - 1) * log(rho2);
    return lb;
}

/* the least even K (with r, V, rho2) for which gqs_log_err_d is below
   -bits log 2, or 0 if none is found */
static slong
gqs_choose(double * rbest, double * Vbest, double * rho2best,
    double s, double tau, slong n, slong bits)
{
    double target = -bits * GQS_LN2, W0;
    slong lo, hi, K, i, j, k, kmax;
    int found;

    W0 = sqrt(2.0 * bits * GQS_LN2);
    kmax = (n == 1) ? 1 : 7;

#define GQS_TRY(K) \
    do { \
        found = 0; \
        for (k = 0; k < kmax && !found; k++) \
        { \
            double rho2 = (n == 1) ? 0.0 : s * ldexp(0.25, k) / (K); \
            if (rho2 > 0.5 * s) break; \
            for (i = 0; i < 12 && !found; i++) \
            { \
                double V = (1.0 + 0.08 * i) * W0 / sqrt(s - rho2); \
                for (j = 0; j < 24 && !found; j++) \
                { \
                    double r = (0.4 + 0.15 * j) * pow((K) / s, 1.0 / 3.0); \
                    if (r >= 0.98) break; \
                    if (gqs_log_err_d(s, tau, n, (K), r, V, rho2) < target) \
                    { found = 1; *rbest = r; *Vbest = V; *rho2best = rho2; } \
                } \
            } \
        } \
    } while (0)

    for (hi = 4; ; hi *= 2)
    {
        GQS_TRY(hi);
        if (found)
            break;
        if (hi > 64 * bits + 64 || hi > s)
            return 0;
    }

    lo = hi / 2;
    while (hi - lo > 2)
    {
        K = ((lo + hi) / 4) * 2;
        if (K <= lo)
            break;
        GQS_TRY(K);
        if (found)
            hi = K;
        else
            lo = K;
    }

    GQS_TRY(hi);
#undef GQS_TRY
    if (!found)
        return 0;
    *rbest = gqs_dyadic(*rbest, 0);
    *Vbest = gqs_dyadic(*Vbest, 0);
    *rho2best = gqs_dyadic(*rho2best, 0);
    return hi;
}

/* Gamma*(s + eps) as a jet of length n, each coefficient to absolute error
   about 2^-prec; returns 0 if not applicable (Re s too small compared to
   prec and |Im s|) */
static int
gqs_gamma_star_jet(acb_ptr res, const fmpqi_t s, slong n, slong prec)
{
    double sr, tau, taud, r, V, rho2;
    slong K, J, wp, j;
    mag_t B, err, m;
    arb_t x;
    acb_ptr S, Tj;
    int ok = 0;

    if (fmpz_sgn(fmpqi_denref(s)) <= 0 || fmpz_sgn(fmpzi_realref(fmpqi_numref(s))) <= 0)
        return 0;

    sr = fmpz_get_d(fmpzi_realref(fmpqi_numref(s))) / fmpz_get_d(fmpqi_denref(s));
    if (!(sr >= 2.0 && sr < 1e15))
        return 0;

    mag_init(B);
    mag_init(err);
    mag_init(m);
    arb_init(x);

    /* tau >= |Im s|, a 24-bit dyadic */
    {
        mag_t u;
        mag_init(u);
        mag_set_fmpz(m, fmpzi_imagref(fmpqi_numref(s)));
        mag_set_fmpz_lower(u, fmpqi_denref(s));
        mag_div(m, m, u);
        taud = mag_get_d(m);
        mag_clear(u);
    }
    tau = (taud == 0.0) ? 0.0 : gqs_dyadic(taud * (1.0 + 1e-15), 1);
    if (!(tau < 1e15))
        goto cleanup;

    K = gqs_choose(&r, &V, &rho2, sr, tau, n, prec + 4);
    if (K == 0)
        goto cleanup;

    arb_set_fmpz(x, fmpzi_realref(fmpqi_numref(s)));
    arb_div_fmpz(x, x, fmpqi_denref(s), 64);
    _arb_hypgeom_gamma_star_p3_bound_tau(B, x, tau, rho2, K, r, V);

    if (mag_is_inf(B))
        goto cleanup;

    J = K / 2;
    wp = prec + 2 * FLINT_BIT_COUNT(J) + 10;

    S = _acb_vec_init(n);
    gqs_eval(S, s, J, n, wp);

    /* compose with tau = -eps/(s + eps) = sum_{k>=1} (-eps/s)^k */
    if (n > 1)
    {
        acb_t c;
        acb_init(c);
        Tj = _acb_vec_init(n);
        arb_set_fmpz(acb_realref(c), fmpzi_realref(fmpqi_numref(s)));
        arb_set_fmpz(acb_imagref(c), fmpzi_imagref(fmpqi_numref(s)));
        acb_div_fmpz(c, c, fmpqi_denref(s), wp);
        acb_inv(c, c, wp);
        acb_neg(c, c);
        acb_zero(Tj);
        acb_set(Tj + 1, c);
        for (j = 2; j < n; j++)
            acb_mul(Tj + j, Tj + j - 1, c, wp);
        _acb_poly_compose_series(res, S, n, Tj, n, n, wp);
        _acb_vec_clear(Tj, n);
        acb_clear(c);
    }
    else
    {
        acb_set(res, S);
    }

    /* the truncation error B / rho2^j */
    mag_set(err, B);
    if (n > 1)
    {
        mag_set_d_lower(m, rho2);
        mag_inv(m, m);   /* m >= 1/rho2 */
    }
    for (j = 0; j < n; j++)
    {
        acb_add_error_mag(res + j, err);
        if (j + 1 < n)
            mag_mul(err, err, m);
    }

    _acb_vec_clear(S, n);
    ok = 1;

cleanup:
    mag_clear(B);
    mag_clear(err);
    mag_clear(m);
    arb_clear(x);
    return ok;
}

static int
gqs_gamma_jet_pos(acb_ptr res, const fmpqi_t s, slong len, slong prec)
{
    slong wp, lwp, k;
    acb_ptr G, L, M, u;
    acb_t c;
    int ok;

    if (len < 1)
        return 1;

    /* Gamma* ~ 1 to absolute error 2^-wp */
    wp = prec + 10;
    G = _acb_vec_init(len);

    ok = gqs_gamma_star_jet(G, s, len, wp);

    if (ok)
    {
        /* Gamma = exp(L) Gamma*, L(s + eps) = (s + eps - 1/2) log(s + eps)
           - (s + eps) + log(2 pi)/2, with |L| about |s log s| */
        lwp = wp + FLINT_MAX((slong) fmpzi_bits(fmpqi_numref(s)) - (slong) fmpz_bits(fmpqi_denref(s)), 0)
            + 2 * FLINT_BIT_COUNT(wp) + 10;

        L = _acb_vec_init(len);
        M = _acb_vec_init(len);
        u = _acb_vec_init(2);
        acb_init(c);

        arb_set_fmpz(acb_realref(u), fmpzi_realref(fmpqi_numref(s)));
        arb_set_fmpz(acb_imagref(u), fmpzi_imagref(fmpqi_numref(s)));
        acb_div_fmpz(u, u, fmpqi_denref(s), lwp);
        acb_one(u + 1);

        _acb_poly_log_series(L, u, 2, len, lwp);

        /* M = (u - 1/2) L - u + log(2 pi)/2 */
        acb_one(c);
        acb_mul_2exp_si(c, c, -1);
        acb_sub(c, u, c, lwp);
        _acb_vec_scalar_mul(M, L, len, c, lwp);
        for (k = 1; k < len; k++)
            acb_add(M + k, M + k, L + k - 1, lwp);
        acb_sub(M, M, u, lwp);
        if (len > 1)
            acb_sub_ui(M + 1, M + 1, 1, lwp);
        arb_const_log_sqrt2pi(acb_realref(c), lwp);
        arb_zero(acb_imagref(c));
        acb_add(M, M, c, lwp);

        _acb_poly_exp_series(L, M, len, len, wp);
        _acb_poly_mullow(res, L, len, G, len, len, prec);

        acb_clear(c);
        _acb_vec_clear(u, 2);
        _acb_vec_clear(L, len);
        _acb_vec_clear(M, len);
    }

    _acb_vec_clear(G, len);
    return ok;
}

/* Re(s) < 0: Gamma(s + eps) = pi / (sin(pi (s + eps)) Gamma(1 - s - eps)) */
static int
gqs_gamma_jet_reflect(acb_ptr res, const fmpqi_t s, slong len, slong prec)
{
    fmpqi_t t;
    acb_ptr G, S;
    acb_struct h[2];
    slong wp, j;
    int ok;

    /* (the sine loses up to about bits(q) bits near the integers; the
       inverse series a few bits per coefficient) */
    wp = prec + 10 + fmpz_bits(fmpqi_denref(s)) + 4 * len;

    fmpqi_init(t);
    fmpz_sub(fmpzi_realref(fmpqi_numref(t)), fmpqi_denref(s), fmpzi_realref(fmpqi_numref(s)));
    fmpz_neg(fmpzi_imagref(fmpqi_numref(t)), fmpzi_imagref(fmpqi_numref(s)));
    fmpz_set(fmpqi_denref(t), fmpqi_denref(s));

    G = _acb_vec_init(len);
    ok = gqs_gamma_jet_pos(G, t, len, wp);

    if (ok)
    {
        S = _acb_vec_init(len);
        acb_init(h);
        acb_init(h + 1);

        /* Gamma(1 - s - eps) */
        for (j = 1; j < len; j += 2)
            acb_neg(G + j, G + j);

        arb_set_fmpz(acb_realref(h), fmpzi_realref(fmpqi_numref(s)));
        arb_set_fmpz(acb_imagref(h), fmpzi_imagref(fmpqi_numref(s)));
        acb_div_fmpz(h, h, fmpqi_denref(s), wp);
        acb_one(h + 1);
        _acb_poly_sin_pi_series(S, h, 2, len, wp);

        /* G = sin(pi (s + eps)) Gamma(1 - s - eps), then its inverse */
        if (len > 1)
        {
            acb_ptr P = _acb_vec_init(len);
            _acb_poly_mullow(P, S, len, G, len, len, wp);
            _acb_poly_inv_series(res, P, len, len, wp);
            _acb_vec_clear(P, len);
        }
        else
        {
            acb_mul(res, S, G, wp);
            acb_inv(res, res, wp);
        }

        arb_const_pi(acb_realref(h), wp);
        _acb_vec_scalar_mul_arb(res, res, len, acb_realref(h), prec);

        _acb_vec_clear(S, len);
        acb_clear(h);
        acb_clear(h + 1);
    }

    _acb_vec_clear(G, len);
    fmpqi_clear(t);
    return ok;
}

int
_acb_hypgeom_gamma_fmpqi_saddle_jet(acb_ptr res, const fmpqi_t s, slong len, slong prec)
{
    if (len < 1)
        return 1;

    if (fmpz_sgn(fmpqi_denref(s)) <= 0)
        return 0;

    if (fmpz_sgn(fmpzi_realref(fmpqi_numref(s))) > 0)
        return gqs_gamma_jet_pos(res, s, len, prec);

    /* the poles */
    if (fmpz_is_zero(fmpzi_imagref(fmpqi_numref(s))) &&
        fmpz_divisible(fmpzi_realref(fmpqi_numref(s)), fmpqi_denref(s)))
        return 0;

    return gqs_gamma_jet_reflect(res, s, len, prec);
}
