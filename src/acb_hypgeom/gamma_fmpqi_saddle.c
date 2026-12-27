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
    case.  Large products pack each entry, a polynomial a(tau) + i b(tau),
    into one integer, Z^(3k) a_k + Z^(3k+1) b_k with Z = 2^w (three slots per
    power of tau, so that the i^2 products land in a slot of their own), and
    use the transformed integer matrix product.

    Error bound: the truncation error E(s~) = Gamma*(s~) - A_J(s~) is
    analytic; for all s~ with |s~ - s| <= rho2 it is bounded by the bound
    of Theorem 5.7 adapted to complex s~ (see gqs_bound: the Gaussian and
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

/* transformed products above this many bits per entry (both operands) */
#define GQS_FFT_CUTOFF 12000
/* exact chunk products have about this times the working precision in bits,
   with at least this many steps (the wrapping effect, as in the real case) */
#define GQS_CHUNK_FRAC 0.5
#define GQS_CHUNK_MIN_LEN 32

typedef struct
{
    fmpzi_struct * e;   /* 12 entries of n coefficients, row-major 4 x 3 */
    fmpzi_t q;
    slong n;
}
gqs_node_struct;

typedef struct
{
    const fmpzi_struct * A;
    const fmpz * q;
    slong n;
}
gqs_ctx_struct;

static fmpzi_struct *
gqs_vec_init(slong n)
{
    slong i;
    fmpzi_struct * v = flint_malloc(FLINT_MAX(n, 1) * sizeof(fmpzi_struct));
    for (i = 0; i < n; i++)
        fmpzi_init(v + i);
    return v;
}

static void
gqs_vec_clear(fmpzi_struct * v, slong n)
{
    slong i;
    for (i = 0; i < n; i++)
        fmpzi_clear(v + i);
    flint_free(v);
}

#define GQS_E(N, i, j) ((N)->e + (3 * (i) + (j)) * (N)->n)

static void
gqs_node_init(gqs_node_struct * N, slong n)
{
    N->n = n;
    N->e = gqs_vec_init(12 * n);
    fmpzi_init(N->q);
}

static void
gqs_node_clear(gqs_node_struct * N)
{
    gqs_vec_clear(N->e, 12 * N->n);
    fmpzi_clear(N->q);
}

static void
gqs_leaf(gqs_node_struct * N, slong j, const gqs_ctx_struct * ctx)
{
    slong n = ctx->n, i;
    fmpz_t x;

    fmpz_init(x);
    for (i = 0; i < 12 * n; i++)
        fmpzi_zero(N->e + i);

    fmpz_mul_ui(x, ctx->q, 2 * j + 1);
    fmpz_mul_ui(x, x, 2 * j + 2);
    fmpz_mul_ui(fmpzi_realref(N->q), fmpzi_realref(ctx->A), 2 * j + 2);
    fmpz_mul_ui(fmpzi_imagref(N->q), fmpzi_imagref(ctx->A), 2 * j + 2);

    /* first column: x (1 + tau), -x (1 + tau), x (1 + tau) */
    for (i = 0; i < 3; i++)
    {
        fmpz_set(fmpzi_realref(GQS_E(N, i, 0)), x);
        if (n > 1)
            fmpz_set(fmpzi_realref(GQS_E(N, i, 0) + 1), x);
    }
    fmpz_neg(fmpzi_realref(GQS_E(N, 1, 0)), x);
    if (n > 1)
        fmpz_neg(fmpzi_realref(GQS_E(N, 1, 0) + 1), x);

    /* y */
    fmpz_mul_ui(fmpzi_realref(GQS_E(N, 0, 1)), fmpzi_realref(ctx->A), 2 * j + 1);
    fmpz_mul_ui(fmpzi_imagref(GQS_E(N, 0, 1)), fmpzi_imagref(ctx->A), 2 * j + 1);
    /* -D, D */
    fmpzi_neg(GQS_E(N, 0, 2), N->q);
    fmpzi_set(GQS_E(N, 1, 2), N->q);
    /* c = (D, 0, 0) */
    fmpzi_set(GQS_E(N, 3, 0), N->q);

    fmpz_clear(x);
}

static slong
gqs_poly_len(const fmpzi_struct * a, slong n)
{
    while (n > 0 && fmpzi_is_zero(a + n - 1))
        n--;
    return n;
}

static slong
gqs_poly_bits(const fmpzi_struct * a, slong n)
{
    slong i, b = 0;
    for (i = 0; i < n; i++)
        b = FLINT_MAX(b, fmpzi_bits(a + i));
    return b;
}

static slong
gqs_node_bits(const gqs_node_struct * N, slong rows)
{
    return gqs_poly_bits(N->e, 3 * rows * N->n);
}

/* res += a b mod tau^n (t: scratch of n) */
static void
gqs_poly_addmul(fmpzi_struct * res, const fmpzi_struct * a, const fmpzi_struct * b,
    slong n, fmpzi_struct * t)
{
    slong la, lb, m, i;

    if (n == 1)
    {
        if (!fmpzi_is_zero(a) && !fmpzi_is_zero(b))
        {
            fmpzi_mul(t, a, b);
            fmpzi_add(res, res, t);
        }
        return;
    }

    la = gqs_poly_len(a, n);
    lb = gqs_poly_len(b, n);
    if (la == 0 || lb == 0)
        return;

    m = FLINT_MIN(n, la + lb - 1);
    _fmpzi_poly_mulmid(t, a, la, b, lb, 0, m);
    for (i = 0; i < m; i++)
        fmpzi_add(res + i, res + i, t + i);
}

/* packs the polynomial a(tau) + i b(tau) of length n into one integer */
static void
gqs_pack(fmpz_t f, const fmpzi_struct * a, slong n, flint_bitcnt_t w, fmpz * tmp)
{
    slong k;
    for (k = 0; k < n; k++)
    {
        fmpz_set(tmp + 3 * k, fmpzi_realref(a + k));
        fmpz_set(tmp + 3 * k + 1, fmpzi_imagref(a + k));
        fmpz_zero(tmp + 3 * k + 2);
    }
    {
        fmpz_poly_t P;
        P->coeffs = tmp;
        P->alloc = 3 * n;
        P->length = 3 * n;
        _fmpz_poly_normalise(P);
        fmpz_poly_bit_pack(f, P, w);
    }
}

static void
gqs_unpack(fmpzi_struct * a, slong n, const fmpz_t f, flint_bitcnt_t w)
{
    fmpz_poly_t P;
    slong k;

    fmpz_poly_init(P);
    fmpz_poly_bit_unpack(P, f, w);
    for (k = 0; k < n; k++)
    {
        fmpz_poly_get_coeff_fmpz(fmpzi_realref(a + k), P, 3 * k);
        fmpz_poly_get_coeff_fmpz(fmpzi_imagref(a + k), P, 3 * k + 2);
        fmpz_sub(fmpzi_realref(a + k), fmpzi_realref(a + k), fmpzi_imagref(a + k));
        fmpz_poly_get_coeff_fmpz(fmpzi_imagref(a + k), P, 3 * k + 1);
    }
    fmpz_poly_clear(P);
}

/* N1 = N2 N1, where N1 covers the earlier steps:
   A = A2 A1, c = c2 A1 + q2 c1, q = q1 q2 */
static void
gqs_combine(gqs_node_struct * N1, const gqs_node_struct * N2)
{
    slong n = N1->n, i, j, k;
    slong b1, b2;
    fmpzi_struct * P, * t;
    int done = 0;

    P = gqs_vec_init(12 * n);
    t = gqs_vec_init(n);

    b1 = gqs_node_bits(N1, 3);
    b2 = gqs_node_bits(N2, 4);

    if (FLINT_MIN(b1, b2) >= GQS_FFT_CUTOFF)
    {
        fmpz_mat_t L, R, M;
        fmpz * tmp;
        flint_bitcnt_t w = b1 + b2 + FLINT_BIT_COUNT(6 * n) + 3;

        fmpz_mat_init(L, 4, 3);
        fmpz_mat_init(R, 3, 3);
        fmpz_mat_init(M, 4, 3);
        tmp = _fmpz_vec_init(3 * n);

        for (i = 0; i < 4; i++)
            for (j = 0; j < 3; j++)
                gqs_pack(fmpz_mat_entry(L, i, j), GQS_E(N2, i, j), n, w, tmp);
        for (i = 0; i < 3; i++)
            for (j = 0; j < 3; j++)
                gqs_pack(fmpz_mat_entry(R, i, j), GQS_E(N1, i, j), n, w, tmp);

        if (fmpz_mat_mul_fft_small(M, L, R))
        {
            for (i = 0; i < 4; i++)
                for (j = 0; j < 3; j++)
                    gqs_unpack(P + (3 * i + j) * n, n, fmpz_mat_entry(M, i, j), w);
            done = 1;
        }

        _fmpz_vec_clear(tmp, 3 * n);
        fmpz_mat_clear(L);
        fmpz_mat_clear(R);
        fmpz_mat_clear(M);
    }

    if (!done)
    {
        for (i = 0; i < 4; i++)
            for (k = 0; k < 3; k++)
                for (j = 0; j < 3; j++)
                    gqs_poly_addmul(P + (3 * i + k) * n, GQS_E(N2, i, j), GQS_E(N1, j, k), n, t);
    }

    /* c += q2 c1 */
    for (k = 0; k < 3; k++)
        for (i = 0; i < n; i++)
        {
            fmpzi_struct * c1 = GQS_E(N1, 3, k) + i;
            if (!fmpzi_is_zero(c1))
            {
                fmpzi_mul(t, c1, N2->q);
                fmpzi_add(P + (9 + k) * n + i, P + (9 + k) * n + i, t);
            }
        }

    FLINT_SWAP(fmpzi_struct *, N1->e, P);
    fmpzi_mul(N1->q, N1->q, N2->q);

    gqs_vec_clear(P, 12 * n);
    gqs_vec_clear(t, n);
}

static void
gqs_bsplit(gqs_node_struct * R, const gqs_ctx_struct * ctx, slong a, slong b)
{
    if (b - a == 1)
    {
        gqs_leaf(R, a, ctx);
    }
    else
    {
        gqs_node_struct N2;
        slong m = a + (b - a) / 2;

        gqs_node_init(&N2, ctx->n);
        gqs_bsplit(R, ctx, a, m);
        gqs_bsplit(&N2, ctx, m, b);
        gqs_combine(R, &N2);
        gqs_node_clear(&N2);
    }
}

static void
gqs_set_acb_poly(acb_ptr res, const fmpzi_struct * a, slong n)
{
    slong i;
    for (i = 0; i < n; i++)
    {
        arb_set_fmpz(acb_realref(res + i), fmpzi_realref(a + i));
        arb_set_fmpz(acb_imagref(res + i), fmpzi_imagref(a + i));
    }
}

/* S = A_J(s(tau)) as a jet in tau of length n */
static void
gqs_eval(acb_ptr S, const fmpqi_t s, slong J, slong n, slong prec)
{
    slong chunk_bits = (slong) (GQS_CHUNK_FRAC * prec) + 64;
    slong l, len, i, j, leafbits;
    gqs_ctx_struct ctx;
    gqs_node_struct C;
    acb_ptr X, Y, T, U;
    acb_t Q, cq;

    ctx.A = fmpqi_numref(s);
    ctx.q = fmpqi_denref(s);
    ctx.n = n;

    X = _acb_vec_init(3 * n);
    Y = _acb_vec_init(3 * n);
    T = _acb_vec_init(n);
    U = _acb_vec_init(n);
    acb_init(Q);
    acb_init(cq);
    gqs_node_init(&C, n);

    acb_one(Q);
    acb_one(X);
    _acb_vec_zero(S, n);

    /* leaf entries: (2j+1)(2j+2) q and (2j+2) A */
    leafbits = 2 * FLINT_BIT_COUNT(2 * J + 2)
        + FLINT_MAX(fmpzi_bits(fmpqi_numref(s)), fmpz_bits(fmpqi_denref(s))) + 1;

    for (l = 0; l < J; l += len)
    {
        len = chunk_bits / leafbits;
        len = FLINT_MAX(len, GQS_CHUNK_MIN_LEN);
        len = FLINT_MIN(len, J - l);

        gqs_bsplit(&C, &ctx, l, l + len);

        /* (X, S) <- (A X, q S + c X) */
        _acb_vec_zero(Y, 3 * n);
        for (i = 0; i < 4; i++)
        {
            acb_ptr out = (i < 3) ? Y + i * n : S;

            if (i == 3)
            {
                arb_set_fmpz(acb_realref(cq), fmpzi_realref(C.q));
                arb_set_fmpz(acb_imagref(cq), fmpzi_imagref(C.q));
                _acb_vec_scalar_mul(S, S, n, cq, prec);
            }

            for (j = 0; j < 3; j++)
            {
                slong m = gqs_poly_len(GQS_E(&C, i, j), n);
                if (m == 0)
                    continue;
                gqs_set_acb_poly(T, GQS_E(&C, i, j), m);
                _acb_poly_mullow(U, T, m, X + j * n, n, n, prec);
                _acb_vec_add(out, out, U, n, prec);
            }
        }

        _acb_vec_swap(X, Y, 3 * n);
        acb_mul(Q, Q, cq, prec);
    }

    acb_inv(Q, Q, prec);
    _acb_vec_scalar_mul(S, S, n, Q, prec);

    gqs_node_clear(&C);
    _acb_vec_clear(X, 3 * n);
    _acb_vec_clear(Y, 3 * n);
    _acb_vec_clear(T, n);
    _acb_vec_clear(U, n);
    acb_clear(Q);
    acb_clear(cq);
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

/* f(w) = log(1 + w) - w + w^2/2 = sum_{j>=3} (-1)^(j+1) w^j / j */
static double
gqs_log1p_m2_d(double w)
{
    double t, s;
    slong j;

    if (fabs(w) > 0.25)
        return log1p(w) - w + 0.5 * w * w;

    s = 0.0;
    t = w * w * w;
    for (j = 3; j < 40; j++)
    {
        s += t / j;
        t *= -w;
    }
    return s;
}

/* phi_r = max_{|v| = r} Re psi_3(v) (attained at cos(arg v) = c or 1) */
static double
gqs_phi_d(double r)
{
    double c, phi_c, r2 = r * r;
    c = -(r + sqrt(r2 + 4.0)) / 4.0;
    phi_c = 0.5 * gqs_log1p_m2_d(2 * r * c + r2) - r2 * r * c - 0.25 * r2 * r2;
    return FLINT_MAX(phi_c, gqs_log1p_m2_d(r));
}

static double
gqs_log_bound_d(double sigma, double tau, double rho2, double K, double r, double V)
{
    double sl, A, lq, W, R, R2, logM, E1, E2, E3, t1, t2, m, c3;

    sl = sigma - rho2;
    A = sqrt(sigma * sigma + tau * tau) + rho2;
    lq = 0.5 * log(A / sl);
    W = sqrt(sl) * V;
    R2 = sl * r * r;
    R = sqrt(R2);

    if (!(V < r && r < 1.0 && sl * V > 1.0 && R2 > K - 1 + 1.0 && sl >= 1.0))
        return HUGE_VAL;

    c3 = -gqs_log1p_m2_d(-r);
    logM = FLINT_MIN(sigma * gqs_phi_d(r) + (tau + rho2) * c3, A * c3) - log1p(-r);

    E1 = logM + lgamma(K + 1) - 0.5 * K * log(2.0) - lgamma(0.5 * K + 1)
        - log1p(-V / r) - 0.5 * K * log(R2) + lq;

    t1 = -0.5 * W * W - log(W);
    t2 = log(R) - 0.5 * R2 - log(R2 - K + 1);
    m = FLINT_MAX(t1, t2);
    E3 = logM + log(2.0 * K / sqrt(2 * 3.14159265358979323846)) + m
        + log(exp(t1 - m) + exp(t2 - m)) + lq;

    t1 = -sl * V * V / (2.0 * (1.0 + V)) - log1p(sl * V);
    t2 = -sl * V * V / 2.0 - log(sl * V - 1.0);
    m = FLINT_MAX(t1, t2);
    E2 = 0.5 * log(A / (2 * 3.14159265358979323846)) + m + log(exp(t1 - m) + exp(t2 - m));

    m = FLINT_MAX(E1, FLINT_MAX(E2, E3));
    return m + log(exp(E1 - m) + exp(E2 - m) + exp(E3 - m));
}

/* res = f(w), with the working precision raised for the cancellation */
static void
gqs_log1p_m2(arb_t res, const arb_t w, slong prec)
{
    slong e, wp;
    arb_t t;

    e = arf_abs_bound_lt_2exp_si(arb_midref(w));
    wp = prec + 2 * FLINT_MAX(0, -e) + 10;
    wp = FLINT_MIN(wp, 20 * prec + 1000);

    arb_init(t);
    arb_log1p(res, w, wp);
    arb_sub(res, res, w, wp);
    arb_mul(t, w, w, wp);
    arb_mul_2exp_si(t, t, -1);
    arb_add(res, res, t, prec);
    arb_clear(t);
}

/* the same bound, rigorously, for sigma in the ball x and exact doubles
   tau, rho2, r, V */
static void
gqs_bound(mag_t res, const arb_t x, double taud, double rho2d, slong K, double rd, double Vd)
{
    arb_t sl, A, lq, r, V, W, R2, R, logM, E1, E2, E3, t, u, c, r2, c3;
    slong prec = 64;
    int ok;

    arb_init(sl); arb_init(A); arb_init(lq); arb_init(r); arb_init(V);
    arb_init(W); arb_init(R2); arb_init(R); arb_init(logM);
    arb_init(E1); arb_init(E2); arb_init(E3); arb_init(t); arb_init(u);
    arb_init(c); arb_init(r2); arb_init(c3);

    arb_set_d(t, rho2d);
    arb_sub(sl, x, t, prec);
    arb_mul(A, x, x, prec);
    arb_set_d(u, taud);
    arb_addmul(A, u, u, prec);
    arb_sqrt(A, A, prec);
    arb_add(A, A, t, prec);
    arb_div(lq, A, sl, prec);
    arb_log(lq, lq, prec);
    arb_mul_2exp_si(lq, lq, -1);

    arb_set_d(r, rd);
    arb_set_d(V, Vd);
    arb_sqrt(W, sl, prec); arb_mul(W, W, V, prec);
    arb_mul(R2, r, r, prec); arb_mul(R2, R2, sl, prec);
    arb_sqrt(R, R2, prec);

    /* phi_r: c = -(r + sqrt(r^2 + 4))/4, phi_c = f(2rc + r^2)/2 - r^3 c - r^4/4,
       phi_1 = f(r) */
    arb_mul(r2, r, r, 2 * prec);
    arb_add_ui(c, r2, 4, 2 * prec);
    arb_sqrt(c, c, 2 * prec);
    arb_add(c, c, r, 2 * prec);
    arb_mul_2exp_si(c, c, -2);
    arb_neg(c, c);
    arb_mul(u, r, c, 2 * prec);
    arb_mul_2exp_si(u, u, 1);
    arb_add(u, u, r2, 2 * prec);
    gqs_log1p_m2(E1, u, 2 * prec);
    arb_mul_2exp_si(E1, E1, -1);
    arb_mul(u, r2, r, 2 * prec);
    arb_submul(E1, u, c, 2 * prec);
    arb_mul(u, r2, r2, 2 * prec);
    arb_mul_2exp_si(u, u, -2);
    arb_sub(E1, E1, u, 2 * prec);
    gqs_log1p_m2(E2, r, 2 * prec);
    arb_max(E1, E1, E2, 2 * prec);              /* phi_r */
    arb_neg(u, r);
    gqs_log1p_m2(c3, u, 2 * prec);
    arb_neg(c3, c3);                           /* c_3(r) */

    /* logM = min(sigma phi_r + (tau + rho2) c3, A c3) - log(1 - r) */
    arb_mul(logM, E1, x, prec);
    arb_set_d(t, taud);
    arb_set_d(u, rho2d);
    arb_add(t, t, u, prec);
    arb_addmul(logM, t, c3, prec);
    arb_mul(t, A, c3, prec);
    arb_min(logM, logM, t, prec);
    arb_neg(u, r);
    arb_log1p(u, u, prec);
    arb_sub(logM, logM, u, prec);

    /* E1 = logM + log((K-1)!!) - log(1 - V/r) - (K/2) log(sl r^2) + lq */
    arb_set_ui(t, K + 1); arb_hypgeom_lgamma(E1, t, prec);
    arb_set_ui(t, K / 2 + 1); arb_hypgeom_lgamma(t, t, prec);
    arb_sub(E1, E1, t, prec);
    arb_const_log2(t, prec); arb_mul_ui(t, t, K / 2, prec);
    arb_sub(E1, E1, t, prec);
    arb_div(t, V, r, prec); arb_sub_ui(t, t, 1, prec); arb_neg(t, t);
    arb_log(t, t, prec); arb_sub(E1, E1, t, prec);
    arb_log(t, R2, prec); arb_mul_ui(t, t, K / 2, prec);
    arb_sub(E1, E1, t, prec);
    arb_add(E1, E1, logM, prec);
    arb_add(E1, E1, lq, prec);
    arb_exp(E1, E1, prec);

    /* E3 = 2 K M / sqrt(2 pi) (e^(-W^2/2)/W + R e^(-R^2/2) / (R^2 - K + 1)) sqrt(A/sl) */
    arb_mul(t, W, W, prec); arb_mul_2exp_si(t, t, -1); arb_neg(t, t);
    arb_exp(t, t, prec); arb_div(t, t, W, prec);
    arb_mul_2exp_si(u, R2, -1); arb_neg(u, u); arb_exp(u, u, prec);
    arb_mul(u, u, R, prec);
    arb_sub_ui(E3, R2, K - 1, prec); arb_div(u, u, E3, prec);
    arb_add(E3, t, u, prec);
    arb_add(t, logM, lq, prec);
    arb_exp(t, t, prec); arb_mul(E3, E3, t, prec);
    arb_mul_ui(E3, E3, 2 * K, prec);
    arb_const_pi(t, prec); arb_mul_2exp_si(t, t, 1); arb_rsqrt(t, t, prec);
    arb_mul(E3, E3, t, prec);

    /* E2 = sqrt(A/(2 pi)) (e^(-sl V^2 / (2(1+V))) / (1 + sl V) + e^(-sl V^2/2) / (sl V - 1)) */
    arb_mul(u, V, V, prec); arb_mul(u, u, sl, prec); arb_mul_2exp_si(u, u, -1);
    arb_add_ui(t, V, 1, prec); arb_div(t, u, t, prec); arb_neg(t, t); arb_exp(t, t, prec);
    arb_mul(E2, sl, V, prec); arb_add_ui(E2, E2, 1, prec); arb_div(t, t, E2, prec);
    arb_neg(u, u); arb_exp(u, u, prec);
    arb_mul(E2, sl, V, prec); arb_sub_ui(E2, E2, 1, prec); arb_div(u, u, E2, prec);
    arb_add(E2, t, u, prec);
    arb_const_pi(t, prec); arb_mul_2exp_si(t, t, 1); arb_div(t, A, t, prec); arb_sqrt(t, t, prec);
    arb_mul(E2, E2, t, prec);

    arb_add(t, E1, E2, prec);
    arb_add(t, t, E3, prec);

    /* the constraints: V < r < 1, sl V > 1, sl r^2 > K - 1, sl >= 1 */
    ok = arb_is_finite(t) && arb_lt(V, r) && arf_cmp_si(arb_midref(r), 1) < 0;
    arb_sub_ui(u, sl, 1, prec);
    ok = ok && arb_is_nonnegative(u);
    arb_mul(u, sl, V, prec);
    arb_sub_ui(u, u, 1, prec);
    ok = ok && arb_is_positive(u);
    arb_sub_ui(u, R2, K - 1, prec);
    ok = ok && arb_is_positive(u);

    if (ok)
        arb_get_mag(res, t);
    else
        mag_inf(res);

    arb_clear(sl); arb_clear(A); arb_clear(lq); arb_clear(r); arb_clear(V);
    arb_clear(W); arb_clear(R2); arb_clear(R); arb_clear(logM);
    arb_clear(E1); arb_clear(E2); arb_clear(E3); arb_clear(t); arb_clear(u);
    arb_clear(c); arb_clear(r2); arb_clear(c3);
}

/* log of the error bound for the coefficients 0 <= j < n:
   B max(1, rho2^-(n-1)) */
static double
gqs_log_err_d(double s, double tau, slong n, double K, double r, double V, double rho2)
{
    double lb = gqs_log_bound_d(s, tau, rho2, K, r, V);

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
    gqs_bound(B, x, tau, rho2, K, r, V);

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
