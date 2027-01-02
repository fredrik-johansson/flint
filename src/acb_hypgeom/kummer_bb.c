/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/*
    The bit-burst algorithm for a solution G of the confluent equation

        z G'' + (b - c z) G' - a c G = 0

    (G(z) = w(c z) for a solution w of Kummer's equation with parameters
    a, b): from G and G' at a point z_0 of few bits close to z, Taylor
    steps z_j -> z_(j+1) to the truncations of z to twice as many bits.
    The Taylor coefficients g_n of G at z_j satisfy

        z_j (n+2)(n+1) g_(n+2) = -(n+1)(n + b - c z_j) g_(n+1) + c (n + a) g_n,

    and the terms y_n = g_n h^n, h = z_(j+1) - z_j, are summed by binary
    splitting (bb_taylor.c), with the recurrence multiplied by conj(z_j)
    for a real denominator.  For n >= N,
    |y_(n+2)| <= alpha |h| |y_(n+1)| + beta |h|^2 |y_n| with
    alpha = max((N + B) / (N + 2), 1) / |z_j|, B = |b - c z_j|, and
    beta = |c| max(1, (N + |a|) / (N + 1)) / (|z_j| (N + 2)), so that
    |y_(N+k)| <= C t^k for t >= q |h|, q^2 = alpha q + beta, and
    C = max(|y_N|, |y_(N+1)| / t).

    The path stays in the half plane of z (the truncations are toward
    zero in both coordinates), away from a cut on the negative real axis
    if the starting point is (see _acb_hypgeom_bb_start).
*/

typedef struct
{
    acb_t hz;      /* h conj(z_j) */
    acb_t Wh;      /* (b - c z_j) h conj(z_j) */
    acb_t ch2z;    /* c h^2 conj(z_j) */
    acb_t ach2z;   /* a c h^2 conj(z_j) */
    arb_t zz;      /* |z_j|^2 */
}
kbb_param;

static void
kbb_leaf(acb_ptr c, arb_t den, slong n, const void * param)
{
    const kbb_param * P = param;

    /* c0 = -(n+1)(n hz + Wh) */
    acb_mul_ui(c, P->hz, n, ARF_PREC_EXACT);
    acb_add(c, c, P->Wh, ARF_PREC_EXACT);
    acb_mul_ui(c, c, n + 1, ARF_PREC_EXACT);
    acb_neg(c, c);
    /* c1 = n ch2z + ach2z */
    acb_mul_ui(c + 1, P->ch2z, n, ARF_PREC_EXACT);
    acb_add(c + 1, c + 1, P->ach2z, ARF_PREC_EXACT);
    arb_mul_ui(den, P->zz, (n + 2) * (n + 1), ARF_PREC_EXACT);
}

static double
kbb_abs_d(const acb_t x)
{
    return hypot(arf_get_d(arb_midref(acb_realref(x)), ARF_RND_UP),
                 arf_get_d(arb_midref(acb_imagref(x)), ARF_RND_UP));
}

/* log2 |x| (upper; -1e300 for 0) */
static double
kbb_log2(const acb_t x)
{
    mag_t m;
    double r;
    mag_init(m);
    acb_get_mag(m, x);
    r = mag_is_zero(m) ? -1e300 : mag_get_d_log2_approx(m);
    mag_clear(m);
    return r;
}

static double
kbb_logadd(double a, double b)
{
    if (a < b)
    {
        double t = a; a = b; b = t;
    }
    if (b < -1e299)
        return a;
    return a + log2(1.0 + exp2(b - a));
}

/* the number of terms for 2^-wp relative to the amplitude, where
   |y_0| <= A and |y_1| <= A 2^l1, from the majorant recurrence in
   logarithms; 0 if it does not get there */
static slong
kbb_terms(double lh, double lz, double B, double ac, double lc,
    double l1, slong wp)
{
    double la, lb, m0, m1, t;
    slong n;

    m0 = 0.0;
    m1 = l1;
    /* (at most 8 wp + 10000 terms: beyond, the step is far too long for
       the size of the coefficients, see _acb_hypgeom_bb_start) */
    for (n = 0; n < 8 * wp + 10000; n++)
    {
        la = lh - lz + log2((B + n) / (n + 2.0));
        lb = 2.0 * lh - lz + lc + log2((ac + n) / ((n + 2.0) * (n + 1.0)));
        t = kbb_logadd(la + m1, lb + m0);
        m0 = m1;
        m1 = t;
        if (n > 4 && la < -1.0 && lb < -2.0 && fmax(m0, m1) < -wp - 10)
            return n + 2;
    }
    return 0;
}

slong
_acb_hypgeom_bb_start(acb_t z0, const acb_t z, int cut, double pscale)
{
    double zn;
    slong r, ez, rb;

    if (!acb_is_exact(z) || acb_is_zero(z))
        return 0;

    zn = kbb_abs_d(z);
    if (!(zn > 1e-30 && zn < 1e300))
        return 0;
    ez = (slong) floor(log2(zn));

    /* 32 bits after the leading one, or after the binary point for
       |z| >= 1; and for coefficients of size pscale large against |z|,
       32 bits below |z| / pscale: the terms of the first step decrease
       like (|h| pscale / |z|)^n (with nu = 2^100 and |z| = 1000, 32 bits
       left 2^58 terms) */
    /* (8 bits instead of 32 for large parameters, pscale >= 3 10^5,
       where the start values cost more with the bits of z_0 than the
       extra step of the bit-burst algorithm: J_nu, nu ~ 1.44 10^6, at
       z ~ nu - 2 nu^(1/3) of full precision, 60000 bits, 9.2 -> 5.6 s,
       10^5 bits 25 -> 15 s; Y at z ~ 0.81 nu 16 -> 11 s; for small
       parameters the start costs little, and the extra step 10 to 20
       percent) */
    rb = (pscale >= 3e5) ? 8 : 32;
    r = FLINT_MAX(rb, rb - ez);
    if (pscale > 0.0)
        r = FLINT_MAX(r, rb + (slong) ceil(log2(pscale / zn + 2.0)));

    /* (away from the cut on the negative real axis) */
    if (cut && arf_sgn(arb_midref(acb_realref(z))) < 0
        && arf_cmpabs_2exp_si(arb_midref(acb_imagref(z)), -r + 4) < 0)
        return 0;

    _acb_hypgeom_bb_trunc(z0, z, r);
    if (acb_is_zero(z0) || acb_equal(z0, z))
        return 0;

    return r;
}

/* the tail bounds E0 >= sum_(n>=N) |y_n|, E1 >= sum_(n>=N) n |y_n| from
   |y_(N+1)| <= mN1, |y_N| <= mN (the parameters W, a may be balls: the
   bounds hold for all values in them); returns 0 if t >= 1/2 */
static int
kbb_tail_bound(mag_t E0, mag_t E1, const mag_t mN1, const mag_t mN, slong N, const acb_t h,
    const acb_t zj, const acb_t W, const acb_t a, const acb_t c)
{
    arb_t al, be, q, tt, C, v, e0, e1;
    int ok = 0;

    arb_init(al); arb_init(be); arb_init(q); arb_init(tt); arb_init(C);
    arb_init(v); arb_init(e0); arb_init(e1);

    /* alpha = max((N + B) / (N + 2), 1) / |z_j| */
    acb_abs(al, W, 30);
    arb_add_ui(al, al, N, 30);
    arb_div_ui(al, al, N + 2, 30);
    arb_one(v);
    arb_max(al, al, v, 30);
    acb_abs(v, zj, 30);
    arb_div(al, al, v, 30);
    /* beta = |c| max(1, (N + |a|) / (N + 1)) / (|z_j| (N + 2)) */
    acb_abs(be, a, 30);
    arb_add_ui(be, be, N, 30);
    arb_div_ui(be, be, N + 1, 30);
    arb_one(q);
    arb_max(be, be, q, 30);
    acb_abs(q, c, 30);
    arb_mul(be, be, q, 30);
    arb_mul_ui(q, v, N + 2, 30);
    arb_div(be, be, q, 30);
    /* q = (alpha + sqrt(alpha^2 + 4 beta)) / 2, t = q |h| */
    arb_sqr(q, al, 30);
    arb_addmul_ui(q, be, 4, 30);
    arb_sqrt(q, q, 30);
    arb_add(q, q, al, 30);
    arb_mul_2exp_si(q, q, -1);
    acb_abs(v, h, 30);
    arb_mul(tt, q, v, 30);
    arb_get_ubound_arf(arb_midref(tt), tt, 30);
    mag_zero(arb_radref(tt));

    if (arf_cmp_2exp_si(arb_midref(tt), -1) < 0)
    {
        /* C = max(|y_N|, |y_(N+1)| / t) */
        arf_set_mag(arb_midref(C), mN);
        arf_set_mag(arb_midref(v), mN1);
        mag_zero(arb_radref(v));
        arb_div(v, v, tt, 30);
        arb_max(C, C, v, 30);
        /* e0 = C / (1 - t), e1 = C (N / (1 - t) + t / (1 - t)^2) */
        arb_sub_ui(v, tt, 1, 30);
        arb_neg(v, v);
        arb_div(e0, C, v, 30);
        arb_mul_ui(e1, e0, N, 30);
        arb_sqr(q, v, 30);
        arb_div(q, tt, q, 30);
        arb_addmul(e1, C, q, 30);

        arb_get_mag(E0, e0);
        arb_get_mag(E1, e1);
        ok = 1;
    }

    arb_clear(al); arb_clear(be); arb_clear(q); arb_clear(tt); arb_clear(C);
    arb_clear(v); arb_clear(e0); arb_clear(e1);
    return ok;
}

/* adds the tail bounds to S0 and S1, from X = (y_(N+1), y_N); returns 0
   if t >= 1/2 */
static int
kbb_tail(acb_t S0, acb_t S1, acb_srcptr X, slong N, const acb_t h,
    const acb_t zj, const acb_t W, const acb_t a, const acb_t c)
{
    mag_t m0, m1, e0, e1;
    int ok;
    mag_init(m0); mag_init(m1); mag_init(e0); mag_init(e1);
    acb_get_mag(m1, X + 0);
    acb_get_mag(m0, X + 1);
    ok = kbb_tail_bound(e0, e1, m1, m0, N, h, zj, W, a, c);
    if (ok)
    {
        acb_add_error_mag(S0, e0);
        acb_add_error_mag(S1, e1);
    }
    mag_clear(m0); mag_clear(m1); mag_clear(e0); mag_clear(e1);
    return ok;
}

/*
    With the parameters a / d and b / d for exact a, b and an integer
    d >= 1 (rational parameters, such as those of the Bessel functions of
    order 1/3): the recurrence multiplied by d,

        d z_j (n+2)(n+1) g_(n+2) = -(n+1)(d n + b - d c z_j) g_(n+1) + c (d n + a) g_n,

    has the same exact coefficients of few bits; the bounds of the tail
    take a / d and b / d - c z_j as balls.
*/
int
_acb_hypgeom_kummer_bb_q(acb_t G, acb_t G1, const acb_t a, const acb_t b, ulong d,
    const acb_t c, const acb_t zstart, slong r, const acb_t z, slong wp)
{
    acb_t z0, z1, h, t, W, Wd, ad, S0, S1;
    acb_ptr X;
    kbb_param P;
    _acb_hypgeom_bbt_rec R;
    double ac, lc;
    slong N;
    int ok = 1;

    if (!acb_is_exact(a) || !acb_is_exact(b) || !acb_is_exact(c)
        || !acb_is_exact(z) || !acb_is_exact(zstart) || acb_is_zero(c) || d == 0)
        return 0;

    acb_init(z0); acb_init(z1); acb_init(h); acb_init(t); acb_init(W);
    acb_init(Wd); acb_init(ad);
    acb_init(S0); acb_init(S1);
    X = _acb_vec_init(2);
    acb_init(P.hz); acb_init(P.Wh); acb_init(P.ch2z); acb_init(P.ach2z);
    arb_init(P.zz);
    R.d = 2;
    R.leaf = kbb_leaf;
    R.param = &P;

    /* a / d as a ball for the bounds */
    acb_div_ui(ad, a, d, 64);
    ac = kbb_abs_d(ad);
    lc = log2(kbb_abs_d(c));

    acb_set(z0, zstart);

    while (ok && !acb_equal(z0, z))
    {
        double l1, lA;

        r = 2 * r;
        _acb_hypgeom_bb_trunc(z1, z, r);
        acb_sub(h, z1, z0, ARF_PREC_EXACT);
        if (acb_is_zero(h))
            continue;

        ok = 0;

        /* the parameters of the recurrence (times d): Wd = b - d c z_j,
           W = Wd / d for the bounds */
        acb_mul(Wd, c, z0, ARF_PREC_EXACT);
        acb_mul_ui(Wd, Wd, d, ARF_PREC_EXACT);
        acb_sub(Wd, b, Wd, ARF_PREC_EXACT);
        if (d == 1)
            acb_set(W, Wd);
        else
            acb_div_ui(W, Wd, d, 64);
        acb_conj(t, z0);
        acb_mul(P.hz, h, t, ARF_PREC_EXACT);
        acb_mul(P.Wh, Wd, P.hz, ARF_PREC_EXACT);
        acb_mul(P.ch2z, P.hz, h, ARF_PREC_EXACT);
        acb_mul(P.ch2z, P.ch2z, c, ARF_PREC_EXACT);
        acb_mul(P.ach2z, P.ch2z, a, ARF_PREC_EXACT);
        acb_mul_ui(P.ch2z, P.ch2z, d, ARF_PREC_EXACT);
        acb_mul_ui(P.hz, P.hz, d, ARF_PREC_EXACT);
        arb_sqr(P.zz, acb_realref(z0), ARF_PREC_EXACT);
        arb_addmul(P.zz, acb_imagref(z0), acb_imagref(z0), ARF_PREC_EXACT);
        arb_mul_ui(P.zz, P.zz, d, ARF_PREC_EXACT);

        /* y_0 = G, y_1 = h G'; relative to the amplitude
           A = max(|G|, |G'| / |c|), |y_1| <= A |c| |h| */
        lA = fmax(kbb_log2(G), kbb_log2(G1) - lc);
        if (!(lA > -1e299 && lA < 1e299))
            break;
        l1 = kbb_log2(h) + lc;
        N = kbb_terms(kbb_log2(h), log2(kbb_abs_d(z0)), kbb_abs_d(W), ac, lc, l1, wp);
        if (N == 0)
            break;

        acb_mul(X + 0, G1, h, wp);
        acb_set(X + 1, G);
        _acb_hypgeom_bbt_sum(X, S0, S1, &R, N, wp);

        if (!kbb_tail(S0, S1, X, N, h, z0, W, ad, c))
            break;

        /* G(z_(j+1)) = S0, G'(z_(j+1)) = S1 / h */
        acb_swap(G, S0);
        acb_div(G1, S1, h, wp);
        acb_swap(z0, z1);

        ok = acb_is_finite(G) && acb_is_finite(G1);
    }

    acb_clear(z0); acb_clear(z1); acb_clear(h); acb_clear(t); acb_clear(W);
    acb_clear(Wd); acb_clear(ad);
    acb_clear(S0); acb_clear(S1);
    _acb_vec_clear(X, 2);
    acb_clear(P.hz); acb_clear(P.Wh); acb_clear(P.ch2z); acb_clear(P.ach2z);
    arb_clear(P.zz);
    return ok;
}

int
_acb_hypgeom_kummer_bb(acb_t G, acb_t G1, const acb_t a, const acb_t b,
    const acb_t c, const acb_t zstart, slong r, const acb_t z, slong wp)
{
    return _acb_hypgeom_kummer_bb_q(G, G1, a, b, 1, c, zstart, r, z, wp);
}

/*
    The same with a = a_0 + a_1 e, b = b_0 + b_1 e as series in e,
    truncated at e^m: the coefficients of the recurrence are linear in e,
    and the Taylor steps are binary splitting over polynomials in e
    (_acb_hypgeom_bbt_sum_jet).  The tails are bounded in the norm
    |f| = sum_(k<m) |f_k|, which is submultiplicative on series truncated
    at e^m: |y_(n+2)| <= (|c_0(n)| |y_(n+1)| + |c_1(n)| |y_n|) / den(n),
    with |c_0(n)|, |c_1(n)| those of the values with the balls
    a_0 +- |a_1| and b_0 +- |b_1| for a and b, so that the bound of the
    values with these balls and |y_N|, |y_(N+1)| in the norm bounds the
    norm of the tail, and with it each of its coefficients.
*/

typedef struct
{
    slong m;
    acb_t hz;      /* h conj(z_j) */
    acb_t Wh0;     /* (b_0 - c z_j) h conj(z_j) */
    acb_t Wh1;     /* b_1 h conj(z_j) */
    acb_t ch2z;    /* c h^2 conj(z_j) */
    acb_t ach0;    /* a_0 c h^2 conj(z_j) */
    acb_t ach1;    /* a_1 c h^2 conj(z_j) */
    arb_t zz;      /* |z_j|^2 */
}
kbbj_param;

static void
kbbj_leaf(acb_ptr c, acb_ptr den, slong n, const void * param)
{
    const kbbj_param * P = param;
    slong m = P->m;

    _acb_vec_zero(c, 2 * m);
    /* c0 = -(n+1)(n hz + Wh0 + Wh1 e) */
    acb_mul_ui(c, P->hz, n, ARF_PREC_EXACT);
    acb_add(c, c, P->Wh0, ARF_PREC_EXACT);
    acb_mul_ui(c, c, n + 1, ARF_PREC_EXACT);
    acb_neg(c, c);
    /* c1 = n ch2z + ach0 + ach1 e */
    acb_mul_ui(c + m, P->ch2z, n, ARF_PREC_EXACT);
    acb_add(c + m, c + m, P->ach0, ARF_PREC_EXACT);
    if (m > 1)
    {
        acb_mul_ui(c + 1, P->Wh1, n + 1, ARF_PREC_EXACT);
        acb_neg(c + 1, c + 1);
        acb_set(c + m + 1, P->ach1);
    }
    _acb_vec_zero(den, m);
    arb_mul_ui(acb_realref(den), P->zz, (n + 2) * (n + 1), ARF_PREC_EXACT);
}

/* sum_(k<m) |f_k| (upper) */
static void
kbbj_norm(mag_t res, acb_srcptr f, slong m)
{
    mag_t t;
    slong k;
    mag_init(t);
    mag_zero(res);
    for (k = 0; k < m; k++)
    {
        acb_get_mag(t, f + k);
        mag_add(res, res, t);
    }
    mag_clear(t);
}

static double
kbbj_log2_norm(acb_srcptr f, slong m)
{
    mag_t t;
    double r;
    mag_init(t);
    kbbj_norm(t, f, m);
    r = mag_is_zero(t) ? -1e300 : mag_get_d_log2_approx(t);
    mag_clear(t);
    return r;
}

int
_acb_hypgeom_kummer_bb_jet(acb_ptr G, acb_ptr G1, acb_srcptr a, acb_srcptr b,
    const acb_t c, const acb_t zstart, slong r, const acb_t z, slong m, slong wp)
{
    acb_t z0, z1, h, t, W, Ww, aw;
    acb_ptr X, S0, S1;
    mag_t mN, mN1, e0, e1, am;
    kbbj_param P;
    _acb_hypgeom_bbt_rec_jet R;
    double ac, lc;
    slong N, k;
    int ok = 1;

    if (m < 1 || !acb_is_exact(a) || !acb_is_exact(a + 1) || !acb_is_exact(b)
        || !acb_is_exact(b + 1) || !acb_is_exact(c)
        || !acb_is_exact(z) || !acb_is_exact(zstart) || acb_is_zero(c))
        return 0;

    acb_init(z0); acb_init(z1); acb_init(h); acb_init(t); acb_init(W);
    acb_init(Ww); acb_init(aw);
    X = _acb_vec_init(2 * m);
    S0 = _acb_vec_init(m);
    S1 = _acb_vec_init(m);
    mag_init(mN); mag_init(mN1); mag_init(e0); mag_init(e1); mag_init(am);
    P.m = m;
    acb_init(P.hz); acb_init(P.Wh0); acb_init(P.Wh1); acb_init(P.ch2z);
    acb_init(P.ach0); acb_init(P.ach1);
    arb_init(P.zz);
    R.d = 2;
    R.m = m;
    R.leaf = kbbj_leaf;
    R.param = &P;

    /* a as the ball a_0 +- |a_1| (for the tails and the number of terms) */
    acb_set(aw, a);
    acb_get_mag(am, a + 1);
    acb_add_error_mag(aw, am);
    ac = kbb_abs_d(a) + kbb_abs_d(a + 1);
    lc = log2(kbb_abs_d(c));

    acb_set(z0, zstart);

    while (ok && !acb_equal(z0, z))
    {
        double l1, lA;

        r = 2 * r;
        _acb_hypgeom_bb_trunc(z1, z, r);
        acb_sub(h, z1, z0, ARF_PREC_EXACT);
        if (acb_is_zero(h))
            continue;

        ok = 0;

        /* the parameters of the recurrence */
        acb_mul(W, c, z0, ARF_PREC_EXACT);
        acb_sub(W, b, W, ARF_PREC_EXACT);
        acb_conj(t, z0);
        acb_mul(P.hz, h, t, ARF_PREC_EXACT);
        acb_mul(P.Wh0, W, P.hz, ARF_PREC_EXACT);
        acb_mul(P.Wh1, b + 1, P.hz, ARF_PREC_EXACT);
        acb_mul(P.ch2z, P.hz, h, ARF_PREC_EXACT);
        acb_mul(P.ch2z, P.ch2z, c, ARF_PREC_EXACT);
        acb_mul(P.ach0, P.ch2z, a, ARF_PREC_EXACT);
        acb_mul(P.ach1, P.ch2z, a + 1, ARF_PREC_EXACT);
        arb_sqr(P.zz, acb_realref(z0), ARF_PREC_EXACT);
        arb_addmul(P.zz, acb_imagref(z0), acb_imagref(z0), ARF_PREC_EXACT);
        acb_set(Ww, W);
        acb_get_mag(am, b + 1);
        acb_add_error_mag(Ww, am);

        /* y_0 = G, y_1 = h G' (in the norm, relative to the amplitude) */
        lA = fmax(kbbj_log2_norm(G, m), kbbj_log2_norm(G1, m) - lc);
        if (!(lA > -1e299 && lA < 1e299))
            break;
        l1 = kbb_log2(h) + lc;
        N = kbb_terms(kbb_log2(h), log2(kbb_abs_d(z0)), kbb_abs_d(W) + kbb_abs_d(b + 1),
            ac, lc, l1, wp);
        if (N == 0)
            break;

        _acb_vec_scalar_mul(X, G1, m, h, wp);
        _acb_vec_set(X + m, G, m);
        _acb_hypgeom_bbt_sum_jet(X, S0, S1, &R, N, wp);

        kbbj_norm(mN1, X, m);
        kbbj_norm(mN, X + m, m);
        if (!kbb_tail_bound(e0, e1, mN1, mN, N, h, z0, Ww, aw, c))
            break;
        for (k = 0; k < m; k++)
        {
            acb_add_error_mag(S0 + k, e0);
            acb_add_error_mag(S1 + k, e1);
        }

        /* G(z_(j+1)) = S0, G'(z_(j+1)) = S1 / h */
        _acb_vec_swap(G, S0, m);
        _acb_vec_scalar_div(G1, S1, m, h, wp);
        acb_swap(z0, z1);

        ok = _acb_vec_is_finite(G, m) && _acb_vec_is_finite(G1, m);
    }

    acb_clear(z0); acb_clear(z1); acb_clear(h); acb_clear(t); acb_clear(W);
    acb_clear(Ww); acb_clear(aw);
    _acb_vec_clear(X, 2 * m);
    _acb_vec_clear(S0, m);
    _acb_vec_clear(S1, m);
    mag_clear(mN); mag_clear(mN1); mag_clear(e0); mag_clear(e1); mag_clear(am);
    acb_clear(P.hz); acb_clear(P.Wh0); acb_clear(P.Wh1); acb_clear(P.ch2z);
    acb_clear(P.ach0); acb_clear(P.ach1);
    arb_clear(P.zz);
    return ok;
}

/* M(a, b, z) (regularized: divided by Gamma(b)) and U(a, b, z) for exact
   a, b of few bits and exact z of many bits by the bit-burst algorithm:
   the function and its derivative, M' = (a / b) M(a + 1, b + 1, z) and
   U' = -a U(a + 1, b + 1, z), at the starting point by the other methods,
   then the Taylor steps for Kummer's equation (c = 1). */
static int
_acb_hypgeom_mu_bb(acb_t res, const acb_t a, const acb_t b, const acb_t z,
    int regularized, int is_u, slong prec)
{
    acb_t z0, G, G1, a1, b1, c;
    slong wp, r;
    int ok = 0;

    if (!acb_is_exact(a) || !acb_is_exact(b) || !acb_is_exact(z))
        return 0;

    acb_init(z0);
    r = _acb_hypgeom_bb_start(z0, z, is_u, kbb_abs_d(a) + kbb_abs_d(b));
    if (r == 0)
    {
        acb_clear(z0);
        return 0;
    }

    acb_init(G); acb_init(G1); acb_init(a1); acb_init(b1); acb_init(c);
    wp = prec + 30;

    acb_add_ui(a1, a, 1, wp);
    acb_add_ui(b1, b, 1, wp);

    if (is_u)
    {
        acb_hypgeom_u(G, a, b, z0, wp);
        acb_hypgeom_u(G1, a1, b1, z0, wp);
        acb_mul(G1, G1, a, wp);
        acb_neg(G1, G1);
    }
    else
    {
        /* M_reg' = a M_reg(a + 1, b + 1) */
        acb_hypgeom_m(G, a, b, z0, 1, wp);
        acb_hypgeom_m(G1, a1, b1, z0, 1, wp);
        acb_mul(G1, G1, a, wp);
    }

    acb_one(c);

    if (acb_is_finite(G) && acb_is_finite(G1)
        && _acb_hypgeom_kummer_bb(G, G1, a, b, c, z0, r, z, wp))
    {
        if (!is_u && !regularized)
        {
            acb_gamma(c, b, wp);
            acb_mul(G, G, c, wp);
        }

        ok = (acb_rel_accuracy_bits(G) >= prec - 10);
        if (ok)
            acb_set_round(res, G, prec);
    }

    acb_clear(z0); acb_clear(G); acb_clear(G1); acb_clear(a1); acb_clear(b1);
    acb_clear(c);
    return ok;
}

int
_acb_hypgeom_m_bb(acb_t res, const acb_t a, const acb_t b, const acb_t z,
    int regularized, slong prec)
{
    return _acb_hypgeom_mu_bb(res, a, b, z, regularized, 0, prec);
}

int
_acb_hypgeom_u_bb(acb_t res, const acb_t a, const acb_t b, const acb_t z, slong prec)
{
    return _acb_hypgeom_mu_bb(res, a, b, z, 0, 1, prec);
}

/* whether x is an integer <= 0 */
static int
_mu_bb_nonpos_int(const acb_t x)
{
    return acb_is_int(x) && arb_is_nonpositive(acb_realref(x));
}

/* Whether the bit-burst algorithm is the method for M or U: from 50000
   bits, for an exact z of many bits and exact a, b of few bits and of
   moderate size, where the series costs many terms with cancellation
   and the asymptotic expansion does not converge.  (Measured for
   a = 5/4, b = 7/2: at 10^5 bits, about 0.7 to 1.5 s against 0.4 s for
   |z| ~ 10, 2 to 8 s for |z| ~ 2^11 to 2^17 and 0.5 to 1 s for |z| ~ 2^19;
   at 332193 bits 4.6 s against 17 s for |z| ~ 700 and 8 s against 85 s
   for |z| ~ 45000.)  Not for the polynomial cases. */
int
_acb_hypgeom_mu_bb_preferred(const acb_t a, const acb_t b, const acb_t z, int is_u, slong prec)
{
    double zn, an, bn, lo, hi;
    acb_t t;
    int ok;

    if (prec < 50000 || !acb_is_exact(a) || !acb_is_exact(b) || !acb_is_exact(z))
        return 0;
    if (acb_bits(a) > prec / 256 || acb_bits(b) > prec / 256 || acb_bits(z) < 256)
        return 0;

    zn = kbb_abs_d(z);
    an = kbb_abs_d(a);
    bn = kbb_abs_d(b);
    lo = 1e8 / (double) prec;
    hi = 4.0 * (double) prec;
    if (!(zn >= lo && zn <= hi && an <= zn && bn <= zn && an <= prec / 64.0 && bn <= prec / 64.0))
        return 0;

    acb_init(t);
    if (is_u)
    {
        acb_sub(t, a, b, 64);
        acb_add_ui(t, t, 1, 64);
        ok = !_mu_bb_nonpos_int(a) && !_mu_bb_nonpos_int(t);
    }
    else
    {
        acb_sub(t, b, a, 64);
        ok = !_mu_bb_nonpos_int(a) && !_mu_bb_nonpos_int(t) && !_mu_bb_nonpos_int(b);
    }
    acb_clear(t);
    return ok;
}
