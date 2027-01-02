/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Shared parts of the fixed-point rectangular splitting of
   arb_hypgeom_sum_fmpq_arb (sum_fmpq_arb_fxrs.c) and of its version for
   complex z (acb_hypgeom/sum_fmpq_acb_fxrs.c): the parameters, the
   groups, limb loops.  Included once by each. */

#ifndef ARB_HYPGEOM_SUM_FMPQ_FX_H
#define ARB_HYPGEOM_SUM_FMPQ_FX_H

#include <math.h>
#include <stdint.h>
#include "mpn_extras.h"
#include "ulong_extras.h"
#include "double_extras.h"
#include "fmpq.h"

#define FX_PARAM_BITS 24
#define FX_D_BITS (FLINT_BITS - 7)
#define FX_RMAX 32

static double
fx_factor_max(const fmpq * p, slong N)
{
    double v0 = fabs((double) *fmpq_numref(p));
    double v1 = fabs((double) *fmpq_numref(p) + (double) *fmpq_denref(p) * (double) (N - 1));
    return FLINT_MAX(v0, v1);
}

static void
fx_diffs(slong * f, const slong * num, const slong * den, slong len)
{
    slong v[4], j, l, k;

    for (k = 0; k < 4; k++)
    {
        v[k] = 1;
        for (l = 0; l < len; l++)
            v[k] *= num[l] + den[l] * k;
    }
    for (j = 0; j < 4; j++)
    {
        f[j] = v[0];
        for (k = 0; k < 3 - j; k++)
            v[k] = v[k + 1] - v[k];
    }
}

/* 2^e as a double for |e| <= 1000 (above: infinite, below: 2^-1000, for
   upper bounds), and the exponent e of x > 0 with
   x < 2^e <= 2 x (the bits of the double, for speed) */
FLINT_FORCE_INLINE double
fx_pow2(slong e)
{
    union { double d; uint64_t u; } t;
    if (e > 1000)
        return D_INF;
    if (e < -1000)
        e = -1000;
    t.u = ((uint64_t) (1023 + e)) << 52;
    return t.d;
}

FLINT_FORCE_INLINE slong
fx_exponent(double x)
{
    union { double d; uint64_t u; } t;
    t.d = x;
    /* (normal positive x: x in [2^(E-1023), 2^(E-1022))) */
    return (slong) ((t.u >> 52) & 0x7ff) - 1022;
}

/* r = floor(x 2^sh), x and r of n limbs (the value fits; for the
   short sums, with constant n) */
FLINT_FORCE_INLINE void
fx_shift(nn_ptr r, nn_srcptr x, slong n, slong sh)
{
    slong q, s, i;

    if (sh < 0)
    {
        q = (-sh) / FLINT_BITS;
        s = (-sh) % FLINT_BITS;
        if (q >= n)
        {
            for (i = 0; i < n; i++)
                r[i] = 0;
            return;
        }
        if (s == 0)
        {
            for (i = 0; i < n - q; i++)
                r[i] = x[i + q];
        }
        else
        {
            for (i = 0; i < n - q - 1; i++)
                r[i] = (x[i + q] >> s) | (x[i + q + 1] << (FLINT_BITS - s));
            r[n - q - 1] = x[n - 1] >> s;
        }
        for (i = n - q; i < n; i++)
            r[i] = 0;
    }
    else
    {
        q = sh / FLINT_BITS;
        s = sh % FLINT_BITS;
        if (q >= n)
        {
            for (i = 0; i < n; i++)
                r[i] = 0;
            return;
        }
        if (s == 0)
        {
            for (i = n - 1; i >= q; i--)
                r[i] = x[i - q];
        }
        else
        {
            for (i = n - 1; i > q; i--)
                r[i] = (x[i - q] << s) | (x[i - q - 1] >> (FLINT_BITS - s));
            r[q] = x[0] << s;
        }
        for (i = 0; i < q; i++)
            r[i] = 0;
    }
}

/* r += c x (sub: r -= c x), modulo B^n */
FLINT_FORCE_INLINE void
fx_addmul_1(nn_ptr r, nn_srcptr x, slong n, ulong c, int sub)
{
    ulong cy = 0, hi, lo, t;
    slong i;

    if (!sub)
    {
        for (i = 0; i < n; i++)
        {
            umul_ppmm(hi, lo, x[i], c);
            lo += cy;
            hi += (lo < cy);
            t = r[i] + lo;
            hi += (t < lo);
            r[i] = t;
            cy = hi;
        }
    }
    else
    {
        for (i = 0; i < n; i++)
        {
            umul_ppmm(hi, lo, x[i], c);
            lo += cy;
            hi += (lo < cy);
            t = r[i] - lo;
            hi += (t > r[i]);
            r[i] = t;
            cy = hi;
        }
    }
}

/* the parameters: numerators and denominators ai, aq, bi, bq (below
   2^FX_PARAM_BITS, no nonpositive integer a), the factors of W = w cnum
   / cden, and A(k), B(k) below 2^d for k < N + 3; returns 0 if not */
static int
fx_params(slong * ai, slong * aq, slong * bi, slong * bq, slong * cnum, slong * cden,
    const fmpq * a, slong alen, const fmpq * b, slong blen, slong N)
{
    double amax = 1.0, bmax = 1.0;
    slong i;

    if (alen > 3 || blen > 3)
        return 0;

    *cnum = *cden = 1;
    for (i = 0; i < alen; i++)
    {
        if (COEFF_IS_MPZ(*fmpq_numref(a + i)) || COEFF_IS_MPZ(*fmpq_denref(a + i))
            || FLINT_ABS(*fmpq_numref(a + i)) >= (WORD(1) << FX_PARAM_BITS)
            || *fmpq_denref(a + i) >= (WORD(1) << FX_PARAM_BITS))
            return 0;
        /* (a polynomial: left to the other methods, exact for exact
           data) */
        if (*fmpq_denref(a + i) == 1 && *fmpq_numref(a + i) <= 0)
            return 0;
        amax *= fx_factor_max(a + i, N + 3);
        if ((double) *cden * (double) *fmpq_denref(a + i) >= ldexp(1.0, FLINT_BITS - 2))
            return 0;
        *cden *= *fmpq_denref(a + i);
        ai[i] = *fmpq_numref(a + i); aq[i] = *fmpq_denref(a + i);
    }
    for (i = 0; i < blen; i++)
    {
        if (COEFF_IS_MPZ(*fmpq_numref(b + i)) || COEFF_IS_MPZ(*fmpq_denref(b + i))
            || FLINT_ABS(*fmpq_numref(b + i)) >= (WORD(1) << FX_PARAM_BITS)
            || *fmpq_denref(b + i) >= (WORD(1) << FX_PARAM_BITS))
            return 0;
        bmax *= fx_factor_max(b + i, N + 3);
        if ((double) *cnum * (double) *fmpq_denref(b + i) >= ldexp(1.0, FLINT_BITS - 2))
            return 0;
        *cnum *= *fmpq_denref(b + i);
        bi[i] = *fmpq_numref(b + i); bq[i] = *fmpq_denref(b + i);
    }
    return (amax < ldexp(1.0, FX_D_BITS)) && (bmax < ldexp(1.0, FX_D_BITS));
}

/* Nonnegative doubles with an exponent, m 2^e (m in [1/2, 1) or 0), for
   the tail bounds u, which outgrow the doubles where the terms grow by
   more than 2^1000 before they decay (the series of J_nu(x) for x above
   700 or so); the sums are upper bounds up to parts below 2^-1000 of
   the larger, which the callers' relative margins cover */
typedef struct
{
    double m;
    slong e;
}
fx_xd;

FLINT_FORCE_INLINE fx_xd
fx_xd_set_d(double x)
{
    fx_xd r;
    int e = 0;

    r.m = (x == 0.0) ? 0.0 : frexp(x, &e);
    r.e = e;
    return r;
}

FLINT_FORCE_INLINE fx_xd
fx_xd_mul(fx_xd a, fx_xd b)
{
    fx_xd r = fx_xd_set_d(a.m * b.m);
    r.e += a.e + b.e;
    return r;
}

FLINT_FORCE_INLINE fx_xd
fx_xd_add(fx_xd a, fx_xd b)
{
    fx_xd r;
    slong d;

    if (a.m == 0.0)
        return b;
    if (b.m == 0.0)
        return a;
    if (a.e < b.e)
    {
        r = a; a = b; b = r;
    }
    d = b.e - a.e;
    r = fx_xd_set_d(a.m + ((d < -1000) ? ldexp(1.0, -1000) : ldexp(b.m, (int) d)));
    r.e += a.e;
    return r;
}

/* log2 of the upper bound of x times (1 + 1e-10), rounded down, as
   fx_exponent */
FLINT_FORCE_INLINE slong
fx_xd_exponent(fx_xd x)
{
    return fx_exponent(x.m * (1.0 + 1e-10)) + x.e;
}

/* the tail bounds at the start k0 of a group of r terms from those at
   its end: u = sum_(i<r) Q_i + Q_r u, uk = sum_(i<r) (k0 + i) Q_i + Q_r
   uk, Q_i = prod_(l<i) rho |A(k0+l)| / |B(k0+l)| (in doubles where they
   stay in range) */
static void
fx_tail_group(fx_xd * u, fx_xd * uk, const slong * Aa, const slong * Ba, slong k0, slong r, double rho)
{
    double sm = 0.0, sk = 0.0, Q = 1.0;
    fx_xd xsm, xsk, xQ;
    slong i;

    for (i = 0; i < r; i++)
    {
        sm += Q;
        sk += (double) (k0 + i) * Q;
        Q *= rho * fabs((double) Aa[k0 + i]) / fabs((double) Ba[k0 + i]);
    }

    if (Q < 1e250 && Q > 1e-250 && sk < 1e250)
    {
        xsm = fx_xd_set_d(sm);
        xsk = fx_xd_set_d(sk);
        xQ = fx_xd_set_d(Q);
    }
    else
    {
        xsm = xsk = fx_xd_set_d(0.0);
        xQ = fx_xd_set_d(1.0);
        for (i = 0; i < r; i++)
        {
            xsm = fx_xd_add(xsm, xQ);
            xsk = fx_xd_add(xsk, fx_xd_mul(fx_xd_set_d((double) (k0 + i)), xQ));
            xQ = fx_xd_mul(xQ, fx_xd_set_d(rho * fabs((double) Aa[k0 + i]) / fabs((double) Ba[k0 + i])));
        }
    }

    *u = fx_xd_add(xsm, fx_xd_mul(xQ, *u));
    *uk = fx_xd_add(xsk, fx_xd_mul(xQ, *uk));
}


/* for sums that share W = w C (C = Cnum / Cden) with other sums: the
   factor (cnum / cden) / C of this one into A(k) and B(k) as constant
   factors (as fx_fold), if each part has at most maxbits bits and the
   bounds of A(k), B(k) for k < N + 3 stay below 2^d; returns whether it
   could (1 with nothing to move) */
static int
fx_fold_to(slong * ai, slong * aq, slong * alen, slong * bi, slong * bq, slong * blen,
    ulong cnum, ulong cden, ulong Cnum, ulong Cden, slong N, slong maxbits)
{
    ulong g1 = n_gcd(cnum, Cnum), g2 = n_gcd(cden, Cden), u, v, g;
    double amax, bmax;
    slong i;

    cnum /= g1; Cnum /= g1;
    cden /= g2; Cden /= g2;
    if (FLINT_BIT_COUNT(cnum) + FLINT_BIT_COUNT(Cden) > maxbits
        || FLINT_BIT_COUNT(cden) + FLINT_BIT_COUNT(Cnum) > maxbits)
        return 0;
    u = cnum * Cden;
    v = cden * Cnum;
    g = n_gcd(u, v);
    u /= g;
    v /= g;
    if (u == 1 && v == 1)
        return 1;

    amax = (double) u;
    for (i = 0; i < *alen; i++)
        amax *= (double) FLINT_ABS(ai[i]) + (double) (N + 2) * (double) aq[i];
    bmax = (double) v;
    for (i = 0; i < *blen; i++)
        bmax *= (double) FLINT_ABS(bi[i]) + (double) (N + 2) * (double) bq[i];
    if (!(amax < ldexp(1.0, FX_D_BITS)) || !(bmax < ldexp(1.0, FX_D_BITS)))
        return 0;

    if (u != 1)
    {
        ai[*alen] = u;
        aq[*alen] = 0;
        (*alen)++;
    }
    if (v != 1)
    {
        bi[*blen] = v;
        bq[*blen] = 0;
        (*blen)++;
    }
    return 1;
}

/* the tail bounds u, uk in doubles while they stay in range (cheaper at
   low precision, where the groups are short), else as fx_xd */
typedef struct
{
    double ud, ukd;
    fx_xd u, uk;
    int ext;
}
fx_tail_struct;

FLINT_FORCE_INLINE void
fx_tail_init(fx_tail_struct * t)
{
    t->ud = t->ukd = 0.0;
    t->u = t->uk = fx_xd_set_d(0.0);
    t->ext = 0;
}

static void
fx_tail_step(fx_tail_struct * t, const slong * Aa, const slong * Ba, slong k0, slong r, double rho)
{
    if (!t->ext)
    {
        double sm = 0.0, sk = 0.0, Q = 1.0, u, uk;
        slong i;

        for (i = 0; i < r; i++)
        {
            sm += Q;
            sk += (double) (k0 + i) * Q;
            Q *= rho * fabs((double) Aa[k0 + i]) / fabs((double) Ba[k0 + i]);
        }
        u = sm + Q * t->ud;
        uk = sk + Q * t->ukd;
        if (Q < 1e250 && Q > 1e-250 && u < 1e250 && uk < 1e250)
        {
            t->ud = u;
            t->ukd = uk;
            return;
        }
        t->u = fx_xd_set_d(t->ud);
        t->uk = fx_xd_set_d(t->ukd);
        t->ext = 1;
    }
    fx_tail_group(&t->u, &t->uk, Aa, Ba, k0, r, rho);
}

FLINT_FORCE_INLINE slong
fx_tail_exponent(const fx_tail_struct * t)
{
    return t->ext ? fx_xd_exponent(t->u) : fx_exponent(t->ud * (1.0 + 1e-10));
}

/* uk as an fx_xd */
FLINT_FORCE_INLINE fx_xd
fx_tail_uk(const fx_tail_struct * t)
{
    return t->ext ? t->uk : fx_xd_set_d(t->ukd);
}

/* moves the odd parts of cnum and cden into A(k) and B(k) as constant
   factors (ai, bi of length 4, with the factors of W left powers of two,
   so that a short w gives a short W), if the bounds of A(k), B(k) for k
   < N + 3 stay below 2^d and the odd parts have at most maxbits bits
   together; returns whether it did */
FLINT_FORCE_INLINE int
fx_fold(slong * ai, slong * aq, slong * alen, slong * bi, slong * bq, slong * blen,
    slong * cnum, slong * cden, slong N, slong maxbits)
{
    ulong co = *cnum, cd = *cden;

    while (co % 2 == 0)
        co /= 2;
    while (cd % 2 == 0)
        cd /= 2;
    if ((co == 1 && cd == 1) || FLINT_BIT_COUNT(co) + FLINT_BIT_COUNT(cd) > maxbits)
        return 0;
    if (!fx_fold_to(ai, aq, alen, bi, bq, blen, *cnum, *cden, *cnum / co, *cden / cd, N, FLINT_BITS - 2))
        return 0;
    *cnum /= co;
    *cden /= cd;
    return 1;
}

/* dst = floor(src 2^sh) in dn limbs (the value fits), src of sn limbs;
   reads only the limbs of src that reach dst */
static void
fx_shift2(nn_ptr dst, slong dn, nn_srcptr src, slong sn, slong sh)
{
    slong q, s, i, lo, hi;

    if (sh <= 0)
    {
        q = (-sh) / FLINT_BITS;
        s = (-sh) % FLINT_BITS;
        /* dst[i] from src[i + q], src[i + q + 1] */
        hi = FLINT_MIN(dn, sn - q);     /* i < hi: src[i + q] exists */
        if (hi < 0)
            hi = 0;
        if (s == 0)
        {
            if (hi > 0)
                flint_mpn_copyi(dst, src + q, hi);
        }
        else if (hi > 0)
        {
            if (hi >= 8)
                mpn_rshift(dst, src + q, hi, s);
            else
            {
                for (i = 0; i + 1 < hi; i++)
                    dst[i] = (src[i + q] >> s) | (src[i + q + 1] << (FLINT_BITS - s));
                dst[hi - 1] = src[hi - 1 + q] >> s;
            }
            if (hi - 1 + q + 1 < sn)
                dst[hi - 1] |= src[hi + q] << (FLINT_BITS - s);
        }
        for (i = hi; i < dn; i++)
            dst[i] = 0;
    }
    else
    {
        q = sh / FLINT_BITS;
        s = sh % FLINT_BITS;
        /* dst[i] from src[i - q], src[i - q - 1], for q <= i < q + sn + 1 */
        lo = FLINT_MIN(q, dn);
        for (i = 0; i < lo; i++)
            dst[i] = 0;
        hi = FLINT_MIN(dn, q + sn);
        if (s == 0)
        {
            if (hi > lo)
                flint_mpn_copyi(dst + lo, src + (lo - q), hi - lo);
        }
        else if (hi - lo >= 8)
        {
            ulong cy = mpn_lshift(dst + lo, src + (lo - q), hi - lo, s);
            if (hi < dn)
            {
                dst[hi] = cy;
                hi++;
            }
        }
        else
        {
            if (lo < hi)
                dst[lo] = src[lo - q] << s;
            for (i = lo + 1; i < hi; i++)
                dst[i] = (src[i - q] << s) | (src[i - q - 1] >> (FLINT_BITS - s));
            if (hi < dn && hi > lo)
            {
                dst[hi] = src[hi - q - 1] >> (FLINT_BITS - s);
                hi++;
            }
        }
        for (i = hi; i < dn; i++)
            dst[i] = 0;
    }
}

/* the number of zero limbs at the bottom of x (n limbs) */
FLINT_FORCE_INLINE slong
fx_low_zeros(nn_srcptr x, slong n)
{
    slong z = 0;
    while (z < n && x[z] == 0)
        z++;
    return z;
}

/* the top n limbs of x y for fractions x, y of n limbs (r distinct from
   both), skipping their zero low limbs: the powers of a short W and the
   products by them stay cheap (with the error of the high products,
   or none when the whole product fits) */
FLINT_FORCE_INLINE void
fx_mulhigh_short(nn_ptr r, nn_srcptr x, nn_srcptr y, slong n)
{
    slong zx = fx_low_zeros(x, n), zy = (x == y) ? zx : fx_low_zeros(y, n);

    if (zx == n || zy == n)
        flint_mpn_zero(r, n);
    else if (x == y)
    {
        if (zx == 0)
            flint_mpn_sqrhigh_n(r, x, n);
        else
            flint_mpn_sqrhigh(r, x + zx, n - zx, n);
    }
    else if (zx == 0 && zy == 0)
        flint_mpn_mulhigh_n(r, x, y, n);
    else
        flint_mpn_mulhigh(r, x + zx, n - zx, y + zy, n - zy, n);
}

/* the same, normalised (returns the shift, 0 or 1; x, y nonzero with the
   top bits of their top limbs set) */
FLINT_FORCE_INLINE slong
fx_mulhigh_short_normalised(nn_ptr r, nn_srcptr x, nn_srcptr y, slong n)
{
    slong zx = fx_low_zeros(x, n), zy = (x == y) ? zx : fx_low_zeros(y, n);
    mp_limb_pair_t pr;

    if (x == y)
    {
        if (zx == 0)
            pr = flint_mpn_sqrhigh_n_normalised(r, x, n);
        else
            pr = flint_mpn_sqrhigh_normalised(r, x + zx, n - zx, n);
    }
    else if (zx == 0 && zy == 0)
        pr = flint_mpn_mulhigh_n_normalised(r, x, y, n);
    else
        pr = flint_mpn_mulhigh_normalised(r, x + zx, n - zx, y + zy, n - zy, n);

    return (slong) pr.m2;
}

/* q = floor(a / d) for a of n limbs (a is overwritten): from this many
   limbs as a - (a mod d) divided exactly, a remainder and a Hensel
   division being cheaper than the division with a preinverse (0.4 +
   1.9 against 3.7 ns per limb, 2.8 for mpn_divrem_1) */
#define FX_DIVEXACT_LIMBS 8

FLINT_FORCE_INLINE void
fx_div_1(nn_ptr q, nn_ptr a, slong n, ulong d)
{
    if (n >= FX_DIVEXACT_LIMBS)
    {
        ulong r = mpn_mod_1(a, n, d);
        if (r != 0)
            mpn_sub_1(a, a, n, r);
        mpn_divexact_1(q, a, n, d);
    }
    else
    {
        unsigned int norm = flint_clz(d);
        ulong dinv = n_preinvert_limb_prenorm(d << norm);
        flint_mpn_divrem_1_preinv(q, a, n, d, dinv, norm);
    }
}

/* r += c x (sub: r -= c x) modulo B^n, inline for short arrays */
FLINT_FORCE_INLINE void
fx_addmul_v(nn_ptr r, nn_srcptr x, slong n, ulong c, int sub)
{
    if (n <= 4)
        fx_addmul_1(r, x, n, c, sub);
    else if (sub)
        mpn_submul_1(r, x, n, c);
    else
        mpn_addmul_1(r, x, n, c);
}

/* r += c x 2^sh (sub: r -= ...) modulo B^rn for x of xn limbs, the
   truncated part of the shifted x dropped as by fx_shift2: for sh a
   multiple of FLINT_BITS straight from x (a window of r, the carry
   propagated), else through the scratch T of rn limbs */
FLINT_FORCE_INLINE void
fx_addmul_shifted(nn_ptr r, slong rn, nn_srcptr x, slong xn, slong sh, ulong c, int sub, nn_ptr T)
{
    slong q, len;
    ulong cy;

    if (sh % FLINT_BITS != 0)
    {
        fx_shift2(T, rn, x, xn, sh);
        fx_addmul_v(r, T, rn, c, sub);
        return;
    }

    q = sh / FLINT_BITS;
    if (q <= 0)
    {
        x += -q;
        xn += q;
    }
    else
    {
        r += q;
        rn -= q;
    }
    len = FLINT_MIN(xn, rn);
    if (len <= 0)
        return;
    if (len == rn)
    {
        fx_addmul_v(r, x, rn, c, sub);
        return;
    }
    if (sub)
    {
        cy = mpn_submul_1(r, x, len, c);
        mpn_sub_1(r + len, r + len, rn - len, cy);
    }
    else
    {
        cy = mpn_addmul_1(r, x, len, c);
        mpn_add_1(r + len, r + len, rn - len, cy);
    }
}

/* an upper bound for the fraction x of n limbs, from its top three */
FLINT_FORCE_INLINE double
fx_fraction_upper(nn_srcptr x, slong n)
{
    double v = 0.0, w = 1.0;
    slong i;

    for (i = 0; i < 3 && i < n; i++)
    {
        w = ldexp(w, -FLINT_BITS);
        v += (double) x[n - 1 - i] * w;
    }
    return (v + w) * (1.0 + 1e-15);
}

/* (units and power exponents at multiples of FLINT_BITS from this many
   limbs, with one more limb for the up to FLINT_BITS - 1 bits lost to
   the rounding of the units: the shifts of the powers and of the
   partial sums become offsets, about a third of the time of a term
   of many limbs) */
#ifndef FX_ALIGN_LIMBS
#define FX_ALIGN_LIMBS 6
#endif

/* the powers M_j 2^(E_j), j <= m, of L limbs each, as fractions of L +
   1 limbs with the exponents E_j rounded up to multiples of FLINT_BITS
   (exact: the extra limb takes the bits shifted out), into P of (L + 1)
   (m + 1) limbs */
static void
fx_align_powers(nn_ptr P, nn_srcptr Mp, slong * Ep, slong m, slong L)
{
    slong j, La = L + 1;

    for (j = 0; j <= m; j++)
    {
        slong d = ((FLINT_BITS - Ep[j] % FLINT_BITS) % FLINT_BITS + FLINT_BITS) % FLINT_BITS;

        P[j * La] = 0;
        flint_mpn_copyi(P + j * La + 1, Mp + j * L, L);
        if (d != 0)
            mpn_rshift(P + j * La, P + j * La, La, (unsigned int) d);
        Ep[j] += d;
    }
}

/* A(k), B(k) for k < N (Aa, Ba) and the groups gst[0 .. ng] of the
   rectangular splitting with m powers: while the product of max(|A|,
   |B|) stays below 2^d, at most rcap terms, not across a multiple of
   m (if m > 0); the longest group rmax, the largest amplification amp of the
   coefficients kappa_j / D = prod_(l<j) A / B in a group, and if lg is
   not NULL, approximations lg[g] of log2 d(start of group g) (for the
   magnitudes d_(k+1) = d_k rho |A(k)| / |B(k)|, d_0 = 1, with l2rho =
   log2 rho), lg[ng] that of the end; returns 0 at a zero A or B (a
   pole, or a terminating series) */
static int
fx_groups(slong * Aa, slong * Ba, slong * gst, slong * ng, slong * rmax, double * amp,
    double * lg, double l2rho, const slong * ai, const slong * aq, slong alen,
    const slong * bi, const slong * bq, slong blen, slong N, slong m, slong rcap)
{
    slong fa[4], fb[4], k, r = 0;
    ulong Mblk = 1, hi, lo;
    double PA = 1.0, PB = 1.0, L = 0.0;

    fx_diffs(fa, ai, aq, alen);
    fx_diffs(fb, bi, bq, blen);
    *ng = 0;
    *rmax = 1;
    *amp = 1.0;

    for (k = 0; k < N; k++)
    {
        ulong Ak = FLINT_ABS(fa[0]), Bk = FLINT_ABS(fb[0]), mx;

        if (Bk == 0 || Ak == 0)
            return 0;

        Aa[k] = fa[0];
        Ba[k] = fb[0];
        fa[0] += fa[1]; fa[1] += fa[2]; fa[2] += fa[3];
        fb[0] += fb[1]; fb[1] += fb[2]; fb[2] += fb[3];

        mx = FLINT_MAX(Ak, Bk);
        umul_ppmm(hi, lo, Mblk, mx);
        if (r == 0 || r >= rcap || hi != 0 || (lo >> FX_D_BITS) != 0 || (m > 0 && k % m == 0))
        {
            if (lg != NULL && *ng > 0)
            {
                L += (double) r * l2rho + log2(PA / PB);
                lg[*ng] = L;
            }
            else if (lg != NULL)
                lg[0] = 0.0;
            gst[(*ng)++] = k;
            Mblk = mx;
            PA = PB = 1.0;
            r = 1;
        }
        else
        {
            Mblk = lo;
            r++;
        }
        *rmax = FLINT_MAX(*rmax, r);

        if (PA > *amp * PB)
            *amp = PA / PB;
        PA *= (double) Ak;
        PB *= (double) Bk;
    }
    if (lg != NULL)
        lg[*ng] = L + (double) r * l2rho + log2(PA / PB);
    gst[*ng] = N;
    return 1;
}

#endif
