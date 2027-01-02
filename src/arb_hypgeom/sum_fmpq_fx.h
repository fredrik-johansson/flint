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
            for (i = 0; i + 1 < hi; i++)
                dst[i] = (src[i + q] >> s) | (src[i + q + 1] << (FLINT_BITS - s));
            dst[hi - 1] = src[hi - 1 + q] >> s;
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
            for (i = lo; i < hi; i++)
                dst[i] = src[i - q];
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

/* A(k), B(k) for k < N (Aa, Ba) and the groups gst[0 .. ng] of the
   rectangular splitting with m powers: while the product of max(|A|,
   |B|) stays below 2^d, at most rcap terms, not across a multiple of
   m; the longest group rmax, the largest amplification amp of the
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
        if (r == 0 || r >= rcap || hi != 0 || (lo >> FX_D_BITS) != 0 || k % m == 0)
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
