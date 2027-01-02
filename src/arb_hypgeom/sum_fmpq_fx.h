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
   blocks, limb loops.  Included once by each. */

#ifndef ARB_HYPGEOM_SUM_FMPQ_FX_H
#define ARB_HYPGEOM_SUM_FMPQ_FX_H

#include <math.h>
#include <stdint.h>
#include "mpn_extras.h"
#include "double_extras.h"
#include "fmpq.h"

#define FX_PARAM_BITS 24
#define FX_MAX_LIMBS 20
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

/* r = floor(x 2^sh), x and r of n limbs (the value fits) */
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

/* A(k), B(k) for k < N (Aa, Ba), the blocks bst[0 .. nb] (while the
   product of max(|A|, |B|) stays below 2^d, at most rcap terms), the
   longest block rmax and the largest amplification amp of the
   coefficients kappa_j / D = prod_(l<j) A / B in a block; returns 0 at
   a zero A or B (a pole, or a terminating series) */
static int
fx_blocks(slong * Aa, slong * Ba, slong * bst, slong * nb, slong * rmax, double * amp,
    const slong * ai, const slong * aq, slong alen, const slong * bi, const slong * bq, slong blen,
    slong N, slong rcap)
{
    slong fa[4], fb[4], k, r = 0;
    ulong Mblk = 1, hi, lo;
    double PA = 1.0, PB = 1.0;

    fx_diffs(fa, ai, aq, alen);
    fx_diffs(fb, bi, bq, blen);
    *nb = 0;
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
        if (r == 0 || r >= rcap || hi != 0 || (lo >> FX_D_BITS) != 0)
        {
            bst[(*nb)++] = k;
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

        /* (PA / PB over the prefix of the block, before this factor) */
        if (PA > *amp * PB)
            *amp = PA / PB;
        PA *= (double) Ak;
        PB *= (double) Bk;
    }
    bst[*nb] = N;
    return 1;
}

#endif
