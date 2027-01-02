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
#include "mpn_extras.h"
#include "double_extras.h"
#include "fmpq.h"
#include "arb.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

/*
    The sum S = sum_(k<N) t_k, t_0 = 1, t_(k+1) = t_k w A(k) / B(k), of
    arb_hypgeom_sum_fmpq_arb by rectangular splitting in fixed point, for
    small rational parameters and a real w at modest precision.

    A(k) = prod (alpha_l + delta_l k), B(k) = prod (beta_l + gamma_l k)
    for a_l = alpha_l / delta_l, b_l = beta_l / gamma_l (integers of one
    word, by exact finite differences) and W = w prod gamma_l / prod
    delta_l, whose midpoint is rounded to n limbs: +-Wm 2^eW, Wm in [1/2,
    1) (the rest of W and its radius R enter as a perturbation, below).

    The terms are split into blocks of r <= 32 terms from k_i while the
    product of max(|A|, |B|) over the block stays below 2^d (d =
    FLINT_BITS - 7), and the sum is taken by Horner's rule over the
    blocks from the last one,

        s_i = (sum_(j<r) kappa_j W^j + PA W^r s_(i+1)) / D,
        kappa_j = A(k_i) ... A(k_i+j-1) B(k_i+j) ... B(k_i+r-1),
        PA = A(k_i) ... A(k_i+r-1),  D = B(k_i) ... B(k_i+r-1),

    so that s_i = sum_(k >= k_i) t_k / t_(k_i) and S = s_0: per term a
    shift of a power Wm^j (computed once, with a guard limb) and its
    multiplication by the word kappa_j into an accumulator, per block one
    high product by Wm^r, one multiplication by a word and one division
    by a word.  Each s_i is a fixed-point number of n fraction limbs with
    its own unit 2^(sigma_i) above the bound u_i = sum_(k >= k_i) d_k /
    d_(k_i) of s_i (computed along, in double precision), from magnitudes
    d_k >= |t_k| for rho >= |W| + R (so that the units follow the tails:
    no growth of the errors of small terms as in the forward
    recurrence).

    Errors, in ulps of s_i: each shifted power falls short by at most 1
    (the error of the power itself, 2j + 2 units of its guard limb, is
    below 2^(j - 65) D ulps, and all of them together below one ulp after
    the division), the high product by Wm^r by 2, its shift by 1, the
    division by 1, and the error of s_(i+1) enters with its factor; these
    are bounded block by block in double precision (rounded up by a
    final factor).  The perturbation of the sum by R is at most R times
    sum_(k >= 1) k d_k / rho, by the recurrence of u_i with the weights k.
    Returns 0 if some parameter, A(k) or B(k) is too large or zero, or
    the magnitudes leave the range of the representation (the caller
    uses the other methods then).
*/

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

/* the blocks from the last one; returns 0 on failure */
FLINT_FORCE_INLINE int
fx_rs_main(nn_ptr s, double * err, slong * sigma0, double * u0, slong xn, slong n, nn_srcptr Pw,
    const double * wmr, slong eW, int Wneg, double rho, const slong * Aa, const slong * Ba,
    const slong * bst, slong nb)
{
    ulong acc[FX_MAX_LIMBS + 2], T[FX_MAX_LIMBS + 2], H[FX_MAX_LIMBS + 2];
    slong PAj[FX_RMAX + 1], SBj[FX_RMAX + 1];
    slong i, j, r, k0, sg = 0, sgprev = 0, sgn1 = 0;
    double e1 = 0.0, u = 0.0, uk = 0.0;
    int have_next = 0;

    for (i = nb - 1; i >= 0; i--)
    {
        double enum_ = 0.0;
        slong PA, D, sD;
        ulong Dabs;

        k0 = bst[i];
        r = bst[i + 1] - k0;

        /* u_i = sum_(j<r) Q_j + Q_r u_(i+1), Q_j = prod_(l<j) rho |A| / |B|,
           and the unit 2^sigma_i > 2 u_i */
        {
            double sm = 0.0, sk = 0.0, Q = 1.0;
            slong e;
            for (j = 0; j < r; j++)
            {
                sm += Q;
                sk += (double) (k0 + j) * Q;
                Q *= rho * fabs((double) Aa[k0 + j]) / fabs((double) Ba[k0 + j]);
            }
            u = sm + Q * u;
            uk = sk + Q * uk;
            if (!(u < 1e290))
                return 0;
            /* (u >= 1, a normal double) */
            e = fx_exponent(u * (1.0 + 1e-10));
            sgprev = sg;
            sg = e + 1;
            if (sg > n * FLINT_BITS - 2)
                return 0;
        }

        PAj[0] = 1;
        for (j = 0; j < r; j++)
            PAj[j + 1] = PAj[j] * Aa[k0 + j];
        SBj[r] = 1;
        for (j = r - 1; j >= 0; j--)
            SBj[j] = SBj[j + 1] * Ba[k0 + j];
        D = SBj[0];
        sD = (D < 0) ? -1 : 1;
        Dabs = FLINT_ABS(D);
        PA = PAj[r] * sD;

        for (j = 0; j < xn; j++)
            acc[j] = 0;

        /* j = 0: kappa_0 = |D|, the power 1 = 2^(n FLINT_BITS - sigma_i) ulps */
        {
            slong pos = n * FLINT_BITS - sg;
            if (pos < 0 || pos >= xn * FLINT_BITS)
                return 0;
            for (j = 0; j < xn; j++)
                T[j] = 0;
            T[pos / FLINT_BITS] = UWORD(1) << (pos % FLINT_BITS);
            fx_addmul_1(acc, T, xn, Dabs, 0);
        }

        for (j = 1; j < r; j++)
        {
            slong kap = PAj[j] * SBj[j] * sD;
            ulong kabs = FLINT_ABS(kap);
            int neg = (kap < 0) ^ (Wneg & (int) (j & 1));

            fx_shift(T, Pw + j * xn, xn, j * eW - sg - FLINT_BITS);
            fx_addmul_1(acc, T, xn, kabs, neg);
            enum_ += (double) kabs;
        }

        /* the next block, PA W^r s_(i+1) */
        if (have_next)
        {
            slong sh2 = r * eW + sgprev - sg;
            ulong PAabs = FLINT_ABS(PA);
            int neg = (PA < 0) ^ (Wneg & (int) (r & 1)) ^ sgn1;

            flint_mpn_mulhigh_n(H, s, Pw + r * xn, xn);
            fx_shift(T, H, xn, sh2);
            fx_addmul_1(acc, T, xn, PAabs, neg);
            enum_ += (double) PAabs * ((e1 * wmr[r] + 3.0) * fx_pow2(sh2) + 1.0);
        }

        /* s_i = acc / D */
        {
            int neg = (slong) acc[xn - 1] < 0;
            unsigned int norm;
            ulong dinv;

            if (neg)
                mpn_neg(acc, acc, xn);
            if (Dabs != 1)
            {
                norm = flint_clz(Dabs);
                dinv = n_preinvert_limb_prenorm(Dabs << norm);
                flint_mpn_divrem_1_preinv(s, acc, xn, Dabs, dinv, norm);
            }
            else
            {
                for (j = 0; j < xn; j++)
                    s[j] = acc[j];
            }
            /* |s| < 2^(n FLINT_BITS - 1) */
            if (s[xn - 1] != 0 || (s[xn - 2] >> (FLINT_BITS - 1)) != 0)
                return 0;
            sgn1 = neg;
            e1 = enum_ / (double) Dabs + 2.0;
        }

        have_next = 1;
    }

    if (sgn1)
        mpn_neg(s, s, xn);
    *err = e1;
    *sigma0 = sg;
    *u0 = uk;
    return 1;
}

int
_arb_hypgeom_sum_fmpq_arb_fxrs(arb_t res, const fmpq * a, slong alen, const fmpq * b, slong blen,
    const arb_t z, int reciprocal, slong N, slong prec)
{
    slong i, k, n, eW, xn, wp, nb, sigma0;
    double amax, bmax, rho, Rd, err, eest, amp, u0;
    slong ai[3], aq[3], bi[3], bq[3], fa[4], fb[4];
    slong *Aa = NULL, *Ba = NULL, *bst = NULL;
    arb_t W;
    arf_t Wmid;
    mag_t Rw;
    ulong V[FX_MAX_LIMBS + 2], s[FX_MAX_LIMBS + 2];
    nn_ptr Pw = NULL;
    double wmr[FX_RMAX + 1];
    int Wneg, ok = 0;
    slong cnum, cden, rmax;

    if (N <= 2 || alen > 3 || blen > 3 || prec > 1024 || !arb_is_finite(z))
        return 0;

    amax = bmax = 1.0;
    cnum = cden = 1;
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
        if ((double) cden * (double) *fmpq_denref(a + i) >= ldexp(1.0, FLINT_BITS - 2))
            return 0;
        cden *= *fmpq_denref(a + i);
        ai[i] = *fmpq_numref(a + i); aq[i] = *fmpq_denref(a + i);
    }
    for (i = 0; i < blen; i++)
    {
        if (COEFF_IS_MPZ(*fmpq_numref(b + i)) || COEFF_IS_MPZ(*fmpq_denref(b + i))
            || FLINT_ABS(*fmpq_numref(b + i)) >= (WORD(1) << FX_PARAM_BITS)
            || *fmpq_denref(b + i) >= (WORD(1) << FX_PARAM_BITS))
            return 0;
        bmax *= fx_factor_max(b + i, N + 3);
        if ((double) cnum * (double) *fmpq_denref(b + i) >= ldexp(1.0, FLINT_BITS - 2))
            return 0;
        cnum *= *fmpq_denref(b + i);
        bi[i] = *fmpq_numref(b + i); bq[i] = *fmpq_denref(b + i);
    }
    if (!(amax < ldexp(1.0, FX_D_BITS)) || !(bmax < ldexp(1.0, FX_D_BITS)))
        return 0;

    arb_init(W);
    arf_init(Wmid);
    mag_init(Rw);

    wp = prec + 128;
    if (reciprocal)
    {
        arb_mul_si(W, z, cden, wp);
        arb_ui_div(W, cnum, W, wp);
    }
    else
    {
        arb_mul_si(W, z, cnum, wp);
        if (cden != 1)
            arb_div_si(W, W, cden, wp);
    }

    if (arb_is_zero(W))
    {
        arb_one(res);
        ok = 1;
        goto cleanup;
    }
    if (!arb_is_finite(W) || arb_contains_zero(W)
        || COEFF_IS_MPZ(ARF_EXP(arb_midref(W))) || FLINT_ABS(ARF_EXP(arb_midref(W))) > 8 * FLINT_BITS)
        goto cleanup;

    rho = fabs(arf_get_d(arb_midref(W), ARF_RND_UP));
    Rd = mag_get_d(arb_radref(W));
    rho = (rho + Rd) * (1.0 + 1e-12);

    Aa = flint_malloc(sizeof(slong) * N);
    Ba = flint_malloc(sizeof(slong) * N);
    bst = flint_malloc(sizeof(slong) * (N + 1));

    /* A(k), B(k) for k < N, the blocks (while the product of max(|A|,
       |B|) stays below 2^d), the largest amplification amp of the
       coefficients kappa_j / D = prod_(l<j) A / B in a block */
    fx_diffs(fa, ai, aq, alen);
    fx_diffs(fb, bi, bq, blen);
    nb = 0;
    rmax = 1;
    amp = 1.0;
    {
        ulong Mblk = 1, hi, lo;
        double PA = 1.0, PB = 1.0;
        slong r = 0;

        for (k = 0; k < N; k++)
        {
            ulong Ak = FLINT_ABS(fa[0]), Bk = FLINT_ABS(fb[0]), mx;

            /* (a pole, or a terminating series) */
            if (Bk == 0 || Ak == 0)
                goto cleanup;

            Aa[k] = fa[0];
            Ba[k] = fb[0];
            fa[0] += fa[1]; fa[1] += fa[2]; fa[2] += fa[3];
            fb[0] += fb[1]; fb[1] += fb[2]; fb[2] += fb[3];

            mx = FLINT_MAX(Ak, Bk);
            umul_ppmm(hi, lo, Mblk, mx);
            if (r == 0 || r >= FX_RMAX || hi != 0 || (lo >> FX_D_BITS) != 0)
            {
                bst[nb++] = k;
                Mblk = mx;
                PA = PB = 1.0;
                r = 1;
            }
            else
            {
                Mblk = lo;
                r++;
            }
            rmax = FLINT_MAX(rmax, r);

            /* (PA / PB over the prefix of the block, before this factor) */
            if (PA > amp * PB)
                amp = PA / PB;
            PA *= (double) Ak;
            PB *= (double) Bk;
        }
        bst[nb] = N;
    }

    /* the limbs: the error of s_0, about 8 r ulps per block (times amp),
       times 2^sigma_0 <= 4 N 2^(log2 max term), below 2^(log2 max term
       - prec - 12) */
    {
        int e;
        eest = 8.0 * (double) (nb + 1) * (double) rmax * amp * (double) N;
        frexp(eest, &e);
        n = (prec + 16 + e + FLINT_BITS - 1) / FLINT_BITS;
    }
    n = FLINT_MAX(n, 2);
    if (n + 1 > FX_MAX_LIMBS)
        goto cleanup;
    xn = n + 1;

    if (n * FLINT_BITS + 64 > wp && !arb_is_exact(W))
    {
        wp = n * FLINT_BITS + 64;
        if (reciprocal)
        {
            arb_mul_si(W, z, cden, wp);
            arb_ui_div(W, cnum, W, wp);
        }
        else
        {
            arb_mul_si(W, z, cnum, wp);
            if (cden != 1)
                arb_div_si(W, W, cden, wp);
        }
    }

    arf_set_round(Wmid, arb_midref(W), n * FLINT_BITS, ARF_RND_DOWN);
    arf_sub(arb_midref(W), arb_midref(W), Wmid, MAG_BITS, ARF_RND_UP);
    arf_get_mag(Rw, arb_midref(W));
    mag_add(Rw, Rw, arb_radref(W));
    if (!(fabs(arf_get_d(Wmid, ARF_RND_UP)) + mag_get_d(Rw) <= rho))
        goto cleanup;

    eW = ARF_EXP(Wmid);
    Wneg = ARF_SGNBIT(Wmid);
    {
        nn_srcptr wp2;
        slong wn;
        ARF_GET_MPN_READONLY(wp2, wn, Wmid);
        flint_mpn_zero(V, xn);
        flint_mpn_copyi(V + xn - wn, wp2, wn);
    }

    /* the powers Wm^j (xn fraction limbs, one of them a guard limb),
       j <= rmax, and upper bounds wmr[j] >= Wm^j */
    Pw = flint_malloc(sizeof(ulong) * xn * (rmax + 1));
    flint_mpn_zero(Pw, xn);
    flint_mpn_copyi(Pw + xn, V, xn);
    for (i = 2; i <= rmax; i++)
        flint_mpn_mulhigh_n(Pw + i * xn, Pw + (i - 1) * xn, V, xn);
    {
        double wd = ldexp(fabs(arf_get_d(Wmid, ARF_RND_UP)), (int) -eW) * (1.0 + 1e-15);
        wmr[0] = 1.0;
        for (i = 1; i <= rmax; i++)
            wmr[i] = wmr[i - 1] * wd;
    }

    switch (xn)
    {
        case 3: ok = fx_rs_main(s, &err, &sigma0, &u0, 3, 2, Pw, wmr, eW, Wneg, rho, Aa, Ba, bst, nb); break;
        case 4: ok = fx_rs_main(s, &err, &sigma0, &u0, 4, 3, Pw, wmr, eW, Wneg, rho, Aa, Ba, bst, nb); break;
        case 5: ok = fx_rs_main(s, &err, &sigma0, &u0, 5, 4, Pw, wmr, eW, Wneg, rho, Aa, Ba, bst, nb); break;
        case 6: ok = fx_rs_main(s, &err, &sigma0, &u0, 6, 5, Pw, wmr, eW, Wneg, rho, Aa, Ba, bst, nb); break;
        default: ok = fx_rs_main(s, &err, &sigma0, &u0, xn, n, Pw, wmr, eW, Wneg, rho, Aa, Ba, bst, nb);
    }
    if (!ok)
        goto cleanup;

    /* S = s 2^(sigma_0 - n FLINT_BITS) */
    {
        int neg = (slong) s[xn - 1] < 0;
        slong sn = xn;
        mag_t e1, e2;

        if (neg)
            mpn_neg(s, s, xn);

        mag_init(e1);
        mag_init(e2);

        while (sn > 0 && s[sn - 1] == 0)
            sn--;
        if (sn == 0)
            arf_zero(arb_midref(res));
        else
        {
            arf_set_mpn(arb_midref(res), s, sn, neg);
            arf_mul_2exp_si(arb_midref(res), arb_midref(res), sigma0 - n * FLINT_BITS);
        }

        mag_set_d(e1, err * 1.01 + 1.0);
        mag_mul_2exp_si(e1, e1, sigma0 - n * FLINT_BITS);

        /* (u0 = sum_(k>=1) k d_k, from the same recurrence as u_i) */
        mag_set_d(e2, u0 * 1.01 / rho);
        mag_mul(e2, e2, Rw);
        mag_add(e1, e1, e2);

        mag_swap(arb_radref(res), e1);

        mag_clear(e1);
        mag_clear(e2);
        ok = arb_is_finite(res);
    }

cleanup:
    flint_free(Aa);
    flint_free(Ba);
    flint_free(bst);
    flint_free(Pw);
    arb_clear(W);
    arf_clear(Wmid);
    mag_clear(Rw);
    return ok;
}
