/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <string.h>
#include "arb_hypgeom/sum_fmpq_fx.h"
#include "fmpz.h"
#include "arb.h"
#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/*
    The rectangular splitting in fixed point of arb_hypgeom_sum_fmpq_arb
    (arb_hypgeom/sum_fmpq_arb_fxrs.c, which see) for a complex w: the same
    groups, blocks of m powers, tapering, bounds u and units 2^sigma (|s|
    <= rho^j_0 u bounds both parts of s), with the powers W^j = (R_j + i
    I_j) 2^(E_j) as pairs of mantissas of L limbs with signs, normalised
    so that max(|R_j|, |I_j|) is in [1/4, 1/2) (products by three or four
    high products, which skip zero low limbs as for a short W, and
    renormalisation by shifts), two accumulators per
    group and four high products per block.

    Errors, in ulps of the parts, bounding the modulus of the error (so
    that it enters times |W^m| at the start of a block, not |Re| + |Im|,
    which would compound by up to sqrt(2) per block): the shifted parts
    fall short by at most 1 each, sqrt(2) as a modulus, the shifts of s
    likewise, the divisions by 1 each, the four high products at the start
    of a block by 2 each (4 sqrt(2) as a modulus, and a negligible amount
    for the truncation of the mantissas), the normalised powers by
    negligible amounts after the division (their relative errors are
    about 3m units of the last of L = n + 2 limbs).
*/

#define FX_SQRT2 1.4142135623730952

#define FX_TAPER_LIMBS_C 4

/* (the short sums up to this many limbs, with the guard limb) */
#ifndef FX_SHORT_LIMBS_C
#define FX_SHORT_LIMBS_C 8
#endif

/* r = x + s y for sign-magnitude numbers of n limbs (the sign of r in rs) */
static void
fx_sm_add(nn_ptr r, int * rs, nn_srcptr x, int xs, nn_srcptr y, int ys, slong n)
{
    if (xs == ys)
    {
        mpn_add_n(r, x, y, n);
        *rs = xs;
    }
    else if (mpn_cmp(x, y, n) >= 0)
    {
        mpn_sub_n(r, x, y, n);
        *rs = xs;
    }
    else
    {
        mpn_sub_n(r, y, x, n);
        *rs = ys;
    }
}

/* the parts of x (arf) times 2^(n FLINT_BITS - eW), truncated, as n limbs
   (|x| < 2^(eW - 1)); returns the sign */
static int
fx_part(nn_ptr v, const arf_t x, slong n, slong eW)
{
    fmpz_t f;
    arf_t t;
    slong i;
    int neg = arf_sgn(x) < 0;

    fmpz_init(f);
    arf_init(t);
    arf_abs(t, x);
    arf_mul_2exp_si(t, t, n * FLINT_BITS - eW);
    arf_get_fmpz(f, t, ARF_RND_DOWN);
    for (i = 0; i < n; i++)
        v[i] = 0;
    if (!COEFF_IS_MPZ(*f))
        v[0] = (ulong) *f;
    else
    {
        __mpz_struct * z = COEFF_TO_PTR(*f);
        for (i = 0; i < z->_mp_size && i < n; i++)
            v[i] = z->_mp_d[i];
    }
    fmpz_clear(f);
    arf_clear(t);
    return neg;
}

/* a part of S: s 2^(sigma0 - n FLINT_BITS) (s in two's complement) */
static void
fx_part_out(arb_t res, nn_ptr s, slong xn, slong n, slong sigma0)
{
    int neg = (slong) s[xn - 1] < 0;
    slong sn = xn;

    if (neg)
        mpn_neg(s, s, xn);
    while (sn > 0 && s[sn - 1] == 0)
        sn--;
    if (sn == 0)
        arf_zero(arb_midref(res));
    else
    {
        arf_set_mpn(arb_midref(res), s, sn, neg);
        arf_mul_2exp_si(arb_midref(res), arb_midref(res), sigma0 - n * FLINT_BITS);
    }
    mag_zero(arb_radref(res));
}

static void
fx_compute_w(acb_t W, const acb_t z, int reciprocal, slong cnum, slong cden, slong wp)
{
    if (reciprocal)
    {
        acb_mul_si(W, z, cden, wp);
        acb_inv(W, W, wp);
        acb_mul_si(W, W, cnum, wp);
    }
    else
    {
        acb_mul_si(W, z, cnum, wp);
        if (cden != 1)
            acb_div_si(W, W, cden, wp);
    }
}

/* normalise the pair (r, i) of n limbs so that max(|r|, |i|) is in [1/4,
   1/2): shift left by c bits, returns c (nonzero pair) */
static slong
fx_cnorm(nn_ptr r, nn_ptr i, slong n)
{
    slong j, c;
    ulong top = 0;

    for (j = n - 1; j >= 0; j--)
    {
        top = r[j] | i[j];
        if (top != 0)
            break;
    }
    if (j < 0)
        return 0;
    /* the top bit of the pair at limb j: wanted at bit FLINT_BITS - 2 of
       limb n - 1 */
    c = (slong) (n - 1 - j) * FLINT_BITS + (slong) flint_clz(top) - 1;
    if (c > 0)
    {
        slong q = c / FLINT_BITS;
        unsigned int b = c % FLINT_BITS;

        if (q > 0)
        {
            flint_mpn_copyd(r + q, r, n - q);
            flint_mpn_copyd(i + q, i, n - q);
            flint_mpn_zero(r, q);
            flint_mpn_zero(i, q);
        }
        if (b > 0)
        {
            mpn_lshift(r, r, n, b);
            mpn_lshift(i, i, n, b);
        }
    }
    return c;
}

/* (xr + i xi)(yr + i yi) in the normalised form, n limbs (xr = yr: the
   square) */
static slong
fx_cmul(nn_ptr zr, int * zrs, nn_ptr zi, int * zis, nn_srcptr xr, int xrs, nn_srcptr xi, int xis,
    nn_srcptr yr, int yrs, nn_srcptr yi, int yis, int square, slong n)
{
    nn_ptr q1, q2;
    TMP_INIT;

    TMP_START;
    q1 = TMP_ALLOC(sizeof(ulong) * 2 * n);
    q2 = q1 + n;

    if (square)
    {
        fx_mulhigh_short(q1, xr, xr, n);
        fx_mulhigh_short(q2, xi, xi, n);
        fx_sm_add(zr, zrs, q1, 0, q2, 1, n);
        fx_mulhigh_short(zi, xr, xi, n);
        mpn_lshift(zi, zi, n, 1);
        *zis = xrs ^ xis;
    }
    else
    {
        fx_mulhigh_short(q1, xr, yr, n);
        fx_mulhigh_short(q2, xi, yi, n);
        fx_sm_add(zr, zrs, q1, xrs ^ yrs, q2, 1 ^ xis ^ yis, n);
        fx_mulhigh_short(q1, xr, yi, n);
        fx_mulhigh_short(q2, xi, yr, n);
        fx_sm_add(zi, zis, q1, xrs ^ yis, q2, xis ^ yrs, n);
    }

    TMP_END;

    return fx_cnorm(zr, zi, n);
}

/* one sum of a set sharing W (up to sign) */
typedef struct
{
    slong ai[4], aq[4], bi[4], bq[4], alen, blen, N;
    int neg;            /* its ratio has -W */
    slong * Aa;
    slong * Ba;
    slong * gst;
    double * lg;
    slong ng, rmax;
    double amp, lmax;
}
fx_cseries_struct;

/* the buffers of fx_chorner */
typedef struct
{
    nn_ptr sr, si, ar, ai, T, H1, H2;
}
fx_cbuf_struct;

/* Horner's rule for one sum with the shared powers; returns 0 on
   failure */
static int
fx_chorner(acb_t res, const fx_cseries_struct * S, nn_srcptr Rm, nn_srcptr Im, const int * Rs,
    const int * Is, const slong * Ep, slong L, nn_srcptr Rmm, nn_srcptr Imm, slong Lm, slong Em,
    double mm, slong m, slong n, int taper, int align, double rho, double l2rho, const mag_t Rw,
    const fx_cbuf_struct * B)
{
    slong i, g, sg, ns, ng = S->ng;
    const slong * Aa = S->Aa, * Ba = S->Ba, * gst = S->gst;
    nn_ptr sr = B->sr, si = B->si, ar = B->ar, ai_ = B->ai, T = B->T, H1 = B->H1, H2 = B->H2;
    double es, err;
    fx_tail_struct tl_;
    fx_xd uk;
    int srs, sis, sneg = S->neg;

    fx_tail_init(&tl_);
    es = 0.0;
    sg = 0;
    ns = 0;
    srs = sis = 0;
    for (g = ng - 1; g >= 0; g--)
    {
        slong k0 = gst[g], r = gst[g + 1] - k0, j0 = k0 % m, sg2, n2, xn2;
        slong PAj[FX_RMAX + 1], SBj[FX_RMAX + 1], D, PA, sD;
        ulong Dabs, PAabs;
        double eacc = 0.0;

        /* s W^m at the start of a block of m */
        if (g < ng - 1 && gst[g + 1] % m == 0)
        {
            slong q = ns + 1;
            nn_srcptr Rt = Rmm + Lm - q, It = Imm + Lm - q;
            int t1, t2, fm = sneg & (int) (m & 1);

            fx_mulhigh_short(H1, sr, Rt, q);
            fx_mulhigh_short(H2, si, It, q);
            fx_sm_add(ar, &t1, H1, srs ^ Rs[m] ^ fm, H2, 1 ^ sis ^ Is[m] ^ fm, q);
            fx_mulhigh_short(H1, sr, It, q);
            fx_mulhigh_short(H2, si, Rt, q);
            fx_sm_add(ai_, &t2, H1, srs ^ Is[m] ^ fm, H2, sis ^ Rs[m] ^ fm, q);
            flint_mpn_copyi(sr, ar, q);
            flint_mpn_copyi(si, ai_, q);
            srs = t1;
            sis = t2;
            sg += Em;
            es = es * mm + 4.0 * FX_SQRT2 + 1.0;
        }

        fx_tail_step(&tl_, Aa, Ba, k0, r, rho);
        sg2 = fx_tail_exponent(&tl_) + (slong) ceil((double) j0 * l2rho) + 1;
        if (align)
            sg2 = FLINT_BITS * (sg2 >= 0 ? (sg2 + FLINT_BITS - 1) / FLINT_BITS : -((-sg2) / FLINT_BITS));

        n2 = n;
        if (taper)
        {
            double tl = S->lmax - (S->lg[g] + (double) fx_tail_exponent(&tl_));
            if (tl > FLINT_BITS)
                n2 = FLINT_MAX(1, n - (slong) (tl / FLINT_BITS));
        }
        n2 = FLINT_MAX(n2, ns);
        xn2 = n2 + 1;

        PAj[0] = 1;
        for (i = 0; i < r; i++)
            PAj[i + 1] = PAj[i] * Aa[k0 + i];
        SBj[r] = 1;
        for (i = r - 1; i >= 0; i--)
            SBj[i] = SBj[i + 1] * Ba[k0 + i];
        D = SBj[0];
        sD = (D < 0) ? -1 : 1;
        Dabs = FLINT_ABS(D);
        PA = PAj[r] * sD;
        PAabs = FLINT_ABS(PA);

        flint_mpn_zero(ar, xn2);
        flint_mpn_zero(ai_, xn2);

        for (i = 0; i < r; i++)
        {
            slong jj = j0 + i, sh;
            slong kap = PAj[i] * SBj[i] * sD;
            ulong kabs = FLINT_ABS(kap);
            int kneg = (kap < 0) ^ (sneg & (int) (jj & 1));

            sh = Ep[jj] - sg2 + FLINT_BITS * (n2 - L);
            fx_addmul_shifted(ar, xn2, Rm + jj * L, L, sh, kabs, kneg ^ Rs[jj], T);
            if (jj != 0)
                fx_addmul_shifted(ai_, xn2, Im + jj * L, L, sh, kabs, kneg ^ Is[jj], T);
            eacc += FX_SQRT2 * (double) kabs;
        }

        if (g < ng - 1)
        {
            slong sh = sg - sg2 + FLINT_BITS * (n2 - ns);
            int pneg = (PA < 0);

            fx_addmul_shifted(ar, xn2, sr, ns + 1, sh, PAabs, pneg ^ srs, T);
            fx_addmul_shifted(ai_, xn2, si, ns + 1, sh, PAabs, pneg ^ sis, T);
            eacc += (double) PAabs * (es * fx_pow2(sh) + FX_SQRT2);
        }

        {
            int nr = (slong) ar[xn2 - 1] < 0, ni = (slong) ai_[xn2 - 1] < 0;

            if (nr)
                mpn_neg(ar, ar, xn2);
            if (ni)
                mpn_neg(ai_, ai_, xn2);
            if (Dabs != 1)
            {
                fx_div_1(sr, ar, xn2, Dabs);
                fx_div_1(si, ai_, xn2, Dabs);
            }
            else
            {
                flint_mpn_copyi(sr, ar, xn2);
                flint_mpn_copyi(si, ai_, xn2);
            }
            if (sr[xn2 - 1] != 0 || (sr[xn2 - 2] >> (FLINT_BITS - 1)) != 0
                || si[xn2 - 1] != 0 || (si[xn2 - 2] >> (FLINT_BITS - 1)) != 0)
                return 0;
            srs = nr;
            sis = ni;
            es = eacc / (double) Dabs + 2.0 * FX_SQRT2;
            sg = sg2;
            ns = n2;
        }
    }

    if (srs)
        mpn_neg(sr, sr, ns + 1);
    if (sis)
        mpn_neg(si, si, ns + 1);

    {
        mag_t e1, e2;

        mag_init(e1);
        mag_init(e2);

        fx_part_out(acb_realref(res), sr, ns + 1, ns, sg);
        fx_part_out(acb_imagref(res), si, ns + 1, ns, sg);

        err = es;
        mag_set_d(e1, err * 1.01 + 1.0);
        mag_mul_2exp_si(e1, e1, sg - ns * FLINT_BITS);

        uk = fx_tail_uk(&tl_);
        mag_set_d(e2, uk.m * 1.01 / rho);
        mag_mul_2exp_si(e2, e2, uk.e);
        mag_mul(e2, e2, Rw);
        mag_add(e1, e1, e2);

        mag_set(arb_radref(acb_realref(res)), e1);
        mag_set(arb_radref(acb_imagref(res)), e1);

        mag_clear(e1);
        mag_clear(e2);
    }

    return acb_is_finite(res);
}

/* Short sums (few limbs), as in sum_fmpq_arb_fxrs.c: Horner's rule over
   the groups (at most FX_RMAX_SHORT_C terms) with four high products by
   W^r per group, the powers (W 2^-eW)^j, j <= rmax, as pairs of
   fixed-point numbers of xn = n + 1 limbs with signs (the errors of the
   powers, 4j units of their guard limb, times 4^j for |W| 2^-eW >= 1/4,
   are negligible after the division), and constant sizes.  Errors, in
   ulps of s_i, bounding the modulus (so that the error of s_(i+1)
   enters times |P| for the power P = (W 2^-eW)^r): the shifted parts
   fall short by at most 1 each, sqrt(2) as a modulus, the high products
   by 2 in each part and their shifts by 1, the division by 1.  Returns 0
   to leave the sum to the general code. */
#define FX_RMAX_SHORT_C 16

FLINT_FORCE_INLINE int
fx_short_main_c(nn_ptr sr, nn_ptr si, double * err, slong * sigma0, fx_xd * u0, slong xn, slong n,
    nn_srcptr Pr, nn_srcptr Pi, const int * Prs, const int * Pis, const double * cw,
    slong eW, int sneg, double rho, const slong * Aa, const slong * Ba, const slong * bst, slong nb)
{
    ulong ar[FX_SHORT_LIMBS_C + 2], ai_[FX_SHORT_LIMBS_C + 2], T[FX_SHORT_LIMBS_C + 2], H[FX_SHORT_LIMBS_C + 2];
    slong PAj[FX_RMAX_SHORT_C + 1], SBj[FX_RMAX_SHORT_C + 1];
    slong i, j, r, k0, sg = 0, sgprev = 0;
    int srs = 0, sis = 0;
    double e1 = 0.0;
    int have_next = 0;
    fx_tail_struct tl;

    fx_tail_init(&tl);
    for (i = nb - 1; i >= 0; i--)
    {
        double er = 0.0, ei = 0.0;   /* (the terms of the modulus and of the parts) */
        slong PA, D, sD;
        ulong Dabs, PAabs;

        k0 = bst[i];
        r = bst[i + 1] - k0;

        fx_tail_step(&tl, Aa, Ba, k0, r, rho);
        sgprev = sg;
        sg = fx_tail_exponent(&tl) + 1;
        if (sg > n * FLINT_BITS - 2)
            return 0;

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
        PAabs = FLINT_ABS(PA);

        for (j = 0; j < xn; j++)
            ar[j] = ai_[j] = 0;

        /* j = 0: |D| times 1 in the real part */
        {
            slong pos = n * FLINT_BITS - sg;
            ulong hi, lo;

            if (pos < 0 || pos >= xn * FLINT_BITS)
                return 0;
            umul_ppmm(hi, lo, Dabs, UWORD(1) << (pos % FLINT_BITS));
            ar[pos / FLINT_BITS] = lo;
            if (pos / FLINT_BITS + 1 < xn)
                ar[pos / FLINT_BITS + 1] = hi;
        }

        for (j = 1; j < r; j++)
        {
            slong kap = PAj[j] * SBj[j] * sD;
            ulong kabs = FLINT_ABS(kap);
            int kneg = (kap < 0) ^ (sneg & (int) (j & 1));

            fx_shift(T, Pr + j * xn, xn, j * eW - sg - FLINT_BITS);
            fx_addmul_1(ar, T, xn, kabs, kneg ^ Prs[j]);
            fx_shift(T, Pi + j * xn, xn, j * eW - sg - FLINT_BITS);
            fx_addmul_1(ai_, T, xn, kabs, kneg ^ Pis[j]);
            ei += (double) kabs;
        }

        /* PA W^r s_(i+1): (sr Re P - si Im P) + i (sr Im P + si Re P) */
        if (have_next)
        {
            slong sh2 = r * eW + sgprev - sg;
            int pneg = (PA < 0) ^ (sneg & (int) (r & 1));

            flint_mpn_mulhigh_n(H, sr, Pr + r * xn, xn);
            fx_shift(T, H, xn, sh2);
            fx_addmul_1(ar, T, xn, PAabs, pneg ^ srs ^ Prs[r]);

            flint_mpn_mulhigh_n(H, si, Pi + r * xn, xn);
            fx_shift(T, H, xn, sh2);
            fx_addmul_1(ar, T, xn, PAabs, 1 ^ pneg ^ sis ^ Pis[r]);

            flint_mpn_mulhigh_n(H, sr, Pi + r * xn, xn);
            fx_shift(T, H, xn, sh2);
            fx_addmul_1(ai_, T, xn, PAabs, pneg ^ srs ^ Pis[r]);

            flint_mpn_mulhigh_n(H, si, Pr + r * xn, xn);
            fx_shift(T, H, xn, sh2);
            fx_addmul_1(ai_, T, xn, PAabs, pneg ^ sis ^ Prs[r]);

            /* (the error of s_(i+1) as a modulus: times |P|) */
            er += (double) PAabs * (e1 * cw[r] * fx_pow2(sh2)
                + (4.0 * fx_pow2(sh2) + 2.0) * FX_SQRT2);
        }

        /* s_i = acc / D, both parts */
        {
            int nr = (slong) ar[xn - 1] < 0, ni = (slong) ai_[xn - 1] < 0;

            if (nr)
                mpn_neg(ar, ar, xn);
            if (ni)
                mpn_neg(ai_, ai_, xn);
            if (Dabs != 1)
            {
                unsigned int norm = flint_clz(Dabs);
                ulong dinv = n_preinvert_limb_prenorm(Dabs << norm);
                flint_mpn_divrem_1_preinv(sr, ar, xn, Dabs, dinv, norm);
                flint_mpn_divrem_1_preinv(si, ai_, xn, Dabs, dinv, norm);
            }
            else
            {
                for (j = 0; j < xn; j++)
                {
                    sr[j] = ar[j];
                    si[j] = ai_[j];
                }
            }
            if (sr[xn - 1] != 0 || (sr[xn - 2] >> (FLINT_BITS - 1)) != 0
                || si[xn - 1] != 0 || (si[xn - 2] >> (FLINT_BITS - 1)) != 0)
                return 0;
            srs = nr;
            sis = ni;
            /* (the truncations of the terms in both parts: sqrt(2)
               times their count as a modulus; the division and the
               powers likewise) */
            e1 = (er + FX_SQRT2 * ei) / (double) Dabs + 2.0 * FX_SQRT2;
        }

        have_next = 1;
    }

    if (srs)
        mpn_neg(sr, sr, xn);
    if (sis)
        mpn_neg(si, si, xn);
    *err = e1;
    *sigma0 = sg;
    *u0 = fx_tail_uk(&tl);
    return 1;
}

/* the short sums of the set; returns 1 (res set, ok in *ok) or 0 (to the
   general code) */
static int
fx_sum_short_c(acb_ptr res, int * ok, fx_cseries_struct * S, slong count, acb_t W, int reciprocal,
    const acb_t z, ulong Cnum, ulong Cden, slong wp, double rho, slong prec)
{
    slong c, i, n, xn, eW, rmax = 1;
    ulong sr[FX_SHORT_LIMBS_C + 2], si[FX_SHORT_LIMBS_C + 2];
    ulong Pr[(FX_SHORT_LIMBS_C + 2) * (FX_RMAX_SHORT_C + 1)], Pi[(FX_SHORT_LIMBS_C + 2) * (FX_RMAX_SHORT_C + 1)];
    int Prs[FX_RMAX_SHORT_C + 1], Pis[FX_RMAX_SHORT_C + 1];
    double cw[FX_RMAX_SHORT_C + 1], vmag;
    mag_t Rw, t;
    int done = 0;

    n = 2;
    for (c = 0; c < count; c++)
    {
        double eest;
        int e;

        if (!fx_groups(S[c].Aa, S[c].Ba, S[c].gst, &S[c].ng, &S[c].rmax, &S[c].amp, NULL, 0.0,
                S[c].ai, S[c].aq, S[c].alen, S[c].bi, S[c].bq, S[c].blen, S[c].N, 0, FX_RMAX_SHORT_C))
        {
            *ok = 0;
            return 1;
        }
        eest = 16.0 * (double) (S[c].ng + 1) * (double) S[c].rmax * S[c].amp * (double) S[c].N;
        frexp(eest, &e);
        n = FLINT_MAX(n, (prec + 16 + e + FLINT_BITS - 1) / FLINT_BITS);
        rmax = FLINT_MAX(rmax, S[c].rmax);
    }
    if (n > FX_SHORT_LIMBS_C - 1)
        return 0;
    xn = n + 1;

    mag_init(Rw);
    mag_init(t);

    if (n * FLINT_BITS + 64 > wp && !acb_is_exact(W))
        fx_compute_w(W, z, reciprocal, Cnum, Cden, n * FLINT_BITS + 64);

    /* eW: |Re|, |Im| < 2^(eW - 1); the parts of W 2^-eW truncated to xn
       limbs, their errors and the radius into R */
    {
        slong er = arf_is_zero(arb_midref(acb_realref(W))) ? WORD_MIN : ARF_EXP(arb_midref(acb_realref(W)));
        slong ei = arf_is_zero(arb_midref(acb_imagref(W))) ? WORD_MIN : ARF_EXP(arb_midref(acb_imagref(W)));
        eW = FLINT_MAX(er, ei) + 1;
    }

    flint_mpn_zero(Pr, xn);
    flint_mpn_zero(Pi, xn);
    Prs[0] = Pis[0] = 0;
    Prs[1] = fx_part(Pr + xn, arb_midref(acb_realref(W)), xn, eW);
    Pis[1] = fx_part(Pi + xn, arb_midref(acb_imagref(W)), xn, eW);

    mag_hypot(Rw, arb_radref(acb_realref(W)), arb_radref(acb_imagref(W)));
    mag_one(t);
    mag_mul_2exp_si(t, t, eW - xn * FLINT_BITS + 1);
    mag_add(Rw, Rw, t);
    {
        double wr = fabs(arf_get_d(arb_midref(acb_realref(W)), ARF_RND_UP));
        double wi = fabs(arf_get_d(arb_midref(acb_imagref(W)), ARF_RND_UP));
        if (!(sqrt(wr * wr + wi * wi) * (1.0 + 1e-15) + mag_get_d(Rw) <= rho))
            goto cleanup;
        /* (|W| 2^-eW in [1/4, 1/sqrt(2)), |eW| <= 8 FLINT_BITS + 1) */
        vmag = ldexp(sqrt(wr * wr + wi * wi), (int) -eW) * (1.0 + 1e-14) + ldexp(1.0, -60);
    }

    /* the powers (W 2^-eW)^j, j <= rmax, and cw[j] >= their modulus (with
       the errors of the computed ones) */
    {
        ulong p1[FX_SHORT_LIMBS_C + 2], p2[FX_SHORT_LIMBS_C + 2];
        double pw = 1.0;
        int s1, s2;

        for (i = 2; i <= rmax; i++)
        {
            nn_srcptr a_ = Pr + (i - 1) * xn, b_ = Pi + (i - 1) * xn;
            nn_srcptr c_ = Pr + xn, d_ = Pi + xn;
            int as = Prs[i - 1], bs = Pis[i - 1], cs = Prs[1], ds = Pis[1];

            /* re = a c - b d */
            flint_mpn_mulhigh_n(p1, a_, c_, xn);
            flint_mpn_mulhigh_n(p2, b_, d_, xn);
            s1 = as ^ cs;
            s2 = 1 ^ bs ^ ds;
            fx_sm_add(Pr + i * xn, &Prs[i], p1, s1, p2, s2, xn);
            /* im = a d + b c */
            flint_mpn_mulhigh_n(p1, a_, d_, xn);
            flint_mpn_mulhigh_n(p2, b_, c_, xn);
            s1 = as ^ ds;
            s2 = bs ^ cs;
            fx_sm_add(Pi + i * xn, &Pis[i], p1, s1, p2, s2, xn);
        }

        cw[0] = 1.0;
        for (i = 1; i <= rmax; i++)
        {
            pw *= vmag;
            cw[i] = pw * (1.0 + 1e-12) + ldexp(1.0, -50);
        }
    }

    done = 1;
    *ok = 1;
    for (c = 0; c < count && *ok && done; c++)
    {
        double err;
        slong sigma0;
        fx_xd u0;
        int sn = S[c].neg;

        switch (xn)
        {
            case 3: done = fx_short_main_c(sr, si, &err, &sigma0, &u0, 3, 2, Pr, Pi, Prs, Pis, cw, eW, sn, rho, S[c].Aa, S[c].Ba, S[c].gst, S[c].ng); break;
            case 4: done = fx_short_main_c(sr, si, &err, &sigma0, &u0, 4, 3, Pr, Pi, Prs, Pis, cw, eW, sn, rho, S[c].Aa, S[c].Ba, S[c].gst, S[c].ng); break;
            case 5: done = fx_short_main_c(sr, si, &err, &sigma0, &u0, 5, 4, Pr, Pi, Prs, Pis, cw, eW, sn, rho, S[c].Aa, S[c].Ba, S[c].gst, S[c].ng); break;
            default: done = fx_short_main_c(sr, si, &err, &sigma0, &u0, xn, n, Pr, Pi, Prs, Pis, cw, eW, sn, rho, S[c].Aa, S[c].Ba, S[c].gst, S[c].ng);
        }
        if (!done)
            break;

        {
            mag_t e1, e2;

            mag_init(e1);
            mag_init(e2);

            fx_part_out(acb_realref(res + c), sr, xn, n, sigma0);
            fx_part_out(acb_imagref(res + c), si, xn, n, sigma0);

            mag_set_d(e1, err * 1.01 + 1.0);
            mag_mul_2exp_si(e1, e1, sigma0 - n * FLINT_BITS);

            /* the perturbation R sum_(k>=1) k d_k / rho */
            mag_set_d(e2, u0.m * 1.01 / rho);
            mag_mul_2exp_si(e2, e2, u0.e);
            mag_mul(e2, e2, Rw);
            mag_add(e1, e1, e2);

            mag_set(arb_radref(acb_realref(res + c)), e1);
            mag_set(arb_radref(acb_imagref(res + c)), e1);

            mag_clear(e1);
            mag_clear(e2);
            *ok = acb_is_finite(res + c);
        }
    }

cleanup:
    mag_clear(Rw);
    mag_clear(t);
    return done;
}

int
_acb_hypgeom_sum_fmpq_acb_fxrs_multi(acb_ptr res, slong count,
    const fmpq * const * a, const slong * alen, const fmpq * const * b, const slong * blen,
    const int * negs, const acb_t z, int reciprocal, const slong * N, slong prec)
{
    slong c, j, n, L, wp, m, Nmax, E1, Em, Lm;
    ulong Cnum, Cden;
    double rho, l2rho, mm;
    slong * Ep = NULL;
    int *Rs = NULL, *Is = NULL;
    nn_ptr Rm = NULL, Im = NULL, Rmm = NULL, Imm = NULL;
    fx_cbuf_struct B = {NULL, NULL, NULL, NULL, NULL, NULL, NULL};
    fx_cseries_struct * S;
    acb_t W;
    mag_t Rw, t;
    int ok = 0, taper, align, fold;
    TMP_INIT;

    if (count < 1 || !acb_is_finite(z))
        return 0;

    TMP_START;
    S = TMP_ALLOC(sizeof(fx_cseries_struct) * count);
    memset(S, 0, sizeof(fx_cseries_struct) * count);
    acb_init(W);
    mag_init(Rw);
    mag_init(t);

    /* the parameters, W = w C as in _arb_hypgeom_sum_fmpq_arb_fxrs_multi */
    Nmax = 0;
    fold = !reciprocal && 4 * FLINT_MAX(arf_bits(arb_midref(acb_realref(z))), arf_bits(arb_midref(acb_imagref(z)))) <= prec;
    Cnum = Cden = 1;
    for (c = 0; c < count; c++)
    {
        slong cn, cd;

        S[c].N = N[c];
        S[c].neg = (negs != NULL) && negs[c];
        S[c].alen = alen[c];
        S[c].blen = blen[c];
        if (N[c] <= 2 || !fx_params(S[c].ai, S[c].aq, S[c].bi, S[c].bq, &cn, &cd, a[c], alen[c], b[c], blen[c], N[c]))
            goto cleanup;
        Nmax = FLINT_MAX(Nmax, N[c]);

        if (c == 0)
        {
            Cnum = cn;
            Cden = cd;
            if (fold)
            {
                ulong co = cn, cdd = cd;
                while (co % 2 == 0)
                    co /= 2;
                while (cdd % 2 == 0)
                    cdd /= 2;
                if (FLINT_BIT_COUNT(co) + FLINT_BIT_COUNT(cdd) <= 16)
                {
                    Cnum = cn / co;
                    Cden = cd / cdd;
                    if (!fx_fold_to(S[c].ai, S[c].aq, &S[c].alen, S[c].bi, S[c].bq, &S[c].blen,
                            cn, cd, Cnum, Cden, N[c], 32))
                    {
                        Cnum = cn;
                        Cden = cd;
                    }
                }
            }
        }
        else if (!fx_fold_to(S[c].ai, S[c].aq, &S[c].alen, S[c].bi, S[c].bq, &S[c].blen,
                    cn, cd, Cnum, Cden, N[c], 32))
            goto cleanup;
    }

    wp = prec + 128;
    fx_compute_w(W, z, reciprocal, Cnum, Cden, wp);

    if (acb_is_zero(W))
    {
        for (c = 0; c < count; c++)
            acb_one(res + c);
        ok = 1;
        goto cleanup;
    }
    if (!acb_is_finite(W) || acb_contains_zero(W)
        || COEFF_IS_MPZ(ARF_EXP(arb_midref(acb_realref(W))))
        || COEFF_IS_MPZ(ARF_EXP(arb_midref(acb_imagref(W))))
        || FLINT_ABS(ARF_EXP(arb_midref(acb_realref(W)))) > 8 * FLINT_BITS
        || FLINT_ABS(ARF_EXP(arb_midref(acb_imagref(W)))) > 8 * FLINT_BITS)
        goto cleanup;

    /* rho >= |W| + R (with the rounding of the parts below) */
    {
        double wr = fabs(arf_get_d(arb_midref(acb_realref(W)), ARF_RND_UP));
        double wi = fabs(arf_get_d(arb_midref(acb_imagref(W)), ARF_RND_UP));
        rho = (sqrt(wr * wr + wi * wi) + mag_get_d(arb_radref(acb_realref(W)))
            + mag_get_d(arb_radref(acb_imagref(W)))) * (1.0 + 1e-12);
    }
    l2rho = log2(rho) + 1e-12;

    n = (prec + 16 + FLINT_BITS - 1) / FLINT_BITS;
    taper = (n >= FX_TAPER_LIMBS_C);
    m = FLINT_MAX(2, n_sqrt(Nmax));

    for (c = 0; c < count; c++)
    {
        slong Nc = S[c].N;

        S[c].Aa = TMP_ALLOC(sizeof(slong) * (3 * Nc + 1));
        S[c].Ba = S[c].Aa + Nc;
        S[c].gst = S[c].Ba + Nc;
        if (taper)
            S[c].lg = TMP_ALLOC(sizeof(double) * (Nc + 1));
    }

    /* short sums */
    if (n < FX_SHORT_LIMBS_C && fx_sum_short_c(res, &ok, S, count, W, reciprocal, z, Cnum, Cden, wp, rho, prec))
        goto cleanup;

    {
        slong nmax = 2;

        for (c = 0; c < count; c++)
        {
            slong g, Nc = S[c].N;
            double eest;
            int e;

            if (!fx_groups(S[c].Aa, S[c].Ba, S[c].gst, &S[c].ng, &S[c].rmax, &S[c].amp, S[c].lg, l2rho,
                    S[c].ai, S[c].aq, S[c].alen, S[c].bi, S[c].bq, S[c].blen, Nc, m, FX_RMAX))
                goto cleanup;

            eest = 16.0 * (double) (S[c].ng + 1) * (double) S[c].rmax * S[c].amp * (double) Nc;
            frexp(eest, &e);
            nmax = FLINT_MAX(nmax, (prec + 16 + e + FLINT_BITS - 1) / FLINT_BITS);

            S[c].lmax = 0.0;
            if (taper)
                for (g = 0; g < S[c].ng; g++)
                    S[c].lmax = FLINT_MAX(S[c].lmax, S[c].lg[g]);
        }

        n = nmax;
        align = (n >= FX_ALIGN_LIMBS);
        n += align;
    }
    L = n + 2;

    if (n * FLINT_BITS + 64 > wp && !acb_is_exact(W))
    {
        wp = n * FLINT_BITS + 64;
        fx_compute_w(W, z, reciprocal, Cnum, Cden, wp);
    }

    /* the powers: P_0 = 1 = (1/4) 2^2, P_1 the parts of W with E_1 one
       more than the larger exponent (parts below 1/2, the larger at least
       1/4) */
    Rm = TMP_ALLOC(sizeof(ulong) * L * (m + 1));
    Im = TMP_ALLOC(sizeof(ulong) * L * (m + 1));
    Ep = TMP_ALLOC(sizeof(slong) * (m + 1));
    Rs = TMP_ALLOC(sizeof(int) * (m + 1));
    Is = TMP_ALLOC(sizeof(int) * (m + 1));

    flint_mpn_zero(Rm, L);
    flint_mpn_zero(Im, L);
    Rm[L - 1] = UWORD(1) << (FLINT_BITS - 2);
    Ep[0] = 2;
    Rs[0] = Is[0] = 0;
    {
        slong er = arf_is_zero(arb_midref(acb_realref(W))) ? WORD_MIN : ARF_EXP(arb_midref(acb_realref(W)));
        slong ei = arf_is_zero(arb_midref(acb_imagref(W))) ? WORD_MIN : ARF_EXP(arb_midref(acb_imagref(W)));
        E1 = FLINT_MAX(er, ei) + 1;
    }
    Rs[1] = fx_part(Rm + L, arb_midref(acb_realref(W)), L, E1);
    Is[1] = fx_part(Im + L, arb_midref(acb_imagref(W)), L, E1);
    Ep[1] = E1;

    /* R: the radii and 2 2^(E_1 - L FLINT_BITS) for the truncations */
    mag_hypot(Rw, arb_radref(acb_realref(W)), arb_radref(acb_imagref(W)));
    mag_one(t);
    mag_mul_2exp_si(t, t, E1 - L * FLINT_BITS + 1);
    mag_add(Rw, Rw, t);
    {
        double wr = fabs(arf_get_d(arb_midref(acb_realref(W)), ARF_RND_UP));
        double wi = fabs(arf_get_d(arb_midref(acb_imagref(W)), ARF_RND_UP));
        if (!(sqrt(wr * wr + wi * wi) * (1.0 + 1e-15) + mag_get_d(Rw) <= rho))
            goto cleanup;
    }

    for (j = 2; j <= m; j++)
    {
        slong e;
        if (j % 2 == 0)
        {
            e = fx_cmul(Rm + j * L, Rs + j, Im + j * L, Is + j, Rm + (j / 2) * L, Rs[j / 2],
                Im + (j / 2) * L, Is[j / 2], NULL, 0, NULL, 0, 1, L);
            Ep[j] = 2 * Ep[j / 2] - e;
        }
        else
        {
            e = fx_cmul(Rm + j * L, Rs + j, Im + j * L, Is + j, Rm + (j - 1) * L, Rs[j - 1],
                Im + (j - 1) * L, Is[j - 1], Rm + L, Rs[1], Im + L, Is[1], 0, L);
            Ep[j] = Ep[j - 1] + Ep[1] - e;
        }
    }
    /* mm >= |R_m + i I_m| */
    {
        double x = (double) Rm[m * L + L - 1] * ldexp(1.0, -FLINT_BITS) + ldexp(1.0, -50);
        double y = (double) Im[m * L + L - 1] * ldexp(1.0, -FLINT_BITS) + ldexp(1.0, -50);
        mm = sqrt(x * x + y * y) * (1.0 + 1e-15);
    }

    /* W^m normalised for the starts of the blocks, the powers aligned
       (see sum_fmpq_arb_fxrs.c) */
    Lm = L;
    Em = Ep[m];
    Rmm = TMP_ALLOC(sizeof(ulong) * L);
    Imm = TMP_ALLOC(sizeof(ulong) * L);
    flint_mpn_copyi(Rmm, Rm + m * L, L);
    flint_mpn_copyi(Imm, Im + m * L, L);
    if (align)
    {
        slong * Ep2 = TMP_ALLOC(sizeof(slong) * (m + 1));
        nn_ptr P;

        for (j = 0; j <= m; j++)
            Ep2[j] = Ep[j];
        P = TMP_ALLOC(sizeof(ulong) * (L + 1) * (m + 1));
        fx_align_powers(P, Rm, Ep, m, L);
        Rm = P;
        P = TMP_ALLOC(sizeof(ulong) * (L + 1) * (m + 1));
        fx_align_powers(P, Im, Ep2, m, L);
        Im = P;
        L++;
    }

    B.sr = TMP_ALLOC(sizeof(ulong) * 7 * (n + 2));
    B.si = B.sr + (n + 2);
    B.ar = B.si + (n + 2);
    B.ai = B.ar + (n + 2);
    B.T = B.ai + (n + 2);
    B.H1 = B.T + (n + 2);
    B.H2 = B.H1 + (n + 2);

    ok = 1;
    for (c = 0; c < count && ok; c++)
        ok = fx_chorner(res + c, S + c, Rm, Im, Rs, Is, Ep, L, Rmm, Imm, Lm, Em, mm, m, n,
            taper, align, rho, l2rho, Rw, &B);

cleanup:
    TMP_END;
    acb_clear(W);
    mag_clear(Rw);
    mag_clear(t);
    return ok;
}

int
_acb_hypgeom_sum_fmpq_acb_fxrs(acb_t res, const fmpq * a, slong alen, const fmpq * b, slong blen,
    const acb_t z, int reciprocal, slong N, slong prec)
{
    return _acb_hypgeom_sum_fmpq_acb_fxrs_multi(res, 1, &a, &alen, &b, &blen, NULL, z, reciprocal, &N, prec);
}
