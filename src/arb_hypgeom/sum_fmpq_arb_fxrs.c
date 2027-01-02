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
#include "arb.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

/*
    The sum S = sum_(k<N) t_k, t_0 = 1, t_(k+1) = t_k w A(k) / B(k), of
    arb_hypgeom_sum_fmpq_arb by rectangular splitting in fixed point, for
    small rational parameters and a real w.

    A(k) = prod (alpha_l + delta_l k), B(k) = prod (beta_l + gamma_l k)
    for a_l = alpha_l / delta_l, b_l = beta_l / gamma_l (integers of one
    word, by exact finite differences), W = w prod gamma_l / prod
    delta_l, whose midpoint is rounded to n limbs: +-Wm 2^eW, Wm in [1/2,
    1) (the rest of W and its radius R enter as a perturbation, below).

    With m ~ sqrt(N) powers W^j = M_j 2^(E_j) (normalised mantissas M_j
    of L = n + 2 limbs, by squarings and products, which skip the zero low
    limbs of the powers of a short W), Horner's rule in W^m
    runs from the last term down, over groups of r terms within a block of
    m that keep the product of max(|A|, |B|) below 2^d (d = FLINT_BITS
    - 7): with j_0 = k_0 mod m for the group from k_0, the quantity s =
    W^(k mod m) T_k, T_k = sum_(l >= k) t_l / t_k, satisfies

        s' = (sum_(i<r) kappa_i W^(j_0+i) + PA s) / D,
        kappa_i = A(k_0) ... A(k_0+i-1) B(k_0+i) ... B(k_0+r-1),
        PA = A(k_0) ... A(k_0+r-1),  D = B(k_0) ... B(k_0+r-1),

    and at the start of a block of m, s is multiplied by W^m.  Per term a
    shift of a power and an addmul by the word kappa_i into an
    accumulator, per group a shift of s, a multiplication by a word and a
    division by a word, per block one high product by M_m.  Each s has a
    unit 2^sigma above the bound rho^j_0 u of |s|, u = sum_(l >= k) d_l /
    d_k for magnitudes d_k >= |t_k| of rho >= |W| + R (computed along, in
    double precision), so that the units follow the tails; and n' <= n
    fraction limbs, fewer where the tail sum u d_k is small against the
    largest term (precision tapering: the errors of s there count
    times d_k).  From FX_ALIGN_LIMBS limbs, with one limb more, the units
    and the exponents of the powers (stored with one more limb) are
    rounded up to multiples of FLINT_BITS, so that the shifts per term and
    per group are offsets into the arrays (except after the product by
    W^m, which stays normalised: 1.2 to 1.3 times faster for 0F1 with
    thousands of terms at 10^4 to 10^5 bits).

    Errors, in ulps of s: each shifted power falls short by at most 1 (the
    errors of the normalised powers, about 3m units of their last limb,
    are far below one ulp after the division), the shift of s by 1, the
    division by 1, the high product by M_m by 2 and its truncation of M_m
    below 1; the error of s enters with the factor of the shift (and of
    M_m at the start of a block).  These
    are bounded group by group in double precision (rounded up by a final
    factor).  The perturbation of the sum by R is at most R times
    sum_(k >= 1) k d_k / rho, from the recurrence of u with the weights
    k (u and uk as doubles with an exponent: with growing terms, as in the
    series of J_nu(x) at large x, they exceed the range of the doubles).
    Returns 0 if some parameter, A(k) or B(k) is too large or zero, or
    |W| is outside 2^(+-512) (the caller uses the other methods then).
*/


/* (tapering from this many limbs) */
#define FX_TAPER_LIMBS 4

/* (the short sums up to this many limbs, with the guard limb) */
#ifndef FX_SHORT_LIMBS
#define FX_SHORT_LIMBS 10
#endif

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
fx_series_struct;

/* Horner's rule for one sum with the shared powers; returns 0 on
   failure */
static int
fx_horner(arb_t res, const fx_series_struct * S, nn_srcptr Mp, const slong * Ep, slong L,
    nn_srcptr Mm, slong Lm, slong Em, double mm, int Wneg, slong m, slong n, int taper, int align,
    double rho, double l2rho, const mag_t Rw, nn_ptr sv, nn_ptr acc, nn_ptr T)
{
    slong i, g, sg, ns, ng = S->ng;
    const slong * Aa = S->Aa, * Ba = S->Ba, * gst = S->gst;
    double es, err;
    fx_tail_struct tl_;
    fx_xd uk;
    int ssgn;

    Wneg ^= S->neg;

    /* Horner's rule from the last group; s (ns + 1 limbs, sign ssgn,
       unit 2^sg), its error es in ulps; u, uk the bounds of T_k and of
       sum_(l >= k) l d_l / d_k */
    fx_tail_init(&tl_);
    es = 0.0;
    sg = 0;
    ns = 0;
    ssgn = 0;
    for (g = ng - 1; g >= 0; g--)
    {
        slong k0 = gst[g], r = gst[g + 1] - k0, j0 = k0 % m, sg2, n2, xn2;
        slong PAj[FX_RMAX + 1], SBj[FX_RMAX + 1], D, PA, sD;
        ulong Dabs, PAabs;
        double eacc = 0.0;

        /* the multiplication by W^m at the start of a block of m */
        if (g < ng - 1 && gst[g + 1] % m == 0)
        {
            fx_mulhigh_short(T, sv, Mm + Lm - (ns + 1), ns + 1);
            flint_mpn_copyi(sv, T, ns + 1);
            sg += Em;
            ssgn ^= Wneg & (int) (m & 1);
            /* (the error times M_m < 1 in the new unit: with 1 instead,
               the bound would double per block, as M_m >= 1/2) */
            es = es * mm + 3.0;
        }

        /* u, uk at k0, the unit 2^sg2 > 2 rho^j0 u (u >= 1) */
        fx_tail_step(&tl_, Aa, Ba, k0, r, rho);
        sg2 = fx_tail_exponent(&tl_) + (slong) ceil((double) j0 * l2rho) + 1;
        if (align)
            sg2 = FLINT_BITS * (sg2 >= 0 ? (sg2 + FLINT_BITS - 1) / FLINT_BITS : -((-sg2) / FLINT_BITS));

        /* the limbs of this group: fewer where the tail u d_k0 is small
           against the largest term */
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

        flint_mpn_zero(acc, xn2);

        /* sum_i kappa_i W^(j0+i): M_j 2^(E_j) in ulps 2^(sg2 - n2 B) */
        for (i = 0; i < r; i++)
        {
            slong jj = j0 + i;
            slong kap = PAj[i] * SBj[i] * sD;
            ulong kabs = FLINT_ABS(kap);
            int neg = (kap < 0) ^ (Wneg & (int) (jj & 1));

            fx_addmul_shifted(acc, xn2, Mp + jj * L, L, Ep[jj] - sg2 + FLINT_BITS * (n2 - L), kabs, neg, T);
            eacc += (double) kabs;
        }

        /* PA s */
        if (g < ng - 1)
        {
            slong sh = sg - sg2 + FLINT_BITS * (n2 - ns);

            fx_addmul_shifted(acc, xn2, sv, ns + 1, sh, PAabs, (PA < 0) ^ ssgn, T);
            eacc += (double) PAabs * (es * fx_pow2(sh) + 1.0);
        }

        /* s = acc / D */
        {
            int neg = (slong) acc[xn2 - 1] < 0;

            if (neg)
                mpn_neg(acc, acc, xn2);
            if (Dabs != 1)
                fx_div_1(sv, acc, xn2, Dabs);
            else
                flint_mpn_copyi(sv, acc, xn2);

            /* |s| < 2^(n2 B - 1) */
            if (sv[xn2 - 1] != 0 || (sv[xn2 - 2] >> (FLINT_BITS - 1)) != 0)
                return 0;

            ssgn = neg;
            es = eacc / (double) Dabs + 2.0;
            sg = sg2;
            ns = n2;
        }
    }

    /* S = s 2^(sg - ns B) */
    {
        slong sn = ns + 1;
        mag_t e1, e2;

        mag_init(e1);
        mag_init(e2);

        while (sn > 0 && sv[sn - 1] == 0)
            sn--;
        if (sn == 0)
            arf_zero(arb_midref(res));
        else
        {
            arf_set_mpn(arb_midref(res), sv, sn, ssgn);
            arf_mul_2exp_si(arb_midref(res), arb_midref(res), sg - ns * FLINT_BITS);
        }

        err = es;
        mag_set_d(e1, err * 1.01 + 1.0);
        mag_mul_2exp_si(e1, e1, sg - ns * FLINT_BITS);

        uk = fx_tail_uk(&tl_);
        mag_set_d(e2, uk.m * 1.01 / rho);
        mag_mul_2exp_si(e2, e2, uk.e);
        mag_mul(e2, e2, Rw);
        mag_add(e1, e1, e2);

        mag_swap(arb_radref(res), e1);

        mag_clear(e1);
        mag_clear(e2);
    }

    return arb_is_finite(res);
}

static void
fx_compute_w_real(arb_t W, const arb_t z, int reciprocal, ulong cnum, ulong cden, slong wp)
{
    if (reciprocal)
    {
        arb_mul_ui(W, z, cden, wp);
        arb_ui_div(W, cnum, W, wp);
    }
    else
    {
        arb_mul_ui(W, z, cnum, wp);
        if (cden != 1)
            arb_div_ui(W, W, cden, wp);
    }
}

/* Short sums (few limbs): Horner's rule over the groups (not broken at
   multiples of m) with a high product by W^r per group, the powers
   Wm^j, j <= rmax, as fixed-point numbers of xn = n + 1 limbs (one a
   guard limb) with the exponents j eW, and constant sizes: at 64 to 320
   bits 1.2 to 1.5 times faster than the rectangular splitting above,
   whose setup and per-group work cost more than they save on short
   sums.  s_i = sum_(k >= k_i) t_k / t_(k_i) has the unit 2^(sigma_i)
   above the bound of the tail; errors: each shifted power falls short
   by at most 1 ulp (the power itself by 2j + 2 units of its guard
   limb, below 2^(j - 65) D ulps, all of them below one ulp after the
   division), the high product by Wm^r by 2, its shift by 1, the
   division by 1, and the error of s_(i+1) enters with its factor.
   Returns 0 to leave the sum to the general code (a unit outside the
   range of the fixed point). */
FLINT_FORCE_INLINE int
fx_short_main(nn_ptr s, double * err, slong * sigma0, fx_xd * u0, slong xn, slong n, nn_srcptr Pw,
    const double * wmr, slong eW, int Wneg, double rho, const slong * Aa, const slong * Ba,
    const slong * bst, slong nb)
{
    ulong acc[FX_SHORT_LIMBS + 2], T[FX_SHORT_LIMBS + 2], H[FX_SHORT_LIMBS + 2];
    slong PAj[FX_RMAX + 1], SBj[FX_RMAX + 1];
    slong i, j, r, k0, sg = 0, sgprev = 0;
    double e1 = 0.0;
    int have_next = 0, sgn1 = 0;
    fx_tail_struct tl;

    fx_tail_init(&tl);
    for (i = nb - 1; i >= 0; i--)
    {
        double enum_ = 0.0;
        slong PA, D, sD;
        ulong Dabs;

        k0 = bst[i];
        r = bst[i + 1] - k0;

        /* the unit 2^sigma_i > 2 u_i */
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

        /* j = 0: kappa_0 = |D|, the power 1 = 2^(n FLINT_BITS - sigma_i) ulps */
        {
            slong pos = n * FLINT_BITS - sg;
            if (pos < 0 || pos >= xn * FLINT_BITS)
                return 0;
            ulong hi, lo;

            for (j = 0; j < xn; j++)
                acc[j] = 0;
            /* (|D| 2^pos < 2^(xn FLINT_BITS), pos <= n FLINT_BITS - 2) */
            umul_ppmm(hi, lo, Dabs, UWORD(1) << (pos % FLINT_BITS));
            acc[pos / FLINT_BITS] = lo;
            if (pos / FLINT_BITS + 1 < xn)
                acc[pos / FLINT_BITS + 1] = hi;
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

        /* the next group, PA W^r s_(i+1) */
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

            if (neg)
                mpn_neg(acc, acc, xn);
            if (Dabs != 1)
            {
                unsigned int norm = flint_clz(Dabs);
                ulong dinv = n_preinvert_limb_prenorm(Dabs << norm);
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
    *u0 = fx_tail_uk(&tl);
    return 1;
}

/* the short sums of the set (all sharing W); returns 1 (res set, ok 1 or
   0 in *ok) or 0 (to the general code) */
static int
fx_sum_short(arb_ptr res, int * ok, fx_series_struct * S, slong count, arb_t W, int reciprocal,
    const arb_t z, ulong Cnum, ulong Cden, slong wp, double rho, slong prec)
{
    slong c, i, n, xn, eW, rmax = 1;
    ulong s[FX_SHORT_LIMBS + 2], V[FX_SHORT_LIMBS + 2];
    ulong Pw[(FX_SHORT_LIMBS + 2) * (FX_RMAX + 1)];
    double wmr[FX_RMAX + 1];
    arf_t Wmid, t;
    mag_t Rw;
    int Wneg, done = 0;

    /* the groups, the limbs (as in the general code) */
    n = 2;
    for (c = 0; c < count; c++)
    {
        double eest;
        int e;

        if (!fx_groups(S[c].Aa, S[c].Ba, S[c].gst, &S[c].ng, &S[c].rmax, &S[c].amp, NULL, 0.0,
                S[c].ai, S[c].aq, S[c].alen, S[c].bi, S[c].bq, S[c].blen, S[c].N, 0, FX_RMAX))
        {
            *ok = 0;
            return 1;
        }
        eest = 8.0 * (double) (S[c].ng + 1) * (double) S[c].rmax * S[c].amp * (double) S[c].N;
        frexp(eest, &e);
        n = FLINT_MAX(n, (prec + 16 + e + FLINT_BITS - 1) / FLINT_BITS);
        rmax = FLINT_MAX(rmax, S[c].rmax);
    }
    if (n > FX_SHORT_LIMBS - 1)
        return 0;
    xn = n + 1;

    arf_init(Wmid);
    arf_init(t);
    mag_init(Rw);

    if (n * FLINT_BITS + 64 > wp && !arb_is_exact(W))
        fx_compute_w_real(W, z, reciprocal, Cnum, Cden, n * FLINT_BITS + 64);

    arf_set_round(Wmid, arb_midref(W), n * FLINT_BITS, ARF_RND_DOWN);
    arf_sub(t, arb_midref(W), Wmid, MAG_BITS, ARF_RND_UP);
    arf_get_mag(Rw, t);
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

    /* the powers Wm^j, j <= rmax, and upper bounds wmr[j] >= Wm^j */
    flint_mpn_zero(Pw, xn);
    flint_mpn_copyi(Pw + xn, V, xn);
    for (i = 2; i <= rmax; i++)
        flint_mpn_mulhigh_n(Pw + i * xn, Pw + (i - 1) * xn, V, xn);
    {
        double wd = fx_fraction_upper(V, xn);
        wmr[0] = 1.0;
        for (i = 1; i <= rmax; i++)
            wmr[i] = wmr[i - 1] * wd;
    }

    done = 1;
    *ok = 1;
    for (c = 0; c < count && *ok && done; c++)
    {
        double err;
        slong sigma0;
        fx_xd u0;
        int wn = Wneg ^ S[c].neg;

        switch (xn)
        {
            case 3: done = fx_short_main(s, &err, &sigma0, &u0, 3, 2, Pw, wmr, eW, wn, rho, S[c].Aa, S[c].Ba, S[c].gst, S[c].ng); break;
            case 4: done = fx_short_main(s, &err, &sigma0, &u0, 4, 3, Pw, wmr, eW, wn, rho, S[c].Aa, S[c].Ba, S[c].gst, S[c].ng); break;
            case 5: done = fx_short_main(s, &err, &sigma0, &u0, 5, 4, Pw, wmr, eW, wn, rho, S[c].Aa, S[c].Ba, S[c].gst, S[c].ng); break;
            default: done = fx_short_main(s, &err, &sigma0, &u0, xn, n, Pw, wmr, eW, wn, rho, S[c].Aa, S[c].Ba, S[c].gst, S[c].ng);
        }
        if (!done)
            break;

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
                arf_zero(arb_midref(res + c));
            else
            {
                arf_set_mpn(arb_midref(res + c), s, sn, neg);
                arf_mul_2exp_si(arb_midref(res + c), arb_midref(res + c), sigma0 - n * FLINT_BITS);
            }

            mag_set_d(e1, err * 1.01 + 1.0);
            mag_mul_2exp_si(e1, e1, sigma0 - n * FLINT_BITS);

            /* (u0 = sum_(k>=1) k d_k) */
            mag_set_d(e2, u0.m * 1.01 / rho);
            mag_mul_2exp_si(e2, e2, u0.e);
            mag_mul(e2, e2, Rw);
            mag_add(e1, e1, e2);

            mag_swap(arb_radref(res + c), e1);

            mag_clear(e1);
            mag_clear(e2);
            *ok = arb_is_finite(res + c);
        }
    }

cleanup:
    arf_clear(Wmid);
    arf_clear(t);
    mag_clear(Rw);
    return done;
}

int
_arb_hypgeom_sum_fmpq_arb_fxrs_multi(arb_ptr res, slong count,
    const fmpq * const * a, const slong * alen, const fmpq * const * b, const slong * blen,
    const int * negs, const arb_t z, int reciprocal, const slong * N, slong prec)
{
    slong c, j, n, L, eW, wp, m, Nmax, Em, Lm;
    ulong Cnum, Cden;
    double rho, l2rho, Rd, mm;
    slong * Ep = NULL;
    nn_ptr Mp = NULL, Mm = NULL, sv = NULL, acc = NULL, T = NULL;
    fx_series_struct * S;
    arb_t W;
    arf_t Wmid;
    mag_t Rw;
    int Wneg, ok = 0, taper, align, fold;
    TMP_INIT;

    if (count < 1 || !arb_is_finite(z))
        return 0;

    TMP_START;
    S = TMP_ALLOC(sizeof(fx_series_struct) * count);
    memset(S, 0, sizeof(fx_series_struct) * count);
    arb_init(W);
    arf_init(Wmid);
    mag_init(Rw);

    /* the parameters; W = w C with the factor of the first sum (its
       power of two with a short z, the odd parts going into A(k), B(k)),
       the others' factors relative to it into their A(k), B(k) */
    Nmax = 0;
    fold = !reciprocal && 4 * arf_bits(arb_midref(z)) <= prec;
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
    fx_compute_w_real(W, z, reciprocal, Cnum, Cden, wp);

    if (arb_is_zero(W))
    {
        for (c = 0; c < count; c++)
            arb_one(res + c);
        ok = 1;
        goto cleanup;
    }
    /* (|W| within 2^+-512: the doubles below stay in range) */
    if (!arb_is_finite(W) || arb_contains_zero(W)
        || COEFF_IS_MPZ(ARF_EXP(arb_midref(W))) || FLINT_ABS(ARF_EXP(arb_midref(W))) > 8 * FLINT_BITS)
        goto cleanup;

    rho = fabs(arf_get_d(arb_midref(W), ARF_RND_UP));
    Rd = mag_get_d(arb_radref(W));
    rho = (rho + Rd) * (1.0 + 1e-12);
    l2rho = log2(rho) + 1e-12;

    n = (prec + 16 + FLINT_BITS - 1) / FLINT_BITS;
    taper = (n >= FX_TAPER_LIMBS);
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
    if (n < FX_SHORT_LIMBS && fx_sum_short(res, &ok, S, count, W, reciprocal, z, Cnum, Cden, wp, rho, prec))
        goto cleanup;

    /* the groups of each sum; the limbs for the largest error estimate */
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

            /* (n for the error, about 8 r ulps per group, times amp, times
               2^sigma_0 <= 4 N 2^(log2 max term), below 2^(log2 max term -
               prec - 12)) */
            eest = 8.0 * (double) (S[c].ng + 1) * (double) S[c].rmax * S[c].amp * (double) Nc;
            frexp(eest, &e);
            nmax = FLINT_MAX(nmax, (prec + 16 + e + FLINT_BITS - 1) / FLINT_BITS);

            /* (the largest term, approximately, from the starts of the
               groups; lg[ng] is that of t_N, outside the sum) */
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

    if (n * FLINT_BITS + 64 > wp && !arb_is_exact(W))
    {
        wp = n * FLINT_BITS + 64;
        fx_compute_w_real(W, z, reciprocal, Cnum, Cden, wp);
    }

    arf_set_round(Wmid, arb_midref(W), n * FLINT_BITS, ARF_RND_DOWN);
    arf_sub(arb_midref(W), arb_midref(W), Wmid, MAG_BITS, ARF_RND_UP);
    arf_get_mag(Rw, arb_midref(W));
    mag_add(Rw, Rw, arb_radref(W));
    if (!(fabs(arf_get_d(Wmid, ARF_RND_UP)) + mag_get_d(Rw) <= rho))
        goto cleanup;

    eW = ARF_EXP(Wmid);
    Wneg = ARF_SGNBIT(Wmid);

    /* the normalised powers M_j 2^(E_j), j <= m: M_0 2^E_0 = (1/2) 2^1 */
    Mp = TMP_ALLOC(sizeof(ulong) * (L + 1) * (m + 1));
    Ep = TMP_ALLOC(sizeof(slong) * (m + 1));
    flint_mpn_zero(Mp, L);
    Mp[L - 1] = UWORD(1) << (FLINT_BITS - 1);
    Ep[0] = 1;
    {
        nn_srcptr wp2;
        slong wn;
        ARF_GET_MPN_READONLY(wp2, wn, Wmid);
        flint_mpn_zero(Mp + L, L);
        flint_mpn_copyi(Mp + L + L - wn, wp2, wn);
        Ep[1] = eW;
    }
    for (j = 2; j <= m; j++)
    {
        slong e;
        if (j % 2 == 0)
        {
            e = fx_mulhigh_short_normalised(Mp + j * L, Mp + (j / 2) * L, Mp + (j / 2) * L, L);
            Ep[j] = 2 * Ep[j / 2] - e;
        }
        else
        {
            e = fx_mulhigh_short_normalised(Mp + j * L, Mp + (j - 1) * L, Mp + L, L);
            Ep[j] = Ep[j - 1] + Ep[1] - e;
        }
    }

    /* W^m = M 2^Em for the start of a block, normalised (aligned, its
       truncation to the limbs of s would cost up to FLINT_BITS - 1 bits;
       the shift of s in the group after it is then not an offset) */
    Lm = L;
    Em = Ep[m];
    Mm = TMP_ALLOC(sizeof(ulong) * L);
    flint_mpn_copyi(Mm, Mp + m * L, L);
    if (align)
    {
        nn_ptr P = TMP_ALLOC(sizeof(ulong) * (L + 1) * (m + 1));
        fx_align_powers(P, Mp, Ep, m, L);
        Mp = P;
        L++;
    }

    /* mm >= M_m */
    mm = fx_fraction_upper(Mm, Lm);

    sv = TMP_ALLOC(sizeof(ulong) * (4 * n + 8));
    acc = sv + (n + 2);
    T = acc + (n + 2);

    ok = 1;
    for (c = 0; c < count && ok; c++)
        ok = fx_horner(res + c, S + c, Mp, Ep, L, Mm, Lm, Em, mm, Wneg, m, n, taper, align,
            rho, l2rho, Rw, sv, acc, T);

cleanup:
    TMP_END;
    arb_clear(W);
    arf_clear(Wmid);
    mag_clear(Rw);
    return ok;
}

int
_arb_hypgeom_sum_fmpq_arb_fxrs(arb_t res, const fmpq * a, slong alen, const fmpq * b, slong blen,
    const arb_t z, int reciprocal, slong N, slong prec)
{
    return _arb_hypgeom_sum_fmpq_arb_fxrs_multi(res, 1, &a, &alen, &b, &blen, NULL, z, reciprocal, &N, prec);
}
