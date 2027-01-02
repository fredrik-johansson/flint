/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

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

int
_arb_hypgeom_sum_fmpq_arb_fxrs(arb_t res, const fmpq * a, slong alen, const fmpq * b, slong blen,
    const arb_t z, int reciprocal, slong N, slong prec)
{
    slong i, j, n, L, eW, wp, ng, m, cnum, cden, rmax, g, sg, ns;
    double rho, l2rho, Rd, err, eest, amp, lmax, es, mm;
    fx_xd u, uk;
    slong ai[4], aq[4], bi[4], bq[4], alen2 = alen, blen2 = blen;
    slong *Aa = NULL, *Ba = NULL, *gst = NULL, *Ep = NULL;
    double * lg = NULL;
    nn_ptr Mp = NULL, Mm = NULL, sv = NULL, acc = NULL, T = NULL;
    slong Em, Lm;
    arb_t W;
    arf_t Wmid;
    mag_t Rw;
    int Wneg, ssgn, ok = 0, taper, align;

    if (N <= 2 || !arb_is_finite(z))
        return 0;

    if (!fx_params(ai, aq, bi, bq, &cnum, &cden, a, alen, b, blen, N))
        return 0;

    /* with a short z, the odd parts of cnum and cden go into A(k) and
       B(k), so that W and its powers stay short */
    if (!reciprocal && 4 * arf_bits(arb_midref(z)) <= prec)
        fx_fold(ai, aq, &alen2, bi, bq, &blen2, &cnum, &cden, N, 16);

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
    /* (|W| within 2^+-512: the doubles below stay in range) */
    if (!arb_is_finite(W) || arb_contains_zero(W)
        || COEFF_IS_MPZ(ARF_EXP(arb_midref(W))) || FLINT_ABS(ARF_EXP(arb_midref(W))) > 8 * FLINT_BITS)
        goto cleanup;

    rho = fabs(arf_get_d(arb_midref(W), ARF_RND_UP));
    Rd = mag_get_d(arb_radref(W));
    rho = (rho + Rd) * (1.0 + 1e-12);
    l2rho = log2(rho) + 1e-12;

    /* the limbs, the powers */
    n = (prec + 16 + FLINT_BITS - 1) / FLINT_BITS;
    taper = (n >= FX_TAPER_LIMBS);
    m = FLINT_MAX(2, n_sqrt(N));

    Aa = flint_malloc(sizeof(slong) * N);
    Ba = flint_malloc(sizeof(slong) * N);
    gst = flint_malloc(sizeof(slong) * (N + 1));
    if (taper)
        lg = flint_malloc(sizeof(double) * (N + 1));

    if (!fx_groups(Aa, Ba, gst, &ng, &rmax, &amp, lg, l2rho, ai, aq, alen2, bi, bq, blen2, N, m, FX_RMAX))
        goto cleanup;

    /* (n for the error, about 8 r ulps per group, times amp, times
       2^sigma_0 <= 4 N 2^(log2 max term), below 2^(log2 max term - prec
       - 12)) */
    {
        int e;
        eest = 8.0 * (double) (ng + 1) * (double) rmax * amp * (double) N;
        frexp(eest, &e);
        n = (prec + 16 + e + FLINT_BITS - 1) / FLINT_BITS;
        n = FLINT_MAX(n, 2);
        align = (n >= FX_ALIGN_LIMBS);
        n += align;
    }
    L = n + 2;

    /* (the largest term, approximately, from the starts of the groups;
       lg[ng] is that of t_N, outside the sum) */
    lmax = 0.0;
    if (taper)
        for (g = 0; g < ng; g++)
            lmax = FLINT_MAX(lmax, lg[g]);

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

    /* the normalised powers M_j 2^(E_j), j <= m: M_0 2^E_0 = (1/2) 2^1 */
    Mp = flint_malloc(sizeof(ulong) * L * (m + 1));
    Ep = flint_malloc(sizeof(slong) * (m + 1));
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
        slong c;
        if (j % 2 == 0)
        {
            c = fx_mulhigh_short_normalised(Mp + j * L, Mp + (j / 2) * L, Mp + (j / 2) * L, L);
            Ep[j] = 2 * Ep[j / 2] - c;
        }
        else
        {
            c = fx_mulhigh_short_normalised(Mp + j * L, Mp + (j - 1) * L, Mp + L, L);
            Ep[j] = Ep[j - 1] + Ep[1] - c;
        }
    }

    /* W^m = M 2^Em for the start of a block, normalised (aligned, its
       truncation to the limbs of s would cost up to FLINT_BITS - 1 bits;
       the shift of s in the group after it is then not an offset) */
    Lm = L;
    Em = Ep[m];
    Mm = flint_malloc(sizeof(ulong) * L);
    flint_mpn_copyi(Mm, Mp + m * L, L);
    if (align)
    {
        nn_ptr P = fx_align_powers(Mp, Ep, m, L);
        flint_free(Mp);
        Mp = P;
        L++;
    }

    /* mm >= M_m */
    mm = fx_fraction_upper(Mm, Lm);

    sv = flint_malloc(sizeof(ulong) * (n + 2));
    acc = flint_malloc(sizeof(ulong) * (n + 2));
    T = flint_malloc(sizeof(ulong) * (2 * n + 4));

    /* Horner's rule from the last group; s (ns + 1 limbs, sign ssgn,
       unit 2^sg), its error es in ulps; u, uk the bounds of T_k and of
       sum_(l >= k) l d_l / d_k */
    u = uk = fx_xd_set_d(0.0);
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
        fx_tail_group(&u, &uk, Aa, Ba, k0, r, rho);
        sg2 = fx_xd_exponent(u) + (slong) ceil((double) j0 * l2rho) + 1;
        if (align)
            sg2 = FLINT_BITS * (sg2 >= 0 ? (sg2 + FLINT_BITS - 1) / FLINT_BITS : -((-sg2) / FLINT_BITS));

        /* the limbs of this group: fewer where the tail u d_k0 is small
           against the largest term */
        n2 = n;
        if (taper)
        {
            double tl = lmax - (lg[g] + (double) fx_xd_exponent(u));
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
            {
                fx_div_1(sv, acc, xn2, Dabs);
            }
            else
                flint_mpn_copyi(sv, acc, xn2);

            /* |s| < 2^(n2 B - 1) */
            if (sv[xn2 - 1] != 0 || (sv[xn2 - 2] >> (FLINT_BITS - 1)) != 0)
                goto cleanup;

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

        mag_set_d(e2, uk.m * 1.01 / rho);
        mag_mul_2exp_si(e2, e2, uk.e);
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
    flint_free(gst);
    flint_free(lg);
    flint_free(Mp);
    flint_free(Mm);
    flint_free(Ep);
    flint_free(sv);
    flint_free(acc);
    flint_free(T);
    arb_clear(W);
    arf_clear(Wmid);
    mag_clear(Rw);
    return ok;
}
