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
#include "fmpz.h"
#include "arb.h"
#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/*
    The rectangular splitting in fixed point of arb_hypgeom_sum_fmpq_arb
    (arb_hypgeom/sum_fmpq_arb_fxrs.c, which see) for a complex w: W = w
    cnum / cden with the midpoint as (Wr + i Wi) 2^eW, |Wr|, |Wi| < 1/2
    (eW one more than the larger exponent of the parts, so that |W| 2^-eW
    is in [1/4, 1/sqrt(2))), rounded to n + 1 limbs each (the rest into
    R), the powers of W 2^-eW as pairs of fixed-point numbers with signs,
    and the same blocks, bounds u_i and units 2^sigma_i (|s_i| <= u_i
    bounds both parts of s_i).  Per term the shifted real and imaginary
    parts of a power times the word kappa_j into two accumulators, per
    block four high products by the power W^r, two multiplications by a
    word for each part, and two divisions by a word.

    Errors, in ulps of s_i, bounding the modulus of the error (so that the
    error of s_(i+1) enters times |P| for the power P = (W 2^-eW)^r, not
    |Re P| + |Im P|, which would compound by up to sqrt(2) per block), as
    for the real case: the shifted parts fall short by at most 1 each,
    sqrt(2) as a modulus (the errors of the powers, 4j units of their
    guard limb, times 4^j for |W| 2^-eW >= 1/4, are negligible after the
    division for the at most 16 terms of a block), the high products by 2
    in each part and their shifts by 1, the division by 1.
*/

#define FX_RMAX_C 16
#define FX_SQRT2 1.4142135623730952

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

/* the blocks from the last one; returns 0 on failure */
FLINT_FORCE_INLINE int
fx_rs_main_c(nn_ptr sr, nn_ptr si, double * err, slong * sigma0, double * u0, slong xn, slong n,
    nn_srcptr Pr, nn_srcptr Pi, const int * Prs, const int * Pis, const double * cw,
    slong eW, double rho, const slong * Aa, const slong * Ba, const slong * bst, slong nb)
{
    ulong ar[FX_MAX_LIMBS + 2], ai_[FX_MAX_LIMBS + 2], T[FX_MAX_LIMBS + 2], H[FX_MAX_LIMBS + 2];
    slong PAj[FX_RMAX_C + 1], SBj[FX_RMAX_C + 1];
    slong i, j, r, k0, sg = 0, sgprev = 0;
    int srs = 0, sis = 0;
    double e1 = 0.0, u = 0.0, uk = 0.0;
    int have_next = 0;

    for (i = nb - 1; i >= 0; i--)
    {
        double er = 0.0, ei = 0.0;   /* (the terms of the modulus and of the parts) */
        slong PA, D, sD;
        ulong Dabs, PAabs;

        k0 = bst[i];
        r = bst[i + 1] - k0;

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
        PAabs = FLINT_ABS(PA);

        for (j = 0; j < xn; j++)
            ar[j] = ai_[j] = 0;

        /* j = 0: |D| times 1 in the real part */
        {
            slong pos = n * FLINT_BITS - sg;
            if (pos < 0 || pos >= xn * FLINT_BITS)
                return 0;
            for (j = 0; j < xn; j++)
                T[j] = 0;
            T[pos / FLINT_BITS] = UWORD(1) << (pos % FLINT_BITS);
            fx_addmul_1(ar, T, xn, Dabs, 0);
        }

        for (j = 1; j < r; j++)
        {
            slong kap = PAj[j] * SBj[j] * sD;
            ulong kabs = FLINT_ABS(kap);
            int kneg = (kap < 0);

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
            int pneg = (PA < 0);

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
            unsigned int norm;
            ulong dinv;

            if (nr)
                mpn_neg(ar, ar, xn);
            if (ni)
                mpn_neg(ai_, ai_, xn);
            if (Dabs != 1)
            {
                norm = flint_clz(Dabs);
                dinv = n_preinvert_limb_prenorm(Dabs << norm);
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
    *u0 = uk;
    return 1;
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

int
_acb_hypgeom_sum_fmpq_acb_fxrs(acb_t res, const fmpq * a, slong alen, const fmpq * b, slong blen,
    const acb_t z, int reciprocal, slong N, slong prec)
{
    slong i, n, eW, xn, wp, nb, sigma0, cnum, cden, rmax;
    double rho, err, eest, amp, u0, vmag;
    slong ai[3], aq[3], bi[3], bq[3];
    slong *Aa = NULL, *Ba = NULL, *bst = NULL;
    acb_t W;
    mag_t Rw, t;
    ulong sr[FX_MAX_LIMBS + 2], si[FX_MAX_LIMBS + 2];
    nn_ptr Pr = NULL, Pi = NULL;
    int Prs[FX_RMAX_C + 1], Pis[FX_RMAX_C + 1];
    double cw[FX_RMAX_C + 1];
    int ok = 0;

    if (N <= 2 || prec > 1024 || !acb_is_finite(z))
        return 0;

    if (!fx_params(ai, aq, bi, bq, &cnum, &cden, a, alen, b, blen, N))
        return 0;

    acb_init(W);
    mag_init(Rw);
    mag_init(t);

    wp = prec + 128;
    fx_compute_w(W, z, reciprocal, cnum, cden, wp);

    if (acb_is_zero(W))
    {
        acb_one(res);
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

    Aa = flint_malloc(sizeof(slong) * N);
    Ba = flint_malloc(sizeof(slong) * N);
    bst = flint_malloc(sizeof(slong) * (N + 1));

    if (!fx_blocks(Aa, Ba, bst, &nb, &rmax, &amp, ai, aq, alen, bi, bq, blen, N, FX_RMAX_C))
        goto cleanup;

    {
        int e;
        eest = 16.0 * (double) (nb + 1) * (double) rmax * amp * (double) N;
        frexp(eest, &e);
        n = (prec + 16 + e + FLINT_BITS - 1) / FLINT_BITS;
    }
    n = FLINT_MAX(n, 2);
    if (n + 1 > FX_MAX_LIMBS)
        goto cleanup;
    xn = n + 1;

    if (n * FLINT_BITS + 64 > wp && !acb_is_exact(W))
    {
        wp = n * FLINT_BITS + 64;
        fx_compute_w(W, z, reciprocal, cnum, cden, wp);
    }

    /* eW: |Re|, |Im| < 2^(eW - 1); the parts of W 2^-eW truncated to xn
       limbs (V of the powers), their errors and the radius into R */
    {
        slong er = arf_is_zero(arb_midref(acb_realref(W))) ? WORD_MIN : ARF_EXP(arb_midref(acb_realref(W)));
        slong ei = arf_is_zero(arb_midref(acb_imagref(W))) ? WORD_MIN : ARF_EXP(arb_midref(acb_imagref(W)));
        eW = FLINT_MAX(er, ei) + 1;
    }

    Pr = flint_malloc(sizeof(ulong) * xn * (rmax + 1));
    Pi = flint_malloc(sizeof(ulong) * xn * (rmax + 1));
    flint_mpn_zero(Pr, xn);
    flint_mpn_zero(Pi, xn);
    Prs[0] = Pis[0] = 0;
    Prs[1] = fx_part(Pr + xn, arb_midref(acb_realref(W)), xn, eW);
    Pis[1] = fx_part(Pi + xn, arb_midref(acb_imagref(W)), xn, eW);

    /* R: the radii and 2 2^(eW - xn FLINT_BITS) for the truncations */
    mag_hypot(Rw, arb_radref(acb_realref(W)), arb_radref(acb_imagref(W)));
    mag_one(t);
    mag_mul_2exp_si(t, t, eW - xn * FLINT_BITS + 1);
    mag_add(Rw, Rw, t);
    {
        double wr = fabs(arf_get_d(arb_midref(acb_realref(W)), ARF_RND_UP));
        double wi = fabs(arf_get_d(arb_midref(acb_imagref(W)), ARF_RND_UP));
        if (!(sqrt(wr * wr + wi * wi) * (1.0 + 1e-15) + mag_get_d(Rw) <= rho))
            goto cleanup;
        vmag = ldexp(sqrt(wr * wr + wi * wi), (int) -eW) * (1.0 + 1e-14) + ldexp(1.0, -60);
    }

    /* the powers (W 2^-eW)^j, j <= rmax, and cw[j] >= their modulus (with
       the errors of the computed ones) */
    {
        ulong p1[FX_MAX_LIMBS + 2], p2[FX_MAX_LIMBS + 2];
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
        {
            double pw = 1.0;
            for (i = 1; i <= rmax; i++)
            {
                pw *= vmag;
                cw[i] = pw * (1.0 + 1e-12) + ldexp(1.0, -50);
            }
        }
    }

    switch (xn)
    {
        case 3: ok = fx_rs_main_c(sr, si, &err, &sigma0, &u0, 3, 2, Pr, Pi, Prs, Pis, cw, eW, rho, Aa, Ba, bst, nb); break;
        case 4: ok = fx_rs_main_c(sr, si, &err, &sigma0, &u0, 4, 3, Pr, Pi, Prs, Pis, cw, eW, rho, Aa, Ba, bst, nb); break;
        case 5: ok = fx_rs_main_c(sr, si, &err, &sigma0, &u0, 5, 4, Pr, Pi, Prs, Pis, cw, eW, rho, Aa, Ba, bst, nb); break;
        default: ok = fx_rs_main_c(sr, si, &err, &sigma0, &u0, xn, n, Pr, Pi, Prs, Pis, cw, eW, rho, Aa, Ba, bst, nb);
    }
    if (!ok)
        goto cleanup;

    {
        mag_t e1, e2;

        mag_init(e1);
        mag_init(e2);

        fx_part_out(acb_realref(res), sr, xn, n, sigma0);
        fx_part_out(acb_imagref(res), si, xn, n, sigma0);

        mag_set_d(e1, err * 1.01 + 1.0);
        mag_mul_2exp_si(e1, e1, sigma0 - n * FLINT_BITS);

        /* the perturbation R sum_(k>=1) k d_k / rho */
        mag_set_d(e2, u0 * 1.01 / rho);
        mag_mul(e2, e2, Rw);
        mag_add(e1, e1, e2);

        mag_set(arb_radref(acb_realref(res)), e1);
        mag_set(arb_radref(acb_imagref(res)), e1);

        mag_clear(e1);
        mag_clear(e2);
        ok = acb_is_finite(res);
    }

cleanup:
    flint_free(Aa);
    flint_free(Ba);
    flint_free(bst);
    flint_free(Pr);
    flint_free(Pi);
    acb_clear(W);
    mag_clear(Rw);
    mag_clear(t);
    return ok;
}
