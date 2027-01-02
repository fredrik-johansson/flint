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

int
_acb_hypgeom_sum_fmpq_acb_fxrs(acb_t res, const fmpq * a, slong alen, const fmpq * b, slong blen,
    const acb_t z, int reciprocal, slong N, slong prec)
{
    slong i, j, n, L, wp, ng, m, cnum, cden, rmax, g, sg, ns, E1;
    double rho, l2rho, err, eest, amp, u, uk, lmax, es, mm;
    slong ai[3], aq[3], bi[3], bq[3];
    slong *Aa = NULL, *Ba = NULL, *gst = NULL, *Ep = NULL;
    int *Rs = NULL, *Is = NULL;
    double * lg = NULL;
    nn_ptr Rm = NULL, Im = NULL, sr = NULL, si = NULL, ar = NULL, ai_ = NULL, T = NULL, H1 = NULL, H2 = NULL;
    acb_t W;
    mag_t Rw, t;
    int srs, sis, ok = 0, taper;

    if (N <= 2 || !acb_is_finite(z))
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
    l2rho = log2(rho) + 1e-12;

    n = (prec + 16 + FLINT_BITS - 1) / FLINT_BITS;
    taper = (n >= FX_TAPER_LIMBS_C);
    m = FLINT_MAX(2, n_sqrt(N));

    Aa = flint_malloc(sizeof(slong) * N);
    Ba = flint_malloc(sizeof(slong) * N);
    gst = flint_malloc(sizeof(slong) * (N + 1));
    if (taper)
        lg = flint_malloc(sizeof(double) * (N + 1));

    if (!fx_groups(Aa, Ba, gst, &ng, &rmax, &amp, lg, l2rho, ai, aq, alen, bi, bq, blen, N, m, FX_RMAX))
        goto cleanup;

    {
        int e;
        eest = 16.0 * (double) (ng + 1) * (double) rmax * amp * (double) N;
        frexp(eest, &e);
        n = (prec + 16 + e + FLINT_BITS - 1) / FLINT_BITS;
        n = FLINT_MAX(n, 2);
    }
    L = n + 2;

    lmax = 0.0;
    if (taper)
        for (g = 0; g < ng; g++)
            lmax = FLINT_MAX(lmax, lg[g]);

    if (n * FLINT_BITS + 64 > wp && !acb_is_exact(W))
    {
        wp = n * FLINT_BITS + 64;
        fx_compute_w(W, z, reciprocal, cnum, cden, wp);
    }

    /* the powers: P_0 = 1 = (1/4) 2^2, P_1 the parts of W with E_1 one
       more than the larger exponent (parts below 1/2, the larger at least
       1/4) */
    Rm = flint_malloc(sizeof(ulong) * L * (m + 1));
    Im = flint_malloc(sizeof(ulong) * L * (m + 1));
    Ep = flint_malloc(sizeof(slong) * (m + 1));
    Rs = flint_malloc(sizeof(int) * (m + 1));
    Is = flint_malloc(sizeof(int) * (m + 1));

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
        slong c;
        if (j % 2 == 0)
        {
            c = fx_cmul(Rm + j * L, Rs + j, Im + j * L, Is + j, Rm + (j / 2) * L, Rs[j / 2],
                Im + (j / 2) * L, Is[j / 2], NULL, 0, NULL, 0, 1, L);
            Ep[j] = 2 * Ep[j / 2] - c;
        }
        else
        {
            c = fx_cmul(Rm + j * L, Rs + j, Im + j * L, Is + j, Rm + (j - 1) * L, Rs[j - 1],
                Im + (j - 1) * L, Is[j - 1], Rm + L, Rs[1], Im + L, Is[1], 0, L);
            Ep[j] = Ep[j - 1] + Ep[1] - c;
        }
    }
    /* mm >= |R_m + i I_m| */
    {
        double x = (double) Rm[m * L + L - 1] * ldexp(1.0, -FLINT_BITS) + ldexp(1.0, -50);
        double y = (double) Im[m * L + L - 1] * ldexp(1.0, -FLINT_BITS) + ldexp(1.0, -50);
        mm = sqrt(x * x + y * y) * (1.0 + 1e-15);
    }

    sr = flint_malloc(sizeof(ulong) * (n + 2));
    si = flint_malloc(sizeof(ulong) * (n + 2));
    ar = flint_malloc(sizeof(ulong) * (n + 2));
    ai_ = flint_malloc(sizeof(ulong) * (n + 2));
    T = flint_malloc(sizeof(ulong) * (n + 2));
    H1 = flint_malloc(sizeof(ulong) * (n + 2));
    H2 = flint_malloc(sizeof(ulong) * (n + 2));

    u = uk = 0.0;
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
            nn_srcptr Rt = Rm + m * L + L - q, It = Im + m * L + L - q;
            int t1, t2;

            fx_mulhigh_short(H1, sr, Rt, q);
            fx_mulhigh_short(H2, si, It, q);
            fx_sm_add(ar, &t1, H1, srs ^ Rs[m], H2, 1 ^ sis ^ Is[m], q);
            fx_mulhigh_short(H1, sr, It, q);
            fx_mulhigh_short(H2, si, Rt, q);
            fx_sm_add(ai_, &t2, H1, srs ^ Is[m], H2, sis ^ Rs[m], q);
            flint_mpn_copyi(sr, ar, q);
            flint_mpn_copyi(si, ai_, q);
            srs = t1;
            sis = t2;
            sg += Ep[m];
            es = es * mm + 4.0 * FX_SQRT2 + 1.0;
        }

        {
            double sm = 0.0, sk = 0.0, Q = 1.0;
            for (i = 0; i < r; i++)
            {
                sm += Q;
                sk += (double) (k0 + i) * Q;
                Q *= rho * fabs((double) Aa[k0 + i]) / fabs((double) Ba[k0 + i]);
            }
            u = sm + Q * u;
            uk = sk + Q * uk;
            if (!(u < 1e290) || !(uk < 1e290))
                goto cleanup;
            sg2 = fx_exponent(u * (1.0 + 1e-10)) + (slong) ceil((double) j0 * l2rho) + 1;
        }

        n2 = n;
        if (taper)
        {
            double tl = lmax - (lg[g] + (double) fx_exponent(u));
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
            int kneg = (kap < 0);

            sh = Ep[jj] - sg2 + FLINT_BITS * (n2 - L);
            fx_shift2(T, xn2, Rm + jj * L, L, sh);
            fx_addmul_v(ar, T, xn2, kabs, kneg ^ Rs[jj]);
            if (jj != 0)
            {
                fx_shift2(T, xn2, Im + jj * L, L, sh);
                fx_addmul_v(ai_, T, xn2, kabs, kneg ^ Is[jj]);
            }
            eacc += FX_SQRT2 * (double) kabs;
        }

        if (g < ng - 1)
        {
            slong sh = sg - sg2 + FLINT_BITS * (n2 - ns);
            int pneg = (PA < 0);

            fx_shift2(T, xn2, sr, ns + 1, sh);
            fx_addmul_v(ar, T, xn2, PAabs, pneg ^ srs);
            fx_shift2(T, xn2, si, ns + 1, sh);
            fx_addmul_v(ai_, T, xn2, PAabs, pneg ^ sis);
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
                unsigned int norm = flint_clz(Dabs);
                ulong dinv = n_preinvert_limb_prenorm(Dabs << norm);
                flint_mpn_divrem_1_preinv(sr, ar, xn2, Dabs, dinv, norm);
                flint_mpn_divrem_1_preinv(si, ai_, xn2, Dabs, dinv, norm);
            }
            else
            {
                flint_mpn_copyi(sr, ar, xn2);
                flint_mpn_copyi(si, ai_, xn2);
            }
            if (sr[xn2 - 1] != 0 || (sr[xn2 - 2] >> (FLINT_BITS - 1)) != 0
                || si[xn2 - 1] != 0 || (si[xn2 - 2] >> (FLINT_BITS - 1)) != 0)
                goto cleanup;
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

        mag_set_d(e2, uk * 1.01 / rho);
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
    flint_free(gst);
    flint_free(lg);
    flint_free(Rm);
    flint_free(Im);
    flint_free(Ep);
    flint_free(Rs);
    flint_free(Is);
    flint_free(sr);
    flint_free(si);
    flint_free(ar);
    flint_free(ai_);
    flint_free(T);
    flint_free(H1);
    flint_free(H2);
    acb_clear(W);
    mag_clear(Rw);
    mag_clear(t);
    return ok;
}
