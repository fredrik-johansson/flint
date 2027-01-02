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
#include "fmpq.h"
#include "arb.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

/*
    The sum S = sum_(k<N) t_k, t_0 = 1, t_(k+1) = t_k w A(k) / B(k), of
    arb_hypgeom_sum_fmpq_arb with rational parameters of small numerators
    and denominators, in fixed point on limb arrays (no normalisation or
    ball arithmetic per term), for a real w at modest precision.

    Write the parameters as a_l = alpha_l / delta_l and b_l = beta_l /
    gamma_l: then A(k) = prod (alpha_l + delta_l k), B(k) = prod (beta_l +
    gamma_l k) are integers of one word (by finite differences, exact),
    and w is taken as W = w prod gamma_l / prod delta_l.  The midpoint of
    W is rounded to n limbs, +-Wm 2^eW with Wm in [1/2, 1) (the rest of W
    and its radius R enter as a perturbation, below).  The terms are
    fixed-point numbers with the unit 2^E above the largest term, n
    fraction limbs (ulp u = 2^E B^-n) and one integral limb for the
    delayed divisions: in a chunk of r <= 32 terms from t_k, with D_i =
    |B(k)| ... |B(k+i-1)| < 2^d (d = FX_D_BITS = FLINT_BITS - 7),

        X_0 = |t_k|,  X_(i+1) = X_i |W| |A(k+i)|    (= |t_(k+i+1)| D_(i+1)),
        acc_i = (acc_(i-1) + s_i X_i) |B(k+i)|       (two's complement),

    with the signs s_i of the terms, so that the chunk adds acc_(r-1) / D_r
    to S and starts the next one at X_r / D_r: one product by W (a
    balanced high product), two multiplications by a word and an
    addition per term, two divisions by a word with a shared inverse per
    chunk.  As |t| <= 2^(E-1), X < 2^E 2^(d-1) and |acc| < 2^E 2^(d+4)
    fit in n + 1 limbs (with the sign).

    Errors, in ulps: the product by W falls short by at most 3 (the
    truncations of the shift of X and of the high product), times |A|
    after it, the divisions by at most 1.  An error of X then propagates
    with the factor |W| A / |B| of the terms, so that the error of t_k is
    at most c sum_(j<=k) d_k / d_j <= c (k + 1) d_k / m_k, with c = max (3
    |A(j)| + 1), magnitudes d_k >= |t_k| (those of rho >= |W| + R) and
    their prefix minima m_k, and the chunks add their terms without
    further error; the sum of these bounds (computed in double precision
    in a pass over the magnitudes before the sum, rounded up by a final
    factor) bounds the error of S.  The same pass gives the unit 2^E, the
    number of limbs n for the precision (the errors of the terms below
    the largest are amplified by the growth of the terms: n covers their
    bound), and sum_(k >= 1) k d_k / rho, whose product with R bounds the
    perturbation of the sum.  Returns 0 if some parameter, A(k) or B(k)
    is too large, or the magnitudes leave the range of the representation
    (the caller uses the other methods then).
*/

/* the parameters (numerator, denominator) within this */
#define FX_PARAM_BITS 24
#define FX_MAX_LIMBS 20
/* the bits of the products of the factors B in a chunk */
#define FX_D_BITS (FLINT_BITS - 7)

/* the largest |numerator + denominator k| for k < N, as a double */
static double
fx_factor_max(const fmpq * p, slong N)
{
    double v0 = fabs((double) *fmpq_numref(p));
    double v1 = fabs((double) *fmpq_numref(p) + (double) *fmpq_denref(p) * (double) (N - 1));
    return FLINT_MAX(v0, v1);
}

/* the values and finite differences of prod (num_l + den_l k), len <= 3,
   at k = 0: f[0] = P(0), f[j] = Delta^j P(0) */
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

/* the next value: f[0] = P(k + 1), ... */
FLINT_FORCE_INLINE void
fx_step(slong * f)
{
    f[0] += f[1];
    f[1] += f[2];
    f[2] += f[3];
}

/* limb loops, inlined (and unrolled for the constant sizes below) */
FLINT_FORCE_INLINE void
fx_add_n(nn_ptr r, nn_srcptr x, slong n)
{
    ulong cy = 0, t;
    slong i;
    for (i = 0; i < n; i++)
    {
        t = x[i] + cy;
        cy = (t < cy);
        r[i] += t;
        cy += (r[i] < t);
    }
}

FLINT_FORCE_INLINE void
fx_sub_n(nn_ptr r, nn_srcptr x, slong n)
{
    ulong bw = 0, t, u;
    slong i;
    for (i = 0; i < n; i++)
    {
        t = x[i] + bw;
        bw = (t < bw);
        u = r[i];
        r[i] = u - t;
        bw += (u < t);
    }
}

FLINT_FORCE_INLINE void
fx_mul_1(nn_ptr r, nn_srcptr x, slong n, ulong c)
{
    ulong cy = 0, hi, lo;
    slong i;
    for (i = 0; i < n; i++)
    {
        umul_ppmm(hi, lo, x[i], c);
        lo += cy;
        hi += (lo < cy);
        r[i] = lo;
        cy = hi;
    }
}

/* the terms and chunks (see above): X, acc, S of xn limbs, the product
   by W of m limbs; returns 0 if a factor B does not fit */
FLINT_FORCE_INLINE int
fx_main(nn_ptr S, nn_ptr X, nn_srcptr V, slong xn, slong m, slong eW, int Wneg,
    slong * fa, slong * fb, slong N)
{
    ulong acc[FX_MAX_LIMBS + 2], P[2 * FX_MAX_LIMBS + 12], T[FX_MAX_LIMBS + 2];
    slong k, r, qq, ss;
    int tsign = 0;

    if (eW <= 0)
    {
        qq = (-eW) / FLINT_BITS;
        ss = (-eW) % FLINT_BITS;
    }
    else
    {
        qq = eW / FLINT_BITS;
        ss = eW % FLINT_BITS;
    }

    k = 0;
    while (k < N)
    {
        ulong D = 1, hi, lo;
        slong i;

        for (i = 0; i < xn; i++)
            acc[i] = 0;
        r = 0;

        /* terms k + r of the chunk while D |B(k + r)| < 2^d, r <= 32 */
        while (1)
        {
            slong Bs = fb[0], As = fa[0];
            ulong Babs = FLINT_ABS(Bs), Aabs;

            umul_ppmm(hi, lo, D, Babs);
            if (hi != 0 || (lo >> FX_D_BITS) != 0 || r >= 32)
            {
                if (r == 0)
                    return 0;
                break;
            }

            /* acc = (acc + s X) |B| */
            if (tsign)
                fx_sub_n(acc, X, xn);
            else
                fx_add_n(acc, X, xn);
            fx_mul_1(acc, acc, xn, Babs);
            D = lo;
            r++;

            if (k + r >= N)
                break;

            /* X = X |W| |A(k + r - 1)|, the sign of the next term */
            Aabs = FLINT_ABS(As);
            if (Aabs == 0)
            {
                /* the series terminates */
                N = k + r;
                break;
            }

            if (eW <= 0)
            {
                if (qq >= xn)
                    flint_mpn_zero(P, xn);
                else
                {
                    if (ss != 0)
                    {
                        for (i = 0; i + 1 < xn - qq; i++)
                            P[i] = (X[i + qq] >> ss) | (X[i + qq + 1] << (FLINT_BITS - ss));
                        P[xn - qq - 1] = X[xn - 1] >> ss;
                    }
                    else
                    {
                        for (i = 0; i < xn - qq; i++)
                            P[i] = X[i + qq];
                    }
                    for (i = xn - qq; i < xn; i++)
                        P[i] = 0;
                }
                flint_mpn_mulhigh_n(X, P, V, m);
            }
            else
            {
                /* (no overflow: X W < X_next) */
                for (i = 0; i < qq; i++)
                    P[i] = 0;
                if (ss != 0)
                {
                    P[qq] = X[0] << ss;
                    for (i = 1; i < xn; i++)
                        P[qq + i] = (X[i] << ss) | (X[i - 1] >> (FLINT_BITS - ss));
                    P[qq + xn] = X[xn - 1] >> (FLINT_BITS - ss);
                }
                else
                {
                    for (i = 0; i < xn; i++)
                        P[qq + i] = X[i];
                    P[qq + xn] = 0;
                }
                for (i = qq + xn + 1; i < m; i++)
                    P[i] = 0;
                flint_mpn_mulhigh_n(P + m, P, V, m);
                for (i = 0; i < xn; i++)
                    X[i] = P[m + i];
            }

            if (Aabs != 1)
                fx_mul_1(X, X, xn, Aabs);

            tsign ^= Wneg ^ (As < 0) ^ (Bs < 0);
            fx_step(fa);
            fx_step(fb);
        }

        /* S += acc / D (acc signed), X = X / D */
        {
            int neg = (slong) acc[xn - 1] < 0;

            if (neg)
                mpn_neg(acc, acc, xn);

            if (D != 1)
            {
                unsigned int norm = flint_clz(D);
                ulong dinv = n_preinvert_limb_prenorm(D << norm);
                flint_mpn_divrem_1_preinv(T, acc, xn, D, dinv, norm);
                flint_mpn_divrem_1_preinv(X, X, xn, D, dinv, norm);
            }
            else
            {
                for (i = 0; i < xn; i++)
                    T[i] = acc[i];
            }

            if (neg)
                fx_sub_n(S, T, xn);
            else
                fx_add_n(S, T, xn);
        }

        k += r;
    }

    return 1;
}

static int fx_main_3(nn_ptr S, nn_ptr X, nn_srcptr V, slong m, slong eW, int Wneg, slong * fa, slong * fb, slong N)
{ return fx_main(S, X, V, 3, m, eW, Wneg, fa, fb, N); }
static int fx_main_4(nn_ptr S, nn_ptr X, nn_srcptr V, slong m, slong eW, int Wneg, slong * fa, slong * fb, slong N)
{ return fx_main(S, X, V, 4, m, eW, Wneg, fa, fb, N); }
static int fx_main_5(nn_ptr S, nn_ptr X, nn_srcptr V, slong m, slong eW, int Wneg, slong * fa, slong * fb, slong N)
{ return fx_main(S, X, V, 5, m, eW, Wneg, fa, fb, N); }
static int fx_main_6(nn_ptr S, nn_ptr X, nn_srcptr V, slong m, slong eW, int Wneg, slong * fa, slong * fb, slong N)
{ return fx_main(S, X, V, 6, m, eW, Wneg, fa, fb, N); }
static int fx_main_n(nn_ptr S, nn_ptr X, nn_srcptr V, slong xn, slong m, slong eW, int Wneg, slong * fa, slong * fb, slong N)
{ return fx_main(S, X, V, xn, m, eW, Wneg, fa, fb, N); }

int
_arb_hypgeom_sum_fmpq_arb_fx(arb_t res, const fmpq * a, slong alen, const fmpq * b, slong blen,
    const arb_t z, int reciprocal, slong N, slong prec)
{
    slong i, k, n, E, eW, q, m, xn, sn, G, Gmax, mG, wp;
    double amax, bmax, rho, Rd, dsum, esum, cmax, v, vmax, mv, err;
    slong ai[3], aq[3], bi[3], bq[3], fa[4], fb[4];
    arb_t W;
    arf_t Wmid;
    mag_t Rw;
    ulong V[FX_MAX_LIMBS + 2], X[FX_MAX_LIMBS + 2], S[FX_MAX_LIMBS + 2];
    int Wneg, ok = 0;
    slong cnum, cden;

    if (N <= 2 || alen > 3 || blen > 3 || prec > 1024 || !arb_is_finite(z))
        return 0;

    /* small parameters, A(k), B(k) of one word for k < N */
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
    /* (|A|, |B| < 2^d for k < N + 3, whence their differences below
       2^(d+3); the common denominators in a word) */
    if (!(amax < ldexp(1.0, FX_D_BITS)) || !(bmax < ldexp(1.0, FX_D_BITS)))
        return 0;

    arb_init(W);
    arf_init(Wmid);
    mag_init(Rw);

    /* W = w cnum / cden, w = z or 1 / z (first to prec + 128 bits) */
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

    /* rho >= |W| + R (with the rounding of the midpoint to n limbs) */
    rho = fabs(arf_get_d(arb_midref(W), ARF_RND_UP));
    Rd = mag_get_d(arb_radref(W));
    rho = (rho + Rd) * (1.0 + 1e-12);

    /* the pass over the magnitudes: d_k = v 2^G, the largest vmax 2^Gmax,
       the prefix minimum mv 2^mG, dsum = sum k d_k in units 2^Gmax,
       esum = sum (k + 1) d_k / m_k, cmax = max (3 |A| + 1) */
    v = vmax = mv = 1.0;
    G = Gmax = mG = 0;
    dsum = 0.0;
    esum = 1.0;
    cmax = 4.0;
    {
        double imv = 1.0;
        slong fia[4], fib[4];

        /* (A, B by their finite differences, exact; the ratio off the
           chain of v) */
        fx_diffs(fia, ai, aq, alen);
        fx_diffs(fib, bi, bq, blen);

        for (k = 0; k + 1 < N; k++)
        {
            double Ak = fabs((double) fia[0]), Bk = fabs((double) fib[0]), ratio;

            fx_step(fia);
            fx_step(fib);

            /* (a pole, or a terminating series: left to the other
               methods, which are exact for exact data there) */
            if (Bk == 0.0 || Ak == 0.0)
                goto cleanup;
            if (3.0 * Ak + 1.0 > cmax)
                cmax = 3.0 * Ak + 1.0;
            ratio = rho * Ak / Bk;
            v *= ratio;
            /* (rarely: the terms stay within 2^+-1000 of 1 below 1024
               bits unless they are large) */
            if (v > 1e300 || v < 1e-300)
            {
                int e;
                v = frexp(v, &e);
                G += e;
            }
            if (G == Gmax)
            {
                if (v > vmax)
                    vmax = v;
                dsum += (double) (k + 1) * v;
            }
            else
            {
                double vs = ldexp(v, (int) FLINT_MAX(FLINT_MIN(G - Gmax, 2000), -2000));
                if (vs > vmax)
                {
                    /* the new scale 2^G (the earlier contributions shrink) */
                    dsum = ldexp(dsum, (int) FLINT_MAX(FLINT_MIN(Gmax - G, 2000), -2000));
                    vmax = v;
                    Gmax = G;
                    dsum += (double) (k + 1) * v;
                }
                else
                    dsum += (double) (k + 1) * vs;
            }
            if (G == mG)
            {
                if (v < mv)
                {
                    mv = v;
                    imv = 1.0 / mv;
                }
                esum += (double) (k + 2) * (v * imv);
            }
            else
            {
                double rt = ldexp(v * imv, (int) FLINT_MAX(FLINT_MIN(G - mG, 2000), -2000));
                if (rt < 1.0)
                {
                    mv = v;
                    imv = 1.0 / mv;
                    mG = G;
                    rt = 1.0;
                }
                esum += (double) (k + 2) * rt;
            }
        }
        /* (the relative rounding of the doubles, about N 2^-51, is
           covered by the final factors 1.01) */
    }
    /* (for the contributions lost to underflow, at most N^2 2^-1000
       relative to the largest term) */
    dsum += ldexp((double) N * (double) N, -1000) * vmax;

    /* the unit 2^E above every term (|t_k| <= 2^(E - 1), with a factor
       2 for the rounding of the magnitudes) */
    {
        int e;
        vmax = frexp(vmax, &e);
        dsum = ldexp(dsum, -e);
        Gmax += e;
    }
    E = Gmax + 2;

    /* the error bound in ulps, the limbs */
    err = (cmax * esum + (double) N + 4.0) * 1.01;
    if (!(err < 1e290) || E < 1 || E > 900)
        goto cleanup;
    {
        int e;
        frexp(err, &e);
        n = (prec + e + 8 + FLINT_BITS - 1) / FLINT_BITS;
    }
    if (n > FX_MAX_LIMBS || E > n * FLINT_BITS)
        goto cleanup;
    xn = n + 1;
    sn = n + 1;

    if (n * FLINT_BITS + 64 > wp && !arb_is_exact(W))
    {
        /* (W to the precision of its midpoint) */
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

    /* the midpoint used: n limbs, the rest into R */
    arf_set_round(Wmid, arb_midref(W), n * FLINT_BITS, ARF_RND_DOWN);
    arf_sub(arb_midref(W), arb_midref(W), Wmid, MAG_BITS, ARF_RND_UP);
    arf_get_mag(Rw, arb_midref(W));
    mag_add(Rw, Rw, arb_radref(W));
    /* (the pass took rho >= |W| + R) */
    if (!(fabs(arf_get_d(Wmid, ARF_RND_UP)) + mag_get_d(Rw) <= rho))
        goto cleanup;

    /* the product X W as a balanced high product of m limbs: for eW <= 0
       of x = floor(X 2^eW) (n + 1 limbs) and y = Wm B, for eW > 0 of
       x = X 2^eW (exact, n + 1 + q limbs, q = ceil(eW / FLINT_BITS)) and
       y = Wm B^(1 + q): x y / B^m = X W */
    eW = ARF_EXP(Wmid);
    Wneg = ARF_SGNBIT(Wmid);
    q = (eW > 0) ? (eW + FLINT_BITS - 1) / FLINT_BITS : 0;
    m = n + 1 + q;
    if (m > FX_MAX_LIMBS + 1)
        goto cleanup;
    {
        nn_srcptr wp2;
        slong wn;
        ARF_GET_MPN_READONLY(wp2, wn, Wmid);
        flint_mpn_zero(V, m);
        flint_mpn_copyi(V + m - wn, wp2, wn);
    }

    /* X = t_0 = 1: the integer B^n 2^(-E) */
    flint_mpn_zero(X, xn);
    X[(n * FLINT_BITS - E) / FLINT_BITS] = UWORD(1) << ((n * FLINT_BITS - E) % FLINT_BITS);
    flint_mpn_zero(S, sn);

    fx_diffs(fa, ai, aq, alen);
    fx_diffs(fb, bi, bq, blen);

    switch (xn)
    {
        case 3: ok = fx_main_3(S, X, V, m, eW, Wneg, fa, fb, N); break;
        case 4: ok = fx_main_4(S, X, V, m, eW, Wneg, fa, fb, N); break;
        case 5: ok = fx_main_5(S, X, V, m, eW, Wneg, fa, fb, N); break;
        case 6: ok = fx_main_6(S, X, V, m, eW, Wneg, fa, fb, N); break;
        default: ok = fx_main_n(S, X, V, xn, m, eW, Wneg, fa, fb, N);
    }
    if (!ok)
        goto cleanup;

    /* the result: S u with the error bound, and the perturbation R sum k
       d_k / rho */
    {
        int neg = (slong) S[sn - 1] < 0;
        mag_t e1, e2;

        if (neg)
            mpn_neg(S, S, sn);

        mag_init(e1);
        mag_init(e2);

        /* (arf_set_mpn wants a nonzero top limb) */
        while (sn > 0 && S[sn - 1] == 0)
            sn--;
        if (sn == 0)
            arf_zero(arb_midref(res));
        else
        {
            arf_set_mpn(arb_midref(res), S, sn, neg);
            arf_mul_2exp_si(arb_midref(res), arb_midref(res), E - n * FLINT_BITS);
        }

        mag_set_d(e1, err);
        mag_mul_2exp_si(e1, e1, E - n * FLINT_BITS);

        mag_set_d(e2, dsum * 1.01 / rho);
        mag_mul_2exp_si(e2, e2, Gmax);
        mag_mul(e2, e2, Rw);
        mag_add(e1, e1, e2);

        /* (the midpoint is kept with its n + 1 limbs, as the sums by
           rectangular splitting keep theirs) */
        mag_swap(arb_radref(res), e1);

        mag_clear(e1);
        mag_clear(e2);
        ok = arb_is_finite(res);
    }

cleanup:
    arb_clear(W);
    arf_clear(Wmid);
    mag_clear(Rw);
    return ok;
}
