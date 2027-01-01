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
#include "fmpz.h"
#include "fmpzi.h"
#include "arb.h"
#include "acb.h"
#include "acb_mat.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/*
    Gamma(a, z) for a = (p + i r) / q in Q(i) (not a nonpositive integer)
    and exact z, non-real or real positive, by the real pipeline of
    gamma_upper_bb_fmpq.c with complex coefficients and argument: Gamma(a, z_0) at the
    truncation z_0 of z (both parts, to 64 bits) by binary splitting of the
    expansion at infinity or of Gamma(a) - gamma(a, z_0) by the series at
    0, with Gaussian integer leaves, then the Taylor steps to the longer
    truncations and z, along short segments on the side of z (off the
    branch cut on the negative real axis).

    The bounds.  The expansion: with b = a - N, Re(b) <= 1, Gamma(b, z) =
    z^b e^(-z) int_0^oo (1 + u)^(b-1) e^(-z u) du along the ray through z,
    where |(1 + u)^(b-1)| = (1 + u)^(Re(b)-1) <= 1, so that |Gamma(b, z)|
    <= |z^b e^(-z)| / Re(z), and the remainder (a-1) ... (a-N) Gamma(a-N, z)
    of N terms is at most the first omitted term times |z| / Re(z); for
    any arg z = th in (-pi, pi), along the ray z + u e^(i th / 2) (see
    cz_asymp_K), times max(1, e^(Im(a) th / 2)) / cos(th / 2).  The
    series at 0: past the k where |a + 1 + k| >= 2 |z_0| the ratios are at
    most 1/2.  The Taylor steps: on |t - z_0| <= R <= |z_0| / 2 (and
    R <= |Im z_0| / 2 for Re(z_0) <= 0), |t^(a-1)
    e^(-t)| <= (|z_0| +- R)^(Re(a)-1) e^(-Im(a) arg z_0 + |Im(a)| (pi/2) R
    / |z_0|) e^(-Re(z_0) + R), with |arg t - arg z_0| <= asin(R / |z_0|)
    <= (pi/2) R / |z_0|.
*/

#define LEAF 16
#define POW_MAX 256

static void
cz_u_term(fmpzi_t t, const fmpz_t p, const fmpz_t r, const fmpz_t q, slong j)
{
    fmpz_mul_si(fmpzi_realref(t), q, -j);
    fmpz_add(fmpzi_realref(t), fmpzi_realref(t), p);
    fmpz_set(fmpzi_imagref(t), r);
}

typedef struct
{
    slong n;
    slong len[POW_MAX];
    acb_struct pw[POW_MAX];
    fmpzi_struct w[1];
    slong prec;
}
cz_ptab_struct;

static void
acb_set_round_fmpzi(acb_t res, const fmpzi_t x, slong prec)
{
    arb_set_round_fmpz(acb_realref(res), fmpzi_realref(x), prec);
    arb_set_round_fmpz(acb_imagref(res), fmpzi_imagref(x), prec);
}

static acb_srcptr
cz_ptab_get(cz_ptab_struct * T, slong len)
{
    slong i;

    for (i = 0; i < T->n; i++)
        if (T->len[i] == len)
            return T->pw + i;

    if (T->n == POW_MAX)
        flint_throw(FLINT_ERROR, "cz_ptab_get");

    if (len <= LEAF)
    {
        fmpzi_t t;
        fmpzi_init(t);
        fmpzi_pow_ui(t, T->w, len);
        i = T->n++;
        T->len[i] = len;
        acb_init(T->pw + i);
        acb_set_round_fmpzi(T->pw + i, t, T->prec);
        fmpzi_clear(t);
    }
    else
    {
        acb_t t;
        acb_init(t);
        acb_mul(t, cz_ptab_get(T, len / 2), cz_ptab_get(T, len - len / 2), T->prec);
        i = T->n++;
        T->len[i] = len;
        acb_init(T->pw + i);
        acb_swap(T->pw + i, t);
        acb_clear(t);
    }

    return T->pw + i;
}

static void
cz_ptab_clear(cz_ptab_struct * T)
{
    slong i;
    for (i = 0; i < T->n; i++)
        acb_clear(T->pw + i);
    fmpzi_clear(T->w);
}

/* the expansion at infinity: sum_(k<N) prod_(j=1)^k (a - j) / z_0, with
   u_j = q (a - j) 2^sh and w = q W 2^(e+) (z_0 = W 2^e), as in
   gamma_upper_bb_fmpq.c */
static void
cz_asymp_bsplit(acb_t S, acb_t M, cz_ptab_struct * T, const fmpz_t p, const fmpz_t r,
    const fmpz_t q, slong sh, slong na, slong nb, int cont, slong prec)
{
    if (nb - na <= LEAF)
    {
        fmpzi_t s, m, u;
        slong k;

        fmpzi_init(s); fmpzi_init(m); fmpzi_init(u);
        fmpzi_one(m);

        for (k = na; k < nb; k++)
        {
            fmpzi_add(s, s, m);
            fmpzi_mul(s, s, T->w);
            if (k + 1 < nb || cont)
            {
                cz_u_term(u, p, r, q, k + 1);
                fmpz_mul_2exp(fmpzi_realref(u), fmpzi_realref(u), sh);
                fmpz_mul_2exp(fmpzi_imagref(u), fmpzi_imagref(u), sh);
                fmpzi_mul(m, m, u);
            }
        }

        acb_set_round_fmpzi(S, s, prec);
        if (cont)
            acb_set_round_fmpzi(M, m, prec);

        fmpzi_clear(s); fmpzi_clear(m); fmpzi_clear(u);
    }
    else
    {
        slong mid = na + (nb - na) / 2;
        acb_t S2, M2;

        acb_init(S2);
        acb_init(M2);

        cz_asymp_bsplit(S, M, T, p, r, q, sh, na, mid, 1, prec);
        cz_asymp_bsplit(S2, M2, T, p, r, q, sh, mid, nb, cont, prec);

        acb_mul(S, S, cz_ptab_get(T, nb - mid), prec);
        acb_addmul(S, M, S2, prec);
        if (cont)
            acb_mul(M, M, M2, prec);

        acb_clear(S2);
        acb_clear(M2);
    }
}

/* the series at 0: sum_(k<N) z_0^k / ((a+1) ... (a+k)), u = w, v_j = q (a +
   j) 2^sh: S / Q */
static void
cz_lower_bsplit(acb_t S, acb_t Q, cz_ptab_struct * T, const fmpz_t p, const fmpz_t r,
    const fmpz_t q, slong sh, slong na, slong nb, slong prec)
{
    if (nb - na <= LEAF)
    {
        fmpzi_t s, v, qq, m;
        slong k;

        fmpzi_init(s); fmpzi_init(v); fmpzi_init(qq); fmpzi_init(m);
        fmpzi_one(m);
        fmpzi_one(qq);

        for (k = na; k < nb; k++)
        {
            fmpz_mul_ui(fmpzi_realref(v), q, k + 1);
            fmpz_add(fmpzi_realref(v), fmpzi_realref(v), p);
            fmpz_set(fmpzi_imagref(v), r);
            fmpz_mul_2exp(fmpzi_realref(v), fmpzi_realref(v), sh);
            fmpz_mul_2exp(fmpzi_imagref(v), fmpzi_imagref(v), sh);

            fmpzi_add(s, s, m);
            fmpzi_mul(s, s, v);
            fmpzi_mul(qq, qq, v);
            fmpzi_mul(m, m, T->w);
        }

        acb_set_round_fmpzi(S, s, prec);
        acb_set_round_fmpzi(Q, qq, prec);

        fmpzi_clear(s); fmpzi_clear(v); fmpzi_clear(qq); fmpzi_clear(m);
    }
    else
    {
        slong mid = na + (nb - na) / 2;
        acb_t S2, Q2;

        acb_init(S2);
        acb_init(Q2);

        cz_lower_bsplit(S, Q, T, p, r, q, sh, na, mid, prec);
        cz_lower_bsplit(S2, Q2, T, p, r, q, sh, mid, nb, prec);

        acb_mul(S, S, Q2, prec);
        acb_mul(S2, S2, cz_ptab_get(T, mid - na), prec);
        acb_add(S, S, S2, prec);
        acb_mul(Q, Q, Q2, prec);

        acb_clear(S2);
        acb_clear(Q2);
    }
}

/* z_0 = (X + i Y) 2^e exact: w = q (X + i Y) 2^max(e, 0) and the shift
   max(-e, 0) */
static int
cz_setup_w(fmpzi_t w, slong * sh, const acb_t z0, const fmpz_t q)
{
    fmpz_t X, Y, ex, ey;
    slong e;
    int ok = 1;

    fmpz_init(X); fmpz_init(Y); fmpz_init(ex); fmpz_init(ey);
    arf_get_fmpz_2exp(X, ex, arb_midref(acb_realref(z0)));
    arf_get_fmpz_2exp(Y, ey, arb_midref(acb_imagref(z0)));
    if (fmpz_is_zero(X))
        fmpz_set(ex, ey);
    if (fmpz_is_zero(Y))
        fmpz_set(ey, ex);
    if (!fmpz_fits_si(ex) || !fmpz_fits_si(ey) || fmpz_bits(ex) > 40 || fmpz_bits(ey) > 40)
        ok = 0;
    else
    {
        e = FLINT_MIN(fmpz_get_si(ex), fmpz_get_si(ey));
        fmpz_mul_2exp(X, X, fmpz_get_si(ex) - e);
        fmpz_mul_2exp(Y, Y, fmpz_get_si(ey) - e);
        fmpz_mul(fmpzi_realref(w), X, q);
        fmpz_mul(fmpzi_imagref(w), Y, q);
        if (e >= 0)
        {
            fmpz_mul_2exp(fmpzi_realref(w), fmpzi_realref(w), e);
            fmpz_mul_2exp(fmpzi_imagref(w), fmpzi_imagref(w), e);
            *sh = 0;
        }
        else
            *sh = -e;
    }
    fmpz_clear(X); fmpz_clear(Y); fmpz_clear(ex); fmpz_clear(ey);
    return ok;
}

static void
cz_a(acb_t res, const fmpz_t p, const fmpz_t r, const fmpz_t q, slong prec)
{
    arb_set_fmpz(acb_realref(res), p);
    arb_set_fmpz(acb_imagref(res), r);
    acb_div_fmpz(res, res, q, prec);
}

/* z0^(a + shift) e0, e0 = e^(-z0) */
static void
cz_pow_exp(acb_t res, const fmpz_t p, const fmpz_t r, const fmpz_t q,
    const acb_t z0, const acb_t e0, slong shift, slong prec)
{
    acb_t t, lz;

    acb_init(t);
    acb_init(lz);

    cz_a(t, p, r, q, prec);
    acb_add_si(t, t, shift, prec);
    acb_log(lz, z0, prec);
    acb_mul(t, t, lz, prec);
    acb_exp(t, t, prec);
    acb_mul(res, t, e0, prec);

    acb_clear(t);
    acb_clear(lz);
}

/* |z0^(a + shift) e^(-z0)| as a mag (upper bound) */
static void
cz_pow_exp_mag(mag_t res, const fmpz_t p, const fmpz_t r, const fmpz_t q,
    const acb_t z0, slong shift)
{
    acb_t t, e0;
    acb_init(t);
    acb_init(e0);
    acb_neg(e0, z0);
    acb_exp(e0, e0, 30);
    cz_pow_exp(t, p, r, q, z0, e0, shift, 30);
    acb_get_mag(res, t);
    acb_clear(t);
    acb_clear(e0);
}

/* K with |Gamma(b, z)| <= |z^(b-1) e^-z| K for Re(b) <= 1, Im(b) = Im(a):
   |z| / Re(z) along the ray through z (Re z > 0), and along the ray z + u
   e^(i th / 2), th = arg z, on which |t| >= |z| (increasing), arg t lies
   between th / 2 and th (it does not meet the negative real axis) and Re
   t = Re z + u cos(th / 2): max(1, e^(Im(a) th / 2)) / cos(th / 2), for
   any th in (-pi, pi); the smaller */
static void
cz_asymp_K(mag_t K, const fmpz_t p, const fmpz_t r, const fmpz_t q, const acb_t z0)
{
    arb_t th, t, u;
    mag_t m, l;

    arb_init(th); arb_init(t); arb_init(u);
    mag_init(m); mag_init(l);

    /* max(1, e^(Im(a) th / 2)) / cos(th / 2) */
    acb_arg(th, z0, 53);
    arb_mul_2exp_si(th, th, -1);
    arb_cos(t, th, 53);
    arb_set_fmpz(u, r);
    arb_div_fmpz(u, u, q, 53);
    arb_mul(u, u, th, 53);
    arb_nonnegative_part(u, u);
    arb_exp(u, u, 53);
    if (arb_is_positive(t))
    {
        arb_div(u, u, t, 53);
        arb_get_mag(K, u);
    }
    else
        mag_inf(K);

    /* |z| / Re(z) */
    if (arb_is_positive(acb_realref(z0)))
    {
        acb_get_mag(m, z0);
        arb_get_mag_lower(l, acb_realref(z0));
        mag_div(m, m, l);
        mag_min(K, K, m);
    }

    arb_clear(th); arb_clear(t); arb_clear(u);
    mag_clear(m); mag_clear(l);
}

/* the number of terms of the expansion at infinity at z0 for the absolute
   tolerance tol, and the error bound; -1 if it does not converge */
static slong
cz_asymp_choose_N(mag_t err, const fmpz_t p, const fmpz_t r, const fmpz_t q,
    const acb_t z0, const mag_t tol)
{
    double sigma, tau, ad, zabs, zre, l, lt, pre, th;
    slong N, j;
    mag_t t, u;
    acb_t aj;

    sigma = fmpz_get_d(p) / fmpz_get_d(q);
    tau = fmpz_get_d(r) / fmpz_get_d(q);
    ad = hypot(sigma, tau);
    zre = arf_get_d(arb_midref(acb_realref(z0)), ARF_RND_DOWN);
    zabs = hypot(zre, arf_get_d(arb_midref(acb_imagref(z0)), ARF_RND_DOWN));
    if (!(zabs > 0.0))
        return -1;
    th = atan2(arf_get_d(arb_midref(acb_imagref(z0)), ARF_RND_NEAR), zre);
    if (!(fabs(th) < 3.1))
        return -1;

    pre = ((sigma - 1.0) * log(zabs) - tau * th - zre
        + fmin((zre > 0.0) ? log(zabs / zre) : HUGE_VAL,
            fmax(0.0, tau * th / 2) - log(cos(th / 2)))) * 1.4426950408889634;
    lt = mag_get_d_log2_approx(tol);
    l = 0.0;
    for (N = 1; N < 10000000; N++)
    {
        double f = hypot(sigma - N, tau) / zabs;
        if (f >= 1.0 && N > ad + 2)
            return -1;
        l += log2(f);
        if (N >= sigma - 1 && pre + l < lt - 2)
            break;
    }
    if (N >= 10000000)
        return -1;

    /* |(a-1) ... (a-N)| / |z0|^N |z0^(a-1) e^(-z0)| |z0| / Re(z0) */
    mag_init(t); mag_init(u);
    acb_init(aj);
    mag_one(t);
    {
        /* |a - j| = hypot(|p - j q|, |r|) / q, in mag arithmetic (the
           cruder |Re(a) - j| + |Im(a)| with the integers around Re(a)
           gave a bound some 2^15 above the estimate at N ~ 230, beyond
           the margin of the estimate: Gamma(3 + 2i, 300.125) at 256 bits
           then took the series at 0, 14 times longer) */
        mag_t zl, qm, im;
        fmpz_t pj;
        mag_init(zl); mag_init(qm); mag_init(im);
        fmpz_init(pj);
        acb_get_mag_lower(zl, z0);
        mag_set_fmpz_lower(qm, q);
        mag_set_fmpz(im, r);
        mag_div(im, im, qm);
        fmpz_set(pj, p);
        for (j = 1; j <= N; j++)
        {
            fmpz_sub(pj, pj, q);
            mag_set_fmpz(u, pj);
            mag_div(u, u, qm);
            mag_hypot(u, u, im);
            mag_mul(t, t, u);
            mag_div(t, t, zl);
        }
        mag_clear(zl); mag_clear(qm); mag_clear(im);
        fmpz_clear(pj);
    }
    cz_pow_exp_mag(u, p, r, q, z0, -1);
    mag_mul(t, t, u);
    cz_asymp_K(u, p, r, q, z0);
    mag_mul(err, t, u);
    acb_clear(aj);
    mag_clear(t); mag_clear(u);

    return mag_cmp(err, tol) <= 0 ? N : -1;
}

/* the number of terms of the series at 0 at z0 for the absolute tolerance
   tol, the tail bound and the log2 of the largest term (with the factor
   z0^a e^(-z0) / a) */
static slong
cz_lower_choose_N(mag_t err, double * lmax, const fmpz_t p, const fmpz_t r, const fmpz_t q,
    const acb_t z0, const mag_t tol)
{
    double sigma, rr, zabs, l, lt, pre;
    slong N, j;
    mag_t t, u;
    acb_t aj;

    sigma = fmpz_get_d(p) / fmpz_get_d(q);
    rr = fmpz_get_d(r) / fmpz_get_d(q);
    zabs = hypot(arf_get_d(arb_midref(acb_realref(z0)), ARF_RND_UP),
                 arf_get_d(arb_midref(acb_imagref(z0)), ARF_RND_UP));

    pre = (sigma * log(zabs) - rr * atan2(arf_get_d(arb_midref(acb_imagref(z0)), ARF_RND_NEAR),
        arf_get_d(arb_midref(acb_realref(z0)), ARF_RND_NEAR))
        - arf_get_d(arb_midref(acb_realref(z0)), ARF_RND_NEAR) - log(hypot(sigma, rr))) * 1.4426950408889634;
    lt = mag_get_d_log2_approx(tol);
    l = 0.0;
    *lmax = pre;
    for (N = 1; N < 10000000; N++)
    {
        l += log2(zabs / hypot(sigma + N, rr));
        *lmax = FLINT_MAX(*lmax, pre + l);
        if (sigma + N + 1 > 2 * zabs && pre + l < lt - 2)
            break;
    }
    if (N >= 10000000)
        return -1;

    /* |z0|^N / |(a+1)_N|, the tail at most twice that, times |z0^a e^(-z0)
       / a| (|a + j| >= floor(Re a) + j where that is positive: magnitudes
       only, the factors in ball arithmetic took a tenth of the time of the
       kernel at 4096 bits with N ~ 2000) */
    mag_init(t); mag_init(u);
    acb_init(aj);
    mag_one(t);
    {
        mag_t zm, im2, v;
        fmpz_t fl;
        slong f;
        mag_init(zm); mag_init(im2); mag_init(v);
        fmpz_init(fl);
        acb_get_mag(zm, z0);
        fmpz_fdiv_q(fl, p, q);
        f = fmpz_fits_si(fl) ? fmpz_get_si(fl) : WORD_MIN;
        /* |Im a|^2 from below */
        fmpz_abs(fl, r);
        fmpz_fdiv_q(fl, fl, q);
        mag_set_fmpz_lower(im2, fl);
        mag_mul_lower(im2, im2, im2);
        for (j = 1; j <= N; j++)
        {
            mag_mul(t, t, zm);
            if (f != WORD_MIN && f > -(WORD_MAX / 4) && f + j > 0)
            {
                /* sqrt((floor(Re a) + j)^2 + floor(|Im a|)^2) from below */
                mag_set_ui_lower(u, f + j);
                mag_mul_lower(u, u, u);
                mag_add_lower(u, u, im2);
                mag_sqrt_lower(u, u);
            }
            else
            {
                cz_a(aj, p, r, q, 30);
                acb_add_ui(aj, aj, j, 30);
                acb_get_mag_lower(u, aj);
            }
            mag_div(t, t, u);
        }
        mag_clear(zm); mag_clear(im2); mag_clear(v);
        fmpz_clear(fl);
    }
    mag_mul_2exp_si(t, t, 1);
    cz_pow_exp_mag(u, p, r, q, z0, 0);
    mag_mul(t, t, u);
    cz_a(aj, p, r, q, 30);
    acb_get_mag_lower(u, aj);
    mag_div(err, t, u);
    acb_clear(aj);
    mag_clear(t); mag_clear(u);

    return N;
}

/* sup |t^(a-1) e^(-t)| on |t - z| <= 2^Rexp <= |z| / 2 */
static void
cz_taylor_M(mag_t M, const fmpz_t p, const fmpz_t r, const fmpz_t q, const acb_t z, slong Rexp)
{
    arb_t t, u, sigma, za;
    mag_t th, R, zl;

    arb_init(t); arb_init(u); arb_init(sigma); arb_init(za);
    mag_init(th); mag_init(R); mag_init(zl);

    arb_set_fmpz(sigma, p);
    arb_div_fmpz(sigma, sigma, q, 53);

    /* (|z| +- R)^(sigma - 1) */
    acb_abs(za, z, 53);
    arb_sub_ui(u, sigma, 1, 53);
    arb_sgn(t, u);
    arb_mul_2exp_si(t, t, Rexp);
    arb_add(t, za, t, 53);
    arb_pow(t, t, u, 53);

    /* e^(R - Re z) */
    arb_one(u);
    arb_mul_2exp_si(u, u, Rexp);
    arb_sub(u, u, acb_realref(z), 53);
    arb_exp(u, u, 53);
    arb_mul(t, t, u, 53);

    /* e^(-Im(a) arg z) */
    acb_arg(u, z, 53);
    arb_set_fmpz(za, r);
    arb_div_fmpz(za, za, q, 53);
    arb_mul(u, u, za, 53);
    arb_neg(u, u);
    arb_exp(u, u, 53);
    arb_mul(t, t, u, 53);
    arb_get_mag(M, t);

    /* e^(|Im a| (pi/2) R / |z|) */
    mag_one(R);
    mag_mul_2exp_si(R, R, Rexp);
    acb_get_mag_lower(zl, z);
    mag_div(th, R, zl);
    arb_get_mag(zl, za);
    mag_mul(th, th, zl);
    mag_mul_ui(th, th, 13);
    mag_mul_2exp_si(th, th, -3);   /* pi/2 < 13/8 */
    mag_exp(th, th);
    mag_mul(M, M, th);

    arb_clear(t); arb_clear(u); arb_clear(sigma); arb_clear(za);
    mag_clear(th); mag_clear(R); mag_clear(zl);
}

static slong
cz_mag_geom_choose_N(const mag_t M, const mag_t C, const mag_t tol)
{
    mag_t t, u;
    slong N;

    if (mag_is_finite(M) && mag_is_zero(C))
        return 1;

    mag_init(t);
    mag_init(u);

    mag_one(t);
    mag_sub_lower(t, t, C);
    mag_mul_lower(t, t, tol);
    mag_div(t, M, t);
    mag_log(t, t);

    mag_inv_lower(u, C);
    mag_log_lower(u, u);
    mag_div(t, t, u);

    N = mag_is_finite(t) ? (slong) ceil(mag_get_d(t)) : WORD_MAX;
    N = FLINT_MAX(N, 1);

    mag_clear(t);
    mag_clear(u);

    return N;
}

static void
cz_taylor_bound(mag_t err, const fmpz_t p, const fmpz_t r, const fmpz_t q,
    const acb_t z, const mag_t x, slong Rexp, slong N)
{
    mag_t C, M;

    mag_init(C);
    mag_init(M);

    mag_mul_2exp_si(C, x, -Rexp);
    mag_geom_series(err, C, N);

    if (!mag_is_inf(err))
    {
        cz_taylor_M(M, p, r, q, z, Rexp);
        mag_mul(err, err, M);
        mag_mul_2exp_si(err, err, Rexp);
        mag_div_ui(err, err, N);
    }

    mag_clear(C);
    mag_clear(M);
}

static slong
cz_taylor_N(const fmpz_t p, const fmpz_t r, const fmpz_t q, const acb_t z,
    const mag_t x, slong Rexp, const mag_t tol)
{
    mag_t C, M;
    slong N;

    mag_init(C);
    mag_init(M);

    mag_mul_2exp_si(C, x, -Rexp);

    if (mag_cmp_2exp_si(C, 0) < 0)
    {
        cz_taylor_M(M, p, r, q, z, Rexp);
        mag_mul_2exp_si(M, M, Rexp);
        N = cz_mag_geom_choose_N(M, C, tol);
    }
    else
        N = WORD_MAX;

    mag_clear(C);
    mag_clear(M);

    return N;
}

static int
cz_taylor_choose(slong * res_N, mag_t err, const fmpz_t p, const fmpz_t r, const fmpz_t q,
    const acb_t z, const mag_t x, const mag_t tol)
{
    slong N, New, Rexp;
    mag_t zlow;
    int ok;

    mag_init(zlow);
    /* (the distance to 0, and for Re z <= 0 to the branch cut: the disks
       keep off it, and arg t stays within (pi/2) R / |z| of arg z) */
    if (arb_is_positive(acb_realref(z)))
        acb_get_mag_lower(zlow, z);
    else
        arb_get_mag_lower(zlow, acb_imagref(z));

    Rexp = 0;
    while (mag_cmp_2exp_si(zlow, Rexp + 1) < 0)
        Rexp--;

    N = cz_taylor_N(p, r, q, z, x, Rexp, tol);

    while (N > 1 && mag_cmp_2exp_si(x, Rexp - 1) < 0)
    {
        New = cz_taylor_N(p, r, q, z, x, Rexp - 1, tol);
        if (New <= N)
        {
            Rexp--;
            N = New;
        }
        else
            break;
    }

    if (Rexp == 0)
    {
        while (N > 1 && mag_cmp_2exp_si(zlow, Rexp + 2) > 0)
        {
            New = cz_taylor_N(p, r, q, z, x, Rexp + 1, tol);
            if (New <= N)
            {
                Rexp++;
                N = New;
            }
            else
                break;
        }
    }

    ok = (N < WORD_MAX / 4);
    if (ok)
    {
        *res_N = N;
        cz_taylor_bound(err, p, r, q, z, x, Rexp, N);
        ok = mag_cmp(err, tol) <= 0;
    }

    mag_clear(zlow);
    return ok;
}

/* the matrix product of the Taylor recurrence (as in gamma_upper_bb_fmpq.c), z0
   and x complex */
static void
cz_taylor_bsplit(acb_mat_t M, acb_t Q, const fmpz_t p, const fmpz_t r, const fmpz_t q,
    const acb_t z0, const acb_t x, slong na, slong nb, int cont, slong prec)
{
    if (nb - na == 0)
    {
        acb_mat_one(M);
    }
    else if (nb - na == 1)
    {
        slong n = na;
        fmpz_t t;
        acb_t u;

        fmpz_init(t);
        acb_init(u);
        acb_mat_zero(M);

        /* Q = -z0 (n+1) (n+2) q */
        fmpz_mul2_uiui(t, q, n + 1, n + 2);
        acb_mul_fmpz(Q, z0, t, prec);
        acb_neg(Q, Q);

        /* x Q */
        acb_mul(acb_mat_entry(M, 0, 1), Q, x, prec);

        /* q n x */
        fmpz_mul_ui(t, q, n);
        acb_mul_fmpz(acb_mat_entry(M, 1, 0), x, t, prec);

        /* x (q (n + z0 + 1) - p - i r) (n + 1) */
        acb_add_ui(u, z0, n + 1, prec);
        acb_mul_fmpz(u, u, q, prec);
        arb_sub_fmpz(acb_realref(u), acb_realref(u), p, prec);
        arb_sub_fmpz(acb_imagref(u), acb_imagref(u), r, prec);
        acb_mul_ui(u, u, n + 1, prec);
        acb_mul(acb_mat_entry(M, 1, 1), u, x, prec);

        acb_set(acb_mat_entry(M, 2, 0), Q);
        acb_set(acb_mat_entry(M, 2, 2), Q);

        fmpz_clear(t);
        acb_clear(u);
    }
    else
    {
        acb_mat_t M1, M2;
        acb_t Q2;
        slong m = na + (nb - na) / 2;

        acb_mat_init(M1, 3, 3);
        acb_mat_init(M2, 3, 3);
        acb_init(Q2);

        cz_taylor_bsplit(M1, Q, p, r, q, z0, x, na, m, 1, prec);
        cz_taylor_bsplit(M2, Q2, p, r, q, z0, x, m, nb, cont, prec);

        if (cont)
        {
            acb_mat_mul_classical(M, M2, M1, prec);
        }
        else
        {
            acb_mat_transpose(M1, M1);
            acb_dot(acb_mat_entry(M, 2, 0), NULL, 0, acb_mat_entry(M1, 0, 0), 1, acb_mat_entry(M2, 2, 0), 1, 3, prec);
            acb_dot(acb_mat_entry(M, 2, 1), NULL, 0, acb_mat_entry(M1, 1, 0), 1, acb_mat_entry(M2, 2, 0), 1, 3, prec);
            acb_dot(acb_mat_entry(M, 2, 2), NULL, 0, acb_mat_entry(M1, 2, 0), 1, acb_mat_entry(M2, 2, 0), 1, 3, prec);
        }

        acb_mul(Q, Q2, Q, prec);

        acb_mat_clear(M1);
        acb_mat_clear(M2);
        acb_clear(Q2);
    }
}

/* Gamma(a, z1) from G0 = Gamma(a, z0) and e0 = exp(-z0) */
static int
cz_taylor_step(acb_t G1, const fmpz_t p, const fmpz_t r, const fmpz_t q,
    const acb_t z0, const acb_t z1, const acb_t G0, const acb_t e0,
    const mag_t tol, slong prec)
{
    acb_t x, Q, pre;
    acb_mat_t M;
    mag_t xmag, err;
    slong N;
    int ok;

    acb_init(x); acb_init(Q); acb_init(pre);
    acb_mat_init(M, 3, 3);
    mag_init(xmag); mag_init(err);

    acb_sub(x, z1, z0, prec);
    acb_get_mag(xmag, x);

    ok = cz_taylor_choose(&N, err, p, r, q, z0, xmag, tol);

    if (ok)
    {
        cz_taylor_bsplit(M, Q, p, r, q, z0, x, 0, N, 0, prec);
        acb_mul(acb_mat_entry(M, 2, 0), acb_mat_entry(M, 2, 0), G0, prec);
        cz_pow_exp(pre, p, r, q, z0, e0, -1, prec);
        acb_submul(acb_mat_entry(M, 2, 0), acb_mat_entry(M, 2, 1), pre, prec);
        acb_div(G1, acb_mat_entry(M, 2, 0), Q, prec);
        acb_add_error_mag(G1, err);
    }

    acb_clear(x); acb_clear(Q); acb_clear(pre);
    acb_mat_clear(M);
    mag_clear(xmag); mag_clear(err);
    return ok;
}

static void
cz_trunc(acb_t t, const acb_t z, slong b)
{
    acb_mul_2exp_si(t, z, b);
    arf_floor(arb_midref(acb_realref(t)), arb_midref(acb_realref(t)));
    arf_floor(arb_midref(acb_imagref(t)), arb_midref(acb_imagref(t)));
    mag_zero(arb_radref(acb_realref(t)));
    mag_zero(arb_radref(acb_imagref(t)));
    acb_mul_2exp_si(t, t, -b);
}

/* The last few Gamma(s), kept for repeated evaluations at fixed s (as in
   approximate functional equations: Gamma((1 + 20 i) / 2) at 4096 bits
   costs 0.9 ms, a third of Gamma(s, z) at z ~ 94), as in
   gamma_upper_bb_fmpq.c: several entries, the least recently used
   replaced; recomputed with a quarter more precision when the precision
   falls short for the same s */
#define GAMMA_FMPQI_CACHE_SIZE 8

typedef struct
{
    fmpqi_t s;
    acb_t v;
    slong prec;
    ulong used;
    int init;
}
gamma_fmpqi_cache_struct;

static FLINT_TLS_PREFIX gamma_fmpqi_cache_struct gamma_fmpqi_cache[GAMMA_FMPQI_CACHE_SIZE];
static FLINT_TLS_PREFIX ulong gamma_fmpqi_cache_clock = 0;
static FLINT_TLS_PREFIX int gamma_fmpqi_cache_registered = 0;

static void
gamma_fmpqi_cache_cleanup(void)
{
    slong i;

    for (i = 0; i < GAMMA_FMPQI_CACHE_SIZE; i++)
    {
        if (gamma_fmpqi_cache[i].init)
        {
            fmpqi_clear(gamma_fmpqi_cache[i].s);
            acb_clear(gamma_fmpqi_cache[i].v);
        }
        gamma_fmpqi_cache[i].init = 0;
        gamma_fmpqi_cache[i].used = 0;
    }
    gamma_fmpqi_cache_clock = 0;
    gamma_fmpqi_cache_registered = 0;
}

static void
gamma_fmpqi_cached(acb_t res, const fmpqi_t s, slong prec)
{
    gamma_fmpqi_cache_struct * C = NULL;
    slong i, wp = prec;

    if (!gamma_fmpqi_cache_registered)
    {
        flint_register_cleanup_function(gamma_fmpqi_cache_cleanup);
        gamma_fmpqi_cache_registered = 1;
    }

    gamma_fmpqi_cache_clock++;

    for (i = 0; i < GAMMA_FMPQI_CACHE_SIZE; i++)
    {
        gamma_fmpqi_cache_struct * D = gamma_fmpqi_cache + i;
        if (D->init && fmpqi_equal(D->s, s))
        {
            D->used = gamma_fmpqi_cache_clock;
            if (D->prec >= prec)
            {
                acb_set_round(res, D->v, prec);
                return;
            }
            C = D;
            wp = prec + prec / 4;
            break;
        }
    }

    if (C == NULL)
    {
        C = gamma_fmpqi_cache;
        for (i = 0; i < GAMMA_FMPQI_CACHE_SIZE; i++)
        {
            if (!gamma_fmpqi_cache[i].init)
            {
                C = gamma_fmpqi_cache + i;
                break;
            }
            if (gamma_fmpqi_cache[i].used < C->used)
                C = gamma_fmpqi_cache + i;
        }
        if (!C->init)
        {
            fmpqi_init(C->s);
            acb_init(C->v);
            C->init = 1;
        }
        fmpqi_set(C->s, s);
        C->used = gamma_fmpqi_cache_clock;
    }

    acb_hypgeom_gamma_fmpqi(C->v, s, wp);
    C->prec = wp;
    acb_set_round(res, C->v, prec);
}

int
_acb_hypgeom_gamma_upper_bb_cz(acb_t res, const fmpqi_t s, const acb_t z, slong prec)
{
    const fmpz * p = fmpzi_realref(fmpqi_numref(s));
    const fmpz * r = fmpzi_imagref(fmpqi_numref(s));
    const fmpz * q = fmpqi_denref(s);
    slong start_bits, bits, wp, N, sh;
    acb_t z0, z1, e0, t, G0, G1, u, v;
    mag_t err, tol;
    double m, zabs, zre, sd, ad;
    int ok = 0;

    /* (real z only if positive; |Im z| not tiny unless zero) */
    if (!acb_is_exact(z) || (arb_is_zero(acb_imagref(z)) && !arb_is_positive(acb_realref(z)))
        || arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), 60) >= 0
        || arf_cmpabs_2exp_si(arb_midref(acb_imagref(z)), 60) >= 0
        || (!arb_is_zero(acb_imagref(z)) && arf_cmpabs_2exp_si(arb_midref(acb_imagref(z)), -60) <= 0)
        || (!arb_is_zero(acb_realref(z)) && arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), -60) <= 0))
        return 0;
    if (fmpz_bits(p) > ACB_HYPGEOM_GAMMA_BB_CBITS(prec) || fmpz_bits(r) > ACB_HYPGEOM_GAMMA_BB_CBITS(prec)
        || fmpz_bits(q) > ACB_HYPGEOM_GAMMA_BB_CBITS(prec))
        return 0;
    /* (a nonpositive integer: Gamma(a) and the series at 0 have poles) */
    if (fmpz_is_zero(r) && fmpz_is_one(q) && fmpz_sgn(p) <= 0)
        return 0;

    sd = fmpz_get_d(p) / fmpz_get_d(q);
    ad = hypot(sd, fmpz_get_d(r) / fmpz_get_d(q));
    if (!(ad < 1e9))
        return 0;

    acb_init(z0); acb_init(z1); acb_init(e0); acb_init(t);
    acb_init(G0); acb_init(G1); acb_init(u); acb_init(v);
    mag_init(err); mag_init(tol);

    zre = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    zabs = hypot(zre, arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
    start_bits = (prec >= 2048 && zabs >= prec / 16.0 && zabs <= prec / 2.0) ? 32 : 64;
    while ((!arb_is_zero(acb_realref(z)) && arf_cmpabs_2exp_si(arb_midref(acb_realref(z)), -start_bits / 4) < 0)
        || (!arb_is_zero(acb_imagref(z)) && arf_cmpabs_2exp_si(arb_midref(acb_imagref(z)), -start_bits / 4) < 0))
        start_bits *= 2;
    cz_trunc(z0, z, start_bits);
    /* (z_0 on the side of z: the segments and disks of the steps keep
       off the branch cut on the negative real axis, see cz_taylor_choose) */
    if (!arb_is_positive(acb_realref(z0))
        && (arb_is_zero(acb_imagref(z0))
            || arf_sgn(arb_midref(acb_imagref(z0))) != arf_sgn(arb_midref(acb_imagref(z)))))
        goto cleanup;

    /* the size of Gamma(a, z_0) */
    zre = arf_get_d(arb_midref(acb_realref(z0)), ARF_RND_NEAR);
    zabs = hypot(zre, arf_get_d(arb_midref(acb_imagref(z0)), ARF_RND_NEAR));
    if (zabs >= 8.0 && zabs >= 2.0 * ad + 2.0)
    {
        m = ((sd - 1.0) * log(zabs)
            - fmpz_get_d(r) / fmpz_get_d(q) * atan2(arf_get_d(arb_midref(acb_imagref(z0)), ARF_RND_NEAR), zre)
            - zre) * 1.4426950408889634 - 4.0;
    }
    else
    {
        cz_a(u, p, r, q, 64);
        acb_hypgeom_gamma_upper(u, u, z0, 0, 64);
        if (!acb_is_finite(u) || acb_contains_zero(u))
            goto cleanup;
        acb_get_mag(err, u);
        m = mag_get_d_log2_approx(err) - 3.0;
    }

    /* (exp(-z_0) and z_0^a = exp(a log z_0) lose about the bits of
       their arguments: Gamma(1 + 1000 i, 3000.5 + 1000 i) had 251 bits
       at 256 + 10) */
    wp = prec + 10 + (slong) log2(1.0 + zabs + ad * (fabs(log(zabs)) + 3.15));
    mag_set_ui_2exp_si(tol, 1, (slong) m - wp);

    acb_neg(e0, z0);
    acb_exp(e0, e0, wp);

    N = cz_asymp_choose_N(err, p, r, q, z0, tol);
    if (N >= 0)
    {
        cz_ptab_struct * T = flint_malloc(sizeof(cz_ptab_struct));
        acb_t M;
        acb_init(M);
        T->n = 0;
        T->prec = wp;
        fmpzi_init(T->w);
        if (!cz_setup_w(T->w, &sh, z0, q))
        {
            cz_ptab_clear(T);
            acb_clear(M);
            flint_free(T);
            goto cleanup;
        }
        cz_asymp_bsplit(G0, M, T, p, r, q, sh, 0, FLINT_MAX(N, 1), 0, wp);
        acb_div(G0, G0, cz_ptab_get(T, FLINT_MAX(N, 1)), wp);
        cz_pow_exp(u, p, r, q, z0, e0, -1, wp);
        acb_mul(G0, G0, u, wp);
        acb_add_error_mag(G0, err);
        cz_ptab_clear(T);
        flint_free(T);
        acb_clear(M);
    }
    else
    {
        /* Gamma(a) - gamma(a, z_0) */
        cz_ptab_struct * T;
        slong wpl;
        double lg, lmax;

        cz_a(u, p, r, q, 64);
        acb_gamma(v, u, 64);
        if (!acb_is_finite(v) || acb_contains_zero(v))
            goto cleanup;
        acb_get_mag(err, v);
        lg = mag_get_d_log2_approx(err);

        N = cz_lower_choose_N(err, &lmax, p, r, q, z0, tol);
        if (N < 0)
            goto cleanup;
        wpl = wp + FLINT_MAX(0, (slong) (FLINT_MAX(lg, lmax) - m) + 4);

        T = flint_malloc(sizeof(cz_ptab_struct));
        T->n = 0;
        T->prec = wpl;
        fmpzi_init(T->w);
        if (!cz_setup_w(T->w, &sh, z0, q))
        {
            cz_ptab_clear(T);
            flint_free(T);
            goto cleanup;
        }
        cz_lower_bsplit(G0, G1, T, p, r, q, sh, 0, FLINT_MAX(N, 1), wpl);
        acb_div(G0, G0, G1, wpl);
        acb_neg(t, z0);
        acb_exp(t, t, wpl);
        cz_pow_exp(u, p, r, q, z0, t, 0, wpl);
        acb_mul(G0, G0, u, wpl);
        cz_a(u, p, r, q, wpl);
        acb_div(G0, G0, u, wpl);
        acb_add_error_mag(G0, err);
        cz_ptab_clear(T);
        flint_free(T);

        gamma_fmpqi_cached(v, s, wpl);
        acb_sub(G0, v, G0, wp);
    }

    if (!acb_is_finite(G0))
        goto cleanup;

    for (bits = 2 * start_bits; bits < wp / 8 && !acb_equal(z0, z); bits *= 2)
    {
        cz_trunc(z1, z, bits);
        if (acb_equal(z1, z0))
            continue;
        if (!cz_taylor_step(G1, p, r, q, z0, z1, G0, e0, tol, wp))
            goto cleanup;
        acb_sub(t, z0, z1, wp);
        acb_exp(t, t, wp);
        acb_mul(e0, e0, t, wp);
        acb_swap(G0, G1);
        acb_swap(z0, z1);
    }

    if (!acb_equal(z0, z))
    {
        if (!cz_taylor_step(G1, p, r, q, z0, z, G0, e0, tol, wp))
            goto cleanup;
        acb_swap(G0, G1);
    }

    if (acb_is_finite(G0) && acb_rel_accuracy_bits(G0) >= prec - 2)
    {
        acb_set_round(res, G0, prec);
        ok = 1;
    }

cleanup:
    acb_clear(z0); acb_clear(z1); acb_clear(e0); acb_clear(t);
    acb_clear(G0); acb_clear(G1); acb_clear(u); acb_clear(v);
    mag_clear(err); mag_clear(tol);
    return ok;
}

/* Real z > 0 and a with Im(a) != 0 (the real a are the business of
   gamma_upper_bb_fmpq.c): the case Im z = 0 of the above.  (This had a
   file of its own, a copy of the above with real z_0; with the tighter
   bound for |a - j| in cz_asymp_choose_N, the guard bits of wp and the
   cached Gamma(s), the complex version on real z takes 0.5 to 1.03 times
   the time of the copy, 0.8 on average, at 256 to 16384 bits.) */
/* Whether the kernel for complex s and real z > 0 pays (measured: see
   the hook in gamma_incomplete.c, which gamma_fmpqi.c follows): |s| <=
   256, or up to max(1024, prec / 2) from 4096 bits; z < 0.4 prec; for z
   of more than 128 bits from 4096 bits (2048 for z >= 200), for z of at
   most 128 bits, started at z itself, from 1024 (512 for z >= 10) */
int
_acb_hypgeom_gamma_upper_bb_fmpqi_pays(double sabs, double z, slong zbits, slong prec)
{
    return (sabs <= 256.0 || (prec >= 4096 && sabs <= FLINT_MAX(1024, prec / 2)))
        && z < 0.4 * prec
        && ((zbits > 128 && (prec >= 4096 || (prec >= 2048 && z >= 200.0)))
            || (zbits <= 128 && (prec >= 1024 || (prec >= 512 && z >= 10.0))));
}

int
_acb_hypgeom_gamma_upper_bb_fmpqi(acb_t res, const fmpqi_t s, const arb_t z, slong prec)
{
    acb_t w;
    int ok;

    if (fmpz_is_zero(fmpzi_imagref(fmpqi_numref(s))) || !arb_is_exact(z) || !arb_is_positive(z))
        return 0;

    acb_init(w);
    acb_set_arb(w, z);
    ok = _acb_hypgeom_gamma_upper_bb_cz(res, s, w, prec);
    acb_clear(w);
    return ok;
}
