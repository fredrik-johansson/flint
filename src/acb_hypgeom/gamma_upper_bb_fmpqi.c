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
    Gamma(a, z) for a = (p + i r) / q in Q(i), r != 0, and exact real z > 0,
    by the real pipeline of gamma_upper_bb_fmpq.c with complex coefficients:
    Gamma(a, z_0) at the truncation z_0 of z to 64 bits (z itself if it has
    no more) by binary splitting of the expansion at infinity or of
    Gamma(a) - gamma(a, z_0) by the series at 0, then the Taylor steps of
    the real kernel of arb_hypgeom (gamma_upper_fmpq_step_bsplit.c), whose
    only entry depending on a becomes complex.  For real z > 0, |t^(a-1)|
    = t^(Re(a)-1) on the real axis, so the remainder of the expansion at
    infinity is bounded as for the real parameter Re(a); in the Taylor
    steps, on the disk |t - z_0| <= R <= z_0 / 2, |t^(a-1)| <=
    |t|^(Re(a)-1) e^(|Im(a)| |arg t|), |arg t| <= (pi/2) R / z_0.
*/

#define LEAF 16
#define POW_MAX 256

/* (p - q j) + i r = q (a - j) */
static void
u_term(fmpzi_t t, const fmpz_t p, const fmpz_t r, const fmpz_t q, slong j)
{
    fmpz_mul_si(fmpzi_realref(t), q, -j);
    fmpz_add(fmpzi_realref(t), fmpzi_realref(t), p);
    fmpz_set(fmpzi_imagref(t), r);
}

typedef struct
{
    slong n;
    slong len[POW_MAX];
    arb_struct pw[POW_MAX];
    const fmpz * w;
    slong prec;
}
ptab_struct;

static arb_srcptr
ptab_get(ptab_struct * T, slong len)
{
    slong i;

    for (i = 0; i < T->n; i++)
        if (T->len[i] == len)
            return T->pw + i;

    if (T->n == POW_MAX)
        flint_throw(FLINT_ERROR, "ptab_get");

    if (len <= LEAF)
    {
        fmpz_t t;
        fmpz_init(t);
        fmpz_pow_ui(t, T->w, len);
        i = T->n++;
        T->len[i] = len;
        arb_init(T->pw + i);
        arb_set_round_fmpz(T->pw + i, t, T->prec);
        fmpz_clear(t);
    }
    else
    {
        arb_t t;
        arb_init(t);
        arb_mul(t, ptab_get(T, len / 2), ptab_get(T, len - len / 2), T->prec);
        i = T->n++;
        T->len[i] = len;
        arb_init(T->pw + i);
        arb_swap(T->pw + i, t);
        arb_clear(t);
    }

    return T->pw + i;
}

static void
acb_set_round_fmpzi(acb_t res, const fmpzi_t x, slong prec)
{
    arb_set_round_fmpz(acb_realref(res), fmpzi_realref(x), prec);
    arb_set_round_fmpz(acb_imagref(res), fmpzi_imagref(x), prec);
}

/*
    The expansion at infinity: sum_(k<N) prod_(j=1)^k (a - j) / z_0, with
    u_j = q (a - j) 2^sh, w = q W 2^(e+) (z_0 = W 2^e): S(na, nb) / w^len
    = sum_(k=na)^(nb-1) prod_(j=na+1)^k u_j / w, S = S_1 w^len2 + M_1 S_2.
*/
static void
asymp_bsplit(acb_t S, acb_t M, ptab_struct * T, const fmpz_t p, const fmpz_t r,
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
            fmpz_mul(fmpzi_realref(s), fmpzi_realref(s), T->w);
            fmpz_mul(fmpzi_imagref(s), fmpzi_imagref(s), T->w);
            if (k + 1 < nb || cont)
            {
                u_term(u, p, r, q, k + 1);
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

        asymp_bsplit(S, M, T, p, r, q, sh, na, mid, 1, prec);
        asymp_bsplit(S2, M2, T, p, r, q, sh, mid, nb, cont, prec);

        acb_mul_arb(S, S, ptab_get(T, nb - mid), prec);
        acb_addmul(S, M, S2, prec);
        if (cont)
            acb_mul(M, M, M2, prec);

        acb_clear(S2);
        acb_clear(M2);
    }
}

/*
    The series at 0: sum_(k<N) z_0^k / ((a+1) ... (a+k)), with u = w =
    q W 2^(e+), v_j = q (a + j) 2^sh: S / Q, S = S_1 Q_2 + w^len1 S_2,
    Q = Q_1 Q_2.
*/
static void
lower_bsplit(acb_t S, acb_t Q, ptab_struct * T, const fmpz_t p, const fmpz_t r,
    const fmpz_t q, slong sh, slong na, slong nb, slong prec)
{
    if (nb - na <= LEAF)
    {
        fmpzi_t s, v, qq;
        fmpz_t m;
        slong k;

        fmpzi_init(s); fmpzi_init(v); fmpzi_init(qq);
        fmpz_init(m);
        fmpz_one(m);
        fmpzi_one(qq);

        for (k = na; k < nb; k++)
        {
            /* v = q (a + k + 1) 2^sh */
            fmpz_mul_ui(fmpzi_realref(v), q, k + 1);
            fmpz_add(fmpzi_realref(v), fmpzi_realref(v), p);
            fmpz_set(fmpzi_imagref(v), r);
            fmpz_mul_2exp(fmpzi_realref(v), fmpzi_realref(v), sh);
            fmpz_mul_2exp(fmpzi_imagref(v), fmpzi_imagref(v), sh);

            fmpz_add(fmpzi_realref(s), fmpzi_realref(s), m);
            fmpzi_mul(s, s, v);
            fmpzi_mul(qq, qq, v);
            fmpz_mul(m, m, T->w);
        }

        acb_set_round_fmpzi(S, s, prec);
        acb_set_round_fmpzi(Q, qq, prec);

        fmpzi_clear(s); fmpzi_clear(v); fmpzi_clear(qq);
        fmpz_clear(m);
    }
    else
    {
        slong mid = na + (nb - na) / 2;
        acb_t S2, Q2;

        acb_init(S2);
        acb_init(Q2);

        lower_bsplit(S, Q, T, p, r, q, sh, na, mid, prec);
        lower_bsplit(S2, Q2, T, p, r, q, sh, mid, nb, prec);

        acb_mul(S, S, Q2, prec);
        acb_mul_arb(S2, S2, ptab_get(T, mid - na), prec);
        acb_add(S, S, S2, prec);
        acb_mul(Q, Q, Q2, prec);

        acb_clear(S2);
        acb_clear(Q2);
    }
}

/* z0 = W 2^e exact: the integer w (times sign) and the shift */
static int
setup_w(fmpz_t w, slong * sh, const arb_t z0, const fmpz_t q, int neg)
{
    fmpz_t W, e;
    int ok = 1;

    fmpz_init(W); fmpz_init(e);
    arf_get_fmpz_2exp(W, e, arb_midref(z0));
    if (!fmpz_fits_si(e) || fmpz_bits(e) > 40)
        ok = 0;
    else
    {
        fmpz_mul(w, W, q);
        if (neg)
            fmpz_neg(w, w);
        if (fmpz_sgn(e) >= 0)
        {
            fmpz_mul_2exp(w, w, fmpz_get_si(e));
            *sh = 0;
        }
        else
            *sh = -fmpz_get_si(e);
    }
    fmpz_clear(W); fmpz_clear(e);
    return ok;
}

static void
ptab_clear(ptab_struct * T)
{
    slong i;
    for (i = 0; i < T->n; i++)
        arb_clear(T->pw + i);
}

/* z0^(a-1) e^(-z0) (or z0^a e^(-z0) with shift 0), a = (p + i r)/q */
static void
pow_exp(acb_t res, const fmpz_t p, const fmpz_t r, const fmpz_t q,
    const arb_t z0, const arb_t e0, slong shift, slong prec)
{
    acb_t t;
    arb_t lz;

    acb_init(t);
    arb_init(lz);

    arb_set_fmpz(acb_realref(t), p);
    arb_set_fmpz(acb_imagref(t), r);
    acb_div_fmpz(t, t, q, prec);
    acb_add_si(t, t, shift, prec);
    arb_log(lz, z0, prec);
    acb_mul_arb(t, t, lz, prec);
    acb_exp(t, t, prec);
    acb_mul_arb(res, t, e0, prec);

    acb_clear(t);
    arb_clear(lz);
}

/* the number of terms of the expansion at infinity at z0 for the absolute
   tolerance tol; the error bound; -1 if it does not converge */
static slong
asymp_choose_N(mag_t err, const fmpz_t p, const fmpz_t r, const fmpz_t q,
    const arb_t z0, const mag_t tol)
{
    double sigma, ad, zd, l, lt, pre;
    slong N;
    mag_t t, u;

    sigma = fmpz_get_d(p) / fmpz_get_d(q);
    ad = hypot(sigma, fmpz_get_d(r) / fmpz_get_d(q));
    zd = arf_get_d(arb_midref(z0), ARF_RND_DOWN);

    /* log2 of |a - 1| ... |a - N| / z0^N, until it falls below tol relative
       to the prefactor z0^(sigma - 1) e^(-z0); estimated in doubles, then
       bounded in mag arithmetic */
    pre = ((sigma - 1.0) * log(zd) - zd) * 1.4426950408889634;
    lt = mag_get_d_log2_approx(tol);
    l = 0.0;
    for (N = 1; N < 10000000; N++)
    {
        double f = hypot(sigma - N, fmpz_get_d(r) / fmpz_get_d(q)) / zd;
        if (f >= 1.0 && N > ad + 2)
            return -1;
        l += log2(f);
        if (N >= sigma - 1 && pre + l < lt - 2)
            break;
    }
    if (N >= 10000000)
        return -1;

    /* the bound: prod |a - j| / z0^N times z0^(sigma - 1) e^(-z0) */
    mag_init(t); mag_init(u);
    {
        acb_t aj;
        arb_t zl;
        slong j;
        acb_init(aj);
        arb_init(zl);
        arb_set(zl, z0);
        mag_one(t);
        for (j = 1; j <= N; j++)
        {
            arb_set_fmpz(acb_realref(aj), p);
            arb_set_fmpz(acb_imagref(aj), r);
            acb_div_fmpz(aj, aj, q, 30);
            acb_sub_ui(aj, aj, j, 30);
            acb_get_mag(u, aj);
            mag_mul(t, t, u);
            arb_get_mag_lower(u, zl);
            mag_div(t, t, u);
        }
        /* z0^(sigma - 1) e^(-z0) */
        arb_set_fmpz(acb_realref(aj), p);
        arb_div_fmpz(acb_realref(aj), acb_realref(aj), q, 30);
        arb_sub_ui(acb_realref(aj), acb_realref(aj), 1, 30);
        arb_pow(acb_imagref(aj), z0, acb_realref(aj), 30);
        arb_get_mag(u, acb_imagref(aj));
        mag_mul(t, t, u);
        arb_get_mag_lower(u, z0);
        mag_expinv(u, u);
        mag_mul(err, t, u);
        acb_clear(aj);
        arb_clear(zl);
    }
    mag_clear(t); mag_clear(u);

    return mag_cmp(err, tol) <= 0 ? N : -1;
}

/* the number of terms of the series at 0 at z0 for the absolute tolerance
   tol (relative to z0^sigma e^(-z0) / |a|), and the tail bound */
static slong
lower_choose_N(mag_t err, double * lmax, const fmpz_t p, const fmpz_t r, const fmpz_t q,
    const arb_t z0, const mag_t tol)
{
    double sigma, rr, zd, l, lt, pre;
    slong N;

    sigma = fmpz_get_d(p) / fmpz_get_d(q);
    rr = fmpz_get_d(r) / fmpz_get_d(q);
    zd = arf_get_d(arb_midref(z0), ARF_RND_UP);

    pre = (sigma * log(zd) - zd - log(hypot(sigma, rr))) * 1.4426950408889634;
    lt = mag_get_d_log2_approx(tol);
    l = 0.0;
    *lmax = pre;
    for (N = 1; N < 10000000; N++)
    {
        l += log2(zd / hypot(sigma + N, rr));
        *lmax = FLINT_MAX(*lmax, pre + l);
        if (sigma + N + 1 > 2 * zd && pre + l < lt - 2)
            break;
    }
    if (N >= 10000000)
        return -1;

    /* term_N = z0^N / |(a+1)_N|, the tail <= term_N / (1 - z0 / (sigma + N + 1)) */
    {
        mag_t t, u;
        acb_t aj;
        slong j;
        mag_init(t); mag_init(u);
        acb_init(aj);
        mag_one(t);
        for (j = 1; j <= N; j++)
        {
            arb_get_mag(u, z0);
            mag_mul(t, t, u);
            arb_set_fmpz(acb_realref(aj), p);
            arb_set_fmpz(acb_imagref(aj), r);
            acb_div_fmpz(aj, aj, q, 30);
            acb_add_ui(aj, aj, j, 30);
            acb_get_mag_lower(u, aj);
            mag_div(t, t, u);
        }
        /* 1 / (1 - z0 / (sigma + N + 1)) <= 2 */
        mag_mul_2exp_si(t, t, 1);
        /* the prefactor z0^sigma e^(-z0) / |a| */
        arb_set_fmpz(acb_realref(aj), p);
        arb_div_fmpz(acb_realref(aj), acb_realref(aj), q, 30);
        arb_pow(acb_imagref(aj), z0, acb_realref(aj), 30);
        arb_get_mag(u, acb_imagref(aj));
        mag_mul(t, t, u);
        arb_get_mag_lower(u, z0);
        mag_expinv(u, u);
        mag_mul(t, t, u);
        arb_set_fmpz(acb_realref(aj), p);
        arb_set_fmpz(acb_imagref(aj), r);
        acb_div_fmpz(aj, aj, q, 30);
        acb_get_mag_lower(u, aj);
        mag_div(err, t, u);
        acb_clear(aj);
        mag_clear(t); mag_clear(u);
    }

    return N;
}

/* The Taylor steps: as in arb_hypgeom/gamma_upper_fmpq_step_bsplit.c */

/* sup |t^(a-1) e^(-t)| on |t - z| <= 2^Rexp <= z / 2 */
static void
taylor_M(mag_t M, const arb_t sigma, const mag_t rabs, const arb_t z, slong Rexp)
{
    arb_t t, u;
    mag_t th;

    arb_init(t);
    arb_init(u);
    mag_init(th);

    arb_sub_ui(u, sigma, 1, 53);
    arb_sgn(t, u);
    arb_mul_2exp_si(t, t, Rexp);
    arb_add(t, z, t, 53);
    arb_pow(t, t, u, 53);

    arb_one(u);
    arb_mul_2exp_si(u, u, Rexp);
    arb_sub(u, u, z, 53);
    arb_exp(u, u, 53);

    arb_mul(t, t, u, 53);
    arb_get_mag(M, t);

    /* e^(|Im a| (pi/2) R / z) */
    {
        mag_t R;
        mag_init(R);
        mag_one(R);
        mag_mul_2exp_si(R, R, Rexp);
        arb_get_mag_lower(th, z);
        mag_div(th, R, th);
        mag_clear(R);
    }
    mag_mul(th, th, rabs);
    mag_mul_ui(th, th, 13);
    mag_mul_2exp_si(th, th, -3);   /* pi/2 < 13/8 */
    mag_exp(th, th);
    mag_mul(M, M, th);

    arb_clear(t);
    arb_clear(u);
    mag_clear(th);
}

static slong
mag_geom_choose_N(const mag_t M, const mag_t C, const mag_t tol)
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
taylor_bound(mag_t err, const arb_t sigma, const mag_t rabs, const arb_t z, const mag_t x, slong Rexp, slong N)
{
    mag_t C, M;

    mag_init(C);
    mag_init(M);

    mag_mul_2exp_si(C, x, -Rexp);
    mag_geom_series(err, C, N);

    if (!mag_is_inf(err))
    {
        taylor_M(M, sigma, rabs, z, Rexp);
        mag_mul(err, err, M);
        mag_mul_2exp_si(err, err, Rexp);
        mag_div_ui(err, err, N);
    }

    mag_clear(C);
    mag_clear(M);
}

static slong
taylor_N(const arb_t sigma, const mag_t rabs, const arb_t z, const mag_t x, slong Rexp, const mag_t tol)
{
    mag_t C, M;
    slong N;

    mag_init(C);
    mag_init(M);

    mag_mul_2exp_si(C, x, -Rexp);

    if (mag_cmp_2exp_si(C, 0) < 0)
    {
        taylor_M(M, sigma, rabs, z, Rexp);
        mag_mul_2exp_si(M, M, Rexp);
        N = mag_geom_choose_N(M, C, tol);
    }
    else
    {
        N = WORD_MAX;
    }

    mag_clear(C);
    mag_clear(M);

    return N;
}

static int
taylor_choose(slong * res_N, mag_t err, const arb_t sigma, const mag_t rabs, const arb_t z, const mag_t x, const mag_t tol)
{
    slong N, New, Rexp;
    mag_t zlow;
    int ok;

    mag_init(zlow);
    arb_get_mag_lower(zlow, z);

    Rexp = 0;
    while (mag_cmp_2exp_si(zlow, Rexp + 1) < 0)
        Rexp--;

    N = taylor_N(sigma, rabs, z, x, Rexp, tol);

    while (N > 1 && mag_cmp_2exp_si(x, Rexp - 1) < 0)
    {
        New = taylor_N(sigma, rabs, z, x, Rexp - 1, tol);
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
            New = taylor_N(sigma, rabs, z, x, Rexp + 1, tol);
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
        taylor_bound(err, sigma, rabs, z, x, Rexp, N);
        ok = mag_cmp(err, tol) <= 0;
    }

    mag_clear(zlow);
    return ok;
}

/* the matrix product of the Taylor recurrence, as in
   gamma_upper_fmpq_step_bsplit.c, with a = (p + i r) / q */
static void
taylor_bsplit(acb_mat_t M, arb_t Q, const fmpz_t p, const fmpz_t r, const fmpz_t q,
    const arb_t z0, const arb_t x, slong na, slong nb, int cont, slong prec)
{
    if (nb - na == 0)
    {
        acb_mat_one(M);
    }
    else if (nb - na == 1)
    {
        slong n = na;
        fmpz_t t;

        fmpz_init(t);
        acb_mat_zero(M);

        /* Q = -z0 (n+1) (n+2) q */
        fmpz_mul2_uiui(t, q, n + 1, n + 2);
        arb_mul_fmpz(Q, z0, t, prec);
        arb_neg(Q, Q);

        /* x Q */
        arb_mul(acb_realref(acb_mat_entry(M, 0, 1)), Q, x, prec);

        /* q n x */
        fmpz_mul_ui(t, q, n);
        arb_mul_fmpz(acb_realref(acb_mat_entry(M, 1, 0)), x, t, prec);

        /* x (q (n + z0 + 1) - p - i r) (n + 1) */
        arb_add_ui(acb_realref(acb_mat_entry(M, 1, 1)), z0, n + 1, prec);
        arb_mul_fmpz(acb_realref(acb_mat_entry(M, 1, 1)), acb_realref(acb_mat_entry(M, 1, 1)), q, prec);
        arb_sub_fmpz(acb_realref(acb_mat_entry(M, 1, 1)), acb_realref(acb_mat_entry(M, 1, 1)), p, prec);
        arb_set_fmpz(acb_imagref(acb_mat_entry(M, 1, 1)), r);
        arb_neg(acb_imagref(acb_mat_entry(M, 1, 1)), acb_imagref(acb_mat_entry(M, 1, 1)));
        acb_mul_ui(acb_mat_entry(M, 1, 1), acb_mat_entry(M, 1, 1), n + 1, prec);
        acb_mul_arb(acb_mat_entry(M, 1, 1), acb_mat_entry(M, 1, 1), x, prec);

        acb_set_arb(acb_mat_entry(M, 2, 0), Q);
        acb_set_arb(acb_mat_entry(M, 2, 2), Q);

        fmpz_clear(t);
    }
    else
    {
        acb_mat_t M1, M2;
        arb_t Q2;
        slong m = na + (nb - na) / 2;

        acb_mat_init(M1, 3, 3);
        acb_mat_init(M2, 3, 3);
        arb_init(Q2);

        taylor_bsplit(M1, Q, p, r, q, z0, x, na, m, 1, prec);
        taylor_bsplit(M2, Q2, p, r, q, z0, x, m, nb, cont, prec);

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

        arb_mul(Q, Q2, Q, prec);

        acb_mat_clear(M1);
        acb_mat_clear(M2);
        arb_clear(Q2);
    }
}

/* Gamma(a, z1) from G0 = Gamma(a, z0) and e0 = exp(-z0) */
static int
taylor_step(acb_t G1, const fmpz_t p, const fmpz_t r, const fmpz_t q,
    const arb_t z0, const arb_t z1, const acb_t G0, const arb_t e0,
    const mag_t tol, slong prec)
{
    arb_t x, Q, sigma;
    acb_mat_t M;
    acb_t pre;
    mag_t xmag, err, rabs;
    slong N;
    int ok;

    arb_init(x); arb_init(Q); arb_init(sigma);
    acb_mat_init(M, 3, 3);
    acb_init(pre);
    mag_init(xmag); mag_init(err); mag_init(rabs);

    arb_sub(x, z1, z0, prec);
    arb_get_mag(xmag, x);

    arb_set_fmpz(sigma, p);
    arb_div_fmpz(sigma, sigma, q, 53);
    mag_set_fmpz(rabs, r);
    {
        mag_t qm;
        mag_init(qm);
        mag_set_fmpz_lower(qm, q);
        mag_div(rabs, rabs, qm);
        mag_clear(qm);
    }

    ok = taylor_choose(&N, err, sigma, rabs, z0, xmag, tol);

    if (ok)
    {
        taylor_bsplit(M, Q, p, r, q, z0, x, 0, N, 0, prec);
        acb_mul(acb_mat_entry(M, 2, 0), acb_mat_entry(M, 2, 0), G0, prec);
        pow_exp(pre, p, r, q, z0, e0, -1, prec);
        acb_submul(acb_mat_entry(M, 2, 0), acb_mat_entry(M, 2, 1), pre, prec);
        acb_div_arb(G1, acb_mat_entry(M, 2, 0), Q, prec);
        acb_add_error_mag(G1, err);
    }

    arb_clear(x); arb_clear(Q); arb_clear(sigma);
    acb_mat_clear(M);
    acb_clear(pre);
    mag_clear(xmag); mag_clear(err); mag_clear(rabs);
    return ok;
}

static void
bbr_trunc(arb_t t, const arb_t z, slong b)
{
    arb_mul_2exp_si(t, z, b);
    arf_floor(arb_midref(t), arb_midref(t));
    mag_zero(arb_radref(t));
    arb_mul_2exp_si(t, t, -b);
}

/* The last Gamma(s), kept for repeated evaluations at a fixed s (as in
   approximate functional equations: Gamma((1 + 20 i) / 2) at 4096 bits
   costs 0.9 ms, a third of Gamma(s, z) at z ~ 94); recomputed with a
   quarter more precision when the precision falls short for the same s */
typedef struct
{
    fmpqi_t s;
    acb_t v;
    slong prec;
    int init;
}
gamma_fmpqi_cache_struct;

static FLINT_TLS_PREFIX gamma_fmpqi_cache_struct gamma_fmpqi_cache;
static FLINT_TLS_PREFIX int gamma_fmpqi_cache_registered = 0;

static void
gamma_fmpqi_cache_cleanup(void)
{
    if (gamma_fmpqi_cache.init)
    {
        fmpqi_clear(gamma_fmpqi_cache.s);
        acb_clear(gamma_fmpqi_cache.v);
    }
    gamma_fmpqi_cache.init = 0;
    gamma_fmpqi_cache_registered = 0;
}

static void
gamma_fmpqi_cached(acb_t res, const fmpqi_t s, slong prec)
{
    gamma_fmpqi_cache_struct * C = &gamma_fmpqi_cache;
    slong wp = prec;

    if (C->init && fmpqi_equal(C->s, s))
    {
        if (C->prec >= prec)
        {
            acb_set_round(res, C->v, prec);
            return;
        }
        wp = prec + prec / 4;
    }

    if (!gamma_fmpqi_cache_registered)
    {
        flint_register_cleanup_function(gamma_fmpqi_cache_cleanup);
        gamma_fmpqi_cache_registered = 1;
    }

    if (!C->init)
    {
        fmpqi_init(C->s);
        acb_init(C->v);
        C->init = 1;
    }

    fmpqi_set(C->s, s);
    acb_hypgeom_gamma_fmpqi(C->v, s, wp);
    C->prec = wp;
    acb_set_round(res, C->v, prec);
}

int
_acb_hypgeom_gamma_upper_bb_fmpqi(acb_t res, const fmpqi_t s, const arb_t z, slong prec)
{
    const fmpz * p = fmpzi_realref(fmpqi_numref(s));
    const fmpz * r = fmpzi_imagref(fmpqi_numref(s));
    const fmpz * q = fmpqi_denref(s);
    slong start_bits, bits, wp, N, sh;
    arb_t z0, z1, e0, t;
    acb_t G0, G1, u, v;
    mag_t err, tol;
    fmpz_t w;
    double m, zd, sd, ad;
    int ok = 0;

    if (fmpz_is_zero(r))
        return 0;
    if (!arb_is_exact(z) || !arb_is_positive(z)
        || arf_cmpabs_2exp_si(arb_midref(z), 60) >= 0
        || arf_cmpabs_2exp_si(arb_midref(z), -60) <= 0)
        return 0;
    if (fmpz_bits(p) > 64 || fmpz_bits(r) > 64 || fmpz_bits(q) > 64)
        return 0;

    sd = fmpz_get_d(p) / fmpz_get_d(q);
    ad = hypot(sd, fmpz_get_d(r) / fmpz_get_d(q));
    if (!(ad < 1e9))
        return 0;

    arb_init(z0); arb_init(z1); arb_init(e0); arb_init(t);
    acb_init(G0); acb_init(G1); acb_init(u); acb_init(v);
    mag_init(err); mag_init(tol);
    fmpz_init(w);

    zd = arf_get_d(arb_midref(z), ARF_RND_NEAR);
    start_bits = (prec >= 2048 && zd >= prec / 16.0 && zd <= prec / 2.0) ? 32 : 64;
    while (arf_cmpabs_2exp_si(arb_midref(z), -start_bits / 4) < 0)
        start_bits *= 2;
    bbr_trunc(z0, z, start_bits);
    if (arb_is_zero(z0))
        goto cleanup;

    /* the size of Gamma(a, z_0) */
    zd = arf_get_d(arb_midref(z0), ARF_RND_NEAR);
    if (zd >= 8.0 && zd >= 2.0 * ad + 2.0)
    {
        m = ((sd - 1.0) * log(zd) - zd) * 1.4426950408889634 - 4.0;
    }
    else
    {
        arb_set_fmpz(acb_realref(u), p);
        arb_set_fmpz(acb_imagref(u), r);
        acb_div_fmpz(u, u, q, 64);
        acb_set_arb(v, z0);
        acb_hypgeom_gamma_upper(u, u, v, 0, 64);
        if (!acb_is_finite(u) || acb_contains_zero(u))
            goto cleanup;
        acb_get_mag(err, u);
        m = mag_get_d_log2_approx(err) - 3.0;
    }

    wp = prec + 10;
    mag_set_ui_2exp_si(tol, 1, (slong) m - wp);

    arb_neg(e0, z0);
    arb_exp(e0, e0, wp);

    N = asymp_choose_N(err, p, r, q, z0, tol);
    if (N >= 0)
    {
        ptab_struct * T = flint_malloc(sizeof(ptab_struct));
        acb_t M;
        acb_init(M);
        T->n = 0;
        T->prec = wp;
        if (!setup_w(w, &sh, z0, q, 0))
        {
            acb_clear(M);
            flint_free(T);
            goto cleanup;
        }
        T->w = w;
        asymp_bsplit(G0, M, T, p, r, q, sh, 0, FLINT_MAX(N, 1), 0, wp);
        acb_div_arb(G0, G0, ptab_get(T, FLINT_MAX(N, 1)), wp);
        pow_exp(u, p, r, q, z0, e0, -1, wp);
        acb_mul(G0, G0, u, wp);
        acb_add_error_mag(G0, err);
        ptab_clear(T);
        flint_free(T);
        acb_clear(M);
    }
    else
    {
        /* Gamma(a) - gamma(a, z_0), cancelling by Gamma(a) / Gamma(a, z_0) */
        ptab_struct * T;
        slong wpl;
        double lg, lmax;

        arb_set_fmpz(acb_realref(u), p);
        arb_set_fmpz(acb_imagref(u), r);
        acb_div_fmpz(u, u, q, 64);
        acb_gamma(v, u, 64);
        if (!acb_is_finite(v) || acb_contains_zero(v))
            goto cleanup;
        acb_get_mag(err, v);
        lg = mag_get_d_log2_approx(err);

        /* (the terms of the series reach about 2^lmax, which for complex a
           can be far beyond gamma(a, z_0) and Gamma(a): z_0 = 314, a = 1/2 +
           100 i, the terms ~ 2^4, Gamma(a) ~ 2^-226) */
        N = lower_choose_N(err, &lmax, p, r, q, z0, tol);
        if (N < 0)
            goto cleanup;
        wpl = wp + FLINT_MAX(0, (slong) (FLINT_MAX(lg, lmax) - m) + 4);

        T = flint_malloc(sizeof(ptab_struct));
        T->n = 0;
        T->prec = wpl;
        if (!setup_w(w, &sh, z0, q, 0))
        {
            flint_free(T);
            goto cleanup;
        }
        T->w = w;
        lower_bsplit(G0, G1, T, p, r, q, sh, 0, FLINT_MAX(N, 1), wpl);
        acb_div(G0, G0, G1, wpl);
        /* times z0^a e^(-z0) / a */
        arb_neg(t, z0);
        arb_exp(t, t, wpl);
        pow_exp(u, p, r, q, z0, t, 0, wpl);
        acb_mul(G0, G0, u, wpl);
        arb_set_fmpz(acb_realref(u), p);
        arb_set_fmpz(acb_imagref(u), r);
        acb_div_fmpz(u, u, q, wpl);
        acb_div(G0, G0, u, wpl);
        acb_add_error_mag(G0, err);
        ptab_clear(T);
        flint_free(T);

        gamma_fmpqi_cached(v, s, wpl);
        acb_sub(G0, v, G0, wp);
    }

    if (!acb_is_finite(G0))
        goto cleanup;

    for (bits = 2 * start_bits; bits < wp / 8 && !arb_equal(z0, z); bits *= 2)
    {
        bbr_trunc(z1, z, bits);
        if (arb_equal(z1, z0))
            continue;
        if (!taylor_step(G1, p, r, q, z0, z1, G0, e0, tol, wp))
            goto cleanup;
        arb_sub(t, z0, z1, wp);
        arb_exp(t, t, wp);
        arb_mul(e0, e0, t, wp);
        acb_swap(G0, G1);
        arb_swap(z0, z1);
    }

    if (!arb_equal(z0, z))
    {
        if (!taylor_step(G1, p, r, q, z0, z, G0, e0, tol, wp))
            goto cleanup;
        acb_swap(G0, G1);
    }

    if (acb_is_finite(G0) && acb_rel_accuracy_bits(G0) >= prec - 2)
    {
        acb_set_round(res, G0, prec);
        ok = 1;
    }

cleanup:
    arb_clear(z0); arb_clear(z1); arb_clear(e0); arb_clear(t);
    acb_clear(G0); acb_clear(G1); acb_clear(u); acb_clear(v);
    mag_clear(err); mag_clear(tol);
    fmpz_clear(w);
    return ok;
}
