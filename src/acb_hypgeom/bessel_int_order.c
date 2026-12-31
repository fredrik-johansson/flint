/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Y_n(z) and K_n(z) for a large integer order n with |z|^2 << n, from
    the limit formulas (DLMF 10.8.1, 10.31.1)

      Y_n(z) = -(1/pi) (z/2)^(-n) sum_(k<n) (n-k-1)!/k! u^k + R_Y,
      K_n(z) = (1/2) (z/2)^(-n) sum_(k<n) (n-k-1)!/k! (-u)^k + R_K,

    u = z^2/4, where the finite sum is truncated after N terms: with
    t_k = (n-k-1)!/((n-1)! k!) (+-u)^k, |t_(k+1)/t_k| = |u|/((k+1)(n-k-1)),
    which is at most 1/2 for N <= k < n - 1 when |u| <= n/8 and
    |u| <= (N+1) n / 4, so the omitted terms are at most 2 |t_N|.  The
    rest, the terms with log(z/2) J_n or I_n and with psi, is bounded by

      |R| <= |z/2|^n / n! e^(2|u|/(n+1)) (2 |log(z/2)| + 2 log(2n+2) + 2)

    (|J_n|, |I_n| <= |z/2|^n e^(|u|/(n+1)) / n!, |psi(k+1) + psi(n+k+1)|
    <= 2 log(n+k+1) + 2), smaller than the main term by about
    (e |u| / n)^n.  The finite sum of the full limit formula has n terms,
    which is not feasible for large n (the series of
    acb_hypgeom_bessel_k_0f1_series then asks for n terms too), so Y_n
    and K_n of large order with small z went to the integration (0.6-3 ms
    at 64 bits for n ~ 2^400).
*/

#include <math.h>
#include "acb.h"
#include "acb_poly.h"
#include "acb_hypgeom.h"

/* the forward recurrence for P (yk_int_P_forward) up to this working
   precision, the series in e by rectangular splitting beyond */
#define YK_INT_FORWARD_PREC 4096
#include "acb_hypgeom/impl.h"

/* Y or K (scaled: times e^z) */
int
_acb_hypgeom_bessel_yk_int_order(acb_t res, int kind, int scaled,
    const acb_t nu, const acb_t z, slong prec)
{
    acb_t u, t, S, P, lz;
    arb_t nn, c;
    mag_t err, m, un, tmp;
    fmpz_t n;
    slong k, N, wp, wpe, en;
    int ok = 0, neg = 0;
    double ud, nd;

    if (!acb_is_exact(nu) || !acb_is_int(nu) || !acb_is_exact(z)
        || !acb_is_finite(z) || acb_contains_zero(z))
        return 0;
    /* on the cut (principal branch, arg z = pi): from -z > 0 with
       Y_n(-x) = (-1)^n (Y_n(x) + 2i J_n(x)), K_n(-x) = (-1)^n K_n(x)
       - pi i I_n(x) (DLMF 10.11.2, 10.34.2) */
    if (!arb_is_positive(acb_realref(z)) && arb_is_zero(acb_imagref(z)))
    {
        acb_t w, v;

        if (!arb_is_negative(acb_realref(z)))
            return 0;

        acb_init(w);
        acb_init(v);
        acb_neg(w, z);
        ok = _acb_hypgeom_bessel_yk_int_order(res, kind, 0, nu, w, prec);
        if (ok)
        {
            /* (Y_n, K_n are real on x > 0: the imaginary part is then the
               term with J_n or I_n alone, to its own accuracy) */
            arb_zero(acb_imagref(res));
            fmpz_init(n);
            arf_get_fmpz(n, arb_midref(acb_realref(nu)), ARF_RND_DOWN);
            if (kind == ACB_HYPGEOM_KIND_BESSEL_Y)
            {
                acb_hypgeom_bessel_j(v, nu, w, prec);
                acb_mul_onei(v, v);
                acb_mul_2exp_si(v, v, 1);
                acb_add(res, res, v, prec);
                if (fmpz_is_odd(n))
                    acb_neg(res, res);
            }
            else
            {
                if (fmpz_is_odd(n))
                    acb_neg(res, res);
                acb_hypgeom_bessel_i(v, nu, w, prec);
                acb_const_pi(w, prec);
                acb_mul(v, v, w, prec);
                acb_div_onei(v, v);
                acb_add(res, res, v, prec);
                if (scaled)
                {
                    acb_exp(v, z, prec);
                    acb_mul(res, res, v, prec);
                }
            }
            fmpz_clear(n);
        }
        acb_clear(w);
        acb_clear(v);
        return ok;
    }

    fmpz_init(n);
    arf_get_fmpz(n, arb_midref(acb_realref(nu)), ARF_RND_DOWN);
    if (fmpz_sgn(n) < 0)
    {
        fmpz_neg(n, n);
        neg = 1;
    }
    if (fmpz_cmp_ui(n, 64) < 0)
    {
        fmpz_clear(n);
        return 0;
    }

    nd = fmpz_get_d(n);
    {
        double zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
        double zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
        ud = 0.25 * (zr * zr + zi * zi);
    }
    if (!(ud <= nd / 8.0) || !isfinite(nd))
    {
        fmpz_clear(n);
        return 0;
    }

    /* N: |t_N| <= 2^(-prec - 10), with log2 |t_k| ~ k log2(|u| / n) - log2 k!
       (the terms beyond n/2 are smaller still); and |u| <= (N + 1) n / 4 */
    {
        /* (with (n-1)...(n-k) >= (n/2)^k for k <= n/2) */
        double l = 0.0, lq = log2(fmax(2.0 * ud, 1e-300) / nd);
        for (N = 1; N < 10 * prec + 100 && N <= nd / 2.0; N++)
        {
            l += lq - log2((double) N);
            if (l < -(double) prec - 12.0 && ud <= (N + 1) * nd / 4.0)
                break;
        }
        if (N >= 10 * prec + 100 || N > nd / 2.0)
        {
            fmpz_clear(n);
            return 0;
        }
    }

    acb_init(u); acb_init(t); acb_init(S); acb_init(P); acb_init(lz);
    arb_init(nn); arb_init(c);
    mag_init(err); mag_init(m); mag_init(un); mag_init(tmp);

    wp = prec + 20 + FLINT_BIT_COUNT(N);
    arb_set_fmpz(nn, n);

    /* u = +- z^2 / 4 (sign + for Y, - for K) */
    acb_mul(u, z, z, wp);
    acb_mul_2exp_si(u, u, -2);
    if (kind == ACB_HYPGEOM_KIND_BESSEL_K)
        acb_neg(u, u);

    /* S = sum_(k<N) t_k, t_(k+1) = t_k u / ((k+1)(n-k-1)) */
    acb_one(t);
    acb_one(S);
    for (k = 0; k + 1 < N; k++)
    {
        acb_mul(t, t, u, wp);
        arb_sub_ui(c, nn, k + 1, wp);
        arb_mul_ui(c, c, k + 1, wp);
        acb_div_arb(t, t, c, wp);
        acb_add(S, S, t, wp);
    }
    /* the omitted terms: at most 2 |t_N| = 2 |t_(N-1)| |u| / (N (n - N)) */
    acb_get_mag(err, t);
    acb_get_mag(m, u);
    mag_mul(err, err, m);
    arb_sub_ui(c, nn, N, MAG_BITS);
    arb_mul_ui(c, c, N, MAG_BITS);
    arb_get_mag_lower(tmp, c);
    mag_div(err, err, tmp);
    mag_mul_2exp_si(err, err, 1);
    acb_add_error_mag(S, err);

    /* P = (n-1)! (z/2)^(-n) = exp(lgamma(n) - n log(z/2)) */
    en = fmpz_bits(n);
    wpe = wp + en + 2 * FLINT_BIT_COUNT(en) + 10;
    acb_mul_2exp_si(lz, z, -1);
    acb_log(lz, lz, wpe);
    arb_lgamma(c, nn, wpe);
    acb_mul_arb(P, lz, nn, wpe);
    acb_neg(P, P);
    arb_add(acb_realref(P), acb_realref(P), c, wpe);
    if (scaled)
        acb_add(P, P, z, wpe);
    /* (to the bits of the exponent: arb_exp gives up otherwise) */
    acb_exp(P, P, wpe);

    acb_mul(S, S, P, wp);
    if (kind == ACB_HYPGEOM_KIND_BESSEL_Y)
    {
        arb_const_pi(c, wp);
        acb_div_arb(S, S, c, wp);
        acb_neg(S, S);
    }
    else
        acb_mul_2exp_si(S, S, -1);

    /* the rest: |R| <= |z/2|^n / n! e^(2|u|/(n+1)) (2 |log(z/2)| + 2 log(2n+2) + 2),
       relative to |P| = (n-1)! |z/2|^(-n): |z/2|^(2n) / (n! (n-1)!) e^... (...) */
    {
        arb_t L, q;
        arb_init(L); arb_init(q);

        /* log of the ratio: 2n log|z/2| - lgamma(n+1) - lgamma(n) + 2|u|/(n+1) */
        acb_abs(q, z, MAG_BITS + en);
        arb_mul_2exp_si(q, q, -1);
        arb_log(q, q, MAG_BITS + en);
        arb_mul(q, q, nn, MAG_BITS + en);
        arb_mul_2exp_si(q, q, 1);
        arb_add_ui(c, nn, 1, MAG_BITS + en);
        arb_lgamma(L, c, MAG_BITS + en);
        arb_sub(q, q, L, MAG_BITS + en);
        arb_lgamma(L, nn, MAG_BITS + en);
        arb_sub(q, q, L, MAG_BITS + en);
        acb_get_mag(m, u);
        arf_set_mag(arb_midref(L), m);
        mag_zero(arb_radref(L));
        arb_mul_2exp_si(L, L, 1);
        arb_div(L, L, c, MAG_BITS);
        arb_add(q, q, L, MAG_BITS + en);
        if (scaled)
            arb_add(q, q, acb_realref(z), MAG_BITS + en);
        arb_exp(q, q, MAG_BITS + en + 10);

        /* (2 |log(z/2)| + 2 log(2n+2) + 2) */
        acb_get_mag(m, lz);
        mag_mul_2exp_si(m, m, 1);
        arb_mul_2exp_si(L, c, 1);
        arb_log(L, L, MAG_BITS);
        arb_mul_2exp_si(L, L, 1);
        arb_add_ui(L, L, 2, MAG_BITS);
        arb_get_mag(tmp, L);
        mag_add(m, m, tmp);
        arb_get_mag(tmp, q);
        mag_mul(m, m, tmp);

        /* times |P| (and 1/pi for Y, 1/2 for K: at most 1) */
        acb_get_mag(tmp, P);
        mag_mul(m, m, tmp);
        acb_add_error_mag(S, m);

        arb_clear(L); arb_clear(q);
    }

    /* Y_(-n) = (-1)^n Y_n, K_(-n) = K_n */
    if (neg && kind == ACB_HYPGEOM_KIND_BESSEL_Y && fmpz_is_odd(n))
        acb_neg(S, S);

    acb_set_round(res, S, prec);
    ok = acb_is_finite(res);

    acb_clear(u); acb_clear(t); acb_clear(S); acb_clear(P); acb_clear(lz);
    arb_clear(nn); arb_clear(c);
    mag_clear(err); mag_clear(m); mag_clear(un); mag_clear(tmp);
    fmpz_clear(n);
    return ok;
}

/*
    Y_n(z) and K_n(z) of integer order by the full limit formulas (DLMF
    10.8.1, 10.31.1), with x = -z^2/4 for Y and x = z^2/4 for K:

      Y_n = -(1/pi) (z/2)^(-n) (n-1)! F + (z/2)^n ((2/pi) log(z/2) S - (1/pi) Psi),
      K_n = (1/2) (z/2)^(-n) (n-1)! F + (-1)^n (z/2)^n (-log(z/2) S + Psi / 2),

    F = sum_(k<n) x^k / (k! (1-n)_k) (the finite sum; (n-k-1)!/(n-1)! =
    (-1)^k / (1-n)_k), S = sum_k x^k / (k! (n+k)!) and
    Psi = sum_k (psi(k+1) + psi(n+k+1)) x^k / (k! (n+k)!).  With
    P(e) = sum_k x^k / ((1+e)_k (n+1+e)_k) = P0 + P1 e + ..., the
    derivative of 1/((1+e)_k (n+1+e)_k) gives -(H_k + H_(n+k) - H_n), so
    that S = P0 / n! and Psi = (-P1 + (H_n - 2 gamma) P0) / n!.  F is a
    hypergeometric sum and P a series in e of length 2 without poles, so
    both are summed by the generic code in O(sqrt) full products.  The
    series of K_0F1 with the order as a series asks for n terms in series
    arithmetic and the cancellation of 1/sin(pi (n + e)): Y_1000(1) at
    33220 bits took 60 ms by it (Y_1000.25(1): 2.7 ms).
*/
/* P0 = sum_(k<N) T_k and P1 = sum_(k<N) T'_k with T_k = x^k / (k! (n+k)! / n!)
   and T'_k = -h_k T_k, h_k = H_k + H_(n+k) - H_n (the coefficients of
   P(e) above), by the forward recurrence with D = (k+1)(n+k+1),
   c = n+2k+2:

     T_(k+1) = x T_k / D,    T'_(k+1) = (x T'_k - c T_(k+1)) / D,

   six scalar operations per term with small integers.  If D_N >= 2 |x|,
   the later ratios |x| / D_k are at most 1/2, and since h_k <= h_N + (k-N)
   d_N with d_k = 1/(k+1) + 1/(n+k+1) <= 2 and h_N <= 2 H_N <= 2N, the
   rest is at most 2 |T_N| and (4N + 4) |T_N|.  Returns 0 if that
   condition fails or D does not fit in a word.  (At low precision this
   takes the place of the generic series in e: Y_10(13.75) at 53 bits
   took 44 us by it, against 8 us for Y_10.25) */
static int
yk_int_P_forward(acb_t P0, acb_t P1, const acb_t x, ulong n, slong N, slong wp)
{
    acb_t T, Td, U, V;
    mag_t xm, tm;
    slong k;
    int real, ok = 1;

    if (N < 1 || (ulong) N >= (UWORD(1) << (FLINT_BITS / 2 - 2))
        || n >= (UWORD(1) << (FLINT_BITS / 2 - 2)))
        return 0;

    mag_init(xm);
    mag_init(tm);
    acb_get_mag(xm, x);
    /* D_N = (N+1)(n+N+1) >= 2 |x| */
    mag_mul_2exp_si(tm, xm, 1);
    if (mag_cmp_2exp_si(tm, FLINT_BITS - 2) >= 0
        || mag_get_d(tm) > (double) (N + 1) * (double) (n + N + 1))
    {
        mag_clear(xm);
        mag_clear(tm);
        return 0;
    }

    real = acb_is_real(x);
    acb_init(T); acb_init(Td); acb_init(U); acb_init(V);

    /* (in double-double arithmetic up to 96 bits, and up to 112 for
       x > 0, where the terms are positive: Y_5(3) at 64 bits 9.7 -> 7.4
       us, K_1(1) at 53 bits 4.6 -> 3.3, Y_10(13.75) 16.8 -> 12.5) */
    if (real && (wp <= 96 || (wp <= 112 && arb_is_positive(acb_realref(x))))
        && _acb_hypgeom_bessel_int_limit_P_d2(P0, P1, T, x, n, N, wp))
        goto rest;

    acb_one(T);
    acb_zero(Td);
    acb_zero(P0);
    acb_zero(P1);

    for (k = 0; k < N; k++)
    {
        ulong D = (ulong) (k + 1) * (n + k + 1);
        ulong c = n + 2 * k + 2;

        if (real)
        {
            arb_add(acb_realref(P0), acb_realref(P0), acb_realref(T), wp);
            arb_add(acb_realref(P1), acb_realref(P1), acb_realref(Td), wp);
            arb_mul(acb_realref(U), acb_realref(T), acb_realref(x), wp);
            arb_div_ui(acb_realref(T), acb_realref(U), D, wp);
            arb_mul(acb_realref(V), acb_realref(Td), acb_realref(x), wp);
            arb_submul_ui(acb_realref(V), acb_realref(T), c, wp);
            arb_div_ui(acb_realref(Td), acb_realref(V), D, wp);
        }
        else
        {
            acb_add(P0, P0, T, wp);
            acb_add(P1, P1, Td, wp);
            acb_mul(U, T, x, wp);
            acb_div_ui(T, U, D, wp);
            acb_mul(V, Td, x, wp);
            acb_submul_ui(V, T, c, wp);
            acb_div_ui(Td, V, D, wp);
        }
    }

rest:
    /* the rest */
    acb_get_mag(tm, T);
    mag_mul_2exp_si(xm, tm, 1);
    mag_mul_ui(tm, tm, 4 * (ulong) N + 4);
    if (real)
    {
        arb_add_error_mag(acb_realref(P0), xm);
        arb_add_error_mag(acb_realref(P1), tm);
    }
    else
    {
        acb_add_error_mag(P0, xm);
        acb_add_error_mag(P1, tm);
    }

    acb_clear(T); acb_clear(Td); acb_clear(U); acb_clear(V);
    mag_clear(xm);
    mag_clear(tm);
    return ok;
}

int
_acb_hypgeom_bessel_yk_int_limit(acb_t res, int kind, int scaled,
    const acb_t nu, const acb_t z, slong prec)
{
    acb_t x, F, P0, P1, w, t, lz;
    acb_struct b[2];
    acb_poly_struct bp[2];
    acb_poly_t zp, Pp;
    arb_t c;
    ulong n;
    slong wp;
    int neg = 0, ok;

    if (!acb_is_int(nu) || !acb_is_finite(z) || acb_contains_zero(z)
        || arf_cmpabs_2exp_si(arb_midref(acb_realref(nu)), 30) > 0)
        return 0;

    {
        slong ns = arf_get_si(arb_midref(acb_realref(nu)), ARF_RND_DOWN);
        if (ns < 0)
        {
            neg = 1;
            ns = -ns;
        }
        n = ns;
    }
    /* (the finite sum and n! cost about n small steps and the bits of n!) */
    if (n > 4 * (ulong) prec + 1000)
        return 0;

    wp = prec + 10;

    acb_init(x); acb_init(F); acb_init(P0); acb_init(P1); acb_init(w); acb_init(t);
    acb_init(lz); acb_init(b + 0); acb_init(b + 1);
    acb_poly_init(bp + 0); acb_poly_init(bp + 1);
    acb_poly_init(zp); acb_poly_init(Pp);
    arb_init(c);

    /* x = -+ z^2 / 4 */
    acb_mul(x, z, z, wp);
    acb_mul_2exp_si(x, x, -2);
    if (kind == ACB_HYPGEOM_KIND_BESSEL_Y)
        acb_neg(x, x);

    /* F (n terms), times (n-1)! (z/2)^(-n).  For |x| <= (n-1)/2 the
       ratios |x| / ((k+1)(n-k-1)) are at most 1/2, and the sum is
       truncated once a term is below 2^(-wp) (F >= 1/2; the rest is at
       most twice the next term); otherwise all n terms */
    acb_zero(F);
    if (n > 0)
    {
        mag_t xm, tm;
        mag_init(xm); mag_init(tm);
        acb_get_mag(xm, x);
        if (mag_cmp_2exp_si(xm, 60) < 0 && 2.0 * mag_get_d(xm) <= (double) (n - 1))
        {
            /* (the number of terms N from the ratios in doubles; the
               generic sum of N terms by rectangular splitting or binary
               splitting, and the rest at most twice the next term, for
               which the sum gives a bound: term by term, the two
               divisions per term at full precision took most of the
               15 ms for Y_2000(3) at 33220 bits) */
            double lx = log2(mag_get_d(xm)), lt = 0.0;
            slong N;
            for (N = 0; N + 1 < (slong) n; N++)
            {
                lt += lx - log2((double) (N + 1)) - log2((double) ((slong) n - N - 1));
                if (lt < -(double) wp - 10.0)
                    break;
            }
            N += 1;     /* terms 0, ..., N - 1 */
            acb_set_si(b + 0, 1 - (slong) n);
            acb_one(b + 1);
            if (N >= (slong) n)
            {
                acb_hypgeom_pfq_sum(F, t, NULL, 0, b, 2, x, n - 1, wp);
                acb_neg(t, x);
                acb_pow_ui(t, t, n - 1, wp);
                arb_fac_ui(c, n - 1, wp);
                acb_div_arb(t, t, c, wp);
                acb_div_arb(t, t, c, wp);
                acb_add(F, F, t, wp);
            }
            else
            {
                acb_hypgeom_pfq_sum(F, t, NULL, 0, b, 2, x, N, wp);
                acb_get_mag(tm, t);
                mag_mul_2exp_si(tm, tm, 1);
                acb_add_error_mag(F, tm);
            }
        }
        else
        {
            /* (the terms k < n - 1, and the term n - 1, (-x)^(n-1) /
               (n-1)!^2, apart: with n terms the sum would form
               (1-n)_n = 0, and the next term that it returns is not
               accurate) */
            acb_set_si(b + 0, 1 - (slong) n);
            acb_one(b + 1);
            acb_hypgeom_pfq_sum(F, t, NULL, 0, b, 2, x, n - 1, wp);
            acb_neg(t, x);
            acb_pow_ui(t, t, n - 1, wp);
            arb_fac_ui(c, n - 1, wp);
            acb_div_arb(t, t, c, wp);
            acb_div_arb(t, t, c, wp);
            acb_add(F, F, t, wp);
        }
        mag_clear(xm); mag_clear(tm);
        arb_fac_ui(c, n - 1, wp);
        acb_mul_arb(F, F, c, wp);
    }

    /* P0, P1 */
    acb_poly_set_coeff_si(bp + 0, 0, 1);
    acb_poly_set_coeff_si(bp + 0, 1, 1);
    acb_poly_set_coeff_si(bp + 1, 0, n + 1);
    acb_poly_set_coeff_si(bp + 1, 1, 1);
    acb_poly_set_acb(zp, x);
    /* (by rectangular splitting with exact short block numerators where
       that applies, else the generic series in e) */
    {
        acb_struct pb[4], PP[2];
        int have;
        acb_init(pb); acb_init(pb + 1); acb_init(pb + 2); acb_init(pb + 3);
        acb_init(PP); acb_init(PP + 1);
        acb_one(pb);
        acb_set_ui(pb + 1, n + 1);
        acb_one(pb + 2);
        acb_one(pb + 3);
        have = 0;
        if (wp <= YK_INT_FORWARD_PREC)
        {
            /* (the number of terms from the ratios in doubles: until a
               term is 2^(-wp-10) of the largest and the ratio below 1/2) */
            double ax = 0.0, lx, lt = 0.0, lmax = 0.0;
            slong N;
            mag_t xm;
            mag_init(xm);
            acb_get_mag(xm, x);
            if (mag_cmp_2exp_si(xm, 60) < 0)
            {
                ax = mag_get_d(xm);
                lx = log2(ax);
                for (N = 0; N < 100000; N++)
                {
                    double D = (double) (N + 1) * ((double) n + N + 1);
                    if (lt < lmax - (double) wp - 10.0 && D >= 2.0 * ax + 1.0)
                        break;
                    lt += lx - log2(D);
                    lmax = FLINT_MAX(lmax, lt);
                }
                if (N < 100000)
                    have = yk_int_P_forward(P0, P1, x, n, N, wp);
            }
            mag_clear(xm);
        }
        if (have)
            ;
        else if ((have = _acb_hypgeom_pfq_jet_rs(PP, NULL, NULL, 0, pb, pb + 2, 2, x, 2, wp)))
        {
            acb_swap(P0, PP);
            acb_swap(P1, PP + 1);
        }
        else
        {
            acb_hypgeom_pfq_series_direct(Pp, NULL, 0, bp, 2, zp, 0, -1, 2, wp);
            acb_poly_get_coeff_acb(P0, Pp, 0);
            acb_poly_get_coeff_acb(P1, Pp, 1);
        }
        acb_clear(pb); acb_clear(pb + 1); acb_clear(pb + 2); acb_clear(pb + 3);
        acb_clear(PP); acb_clear(PP + 1);
    }

    /* Psi n! = -P1 + (H_n - 2 gamma) P0, in P1; S n! = P0 */
    arb_set_ui(c, n + 1);
    arb_digamma(c, c, wp);      /* H_n - gamma */
    {
        arb_t g;
        arb_init(g);
        arb_const_euler(g, wp);
        arb_sub(c, c, g, wp);
        arb_clear(g);
    }
    acb_mul_arb(t, P0, c, wp);
    acb_sub(P1, t, P1, wp);

    /* lz = log(z/2), w = (z/2)^n / n! */
    acb_mul_2exp_si(lz, z, -1);
    acb_pow_ui(w, lz, n, wp);
    acb_log(lz, lz, wp);
    arb_fac_ui(c, n, wp);
    acb_div_arb(w, w, c, wp);

    if (kind == ACB_HYPGEOM_KIND_BESSEL_Y)
    {
        /* (z/2)^n ((2/pi) log(z/2) S - (1/pi) Psi) - (1/pi) (z/2)^(-n) (n-1)! F */
        acb_mul(t, lz, P0, wp);
        acb_mul_2exp_si(t, t, 1);
        acb_sub(t, t, P1, wp);
        acb_mul(t, t, w, wp);
        if (n > 0)
        {
            acb_mul_2exp_si(P0, z, -1);
            acb_pow_ui(P0, P0, n, wp);
            acb_div(F, F, P0, wp);
            acb_sub(t, t, F, wp);
        }
        arb_const_pi(c, wp);
        acb_div_arb(t, t, c, wp);
        if (neg && (n & 1))
            acb_neg(t, t);
    }
    else
    {
        /* (1/2) (z/2)^(-n) (n-1)! F + (-1)^n (z/2)^n (Psi / 2 - log(z/2) S) */
        acb_mul(t, lz, P0, wp);
        acb_mul_2exp_si(P1, P1, -1);
        acb_sub(t, P1, t, wp);
        acb_mul(t, t, w, wp);
        if (n & 1)
            acb_neg(t, t);
        if (n > 0)
        {
            acb_mul_2exp_si(P0, z, -1);
            acb_pow_ui(P0, P0, n, wp);
            acb_div(F, F, P0, wp);
            acb_mul_2exp_si(F, F, -1);
            acb_add(t, t, F, wp);
        }
        if (scaled)
        {
            acb_exp(w, z, wp);
            acb_mul(t, t, w, wp);
        }
    }

    acb_set_round(res, t, prec);
    ok = acb_is_finite(res);

    acb_clear(x); acb_clear(F); acb_clear(P0); acb_clear(P1); acb_clear(w); acb_clear(t);
    acb_clear(lz); acb_clear(b + 0); acb_clear(b + 1);
    acb_poly_clear(bp + 0); acb_poly_clear(bp + 1);
    acb_poly_clear(zp); acb_poly_clear(Pp);
    arb_clear(c);
    return ok;
}
