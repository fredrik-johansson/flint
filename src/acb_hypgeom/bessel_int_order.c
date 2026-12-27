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
#include "acb_hypgeom.h"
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
