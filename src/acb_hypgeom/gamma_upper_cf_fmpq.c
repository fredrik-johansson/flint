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
#include "fmpq.h"
#include "arb.h"
#include "acb.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/*
    Gamma(a, z) for rational a and exact real z > 0 of few bits by
    Legendre's continued fraction (DLMF 8.9.2),

        Gamma(a, z) = e^-z z^a / x,
        x = z + (1-a)/(1 + 1/(z + (2-a)/(1 + 2/(z + ...)))),

    that is b_0 + a_1/(b_1 + a_2/(b_2 + ...)) with b_0 = z and, for
    j >= 1, a_(2j-1) = j - a, b_(2j-1) = 1, a_(2j) = j, b_(2j) = z.  With
    a = p/q, the equivalence transformation by q at the odd indices gives
    a_(2j-1) = q j - p, b_(2j-1) = q, a_(2j) = q j, b_(2j) = z (as in
    mp_real/gamma_upper_half.c for a = 1/2).  For a < 1 all the elements
    are positive, so consecutive convergents enclose x and no tail bound
    is needed; for a >= 1, Gamma(a, z) follows from Gamma(a - n, z),
    a - n in [0, 1), by the recurrence Gamma(s + 1, z) = s Gamma(s, z) +
    z^s e^-z, whose terms are all positive.  The convergents come from the
    product of the matrices [b_k a_k; 1 0] by binary splitting, exact
    while the entries are shorter than the precision.

    N steps give c sqrt(N z) bits, c approaching 4.08 (the rate
    exp(-4 sqrt(N z / 2))) from below as N / z grows; measured for
    a = 1/2, -1/2, 1/4 (the rate does not depend much on a) at 8192 bits,
    4.08 - c is about 1.13 (N / z)^(-0.3) for N <= z and 1.13 (N /
    z)^(-0.42) for N >= z (c = 1.95, 2.30, 2.95, 3.73, 3.90, 4.03 at N / z
    = 1/8, 1/4, 1, 16, 64, 1024).  The fraction thus pays where the
    expansion at infinity does not yet converge to the precision (z below
    about prec log 2) but z is large enough that the series at 0, with
    about e z terms and its cancellation, costs more.  Returns 0 if not
    applicable or short of the precision.
*/

/* M = B_(lo+1) ... B_hi, B_k = [b_k 1; a_k 0] (row-major), so that
   [P_k P_(k-1); Q_k Q_(k-1)] = [b_0 1; 1 0] B_1 ... B_k */
static void
cf_bsplit(arb_ptr M, const fmpz_t p, const fmpz_t q, const arb_t z, slong lo, slong hi, slong prec)
{
    if (hi - lo == 1)
    {
        slong k = hi;

        if (k & 1)
        {
            /* b = q, a = q j - p, j = (k + 1) / 2 */
            arb_set_fmpz(M + 0, q);
            arb_mul_ui(M + 2, M + 0, (k + 1) / 2, prec);
            arb_sub_fmpz(M + 2, M + 2, p, prec);
        }
        else
        {
            /* b = z, a = q j, j = k / 2 */
            arb_set(M + 0, z);
            arb_set_fmpz(M + 2, q);
            arb_mul_ui(M + 2, M + 2, k / 2, prec);
        }
        arb_one(M + 1);
        arb_zero(M + 3);
    }
    else
    {
        arb_ptr L, R;
        slong mid = lo + (hi - lo) / 2;

        L = _arb_vec_init(4);
        R = _arb_vec_init(4);
        cf_bsplit(L, p, q, z, lo, mid, prec);
        cf_bsplit(R, p, q, z, mid, hi, prec);
        /* M = L R: the matrices of the lower indices on the left */
        arb_mul(M + 0, L + 0, R + 0, prec);
        arb_addmul(M + 0, L + 1, R + 2, prec);
        arb_mul(M + 1, L + 0, R + 1, prec);
        arb_addmul(M + 1, L + 1, R + 3, prec);
        arb_mul(M + 2, L + 2, R + 0, prec);
        arb_addmul(M + 2, L + 3, R + 2, prec);
        arb_mul(M + 3, L + 2, R + 1, prec);
        arb_addmul(M + 3, L + 3, R + 3, prec);
        _arb_vec_clear(L, 4);
        _arb_vec_clear(R, 4);
    }
}

/* the number of steps for prec bits (see above), 0 if the fraction does
   not apply (z too large against prec: the expansion at infinity) or
   needs more than about 64 prec steps */
slong
_acb_hypgeom_gamma_upper_cf_steps(double z, slong prec)
{
    double target, n, r, c;
    int i;

    if (!(z > 0.0 && z < 1e15))
        return 0;

    target = prec + 16.0;
    n = target / 4.08;
    n = n * n / z;
    for (i = 0; i < 6; i++)
    {
        r = n / z;
        c = 4.08 - 1.13 * pow(r, r <= 1.0 ? -0.3 : -0.42);
        if (c < 1.0)
            return 0;
        n = target / c;
        n = n * n / z;
    }

    n = 1.05 * n + 8.0;
    if (n > 64.0 * prec + 1000.0)
        return 0;
    return (slong) n;
}

int
_acb_hypgeom_gamma_upper_cf_fmpq(arb_t res, const fmpq_t a, const arb_t z, slong prec)
{
    arb_ptr M;
    arb_t x0, x1, t, u;
    fmpz_t n, p0;
    fmpq_t a0;
    slong N, wp, attempt, k, nn;
    int ok = 0;

    if (!arb_is_exact(z) || !arb_is_positive(z)
        || arf_cmpabs_2exp_si(arb_midref(z), 60) >= 0
        || arf_cmpabs_2exp_si(arb_midref(z), -60) <= 0)
        return 0;
    if (fmpz_bits(fmpq_numref(a)) > 64 || fmpz_bits(fmpq_denref(a)) > 64)
        return 0;

    N = _acb_hypgeom_gamma_upper_cf_steps(arf_get_d(arb_midref(z), ARF_RND_DOWN), prec);
    if (N == 0)
        return 0;

    fmpz_init(n); fmpz_init(p0); fmpq_init(a0);

    /* a = a0 + n with a0 < 1, n >= 0 (the recurrence for at most 100 steps) */
    fmpz_fdiv_q(n, fmpq_numref(a), fmpq_denref(a));
    if (fmpz_sgn(n) <= 0)
    {
        fmpz_zero(n);
        fmpq_set(a0, a);
    }
    else
    {
        if (fmpz_cmp_ui(n, 100) > 0)
        {
            fmpz_clear(n); fmpz_clear(p0); fmpq_clear(a0);
            return 0;
        }
        fmpz_submul(p0, n, fmpq_denref(a));
        fmpz_add(p0, p0, fmpq_numref(a));
        fmpq_set_fmpz_frac(a0, p0, fmpq_denref(a));
    }
    nn = fmpz_get_si(n);

    M = _arb_vec_init(4);
    arb_init(x0); arb_init(x1); arb_init(t); arb_init(u);

    wp = prec + 16 + 2 * FLINT_BIT_COUNT(nn);

    for (attempt = 0; attempt < 2 && !ok; attempt++)
    {
        /* [P_N P_(N-1); Q_N Q_(N-1)] = [b_0 1; 1 0] M: the convergents
           P_N / Q_N = (b_0 M_00 + M_10) / M_00 and P_(N-1) / Q_(N-1) =
           (b_0 M_01 + M_11) / M_01 */
        cf_bsplit(M, fmpq_numref(a0), fmpq_denref(a0), z, 0, N, wp);

        arb_mul(t, M + 0, z, wp);
        arb_add(t, t, M + 2, wp);
        arb_div(x0, t, M + 0, wp);
        arb_mul(u, M + 1, z, wp);
        arb_add(u, u, M + 3, wp);
        arb_div(x1, u, M + 1, wp);

        /* the value lies between the convergents */
        arb_union(x0, x0, x1, wp);

        if (arb_is_finite(x0) && arb_rel_accuracy_bits(x0) >= prec + 6)
        {
            /* g = 1 / x, then g <- (a0 + k) g + z^k for k = 0, ..., n - 1,
               and Gamma(a, z) = e^-z z^a0 g */
            arb_inv(x0, x0, wp);
            arb_one(x1);
            for (k = 0; k < nn; k++)
            {
                arb_set_fmpq(t, a0, wp);
                arb_add_ui(t, t, k, wp);
                arb_mul(x0, x0, t, wp);
                arb_add(x0, x0, x1, wp);
                if (k + 1 < nn)
                    arb_mul(x1, x1, z, wp);
            }

            arb_set_fmpq(u, a0, wp);
            arb_pow(t, z, u, wp);
            arb_neg(u, z);
            arb_exp(u, u, wp);
            arb_mul(t, t, u, wp);
            arb_mul(t, t, x0, wp);

            if (arb_rel_accuracy_bits(t) >= prec - 2)
            {
                arb_set_round(res, t, prec);
                ok = 1;
            }
            break;
        }
        else
        {
            N += N / 4 + 8;
        }
    }

    _arb_vec_clear(M, 4);
    arb_clear(x0); arb_clear(x1); arb_clear(t); arb_clear(u);
    fmpz_clear(n); fmpz_clear(p0); fmpq_clear(a0);
    return ok;
}

/*
    The same fraction for z of any length, by the forward recurrence of
    the numerators and denominators P_k = b_k P_(k-1) + a_k P_(k-2), Q_k
    likewise, with the elements of the equivalence transformation by q
    above: per pair of steps two multiplications by z and small integers
    otherwise, where the binary splitting would multiply matrices of
    full-length entries.  The denominators grow (all elements positive),
    so that the recurrence is stable, with the bits of the number of steps
    as guard bits; the convergents N and N - 1 enclose x as above.
    Returns 0 if not applicable or short of the precision.
*/
int
_acb_hypgeom_gamma_upper_cf_fmpq_forward(arb_t res, const fmpq_t a, const arb_t z, slong prec)
{
    arb_t P0, P1, Q0, Q1, t, u;
    fmpz_t n, p0, c;
    fmpq_t a0;
    slong N, wp, k, nn;
    int ok = 0;

    if (!arb_is_exact(z) || !arb_is_positive(z)
        || arf_cmpabs_2exp_si(arb_midref(z), 60) >= 0
        || arf_cmpabs_2exp_si(arb_midref(z), -60) <= 0)
        return 0;
    if (fmpz_bits(fmpq_numref(a)) > 64 || fmpz_bits(fmpq_denref(a)) > 64)
        return 0;

    N = _acb_hypgeom_gamma_upper_cf_steps(arf_get_d(arb_midref(z), ARF_RND_DOWN), prec);
    if (N == 0)
        return 0;

    fmpz_init(n); fmpz_init(p0); fmpz_init(c); fmpq_init(a0);

    /* a = a0 + n with a0 < 1, n >= 0 (at most 100 steps of the recurrence) */
    fmpz_fdiv_q(n, fmpq_numref(a), fmpq_denref(a));
    if (fmpz_sgn(n) <= 0)
    {
        fmpz_zero(n);
        fmpq_set(a0, a);
    }
    else
    {
        if (fmpz_cmp_ui(n, 100) > 0)
        {
            fmpz_clear(n); fmpz_clear(p0); fmpz_clear(c); fmpq_clear(a0);
            return 0;
        }
        fmpz_submul(p0, n, fmpq_denref(a));
        fmpz_add(p0, p0, fmpq_numref(a));
        fmpq_set_fmpz_frac(a0, p0, fmpq_denref(a));
    }
    nn = fmpz_get_si(n);

    arb_init(P0); arb_init(P1); arb_init(Q0); arb_init(Q1);
    arb_init(t); arb_init(u);

    wp = prec + 16 + FLINT_BIT_COUNT(N) + 2 * FLINT_BIT_COUNT(nn);

    /* P_(-1) = 1, P_0 = b_0 = z, Q_(-1) = 0, Q_0 = 1 (P1, Q1 the latest) */
    arb_one(P0);
    arb_set(P1, z);
    arb_zero(Q0);
    arb_one(Q1);

    for (k = 1; k <= N; k++)
    {
        if (k & 1)
        {
            /* b = q, a = q j - p, j = (k + 1) / 2 */
            fmpz_mul_ui(c, fmpq_denref(a0), (k + 1) / 2);
            fmpz_sub(c, c, fmpq_numref(a0));
            arb_mul_fmpz(t, P0, c, wp);
            arb_addmul_fmpz(t, P1, fmpq_denref(a0), wp);
            arb_mul_fmpz(u, Q0, c, wp);
            arb_addmul_fmpz(u, Q1, fmpq_denref(a0), wp);
        }
        else
        {
            /* b = z, a = q j, j = k / 2 */
            fmpz_mul_ui(c, fmpq_denref(a0), k / 2);
            arb_mul_fmpz(t, P0, c, wp);
            arb_addmul(t, P1, z, wp);
            arb_mul_fmpz(u, Q0, c, wp);
            arb_addmul(u, Q1, z, wp);
        }
        arb_swap(P0, P1);
        arb_swap(P1, t);
        arb_swap(Q0, Q1);
        arb_swap(Q1, u);
    }

    /* x between P_N / Q_N and P_(N-1) / Q_(N-1) */
    arb_div(t, P1, Q1, wp);
    arb_div(u, P0, Q0, wp);
    arb_union(t, t, u, wp);

    if (arb_is_finite(t) && arb_rel_accuracy_bits(t) >= prec + 6)
    {
        /* g = 1 / x, then g <- (a0 + k) g + z^k for k < n, and Gamma(a, z)
           = e^-z z^a0 g */
        arb_inv(t, t, wp);
        arb_one(u);
        for (k = 0; k < nn; k++)
        {
            arb_set_fmpq(P0, a0, wp);
            arb_add_ui(P0, P0, k, wp);
            arb_mul(t, t, P0, wp);
            arb_add(t, t, u, wp);
            if (k + 1 < nn)
                arb_mul(u, u, z, wp);
        }

        if (!fmpq_is_zero(a0))
        {
            arb_set_fmpq(P0, a0, wp);
            arb_pow(u, z, P0, wp);
            arb_mul(t, t, u, wp);
        }
        arb_neg(u, z);
        arb_exp(u, u, wp);
        arb_mul(t, t, u, wp);

        if (arb_is_finite(t) && arb_rel_accuracy_bits(t) >= prec - 2)
        {
            arb_set_round(res, t, prec);
            ok = 1;
        }
    }

    arb_clear(P0); arb_clear(P1); arb_clear(Q0); arb_clear(Q1);
    arb_clear(t); arb_clear(u);
    fmpz_clear(n); fmpz_clear(p0); fmpz_clear(c); fmpq_clear(a0);
    return ok;
}
