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
#include "fmpz_vec.h"
#include "fmpz_poly.h"
#include "acb.h"
#include "acb_poly.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/*
    The truncated hypergeometric series s = sum_(k<n) t_k, t_(k+1) = t_k
    u(k) / v(k), u(k) = z prod (a_i + k), v(k) = prod (b_j + k), by
    baby-step giant-step in the value domain (Bostan-Gaudry-Schost
    doubling, as in arb_hypgeom/gamma_saddle_bsgs.c).

    With M(k) = [[u(k), 0], [v(k), v(k)]], (t_(k+1), s_(k+1)) v(k) =
    M(k) (t_k, s_k), and P_d(x) = M(x+d-1) ... M(x) = [[A, 0], [C, B]]
    has entries of degree <= delta d in x, delta = max(p, q, 1). The
    values of P_d at x = i d, i = 0..delta d, are extended to i = delta d +
    1 .. 4 delta d + 1 by Lagrange interpolation on the progression (a
    middle product of the weighted samples in fixed point with an exact
    integer kernel, with error bounds from window sums of the kernel),
    and P_2d(2 d j) = P_d((2j+1) d) P_d(2 j d). At the last level d = D,
    the samples of P_D are extended to the c = floor(n / D) points needed
    and applied to (T, S, B) = (t, s, 1) times a common factor; the last
    n - c D < D terms are added by the forward recurrence. The cost is
    O(sqrt(n)) full multiplications and O(log n) middle products of
    length O(sqrt(n)), against O(n) multiplications for the forward
    recurrence and O(sqrt(n) log(n)^2) for the polynomial version
    (pfq_sum_fme).

    The extrapolation amplifies the errors of the samples; the working
    precision has a measured allowance for it, and any further loss shows
    in the radius of the result.
*/

#define NE 3    /* A, B, C */

/* fixed point: X_i = (M_i + i M'_i + err) 2^e, |err| 2^e <= u in both
   parts; sets e and returns 1, or returns 0 if a value is not finite or
   its exponent is out of the range of a word (less a margin) */
static int
_to_fixed(slong * ep, fmpz * Mre, fmpz * Mim, mag_t u, acb_srcptr X, slong len, slong prec)
{
    slong i, emax = WORD_MIN, e;
    mag_t t, mx;

    mag_init(t);
    mag_init(mx);

    for (i = 0; i < len; i++)
    {
        if (!acb_is_finite(X + i))
        {
            mag_clear(t);
            mag_clear(mx);
            return 0;
        }
        arb_get_mag(t, acb_realref(X + i));
        mag_max(mx, mx, t);
        arb_get_mag(t, acb_imagref(X + i));
        mag_max(mx, mx, t);
    }

    if (!mag_is_zero(mx))
    {
        if (!fmpz_fits_si(MAG_EXPREF(mx)) || MAG_EXP(mx) > (WORD_MAX >> 2) || MAG_EXP(mx) < -(WORD_MAX >> 2))
        {
            mag_clear(t);
            mag_clear(mx);
            return 0;
        }
        emax = MAG_EXP(mx);
    }
    else
        emax = 0;
    mag_clear(mx);

    e = emax - prec - 4;
    mag_zero(u);

    for (i = 0; i < len; i++)
    {
        arf_get_fmpz_fixed_si(Mre + i, arb_midref(acb_realref(X + i)), e);
        arf_get_fmpz_fixed_si(Mim + i, arb_midref(acb_imagref(X + i)), e);
        if (mag_cmp(u, arb_radref(acb_realref(X + i))) < 0)
            mag_set(u, arb_radref(acb_realref(X + i)));
        if (mag_cmp(u, arb_radref(acb_imagref(X + i))) < 0)
            mag_set(u, arb_radref(acb_imagref(X + i)));
    }

    mag_one(t);
    mag_mul_2exp_si(t, t, e);
    mag_add(u, u, t);
    mag_clear(t);

    *ep = e;
    return 1;
}

/* Lagrange extension on the progression: from f(0..n) of a polynomial of
   degree <= n, f(n + 1 + k), k < m, as

       f(n+1+k) = Num_k / Den * sum_i g_i K_(k-i+n),
       g_i = f(i) binom(n, i) (-1)^(n-i),
       K_t = L / (t + 1), t = 0..n+m-1, L = lcm(1, ..., n + m),
       Num_k = (k+1)_(n+1) / n!,  Den = L. */
typedef struct
{
    slong n, m, lenK;
    fmpz * K;
    fmpz * Ksum;    /* prefix sums of K */
    fmpz * Num;
    fmpz * binom;
    fmpz_t Den;
}
_ext_struct;

static void
_lcm_upto(fmpz_t L, slong N)
{
    fmpz_t v;
    slong t;

    fmpz_init(v);
    fmpz_one(L);
    for (t = 2; t <= N; t++)
    {
        fmpz_set_ui(v, t);
        fmpz_lcm(L, L, v);
    }
    fmpz_clear(v);
}

static void
_ext_init(_ext_struct * S, slong n, slong m)
{
    slong t, k, i;

    S->n = n;
    S->m = m;
    S->lenK = n + m;
    S->K = _fmpz_vec_init(S->lenK);
    S->Ksum = _fmpz_vec_init(S->lenK + 1);
    S->Num = _fmpz_vec_init(m);
    S->binom = _fmpz_vec_init(n + 1);
    fmpz_init(S->Den);

    _lcm_upto(S->Den, S->lenK);

    for (t = 0; t < S->lenK; t++)
    {
        fmpz_divexact_ui(S->K + t, S->Den, t + 1);
        fmpz_add(S->Ksum + t + 1, S->Ksum + t, S->K + t);
    }

    /* Num_0 = n + 1, Num_(k+1) = Num_k (k + n + 2) / (k + 1) */
    fmpz_set_ui(S->Num, n + 1);
    for (k = 0; k + 1 < m; k++)
    {
        fmpz_mul_ui(S->Num + k + 1, S->Num + k, k + n + 2);
        fmpz_divexact_ui(S->Num + k + 1, S->Num + k + 1, k + 1);
    }

    /* binom(n, i) (-1)^(n-i) */
    fmpz_one(S->binom);
    for (i = 0; i < n; i++)
    {
        fmpz_mul_ui(S->binom + i + 1, S->binom + i, n - i);
        fmpz_divexact_ui(S->binom + i + 1, S->binom + i + 1, i + 1);
    }
    for (i = 0; i <= n; i++)
        if ((n - i) & 1)
            fmpz_neg(S->binom + i, S->binom + i);
}

static void
_ext_clear(_ext_struct * S)
{
    _fmpz_vec_clear(S->K, S->lenK);
    _fmpz_vec_clear(S->Ksum, S->lenK + 1);
    _fmpz_vec_clear(S->Num, S->m);
    _fmpz_vec_clear(S->binom, S->n + 1);
    fmpz_clear(S->Den);
}

/* out[k] = f(n+1+k) * Den, k < m, from the samples f(0..n); returns 0
   (with indeterminate output) if the samples are out of range */
static int
_ext_apply(acb_ptr out, acb_srcptr f, const _ext_struct * S, slong prec)
{
    slong n = S->n, m = S->m, i, k, e;
    int ok;
    fmpz *Gr, *Gi, *Cr, *Ci;
    acb_ptr g;
    fmpz_t ws;
    mag_t u, t;

    Gr = _fmpz_vec_init(n + 1);
    Gi = _fmpz_vec_init(n + 1);
    Cr = _fmpz_vec_init(m);
    Ci = _fmpz_vec_init(m);
    g = _acb_vec_init(n + 1);
    fmpz_init(ws);
    mag_init(u);
    mag_init(t);
    ok = 1;

    for (i = 0; i <= n; i++)
        acb_mul_fmpz(g + i, f + i, S->binom + i, prec);

    if (!_to_fixed(&e, Gr, Gi, u, g, n + 1, prec))
    {
        /* (out of range: no information) */
        for (k = 0; k < m; k++)
            acb_indeterminate(out + k);
        ok = 0;
        goto cleanup;
    }

    _fmpz_poly_mulmid(Cr, S->K, S->lenK, Gr, n + 1, n, n + m);
    if (!_fmpz_vec_is_zero(Gi, n + 1))
        _fmpz_poly_mulmid(Ci, S->K, S->lenK, Gi, n + 1, n, n + m);

    for (k = 0; k < m; k++)
    {
        /* the window of K for output k: t = k-i+n, i = 0..n */
        fmpz_sub(ws, S->Ksum + FLINT_MIN(k + n + 1, S->lenK), S->Ksum + k);
        mag_set_fmpz(t, ws);
        mag_mul(t, t, u);
        mag_mul_fmpz(t, t, S->Num + k);

        fmpz_mul(Cr + k, Cr + k, S->Num + k);
        fmpz_mul(Ci + k, Ci + k, S->Num + k);
        arb_set_round_fmpz(acb_realref(out + k), Cr + k, prec);
        arb_set_round_fmpz(acb_imagref(out + k), Ci + k, prec);
        acb_mul_2exp_si(out + k, out + k, e);
        arb_add_error_mag(acb_realref(out + k), t);
        arb_add_error_mag(acb_imagref(out + k), t);
    }

cleanup:
    _fmpz_vec_clear(Gr, n + 1);
    _fmpz_vec_clear(Gi, n + 1);
    _fmpz_vec_clear(Cr, m);
    _fmpz_vec_clear(Ci, m);
    _acb_vec_clear(g, n + 1);
    fmpz_clear(ws);
    mag_clear(u);
    mag_clear(t);
    return ok;
}

/* u(k) = z prod (a_i + k), v(k) = prod (b_j + k) */
static void
_uv(acb_t u, acb_t v, acb_srcptr a, slong p, acb_srcptr b, slong q,
    const acb_t z, slong k, slong prec)
{
    acb_t w;
    slong i;

    acb_init(w);

    acb_set(u, z);
    for (i = 0; i < p; i++)
    {
        acb_add_ui(w, a + i, k, prec);
        acb_mul(u, u, w, prec);
    }

    acb_one(v);
    for (i = 0; i < q; i++)
    {
        if (i == 0)
            acb_add_ui(v, b, k, prec);
        else
        {
            acb_add_ui(w, b + i, k, prec);
            acb_mul(v, v, w, prec);
        }
    }

    acb_clear(w);
}

/* (T, S, B) <- (u T, v (S + T), v B) */
static void
_step(acb_t T, acb_t S, acb_t B, const acb_t u, const acb_t v, slong prec)
{
    acb_add(S, S, T, prec);
    acb_mul(S, S, v, prec);
    acb_mul(T, T, u, prec);
    acb_mul(B, B, v, prec);
}

/* The block length D = r 2^m (P_r computed directly at the delta r + 1
   first samples, then m doublings), minimizing a model of the cost in
   full multiplications: (delta r + 1) r (p + q + 3) for the first
   samples; per doubling at d, 4 (2 delta d + 1) for the products and
   about 0.6 per sample for the extensions of the three entries (from the
   measured time of the middle products); 0.6 c for the last extension,
   4 c for the c = floor(n / D) steps of the combination and (n - c D)
   (p + q + 3) for the remaining terms; times (wp / prec)^1.5 for the
   guard bits, about 3.5 delta D.  (Choosing D near sqrt(n / (4 delta))
   alone gave r = 3 with no doubling for n = 100, p = q = 3, at twice the
   cost of r = 1, D = 4, and slower than pfq_sum_fme at high precision.)
   Returns 0 if no D >= 2 leaves c >= delta D + 1. */
static int
_choose_D(slong * D, slong * r, slong n, slong p, slong q, slong delta, slong prec)
{
    slong rr, m, DD, c, d, best_D = 0, best_r = 0;
    double best = HUGE_VAL, cost, wp;
    double cm = 4.0;

    for (rr = 1; rr <= 8; rr++)
    {
        for (m = 0; m < FLINT_BITS - 2; m++)
        {
            DD = rr << m;
            if (DD < 2)
                continue;
            c = n / DD;
            if (c < delta * DD + 1)
                break;

            cost = (double) (delta * rr + 1) * rr * (p + q + 3);
            for (d = rr; d < DD; d *= 2)
                cost += cm * (2 * delta * d + 1) + 0.6 * 3 * (4 * delta * d + 2);
            cost += 0.6 * 3 * c + cm * c + (double) (n - c * DD) * (p + q + 3);
            wp = prec + 3.5 * delta * DD + 2 * FLINT_BIT_COUNT(n) + 20;
            cost *= pow(wp / prec, 1.5);

            if (cost < best)
            {
                best = cost;
                best_D = DD;
                best_r = rr;
            }
        }
    }

    *D = best_D;
    *r = best_r;
    return best_D >= 2;
}

static int
_pfq_sum_bgs(acb_t s, acb_t t,
    acb_srcptr a, slong p, acb_srcptr b, slong q,
    const acb_t z, slong n, slong prec)
{
    slong delta, D, r, c, i, j, k, e, d, nn, mext, cap, xcap, wp;
    int ok = 1, tzero = 0;
    acb_ptr F[NE], X;
    acb_t T, S, B, u, v;
    _ext_struct E;

    if (p > _ACB_HYPGEOM_PFQ_SUM_BGS_MAX || q > _ACB_HYPGEOM_PFQ_SUM_BGS_MAX
        || n < 16 || (double) n > 1e12)
        return 0;

    if (!acb_is_finite(z) || !_acb_vec_is_finite(a, p) || !_acb_vec_is_finite(b, q))
        return 0;

    /* a terminating series (a_i = -m, m < n - 1): the terms k > m vanish,
       so the sum has m + 1 terms and t = 0 exactly, as in the forward
       recurrence (which stops there); a pole b_j + k = 0 among the terms
       that are taken has no finite value (as for a = b = -m) */
    for (i = 0; i < p; i++)
    {
        if (acb_is_int(a + i) && arf_sgn(arb_midref(acb_realref(a + i))) <= 0
            && arf_cmpabs_ui(arb_midref(acb_realref(a + i)), n - 1) < 0)
        {
            n = arf_get_si(arb_midref(acb_realref(a + i)), ARF_RND_DOWN);
            n = -n + 1;
            tzero = 1;
        }
    }

    if (n < 16)
        return 0;

    for (i = 0; i < q; i++)
    {
        acb_t w;
        double x;
        int bad;

        x = arf_get_d(arb_midref(acb_realref(b + i)), ARF_RND_NEAR);
        if (x > 0.5)
            continue;
        if (x < -(double) n)
            continue;

        acb_init(w);
        acb_add_si(w, b + i, (slong) floor(-x + 0.5), prec);
        bad = acb_contains_zero(w);
        acb_clear(w);

        if (bad)
            return 0;
    }

    delta = FLINT_MAX(1, FLINT_MAX(p, q));
    if (!_choose_D(&D, &r, n, p, q, delta, prec))
        return 0;
    c = n / D;

    /* the extrapolations lose about 3.5 delta D bits in total when the
       entries grow over the sample range (parameters small compared to
       delta D^2, the roots of the entries near the samples), and up to
       about 7.5 delta D bits when they are nearly constant there (large
       parameters); measured, with an interpolation in rho = max
       |parameter| / (delta D^2) */
    {
        double rho = 0.0, g;

        for (i = 0; i < p + q; i++)
        {
            acb_srcptr x = (i < p) ? a + i : b + i - p;
            g = arf_get_d(arb_midref(acb_realref(x)), ARF_RND_UP);
            rho = FLINT_MAX(rho, fabs(g));
            g = arf_get_d(arb_midref(acb_imagref(x)), ARF_RND_UP);
            rho = FLINT_MAX(rho, fabs(g));
        }

        rho = rho / ((double) delta * D * D);
        g = delta * D * (3.5 + 4.0 * rho / (rho + 0.5));

        /* a parameter c near -m, 0 <= m < n: the entries are small at
           the sample containing the step m, with an error relative to
           the larger samples where it was extrapolated */
        for (i = 0; i < p + q; i++)
        {
            acb_srcptr x = (i < p) ? a + i : b + i - p;
            double xr = arf_get_d(arb_midref(acb_realref(x)), ARF_RND_NEAR);

            if (xr < 0.5 && xr > -(double) n)
            {
                acb_t w;
                acb_init(w);
                acb_get_mid(w, x);
                acb_add_si(w, w, (slong) floor(-xr + 0.5), 64);
                if (arf_cmpabs_2exp_si(arb_midref(acb_realref(w)), -2) < 0 &&
                    arf_cmpabs_2exp_si(arb_midref(acb_imagref(w)), -2) < 0)
                {
                    slong ex = FLINT_MAX(arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(w))),
                        arf_abs_bound_lt_2exp_si(arb_midref(acb_imagref(w))));
                    if (ex != -ARF_PREC_EXACT)
                        g += FLINT_MIN(-ex, prec);
                }
                acb_clear(w);
            }
        }
        wp = prec + 2 * FLINT_BIT_COUNT(n) + 20 + (slong) g;
    }

    cap = FLINT_MAX(2 * delta * D + 2, c) + 1;
    xcap = FLINT_MAX(3 * delta * D + 2, c) + 1;

    for (e = 0; e < NE; e++)
        F[e] = _acb_vec_init(cap);
    X = _acb_vec_init(NE * xcap);
    acb_init(T);
    acb_init(S);
    acb_init(B);
    acb_init(u);
    acb_init(v);

    /* P_r at x = i r, i = 0..delta r, directly */
    for (i = 0; i <= delta * r; i++)
    {
        acb_one(F[0] + i);
        acb_one(F[1] + i);
        acb_zero(F[2] + i);

        for (k = i * r; k < (i + 1) * r; k++)
        {
            _uv(u, v, a, p, b, q, z, k, wp);
            _step(F[0] + i, F[2] + i, F[1] + i, u, v, wp);
        }
    }

    for (d = r; ; d *= 2)
    {
        int last = (d == D);

        nn = delta * d;
        mext = last ? c - nn - 1 : 3 * nn + 1;

        if (mext > 0)
        {
            /* the entries A, B, C have degrees p d, q d, delta d: each is
               extended from the samples its degree needs (a constant is
               copied), to the samples nn + 1 .. nn + mext */
            fmpz_t Den;
            slong deg[NE];

            deg[0] = p * d;
            deg[1] = q * d;
            deg[2] = FLINT_MAX(p, q) * d;

            /* the scale Den = lcm(1, ..., nn + mext), the same for the
               three extensions (deg[e] + m2 = nn + mext) */
            fmpz_init(Den);
            _lcm_upto(Den, nn + mext);

            for (e = 0; e < NE; e++)
            {
                acb_ptr Xe = X + e * xcap;

                if (deg[e] == 0)
                {
                    acb_mul_fmpz(Xe, F[e], Den, wp);
                    for (k = 1; k < mext; k++)
                        acb_set(Xe + k, Xe);
                }
                else
                {
                    /* samples 0 .. deg[e], extended to deg[e] + 1 ..
                       nn + mext; the first nn - deg[e] of these are
                       the stored samples, rescaled */
                    slong m2 = nn + mext - deg[e];
                    acb_ptr Y = _acb_vec_init(m2);

                    _ext_init(&E, deg[e], m2);
                    if (!_ext_apply(Y, F[e], &E, wp))
                        ok = 0;
                    for (k = 0; k < mext; k++)
                        acb_swap(Xe + k, Y + nn - deg[e] + k);
                    _ext_clear(&E);
                    _acb_vec_clear(Y, m2);
                }

                for (i = 0; i <= nn; i++)
                    acb_mul_fmpz(F[e] + i, F[e] + i, Den, wp);
            }

            fmpz_clear(Den);
        }

        if (last)
            break;

        /* P_2d(2d j) = P_d((2j+1) d) P_d(2j d), j = 0..2 nn, increasing
           (samples 2j, 2j+1 >= j are read before j is overwritten) */
        for (j = 0; j <= 2 * nn; j++)
        {
            acb_srcptr A1, B1, C1, A2, B2, C2;
            slong i1 = 2 * j, i2 = 2 * j + 1;

#define SAMPLE(ee, ii) (((ii) <= nn) ? F[ee] + (ii) : X + (ee) * xcap + (ii) - nn - 1)
            A1 = SAMPLE(0, i1); B1 = SAMPLE(1, i1); C1 = SAMPLE(2, i1);
            A2 = SAMPLE(0, i2); B2 = SAMPLE(1, i2); C2 = SAMPLE(2, i2);
#undef SAMPLE

            /* [A2 0; C2 B2] [A1 0; C1 B1] */
            acb_mul(T, C2, A1, wp);
            acb_addmul(T, B2, C1, wp);
            acb_mul(S, A2, A1, wp);
            acb_mul(B, B2, B1, wp);

            acb_swap(F[0] + j, S);
            acb_swap(F[1] + j, B);
            acb_swap(F[2] + j, T);
        }
    }

    /* combine: (T, S, B) <- (A T, C T + B S, B B) over the c samples of
       P_D at x = i D, then the remaining terms forward */
    acb_one(T);
    acb_zero(S);
    acb_one(B);

    for (i = 0; i < c; i++)
    {
        acb_srcptr Ai, Bi, Ci;

        Ai = (i <= delta * D) ? F[0] + i : X + 0 * xcap + i - delta * D - 1;
        Bi = (i <= delta * D) ? F[1] + i : X + 1 * xcap + i - delta * D - 1;
        Ci = (i <= delta * D) ? F[2] + i : X + 2 * xcap + i - delta * D - 1;

        acb_mul(S, S, Bi, wp);
        acb_addmul(S, Ci, T, wp);
        acb_mul(T, T, Ai, wp);
        acb_mul(B, B, Bi, wp);
    }

    for (k = c * D; k < n; k++)
    {
        _uv(u, v, a, p, b, q, z, k, wp);
        _step(T, S, B, u, v, wp);
    }

    acb_div(s, S, B, prec);
    if (tzero)
        acb_zero(t);
    else
        acb_div(t, T, B, prec);

    /* (values out of the range of the fixed-point extension: declined) */

    for (e = 0; e < NE; e++)
        _acb_vec_clear(F[e], cap);
    _acb_vec_clear(X, NE * xcap);
    acb_clear(T);
    acb_clear(S);
    acb_clear(B);
    acb_clear(u);
    acb_clear(v);

    return ok;
}

/* Upper bounds for |s(a', b', z') - s(a, b, z)| and |t(a', b', z') -
   t(a, b, z)| over the balls (a', b', z') around the midpoints (a, b, z):
   with t_k' / t_k = prod_(l<k) [prod_i (1 + e_i,l) / prod_j (1 + f_j,l)]
   (1 + g)^k, |e_i,l| <= rad(a_i) / |a_i + l|, |f_j,l| <= rad(b_j) /
   |b_j + l| < 1/2, |g| <= rad(z) / |z| < 1/2, |t_k' - t_k| <= |t_k|
   (exp(rho_k) - 1) <= |t_k| rho_k exp(rho_k), where rho_k sums |e|,
   |f| / (1 - |f|) and |g| / (1 - |g|) over l < k. The radii are scaled
   by 2^-R (R the largest radius exponent) and the magnitudes are kept as
   doubles with separate exponents, with a relative slack for the
   roundings (the operands are below 2^60 in magnitude). Returns 0 if a
   parameter is too large, if b_j + l or z can come too close to 0, or if
   rho_k is not small (imprecise input). */
static int
_propagation_bounds(mag_t es, mag_t et, acb_srcptr a, slong p,
    acb_srcptr b, slong q, const acb_t z, slong n)
{
    double ar[_ACB_HYPGEOM_PFQ_SUM_BGS_MAX], ai[_ACB_HYPGEOM_PFQ_SUM_BGS_MAX],
        ra[_ACB_HYPGEOM_PFQ_SUM_BGS_MAX], br[_ACB_HYPGEOM_PFQ_SUM_BGS_MAX],
        bi[_ACB_HYPGEOM_PFQ_SUM_BGS_MAX], rb[_ACB_HYPGEOM_PFQ_SUM_BGS_MAX];
    /* at the integer k = m_c nearest to -c, |c + k| < 1/2 may suffer
       cancellation in double arithmetic: bounds [lo, hi] from ball
       arithmetic there */
    slong ma[_ACB_HYPGEOM_PFQ_SUM_BGS_MAX], mb[_ACB_HYPGEOM_PFQ_SUM_BGS_MAX];
    double loa[_ACB_HYPGEOM_PFQ_SUM_BGS_MAX], hia[_ACB_HYPGEOM_PFQ_SUM_BGS_MAX],
        lob[_ACB_HYPGEOM_PFQ_SUM_BGS_MAX];
    double zr, zi, rz, zabs, zlo, g, T, S, rho, h, sl, v, ex, rscale;
    slong i, k, R, Texp, Sexp, ve;
    const double eps = 1e-13;
    mag_t m, rmax;
    int ee;

    mag_init(m);
    mag_init(rmax);

    /* R: the exponent of the largest radius */
    for (i = 0; i < p + q + 1; i++)
    {
        acb_srcptr X = (i < p) ? a + i : (i < p + q) ? b + i - p : z;
        mag_hypot(m, arb_radref(acb_realref(X)), arb_radref(acb_imagref(X)));
        if (mag_cmp(m, rmax) > 0)
            mag_set(rmax, m);
    }

    R = mag_is_zero(rmax) ? 0 : MAG_EXP(rmax);
    if (R > 0 || (double) R < -1e12)
    {
        mag_clear(m);
        mag_clear(rmax);
        return 0;
    }

    /* the midpoints as doubles, the radii times 2^-R (upper bounds) */
#define GETD(xr, xi, rad, X) \
    do { \
        xr = arf_get_d(arb_midref(acb_realref(X)), ARF_RND_NEAR); \
        xi = arf_get_d(arb_midref(acb_imagref(X)), ARF_RND_NEAR); \
        mag_hypot(m, arb_radref(acb_realref(X)), arb_radref(acb_imagref(X))); \
        mag_mul_2exp_si(m, m, -R); \
        rad = mag_get_d(m) * (1 + eps); \
        if (!(fabs(xr) < 1e15 && fabs(xi) < 1e15)) goto fail; \
    } while (0)

    for (i = 0; i < p; i++)
        GETD(ar[i], ai[i], ra[i], a + i);
    for (i = 0; i < q; i++)
        GETD(br[i], bi[i], rb[i], b + i);
    GETD(zr, zi, rz, z);
#undef GETD

    for (i = 0; i < p + q; i++)
    {
        acb_srcptr X = (i < p) ? a + i : b + i - p;
        double xr = (i < p) ? ar[i] : br[i - p];
        slong mm = -1;
        double lo = 0.0, hi = 0.0;

        if (xr < 0.5 && xr > -(double) n)
        {
            acb_t w;
            acb_init(w);
            mm = (slong) floor(-xr + 0.5);
            acb_get_mid(w, X);
            acb_add_si(w, w, mm, 64);
            {
                arf_t f;
                arf_init(f);
                acb_get_mag_lower(m, w);
                arf_set_mag(f, m);
                lo = arf_get_d(f, ARF_RND_DOWN);
                acb_get_mag(m, w);
                arf_set_mag(f, m);
                hi = arf_get_d(f, ARF_RND_UP);
                arf_clear(f);
            }
            acb_clear(w);
        }

        if (i < p)
        {
            ma[i] = mm; loa[i] = lo; hia[i] = hi;
        }
        else
        {
            mb[i - p] = mm; lob[i - p] = lo;
        }
    }

    /* rscale = 2^R as a double, or 0 below the double range (only used
       in exp(rho), where it may be rounded up to 2^-1000) */
    rscale = ldexp(1.0, (int) FLINT_MAX(R, -1000));

    h = sqrt(zr * zr + zi * zi);
    sl = eps * (h + fabs(zr) + fabs(zi));
    zabs = h + sl + rz * rscale;
    zlo = h - sl;
    if (!(zlo > 0.0) || !(rz * rscale < 0.5 * zlo))
        goto fail;
    g = rz / (zlo - rz * rscale) * (1 + eps);     /* scaled by 2^-R */

    /* |t_k| <= T 2^Texp, sum_(l<k) |t_l| rho_l exp(rho_l) <= S 2^(Sexp+R),
       rho = rho_k 2^-R */
    T = 1.0;
    Texp = 0;
    S = 0.0;
    Sexp = 0;
    rho = 0.0;

    for (k = 0; ; k++)
    {
        /* the term k */
        ex = rho * exp(rho * rscale) * (1 + eps);
        v = T * ex;
        ve = Texp;

        if (k == n)
            break;

        if (v != 0.0)
        {
            if (S == 0.0)
            {
                S = v;
                Sexp = ve;
            }
            else
            {
                if (ve > Sexp)
                {
                    S = ldexp(S, (int) FLINT_MAX(Sexp - ve, -2000));
                    Sexp = ve;
                }
                else
                {
                    v = ldexp(v, (int) FLINT_MAX(ve - Sexp, -2000));
                }
                S = (S + v) * (1 + eps);
            }
            S = frexp(S, &ee);
            Sexp += ee;
        }

        /* T <- T |z'| prod |a_i' + k| / prod |b_j' + k|, rho += ... */
        T *= zabs;
        rho += g;
        for (i = 0; i < p; i++)
        {
            double lo, hi;

            if (k == ma[i])
            {
                lo = loa[i];
                hi = hia[i];
            }
            else
            {
                h = sqrt((ar[i] + k) * (ar[i] + k) + ai[i] * ai[i]);
                sl = eps * (fabs(ar[i]) + fabs(ai[i]) + k + 1.0 + h);
                lo = h - sl;
                hi = h + sl;
            }

            T *= hi + ra[i] * rscale;
            if (ra[i] != 0.0)
            {
                if (!(lo > 0.0))
                    goto fail;
                rho += ra[i] / lo * (1 + eps);
            }
        }
        for (i = 0; i < q; i++)
        {
            if (k == mb[i])
            {
                h = lob[i];
            }
            else
            {
                h = sqrt((br[i] + k) * (br[i] + k) + bi[i] * bi[i]);
                sl = eps * (fabs(br[i]) + fabs(bi[i]) + k + 1.0 + h);
                h = h - sl;
            }
            if (!(h > 0.0) || !(rb[i] * rscale < 0.5 * h))
                goto fail;
            T /= h - rb[i] * rscale;
            if (rb[i] != 0.0)
                rho += rb[i] / (h - rb[i] * rscale) * (1 + eps);
        }
        T *= (1 + 4 * (p + q + 2) * eps);
        rho *= (1 + eps);

        if (!(T < HUGE_VAL) || !(T > 0.0))
            goto fail;
        T = frexp(T, &ee);
        Texp += ee;

        /* the bound is meant for small relative perturbations (it is
           loose when rho_k is not small); otherwise decline, as for a
           magnitude out of the range of doubles in one step */
        if (!(rho * rscale < 0.0625) || !(T > 0.0) || !(T < 1.0))
            goto fail;
    }

    /* the term n: t_n */
    mag_set_d(et, v * (1 + eps));
    mag_mul_2exp_si(et, et, ve + R);
    mag_set_d(es, S * (1 + eps));
    mag_mul_2exp_si(es, es, Sexp + R);

    mag_clear(m);
    mag_clear(rmax);
    return 1;

fail:
    mag_clear(m);
    mag_clear(rmax);
    return 0;
}

int
_acb_hypgeom_pfq_sum_bgs(acb_t s, acb_t t,
    acb_srcptr a, slong p, acb_srcptr b, slong q,
    const acb_t z, slong n, slong prec)
{
    acb_ptr am, bm;
    acb_t zm;
    mag_t es, et;
    slong i;
    int ok, exact;

    if (p > _ACB_HYPGEOM_PFQ_SUM_BGS_MAX || q > _ACB_HYPGEOM_PFQ_SUM_BGS_MAX)
        return 0;

    exact = acb_is_exact(z);
    for (i = 0; i < p; i++)
        exact = exact && acb_is_exact(a + i);
    for (i = 0; i < q; i++)
        exact = exact && acb_is_exact(b + i);

    if (exact)
        return _pfq_sum_bgs(s, t, a, p, b, q, z, n, prec);

    /* the extrapolation would amplify the radii of the input like the
       roundings: sum at the midpoints and bound the effect of the radii
       separately */
    mag_init(es);
    mag_init(et);

    ok = _propagation_bounds(es, et, a, p, b, q, z, n);

    if (ok)
    {
        am = _acb_vec_init(p);
        bm = _acb_vec_init(q);
        acb_init(zm);

        for (i = 0; i < p; i++)
            acb_get_mid(am + i, a + i);
        for (i = 0; i < q; i++)
            acb_get_mid(bm + i, b + i);
        acb_get_mid(zm, z);

        ok = _pfq_sum_bgs(s, t, am, p, bm, q, zm, n, prec);

        if (ok)
        {
            /* (real input: the image is real) */
            int real = acb_is_real(z) && _acb_vec_is_real(a, p) && _acb_vec_is_real(b, q);

            if (real)
            {
                arb_add_error_mag(acb_realref(s), es);
                arb_add_error_mag(acb_realref(t), et);
            }
            else
            {
                acb_add_error_mag(s, es);
                acb_add_error_mag(t, et);
            }
        }

        _acb_vec_clear(am, p);
        _acb_vec_clear(bm, q);
        acb_clear(zm);
    }

    mag_clear(es);
    mag_clear(et);

    return ok;
}

/*
    The same for a jet: sum_(k<n) t_k(e) mod e^m, t_0 = 1, t_(k+1) = t_k w /
    (b + k + beta e), with exact b, beta and w (p = 0, q = 1, as in the
    jets in s of the incomplete gamma function).  The entries of P_d are
    series in e whose coefficients are polynomials in x of degree <= d
    (A = w^d does not depend on x or e), so each coefficient is extended
    on its own; the products are those of truncated series.  No tail.
*/

/* X <- X (v0 + beta e) mod e^m */
static void
_ser_mul_lin(acb_ptr X, const acb_t v0, const acb_t beta, slong m, slong prec)
{
    slong j;
    acb_t t;
    acb_init(t);
    for (j = m - 1; j >= 1; j--)
    {
        acb_mul(t, X + j - 1, beta, prec);
        acb_mul(X + j, X + j, v0, prec);
        acb_add(X + j, X + j, t, prec);
    }
    acb_mul(X, X, v0, prec);
    acb_clear(t);
}

int
_acb_hypgeom_pfq_jet_bgs_sum(acb_ptr res, const acb_t b, const acb_t beta,
    const acb_t w, slong n, slong m, slong prec)
{
    slong D, r, c, i, j, k, d, nn, mext, cap, xcap, wp;
    acb_ptr FA, FB, FC, XA, XB, XC, S, B, P, Q, col, ext;
    acb_t T, v0;
    double rho, g, x;
    int ok = 1;

    if (m < 1 || n < 16 || (double) n > 1e12)
        return 0;
    if (!acb_is_exact(b) || !acb_is_exact(beta) || !acb_is_exact(w)
        || !acb_is_finite(b) || !acb_is_finite(beta) || !acb_is_finite(w))
        return 0;
    if (arf_cmpabs_2exp_si(arb_midref(acb_realref(b)), 60) > 0
        || arf_cmpabs_2exp_si(arb_midref(acb_imagref(b)), 60) > 0)
        return 0;

    /* no b + k = 0 among the terms */
    x = arf_get_d(arb_midref(acb_realref(b)), ARF_RND_NEAR);
    if (x <= 0.5 && x >= -(double) n && arb_is_zero(acb_imagref(b))
        && arf_is_int(arb_midref(acb_realref(b))))
        return 0;

    if (!_choose_D(&D, &r, n, 0, 1, 1, prec))
        return 0;
    c = n / D;

    /* guard bits as for the values (_pfq_sum_bgs), and for a b near a
       nonpositive integer */
    rho = fmax(fabs(x), fabs(arf_get_d(arb_midref(acb_imagref(b)), ARF_RND_UP)));
    rho = rho / ((double) D * D);
    g = D * (3.5 + 4.0 * rho / (rho + 0.5));
    if (x < 0.5 && x > -(double) n)
    {
        acb_t t;
        acb_init(t);
        acb_add_si(t, b, (slong) floor(-x + 0.5), 64);
        if (arf_cmpabs_2exp_si(arb_midref(acb_realref(t)), -2) < 0 &&
            arf_cmpabs_2exp_si(arb_midref(acb_imagref(t)), -2) < 0)
        {
            slong ex = FLINT_MAX(arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(t))),
                arf_abs_bound_lt_2exp_si(arb_midref(acb_imagref(t))));
            if (ex != -ARF_PREC_EXACT)
                g += FLINT_MIN(-ex, prec);
        }
        acb_clear(t);
    }
    wp = prec + 2 * FLINT_BIT_COUNT(n) + 20 + 2 * m + (slong) g;

    cap = FLINT_MAX(2 * D + 2, c) + 1;
    xcap = FLINT_MAX(3 * D + 2, c) + 1;

    FA = _acb_vec_init(cap);
    FB = _acb_vec_init(cap * m);
    FC = _acb_vec_init(cap * m);
    XA = _acb_vec_init(xcap);
    XB = _acb_vec_init(xcap * m);
    XC = _acb_vec_init(xcap * m);
    S = _acb_vec_init(m);
    B = _acb_vec_init(m);
    P = _acb_vec_init(m);
    Q = _acb_vec_init(m);
    col = _acb_vec_init(cap);
    ext = _acb_vec_init(xcap);
    acb_init(T);
    acb_init(v0);

    /* P_r at x = i r, i = 0..r, directly: (A, C, B) <- (w A, (C + A) v,
       B v) */
    for (i = 0; i <= r; i++)
    {
        acb_one(FA + i);
        _acb_vec_zero(FB + i * m, m);
        acb_one(FB + i * m);
        _acb_vec_zero(FC + i * m, m);

        for (k = i * r; k < (i + 1) * r; k++)
        {
            acb_add_si(v0, b, k, wp);
            acb_add(FC + i * m, FC + i * m, FA + i, wp);
            _ser_mul_lin(FC + i * m, v0, beta, m, wp);
            _ser_mul_lin(FB + i * m, v0, beta, m, wp);
            acb_mul(FA + i, FA + i, w, wp);
        }
    }

    for (d = r; ; d *= 2)
    {
        int last = (d == D);

        nn = d;
        mext = last ? c - nn - 1 : 3 * nn + 1;

        if (mext > 0)
        {
            fmpz_t Den;
            _ext_struct E;

            fmpz_init(Den);
            _lcm_upto(Den, nn + mext);

            /* A: constant */
            acb_mul_fmpz(XA, FA, Den, wp);
            for (k = 1; k < mext; k++)
                acb_set(XA + k, XA);
            for (i = 0; i <= nn; i++)
                acb_mul_fmpz(FA + i, FA + i, Den, wp);

            /* B, C: each coefficient of degree <= d = nn in x */
            _ext_init(&E, nn, mext);
            for (j = 0; j < m; j++)
            {
                for (i = 0; i <= nn; i++)
                    acb_set(col + i, FB + i * m + j);
                if (!_ext_apply(ext, col, &E, wp))
                    ok = 0;
                for (k = 0; k < mext; k++)
                    acb_swap(XB + k * m + j, ext + k);

                for (i = 0; i <= nn; i++)
                    acb_set(col + i, FC + i * m + j);
                if (!_ext_apply(ext, col, &E, wp))
                    ok = 0;
                for (k = 0; k < mext; k++)
                    acb_swap(XC + k * m + j, ext + k);
            }
            _ext_clear(&E);
            _acb_vec_scalar_mul_fmpz(FB, FB, (nn + 1) * m, Den, wp);
            _acb_vec_scalar_mul_fmpz(FC, FC, (nn + 1) * m, Den, wp);

            fmpz_clear(Den);
        }

        if (!ok || last)
            break;

        /* P_2d(2d j) = P_d((2j+1) d) P_d(2j d) */
        for (j = 0; j <= 2 * nn; j++)
        {
            acb_srcptr A1, B1, C1, A2, B2, C2;
            slong i1 = 2 * j, i2 = 2 * j + 1;

            A1 = (i1 <= nn) ? FA + i1 : XA + i1 - nn - 1;
            B1 = (i1 <= nn) ? FB + i1 * m : XB + (i1 - nn - 1) * m;
            C1 = (i1 <= nn) ? FC + i1 * m : XC + (i1 - nn - 1) * m;
            A2 = (i2 <= nn) ? FA + i2 : XA + i2 - nn - 1;
            B2 = (i2 <= nn) ? FB + i2 * m : XB + (i2 - nn - 1) * m;
            C2 = (i2 <= nn) ? FC + i2 * m : XC + (i2 - nn - 1) * m;

            /* [A2 0; C2 B2] [A1 0; C1 B1] */
            _acb_poly_mullow(P, B2, m, C1, m, m, wp);
            _acb_vec_scalar_mul(Q, C2, m, A1, wp);
            _acb_vec_add(Q, Q, P, m, wp);
            _acb_poly_mullow(P, B2, m, B1, m, m, wp);
            acb_mul(T, A2, A1, wp);

            acb_swap(FA + j, T);
            _acb_vec_swap(FB + j * m, P, m);
            _acb_vec_swap(FC + j * m, Q, m);
        }
    }

    if (ok)
    {
        /* combine: (T, S, B) <- (A T, C T + B S, B B) */
        acb_one(T);
        _acb_vec_zero(S, m);
        _acb_vec_zero(B, m);
        acb_one(B);

        for (i = 0; i < c; i++)
        {
            acb_srcptr Ai, Bi, Ci;

            Ai = (i <= D) ? FA + i : XA + i - D - 1;
            Bi = (i <= D) ? FB + i * m : XB + (i - D - 1) * m;
            Ci = (i <= D) ? FC + i * m : XC + (i - D - 1) * m;

            _acb_poly_mullow(P, S, m, Bi, m, m, wp);
            _acb_vec_scalar_addmul(P, Ci, m, T, wp);
            _acb_vec_swap(S, P, m);
            acb_mul(T, T, Ai, wp);
            _acb_poly_mullow(P, B, m, Bi, m, m, wp);
            _acb_vec_swap(B, P, m);
        }

        for (k = c * D; k < n; k++)
        {
            acb_add_si(v0, b, k, wp);
            acb_add(S, S, T, wp);
            _ser_mul_lin(S, v0, beta, m, wp);
            _ser_mul_lin(B, v0, beta, m, wp);
            acb_mul(T, T, w, wp);
        }

        _acb_poly_div_series(res, S, m, B, m, m, prec);
        ok = _acb_vec_is_finite(res, m);
    }

    _acb_vec_clear(FA, cap);
    _acb_vec_clear(FB, cap * m);
    _acb_vec_clear(FC, cap * m);
    _acb_vec_clear(XA, xcap);
    _acb_vec_clear(XB, xcap * m);
    _acb_vec_clear(XC, xcap * m);
    _acb_vec_clear(S, m);
    _acb_vec_clear(B, m);
    _acb_vec_clear(P, m);
    _acb_vec_clear(Q, m);
    _acb_vec_clear(col, cap);
    _acb_vec_clear(ext, xcap);
    acb_clear(T);
    acb_clear(v0);

    return ok;
}

/*
    The same for p upper and q lower parameters, t_(k+1) = t_k w
    prod_i (a_i + k + alpha_i e) / prod_j (b_j + k + beta_j e), exact
    parameters and w, as in the values (_pfq_sum_bgs): the entries A, B,
    C of P_d are series in e whose coefficients have degrees p d, q d and
    delta d in x, delta = max(p, q, 1), each extended on its own.
*/

/* X <- X prod_i (c_i + k + gam_i e) mod e^m */
static void
_ser_mul_params(acb_ptr X, acb_srcptr c, acb_srcptr gam, slong np, slong k,
    acb_t v0, slong m, slong prec)
{
    slong i;
    for (i = 0; i < np; i++)
    {
        acb_add_si(v0, c + i, k, prec);
        _ser_mul_lin(X, v0, gam + i, m, prec);
    }
}

int
_acb_hypgeom_pfq_jet_bgs_sum_pq(acb_ptr res, acb_srcptr a, acb_srcptr alpha, slong p,
    acb_srcptr b, acb_srcptr beta, slong q, const acb_t w, slong n, slong m, slong prec)
{
    slong delta, D, r, c, i, j, k, d, e, nn, mext, cap, xcap, wp;
    acb_ptr F[NE], X[NE], S, B, T, P, Q, col, Y;
    acb_t v0;
    fmpz_t Den;
    int ok = 1;

    if (m < 1 || n < 16 || (double) n > 1e12 || q < 1
        || p > _ACB_HYPGEOM_PFQ_SUM_BGS_MAX || q > _ACB_HYPGEOM_PFQ_SUM_BGS_MAX)
        return 0;
    if (!acb_is_exact(w) || !acb_is_finite(w))
        return 0;
    for (i = 0; i < p + q; i++)
    {
        acb_srcptr x = (i < p) ? a + i : b + i - p;
        acb_srcptr y = (i < p) ? alpha + i : beta + i - p;
        if (!acb_is_exact(x) || !acb_is_exact(y) || !acb_is_finite(x) || !acb_is_finite(y)
            || arf_cmpabs_2exp_si(arb_midref(acb_realref(x)), 60) > 0
            || arf_cmpabs_2exp_si(arb_midref(acb_imagref(x)), 60) > 0)
            return 0;
    }

    /* no b_j + k = 0 among the terms, and no a_i + k = 0 (a terminating
       series is left to the other methods) */
    for (i = 0; i < p + q; i++)
    {
        acb_srcptr x = (i < p) ? a + i : b + i - p;
        double xr = arf_get_d(arb_midref(acb_realref(x)), ARF_RND_NEAR);
        if (xr <= 0.5 && xr >= -(double) n && arb_is_zero(acb_imagref(x))
            && arf_is_int(arb_midref(acb_realref(x))))
            return 0;
    }

    delta = FLINT_MAX(1, FLINT_MAX(p, q));
    if (!_choose_D(&D, &r, n, p, q, delta, prec))
        return 0;
    c = n / D;

    /* guard bits as for the values */
    {
        double rho = 0.0, g, xr;

        for (i = 0; i < p + q; i++)
        {
            acb_srcptr x = (i < p) ? a + i : b + i - p;
            rho = fmax(rho, fabs(arf_get_d(arb_midref(acb_realref(x)), ARF_RND_UP)));
            rho = fmax(rho, fabs(arf_get_d(arb_midref(acb_imagref(x)), ARF_RND_UP)));
        }
        rho = rho / ((double) delta * D * D);
        g = delta * D * (3.5 + 4.0 * rho / (rho + 0.5));

        for (i = 0; i < p + q; i++)
        {
            acb_srcptr x = (i < p) ? a + i : b + i - p;
            xr = arf_get_d(arb_midref(acb_realref(x)), ARF_RND_NEAR);
            if (xr < 0.5 && xr > -(double) n)
            {
                acb_t t;
                acb_init(t);
                acb_add_si(t, x, (slong) floor(-xr + 0.5), 64);
                if (arf_cmpabs_2exp_si(arb_midref(acb_realref(t)), -2) < 0 &&
                    arf_cmpabs_2exp_si(arb_midref(acb_imagref(t)), -2) < 0)
                {
                    slong ex = FLINT_MAX(arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(t))),
                        arf_abs_bound_lt_2exp_si(arb_midref(acb_imagref(t))));
                    if (ex != -ARF_PREC_EXACT)
                        g += FLINT_MIN(-ex, prec);
                }
                acb_clear(t);
            }
        }
        wp = prec + 2 * FLINT_BIT_COUNT(n) + 20 + 2 * m + (slong) g;
    }

    cap = FLINT_MAX(2 * delta * D + 2, c) + 1;
    xcap = FLINT_MAX(3 * delta * D + 2, c) + 1;

    for (e = 0; e < NE; e++)
    {
        F[e] = _acb_vec_init(cap * m);
        X[e] = _acb_vec_init(xcap * m);
    }
    S = _acb_vec_init(m);
    B = _acb_vec_init(m);
    T = _acb_vec_init(m);
    P = _acb_vec_init(m);
    Q = _acb_vec_init(m);
    col = _acb_vec_init(cap);
    Y = _acb_vec_init(xcap + cap);
    acb_init(v0);
    fmpz_init(Den);

    /* P_r at x = i r, i = 0..delta r, directly: (A, C, B) <- (A U, (C + A)
       V, B V), entries F[0] = A, F[1] = B, F[2] = C */
    for (i = 0; i <= delta * r; i++)
    {
        acb_ptr A = F[0] + i * m, Bv = F[1] + i * m, C = F[2] + i * m;

        _acb_vec_zero(A, m);
        acb_one(A);
        _acb_vec_zero(Bv, m);
        acb_one(Bv);
        _acb_vec_zero(C, m);

        for (k = i * r; k < (i + 1) * r; k++)
        {
            _acb_vec_add(C, C, A, m, wp);
            _ser_mul_params(C, b, beta, q, k, v0, m, wp);
            _ser_mul_params(Bv, b, beta, q, k, v0, m, wp);
            _ser_mul_params(A, a, alpha, p, k, v0, m, wp);
            _acb_vec_scalar_mul(A, A, m, w, wp);
        }
    }

    for (d = r; ok; d *= 2)
    {
        int last = (d == D);

        nn = delta * d;
        mext = last ? c - nn - 1 : 3 * nn + 1;

        if (mext > 0)
        {
            slong deg[NE];
            _ext_struct E;

            deg[0] = p * d;
            deg[1] = q * d;
            deg[2] = delta * d;

            _lcm_upto(Den, nn + mext);

            for (e = 0; e < NE && ok; e++)
            {
                if (deg[e] == 0)
                {
                    /* (constant in x: A for p = 0, w^d) */
                    for (j = 0; j < m; j++)
                    {
                        acb_mul_fmpz(X[e] + j, F[e] + j, Den, wp);
                        for (k = 1; k < mext; k++)
                            acb_set(X[e] + k * m + j, X[e] + j);
                    }
                }
                else
                {
                    slong m2 = nn + mext - deg[e];

                    _ext_init(&E, deg[e], m2);
                    for (j = 0; j < m && ok; j++)
                    {
                        for (i = 0; i <= deg[e]; i++)
                            acb_set(col + i, F[e] + i * m + j);
                        if (!_ext_apply(Y, col, &E, wp))
                            ok = 0;
                        for (k = 0; k < mext; k++)
                            acb_swap(X[e] + k * m + j, Y + nn - deg[e] + k);
                    }
                    _ext_clear(&E);
                }
                _acb_vec_scalar_mul_fmpz(F[e], F[e], (nn + 1) * m, Den, wp);
            }
        }

        if (!ok || last)
            break;

        /* P_2d(2d j) = P_d((2j+1) d) P_d(2j d) */
        for (j = 0; j <= 2 * nn; j++)
        {
            acb_srcptr A1, B1, C1, A2, B2, C2;
            slong i1 = 2 * j, i2 = 2 * j + 1;

#define SAMPLE(ee, ii) (((ii) <= nn) ? F[ee] + (ii) * m : X[ee] + ((ii) - nn - 1) * m)
            A1 = SAMPLE(0, i1); B1 = SAMPLE(1, i1); C1 = SAMPLE(2, i1);
            A2 = SAMPLE(0, i2); B2 = SAMPLE(1, i2); C2 = SAMPLE(2, i2);
#undef SAMPLE

            /* [A2 0; C2 B2] [A1 0; C1 B1] */
            _acb_poly_mullow(P, B2, m, C1, m, m, wp);
            _acb_poly_mullow(Q, C2, m, A1, m, m, wp);
            _acb_vec_add(Q, Q, P, m, wp);
            _acb_poly_mullow(P, B2, m, B1, m, m, wp);
            _acb_poly_mullow(T, A2, m, A1, m, m, wp);

            _acb_vec_swap(F[0] + j * m, T, m);
            _acb_vec_swap(F[1] + j * m, P, m);
            _acb_vec_swap(F[2] + j * m, Q, m);
        }
    }

    if (ok)
    {
        /* combine: (T, S, B) <- (A T, C T + B S, B B) */
        _acb_vec_zero(T, m);
        acb_one(T);
        _acb_vec_zero(S, m);
        _acb_vec_zero(B, m);
        acb_one(B);

        for (i = 0; i < c; i++)
        {
            acb_srcptr Ai, Bi, Ci;
            slong nd = delta * D;

            Ai = (i <= nd) ? F[0] + i * m : X[0] + (i - nd - 1) * m;
            Bi = (i <= nd) ? F[1] + i * m : X[1] + (i - nd - 1) * m;
            Ci = (i <= nd) ? F[2] + i * m : X[2] + (i - nd - 1) * m;

            _acb_poly_mullow(P, S, m, Bi, m, m, wp);
            _acb_poly_mullow(Q, Ci, m, T, m, m, wp);
            _acb_vec_add(S, P, Q, m, wp);
            _acb_poly_mullow(P, T, m, Ai, m, m, wp);
            _acb_vec_swap(T, P, m);
            _acb_poly_mullow(P, B, m, Bi, m, m, wp);
            _acb_vec_swap(B, P, m);
        }

        for (k = c * D; k < n; k++)
        {
            _acb_vec_add(S, S, T, m, wp);
            _ser_mul_params(S, b, beta, q, k, v0, m, wp);
            _ser_mul_params(B, b, beta, q, k, v0, m, wp);
            _ser_mul_params(T, a, alpha, p, k, v0, m, wp);
            _acb_vec_scalar_mul(T, T, m, w, wp);
        }

        _acb_poly_div_series(res, S, m, B, m, m, prec);
        ok = _acb_vec_is_finite(res, m);
    }

    for (e = 0; e < NE; e++)
    {
        _acb_vec_clear(F[e], cap * m);
        _acb_vec_clear(X[e], xcap * m);
    }
    _acb_vec_clear(S, m);
    _acb_vec_clear(B, m);
    _acb_vec_clear(T, m);
    _acb_vec_clear(P, m);
    _acb_vec_clear(Q, m);
    _acb_vec_clear(col, cap);
    _acb_vec_clear(Y, xcap + cap);
    acb_clear(v0);
    fmpz_clear(Den);

    return ok;
}
