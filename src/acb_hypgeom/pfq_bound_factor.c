/*
    Copyright (C) 2014 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <stdlib.h>
#include <math.h>
#include "acb.h"
#include "ulong_extras.h"
#include "acb_hypgeom.h"

/*
    Let T(k) denote the terms of the series and r(k) = |T(k+1) / T(k)|
    = |z| prod |a_i + k| / prod |b_i + k|, where
    |a_i + k| / |b_i + k| <= 1 + |a_i - b_i| / |b_i + k|. We compute C
    with sum_{k >= n} |T(k)| <= C |T(n)|.

    If Re(b_i + n) > 0 for all i, the lower bounds for |b_i + k| are
    increasing in k, so r(k) <= D = r(n) for k >= n and C = 1 / (1 - D).

    Otherwise, some b_i is close to (or past) a negative integer -m_i with
    m_i >= n, the terms can grow again near k = m_i, and there is no
    uniform D < 1. We split [n, inf) into ranges on each of which every
    |b_i + k| is monotone (or which consist of the single index m_i),
    bound r(k) by D_j on the j-th range [k_j, k_{j+1}), and sum

        sum_{k >= n} |T(k)| / |T(n)| <= sum_j P_j S_j,

    where P_j = prod_{l < j} D_l^(k_{l+1} - k_l) bounds |T(k_j)| / |T(n)|
    and S_j bounds sum_{t < k_{j+1} - k_j} D_j^t. The ranges are refined
    geometrically on both sides of each m_i, and are short where r(k) is
    close to 1 (their length grows like sqrt(k), doubling where the bound
    for the ratio is small). On a range, r(k) is also bounded with
    sup |a_i + k| / inf |b_i + k|; this is much smaller than the bound
    above when a_i - b_i is large and a_i + k is small (an upper parameter
    with large negative real part), and is used in the first case too if
    D >= 1 there.
*/

/* lower bound for the distance from b to the integers (at least |Im(b)|) */
static void
_lower_bound_dist_int(mag_t u, const acb_t b)
{
    const arf_struct * x = arb_midref(acb_realref(b));

    arb_get_mag_lower(u, acb_imagref(b));

    if (arf_is_finite(x) && arf_cmpabs_2exp_si(x, FLINT_BITS - 2) < 0)
    {
        mag_t v;
        arb_t t;
        fmpz_t m;

        mag_init(v);
        arb_init(t);
        fmpz_init(m);

        /* Re(b) - round(Re(b)), exactly */
        arf_get_fmpz(m, x, ARF_RND_NEAR);
        arf_sub_fmpz(arb_midref(t), x, m, ARF_PREC_EXACT, ARF_RND_DOWN);
        mag_set(arb_radref(t), arb_radref(acb_realref(b)));
        arb_get_mag_lower(v, t);
        mag_max(u, u, v);

        mag_clear(v);
        arb_clear(t);
        fmpz_clear(m);
    }
}

/* lower bound for |b + k|, uniformly for integers k in [k0, k1), where
   k1 = 0 means infinity */
static void
_lower_bound_range(mag_t u, const acb_t b, ulong k0, ulong k1)
{
    acb_t w;

    acb_init(w);

    acb_add_ui(w, b, k0, MAG_BITS);

    if (arb_is_positive(acb_realref(w)))
    {
        /* increasing on the range */
        acb_get_mag_lower(u, w);
    }
    else
    {
        if (k1 != 0)
            acb_add_ui(w, b, k1 - 1, MAG_BITS);

        if (k1 != 0 && arb_is_negative(acb_realref(w)))
            acb_get_mag_lower(u, w);   /* decreasing on the range */
        else
            _lower_bound_dist_int(u, b);
    }

    acb_clear(w);
}

/* uniform bound: for k >= n, |b + k| >= |b + n| if Re(b + n) > 0; otherwise
   |b + k| >= u = max(1/2, |Im(b)|) for all k except at most one index,
   where |b + k| >= d = the distance from b to the integers; the ratio at
   that index is larger by at most a factor u / d */
static void
_bound_factor_uniform(mag_t C, acb_srcptr a, slong p, acb_srcptr b, slong q,
    const mag_t zmag, ulong n)
{
    mag_t t, u, d, extra;
    acb_t w;
    slong i;

    mag_init(t);
    mag_init(u);
    mag_init(d);
    mag_init(extra);
    acb_init(w);

    mag_set(C, zmag);
    mag_one(extra);

    for (i = 0; i < q; i++)
    {
        acb_add_ui(w, b + i, n, MAG_BITS);

        if (arb_is_positive(acb_realref(w)))
        {
            acb_get_mag_lower(u, w);
        }
        else
        {
            arb_get_mag_lower(u, acb_imagref(b + i));
            mag_one(t);
            mag_mul_2exp_si(t, t, -1);
            mag_max(u, u, t);

            _lower_bound_dist_int(d, b + i);

            if (mag_cmp(d, u) < 0)
            {
                mag_div(t, u, d);
                mag_mul(extra, extra, t);
            }
        }

        if (i < p)
        {
            acb_sub(w, a + i, b + i, MAG_BITS);
            acb_get_mag(t, w);
            mag_div(t, t, u);
            mag_one(u);
            mag_add(t, t, u);
            mag_mul(C, C, t);
        }
        else
        {
            mag_div(C, C, u);
        }
    }

    mag_one(t);
    mag_sub_lower(u, t, C);

    if (mag_is_zero(u))
        mag_inf(C);
    else
    {
        mag_div(C, t, u);
        mag_mul(C, C, extra);
    }

    mag_clear(t);
    mag_clear(u);
    mag_clear(d);
    mag_clear(extra);
    acb_clear(w);
}

/* lower bound for the distance from b to the integers (at least |Im(b)|),
   for any size of Re(b) */
static void
_lower_bound_dist_int_any(mag_t u, const acb_t b)
{
    const arf_struct * x = arb_midref(acb_realref(b));

    arb_get_mag_lower(u, acb_imagref(b));

    if (arf_is_finite(x) && arf_cmpabs_2exp_si(x, 1000000) < 0)
    {
        mag_t v;
        arb_t t;
        fmpz_t m;

        mag_init(v);
        arb_init(t);
        fmpz_init(m);

        arf_get_fmpz(m, x, ARF_RND_NEAR);
        arf_sub_fmpz(arb_midref(t), x, m, ARF_PREC_EXACT, ARF_RND_DOWN);
        mag_set(arb_radref(t), arb_radref(acb_realref(b)));
        arb_get_mag_lower(v, t);
        mag_max(u, u, v);

        mag_clear(v);
        arb_clear(t);
        fmpz_clear(m);
    }
}

/* Uniform bound where lower parameters b_i (i >= p) with large negative
   real part -beta_i (beta_i >= 2n) are paired with other lower parameters
   b_j (j >= p, Re(b_j + n) > 0): for k >= n,
     |b_i + k| |b_j + k| >= min(beta_i/2 (Re(b_j) + n), d_i (Re(b_j) + beta_i/2)),
   where d_i is the distance from b_i to the integers (for k <= beta_i/2,
   |b_i + k| >= beta_i/2; for k > beta_i/2, |b_j + k| >= Re(b_j) + beta_i/2).
   The terms then decrease at every index k >= n by a factor which
   accounts for the size of beta_i, also where k passes -Re(b_i) (which
   may be far beyond the range of machine integers).  The remaining
   factors are bounded as in _bound_factor_uniform without the near
   index.  C = inf where this does not apply. */
static void
_bound_factor_huge(mag_t C, acb_srcptr a, slong p, acb_srcptr b, slong q,
    const mag_t zmag, ulong n)
{
    mag_t t, u, d, half_beta, x;
    acb_t w;
    arb_t v;
    slong i, j;
    int * used;
    int ok = 1;

    mag_init(t);
    mag_init(u);
    mag_init(d);
    mag_init(half_beta);
    mag_init(x);
    acb_init(w);
    arb_init(v);
    used = flint_calloc(q, sizeof(int));

    mag_set(C, zmag);

    for (i = 0; i < q && ok; i++)
    {
        acb_add_ui(w, b + i, n, MAG_BITS);

        if (arb_is_positive(acb_realref(w)))
            continue;

        /* b_i + n with nonpositive real part: must be a large pure
           denominator */
        if (i < p)
        {
            ok = 0;
            break;
        }

        /* beta_i / 2 >= n required */
        arb_neg(v, acb_realref(b + i));
        arb_mul_2exp_si(v, v, -1);
        arb_get_mag_lower(half_beta, v);
        mag_set_ui_lower(t, n);
        if (mag_cmp(half_beta, t) < 0 || mag_is_zero(half_beta))
        {
            ok = 0;
            break;
        }

        /* a partner */
        for (j = p; j < q; j++)
        {
            if (j == i || used[j])
                continue;
            acb_add_ui(w, b + j, n, MAG_BITS);
            if (arb_is_positive(acb_realref(w)))
                break;
        }

        if (j == q)
        {
            ok = 0;
            break;
        }

        used[i] = used[j] = 1;

        /* x = Re(b_j) + n (lower bound), u = x * beta/2 */
        arb_get_mag_lower(x, acb_realref(w));
        mag_mul_lower(u, x, half_beta);

        /* d (Re(b_j) + beta/2) */
        _lower_bound_dist_int_any(d, b + i);
        arb_get_mag_lower(t, acb_realref(b + j));
        if (arf_sgn(arb_midref(acb_realref(b + j))) >= 0 && arb_is_nonnegative(acb_realref(b + j)))
            mag_add_lower(t, t, half_beta);
        else
        {
            /* Re(b_j) may be negative (but > -n): use beta/2 - n */
            mag_set_ui(x, n);
            mag_sub_lower(t, half_beta, x);
        }
        mag_mul_lower(t, t, d);
        mag_min(u, u, t);

        if (mag_is_zero(u))
        {
            ok = 0;
            break;
        }

        mag_div(C, C, u);
    }

    /* the other factors */
    for (i = 0; i < q && ok; i++)
    {
        if (used[i])
            continue;

        acb_add_ui(w, b + i, n, MAG_BITS);
        if (!arb_is_positive(acb_realref(w)))
        {
            ok = 0;
            break;
        }
        acb_get_mag_lower(u, w);

        if (i < p)
        {
            acb_sub(w, a + i, b + i, MAG_BITS);
            acb_get_mag(t, w);
            mag_div(t, t, u);
            mag_one(u);
            mag_add(t, t, u);
            mag_mul(C, C, t);
        }
        else
        {
            mag_div(C, C, u);
        }
    }

    if (ok)
    {
        mag_one(t);
        mag_sub_lower(u, t, C);
        if (mag_is_zero(u))
            mag_inf(C);
        else
            mag_div(C, t, u);
    }
    else
    {
        mag_inf(C);
    }

    flint_free(used);
    mag_clear(t);
    mag_clear(u);
    mag_clear(d);
    mag_clear(half_beta);
    mag_clear(x);
    acb_clear(w);
    arb_clear(v);
}

/* As _bound_factor_huge, for one lower parameter b_i with large negative
   real part -beta (beta / 2 > n + 1), paired with b_j (Re(b_j + n) > 0),
   where the uniform bound is useless because the ratio at the indices
   closest to the pole k ~ beta exceeds 1 (J and K of order near 2^64
   with |z|^2 ~ |nu|: 0F1(1 - nu) gave an infinite bound).  With C0 the
   other factors at n:

   - for n <= k < K1 = ceil(beta / 2), r(k) <= D1 = C0 / (x beta/2),
     x = Re(b_j) + n;
   - for k >= K1, r(k) <= C0 / (y |b_i + k|), y = Re(b_j) + beta/2 (or
     beta/2 - n), which is at most 1/2 except at the at most L = 2w + 2
     indices with |Re(b_i) + k| < w = 2 C0 / y, where it is at most
     R2 = C0 / (y d), d the distance from b_i to the integers;

   so that the tail is at most 1/(1 - D1) + D1^M 2 (L + 1) max(1, R2)^L,
   M = K1 - n (capped, as a lower bound, at 2^40). */
static void
_bound_factor_huge_pole(mag_t C, acb_srcptr a, slong p, acb_srcptr b, slong q,
    const mag_t zmag, ulong n)
{
    mag_t t, u, d, half_beta, x, y, C0, D1, R2, w;
    acb_t v;
    arb_t r;
    slong i, j, ih = -1, jp = -1;
    ulong L, M;
    int ok = 1;

    mag_init(t); mag_init(u); mag_init(d); mag_init(half_beta); mag_init(x);
    mag_init(y); mag_init(C0); mag_init(D1); mag_init(R2); mag_init(w);
    acb_init(v);
    arb_init(r);

    mag_inf(C);

    /* the parameter with Re(b_i + n) <= 0 (exactly one, i >= p) */
    for (i = 0; i < q; i++)
    {
        acb_add_ui(v, b + i, n, MAG_BITS);
        if (!arb_is_positive(acb_realref(v)))
        {
            if (i < p || ih >= 0)
            {
                ok = 0;
                break;
            }
            ih = i;
        }
    }
    if (!ok || ih < 0)
        goto cleanup;

    /* beta/2 > n + 1 */
    arb_neg(r, acb_realref(b + ih));
    arb_mul_2exp_si(r, r, -1);
    arb_get_mag_lower(half_beta, r);
    mag_set_ui(t, n + 2);
    if (mag_cmp(half_beta, t) <= 0)
        goto cleanup;

    /* the partner */
    for (j = p; j < q; j++)
    {
        if (j == ih)
            continue;
        acb_add_ui(v, b + j, n, MAG_BITS);
        if (arb_is_positive(acb_realref(v)))
        {
            jp = j;
            break;
        }
    }
    if (jp < 0)
        goto cleanup;

    /* C0: |z| and the other factors at n */
    mag_set(C0, zmag);
    for (i = 0; i < q; i++)
    {
        if (i == ih || i == jp)
            continue;
        acb_add_ui(v, b + i, n, MAG_BITS);
        acb_get_mag_lower(u, v);
        if (i < p)
        {
            acb_sub(v, a + i, b + i, MAG_BITS);
            acb_get_mag(t, v);
            mag_div(t, t, u);
            mag_one(u);
            mag_add(t, t, u);
            mag_mul(C0, C0, t);
        }
        else
            mag_div(C0, C0, u);
    }
    /* (an upper parameter paired with b_jp, if jp < p: not here, jp >= p) */

    /* x = Re(b_j) + n, y = Re(b_j) + beta/2 (lower bounds) */
    acb_add_ui(v, b + jp, n, MAG_BITS);
    arb_get_mag_lower(x, acb_realref(v));
    if (arb_is_nonnegative(acb_realref(b + jp)))
    {
        arb_get_mag_lower(t, acb_realref(b + jp));
        mag_add_lower(y, t, half_beta);
    }
    else
    {
        mag_set_ui(t, n);
        mag_sub_lower(y, half_beta, t);
    }
    if (mag_is_zero(x) || mag_is_zero(y))
        goto cleanup;

    /* D1 < 1 */
    mag_mul_lower(t, x, half_beta);
    mag_div(D1, C0, t);
    if (mag_cmp_2exp_si(D1, 0) >= 0)
        goto cleanup;

    /* R2, w, L */
    _lower_bound_dist_int_any(d, b + ih);
    if (mag_is_zero(d))
        goto cleanup;
    mag_mul_lower(t, y, d);
    mag_div(R2, C0, t);
    mag_div(w, C0, y);
    mag_mul_2exp_si(w, w, 1);
    /* (2 (L + 1) below must fit in a word) */
    if (mag_cmp_2exp_si(w, FLINT_BITS == 64 ? 30 : 28) > 0)
        goto cleanup;
    L = 2 * (ulong) (mag_get_d(w) * 1.001) + 4;

    /* M = K1 - n >= beta/2 - n - 1, capped (at 2^40, or at 2^24 on
       32-bit systems, where 1 << 40 does not fit in a word and gave M =
       0, an infinite bound) */
    mag_set_ui(t, n + 1);
    mag_sub_lower(u, half_beta, t);
    if (mag_cmp_2exp_si(u, FLINT_BITS == 64 ? 40 : 24) > 0)
        M = UWORD(1) << (FLINT_BITS == 64 ? 40 : 24);
    else
        M = (ulong) (mag_get_d(u) * 0.999);
    if (M == 0)
        goto cleanup;

    /* C = 1/(1 - D1) + D1^M 2 (L + 1) max(1, R2)^L */
    mag_one(t);
    if (mag_cmp(R2, t) > 0)
        mag_pow_ui(u, R2, L);
    else
        mag_one(u);
    mag_mul_ui(u, u, 2 * (L + 1));
    mag_pow_ui(t, D1, M);
    mag_mul(u, u, t);

    mag_one(t);
    mag_sub_lower(w, t, D1);
    mag_div(C, t, w);
    mag_add(C, C, u);

cleanup:
    mag_clear(t); mag_clear(u); mag_clear(d); mag_clear(half_beta); mag_clear(x);
    mag_clear(y); mag_clear(C0); mag_clear(D1); mag_clear(R2); mag_clear(w);
    acb_clear(v);
    arb_clear(r);
}

/* bound for the term ratio on [k0, k1), where k1 = 0 means infinity */
static void
_bound_factor_ranges_D(mag_t D, acb_srcptr a, slong p, acb_srcptr b,
    slong q, const mag_t zmag, ulong k0, ulong k1)
{
    mag_t t, u;
    acb_t w;
    slong i;

    mag_init(t);
    mag_init(u);
    acb_init(w);

    mag_set(D, zmag);

    for (i = 0; i < q; i++)
    {
        _lower_bound_range(u, b + i, k0, k1);

        if (i < p)
        {
            acb_sub(w, a + i, b + i, MAG_BITS);
            acb_get_mag(t, w);
            mag_div(t, t, u);
            mag_one(u);
            mag_add(t, t, u);
            mag_mul(D, D, t);
        }
        else
        {
            mag_div(D, D, u);
        }
    }

    mag_clear(t);
    mag_clear(u);
    acb_clear(w);
}

/* Bound for the term ratio on [k0, inf), assuming Re(b_i + k0) > 0 for
   all i, with a_i paired with b_perm[i]: for x = Re(b + k) >= x0 =
   Re(b + k0) and d = Re(a - b),
   |a + k|^2 / |b + k|^2 <= (1 + d / x)^2 + (Im(a) / x)^2
                         <= max((1 + d / x0)^2, 1) + (Im(a) / x0)^2.
   Unlike 1 + |a - b| / |b + k|, this is close to 1 when a + k and b + k
   are both large, whatever their difference; which upper parameter is
   paired with which lower parameter matters. */
static void
_bound_factor_tail_paired(mag_t D, acb_srcptr a, slong p, acb_srcptr b,
    slong q, const mag_t zmag, ulong k0, const slong * perm)
{
    mag_t t, u, x0;
    arb_t v, w;
    slong i;

    mag_init(t);
    mag_init(u);
    mag_init(x0);
    arb_init(v);
    arb_init(w);

    mag_set(D, zmag);

    for (i = 0; i < q; i++)
    {
        const acb_struct * bb = b + perm[i];

        arb_add_ui(w, acb_realref(bb), k0, MAG_BITS);
        arb_get_mag_lower(x0, w);

        if (i < p)
        {
            /* 1 + d / x0 */
            arb_sub(v, acb_realref(a + i), acb_realref(bb), MAG_BITS);
            arb_div(v, v, w, MAG_BITS);
            arb_add_ui(v, v, 1, MAG_BITS);
            arb_get_mag(t, v);
            mag_mul(t, t, t);
            mag_one(u);
            mag_max(t, t, u);

            arb_get_mag(u, acb_imagref(a + i));
            mag_div(u, u, x0);
            mag_mul(u, u, u);
            mag_add(t, t, u);
            mag_sqrt(t, t);
            mag_mul(D, D, t);
        }
        else
        {
            mag_div(D, D, x0);
        }
    }

    mag_clear(t);
    mag_clear(u);
    mag_clear(x0);
    arb_clear(v);
    arb_clear(w);
}

/* the smallest of the bounds for the term ratio on [k0, inf) */
static void
_bound_factor_tail(mag_t D, acb_srcptr a, slong p, acb_srcptr b,
    slong q, const mag_t zmag, ulong k0)
{
    mag_t D2;
    slong * perm;
    slong i, j;

    _bound_factor_ranges_D(D, a, p, b, q, zmag, k0, 0);

    if (p == 0 || q > 16)
        return;

    mag_init(D2);
    perm = flint_malloc(sizeof(slong) * q);

    /* in the given order */
    for (i = 0; i < q; i++)
        perm[i] = i;
    _bound_factor_tail_paired(D2, a, p, b, q, zmag, k0, perm);
    mag_min(D, D, D2);

    /* each a_i (in the given order) with the unused b_j that is closest
       in real part */
    for (i = 0; i < p; i++)
    {
        slong best = i;
        arf_t d, dbest;

        arf_init(d);
        arf_init(dbest);
        arf_pos_inf(dbest);

        for (j = i; j < q; j++)
        {
            arf_sub(d, arb_midref(acb_realref(a + i)), arb_midref(acb_realref(b + perm[j])), 30, ARF_RND_DOWN);
            arf_abs(d, d);
            if (arf_cmp(d, dbest) < 0)
            {
                arf_set(dbest, d);
                best = j;
            }
        }

        j = perm[i];
        perm[i] = perm[best];
        perm[best] = j;

        arf_clear(d);
        arf_clear(dbest);
    }
    _bound_factor_tail_paired(D2, a, p, b, q, zmag, k0, perm);
    mag_min(D, D, D2);

    flint_free(perm);
    mag_clear(D2);
}

static int
_ulong_cmp(const void * a, const void * b)
{
    ulong x = *((const ulong *) a);
    ulong y = *((const ulong *) b);
    return (x > y) - (x < y);
}

#define MAX_POINT (UWORD(1) << (FLINT_BITS - 1))

/* ratio bound on [k0, k1): the smaller of
   |z| prod (1 + |a_i - b_i| / inf |b_i + k|) and
   |z| prod sup |a_i + k| / inf |b_i + k|,
   where the supremum of the convex function |a_i + k| is
   attained at an end point */
static void
_bound_factor_range_ratio(mag_t D, acb_srcptr a, slong p, acb_srcptr b, slong q,
    const mag_t zmag, ulong k0, ulong k1)
{
    mag_t D2, t, u, S;
    acb_t w;
    slong i;

    mag_init(D2); mag_init(t); mag_init(u); mag_init(S);
    acb_init(w);

    _bound_factor_ranges_D(D, a, p, b, q, zmag, k0, k1);

    mag_set(D2, zmag);
    for (i = 0; i < q; i++)
    {
        _lower_bound_range(u, b + i, k0, k1);

        if (i < p)
        {
            acb_add_ui(w, a + i, k0, MAG_BITS);
            acb_get_mag(t, w);
            acb_add_ui(w, a + i, k1 - 1, MAG_BITS);
            acb_get_mag(S, w);
            mag_max(t, t, S);
            mag_mul(D2, D2, t);
        }

        mag_div(D2, D2, u);
    }
    mag_min(D, D, D2);

    mag_clear(D2); mag_clear(t); mag_clear(u); mag_clear(S);
    acb_clear(w);
}

/* Bounds mlo 2^elo <= prod_{k0 <= k < k1} |c + k| <= mhi 2^ehi in
   double arithmetic, from double bounds for Re(c) and |Im(c)| widened by
   the rounding of each operation (a relative 2^-50 for each factor,
   2^-52 for each product). Returns 0 where it does not apply: huge or
   non-finite parts, k1 >= 2^52, or a factor whose lower bound is below
   2^-500 (near a pole; the caller has its own bound there). */
static int
_range_abs_product_d(double * mhi, slong * ehi, double * mlo, slong * elo,
    const acb_t c, ulong k0, ulong k1)
{
    arf_t t;
    double rlo, rhi, ylo, yhi, phi, plo, x0, x1, axl, axh, ml, mh;
    slong Ehi, Elo;
    ulong k;
    int e;

    if ((double) k1 >= 4503599627370496.0 || !acb_is_finite(c)
        || arf_cmpabs_2exp_si(arb_midref(acb_realref(c)), 60) >= 0
        || arf_cmpabs_2exp_si(arb_midref(acb_imagref(c)), 60) >= 0
        || mag_cmp_2exp_si(arb_radref(acb_realref(c)), 60) >= 0
        || mag_cmp_2exp_si(arb_radref(acb_imagref(c)), 60) >= 0)
        return 0;

    arf_init(t);
    arb_get_lbound_arf(t, acb_realref(c), 64);
    rlo = arf_get_d(t, ARF_RND_FLOOR);
    arb_get_ubound_arf(t, acb_realref(c), 64);
    rhi = arf_get_d(t, ARF_RND_CEIL);
    arb_get_abs_lbound_arf(t, acb_imagref(c), 64);
    ylo = arf_get_d(t, ARF_RND_FLOOR);
    arb_get_abs_ubound_arf(t, acb_imagref(c), 64);
    yhi = arf_get_d(t, ARF_RND_CEIL);
    arf_clear(t);

    phi = plo = 1.0;
    Ehi = Elo = 0;

    for (k = k0; k < k1; k++)
    {
        /* Re(c) + k in [x0, x1], widened by the rounding of the sums */
        x0 = rlo + (double) k;
        x1 = rhi + (double) k;
        x0 -= fabs(x0) * 0x1p-52;
        x1 += fabs(x1) * 0x1p-52;

        if (x0 > 0.0)
        {
            axl = x0;
            axh = x1;
        }
        else if (x1 < 0.0)
        {
            axl = -x1;
            axh = -x0;
        }
        else
        {
            axl = 0.0;
            axh = FLINT_MAX(-x0, x1);
        }

        ml = sqrt(axl * axl + ylo * ylo) * (1.0 - 0x1p-50);
        mh = sqrt(axh * axh + yhi * yhi) * (1.0 + 0x1p-50);

        if (!(ml >= 0x1p-500))
            return 0;

        phi = frexp(phi * mh, &e);
        Ehi += e;
        plo = frexp(plo * ml, &e);
        Elo += e;
    }

    /* the roundings of the products */
    *mhi = phi * (1.0 + (double) (k1 - k0 + 1) * 0x1p-51);
    *mlo = plo * (1.0 - (double) (k1 - k0 + 1) * 0x1p-51);
    *ehi = Ehi;
    *elo = Elo;
    return 1;
}

/* upper bound for |z|^(k1 - k0) prod_i |(a_i)_k1 / (a_i)_k0| /
   prod_i |(b_i)_k1 / (b_i)_k0|, from the logarithms of |z| and of the
   gamma functions (|z| in ball arithmetic: a bound for it would be
   raised to the power k1 - k0); infinite if a b_i + k is close to a
   pole */
static void
_bound_factor_range_product(mag_t E, acb_srcptr a, slong p, acb_srcptr b, slong q,
    const acb_t z, ulong k0, ulong k1)
{
    arb_t L, x;
    acb_t w, v;
    slong i, prec = 64 + FLINT_BIT_COUNT(k1);
    int ok = 1;

    arb_init(L); arb_init(x);
    acb_init(w); acb_init(v);

    if (acb_is_zero(z))
    {
        mag_zero(E);
        goto cleanup;
    }
    /* A short range by the product of its factors at low precision
       (each a few multiplications of one limb, against some 2 us for one
       of the 2 (p + q) logarithms of the gamma function: the bounds for
       the series of J_(-1000.25)(500) at 128 bits took 46 ranges of 13 to
       60 terms, 92 calls, 180 of the 290 us of Y_1000.25(500)) */
    /* (the same in double arithmetic where it applies: the short
       products had been 80 % of the bound for J_(-999.25) near its
       transition, 72 of 90 us, 23 ranges of 950 terms) */
    if (k1 - k0 <= 256)
    {
        double mh, ml;
        slong eh, el;
        mag_t t;

        mag_init(t);
        acb_get_mag(E, z);
        mag_pow_ui(E, E, k1 - k0);

        for (i = 0; i < p + q && ok; i++)
        {
            const acb_struct * c = (i < p) ? a + i : b + (i - p);

            ok = _range_abs_product_d(&mh, &eh, &ml, &el, c, k0, k1);

            if (ok)
            {
                if (i < p)
                {
                    mag_set_d(t, mh);
                    mag_mul_2exp_si(t, t, eh);
                    mag_mul(E, E, t);
                }
                else
                {
                    mag_set_d_lower(t, ml);
                    mag_mul_2exp_si(t, t, el);
                    mag_div(E, E, t);
                }
            }
        }

        mag_clear(t);

        if (ok)
            goto cleanup;

        ok = 1;
    }

    if (k1 - k0 <= 256)
    {
        acb_t num, den;
        slong lp = MAG_BITS + 8;
        ulong k;

        acb_init(num);
        acb_init(den);
        acb_one(num);
        acb_one(den);

        for (i = 0; i < p + q; i++)
        {
            const acb_struct * c = (i < p) ? a + i : b + (i - p);
            acb_ptr r = (i < p) ? num : den;

            for (k = k0; k < k1; k++)
            {
                acb_add_ui(w, c, k, lp);
                acb_mul(r, r, w, lp);
            }
        }

        acb_get_mag(E, z);
        mag_pow_ui(E, E, k1 - k0);
        {
            mag_t t;
            mag_init(t);
            acb_get_mag(t, num);
            mag_mul(E, E, t);
            acb_get_mag_lower(t, den);
            if (mag_is_zero(t))
                mag_inf(E);
            else
                mag_div(E, E, t);
            mag_clear(t);
        }

        acb_clear(num);
        acb_clear(den);
        goto cleanup;
    }

    acb_abs(x, z, prec);
    arb_log(L, x, prec);
    arb_mul_ui(L, L, k1 - k0, prec);

    for (i = 0; i < p + q && ok; i++)
    {
        const acb_struct * c = (i < p) ? a + i : b + (i - p);

        acb_add_ui(w, c, k1, prec);
        acb_lgamma(v, w, prec);
        if (i < p)
            arb_add(L, L, acb_realref(v), prec);
        else
            arb_sub(L, L, acb_realref(v), prec);
        acb_add_ui(w, c, k0, prec);
        acb_lgamma(v, w, prec);
        if (i < p)
            arb_sub(L, L, acb_realref(v), prec);
        else
            arb_add(L, L, acb_realref(v), prec);
        ok = arb_is_finite(L);
    }

    if (ok)
    {
        arb_exp(x, L, prec);
        arb_get_mag(E, x);
    }
    else
        mag_inf(E);

cleanup:
    arb_clear(L); arb_clear(x);
    acb_clear(w); acb_clear(v);
}

static void
_bound_factor_ranges(mag_t C, acb_srcptr a, slong p, acb_srcptr b, slong q,
    const acb_t z, ulong n)
{
    ulong * pts;
    ulong k0, k1, len;
    slong i, j, npts, alloc, iter;
    int done, small = 0;
    mag_t D, D2, P, S, t, u, zmag;
    acb_t w;
    fmpz_t m;

    alloc = 1 + q * 2 * (FLINT_BITS + 2);
    pts = flint_malloc(alloc * sizeof(ulong));
    npts = 0;
    pts[npts++] = n;

    fmpz_init(m);

    /* breakpoints around each m_i = round(-Re(b_i)) >= n */
    for (i = 0; i < q; i++)
    {
        const arf_struct * x = arb_midref(acb_realref(b + i));
        ulong mi, s;

        if (!arf_is_finite(x) || arf_sgn(x) >= 0
            || arf_cmpabs_2exp_si(x, FLINT_BITS - 2) >= 0)
            continue;

        arf_get_fmpz(m, x, ARF_RND_NEAR);
        fmpz_neg(m, m);
        mi = fmpz_get_ui(m);

        if (mi < n)
            continue;

        for (s = 1; s <= mi - n; s *= 2)
            if (mi - s > n)
                pts[npts++] = mi - s;

        pts[npts++] = mi;

        /* (coarser far out; these are rarely needed) */
        for (s = 1; s < MAX_POINT - mi; )
        {
            pts[npts++] = mi + s;

            if (s <= mi)
                s *= 2;
            else if (s < (MAX_POINT - mi) / 16)
                s *= 16;
            else
                break;
        }
    }

    fmpz_clear(m);

    qsort(pts, npts, sizeof(ulong), _ulong_cmp);

    for (i = j = 0; i < npts; i++)
        if (j == 0 || pts[i] != pts[j - 1])
            pts[j++] = pts[i];
    npts = j;

    mag_init(D);
    mag_init(D2);
    mag_init(P);
    mag_init(S);
    mag_init(t);
    mag_init(u);
    mag_init(zmag);
    acb_init(w);

    acb_get_mag(zmag, z);
    mag_one(P);
    mag_zero(C);

    k0 = n;
    j = 0;
    len = 0;
    done = 0;

    for (iter = 0; iter < 1000 && mag_is_finite(C) && k0 < MAX_POINT / 2; iter++)
    {
        /* the next breakpoint */
        while (j < npts && pts[j] <= k0)
            j++;

        /* past all the poles, the ratio bound on [k0, inf) is decreasing:
           finish here if it is < 1 */
        for (i = 0; i < q; i++)
        {
            acb_add_ui(w, b + i, k0, MAG_BITS);
            if (!arb_is_positive(acb_realref(w)))
                break;
        }

        if (i == q)
        {
            _bound_factor_tail(D, a, p, b, q, zmag, k0);
            mag_one(t);
            mag_sub_lower(u, t, D);

            if (!mag_is_zero(u))
            {
                mag_div(S, t, u);
                mag_mul(S, S, P);
                mag_add(C, C, S);
                done = 1;
                break;
            }
        }

        /* The range [k0, k1): up to the next breakpoint, in short steps
           while the ratio is close to 1 (the bounds for the ratio on a
           range are then close to its values), longer ones after, and
           doubling without limit while the ratio is small (with a pole
           far out, 2^40, the steps of at most k0 / 8 would take more
           than the 1000 iterations to get there). */
        if (len == 0 || (2 * len > k0 / 8 + 1 && !small))
            len = n_sqrt(k0) / 2 + 1;
        else
            len *= 2;

        k1 = k0 + len;
        if (j < npts && pts[j] < k1)
            k1 = pts[j];

        _bound_factor_range_ratio(D, a, p, b, q, zmag, k0, k1);

        /* Where the terms are negligible (P < 2^-128), longer ranges as
           long as the bound for the sum and for the terms after them
           stay below 2^-64 (with many terms of a ratio close to 1 before
           a pole far out, the short steps would not get there). */
        if (mag_cmp_2exp_si(P, -128) < 0)
        {
            while (j >= npts || k1 < pts[j])
            {
                ulong k2 = k0 + 2 * (k1 - k0);

                if (k2 <= k1 || k2 >= MAX_POINT / 2)
                    break;
                if (j < npts && pts[j] < k2)
                    k2 = pts[j];

                _bound_factor_range_ratio(D2, a, p, b, q, zmag, k0, k2);

                /* P max(1, D2)^(k2 - k0) (k2 - k0) */
                mag_one(t);
                mag_max(t, t, D2);
                mag_pow_ui(t, t, k2 - k0);
                mag_mul(t, t, P);
                mag_mul_ui(t, t, k2 - k0);
                if (!mag_is_finite(t) || mag_cmp_2exp_si(t, -64) > 0)
                    break;

                k1 = k2;
                mag_set(D, D2);
            }
        }

        /* bound for the sum of D^t over the range */
        mag_one(t);
        mag_sub_lower(u, t, D);

        if (!mag_is_zero(u))
        {
            mag_div(S, t, u);
        }
        else if (mag_is_finite(D))
        {
            mag_pow_ui(S, D, k1 - k0 - 1);
            mag_mul_ui(S, S, k1 - k0);
        }
        else
        {
            break;
        }

        mag_mul(S, S, P);
        mag_add(C, C, S);

        /* (a bound of this size is of no use: the truncation index is
           chosen for a tail of the size of the first omitted term) */
        if (mag_cmp_2exp_si(C, 64) > 0)
            break;

        /* P *= the product of the ratios over the range: at most
           D^(k1 - k0), and exactly |z|^(k1 - k0) prod |Gamma(a_i + k1) /
           Gamma(a_i + k0)| / prod |Gamma(b_i + k1) / Gamma(b_i + k0)| (a
           bound by D accumulates over many ranges) */
        mag_pow_ui(t, D, k1 - k0);
        _bound_factor_range_product(u, a, p, b, q, z, k0, k1);
        mag_min(t, t, u);
        mag_mul(P, P, t);

        if (mag_cmp_2exp_si(D, -1) > 0)
            len = 0;
        small = (mag_cmp_2exp_si(D, -4) <= 0);

        k0 = k1;
    }

    if (!done)
        mag_inf(C);

    flint_free(pts);
    mag_clear(D);
    mag_clear(D2);
    mag_clear(P);
    mag_clear(S);
    mag_clear(t);
    mag_clear(u);
    mag_clear(zmag);
    acb_clear(w);
}

void
acb_hypgeom_pfq_bound_factor(mag_t C,
    acb_srcptr a, slong p, acb_srcptr b, slong q, const acb_t z, ulong n)
{
    mag_t t, u;
    acb_t w;
    slong i;
    int increasing = 1;

    if (p > q)
    {
        mag_inf(C);
        return;
    }

    mag_init(t);
    mag_init(u);
    acb_init(w);

    acb_get_mag(C, z);

    for (i = 0; i < q && increasing; i++)
    {
        acb_add_ui(w, b + i, n, MAG_BITS);

        if (arb_is_positive(acb_realref(w)))
        {
            acb_get_mag_lower(u, w);

            if (i < p)
            {
                acb_sub(w, a + i, b + i, MAG_BITS);
                acb_get_mag(t, w);
                mag_div(t, t, u);
                mag_one(u);
                mag_add(t, t, u);
                mag_mul(C, C, t);
            }
            else
            {
                mag_div(C, C, u);
            }
        }
        else
        {
            increasing = 0;
        }
    }

    if (increasing)
    {
        mag_one(t);
        mag_sub_lower(u, t, C);

        if (!mag_is_zero(u))
            mag_div(C, t, u);
        else if (p >= 1 && n < MAX_POINT && mag_is_finite(C))
        {
            /* The bound on ranges is finite with fewer terms when an
               upper parameter has large negative real part (a_i - b_i
               is large, a_i + k small).  It is of use if the terms
               decrease at n: otherwise, the series was truncated too
               early for any bound to be good. */
            acb_get_mag(C, z);
            for (i = 0; i < q; i++)
            {
                acb_add_ui(w, b + i, n, MAG_BITS);
                acb_get_mag_lower(u, w);
                if (i < p)
                {
                    acb_add_ui(w, a + i, n, MAG_BITS);
                    acb_get_mag(t, w);
                    mag_mul(C, C, t);
                }
                mag_div(C, C, u);
            }

            if (mag_cmp_2exp_si(C, 0) < 0)
                _bound_factor_ranges(C, a, p, b, q, z, n);
            else
                mag_inf(C);
        }
        else
            mag_inf(C);
    }
    else if (n < MAX_POINT && mag_is_finite(C))
    {
        /* the uniform bound is cheaper; use it if it is good */
        acb_get_mag(t, z);
        _bound_factor_uniform(C, a, p, b, q, t, n);

        if (!mag_is_finite(C) || mag_cmp_2exp_si(C, 4) > 0)
        {
            _bound_factor_huge(u, a, p, b, q, t, n);
            mag_min(C, C, u);
        }

        if (!mag_is_finite(C) || mag_cmp_2exp_si(C, 4) > 0)
        {
            _bound_factor_huge_pole(u, a, p, b, q, t, n);
            mag_min(C, C, u);
        }

        if (!mag_is_finite(C) || mag_cmp_2exp_si(C, 4) > 0)
        {
            _bound_factor_ranges(u, a, p, b, q, z, n);
            mag_min(C, C, u);
        }
    }
    else
    {
        mag_inf(C);
    }

    mag_clear(t);
    mag_clear(u);
    acb_clear(w);
}
