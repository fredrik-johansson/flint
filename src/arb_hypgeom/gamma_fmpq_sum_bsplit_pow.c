/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpq.h"
#include "arb.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

/*
    The sums of gamma_upper_fmpq.c for exact z = W 2^e of few bits,
    sum_(k=0)^(N-1) prod_(j=1)^k u_j / v_j with

        upper (expansion at infinity): u_j = q j - p, v_j = -q z,
        lower (series at 0):           u_j = q z,     v_j = p + q j,

    where one of u_j, v_j is a constant w.  Binary splitting computes
    S(na, nb) / Q(na, nb) = sum_(k=na)^(nb-1) prod_(j=na+1)^k u_j / v_j
    with S = S_1 Q_2 + M_1 S_2, M = prod u_j and Q = prod v_j; the factor
    that is a power of w is taken from a table of the powers needed (the
    lengths of the ranges, about three per level, each the product of
    two of the next level) instead of being carried through the tree.
    The ranges of at most 16 terms are summed exactly in fmpz, by
    S <- (S + M) v_(k+1), M <- M u_(k+1).  With e < 0, u_j and v_j are
    both multiplied by 2^-e (which leaves the ratios unchanged) so that
    they are integers.  At 4096 bits, the expansion of Gamma(1/2, 4096)
    (1349 terms) takes 0.088 ms against 0.15 ms with all three products
    carried and leaves of one term, Gamma(1/4, 16384) at 16384 bits 0.44
    against 0.75 ms, and the series for Gamma(1/2, 50) at 4096 bits 0.095
    against 0.15 ms.
*/

#define POW_TAB_MAX 256
#define LEAF_LEN 16

typedef struct
{
    slong n;
    slong len[POW_TAB_MAX];
    arb_struct pw[POW_TAB_MAX];
    const fmpz * w;
    slong prec;
}
pow_tab_struct;

static arb_srcptr
pow_tab_get(pow_tab_struct * T, slong len)
{
    slong i;

    for (i = 0; i < T->n; i++)
        if (T->len[i] == len)
            return T->pw + i;

    if (T->n == POW_TAB_MAX)
        flint_throw(FLINT_ERROR, "pow_tab_get");

    if (len <= LEAF_LEN)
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
        arb_mul(t, pow_tab_get(T, len / 2), pow_tab_get(T, len - len / 2), T->prec);
        i = T->n++;
        T->len[i] = len;
        arb_init(T->pw + i);
        arb_swap(T->pw + i, t);
        arb_clear(t);
    }

    return T->pw + i;
}

/* u_j or v_j (the non-constant one) */
static void
lin_term(fmpz_t t, const fmpz_t ap, const fmpz_t aq, slong j, int lower, slong sh)
{
    fmpz_mul_ui(t, aq, j);
    if (lower)
        fmpz_add(t, t, ap);
    else
        fmpz_sub(t, t, ap);
    fmpz_mul_2exp(t, t, sh);
}

/* returns S and R, R = M (upper; Q is a power of w) or R = Q (lower; M is a
   power of w); R is only needed with cont for the upper sum */
static void
bsplit_pow(arb_t S, arb_t R, pow_tab_struct * T, const fmpz_t ap, const fmpz_t aq,
    int lower, slong sh, slong na, slong nb, int cont, slong prec)
{
    if (nb - na <= LEAF_LEN)
    {
        fmpz_t s, m, q, t;
        slong k;

        fmpz_init(s); fmpz_init(m); fmpz_init(q); fmpz_init(t);
        fmpz_one(m);
        fmpz_one(q);

        for (k = na; k < nb; k++)
        {
            fmpz_add(s, s, m);
            if (lower)
            {
                lin_term(t, ap, aq, k + 1, 1, sh);
                fmpz_mul(s, s, t);
                fmpz_mul(q, q, t);
                fmpz_mul(m, m, T->w);
            }
            else
            {
                fmpz_mul(s, s, T->w);
                if (k + 1 < nb || cont)
                {
                    lin_term(t, ap, aq, k + 1, 0, sh);
                    fmpz_mul(m, m, t);
                }
            }
        }

        arb_set_round_fmpz(S, s, prec);
        if (lower)
            arb_set_round_fmpz(R, q, prec);
        else if (cont)
            arb_set_round_fmpz(R, m, prec);

        fmpz_clear(s); fmpz_clear(m); fmpz_clear(q); fmpz_clear(t);
    }
    else
    {
        slong mid = na + (nb - na) / 2;
        arb_t S2, R2;

        arb_init(S2);
        arb_init(R2);

        bsplit_pow(S, R, T, ap, aq, lower, sh, na, mid, 1, prec);
        bsplit_pow(S2, R2, T, ap, aq, lower, sh, mid, nb, cont, prec);

        if (lower)
        {
            /* S = S1 Q2 + w^len1 S2, Q = Q1 Q2 */
            arb_mul(S, S, R2, prec);
            arb_addmul(S, pow_tab_get(T, mid - na), S2, prec);
            arb_mul(R, R, R2, prec);
        }
        else
        {
            /* S = S1 w^len2 + M1 S2, M = M1 M2 */
            arb_mul(S, S, pow_tab_get(T, nb - mid), prec);
            arb_addmul(S, R, S2, prec);
            if (cont)
                arb_mul(R, R, R2, prec);
        }

        arb_clear(S2);
        arb_clear(R2);
    }
}

int
_arb_hypgeom_gamma_fmpq_sum_bsplit_pow(arb_t res, const fmpq_t a, const arb_t z,
    int lower, slong N, slong prec)
{
    pow_tab_struct * T;
    fmpz_t W, e, w;
    arb_t S, R;
    slong sh, i;

    if (!arb_is_exact(z) || arb_is_zero(z) || !arb_is_finite(z)
        || arf_bits(arb_midref(z)) > 256 || N < 2 * LEAF_LEN)
        return 0;

    fmpz_init(W); fmpz_init(e); fmpz_init(w);

    arf_get_fmpz_2exp(W, e, arb_midref(z));
    if (!fmpz_fits_si(e) || fmpz_bits(e) > 40)
    {
        fmpz_clear(W); fmpz_clear(e); fmpz_clear(w);
        return 0;
    }

    /* w = -q W 2^e (upper) or q W 2^e (lower), integer by the shift */
    fmpz_mul(w, W, fmpq_denref(a));
    if (!lower)
        fmpz_neg(w, w);
    if (fmpz_sgn(e) >= 0)
    {
        fmpz_mul_2exp(w, w, fmpz_get_si(e));
        sh = 0;
    }
    else
    {
        sh = -fmpz_get_si(e);
    }

    T = flint_malloc(sizeof(pow_tab_struct));
    T->n = 0;
    T->w = w;
    T->prec = prec;

    arb_init(S);
    arb_init(R);

    bsplit_pow(S, R, T, fmpq_numref(a), fmpq_denref(a), lower, sh, 0, N, 0, prec);

    if (lower)
        arb_div(res, S, R, prec);
    else
        arb_div(res, S, pow_tab_get(T, N), prec);

    for (i = 0; i < T->n; i++)
        arb_clear(T->pw + i);
    flint_free(T);
    arb_clear(S);
    arb_clear(R);
    fmpz_clear(W); fmpz_clear(e); fmpz_clear(w);

    return 1;
}
