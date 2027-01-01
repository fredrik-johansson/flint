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
    The Lagrange extension on a progression for the baby-step giant-step
    sums (the real saddle-point series of Gamma, gamma_saddle_bsgs.c, and
    pfq_sum_bgs.c): from the values f(0..n) of a polynomial of degree at
    most n, the values f(n + 1 + k), k < m, as

        f(n+1+k) = Num_k / Den * sum_i g_i K_(k-i+n),
        g_i = f(i) binom(n, i) (-1)^(n-i),
        K_t = L / (t + 1), t = 0..n+m-1, L = lcm(1, ..., n + m),
        Num_k = (k+1)_(n+1) / n!,  Den = L,

    in fixed point: the g_i as integers times 2^e with a common error, the
    sums as one middle product with the integer kernel K.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_poly.h"
#include "arb.h"
#include "arb_hypgeom/impl.h"

slong
_arb_hypgeom_vec_to_fixed(fmpz * M, mag_t u, arb_srcptr X, slong len, slong prec)
{
    slong i, emax = WORD_MIN, e;
    mag_t t;

    mag_init(t);

    for (i = 0; i < len; i++)
    {
        if (!arb_is_zero(X + i))
        {
            arb_get_mag(t, X + i);
            emax = FLINT_MAX(emax, MAG_EXP(t));
        }
    }

    if (emax == WORD_MIN)
        emax = 0;

    e = emax - prec - 4;
    mag_zero(u);

    for (i = 0; i < len; i++)
    {
        arf_get_fmpz_fixed_si(M + i, arb_midref(X + i), e);
        if (mag_cmp(u, arb_radref(X + i)) < 0)
            mag_set(u, arb_radref(X + i));
    }

    mag_one(t);
    mag_mul_2exp_si(t, t, e);
    mag_add(u, u, t);
    mag_clear(t);

    return e;
}

void
_arb_hypgeom_lagrange_ext_init(_arb_hypgeom_lagrange_ext_struct * S, slong n, slong m)
{
    slong t, k, i;
    fmpz_t v;

    S->n = n;
    S->m = m;
    S->lenK = n + m;
    S->K = _fmpz_vec_init(S->lenK);
    S->Ksum = _fmpz_vec_init(S->lenK + 1);
    S->Num = _fmpz_vec_init(m);
    S->binom = _fmpz_vec_init(n + 1);
    fmpz_init(S->Den);
    fmpz_init(v);

    fmpz_one(S->Den);
    for (t = 2; t <= S->lenK; t++)
    {
        fmpz_set_ui(v, t);
        fmpz_lcm(S->Den, S->Den, v);
    }

    for (t = 0; t < S->lenK; t++)
    {
        fmpz_divexact_ui(S->K + t, S->Den, t + 1);
        fmpz_add(S->Ksum + t + 1, S->Ksum + t, S->K + t);
    }

    /* Num_0 = (n+1)!/n! = n + 1, Num_(k+1) = Num_k (k + n + 2) / (k + 1) */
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

    fmpz_clear(v);
}

void
_arb_hypgeom_lagrange_ext_clear(_arb_hypgeom_lagrange_ext_struct * S)
{
    _fmpz_vec_clear(S->K, S->lenK);
    _fmpz_vec_clear(S->Ksum, S->lenK + 1);
    _fmpz_vec_clear(S->Num, S->m);
    _fmpz_vec_clear(S->binom, S->n + 1);
    fmpz_clear(S->Den);
}

void
_arb_hypgeom_lagrange_ext_fixed(arb_ptr out, slong stride, const fmpz * G, slong e, const mag_t u,
    const _arb_hypgeom_lagrange_ext_struct * S, slong prec)
{
    slong n = S->n, m = S->m, k;
    fmpz * C;
    fmpz_t ws;
    mag_t t;

    C = _fmpz_vec_init(m);
    fmpz_init(ws);
    mag_init(t);

    /* coefficients n .. n+m-1 of K * G (the chunked middle product of
       _fmpz_poly_mulmid_split applies: small kernel entries, large G;
       sharing the transform of K over several columns gains nothing on
       top of it) */
    if (!_fmpz_vec_is_zero(G, n + 1))
        _fmpz_poly_mulmid(C, S->K, S->lenK, G, n + 1, n, n + m);

    for (k = 0; k < m; k++)
    {
        /* the window of K for output k: t = k-i+n, i = 0..n */
        fmpz_sub(ws, S->Ksum + FLINT_MIN(k + n + 1, S->lenK), S->Ksum + k);
        fmpz_mul(C + k, C + k, S->Num + k);
        arb_set_round_fmpz(out + k * stride, C + k, prec);
        arb_mul_2exp_si(out + k * stride, out + k * stride, e);
        mag_set_fmpz(t, ws);
        mag_mul(t, t, u);
        mag_mul_fmpz(t, t, S->Num + k);
        arb_add_error_mag(out + k * stride, t);
    }

    _fmpz_vec_clear(C, m);
    fmpz_clear(ws);
    mag_clear(t);
}

void
_arb_hypgeom_lagrange_ext_apply(arb_ptr out, arb_srcptr f,
    const _arb_hypgeom_lagrange_ext_struct * S, slong prec)
{
    slong n = S->n, i, e;
    fmpz * G;
    arb_ptr g;
    mag_t u;

    G = _fmpz_vec_init(n + 1);
    g = _arb_vec_init(n + 1);
    mag_init(u);

    for (i = 0; i <= n; i++)
        arb_mul_fmpz(g + i, f + i, S->binom + i, prec);

    e = _arb_hypgeom_vec_to_fixed(G, u, g, n + 1, prec);
    _arb_hypgeom_lagrange_ext_fixed(out, 1, G, e, u, S, prec);

    _fmpz_vec_clear(G, n + 1);
    _arb_vec_clear(g, n + 1);
    mag_clear(u);
}
