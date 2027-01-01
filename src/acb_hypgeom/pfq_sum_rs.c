/*
    Copyright (C) 2014 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "ulong_extras.h"
#include "fmpq.h"
#include "fmpq_vec.h"
#include "acb.h"
#include "acb_hypgeom.h"
#include "arb_hypgeom.h"
#include "impl.h"

/* the parameter as a rational number if it is exact, real and short,
   and not a pole of the terms (a nonpositive integer > -n among the b) */
static int
_pfq_param_fmpq(fmpq_t r, const acb_t c, int lower, slong n)
{
    const arf_struct * m = arb_midref(acb_realref(c));

    if (!acb_is_exact(c) || !arb_is_zero(acb_imagref(c)))
        return 0;

    if (arf_is_zero(m))
    {
        if (lower)
            return 0;
        fmpq_zero(r);
        return 1;
    }

    if (!arf_is_finite(m) || arf_bits(m) > 128
        || arf_cmpabs_2exp_si(m, 128) >= 0 || !arf_is_int_2exp_si(m, -128))
        return 0;

    arf_get_fmpq(r, m);

    if (lower && fmpz_is_one(fmpq_denref(r)) && fmpz_sgn(fmpq_numref(r)) < 0
        && fmpz_cmp_si(fmpq_numref(r), -n) > 0)
        return 0;

    return 1;
}

/* whether _pfq_param_fmpq accepts every parameter (without the
   conversions) */
int
_acb_hypgeom_pfq_sum_rs_exact_params(acb_srcptr a, slong p, acb_srcptr b,
    slong q, slong n)
{
    slong i;

    if (n < 2 || p + q > 8)
        return 0;

    for (i = 0; i < p + q; i++)
    {
        const acb_struct * c = (i < p) ? a + i : b + (i - p);
        const arf_struct * m = arb_midref(acb_realref(c));

        if (!acb_is_exact(c) || !arb_is_zero(acb_imagref(c)))
            return 0;

        if (arf_is_zero(m))
        {
            if (i >= p)
                return 0;
            continue;
        }

        if (!arf_is_finite(m) || arf_bits(m) > 128
            || arf_cmpabs_2exp_si(m, 128) >= 0 || !arf_is_int_2exp_si(m, -128))
            return 0;

        if (i >= p && arf_is_int(m) && arf_sgn(m) < 0 && arf_cmp_si(m, -n) > 0)
            return 0;
    }

    return 1;
}

/* a bound for |(c)_n|, an upper one or a lower one, from rising
   factorials of positive numbers at low precision: for c < 0 with m =
   ceil(-c) negative factors, |(c)_m| = (-c-m+1)_m and (c)_n = (c)_m (c+m)_(n-m)
   (zero for a nonpositive integer c > -n).  By the product
   (arb_hypgeom_rising_ui_rec): arb_hypgeom_rising_ui takes the ratio of
   gamma functions from 100 factors, which at low precision loses all
   bits for a large argument (c ~ 2.5 10^19, n = 115 at 38 bits:
   10^2604390646 for 10^2231; the term bound of the asymptotic series of
   Gamma(s, z), s ~ 2^64, z ~ 2^500 at 50000 bits, was then useless and
   the function took the quadrature, minutes against 15 ms) */
static void
_pfq_rising_abs_mag(mag_t res, const fmpq_t c, slong n, int lower)
{
    arb_t u, v;
    fmpq_t e;
    fmpz_t m;
    slong mm;

    arb_init(u);
    arb_init(v);
    fmpq_init(e);
    fmpz_init(m);

    if (fmpz_sgn(fmpq_numref(c)) > 0)
    {
        arb_set_fmpq(u, c, MAG_BITS + 8);
        arb_hypgeom_rising_ui_rec(u, u, n, MAG_BITS + 8);
    }
    else
    {
        /* m = ceil(-c) */
        fmpz_neg(m, fmpq_numref(c));
        fmpz_cdiv_q(m, m, fmpq_denref(c));
        mm = fmpz_cmp_si(m, n) >= 0 ? n : fmpz_get_si(m);

        if (fmpz_is_one(fmpq_denref(c)) && fmpz_cmp_si(m, n) < 0)
        {
            /* a nonpositive integer > -n: a vanishing factor */
            arb_zero(u);
        }
        else
        {
            /* (-c-m+1)_m, with m the number of factors taken */
            fmpq_neg(e, c);
            fmpq_sub_si(e, e, mm - 1);
            arb_set_fmpq(u, e, MAG_BITS + 8);
            arb_hypgeom_rising_ui_rec(u, u, mm, MAG_BITS + 8);

            if (mm < n)
            {
                fmpq_add_si(e, c, mm);
                arb_set_fmpq(v, e, MAG_BITS + 8);
                arb_hypgeom_rising_ui_rec(v, v, n - mm, MAG_BITS + 8);
                arb_mul(u, u, v, MAG_BITS + 8);
            }
        }
    }

    if (lower)
        arb_get_mag_lower(res, u);
    else
        arb_get_mag(res, u);

    arb_clear(u);
    arb_clear(v);
    fmpq_clear(e);
    fmpz_clear(m);
}

/* With real parameters that are short rational numbers, the sum by
   arb_hypgeom_sum_fmpq_arb_rs (_acb_hypgeom_sum_fmpq_acb_rs for a
   complex z), which forms exact integer block numerators and divides
   once per block: about a third of the time below with a real z (0F1
   with 60 to 2000 terms at 128 to 8000 bits, as accurate; real data had
   been summed in complex arithmetic with a division per term:
   J_1000.25(900) at 128 bits spends its time there, two sums of 650 and
   680 terms at 670 and 750 bits), 0.35 to 0.7 with a complex z (0F1 and
   1F1 with 60 to 1500 terms at 128 to 4096 bits), and the bound for the
   next term from the rising factorials at low precision.  Returns 0 if
   it does not apply. */
static int
_acb_hypgeom_pfq_sum_rs_fmpq(acb_t res, acb_t term, acb_srcptr a, slong p,
    acb_srcptr b, slong q, const acb_t z, slong n, slong prec)
{
    fmpq * c;
    slong i;
    int ok = 1;
    mag_t B, C;

    if (n < 2 || p + q > 8)
        return 0;

    c = _fmpq_vec_init(p + q);

    for (i = 0; i < p + q && ok; i++)
        ok = _pfq_param_fmpq(c + i, (i < p) ? a + i : b + (i - p), i >= p, n);

    if (ok)
    {
        mag_init(B);
        mag_init(C);

        /* |z|^n prod |(a_i)_n| / prod |(b_i)_n| */
        acb_get_mag(B, z);
        mag_pow_ui(B, B, n);
        for (i = 0; i < p + q; i++)
        {
            _pfq_rising_abs_mag(C, c + i, n, i >= p);
            if (i < p)
                mag_mul(B, B, C);
            else if (mag_is_zero(C))
                mag_inf(B);
            else
                mag_div(B, B, C);
        }

        if (arb_is_zero(acb_imagref(z)))
        {
            arb_hypgeom_sum_fmpq_arb_rs(acb_realref(res), c, p, c + p, q,
                acb_realref(z), 0, n, prec);
            arb_zero(acb_imagref(res));
        }
        else
        {
            _acb_hypgeom_sum_fmpq_acb_rs(res, c, p, c + p, q, z, 0, n, prec);
        }

        acb_zero(term);
        if (arb_is_zero(acb_imagref(z)))
            arb_add_error_mag(acb_realref(term), B);
        else
            acb_add_error_mag(term, B);

        mag_clear(B);
        mag_clear(C);
    }

    _fmpq_vec_clear(c, p + q);
    return ok;
}

void
acb_hypgeom_pfq_sum_rs(acb_t res, acb_t term, acb_srcptr a, slong p,
                                              acb_srcptr b, slong q, const acb_t z, slong n, slong prec)
{
    acb_ptr zpow;
    acb_t s, t, u;
    slong i, j, k, m;
    mag_t B, C;

    if (n == 0)
    {
        acb_zero(res);
        acb_one(term);
        return;
    }

    if (n < 0)
        flint_throw(FLINT_ERROR, "(%s)\n", __func__);

    if (_acb_hypgeom_pfq_sum_rs_fmpq(res, term, a, p, b, q, z, n, prec))
        return;

    m = n_sqrt(n);
    m = FLINT_MIN(m, 150);

    mag_init(B);
    mag_init(C);
    acb_init(s);
    acb_init(t);
    acb_init(u);
    zpow = _acb_vec_init(m + 1);

    _acb_vec_set_powers(zpow, z, m + 1, prec);

    mag_one(B);

    for (k = n; k >= 0; k--)
    {
        j = k % m;

        if (k < n)
            acb_add(s, s, zpow + j, prec);

        if (k > 0)
        {
            if (p > 0)
            {
                acb_add_ui(u, a, k - 1, prec);

                for (i = 1; i < p; i++)
                {
                    acb_add_ui(t, a + i, k - 1, prec);
                    acb_mul(u, u, t, prec);
                }

                if (k < n)
                    acb_mul(s, s, u, prec);

                acb_get_mag(C, u);
                mag_mul(B, B, C);
            }

            if (q > 0)
            {
                acb_add_ui(u, b, k - 1, prec);

                for (i = 1; i < q; i++)
                {
                    acb_add_ui(t, b + i, k - 1, prec);
                    acb_mul(u, u, t, prec);
                }

                if (k < n)
                    acb_div(s, s, u, prec);

                acb_get_mag_lower(C, u);
                mag_div(B, B, C);
            }

            if (j == 0 && k < n)
            {
                acb_mul(s, s, zpow + m, prec);
            }
        }
    }

    acb_get_mag(C, z);
    mag_pow_ui(C, C, n);
    mag_mul(B, B, C);

    acb_zero(term);
    if (_acb_vec_is_real(a, p) && _acb_vec_is_real(b, q) && acb_is_real(z))
        arb_add_error_mag(acb_realref(term), B);
    else
        acb_add_error_mag(term, B);

    acb_set(res, s);

    mag_clear(B);
    mag_clear(C);
    acb_clear(s);
    acb_clear(t);
    acb_clear(u);
    _acb_vec_clear(zpow, m + 1);
}
