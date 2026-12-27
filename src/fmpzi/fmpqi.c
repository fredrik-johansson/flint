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
#include "fmpzi.h"

void
fmpqi_canonicalise(fmpqi_t x)
{
    fmpz * a = fmpzi_realref(fmpqi_numref(x));
    fmpz * b = fmpzi_imagref(fmpqi_numref(x));
    fmpz * q = fmpqi_denref(x);
    fmpz_t g;

    if (fmpz_is_one(q))
        return;

    if (fmpzi_is_zero(fmpqi_numref(x)))
    {
        fmpz_one(q);
        return;
    }

    fmpz_init(g);
    fmpz_gcd3(g, a, b, q);
    if (fmpz_sgn(q) < 0)
        fmpz_neg(g, g);

    if (!fmpz_is_one(g))
    {
        fmpz_divexact(a, a, g);
        fmpz_divexact(b, b, g);
        fmpz_divexact(q, q, g);
    }

    fmpz_clear(g);
}

int
fmpqi_is_canonical(const fmpqi_t x)
{
    fmpz_t g;
    int res;

    if (fmpz_is_one(fmpqi_denref(x)))
        return 1;

    if (fmpz_sgn(fmpqi_denref(x)) <= 0)
        return 0;

    if (fmpzi_is_zero(fmpqi_numref(x)))
        return 0;

    fmpz_init(g);
    fmpz_gcd3(g, fmpzi_realref(fmpqi_numref(x)),
        fmpzi_imagref(fmpqi_numref(x)), fmpqi_denref(x));
    res = fmpz_is_one(g);
    fmpz_clear(g);
    return res;
}

void
fmpqi_set_fmpzi_fmpz(fmpqi_t res, const fmpzi_t a, const fmpz_t q)
{
    fmpzi_set(fmpqi_numref(res), a);
    fmpz_set(fmpqi_denref(res), q);
    fmpqi_canonicalise(res);
}

void
fmpqi_set_fmpq_fmpq(fmpqi_t res, const fmpq_t x, const fmpq_t y)
{
    fmpz * a = fmpzi_realref(fmpqi_numref(res));
    fmpz * b = fmpzi_imagref(fmpqi_numref(res));
    fmpz * q = fmpqi_denref(res);

    if (fmpz_equal(fmpq_denref(x), fmpq_denref(y)))
    {
        fmpz_set(q, fmpq_denref(x));
        fmpz_set(a, fmpq_numref(x));
        fmpz_set(b, fmpq_numref(y));
    }
    else
    {
        fmpz_t t;
        fmpz_init(t);
        fmpz_lcm(t, fmpq_denref(x), fmpq_denref(y));
        fmpz_divexact(a, t, fmpq_denref(x));
        fmpz_mul(a, a, fmpq_numref(x));
        fmpz_divexact(b, t, fmpq_denref(y));
        fmpz_mul(b, b, fmpq_numref(y));
        fmpz_swap(q, t);
        fmpz_clear(t);
    }
}

void
fmpqi_get_fmpq_fmpq(fmpq_t x, fmpq_t y, const fmpqi_t s)
{
    fmpq_set_fmpz_frac(x, fmpzi_realref(fmpqi_numref(s)), fmpqi_denref(s));
    fmpq_set_fmpz_frac(y, fmpzi_imagref(fmpqi_numref(s)), fmpqi_denref(s));
}

void
fmpqi_randtest(fmpqi_t res, flint_rand_t state, flint_bitcnt_t bits)
{
    fmpzi_randtest(fmpqi_numref(res), state, bits);
    fmpz_randtest_not_zero(fmpqi_denref(res), state, FLINT_MAX(bits, 1));
    fmpqi_canonicalise(res);
}

void
fmpqi_print(const fmpqi_t x)
{
    flint_printf("(");
    fmpzi_print(fmpqi_numref(x));
    flint_printf(")/");
    fmpz_print(fmpqi_denref(x));
}
