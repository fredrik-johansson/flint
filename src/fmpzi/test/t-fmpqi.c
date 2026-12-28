/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpq.h"
#include "fmpzi.h"

TEST_FUNCTION_START(fmpqi, state)
{
    slong iter;

    for (iter = 0; iter < 10000 * 0.1 * flint_test_multiplier(); iter++)
    {
        fmpqi_t s, t, u;
        fmpq_t x, y, x2, y2;
        fmpzi_t a;
        fmpz_t c;

        fmpqi_init(s);
        fmpqi_init(t);
        fmpqi_init(u);
        fmpq_init(x);
        fmpq_init(y);
        fmpq_init(x2);
        fmpq_init(y2);
        fmpzi_init(a);
        fmpz_init(c);

        fmpq_randtest(x, state, 1 + n_randint(state, 100));
        fmpq_randtest(y, state, 1 + n_randint(state, 100));

        /* from and to a pair of rationals */
        fmpqi_set_fmpq_fmpq(s, x, y);
        fmpqi_get_fmpq_fmpq(x2, y2, s);

        if (!fmpqi_is_canonical(s) || !fmpq_equal(x, x2) || !fmpq_equal(y, y2)
            || fmpqi_is_real(s) != fmpq_is_zero(y)
            || fmpqi_is_zero(s) != (fmpq_is_zero(x) && fmpq_is_zero(y))
            || fmpqi_is_one(s) != (fmpq_is_one(x) && fmpq_is_zero(y)))
        {
            flint_printf("FAIL: set_fmpq_fmpq\n\n");
            flint_printf("x = "); fmpq_print(x); flint_printf("\n\n");
            flint_printf("y = "); fmpq_print(y); flint_printf("\n\n");
            flint_printf("s = "); fmpqi_print(s); flint_printf("\n\n");
            flint_abort();
        }

        /* the same number with a common factor */
        fmpz_randtest_not_zero(c, state, 1 + n_randint(state, 60));
        fmpz_mul(fmpzi_realref(a), fmpzi_realref(fmpqi_numref(s)), c);
        fmpz_mul(fmpzi_imagref(a), fmpzi_imagref(fmpqi_numref(s)), c);
        fmpz_mul(c, c, fmpqi_denref(s));
        fmpqi_set_fmpzi_fmpz(t, a, c);

        if (!fmpqi_equal(s, t))
        {
            flint_printf("FAIL: set_fmpzi_fmpz\n\n");
            flint_printf("s = "); fmpqi_print(s); flint_printf("\n\n");
            flint_printf("t = "); fmpqi_print(t); flint_printf("\n\n");
            flint_abort();
        }

        /* zero and one */
        fmpqi_zero(t);
        fmpqi_one(u);
        if (!fmpqi_is_canonical(t) || !fmpqi_is_zero(t) || fmpqi_is_one(t)
            || !fmpqi_is_canonical(u) || !fmpqi_is_one(u) || fmpqi_is_zero(u))
        {
            flint_printf("FAIL: zero, one\n\n");
            flint_printf("t = "); fmpqi_print(t); flint_printf("\n\n");
            flint_printf("u = "); fmpqi_print(u); flint_printf("\n\n");
            flint_abort();
        }

        /* canonical form of random values */
        fmpqi_randtest(u, state, 1 + n_randint(state, 100));
        if (!fmpqi_is_canonical(u))
        {
            flint_printf("FAIL: randtest\n\n");
            flint_printf("u = "); fmpqi_print(u); flint_printf("\n\n");
            flint_abort();
        }

        fmpqi_get_fmpq_fmpq(x2, y2, u);
        fmpqi_set_fmpq_fmpq(t, x2, y2);
        fmpqi_swap(t, s);
        if (!fmpqi_equal(s, u) || (fmpqi_equal(t, u) != (fmpq_equal(x, x2) && fmpq_equal(y, y2))))
        {
            flint_printf("FAIL: equal\n\n");
            flint_printf("u = "); fmpqi_print(u); flint_printf("\n\n");
            flint_abort();
        }

        fmpqi_clear(s);
        fmpqi_clear(t);
        fmpqi_clear(u);
        fmpq_clear(x);
        fmpq_clear(y);
        fmpq_clear(x2);
        fmpq_clear(y2);
        fmpzi_clear(a);
        fmpz_clear(c);
    }

    TEST_FUNCTION_END(state);
}
