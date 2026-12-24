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
#include "acb.h"
#include "acb_hypgeom.h"

/* 2F1 with large parameters of either sign (the loop integrals and the
   connection formulas), also on the cut z > 1: the contiguous relation

       c (c - 1) (z - 1) F(c - 1) + c (c - 1 - (2 c - a - b - 1) z) F(c)
           + (c - a) (c - b) z F(c + 1) = 0 */
TEST_FUNCTION_START(acb_hypgeom_2f1_loop, state)
{
    slong iter;
    static const double zs[10][2] = { { 0.5, 0.0 }, { 0.875, 0.0 }, { -0.5, 0.0 },
        { -3.0, 0.0 }, { 0.5, 0.5 }, { 0.0, 3.0 }, { 0.5, 0.875 }, { -1.0, 0.0625 },
        { 2.0, 0.0 }, { 1.125, 0.0 } };

    for (iter = 0; iter < 300 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t a, b, c, z, c1, f0, f1, f2, s, t, u;
        slong prec;
        int i;

        acb_init(a); acb_init(b); acb_init(c); acb_init(z); acb_init(c1);
        acb_init(f0); acb_init(f1); acb_init(f2); acb_init(s); acb_init(t); acb_init(u);

        prec = 32 + n_randint(state, 100);

        /* +- (n 2^k + small) with n odd, k in [4, 12] */
        for (i = 0; i < 3; i++)
        {
            acb_ptr x = (i == 0) ? a : (i == 1) ? b : c;
            acb_set_ui(x, 2 * n_randint(state, 4) + 1);
            acb_mul_2exp_si(x, x, 4 + n_randint(state, 9));
            acb_set_si(t, 2 * n_randint(state, 8) + 1);
            acb_mul_2exp_si(t, t, -4);
            acb_add(x, x, t, ARF_PREC_EXACT);
            if (n_randint(state, 2))
                acb_neg(x, x);
        }
        i = n_randint(state, 10);
        acb_set_d_d(z, zs[i][0], zs[i][1]);

        acb_hypgeom_2f1(f1, a, b, c, z, 0, prec);
        acb_sub_ui(c1, c, 1, ARF_PREC_EXACT);
        acb_hypgeom_2f1(f0, a, b, c1, z, 0, prec);
        acb_add_ui(c1, c, 1, ARF_PREC_EXACT);
        acb_hypgeom_2f1(f2, a, b, c1, z, 0, prec);

        /* c (c - 1) (z - 1) F(c - 1) */
        acb_sub_ui(c1, c, 1, prec);
        acb_mul(t, c, c1, prec);
        acb_sub_ui(u, z, 1, prec);
        acb_mul(t, t, u, prec);
        acb_mul(s, f0, t, prec);
        /* c (c - 1 - (2 c - a - b - 1) z) F(c) */
        acb_mul_2exp_si(t, c, 1);
        acb_sub(t, t, a, prec);
        acb_sub(t, t, b, prec);
        acb_sub_ui(t, t, 1, prec);
        acb_mul(t, t, z, prec);
        acb_sub(t, c1, t, prec);
        acb_mul(t, t, c, prec);
        acb_addmul(s, f1, t, prec);
        /* (c - a) (c - b) z F(c + 1) */
        acb_sub(t, c, a, prec);
        acb_sub(u, c, b, prec);
        acb_mul(t, t, u, prec);
        acb_mul(t, t, z, prec);
        acb_addmul(s, f2, t, prec);

        if (!acb_contains_zero(s))
        {
            flint_printf("FAIL: contiguous relation\n\n");
            flint_printf("iter = %wd, prec = %wd\n\n", iter, prec);
            flint_printf("a = "); acb_printd(a, 30); flint_printf("\n\n");
            flint_printf("b = "); acb_printd(b, 30); flint_printf("\n\n");
            flint_printf("c = "); acb_printd(c, 30); flint_printf("\n\n");
            flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
            flint_printf("f0 = "); acb_printd(f0, 30); flint_printf("\n\n");
            flint_printf("f1 = "); acb_printd(f1, 30); flint_printf("\n\n");
            flint_printf("f2 = "); acb_printd(f2, 30); flint_printf("\n\n");
            flint_printf("s = "); acb_printd(s, 30); flint_printf("\n\n");
            flint_abort();
        }

        acb_clear(a); acb_clear(b); acb_clear(c); acb_clear(z); acb_clear(c1);
        acb_clear(f0); acb_clear(f1); acb_clear(f2); acb_clear(s); acb_clear(t); acb_clear(u);
    }

    TEST_FUNCTION_END(state);
}
