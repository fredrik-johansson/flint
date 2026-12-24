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
#include "acb_hypgeom/impl.h"

/* The loop integrals for 1F1 (Re(a) >= 1, Re(b - a) < 1 mostly) and U
   (Re(b - a) >= 1, Re(a) < 1): against
   the other methods, and the contiguous relation in a for large
   parameters,
     (b - a) M(a - 1, b, z) + (2a - b + z) M(a, b, z) - a M(a + 1, b, z) = 0. */
TEST_FUNCTION_START(acb_hypgeom_1f1_loop, state)
{
    slong iter, succ = 0;

    for (iter = 0; iter < 100 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t a, b, z, a2, m0, m1, m2, t, u;
        slong prec, e;
        int ok0, ok1, ok2, regularized;

        acb_init(a); acb_init(b); acb_init(z); acb_init(a2);
        acb_init(m0); acb_init(m1); acb_init(m2); acb_init(t); acb_init(u);

        prec = 32 + n_randint(state, 200);
        regularized = n_randint(state, 2);
        e = n_randint(state, 40);

        /* a >= 2 of size 2^e, b - a < 0 of size up to 2^e, z of size
           2^e or around it, with few bits */
        arb_set_si(acb_realref(a), 2 + n_randint(state, 1000));
        arb_mul_2exp_si(acb_realref(a), acb_realref(a), e);
        arb_add_ui(acb_realref(a), acb_realref(a), 2, ARF_PREC_EXACT);
        arb_set_si(acb_realref(t), -(slong) n_randint(state, 1000));
        arb_mul_2exp_si(acb_realref(t), acb_realref(t), e);
        acb_add(b, a, t, ARF_PREC_EXACT);
        arb_set_d(acb_imagref(t), 0.375);
        arb_add(acb_realref(b), acb_realref(b), acb_imagref(t), ARF_PREC_EXACT);
        if (n_randint(state, 4) == 0)
        {
            arb_set_si(acb_imagref(a), (slong) n_randint(state, 100) - 50);
            arb_mul_2exp_si(acb_imagref(a), acb_imagref(a), e);
        }
        arb_set_si(acb_realref(z), (slong) n_randint(state, 2000) - 1000);
        arb_set_si(acb_imagref(z), (slong) n_randint(state, 2000) - 1000);
        if (n_randint(state, 3) == 0)
            arb_zero(acb_imagref(z));
        acb_mul_2exp_si(z, z, e + (slong) n_randint(state, 8) - 14);
        acb_zero(t);

        acb_sub_ui(a2, a, 1, prec);
        ok0 = _acb_hypgeom_1f1_loop_integration(m0, a2, b, z, regularized, prec);
        ok1 = _acb_hypgeom_1f1_loop_integration(m1, a, b, z, regularized, prec);
        acb_add_ui(a2, a, 1, prec);
        ok2 = _acb_hypgeom_1f1_loop_integration(m2, a2, b, z, regularized, prec);

        if (ok1 && e <= 8)
        {
            acb_hypgeom_m(t, a, b, z, regularized, prec);

            if (!acb_overlaps(t, m1))
            {
                flint_printf("FAIL: overlap\n\n");
                flint_printf("a = "); acb_printd(a, 20); flint_printf("\n\n");
                flint_printf("b = "); acb_printd(b, 20); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 20); flint_printf("\n\n");
                flint_printf("m1 = "); acb_printd(m1, 20); flint_printf("\n\n");
                flint_printf("t = "); acb_printd(t, 20); flint_printf("\n\n");
                flint_abort();
            }
        }

        if (ok0 && ok1 && ok2)
        {
            succ++;

            acb_sub(t, b, a, prec);
            acb_mul(t, t, m0, prec);
            acb_mul_2exp_si(u, a, 1);
            acb_sub(u, u, b, prec);
            acb_add(u, u, z, prec);
            acb_addmul(t, u, m1, prec);
            acb_submul(t, a, m2, prec);

            if (!acb_contains_zero(t))
            {
                flint_printf("FAIL: contiguous relation\n\n");
                flint_printf("a = "); acb_printd(a, 20); flint_printf("\n\n");
                flint_printf("b = "); acb_printd(b, 20); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 20); flint_printf("\n\n");
                flint_printf("m0 = "); acb_printd(m0, 20); flint_printf("\n\n");
                flint_printf("m1 = "); acb_printd(m1, 20); flint_printf("\n\n");
                flint_printf("m2 = "); acb_printd(m2, 20); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(a); acb_clear(b); acb_clear(z); acb_clear(a2);
        acb_clear(m0); acb_clear(m1); acb_clear(m2); acb_clear(t); acb_clear(u);
    }

    /* U for Re(b - a) >= 1 and a < 1 (the Hankel loop, and the
       connection formula for Re(z) <= 0): against acb_hypgeom_u for
       small parameters, and the contiguous relation
       U(a - 1) + (b - 2a - z) U(a) + a (a - b + 1) U(a + 1) = 0 */
    for (iter = 0; iter < 100 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t a, b, z, a2, m0, m1, m2, t, u;
        slong prec, e;
        int ok0, ok1, ok2;

        acb_init(a); acb_init(b); acb_init(z); acb_init(a2);
        acb_init(m0); acb_init(m1); acb_init(m2); acb_init(t); acb_init(u);

        prec = 32 + n_randint(state, 200);
        e = n_randint(state, 40);

        arb_set_si(acb_realref(a), -2 - (slong) n_randint(state, 1000));
        arb_mul_2exp_si(acb_realref(a), acb_realref(a), e);
        arb_set_d(acb_imagref(t), 0.25);
        arb_sub(acb_realref(a), acb_realref(a), acb_imagref(t), ARF_PREC_EXACT);
        arb_set_si(acb_realref(t), 2 + n_randint(state, 1000));
        arb_mul_2exp_si(acb_realref(t), acb_realref(t), e);
        acb_add(b, a, t, ARF_PREC_EXACT);
        arb_set_d(acb_imagref(t), 0.375);
        arb_add(acb_realref(b), acb_realref(b), acb_imagref(t), ARF_PREC_EXACT);
        if (n_randint(state, 4) == 0)
        {
            arb_set_si(acb_imagref(b), (slong) n_randint(state, 100) - 50);
            arb_mul_2exp_si(acb_imagref(b), acb_imagref(b), e);
        }
        arb_set_si(acb_realref(z), (slong) n_randint(state, 2000) - 1000);
        arb_set_si(acb_imagref(z), (slong) n_randint(state, 2000) - 1000);
        if (n_randint(state, 4) == 0)
            arb_zero(acb_imagref(z));
        if (acb_is_zero(z))
            acb_one(z);
        acb_mul_2exp_si(z, z, e + (slong) n_randint(state, 8) - 14);
        acb_zero(t);

        acb_sub_ui(a2, a, 1, prec);
        ok0 = _acb_hypgeom_u_loop_integration(m0, a2, b, z, prec);
        ok1 = _acb_hypgeom_u_loop_integration(m1, a, b, z, prec);
        acb_add_ui(a2, a, 1, prec);
        ok2 = _acb_hypgeom_u_loop_integration(m2, a2, b, z, prec);

        if (ok1 && e <= 6)
        {
            acb_hypgeom_u(t, a, b, z, prec);

            if (!acb_overlaps(t, m1))
            {
                flint_printf("FAIL: overlap (U)\n\n");
                flint_printf("a = "); acb_printd(a, 20); flint_printf("\n\n");
                flint_printf("b = "); acb_printd(b, 20); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 20); flint_printf("\n\n");
                flint_printf("m1 = "); acb_printd(m1, 20); flint_printf("\n\n");
                flint_printf("t = "); acb_printd(t, 20); flint_printf("\n\n");
                flint_abort();
            }
        }

        if (ok0 && ok1 && ok2)
        {
            succ++;

            acb_mul_2exp_si(u, a, 1);
            acb_sub(u, b, u, prec);
            acb_sub(u, u, z, prec);
            acb_set(t, m0);
            acb_addmul(t, u, m1, prec);
            acb_sub(u, a, b, prec);
            acb_add_ui(u, u, 1, prec);
            acb_mul(u, u, a, prec);
            acb_addmul(t, u, m2, prec);

            if (!acb_contains_zero(t))
            {
                flint_printf("FAIL: contiguous relation (U)\n\n");
                flint_printf("a = "); acb_printd(a, 20); flint_printf("\n\n");
                flint_printf("b = "); acb_printd(b, 20); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 20); flint_printf("\n\n");
                flint_printf("m0 = "); acb_printd(m0, 20); flint_printf("\n\n");
                flint_printf("m1 = "); acb_printd(m1, 20); flint_printf("\n\n");
                flint_printf("m2 = "); acb_printd(m2, 20); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(a); acb_clear(b); acb_clear(z); acb_clear(a2);
        acb_clear(m0); acb_clear(m1); acb_clear(m2); acb_clear(t); acb_clear(u);
    }

    /* the bit-burst algorithm for M and U, directly at modest precision */
    for (iter = 0; iter < 100 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t a, b, z, r1, r2;
        slong prec;
        int ok, is_u, regularized;

        acb_init(a); acb_init(b); acb_init(z); acb_init(r1); acb_init(r2);

        prec = 64 + n_randint(state, 600);
        is_u = n_randint(state, 2);
        regularized = n_randint(state, 2);
        arb_set_si(acb_realref(a), (slong) n_randint(state, 200) - 100);
        arb_set_si(acb_realref(b), (slong) n_randint(state, 200) - 100);
        if (n_randint(state, 3) == 0)
            arb_set_si(acb_imagref(a), (slong) n_randint(state, 20) - 10);
        acb_mul_2exp_si(a, a, -2);
        acb_mul_2exp_si(b, b, -3);
        arb_urandom(acb_realref(z), state, 2 * prec);
        arb_urandom(acb_imagref(z), state, 2 * prec);
        mag_zero(arb_radref(acb_realref(z)));
        mag_zero(arb_radref(acb_imagref(z)));
        if (n_randint(state, 2))
            arb_neg(acb_realref(z), acb_realref(z));
        acb_mul_2exp_si(z, z, n_randint(state, 12));

        if (is_u)
        {
            ok = _acb_hypgeom_u_bb(r1, a, b, z, prec);
            if (ok)
                acb_hypgeom_u(r2, a, b, z, prec);
        }
        else
        {
            ok = _acb_hypgeom_m_bb(r1, a, b, z, regularized, prec);
            if (ok)
                acb_hypgeom_m(r2, a, b, z, regularized, prec);
        }

        if (ok)
        {
            succ++;
            if (!acb_overlaps(r1, r2))
            {
                flint_printf("FAIL: overlap (bit-burst, %d)\n\n", is_u);
                flint_printf("a = "); acb_printd(a, 20); flint_printf("\n\n");
                flint_printf("b = "); acb_printd(b, 20); flint_printf("\n\n");
                flint_printf("z = "); acb_printd(z, 20); flint_printf("\n\n");
                flint_printf("r1 = "); acb_printd(r1, 20); flint_printf("\n\n");
                flint_printf("r2 = "); acb_printd(r2, 20); flint_printf("\n\n");
                flint_abort();
            }
        }

        acb_clear(a); acb_clear(b); acb_clear(z); acb_clear(r1); acb_clear(r2);
    }

    if (succ == 0)
    {
        flint_printf("FAIL: no successful evaluation\n");
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}
