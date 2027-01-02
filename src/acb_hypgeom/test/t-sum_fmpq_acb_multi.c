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
#include "arb.h"
#include "arb_hypgeom.h"
#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/* several sums sharing complex z (up to sign) against the rectangular
   splitting in balls at a higher precision, and their radii against those of the sums one by
   one in the fixed-point kernel */
TEST_FUNCTION_START(acb_hypgeom_sum_fmpq_acb_multi, state)
{
    slong iter, succ = 0;

    for (iter = 0; iter < 1000 * 0.1 * flint_test_multiplier(); iter++)
    {
        fmpq a[3][3], b[3][3];
        const fmpq * ap[3], * bp[3];
        slong alen[3], blen[3], N[3], count, prec, i, c;
        int negs[3], reciprocal, ok;
        acb_t z, mz, t, u;
        acb_struct s[3];

        count = 1 + n_randint(state, 3);
        prec = 2 + n_randint(state, 1100);
        if (n_randint(state, 16) == 0)
            prec = 2 + n_randint(state, 6000);
        reciprocal = n_randint(state, 4) == 0;

        for (c = 0; c < count; c++)
        {
            alen[c] = n_randint(state, 3);
            blen[c] = n_randint(state, 4);
            if (reciprocal && alen[c] <= blen[c])
            {
                alen[c] = 1 + n_randint(state, 2);
                blen[c] = n_randint(state, alen[c]);
            }
            N[c] = n_randint(state, (prec > 1100) ? 2000 : 400);
            negs[c] = n_randint(state, 2);
            for (i = 0; i < 3; i++)
            {
                fmpq_init(a[c] + i);
                fmpq_init(b[c] + i);
                fmpq_set_si(a[c] + i, (slong) n_randint(state, 200) - 100, 1 + n_randint(state, 12));
                fmpq_set_si(b[c] + i, (slong) n_randint(state, 200) - 100, 1 + n_randint(state, 12));
                if (fmpz_is_one(fmpq_denref(b[c] + i)) && fmpz_sgn(fmpq_numref(b[c] + i)) <= 0)
                    fmpq_set_si(b[c] + i, 1 + n_randint(state, 50), 1);
            }
            if (blen[c] >= 1 && n_randint(state, 2))
                fmpq_one(b[c] + blen[c] - 1);
            ap[c] = a[c];
            bp[c] = b[c];
            acb_init(s + c);
        }

        acb_init(z); acb_init(mz); acb_init(t); acb_init(u);
        acb_randtest(z, state, 1 + n_randint(state, 2 * prec + 10), 1 + n_randint(state, 8));
        if (n_randint(state, 4) == 0)
            arb_zero(acb_imagref(z));
        if (n_randint(state, 2))
            acb_get_mid(z, z);
        acb_neg(mz, z);

        ok = _acb_hypgeom_sum_fmpq_acb_fxrs_multi(s, count, ap, alen, bp, blen, negs, z, reciprocal, N, prec);

        for (c = 0; c < count; c++)
        {
            const acb_struct * zc = negs[c] ? mz : z;
            int ok1;

            if (ok)
            {
                _acb_hypgeom_sum_fmpq_acb_rs_balls(t, ap[c], alen[c], bp[c], blen[c], zc, reciprocal, N[c], prec + 100);
                ok1 = _acb_hypgeom_sum_fmpq_acb_fxrs(u, ap[c], alen[c], bp[c], blen[c], zc, reciprocal, N[c], prec);

                /* the radius within 2^8 of that of the sum alone plus
                   2^-prec sum |t_k| (the groups differ) */
                if (ok1)
                {
                    arb_t tt, v, T, za;
                    slong k;
                    mag_t m2, rr;

                    arb_init(tt); arb_init(v); arb_init(T); arb_init(za); mag_init(m2); mag_init(rr);
                    acb_abs(za, z, 30);
                    arb_one(tt);
                    arb_zero(T);
                    for (k = 0; k < N[c]; k++)
                    {
                        arb_abs(v, tt);
                        arb_add(T, T, v, 30);
                        for (i = 0; i < alen[c]; i++)
                        {
                            arb_set_fmpq(v, ap[c] + i, 30);
                            arb_add_ui(v, v, k, 30);
                            arb_mul(tt, tt, v, 30);
                        }
                        for (i = 0; i < blen[c]; i++)
                        {
                            arb_set_fmpq(v, bp[c] + i, 30);
                            arb_add_ui(v, v, k, 30);
                            arb_div(tt, tt, v, 30);
                        }
                        if (reciprocal)
                            arb_div(tt, tt, za, 30);
                        else
                            arb_mul(tt, tt, za, 30);
                    }
                    arb_mul_2exp_si(T, T, -prec);
                    arb_get_mag(m2, T);
                    mag_add(m2, m2, arb_radref(acb_realref(u)));
                    mag_add(m2, m2, arb_radref(acb_imagref(u)));
                    mag_mul_2exp_si(m2, m2, 8);
                    mag_max(rr, arb_radref(acb_realref(s + c)), arb_radref(acb_imagref(s + c)));
                    if (arb_is_finite(T) && mag_cmp(rr, m2) > 0)
                    {
                        flint_printf("FAIL: accuracy\n\ncount = %wd, c = %wd, prec = %wd, N = %wd, negs = %d, reciprocal = %d\n\n", count, c, prec, N[c], negs[c], reciprocal);
                        flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                        flint_printf("s = "); acb_printd(s + c, 30); flint_printf("\n\n");
                        flint_printf("u = "); acb_printd(u, 30); flint_printf("\n\n");
                        flint_abort();
                    }
                    arb_clear(tt); arb_clear(v); arb_clear(T); arb_clear(za); mag_clear(m2); mag_clear(rr);
                }

                if (!acb_overlaps(s + c, t))
                {
                    flint_printf("FAIL: overlap\n\ncount = %wd, c = %wd, prec = %wd, N = %wd, negs = %d, reciprocal = %d\n\n", count, c, prec, N[c], negs[c], reciprocal);
                    for (i = 0; i < alen[c]; i++) { flint_printf("a = "); fmpq_print(ap[c] + i); flint_printf("\n"); }
                    for (i = 0; i < blen[c]; i++) { flint_printf("b = "); fmpq_print(bp[c] + i); flint_printf("\n"); }
                    flint_printf("z = "); acb_printd(z, 30); flint_printf("\n\n");
                    flint_printf("s = "); acb_printd(s + c, 30); flint_printf("\n\n");
                    flint_printf("t = "); acb_printd(t, 30); flint_printf("\n\n");
                    flint_abort();
                }
            }
        }
        succ += ok;

        /* the dispatching version */
        _acb_hypgeom_sum_fmpq_acb_rs_multi(s, count, ap, alen, bp, blen, negs, z, reciprocal, N, prec);
        for (c = 0; c < count; c++)
        {
            _acb_hypgeom_sum_fmpq_acb_rs_balls(t, ap[c], alen[c], bp[c], blen[c], negs[c] ? mz : z, reciprocal, N[c], prec + 100);
            if (!acb_overlaps(s + c, t))
            {
                flint_printf("FAIL: overlap (multi)\n\ncount = %wd, c = %wd, prec = %wd, N = %wd\n\n", count, c, prec, N[c]);
                flint_abort();
            }
        }

        for (c = 0; c < count; c++)
        {
            for (i = 0; i < 3; i++)
            {
                fmpq_clear(a[c] + i);
                fmpq_clear(b[c] + i);
            }
            acb_clear(s + c);
        }
        acb_clear(z); acb_clear(mz); acb_clear(t); acb_clear(u);
    }

    if (succ == 0)
    {
        flint_printf("FAIL: no successful evaluation\n");
        flint_abort();
    }

    TEST_FUNCTION_END(state);
}
