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
#include "acb.h"
#include "acb_poly.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/* Gamma(s + e) at Gaussian rationals s by binary splitting: the internal
   function at modest precision (all regimes of the shift, jets) against
   the Stirling series on a ball containing s; the public functions, and
   the dispatch for exact input, at high precision now and then */
TEST_FUNCTION_START(acb_hypgeom_gamma_fmpqi, state)
{
    slong iter;

    for (iter = 0; iter < 300 * 0.1 * flint_test_multiplier(); iter++)
    {
        fmpqi_t s;
        fmpzi_struct * a;
        fmpz * q;
        fmpq_t x, y;
        acb_ptr r1, r2;
        acb_struct h[2];
        slong len, prec, k;
        int ok;

        fmpqi_init(s);
        a = fmpqi_numref(s);
        q = fmpqi_denref(s);
        fmpq_init(x);
        fmpq_init(y);
        acb_init(h);
        acb_init(h + 1);

        len = 1 + n_randint(state, 4);
        prec = 2 + n_randint(state, 600);
        if (n_randint(state, 50) == 0)
            prec = 6000 + n_randint(state, 4000);

        r1 = _acb_vec_init(len);
        r2 = _acb_vec_init(len);

        fmpz_randtest(fmpzi_realref(a), state, 2 + n_randint(state, 16));
        fmpz_randtest(fmpzi_imagref(a), state, 2 + n_randint(state, 16));
        fmpz_randtest_not_zero(q, state, 2 + n_randint(state, 10));
        fmpz_abs(q, q);
        if (n_randint(state, 4) == 0)
            fmpz_zero(fmpzi_imagref(a));

        fmpq_set_fmpz_frac(x, fmpzi_realref(a), q);
        fmpq_set_fmpz_frac(y, fmpzi_imagref(a), q);

        /* (s need not be in canonical form here) */
        ok = _acb_hypgeom_gamma_fmpqi_jet(r1, s, len, prec);

        /* the reference on a ball containing s */
        arb_set_fmpq(acb_realref(h), x, prec + 60);
        arb_set_fmpq(acb_imagref(h), y, prec + 60);
        acb_one(h + 1);
        _acb_poly_gamma_series(r2, h, 2, len, prec + 30);

        if (ok)
        {
            for (k = 0; k < len; k++)
            {
                if (!acb_overlaps(r1 + k, r2 + k) ||
                    (acb_rel_accuracy_bits(r1 + k) < prec - 20 - 2 * len && acb_rel_accuracy_bits(r2 + k) > prec))
                {
                    flint_printf("FAIL: overlap or accuracy\n\n");
                    flint_printf("prec = %wd, len = %wd, k = %wd\n\n", prec, len, k);
                    flint_printf("a = "); fmpzi_print(a); flint_printf("  q = "); fmpz_print(q); flint_printf("\n\n");
                    flint_printf("r1 = "); acb_printd(r1 + k, 30); flint_printf("\n\n");
                    flint_printf("r2 = "); acb_printd(r2 + k, 30); flint_printf("\n\n");
                    flint_abort();
                }
            }
        }
        else
        {
            /* only at the poles and far outside the supported range */
            if (!(fmpz_is_zero(fmpzi_imagref(a)) && fmpz_divisible(fmpzi_realref(a), q)
                    && fmpz_sgn(fmpzi_realref(a)) <= 0)
                && fabs(fmpq_get_d(x)) < prec && fabs(fmpq_get_d(y)) < prec)
            {
                flint_printf("FAIL: not computed\n\n");
                flint_printf("prec = %wd, len = %wd\n\n", prec, len);
                flint_printf("a = "); fmpzi_print(a); flint_printf("  q = "); fmpz_print(q); flint_printf("\n\n");
                flint_abort();
            }
        }

        /* the public functions (and the fallback) */
        if (n_randint(state, 4) == 0)
        {
            /* (also with a negative denominator) */
            if (n_randint(state, 2))
            {
                fmpzi_neg(a, a);
                fmpz_neg(q, q);
            }

            acb_hypgeom_gamma_fmpqi_jet(r1, s, len, prec);
            for (k = 0; k < len; k++)
            {
                if (!acb_overlaps(r1 + k, r2 + k))
                {
                    flint_printf("FAIL: public jet\n\n");
                    flint_printf("prec = %wd, len = %wd, k = %wd\n\n", prec, len, k);
                    flint_printf("a = "); fmpzi_print(a); flint_printf("  q = "); fmpz_print(q); flint_printf("\n\n");
                    flint_abort();
                }
            }

            acb_hypgeom_gamma_fmpqi(r1, s, prec);
            if (!acb_overlaps(r1, r2))
            {
                flint_printf("FAIL: public value\n\n");
                flint_abort();
            }
        }

        _acb_vec_clear(r1, len);
        _acb_vec_clear(r2, len);
        fmpqi_clear(s);
        fmpq_clear(x);
        fmpq_clear(y);
        acb_clear(h);
        acb_clear(h + 1);
    }

    /* the dispatch for exact dyadic input at high precision: Gamma, 1/Gamma
       and their jets against the Stirling series on a ball */
    for (iter = 0; iter < 3 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_ptr r1, r2;
        acb_struct h[2];
        slong len, prec, k;
        int kind;

        len = 1 + n_randint(state, 3);
        prec = 8000 + n_randint(state, 4000);
        r1 = _acb_vec_init(len);
        r2 = _acb_vec_init(len);
        acb_init(h);
        acb_init(h + 1);

        arb_set_si(acb_realref(h), (slong) n_randint(state, 2000) - 1000);
        arb_set_si(acb_imagref(h), (slong) n_randint(state, 2000) - 1000);
        acb_mul_2exp_si(h, h, -(slong) n_randint(state, 8));
        if (arb_is_zero(acb_imagref(h)))
            arb_one(acb_imagref(h));
        acb_one(h + 1);

        kind = n_randint(state, 2);
        if (kind)
            _acb_poly_gamma_series(r1, h, 2, len, prec);
        else
            _acb_poly_rgamma_series(r1, h, 2, len, prec);

        /* a ball containing the point: the generic code */
        mag_set_ui_2exp_si(arb_radref(acb_realref(h)), 1, -prec - 40);
        if (kind)
            _acb_poly_gamma_series(r2, h, 2, len, prec);
        else
            _acb_poly_rgamma_series(r2, h, 2, len, prec);

        for (k = 0; k < len; k++)
        {
            if (!acb_overlaps(r1 + k, r2 + k))
            {
                flint_printf("FAIL: dispatch\n\n");
                flint_printf("prec = %wd, len = %wd, k = %wd\n\n", prec, len, k);
                flint_abort();
            }
        }

        _acb_vec_clear(r1, len);
        _acb_vec_clear(r2, len);
        acb_clear(h);
        acb_clear(h + 1);
    }

    /* the saddle-point series for large Re(s) */
    for (iter = 0; iter < 100 * 0.1 * flint_test_multiplier(); iter++)
    {
        fmpqi_t s;
        acb_ptr r1, r2;
        acb_struct h[2];
        slong len, prec, k;
        double sr, si;
        int ok;

        fmpqi_init(s);
        acb_init(h);
        acb_init(h + 1);

        len = 1 + n_randint(state, 4);
        prec = 10 + n_randint(state, 500);
        r1 = _acb_vec_init(len);
        r2 = _acb_vec_init(len);

        /* Re(s) from 2 prec to 200 prec, |Im(s)| up to 2 Re(s) */
        fmpz_set_ui(fmpqi_denref(s), 1 + n_randint(state, 20));
        fmpz_set_ui(fmpzi_realref(fmpqi_numref(s)), (2 + n_randint(state, 200)) * prec);
        fmpz_mul(fmpzi_realref(fmpqi_numref(s)), fmpzi_realref(fmpqi_numref(s)), fmpqi_denref(s));
        fmpz_add_ui(fmpzi_realref(fmpqi_numref(s)), fmpzi_realref(fmpqi_numref(s)), n_randint(state, 1000));
        fmpz_randm(fmpzi_imagref(fmpqi_numref(s)), state, fmpzi_realref(fmpqi_numref(s)));
        if (n_randint(state, 8) == 0)
            fmpz_mul_2exp(fmpzi_imagref(fmpqi_numref(s)), fmpzi_imagref(fmpqi_numref(s)), 1);
        else
            fmpz_tdiv_q_2exp(fmpzi_imagref(fmpqi_numref(s)), fmpzi_imagref(fmpqi_numref(s)), n_randint(state, 12));
        if (n_randint(state, 2))
            fmpz_neg(fmpzi_imagref(fmpqi_numref(s)), fmpzi_imagref(fmpqi_numref(s)));
        if (n_randint(state, 4) == 0)
        {
            /* (the reflection formula) */
            fmpz_neg(fmpzi_realref(fmpqi_numref(s)), fmpzi_realref(fmpqi_numref(s)));
            fmpz_add(fmpzi_realref(fmpqi_numref(s)), fmpzi_realref(fmpqi_numref(s)), fmpqi_denref(s));
        }
        fmpqi_canonicalise(s);

        ok = _acb_hypgeom_gamma_fmpqi_saddle_jet(r1, s, len, prec);

        arb_set_fmpz(acb_realref(h), fmpzi_realref(fmpqi_numref(s)));
        arb_set_fmpz(acb_imagref(h), fmpzi_imagref(fmpqi_numref(s)));
        acb_div_fmpz(h, h, fmpqi_denref(s), prec + 100);
        acb_one(h + 1);
        _acb_poly_gamma_series(r2, h, 2, len, prec + 30);

        sr = fmpz_get_d(fmpzi_realref(fmpqi_numref(s))) / fmpz_get_d(fmpqi_denref(s));
        si = fmpz_get_d(fmpzi_imagref(fmpqi_numref(s))) / fmpz_get_d(fmpqi_denref(s));

        if (ok)
        {
            for (k = 0; k < len; k++)
            {
                if (!acb_overlaps(r1 + k, r2 + k) ||
                    acb_rel_accuracy_bits(r1 + k) < prec - 10)
                {
                    flint_printf("FAIL: saddle\n\n");
                    flint_printf("prec = %wd, len = %wd, k = %wd\n\n", prec, len, k);
                    flint_printf("s = "); fmpqi_print(s); flint_printf("\n\n");
                    flint_printf("r1 = "); acb_printd(r1 + k, 30); flint_printf("\n\n");
                    flint_printf("r2 = "); acb_printd(r2 + k, 30); flint_printf("\n\n");
                    flint_abort();
                }
            }
        }
        else if (fabs(sr) >= 100.0 * (prec + 20) && fabs(si) <= fabs(sr) / 16
            && !(fmpz_is_zero(fmpzi_imagref(fmpqi_numref(s))) && fmpz_is_one(fmpqi_denref(s))
                && fmpz_sgn(fmpzi_realref(fmpqi_numref(s))) <= 0))
        {
            flint_printf("FAIL: saddle not computed\n\n");
            flint_printf("prec = %wd, len = %wd\n\n", prec, len);
            flint_printf("s = "); fmpqi_print(s); flint_printf("\n\n");
            flint_abort();
        }

        _acb_vec_clear(r1, len);
        _acb_vec_clear(r2, len);
        fmpqi_clear(s);
        acb_clear(h);
        acb_clear(h + 1);
    }

    /* log Gamma of exact input at high precision: the branch against the
       generic code at low precision */
    for (iter = 0; iter < 3 * 0.1 * flint_test_multiplier(); iter++)
    {
        acb_t x, r1, r2;
        slong prec;

        acb_init(x);
        acb_init(r1);
        acb_init(r2);

        prec = 6000 + n_randint(state, 4000);
        arb_set_si(acb_realref(x), (slong) n_randint(state, 2000) - 1000);
        arb_set_si(acb_imagref(x), (slong) n_randint(state, 2000) - 1000);
        acb_mul_2exp_si(x, x, -(slong) n_randint(state, 8));
        if (arb_is_zero(acb_imagref(x)))
            arb_one(acb_imagref(x));

        acb_hypgeom_lgamma(r1, x, prec);
        acb_hypgeom_lgamma(r2, x, 2000);

        if (!acb_overlaps(r1, r2) || acb_rel_accuracy_bits(r1) < prec - 20)
        {
            flint_printf("FAIL: lgamma\n\n");
            flint_printf("prec = %wd\n\n", prec);
            flint_printf("x = "); acb_printd(x, 30); flint_printf("\n\n");
            flint_printf("r1 = "); acb_printd(r1, 30); flint_printf("\n\n");
            flint_printf("r2 = "); acb_printd(r2, 30); flint_printf("\n\n");
            flint_abort();
        }

        acb_clear(x);
        acb_clear(r1);
        acb_clear(r2);
    }

    TEST_FUNCTION_END(state);
}
