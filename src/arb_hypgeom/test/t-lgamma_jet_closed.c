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
#include "acb.h"
#include "arb_poly.h"
#include "arb_hypgeom.h"

/* [eps^j] log Gamma(x + eps) by an independent method: lgamma (j = 0),
   the complex digamma function (j = 1), Hurwitz zeta (j >= 2) */
static void
_coeff_ref_closed(arb_t res, const arb_t x, slong j, slong prec)
{
    if (j == 0)
    {
        arb_hypgeom_lgamma(res, x, prec);
    }
    else if (j == 1)
    {
        acb_t z;
        acb_init(z);
        acb_set_arb(z, x);
        mag_set_ui_2exp_si(arb_radref(acb_imagref(z)), 1, -prec - 30);
        acb_digamma(z, z, prec);
        arb_set(res, acb_realref(z));
        acb_clear(z);
    }
    else
    {
        acb_t s, z;
        acb_init(s);
        acb_init(z);
        acb_set_si(s, j);
        acb_set_arb(z, x);
        acb_hurwitz_zeta(z, s, z, prec);
        arb_div_ui(res, acb_realref(z), j, prec);
        if (j & 1)
            arb_neg(res, res);
        acb_clear(s);
        acb_clear(z);
    }
}

static void
_fail_closed(const char * what, const fmpq_t a, slong j0, slong len, slong k, slong prec, const arb_t r, const arb_t ref)
{
    flint_printf("FAIL: %s\n\n", what);
    flint_printf("a = "); fmpq_print(a);
    flint_printf(", j0 = %wd, len = %wd, k = %wd, prec = %wd\n\n", j0, len, k, prec);
    flint_printf("r = "); arb_printd(r, 30); flint_printf("\n\n");
    flint_printf("ref = "); arb_printd(ref, 30); flint_printf("\n\n");
    flint_abort();
}

/* the jets of log Gamma, the polygamma functions and the jets of Gamma at
   integers and half-integers (all orders) and quarter integers (orders
   up to 3), where they are given in closed form from the zeta values */
TEST_FUNCTION_START(arb_hypgeom_lgamma_jet_closed, state)
{
    slong iter;

    for (iter = 0; iter < 300 * 0.1 * flint_test_multiplier(); iter++)
    {
        fmpq_t a;
        arb_t x, ref, t;
        arb_ptr r, g, L;
        slong prec, j0, len, k, q, m;

        fmpq_init(a);
        arb_init(x); arb_init(ref); arb_init(t);

        q = (n_randint(state, 4) == 0) ? 4 : 1 + n_randint(state, 2);
        do {
            fmpq_set_si(a, (slong) n_randint(state, 120 * q + 1) - 60 * q, q);
        } while (fmpz_is_one(fmpq_denref(a)) && fmpz_sgn(fmpq_numref(a)) <= 0);
        q = fmpz_get_si(fmpq_denref(a));

        prec = 2 + n_randint(state, n_randint(state, 4) == 0 ? 5000 : 600);
        j0 = n_randint(state, 4);
        len = 1 + n_randint(state, (q == 4) ? 3 : 14);
        if (q == 4)
            j0 = FLINT_MIN(j0, 3 - len + 1);
        if (fmpq_sgn(a) < 0 && j0 == 0)
            j0 = 1;

        arb_set_fmpq(x, a, 64);

        r = _arb_vec_init(len);
        g = _arb_vec_init(len);
        L = _arb_vec_init(len);

        /* arb_hypgeom_lgamma_jet at exact x */
        arb_hypgeom_lgamma_jet(r, x, j0, len, prec);
        for (k = 0; k < len; k++)
        {
            _coeff_ref_closed(ref, x, j0 + k, prec + 30);
            if (!arb_overlaps(r + k, ref))
                _fail_closed("lgamma_jet", a, j0, len, k, prec, r + k, ref);
        }

        /* arb_hypgeom_lgamma_fmpq_jet */
        arb_hypgeom_lgamma_fmpq_jet(r, a, j0, len, prec);
        for (k = 0; k < len; k++)
        {
            _coeff_ref_closed(ref, x, j0 + k, prec + 30);
            if (!arb_overlaps(r + k, ref))
                _fail_closed("lgamma_fmpq_jet", a, j0, len, k, prec, r + k, ref);
        }

        /* the polygamma functions psi^(m) = (m+1)! [eps^(m+1)] */
        m = 1 + n_randint(state, (q == 4) ? 2 : 12);
        _coeff_ref_closed(ref, x, m + 1, prec + 30);
        arb_fac_ui(t, m + 1, prec + 30);
        arb_mul(ref, ref, t, prec + 30);
        arb_hypgeom_polygamma_fmpq_ui(r, m, a, prec);
        if (!arb_overlaps(r, ref))
            _fail_closed("polygamma_fmpq_ui", a, m, 1, 0, prec, r, ref);
        arb_hypgeom_polygamma_ui(r, m, x, prec);
        if (!arb_overlaps(r, ref))
            _fail_closed("polygamma_ui", a, m, 1, 0, prec, r, ref);

        /* the jet of Gamma, against Gamma(x) exp of the reference */
        if (len >= 2)
        {
            _arb_hypgeom_gamma_fmpq_jet(g, a, len, prec);
            arb_zero(L);
            for (k = 1; k < len; k++)
                _coeff_ref_closed(L + k, x, k, prec + 40);
            _arb_poly_exp_series(r, L, len, len, prec + 40);
            arb_gamma_fmpq(t, a, prec + 40);
            _arb_vec_scalar_mul(r, r, len, t, prec + 40);
            for (k = 0; k < len; k++)
                if (!arb_overlaps(g + k, r + k))
                    _fail_closed("_arb_hypgeom_gamma_fmpq_jet", a, 0, len, k, prec, g + k, r + k);
        }

        _arb_vec_clear(r, len);
        _arb_vec_clear(g, len);
        _arb_vec_clear(L, len);
        fmpq_clear(a);
        arb_clear(x); arb_clear(ref); arb_clear(t);
    }

    TEST_FUNCTION_END(state);
}
