/*
    Copyright (C) 2015 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "acb_poly.h"
#include "acb_hypgeom.h"

void
acb_hypgeom_pfq_series_sum_forward(acb_poly_t s, acb_poly_t t,
    const acb_poly_struct * a, slong p,
    const acb_poly_struct * b, slong q,
    const acb_poly_t z, int regularized,
    slong n, slong len, slong prec)
{
    acb_poly_t u, v, r;
    acb_poly_t tmp;
    slong k, i;

    acb_poly_init(r);
    acb_poly_init(u);
    acb_poly_init(v);
    acb_poly_init(tmp);

    if (!regularized)
    {
        acb_poly_zero(s);
        acb_poly_one(t);

        for (k = 0; k < n && acb_poly_length(t) != 0; k++)
        {
            acb_poly_add(s, s, t, prec);

            /* The ratio of the terms, z prod (a_i + k) / prod (b_j + k),
               first, then its product with the term: where the rotations
               of the factors cancel in the ratio (complex z ~ 0.81 s and
               b = s + 1 + e), the boxes of the term are not inflated by
               each of them in turn (by about (|cos t| + |sin t|) for a
               rotation by t): sum_k z^k / (s + 1 + e)_k at s ~ 2^20 (11 +
               3i) / 8 lost 0.6 bits a term, all of them in 700 terms. */
            if (p > 0)
            {
                acb_poly_add_si(u, a, k, prec);

                for (i = 1; i < p; i++)
                {
                    acb_poly_add_si(v, a + i, k, prec);
                    acb_poly_mullow(u, u, v, len, prec);
                }
            }
            else
                acb_poly_one(u);

            if (q > 0)
            {
                acb_poly_add_si(r, b, k, prec);

                for (i = 1; i < q; i++)
                {
                    acb_poly_add_si(v, b + i, k, prec);
                    acb_poly_mullow(r, r, v, len, prec);
                }

                acb_poly_div_series(u, u, r, len, prec);
            }

            acb_poly_mullow(u, u, z, len, prec);
            acb_poly_mullow(t, t, u, len, prec);
        }
    }
    else
    {
        acb_poly_zero(s);

        if (q == 0)
            acb_poly_one(t);

        for (i = 0; i < q; i++)
        {
            if (i == 0)
            {
                acb_poly_rgamma_series(t, b + i, len, prec);
            }
            else
            {
                acb_poly_rgamma_series(u, b + i, len, prec);
                acb_poly_mullow(tmp, t, u, len, prec);
                acb_poly_swap(tmp, t);
            }
        }

        for (k = 0; k < n; k++)
        {
            acb_poly_add(s, s, t, prec);

            /* (the ratio of the terms first, as above) */
            if (p > 0)
            {
                acb_poly_add_si(r, a, k, prec);

                for (i = 1; i < p; i++)
                {
                    acb_poly_add_si(v, a + i, k, prec);
                    acb_poly_mullow(tmp, r, v, len, prec);
                    acb_poly_swap(tmp, r);
                }
            }
            else
                acb_poly_one(r);

            if (q > 0)
            {
                acb_poly_add_si(u, b, k, prec);

                for (i = 1; i < q; i++)
                {
                    acb_poly_add_si(v, b + i, k, prec);
                    acb_poly_mullow(tmp, u, v, len, prec);
                    acb_poly_swap(tmp, u);
                }

                if (acb_poly_length(u) > 0 && !acb_contains_zero(u->coeffs))
                {
                    acb_poly_div_series(tmp, r, u, len, prec);
                    acb_poly_mullow(r, tmp, z, len, prec);
                    acb_poly_mullow(tmp, t, r, len, prec);
                    acb_poly_swap(tmp, t);
                }
                else
                {
                    /* compute term from scratch */
                    acb_poly_one(t);

                    for (i = 0; i < p; i++)
                    {
                        acb_poly_rising_ui_series(v, a + i, k + 1, len, prec);
                        acb_poly_mullow(t, t, v, len, prec);
                    }

                    for (i = 0; i < q; i++)
                    {
                        acb_poly_add_si(v, b + i, k + 1, prec);
                        acb_poly_rgamma_series(v, v, len, prec);
                        acb_poly_mullow(t, t, v, len, prec);
                    }

                    acb_poly_pow_ui_trunc_binexp(v, z, k + 1, len, prec);
                    acb_poly_mullow(t, t, v, len, prec);
                }
            }
            else
            {
                acb_poly_mullow(tmp, r, z, len, prec);
                acb_poly_mullow(r, t, tmp, len, prec);
                acb_poly_swap(r, t);
            }
        }
    }

    acb_poly_clear(r);
    acb_poly_clear(u);
    acb_poly_clear(v);
    acb_poly_clear(tmp);
}
