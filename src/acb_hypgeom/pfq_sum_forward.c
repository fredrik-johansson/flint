/*
    Copyright (C) 2014 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "acb.h"
#include "acb_hypgeom.h"

void
acb_hypgeom_pfq_sum_forward(acb_t s, acb_t t,
    acb_srcptr a, slong p, acb_srcptr b, slong q, const acb_t z, slong n, slong prec)
{
    acb_t u, v, w;
    slong k, i;
    int real;

    acb_init(u);
    acb_init(v);
    acb_init(w);

    acb_zero(s);
    acb_one(t);

    real = acb_is_real(z) && _acb_vec_is_real(a, p) && _acb_vec_is_real(b, q);

    for (k = 0; k < n && !acb_is_zero(t); k++)
    {
        acb_add(s, s, t, prec);

        if (real)
        {
            /* (real data: the term times the numerator factors, divided
               by the denominator, then times z, which keeps the terms of
               a polynomial with exact dyadic data exact wherever the
               quotients are: P_2^(1/2, 1/4)(3/4) = 0.84228515625 by 2F1
               and the double wrapper with correct rounding) */
            for (i = 0; i < p; i++)
            {
                acb_add_ui(u, a + i, k, prec);
                acb_mul(t, t, u, prec);
            }

            if (q > 0)
            {
                acb_add_ui(v, b, k, prec);

                for (i = 1; i < q; i++)
                {
                    acb_add_ui(w, b + i, k, prec);
                    acb_mul(v, v, w, prec);
                }

                acb_div(t, t, v, prec);
            }

            acb_mul(t, t, z, prec);
            continue;
        }

        /* (the ratio of the terms first, then its product with the term:
           where the rotations of z and of the parameters cancel in it,
           the box of the term is not inflated by each of them in turn;
           see acb_hypgeom_pfq_series_sum_forward) */
        if (p > 0)
        {
            acb_add_ui(u, a, k, prec);

            for (i = 1; i < p; i++)
            {
                acb_add_ui(v, a + i, k, prec);
                acb_mul(u, u, v, prec);
            }

            acb_mul(u, u, z, prec);
        }
        else
            acb_set(u, z);

        if (q > 0)
        {
            acb_add_ui(v, b, k, prec);

            for (i = 1; i < q; i++)
            {
                acb_add_ui(w, b + i, k, prec);
                acb_mul(v, v, w, prec);
            }

            acb_div(u, u, v, prec);
        }

        acb_mul(t, t, u, prec);
    }

    acb_clear(u);
    acb_clear(v);
    acb_clear(w);
}
