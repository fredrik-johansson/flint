/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Jets of the Hankel functions in the order and the argument, in the
    Cartesian form of acb_hypgeom_bessel_j_jet.  Where H is recessive the
    sum J +- i Y cancels (by about 2.885 |Im z| bits), so there the jets
    come from K:

        H1(nu, z) = (2 / (pi i)) e^(-pi i nu / 2) K(nu, -iz),  -pi/2 < arg z <= pi,
        H2(nu, z) = -(2 / (pi i)) e^(pi i nu / 2) K(nu, iz),   -pi < arg z <= pi/2,

    with d/dz = -+i d/dw and the factor e^(-+pi i nu / 2) as a series in
    the order; elsewhere (H dominant) from the jets of J and Y.
*/

#include "acb.h"
#include "acb_poly.h"
#include "acb_hypgeom.h"

static void
hankel_jet(acb_ptr res, int which, const acb_t nu, const acb_t z,
    slong nu_len, slong z_len, slong prec)
{
    slong n = nu_len * z_len, j, k;
    int by_k;

    if (nu_len <= 0 || z_len <= 0)
        return;

    /* by K where -pi/2 < arg z <= pi (H1), -pi < arg z <= pi/2 (H2), with
       the cut of K avoided for balls: z off the half-line on which -iz
       (iz) is negative */
    if (which == 1)
        by_k = arb_is_positive(acb_realref(z)) || arb_is_positive(acb_imagref(z))
            || (arb_is_zero(acb_imagref(z)) && arb_is_negative(acb_realref(z)));
    else
        by_k = arb_is_positive(acb_realref(z)) || arb_is_negative(acb_imagref(z));

    if (by_k)
    {
        acb_ptr f, col, t;
        acb_t w, c, u;

        f = _acb_vec_init(nu_len);
        col = _acb_vec_init(nu_len);
        t = _acb_vec_init(nu_len);
        acb_init(w);
        acb_init(c);
        acb_init(u);

        if (which == 1)
            acb_div_onei(w, z);
        else
            acb_mul_onei(w, z);

        acb_hypgeom_bessel_k_jet(res, nu, w, nu_len, z_len, prec);

        /* d/dz = -i d/dw (H1), +i d/dw (H2): the column k times (-+i)^k */
        for (k = 1; k < z_len; k++)
        {
            for (j = 0; j < nu_len; j++)
            {
                acb_ptr r = res + j * z_len + k;

                switch ((which == 1) ? ((4 - (k % 4)) % 4) : (k % 4))
                {
                    case 1: acb_mul_onei(r, r); break;
                    case 2: acb_neg(r, r); break;
                    case 3: acb_div_onei(r, r); break;
                    default: break;
                }
            }
        }

        /* the factor -+(2i/pi) e^(-+pi i (nu + e)/2) as a series in e:
           c e^(-+pi i nu/2) sum (-+pi i/2)^m e^m / m! */
        acb_const_pi(u, prec);
        acb_mul_2exp_si(u, u, -1);
        acb_mul_onei(u, u);
        if (which == 1)
            acb_neg(u, u);                 /* -+pi i / 2 */
        /* (by exp(pi i x), x = -+nu/2, reduced without the loss of
           log2 |nu| bits of pi nu at the precision) */
        acb_mul_2exp_si(c, nu, -1);
        if (which == 1)
            acb_neg(c, c);
        acb_exp_pi_i(c, c, prec);
        acb_const_pi(w, prec);
        acb_div(c, c, w, prec);
        acb_mul_2exp_si(c, c, 1);
        if (which == 1)
            acb_div_onei(c, c);            /* 2 / (pi i) */
        else
            acb_mul_onei(c, c);            /* 2i / pi */
        acb_set(f + 0, c);
        for (j = 1; j < nu_len; j++)
        {
            acb_mul(f + j, f + j - 1, u, prec);
            acb_div_ui(f + j, f + j, j, prec);
        }

        for (k = 0; k < z_len; k++)
        {
            for (j = 0; j < nu_len; j++)
                acb_set(col + j, res + j * z_len + k);
            _acb_poly_mullow(t, col, nu_len, f, nu_len, nu_len, prec);
            for (j = 0; j < nu_len; j++)
                acb_swap(res + j * z_len + k, t + j);
        }

        _acb_vec_clear(f, nu_len);
        _acb_vec_clear(col, nu_len);
        _acb_vec_clear(t, nu_len);
        acb_clear(w);
        acb_clear(c);
        acb_clear(u);
    }
    else
    {
        acb_ptr y = _acb_vec_init(n);

        acb_hypgeom_bessel_j_jet(res, nu, z, nu_len, z_len, prec);
        acb_hypgeom_bessel_y_jet(y, nu, z, nu_len, z_len, prec);
        for (j = 0; j < n; j++)
        {
            if (which == 1)
                acb_mul_onei(y + j, y + j);
            else
                acb_div_onei(y + j, y + j);
            acb_add(res + j, res + j, y + j, prec);
        }
        _acb_vec_clear(y, n);
    }
}

void
acb_hypgeom_bessel_h1_jet(acb_ptr res, const acb_t nu, const acb_t z, slong nu_len, slong z_len, slong prec)
{
    hankel_jet(res, 1, nu, z, nu_len, z_len, prec);
}

void
acb_hypgeom_bessel_h2_jet(acb_ptr res, const acb_t nu, const acb_t z, slong nu_len, slong z_len, slong prec)
{
    hankel_jet(res, 2, nu, z, nu_len, z_len, prec);
}
