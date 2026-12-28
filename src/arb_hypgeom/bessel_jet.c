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
    Real versions of the jets and power series of the Bessel functions
    in the order and the argument, and of the jets of the incomplete gamma
    functions: by the complex ones, for a positive argument (z(0) > 0),
    where the functions are real for a real order (parameter), so that
    the real parts of the complex balls enclose them; otherwise the result
    is indeterminate.
*/

#include "arb_poly.h"
#include "acb_poly.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"

static void
set_arb_vec(acb_ptr res, arb_srcptr x, slong len)
{
    slong k;
    for (k = 0; k < len; k++)
        acb_set_arb(res + k, x + k);
}

static void
real_parts(arb_ptr res, acb_srcptr r, slong len)
{
    slong k;
    for (k = 0; k < len; k++)
        arb_set(res + k, acb_realref(r + k));
}

static void
bessel_jet(arb_ptr res, int kind, const arb_t nu, const arb_t z, slong nu_len, slong z_len, slong prec)
{
    acb_ptr r;
    acb_t a, b;
    slong n = nu_len * z_len;

    if (nu_len <= 0 || z_len <= 0)
        return;
    if (!arb_is_positive(z))
    {
        _arb_vec_indeterminate(res, n);
        return;
    }

    r = _acb_vec_init(n);
    acb_init(a);
    acb_init(b);
    acb_set_arb(a, nu);
    acb_set_arb(b, z);
    if (kind == 0)
        acb_hypgeom_bessel_j_jet(r, a, b, nu_len, z_len, prec);
    else if (kind == 1)
        acb_hypgeom_bessel_y_jet(r, a, b, nu_len, z_len, prec);
    else if (kind == 2)
        acb_hypgeom_bessel_i_jet(r, a, b, nu_len, z_len, prec);
    else if (kind == 3)
        acb_hypgeom_bessel_k_jet(r, a, b, nu_len, z_len, prec);
    else if (kind == 4)
        acb_hypgeom_bessel_i_scaled_jet(r, a, b, nu_len, z_len, prec);
    else
        acb_hypgeom_bessel_k_scaled_jet(r, a, b, nu_len, z_len, prec);
    real_parts(res, r, n);
    _acb_vec_clear(r, n);
    acb_clear(a);
    acb_clear(b);
}

void
arb_hypgeom_bessel_j_jet(arb_ptr res, const arb_t nu, const arb_t z, slong nu_len, slong z_len, slong prec)
{
    bessel_jet(res, 0, nu, z, nu_len, z_len, prec);
}

void
arb_hypgeom_bessel_y_jet(arb_ptr res, const arb_t nu, const arb_t z, slong nu_len, slong z_len, slong prec)
{
    bessel_jet(res, 1, nu, z, nu_len, z_len, prec);
}

void
arb_hypgeom_bessel_i_jet(arb_ptr res, const arb_t nu, const arb_t z, slong nu_len, slong z_len, slong prec)
{
    bessel_jet(res, 2, nu, z, nu_len, z_len, prec);
}

void
arb_hypgeom_bessel_k_jet(arb_ptr res, const arb_t nu, const arb_t z, slong nu_len, slong z_len, slong prec)
{
    bessel_jet(res, 3, nu, z, nu_len, z_len, prec);
}

void
arb_hypgeom_bessel_i_scaled_jet(arb_ptr res, const arb_t nu, const arb_t z, slong nu_len, slong z_len, slong prec)
{
    bessel_jet(res, 4, nu, z, nu_len, z_len, prec);
}

void
arb_hypgeom_bessel_k_scaled_jet(arb_ptr res, const arb_t nu, const arb_t z, slong nu_len, slong z_len, slong prec)
{
    bessel_jet(res, 5, nu, z, nu_len, z_len, prec);
}

/* F(nu(x), z(x)) mod x^len for real power series nu, z with z(0) > 0 */
static void
bessel_series2(arb_ptr res, int kind, arb_srcptr nu, slong nulen,
    arb_srcptr z, slong zlen, slong len, slong prec)
{
    acb_ptr r, a, b;

    if (len <= 0)
        return;
    if (zlen <= 0 || !arb_is_positive(z) || nulen <= 0)
    {
        _arb_vec_indeterminate(res, len);
        return;
    }

    r = _acb_vec_init(len);
    a = _acb_vec_init(nulen);
    b = _acb_vec_init(zlen);
    set_arb_vec(a, nu, nulen);
    set_arb_vec(b, z, zlen);
    if (kind == 0)
        _acb_hypgeom_bessel_j_series2(r, a, nulen, b, zlen, len, prec);
    else if (kind == 1)
        _acb_hypgeom_bessel_y_series2(r, a, nulen, b, zlen, len, prec);
    else if (kind == 2)
        _acb_hypgeom_bessel_i_series2(r, a, nulen, b, zlen, len, prec);
    else
        _acb_hypgeom_bessel_k_series2(r, a, nulen, b, zlen, len, prec);
    real_parts(res, r, len);
    _acb_vec_clear(r, len);
    _acb_vec_clear(a, nulen);
    _acb_vec_clear(b, zlen);
}

static void
bessel_series2_poly(arb_poly_t res, int kind, const arb_poly_t nu, const arb_poly_t z, slong len, slong prec)
{
    arb_t zero;

    if (len <= 0)
    {
        arb_poly_zero(res);
        return;
    }

    arb_init(zero);
    arb_poly_fit_length(res, len);
    bessel_series2(res->coeffs, kind,
        nu->length ? nu->coeffs : zero, FLINT_MAX(nu->length, 1),
        z->length ? z->coeffs : zero, FLINT_MAX(z->length, 1), len, prec);
    _arb_poly_set_length(res, len);
    _arb_poly_normalise(res);
    arb_clear(zero);
}

#define DEF_SERIES(name, KIND) \
void \
_arb_hypgeom_bessel_ ## name ## _series2(arb_ptr res, arb_srcptr nu, slong nulen, \
    arb_srcptr z, slong zlen, slong len, slong prec) \
{ \
    bessel_series2(res, KIND, nu, nulen, z, zlen, len, prec); \
} \
\
void \
arb_hypgeom_bessel_ ## name ## _series2(arb_poly_t res, const arb_poly_t nu, \
    const arb_poly_t z, slong len, slong prec) \
{ \
    bessel_series2_poly(res, KIND, nu, z, len, prec); \
}

#define DEF_SERIES_Z(name, KIND) \
void \
_arb_hypgeom_bessel_ ## name ## _series(arb_ptr res, const arb_t nu, \
    arb_srcptr z, slong zlen, slong len, slong prec) \
{ \
    bessel_series2(res, KIND, nu, 1, z, zlen, len, prec); \
} \
\
void \
arb_hypgeom_bessel_ ## name ## _series(arb_poly_t res, const arb_t nu, \
    const arb_poly_t z, slong len, slong prec) \
{ \
    arb_poly_t n; \
    arb_poly_init(n); \
    arb_poly_set_arb(n, nu); \
    bessel_series2_poly(res, KIND, n, z, len, prec); \
    arb_poly_clear(n); \
}

DEF_SERIES(j, 0)
DEF_SERIES(y, 1)
DEF_SERIES(i, 2)
DEF_SERIES(k, 3)

DEF_SERIES_Z(y, 1)
DEF_SERIES_Z(i, 2)
DEF_SERIES_Z(k, 3)

static void
gamma_jet(arb_ptr res, int upper, const arb_t s, const arb_t z,
    slong s_len, slong z_len, int regularized, slong prec)
{
    acb_ptr r;
    acb_t a, b;
    slong n = s_len * z_len;

    if (s_len <= 0 || z_len <= 0)
        return;
    if (!arb_is_positive(z))
    {
        _arb_vec_indeterminate(res, n);
        return;
    }

    r = _acb_vec_init(n);
    acb_init(a);
    acb_init(b);
    acb_set_arb(a, s);
    acb_set_arb(b, z);
    if (upper)
        acb_hypgeom_gamma_upper_jet(r, a, b, s_len, z_len, regularized, prec);
    else
        acb_hypgeom_gamma_lower_jet(r, a, b, s_len, z_len, regularized, prec);
    real_parts(res, r, n);
    _acb_vec_clear(r, n);
    acb_clear(a);
    acb_clear(b);
}

void
arb_hypgeom_gamma_upper_jet(arb_ptr res, const arb_t s, const arb_t z,
    slong s_len, slong z_len, int regularized, slong prec)
{
    gamma_jet(res, 1, s, z, s_len, z_len, regularized, prec);
}

void
arb_hypgeom_gamma_lower_jet(arb_ptr res, const arb_t s, const arb_t z,
    slong s_len, slong z_len, int regularized, slong prec)
{
    gamma_jet(res, 0, s, z, s_len, z_len, regularized, prec);
}
