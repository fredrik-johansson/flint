/*
    Copyright (C) 2026 Joel Dahne
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "acb_poly.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"
#include "gr_poly.h"

void
_acb_hypgeom_bessel_j_series(acb_ptr res, acb_srcptr nu, slong nulen,
    acb_srcptr z, slong zlen, slong len, slong prec)
{
    if (len <= 0)
        return;

    if (nulen >= 2 && len >= 2)
    {
        /* a series in the order: the Cartesian jet */
        _acb_hypgeom_bessel_series(res, ACB_HYPGEOM_KIND_BESSEL_J, nu, nulen, z, zlen, len, prec);
    }
    else
    {
        /* a constant order: the generic code (which also handles z(0) = 0) */
        gr_ctx_t ctx;
        acb_t nu0;
        int status;

        acb_init(nu0);
        if (nulen > 0)
            acb_set(nu0, nu);
        gr_ctx_init_complex_acb(ctx, prec);
        status = _gr_poly_bessel_j_series(res, nu0, z, zlen, len, ctx);
        if (status != GR_SUCCESS)
            _acb_vec_indeterminate(res, len);
        acb_clear(nu0);
    }
}

void
acb_hypgeom_bessel_j_series(acb_poly_t res, const acb_poly_t nu,
    const acb_poly_t z, slong len, slong prec)
{
    if (len == 0)
    {
        acb_poly_zero(res);
        return;
    }

    if (nu->length < 2 && z->length < 2)
        len = 1;

    acb_poly_fit_length(res, len);
    _acb_hypgeom_bessel_j_series(res->coeffs, nu->coeffs, nu->length,
        z->coeffs, z->length, len, prec);
    _acb_poly_set_length(res, len);
    _acb_poly_normalise(res);
}
