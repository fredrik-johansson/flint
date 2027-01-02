/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpzi.h"
#include "acb.h"
#include "acb_hypgeom.h"

/* Bessel functions of an exact rational (Gaussian rational) order, by a
   context for it: the order enters the series with small-integer
   parameters, at every precision */

#define BESSEL_FMPQI(name, ctxfn) \
void \
name(acb_t res, const fmpqi_t nu, const acb_t z, slong prec) \
{ \
    acb_hypgeom_bessel_ctx_t ctx; \
    acb_hypgeom_bessel_ctx_init_fmpqi(ctx, nu); \
    ctxfn(res, ctx, z, prec); \
    acb_hypgeom_bessel_ctx_clear(ctx); \
}

BESSEL_FMPQI(acb_hypgeom_bessel_j_fmpqi, acb_hypgeom_bessel_j_ctx)
BESSEL_FMPQI(acb_hypgeom_bessel_y_fmpqi, acb_hypgeom_bessel_y_ctx)
BESSEL_FMPQI(acb_hypgeom_bessel_i_fmpqi, acb_hypgeom_bessel_i_ctx)
BESSEL_FMPQI(acb_hypgeom_bessel_i_scaled_fmpqi, acb_hypgeom_bessel_i_scaled_ctx)
BESSEL_FMPQI(acb_hypgeom_bessel_k_fmpqi, acb_hypgeom_bessel_k_ctx)
BESSEL_FMPQI(acb_hypgeom_bessel_k_scaled_fmpqi, acb_hypgeom_bessel_k_scaled_ctx)
