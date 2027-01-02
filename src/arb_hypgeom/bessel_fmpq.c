/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpq.h"
#include "fmpzi.h"
#include "arb.h"
#include "acb.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"

/* Bessel functions of an exact rational order and a real argument, by the
   context of acb_hypgeom for the order (indeterminate where the value is
   not real, as for the functions with an arb order) */

#define BESSEL_FMPQ(name, ctxfn) \
void \
name(arb_t res, const fmpq_t nu, const arb_t z, slong prec) \
{ \
    acb_hypgeom_bessel_ctx_t ctx; \
    fmpqi_t q; \
    acb_t t; \
    fmpqi_init(q); \
    acb_init(t); \
    fmpz_set(fmpzi_realref(fmpqi_numref(q)), fmpq_numref(nu)); \
    fmpz_set(fmpqi_denref(q), fmpq_denref(nu)); \
    acb_hypgeom_bessel_ctx_init_fmpqi(ctx, q); \
    arb_set(acb_realref(t), z); \
    ctxfn(t, ctx, t, prec); \
    if (acb_is_finite(t) && acb_is_real(t)) \
        arb_swap(res, acb_realref(t)); \
    else \
        arb_indeterminate(res); \
    acb_hypgeom_bessel_ctx_clear(ctx); \
    acb_clear(t); \
    fmpqi_clear(q); \
}

BESSEL_FMPQ(arb_hypgeom_bessel_j_fmpq, acb_hypgeom_bessel_j_ctx)
BESSEL_FMPQ(arb_hypgeom_bessel_y_fmpq, acb_hypgeom_bessel_y_ctx)
BESSEL_FMPQ(arb_hypgeom_bessel_i_fmpq, acb_hypgeom_bessel_i_ctx)
BESSEL_FMPQ(arb_hypgeom_bessel_i_scaled_fmpq, acb_hypgeom_bessel_i_scaled_ctx)
BESSEL_FMPQ(arb_hypgeom_bessel_k_fmpq, acb_hypgeom_bessel_k_ctx)
BESSEL_FMPQ(arb_hypgeom_bessel_k_scaled_fmpq, acb_hypgeom_bessel_k_scaled_ctx)
