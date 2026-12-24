/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/*
    Gamma(s, z) for exact s of few bits and exact z of many bits, by the
    bit-burst algorithm: Gamma(s, z_0) at a point z_0 of few bits close to
    z (by the methods for such points, which sum by binary splitting),
    then the Taylor steps of kummer_bb.c for G(z) = Gamma(s, z), which
    satisfies z G'' + (1 - s + z) G' = 0 (a = 0, b = 1 - s, c = -1), with
    G'(z) = -z^(s-1) e^(-z).
*/

int
_acb_hypgeom_gamma_upper_bb(acb_t res, const acb_t s, const acb_t z, slong prec)
{
    acb_t z0, G, G1, t, a, b, c;
    slong wp, r;
    int ok = 0;

    if (!acb_is_exact(s) || !acb_is_exact(z))
        return 0;

    acb_init(z0);
    r = _acb_hypgeom_bb_start(z0, z, !(acb_is_int(s) && arb_is_positive(acb_realref(s))));
    if (r == 0)
    {
        acb_clear(z0);
        return 0;
    }

    acb_init(G); acb_init(G1); acb_init(t);
    acb_init(a); acb_init(b); acb_init(c);
    wp = prec + 30;

    /* G(z_0), G'(z_0) = -z_0^(s-1) e^(-z_0) */
    acb_hypgeom_gamma_upper(G, s, z0, 0, wp);
    acb_sub_ui(t, s, 1, wp);
    acb_pow(G1, z0, t, wp);
    acb_neg(t, z0);
    acb_exp(t, t, wp);
    acb_mul(G1, G1, t, wp);
    acb_neg(G1, G1);

    acb_zero(a);
    acb_sub_ui(b, s, 1, ARF_PREC_EXACT);
    acb_neg(b, b);
    acb_set_si(c, -1);

    if (acb_is_finite(G) && acb_is_finite(G1)
        && _acb_hypgeom_kummer_bb(G, G1, a, b, c, z0, r, z, wp))
    {
        ok = (acb_rel_accuracy_bits(G) >= prec - 10);
        if (ok)
            acb_set_round(res, G, prec);
    }

    acb_clear(z0); acb_clear(G); acb_clear(G1); acb_clear(t);
    acb_clear(a); acb_clear(b); acb_clear(c);
    return ok;
}
