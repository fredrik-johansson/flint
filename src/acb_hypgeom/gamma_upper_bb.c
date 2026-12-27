/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "acb.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/*
    Gamma(s, z) for exact s of few bits and exact z of many bits, by the
    bit-burst algorithm: Gamma(s, z_0) at a point z_0 of few bits close to
    z (by the methods for such points, which sum by binary splitting),
    then the Taylor steps of kummer_bb.c for G(z) = Gamma(s, z), which
    satisfies z G'' + (1 - s + z) G' = 0 (a = 0, b = 1 - s, c = -1), with
    G'(z) = -z^(s-1) e^(-z).  The lower function likewise from gamma(s, z_0)
    with G'(z) = +z^(s-1) e^(-z) (it solves the same equation).
*/

static int
gamma_bb(acb_t res, int upper, const acb_t s, const acb_t z, slong prec)
{
    acb_t z0, G, G1, t, a, b, c;
    slong wp, r;
    int ok = 0;

    if (!acb_is_exact(s) || !acb_is_exact(z))
        return 0;

    acb_init(z0);
    r = _acb_hypgeom_bb_start(z0, z, !(acb_is_int(s) && arb_is_positive(acb_realref(s))),
        hypot(arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR), arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR)));
    if (r == 0)
    {
        acb_clear(z0);
        return 0;
    }

    acb_init(G); acb_init(G1); acb_init(t);
    acb_init(a); acb_init(b); acb_init(c);
    wp = prec + 30;

    /* G(z_0), G'(z_0) = -+z_0^(s-1) e^(-z_0) */
    if (upper)
        acb_hypgeom_gamma_upper(G, s, z0, 0, wp);
    else
        acb_hypgeom_gamma_lower(G, s, z0, 0, wp);
    acb_sub_ui(t, s, 1, wp);
    acb_pow(G1, z0, t, wp);
    acb_neg(t, z0);
    acb_exp(t, t, wp);
    acb_mul(G1, G1, t, wp);
    if (upper)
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

int
_acb_hypgeom_gamma_upper_bb(acb_t res, const acb_t s, const acb_t z, slong prec)
{
    return gamma_bb(res, 1, s, z, prec);
}

int
_acb_hypgeom_gamma_lower_bb(acb_t res, const acb_t s, const acb_t z, slong prec)
{
    return gamma_bb(res, 0, s, z, prec);
}

/*
    The jets in s: s = s_0 + e as a series, by the same Taylor steps with
    b = 1 - s_0 - e (_acb_hypgeom_kummer_bb_jet), from the jets of
    Gamma(s, z_0) (acb_hypgeom_gamma_upper_jet) and
    G'(z_0) = -z_0^(s_0 - 1) e^(-z_0) exp(e log z_0).  Likewise the lower
    function, which solves the same equation (with the constants, a = 0),
    from gamma(s, z_0) and G'(z_0) = +z_0^(s_0 - 1) e^(-z_0) exp(e log z_0):
    directly, without the cancellation of Gamma(s) - Gamma(s, z) where z is
    below s.
*/
static int
gamma_bb_jet(acb_ptr res, int upper, const acb_t s, const acb_t z, slong len, slong prec)
{
    acb_t z0, t, L, c;
    acb_ptr G, G1, a, b;
    slong wp, r, k;
    int ok = 0;

    if (len < 1 || !acb_is_exact(s) || !acb_is_exact(z))
        return 0;

    acb_init(z0);
    r = _acb_hypgeom_bb_start(z0, z, 1,
        hypot(arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR), arf_get_d(arb_midref(acb_imagref(s)), ARF_RND_NEAR)));
    if (r == 0)
    {
        acb_clear(z0);
        return 0;
    }

    acb_init(t); acb_init(L); acb_init(c);
    G = _acb_vec_init(len);
    G1 = _acb_vec_init(len);
    a = _acb_vec_init(2);
    b = _acb_vec_init(2);
    wp = prec + 2 * len + 30;

    if (upper)
        acb_hypgeom_gamma_upper_jet(G, s, z0, len, 1, 0, wp);
    else
        acb_hypgeom_gamma_lower_jet(G, s, z0, len, 1, 0, wp);

    /* G'(z_0) */
    acb_sub_ui(t, s, 1, wp);
    acb_pow(G1, z0, t, wp);
    acb_neg(t, z0);
    acb_exp(t, t, wp);
    acb_mul(G1, G1, t, wp);
    if (upper)
        acb_neg(G1, G1);
    acb_log(L, z0, wp);
    for (k = 1; k < len; k++)
    {
        acb_mul(G1 + k, G1 + k - 1, L, wp);
        acb_div_ui(G1 + k, G1 + k, k, wp);
    }

    /* a = 0, b = 1 - s - e, c = -1 */
    acb_sub_ui(b, s, 1, ARF_PREC_EXACT);
    acb_neg(b, b);
    acb_set_si(b + 1, -1);
    acb_set_si(c, -1);

    if (_acb_vec_is_finite(G, len) && _acb_vec_is_finite(G1, len)
        && _acb_hypgeom_kummer_bb_jet(G, G1, a, b, c, z0, r, z, len, wp))
    {
        if (acb_is_real(s) && acb_is_real(z) && arb_is_positive(acb_realref(z)))
            for (k = 0; k < len; k++)
                arb_zero(acb_imagref(G + k));

        ok = 1;
        for (k = 0; k < len && ok; k++)
        {
            ok = (acb_rel_accuracy_bits(G + k) >= prec - 10);
            acb_set_round(res + k, G + k, prec);
        }
    }

    acb_clear(z0); acb_clear(t); acb_clear(L); acb_clear(c);
    _acb_vec_clear(G, len);
    _acb_vec_clear(G1, len);
    _acb_vec_clear(a, 2);
    _acb_vec_clear(b, 2);
    return ok;
}

int
_acb_hypgeom_gamma_upper_bb_jet(acb_ptr res, const acb_t s, const acb_t z, slong len, slong prec)
{
    return gamma_bb_jet(res, 1, s, z, len, prec);
}

int
_acb_hypgeom_gamma_lower_bb_jet(acb_ptr res, const acb_t s, const acb_t z, slong len, slong prec)
{
    return gamma_bb_jet(res, 0, s, z, len, prec);
}
