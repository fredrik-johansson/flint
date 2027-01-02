/*
    Copyright (C) 2015 Fredrik Johansson
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Fable 5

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

static void
phase(acb_t res, const arb_t re, const arb_t im)
{
    if (arb_is_nonnegative(re) || arb_is_negative(im))
    {
        acb_one(res);
    }
    else if (arb_is_negative(re) && arb_is_nonnegative(im))
    {
        acb_set_si(res, -3);
    }
    else
    {
        arb_zero(acb_imagref(res));
        /* -1 +/- 2 */
        arf_set_si(arb_midref(acb_realref(res)), -1);
        mag_one(arb_radref(acb_realref(res)));
        mag_mul_2exp_si(arb_radref(acb_realref(res)), arb_radref(acb_realref(res)), 1);
    }
}

/* Y at a real noninteger order nu >= -1/2 where J_nu is negligible
   against J_-nu in Y = (J_nu cos(pi nu) - J_-nu) / sin(pi nu) (large
   orders below the turning point): J_nu by the bound |J_nu(z)| <=
   |z/2|^nu e^|Im z| / Gamma(nu + 1) (DLMF 10.14.4), which spares its
   series, whose terms cancel by about 2.9 |z|^2 / (4 nu) bits (Y_nu(z),
   nu ~ 2^60, z ~ 2^40 at 2 10^5 bits: 12 s for the two series).
   Returns 0 if that does not apply. */
static int
y_by_jneg(acb_t res, const acb_t nu, const acb_t z, slong prec, acb_hypgeom_bessel_ctx_struct * ctx)
{
    acb_t u, t, c;
    arb_t e;
    mag_t bj, ul;
    slong wl;
    int ok = 0;

    if (!acb_is_real(nu) || !acb_is_finite(nu) || !acb_is_finite(z)
        || acb_contains_zero(z) || arf_cmp_si(arb_midref(acb_realref(nu)), 4) < 0)
        return 0;

    /* (only where J_nu is expected to be negligible: |J_nu / J_-nu| is
       about (e |z| / (2 nu))^(2 nu) e^(2|Im z|) for |z| << nu) */
    {
        double n = arf_get_d(arb_midref(acb_realref(nu)), ARF_RND_NEAR);
        double zr = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
        double zi = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
        double zn = hypot(zr, zi);

        if (!(zn < 0.5 * n && n < 1e300 && zn > 1e-300)
            || 2.0 * n * log2(2.718281828 * zn / (2.0 * n)) + 2.886 * fabs(zi) > -(double) prec - 30.0)
            return 0;
    }

    acb_init(u); acb_init(t); acb_init(c);
    arb_init(e);
    mag_init(bj); mag_init(ul);

    /* (the bound to a few bits: the guard bits of the exponent
       nu log |z/2|) */
    wl = 64 + _acb_hypgeom_large_order_extra_bits(nu, z);
    acb_mul_2exp_si(t, z, -1);
    acb_pow(t, t, nu, wl);
    if (!_acb_hypgeom_bessel_ctx_rgamma1(c, ctx, nu, wl))
    {
        acb_add_ui(c, nu, 1, wl);
        acb_rgamma(c, c, wl);
    }
    acb_mul(t, t, c, wl);
    arb_abs(e, acb_imagref(z));
    arb_exp(e, e, wl);
    acb_mul_arb(t, t, e, wl);
    acb_cos_pi(c, nu, wl);
    acb_mul(t, t, c, wl);
    acb_get_mag(bj, t);

    if (mag_is_finite(bj))
    {
        /* (-nu of the context where it has one: its rational kernels) */
        if (_acb_hypgeom_bessel_ctx_neg(ctx, nu) != NULL)
            _acb_hypgeom_bessel_j_nointegration_ctx(u, _acb_hypgeom_bessel_ctx_neg(ctx, nu), z, prec, ctx);
        else
        {
            acb_neg(u, nu);
            _acb_hypgeom_bessel_j_nointegration_ctx(u, u, z, prec, ctx);
        }
        acb_get_mag_lower(ul, u);
        mag_mul_2exp_si(ul, ul, -prec - 8);

        if (acb_is_finite(u) && mag_cmp(bj, ul) < 0)
        {
            acb_neg(u, u);
            acb_add_error_mag(u, bj);
            acb_sin_pi(t, nu, prec);
            acb_div(res, u, t, prec);
            ok = 1;
        }
    }

    acb_clear(u); acb_clear(t); acb_clear(c);
    arb_clear(e);
    mag_clear(bj); mag_clear(ul);
    return ok;
}

void
acb_hypgeom_bessel_jy_nointegration(acb_t res1, acb_t res2, const acb_t nu, const acb_t z, slong prec)
{
    _acb_hypgeom_bessel_jy_nointegration_ctx(res1, res2, nu, z, prec, NULL);
}

void
_acb_hypgeom_bessel_jy_nointegration_ctx(acb_t res1, acb_t res2, const acb_t nu, const acb_t z, slong prec,
    acb_hypgeom_bessel_ctx_struct * ctx)
{
    acb_t jnu, t, u, v;
    /* (without a context, one for the two series of J_nu and J_-nu at
       a noninteger order) */
    acb_hypgeom_bessel_ctx_t loc;
    acb_hypgeom_bessel_ctx_struct * cp = ctx;

    /* both j and y are zero at -inf and +inf when nu is finite */
    if (acb_is_finite(nu) && !acb_is_finite(z) &&
        acb_is_real(z) && !acb_contains_zero(z))
    {
        if (res1 != NULL) acb_zero(res1);
        acb_zero(res2);
        return;
    }

    if (res1 == NULL && !acb_contains_int(nu) && y_by_jneg(res2, nu, z, prec, ctx))
        return;

    /* Where the expansion of J converges, Re(z) > 0: J and Y from those
       of the Hankel functions, J = (H1 + H2) / 2, Y = (H1 - H2) / (2i),
       for real nu and z > 0 the real and imaginary parts of H1 (one
       expansion instead of the two of J_nu and J_-nu each, and without
       the cancellation in (J_nu cos(pi nu) - J_-nu) / sin(pi nu) for nu
       close to an integer) */
    if (acb_is_finite(nu) && arb_is_positive(acb_realref(z)))
    {
        mag_t zmag;
        int asymp;

        mag_init(zmag);
        acb_get_mag(zmag, z);
        asymp = (mag_cmp_2exp_si(zmag, 64) >= 0 || 2 * mag_get_d(zmag) >= prec)
                    && _acb_hypgeom_bessel_asymp_converges(nu, z, prec);
        mag_clear(zmag);

        if (asymp)
        {
            acb_init(t);
            acb_init(u);

            acb_hypgeom_bessel_h1_asymp(t, nu, z, prec);

            if (acb_is_real(nu) && acb_is_real(z))
            {
                if (res1 != NULL)
                    acb_set_arb(res1, acb_realref(t));
                acb_set_arb(res2, acb_imagref(t));
            }
            else
            {
                acb_hypgeom_bessel_h2_asymp(u, nu, z, prec);
                if (res1 != NULL)
                {
                    acb_add(res1, t, u, prec);
                    acb_mul_2exp_si(res1, res1, -1);
                }
                acb_sub(res2, t, u, prec);
                acb_div_onei(res2, res2);
                acb_mul_2exp_si(res2, res2, -1);
            }

            acb_clear(t);
            acb_clear(u);
            return;
        }
    }

    acb_init(jnu);
    acb_init(t);
    acb_init(u);
    acb_init(v);

    if (cp == NULL && !acb_is_int(nu))
    {
        acb_hypgeom_bessel_ctx_init(loc, nu);
        cp = loc;
    }

    /* (Y alone at an integer order by the limit formula, which does not
       take J: J_10(13.75) took a third of the 12 us of Y_10(13.75) at 53
       bits) */
    if (res1 == NULL && acb_is_int(nu)
        && _acb_hypgeom_bessel_yk_int_limit(res2, ACB_HYPGEOM_KIND_BESSEL_Y, 0, nu, z, prec))
    {
        if (acb_is_real(nu) && acb_is_real(z) && arb_is_positive(acb_realref(z)))
            arb_zero(acb_imagref(res2));
        goto cleanup;
    }

    _acb_hypgeom_bessel_j_nointegration_ctx(jnu, nu, z, prec, cp);

    if (acb_is_int(nu))
    {
        int is_real = acb_is_real(nu) && acb_is_real(z)
            && arb_is_positive(acb_realref(z));

        /* (the limit formula directly: see bessel_int_order.c; tried
           above if J is not wanted) */
        if (res1 != NULL && _acb_hypgeom_bessel_yk_int_limit(res2, ACB_HYPGEOM_KIND_BESSEL_Y, 0, nu, z, prec))
        {
            if (is_real)
                arb_zero(acb_imagref(res2));
            goto int_done;
        }

        acb_mul_onei(t, z);
        acb_hypgeom_bessel_k_nointegration(t, nu, t, prec);
        /* i^nu = exp(pi i nu / 2), with the exact reduction of nu */
        acb_mul_2exp_si(u, nu, -1);
        acb_exp_pi_i(u, u, prec);
        acb_mul(t, t, u, prec);
        acb_const_pi(u, prec);
        acb_div(t, t, u, prec);
        acb_mul_2exp_si(t, t, 1);
        acb_neg(t, t);

        phase(v, acb_realref(z), acb_imagref(z));
        acb_mul(u, jnu, v, prec);
        acb_mul_onei(u, u);

        acb_sub(res2, t, u, prec);

        if (is_real)
            arb_zero(acb_imagref(res2));
int_done:
        ;
    }
    else
    {
        acb_sin_cos_pi(t, u, nu, prec);
        acb_mul(v, jnu, u, prec);
        if (_acb_hypgeom_bessel_ctx_neg(cp, nu) != NULL)
            _acb_hypgeom_bessel_j_nointegration_ctx(u, _acb_hypgeom_bessel_ctx_neg(cp, nu), z, prec, cp);
        else
        {
            acb_neg(u, nu);
            _acb_hypgeom_bessel_j_nointegration_ctx(u, u, z, prec, cp);
        }
        acb_sub(v, v, u, prec);
        acb_div(res2, v, t, prec);
    }

    if (res1 != NULL)
        acb_set(res1, jnu);

cleanup:
    if (cp == loc)
        acb_hypgeom_bessel_ctx_clear(loc);
    acb_clear(jnu);
    acb_clear(t);
    acb_clear(u);
    acb_clear(v);
}

void
acb_hypgeom_bessel_y_nointegration(acb_t res, const acb_t nu, const acb_t z, slong prec)
{
    _acb_hypgeom_bessel_jy_nointegration_ctx(NULL, res, nu, z, prec, NULL);
}
