/*
    Copyright (C) 2014-2015, 2021 Fredrik Johansson
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Fable 5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "acb.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"

/* A = sign i e^(sign pi i nu - 2z) (sign = +-1), with the modulus
   e^(-sign pi Im(nu) - 2 Re(z)) as one exponential: its factors can be
   huge and tiny (acb_exp gives up on arguments beyond 2^(2 prec), as for
   |Im nu| ~ 2^150 and |z| ~ 2^300 at 64 bits, while the product is tiny) */
static void
bessel_i_scaled_A(acb_t A, const acb_t nu, const acb_t z, int sign, slong prec)
{
    arb_t m, c, s;
    acb_t t;

    arb_init(m);
    arb_init(c);
    arb_init(s);
    acb_init(t);

    /* (the modulus to an absolute 2^-prec: the bits of the larger term
       added, and acb_exp at a precision at which it does not give up) */
    {
        slong e1 = arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(z)));
        slong e2 = arf_abs_bound_lt_2exp_si(arb_midref(acb_imagref(nu)));
        slong wp = prec + 8 + FLINT_MAX(0, FLINT_MIN(FLINT_MAX(e1, e2 + 2), ACB_HYPGEOM_EXTREME_MAGLIM(prec)));

        arb_const_pi(m, wp);
        arb_mul(m, m, acb_imagref(nu), wp);
        if (sign > 0)
            arb_neg(m, m);
        arb_submul_ui(m, acb_realref(z), 2, wp);
        arb_exp(m, m, _acb_hypgeom_exp_prec(m, prec));
    }

    /* e^(sign pi i Re(nu)) e^(-2 i Im(z)) */
    arb_set(acb_realref(t), acb_realref(nu));
    if (sign < 0)
        arb_neg(acb_realref(t), acb_realref(t));
    arb_zero(acb_imagref(t));
    acb_exp_pi_i(t, t, prec);
    arb_mul_2exp_si(s, acb_imagref(z), 1);
    arb_neg(s, s);
    arb_sin_cos(s, c, s, prec);
    arb_swap(acb_realref(A), c);
    arb_swap(acb_imagref(A), s);
    acb_mul(A, A, t, prec);
    acb_mul_arb(A, A, m, prec);
    if (sign > 0)
        acb_mul_onei(A, A);
    else
        acb_div_onei(A, A);

    arb_clear(m);
    arb_clear(c);
    arb_clear(s);
    acb_clear(t);
}

static void
acb_hypgeom_bessel_i_asymp_prefactors(acb_t A, acb_t B, acb_t C,
    const acb_t nu, const acb_t z, int scaled, slong prec)
{
    acb_t t, u;

    acb_init(t);
    acb_init(u);

    if (scaled)
    {
        /* C = (2 pi z)^(-1/2) */
        acb_const_pi(C, prec);
        acb_mul_2exp_si(C, C, 1);
        acb_mul(C, C, z, prec);
        acb_rsqrt(C, C, prec);

        if (arb_is_positive(acb_imagref(z)) ||
            (arb_is_zero(acb_imagref(z)) && arb_is_negative(acb_realref(z))))
        {
            bessel_i_scaled_A(A, nu, z, 1, prec);
        }
        else if (arb_is_negative(acb_imagref(z)) ||
            (arb_is_zero(acb_imagref(z)) && arb_is_positive(acb_realref(z))))
        {
            bessel_i_scaled_A(A, nu, z, -1, prec);
        }
        else
        {
            bessel_i_scaled_A(A, nu, z, 1, prec);
            bessel_i_scaled_A(u, nu, z, -1, prec);
            arb_union(acb_realref(A), acb_realref(A), acb_realref(u), prec);
            arb_union(acb_imagref(A), acb_imagref(A), acb_imagref(u), prec);
        }

        acb_one(B);
        acb_clear(t);
        acb_clear(u);
        return;
    }

    /* C = (2 pi z)^(-1/2) */
    acb_const_pi(C, prec);
    acb_mul_2exp_si(C, C, 1);
    acb_mul(C, C, z, prec);
    acb_rsqrt(C, C, prec);

    if (arb_is_positive(acb_imagref(z)) ||
        (arb_is_zero(acb_imagref(z)) && arb_is_negative(acb_realref(z))))
    {
        acb_exp_pi_i(t, nu, prec);
        acb_mul_onei(t, t);
    }
    else if (arb_is_negative(acb_imagref(z)) ||
        (arb_is_zero(acb_imagref(z)) && arb_is_positive(acb_realref(z))))
    {
        acb_neg(t, nu);
        acb_exp_pi_i(t, t, prec);
        acb_mul_onei(t, t);
        acb_neg(t, t);
    }
    else
    {
        acb_exp_pi_i(t, nu, prec);
        acb_mul_onei(t, t);
        acb_neg(u, nu);
        acb_exp_pi_i(u, u, prec);
        acb_mul_onei(u, u);
        acb_neg(u, u);

        arb_union(acb_realref(t), acb_realref(t), acb_realref(u), prec);
        arb_union(acb_imagref(t), acb_imagref(t), acb_imagref(u), prec);
    }

    if (scaled)
    {
        acb_neg(u, z);
        acb_mul_2exp_si(u, u, 1);
        acb_exp(u, u, _acb_hypgeom_exp_prec(acb_realref(u), prec));
        acb_mul(A, t, u, prec);
        acb_one(B);
    }
    else
    {
        acb_exp_invexp(B, A, z, _acb_hypgeom_exp_prec(acb_realref(z), prec));
        acb_mul(A, A, t, prec);
    }

    acb_clear(t);
    acb_clear(u);
}

void
acb_hypgeom_bessel_i_asymp(acb_t res, const acb_t nu, const acb_t z, int scaled, slong prec)
{
    acb_t A1, A2, C, U1, U2, s, t, u;
    int is_real, is_imag;

    acb_init(A1);
    acb_init(A2);
    acb_init(C);
    acb_init(U1);
    acb_init(U2);
    acb_init(s);
    acb_init(t);
    acb_init(u);

    is_imag = 0;
    is_real = acb_is_real(nu) && acb_is_real(z)
        && (acb_is_int(nu) || arb_is_positive(acb_realref(z)));

    if (!is_real && !scaled && arb_is_zero(acb_realref(z)) && acb_is_int(nu))
    {
        acb_mul_2exp_si(t, nu, -1);

        if (acb_is_int(t))
            is_real = 1;
        else
            is_imag = 1;
    }

    if (scaled)
        is_imag = 0;

    acb_hypgeom_bessel_i_asymp_prefactors(A1, A2, C, nu, z, scaled, prec);

    /* todo: if Ap ~ 2^a and Am = 2^b and U1 ~ U2 ~ 1, change precision? */

    if (!acb_is_finite(A1) || !acb_is_finite(A2) || !acb_is_finite(C))
    {
        acb_indeterminate(res);
    }
    else
    {
        /* s = 1/2 + nu */
        acb_one(s);
        acb_mul_2exp_si(s, s, -1);
        acb_add(s, s, nu, prec);

        /* t = 1 + 2 nu */
        acb_mul_2exp_si(t, nu, 1);
        acb_add_ui(t, t, 1, prec);

        acb_mul_2exp_si(u, z, 1);
        acb_hypgeom_u_asymp(U1, s, t, u, -1, prec);
        acb_neg(u, u);
        acb_hypgeom_u_asymp(U2, s, t, u, -1, prec);

        acb_mul(res, A1, U1, prec);
        acb_addmul(res, A2, U2, prec);
        acb_mul(res, res, C, prec);

        if (is_real)
            arb_zero(acb_imagref(res));
        if (is_imag)
            arb_zero(acb_realref(res));
    }

    acb_clear(A1);
    acb_clear(A2);
    acb_clear(C);
    acb_clear(U1);
    acb_clear(U2);
    acb_clear(s);
    acb_clear(t);
    acb_clear(u);
}

void
acb_hypgeom_bessel_i_0f1(acb_t res, const acb_t nu, const acb_t z, int scaled, slong prec)
{
    _acb_hypgeom_bessel_i_0f1_ctx(res, nu, z, scaled, prec, NULL);
}

void
_acb_hypgeom_bessel_i_0f1_ctx(acb_t res, const acb_t nu, const acb_t z, int scaled, slong prec,
    acb_hypgeom_bessel_ctx_struct * ctx)
{
    acb_struct b[2];
    acb_t w, c, t;

    if (acb_is_int(nu) && arb_is_negative(acb_realref(nu)))
    {
        acb_init(t);
        acb_neg(t, nu);
        _acb_hypgeom_bessel_i_0f1_ctx(res, t, z, scaled, prec, ctx);
        acb_clear(t);
        return;
    }

    acb_init(b + 0);
    acb_init(b + 1);
    acb_init(w);
    acb_init(c);
    acb_init(t);

    acb_one(b + 1);

    _acb_hypgeom_bessel_ctx_prepare(ctx, prec + 32);

    /* (z/2)^nu / gamma(nu+1), with guard bits for large |nu| */
    {
        slong wp = _BESSEL_ORDER_WP(prec, nu, z);

        acb_add_ui(b + 0, nu, 1, wp);
        acb_mul_2exp_si(c, z, -1);
        acb_pow(c, c, nu, wp);
        if (!_acb_hypgeom_bessel_ctx_rgamma1(t, ctx, nu, wp))
            acb_rgamma(t, b + 0, wp);
        acb_mul(c, t, c, prec);
    }

    /* z^2/4 */
    acb_mul(w, z, z, prec);
    acb_mul_2exp_si(w, w, -2);

    if (!_acb_hypgeom_bessel_ctx_0f1(t, ctx, nu, 1, w, prec))
        acb_hypgeom_pfq_direct(t, NULL, 0, b, 2, w, -1, prec);

    if (scaled)
    {
        acb_neg(w, z);
        acb_exp(w, w, prec);
        acb_mul(t, t, w, prec);
    }

    acb_mul(res, t, c, prec);

    acb_clear(b + 0);
    acb_clear(b + 1);
    acb_clear(w);
    acb_clear(c);
    acb_clear(t);
}

void
_acb_hypgeom_bessel_i_nointegration(acb_t res, const acb_t nu, const acb_t z, int scaled, slong prec)
{
    _acb_hypgeom_bessel_i_nointegration_ctx(res, nu, z, scaled, prec, NULL);
}

void
_acb_hypgeom_bessel_i_nointegration_ctx(acb_t res, const acb_t nu, const acb_t z, int scaled, slong prec,
    acb_hypgeom_bessel_ctx_struct * ctx)
{
    mag_t zmag;

    mag_init(zmag);
    acb_get_mag(zmag, z);

    if (mag_cmp_2exp_si(zmag, 4) < 0 ||
        (mag_cmp_2exp_si(zmag, 64) < 0 && 2 * mag_get_d(zmag) < prec)
        || !_acb_hypgeom_bessel_asymp_converges(nu, z, prec))
        _acb_hypgeom_bessel_i_0f1_ctx(res, nu, z, scaled, prec, ctx);
    else
        acb_hypgeom_bessel_i_asymp(res, nu, z, scaled, prec);

    mag_clear(zmag);
}

void
acb_hypgeom_bessel_i_nointegration(acb_t res, const acb_t nu, const acb_t z, slong prec)
{
    _acb_hypgeom_bessel_i_nointegration(res, nu, z, 0, prec);
}
