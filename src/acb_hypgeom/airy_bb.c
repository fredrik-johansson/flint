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
#include "acb_hypgeom/impl.h"

/*
    Ai, Ai', Bi, Bi' at real z by the Bessel functions of order +-1/3 at
    zeta = (2/3) |z|^(3/2) (DLMF 9.6.1 to 9.6.9), with the bit-burst
    algorithm of the Bessel functions of a rational order
    (_acb_hypgeom_bessel_bb2_ctx: Kummer's equation with the parameters
    a = nu + 1/2 = 5/6, b = 2 nu + 1 = 5/3), which gives f and f' from
    the same steps, whence the orders +-2/3:

        z > 0:  Ai = sqrt(z/3) K_(1/3) / pi,   Ai' = -z K_(2/3) / (pi sqrt(3)),
                Bi = sqrt(z/3) (I_(-1/3) + I_(1/3)),
                Bi' = z (I_(-2/3) + I_(2/3)) / sqrt(3),
                K_(2/3) = -K_(1/3)' - K_(1/3) / (3 zeta),
                I_(-1/3) = I_(1/3) + (sqrt(3) / pi) K_(1/3),
                I_(-2/3) = I_(1/3)' + I_(1/3) / (3 zeta),
                I_(2/3) = I_(-1/3)' + I_(-1/3) / (3 zeta);

        z = -t < 0:  Ai = sqrt(t) (J_(1/3) + J_(-1/3)) / 3,
                Ai' = t (J_(2/3) - J_(-2/3)) / 3,
                Bi = sqrt(t/3) (J_(-1/3) - J_(1/3)),
                Bi' = t (J_(-2/3) + J_(2/3)) / sqrt(3),
                J_(-1/3) = (J_(1/3) - sqrt(3) Y_(1/3)) / 2,
                J_(-2/3) = J_(1/3)' + J_(1/3) / (3 zeta),
                J_(2/3) = -J_(-1/3)' - J_(-1/3) / (3 zeta),

    J and Y from one run of the steps with H = J + i Y (kind JY), Ai at
    z > 0 from one run (K), Bi from two (I and K).

    zeta is rounded to an exact number zeta' of wp bits, which is zeta at
    t' = (3 zeta' / 2)^(2/3) (a ball close to |z|): the formulas are
    evaluated at t', and the distance to z (with the radius of z) enters
    by the bounds of the derivatives on the hull of z and t'
    (acb_hypgeom_airy_bound, |Ai''| = |z Ai|), as in the evaluation of
    balls by the series.  Outputs may be NULL.  Returns 0 if a step
    fails (the Bessel bit-burst declines or falls short of the
    precision), with the outputs unchanged.
*/
int
_acb_hypgeom_airy_bb(acb_t ai, acb_t aip, acb_t bi, acb_t bip, const acb_t z, slong prec)
{
    arb_t x, t, zeta, s3, pi, u, v, r3z, st, A, A1, B, B1;
    acb_t zz, f, f1, g, g1, zp;
    acb_hypgeom_bessel_ctx_t ctx;
    fmpqi_t q;
    mag_t aib, aipb, bib, bipb, zb, rad;
    slong wp;
    int ok = 0, neg, want_a, want_b;

    if (!acb_is_real(z) || acb_contains_zero(z) || !acb_is_finite(z))
        return 0;

    want_a = (ai != NULL || aip != NULL);
    want_b = (bi != NULL || bip != NULL);
    if (!want_a && !want_b)
        return 1;

    neg = arf_sgn(arb_midref(acb_realref(z))) < 0;

    /* (zeta' to wp bits moves the point by about |z| 2^-wp, against
       derivatives of relative size |z|^(1/2): 1.5 log2 |z| more bits) */
    wp = prec + 30 + 2 * FLINT_MAX(arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(z))), 0);

    arb_init(x); arb_init(t); arb_init(zeta); arb_init(s3); arb_init(pi);
    arb_init(u); arb_init(v); arb_init(r3z); arb_init(st);
    arb_init(A); arb_init(A1); arb_init(B); arb_init(B1);
    acb_init(zz); acb_init(f); acb_init(f1); acb_init(g); acb_init(g1); acb_init(zp);
    mag_init(aib); mag_init(aipb); mag_init(bib); mag_init(bipb); mag_init(zb); mag_init(rad);
    fmpqi_init(q);

    fmpz_one(fmpzi_realref(fmpqi_numref(q)));
    fmpz_set_ui(fmpqi_denref(q), 3);
    acb_hypgeom_bessel_ctx_init_fmpqi(ctx, q);

    /* zeta' = round((2/3) |mid z|^(3/2)), t' = (3 zeta' / 2)^(2/3) */
    arf_abs(arb_midref(x), arb_midref(acb_realref(z)));
    arb_sqrt(zeta, x, wp);
    arb_mul(zeta, zeta, x, wp);
    arb_mul_2exp_si(zeta, zeta, 1);
    arb_div_ui(zeta, zeta, 3, wp);
    arb_get_mid_arb(zeta, zeta);

    arb_mul_ui(t, zeta, 3, wp);
    arb_mul_2exp_si(t, t, -1);
    arb_set_ui(u, 2);
    arb_div_ui(u, u, 3, wp);
    arb_pow(t, t, u, wp);

    /* 1 / (3 zeta), sqrt(3), pi, sqrt(t) */
    arb_mul_ui(r3z, zeta, 3, wp);
    arb_inv(r3z, r3z, wp);
    arb_sqrt_ui(s3, 3, wp);
    arb_const_pi(pi, wp);
    arb_sqrt(st, t, wp);
    acb_set_arb(zz, zeta);

    if (!neg)
    {
        /* K = K_(1/3)(zeta'), K' */
        if (!_acb_hypgeom_bessel_bb2_ctx(f, f1, ACB_HYPGEOM_KIND_BESSEL_K, 0, ctx->nu, zz, wp, ctx))
            goto cleanup;

        if (want_a)
        {
            /* Ai = sqrt(t) K / (pi sqrt(3)) */
            arb_mul(A, st, acb_realref(f), wp);
            arb_div(A, A, s3, wp);
            arb_div(A, A, pi, wp);
            /* Ai' = t (K' + K / (3 zeta)) / (pi sqrt(3)) */
            arb_mul(A1, acb_realref(f), r3z, wp);
            arb_add(A1, A1, acb_realref(f1), wp);
            arb_mul(A1, A1, t, wp);
            arb_div(A1, A1, s3, wp);
            arb_div(A1, A1, pi, wp);
        }

        if (want_b)
        {
            /* I = I_(1/3)(zeta'), I' */
            if (!_acb_hypgeom_bessel_bb2_ctx(g, g1, ACB_HYPGEOM_KIND_BESSEL_I, 0, ctx->nu, zz, wp, ctx))
                goto cleanup;

            /* I_(-1/3) = I + (sqrt(3) / pi) K, likewise the derivatives */
            arb_div(v, s3, pi, wp);
            arb_mul(u, v, acb_realref(f), wp);
            arb_add(u, u, acb_realref(g), wp);       /* I_(-1/3) */
            arb_mul(v, v, acb_realref(f1), wp);
            arb_add(v, v, acb_realref(g1), wp);      /* I_(-1/3)' */

            /* Bi = sqrt(t) (I_(-1/3) + I_(1/3)) / sqrt(3) */
            arb_add(B, u, acb_realref(g), wp);
            arb_mul(B, B, st, wp);
            arb_div(B, B, s3, wp);

            /* Bi' = t (I_(1/3)' + I_(-1/3)' + (I_(1/3) + I_(-1/3)) / (3 zeta)) / sqrt(3) */
            arb_add(B1, u, acb_realref(g), wp);
            arb_mul(B1, B1, r3z, wp);
            arb_add(B1, B1, v, wp);
            arb_add(B1, B1, acb_realref(g1), wp);
            arb_mul(B1, B1, t, wp);
            arb_div(B1, B1, s3, wp);
        }
    }
    else
    {
        arb_ptr J, Y, J1, Y1;

        /* H = J_(1/3) + i Y_(1/3) at zeta', H' */
        if (!_acb_hypgeom_bessel_bb2_ctx(f, f1, ACB_HYPGEOM_KIND_BESSEL_JY, 0, ctx->nu, zz, wp, ctx))
            goto cleanup;

        J = acb_realref(f); Y = acb_imagref(f);
        J1 = acb_realref(f1); Y1 = acb_imagref(f1);

        /* g = J_(-1/3) = (J - sqrt(3) Y) / 2, g1 its derivative */
        arb_mul(acb_realref(g), s3, Y, wp);
        arb_sub(acb_realref(g), J, acb_realref(g), wp);
        arb_mul_2exp_si(acb_realref(g), acb_realref(g), -1);
        arb_mul(acb_realref(g1), s3, Y1, wp);
        arb_sub(acb_realref(g1), J1, acb_realref(g1), wp);
        arb_mul_2exp_si(acb_realref(g1), acb_realref(g1), -1);

        /* u = J_(-2/3) = J' + J / (3 zeta), v = J_(2/3) = -g' - g / (3 zeta) */
        arb_mul(u, J, r3z, wp);
        arb_add(u, u, J1, wp);
        arb_mul(v, acb_realref(g), r3z, wp);
        arb_add(v, v, acb_realref(g1), wp);
        arb_neg(v, v);

        if (want_a)
        {
            /* Ai = sqrt(t) (J + g) / 3, Ai' = t (v - u) / 3 */
            arb_add(A, J, acb_realref(g), wp);
            arb_mul(A, A, st, wp);
            arb_div_ui(A, A, 3, wp);
            arb_sub(A1, v, u, wp);
            arb_mul(A1, A1, t, wp);
            arb_div_ui(A1, A1, 3, wp);
        }

        if (want_b)
        {
            /* Bi = sqrt(t) (g - J) / sqrt(3), Bi' = t (u + v) / sqrt(3) */
            arb_sub(B, acb_realref(g), J, wp);
            arb_mul(B, B, st, wp);
            arb_div(B, B, s3, wp);
            arb_add(B1, u, v, wp);
            arb_mul(B1, B1, t, wp);
            arb_div(B1, B1, s3, wp);
        }
    }

    /* the distance from z to z' = +-t' (with the radius of z), and the
       bounds of the derivatives on the hull of both */
    arb_set(acb_realref(zp), t);
    if (neg)
        arb_neg(acb_realref(zp), acb_realref(zp));
    acb_sub(g, z, zp, wp);
    acb_get_mag(rad, g);
    arb_union(acb_realref(g), acb_realref(z), acb_realref(zp), wp);
    arb_zero(acb_imagref(g));
    acb_get_mag(zb, g);
    acb_hypgeom_airy_bound(aib, aipb, bib, bipb, g);

    if (ai != NULL)
    {
        mag_mul(aipb, aipb, rad);
        arb_add_error_mag(A, aipb);
    }
    if (aip != NULL)
    {
        mag_mul(aib, aib, rad);
        mag_mul(aib, aib, zb);  /* |Ai''| = |z Ai| */
        arb_add_error_mag(A1, aib);
    }
    if (bi != NULL)
    {
        mag_mul(bipb, bipb, rad);
        arb_add_error_mag(B, bipb);
    }
    if (bip != NULL)
    {
        mag_mul(bib, bib, rad);
        mag_mul(bib, bib, zb);
        arb_add_error_mag(B1, bib);
    }

    ok = 1;
    if (ai != NULL) ok = ok && arb_is_finite(A);
    if (aip != NULL) ok = ok && arb_is_finite(A1);
    if (bi != NULL) ok = ok && arb_is_finite(B);
    if (bip != NULL) ok = ok && arb_is_finite(B1);

    if (ok)
    {
        if (ai != NULL) { arb_set_round(acb_realref(ai), A, prec); arb_zero(acb_imagref(ai)); }
        if (aip != NULL) { arb_set_round(acb_realref(aip), A1, prec); arb_zero(acb_imagref(aip)); }
        if (bi != NULL) { arb_set_round(acb_realref(bi), B, prec); arb_zero(acb_imagref(bi)); }
        if (bip != NULL) { arb_set_round(acb_realref(bip), B1, prec); arb_zero(acb_imagref(bip)); }
    }

cleanup:
    acb_hypgeom_bessel_ctx_clear(ctx);
    fmpqi_clear(q);
    arb_clear(x); arb_clear(t); arb_clear(zeta); arb_clear(s3); arb_clear(pi);
    arb_clear(u); arb_clear(v); arb_clear(r3z); arb_clear(st);
    arb_clear(A); arb_clear(A1); arb_clear(B); arb_clear(B1);
    acb_clear(zz); acb_clear(f); acb_clear(f1); acb_clear(g); acb_clear(g1); acb_clear(zp);
    mag_clear(aib); mag_clear(aipb); mag_clear(bib); mag_clear(bipb); mag_clear(zb); mag_clear(rad);
    return ok;
}
