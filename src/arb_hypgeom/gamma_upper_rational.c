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
#include "fmpq.h"
#include "arb.h"
#include "arb_poly.h"
#include "acb.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "arb_hypgeom/impl.h"
#include "acb_hypgeom/impl.h"

/*
    Gamma(s, z), gamma(s, z) and their jets in s for exact rational s and
    real z > 0.

    A dyadic s goes to arb_hypgeom_gamma_upper (_jet) as an exact ball,
    where the dispatch takes the real kernels of arb_hypgeom (binary
    splitting with s as a rational, gamma_upper_bb_fmpq.c) where these cost
    less.  Any other s is not exactly representable as a ball, and the
    general methods would treat it as inexact input: then the real kernels
    directly at the midpoint of z, with the propagated error of z from
    d/dz Gamma(s + e, z) = -z^(s-1) e^(-z) z^e, bounded on the ball z,
    except where they cost more than the general methods (|s| > 256 in the
    transition region |z| >~ |s|, see gamma_incomplete.c); else the
    general methods with s as a ball of radius 2^(-prec-64) |s|.
*/

static int
fmpq_is_dyadic(const fmpq_t s)
{
    return fmpz_is_pm1(fmpq_denref(s)) || fmpz_val2(fmpq_denref(s)) == fmpz_bits(fmpq_denref(s)) - 1;
}

/* whether the real kernels apply (and pay) at the midpoint of z */
static int
gamma_upper_rational_use_bb(const fmpq_t s, const arb_t z, slong len, int upper, slong prec)
{
    double sd, zd;

    if (!arb_is_finite(z) || !arb_is_positive(z)
        || arf_cmpabs_2exp_si(arb_midref(z), 60) >= 0
        || arf_cmpabs_2exp_si(arb_midref(z), -60) <= 0
        || fmpz_bits(fmpq_numref(s)) > ACB_HYPGEOM_GAMMA_BB_SBITS(prec)
        || fmpz_bits(fmpq_denref(s)) > ACB_HYPGEOM_GAMMA_BB_SBITS(prec))
        return 0;

    if (mag_cmp_2exp_si(arb_radref(z), arf_abs_bound_lt_2exp_si(arb_midref(z)) - 2) > 0)
        return 0;

    sd = fabs(fmpq_get_d(s));
    zd = arf_get_d(arb_midref(z), ARF_RND_NEAR);

    if (!(sd < 1e9) || !(zd < 1e15))
        return 0;

    if (sd > 256.0 && (zd >= 0.95 * sd || !upper))
        return 0;

    /* (the values, against the general methods with s as a ball: 1.0 to
       1.8 times the cost below 512 bits, 0.25 to 1.5 at 512 (1.35 to 1.5
       for z ~ pi), 0.07 to 0.87 at 768, 0.08 to 0.93 at 1024, 0.1 to 0.35
       at 16384; the jets in s 0.04 to 0.64 from 64 bits; the lower
       function the same, except 1.2 to 1.4 at 512 bits, z ~ 31) */
    if (len == 1 && !(prec >= 640 || (prec >= 512 && zd >= (upper ? 8.0 : 64.0))))
        return 0;

    return 1;
}

/* |z^(s-1) e^(-z)| * (sup |log z|)^k / k! on the ball z, times rad(z), added
   to res[k] (k < len); returns 0 if not finite */
static int
add_z_error(arb_ptr res, const fmpq_t s, const arb_t z, slong len)
{
    arb_t t, u;
    mag_t D, L, r;
    fmpq_t s1;
    slong k;
    int ok;

    if (mag_is_zero(arb_radref(z)))
        return 1;

    arb_init(t); arb_init(u);
    mag_init(D); mag_init(L); mag_init(r);
    fmpq_init(s1);

    fmpq_sub_ui(s1, s, 1);
    arb_pow_fmpq(t, z, s1, MAG_BITS + 30);
    arb_neg(u, z);
    arb_exp(u, u, MAG_BITS + 30);
    arb_mul(t, t, u, MAG_BITS + 30);
    arb_get_mag(D, t);
    mag_mul(D, D, arb_radref(z));

    arb_log(u, z, MAG_BITS + 30);
    arb_get_mag(L, u);

    ok = mag_is_finite(D) && mag_is_finite(L);

    for (k = 0; k < len && ok; k++)
    {
        arb_add_error_mag(res + k, D);
        mag_mul(D, D, L);
        mag_div_ui(D, D, k + 1);
    }

    arb_clear(t); arb_clear(u);
    mag_clear(D); mag_clear(L); mag_clear(r);
    fmpq_clear(s1);
    return ok;
}

/* res (the jet of Gamma(s + e, z) or gamma(s + e, z), len) -> regularized
   as requested: Q, or P and gamma* = z^(-s-e) P, or z^(-s-e) Gamma */
static void
regularize(arb_ptr res, const fmpq_t s, const arb_t z, slong len, int regularized, int upper, slong prec)
{
    arb_ptr E, T;
    slong k, wp = prec + 10;

    if (regularized == 0)
        return;

    if (!upper && regularized == 2)
    {
        regularize(res, s, z, len, 1, upper, prec);
        regularize(res, s, z, len, 2, 1, prec);
        return;
    }

    E = _arb_vec_init(len);
    T = _arb_vec_init(len);

    if (regularized == 1)
    {
        /* 1 / Gamma(s + e) */
        if (fmpz_is_one(fmpq_denref(s)) && fmpz_sgn(fmpq_numref(s)) <= 0)
        {
            /* 1/Gamma(-n + e) = (-1)^n n! e + ...: from the reciprocal
               gamma series */
            arb_ptr h = _arb_vec_init(2);
            arb_set_fmpq(h, s, wp);
            arb_one(h + 1);
            _arb_poly_rgamma_series(E, h, 2, len, wp);
            _arb_vec_clear(h, 2);
        }
        else
        {
            _arb_hypgeom_gamma_fmpq_jet(T, s, len, wp);
            _arb_poly_inv_series(E, T, len, len, wp);
        }
    }
    else
    {
        /* z^(-s-e) = z^(-s) exp(-log(z) e) */
        arb_t lz;
        fmpq_t ms;
        arb_init(lz);
        fmpq_init(ms);
        fmpq_neg(ms, s);
        arb_pow_fmpq(E, z, ms, wp);
        arb_log(lz, z, wp);
        arb_neg(lz, lz);
        for (k = 1; k < len; k++)
        {
            arb_mul(E + k, E + k - 1, lz, wp);
            arb_div_ui(E + k, E + k, k, wp);
        }
        arb_clear(lz);
        fmpq_clear(ms);
    }

    _arb_poly_mullow(T, E, len, res, len, len, prec);
    _arb_vec_swap(res, T, len);

    _arb_vec_clear(E, len);
    _arb_vec_clear(T, len);
}

static void
gamma_incomplete_rational_jet(arb_ptr res, const fmpq_t s, const arb_t z,
    slong s_len, slong z_len, int regularized, int upper, slong prec)
{
    arb_t sb, zm;
    slong n = s_len * z_len;

    if (s_len <= 0 || z_len <= 0)
        return;

    if (!fmpq_is_dyadic(s) && z_len == 1 && gamma_upper_rational_use_bb(s, z, s_len, upper, prec)
        && (upper || !(fmpz_is_one(fmpq_denref(s)) && fmpz_sgn(fmpq_numref(s)) <= 0)))
    {
        int ok;
        slong wp = prec;

        /* (the regularized jets cancel by about the size of log(z)^k
           and of the jet of 1/Gamma(s + e), relative to the result; Q close
           to 1 for z < s by -log2 P(s, z), P close to 1 for z > s by
           -log2 Q(s, z)) */
        if (regularized != 0 && s_len > 1)
        {
            double zd = arf_get_d(arb_midref(z), ARF_RND_NEAR);
            double sd = fmpq_get_d(s), lz = log(zd), lr = 0.0;
            wp += 10 + (slong) (2 * s_len * (2.0 + log2(1.0 + fabs(lz)) + log2(1.0 + fabs(sd))));
            if (upper && regularized == 1 && sd > 0 && zd < sd + 1)
                lr = (sd * lz - zd - lgamma(sd + 1.0)) * 1.4426950408889634;
            if (!upper && regularized != 0 && sd > 0 && zd > sd)
                lr = ((sd - 1.0) * lz - zd - lgamma(sd)) * 1.4426950408889634;
            if (lr < 0)
                wp += (slong) FLINT_MIN(-lr, 4.0 * prec);
        }

        arb_init(zm);
        arb_get_mid_arb(zm, z);

        if (upper && s_len == 1)
            ok = _acb_hypgeom_gamma_upper_bb_fmpq(res, s, zm, wp);
        else if (upper)
            ok = _acb_hypgeom_gamma_upper_bb_fmpq_jet(res, s, zm, s_len, wp);
        else
            ok = _acb_hypgeom_gamma_lower_bb_fmpq_jet(res, s, zm, s_len, wp);

        if (ok)
        {
            /* (d/dz gamma(s + e, z) = -d/dz Gamma(s + e, z)) */
            if (!add_z_error(res, s, z, s_len))
                _arb_vec_indeterminate(res, s_len);
            regularize(res, s, z, s_len, regularized, upper, wp);
            _arb_vec_set_round(res, res, s_len, prec);
        }

        arb_clear(zm);
        if (ok)
            return;
    }

    arb_init(sb);
    arb_set_fmpq(sb, s, prec + 64);

    if (upper && n == 1)
        arb_hypgeom_gamma_upper(res, sb, z, regularized, prec);
    else if (upper)
        arb_hypgeom_gamma_upper_jet(res, sb, z, s_len, z_len, regularized, prec);
    else if (n == 1)
        arb_hypgeom_gamma_lower(res, sb, z, regularized, prec);
    else
        arb_hypgeom_gamma_lower_jet(res, sb, z, s_len, z_len, regularized, prec);

    arb_clear(sb);
}

void
arb_hypgeom_gamma_upper_fmpq_jet(arb_ptr res, const fmpq_t s, const arb_t z,
    slong s_len, slong z_len, int regularized, slong prec)
{
    gamma_incomplete_rational_jet(res, s, z, s_len, z_len, regularized, 1, prec);
}

void
arb_hypgeom_gamma_upper_fmpq(arb_t res, const fmpq_t s, const arb_t z, int regularized, slong prec)
{
    gamma_incomplete_rational_jet(res, s, z, 1, 1, regularized, 1, prec);
}

void
arb_hypgeom_gamma_lower_fmpq_jet(arb_ptr res, const fmpq_t s, const arb_t z,
    slong s_len, slong z_len, int regularized, slong prec)
{
    gamma_incomplete_rational_jet(res, s, z, s_len, z_len, regularized, 0, prec);
}

void
arb_hypgeom_gamma_lower_fmpq(arb_t res, const fmpq_t s, const arb_t z, int regularized, slong prec)
{
    gamma_incomplete_rational_jet(res, s, z, 1, 1, regularized, 0, prec);
}
