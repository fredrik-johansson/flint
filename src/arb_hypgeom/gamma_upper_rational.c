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
#include "fmpzi.h"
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
    general methods with s as a ball of radius 2^(-prec-64) |s|.  The
    values for small z by the series with the rational parameter first
    (gamma_rational_series).
*/

static int
fmpq_is_dyadic(const fmpq_t s)
{
    return fmpz_is_pm1(fmpq_denref(s)) || fmpz_val2(fmpq_denref(s)) == fmpz_bits(fmpq_denref(s)) - 1;
}

/* whether the real kernels apply (and pay) at the midpoint of z */
/* the least precision for the bit-burst route of a dyadic s (below) */
#define GAMMA_DYADIC_BB_PREC 2000000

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

/* The values for 0 < s <= 256 and z up to min(0.6 prec, 8 sqrt(prec)) by
   the series gamma(s, z) = z^s e^(-z) / s sum_k z^k / (s + 1)_k with the
   rational parameter (arb_hypgeom_sum_fmpq_arb_rs: exact integer block
   numerators), and Gamma(s, z) = Gamma(s) - gamma(s, z), at the precision
   raised by the cancellation log |Gamma(s) / Gamma(s, z)|.  The general
   methods take s as a ball, the real kernels bit-burst steps: against
   these, s = 1/3, z = 0.1 to 1000 (z + pi/8), 64 to 16384 bits, 0.24 to
   0.8 of the time below the limit on z (the crossover is at z ~ 0.75 prec
   at 64 to 128 bits, 0.6 prec at 256, 200 at 512, 350 at 1024, 600 at
   2048, 700 at 4096, 1000 at 16384); the same route that a dyadic s
   takes (Gamma(1/4, 3 pi) had cost 0.35 to 0.5 of Gamma(1/3, 3 pi)).
   These measurements were for z of full precision: from 512 bits a z of at
   most 64 bits is left to the other methods, and the range of z narrows
   above 16384 bits (below).  For an exact z > 0; returns 0 if it does not
   apply. */
int
_arb_hypgeom_gamma_rational_series_use(const fmpq_t s, const arb_t z, slong prec)
{
    double zd, sd;

    if (fmpz_sgn(fmpq_numref(s)) <= 0 || !arb_is_finite(z) || !arb_is_positive(z)
        || arf_cmpabs_2exp_si(arb_midref(z), 30) >= 0
        || arf_cmpabs_2exp_si(arb_midref(z), -30) <= 0
        || fmpz_bits(fmpq_numref(s)) > 64 || fmpz_bits(fmpq_denref(s)) > 64)
        return 0;

    sd = fmpq_get_d(s);
    zd = arf_get_d(arb_midref(z), ARF_RND_NEAR);

    /* a z of few bits: the binary splitting of the other methods costs
       less from 512 bits (z of 16 to 64 bits, s = 1/3, 41/4, 201/2 at 512
       to 100000 bits: the series 1.0 to 1.5 times at 512 to 2048 bits, 1.5
       to 3 at 4096 to 16384, 2.5 to 8 above); and above 16384 bits the
       series pays only for z up to a few hundred, above 65536 bits not at
       all (z of full precision: 0.5 to 0.9 of the time for z <= 120 at
       32768 to 65536 bits, 1.1 to 2.2 for z = 400 to 2000 and at 100000) */
    if (prec >= 512 && arf_bits(arb_midref(z)) <= 64)
        return 0;
    if (prec > 65536 || (prec > 16384 && zd > 300.0))
        return 0;

    return sd <= 256.0 && zd <= FLINT_MIN(0.6 * prec, 8.0 * sqrt((double) prec));
}

void
_arb_hypgeom_gamma_rational_series(arb_t res, const fmpq_t s, const arb_t z, int upper, int regularized, slong prec)
{
    double zd, sd, lS, loss, lt;
    slong wp, N;
    fmpq_t b;
    arb_t S, t, u;
    mag_t m;

    sd = fmpq_get_d(s);
    zd = arf_get_d(arb_midref(z), ARF_RND_NEAR);

    /* log |Gamma(s) / Gamma(s, z)|: from Gamma(s, z) ~ z^(s-1) e^(-z) for
       z >~ s; below (z < s - 1, where P(s, z) < 1/2) at most one bit */
    loss = 0.0;
    if (upper)
    {
        if (zd < sd - 1.0)
            loss = 1.0;
        else
            loss = FLINT_MAX(0.0, (lgamma(sd) - (sd - 1.0) * log(zd) + zd) * 1.4426950408889634);
    }
    wp = prec + (slong) loss + 10 + FLINT_BIT_COUNT(prec);

    /* the terms z^k / (s + 1)_k (all positive) to 2^-wp of the largest,
       which is at most the sum; from k >= 2 z their ratio is <= 1/2 */
    lS = 0.0;
    lt = 0.0;
    for (N = 0; ; N++)
    {
        lS = FLINT_MAX(lS, lt);
        if ((double) N >= 2.0 * zd + 2.0 && lt < lS - wp)
            break;
        lt += log2(zd / (sd + 1.0 + (double) N));
    }

    fmpq_init(b);
    arb_init(S); arb_init(t); arb_init(u);
    mag_init(m);

    fmpq_add_ui(b, s, 1);
    arb_hypgeom_sum_fmpq_arb_rs(S, NULL, 0, b, 1, z, 0, N, wp);

    /* the tail: at most 2 z^N / (s + 1)_N */
    arb_set_fmpq(u, b, MAG_BITS + 30);
    arb_rising_ui(u, u, N, MAG_BITS + 30);
    arb_pow_ui(t, z, N, MAG_BITS + 30);
    arb_div(t, t, u, MAG_BITS + 30);
    arb_mul_2exp_si(t, t, 1);
    arb_get_mag(m, t);
    arb_add_error_mag(S, m);

    /* gamma(s, z) = z^s e^(-z) / s S */
    arb_pow_fmpq(t, z, s, wp);
    arb_mul(S, S, t, wp);
    arb_neg(t, z);
    arb_exp(t, t, wp);
    arb_mul(S, S, t, wp);
    arb_mul_fmpz(S, S, fmpq_denref(s), wp);
    arb_div_fmpz(S, S, fmpq_numref(s), wp);

    /* Gamma(s) - gamma(s, z), or P = gamma(s, z) / Gamma(s) and
       Q = 1 - P directly (regularized = 2 by the caller) */
    arb_gamma_fmpq(t, s, wp);
    if (regularized == 1)
    {
        arb_div(S, S, t, wp);
        if (upper)
        {
            arb_sub_ui(S, S, 1, wp);
            arb_neg(S, S);
        }
        arb_set_round(res, S, prec);
    }
    else if (upper)
        arb_sub(res, t, S, prec);
    else
        arb_set_round(res, S, prec);

    fmpq_clear(b);
    arb_clear(S); arb_clear(t); arb_clear(u);
    mag_clear(m);
}

/* the routes above for a non-dyadic s (values and jets in s); returns 0,
   without setting res, where neither applies */
int
_arb_hypgeom_gamma_incomplete_fmpq_fast(arb_ptr res, const fmpq_t s, const arb_t z,
    slong s_len, slong z_len, int regularized, int upper, slong prec)
{
    arb_t zm;

    if (s_len <= 0 || z_len <= 0)
        return 0;

    /* A dyadic s (integers, halves: E_1, erfc) has exact kernels in the
       general code; the bit-burst algorithm of the rational s costs less
       only at very high precision, for the values at moderate z: s = 1/2,
       0 at z = 1 (1 + pi 2^-10): 0.70 and 0.74 of the time at 10^6 bits
       (but 1.1 and 1.5 at z = 10), 0.48 and 0.49 at 2 10^6, 0.37 and 0.39
       at 3 10^6) */
    if (fmpq_is_dyadic(s))
    {
        if (!(s_len == 1 && z_len == 1 && prec >= GAMMA_DYADIC_BB_PREC
              && arb_is_positive(z) && arf_cmpabs_2exp_si(arb_midref(z), 4) < 0
              && arf_cmpabs_2exp_si(arb_midref(z), -10) > 0
              && fmpz_bits(fmpq_numref(s)) <= 7
              && gamma_upper_rational_use_bb(s, z, 1, upper, prec)
              && (fmpz_sgn(fmpq_numref(s)) > 0 || (upper && regularized == 0))))
            return 0;

        arb_init(zm);
        arb_get_mid_arb(zm, z);
        if (upper ? _acb_hypgeom_gamma_upper_bb_fmpq(res, s, zm, prec + 10)
                  : _acb_hypgeom_gamma_lower_bb_fmpq(res, s, zm, prec + 10))
        {
            if (!add_z_error(res, s, z, 1))
                arb_indeterminate(res);
            regularize(res, s, z, 1, regularized, upper, prec + 10);
            arb_set_round(res, res, prec);
            arb_clear(zm);
            return 1;
        }
        arb_clear(zm);
        return 0;
    }

    if (s_len == 1 && z_len == 1 && _arb_hypgeom_gamma_rational_series_use(s, z, prec))
    {
        arb_init(zm);
        arb_get_mid_arb(zm, z);
        _arb_hypgeom_gamma_rational_series(res, s, zm, upper, regularized == 1, prec + (regularized == 1 ? 0 : 10));
        if (regularized == 1)
        {
            /* (the error of z: d/dz P = -d/dz Q = z^(s-1) e^(-z) / Gamma(s)) */
            if (!mag_is_zero(arb_radref(z)))
            {
                arb_t g;
                arb_init(g);
                arb_zero(g);
                if (!add_z_error(g, s, z, 1))
                    arb_indeterminate(res);
                arb_gamma_fmpq(zm, s, MAG_BITS + 30);
                arb_div(g, g, zm, MAG_BITS + 30);
                arb_add_error(res, g);
                arb_clear(g);
            }
        }
        else
        {
            if (!add_z_error(res, s, z, 1))
                arb_indeterminate(res);
            regularize(res, s, z, 1, regularized, upper, prec + 10);
        }
        arb_set_round(res, res, prec);
        arb_clear(zm);
        return 1;
    }

    if (z_len == 1 && gamma_upper_rational_use_bb(s, z, s_len, upper, prec)
        && (upper || !(fmpz_is_one(fmpq_denref(s)) && fmpz_sgn(fmpq_numref(s)) <= 0)))
    {
        int ok;
        slong wp = prec;

        /* (the regularized jets cancel by about the size of log(z)^k
           and of the jet of 1/Gamma(s + e), relative to the result; Q close
           to 1 for z < s by -log2 P(s, z), P close to 1 for z > s by
           -log2 Q(s, z)) */
        if (regularized != 0 && s_len > 1)
            wp += _acb_hypgeom_gamma_jet_regularized_bits(fmpq_get_d(s),
                arf_get_d(arb_midref(z), ARF_RND_NEAR), s_len, regularized, upper, prec);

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
            return 1;
    }

    return 0;
}

static void
gamma_incomplete_rational_jet(arb_ptr res, const fmpq_t s, const arb_t z,
    slong s_len, slong z_len, int regularized, int upper, slong prec)
{
    arb_t sb;
    slong n = s_len * z_len;

    if (s_len <= 0 || z_len <= 0)
        return;

    if (_arb_hypgeom_gamma_incomplete_fmpq_fast(res, s, z, s_len, z_len, regularized, upper, prec))
        return;

    /* (values: the general methods with the exact s through the context,
       whose bit-burst kernels, series and expansion take the rational) */
    if (n == 1)
    {
        acb_hypgeom_gamma_ctx_t ctx;
        fmpqi_t q;
        acb_t u, w;

        fmpqi_init(q);
        acb_init(u);
        acb_init(w);
        fmpz_set(fmpzi_realref(fmpqi_numref(q)), fmpq_numref(s));
        fmpz_set(fmpqi_denref(q), fmpq_denref(s));
        acb_set_arb(w, z);
        acb_hypgeom_gamma_ctx_init_fmpqi(ctx, q);
        if (upper)
            acb_hypgeom_gamma_upper_ctx(u, ctx, w, regularized, prec);
        else
            acb_hypgeom_gamma_lower_ctx(u, ctx, w, regularized, prec);
        if (acb_is_real(u))
            arb_set(res, acb_realref(u));
        else
            arb_indeterminate(res);
        acb_hypgeom_gamma_ctx_clear(ctx);
        fmpqi_clear(q);
        acb_clear(u);
        acb_clear(w);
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
