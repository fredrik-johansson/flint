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
#include "acb.h"
#include "arb_hypgeom.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/impl.h"
#include "arb_hypgeom/impl.h"

/*
    Gamma(a, z) for rational a and exact real z > 0 by the bit-burst
    algorithm with the real kernels of arb_hypgeom (as in
    arb_hypgeom/erf.c and acb_dirichlet/l_fmpq_afe_jet.c): Gamma(a, z_0)
    at the truncation z_0 of z to 64 bits (z itself if it has no more)
    by binary splitting of the expansion at infinity where it converges
    to the precision, else of the continued fraction where it costs
    less (gamma_upper_cf_fmpq.c), else of the series at 0 (gamma(a, z_0),
    or the series of the limit at a nonpositive integer a), then the
    Taylor steps of
    _arb_gamma_upper_fmpq_step_bsplit to the truncations of z to twice as
    many bits while these have fewer than wp / 8, and one step to z.
    The steps work to an absolute tolerance, here 2^-wp times the size
    of Gamma(a, z_0), taken from an evaluation at 64 bits (which differs
    from that of Gamma(a, z) by a factor of 1 + O(2^-60 z)).  Returns 0
    if not applicable or short of the precision.
*/

/* The least |z| from which this pays against the series and the
   expansion at z itself (measured with z = pi c of full precision,
   against the specialized pipeline).  At a nonpositive integer, where
   the series (the limit, with 2F2) cancels by about 2.9 |z| bits, about
   45 (prec / 128)^0.55 up to 16384 bits and 600 (16384 / prec)^0.55
   above, against the series at the precision it needs (s = 0, -1, -5,
   z = c (1 + pi 2^-10): at 128 bits 1.7 for c = 20, 0.5 for c = 100; at
   256 bits 1.3 to 1.5 for c = 20, 40, 0.6 to 1.0 for c = 100; at 1024
   bits 1.2 to 1.4 for c = 100, 0.5 for c = 300; at 4096 bits 1.0 to 1.1
   for c = 300, 0.92 for 600; at 16384 bits 1.1 for c = 300, 0.95 for
   600; at 65536 bits 1.16 for c = 100, 0.97 for 300, 1.7 for c = 8); the
   cancellation had been taken as 1.45 |z| bits, and the series then
   needed a second attempt.  Otherwise |z| ~ 64 below 16384 bits
   (Gamma(1/4, 128) at 256 bits 0.20 against 0.11 ms, Gamma(1/4, 51) 0.06
   against 0.08 ms), 32 at 16384 and 8 from 32768 bits: Gamma(5/4, 9.4) at
   65536 bits 60 against 48 ms) */
double
_acb_hypgeom_gamma_upper_bb_fmpq_zmin(const acb_t s, slong prec)
{
    if (acb_is_int(s) && arb_is_nonpositive(acb_realref(s)))
    {
        double p = (double) prec;
        return fmax(8.0, (prec <= 16384) ? 45.0 * pow(p / 128.0, 0.55)
                                        : 600.0 * pow(16384.0 / p, 0.55));
    }
    if (prec >= 32768)
        return 8.0;
    if (prec >= 16384)
        return 32.0;
    return 64.0;
}

/* For the values (not the jets, which have not been measured so), from
   16384 bits: the bit-burst steps, whose cost hardly depends on z,
   against the series at 0 (the rational series of arb_hypgeom, whose
   terms decrease by log(N / z) each; warm constants, min of two or three
   runs, z = c (1 + pi 2^-10) of full precision): the ratio of the costs
   is close to g log(prec / z), so that the steps pay for log(prec / z) <
   1 / g, with g ~ 0.115 (prec / 262144)^-0.5 up to 524288 bits and 0.083
   (prec / 524288)^-0.847 above for s = 1/2, 1/3 (0.26, 0.23, 0.16, 0.115
   at 32768 to 262144 bits, 0.083 at 524288, 0.048 at 10^6, 0.027 at 2
   10^6), and about 1 / (1 + 0.08 |s|) of that for larger s (0.6 to 0.8
   for s = 15/2).  The bit-burst algorithm thus pays from |z| ~ 1500 at
   32768 bits, 850 at 65536, 280 at 131072, 45 at 262144, 2.4 at 524288,
   10^-3 at 10^6, 10^-10 at 2 10^6 (s = 1/2, 1/3: at 131072 bits 2.1 times
   the cost of the series at c = 1, 1.0 at 256, 0.6 at 2048; at 262144
   bits 1.1 to 1.6 for c = 1 to 32, 0.84 to 0.92 at 128; at 10^6 bits
   1.19 at 10^-4, 0.84 at 0.02; s = 15/2 at 131072 bits 1.05 at c = 8,
   0.91 at 16); the lower function likewise (s = 1/2: 1.19 at 262144
   bits and c = 1, 0.86 and 0.66 at 10^6 and c = 0.02, 1).  The |z| of 8
   from 32768 bits had been measured against a series which had been
   taking a second attempt. */
double
_acb_hypgeom_gamma_upper_bb_fmpq_zmin_value(const acb_t s, slong prec)
{
    double z0 = _acb_hypgeom_gamma_upper_bb_fmpq_zmin(s, prec), p = (double) prec, g, sa;

    if (prec < 16384)
        return z0;

    g = (prec <= 524288) ? 0.115 * pow(p / 262144.0, -0.5) : 0.083 * pow(p / 524288.0, -0.847);
    sa = fabs(arf_get_d(arb_midref(acb_realref(s)), ARF_RND_NEAR));
    if (!(sa < 1e9))
        return z0;

    g = p * exp(-(1.0 + 0.08 * sa) / g);

    /* (at a nonpositive integer, whose series cancels, the bound above
       until the precision where the steps pay below it) */
    if (acb_is_int(s) && arb_is_nonpositive(acb_realref(s)))
        return fmin(z0, g);

    return g;
}

static void
bbr_trunc(arb_t t, const arb_t z, slong b)
{
    arb_mul_2exp_si(t, z, b);
    arf_floor(arb_midref(t), arb_midref(t));
    mag_zero(arb_radref(t));
    arb_mul_2exp_si(t, t, -b);
}

/*
    The last few Gamma(a + e) (a jet in e of length len, or the value for
    len = 1) for a of denominator > 2, kept for repeated evaluations at
    fixed a, as in the approximate functional equations (the specialized
    code in acb_dirichlet computes it once for all terms); several, so
    that sums which alternate between a few a keep them (with a single
    entry, alternating a = 1/5 and 2/7 cost 1.2 to 1.65 times the grouped
    calls at 1024 to 65536 bits).  For the other a it costs little (from
    cached constants).  An entry is reused when it has the length and
    the precision; when the precision falls short for the same a and
    length (the terms of such a sum need more as z grows), it is
    recomputed with a quarter more, so that the recomputations are few;
    otherwise the least recently used entry is replaced.
*/
#define GAMMA_JET_CACHE_SIZE 8

typedef struct
{
    fmpq_t a;
    arb_ptr v;
    slong len;
    slong prec;
    ulong used;
}
gamma_jet_cache_struct;

static FLINT_TLS_PREFIX gamma_jet_cache_struct gamma_jet_cache[GAMMA_JET_CACHE_SIZE];
static FLINT_TLS_PREFIX ulong gamma_jet_cache_clock = 0;
static FLINT_TLS_PREFIX int gamma_jet_cache_registered = 0;

static void
gamma_jet_cache_cleanup(void)
{
    slong i;

    for (i = 0; i < GAMMA_JET_CACHE_SIZE; i++)
    {
        gamma_jet_cache_struct * C = gamma_jet_cache + i;
        if (C->len != 0)
        {
            fmpq_clear(C->a);
            _arb_vec_clear(C->v, C->len);
        }
        C->v = NULL;
        C->len = 0;
        C->prec = 0;
        C->used = 0;
    }
    gamma_jet_cache_clock = 0;
    gamma_jet_cache_registered = 0;
}

static void
gamma_jet_cached(arb_ptr res, const fmpq_t a, slong len, slong prec)
{
    gamma_jet_cache_struct * C = NULL;
    slong i, wp = prec;

    if (fmpz_cmp_ui(fmpq_denref(a), 2) <= 0)
    {
        if (len == 1)
            arb_gamma_fmpq(res, a, prec);
        else
            _arb_hypgeom_gamma_fmpq_jet(res, a, len, prec);
        return;
    }

    if (!gamma_jet_cache_registered)
    {
        flint_register_cleanup_function(gamma_jet_cache_cleanup);
        gamma_jet_cache_registered = 1;
    }

    gamma_jet_cache_clock++;

    for (i = 0; i < GAMMA_JET_CACHE_SIZE; i++)
    {
        gamma_jet_cache_struct * D = gamma_jet_cache + i;
        if (D->len == len && fmpq_equal(D->a, a))
        {
            D->used = gamma_jet_cache_clock;
            if (D->prec >= prec)
            {
                _arb_vec_set_round(res, D->v, len, prec);
                return;
            }
            C = D;
            wp = prec + prec / 4;
            break;
        }
    }

    if (C == NULL)
    {
        /* an empty entry, else the least recently used */
        C = gamma_jet_cache;
        for (i = 0; i < GAMMA_JET_CACHE_SIZE; i++)
        {
            if (gamma_jet_cache[i].len == 0)
            {
                C = gamma_jet_cache + i;
                break;
            }
            if (gamma_jet_cache[i].used < C->used)
                C = gamma_jet_cache + i;
        }

        if (C->len != len)
        {
            if (C->len != 0)
                _arb_vec_clear(C->v, C->len);
            else
                fmpq_init(C->a);
            C->v = _arb_vec_init(len);
            C->len = len;
        }
        fmpq_set(C->a, a);
        C->used = gamma_jet_cache_clock;
    }

    if (len == 1)
        arb_gamma_fmpq(C->v, a, wp);
    else
        _arb_hypgeom_gamma_fmpq_jet(C->v, a, len, wp);
    C->prec = wp;
    _arb_vec_set_round(res, C->v, len, prec);
}

/* The bits which the regularized jets of Gamma(s + e, z) and gamma(s + e,
   z) in e (real s, z > 0, len terms) need beyond those of the
   unregularized jet, which the kernels compute: about the size of
   log(z)^k and of the jet of 1/Gamma(s + e).  (Not the cancellation of
   Q close to 1 for z < s, by -log2 P(s, z), nor of P close to 1 for z > s,
   by -log2 Q(s, z): that only makes the higher coefficients, of the size
   of the other function, accurate relative to themselves, where the jets
   are accepted with an accuracy against the largest coefficient, as for
   the DFT fallback (_acb_hypgeom_jet_accepted); P(s + e, z) for s = 0.75
   to 10.5, z = 150, len 3, at 256 bits took 360 us with them, against 60
   for gamma*) */
slong
_acb_hypgeom_gamma_jet_regularized_bits(double s, double z, slong len,
    int regularized, int upper, slong prec)
{
    if (regularized == 0)
        return 0;

    return 10 + (slong) (2 * len * (2.0 + log2(1.0 + fabs(log(z))) + log2(1.0 + fabs(s))));
}

/* The Taylor steps of Gamma(a + e, z) (len >= 1 coefficients): G0 =
   the value at z0 (the truncation of z to start_bits bits) goes to the
   truncations of z of doubling lengths and then to z, adding the
   differences Gamma(a, z_1) - Gamma(a, z_0) (to the tolerance tol);
   logz0 = log(z0) for jets; z0 and logz0 are overwritten. */
static void
gamma_bb_fmpq_steps(arb_ptr G0, const fmpq_t a, arb_t z0, arb_t logz0, const arb_t z,
    const mag_t tol, slong start_bits, slong len, slong wp)
{
    arb_ptr G1;
    arb_t z1, e0, t;
    slong bits;

    if (arb_equal(z0, z))
        return;

    G1 = _arb_vec_init(len);
    arb_init(z1); arb_init(e0); arb_init(t);

    arb_neg(e0, z0);
    arb_exp(e0, e0, wp);

    for (bits = 2 * start_bits; bits < wp / 8 && !arb_equal(z0, z); bits *= 2)
    {
        bbr_trunc(z1, z, bits);
        if (arb_equal(z1, z0))
            continue;
        if (len == 1)
            _arb_gamma_upper_fmpq_step_bsplit(G1, a, z0, z1, G0, e0, tol, wp);
        else
            _arb_gamma_upper_fmpq_step_bsplit_jet(G1, a, z0, logz0, z1, G0, e0, tol, len, wp);
        arb_sub(t, z0, z1, wp);
        arb_exp(t, t, wp);
        arb_mul(e0, e0, t, wp);
        _arb_vec_swap(G0, G1, len);
        arb_swap(z0, z1);
        if (len > 1)
            arb_log(logz0, z0, wp);
    }

    if (!arb_equal(z0, z))
    {
        if (len == 1)
            _arb_gamma_upper_fmpq_step_bsplit(G1, a, z0, z, G0, e0, tol, wp);
        else
            _arb_gamma_upper_fmpq_step_bsplit_jet(G1, a, z0, logz0, z, G0, e0, tol, len, wp);
        _arb_vec_swap(G0, G1, len);
    }

    _arb_vec_clear(G1, len);
    arb_clear(z1); arb_clear(e0); arb_clear(t);
}

/*
    Gamma(a + e, z) (the jet in e of length len >= 1) for rational a and
    exact real z > 0 by the bit-burst algorithm: the start at the
    truncation z_0 of z (the expansion at infinity, the series at 0 as
    Gamma(a) - gamma(a, z_0), the singular series for nonpositive integer
    a, or for values the continued fraction), then Taylor steps to the
    truncations of z of doubling lengths (gamma_upper_fmpq_step_bsplit.c
    and its jet twin, as in acb_dirichlet/l_fmpq_afe_jet.c).  The
    tolerance is absolute, relative to the size of Gamma(a, z_0), with a
    margin for the jet coefficients, which are about log(z)^k / k! times
    smaller; the accuracy of each coefficient is checked.  Returns 0 if
    not applicable or short of the precision.
*/
static int
gamma_upper_bb_fmpq(arb_ptr res, const fmpq_t a, const arb_t z, slong len, slong prec)
{
    slong start_bits, wp, wpl, N, k, margin;
    arb_ptr G0, Ga;
    arb_t z0, t, logz0;
    mag_t err, tol;
    double m, zd, ad, lz;
    int singular, ok = 0;
    fmpq_t one;

    if (len < 1)
        return 0;

    if (!arb_is_exact(z) || !arb_is_positive(z)
        || arf_cmpabs_2exp_si(arb_midref(z), 60) >= 0
        || arf_cmpabs_2exp_si(arb_midref(z), -60) <= 0)
        return 0;
    /* (for jets, |a| up to 64 prec beyond 256: the start at z ~ |a| takes
       some |a| terms, Gamma(4.5 10^8 + e, ~ 5 10^8) at 623 bits, len 4,
       more than 10 minutes; Gamma(10000.25 + e, 0.8 s) at 1024 bits 2.2 ms
       against 4.3 ms, and at 2048 bits for s = 100000.25, z = 0.9 s 9.6
       against 19 ms, but from z ~ s 1.5 to 4 times slower: see gjet) */
    if (fmpz_bits(fmpq_numref(a)) > ACB_HYPGEOM_GAMMA_BB_SBITS(prec) || fmpz_bits(fmpq_denref(a)) > ACB_HYPGEOM_GAMMA_BB_SBITS(prec)
        || fabs(fmpq_get_d(a)) > 1e9
        || (len > 1 && fabs(fmpq_get_d(a)) > 256.0 && fabs(fmpq_get_d(a)) > 64.0 * prec))
        return 0;

    singular = fmpz_is_one(fmpq_denref(a)) && fmpz_sgn(fmpq_numref(a)) <= 0;
    if (singular && fmpz_cmp_si(fmpq_numref(a), -1000000) < 0)
        return 0;

    /* (a far left of the origin, where the expansion at infinity does not
       apply at z_0: the series at 0 has some |a| terms past the poles of
       1 / (a + 1)_k; Gamma(-8519679.94, 5.45 10^6) at 151 bits did not
       finish, the other methods take 2 ms) */
    if (fmpq_get_d(a) < -256.0
        && arf_get_d(arb_midref(z), ARF_RND_NEAR) < 2.0 * fabs(fmpq_get_d(a)) + prec)
        return 0;

    G0 = _arb_vec_init(len);
    Ga = _arb_vec_init(len + 1);
    arb_init(z0); arb_init(t); arb_init(logz0);
    mag_init(err); mag_init(tol);
    fmpq_init(one);

    /* (values: 32 bits where the start is the series at 0 with its
       cancellation of about z / log 2 bits, z ~ prec / 16 to prec / 2: 10
       to 15 percent less than with 64; 64 elsewhere, from 0.75 to 1.2
       times the cost with 32 or 128; jets: 32) */
    zd = arf_get_d(arb_midref(z), ARF_RND_NEAR);
    if (len == 1)
        start_bits = (prec >= 2048 && zd >= prec / 16.0 && zd <= prec / 2.0) ? 32 : 64;
    else
        start_bits = 32;
    while (arf_cmpabs_2exp_si(arb_midref(z), -start_bits / 4) < 0)
        start_bits *= 2;
    bbr_trunc(z0, z, start_bits);

    /* (for z of at most start_bits bits, z_0 = z: the start alone) */
    if (arb_is_zero(z0))
        goto cleanup;

    /* the size of Gamma(a, z_0): for z_0 >= max(8, 2 |a| + 2), z_0^(a-1)
       e^(-z_0) within a factor 1 + 2 |a - 1| / z_0 (DLMF 8.11(ii)),
       which saves the evaluation at 64 bits (Gamma(0, 25.6) at 256 bits
       0.089 against 0.045 ms with it); else that evaluation */
    zd = arf_get_d(arb_midref(z0), ARF_RND_NEAR);
    ad = fmpq_get_d(a);
    if (zd >= 8.0 && zd >= 2.0 * fabs(ad) + 2.0)
    {
        m = ((ad - 1.0) * log(zd) - zd) * 1.4426950408889634 - 4.0;
    }
    else
    {
        arb_set_fmpq(t, a, 64);
        {
            acb_t u, v;
            acb_init(u); acb_init(v);
            acb_set_arb(u, t);
            acb_set_arb(v, z0);
            acb_hypgeom_gamma_upper(u, u, v, 0, 64);
            arb_set(t, acb_realref(u));
            ok = acb_is_real(u) && arb_is_finite(t) && !arb_contains_zero(t);
            acb_clear(u); acb_clear(v);
        }
        if (!ok)
            goto cleanup;
        ok = 0;
        m = (double) arf_abs_bound_lt_2exp_si(arb_midref(t)) - 2.0;
    }

    /* (jets: log(z)^k / k! at most (e |log z| / k)^k, and the jet
       coefficients of Gamma(a + e) for the lower function) */
    if (len == 1)
    {
        margin = 0;
    }
    else
    {
        lz = fabs(log(zd));
        margin = 4 * len + 10;
        for (k = 1; k < len; k++)
            margin = FLINT_MAX(margin, (slong) (k * fmax(0.0, -log2(fmax(2.718281828 * (lz + 1.0) / k, 1e-300)))) + 4 * len + 10);
    }

    wp = prec + 10 + margin;
    mag_set_ui_2exp_si(tol, 1, (slong) m - wp);
    wpl = wp;

    if (len > 1)
        arb_log(logz0, z0, wp);

    /* (not the terminating expansion of a positive integer a far beyond
       z: its a terms grow first; Gamma(4456448, 18.75) at 348 bits took
       0.4 s by it, the series at z 21 terms) */
    if (fmpz_is_one(fmpq_denref(a)) && fmpz_sgn(fmpq_numref(a)) > 0 && ad > zd + 2.0 * wp + 100.0)
        N = -1;
    else if (len == 1)
        N = _arb_hypgeom_gamma_upper_fmpq_inf_choose_N(err, a, z0, tol);
    else
        N = _arb_hypgeom_gamma_upper_fmpq_inf_choose_N_jet(err, a, z0, tol, len);

    if (N != -1)
    {
        if (len == 1)
            _arb_hypgeom_gamma_upper_fmpq_inf_bsplit(G0, a, z0, N, wp);
        else
            _arb_hypgeom_gamma_upper_fmpq_inf_bsplit_jet(G0, a, z0, logz0, N, len, wp);
        for (k = 0; k < len; k++)
            arb_add_error_mag(G0 + k, err);
    }
    else
    {
        /* the series at 0 or, for values where it needs more than twice as
           many terms, the continued fraction (gamma_upper_cf_fmpq.c; its
           steps, 2 x 2 matrices, cost about twice the terms: at 4096 bits,
           Gamma(1/2, 1229) 0.40 against 0.81 ms, Gamma(1/2, 300) 1.1
           against 0.30 ms, Gamma(-1, 1000) 0.44 against 3.7 ms by the
           general code) */
        slong Ncf = (len == 1 && ad < 100.0) ? _acb_hypgeom_gamma_upper_cf_steps(zd, wp) : 0;
        slong n = singular ? -fmpz_get_si(fmpq_numref(a)) : 0;

        if (len == 1)
        {
            if (singular)
                N = _arb_hypgeom_gamma_upper_singular_si_choose_N(err, n, z0, tol);
            else
                N = _arb_hypgeom_gamma_lower_fmpq_0_choose_N(err, a, z0, tol);
        }

        /* (with the fixed-point series, _arb_hypgeom_gamma_lower_fmpq_0_bsplit_sum,
           the continued fraction only where it needs fewer than about
           0.3 N / 2 steps up to 512 bits, 0.4 N / 2 at 1024, 0.55 N / 2
           at 2048: Gamma(1/4, z) with z of 64 bits, at 256 bits z = 128
           the series 22 against 28 us, at 1024 bits z = 300 72 against
           115 us, z = 500 143 against 115; at 2048 bits z = 500 (32
           bits) 239 against 284 us) */
        double qc = 1.0;
        if (!singular && wp + fmax(0.0, -m) < _ARB_HYPGEOM_GAMMA_LOWER_SUM_FX_PREC(start_bits))
            qc = 0.3 + 0.125 * fmax(0.0, log2(prec / 512.0));

        if (len == 1 && Ncf > 0 && 2.0 * Ncf < qc * N && _acb_hypgeom_gamma_upper_cf_fmpq(G0, a, z0, wp))
        {
        }
        else if (singular)
        {
            /* the terms of the series of the limit grow to about z^n e^z / n!
               against the result of size e^-z z^(a-1) */
            wpl = wp + (slong) fmax(0.0, (zd + ad * log(zd)) * 1.4426950408889634 - m);
            if (len == 1)
            {
                _arb_hypgeom_gamma_upper_singular_si_bsplit(G0, n, z0, N, wpl);
            }
            else
            {
                arb_log(logz0, z0, wpl);
                fmpq_one(one);
                _arb_hypgeom_gamma_fmpq_jet(Ga, one, len + 1, wpl);
                N = _arb_hypgeom_gamma_upper_singular_si_choose_N_jet(err, n, z0, tol, len);
                _arb_hypgeom_gamma_upper_singular_si_bsplit_jet(G0, n, z0, logz0, N, Ga, len, wpl);
            }
            for (k = 0; k < len; k++)
                arb_add_error_mag(G0 + k, err);
        }
        else
        {
            /* Gamma(a) - gamma(a, z_0), cancelling by Gamma(a) / Gamma(a, z_0) */
            arb_gamma_fmpq(t, a, 64);
            if (!arb_is_finite(t) || arb_contains_zero(t))
                goto cleanup;
            wpl = wp + FLINT_MAX(0, arf_abs_bound_lt_2exp_si(arb_midref(t)) - (slong) m);
            if (len == 1)
            {
                _arb_hypgeom_gamma_lower_fmpq_0_bsplit(G0, a, z0, N, wpl);
                arb_add_error_mag(G0, err);
                gamma_jet_cached(t, a, 1, wpl);
                arb_sub(G0, t, G0, wp);
            }
            else
            {
                arb_log(logz0, z0, wpl);
                gamma_jet_cached(Ga, a, len, wpl);
                N = _arb_hypgeom_gamma_lower_fmpq_0_choose_N_jet(err, a, z0, tol, len);
                _arb_hypgeom_gamma_lower_fmpq_0_bsplit_jet(G0, a, z0, logz0, N, len, wpl);
                for (k = 0; k < len; k++)
                    arb_add_error_mag(G0 + k, err);
                _arb_vec_sub(G0, Ga, G0, len, wp);
            }
        }
    }

    if (!_arb_vec_is_finite(G0, len))
        goto cleanup;

    gamma_bb_fmpq_steps(G0, a, z0, logz0, z, tol, start_bits, len, wp);

    ok = _arb_vec_is_finite(G0, len);
    for (k = 0; k < len && ok; k++)
        ok = arb_rel_accuracy_bits(G0 + k) >= prec - 2;
    if (ok)
        for (k = 0; k < len; k++)
            arb_set_round(res + k, G0 + k, prec);

cleanup:
    _arb_vec_clear(G0, len);
    _arb_vec_clear(Ga, len + 1);
    arb_clear(z0); arb_clear(t); arb_clear(logz0);
    mag_clear(err); mag_clear(tol);
    fmpq_clear(one);
    return ok;
}

int
_acb_hypgeom_gamma_upper_bb_fmpq(arb_t res, const fmpq_t a, const arb_t z, slong prec)
{
    return gamma_upper_bb_fmpq(res, a, z, 1, prec);
}

int
_acb_hypgeom_gamma_upper_bb_fmpq_jet(arb_ptr res, const fmpq_t a, const arb_t z,
    slong len, slong prec)
{
    return gamma_upper_bb_fmpq(res, a, z, len, prec);
}

/*
    The lower function gamma(a + e, z) (the jet in e of length len >= 1)
    for rational a which is not a nonpositive integer and exact real
    z > 0, with the same kernels.  Where Gamma(a, z) is smaller than
    gamma(a, z) (z beyond the transition), gamma = Gamma(a + e) -
    Gamma(a + e, z), with the upper function only to the absolute
    accuracy needed; else the series at 0 at the truncation z_0 of z and
    the Taylor steps of the upper function, which add d = Gamma(a, z_1) -
    Gamma(a, z_0) to their input: with -gamma(a, z_0) as the input,
    -gamma(a, z_1) comes out.  The tolerance is relative to the size of
    gamma(a, z_0) (taken at 64 bits).  Returns 0 if not applicable or
    short of the precision.
*/
int
_acb_hypgeom_gamma_lower_bb_fmpq_jet(arb_ptr res, const fmpq_t a, const arb_t z,
    slong len, slong prec)
{
    slong start_bits, wp, N, k, margin;
    arb_ptr G0, U;
    arb_t z0, logz0;
    mag_t err, tol;
    double mu, ml, zd, lz;
    int ok = 0;

    if (len < 1)
        return 0;

    if (!arb_is_exact(z) || !arb_is_positive(z)
        || arf_cmpabs_2exp_si(arb_midref(z), 60) >= 0
        || arf_cmpabs_2exp_si(arb_midref(z), -60) <= 0)
        return 0;
    /* (|a| up to 4 prec beyond 256, as for the upper function) */
    if (fmpz_bits(fmpq_numref(a)) > ACB_HYPGEOM_GAMMA_BB_SBITS(prec) || fmpz_bits(fmpq_denref(a)) > ACB_HYPGEOM_GAMMA_BB_SBITS(prec)
        || fabs(fmpq_get_d(a)) > 1e9
        || (fabs(fmpq_get_d(a)) > 256.0 && fabs(fmpq_get_d(a)) > 4.0 * prec))
        return 0;
    if (fmpz_is_one(fmpq_denref(a)) && fmpz_sgn(fmpq_numref(a)) <= 0)
        return 0;

    G0 = _arb_vec_init(len);
    U = _arb_vec_init(len);
    arb_init(z0); arb_init(logz0);
    mag_init(err); mag_init(tol);

    /* the sizes of Gamma(a, z) and gamma(a, z) at 64 bits */
    {
        acb_t s, v, w;
        acb_init(s); acb_init(v); acb_init(w);
        arb_set_fmpq(acb_realref(s), a, 64);
        acb_set_arb(v, z);
        acb_set_round(v, v, 64);
        acb_hypgeom_gamma_upper(w, s, v, 0, 64);
        ok = acb_is_real(w) && arb_is_finite(acb_realref(w)) && !arb_contains_zero(acb_realref(w));
        mu = ok ? (double) arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(w))) : 0.0;
        acb_hypgeom_gamma_lower(w, s, v, 0, 64);
        ok = ok && acb_is_real(w) && arb_is_finite(acb_realref(w)) && !arb_contains_zero(acb_realref(w));
        ml = ok ? (double) arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(w))) : 0.0;
        acb_clear(s); acb_clear(v); acb_clear(w);
    }
    if (!ok)
        goto cleanup;
    ok = 0;

    zd = arf_get_d(arb_midref(z), ARF_RND_NEAR);
    lz = fabs(log(zd));

    /* (as for the upper jets: log(z)^k / k!, and the coefficients of
       Gamma(a + e)) */
    margin = (len == 1) ? 0 : 4 * len + 10;
    for (k = 1; k < len; k++)
        margin = FLINT_MAX(margin, (slong) (k * fmax(0.0, -log2(fmax(2.718281828 * (lz + 1.0) / k, 1e-300)))) + 4 * len + 10);
    wp = prec + 10 + margin;

    if (mu <= ml - 2)
    {
        /* gamma = Gamma(a + e) - Gamma(a + e, z), the latter to the
           absolute accuracy 2^(ml - wp) */
        slong wpu = FLINT_MAX(30, wp - (slong) (ml - mu) + 4);

        if (len == 1)
            ok = _acb_hypgeom_gamma_upper_bb_fmpq(U, a, z, wpu);
        else
            ok = _acb_hypgeom_gamma_upper_bb_fmpq_jet(U, a, z, len, wpu);
        if (!ok)
            goto cleanup;
        ok = 0;

        gamma_jet_cached(G0, a, len, wp + 4);
        _arb_vec_sub(G0, G0, U, len, wp);
    }
    else
    {
        start_bits = (len == 1) ? 64 : 32;
        while (arf_cmpabs_2exp_si(arb_midref(z), -start_bits / 4) < 0)
            start_bits *= 2;
        bbr_trunc(z0, z, start_bits);
        if (arb_is_zero(z0))
            goto cleanup;

        mag_set_ui_2exp_si(tol, 1, (slong) ml - 2 - wp);

        arb_log(logz0, z0, wp);
        if (len == 1)
        {
            N = _arb_hypgeom_gamma_lower_fmpq_0_choose_N(err, a, z0, tol);
            _arb_hypgeom_gamma_lower_fmpq_0_bsplit(G0, a, z0, N, wp);
            arb_add_error_mag(G0, err);
        }
        else
        {
            N = _arb_hypgeom_gamma_lower_fmpq_0_choose_N_jet(err, a, z0, tol, len);
            _arb_hypgeom_gamma_lower_fmpq_0_bsplit_jet(G0, a, z0, logz0, N, len, wp);
            for (k = 0; k < len; k++)
                arb_add_error_mag(G0 + k, err);
        }

        if (N < 0 || !_arb_vec_is_finite(G0, len))
            goto cleanup;

        /* -gamma(a, z_0) into the steps of Gamma(a, z) */
        _arb_vec_neg(G0, G0, len);
        gamma_bb_fmpq_steps(G0, a, z0, logz0, z, tol, start_bits, len, wp);
        _arb_vec_neg(G0, G0, len);
    }

    ok = _arb_vec_is_finite(G0, len);
    for (k = 0; k < len && ok; k++)
        ok = arb_rel_accuracy_bits(G0 + k) >= prec - 2;
    if (ok)
        for (k = 0; k < len; k++)
            arb_set_round(res + k, G0 + k, prec);

cleanup:
    _arb_vec_clear(G0, len);
    _arb_vec_clear(U, len);
    arb_clear(z0); arb_clear(logz0);
    mag_clear(err); mag_clear(tol);
    return ok;
}

int
_acb_hypgeom_gamma_lower_bb_fmpq(arb_t res, const fmpq_t a, const arb_t z, slong prec)
{
    return _acb_hypgeom_gamma_lower_bb_fmpq_jet(res, a, z, 1, prec);
}

/*
    Ei(x) = -Re Gamma(0, -x) for exact real x > 0 by the bit-burst algorithm
    along the negative real axis.  There Gamma(0, z) = -Ei(-z) -+ i pi has
    a constant imaginary part, so that its real part satisfies the same
    equation and is stepped by the same real Taylor steps (at an integer a
    they need no branch of z^(a-1), and their bound takes |z|).  The start
    at the truncation z_0 = -x_0 of z = -x is the series -gamma - log x_0
    - sum_{k>=1} x_0^k / (k k!), whose terms are positive; then the steps
    to the truncations of doubling lengths.  The tolerance is absolute,
    relative to the size of Ei(x_0) at 64 bits (Ei has a zero at
    0.3725...; near it the estimate tightens the tolerance, and at it
    this fails).  For x up to about 4 prec: beyond, the terms of the
    start grow to e^x.  Returns 0 if not applicable or short of the
    precision.
*/
int
_acb_hypgeom_ei_bb(arb_t res, const arb_t x, slong prec)
{
    slong start_bits, wp, N;
    arb_t z, z0, G0, t;
    mag_t err, tol;
    fmpq_t a;
    double m;
    int ok = 0;

    if (!arb_is_exact(x) || !arb_is_positive(x)
        || arf_cmpabs_2exp_si(arb_midref(x), -60) <= 0
        || arf_cmp_si(arb_midref(x), 4 * prec + 64) > 0)
        return 0;

    arb_init(z); arb_init(z0); arb_init(G0); arb_init(t);
    mag_init(err); mag_init(tol);
    fmpq_init(a);

    arb_neg(z, x);

    start_bits = 64;
    while (arf_cmpabs_2exp_si(arb_midref(x), -start_bits / 4) < 0)
        start_bits *= 2;
    bbr_trunc(z0, z, start_bits);

    /* (x of at most start_bits bits, z_0 = z: the start alone) */
    if (arb_is_zero(z0))
        goto cleanup;

    /* the size of Ei(x_0) */
    {
        acb_t u;
        acb_init(u);
        arb_neg(acb_realref(u), z0);
        acb_hypgeom_ei(u, u, 64);
        ok = arb_is_finite(acb_realref(u)) && !arb_contains_zero(acb_realref(u));
        if (ok)
            m = (double) arf_abs_bound_lt_2exp_si(arb_midref(acb_realref(u))) - 2.0;
        acb_clear(u);
        if (!ok)
            goto cleanup;
        ok = 0;
    }

    wp = prec + 10;
    mag_set_ui_2exp_si(tol, 1, (slong) m - wp);

    N = _arb_hypgeom_gamma_upper_singular_si_choose_N(err, 0, z0, tol);
    _arb_hypgeom_gamma_upper_singular_si_bsplit(G0, 0, z0, N, wp);
    arb_add_error_mag(G0, err);

    if (!arb_is_finite(G0))
        goto cleanup;

    gamma_bb_fmpq_steps(G0, a, z0, t, z, tol, start_bits, 1, wp);

    arb_neg(G0, G0);
    ok = arb_is_finite(G0) && arb_rel_accuracy_bits(G0) >= prec - 2;
    if (ok)
        arb_set_round(res, G0, prec);

cleanup:
    arb_clear(z); arb_clear(z0); arb_clear(G0); arb_clear(t);
    mag_clear(err); mag_clear(tol);
    fmpq_clear(a);
    return ok;
}

/*
    h(w) = int_0^w t^(a-1) e^t dt = w^a / a sum_k (a)_k / (a + 1)_k w^k / k!
    for rational a > 0 and exact w > 0, which is gamma(a, z) e^(-i pi a)
    on the negative real axis z = w e^(i pi) (erfi(x) = h(x^2) / sqrt(pi)
    for a = 1/2), by the bit-burst algorithm: the start at the truncation
    w_0 of w is the series (positive terms, by binary splitting); the steps
    to the truncations of doubling lengths are the real Taylor steps of
    Gamma(a, z) at z_0 = -w_0, where the increment has the constant phase
    of z^(a-1) and its real factor is w_0^(a-1) e^(w_0)
    (_arb_gamma_upper_fmpq_step_bsplit_p; the disk of its bound avoids
    0).  The tolerance is absolute, relative to an estimate of h(w_0) by
    its largest term.  For w up to about 4 prec.  Returns 0 if not
    applicable or short of the precision.
*/
int
_acb_hypgeom_gamma_lower_negaxis_bb(arb_t res, const fmpq_t a, const arb_t w, slong prec)
{
    slong start_bits, wp, N, k, bits;
    arb_t z, z0, z1, w0, h0, h1, t, P, e0;
    mag_t err, tol, term, u;
    fmpq_t b[2];
    double ad, wd, m, lt;
    int ok = 0;

    if (!arb_is_exact(w) || !arb_is_positive(w) || fmpq_sgn(a) <= 0
        || fmpz_bits(fmpq_numref(a)) > 64 || fmpz_bits(fmpq_denref(a)) > 64
        || fmpq_cmp_ui(a, 1000) > 0
        || arf_cmpabs_2exp_si(arb_midref(w), -60) <= 0
        || arf_cmp_si(arb_midref(w), 4 * prec + 64) > 0)
        return 0;

    arb_init(z); arb_init(z0); arb_init(z1); arb_init(w0); arb_init(h0); arb_init(h1);
    arb_init(t); arb_init(P); arb_init(e0);
    mag_init(err); mag_init(tol); mag_init(term); mag_init(u);
    fmpq_init(b[0]); fmpq_init(b[1]);

    arb_neg(z, w);
    start_bits = 64;
    while (arf_cmpabs_2exp_si(arb_midref(w), -start_bits / 4) < 0)
        start_bits *= 2;
    bbr_trunc(z0, z, start_bits);
    arb_neg(w0, z0);

    /* (z0 rounds down: w_0 >= w > 0) */
    ad = fmpq_get_d(a);
    wd = arf_get_d(arb_midref(w0), ARF_RND_NEAR);

    /* log2 of the largest term of h(w_0), below h(w_0) */
    k = (slong) fmax(0.0, floor(wd));
    m = (ad * log(wd) + k * log(wd) - lgamma(k + 1.0) - log(ad + k)) * 1.4426950408889634 - 4.0;

    wp = prec + 10;
    mag_set_ui_2exp_si(tol, 1, (slong) m - wp);

    /* the start: N terms, then the tail after the term N, whose ratio is
       at most w_0 / (N + 1) <= 1/2 for N >= 2 w_0 */
    arb_get_mag(u, w0);
    lt = ad * log(wd);
    for (N = 1; ; N++)
    {
        /* log of w^(a+N) / (N! (a + N)) */
        double l = lt + N * log(wd) - lgamma(N + 1.0) - log(ad + N);
        if (N >= 2 * wd + 2 && l * 1.4426950408889634 < m - wp - 2)
            break;
    }
    /* rigorous: term_N = w^(a + N) / (N! (a + N)), tail <= 2 term_N */
    mag_pow_ui(term, u, N);
    mag_rfac_ui(err, N);
    mag_mul(term, term, err);
    mag_div_ui(term, term, (ulong) (ad + N));
    arb_pow_fmpq(t, w0, a, 64);
    arb_get_mag(err, t);
    mag_mul(term, term, err);
    mag_mul_2exp_si(err, term, 1);

    /* sum_k (a)_k / ((a + 1)_k (1)_k) w_0^k */
    fmpq_add_ui(b[0], a, 1);
    fmpq_one(b[1]);
    arb_hypgeom_sum_fmpq_arb_bs(h0, a, 1, b[0], 2, w0, 0, N, wp);
    arb_pow_fmpq(t, w0, a, wp);
    arb_mul(h0, h0, t, wp);
    arb_div_fmpz(h0, h0, fmpq_numref(a), wp);
    arb_mul_fmpz(h0, h0, fmpq_denref(a), wp);
    arb_add_error_mag(h0, err);

    if (!arb_is_finite(h0))
        goto cleanup;

    /* the steps; e0 = e^(w_0) */
    arb_exp(e0, w0, wp);
    fmpq_sub_ui(b[0], a, 1);

    for (bits = 2 * start_bits; ; bits *= 2)
    {
        int last = !(bits < wp / 8);

        if (arb_equal(z0, z))
            break;
        if (last)
            arb_set(z1, z);
        else
            bbr_trunc(z1, z, bits);
        if (!arb_equal(z1, z0))
        {
            /* P = w_0^(a-1) e^(w_0) */
            arb_pow_fmpq(P, w0, b[0], wp);
            arb_mul(P, P, e0, wp);
            _arb_gamma_upper_fmpq_step_bsplit_p(h1, a, z0, z1, h0, P, tol, wp);
            arb_swap(h0, h1);
            /* e^(w_1) = e^(w_0) e^(z_0 - z_1) */
            arb_sub(t, z0, z1, wp);
            arb_exp(t, t, wp);
            arb_mul(e0, e0, t, wp);
            arb_swap(z0, z1);
            arb_neg(w0, z0);
        }
        if (last)
            break;
    }

    ok = arb_is_finite(h0) && arb_rel_accuracy_bits(h0) >= prec - 2;
    if (ok)
        arb_set_round(res, h0, prec);

cleanup:
    arb_clear(z); arb_clear(z0); arb_clear(z1); arb_clear(w0); arb_clear(h0); arb_clear(h1);
    arb_clear(t); arb_clear(P); arb_clear(e0);
    mag_clear(err); mag_clear(tol); mag_clear(term); mag_clear(u);
    fmpq_clear(b[0]); fmpq_clear(b[1]);
    return ok;
}
