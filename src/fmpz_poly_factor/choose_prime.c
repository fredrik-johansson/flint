/*
    Copyright (C) 2026 Fredrik Johansson
    Copyright (C) 2026 Xuda Ye
    Copyright (C) 2026 Zhihan Zhang

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "ulong_extras.h"
#include "nmod_poly.h"
#include "nmod_poly_factor.h"
#include "fmpz.h"
#include "fmpz_poly.h"
#include "fmpz_poly_factor.h"
#include "fpf_prof.h"
#include "thread_support.h"
#include <stdlib.h>

/* extra primes pay off when n (H + 64) exceeds this (H: coefficient bits) */
#define LIFT_COST_EXTRA_PRIMES 32768.0

/* primes grow geometrically after failures up to this size */
#define CHOOSE_PRIME_COUNT_MAX_N 160

/* experimental: where the byte DDF by Frobenius matrix and byte gcds beats
   both the word DDF and the byte Berlekamp band (x86-64, AVX2) */

/* approximate log2 of the Mignotte bound without the factor lc (doubles) */
static double
_approx_mignotte_bits(const fmpz_poly_t f)
{
    slong n = fmpz_poly_degree(f), i, j, e, emax = WORD_MIN;
    double s = 0.0, lnorm, llc, best = 0.0;

    for (i = 0; i <= n; i++)
        if (!fmpz_is_zero(f->coeffs + i))
            emax = FLINT_MAX(emax, (slong) fmpz_bits(f->coeffs + i));
    for (i = 0; i <= n; i++)
    {
        double m;
        if (fmpz_is_zero(f->coeffs + i))
            continue;
        m = fmpz_get_d_2exp(&e, f->coeffs + i);
        s += ldexp(m * m, 2 * (e - emax));
    }
    lnorm = emax + 0.5 * log2(s);
    {
        double m = fmpz_get_d_2exp(&e, fmpz_poly_lead(f));
        llc = e + log2(fabs(m));
    }
    for (j = 0; j <= n - 1; j++)
    {
        double lb1 = (lgamma(n) - lgamma(j + 1.0) - lgamma(n - j)) / log(2.0) + lnorm;
        double lb2 = (j >= 1) ? (lgamma(n) - lgamma((double) j) - lgamma(n - j + 1.0)) / log(2.0) + llc : -1e300;
        double hi = FLINT_MAX(lb1, lb2), lo = FLINT_MIN(lb1, lb2);
        double v = hi + log2(1.0 + exp2(lo - hi));
        best = FLINT_MAX(best, v);
    }
    return best - llc;
}

/* precision of the trace certificate with K = 1 (see factor_ladder.c):
   bits lc + Fujiwara root bound + log n + margin */
static slong
_approx_cert_bits(const fmpz_poly_t f)
{
    slong n = fmpz_poly_degree(f), k, lb = fmpz_bits(fmpz_poly_lead(f)), R = 0;
    for (k = 1; k <= n; k++)
    {
        const fmpz * c = f->coeffs + n - k;
        if (!fmpz_is_zero(c))
        {
            slong b = ((slong) fmpz_bits(c) - lb + k) / k + 2;
            R = FLINT_MAX(R, b);
        }
    }
    return lb + R + FLINT_BIT_COUNT(n) + 26;
}

/* experimental: word-packed GF(2) / bitsliced GF(3) */
static int
_packed_is_fast(ulong p, slong n)
{
    if (p == 2)
        return n >= 1 && n <= 255;
    if (p == 3)
        return n >= 1 && n <= 48;
    return 0;
}

/* experimental: FPF_NO_WIDE disables the byte Berlekamp for 13 < p */
static int
_cp_bk_is_fast(ulong p, slong n)
{
    if (p > NMOD_POLY_FACTOR_BERLEKAMP_U8_MAX_P && getenv("FPF_NO_WIDE"))
        return 0;
    return _nmod_poly_factor_berlekamp_u8_is_fast(p, n);
}

static int
_u8_small_ddf_is_fast(ulong p, slong n)
{
    if (p > 127 || n < 2)
        return 0;
    if (p <= 3)
        return n <= 72;
    if (p <= 7)
        return n <= 192;
    if (p <= 13)
        return n <= 192;
    return getenv("FPF_NO_WIDE") ? n <= 512 : n < 448;
}

static void
_cp_ddf_dispatch(nmod_poly_factor_t ddf, slong ** degs, const nmod_poly_t t,
                 ulong p, slong n, int use_packed, int use_small, flint_rand_t state)
{
    if (use_packed && _packed_is_fast(p, n))
        _nmod_poly_factor_distinct_deg_packed(ddf, degs, t);
    else if (use_small && _u8_small_ddf_is_fast(p, n))
        _nmod_poly_factor_distinct_deg_u8_small(ddf, degs, t);
    else if (_cp_bk_is_fast(p, n))
        _nmod_poly_factor_berlekamp_u8_ddf(ddf, degs, t, state);
    else
        nmod_poly_factor_distinct_deg(ddf, t, degs);
}

static double
_cp_ddf_scale(void)
{
    const char * s = getenv("FPF_DDF_SCALE");
    return s ? atof(s) : 1.0;
}

static double
_cp_ddf_cost(ulong p, slong n, int use_small)
{
    if (p < 13)
        return _cp_ddf_scale() * 1.2 * n * (double) n;
    if (use_small && _u8_small_ddf_is_fast(p, n))
        return _cp_ddf_scale() * 1.0 * n * (double) n;
    if (_cp_bk_is_fast(p, n))
        return _cp_ddf_scale() * 0.09 * pow((double) n, 2.5);
    return _cp_ddf_scale() * 0.15 * pow((double) n, 2.5);
}

/* experimental: examination of several primes in parallel (large degrees) */
#define CP_PAR_MAX 8
#define CP_PAR_MIN_N 192

typedef struct
{
    ulong p;
    int sq;
    int want;           /* compute the DDF (phase 2) */
    nmod_poly_t t;
    nmod_poly_factor_t ddf;
    slong * degs;
}
_cp_entry;

typedef struct
{
    const fmpz_poly_struct * f;
    _cp_entry * e;
    int use_packed, use_small;
}
_cp_arg;

static void _cp_ddf_dispatch(nmod_poly_factor_t ddf, slong ** degs, const nmod_poly_t t,
                             ulong p, slong n, int use_packed, int use_small, flint_rand_t state);

static void
_cp_worker(slong i, void * varg)
{
    _cp_arg * arg = varg;
    _cp_entry * e = arg->e + i;
    const fmpz_poly_struct * f = arg->f;
    slong n = fmpz_poly_degree(f);
    ulong p = e->p;

    /* phase 1: reduction and squarefree test */
    fmpz_poly_get_nmod_poly(e->t, f);
    e->sq = (arg->use_small && p <= 127 && n >= 64) ? _nmod_poly_is_squarefree_u8_small(e->t)
                                                   : nmod_poly_is_squarefree(e->t);
}

static void
_cp_worker2(slong i, void * varg)
{
    _cp_arg * arg = varg;
    _cp_entry * e = arg->e + i;
    slong n = fmpz_poly_degree(arg->f);
    flint_rand_t state;

    /* phase 2: distinct-degree factorisation of the wanted images */
    if (e->want)
    {
        nmod_poly_make_monic(e->t, e->t);
        flint_rand_init(state);
        flint_rand_set_seed(state, e->p, e->p + 1);
        _cp_ddf_dispatch(e->ddf, &e->degs, e->t, e->p, n, arg->use_packed, arg->use_small, state);
        flint_rand_clear(state);
    }
}

#define CHOOSE_PRIME_JUMP_LIMIT (UWORD(1) << (FLINT_BITS / 2 + 8))

/*
    Choose a prime p for factoring the primitive squarefree polynomial f
    (degree n >= 4) and set fac to the factorisation of f mod p (monic,
    irreducible factors).

    Candidate primes p = 2, 3, 5, ... must preserve the degree, give a
    nonzero constant term and a squarefree image. For each candidate only
    the distinct-degree factorisation is computed; its degree pattern is
    intersected into the subset-sum set Z. If Z shows that f must be
    irreducible, return 1 (fac is then undefined). Otherwise the prime with
    the fewest local factors is split by equal-degree factorisation and 0
    is returned.

    If kfixed > 0, exactly kfixed candidates are examined (unless
    irreducibility is proven earlier). Otherwise the number is chosen by
    cost: few primes when the degree is large compared to the coefficient
    size (a DDF then costs more than certifying by lifting), and more
    primes, up to 8, while lifting is expensive and the degree set keeps
    shrinking, or when the best image has anomalously many local factors,
    all of the same degree.
*/
int
_fmpz_poly_factor_choose_prime(nmod_poly_factor_t fac, ulong * pp,
                zassenhaus_prune_t Z, const fmpz_poly_t f, slong kfixed)
{
    const slong n = f->length - 1;
    slong kbase, kmax, ngood = 0, best_r = WORD_MAX;
    slong prev_size = n - 1, i, j, failures = 0, coeff_failures = 0;
    slong H = FLINT_ABS(fmpz_poly_max_bits(f));
    ulong p = 1, best_p = 0;
    slong * degs, * best_degs;
    nmod_poly_factor_t ddf, best;
    flint_rand_t state;
    int res = 0;

    int newpol = (kfixed <= 0) && !getenv("FPF_OLDPRIME");
    int use_count = (getenv("FPF_U8COUNT") != NULL), best_is_count = 0;
    int use_small = !getenv("FPF_NO_U8SMALL");
    int use_packed = !getenv("FPF_NO_PACKED");
    int use_count3 = !getenv("FPF_NO_COUNT3");
    nmod_poly_t best_img;
    double ddf_est = 0, lift_est = -1;
    slong est_r = -1, cld_bits = 0, mig_bits = 0, cert_bits = 0;
    int use_cert_est = !getenv("FPF_NO_CERT_EST");
    double last_rec_est = -1.0;
    double rec_nr = getenv("FPF_REC_NR") ? atof(getenv("FPF_REC_NR")) : 40.0;
    _cp_entry cache[CP_PAR_MAX], * cur = NULL;
    slong ncache = 0, nbatch = 1;
    int par;

    if (kfixed > 0)
    {
        kbase = kmax = kfixed;
    }
    else
    {
        kbase = (slong) ceil(2.0 * (H + 64) / n);
        kbase = FLINT_MAX(kbase, 1);
        kbase = FLINT_MIN(kbase, 3);
        if (getenv("FPF_KBASE") && n <= 128)
            kbase = FLINT_MIN(kbase, atol(getenv("FPF_KBASE")));
        /* very large coefficients: lifting is expensive and a DDF is
           cheap, so search longer for an irreducibility certificate */
        kmax = (H >= 8 * n) ? 16 : 8;
        if (getenv("FPF_KMAX"))
            kmax = FLINT_MIN(kmax, atol(getenv("FPF_KMAX")));
    }

    par = (n >= CP_PAR_MIN_N && flint_get_num_threads() > 1 && !getenv("FPF_NO_PARPRIME")
           && !use_count);
    nbatch = FLINT_MIN(CP_PAR_MAX, flint_get_num_threads());
    flint_rand_init(state);
    degs = flint_malloc((n + 1) * sizeof(slong));
    best_degs = flint_malloc((n + 1) * sizeof(slong));
    nmod_poly_factor_init(best);
    nmod_poly_init(best_img, 2);

    /*
        The loop ends: only the finitely many primes dividing the leading
        coefficient, the constant term or the discriminant of f are
        inadmissible.
    */
    while (ngood < kmax)
    {
        nmod_poly_t t;
        slong rp, size;

        p = n_nextprime(p, 0);

        /*
            Inadmissible primes come in runs: many low-degree factors
            collide modulo small primes, and a leading coefficient or
            constant term may be divisible by all small primes (a
            primorial, say). After consecutive failures (3 for
            squarefreeness, 16 for the coefficients), jump geometrically
            instead of scanning consecutive primes (an isolated failure is
            just bad luck, and larger primes make the DDF more expensive).
            The leading and constant coefficients are checked first, which
            costs much less than reducing f.
        */
        if (fmpz_fdiv_ui(fmpz_poly_lead(f), p) == 0 ||
            fmpz_fdiv_ui(f->coeffs + 0, p) == 0)
        {
            if (++coeff_failures >= 16 && p < CHOOSE_PRIME_JUMP_LIMIT)
                p = 2 * p;
            continue;
        }
        coeff_failures = 0;

        nmod_poly_init(t, p);

        cur = NULL;
        for (j = 0; j < ncache && cur == NULL; j++)
            if (cache[j].p == p)
                cur = cache + j;
        /* batches only while at least two more primes will certainly be
           examined (the cost cap may stop after any prime beyond kbase) */
        if (par && cur == NULL && kbase - ngood >= 2 &&
            !(last_rec_est > 0 && ngood >= 1 &&
              (ngood + 2) * _cp_ddf_cost(p, n, use_small) > last_rec_est))
        {
            /* find p in the cache, else examine a batch of the next primes
               (skipping those dividing lc(f) f(0)) in parallel */
            for (j = 0; j < ncache; j++)
                if (cache[j].p == p)
                    cur = cache + j;
            if (cur == NULL)
            {
                _cp_arg arg;
                ulong q = p;
                for (j = 0; j < ncache; j++)
                {
                    nmod_poly_factor_clear(cache[j].ddf);
                    nmod_poly_clear(cache[j].t);
                    flint_free(cache[j].degs);
                }
                ncache = 0;
                while (ncache < FLINT_MIN(nbatch, kbase - ngood))
                {
                    if (ncache > 0)
                    {
                        q = n_nextprime(q, 0);
                        /* only primes of similar cost (the cap may skip a
                           much more expensive one) */
                        if (_cp_ddf_cost(q, n, use_small) > 2.0 * _cp_ddf_cost(p, n, use_small))
                            break;
                        if (fmpz_fdiv_ui(fmpz_poly_lead(f), q) == 0 ||
                            fmpz_fdiv_ui(f->coeffs + 0, q) == 0)
                            continue;
                    }
                    cache[ncache].p = q;
                    cache[ncache].sq = 0;
                    cache[ncache].want = 0;
                    nmod_poly_init(cache[ncache].t, q);
                    nmod_poly_factor_init(cache[ncache].ddf);
                    cache[ncache].degs = flint_malloc((n + 1) * sizeof(slong));
                    ncache++;
                }
                arg.f = f;
                arg.e = cache;
                arg.use_packed = use_packed;
                arg.use_small = use_small;
                flint_parallel_do(_cp_worker, &arg, ncache, 0, FLINT_PARALLEL_STRIDED);
                /* the main loop jumps after 3 consecutive non-squarefree
                   images: factor only images it will certainly reach */
                {
                    slong fl = failures, nw = 0;
                    for (j = 0; j < ncache; j++)
                    {
                        if (cache[j].sq)
                        {
                            cache[j].want = 1;
                            nw++;
                            fl = 0;
                        }
                        else if (++fl >= 3)
                        {
                            slong j3;
                            for (j3 = j + 1; j3 < ncache; j3++)
                            {
                                nmod_poly_factor_clear(cache[j3].ddf);
                                nmod_poly_clear(cache[j3].t);
                                flint_free(cache[j3].degs);
                            }
                            ncache = j + 1;   /* drop the rest */
                            break;
                        }
                    }
                    if (nw > 0)
                        flint_parallel_do(_cp_worker2, &arg, ncache, 0, FLINT_PARALLEL_STRIDED);
                }
                if (getenv("FPF_TRACE"))
                {
                    flint_printf("    [batch]");
                    for (j = 0; j < ncache; j++)
                        flint_printf(" p %wu sq %d r %wd;", cache[j].p, cache[j].sq, cache[j].ddf->num);
                    flint_printf("\n");
                }
                cur = cache + 0;
            }
        }
        if (cur == NULL)
            fmpz_poly_get_nmod_poly(t, f);

        if (!(cur != NULL ? cur->sq :
              (use_packed && _packed_is_fast(p, n)) ? _nmod_poly_is_squarefree_packed(t) :
              (use_small && p <= 127 && n >= 64) ? _nmod_poly_is_squarefree_u8_small(t)
                                                 : nmod_poly_is_squarefree(t)))
        {
            nmod_poly_clear(t);
            if (++failures >= 3 && p < CHOOSE_PRIME_JUMP_LIMIT)
                p = 2 * p;
            continue;
        }
        failures = 0;

        /* experimental: the cap below assumed the next prime cheap; check
           again with the actual prime */
        if (last_rec_est > 0 && ngood >= 1 && !getenv("FPF_NO_RECAP"))
        {
            double est = _cp_ddf_cost(p, n, use_small);
            if ((ngood + 1) * est > last_rec_est)
            {
                if (getenv("FPF_TRACE"))
                    flint_printf("    [cap] skip p %wu: est %.0f\n", p, est);
                nmod_poly_clear(t);
                break;
            }
        }

        if (cur == NULL)
            nmod_poly_make_monic(t, t);
        ngood++;

        /* experimental: for small degrees and p <= 13 only count the
           factors (rank of the byte Berlekamp matrix); the degrees are
           computed for the chosen prime only */
        if (use_count && p <= 13 && n <= CHOOSE_PRIME_COUNT_MAX_N && H <= n)
        {
            rp = _nmod_poly_factor_berlekamp_u8_count(t);
            if (rp == 1)
            {
                nmod_poly_clear(t);
                res = 1;
                goto cleanup;
            }
            if (rp <= best_r)
            {
                nmod_poly_clear(best_img);
                nmod_poly_init_mod(best_img, t->mod);
                nmod_poly_set(best_img, t);
                best_r = rp;
                best_p = p;
                best_is_count = 1;
            }
            nmod_poly_clear(t);
            size = prev_size;
            goto next_prime;
        }

        /* experimental: for p = 3 a byte Berlekamp count first detects
           irreducible images cheaply */
        if (use_count3 && p == 3 && n <= 160 && _nmod_poly_factor_berlekamp_u8_count(t) == 1)
        {
            nmod_poly_clear(t);
            res = 1;
            goto cleanup;
        }

        nmod_poly_factor_init(ddf);
#ifdef FPF_PROF
        double fpf_c0 = fpf_now();
#endif
        if (cur != NULL)
        {
            nmod_poly_factor_swap(ddf, cur->ddf);
            for (j = 0; j < ddf->num; j++)
                degs[j] = cur->degs[j];
        }
        else
        {
            /* the same seed as in the parallel batches, so that the
               result does not depend on the number of threads */
            flint_rand_t st2;
            flint_rand_init(st2);
            flint_rand_set_seed(st2, p, p + 1);
            _cp_ddf_dispatch(ddf, &degs, t, p, n, use_packed, use_small, st2);
            flint_rand_clear(st2);
        }
        nmod_poly_clear(t);

#ifdef FPF_PROF
        if (getenv("FPF_TRACE"))
        {
            slong rr = 0;
            for (j = 0; j < ddf->num; j++) rr += (ddf->p[j].length - 1) / degs[j];
            flint_printf("    [prime] n %wd p %wu r %wd ddf %.2f ms\n", n, p, rr, 1e3 * (fpf_now() - fpf_c0));
        }
#endif
        rp = 0;
        zassenhaus_prune_start_add_factors(Z);
        for (j = 0; j < ddf->num; j++)
        {
            slong cnt = (ddf->p[j].length - 1) / degs[j];
            zassenhaus_prune_add_factor(Z, degs[j], cnt);
            rp += cnt;
        }
        zassenhaus_prune_end_add_factors(Z);

        if (rp == 1 || zassenhaus_prune_must_be_irreducible(Z))
        {
            nmod_poly_factor_clear(ddf);
            res = 1;
            goto cleanup;
        }

        if (rp <= best_r)
        {
            nmod_poly_factor_swap(best, ddf);
            for (j = 0; j < best->num; j++)
                best_degs[j] = degs[j];
            best_r = rp;
            best_p = p;
            best_is_count = 0;
        }
        nmod_poly_factor_clear(ddf);

        size = 0;
        for (i = 1; i < n; i++)
            size += Z->pos_degs[i];

next_prime:

        /* with a large leading coefficient the trace-based block search
           cannot help, so recombination of many local factors is lattice
           based and its cost grows quickly with r: look at least at three
           primes for an image with fewer factors */
        if (kfixed <= 0 && kbase < 3 && best_r > 16 &&
                fmpz_bits(fmpz_poly_lead(f)) > 20)
            kbase = 3;
        /* conversely, when many primes had to be skipped (typical of
           products of many factors) the images are expensive to factor
           and their numbers of factors are similar; with a small leading
           coefficient the block search handles the recombination */
        else if (kfixed <= 0 && ngood == 1 && p > 64 && n >= 256 &&
                fmpz_bits(fmpz_poly_lead(f)) <= 20)
            kbase = 1;

        if (ngood >= kbase && kfixed <= 0)
        {
            /* extra primes only pay off when lifting is expensive */
            int costly = ((double) n * (H + 64) >= LIFT_COST_EXTRA_PRIMES);
            int shrinking = costly && (((size < prev_size) && (H >= n)) ||
                                       (H >= 8 * n && size > 0));
            /* experimental: with few local factors the trace certificate
               proves irreducibility after lifting only to about
               bits(lc) + root bound, so a degree certificate is not worth
               many more primes when that is much less than H */
            if (shrinking && best_r <= 20 && !getenv("FPF_NO_CERTSTOP"))
            {
                if (cert_bits <= 0)
                    cert_bits = _approx_cert_bits(f);
                if (4 * cert_bits < H)
                    shrinking = 0;
            }
            int anomalous = 0;

            /* many local factors all of the same degree >= 2 suggests an
               unlucky prime (e.g. f built to split into quadratics modulo
               the small primes); try further primes, unless r is small
               enough for the recombination to be cheap anyway */
            if (best_r > n / 4 && best_r >= 16 && best_degs[0] >= 2)
            {
                anomalous = 1;
                for (j = 0; j < best->num; j++)
                    if (best_degs[j] != best_degs[0])
                        anomalous = 0;
            }

            if (!shrinking && !anomalous)
                break;
        }

        if (newpol && ngood >= 1 && n >= 128)
        {
            /*
                experimental cost cap (units of about 1e-5 ms on x86-64): a
                DDF costs about 4 n^2 (more for word-size primes); the work
                after the prime choice is estimated as lifting to the
                precision B of the final method (Mignotte bound when
                Zassenhaus will be used, else the starting precision of van
                Hoeij / the knapsack), 2.5 n B log2 r, plus 10 r^3 for the
                recombination. The next prime is examined only if all DDFs
                together stay below this estimate.
            */
            double rec_est;
            if (lift_est < 0)
            {
                fmpz_t T;
                fmpz_init(T);
                fmpz_poly_CLD_bound(T, f, n - 1);
                cld_bits = fmpz_bits(T);
                fmpz_poly_CLD_bound(T, f, 0);
                cld_bits = FLINT_MIN(cld_bits, (slong) fmpz_bits(T));
                mig_bits = (slong) _approx_mignotte_bits(f) + fmpz_bits(fmpz_poly_lead(f)) + 11;
                fmpz_clear(T);
                cert_bits = _approx_cert_bits(f);
                if (getenv("FPF_TRACE"))
                {
                    fmpz_t M;
                    fmpz_init(M);
                    fmpz_poly_factor_mignotte(M, f);
                    fmpz_mul(M, M, fmpz_poly_lead(f));
                    flint_printf("    [est] mig approx %wd exact %wd, cld %wd, cert %wd\n", mig_bits, (slong) fmpz_bits(M) + 2, cld_bits, cert_bits);
                    fmpz_clear(M);
                }
                lift_est = 0;
            }
            if (best_r != est_r)
            {
                slong B = (best_r <= 5 && n <= 64) ? mig_bits : cld_bits + (slong) (2.5 * best_r);
                /* experimental: with few factors, an irreducible input is
                   proved by the trace certificate at about cert_bits */
                if (best_r <= 20 && use_cert_est)
                    B = FLINT_MIN(B, cert_bits + best_r);
                lift_est = 2.5 * n * (double) B * FLINT_MAX(1.0, log2((double) best_r));
                est_r = best_r;
            }
            /* with at most 12 factors the trace certificate usually ends
               the recombination cheaply */
            rec_est = lift_est + 10.0 * best_r * (double) best_r * best_r
                        + ((best_r <= 20) ? rec_nr : 200.0) * n * best_r;
            /* the next prime is the smallest admissible one after p */
            ddf_est = _cp_ddf_scale() * ((p < 13) ? 1.2 * n * (double) n : 0.15 * pow((double) n, 2.5));
            if (getenv("FPF_TRACE"))
                flint_printf("    [cap] ngood %wd r %wd ddf_est %.0f rec_est %.0f\n", ngood, best_r, ddf_est, rec_est);
            last_rec_est = rec_est;
            if ((ngood + 1) * ddf_est > rec_est)
                break;
        }

        prev_size = size;
    }

    if (best_is_count)
    {
        /* degrees of the chosen image */
        nmod_poly_factor_t dd;
        nmod_poly_factor_init(dd);
        if (use_small && _u8_small_ddf_is_fast(best_p, n))
            _nmod_poly_factor_distinct_deg_u8_small(dd, &degs, best_img);
        else if (_cp_bk_is_fast(best_p, n))
            _nmod_poly_factor_berlekamp_u8_ddf(dd, &degs, best_img, state);
        else
            nmod_poly_factor_distinct_deg(dd, best_img, &degs);
        zassenhaus_prune_start_add_factors(Z);
        for (j = 0; j < dd->num; j++)
            zassenhaus_prune_add_factor(Z, degs[j], (dd->p[j].length - 1) / degs[j]);
        zassenhaus_prune_end_add_factors(Z);
        nmod_poly_factor_swap(best, dd);
        for (j = 0; j < best->num; j++)
            best_degs[j] = degs[j];
        nmod_poly_factor_clear(dd);
        if (zassenhaus_prune_must_be_irreducible(Z))
        {
            res = 1;
            goto cleanup;
        }
    }

    /* equal-degree splitting of the chosen image only */
#ifdef FPF_PROF
    double fpf_e0 = fpf_now();
#endif
    fac->num = 0;
    for (j = 0; j < best->num; j++)
    {
        if (best->p[j].length - 1 == best_degs[j])
        {
            nmod_poly_factor_insert(fac, best->p + j, 1);
        }
        else
        {
            nmod_poly_factor_t eq;
            nmod_poly_factor_init(eq);
            /* experimental: blocks of large factors by byte Berlekamp */
            slong mj = best->p[j].length - 1;
            if (use_packed && _packed_is_fast(best_p, mj))
                _nmod_poly_factor_equal_deg_packed(eq, best->p + j, best_degs[j], state);
            else if (best_p == 2 && mj > 512 && !getenv("FPF_NO_U8EDF"))
                _nmod_poly_factor_berlekamp_u8(eq, best->p + j, state);
            else if (best_p <= 127 && mj <= 4096 && !getenv("FPF_NO_U8EDF"))
                _nmod_poly_factor_equal_deg_u8_small(eq, best->p + j, best_degs[j], state);
            else
                nmod_poly_factor_equal_deg(eq, best->p + j, best_degs[j]);
            nmod_poly_factor_concat(fac, eq);
            nmod_poly_factor_clear(eq);
        }
    }

#ifdef FPF_PROF
    if (getenv("FPF_TRACE"))
        flint_printf("    [edf] n %wd p %wu r %wd blocks %wd edf %.2f ms\n", n, best_p, fac->num, best->num, 1e3 * (fpf_now() - fpf_e0));
#endif
    *pp = best_p;

cleanup:
    for (j = 0; j < ncache; j++)
    {
        nmod_poly_factor_clear(cache[j].ddf);
        nmod_poly_clear(cache[j].t);
        flint_free(cache[j].degs);
    }
    nmod_poly_clear(best_img);
    flint_rand_clear(state);
    nmod_poly_factor_clear(best);
    flint_free(degs);
    flint_free(best_degs);

    return res;
}
