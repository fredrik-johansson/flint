/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    The sum of the saddle-point series (sd_series.c) with rational
    coefficients, for the expansion at a point w~ near a saddle where
    e^(w~) is a (Gaussian) rational of few bits: with A = phi''(w~),
    delta = phi'(w~) (small, not zero) and

        phi(w~ + u) - phi(w~) = A (cosh u - 1) + nu (sinh u - u) + delta sinh u,

    the factor rho(s) of e^(phi - c) dw = 2 e^(2 A s^2) rho(s) ds,
    s = tanh(u/2), has the extra term 2 delta s / (1 - s^2) in its
    logarithm, and

        (k + 1) rho_(k+1) = 2 delta rho_k + 2k rho_(k-1) + (4 nu + 2 delta) rho_(k-2)
                            + (1 - k) rho_(k-3) + 4A (2 rho_(k-3) - rho_(k-5)),

    from (1 - s^2)^2 rho' = (2 delta (1 + s^2) + 2s + 4 nu s^2 + (8A - 2) s^3
    - 4A s^5) rho.  With a = A D, n = nu D, c = delta D Gaussian integers
    over a common denominator D > 0, the sum

        S = sum_(j < K/2) rho_(2j) (2j - 1)!! (-1/(4A))^j

    is computed either step by step (multiplications by small integers,
    O(p) of them at decreasing precision), or by binary splitting of
    two-step integer matrices, in O~(p) bit operations.

    Binary splitting: one step on the state (rho_k, ..., rho_(k-5)) is
    s_(k+1) = T(k) s_k / (D (k+1)), with row 0 of T(k)

        (2c, 2kD, 4n + 2c, (1 - k) D + 8a, 0, -4a)

    and T(k)[i][i-1] = D (k+1) for i = 1..5.  The scaled state
    beta_j = (2j-1)!! w^j s_(2j), w = -1/(4A) = -D conj(a) / (4 |a|^2),
    satisfies beta_(j+1) = -conj(a) T(2j+1) T(2j) beta_j / (8 |a|^2 D (j+1))
    (for real a: -T(2j+1) T(2j) beta_j / (8 a D (j+1))), and the sum adds
    (beta_j)_0.  The matrices are products of such leaves, with the
    denominators kept apart (as in arb_hypgeom/gamma_fmpq_saddle.c),
    over Z or, for complex data, over Z[i] as pairs of integer matrices.
*/

#include "fmpz_mat.h"
#include "fmpz_vec.h"
#include "fmpzi.h"
#include "fmpq.h"
#include "arb.h"
#include "acb.h"
#include "thread_support.h"
#include "acb_hypgeom/sd.h"

#ifndef SDR_FFT_CUTOFF
#define SDR_FFT_CUTOFF 12000
#endif

#ifndef SDR_CHUNK_MIN_LEN
#define SDR_CHUNK_MIN_LEN 32
#endif

#ifndef SDR_PAR_BITS
#define SDR_PAR_BITS 200000
#endif

#define SDR_CHUNK_FRAC 0.5
#define SDR_D 6

typedef struct
{
    fmpzi_struct a, n, c;
    fmpz D;
    int real;
}
sdr_ctx;

/* a node: T is (d+1) x d over Z[i] ([A; c], with Ti unused if real),
   q > 0 or of either sign (real) */
typedef struct
{
    fmpz_mat_t Tr, Ti;
    fmpz_t q;
}
sdr_node;

/* |x| / D as a double, without overflow for integers beyond 2^1024
   (the denominator of a rational point for parameters near 2^500 has
   about 1000 bits: fmpz_get_d gave inf, the precision of the steps of
   the sum fell to 64 bits) */
static double
sdr_ratio_d(const fmpzi_t x, const fmpz_t D)
{
    arb_t a, b;
    double r;

    arb_init(a);
    arb_init(b);
    arb_set_fmpz(a, fmpzi_realref(x));
    arb_set_fmpz(b, fmpzi_imagref(x));
    arb_hypot(a, a, b, 53);
    arb_set_fmpz(b, D);
    arb_div(a, a, b, 53);
    r = arf_get_d(arb_midref(a), ARF_RND_NEAR);
    arb_clear(a);
    arb_clear(b);
    return r;
}

static void
sdr_node_init(sdr_node * N)
{
    fmpz_mat_init(N->Tr, SDR_D + 1, SDR_D);
    fmpz_mat_init(N->Ti, SDR_D + 1, SDR_D);
    fmpz_init(N->q);
}

static void
sdr_node_clear(sdr_node * N)
{
    fmpz_mat_clear(N->Tr);
    fmpz_mat_clear(N->Ti);
    fmpz_clear(N->q);
}

static void
sdr_sparse_mul(fmpz_mat_t P, const fmpz_mat_t L, const fmpz_mat_t R)
{
    slong i, j, k, n = fmpz_mat_ncols(L);

    for (i = 0; i < fmpz_mat_nrows(L); i++)
        for (j = 0; j < fmpz_mat_ncols(R); j++)
        {
            fmpz * c = fmpz_mat_entry(P, i, j);
            fmpz_zero(c);
            for (k = 0; k < n; k++)
            {
                const fmpz * x = fmpz_mat_entry(L, i, k);
                const fmpz * y = fmpz_mat_entry(R, k, j);
                if (!fmpz_is_zero(x) && !fmpz_is_zero(y))
                    fmpz_addmul(c, x, y);
            }
        }
}

static void
sdr_mat_mul(fmpz_mat_t P, const fmpz_mat_t L, const fmpz_mat_t R)
{
    if (FLINT_MIN(FLINT_ABS(fmpz_mat_max_bits(L)), FLINT_ABS(fmpz_mat_max_bits(R))) < SDR_FFT_CUTOFF
        || !fmpz_mat_mul_fft_small(P, L, R))
        sdr_sparse_mul(P, L, R);
}

/* N1 = N2 N1 (N1 covers the earlier steps):
   T = T2 T1top, last row += q2 c1, q = q1 q2 */
static void
sdr_combine(sdr_node * N1, const sdr_node * N2, int real)
{
    fmpz_mat_t P, Q, Rr, Ri;
    slong j, d = SDR_D;

    fmpz_mat_init(P, d + 1, d);
    fmpz_mat_window_init(Rr, N1->Tr, 0, 0, d, d);

    if (real)
    {
        sdr_mat_mul(P, N2->Tr, Rr);
        for (j = 0; j < d; j++)
            fmpz_addmul(fmpz_mat_entry(P, d, j), N2->q, fmpz_mat_entry(N1->Tr, d, j));
        fmpz_mat_swap(N1->Tr, P);
    }
    else
    {
        fmpz_mat_init(Q, d + 1, d);
        fmpz_mat_window_init(Ri, N1->Ti, 0, 0, d, d);

        /* (Tr2 + i Ti2)(Rr + i Ri) with three products:
           P = Tr2 Rr, Q = Ti2 Ri, U = (Tr2 + Ti2)(Rr + Ri),
           real part P - Q, imaginary part U - P - Q */
        {
            fmpz_mat_t U, S2, S1;
            fmpz_mat_init(U, d + 1, d);
            fmpz_mat_init(S2, d + 1, d);
            fmpz_mat_init(S1, d, d);
            fmpz_mat_add(S2, N2->Tr, N2->Ti);
            fmpz_mat_add(S1, Rr, Ri);
            sdr_mat_mul(P, N2->Tr, Rr);
            sdr_mat_mul(Q, N2->Ti, Ri);
            sdr_mat_mul(U, S2, S1);
            fmpz_mat_sub(U, U, P);
            fmpz_mat_sub(U, U, Q);
            fmpz_mat_sub(P, P, Q);
            fmpz_mat_swap(Q, U);
            fmpz_mat_clear(U);
            fmpz_mat_clear(S2);
            fmpz_mat_clear(S1);
        }
        fmpz_mat_window_clear(Ri);
        for (j = 0; j < d; j++)
        {
            fmpz_addmul(fmpz_mat_entry(P, d, j), N2->q, fmpz_mat_entry(N1->Tr, d, j));
            fmpz_addmul(fmpz_mat_entry(Q, d, j), N2->q, fmpz_mat_entry(N1->Ti, d, j));
        }

        fmpz_mat_swap(N1->Ti, Q);
        fmpz_mat_clear(Q);
        fmpz_mat_window_clear(Rr);
        fmpz_mat_swap(N1->Tr, P);
        fmpz_mat_clear(P);
        fmpz_mul(N1->q, N1->q, N2->q);
        return;
    }

    fmpz_mat_window_clear(Rr);
    fmpz_mat_clear(P);
    fmpz_mul(N1->q, N1->q, N2->q);
}

/* row 0 of T(k) (Gaussian integers, as pairs) */
static void
sdr_row0(fmpz * re, fmpz * im, slong k, const sdr_ctx * ctx)
{
    slong i;

    /* 2c */
    fmpz_mul_2exp(re + 0, fmpzi_realref(&ctx->c), 1);
    fmpz_mul_2exp(im + 0, fmpzi_imagref(&ctx->c), 1);
    /* 2kD */
    fmpz_mul_si(re + 1, &ctx->D, 2 * k);
    fmpz_zero(im + 1);
    /* 4n + 2c */
    fmpz_mul_2exp(re + 2, fmpzi_realref(&ctx->n), 2);
    fmpz_add(re + 2, re + 2, re + 0);
    fmpz_mul_2exp(im + 2, fmpzi_imagref(&ctx->n), 2);
    fmpz_add(im + 2, im + 2, im + 0);
    /* (1 - k) D + 8a */
    fmpz_mul_si(re + 3, &ctx->D, 1 - k);
    fmpz_addmul_ui(re + 3, fmpzi_realref(&ctx->a), 8);
    fmpz_mul_ui(im + 3, fmpzi_imagref(&ctx->a), 8);
    /* 0, -4a */
    fmpz_zero(re + 4);
    fmpz_zero(im + 4);
    fmpz_mul_si(re + 5, fmpzi_realref(&ctx->a), -4);
    fmpz_mul_si(im + 5, fmpzi_imagref(&ctx->a), -4);

    if (ctx->real)
        for (i = 0; i < SDR_D; i++)
            fmpz_zero(im + i);
}

/* the two-step leaf j */
static void
sdr_leaf(sdr_node * N, slong j, const sdr_ctx * ctx)
{
    fmpz ur[SDR_D], ui[SDR_D], vr[SDR_D], vi[SDR_D];
    fmpz_t t, Dk0, Dk1;
    slong i, m, d = SDR_D;
    int real = ctx->real;

    for (i = 0; i < d; i++)
    {
        fmpz_init(ur + i); fmpz_init(ui + i);
        fmpz_init(vr + i); fmpz_init(vi + i);
    }
    fmpz_init(t);
    fmpz_init(Dk0);
    fmpz_init(Dk1);

    fmpz_mat_zero(N->Tr);
    if (!real)
        fmpz_mat_zero(N->Ti);

    sdr_row0(vr, vi, 2 * j, ctx);
    sdr_row0(ur, ui, 2 * j + 1, ctx);
    fmpz_mul_ui(Dk0, &ctx->D, 2 * j + 1);
    fmpz_mul_ui(Dk1, &ctx->D, 2 * j + 2);

    /* row 0 of T(2j+1) T(2j): u_0 v + sum_(m >= 1) u_m Dk0 e_(m-1) */
    for (m = 0; m < d; m++)
    {
        fmpz_mul(fmpz_mat_entry(N->Tr, 0, m), ur + 0, vr + m);
        if (!real)
        {
            fmpz_submul(fmpz_mat_entry(N->Tr, 0, m), ui + 0, vi + m);
            fmpz_mul(fmpz_mat_entry(N->Ti, 0, m), ur + 0, vi + m);
            fmpz_addmul(fmpz_mat_entry(N->Ti, 0, m), ui + 0, vr + m);
        }
    }
    for (m = 1; m < d; m++)
    {
        fmpz_addmul(fmpz_mat_entry(N->Tr, 0, m - 1), ur + m, Dk0);
        if (!real)
            fmpz_addmul(fmpz_mat_entry(N->Ti, 0, m - 1), ui + m, Dk0);
    }

    /* row 1: Dk1 v; rows 2..5: Dk1 Dk0 e_(i-2) */
    for (m = 0; m < d; m++)
    {
        fmpz_mul(fmpz_mat_entry(N->Tr, 1, m), Dk1, vr + m);
        if (!real)
            fmpz_mul(fmpz_mat_entry(N->Ti, 1, m), Dk1, vi + m);
    }
    fmpz_mul(t, Dk1, Dk0);
    for (i = 2; i < d; i++)
        fmpz_set(fmpz_mat_entry(N->Tr, i, i - 2), t);

    if (real)
    {
        /* times -1, q = 8 a D (j+1) */
        for (i = 0; i < d; i++)
            for (m = 0; m < d; m++)
                fmpz_neg(fmpz_mat_entry(N->Tr, i, m), fmpz_mat_entry(N->Tr, i, m));
        fmpz_mul(N->q, fmpzi_realref(&ctx->a), &ctx->D);
        fmpz_mul_ui(N->q, N->q, 8 * (j + 1));
        fmpz_set(fmpz_mat_entry(N->Tr, d, 0), N->q);
    }
    else
    {
        /* times -conj(a) = -ar + i ai, q = 8 |a|^2 D (j+1) */
        const fmpz * ar = fmpzi_realref(&ctx->a);
        const fmpz * ai = fmpzi_imagref(&ctx->a);
        fmpz_t xr, xi;

        fmpz_init(xr);
        fmpz_init(xi);
        for (i = 0; i < d; i++)
            for (m = 0; m < d; m++)
            {
                fmpz * er = fmpz_mat_entry(N->Tr, i, m);
                fmpz * ei = fmpz_mat_entry(N->Ti, i, m);
                /* (er + i ei)(-ar + i ai) = -(er ar + ei ai) + i (er ai - ei ar) */
                fmpz_fmma(xr, er, ar, ei, ai);
                fmpz_neg(xr, xr);
                fmpz_fmms(xi, er, ai, ei, ar);
                fmpz_swap(er, xr);
                fmpz_swap(ei, xi);
            }
        fmpz_clear(xr);
        fmpz_clear(xi);

        fmpzi_norm(N->q, &ctx->a);
        fmpz_mul(N->q, N->q, &ctx->D);
        fmpz_mul_ui(N->q, N->q, 8 * (j + 1));
        fmpz_set(fmpz_mat_entry(N->Tr, d, 0), N->q);
    }

    for (i = 0; i < d; i++)
    {
        fmpz_clear(ur + i); fmpz_clear(ui + i);
        fmpz_clear(vr + i); fmpz_clear(vi + i);
    }
    fmpz_clear(t);
    fmpz_clear(Dk0);
    fmpz_clear(Dk1);
}

static void
sdr_bsplit(sdr_node * R, const sdr_ctx * ctx, slong a, slong b)
{
    if (b - a == 1)
    {
        sdr_leaf(R, a, ctx);
    }
    else
    {
        sdr_node N2;
        slong m = a + (b - a) / 2;

        sdr_node_init(&N2);
        sdr_bsplit(R, ctx, a, m);
        sdr_bsplit(&N2, ctx, m, b);
        sdr_combine(R, &N2, ctx->real);
        sdr_node_clear(&N2);
    }
}

static void
sdr_par_init(void * x, void * FLINT_UNUSED(args))
{
    sdr_node_init(x);
}

static void
sdr_par_clear(void * x, void * FLINT_UNUSED(args))
{
    sdr_node_clear(x);
}

static void
sdr_par_basecase(void * res, slong a, slong b, void * args)
{
    sdr_bsplit(res, args, a, b);
}

static void
sdr_par_merge(void * res, void * left, void * right, void * args)
{
    sdr_combine(left, right, ((const sdr_ctx *) args)->real);
    if (res != left)
    {
        fmpz_mat_swap(((sdr_node *) res)->Tr, ((sdr_node *) left)->Tr);
        fmpz_mat_swap(((sdr_node *) res)->Ti, ((sdr_node *) left)->Ti);
        fmpz_swap(((sdr_node *) res)->q, ((sdr_node *) left)->q);
    }
}

static slong
sdr_leaf_bits(const sdr_ctx * ctx, slong l)
{
    sdr_node N;
    slong lb;

    sdr_node_init(&N);
    sdr_leaf(&N, l, ctx);
    lb = FLINT_MAX((slong) fmpz_bits(N.q), FLINT_ABS(fmpz_mat_max_bits(N.Tr)));
    if (!ctx->real)
        lb = FLINT_MAX(lb, FLINT_ABS(fmpz_mat_max_bits(N.Ti)));
    sdr_node_clear(&N);
    return FLINT_MAX(lb, 1);
}

/* (X, S) = (T X, q S + T[d] X) */
static void
sdr_apply(acb_ptr X, acb_t S, const sdr_node * N, acb_ptr Y, int real, slong xprec, slong prec)
{
    slong i, d = SDR_D;

    for (i = 0; i <= d; i++)
    {
        acb_ptr y = (i < d) ? Y + i : NULL;
        acb_t s;
        slong p = (i < d) ? xprec : prec;

        if (i == d)
        {
            acb_init(s);
            acb_mul_fmpz(s, S, N->q, prec);
            y = s;
        }
        else
            acb_zero(y);

        /* re += Tr Xr - Ti Xi, im += Tr Xi + Ti Xr */
        arb_dot_fmpz(acb_realref(y), acb_realref(y), 0, acb_realref(X), 2,
            fmpz_mat_entry(N->Tr, i, 0), 1, d, p);
        arb_dot_fmpz(acb_imagref(y), acb_imagref(y), 0, acb_imagref(X), 2,
            fmpz_mat_entry(N->Tr, i, 0), 1, d, p);
        if (!real)
        {
            arb_dot_fmpz(acb_realref(y), acb_realref(y), 1, acb_imagref(X), 2,
                fmpz_mat_entry(N->Ti, i, 0), 1, d, p);
            arb_dot_fmpz(acb_imagref(y), acb_imagref(y), 0, acb_realref(X), 2,
                fmpz_mat_entry(N->Ti, i, 0), 1, d, p);
        }

        if (i == d)
        {
            acb_swap(S, s);
            acb_clear(s);
        }
    }
    _acb_vec_swap(X, Y, d);
}

/* the steps [0, N) from (X, S), dividing out the denominators */
static double sdr_lfac_dfac(slong j);

static void
sdr_eval(acb_ptr X, acb_t S, const sdr_ctx * ctx, slong N, slong prec)
{
    slong l, len, d = SDR_D;
    slong chunk_bits;
    double * lm, * smax;
    sdr_node C;
    acb_ptr Y;
    arb_t Q;

    sdr_node_init(&C);
    Y = _acb_vec_init(d);
    arb_init(Q);
    arb_one(Q);

    /* The precision of the state for the steps from l: the error made
       there reaches the sum by at most the largest of the later terms,
       relative to the largest of all, from the majorant of the
       recurrence (as in sdr_seq_eval); the sum and the denominators are
       kept at the full precision. */
    {
        double aA, anu, adl, lx, v;
        slong k, K = 2 * N;

        aA = sdr_ratio_d(&ctx->a, &ctx->D);
        anu = sdr_ratio_d(&ctx->n, &ctx->D);
        adl = sdr_ratio_d(&ctx->c, &ctx->D);
        lm = flint_malloc(sizeof(double) * (K + 1));
        smax = flint_malloc(sizeof(double) * (K + 2));
        if (aA > 0.0 && aA < 1e300 && anu < 1e300 && adl < 1e300)
        {
            lx = -log2(4.0 * aA);
            _acb_hypgeom_sd_series_majorant(lm, aA, anu, adl, K);
            smax[K] = smax[K + 1] = -1e300;
            for (k = K - 1; k >= 0; k--)
            {
                v = -1e300;
                if (k % 2 == 0)
                    v = lm[k] + sdr_lfac_dfac(k / 2) + (k / 2) * lx;
                smax[k] = FLINT_MAX(v, smax[k + 1]);
            }
        }
        else
        {
            for (k = 0; k <= K + 1; k++)
                smax[k] = 0.0;
        }
    }

    for (l = 0; l < N; l += len)
    {
        slong xprec = prec;

        if (smax[2 * l] > -1e100 && smax[0] > -1e100)
            xprec = prec + (slong) ceil(FLINT_MIN(smax[2 * l] - smax[0], 0.0)) + 8 + FLINT_BIT_COUNT(N);
        xprec = FLINT_MAX(xprec, 64);
        xprec = FLINT_MIN(xprec, prec);
        chunk_bits = (slong) (SDR_CHUNK_FRAC * xprec) + 64;

        len = chunk_bits / sdr_leaf_bits(ctx, l);
        len = FLINT_MAX(len, SDR_CHUNK_MIN_LEN);
        len = FLINT_MIN(len, N - l);

        if (flint_get_num_threads() > 1 && len > 1)
        {
            slong cutoff = SDR_PAR_BITS / sdr_leaf_bits(ctx, l);
            flint_parallel_binary_splitting(&C, sdr_par_basecase, sdr_par_merge,
                sizeof(sdr_node), sdr_par_init, sdr_par_clear,
                (void *) ctx, l, l + len, FLINT_MAX(cutoff, 1), -1,
                FLINT_PARALLEL_BSPLIT_LEFT_INPLACE);
        }
        else
        {
            sdr_bsplit(&C, ctx, l, l + len);
        }

        sdr_apply(X, S, &C, Y, ctx->real, xprec, prec);
        arb_mul_fmpz(Q, Q, C.q, prec);
    }

    arb_inv(Q, Q, prec);
    for (l = 0; l < d; l++)
        acb_mul_arb(X + l, X + l, Q, prec);
    acb_mul_arb(S, S, Q, prec);

    sdr_node_clear(&C);
    _acb_vec_clear(Y, d);
    arb_clear(Q);
    flint_free(lm);
    flint_free(smax);
}

/* z += x c for a Gaussian integer c (or z = x c if !add) */
static void
sdr_mul_fmpzi(acb_t z, const acb_t x, const fmpzi_t c, int add, int real, slong prec)
{
    if (real)
    {
        if (add)
        {
            arb_addmul_fmpz(acb_realref(z), acb_realref(x), fmpzi_realref(c), prec);
            arb_addmul_fmpz(acb_imagref(z), acb_imagref(x), fmpzi_realref(c), prec);
        }
        else
        {
            arb_mul_fmpz(acb_realref(z), acb_realref(x), fmpzi_realref(c), prec);
            arb_mul_fmpz(acb_imagref(z), acb_imagref(x), fmpzi_realref(c), prec);
        }
    }
    else
    {
        acb_t t;
        acb_init(t);
        arb_mul_fmpz(acb_realref(t), acb_realref(x), fmpzi_realref(c), prec);
        arb_submul_fmpz(acb_realref(t), acb_imagref(x), fmpzi_imagref(c), prec);
        arb_mul_fmpz(acb_imagref(t), acb_imagref(x), fmpzi_realref(c), prec);
        arb_addmul_fmpz(acb_imagref(t), acb_realref(x), fmpzi_imagref(c), prec);
        if (add)
            acb_add(z, z, t, prec);
        else
            acb_swap(z, t);
        acb_clear(t);
    }
}

/* log2 (2j - 1)!! */
static double
sdr_lfac_dfac(slong j)
{
    return (j <= 0) ? 0.0 : (lgamma(2.0 * j + 1.0) - lgamma(j + 1.0)) / SD_LN2 - j;
}

/* |c| from above */
static void
sdr_mag_fmpzi(mag_t m, const fmpzi_t c)
{
    mag_t t;
    mag_init(t);
    mag_set_fmpz(m, fmpzi_realref(c));
    mag_set_fmpz(t, fmpzi_imagref(c));
    mag_hypot(m, m, t);
    mag_clear(t);
}

/* moves the radius of x (times f) into e: e = |rad x| f, x exact */
static void
sdr_take_rad(mag_t e, acb_t x, ulong f)
{
    mag_hypot(e, arb_radref(acb_realref(x)), arb_radref(acb_imagref(x)));
    mag_mul_ui(e, e, f);
    mag_zero(arb_radref(acb_realref(x)));
    mag_zero(arb_radref(acb_imagref(x)));
}

/* The same sum step by step.  As in sd_series.c, the recurrence and the
   Horner scheme run on exact midpoints with the error carried in mag
   arithmetic with |.| (rectangular balls would grow at each
   multiplication by a complex number):

       D (k+1) e_(k+1) <= |2c| e_k + 2kD e_(k-1) + |4n + 2c| e_(k-2)
                          + |(1-k) D + 8a| e_(k-3) + |4a| e_(k-5)
                          + D (k+1) (rounding error of the step),

   and the working precision is lowered along the recurrence by the
   majorant of sd_series.c (an error made at step k reaches the sum by
   a factor of about max_(k' > k) m_k' c_k' / m_k); the result is an
   enclosure whatever the precision.

   The terms are kept for the Horner scheme, which needs only products
   by short integers; where they would take more than some hundred
   megabytes (K wp beyond SDR_SEQ_MAXBITS; complex sums of 280000 terms at
   4 10^5 bits took over 7 GB), the sum is formed by blocks of at most
   SDR_SEQ_BLOCK terms in a ring (5 to 10 percent slower where both
   apply), each by the Horner scheme and times the running prefactor
   (2j - 1)!! w^j, which is updated by the exact product of the factors of
   a block (one full product per block; J_nu(13 nu / 11), nu = 2^32 11/8
   + 1/4, at 10^5 bits: 1.5 s in 42 MB, against 1.6 s in 390 MB). */
#define SDR_SEQ_MAXBITS 2e9
#define SDR_SEQ_BLOCK 512

static void
sdr_seq_eval(acb_t S, const sdr_ctx * ctx, slong K, slong wp)
{
    acb_ptr r, Sb;
    mag_ptr e;
    acb_t P, t;
    fmpzi_t c0, c2, c4, cA, ca;
    fmpz_t q, Dk, den;
    mag_t m0, m2, m4, mA, mD, em, tm, mw;
    double * lm, * smax, * lr;
    double aA, anu, adl, lx, la0, la2, la4;
    slong k, J = K / 2, cur, L, B, j0, j1, kdone;
    int real = ctx->real;

    /* the ring of terms: index k at (k + 5) mod L; the blocks short
       enough that the exact product of their factors (2k + 1) w, of
       about the height of D a each, stays below wp/4 bits */
    B = J;
    if ((double) K * (double) wp * (real ? 1.0 : 2.0) > SDR_SEQ_MAXBITS)
    {
        slong hw = 2 * fmpz_bits(&ctx->D) + 2 * FLINT_MAX(fmpz_bits(fmpzi_realref(&ctx->a)),
                       fmpz_bits(fmpzi_imagref(&ctx->a))) + FLINT_BIT_COUNT(K) + 4;
        B = FLINT_MAX(8, FLINT_MIN(SDR_SEQ_BLOCK, wp / (4 * hw)));
        B = FLINT_MIN(B, J);
    }
    L = (B < J) ? 2 * B + 8 : K + 5;
#define RK(kk) (r + ((kk) + 5) % L)
#define EK(kk) (e + ((kk) + 5) % L)

    r = _acb_vec_init(L);
    e = _mag_vec_init(L);
    lm = flint_malloc(sizeof(double) * (K + 1));
    smax = flint_malloc(sizeof(double) * (K + 2));
    lr = flint_malloc(sizeof(double) * (K + 6));
    lr += 5;
    fmpzi_init(c0); fmpzi_init(c2); fmpzi_init(c4); fmpzi_init(cA); fmpzi_init(ca);
    fmpz_init(q); fmpz_init(Dk); fmpz_init(den);
    mag_init(m0); mag_init(m2); mag_init(m4); mag_init(mA); mag_init(mD);
    mag_init(em); mag_init(tm); mag_init(mw);
    acb_init(P); acb_init(t);
    Sb = _acb_vec_init(1);

    aA = sdr_ratio_d(&ctx->a, &ctx->D);
    anu = sdr_ratio_d(&ctx->n, &ctx->D);
    adl = sdr_ratio_d(&ctx->c, &ctx->D);
    lx = -log2(4.0 * aA);
    la0 = log2(2.0 * adl + 1e-300);
    la2 = log2(4.0 * anu + 2.0 * adl + 1e-300);
    la4 = log2(4.0 * aA + 1e-300);

    /* the majorant and the suffix maxima of m_k' c_k' (even k') */
    _acb_hypgeom_sd_series_majorant(lm, aA, anu, adl, K);
    smax[K] = smax[K + 1] = -1e300;
    for (k = K - 1; k >= 0; k--)
    {
        double v = -1e300;
        if (k % 2 == 0)
            v = lm[k] + sdr_lfac_dfac(k / 2) + (k / 2) * lx;
        smax[k] = FLINT_MAX(v, smax[k + 1]);
    }

    /* the coefficients 2c, 4n + 2c, -4a and their moduli */
    fmpz_mul_2exp(fmpzi_realref(c0), fmpzi_realref(&ctx->c), 1);
    fmpz_mul_2exp(fmpzi_imagref(c0), fmpzi_imagref(&ctx->c), 1);
    fmpz_mul_2exp(fmpzi_realref(c2), fmpzi_realref(&ctx->n), 2);
    fmpz_add(fmpzi_realref(c2), fmpzi_realref(c2), fmpzi_realref(c0));
    fmpz_mul_2exp(fmpzi_imagref(c2), fmpzi_imagref(&ctx->n), 2);
    fmpz_add(fmpzi_imagref(c2), fmpzi_imagref(c2), fmpzi_imagref(c0));
    fmpz_mul_si(fmpzi_realref(c4), fmpzi_realref(&ctx->a), -4);
    fmpz_mul_si(fmpzi_imagref(c4), fmpzi_imagref(&ctx->a), -4);
    sdr_mag_fmpzi(m0, c0);
    sdr_mag_fmpzi(m2, c2);
    sdr_mag_fmpzi(m4, c4);

    /* the Horner scheme with w = -D / (4a) = -D conj(a) / (4 |a|^2):
       S_k = S_(k+1) w (2k+1) + rho_(2k), on midpoints with the error
       eS_k <= eS_(k+1) |w| (2k+1) + e_(2k) + rounding */
    if (real)
    {
        fmpz_neg(fmpzi_realref(ca), &ctx->D);
        fmpz_mul_2exp(den, fmpzi_realref(&ctx->a), 2);
    }
    else
    {
        fmpzi_conj(ca, &ctx->a);
        fmpz_mul(fmpzi_realref(ca), fmpzi_realref(ca), &ctx->D);
        fmpz_mul(fmpzi_imagref(ca), fmpzi_imagref(ca), &ctx->D);
        fmpzi_neg(ca, ca);
        fmpzi_norm(den, &ctx->a);
        fmpz_mul_2exp(den, den, 2);
    }
    /* |w| from above */
    sdr_mag_fmpzi(mw, ca);
    mag_set_fmpz_lower(tm, den);
    mag_div(mw, mw, tm);

    for (k = -5; k <= 0; k++)
        lr[k] = -1e300;
    lr[0] = 0.0;
    acb_one(RK(0));
    kdone = 0;      /* the terms up to index kdone are known */

    acb_zero(S);
    acb_one(P);     /* (2 j0 - 1)!! w^j0 */
    for (j0 = 0; j0 < J; j0 = j1)
    {
        slong klim;
        double ltmax;

        j1 = FLINT_MIN(j0 + B, J);
        klim = FLINT_MIN(2 * (j1 - 1), K - 2);

        /* the terms up to index 2 (j1 - 1) */
        for (k = kdone; k + 1 <= klim; k++)
        {
            double lsum;

            /* (log2 of the largest term of the step, roughly) */
            lsum = FLINT_MAX(FLINT_MAX(lr[k] + la0, lr[k - 1] + log2(2.0 * k + 1.0)),
                             FLINT_MAX(lr[k - 2] + la2, FLINT_MAX(lr[k - 3] + log2(fabs(1.0 - k) + 8.0 * aA),
                                                                  lr[k - 5] + la4))) + 2.4 - log2(k + 1.0);
            if (lsum < -1e100 || smax[k + 1] < -1e100 || lm[k + 1] < -1e100)
                cur = 64;
            else
                cur = wp + (slong) ceil(FLINT_MIN(lsum + smax[k + 1] - lm[k + 1], 0.0)) + 4;
            cur = FLINT_MAX(cur, 64);
            cur = FLINT_MIN(cur, wp);

            /* (1 - k) D + 8a */
            fmpz_mul_si(fmpzi_realref(cA), &ctx->D, 1 - k);
            fmpz_addmul_ui(fmpzi_realref(cA), fmpzi_realref(&ctx->a), 8);
            fmpz_mul_ui(fmpzi_imagref(cA), fmpzi_imagref(&ctx->a), 8);
            fmpz_mul_si(q, &ctx->D, 2 * k);
            fmpz_mul_ui(Dk, &ctx->D, k + 1);

            /* on exact midpoints, with the rounding error moved to em */
            if (real)
            {
                arb_ptr x = acb_realref(RK(k + 1));
                arb_mul_fmpz(x, acb_realref(RK(k)), fmpzi_realref(c0), cur);
                arb_addmul_fmpz(x, acb_realref(RK(k - 1)), q, cur);
                arb_addmul_fmpz(x, acb_realref(RK(k - 2)), fmpzi_realref(c2), cur);
                arb_addmul_fmpz(x, acb_realref(RK(k - 3)), fmpzi_realref(cA), cur);
                arb_addmul_fmpz(x, acb_realref(RK(k - 5)), fmpzi_realref(c4), cur);
                arb_div_fmpz(x, x, Dk, cur);
                lr[k + 1] = arf_is_zero(arb_midref(x)) ? -1e300
                    : (double) arf_abs_bound_lt_2exp_si(arb_midref(x));
                continue;
            }
            else
            {
                sdr_mul_fmpzi(RK(k + 1), RK(k), c0, 0, real, cur);
                acb_addmul_fmpz(RK(k + 1), RK(k - 1), q, cur);
                sdr_mul_fmpzi(RK(k + 1), RK(k - 2), c2, 1, real, cur);
                sdr_mul_fmpzi(RK(k + 1), RK(k - 3), cA, 1, real, cur);
                sdr_mul_fmpzi(RK(k + 1), RK(k - 5), c4, 1, real, cur);
                acb_div_fmpz(RK(k + 1), RK(k + 1), Dk, cur);
                sdr_take_rad(em, RK(k + 1), 1);
            }

            /* plus the propagated errors over D (k+1) */
            mag_mul(tm, EK(k), m0);
            mag_set_fmpz(mD, q);
            mag_addmul(tm, EK(k - 1), mD);
            mag_addmul(tm, EK(k - 2), m2);
            sdr_mag_fmpzi(mA, cA);
            mag_addmul(tm, EK(k - 3), mA);
            mag_addmul(tm, EK(k - 5), m4);
            mag_set_fmpz_lower(mD, Dk);
            mag_div(tm, tm, mD);
            mag_add(EK(k + 1), em, tm);

            acb_get_mag(tm, RK(k + 1));
            lr[k + 1] = mag_is_zero(tm) ? -1e300 : mag_get_d_log2_approx(tm);
        }
        kdone = FLINT_MAX(kdone, klim);

        /* the block j0 <= j < j1 by the Horner scheme, relative to
           (2 j0 - 1)!! w^j0 (the later terms by their majorant) */
        ltmax = (j1 < J) ? smax[2 * j1] : -1e300;
        acb_set(Sb, RK(2 * (j1 - 1)));
        mag_set(em, EK(2 * (j1 - 1)));
        for (k = j1 - 2; k >= j0; k--)
        {
            slong p2;
            double lt = lr[2 * k + 2] + sdr_lfac_dfac(k + 1) + (k + 1) * lx;

            ltmax = FLINT_MAX(ltmax, lt);
            lt = FLINT_MAX(ltmax, lr[2 * k] + sdr_lfac_dfac(k) + k * lx);
            p2 = wp + (slong) ceil(FLINT_MIN(lt, 0.0)) + 4;
            p2 = FLINT_MAX(p2, 64);
            p2 = FLINT_MIN(p2, wp);

            mag_mul(em, em, mw);
            mag_mul_ui(em, em, 2 * k + 1);
            mag_add(em, em, EK(2 * k));

            sdr_mul_fmpzi(Sb, Sb, ca, 0, real, p2);
            acb_mul_ui(Sb, Sb, 2 * k + 1, p2);
            acb_div_fmpz(Sb, Sb, den, p2);
            acb_add(Sb, Sb, RK(2 * k), p2);
            sdr_take_rad(tm, Sb, 1);
            mag_add(em, em, tm);
        }
        acb_add_error_mag(Sb, em);

        if (j0 == 0)
            acb_swap(S, Sb);
        else
        {
            acb_mul(t, Sb, P, wp);
            acb_add(S, S, t, wp);
        }

        /* the prefactor (2 j1 - 1)!! w^j1 for the next block, by the
           exact product of the factors of the block, at the precision
           for the largest of the later terms */
        if (j1 < J)
        {
            slong pp = wp + (slong) ceil(FLINT_MIN(smax[2 * j1], 0.0)) + 4;

            pp = FLINT_MAX(pp, 64);
            pp = FLINT_MIN(pp, wp);
            fmpzi_one(cA);
            for (k = j0; k < j1; k++)
            {
                fmpzi_mul(cA, cA, ca);
                fmpz_mul_ui(fmpzi_realref(cA), fmpzi_realref(cA), 2 * k + 1);
                fmpz_mul_ui(fmpzi_imagref(cA), fmpzi_imagref(cA), 2 * k + 1);
            }
            fmpz_pow_ui(q, den, j1 - j0);
            sdr_mul_fmpzi(P, P, cA, 0, real, pp);
            acb_div_fmpz(P, P, q, pp);
        }
    }
#undef RK
#undef EK

    _acb_vec_clear(r, L);
    _mag_vec_clear(e, L);
    _acb_vec_clear(Sb, 1);
    acb_clear(P); acb_clear(t);
    flint_free(lm);
    flint_free(smax);
    flint_free(lr - 5);
    fmpzi_clear(c0); fmpzi_clear(c2); fmpzi_clear(c4); fmpzi_clear(cA); fmpzi_clear(ca);
    fmpz_clear(q); fmpz_clear(Dk); fmpz_clear(den);
    mag_clear(m0); mag_clear(m2); mag_clear(m4); mag_clear(mA); mag_clear(mD);
    mag_clear(em); mag_clear(tm); mag_clear(mw);
}

void
_acb_hypgeom_sd_series_sum_rational(acb_t S, const fmpzi_t a, const fmpzi_t n, const fmpzi_t c,
    const fmpz_t D, slong K, slong wp, int bsplit)
{
    sdr_ctx ctx;
    fmpzi_t ar, nr, cr;
    fmpz_t Dr, g;

    if (K < 2)
    {
        acb_one(S);
        return;
    }

    /* (without the common content of a, n, c and D, which only makes
       the integers of the recurrence longer: for real data the
       denominator of the rational point appears squared in D) */
    fmpzi_init(ar); fmpzi_init(nr); fmpzi_init(cr);
    fmpz_init(Dr); fmpz_init(g);
    fmpz_gcd(g, D, fmpzi_realref(a));
    fmpz_gcd(g, g, fmpzi_imagref(a));
    fmpz_gcd(g, g, fmpzi_realref(n));
    fmpz_gcd(g, g, fmpzi_imagref(n));
    fmpz_gcd(g, g, fmpzi_realref(c));
    fmpz_gcd(g, g, fmpzi_imagref(c));
    if (fmpz_is_zero(g))
        fmpz_one(g);
    fmpz_divexact(fmpzi_realref(ar), fmpzi_realref(a), g);
    fmpz_divexact(fmpzi_imagref(ar), fmpzi_imagref(a), g);
    fmpz_divexact(fmpzi_realref(nr), fmpzi_realref(n), g);
    fmpz_divexact(fmpzi_imagref(nr), fmpzi_imagref(n), g);
    fmpz_divexact(fmpzi_realref(cr), fmpzi_realref(c), g);
    fmpz_divexact(fmpzi_imagref(cr), fmpzi_imagref(c), g);
    fmpz_divexact(Dr, D, g);
    if (fmpz_sgn(Dr) < 0)
    {
        fmpz_neg(Dr, Dr);
        fmpzi_neg(ar, ar);
        fmpzi_neg(nr, nr);
        fmpzi_neg(cr, cr);
    }

    ctx.a = *ar;
    ctx.n = *nr;
    ctx.c = *cr;
    ctx.D = *Dr;
    ctx.real = fmpz_is_zero(fmpzi_imagref(a)) && fmpz_is_zero(fmpzi_imagref(n))
        && fmpz_is_zero(fmpzi_imagref(c));

    if (bsplit)
    {
        acb_ptr X;
        slong i;

        X = _acb_vec_init(SDR_D);
        acb_one(X + 0);
        for (i = 1; i < SDR_D; i++)
            acb_zero(X + i);
        acb_zero(S);
        sdr_eval(X, S, &ctx, K / 2, wp);
        _acb_vec_clear(X, SDR_D);
    }
    else
    {
        sdr_seq_eval(S, &ctx, K, wp);
    }

    fmpzi_clear(ar); fmpzi_clear(nr); fmpzi_clear(cr);
    fmpz_clear(Dr); fmpz_clear(g);
}

/* the height (bit size of numerator and denominator) of a dyadic number */
slong
_acb_hypgeom_sd_rational_height(const arf_t x)
{
    slong e, b;

    if (arf_is_zero(x))
        return 0;
    if (!arf_is_finite(x) || arf_cmpabs_2exp_si(x, 1000) > 0 || arf_cmpabs_2exp_si(x, -1000) < 0)
        return WORD_MAX / 4;

    b = arf_bits(x);
    e = arf_abs_bound_lt_2exp_si(x);   /* x = m 2^(e - b) with b-bit m */
    return FLINT_MAX(e, b - e);
}

/* the first positive continued fraction convergent z1 of z0 > 0 with
   xs |z1 - z0| <= 1/4; returns 0 on failure.  (A convergent with
   denominator q approximates to about 1/q^2: its height is about half
   that of a dyadic approximation of the same accuracy.) */
int
_acb_hypgeom_sd_rational_convergent(fmpq_t z1, const arb_t z0, const arb_t xs)
{
    fmpz * cf;
    fmpq_t q0, rem;
    fmpz_t p0, p1, q1, qq, tt;
    arb_t t;
    mag_t m;
    slong n, k;
    int ok = 0;

    if (!arb_is_positive(z0))
        return 0;

    cf = _fmpz_vec_init(80);
    fmpq_init(q0); fmpq_init(rem);
    fmpz_init(p0); fmpz_init(p1); fmpz_init(q1); fmpz_init(qq); fmpz_init(tt);
    arb_init(t); mag_init(m);

    arf_get_fmpq(q0, arb_midref(z0));
    n = fmpq_get_cfrac(cf, rem, q0, 80);

    fmpz_one(p0); fmpz_zero(qq);
    fmpz_set(p1, cf + 0); fmpz_one(q1);
    for (k = 0; k < n; k++)
    {
        fmpz_set(fmpq_numref(z1), p1);
        fmpz_set(fmpq_denref(z1), q1);
        arb_set_fmpq(t, z1, 192);
        arb_sub(t, t, z0, 192);
        arb_abs(t, t);
        arb_mul(t, t, xs, 192);
        arb_mul_2exp_si(t, t, 2);
        arb_get_mag(m, t);
        if (mag_cmp_2exp_si(m, 0) <= 0 && fmpz_sgn(p1) > 0)
        {
            ok = 1;
            break;
        }
        if (k + 1 < n)
        {
            fmpz_set(tt, p1); fmpz_mul(p1, p1, cf + k + 1); fmpz_add(p1, p1, p0); fmpz_swap(p0, tt);
            fmpz_set(tt, q1); fmpz_mul(q1, q1, cf + k + 1); fmpz_add(q1, q1, qq); fmpz_swap(qq, tt);
        }
    }

    _fmpz_vec_clear(cf, 80);
    fmpq_clear(q0); fmpq_clear(rem);
    fmpz_clear(p0); fmpz_clear(p1); fmpz_clear(q1); fmpz_clear(qq); fmpz_clear(tt);
    arb_clear(t); mag_clear(m);
    return ok;
}

/* Jets in nu ****************************************************************/

/*
    For nu = nu_0 + e at the same point w~ (a - b = nu_0 + delta_0 fixed by
    the point), phi(w~ + u) - phi(w~) gains -e u, and the recurrence
    -2e (rho_k - rho_(k-2)) (sd_series.c, sds_sum_jet): in row 0 of T(k),
    2c becomes 2c - 2D e and 4n + 2c becomes 4n + 2c + 2D e.  A two-step
    leaf is then a polynomial of degree 2 in e, computed from the leaves
    at e = 0, 1, -1 (integer data, so sdr_leaf applies with c -/+ D,
    n +/- D); q does not depend on e.  The products of the binary
    splitting are over Z[i][e] / e^m, with the coefficients of e^k as
    matrices; the state and the sum are series in e.
*/

typedef struct
{
    sdr_node * T;     /* T[k]: the coefficient of e^k (q of T[0] used) */
    slong m;
}
sdrj_node;

static void
sdrj_node_init(sdrj_node * N, slong m)
{
    slong k;
    N->m = m;
    N->T = flint_malloc(sizeof(sdr_node) * m);
    for (k = 0; k < m; k++)
        sdr_node_init(N->T + k);
}

static void
sdrj_node_clear(sdrj_node * N)
{
    slong k;
    for (k = 0; k < N->m; k++)
        sdr_node_clear(N->T + k);
    flint_free(N->T);
}

static void
sdrj_leaf(sdrj_node * N, slong j, const sdr_ctx * ctx)
{
    sdr_ctx cp = *ctx, cm = *ctx;
    sdr_node P, M;
    fmpz_t cpr, cmr, npr, nmr;
    slong m = N->m, k;
    int real = ctx->real;

    sdr_leaf(N->T + 0, j, ctx);
    for (k = 1; k < m; k++)
    {
        fmpz_mat_zero(N->T[k].Tr);
        if (!real)
            fmpz_mat_zero(N->T[k].Ti);
    }
    if (m == 1)
        return;

    fmpz_init(cpr); fmpz_init(cmr); fmpz_init(npr); fmpz_init(nmr);
    sdr_node_init(&P);
    sdr_node_init(&M);

    /* e = 1: c - D, n + D; e = -1: c + D, n - D (real parts) */
    fmpz_sub(cpr, fmpzi_realref(&ctx->c), &ctx->D);
    fmpz_add(npr, fmpzi_realref(&ctx->n), &ctx->D);
    fmpz_add(cmr, fmpzi_realref(&ctx->c), &ctx->D);
    fmpz_sub(nmr, fmpzi_realref(&ctx->n), &ctx->D);
    cp.c = ctx->c; cp.n = ctx->n;
    cm.c = ctx->c; cm.n = ctx->n;
    *fmpzi_realref(&cp.c) = *cpr;
    *fmpzi_realref(&cp.n) = *npr;
    *fmpzi_realref(&cm.c) = *cmr;
    *fmpzi_realref(&cm.n) = *nmr;

    sdr_leaf(&P, j, &cp);
    sdr_leaf(&M, j, &cm);

    /* T1 = (P - M) / 2, T2 = (P + M) / 2 - T0 */
    fmpz_mat_sub(N->T[1].Tr, P.Tr, M.Tr);
    fmpz_mat_scalar_divexact_si(N->T[1].Tr, N->T[1].Tr, 2);
    if (!real)
    {
        fmpz_mat_sub(N->T[1].Ti, P.Ti, M.Ti);
        fmpz_mat_scalar_divexact_si(N->T[1].Ti, N->T[1].Ti, 2);
    }
    if (m > 2)
    {
        fmpz_mat_add(N->T[2].Tr, P.Tr, M.Tr);
        fmpz_mat_scalar_divexact_si(N->T[2].Tr, N->T[2].Tr, 2);
        fmpz_mat_sub(N->T[2].Tr, N->T[2].Tr, N->T[0].Tr);
        if (!real)
        {
            fmpz_mat_add(N->T[2].Ti, P.Ti, M.Ti);
            fmpz_mat_scalar_divexact_si(N->T[2].Ti, N->T[2].Ti, 2);
            fmpz_mat_sub(N->T[2].Ti, N->T[2].Ti, N->T[0].Ti);
        }
    }

    /* (the accumulator row: q e_0, constant) */
    fmpz_zero(fmpz_mat_entry(N->T[1].Tr, SDR_D, 0));
    if (m > 2)
        fmpz_zero(fmpz_mat_entry(N->T[2].Tr, SDR_D, 0));

    sdr_node_clear(&P);
    sdr_node_clear(&M);
    fmpz_clear(cpr); fmpz_clear(cmr); fmpz_clear(npr); fmpz_clear(nmr);
}

/* (Pr + i Pi) += (Ar + i Ai)(Br + i Bi), A (d+1) x d, B d x d */
static void
sdrj_addmul(fmpz_mat_t Pr, fmpz_mat_t Pi, const fmpz_mat_t Ar, const fmpz_mat_t Ai,
    const fmpz_mat_t Br, const fmpz_mat_t Bi, int real)
{
    fmpz_mat_t P, Q, U, S2, S1;
    slong d = SDR_D;

    fmpz_mat_init(P, d + 1, d);
    sdr_mat_mul(P, Ar, Br);
    if (real)
    {
        fmpz_mat_add(Pr, Pr, P);
        fmpz_mat_clear(P);
        return;
    }
    fmpz_mat_init(Q, d + 1, d);
    fmpz_mat_init(U, d + 1, d);
    fmpz_mat_init(S2, d + 1, d);
    fmpz_mat_init(S1, d, d);
    fmpz_mat_add(S2, Ar, Ai);
    fmpz_mat_add(S1, Br, Bi);
    sdr_mat_mul(Q, Ai, Bi);
    sdr_mat_mul(U, S2, S1);
    fmpz_mat_sub(U, U, P);
    fmpz_mat_sub(U, U, Q);
    fmpz_mat_sub(P, P, Q);
    fmpz_mat_add(Pr, Pr, P);
    fmpz_mat_add(Pi, Pi, U);
    fmpz_mat_clear(P); fmpz_mat_clear(Q); fmpz_mat_clear(U);
    fmpz_mat_clear(S2); fmpz_mat_clear(S1);
}

/* N1 = N2 N1 over Z[i][e] / e^m */
static void
sdrj_combine(sdrj_node * N1, const sdrj_node * N2, int real)
{
    slong m = N1->m, d = SDR_D, i, k, j;
    fmpz_mat_struct * Pr, * Pi;

    Pr = flint_malloc(sizeof(fmpz_mat_struct) * m);
    Pi = flint_malloc(sizeof(fmpz_mat_struct) * m);
    for (k = 0; k < m; k++)
    {
        fmpz_mat_init(Pr + k, d + 1, d);
        fmpz_mat_init(Pi + k, d + 1, d);
    }

    for (k = 0; k < m; k++)
    {
        for (i = 0; i <= k; i++)
        {
            fmpz_mat_t Rr, Ri;
            fmpz_mat_window_init(Rr, N1->T[k - i].Tr, 0, 0, d, d);
            fmpz_mat_window_init(Ri, N1->T[k - i].Ti, 0, 0, d, d);
            if (!fmpz_mat_is_zero(N2->T[i].Tr) || (!real && !fmpz_mat_is_zero(N2->T[i].Ti)))
                sdrj_addmul(Pr + k, Pi + k, N2->T[i].Tr, N2->T[i].Ti, Rr, Ri, real);
            fmpz_mat_window_clear(Rr);
            fmpz_mat_window_clear(Ri);
        }
        /* last row += q2 c1_k */
        for (j = 0; j < d; j++)
        {
            fmpz_addmul(fmpz_mat_entry(Pr + k, d, j), N2->T[0].q, fmpz_mat_entry(N1->T[k].Tr, d, j));
            if (!real)
                fmpz_addmul(fmpz_mat_entry(Pi + k, d, j), N2->T[0].q, fmpz_mat_entry(N1->T[k].Ti, d, j));
        }
    }

    for (k = 0; k < m; k++)
    {
        fmpz_mat_swap(N1->T[k].Tr, Pr + k);
        if (!real)
            fmpz_mat_swap(N1->T[k].Ti, Pi + k);
        fmpz_mat_clear(Pr + k);
        fmpz_mat_clear(Pi + k);
    }
    fmpz_mul(N1->T[0].q, N1->T[0].q, N2->T[0].q);
    flint_free(Pr);
    flint_free(Pi);
}

static void
sdrj_bsplit(sdrj_node * R, const sdr_ctx * ctx, slong a, slong b)
{
    if (b - a == 1)
    {
        sdrj_leaf(R, a, ctx);
    }
    else
    {
        sdrj_node N2;
        slong mid = a + (b - a) / 2;

        sdrj_node_init(&N2, R->m);
        sdrj_bsplit(R, ctx, a, mid);
        sdrj_bsplit(&N2, ctx, mid, b);
        sdrj_combine(R, &N2, ctx->real);
        sdrj_node_clear(&N2);
    }
}

/* (X, S) = (T X, q S + T[d] X) over series in e: X[i * m + k] is the
   coefficient of e^k of state i */
static void
sdrj_apply(acb_ptr X, acb_ptr S, const sdrj_node * N, int real, slong xprec, slong prec)
{
    slong m = N->m, d = SDR_D, i, j, k;
    acb_ptr Y, xs, ys;
    acb_t s;

    Y = _acb_vec_init((d + 1) * m);
    xs = _acb_vec_init(d);
    ys = _acb_vec_init(d + 1);
    acb_init(s);

    for (k = 0; k < m; k++)
    {
        for (j = 0; j <= k; j++)
        {
            const sdr_node * T = N->T + j;
            /* the states' coefficients of e^(k - j) */
            for (i = 0; i < d; i++)
                acb_set(xs + i, X + i * m + (k - j));
            for (i = 0; i <= d; i++)
            {
                slong p = (i < d) ? xprec : prec;
                acb_ptr y = Y + i * m + k;

                arb_dot_fmpz(acb_realref(y), acb_realref(y), 0, acb_realref(xs), 2,
                    fmpz_mat_entry(T->Tr, i, 0), 1, d, p);
                arb_dot_fmpz(acb_imagref(y), acb_imagref(y), 0, acb_imagref(xs), 2,
                    fmpz_mat_entry(T->Tr, i, 0), 1, d, p);
                if (!real)
                {
                    arb_dot_fmpz(acb_realref(y), acb_realref(y), 1, acb_imagref(xs), 2,
                        fmpz_mat_entry(T->Ti, i, 0), 1, d, p);
                    arb_dot_fmpz(acb_imagref(y), acb_imagref(y), 0, acb_realref(xs), 2,
                        fmpz_mat_entry(T->Ti, i, 0), 1, d, p);
                }
            }
        }
        /* S_k = q S_k + (T[d] X)_k */
        acb_mul_fmpz(s, S + k, N->T[0].q, prec);
        acb_add(S + k, s, Y + d * m + k, prec);
    }

    _acb_vec_set(X, Y, d * m);

    _acb_vec_clear(Y, (d + 1) * m);
    _acb_vec_clear(xs, d);
    _acb_vec_clear(ys, d + 1);
    acb_clear(s);
}

/* step by step, in ball arithmetic (multiplications by the short Gaussian
   integers of the recurrence), with the sum by Horner's rule on blocks
   of SDRJ_BLOCK terms (x = -1/(4A) = -D conj(a) / (4 |a|^2) by short
   integers; between the blocks the factor (2j-1)!! x^j as a ball): O(m)
   memory per block */
#define SDRJ_BLOCK 64

/* z = x (2j+1) g / nq */
static void
sdrj_mulx(acb_t z, const acb_t x, ulong f, const fmpzi_t g, const fmpz_t nq, int real, slong wp)
{
    sdr_mul_fmpzi(z, x, g, 0, real, wp);
    acb_mul_ui(z, z, f, wp);
    acb_div_fmpz(z, z, nq, wp);
}

static void
sdrj_seq_eval(acb_ptr S, slong m, const sdr_ctx * ctx, slong K, slong wp)
{
    acb_ptr st[6], nw, buf, T;
    acb_t t, u, lam;
    fmpzi_t c0, c2, c3, c5, g;
    fmpz_t Dk, q, nq;
    slong k, j, i, b, nb = 0, j0 = 0, J = K / 2;
    int real = ctx->real, lower = 0;
    double * lm, * smax, * lr, la0 = 0.0, la2 = 0.0, la4 = 0.0, la8 = 0.0;

    for (i = 0; i < 6; i++)
        st[i] = _acb_vec_init(m);
    buf = _acb_vec_init(SDRJ_BLOCK * m);
    T = _acb_vec_init(m);
    acb_init(t); acb_init(u); acb_init(lam);
    fmpzi_init(c0); fmpzi_init(c2); fmpzi_init(c3); fmpzi_init(c5); fmpzi_init(g);
    fmpz_init(Dk); fmpz_init(q); fmpz_init(nq);

    /* 2c, 4n + 2c, -4a; g = -D conj(a), nq = 4 |a|^2 */
    fmpz_mul_2exp(fmpzi_realref(c0), fmpzi_realref(&ctx->c), 1);
    fmpz_mul_2exp(fmpzi_imagref(c0), fmpzi_imagref(&ctx->c), 1);
    fmpz_mul_2exp(fmpzi_realref(c2), fmpzi_realref(&ctx->n), 2);
    fmpz_add(fmpzi_realref(c2), fmpzi_realref(c2), fmpzi_realref(c0));
    fmpz_mul_2exp(fmpzi_imagref(c2), fmpzi_imagref(&ctx->n), 2);
    fmpz_add(fmpzi_imagref(c2), fmpzi_imagref(c2), fmpzi_imagref(c0));
    fmpz_mul_si(fmpzi_realref(c5), fmpzi_realref(&ctx->a), -4);
    fmpz_mul_si(fmpzi_imagref(c5), fmpzi_imagref(&ctx->a), -4);
    fmpzi_conj(g, &ctx->a);
    fmpz_neg(fmpzi_realref(g), fmpzi_realref(g));
    fmpz_neg(fmpzi_imagref(g), fmpzi_imagref(g));
    fmpz_mul(fmpzi_realref(g), fmpzi_realref(g), &ctx->D);
    fmpz_mul(fmpzi_imagref(g), fmpzi_imagref(g), &ctx->D);
    fmpzi_norm(nq, &ctx->a);
    fmpz_mul_2exp(nq, nq, 2);

    /* (the precision of the steps lowered with the size of the terms,
       as in sdr_seq_eval for the values, from the majorant of the jet,
       the linear term widened by 1: K_nu(z), nu ~ 1.44 10^6, z ~ nu / 20,
       len 2, at 10^5 bits 6.8 -> 2.8 s, at 33220 bits 0.58 -> 0.30 s) */
    lm = flint_malloc(sizeof(double) * (K + 1));
    smax = flint_malloc(sizeof(double) * (K + 2));
    lr = flint_malloc(sizeof(double) * (K + 6));
    lr += 5;
    {
        double aA = sdr_ratio_d(&ctx->a, &ctx->D), anu = sdr_ratio_d(&ctx->n, &ctx->D),
            adl = sdr_ratio_d(&ctx->c, &ctx->D) + 1.0, lx, v;

        if (aA > 0.0 && aA < 1e300 && anu < 1e300 && adl < 1e300)
        {
            lx = -log2(4.0 * aA);
            la0 = log2(2.0 * adl + 1e-300);
            la2 = log2(4.0 * anu + 2.0 * adl + 1e-300);
            la4 = log2(4.0 * aA + 1e-300);
            la8 = aA;
            _acb_hypgeom_sd_series_majorant(lm, aA, anu, adl, K);
            smax[K] = smax[K + 1] = -1e300;
            for (k = K - 1; k >= 0; k--)
            {
                v = -1e300;
                if (k % 2 == 0)
                    v = lm[k] + sdr_lfac_dfac(k / 2) + (k / 2) * lx;
                smax[k] = FLINT_MAX(v, smax[k + 1]);
            }
            lower = 1;
        }
    }
    for (k = -5; k <= K; k++)
        lr[k] = -1e300;
    lr[0] = 0.0;

    _acb_vec_zero(S, m);
    acb_one(lam);
    acb_one(st[0]);
    k = 0;

    for (;;)
    {
        /* rho_k, k = 2 (j0 + nb), into the block */
        _acb_vec_set(buf + nb * m, st[0], m);
        nb++;

        /* the block: S += lam sum_b (lam_(j0+b) / lam_(j0)) rho_(2(j0+b)) */
        if (nb == SDRJ_BLOCK || j0 + nb == J)
        {
            slong bp = wp;
            if (lower && smax[2 * j0] > -1e100 && smax[0] > -1e100)
            {
                bp = wp + (slong) ceil(FLINT_MIN(smax[2 * j0] - smax[0], 0.0)) + 8 + FLINT_BIT_COUNT(J);
                bp = FLINT_MAX(bp, 64);
                bp = FLINT_MIN(bp, wp);
            }
            _acb_vec_set(T, buf + (nb - 1) * m, m);
            for (b = nb - 2; b >= 0; b--)
                for (j = 0; j < m; j++)
                {
                    sdrj_mulx(t, T + j, 2 * (j0 + b) + 1, g, nq, real, bp);
                    acb_add(T + j, t, buf + b * m + j, bp);
                }
            for (j = 0; j < m; j++)
                acb_addmul(S + j, T + j, lam, wp);
            /* lam *= prod_b (2 (j0 + b) + 1) g / nq, as one exact product
               (not nb products and divisions at full precision) */
            {
                fmpzi_t G;
                fmpz_t F, Q;
                fmpzi_init(G); fmpz_init(F); fmpz_init(Q);
                fmpzi_pow_ui(G, g, nb);
                fmpz_one(F);
                for (b = 0; b < nb; b++)
                    fmpz_mul_ui(F, F, 2 * (j0 + b) + 1);
                fmpz_mul(fmpzi_realref(G), fmpzi_realref(G), F);
                fmpz_mul(fmpzi_imagref(G), fmpzi_imagref(G), F);
                fmpz_pow_ui(Q, nq, nb);
                sdr_mul_fmpzi(lam, lam, G, 0, real, wp);
                acb_div_fmpz(lam, lam, Q, wp);
                fmpzi_clear(G); fmpz_clear(F); fmpz_clear(Q);
            }
            j0 += nb;
            nb = 0;
            if (j0 == J)
                break;
        }

        /* two steps of the recurrence:
           D (k+1) rho_(k+1) = 2c rho_k + 2kD rho_(k-1) + (4n + 2c) rho_(k-2)
             + ((1 - k) D + 8a) rho_(k-3) - 4a rho_(k-5)
             - 2D e (rho_k - rho_(k-2)) */
        for (i = 0; i < 2; i++, k++)
        {
            slong cur = wp;

            if (lower && k + 1 <= K)
            {
                double lsum = FLINT_MAX(FLINT_MAX(lr[k] + la0, lr[k - 1] + log2(2.0 * k + 1.0)),
                                 FLINT_MAX(lr[k - 2] + la2, FLINT_MAX(lr[k - 3] + log2(fabs(1.0 - k) + 8.0 * la8 + 2.0),
                                                                      lr[k - 5] + la4))) + 2.4 - log2(k + 1.0);
                if (!(lsum < -1e100 || smax[k + 1] < -1e100 || lm[k + 1] < -1e100))
                {
                    cur = wp + (slong) ceil(FLINT_MIN(lsum + smax[k + 1] - lm[k + 1], 0.0)) + 4 + 2 * m;
                    cur = FLINT_MAX(cur, 64);
                    cur = FLINT_MIN(cur, wp);
                }
            }

            nw = st[5];
            fmpz_mul_si(fmpzi_realref(c3), &ctx->D, 1 - k);
            fmpz_addmul_ui(fmpzi_realref(c3), fmpzi_realref(&ctx->a), 8);
            fmpz_mul_ui(fmpzi_imagref(c3), fmpzi_imagref(&ctx->a), 8);
            fmpz_mul_si(Dk, &ctx->D, 2 * k);
            fmpz_mul_ui(q, &ctx->D, k + 1);

            /* (nw = st[5]: rho_(k-5) at the same index only) */
            for (j = m - 1; j >= 0; j--)
            {
                sdr_mul_fmpzi(u, st[5] + j, c5, 0, real, cur);
                sdr_mul_fmpzi(u, st[0] + j, c0, 1, real, cur);
                arb_addmul_fmpz(acb_realref(u), acb_realref(st[1] + j), Dk, cur);
                arb_addmul_fmpz(acb_imagref(u), acb_imagref(st[1] + j), Dk, cur);
                sdr_mul_fmpzi(u, st[2] + j, c2, 1, real, cur);
                sdr_mul_fmpzi(u, st[3] + j, c3, 1, real, cur);
                if (j > 0)
                {
                    acb_sub(t, st[0] + j - 1, st[2] + j - 1, cur);
                    acb_mul_fmpz(t, t, &ctx->D, cur);
                    acb_mul_2exp_si(t, t, 1);
                    acb_sub(u, u, t, cur);
                }
                acb_div_fmpz(nw + j, u, q, cur);
            }
            if (lower && k + 1 <= K)
            {
                mag_t mm, mx;
                mag_init(mm); mag_init(mx);
                for (j = 0; j < m; j++)
                {
                    acb_get_mag(mx, nw + j);
                    mag_max(mm, mm, mx);
                }
                lr[k + 1] = mag_is_zero(mm) ? -1e300 : mag_get_d_log2_approx(mm);
                mag_clear(mm); mag_clear(mx);
            }
            {
                int ii;
                for (ii = 5; ii > 0; ii--)
                    st[ii] = st[ii - 1];
                st[0] = nw;
            }
        }
    }

    flint_free(lm);
    flint_free(smax);
    flint_free(lr - 5);
    for (i = 0; i < 6; i++)
        _acb_vec_clear(st[i], m);
    _acb_vec_clear(buf, SDRJ_BLOCK * m);
    _acb_vec_clear(T, m);
    acb_clear(t); acb_clear(u); acb_clear(lam);
    fmpzi_clear(c0); fmpzi_clear(c2); fmpzi_clear(c3); fmpzi_clear(c5); fmpzi_clear(g);
    fmpz_clear(Dk); fmpz_clear(q); fmpz_clear(nq);
}

void
_acb_hypgeom_sd_series_sum_rational_jet(acb_ptr S, slong m, const fmpzi_t a, const fmpzi_t n, const fmpzi_t c,
    const fmpz_t D, slong K, slong wp, int bsplit)
{
    sdr_ctx ctx;
    acb_ptr X;
    sdrj_node C;
    arb_t Q;
    fmpzi_t ar, nr, cr;
    fmpz_t Dr, g;
    double * smax = NULL, * lm = NULL;
    slong N = K / 2, l, len, k;

    _acb_vec_zero(S, m);
    if (K < 2 || m <= 0)
    {
        if (m > 0)
            acb_one(S);
        return;
    }

    /* (without the common content of a, n, c and D, as for the values:
       the e-terms are multiples of D, so the same scaling applies) */
    fmpzi_init(ar); fmpzi_init(nr); fmpzi_init(cr);
    fmpz_init(Dr); fmpz_init(g);
    fmpz_gcd(g, D, fmpzi_realref(a));
    fmpz_gcd(g, g, fmpzi_imagref(a));
    fmpz_gcd(g, g, fmpzi_realref(n));
    fmpz_gcd(g, g, fmpzi_imagref(n));
    fmpz_gcd(g, g, fmpzi_realref(c));
    fmpz_gcd(g, g, fmpzi_imagref(c));
    if (fmpz_is_zero(g))
        fmpz_one(g);
    fmpz_divexact(fmpzi_realref(ar), fmpzi_realref(a), g);
    fmpz_divexact(fmpzi_imagref(ar), fmpzi_imagref(a), g);
    fmpz_divexact(fmpzi_realref(nr), fmpzi_realref(n), g);
    fmpz_divexact(fmpzi_imagref(nr), fmpzi_imagref(n), g);
    fmpz_divexact(fmpzi_realref(cr), fmpzi_realref(c), g);
    fmpz_divexact(fmpzi_imagref(cr), fmpzi_imagref(c), g);
    fmpz_divexact(Dr, D, g);
    if (fmpz_sgn(Dr) < 0)
    {
        fmpz_neg(Dr, Dr);
        fmpzi_neg(ar, ar);
        fmpzi_neg(nr, nr);
        fmpzi_neg(cr, cr);
    }

    ctx.a = *ar;
    ctx.n = *nr;
    ctx.c = *cr;
    ctx.D = *Dr;
    ctx.real = fmpz_is_zero(fmpzi_imagref(a)) && fmpz_is_zero(fmpzi_imagref(n))
        && fmpz_is_zero(fmpzi_imagref(c));

    if (!bsplit)
    {
        sdrj_seq_eval(S, m, &ctx, K, wp);
        goto cleanup;
    }

    /* the precision of the state for the steps from l, as in sdr_eval
       (with the linear term widened by 1 for the jet) */
    lm = flint_malloc(sizeof(double) * (K + 1));
    smax = flint_malloc(sizeof(double) * (K + 2));
    {
        double aA, anu, adl, lx, v;

        aA = sdr_ratio_d(&ctx.a, &ctx.D);
        anu = sdr_ratio_d(&ctx.n, &ctx.D);
        adl = sdr_ratio_d(&ctx.c, &ctx.D) + 1.0;
        if (aA > 0.0 && aA < 1e300 && anu < 1e300 && adl < 1e300)
        {
            lx = -log2(4.0 * aA);
            _acb_hypgeom_sd_series_majorant(lm, aA, anu, adl, K);
            smax[K] = smax[K + 1] = -1e300;
            for (k = K - 1; k >= 0; k--)
            {
                v = -1e300;
                if (k % 2 == 0)
                    v = lm[k] + sdr_lfac_dfac(k / 2) + (k / 2) * lx;
                smax[k] = FLINT_MAX(v, smax[k + 1]);
            }
        }
        else
        {
            for (k = 0; k <= K + 1; k++)
                smax[k] = 0.0;
        }
    }

    X = _acb_vec_init(SDR_D * m);
    acb_one(X + 0);
    arb_init(Q);
    arb_one(Q);
    sdrj_node_init(&C, m);

    for (l = 0; l < N; l += len)
    {
        slong xprec = wp, chunk_bits;

        if (smax[2 * l] > -1e100 && smax[0] > -1e100)
            xprec = wp + (slong) ceil(FLINT_MIN(smax[2 * l] - smax[0], 0.0)) + 8 + FLINT_BIT_COUNT(N);
        xprec = FLINT_MAX(xprec, 64);
        xprec = FLINT_MIN(xprec, wp);
        chunk_bits = (slong) (SDR_CHUNK_FRAC * xprec) + 64;

        len = chunk_bits / (sdr_leaf_bits(&ctx, l) + 2);
        len = FLINT_MAX(len, SDR_CHUNK_MIN_LEN);
        len = FLINT_MIN(len, N - l);
        sdrj_bsplit(&C, &ctx, l, l + len);
        sdrj_apply(X, S, &C, ctx.real, xprec, wp);
        arb_mul_fmpz(Q, Q, C.T[0].q, wp);
    }

    arb_inv(Q, Q, wp);
    for (k = 0; k < m; k++)
        acb_mul_arb(S + k, S + k, Q, wp);

    sdrj_node_clear(&C);
    _acb_vec_clear(X, SDR_D * m);
    arb_clear(Q);

cleanup:
    flint_free(lm);
    flint_free(smax);
    fmpzi_clear(ar); fmpzi_clear(nr); fmpzi_clear(cr);
    fmpz_clear(Dr); fmpz_clear(g);
}
