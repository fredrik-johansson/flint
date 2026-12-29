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
    Taylor chords for the exp-log integrals (exp_log_integration.c), by
    binary splitting: the integral of exp(phi(t) - c),

        phi(t) = k + lambda t + sum_j mu_j Log(al_j + be_j t),

    over a cell [m - h, m + h] by the power series of the antiderivative
    at its centre m, for exact data at high precision, in place of the
    Gauss-Legendre rule.  With s = t - m, d_j = (al_j + be_j m) / be_j for
    the terms with be_j != 0, and the disk |s| < R free of the singular
    points and of the cuts (so that the principal logarithms split as
    Log(al_j + be_j m) + log(1 + s / d_j)),

        exp(phi(m + s) - phi(m)) = F(s) = exp(g1 s + sum_j mu_j r2(s / d_j)),
        r2(x) = log(1 + x) - x,  g1 = phi'(m),

    in sigma = s / R (R a power of two, |sigma| < 1 on the disk), F = e^h.
    The method is that of the binary splitting in sd_chord.c (which see):
    the rest by Cauchy with |F| <= e^(max Re h) on |sigma| = rho, bounded
    rigorously by arcs; the sum in chunks of matrix products.
*/

#include <math.h>
#include "acb.h"
#include "fmpq.h"
#include "fmpzi.h"
#include "thread_support.h"
#include "acb_hypgeom.h"
#include "acb_hypgeom/sd.h"
#include "acb_hypgeom/chord_impl.h"
#include "acb_hypgeom/exp_log_chord.h"

/* (the largest number of terms) */
#define ELC_KMAX 10000000
/* (the levels of refinement of the arcs for the extremes of Re h) */
#define ELC_ARC_DEPTH 6

/* log(1 + x) - x, for x not near -1 */
static cd
elc_r2_d(cd x)
{
    if (cd_abs(x) < 0.1)
    {
        /* -x^2/2 + x^3/3 - ... */
        cd s = cd_make(0.0, 0.0), p = cd_mul(x, x);
        int n;
        for (n = 2; n < 30; n++)
        {
            cd t = cd_scale(p, ((n % 2) ? 1.0 : -1.0) / n);
            s = cd_add(s, t);
            p = cd_mul(p, x);
        }
        return s;
    }
    else
    {
        cd l = cd_make(0.5 * log1p(2.0 * x.re + x.re * x.re + x.im * x.im), atan2(x.im, 1.0 + x.re));
        return cd_sub(l, x);
    }
}

static double
elc_reh_d(int nt, const cd * mu, const cd * d, cd g1, cd sg)
{
    cd v = cd_mul(g1, sg);
    int j;
    for (j = 0; j < nt; j++)
        v = cd_add(v, cd_mul(mu[j], elc_r2_d(cd_div(sg, d[j]))));
    return v.re;
}

/* estimates of the extremes of Re h on |sigma| = r */
static void
elc_reh_range_d(double * hi, double * lo, int nt, const cd * mu, const cd * d, cd g1, double r)
{
    double v[32], mx, mn, p, q, e;
    int j, jx = 0, jn = 0, N = 32;
    for (j = 0; j < N; j++)
    {
        v[j] = elc_reh_d(nt, mu, d, g1, cd_scale(cd_expi((2 * j + 1) * 3.141592653589793 / N), r));
        if (v[j] > v[jx]) jx = j;
        if (v[j] < v[jn]) jn = j;
    }
    p = v[(jx + N - 1) % N]; q = v[(jx + 1) % N];
    e = p + q - 2 * v[jx];
    mx = v[jx] + ((e < 0.0) ? -(q - p) * (q - p) / (8 * e) : 0.0);
    p = v[(jn + N - 1) % N]; q = v[(jn + 1) % N];
    e = p + q - 2 * v[jn];
    mn = v[jn] - ((e > 0.0) ? (q - p) * (q - p) / (8 * e) : 0.0);
    *hi = mx + 0.5 + 0.01 * fabs(mx);
    *lo = mn - 0.5 - 0.01 * fabs(mn);
}

/* h and h' at sigma, in res and der */
static void
elc_h_acb(acb_t res, acb_t der, int nt, acb_srcptr mu, acb_srcptr d, const acb_t g1,
    const acb_t sg, slong prec)
{
    acb_t x, l, t, u;
    int j;

    acb_init(x); acb_init(l); acb_init(t); acb_init(u);
    acb_zero(res);
    acb_zero(der);
    for (j = 0; j < nt; j++)
    {
        acb_div(x, sg, d + j, prec);
        /* r2 = log1p(x) - x; r2' = -x / (1 + x) (per d) */
        acb_log1p(l, x, prec);
        acb_sub(l, l, x, prec);
        acb_add_ui(u, x, 1, prec);
        acb_div(t, x, u, prec);
        acb_neg(t, t);
        acb_addmul(res, mu + j, l, prec);
        acb_div(t, t, d + j, prec);
        acb_addmul(der, mu + j, t, prec);
    }
    acb_addmul(res, g1, sg, prec);
    acb_add(der, der, g1, prec);
    acb_clear(x); acb_clear(l); acb_clear(t); acb_clear(u);
}

/* rigorous bounds hi >= max Re h, lo <= min Re h on |sigma| = r, by
   arcs with first- and second-order margins, the arcs refined where the
   bound passes the best value found by more than half a nat (as
   sdt_reh_range in sd_chord.c); needs r < |d_j| */
static void
elc_reh_range(arf_t hi, arf_t lo, int nt, acb_srcptr mu, acb_srcptr d, const acb_t g1,
    const mag_t r)
{
    slong prec = 64, j, N, nst, alloc, lev, jj;
    mag_t d1, d2, M2, t1, t2, dt, marg, am, ad, a, s1;
    acb_t y, hv, hd;
    arb_t sn, cs, f;
    arf_t bmax, bmin, fu, fl, e;
    fmpq_t th;
    slong * st;
    int pass;

    mag_init(d1); mag_init(d2); mag_init(M2); mag_init(t1); mag_init(t2); mag_init(dt); mag_init(marg);
    mag_init(am); mag_init(ad); mag_init(a); mag_init(s1);
    acb_init(y); acb_init(hv); acb_init(hd);
    arb_init(sn); arb_init(cs); arb_init(f);
    arf_init(bmax); arf_init(bmin); arf_init(fu); arf_init(fl); arf_init(e);
    fmpq_init(th);

    arf_neg_inf(hi);
    arf_pos_inf(lo);

    /* |h'| <= d1, |h''| <= d2 on |sigma| <= r: with a = r / |d|,
       |mu| (a / ((1-a) |d|), 1 / ((1-a)^2 |d|^2)), and |g1| more in d1 */
    mag_zero(d1);
    mag_zero(d2);
    for (j = 0; j < nt; j++)
    {
        acb_get_mag(am, mu + j);
        acb_get_mag_lower(ad, d + j);
        mag_div(a, r, ad);
        if (mag_cmp_2exp_si(a, 0) >= 0)
            goto cleanup;
        mag_one(s1);
        mag_sub_lower(s1, s1, a);
        mag_div(t1, a, s1);
        mag_div(t1, t1, ad);
        mag_one(t2);
        mag_div(t2, t2, s1);
        mag_div(t2, t2, s1);
        mag_div(t2, t2, ad);
        mag_div(t2, t2, ad);
        mag_addmul(d1, am, t1);
        mag_addmul(d2, am, t2);
    }
    acb_get_mag(t1, g1);
    mag_add(d1, d1, t1);
    mag_mul(M2, r, d1);
    mag_mul(t1, r, r);
    mag_mul(t1, t1, d2);
    mag_add(M2, M2, t1);

    N = (slong) ceil(3.2 * sqrt(mag_get_d(M2) / 4.0));
    N = FLINT_MAX(N, 16);
    N = FLINT_MIN(N, 1024);

    arf_neg_inf(bmax);
    arf_pos_inf(bmin);
    alloc = 2 * N + 64;
    st = flint_malloc(sizeof(slong) * 2 * alloc);

    for (pass = 0; pass < 2; pass++)
    {
        nst = 0;
        for (j = N - 1; j >= 0; j--)
        {
            st[2 * nst] = j;
            st[2 * nst + 1] = 0;
            nst++;
        }
        while (nst > 0)
        {
            nst--;
            jj = st[2 * nst];
            lev = st[2 * nst + 1];

            fmpq_set_si(th, 2 * jj + 1, N);
            fmpq_div_2exp(th, th, lev);
            mag_set_ui(dt, 4);
            mag_div_ui(dt, dt, N);
            mag_mul_2exp_si(dt, dt, -lev);
            arb_sin_cos_pi_fmpq(sn, cs, th, prec);
            arf_set_mag(arb_midref(f), r);
            mag_zero(arb_radref(f));
            arb_mul(acb_realref(y), cs, f, prec);
            arb_mul(acb_imagref(y), sn, f, prec);
            elc_h_acb(hv, hd, nt, mu, d, g1, y, prec);

            /* margin: min(|f'(t0)| dt + M2 dt^2 / 2, r d1 dt) */
            acb_get_mag(t1, hd);
            mag_mul(t1, t1, r);
            mag_mul(t1, t1, dt);
            mag_mul(t2, M2, dt);
            mag_mul(t2, t2, dt);
            mag_mul_2exp_si(t2, t2, -1);
            mag_add(t1, t1, t2);
            mag_mul(marg, r, d1);
            mag_mul(marg, marg, dt);
            mag_min(marg, marg, t1);

            if (!arb_is_finite(acb_realref(hv)) || !mag_is_finite(marg))
            {
                arf_pos_inf(hi);
                arf_neg_inf(lo);
                pass = 2;
                break;
            }

            arb_get_lbound_arf(fl, acb_realref(hv), prec);
            arb_get_ubound_arf(fu, acb_realref(hv), prec);
            arf_max(bmax, bmax, fl);
            arf_min(bmin, bmin, fu);
            if (pass == 0)
                continue;

            arb_set(f, acb_realref(hv));
            arb_add_error_mag(f, marg);
            arb_get_ubound_arf(fu, f, prec);
            arb_get_lbound_arf(fl, f, prec);
            {
                int ref;
                arf_sub(e, fu, bmax, prec, ARF_RND_UP);
                ref = (arf_cmp_2exp_si(e, -1) > 0);
                arf_sub(e, bmin, fl, prec, ARF_RND_UP);
                ref = ref || (arf_cmp_2exp_si(e, -1) > 0);
                if (ref && lev < ELC_ARC_DEPTH)
                {
                    if (nst + 2 > alloc)
                    {
                        alloc = 2 * alloc;
                        st = flint_realloc(st, sizeof(slong) * 2 * alloc);
                    }
                    st[2 * nst] = 2 * jj + 1;
                    st[2 * nst + 1] = lev + 1;
                    nst++;
                    st[2 * nst] = 2 * jj;
                    st[2 * nst + 1] = lev + 1;
                    nst++;
                    continue;
                }
            }
            arf_max(hi, hi, fu);
            arf_min(lo, lo, fl);
        }
    }
    flint_free(st);

cleanup:
    mag_clear(d1); mag_clear(d2); mag_clear(M2); mag_clear(t1); mag_clear(t2); mag_clear(dt); mag_clear(marg);
    mag_clear(am); mag_clear(ad); mag_clear(a); mag_clear(s1);
    acb_clear(y); acb_clear(hv); acb_clear(hd);
    arb_clear(sn); arb_clear(cs); arb_clear(f);
    arf_clear(bmax); arf_clear(bmin); arf_clear(fu); arf_clear(fl); arf_clear(e);
    fmpq_clear(th);
}

/*
    Binary splitting.  With d_j and g1 = R lambda +
    sum_j mu_j / d_j Gaussian rationals, the antiderivative
    I(sigma) = int_0^sigma F satisfies D I'' = P I' with

        D = prod_j (d_j + sigma),
        P = g1 D - sum_j (mu_j / d_j) sigma prod_(i != j) (d_i + sigma),

    both of degree nt (D_0 != 0), so that for I = sum c_n sigma^n
    (c_0 = 0, c_1 = 1)

        D_0 (n+2)(n+1) c_(n+2) = sum_(e=0)^nt (n+1-e) (P_e - (n-e) D_(e+1)) c_(n+1-e)

    (D_(nt+1) = 0).  With D, P scaled to Gaussian integers, y = Y / E and
    C_j = c_j y^j, the state s_n = (C_(n+1), ..., C_(n+1-nt)) steps by an
    integer matrix with the first row

        (n+1-e) Y^(e+1) E^(nt-e) (P_e - (n-e) D_(e+1)),

    the shift below, and the Gaussian integer denominator
    q = D_0 E^(nt+1) (n+2)(n+1).
    The chord is symmetric, [-y, y]: its integral I(y) - I(-y) is the sum
    of the C_j of odd j, twice.  Chunks of the product of about half the
    working precision are applied to the state in ball arithmetic.
*/

#define ELC_BS_R (ELC_MAXTERMS + 1)
#define ELC_BS_PAR_BITS 200000
#define ELC_BS_CHUNK_MIN 16

typedef struct
{
    fmpzi_struct P[ELC_BS_R * ELC_BS_R];
    fmpzi_struct R[ELC_BS_R];
    fmpzi_struct q;
}
elc_bs_node;

typedef struct
{
    int r;                        /* nt + 1 */
    fmpzi_struct A[ELC_BS_R];     /* Y^(e+1) E^(nt-e) P_e */
    fmpzi_struct B[ELC_BS_R];     /* Y^(e+1) E^(nt-e) D_(e+1) */
    fmpzi_t q0;                   /* D_0 E^(nt+1) */
}
elc_bs_ctx;

static void
elc_bs_node_init(elc_bs_node * n)
{
    int i;
    for (i = 0; i < ELC_BS_R * ELC_BS_R; i++)
        fmpzi_init(n->P + i);
    for (i = 0; i < ELC_BS_R; i++)
        fmpzi_init(n->R + i);
    fmpzi_init(&n->q);
}

static void
elc_bs_node_clear(elc_bs_node * n)
{
    int i;
    for (i = 0; i < ELC_BS_R * ELC_BS_R; i++)
        fmpzi_clear(n->P + i);
    for (i = 0; i < ELC_BS_R; i++)
        fmpzi_clear(n->R + i);
    fmpzi_clear(&n->q);
}

static void
elc_bs_node_swap(elc_bs_node * a, elc_bs_node * b)
{
    int i;
    for (i = 0; i < ELC_BS_R * ELC_BS_R; i++)
        fmpzi_swap(a->P + i, b->P + i);
    for (i = 0; i < ELC_BS_R; i++)
        fmpzi_swap(a->R + i, b->R + i);
    fmpzi_swap(&a->q, &b->q);
}

/* the step n: P = M(n), q, R = (2q, 0, ...) for even n (C_(n+1) of odd
   index, twice), else 0 */
static void
elc_bs_leaf(elc_bs_node * N, slong n, const elc_bs_ctx * ctx)
{
    int r = ctx->r, e, i;
    fmpzi_t t;

    fmpzi_init(t);
    for (i = 0; i < r * r; i++)
        fmpzi_zero(N->P + i);
    for (i = 0; i < r; i++)
        fmpzi_zero(N->R + i);

    for (e = 0; e < r && e <= n; e++)
    {
        /* (n+1-e) (A_e - (n-e) B_e) */
        sdt_fmpzi_mul_si(t, ctx->B + e, n - e);
        fmpzi_sub(N->P + e, ctx->A + e, t);
        sdt_fmpzi_mul_si(N->P + e, N->P + e, n + 1 - e);
    }
    sdt_fmpzi_mul_si(&N->q, ctx->q0, n + 1);
    sdt_fmpzi_mul_si(&N->q, &N->q, n + 2);
    for (i = 1; i < r; i++)
        fmpzi_set(N->P + r * i + (i - 1), &N->q);
    if (n % 2 == 0)
        sdt_fmpzi_mul_si(N->R + 0, &N->q, 2);

    fmpzi_clear(t);
}

/* N1 = [a, m), N2 = [m, b) -> N1 = [a, b): P = P2 P1, q = q2 q1,
   R = R1 q2 + R2 P1 */
static void
elc_bs_combine(elc_bs_node * N1, const elc_bs_node * N2, int r)
{
    elc_bs_node T;
    fmpzi_t t;
    int i, j, l;

    elc_bs_node_init(&T);
    fmpzi_init(t);

    for (i = 0; i < r; i++)
        for (j = 0; j < r; j++)
            for (l = 0; l < r; l++)
            {
                if (fmpzi_is_zero(N2->P + r * i + l) || fmpzi_is_zero(N1->P + r * l + j))
                    continue;
                fmpzi_mul(t, N2->P + r * i + l, N1->P + r * l + j);
                fmpzi_add(T.P + r * i + j, T.P + r * i + j, t);
            }

    for (j = 0; j < r; j++)
    {
        if (!fmpzi_is_zero(N1->R + j))
            fmpzi_mul(T.R + j, N1->R + j, &N2->q);
        for (l = 0; l < r; l++)
        {
            if (fmpzi_is_zero(N2->R + l) || fmpzi_is_zero(N1->P + r * l + j))
                continue;
            fmpzi_mul(t, N2->R + l, N1->P + r * l + j);
            fmpzi_add(T.R + j, T.R + j, t);
        }
    }
    fmpzi_mul(&T.q, &N1->q, &N2->q);

    elc_bs_node_swap(N1, &T);
    elc_bs_node_clear(&T);
    fmpzi_clear(t);
}

static void
elc_bs_bsplit(elc_bs_node * N, const elc_bs_ctx * ctx, slong a, slong b)
{
    if (b - a == 1)
    {
        elc_bs_leaf(N, a, ctx);
    }
    else
    {
        elc_bs_node N2;
        slong m = a + (b - a) / 2;

        elc_bs_node_init(&N2);
        elc_bs_bsplit(N, ctx, a, m);
        elc_bs_bsplit(&N2, ctx, m, b);
        elc_bs_combine(N, &N2, ctx->r);
        elc_bs_node_clear(&N2);
    }
}

static void
elc_bs_par_init(void * x, void * FLINT_UNUSED(args))
{
    elc_bs_node_init(x);
}

static void
elc_bs_par_clear(void * x, void * FLINT_UNUSED(args))
{
    elc_bs_node_clear(x);
}

static void
elc_bs_par_basecase(void * res, slong a, slong b, void * args)
{
    elc_bs_bsplit(res, args, a, b);
}

static void
elc_bs_par_merge(void * res, void * left, void * right, void * args)
{
    elc_bs_combine(left, right, ((const elc_bs_ctx *) args)->r);
    if (res != left)
        elc_bs_node_swap(res, left);
}

static slong
elc_bs_leaf_bits(const elc_bs_ctx * ctx, slong n)
{
    elc_bs_node N;
    slong b;
    int i;

    elc_bs_node_init(&N);
    elc_bs_leaf(&N, n, ctx);
    b = fmpzi_bits(&N.q);
    for (i = 0; i < ctx->r; i++)
        b = FLINT_MAX(b, (slong) fmpzi_bits(N.P + i));
    elc_bs_node_clear(&N);
    return FLINT_MAX(b, 1);
}

/* S = the sum of the C_j of odd j <= K, twice, from the state (y, 0, ...) */
static void
elc_bs_sum(acb_t S, const elc_bs_ctx * ctx, const fmpzi_t Y, const fmpz_t E, slong K, slong prec)
{
    acb_ptr X, Z;
    acb_t t, qa;
    elc_bs_node C;
    slong l, len, lb;
    int i, j, r = ctx->r;

    X = _acb_vec_init(r);
    Z = _acb_vec_init(r);
    acb_init(t);
    acb_init(qa);
    elc_bs_node_init(&C);

    sdt_acb_set_fmpzi(X, Y);
    acb_div_fmpz(X, X, E, prec);
    acb_zero(S);

    for (l = 0; l < K; l += len)
    {
        lb = elc_bs_leaf_bits(ctx, l + FLINT_MIN(K - l, 64));
        len = (prec / 2 + 64) / lb;
        len = FLINT_MAX(len, ELC_BS_CHUNK_MIN);
        len = FLINT_MIN(len, K - l);

        if (flint_get_num_threads() > 1 && len > 1)
        {
            slong cutoff = ELC_BS_PAR_BITS / lb;
            flint_parallel_binary_splitting(&C, elc_bs_par_basecase, elc_bs_par_merge,
                sizeof(elc_bs_node), elc_bs_par_init, elc_bs_par_clear,
                (void *) ctx, l, l + len, FLINT_MAX(cutoff, 1), -1,
                FLINT_PARALLEL_BSPLIT_LEFT_INPLACE);
        }
        else
        {
            elc_bs_bsplit(&C, ctx, l, l + len);
        }

        /* S += R X / q, X = P X / q */
        acb_zero(t);
        for (j = 0; j < r; j++)
        {
            if (fmpzi_is_zero(C.R + j))
                continue;
            sdt_acb_set_fmpzi(Z, C.R + j);
            acb_addmul(t, Z, X + j, prec);
        }
        sdt_acb_set_fmpzi(qa, &C.q);
        acb_inv(qa, qa, prec);
        acb_mul(t, t, qa, prec);
        acb_add(S, S, t, prec);

        for (i = 0; i < r; i++)
        {
            acb_zero(Z + i);
            for (j = 0; j < r; j++)
            {
                if (fmpzi_is_zero(C.P + r * i + j))
                    continue;
                sdt_acb_set_fmpzi(t, C.P + r * i + j);
                acb_addmul(Z + i, t, X + j, prec);
            }
            acb_mul(Z + i, Z + i, qa, prec);
        }
        _acb_vec_swap(X, Z, r);
    }

    _acb_vec_clear(X, r);
    _acb_vec_clear(Z, r);
    acb_clear(t);
    acb_clear(qa);
    elc_bs_node_clear(&C);
}

/* x = y 2^e (fmpq_mul_2exp takes no negative e) */
static void
elc_fmpq_mul_2exp_si(fmpq_t x, const fmpq_t y, slong e)
{
    if (e >= 0)
        fmpq_mul_2exp(x, y, e);
    else
        fmpq_div_2exp(x, y, -e);
}

/* polynomials with Gaussian rational coefficients (pairs of fmpq):
   P = P (c + sigma), P of length len (one more after) */
static void
elc_gq_poly_mul_lin(fmpq * P, slong len, const fmpq * c)
{
    fmpq t[2];
    slong i;

    fmpq_init(t); fmpq_init(t + 1);
    fmpq_zero(P + 2 * len);
    fmpq_zero(P + 2 * len + 1);
    for (i = len; i >= 0; i--)
    {
        /* new_i = c P_i + P_(i-1) */
        if (i < len)
            sdt_gq_mul(t, c, P + 2 * i);
        else
        {
            fmpq_zero(t);
            fmpq_zero(t + 1);
        }
        if (i > 0)
        {
            fmpq_add(t, t, P + 2 * (i - 1));
            fmpq_add(t + 1, t + 1, P + 2 * (i - 1) + 1);
        }
        fmpq_set(P + 2 * i, t);
        fmpq_set(P + 2 * i + 1, t + 1);
    }
    fmpq_clear(t); fmpq_clear(t + 1);
}

int
_acb_hypgeom_exp_log_chord_bs(acb_t res, double * cost, int nt, const fmpq * mu,
    const fmpq * w, const fmpq * be, const fmpq * lam, slong e, const fmpq * y,
    const acb_t pref, double lpref0, double logtol, double maxcost, slong prec)
{
    fmpq d[2 * ELC_MAXTERMS], g1[2], Dc[2 * ELC_BS_R], Pc[2 * ELC_BS_R], Tc[2 * ELC_BS_R], t[2];
    fmpzi_t Y, D0c;
    fmpz_t E, L, t1;
    elc_bs_ctx ctx;
    acb_ptr MU, DD;
    acb_t G1, u, S, Ym;
    mag_t err, q, Mg, m1, rho_m, ym, pref_m;
    arf_t xh, xl;
    cd mud[ELC_MAXTERMS], dd[ELC_MAXTERMS], g1d;
    double yd, lpref, bestK = INFINITY, bestrho = 0.0, dmin = INFINITY;
    slong K, wp, lb, i, j;
    int ok = 0, r = nt + 1;

    *cost = INFINITY;
    for (i = 0; i < 2 * ELC_MAXTERMS; i++)
        fmpq_init(d + i);
    for (i = 0; i < 2 * ELC_BS_R; i++)
    {
        fmpq_init(Dc + i); fmpq_init(Pc + i); fmpq_init(Tc + i);
    }
    fmpq_init(g1); fmpq_init(g1 + 1); fmpq_init(t); fmpq_init(t + 1);
    fmpzi_init(Y); fmpzi_init(D0c);
    fmpz_init(E); fmpz_init(L); fmpz_init(t1);
    ctx.r = r;
    for (i = 0; i < ELC_BS_R; i++)
    {
        fmpzi_init(ctx.A + i);
        fmpzi_init(ctx.B + i);
    }
    fmpzi_init(ctx.q0);
    MU = _acb_vec_init(ELC_MAXTERMS);
    DD = _acb_vec_init(ELC_MAXTERMS);
    acb_init(G1); acb_init(u); acb_init(S); acb_init(Ym);
    mag_init(err); mag_init(q); mag_init(Mg); mag_init(m1); mag_init(rho_m); mag_init(ym); mag_init(pref_m);
    arf_init(xh); arf_init(xl);

    /* d_j = w_j / (be_j 2^e), g1 = lambda 2^e + sum_j mu_j / d_j */
    elc_fmpq_mul_2exp_si(g1, lam, e);
    elc_fmpq_mul_2exp_si(g1 + 1, lam + 1, e);
    for (j = 0; j < nt; j++)
    {
        sdt_gq_div(d + 2 * j, w + 2 * j, be + 2 * j);
        elc_fmpq_mul_2exp_si(d + 2 * j, d + 2 * j, -e);
        elc_fmpq_mul_2exp_si(d + 2 * j + 1, d + 2 * j + 1, -e);
        sdt_gq_div(t, mu + 2 * j, d + 2 * j);
        fmpq_add(g1, g1, t);
        fmpq_add(g1 + 1, g1 + 1, t + 1);
    }

    /* D, and P = g1 D - sum_j (mu_j / d_j) sigma prod_(i != j) (d_i + sigma) */
    fmpq_one(Dc);
    for (j = 0; j < nt; j++)
        elc_gq_poly_mul_lin(Dc, j + 1, d + 2 * j);
    for (i = 0; i <= nt; i++)
        sdt_gq_mul(Pc + 2 * i, g1, Dc + 2 * i);
    for (j = 0; j < nt; j++)
    {
        slong len = 1;
        for (i = 0; i < 2 * ELC_BS_R; i++)
            fmpq_zero(Tc + i);
        fmpq_one(Tc);
        for (i = 0; i < nt; i++)
            if (i != j)
                elc_gq_poly_mul_lin(Tc, len++, d + 2 * i);
        sdt_gq_div(t, mu + 2 * j, d + 2 * j);
        /* (times sigma: into the coefficients 1 ... nt) */
        for (i = 0; i < nt; i++)
        {
            fmpq s[2];
            fmpq_init(s); fmpq_init(s + 1);
            sdt_gq_mul(s, t, Tc + 2 * i);
            fmpq_sub(Pc + 2 * (i + 1), Pc + 2 * (i + 1), s);
            fmpq_sub(Pc + 2 * (i + 1) + 1, Pc + 2 * (i + 1) + 1, s + 1);
            fmpq_clear(s); fmpq_clear(s + 1);
        }
    }

    /* to Gaussian integers (a common denominator L) */
    fmpz_one(L);
    for (i = 0; i < 2 * (nt + 1); i++)
    {
        fmpz_lcm(L, L, fmpq_denref(Dc + i));
        fmpz_lcm(L, L, fmpq_denref(Pc + i));
    }
    sdt_gq_get_fmpzi(Y, E, y);

    /* D_0 E^(nt+1) */
    fmpz_divexact(t1, L, fmpq_denref(Dc));
    fmpz_mul(fmpzi_realref(D0c), t1, fmpq_numref(Dc));
    fmpz_divexact(t1, L, fmpq_denref(Dc + 1));
    fmpz_mul(fmpzi_imagref(D0c), t1, fmpq_numref(Dc + 1));
    if (fmpzi_is_zero(D0c))
        goto cleanup;
    fmpz_pow_ui(t1, E, nt + 1);
    sdt_fmpzi_mul_fmpz(ctx.q0, D0c, t1);

    for (i = 0; i <= nt; i++)
    {
        fmpzi_t Yp, c;
        fmpzi_init(Yp);
        fmpzi_init(c);
        /* Y^(i+1) E^(nt-i) */
        fmpzi_pow_ui(Yp, Y, i + 1);
        fmpz_pow_ui(t1, E, nt - i);
        sdt_fmpzi_mul_fmpz(Yp, Yp, t1);
        /* P_i */
        fmpz_divexact(t1, L, fmpq_denref(Pc + 2 * i));
        fmpz_mul(fmpzi_realref(c), t1, fmpq_numref(Pc + 2 * i));
        fmpz_divexact(t1, L, fmpq_denref(Pc + 2 * i + 1));
        fmpz_mul(fmpzi_imagref(c), t1, fmpq_numref(Pc + 2 * i + 1));
        fmpzi_mul(ctx.A + i, Yp, c);
        /* D_(i+1) */
        if (i < nt)
        {
            fmpz_divexact(t1, L, fmpq_denref(Dc + 2 * (i + 1)));
            fmpz_mul(fmpzi_realref(c), t1, fmpq_numref(Dc + 2 * (i + 1)));
            fmpz_divexact(t1, L, fmpq_denref(Dc + 2 * (i + 1) + 1));
            fmpz_mul(fmpzi_imagref(c), t1, fmpq_numref(Dc + 2 * (i + 1) + 1));
            fmpzi_mul(ctx.B + i, Yp, c);
        }
        fmpzi_clear(Yp);
        fmpzi_clear(c);
    }

    /* the data as balls (64 bits) and doubles */
    for (j = 0; j < nt; j++)
    {
        sdt_acb_set_gq(MU + j, mu + 2 * j, 64);
        sdt_acb_set_gq(DD + j, d + 2 * j, 64);
        mud[j] = sdt_acb_get_cd(MU + j);
        dd[j] = sdt_acb_get_cd(DD + j);
        dmin = fmin(dmin, cd_abs(dd[j]));
    }
    sdt_acb_set_gq(G1, g1, 64);
    g1d = sdt_acb_get_cd(G1);
    sdt_acb_set_gq(Ym, y, 64);
    acb_get_mag(ym, Ym);
    yd = mag_get_d(ym);
    /* log |pref R| */
    if (pref != NULL)
    {
        acb_get_mag(pref_m, pref);
        lpref = (mag_get_d_log2_approx(pref_m) + e) * SD_LN2;
    }
    else
        lpref = lpref0 + e * SD_LN2;

    /* rho and K (estimates), the rest 2 rho M_g q^(K+1) / (1 - q) of the
       sum, M_g = e^(max Re h) on |sigma| = rho, |I| <= rho M_g there */
    {
        double r0 = 1.02 * yd, r1 = fmin(0.95, 0.9 * dmin), rho, hi, lo, num, Kt, r_ = r + 2;
        int jj;
        if (!(r0 < r1))
            goto cleanup;
        for (jj = 0; jj < 12; jj++)
        {
            rho = r0 * pow(r1 / r0, jj / 11.0);
            elc_reh_range_d(&hi, &lo, nt, mud, dd, g1d, rho);
            num = hi + log(2.0 * rho) - log1p(-yd / rho) + lpref - logtol;
            Kt = (num <= 0.0) ? 1.0 : ceil(num / log(rho / yd));
            if (Kt < bestK)
            {
                bestK = Kt;
                bestrho = rho;
            }
        }
        if (!(bestK <= ELC_KMAX))
            goto cleanup;

        /* (the cost estimate in doubles, before the rigorous bounds; see
           below) */
        elc_reh_range_d(&hi, &lo, nt, mud, dd, g1d, yd);
        wp = (slong) ((hi + log(yd) + lpref - logtol) / SD_LN2) + 48 + FLINT_BIT_COUNT((slong) bestK);
        wp = FLINT_MAX(wp, 64);
        lb = elc_bs_leaf_bits(&ctx, (slong) bestK / 2);
        wp += 16 + (slong) (0.5 * bestK * lb / (wp / 2 + 64));
        *cost = 10.0 * (bestK * lb / (wp / 2 + 64.0) + 1.0) * r_ * pow(wp / (double) prec, 1.6);
        if (pref == NULL || !(*cost <= maxcost))
        {
            ok = -1;
            goto cleanup;
        }
    }
    mag_set_d(rho_m, bestrho);
    elc_reh_range(xh, xl, nt, MU, DD, G1, rho_m);
    if (!arf_is_finite(xh))
        goto cleanup;
    arb_set_arf(acb_realref(u), xh);
    arb_exp(acb_realref(u), acb_realref(u), MAG_BITS);
    arb_get_mag(Mg, acb_realref(u));
    mag_div(q, ym, rho_m);
    if (mag_cmp_2exp_si(q, 0) >= 0)
        goto cleanup;
    K = (slong) bestK;
    {
        double lq = -log(mag_get_d(q)), num;
        num = arf_get_d(xh, ARF_RND_UP) + log(2.0 * bestrho) - log1p(-mag_get_d(q)) + lpref - logtol;
        if (lq > 0.0 && num / lq < 1e7)
            K = FLINT_MAX(K, (slong) ceil(num / lq));
    }
    mag_pow_ui(err, q, K + 1);
    mag_one(m1);
    mag_sub_lower(m1, m1, q);
    mag_div(err, err, m1);
    mag_mul(err, err, Mg);
    mag_mul(err, err, rho_m);
    mag_mul_2exp_si(err, err, 1);

    /* the working precision: the terms are at most about max|I| on
       |sigma| = y <= y e^(max Re h there), against e^logtol / |pref R| */
    elc_reh_range(xh, xl, nt, MU, DD, G1, ym);
    if (!arf_is_finite(xh))
        goto cleanup;
    {
        double lt = arf_get_d(xh, ARF_RND_UP) + log(yd);
        wp = (slong) ((lt + lpref - logtol) / SD_LN2) + 32 + FLINT_BIT_COUNT(K);
        wp = FLINT_MAX(wp, 64);
        lb = elc_bs_leaf_bits(&ctx, K / 2);
        /* (the radius grows by a fraction of a bit with each chunk) */
        wp += 16 + (slong) (0.5 * (double) K * lb / (wp / 2 + 64));
        if (!(wp <= 4 * prec + 256))
            goto cleanup;
    }

    /* the cost estimate, in multiplications at the precision prec: per
       chunk of about (wp/2) / lb steps the products of its tree and the
       products with the state, fitted to timings (about 50 for two and
       three terms, nearly independent of r: the matrices of the leaves
       are sparse) */
    {
        double chunks = (double) K * lb / (wp / 2 + 64.0) + 1.0;
        *cost = 10.0 * chunks * (r + 2) * pow(wp / (double) prec, 1.6);
    }

    /* (once more with the bits found missing) */
    for (i = 0; i < 2; i++)
    {
        double lr, lt;

        elc_bs_sum(S, &ctx, Y, E, K, wp);
        mag_hypot(m1, arb_radref(acb_realref(S)), arb_radref(acb_imagref(S)));
        mag_mul(m1, m1, pref_m);
        lr = mag_get_d_log2_approx(m1) + e;
        lt = logtol / SD_LN2;
        if (i == 1 || !(lr > lt + 4.0) || !(lr < 1e9))
            break;
        wp += (slong) (lr - lt) + 32;
        if (!(wp <= 4 * prec + 256))
            break;
    }
    acb_add_error_mag(S, err);
    acb_mul(res, S, pref, prec + 32);
    acb_mul_2exp_si(res, res, e);
    ok = acb_is_finite(res);

cleanup:
    for (i = 0; i < 2 * ELC_MAXTERMS; i++)
        fmpq_clear(d + i);
    for (i = 0; i < 2 * ELC_BS_R; i++)
    {
        fmpq_clear(Dc + i); fmpq_clear(Pc + i); fmpq_clear(Tc + i);
    }
    fmpq_clear(g1); fmpq_clear(g1 + 1); fmpq_clear(t); fmpq_clear(t + 1);
    fmpzi_clear(Y); fmpzi_clear(D0c);
    fmpz_clear(E); fmpz_clear(L); fmpz_clear(t1);
    for (i = 0; i < ELC_BS_R; i++)
    {
        fmpzi_clear(ctx.A + i);
        fmpzi_clear(ctx.B + i);
    }
    fmpzi_clear(ctx.q0);
    _acb_vec_clear(MU, ELC_MAXTERMS);
    _acb_vec_clear(DD, ELC_MAXTERMS);
    acb_clear(G1); acb_clear(u); acb_clear(S); acb_clear(Ym);
    mag_clear(err); mag_clear(q); mag_clear(Mg); mag_clear(m1); mag_clear(rho_m); mag_clear(ym); mag_clear(pref_m);
    arf_clear(xh); arf_clear(xl);
    return ok;
}
