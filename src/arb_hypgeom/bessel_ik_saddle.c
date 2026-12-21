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
    I_nu(x) and K_nu(x) for real nu >= 0 and x > 0 with R = sqrt(x^2 + nu^2)
    large compared to the precision, by the Gaussian-factored saddle-point series
    of Schlaefli's integral on a circle through (or near) the saddle point.

    With w = log z, Schlaefli's integral is

        I_nu(x) = (1/(2 pi i)) int exp(x cosh w - nu w) dw

    over the vertical segment Re w = u1, |Im w| <= pi, and the two
    horizontal rays from u1 +- pi i to +inf +- pi i. The rays together give
    -(sin(nu pi)/pi) int_{u1}^inf exp(-x cosh t - nu t) dt (zero for
    integer nu). On the segment, w = u1 + i y, z1 = e^(u1), and with
    A = x z1/2, B = x/(2 z1),

        x cosh w - nu w = (A + B) cos y + i (A - B) sin y - nu (u1 + i y).

    Put R' = A + B, delta = A - B - nu (zero at the exact saddle point,
    sinh u = nu/x) and the Cayley variable tau = tan(y/2). Then

        I_nu(x) = z1^(-nu) e^(R') / sqrt(8 pi R') * Itil - cut,

        Itil = sqrt(Lam/(2 pi)) int_R exp(-Lam tau^2/2) rho(tau) dtau,
        Lam = 4 R',
        rho(tau) = 2/(1+tau^2) exp(2 R' tau^4/(1+tau^2) + i nu f(tau)
                     + 2 i delta tau/(1+tau^2)),
        f(tau) = 2 tau/(1+tau^2) - 2 atan(tau),

    and rho is analytic in |tau| < 1. Since rho(-tau) = conj(rho(tau)) for
    real tau, the coefficients r_k = i^k rho_k of r(s) = rho(i s) are real,
    and (1 - s^2)^2 r' = (-4R' s^5 + (8R'-2) s^3 - 2(2nu+delta) s^2 + 2s
    - 2 delta) r gives, with r_0 = 2,

        (k+1) r_(k+1) = 2k r_(k-1) + (8R' - k + 1) r_(k-3) - 4R' r_(k-5)
                        - 2(2nu + delta) r_(k-2) - 2 delta r_k.

    Integrating the Taylor polynomial of degree K-1 = 2J-1 against the
    Gaussian gives

        Itil ~ S_J = sum_(j<J) r_(2j) (2j-1)!! / (-Lam)^j.

    Error bound (the general theorem of the accompanying notes, with
    the Cauchy estimate |rho_k| <= M(r) r^-k on |tau| = r < 1):

        |Itil - S_J| <= E1 + E2 + E3,
        E1 = M (K-1)!! / ((1 - V/r) (Lam r^2)^(K/2)),
        E2 = sqrt(Lam/(2 pi)) 2 pi exp(-2 R' V^2/(1 + V^2)),
        E3 = 2 K M / sqrt(2 pi) (e^(-W^2/2)/W + Rh e^(-Rh^2/2)/(Rh^2 - K + 1)),

    W = sqrt(Lam) V, Rh = sqrt(Lam) r, 0 < V < r < 1, Rh^2 > K - 1, where

        M(r) = 2/(1-r^2) exp(2R' r^4/(1-r^2) + nu (4 r^3/3 + 2 r^5/(1-r^2))
                + 2 |delta| r/(1-r^2))

    (on |tau| = r: |tau^4/(1+tau^2)| <= r^4/(1-r^2), and
    f(tau) = -2 sum_(k>=1) (-1)^(k+1) 2k/(2k+1) tau^(2k+1), so
    |f| <= 4r^3/3 + 2r^5/(1-r^2)). E2 bounds the true integrand for
    |tau| > V, where |exp(-Lam tau^2/2) rho| = exp(-R'(1 - cos y)) dy/dtau.
    For z1 >= 1 (u1 >= 0) and nu >= 0 the cut integrand decreases on
    [u1, inf) with logarithmic derivative <= -(x sinh u1 + nu), so in the
    normalization of Itil

        |cut| <= sqrt(8 pi R') |sin(nu pi)|/pi e^(-2R') / (nu + x sinh u1)
              <= sqrt(8 pi R') e^(-2R').

    The input is exact real nu and x > 0 (the callers handle balls), and
    the sum is evaluated in one of three ways (see _bis_auto_path):

    - For nu and x of few bits (short dyadic numbers, which are rational),
      the circle is chosen with a rational radius z1 >= z0 = (nu + R)/x,
      R = sqrt(x^2 + nu^2), close enough that |delta| = O(1); then all
      recurrence coefficients are rational with small numerators and
      denominators, and the recurrence is run step by step with
      multiplications by small integers (_bis_seq_eval), or at very high
      precision the sum is computed by binary splitting of two-step integer
      matrices (_bis_eval), in O~(p) bit operations.

    - Otherwise the exact saddle point is used (delta = 0, R' = R,
      z1 = e^u, u = asinh(nu/x)) and the recurrence is run step by step in
      ball arithmetic with full-precision coefficients (_bis_generic).

    Both step-by-step evaluations cost O(p) arithmetic operations, and
    lower the working precision along with the size of the terms of the
    sum. The parameters (the number of terms K, and r, V) are chosen by
    minimizing the double-precision logarithm of the bound, which is then
    evaluated rigorously and added to the result.

    K_nu(x) = (1/2) int_R exp(-x cosh t + nu t) dt (nu >= 0 by symmetry):
    with t = u1 + s and sigma = tanh(s/2), the same a, b, R', delta give

        K_nu(x) = z1^nu e^(-R') sqrt(pi/(2R')) * Itil,
        rho(sigma) = 1/(1-sigma^2) exp(-2R' sigma^4/(1-sigma^2) - nu ft(sigma)
                       - 2 delta sigma/(1-sigma^2)),
        ft(sigma) = 2 sigma/(1-sigma^2) - 2 atanh(sigma),

    which is r(sigma) above with R' replaced by -R' (the code uses 2 rho,
    as for I_nu): the same recurrence and
    leaf with a -> -a, and the same bound M(r). There is no cut term; the
    tails follow from the concavity of g(s) = -R'(cosh s - 1) - nu (sinh s - s)
    - delta sinh s (since |nu + delta| = |A - B| < R'), and z1 > 0 is
    arbitrary. The real line z = z1 (1 + v) is the analogue of the vertical
    line below (see _bkz_log_bound_d).
*/

#include <math.h>

#define BIS_PI 3.14159265358979323846
#include "fmpz_mat.h"
#include "fmpz_vec.h"
#include "fmpq.h"
#include "arb.h"
#include "thread_support.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"


/* binary splitting engine (as in gamma_fmpq_saddle.c) **********************/

#ifndef BIS_FFT_CUTOFF
#define BIS_FFT_CUTOFF 12000
#endif

#ifndef BIS_CHUNK_MIN_LEN
#define BIS_CHUNK_MIN_LEN 32
#endif

#ifndef BIS_PAR_BITS
#define BIS_PAR_BITS 200000
#endif

#ifndef BIS_CHUNK_FRAC
#define BIS_CHUNK_FRAC 0.5
#endif

typedef void (* _bis_leaf_func)(fmpz_mat_t T, fmpz_t q, slong l, const void * ctx);

typedef struct
{
    slong d;
    _bis_leaf_func leaf;
    const void * ctx;
}
_bis_rec_struct;

typedef struct
{
    fmpz_mat_t T;   /* (d+1) x d: [A; c] */
    fmpz_t q;
}
_bis_node_struct;

static void
_bis_node_init(_bis_node_struct * N, slong d)
{
    fmpz_mat_init(N->T, d + 1, d);
    fmpz_init(N->q);
}

static void
_bis_node_clear(_bis_node_struct * N)
{
    fmpz_mat_clear(N->T);
    fmpz_clear(N->q);
}

static void
_bis_sparse_mul(fmpz_mat_t P, const fmpz_mat_t L, const fmpz_mat_t R)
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

/* N1 = N2 N1 (N1 covers the earlier steps):
   A = A2 A1, c = c2 A1 + q2 c1, q = q1 q2 */
static void
_bis_combine(_bis_node_struct * N1, const _bis_node_struct * N2, slong d)
{
    fmpz_mat_t P, R;
    slong j;

    fmpz_mat_init(P, d + 1, d);
    fmpz_mat_window_init(R, N1->T, 0, 0, d, d);

    if (FLINT_MIN(FLINT_ABS(fmpz_mat_max_bits(N1->T)),
                  FLINT_ABS(fmpz_mat_max_bits(N2->T))) < BIS_FFT_CUTOFF
        || !fmpz_mat_mul_fft_small(P, N2->T, R))
    {
        _bis_sparse_mul(P, N2->T, R);
    }

    fmpz_mat_window_clear(R);

    for (j = 0; j < d; j++)
        fmpz_addmul(fmpz_mat_entry(P, d, j), N2->q, fmpz_mat_entry(N1->T, d, j));

    fmpz_mat_swap(N1->T, P);
    fmpz_mul(N1->q, N1->q, N2->q);
    fmpz_mat_clear(P);
}

static void
_bis_bsplit(_bis_node_struct * R, const _bis_rec_struct * rec, slong a, slong b)
{
    if (b - a == 1)
    {
        fmpz_mat_zero(R->T);
        rec->leaf(R->T, R->q, a, rec->ctx);
    }
    else
    {
        _bis_node_struct N2;
        slong m = a + (b - a) / 2;

        _bis_node_init(&N2, rec->d);
        _bis_bsplit(R, rec, a, m);
        _bis_bsplit(&N2, rec, m, b);
        _bis_combine(R, &N2, rec->d);
        _bis_node_clear(&N2);
    }
}

static void
_bis_par_init(void * x, void * args)
{
    _bis_node_init(x, ((const _bis_rec_struct *) args)->d);
}

static void
_bis_par_clear(void * x, void * FLINT_UNUSED(args))
{
    _bis_node_clear(x);
}

static void
_bis_par_basecase(void * res, slong a, slong b, void * args)
{
    _bis_bsplit(res, args, a, b);
}

static void
_bis_par_merge(void * res, void * left, void * right, void * args)
{
    _bis_combine(left, right, ((const _bis_rec_struct *) args)->d);
    if (res != left)
    {
        fmpz_mat_swap(((_bis_node_struct *) res)->T, ((_bis_node_struct *) left)->T);
        fmpz_swap(((_bis_node_struct *) res)->q, ((_bis_node_struct *) left)->q);
    }
}

static slong
_bis_leaf_bits(const _bis_rec_struct * rec, slong l)
{
    _bis_node_struct N;
    slong lb;

    _bis_node_init(&N, rec->d);
    fmpz_mat_zero(N.T);
    rec->leaf(N.T, N.q, l, rec->ctx);
    lb = FLINT_MAX((slong) fmpz_bits(N.q), FLINT_ABS(fmpz_mat_max_bits(N.T)));
    _bis_node_clear(&N);
    return FLINT_MAX(lb, 1);
}

static void
_bis_apply(arb_ptr X, arb_t S, const _bis_node_struct * N, slong d, arb_ptr Y, slong prec)
{
    slong i;

    for (i = 0; i < d; i++)
        arb_dot_fmpz(Y + i, NULL, 0, X, 1, fmpz_mat_entry(N->T, i, 0), 1, d, prec);

    arb_mul_fmpz(S, S, N->q, prec);
    arb_dot_fmpz(S, S, 0, X, 1, fmpz_mat_entry(N->T, d, 0), 1, d, prec);

    _arb_vec_swap(X, Y, d);
}

/* runs the steps [0, N) from (X, S), dividing out the denominators */
static void
_bis_eval(arb_ptr X, arb_t S, const _bis_rec_struct * rec, slong N, slong prec)
{
    slong d = rec->d, l, len;
    slong chunk_bits = (slong) (BIS_CHUNK_FRAC * prec) + 64;
    _bis_node_struct C;
    arb_ptr Y;
    arb_t Q;

    _bis_node_init(&C, d);
    Y = _arb_vec_init(d);
    arb_init(Q);
    arb_one(Q);

    for (l = 0; l < N; l += len)
    {
        len = chunk_bits / _bis_leaf_bits(rec, l);
        len = FLINT_MAX(len, BIS_CHUNK_MIN_LEN);
        len = FLINT_MIN(len, N - l);

        if (flint_get_num_threads() > 1 && len > 1)
        {
            slong cutoff = BIS_PAR_BITS / _bis_leaf_bits(rec, l);
            flint_parallel_binary_splitting(&C, _bis_par_basecase, _bis_par_merge,
                sizeof(_bis_node_struct), _bis_par_init, _bis_par_clear,
                (void *) rec, l, l + len, FLINT_MAX(cutoff, 1), -1,
                FLINT_PARALLEL_BSPLIT_LEFT_INPLACE);
        }
        else
        {
            _bis_bsplit(&C, rec, l, l + len);
        }

        _bis_apply(X, S, &C, d, Y, prec);
        arb_mul_fmpz(Q, Q, C.q, prec);
    }

    arb_inv(Q, Q, prec);
    _arb_vec_scalar_mul(X, X, d, Q, prec);
    arb_mul(S, S, Q, prec);

    _bis_node_clear(&C);
    _arb_vec_clear(Y, d);
    arb_clear(Q);
}

/* the two-step leaf *********************************************************/

/*
    Over the common denominator D of R', nu' = 2 nu + delta and delta,
    with a = R' D, b = nu' D, c = delta D, one step of the recurrence on
    s_k = (r_k, ..., r_(k-5)) is s_(k+1) = T(k) s_k / (D (k+1)), where row 0
    of T(k) is

        (-2c, 2kD, -2b, 8a - (k-1)D, 0, -4a)

    and T(k)[i][i-1] = D (k+1) for i = 1..5. With lambda_j = (2j-1)!!/(-Lam)^j,
    Lam = 4a/D, the scaled state beta_j = lambda_j s_(2j) satisfies

        beta_(j+1) = -T(2j+1) T(2j) beta_j / (8 a D (j+1)),

    and the running sum adds (beta_j)_0.
*/

#define BIS_D 6

typedef struct
{
    fmpz_t a, b, c, D;
}
_bis_ctx_struct;

/* row 0 of T(k) */
static void
_bis_row0(fmpz * row, slong k, const _bis_ctx_struct * ctx)
{
    fmpz_mul_si(row + 0, ctx->c, -2);
    fmpz_mul_si(row + 1, ctx->D, 2 * k);
    fmpz_mul_si(row + 2, ctx->b, -2);
    fmpz_mul_si(row + 3, ctx->D, -(k - 1));
    fmpz_addmul_ui(row + 3, ctx->a, 8);
    fmpz_zero(row + 4);
    fmpz_mul_si(row + 5, ctx->a, -4);
}

static void
_bis_leaf(fmpz_mat_t T, fmpz_t q, slong j, const void * vctx)
{
    const _bis_ctx_struct * ctx = vctx;
    fmpz u[BIS_D], v[BIS_D];
    fmpz_t t, Dk0, Dk1;
    slong i, m;

    for (i = 0; i < BIS_D; i++)
    {
        fmpz_init(u + i);
        fmpz_init(v + i);
    }
    fmpz_init(t);
    fmpz_init(Dk0);
    fmpz_init(Dk1);

    /* v = row0(T(2j)), u = row0(T(2j+1)) */
    _bis_row0(v, 2 * j, ctx);
    _bis_row0(u, 2 * j + 1, ctx);
    fmpz_mul_ui(Dk0, ctx->D, 2 * j + 1);   /* D (k+1) for k = 2j */
    fmpz_mul_ui(Dk1, ctx->D, 2 * j + 2);   /* D (k+1) for k = 2j+1 */

    /* row 0 of T(2j+1) T(2j): u_0 v + sum_(m>=1) u_m Dk0 e_(m-1) */
    for (m = 0; m < BIS_D; m++)
        fmpz_mul(fmpz_mat_entry(T, 0, m), u + 0, v + m);
    for (m = 1; m < BIS_D; m++)
        fmpz_addmul(fmpz_mat_entry(T, 0, m - 1), u + m, Dk0);

    /* row 1: Dk1 v */
    for (m = 0; m < BIS_D; m++)
        fmpz_mul(fmpz_mat_entry(T, 1, m), Dk1, v + m);

    /* rows 2..5: Dk1 Dk0 e_(i-2) */
    fmpz_mul(t, Dk1, Dk0);
    for (i = 2; i < BIS_D; i++)
        fmpz_set(fmpz_mat_entry(T, i, i - 2), t);

    /* negate */
    for (i = 0; i < BIS_D; i++)
        for (m = 0; m < BIS_D; m++)
            fmpz_neg(fmpz_mat_entry(T, i, m), fmpz_mat_entry(T, i, m));

    /* q = 8 a D (j+1), sum row c = q e_0 */
    fmpz_mul(q, ctx->a, ctx->D);
    fmpz_mul_ui(q, q, 8 * (j + 1));
    fmpz_set(fmpz_mat_entry(T, BIS_D, 0), q);

    for (i = 0; i < BIS_D; i++)
    {
        fmpz_clear(u + i);
        fmpz_clear(v + i);
    }
    fmpz_clear(t);
    fmpz_clear(Dk0);
    fmpz_clear(Dk1);
}

/* The same sum step by step: with the integer data a, b, c, D of the leaf,
   D (k+1) r_(k+1) = -2c r_k + 2kD r_(k-1) - 2b r_(k-2) + (8a - (k-1)D) r_(k-3)
   - 4a r_(k-5), r_0 = 2, and S = sum_(j<J) r_(2j) (2j-1)!! (-D/(4a))^j by
   Horner's rule. Each step costs a few multiplications by the (small)
   integers and one division; the working precision decreases with the
   size of the terms of the sum (as in _bis_generic). */
static void
_bis_seq_eval(arb_t S, const _bis_ctx_struct * ctx, slong K, slong wp)
{
    arb_ptr r;
    fmpz c[5];
    fmpz_t q, Dm;
    slong * wpk;
    slong k, i, J = K / 2, cur = wp;
    double lw, lfac = 0.0, top = 1.0, lt, recent[3];

    r = _arb_vec_init(K + 5);
    r += 5;
    wpk = flint_malloc(sizeof(slong) * (K + 1));
    for (i = 0; i < 5; i++)
        fmpz_init(c + i);
    fmpz_init(q);
    fmpz_init(Dm);

    fmpz_abs(q, ctx->a);
    fmpz_mul_ui(q, q, 4);
    lw = (fmpz_dlog(ctx->D) - fmpz_dlog(q)) / log(2.0);   /* log2 |w| */
    recent[0] = recent[1] = recent[2] = 1.0;

    arb_set_ui(r + 0, 2);
    wpk[0] = wp;

    /* the coefficients of r_k, r_(k-1), r_(k-2), r_(k-3), r_(k-5) */
    fmpz_mul_si(c + 0, ctx->c, -2);
    fmpz_mul_si(c + 2, ctx->b, -2);
    fmpz_mul_si(c + 4, ctx->a, -4);

    for (k = 0; k + 1 < K - 1; k++)
    {
        fmpz_mul_si(c + 1, ctx->D, 2 * k);
        fmpz_mul_si(c + 3, ctx->D, -(k - 1));
        fmpz_addmul_ui(c + 3, ctx->a, 8);

        arb_mul_fmpz(r + k + 1, r + k, c + 0, cur);
        arb_addmul_fmpz(r + k + 1, r + k - 1, c + 1, cur);
        arb_addmul_fmpz(r + k + 1, r + k - 2, c + 2, cur);
        arb_addmul_fmpz(r + k + 1, r + k - 3, c + 3, cur);
        arb_addmul_fmpz(r + k + 1, r + k - 5, c + 4, cur);
        fmpz_mul_ui(q, ctx->D, k + 1);
        arb_div_fmpz(r + k + 1, r + k + 1, q, cur);
        wpk[k + 1] = cur;

        if ((k + 1) % 2 == 0)
        {
            slong j = (k + 1) / 2;
            lfac += log2(2.0 * j - 1.0);
            if (arf_is_zero(arb_midref(r + k + 1)))
                lt = -1e300;
            else
                lt = (double) arf_abs_bound_lt_2exp_si(arb_midref(r + k + 1)) + lfac + j * lw;
            top = FLINT_MAX(top, lt);
            recent[j % 3] = lt;
            lt = FLINT_MAX(recent[0], FLINT_MAX(recent[1], recent[2]));
            cur = wp - (slong) FLINT_MAX(top - lt - 10.0, 0.0);
            cur = FLINT_MAX(cur, 64);
            cur = FLINT_MIN(cur, wp);
        }
    }

    /* Horner with w = -D/(4a) */
    fmpz_neg(Dm, ctx->D);
    fmpz_mul_ui(q, ctx->a, 4);
    arb_set(S, r + 2 * (J - 1));
    for (k = J - 2; k >= 0; k--)
    {
        slong p2 = wpk[2 * k];
        arb_mul_fmpz(S, S, Dm, p2);
        arb_mul_ui(S, S, 2 * k + 1, p2);
        arb_div_fmpz(S, S, q, p2);
        arb_add(S, S, r + 2 * k, p2);
    }

    _arb_vec_clear(r - 5, K + 5);
    flint_free(wpk);
    for (i = 0; i < 5; i++)
        fmpz_clear(c + i);
    fmpz_clear(q);
    fmpz_clear(Dm);
}

/* error bounds **************************************************************/

/* log M(r) in double precision */
static double
_bis_logM_d(double Rp, double nu, double adelta, double r)
{
    double q = 1.0 - r * r;
    return log(2.0 / q) + 2.0 * Rp * r * r * r * r / q
        + nu * (4.0 / 3.0 * r * r * r + 2.0 * r * r * r * r * r / q)
        + 2.0 * adelta * r / q;
}

static double
_bis_logaddexp(double a, double b)
{
    double m = FLINT_MAX(a, b);
    if (m == -HUGE_VAL)
        return m;
    return m + log(exp(a - m) + exp(b - m));
}

/* log of E1 + E2 + E3 + Ecut, or +inf if the constraints fail;
   par = (R', nu, |delta|) */
static double
_bis_log_bound_d(const double * par, double K, double r, double V)
{
    double Rp = par[0], nu = par[1], adelta = par[2];
    double Lam, W, Rh2, Rh, logM, E1, E2, E3, Ec, t1, t2;

    Lam = 4.0 * Rp;
    W = sqrt(Lam) * V;
    Rh2 = Lam * r * r;
    Rh = sqrt(Rh2);

    if (!(0.0 < V && V < r && r < 1.0 && Rh2 > K - 1 + 1.0))
        return HUGE_VAL;

    logM = _bis_logM_d(Rp, nu, adelta, r);

    E1 = logM + lgamma(K + 1) - 0.5 * K * log(2.0) - lgamma(0.5 * K + 1)
        - log1p(-V / r) - 0.5 * K * log(Rh2);

    E2 = 0.5 * log(Lam / (2 * BIS_PI)) + log(2 * BIS_PI) - 2.0 * Rp * V * V / (1.0 + V * V);

    t1 = -0.5 * W * W - log(W);
    t2 = log(Rh) - 0.5 * Rh2 - log(Rh2 - K + 1);
    E3 = logM + log(2.0 * K / sqrt(2 * BIS_PI)) + _bis_logaddexp(t1, t2);

    Ec = 0.5 * log(8 * BIS_PI * Rp) - 2.0 * Rp;

    return _bis_logaddexp(_bis_logaddexp(E1, E2), _bis_logaddexp(E3, Ec));
}

/* K_nu in the variable tanh(s/2); par = (R', nu, delta) */
static double
_bik_log_bound_d(const double * par, double K, double r, double V)
{
    double Rp = par[0], nu = par[1], delta = par[2];
    double Lam, W, Rh2, Rh, logM, E1, E2, E3, t1, t2, S, sh, ch, g, dg1, dg2, g2;

    Lam = 4.0 * Rp;
    W = sqrt(Lam) * V;
    Rh2 = Lam * r * r;
    Rh = sqrt(Rh2);

    if (!(0.0 < V && V < r && r < 1.0 && Rh2 > K - 1 + 1.0))
        return HUGE_VAL;

    logM = _bis_logM_d(Rp, nu, fabs(delta), r);

    E1 = logM + lgamma(K + 1) - 0.5 * K * log(2.0) - lgamma(0.5 * K + 1)
        - log1p(-V / r) - 0.5 * K * log(Rh2);

    S = log((1.0 + V) / (1.0 - V));
    sh = sinh(S); ch = cosh(S);
    g = -Rp * (ch - 1.0) - nu * (sh - S) - delta * sh;
    dg1 = Rp * sh + nu * (ch - 1.0) + delta * ch;           /* -g'(S) */
    g2 = -Rp * (ch - 1.0) + nu * (sh - S) + delta * sh;
    dg2 = Rp * sh - nu * (ch - 1.0) - delta * ch;           /* g'(-S) */
    if (!(dg1 > 0 && dg2 > 0))
        return HUGE_VAL;
    E2 = 0.5 * log(Lam / (2 * BIS_PI)) + _bis_logaddexp(g - log(dg1), g2 - log(dg2));

    t1 = -0.5 * W * W - log(W);
    t2 = log(Rh) - 0.5 * Rh2 - log(Rh2 - K + 1);
    E3 = logM + log(2.0 * K / sqrt(2 * BIS_PI)) + _bis_logaddexp(t1, t2);

    return _bis_logaddexp(_bis_logaddexp(E1, E2), E3);
}

typedef double (* _bis_logb_func)(const double * par, double K, double r, double V);

/* the minimum over r, V of the log bound for K terms (a coarse grid in
   r / (K/Lam)^(1/3) and V/r, refined by a pattern search) */
static double
_bis_best_rv(double * rbest, double * Vbest, _bis_logb_func f, const double * par,
    double Lam, double K)
{
    static const double ra[] = { 0.6, 1.0, 1.6, 2.6 };
    static const double vb[] = { 0.35, 0.6, 0.85 };
    double r0, a, v, b, best = HUGE_VAL, ab = 1.0, vbb = 0.6, sa, sv;
    slong i, j, it;

    r0 = pow(K / Lam, 1.0 / 3.0);

    for (i = 0; i < 4; i++)
    {
        for (j = 0; j < 3; j++)
        {
            a = ra[i];
            v = vb[j];
            if (r0 * a >= 0.97)
                continue;
            b = f(par, K, r0 * a, r0 * a * v);
            if (b < best)
            {
                best = b;
                ab = a;
                vbb = v;
            }
        }
    }

    if (best == HUGE_VAL)
    {
        /* r0 too large: try smaller radii */
        for (a = 0.9 / r0; a > 0.01 / r0 && best == HUGE_VAL; a *= 0.7)
        {
            for (j = 0; j < 3; j++)
            {
                b = f(par, K, r0 * a, r0 * a * vb[j]);
                if (b < best)
                {
                    best = b;
                    ab = a;
                    vbb = vb[j];
                }
            }
        }
        if (best == HUGE_VAL)
            return best;
    }

    sa = 0.25;
    sv = 0.12;
    for (it = 0; it < 6; it++)
    {
        int moved = 0;
        double cand[4][2];

        cand[0][0] = ab * (1 + sa); cand[0][1] = vbb;
        cand[1][0] = ab / (1 + sa); cand[1][1] = vbb;
        cand[2][0] = ab; cand[2][1] = vbb + sv;
        cand[3][0] = ab; cand[3][1] = vbb - sv;

        for (i = 0; i < 4; i++)
        {
            a = cand[i][0];
            v = cand[i][1];
            if (r0 * a >= 0.97 || v <= 0.05 || v >= 0.97)
                continue;
            b = f(par, K, r0 * a, r0 * a * v);
            if (b < best)
            {
                best = b;
                ab = a;
                vbb = v;
                moved = 1;
            }
        }

        if (!moved)
        {
            sa *= 0.5;
            sv *= 0.5;
        }
    }

    *rbest = r0 * ab;
    *Vbest = r0 * ab * vbb;
    return best;
}

/* the least even K (up to about 1%, and r, V) with bound below 2^-prec;
   0 if none <= Kmax; Lam is the Gaussian parameter (for the scale of r) */
static slong
_bis_choose(double * rbest, double * Vbest, _bis_logb_func f, const double * par,
    double Lam, slong prec, slong Kmax)
{
    double target = -(prec + 2) * log(2.0);
    double r, V, rb = 0, Vb = 0, est;
    slong lo, hi, K, tol;

    /* initial estimate (residual of order q = 3):
       K = 6 p log(2) / log(Lam / K), iterated */
    est = (double) prec;
    for (K = 0; K < 3; K++)
        est = 6.0 * prec * log(2.0) / log(FLINT_MAX(Lam / est, 7.4));
    est = FLINT_MAX(est, 2.0);
    est = FLINT_MIN(est, (double) Kmax);

    hi = 2 * (slong) (est / 2.0 + 0.5);
    hi = FLINT_MAX(hi, 2);

    if (_bis_best_rv(&r, &V, f, par, Lam, hi) <= target)
    {
        lo = hi;
        while (1)
        {
            if (lo <= 2)
            {
                lo = 0;
                break;
            }
            lo = 2 * ((lo * 3 / 4) / 2);
            lo = FLINT_MAX(lo, 2);
            if (_bis_best_rv(&r, &V, f, par, Lam, lo) > target)
                break;
            hi = lo;
        }
    }
    else
    {
        lo = hi;
        while (1)
        {
            hi = 2 * ((hi * 4 / 3) / 2 + 1);
            if (hi > Kmax)
                return 0;
            if (_bis_best_rv(&r, &V, f, par, Lam, hi) <= target)
                break;
            lo = hi;
        }
    }

    tol = FLINT_MAX(2, hi / 128);
    while (hi - lo > tol)
    {
        K = 2 * ((lo + hi) / 4);
        if (K <= lo)
            break;
        if (_bis_best_rv(&r, &V, f, par, Lam, K) <= target)
            hi = K;
        else
            lo = K;
    }

    _bis_best_rv(&rb, &Vb, f, par, Lam, hi);

    *rbest = rb;
    *Vbest = Vb;
    return hi;
}


/* the bound rigorously, for R', nu, delta in the given balls; kind 0:
   I_nu on the circle, kind 1: K_nu in the variable tanh(s/2) (no cut term,
   tails from the concavity of g(s) = -R'(cosh s - 1) - nu (sinh s - s)
   - delta sinh s) */
static void
_bis_bound(mag_t res, const arb_t Rp, const arb_t nu, const arb_t delta,
    slong K, double rd, double Vd, int kind)
{
    arb_t Lam, r, V, q, W, Rh2, Rh, logM, E1, E2, E3, Ec, t, u, s, adelta;
    slong prec = 64;
    int ok;

    arb_init(Lam); arb_init(r); arb_init(V); arb_init(q); arb_init(W);
    arb_init(Rh2); arb_init(Rh); arb_init(logM); arb_init(E1); arb_init(E2);
    arb_init(E3); arb_init(Ec); arb_init(t); arb_init(u); arb_init(s);
    arb_init(adelta);
    arb_abs(adelta, delta);
    ok = 1;

    arb_mul_2exp_si(Lam, Rp, 2);
    arb_set_d(r, rd);
    arb_set_d(V, Vd);
    arb_mul(q, r, r, prec);
    arb_sub_ui(q, q, 1, prec);
    arb_neg(q, q);                          /* 1 - r^2 */
    arb_sqrt(W, Lam, prec);
    arb_mul(W, W, V, prec);
    arb_mul(Rh2, Lam, r, prec);
    arb_mul(Rh2, Rh2, r, prec);
    arb_sqrt(Rh, Rh2, prec);

    /* logM = log(2/q) + 2R' r^4/q + nu (4r^3/3 + 2r^5/q) + 2|delta| r/q */
    arb_ui_div(logM, 2, q, prec);
    arb_log(logM, logM, prec);
    arb_pow_ui(t, r, 4, prec);
    arb_mul(u, t, Rp, prec);
    arb_mul_2exp_si(u, u, 1);
    arb_div(u, u, q, prec);
    arb_add(logM, logM, u, prec);
    arb_mul(t, t, r, prec);                 /* r^5 */
    arb_mul_2exp_si(t, t, 1);
    arb_div(t, t, q, prec);
    arb_pow_ui(u, r, 3, prec);
    arb_mul_ui(u, u, 4, prec);
    arb_div_ui(u, u, 3, prec);
    arb_add(t, t, u, prec);
    arb_addmul(logM, t, nu, prec);
    arb_mul(t, adelta, r, prec);
    arb_mul_2exp_si(t, t, 1);
    arb_div(t, t, q, prec);
    arb_add(logM, logM, t, prec);

    /* E1 = logM + log((K-1)!!) - log(1 - V/r) - (K/2) log(Lam r^2) */
    arb_set_ui(t, K + 1); arb_hypgeom_lgamma(E1, t, prec);
    arb_set_ui(t, K / 2 + 1); arb_hypgeom_lgamma(t, t, prec);
    arb_sub(E1, E1, t, prec);
    arb_const_log2(t, prec); arb_mul_ui(t, t, K / 2, prec);
    arb_sub(E1, E1, t, prec);
    arb_div(t, V, r, prec); arb_sub_ui(t, t, 1, prec); arb_neg(t, t);
    arb_log(t, t, prec); arb_sub(E1, E1, t, prec);
    arb_log(t, Rh2, prec); arb_mul_ui(t, t, K / 2, prec);
    arb_sub(E1, E1, t, prec);
    arb_add(E1, E1, logM, prec);
    arb_exp(E1, E1, prec);

    if (kind == 1)
    {
        /* E2 = sqrt(Lam/(2pi)) (e^g(S)/(-g'(S)) + e^g(-S)/g'(-S)), S = log((1+V)/(1-V)) */
        arb_t S, ch, sh, g, dg;
        int sgn;
        arb_init(S); arb_init(ch); arb_init(sh); arb_init(g); arb_init(dg);
        arb_add_ui(t, V, 1, prec);
        arb_sub_ui(u, V, 1, prec);
        arb_neg(u, u);
        arb_div(S, t, u, prec);
        arb_log(S, S, prec);
        arb_zero(E2);
        for (sgn = 1; sgn >= -1; sgn -= 2)
        {
            if (sgn < 0)
                arb_neg(S, S);
            arb_sinh_cosh(sh, ch, S, prec);
            /* g = -R'(ch - 1) - nu (sh - S) - delta sh */
            arb_sub_ui(t, ch, 1, prec);
            arb_mul(g, t, Rp, prec);
            arb_sub(u, sh, S, prec);
            arb_addmul(g, u, nu, prec);
            arb_addmul(g, sh, delta, prec);
            arb_neg(g, g);
            /* dg = -R' sh - nu (ch - 1) - delta ch */
            arb_mul(dg, Rp, sh, prec);
            arb_addmul(dg, nu, t, prec);
            arb_addmul(dg, delta, ch, prec);
            arb_neg(dg, dg);
            if (sgn > 0)
                arb_neg(dg, dg);   /* -g'(S) */
            ok = ok && arb_is_positive(dg);
            arb_exp(g, g, prec);
            arb_div(g, g, dg, prec);
            arb_add(E2, E2, g, prec);
        }
        arb_const_pi(t, prec);
        arb_mul_2exp_si(t, t, 1);
        arb_div(u, Lam, t, prec);
        arb_sqrt(u, u, prec);
        arb_mul(E2, E2, u, prec);
        arb_clear(S); arb_clear(ch); arb_clear(sh); arb_clear(g); arb_clear(dg);
    }
    else
    {
    /* E2 = sqrt(Lam/(2pi)) 2 pi exp(-2R' V^2/(1+V^2)) */
    arb_mul(t, V, V, prec);
    arb_add_ui(u, t, 1, prec);
    arb_div(t, t, u, prec);
    arb_mul(t, t, Rp, prec);
    arb_mul_2exp_si(t, t, 1);
    arb_neg(t, t);
    arb_exp(E2, t, prec);
    arb_const_pi(t, prec);
    arb_mul_2exp_si(t, t, 1);
    arb_div(u, Lam, t, prec);
    arb_sqrt(u, u, prec);
    arb_mul(u, u, t, prec);
    arb_mul(E2, E2, u, prec);
    }

    /* E3 = 2 K M / sqrt(2 pi) (e^(-W^2/2)/W + Rh e^(-Rh^2/2)/(Rh^2 - K + 1)) */
    arb_mul(t, W, W, prec); arb_mul_2exp_si(t, t, -1); arb_neg(t, t);
    arb_exp(t, t, prec); arb_div(t, t, W, prec);
    arb_mul_2exp_si(u, Rh2, -1); arb_neg(u, u); arb_exp(u, u, prec);
    arb_mul(u, u, Rh, prec);
    arb_sub_ui(s, Rh2, K - 1, prec); arb_div(u, u, s, prec);
    arb_add(E3, t, u, prec);
    arb_exp(t, logM, prec); arb_mul(E3, E3, t, prec);
    arb_mul_ui(E3, E3, 2 * K, prec);
    arb_const_pi(t, prec); arb_mul_2exp_si(t, t, 1); arb_rsqrt(t, t, prec);
    arb_mul(E3, E3, t, prec);

    /* Ecut = sqrt(8 pi R') e^(-2R') */
    arb_const_pi(t, prec);
    arb_mul(t, t, Rp, prec);
    arb_mul_ui(t, t, 8, prec);
    arb_sqrt(t, t, prec);
    arb_mul_2exp_si(u, Rp, 1);
    arb_neg(u, u);
    arb_exp(u, u, prec);
    arb_mul(Ec, t, u, prec);
    if (kind == 1)
        arb_zero(Ec);

    arb_add(t, E1, E2, prec);
    arb_add(t, t, E3, prec);
    arb_add(t, t, Ec, prec);

    /* constraints: 0 < V < r < 1, Rh^2 > K - 1 */
    ok = ok && arb_is_finite(t) && arb_is_positive(V) && arb_lt(V, r)
        && arf_cmp_si(arb_midref(r), 1) < 0;
    arb_sub_ui(s, Rh2, K - 1, prec);
    ok = ok && arb_is_positive(s);

    if (ok)
        arb_get_mag(res, t);
    else
        mag_inf(res);

    arb_clear(Lam); arb_clear(r); arb_clear(V); arb_clear(q); arb_clear(W);
    arb_clear(Rh2); arb_clear(Rh); arb_clear(logM); arb_clear(E1); arb_clear(E2);
    arb_clear(E3); arb_clear(Ec); arb_clear(t); arb_clear(u); arb_clear(s);
    arb_clear(adelta);
}


/* the vertical line (rational nu >= 1) ***************************************/

/*
    For nu > 0 the Hankel contour of I_nu(x) = (1/(2 pi i)) int z^(-nu-1)
    exp((x/2)(z + 1/z)) dz can be opened to the vertical line Re z = z1 > 0
    (the arcs at infinity vanish since |z^(-nu-1)| decays and |e^(xz/2)| is
    bounded for Re z <= z1), with no cut term. With z = z1 (1 + i y),
    A = x z1/2, B = x/(2 z1), R' = A + B, delta = A - B - nu - 1 and
    Lam = 2B + nu + 1,

        I_nu(x) = z1^(-nu) e^(R') / sqrt(2 pi Lam) * Ft,
        Ft = sqrt(Lam/(2 pi)) int_R exp(-Lam y^2/2) rho(y) dy,
        log rho = delta w - B w^3/(1+w) - (nu+1) L3(w),   w = i y,
        L3(w) = log(1+w) - w + w^2/2,

    rho is analytic in |y| < 1 (singular at y = i), and r_k = i^k rho_k
    satisfy (1 - s)^2 r' = (-delta + 2 delta s + (2 Lam - A) s^2 - Lam s^3) r:

        (k+1) r_(k+1) = (2k - delta) r_k - (k - 1 - 2 delta) r_(k-1)
                        + (2 Lam - A) r_(k-2) - Lam r_(k-3),   r_0 = 1,

    with Ft ~ sum_(j<J) (2j-1)!! r_(2j) / (-Lam)^j. On |y| = r,
    log |rho| <= |delta| r + B r^3/(1-r) + (nu+1)(-log(1-r) - r - r^2/2),
    and for real y, |exp(-Lam y^2/2) rho| = exp(-B y^2/(1+y^2)) (1+y^2)^(-(nu+1)/2),
    so for nu >= 1 the tail beyond |y| = V is at most
    sqrt(Lam/(2 pi)) pi exp(-B V^2/(1+V^2)) (1+V^2)^(-(nu-1)/2).
    The recurrence has order 4 (two-step 5 x 4 matrices, against 7 x 6 on
    the circle), at the price of a smaller Lam (about R instead of 4R).
*/

#define BIV_D 4

/* par = (Lam, B, nu, |delta|) */
static double
_biv_log_bound_d(const double * par, double K, double r, double V)
{
    double Lam = par[0], B = par[1], nu = par[2], adelta = par[3];
    double W, Rh2, Rh, logM, E1, E2, E3, t1, t2;

    W = sqrt(Lam) * V;
    Rh2 = Lam * r * r;
    Rh = sqrt(Rh2);

    if (!(0.0 < V && V < r && r < 1.0 && Rh2 > K - 1 + 1.0) || nu < 1.0)
        return HUGE_VAL;

    logM = adelta * r + B * r * r * r / (1.0 - r) + (nu + 1.0) * (-log1p(-r) - r - 0.5 * r * r);

    E1 = logM + lgamma(K + 1) - 0.5 * K * log(2.0) - lgamma(0.5 * K + 1)
        - log1p(-V / r) - 0.5 * K * log(Rh2);

    E2 = 0.5 * log(Lam / (2 * BIS_PI)) + log(BIS_PI) - B * V * V / (1.0 + V * V)
        - 0.5 * (nu - 1.0) * log1p(V * V);

    t1 = -0.5 * W * W - log(W);
    t2 = log(Rh) - 0.5 * Rh2 - log(Rh2 - K + 1);
    E3 = logM + log(2.0 * K / sqrt(2 * BIS_PI)) + _bis_logaddexp(t1, t2);

    return _bis_logaddexp(_bis_logaddexp(E1, E2), E3);
}

/* the same rigorously, for Lam, B, nu, |delta| in the given balls */
static void
_biv_bound(mag_t res, const arb_t Lam, const arb_t B, const arb_t nu, const arb_t adelta,
    slong K, double rd, double Vd)
{
    arb_t r, V, W, Rh2, Rh, logM, E1, E2, E3, t, u, s;
    slong prec = 64;
    int ok;

    arb_init(r); arb_init(V); arb_init(W); arb_init(Rh2); arb_init(Rh);
    arb_init(logM); arb_init(E1); arb_init(E2); arb_init(E3);
    arb_init(t); arb_init(u); arb_init(s);

    arb_set_d(r, rd);
    arb_set_d(V, Vd);
    arb_sqrt(W, Lam, prec);
    arb_mul(W, W, V, prec);
    arb_mul(Rh2, Lam, r, prec);
    arb_mul(Rh2, Rh2, r, prec);
    arb_sqrt(Rh, Rh2, prec);

    /* logM = |delta| r + B r^3/(1-r) + (nu+1)(-log(1-r) - r - r^2/2) */
    arb_mul(logM, adelta, r, prec);
    arb_pow_ui(t, r, 3, prec);
    arb_sub_ui(u, r, 1, prec);
    arb_neg(u, u);
    arb_div(t, t, u, prec);
    arb_addmul(logM, t, B, prec);
    arb_log(t, u, prec);
    arb_neg(t, t);
    arb_sub(t, t, r, prec);
    arb_mul(u, r, r, prec);
    arb_mul_2exp_si(u, u, -1);
    arb_sub(t, t, u, prec);
    arb_add_ui(u, nu, 1, prec);
    arb_addmul(logM, t, u, prec);

    /* E1 */
    arb_set_ui(t, K + 1); arb_hypgeom_lgamma(E1, t, prec);
    arb_set_ui(t, K / 2 + 1); arb_hypgeom_lgamma(t, t, prec);
    arb_sub(E1, E1, t, prec);
    arb_const_log2(t, prec); arb_mul_ui(t, t, K / 2, prec);
    arb_sub(E1, E1, t, prec);
    arb_div(t, V, r, prec); arb_sub_ui(t, t, 1, prec); arb_neg(t, t);
    arb_log(t, t, prec); arb_sub(E1, E1, t, prec);
    arb_log(t, Rh2, prec); arb_mul_ui(t, t, K / 2, prec);
    arb_sub(E1, E1, t, prec);
    arb_add(E1, E1, logM, prec);
    arb_exp(E1, E1, prec);

    /* E2 = sqrt(Lam/(2pi)) pi exp(-B V^2/(1+V^2)) (1+V^2)^(-(nu-1)/2) */
    arb_mul(t, V, V, prec);
    arb_add_ui(u, t, 1, prec);
    arb_div(t, t, u, prec);
    arb_mul(t, t, B, prec);
    arb_neg(t, t);
    arb_log(u, u, prec);
    arb_sub_ui(s, nu, 1, prec);
    arb_mul(u, u, s, prec);
    arb_mul_2exp_si(u, u, -1);
    arb_sub(t, t, u, prec);
    arb_exp(E2, t, prec);
    arb_const_pi(t, prec);
    arb_mul_2exp_si(u, t, 1);
    arb_div(u, Lam, u, prec);
    arb_sqrt(u, u, prec);
    arb_mul(u, u, t, prec);
    arb_mul(E2, E2, u, prec);

    /* E3 */
    arb_mul(t, W, W, prec); arb_mul_2exp_si(t, t, -1); arb_neg(t, t);
    arb_exp(t, t, prec); arb_div(t, t, W, prec);
    arb_mul_2exp_si(u, Rh2, -1); arb_neg(u, u); arb_exp(u, u, prec);
    arb_mul(u, u, Rh, prec);
    arb_sub_ui(s, Rh2, K - 1, prec); arb_div(u, u, s, prec);
    arb_add(E3, t, u, prec);
    arb_exp(t, logM, prec); arb_mul(E3, E3, t, prec);
    arb_mul_ui(E3, E3, 2 * K, prec);
    arb_const_pi(t, prec); arb_mul_2exp_si(t, t, 1); arb_rsqrt(t, t, prec);
    arb_mul(E3, E3, t, prec);

    arb_add(t, E1, E2, prec);
    arb_add(t, t, E3, prec);

    /* constraints: 0 < V < r < 1, Rh^2 > K - 1, nu >= 1 */
    ok = arb_is_finite(t) && arb_is_positive(V) && arb_lt(V, r)
        && arf_cmp_si(arb_midref(r), 1) < 0;
    arb_sub_ui(s, Rh2, K - 1, prec);
    ok = ok && arb_is_positive(s);
    arb_sub_ui(s, nu, 1, prec);
    ok = ok && arb_is_nonnegative(s);

    if (ok)
        arb_get_mag(res, t);
    else
        mag_inf(res);

    arb_clear(r); arb_clear(V); arb_clear(W); arb_clear(Rh2); arb_clear(Rh);
    arb_clear(logM); arb_clear(E1); arb_clear(E2); arb_clear(E3);
    arb_clear(t); arb_clear(u); arb_clear(s);
}

/*
    Over the common denominator D of delta, Lam and A, with c = delta D,
    l = Lam D, g = (2 Lam - A) D, one step on (r_k, ..., r_(k-3)) is
    s_(k+1) = T(k) s_k / (D (k+1)), row 0 of T(k) being

        (2kD - c, 2c - (k-1)D, g, -l),

    and two steps with the moments give
    beta_(j+1) = -T(2j+1) T(2j) beta_j / (2 l D (j+1)).
*/
typedef struct
{
    fmpz_t c, l, g, D;
}
_biv_ctx_struct;

static void
_biv_row0(fmpz * row, slong k, const _biv_ctx_struct * ctx)
{
    fmpz_mul_si(row + 0, ctx->D, 2 * k);
    fmpz_sub(row + 0, row + 0, ctx->c);
    fmpz_mul_si(row + 1, ctx->D, -(k - 1));
    fmpz_addmul_ui(row + 1, ctx->c, 2);
    fmpz_set(row + 2, ctx->g);
    fmpz_neg(row + 3, ctx->l);
}

static void
_biv_leaf(fmpz_mat_t T, fmpz_t q, slong j, const void * vctx)
{
    const _biv_ctx_struct * ctx = vctx;
    fmpz u[BIV_D], v[BIV_D];
    fmpz_t t, Dk0, Dk1;
    slong i, m;

    for (i = 0; i < BIV_D; i++)
    {
        fmpz_init(u + i);
        fmpz_init(v + i);
    }
    fmpz_init(t);
    fmpz_init(Dk0);
    fmpz_init(Dk1);

    _biv_row0(v, 2 * j, ctx);
    _biv_row0(u, 2 * j + 1, ctx);
    fmpz_mul_ui(Dk0, ctx->D, 2 * j + 1);
    fmpz_mul_ui(Dk1, ctx->D, 2 * j + 2);

    for (m = 0; m < BIV_D; m++)
        fmpz_mul(fmpz_mat_entry(T, 0, m), u + 0, v + m);
    for (m = 1; m < BIV_D; m++)
        fmpz_addmul(fmpz_mat_entry(T, 0, m - 1), u + m, Dk0);
    for (m = 0; m < BIV_D; m++)
        fmpz_mul(fmpz_mat_entry(T, 1, m), Dk1, v + m);
    fmpz_mul(t, Dk1, Dk0);
    for (i = 2; i < BIV_D; i++)
        fmpz_set(fmpz_mat_entry(T, i, i - 2), t);
    for (i = 0; i < BIV_D; i++)
        for (m = 0; m < BIV_D; m++)
            fmpz_neg(fmpz_mat_entry(T, i, m), fmpz_mat_entry(T, i, m));

    fmpz_mul(q, ctx->l, ctx->D);
    fmpz_mul_ui(q, q, 2 * (j + 1));
    fmpz_set(fmpz_mat_entry(T, BIV_D, 0), q);

    for (i = 0; i < BIV_D; i++)
    {
        fmpz_clear(u + i);
        fmpz_clear(v + i);
    }
    fmpz_clear(t);
    fmpz_clear(Dk0);
    fmpz_clear(Dk1);
}

/* the first positive continued fraction convergent z1 of z0 with
   xs |z1 - z0| <= 1/4; returns 0 on failure */
static int
_bis_convergent(fmpq_t z1, const arb_t z0, const arb_t xs)
{
    fmpz * cf;
    fmpq_t q0, rem;
    fmpz_t p0, p1, q1, qq, tt;
    arb_t t, u;
    mag_t m;
    slong n, k;
    int ok = 0;

    cf = _fmpz_vec_init(80);
    fmpq_init(q0); fmpq_init(rem);
    fmpz_init(p0); fmpz_init(p1); fmpz_init(q1); fmpz_init(qq); fmpz_init(tt);
    arb_init(t); arb_init(u); mag_init(m);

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
    arb_clear(t); arb_clear(u); mag_clear(m);
    return ok;
}

/*
    K_nu on the real line z = z1 (1 + v), v > -1: with A = x z1/2,
    B = x/(2 z1), delta = A - B - (nu - 1), Lam = 2B + nu - 1,

        K_nu(x) = z1^nu e^-(A+B) sqrt(pi/(2 Lam)) Ft,
        log rho = -delta v + B v^3/(1+v) + (nu-1) L3(v),

    so that log |rho| <= |delta| r + B r^3/(1-r) + |nu-1| (-log(1-r) - r - r^2/2)
    on |v| = r, and rho_k = (-1)^k s_k where s_k satisfies the recurrence of
    the vertical line for I_nu with (A, Lam, delta) replaced by
    (-A, -Lam, -delta). In s = log(1+v) the integrand is
    exp(phi(s)) with phi concave, phi'(s) = -A e^s + B e^-s + nu, and
    phi(log(1+v)) = f(v) + log(1+v), f(v) = (nu-1) log(1+v) - A v - B(1/(1+v) - 1),
    so the tails beyond |v| = V are at most
    (1+V) e^f(V)/(-phi'(s+)) + (1-V) e^f(-V)/phi'(s-), s+- = log(1 +- V).
*/

/* par = (Lam, A, B, nu, delta) */
static double
_bkz_log_bound_d(const double * par, double K, double r, double V)
{
    double Lam = par[0], A = par[1], B = par[2], nu = par[3], delta = par[4];
    double W, Rh2, Rh, logM, E1, E2, E3, t1, t2, fp, fm, dp, dm;

    if (!(Lam > 0.0))
        return HUGE_VAL;

    W = sqrt(Lam) * V;
    Rh2 = Lam * r * r;
    Rh = sqrt(Rh2);

    if (!(0.0 < V && V < r && r < 1.0 && Rh2 > K - 1 + 1.0))
        return HUGE_VAL;

    logM = fabs(delta) * r + B * r * r * r / (1.0 - r) + fabs(nu - 1.0) * (-log1p(-r) - r - 0.5 * r * r);

    E1 = logM + lgamma(K + 1) - 0.5 * K * log(2.0) - lgamma(0.5 * K + 1)
        - log1p(-V / r) - 0.5 * K * log(Rh2);

    dp = A * (1.0 + V) - B / (1.0 + V) - nu;      /* -phi'(s+) */
    dm = -A * (1.0 - V) + B / (1.0 - V) + nu;     /* phi'(s-) */
    if (!(dp > 0 && dm > 0))
        return HUGE_VAL;
    fp = (nu - 1.0) * log1p(V) - A * V - B * (1.0 / (1.0 + V) - 1.0);
    fm = (nu - 1.0) * log1p(-V) + A * V - B * (1.0 / (1.0 - V) - 1.0);
    E2 = 0.5 * log(Lam / (2 * BIS_PI)) + _bis_logaddexp(log1p(V) + fp - log(dp), log1p(-V) + fm - log(dm));

    t1 = -0.5 * W * W - log(W);
    t2 = log(Rh) - 0.5 * Rh2 - log(Rh2 - K + 1);
    E3 = logM + log(2.0 * K / sqrt(2 * BIS_PI)) + _bis_logaddexp(t1, t2);

    return _bis_logaddexp(_bis_logaddexp(E1, E2), E3);
}

static void
_bkz_bound(mag_t res, const arb_t Lam, const arb_t A, const arb_t B, const arb_t nu,
    const arb_t delta, slong K, double rd, double Vd)
{
    arb_t r, V, W, Rh2, Rh, logM, E1, E2, E3, t, u, s, f, d;
    slong prec = 64;
    int ok = 1, sgn;

    arb_init(r); arb_init(V); arb_init(W); arb_init(Rh2); arb_init(Rh);
    arb_init(logM); arb_init(E1); arb_init(E2); arb_init(E3);
    arb_init(t); arb_init(u); arb_init(s); arb_init(f); arb_init(d);

    arb_set_d(r, rd);
    arb_set_d(V, Vd);
    arb_sqrt(W, Lam, prec);
    arb_mul(W, W, V, prec);
    arb_mul(Rh2, Lam, r, prec);
    arb_mul(Rh2, Rh2, r, prec);
    arb_sqrt(Rh, Rh2, prec);

    /* logM = |delta| r + B r^3/(1-r) + |nu-1| (-log(1-r) - r - r^2/2) */
    arb_abs(logM, delta);
    arb_mul(logM, logM, r, prec);
    arb_pow_ui(t, r, 3, prec);
    arb_sub_ui(u, r, 1, prec);
    arb_neg(u, u);
    arb_div(t, t, u, prec);
    arb_addmul(logM, t, B, prec);
    arb_log(t, u, prec);
    arb_neg(t, t);
    arb_sub(t, t, r, prec);
    arb_mul(u, r, r, prec);
    arb_mul_2exp_si(u, u, -1);
    arb_sub(t, t, u, prec);
    arb_sub_ui(u, nu, 1, prec);
    arb_abs(u, u);
    arb_addmul(logM, t, u, prec);

    /* E1 */
    arb_set_ui(t, K + 1); arb_hypgeom_lgamma(E1, t, prec);
    arb_set_ui(t, K / 2 + 1); arb_hypgeom_lgamma(t, t, prec);
    arb_sub(E1, E1, t, prec);
    arb_const_log2(t, prec); arb_mul_ui(t, t, K / 2, prec);
    arb_sub(E1, E1, t, prec);
    arb_div(t, V, r, prec); arb_sub_ui(t, t, 1, prec); arb_neg(t, t);
    arb_log(t, t, prec); arb_sub(E1, E1, t, prec);
    arb_log(t, Rh2, prec); arb_mul_ui(t, t, K / 2, prec);
    arb_sub(E1, E1, t, prec);
    arb_add(E1, E1, logM, prec);
    arb_exp(E1, E1, prec);

    /* E2: for v = +-V, (1+v) e^f(v) / |phi'(log(1+v))| */
    arb_zero(E2);
    for (sgn = 1; sgn >= -1; sgn -= 2)
    {
        arb_set(s, V);
        if (sgn < 0)
            arb_neg(s, s);
        arb_add_ui(u, s, 1, prec);        /* 1 + v */
        /* f = (nu - 1) log(1+v) - A v - B (1/(1+v) - 1) */
        arb_log(t, u, prec);
        arb_sub_ui(f, nu, 1, prec);
        arb_mul(f, f, t, prec);
        arb_submul(f, A, s, prec);
        arb_inv(t, u, prec);
        arb_sub_ui(t, t, 1, prec);
        arb_submul(f, B, t, prec);
        /* phi' = -A (1+v) + B/(1+v) + nu */
        arb_div(d, B, u, prec);
        arb_submul(d, A, u, prec);
        arb_add(d, d, nu, prec);
        if (sgn > 0)
            arb_neg(d, d);
        ok = ok && arb_is_positive(d);
        arb_exp(f, f, prec);
        arb_mul(f, f, u, prec);
        arb_div(f, f, d, prec);
        arb_add(E2, E2, f, prec);
    }
    arb_const_pi(t, prec);
    arb_mul_2exp_si(t, t, 1);
    arb_div(u, Lam, t, prec);
    arb_sqrt(u, u, prec);
    arb_mul(E2, E2, u, prec);

    /* E3 */
    arb_mul(t, W, W, prec); arb_mul_2exp_si(t, t, -1); arb_neg(t, t);
    arb_exp(t, t, prec); arb_div(t, t, W, prec);
    arb_mul_2exp_si(u, Rh2, -1); arb_neg(u, u); arb_exp(u, u, prec);
    arb_mul(u, u, Rh, prec);
    arb_sub_ui(s, Rh2, K - 1, prec); arb_div(u, u, s, prec);
    arb_add(E3, t, u, prec);
    arb_exp(t, logM, prec); arb_mul(E3, E3, t, prec);
    arb_mul_ui(E3, E3, 2 * K, prec);
    arb_const_pi(t, prec); arb_mul_2exp_si(t, t, 1); arb_rsqrt(t, t, prec);
    arb_mul(E3, E3, t, prec);

    arb_add(t, E1, E2, prec);
    arb_add(t, t, E3, prec);

    ok = ok && arb_is_finite(t) && arb_is_positive(V) && arb_lt(V, r)
        && arf_cmp_si(arb_midref(r), 1) < 0 && arb_is_positive(Lam);
    arb_sub_ui(s, Rh2, K - 1, prec);
    ok = ok && arb_is_positive(s);

    if (ok)
        arb_get_mag(res, t);
    else
        mag_inf(res);

    arb_clear(r); arb_clear(V); arb_clear(W); arb_clear(Rh2); arb_clear(Rh);
    arb_clear(logM); arb_clear(E1); arb_clear(E2); arb_clear(E3);
    arb_clear(t); arb_clear(u); arb_clear(s); arb_clear(f); arb_clear(d);
}


/* the exponential part of the prefactor: exp(E) for I_nu, exp(-E) for K_nu,
   times exp(-x) or exp(x) if scaled; E is overwritten. The caller computes E
   with about log2 |E| more bits than the target (its absolute error is the
   relative error of the result). */
static void
_bis_exp_prefactor(arb_t pre, arb_t E, const arb_t x, int kind, int scaled, slong wpe)
{
    if (scaled)
        arb_sub(E, E, x, wpe);
    if (kind == 1)
        arb_neg(E, E);
    arb_exp(pre, E, wpe);
}

/* extra bits for an exponent of size about |E| */
static slong
_bis_exp_bits(double E)
{
    return (slong) (log2(fabs(E) + 2.0)) + 4;
}

/* the vertical line for rational nu >= 1 (kind 0, I_nu), or the real line
   for K_nu (kind 1, nu >= 0); plan_only: only set *Kout */
static int
_bis_vert_fmpq(arb_t res, const fmpq_t nu, const fmpq_t x, slong prec, int plan_only, slong * Kout, int kind, int scaled)
{
    arb_t Rt, z0, t, u, Lb, Bb, nub, adb, Ft, pre;
    arb_ptr X;
    fmpq_t z1, A, B, Lam, delta, nu1, g;
    _biv_ctx_struct ctx;
    _bis_rec_struct rec;
    double par[5], rd, Vd;
    slong K, J, wp, i;
    mag_t err;
    int success = 0;

    *Kout = 0;
    if ((kind == 0 && fmpq_cmp_si(nu, 1) < 0) || fmpq_sgn(nu) < 0 || fmpq_sgn(x) <= 0)
        return 0;

    arb_init(Rt); arb_init(z0); arb_init(t); arb_init(u); arb_init(Lb); arb_init(Bb);
    arb_init(nub); arb_init(adb); arb_init(Ft); arb_init(pre);
    fmpq_init(z1); fmpq_init(A); fmpq_init(B); fmpq_init(Lam); fmpq_init(delta);
    fmpq_init(nu1); fmpq_init(g);
    fmpz_init(ctx.c); fmpz_init(ctx.l); fmpz_init(ctx.g); fmpz_init(ctx.D);
    mag_init(err);

    /* z0 = (nu1 + sqrt(nu1^2 + x^2)) / x, nu1 = nu + 1 (I_nu), nu - 1 (K_nu) */
    fmpq_add_si(nu1, nu, kind == 0 ? 1 : -1);
    arb_set_fmpq(t, x, 192);
    arb_set_fmpq(u, nu1, 192);
    arb_hypot(Rt, t, u, 192);
    if (arf_cmpabs_2exp_si(arb_midref(Rt), 40) > 0)
        goto cleanup;
    arb_add(z0, u, Rt, 192);
    arb_div(z0, z0, t, 192);

    if (kind == 1 && arf_cmp_si(arb_midref(z0), 2) < 0)
    {
        arb_mul(u, z0, z0, 192);
        arb_div(t, t, u, 192);
        arb_mul_2exp_si(t, t, 2);   /* x max(1, 4/z0^2) */
    }
    if (!_bis_convergent(z1, z0, t))   /* t = x (I_nu) */
        goto cleanup;

    /* A = x z1/2, B = x/(2 z1), delta = A - B - nu - 1, Lam = 2B + nu + 1 */
    fmpq_mul(A, x, z1);
    fmpq_div_2exp(A, A, 1);
    fmpq_div(B, x, z1);
    fmpq_div_2exp(B, B, 1);
    fmpq_sub(delta, A, B);
    fmpq_sub(delta, delta, nu1);
    fmpq_mul_2exp(Lam, B, 1);
    fmpq_add(Lam, Lam, nu1);

    if (kind == 0)
    {
        par[0] = fmpq_get_d(Lam);
        par[1] = fmpq_get_d(B);
        par[2] = fmpq_get_d(nu);
        par[3] = fabs(fmpq_get_d(delta));
        K = _bis_choose(&rd, &Vd, _biv_log_bound_d, par, par[0], prec, 8 * prec + 200);
    }
    else
    {
        par[0] = fmpq_get_d(Lam);
        par[1] = fmpq_get_d(A);
        par[2] = fmpq_get_d(B);
        par[3] = fmpq_get_d(nu);
        par[4] = fmpq_get_d(delta);
        K = (par[0] > 0) ? _bis_choose(&rd, &Vd, _bkz_log_bound_d, par, par[0], prec, 8 * prec + 200) : 0;
    }
    *Kout = K;
    if (K == 0 || plan_only)
        goto cleanup;

    arb_set_fmpq(Lb, Lam, 128);
    arb_set_fmpq(Bb, B, 128);
    arb_set_fmpq(nub, nu, 128);
    arb_set_fmpq(adb, delta, 128);
    if (kind == 0)
    {
        arb_abs(adb, adb);
        _biv_bound(err, Lb, Bb, nub, adb, K, rd, Vd);
    }
    else
    {
        arb_set_fmpq(t, A, 128);
        _bkz_bound(err, Lb, t, Bb, nub, adb, K, rd, Vd);
    }
    if (mag_is_inf(err))
        goto cleanup;

    J = K / 2;

    /* g = 2 Lam - A; common denominator of delta, Lam, g */
    fmpq_mul_2exp(g, Lam, 1);
    fmpq_sub(g, g, A);
    fmpz_lcm(ctx.D, fmpq_denref(delta), fmpq_denref(Lam));
    fmpz_lcm(ctx.D, ctx.D, fmpq_denref(g));
    fmpz_divexact(ctx.c, ctx.D, fmpq_denref(delta));
    fmpz_mul(ctx.c, ctx.c, fmpq_numref(delta));
    fmpz_divexact(ctx.l, ctx.D, fmpq_denref(Lam));
    fmpz_mul(ctx.l, ctx.l, fmpq_numref(Lam));
    fmpz_divexact(ctx.g, ctx.D, fmpq_denref(g));
    fmpz_mul(ctx.g, ctx.g, fmpq_numref(g));
    if (kind == 1)
    {
        fmpz_neg(ctx.c, ctx.c);
        fmpz_neg(ctx.l, ctx.l);
        fmpz_neg(ctx.g, ctx.g);
    }

    rec.d = BIV_D;
    rec.leaf = _biv_leaf;
    rec.ctx = &ctx;

    wp = prec + 2 * FLINT_BIT_COUNT(K) + 20;

    X = _arb_vec_init(BIV_D);
    arb_one(X + 0);
    for (i = 1; i < BIV_D; i++)
        arb_zero(X + i);
    arb_zero(Ft);
    _bis_eval(X, Ft, &rec, J, wp);
    _arb_vec_clear(X, BIV_D);

    arb_add_error_mag(Ft, err);

    /* prefactor z1^-nu e^(A+B) / sqrt(2 pi Lam) for I_nu,
       z1^nu e^-(A+B) sqrt(pi/(2 Lam)) for K_nu */
    {
        slong wpe;
        fmpq_add(g, A, B);
        wpe = wp + _bis_exp_bits(fmpq_get_d(g));
        arb_set_fmpq(t, z1, wpe);
        arb_log(t, t, wpe);
        arb_set_fmpq(u, nu, wpe);
        arb_mul(t, t, u, wpe);
        arb_set_fmpq(u, g, wpe);
        arb_sub(t, u, t, wpe);
        arb_set_fmpq(u, x, wpe);
        _bis_exp_prefactor(pre, t, u, kind, scaled, wpe);
    }
    arb_const_pi(t, wp);
    arb_set_fmpq(u, Lam, wp);
    if (kind == 0)
    {
        arb_mul(t, t, u, wp);
        arb_mul_2exp_si(t, t, 1);
        arb_rsqrt(t, t, wp);
    }
    else
    {
        arb_div(t, t, u, wp);
        arb_mul_2exp_si(t, t, -1);
        arb_sqrt(t, t, wp);
    }
    arb_mul(pre, pre, t, wp);

    arb_mul(res, Ft, pre, prec);
    success = 1;

cleanup:
    arb_clear(Rt); arb_clear(z0); arb_clear(t); arb_clear(u); arb_clear(Lb); arb_clear(Bb);
    arb_clear(nub); arb_clear(adb); arb_clear(Ft); arb_clear(pre);
    fmpq_clear(z1); fmpq_clear(A); fmpq_clear(B); fmpq_clear(Lam); fmpq_clear(delta);
    fmpq_clear(nu1); fmpq_clear(g);
    fmpz_clear(ctx.c); fmpz_clear(ctx.l); fmpz_clear(ctx.g); fmpz_clear(ctx.D);
    mag_clear(err);
    return success;
}

/* the paths *****************************************************************/

/* rational nu >= 0, x > 0; returns 0 (and leaves res undefined) if the
   method does not apply (R too small for the precision). kind 0: I_nu on
   the circle; kind 1: K_nu in the variable tanh(s/2), which gives the same
   recurrence with R' replaced by -R' */
static int
_bis_circle_fmpq(arb_t res, const fmpq_t nu, const fmpq_t x, slong prec, int kind, int scaled, int seq)
{
    arb_t R, z0, t, u, Rpb, nub, adb, Itil, pre;
    arb_ptr X;
    fmpq_t z1, A, B, Rp, delta, nup;
    fmpz_t den;
    _bis_ctx_struct ctx;
    _bis_rec_struct rec;
    double Rpd, nud, add, rd, Vd;
    slong K, J, e, wp, i;
    mag_t err;
    int success = 0;

    if (fmpq_sgn(nu) < 0 || fmpq_sgn(x) <= 0)
        return 0;

    arb_init(R); arb_init(z0); arb_init(t); arb_init(u);
    arb_init(Rpb); arb_init(nub); arb_init(adb); arb_init(Itil); arb_init(pre);
    fmpq_init(z1); fmpq_init(A); fmpq_init(B); fmpq_init(Rp);
    fmpq_init(delta); fmpq_init(nup);
    fmpz_init(den);
    fmpz_init(ctx.a); fmpz_init(ctx.b); fmpz_init(ctx.c); fmpz_init(ctx.D);
    mag_init(err);

    /* R and z0 = (nu + R)/x, roughly */
    arb_set_fmpq(t, x, 128);
    arb_set_fmpq(u, nu, 128);
    arb_hypot(R, t, u, 128);
    arb_add(z0, u, R, 128);
    arb_div(z0, z0, t, 128);

    if (arf_cmpabs_2exp_si(arb_midref(R), 40) > 0 || arf_cmpabs_2exp_si(arb_midref(R), -10) < 0)
        goto cleanup;   /* out of the range of the double-precision planning */

    /* z1 = the first continued fraction convergent of z0 with
       xs |z1 - z0| <= 1/4, which gives |delta| <= 1/4 since
       d/dz (x/2)(z - 1/z) <= xs near z0. For I_nu, z0 >= 1, z1 >= floor(z0)
       >= 1 (needed for the cut term) and xs = x; for K_nu, xs =
       x max(1, 4/z0^2). The height of z1 is about half that of a dyadic
       approximation of the same accuracy. */
    arb_set_fmpq(t, x, 128);
    if (kind == 1 && arf_cmp_si(arb_midref(z0), 2) < 0)
    {
        arb_mul(u, z0, z0, 128);
        arb_div(t, t, u, 128);
        arb_mul_2exp_si(t, t, 2);
    }
    if (!_bis_convergent(z1, z0, t))
        goto cleanup;
    (void) e;

    /* A = x z1/2, B = x/(2 z1), R' = A + B, delta = A - B - nu, nu' = 2 nu + delta */
    fmpq_mul(A, x, z1);
    fmpq_div_2exp(A, A, 1);
    fmpq_div(B, x, z1);
    fmpq_div_2exp(B, B, 1);
    fmpq_add(Rp, A, B);
    fmpq_sub(delta, A, B);
    fmpq_sub(delta, delta, nu);
    fmpq_mul_2exp(nup, nu, 1);
    fmpq_add(nup, nup, delta);

    Rpd = fmpq_get_d(Rp);
    nud = fmpq_get_d(nu);
    add = fmpq_get_d(delta);

    {
        double par[3];
        par[0] = Rpd; par[1] = nud; par[2] = (kind == 0) ? fabs(add) : add;
        K = _bis_choose(&rd, &Vd, (kind == 0) ? _bis_log_bound_d : _bik_log_bound_d,
            par, 4.0 * Rpd, prec, 8 * prec + 200);
    }
    if (K == 0)
        goto cleanup;

    arb_set_fmpq(Rpb, Rp, 128);
    arb_set_fmpq(nub, nu, 128);
    arb_set_fmpq(adb, delta, 128);
    _bis_bound(err, Rpb, nub, adb, K, rd, Vd, kind);
    if (mag_is_inf(err))
        goto cleanup;

    J = K / 2;

    /* integer data */
    fmpz_lcm(ctx.D, fmpq_denref(Rp), fmpq_denref(nup));
    fmpz_lcm(ctx.D, ctx.D, fmpq_denref(delta));
    fmpz_divexact(ctx.a, ctx.D, fmpq_denref(Rp));
    fmpz_mul(ctx.a, ctx.a, fmpq_numref(Rp));
    fmpz_divexact(ctx.b, ctx.D, fmpq_denref(nup));
    fmpz_mul(ctx.b, ctx.b, fmpq_numref(nup));
    fmpz_divexact(ctx.c, ctx.D, fmpq_denref(delta));
    fmpz_mul(ctx.c, ctx.c, fmpq_numref(delta));
    if (kind == 1)
        fmpz_neg(ctx.a, ctx.a);

    rec.d = BIS_D;
    rec.leaf = _bis_leaf;
    rec.ctx = &ctx;

    wp = prec + 2 * FLINT_BIT_COUNT(K) + 20;

    if (seq)
    {
        _bis_seq_eval(Itil, &ctx, K, wp);
    }
    else
    {
        X = _arb_vec_init(BIS_D);
        arb_set_ui(X + 0, 2);
        for (i = 1; i < BIS_D; i++)
            arb_zero(X + i);
        arb_zero(Itil);
        _bis_eval(X, Itil, &rec, J, wp);
        _arb_vec_clear(X, BIS_D);
    }

    arb_add_error_mag(Itil, err);

    /* prefactor z1^-nu e^R' / sqrt(8 pi R') for I_nu,
       z1^nu e^-R' sqrt(pi/(8 R')) for K_nu */
    {
        slong wpe = wp + _bis_exp_bits(Rpd);
        arb_set_fmpq(t, z1, wpe);
        arb_log(t, t, wpe);
        arb_set_fmpq(u, nu, wpe);
        arb_mul(t, t, u, wpe);
        arb_set_fmpq(Rpb, Rp, wpe);
        arb_sub(t, Rpb, t, wpe);
        arb_set_fmpq(u, x, wpe);
        _bis_exp_prefactor(pre, t, u, kind, scaled, wpe);
    }
    arb_const_pi(t, wp);
    if (kind == 0)
    {
        arb_mul(t, t, Rpb, wp);
        arb_mul_ui(t, t, 8, wp);
        arb_rsqrt(t, t, wp);
    }
    else
    {
        arb_div(t, t, Rpb, wp);
        arb_mul_2exp_si(t, t, -3);
        arb_sqrt(t, t, wp);
    }
    arb_mul(pre, pre, t, wp);

    arb_mul(res, Itil, pre, prec);
    success = 1;

cleanup:
    arb_clear(R); arb_clear(z0); arb_clear(t); arb_clear(u);
    arb_clear(Rpb); arb_clear(nub); arb_clear(adb); arb_clear(Itil); arb_clear(pre);
    fmpq_clear(z1); fmpq_clear(A); fmpq_clear(B); fmpq_clear(Rp);
    fmpq_clear(delta); fmpq_clear(nup);
    fmpz_clear(den);
    fmpz_clear(ctx.a); fmpz_clear(ctx.b); fmpz_clear(ctx.c); fmpz_clear(ctx.D);
    mag_clear(err);

    return success;
}

/* exact (floating-point) nu >= 0, x > 0: exact saddle point, step by step;
   kind 0: I_nu, kind 1: K_nu */
static int
_bis_generic(arb_t res, const arb_t nu, const arb_t x, slong prec, int kind, int scaled)
{
    arb_t R, u, t, v, w, H, pre, adb;
    arb_ptr r;
    slong * wpk;
    double Rd, nud, rd, Vd;
    slong K, J, k, wp;
    mag_t err;
    int success = 0;

    if (!arb_is_exact(nu) || !arb_is_exact(x) || arb_is_negative(nu)
        || !arb_is_nonnegative(nu) || !arb_is_positive(x))
        return 0;

    arb_init(R); arb_init(u); arb_init(t); arb_init(v); arb_init(w);
    arb_init(H); arb_init(pre); arb_init(adb);
    mag_init(err);

    arb_hypot(R, x, nu, 128);
    if (arf_cmpabs_2exp_si(arb_midref(R), 40) > 0 || arf_cmpabs_2exp_si(arb_midref(R), -10) < 0)
        goto cleanup;

    Rd = arf_get_d(arb_midref(R), ARF_RND_DOWN);
    nud = arf_get_d(arb_midref(nu), ARF_RND_UP);
    {
        double par[3];
        par[0] = Rd * (1 - 1e-12); par[1] = nud * (1 + 1e-12); par[2] = 0.0;
        K = _bis_choose(&rd, &Vd, (kind == 0) ? _bis_log_bound_d : _bik_log_bound_d,
            par, 4.0 * par[0], prec, 8 * prec + 200);
    }
    if (K == 0)
        goto cleanup;
    _bis_bound(err, R, nu, adb, K, rd, Vd, kind);
    if (mag_is_inf(err))
        goto cleanup;

    J = K / 2;
    wp = prec + 2 * FLINT_BIT_COUNT(K) + 20;

    arb_hypot(R, x, nu, wp);

    /* r_0 .. r_(K-2). The terms r_(2j) (2j-1)!! w^j of the sum decrease
       (by about 2^-prec in all), and an error in r_k affects the sum through
       this and later terms: the working precision for the steps after the
       term j is lowered by the number of bits by which the recent terms are
       below the largest term (heuristically; the result is an enclosure
       whatever the precision). */
    r = _arb_vec_init(K + 5);
    r += 5;                       /* r[-5..-1] = 0 */
    wpk = flint_malloc(sizeof(slong) * (K + 1));
    arb_set_ui(r + 0, 2);
    arb_mul_2exp_si(u, R, 2);     /* 4R for I_nu, -4R for K_nu */
    if (kind == 1)
        arb_neg(u, u);
    arb_mul_2exp_si(v, nu, 2);    /* 4 nu */
    {
        double lw = -log2(4.0 * Rd), lfac = 0.0, top = 1.0, lt, recent[3];
        slong cur = wp;

        recent[0] = recent[1] = recent[2] = 1.0;
        wpk[0] = wp;

        for (k = 0; k + 1 < K - 1; k++)
        {
            /* (k+1) r_(k+1) = 2k r_(k-1) + (1-k) r_(k-3) + 4R (2 r_(k-3) - r_(k-5)) - 4nu r_(k-2) */
            arb_mul_2exp_si(t, r + k - 3, 1);
            arb_sub(t, t, r + k - 5, cur);
            arb_mul(r + k + 1, t, u, cur);
            arb_submul(r + k + 1, r + k - 2, v, cur);
            arb_addmul_si(r + k + 1, r + k - 1, 2 * k, cur);
            arb_addmul_si(r + k + 1, r + k - 3, 1 - k, cur);
            arb_div_ui(r + k + 1, r + k + 1, k + 1, cur);
            wpk[k + 1] = cur;

            if ((k + 1) % 2 == 0)
            {
                slong j = (k + 1) / 2;
                lfac += log2(2.0 * j - 1.0);
                if (arf_is_zero(arb_midref(r + k + 1)))
                    lt = -1e300;
                else
                    lt = (double) arf_abs_bound_lt_2exp_si(arb_midref(r + k + 1)) + lfac + j * lw;
                top = FLINT_MAX(top, lt);
                recent[j % 3] = lt;
                lt = FLINT_MAX(recent[0], FLINT_MAX(recent[1], recent[2]));
                cur = wp - (slong) FLINT_MAX(top - lt - 10.0, 0.0);
                cur = FLINT_MAX(cur, 64);
                cur = FLINT_MIN(cur, wp);
            }
        }
    }

    /* Horner: S = sum_(j<J) r_(2j) (2j-1)!! w^j, w = -1/u, each step at
       the precision of the term */
    arb_inv(w, u, wp);
    arb_neg(w, w);
    arb_set(H, r + 2 * (J - 1));
    for (k = J - 2; k >= 0; k--)
    {
        slong p2 = wpk[2 * k];
        arb_mul(H, H, w, p2);
        arb_mul_ui(H, H, 2 * k + 1, p2);
        arb_add(H, H, r + 2 * k, p2);
    }
    flint_free(wpk);
    _arb_vec_clear(r - 5, K + 5);

    arb_add_error_mag(H, err);

    /* prefactor exp(R - nu asinh(nu/x)) / sqrt(8 pi R) for I_nu,
       exp(nu asinh(nu/x) - R) sqrt(pi/(8 R)) for K_nu */
    {
        slong wpe = wp + _bis_exp_bits(Rd);
        arb_hypot(R, x, nu, wpe);
        arb_div(t, nu, x, wpe);
        arb_asinh(t, t, wpe);
        arb_mul(t, t, nu, wpe);
        arb_sub(t, R, t, wpe);
        _bis_exp_prefactor(pre, t, x, kind, scaled, wpe);
    }
    arb_const_pi(t, wp);
    if (kind == 0)
    {
        arb_mul(t, t, R, wp);
        arb_mul_ui(t, t, 8, wp);
        arb_rsqrt(t, t, wp);
    }
    else
    {
        arb_div(t, t, R, wp);
        arb_mul_2exp_si(t, t, -3);
        arb_sqrt(t, t, wp);
    }
    arb_mul(pre, pre, t, wp);

    arb_mul(res, H, pre, prec);
    success = 1;

cleanup:
    arb_clear(R); arb_clear(u); arb_clear(t); arb_clear(v); arb_clear(w);
    arb_clear(H); arb_clear(pre); arb_clear(adb);
    mag_clear(err);
    return success;
}

/* the dispatch ***************************************************************/

/* rational nu >= 0, x > 0 by binary splitting. path -1: automatic, 0: the
   circle (I_nu) or the variable tanh(s/2) (K_nu), 1: the vertical line
   (I_nu, nu >= 1) or the real line (K_nu). The line is used when it needs
   fewer than twice as many steps (two-step matrices 5 x 4 against 7 x 6;
   measured: a step costs 0.3 to 0.6 times a step on the circle) */
static int
_bis_fmpq(arb_t res, const fmpq_t nu, const fmpq_t x, int kind, int scaled, int path, slong prec)
{
    slong KL = 0, KC;
    double par[3], rd, Vd, nud, xd;

    if (fmpq_sgn(nu) < 0 || fmpq_sgn(x) <= 0)
        return 0;

    if (path == 0)
        return _bis_circle_fmpq(res, nu, x, prec, kind, scaled, 0);
    if (path == 4)
        return _bis_circle_fmpq(res, nu, x, prec, kind, scaled, 1);
    if (path == 1)
        return _bis_vert_fmpq(res, nu, x, prec, 0, &KL, kind, scaled);

    if (kind == 1 || fmpq_cmp_si(nu, 1) >= 0)
    {
        _bis_vert_fmpq(NULL, nu, x, prec, 1, &KL, kind, scaled);

        nud = fmpq_get_d(nu);
        xd = fmpq_get_d(x);
        par[0] = sqrt(xd * xd + nud * nud);
        par[1] = nud;
        par[2] = (kind == 0) ? 0.25 : 0.0;
        KC = _bis_choose(&rd, &Vd, (kind == 0) ? _bis_log_bound_d : _bik_log_bound_d,
            par, 4.0 * par[0], prec, 8 * prec + 200);

        if (KL != 0 && (KC == 0 || KL < 2 * KC))
        {
            if (_bis_vert_fmpq(res, nu, x, prec, 0, &KL, kind, scaled))
                return 1;
        }
    }

    return _bis_circle_fmpq(res, nu, x, prec, kind, scaled, 0);
}

/* the height (bit size of numerator and denominator) of a dyadic number */
static slong
_bis_dyadic_height(const arf_t x)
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

/* The evaluation of the sum for exact dyadic nu, x of height h (measured on
   one core of a 2.1 GHz Xeon, nu = x = 100 p): with the exact saddle point
   and full-precision coefficients step by step (path 2) for large h or
   p < 3000 (where the multiplications by full-precision numbers cost
   about as little as those by the small integers of path 4); with the
   rational data of a nearby circle step by step (path 4) for h <= p/16
   from 3000 bits (1.4 to 2.7 times faster at 4096 to 32768 bits for
   h = 20); by binary splitting (path 3) for h <= p/128 from 80000 bits
   (65536 bits: 0.32 s against 0.36 s, 131072 bits: 0.60 s against
   1.34 s). */
static int
_bis_auto_path(slong h, slong prec)
{
    if (prec >= 80000 && h <= prec / 128)
        return 3;
    if (prec >= 3000 && h <= prec / 16)
        return 4;
    return 2;
}

/* the number of terms, roughly (residual of order 3); 0 if the method
   is not expected to apply */
static double
_bis_terms_estimate(double R, slong prec)
{
    double est = (double) prec, Lam = 4.0 * R;
    slong i;

    if (!(R >= 5.0 * prec) || !(R < 1e12))
        return 0.0;

    for (i = 0; i < 3; i++)
        est = 6.0 * prec * log(2.0) / log(FLINT_MAX(Lam / est, 7.4));

    return FLINT_MAX(est, 2.0);
}

/* Estimated cost in microseconds (in the units of the cost model of
   acb_hypgeom_bessel_*, see below) of _arb_hypgeom_bessel_ik_saddle for real nu and x > 0 with
   exact values (of height h as dyadic numbers), or HUGE_VAL if it is not
   expected to apply. Per step: about 0.2 + 0.86 (p/4096)^1.33 microseconds with
   full-precision coefficients, 0.2 + 0.55 (p/4096) (1 + h/300) with
   small ones (fitted for 128 <= p <= 32768), plus about 50 for the
   planning and the prefactor. */
static slong _bis_dyadic_height(const arf_t x);

double
_arb_hypgeom_bessel_ik_saddle_cost(const arb_t nu, const arb_t x, slong prec)
{
    double K, c, s, p = (double) prec, nud, xd;
    slong h;
    int path;

    if (!arb_is_exact(nu) || !arb_is_exact(x) || !arb_is_positive(x)
        || arf_cmpabs_2exp_si(arb_midref(nu), 60) > 0 || arf_cmpabs_2exp_si(arb_midref(x), 60) > 0)
        return HUGE_VAL;

    nud = arf_get_d(arb_midref(nu), ARF_RND_NEAR);
    xd = arf_get_d(arb_midref(x), ARF_RND_NEAR);
    h = FLINT_MAX(_bis_dyadic_height(arb_midref(nu)), _bis_dyadic_height(arb_midref(x)));

    K = _bis_terms_estimate(sqrt(nud * nud + xd * xd), prec);
    if (K == 0.0)
        return HUGE_VAL;

    path = _bis_auto_path(h, prec);
    if (path == 2)
        c = 0.2 + 0.86 * pow(p / 4096.0, 1.33);
    else
        c = 0.2 + 0.55 * (p / 4096.0) * (1.0 + h / 300.0);

    /* (the estimates of the other methods in bessel.c are about 1 to 1.5
       times the measured times at 256 bits, and 3 to 4 times from 1024
       bits) */
    s = 1.5 + 1.5 * FLINT_MIN(1.0, FLINT_MAX(0.0, 0.5 * log2(p / 256.0)));

    return s * (50.0 + K * c);
}

/* I_nu(x) (kind 0) or K_nu(x) (kind 1) for real nu and x > 0, both exact,
   optionally scaled (e^-x I_nu(x), e^x K_nu(x)); returns 0 if the method
   does not apply (R = sqrt(x^2 + nu^2) too small for the precision, or out
   of range). path -1: automatic, 0 and 1: the binary splitting paths of
   _bis_fmpq, 2: the generic (step-by-step) evaluation, 3: binary splitting
   with the automatic choice of the path. */
int
_arb_hypgeom_bessel_ik_saddle(arb_t res, const arb_t nu, const arb_t x, int kind,
    int scaled, int path, slong prec)
{
    arb_t anu;
    slong h;
    int success = 0;

    if (!arb_is_exact(nu) || !arb_is_exact(x) || !arb_is_finite(nu)
        || !arb_is_positive(x) || prec < 2)
        return 0;

    /* I_-a = I_a + (2/pi) sin(pi a) K_a; I_-n = I_n */
    if (kind == 0 && arf_sgn(arb_midref(nu)) < 0 && !arb_is_int(nu))
    {
        arb_t a, I, K, s;
        slong wp = prec + 10;

        arb_init(a);
        arb_init(I);
        arb_init(K);
        arb_init(s);
        arb_neg(a, nu);

        success = _arb_hypgeom_bessel_ik_saddle(I, a, x, 0, scaled, path, wp)
            && _arb_hypgeom_bessel_ik_saddle(K, a, x, 1, scaled, path, wp);

        if (success)
        {
            arb_sin_pi(s, a, wp);
            arb_mul(K, K, s, wp);
            arb_const_pi(s, wp);
            arb_div(K, K, s, wp);
            arb_mul_2exp_si(K, K, 1);
            if (scaled)   /* e^-x (2/pi) sin(pi a) K_a = (2/pi) sin(pi a) e^-2x (e^x K_a) */
            {
                arb_mul_2exp_si(s, x, 1);
                arb_neg(s, s);
                arb_exp(s, s, wp);
                arb_mul(K, K, s, wp);
            }
            arb_add(res, I, K, prec);
        }

        arb_clear(a);
        arb_clear(I);
        arb_clear(K);
        arb_clear(s);
        return success;
    }

    arb_init(anu);
    arb_abs(anu, nu);

    if (path == -1)
    {
        h = FLINT_MAX(_bis_dyadic_height(arb_midref(anu)), _bis_dyadic_height(arb_midref(x)));
        path = _bis_auto_path(h, prec);
    }

    if (path == 2)
    {
        success = _bis_generic(res, anu, x, prec, kind, scaled);
    }
    else
    {
        fmpq_t a, b;

        h = FLINT_MAX(_bis_dyadic_height(arb_midref(anu)), _bis_dyadic_height(arb_midref(x)));
        if (h < WORD_MAX / 4)
        {
            fmpq_init(a);
            fmpq_init(b);
            arf_get_fmpq(a, arb_midref(anu));
            arf_get_fmpq(b, arb_midref(x));
            success = _bis_fmpq(res, a, b, kind, scaled, (path == 3) ? -1 : path, prec);
            fmpq_clear(a);
            fmpq_clear(b);
        }
    }

    arb_clear(anu);
    return success;
}

