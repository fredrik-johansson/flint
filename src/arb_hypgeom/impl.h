/*
    Copyright (C) 2025 Albin Ahlbäck

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifndef ARB_HYPGEOM_IMPL_H
#define ARB_HYPGEOM_IMPL_H

#include "arb_types.h"
#include "fmpq_types.h"
#include "fmpz_types.h"
#include "acb_types.h"

void arb_hypgeom_gamma_stirling_choose_param(int * reflect, slong * r, slong * n, const arb_t x, int use_reflect, int digamma, slong prec);
void arb_hypgeom_gamma_stirling_inner(arb_t s, const arb_t z, slong N, slong prec);
int arb_hypgeom_gamma_exact(arb_t res, const arb_t x, int reciprocal, slong prec);
double arf_get_d_log2_abs_approx_clamped(const arf_t x);

/* (_arb_hypgeom_gamma_lower_fmpq_0_bsplit_sum: the sum z^k / (a + 1)_k
   by the fixed-point rectangular splitting below this precision for z of 32 bits, growing as bits(z)^1.5: against
   the binary splitting with the table of powers of z, at the starts of
   the bit-burst algorithm for Gamma(1/4, z), z = 64 to prec / 2, 0.34 to
   0.67 of the time for z of 64 bits from 256 to 2048 bits, 0.7 to 0.98
   at 4096 and 0.95 at 8192 (1.15 to 1.43 beyond z = prec / 4); 0.52 to
   0.92 for z of 32 bits from 256 to 2048 bits (1.09 at z = prec / 2),
   1.04 to 1.58 at 4096) */
#define _ARB_HYPGEOM_GAMMA_LOWER_SUM_FX_PREC(zbits) (3200.0 * pow(FLINT_MAX((double) (zbits), 32.0) / 32.0, 1.5))

/* arb_hypgeom_sum_fmpq_arb by rectangular splitting in fixed point, for
   small parameters and real z at modest precision (sum_fmpq_arb_fxrs.c);
   returns 0 if it does not apply */
int _arb_hypgeom_sum_fmpq_arb_fxrs(arb_t res, const fmpq * a, slong alen, const fmpq * b, slong blen,
    const arb_t z, int reciprocal, slong N, slong prec);

/* several such sums with the ratios (-1)^negs[c] w A_c(k) / B_c(k), w = z or
   1/z, N[c] terms, res[c], sharing the powers of w (negs may be NULL); 0
   if it does not apply to all */
int _arb_hypgeom_sum_fmpq_arb_fxrs_multi(arb_ptr res, slong count,
    const fmpq * const * a, const slong * alen, const fmpq * const * b, const slong * blen,
    const int * negs, const arb_t z, int reciprocal, const slong * N, slong prec);

/* the same by the choices of arb_hypgeom_sum_fmpq_arb: together where
   the fixed-point kernel takes them all, else one by one */
void _arb_hypgeom_sum_fmpq_arb_multi(arb_ptr res, slong count,
    const fmpq * const * a, const slong * alen, const fmpq * const * b, const slong * blen,
    const int * negs, const arb_t z, int reciprocal, const slong * N, slong prec);

/* arb_hypgeom_sum_fmpq_arb_rs in ball arithmetic only (without the
   fixed-point kernel) */
void _arb_hypgeom_sum_fmpq_arb_rs_balls(arb_t res, const fmpq * a, slong alen, const fmpq * b, slong blen,
    const arb_t z, int reciprocal, slong N, slong prec);
int _arf_increment_fast(arf_t x, slong prec);
void _arb_increment_fast(arb_t x, slong prec);

/* the sums of the expansion at infinity (lower = 0) and of the series at 0
   (lower = 1) of Gamma(a, z) for exact z of few bits (gamma_fmpq_sum_bsplit_pow.c);
   returns 0 if not applicable */
int _arb_hypgeom_gamma_fmpq_sum_bsplit_pow(arb_t res, const fmpq_t a, const arb_t z, int lower, slong N, slong prec);

/* roots of Legendre polynomials */
#define ARB_HYPGEOM_LEGENDRE_ROOT_MIN_N 64
/* n(n+1) and (j+1)(j+2), j <= n + 2, must fit in a slong */
#if FLINT_BITS == 64
#define ARB_HYPGEOM_LEGENDRE_ROOT_MAX_N (UWORD(1) << 28)
#else
#define ARB_HYPGEOM_LEGENDRE_ROOT_MAX_N (UWORD(1) << 14)
#endif
#define ARB_HYPGEOM_LEGENDRE_ROOT_MIN_PREC 128

void _arb_hypgeom_legendre_p_ui_root_petras(arb_t res, mag_t errc, mag_t errd, ulong n, ulong k, slong prec);
int _arb_hypgeom_legendre_p_ui_root_isolate(arb_t res, ulong n, ulong k, slong prec);
int _arb_hypgeom_legendre_p_ui_taylor_tail(mag_t T0, mag_t T1, ulong n, const arb_t m, const mag_t r, const mag_t tau, slong R);
void _arb_hypgeom_legendre_p_ui_disk_radius(mag_t r, const arb_t m, ulong n);
int _arb_hypgeom_legendre_p_ui_root_bitburst_param(arb_t res, arb_t weight, ulong n, ulong k, slong prec, slong limb_max_prec, double transfer_blocks_min, slong fft_bits);
void _arb_hypgeom_legendre_p_ui_root_enclosure(arb_t res, arb_t weight, ulong n, ulong k, slong prec);

/* res = int_0^B exp(lambda t + sum_{j < m} mu_j log(al_j + be_j t)) dt
   by rigorous quadrature (exp_log_integration.c), where B is a double
   or infinite, sing0 is the index of the term vanishing at 0 (or -1),
   and the tolerance is relative to the integral or to exp(logscale).
   Returns 0 if the integral is not computed. */
int _arb_hypgeom_integrate_exp_log(arb_t res, const arb_t lambda, arb_srcptr mu,
    arb_srcptr al, arb_srcptr be, int m, int sing0, double B, double logscale, slong prec);

/* the Euler integrals int_0^1 e^(z t) t^a1 (1 - t)^ba1 dt,
   int_0^inf e^(-z t) t^a1 (1 + t)^ba1 dt and
   int_0^1 t^b1 (1 - t)^cb1 (1 - z t)^nega dt by the same; return 0 if
   not computed */
int _arb_hypgeom_1f1_integral(arb_t res, const arb_t a1, const arb_t ba1, const arb_t z, slong prec);
int _arb_hypgeom_u_integral(arb_t res, const arb_t a1, const arb_t ba1, const arb_t z, slong prec);
int _arb_hypgeom_2f1_integral(arb_t res, const arb_t b1, const arb_t cb1, const arb_t nega,
    const arb_t z, slong prec);


/* saddle-point series for Gamma(x), x rational and large (gamma_fmpq_saddle.c) */
int _arb_hypgeom_gamma_star_fmpq_p3(arb_t res, const fmpq_t x, slong prec);
int _arb_hypgeom_gamma_star_fmpq_p1(arb_t res, const fmpq_t x, slong prec);
int _arb_hypgeom_gamma_fmpq_saddle(arb_t res, const fmpq_t x, slong prec, int method, double xmin);
/* digamma(x) for large rational x by (P3) jets; returns 0 if x is too small */
int _arb_hypgeom_digamma_fmpq_saddle(arb_t res, const fmpq_t x, slong prec);
int _arb_hypgeom_digamma_fmpq_saddle_use(const fmpq_t x, slong prec);
/* whether arb_hypgeom_gamma_fmpq uses the saddle-point series (late: after
   the reductions for small denominators) */
int _arb_hypgeom_gamma_fmpq_use_saddle(const fmpq_t x, slong prec, int late);
/* (x - 1/2) log x - x + log(2 pi)/2 for rational x > 0 */
void _arb_hypgeom_gamma_fmpq_stirling_main(arb_t res, const fmpq_t x, slong prec);
/* log Gamma(x) by the Stirling series for a ball x > 0 (no exact-case checks) */
void _arb_hypgeom_bsgs_mul_fixed(arb_ptr res, const fmpz * A, slong lenA, arb_srcptr B, slong lenB, slong len, slong prec);
void _arb_hypgeom_bsgs_prod_tree(arb_t res, arb_srcptr v, slong a, slong b, slong prec);
void _arb_hypgeom_bsgs_values(arb_ptr V, fmpz * vals, slong g, const arb_t a, slong w, slong wp);
void _arb_hypgeom_gamma_bsgs_mid(arb_t res, const arf_t z, slong prec);
void _arb_hypgeom_gamma_bsgs_nodes(fmpz * vd, fmpz * va, int type, const fmpz_t t0, const fmpz_t N, slong g);
slong _arb_hypgeom_gamma_bsgs_wp(int type, double y, const fmpz_t N, slong g, slong w, slong prec);
void _arb_hypgeom_gamma_bsgs_params(slong * Nl, slong * g1, slong * w1, slong * g2, slong * w2, slong wp);
int _arb_hypgeom_gamma_bsgs(arb_t res, const arb_t x, int kind, slong prec);
/* crossover of the BSGS gamma function with the Stirling series */
#define ARB_HYPGEOM_GAMMA_BSGS_PREC 250000
slong _arb_hypgeom_gamma_exact_frac_bits(const arf_t x, slong prec);
int _arb_hypgeom_gamma_bsgs_dispatch(arb_t res, const arb_t x, int kind, slong prec);
slong _arb_hypgeom_gamma_star_p3_choose(double * rbest, double * Vbest, double s, slong bits);
void _arb_hypgeom_gamma_star_p3_bound(mag_t res, const arb_t x, slong K, double rd, double Vd);
/* the bound of the saddle-point series of Gamma*(s~), in doubles (its log)
   and rigorously for s in the ball x, for all s~ = s + i t + eps with
   |t| <= tau, |eps| <= rho (gamma_fmpq_saddle.c) */
double _arb_hypgeom_gamma_star_p3_log_bound_d(double s, double tau, double rho, double K, double r, double V);
void _arb_hypgeom_gamma_star_p3_bound_tau(mag_t res, const arb_t x, double taud, double rhod,
    slong K, double rd, double Vd);
int _arb_hypgeom_gamma_star_p3_bgs(arb_t res, const arf_t s, slong prec);
int _arb_hypgeom_gamma_saddle_bgs(arb_t res, const arb_t x, int kind, slong prec);
int _arb_hypgeom_gamma_saddle_bgs_dispatch(arb_t res, const arb_t x, int kind, slong prec);
void _arb_hypgeom_lgamma_stirling(arb_t y, const arb_t x, slong prec);
int _arb_hypgeom_lgamma_fast(arb_t res, const arb_t x, slong prec);

/* Stirling series for derivatives and jets of log Gamma */
extern double GAMMA_STIRLING_BETA;
void _arb_hypgeom_gamma_stirling_term_bounds_j(slong * bound, const mag_t zinv, slong N, slong j);
void _arb_hypgeom_gamma_stirling_coeff_j(fmpz_t num, fmpz_t den, const fmpq_t b, slong n, slong j);
void _arb_hypgeom_gamma_stirling_sum_improved_j(arb_t s, const arb_t z, slong j, slong N, slong K, slong prec);
void _arb_hypgeom_gamma_stirling_sum_horner_j(arb_t s, const arb_t z, slong j, slong N, slong prec);
void _arb_hypgeom_gamma_stirling_sum_j(arb_t s, const arb_t z, slong j, slong N, slong prec);
void _arb_hypgeom_gamma_stirling_jet_inner(arb_ptr res, const arb_t z, slong j0, slong len, slong N, slong prec);
void _arb_hypgeom_gamma_stirling_choose_param_jet(int * reflect, slong * r, slong * n, const arb_t x, int use_reflect, slong j0, slong len, slong prec);
void _arb_hypgeom_digamma_gauss(arb_t res, ulong p, ulong q, slong prec);
int _arb_hypgeom_digamma_fmpq_gauss(arb_t res, const fmpq_t x, slong prec);
extern slong _arb_hypgeom_lgamma_jet_cutoff_override;
int _arb_hypgeom_lgamma_jet_use(slong len, slong prec);
/* [eps^j] log Gamma(x + eps), j >= j0 >= 1, in closed form at integers and
   half-integers (all j) and quarter integers (j <= 3); 0 if not applicable */
int _arb_hypgeom_lgamma_jet_closed(arb_ptr res, const arb_t x, slong j0, slong len, slong prec);
/* Gamma(a + eps) from gamma(a + eps, Z) + Gamma(a + eps, Z) (gamma_upper_fmpq_jet.c),
   and [eps^j] log Gamma(a + eps), j0 <= j < j0 + len, from it (polygamma_fmpq.c),
   where that costs less than the other methods (at very high precision) */
void _arb_hypgeom_gamma_fmpq_jet_incomplete(arb_ptr res, const fmpq_t a, slong len, slong prec);
int _arb_hypgeom_lgamma_fmpq_jet_use_incomplete(const fmpq_t a, slong jtop, slong prec);
void _arb_hypgeom_lgamma_fmpq_jet_incomplete(arb_ptr res, const fmpq_t a, slong j0, slong len, slong prec);
void _arb_hypgeom_factorial_series_fmpq(arb_ptr res, const fmpz_t Aa, const fmpz_t Az, const fmpz_t b, slong len, slong prec);
void _arb_hypgeom_psi_diff_fmpq_jet(arb_ptr res, const fmpq_t x, slong len, slong prec);
void _arb_hypgeom_power_sums_fmpq(arb_ptr res, const fmpz_t a, const fmpz_t b, ulong r, slong len, slong prec);
void _arb_hypgeom_digamma_fmpq_factorial(arb_t res, const fmpq_t x, slong prec);
int _arb_hypgeom_factorial_series_fmpq_use(const fmpq_t x, slong jmax, slong prec);
int _arb_hypgeom_factorial_series_fmpq_use_jet(const fmpq_t x, slong j0, slong len, slong prec);
/* inexact input: midpoint and propagated error (gamma_ball.c) */
int _arb_hypgeom_gamma_ball(arb_t res, const arb_t x, int kind, slong prec);
int _arb_hypgeom_polygamma_ball(arb_t res, ulong n, const arb_t x, slong prec);
int _arb_hypgeom_lgamma_jet_ball(arb_ptr res, const arb_t x, slong j0, slong len, slong prec);
slong _arb_hypgeom_rising_rs_loss(double a, double b, ulong n, slong m);
void _arb_hypgeom_log_rising_ui_jet(arb_ptr res, const arb_t x, ulong r, slong j0, slong len, slong prec);

/* C = A B for the integer matrices of binary splitting: by fft_small where
   both have at least ARB_HYPGEOM_BSPLIT_FFT_BITS bits (about where it
   wins over the classical product for the small matrices of three-term
   recurrences; also the threshold of the packed products of jets), else
   classically, skipping zero entries if sparse (bsplit_rec.c); C not
   aliased with A or B */
#define ARB_HYPGEOM_BSPLIT_FFT_BITS 12000
void _arb_hypgeom_bsplit_mat_mul(fmpz_mat_t C, const fmpz_mat_t A, const fmpz_mat_t B, int sparse);

/* Binary splitting for the sums of recurrences with integer or Gaussian
   integer coefficients (bsplit_rec.c): a step k maps the state X (d
   entries) and the sum S to (A_k X, q_k S + c_k X) / q_k, from
   leaf(Tr, Ti, qr, qi, k, ctx), which sets the (d + 1) x d matrix
   T_k = [A_k; c_k] = Tr + i Ti (Ti = NULL unless complex; the matrices
   zeroed on entry) and q_k = qr + i qi (qi = NULL unless qcomplex).  The
   exact products of chunks of at least chunk_min steps and about
   chunk_frac xprec + 64 bits are applied to the state at xprec =
   state_prec(l, prec, pctx) for the chunk from l (prec if NULL), the sum
   at prec; with threads, the products below par_bits bits are forked
   (none if 0).  sparse: the classical products skip zero entries.  From
   (X, S) to the state and the sum after N steps. */
typedef void (* _arb_hypgeom_bsplit_leaf_func)(fmpz_mat_t Tr, fmpz_mat_t Ti,
    fmpz_t qr, fmpz_t qi, slong k, const void * ctx);

/* For jets (the _jet_eval functions): the entries are series in e mod
   e^m, and leaf_jet(c, qr, qi, k, ctx) sets T_k, the coefficient of e^u
   of entry (i, j) at _ARB_HYPGEOM_BSPLIT_JET_ENTRY(c, d, m, s, u, i, j)
   (zeroed on entry; s = 1 for integer entries, s = 2 for Gaussian
   entries, stored as fmpzi), and q_k (not a series; qi NULL unless
   qcomplex, which requires complex). */
#define _ARB_HYPGEOM_BSPLIT_JET_ENTRY(c, d, m, s, u, i, j) \
    ((c) + (s) * (((i) * (d) + (j)) * (m) + (u)))

typedef void (* _arb_hypgeom_bsplit_jet_leaf_func)(fmpz * c, fmpz_t qr, fmpz_t qi, slong k, const void * ctx);

typedef struct
{
    slong d;
    int complex;
    int qcomplex;
    int sparse;
    slong chunk_min;
    double chunk_frac;
    slong par_bits;
    _arb_hypgeom_bsplit_leaf_func leaf;
    const void * ctx;
    slong (* state_prec)(slong l, slong prec, const void * pctx);
    const void * pctx;
    slong m;                                   /* jets: the length */
    _arb_hypgeom_bsplit_jet_leaf_func leaf_jet;
}
_arb_hypgeom_bsplit_rec_struct;

void _arb_hypgeom_bsplit_rec_eval(arb_ptr X, arb_t S, const _arb_hypgeom_bsplit_rec_struct * rec,
    slong N, slong prec);
void _arb_hypgeom_bsplit_rec_eval_acb(acb_ptr X, acb_t S, const _arb_hypgeom_bsplit_rec_struct * rec,
    slong N, slong prec);
/* the same for jets: X[i m + k] the coefficient of e^k of the state i, S
   a series of length m (real entries for the arb version) */
void _arb_hypgeom_bsplit_rec_jet_eval(arb_ptr X, arb_ptr S, const _arb_hypgeom_bsplit_rec_struct * rec,
    slong N, slong prec);
void _arb_hypgeom_bsplit_rec_jet_eval_acb(acb_ptr X, acb_ptr S, const _arb_hypgeom_bsplit_rec_struct * rec,
    slong N, slong prec);

/* f(w) = log(1 + w) - w + w^2/2 without cancellation for small |w|, in
   doubles and in balls (gamma_fmpq_saddle.c; also the saddle-point series
   of Gamma for Gaussian rationals) */
double _arb_hypgeom_log1p_m2_d(double w);
void _arb_hypgeom_log1p_m2(arb_t res, const arb_t w, slong prec);

/* shared by the jet kernels of Gamma(a + eps, z) (gamma_upper_fmpq_jet.c):
   the product of series tuned for binary splitting trees, z^(a + eps)
   (logz = log(z) or NULL) and the first len coefficients of f */
void _arb_hypgeom_poly_mullow_bsplit(arb_poly_t res, const arb_poly_t A, const arb_poly_t B, slong len, slong prec);
void _arb_hypgeom_pow_fmpq_jet(arb_ptr res, const arb_t z, const arb_t logz, const fmpq_t a, slong len, slong prec);
void _arb_hypgeom_poly_get_vec(arb_ptr res, const arb_poly_t f, slong len);

/* Gamma(s + e, z) or gamma(s + e, z) (upper = 0), regularized as in
   arb_hypgeom_gamma_upper_fmpq_jet, for a non-dyadic rational s by the
   series with the rational parameter or the real bit-burst kernels;
   returns 0 (res unset) where neither applies (gamma_upper_rational.c) */
/* arb_hypgeom_1f1_integration, _u_integration, _2f1_integration; with
   real_only, without the integrals for complex parameters where the real
   engine declines (_acb_hypgeom_euler_integrate tries those next) */
void _arb_hypgeom_1f1_integration(arb_t res, const arb_t a, const arb_t b, const arb_t z, int regularized, slong prec, int real_only);
void _arb_hypgeom_u_integration_real(arb_t res, const arb_t a, const arb_t b, const arb_t z, slong prec, int real_only);
void _arb_hypgeom_2f1_integration_real(arb_t res, const arb_t a, const arb_t b, const arb_t c, const arb_t z, int regularized, slong prec, int real_only);

/* The Lagrange extension on the progression 0, 1, ... (lagrange_ext.c):
   from f(0..n) of a polynomial of degree <= n, Den f(n + 1 + k), k < m */
typedef struct
{
    slong n, m, lenK;
    fmpz * K;
    fmpz * Ksum;    /* prefix sums of K */
    fmpz * Num;
    fmpz * binom;   /* binom(n, i) (-1)^(n-i) */
    fmpz_t Den;
}
_arb_hypgeom_lagrange_ext_struct;

void _arb_hypgeom_lagrange_ext_init(_arb_hypgeom_lagrange_ext_struct * S, slong n, slong m);
void _arb_hypgeom_lagrange_ext_clear(_arb_hypgeom_lagrange_ext_struct * S);
/* out[k] = Den f(n+1+k) from the samples f(0..n) */
void _arb_hypgeom_lagrange_ext_apply(arb_ptr out, arb_srcptr f,
    const _arb_hypgeom_lagrange_ext_struct * S, slong prec);
/* the same from the weighted samples binom_i f(i) in fixed point, G_i 2^e,
   with a common error u; out[k stride] */
void _arb_hypgeom_lagrange_ext_fixed(arb_ptr out, slong stride, const fmpz * G, slong e, const mag_t u,
    const _arb_hypgeom_lagrange_ext_struct * S, slong prec);
/* X_i = (M_i + err) 2^e, |err| 2^e <= u; returns e */
slong _arb_hypgeom_vec_to_fixed(fmpz * M, mag_t u, arb_srcptr X, slong len, slong prec);

/* Gamma(s, z) (upper) or gamma(s, z) for rational 0 < s <= 256 and exact
   z > 0 up to min(0.6 prec, 8 sqrt(prec)) by the series with the
   rational parameter, where _use says it applies (gamma_upper_rational.c;
   regularized: P or Q directly) */
int _arb_hypgeom_gamma_rational_series_use(const fmpq_t s, const arb_t z, slong prec);
void _arb_hypgeom_gamma_rational_series(arb_t res, const fmpq_t s, const arb_t z, int upper, int regularized, slong prec);

void _arb_gamma_upper_fmpq_step_bsplit_p(arb_t Gz1, const fmpq_t a, const arb_t z0, const arb_t z1, const arb_t Gz0, const arb_t P, const mag_t abs_tol, slong prec);

/* erf and erfc without the route through the incomplete gamma function
   (which uses them as kernels for Gamma(1/2, z)) */
void _arb_hypgeom_erf_kernel(arb_t res, const arb_t z, slong prec);
void _arb_hypgeom_erfc_kernel(arb_t res, const arb_t z, slong prec);

int _arb_hypgeom_gamma_incomplete_fmpq_fast(arb_ptr res, const fmpq_t s, const arb_t z,
    slong s_len, slong z_len, int regularized, int upper, slong prec);

#endif
