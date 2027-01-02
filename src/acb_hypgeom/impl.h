/*
    Copyright (C) 2025 Albin Ahlbäck

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifndef ACB_HYPGEOM_IMPL_H
#define ACB_HYPGEOM_IMPL_H

#include "acb_types.h"
#include "acb_hypgeom.h"
#include "fmpz_types.h"

/* |x| in doubles from the midpoints (for estimates; needs math.h and
   arf.h, x an identifier) */
#define ACB_HYPGEOM_ABS_D(x) \
    hypot(arf_get_d(arb_midref(acb_realref(x)), ARF_RND_NEAR), \
          arf_get_d(arb_midref(acb_imagref(x)), ARF_RND_NEAR))

int _mag_gt_norm_ui(const mag_t a, const mag_t b, const mag_t c, ulong n);
/* max(0, e) with |x| < 2^e, WORD_MAX / 4 if not finite or huge
   (gamma_incomplete_endpoint.c) */
slong _acb_hypgeom_abs_exp(const acb_t x);

void acb_hypgeom_gamma_stirling_choose_param(int * reflect, slong * r, slong * n, const acb_t z, int use_reflect, int digamma, slong prec);
void acb_hypgeom_gamma_stirling_inner(acb_t s, const acb_t z, slong N, slong prec);
slong acb_hypgeom_pfq_choose_n_max(acb_srcptr a, slong p, acb_srcptr b, slong q, const acb_t z, slong prec, slong n_max);
slong _acb_hypgeom_pfq_choose_n_bound(mag_t C, int * have_bound, acb_srcptr a, slong p, acb_srcptr b, slong q, const acb_t z, slong prec, slong n_max);
void _acb_hypgeom_pfq_direct_max(acb_t res, acb_srcptr a, slong p, acb_srcptr b, slong q, const acb_t z, slong prec, slong n_max);
int acb_hypgeom_u_asymp_determine_region(const mag_t r, const mag_t zlo, const acb_t z);
void acb_hypgeom_mag_chi(mag_t chi, ulong n);
void _acb_hypgeom_legendre_q_single(acb_t res, const acb_t n, const acb_t m, const acb_t z, slong prec);
void _acb_hypgeom_legendre_q_double(acb_t res, const acb_t n, const acb_t m, const acb_t z, slong prec);

/* Stirling series for derivatives and jets of log Gamma */
void _acb_hypgeom_gamma_stirling_sum_improved_j(acb_t s, const acb_t z, slong j, slong N, slong K, slong prec);
void _acb_hypgeom_gamma_stirling_sum_horner_j(acb_t s, const acb_t z, slong j, slong N, slong prec);
void _acb_hypgeom_gamma_stirling_sum_j(acb_t s, const acb_t z, slong j, slong N, slong prec);
void _acb_hypgeom_gamma_stirling_jet_inner(acb_ptr res, const acb_t z, slong j0, slong len, slong N, slong prec);
void _acb_hypgeom_gamma_stirling_choose_param_jet(int * reflect, slong * r, slong * n, const acb_t z, int use_reflect, slong j0, slong len, slong prec);
void _acb_hypgeom_log_rising_ui_jet(acb_ptr res, const acb_t x, ulong r, slong j0, slong len, slong prec);
int _acb_hypgeom_lgamma_jet_use(slong len, slong prec);
void _acb_hypgeom_lgamma_jet_stirling(acb_ptr res, const acb_t x, slong j0, slong len, slong prec);

/* the zero of psi on (0, inf) */
#define ACB_HYPGEOM_PSI_ZERO_STR "1.4616321449683623412626595423257213284681962040064463512959884085987864403538018102430749927337255927"

/* inexact input: midpoint and propagated error (gamma_ball.c) */
int _acb_hypgeom_gamma_ball(acb_t res, const acb_t x, int kind, slong prec);
int _acb_hypgeom_polygamma_ball(acb_t res, ulong n, const acb_t x, slong prec);
int _acb_hypgeom_lgamma_jet_ball(acb_ptr res, const acb_t x, slong j0, slong len, slong prec);

/* upper bound for sup |psi^(m)| over a ball (psi_bound.c) */
void _acb_hypgeom_psi_bound(mag_t res, const acb_t z, ulong m);
slong _acb_hypgeom_zero_extra_prec(const acb_t z, const arb_t c, slong prec);
int _acb_hypgeom_ball_is_narrow(const acb_t x, slong prec);

/* below this precision, narrow balls are passed to the Stirling series
   (ball arithmetic is accurate enough there, and cheaper) */
#define ACB_HYPGEOM_GAMMA_BALL_NARROW_PREC 512
int _arb_hypgeom_ball_is_narrow(const arb_t x, slong prec);
void _acb_hypgeom_psi_diff_bound(mag_t res, const acb_t z, ulong n);
void _acb_hypgeom_lgamma_diff_bound(mag_t up, mag_t dn, mag_t im, const acb_t z);

/* baby-step giant-step gamma function (gamma_bsgs.c) */
void _acb_hypgeom_gamma_bsgs_mid(acb_t res, const acb_t z, slong prec);
int _acb_hypgeom_gamma_bsgs(acb_t res, const acb_t x, int kind, slong prec);
int _acb_hypgeom_gamma_bsgs_dispatch(acb_t res, const acb_t x, int kind, slong prec);

/* baby-step giant-step rising factorials (rising_ui_bsgs.c) */
void _acb_hypgeom_bsgs_mul_fixed(acb_ptr res, const fmpzi_struct * A, slong lenA, acb_srcptr B, slong lenB, slong len, slong prec);
void _acb_hypgeom_bsgs_prod_tree(acb_ptr res, acb_srcptr V, slong a, slong b, slong len, slong prec);
void _acb_hypgeom_bsgs_values(acb_ptr V, fmpzi_struct * vals, slong g, const acb_t a, slong w, slong wp);

void acb_poly_reciprocal_majorant(arb_poly_t res, const acb_poly_t poly, slong prec);

/* Functions selected by an integer, for the Bessel integration code */
#define ACB_HYPGEOM_KIND_BESSEL_J 0
#define ACB_HYPGEOM_KIND_BESSEL_Y 1
#define ACB_HYPGEOM_KIND_BESSEL_JY 2
#define ACB_HYPGEOM_KIND_HANKEL_1 3
#define ACB_HYPGEOM_KIND_HANKEL_2 4
#define ACB_HYPGEOM_KIND_BESSEL_I 5
#define ACB_HYPGEOM_KIND_BESSEL_K 6

/* Series and asymptotic expansions, optionally scaled */
int _acb_hypgeom_bessel_asymp_converges(const acb_t nu, const acb_t z, slong prec);
double _acb_hypgeom_bessel_debye_re(double nr, double ni, double wr, double wi);
double _acb_hypgeom_bessel_debye_eta_re(double nr, double ni, double zr, double zi);

/* Re log Gamma(x + iy) to a few digits, for cost and cancellation
   estimates (with regularize set, away from the poles) */
double _acb_hypgeom_d_lgamma_re(double x, double y, int regularize);

/* Estimates in double precision for the choice of algorithm in the
   hypergeometric functions 1F1, U and 2F1 (estimates.c): logarithms of sizes,
   numbers of terms, costs in microseconds. */
typedef struct
{
    double re;
    double im;
}
_acb_hypgeom_cd;

_acb_hypgeom_cd _acb_hypgeom_cd_mul(_acb_hypgeom_cd x, _acb_hypgeom_cd y);
_acb_hypgeom_cd _acb_hypgeom_cd_div(_acb_hypgeom_cd x, _acb_hypgeom_cd y);
_acb_hypgeom_cd _acb_hypgeom_cd_sqrt(_acb_hypgeom_cd x);
_acb_hypgeom_cd _acb_hypgeom_cd_log(_acb_hypgeom_cd x);
double _acb_hypgeom_est_lgamma_re(_acb_hypgeom_cd x);
double _acb_hypgeom_est_lrise(_acb_hypgeom_cd a, double k);
double _acb_hypgeom_est_1f1_peak(double * kpk, _acb_hypgeom_cd a, _acb_hypgeom_cd b, _acb_hypgeom_cd z);
double _acb_hypgeom_est_1f1_terms(_acb_hypgeom_cd a, _acb_hypgeom_cd b, _acb_hypgeom_cd z, double kpk, double target);
void _acb_hypgeom_est_1f1_logabs(double * first, double * second, _acb_hypgeom_cd a, _acb_hypgeom_cd b, _acb_hypgeom_cd z, double cap);
int _acb_hypgeom_est_u_asymp(double * n, double * more, double * cancel, _acb_hypgeom_cd a, _acb_hypgeom_cd b, _acb_hypgeom_cd z, double need, int real);
void _acb_hypgeom_est_u_logabs(double * first, double * second, _acb_hypgeom_cd a, _acb_hypgeom_cd b, _acb_hypgeom_cd z, double cap);
double _acb_hypgeom_est_2f1_peak(double * kpk, _acb_hypgeom_cd a, _acb_hypgeom_cd b, _acb_hypgeom_cd c, double lz);
double _acb_hypgeom_est_2f1_terms(_acb_hypgeom_cd a, _acb_hypgeom_cd b, _acb_hypgeom_cd c, double lz, double kpk, double target);
double _acb_hypgeom_est_2f1_terms_max(_acb_hypgeom_cd a, _acb_hypgeom_cd b, _acb_hypgeom_cd c, double lz, double kpk, double target, double kmax);
void _acb_hypgeom_est_2f1_logabs(double * first, double * second, _acb_hypgeom_cd a, _acb_hypgeom_cd b, _acb_hypgeom_cd c, _acb_hypgeom_cd z, double cap);
/* (the connection formulas of 2F1 at 1/z, 1/(1-z), 1-z and 1-1/z for
   which = 2, ..., 5: the parameters a, b, c of the two series in w,
   log |w|, the logarithms of their factors and of their largest terms
   (at the index kpk), and of the largest term of the formula) */
typedef struct
{
    _acb_hypgeom_cd a[2];
    _acb_hypgeom_cd b[2];
    _acb_hypgeom_cd c[2];
    double lw;
    double pref[2];
    double pk[2];
    double kpk[2];
    double Lam;
    int limit;
}
_acb_hypgeom_est_2f1_conn_struct;

int _acb_hypgeom_est_2f1_conn(_acb_hypgeom_est_2f1_conn_struct * E, int which, _acb_hypgeom_cd a, _acb_hypgeom_cd b, _acb_hypgeom_cd c, _acb_hypgeom_cd z);
double _acb_hypgeom_est_2f1_conn_terms(double * tper, const _acb_hypgeom_est_2f1_conn_struct * E, double level, double kmax);
slong _acb_hypgeom_est_input_accuracy(const acb_t x);
double _acb_hypgeom_est_series_term_cost(double wp, double bits, int real);
double _acb_hypgeom_est_integration_cost(double prec, int real);
/* the cost of the quadrature of the steepest-descent engine per descent
   path, in microseconds, with the nodes at hand (sd_integrate.c) */
double _acb_hypgeom_sd_quad_path_cost(double bits);
int _acb_hypgeom_est_2u_oscillatory(_acb_hypgeom_cd a, _acb_hypgeom_cd b, _acb_hypgeom_cd z);
/* (the same for the two integrals behind 2F1 for Re(z) < 0, with a, b > c) */
int _acb_hypgeom_est_2f1_left_oscillatory(_acb_hypgeom_cd a, _acb_hypgeom_cd b, _acb_hypgeom_cd c,
    _acb_hypgeom_cd z);

/* Enclosures for inexact input from the value v at the midpoints of
   args, for a function that is analytic on the polydisc with radii R_i
   around the midpoints (R_i is ignored for exact arguments) and bounded
   by M there.  If f is given (it evaluates the function at exact
   arguments), the first derivatives are bounded by divided differences
   at a precision of the bits by which M 2^shrink exceeds |v| (at most
   max_prec); shrink is the number of bits by which the R_i are known
   to be smaller than the scales of the function.  Returns 0 if no
   enclosure is obtained (the boxes are too large for the polydisc, M
   is infinite, or v contains zero), 2 if the enclosure is close to the
   range of the function, and 1 if it is valid but M was too crude for
   that; *need_prec is then set to the accuracy of v with which the
   divided differences could be used, if that is the reason. */
int _acb_hypgeom_inexact_enclosure(acb_t res, slong * need_prec, const acb_t v, acb_srcptr args, slong n, const double * R, const mag_t M, slong shrink, void (*f)(acb_t, acb_srcptr, slong, void *), void * ctx, int real, slong max_prec);
void _acb_hypgeom_inexact_polydisc(acb_ptr balls, acb_srcptr args, slong n, const double * R);

/* The driver: f on inexact input from the value at the midpoints and
   a bound majorant(M, balls, stage, ctx) for |f| on the polydisc
   (stage 0: close to |f| and cheap; 1, ..., ncrude: cheap; -1: close to
   |f| and expensive, at exp_ratio times the cost of a value of f);
   cancel is an estimate of the bits that the series for f lose to
   cancellation (for the costs of values at low precision).  With lazy
   set, no more than twice the cost of the value is spent on an
   enclosure that is close to the range of f.  Returns 0, 1 or 2 as
   above. */
#define ACB_HYPGEOM_INEXACT_MAX_ARGS 4
int _acb_hypgeom_inexact(acb_t res, acb_srcptr args, slong n, const double * R,
    void (*f)(acb_t, acb_srcptr, slong, void *),
    void (*majorant)(mag_t, acb_srcptr, int, void *), int ncrude,
    void * ctx, int real, slong prec, slong goal, double cancel, double exp_ratio, int lazy,
    int stage0_cheap);

/* A bound for |pFq(a, b, z)| (p <= q + 1 <= 3, with the factor 1 / k!
   in the terms) on balls from bounds for the absolute values of the
   terms, in double and mag arithmetic; infinite if the series does
   not converge on the balls or needs more than max_terms terms, or
   once the sum exceeds limit (if this is not NULL: a bound of no use
   to the caller, which has a smaller one).  Returns the number of
   terms which were added. */
slong _acb_hypgeom_inexact_terms_bound(mag_t M, acb_srcptr a, slong p, acb_srcptr b, slong q,
    const acb_t z, slong max_terms, const mag_t limit);

/* Whether x is inexact and less accurate than the precision by more
   than 16 bits (more precision does not improve the result then) */
int _acb_hypgeom_inexact_is_coarse(const acb_t x, slong prec);

/* A function f of the inexact argument z (the other arguments are
   exact, in ctx) which is analytic on the box z, from its Taylor
   expansion at the midpoint m:
       f(m + d) = sum_{j < J} c_j d^j + R_J,   |R_J| <= sup |c_J| |d|^J,
   with c_j = f^(j) / j! and the supremum over the box.
   coeff(res, j, x, prec, crude, ctx) sets res to c_j at x: with
   crude = 0, x is the midpoint and the value should be accurate to
   about prec bits; with crude = 1, x is the box (or the midpoint) and
   any enclosure will do, such as the terms summed in ball arithmetic,
   which is too large by their cancellation.  If recur is given,
   recur(res, c_j, c_{j+1}, j, m, prec, ctx) sets res to c_{j+2} at m
   (from the differential equation of f); the coefficients from the
   second on are then computed with it in ball arithmetic, and by coeff
   only where it loses its accuracy.  The order J <= max_order is the
   first for which the remainder with the crude bound is below the
   accuracy goal (or an eighth of the first-order term); *order is set
   to it.  The cost is that of the values c_0 and c_1 at the midpoint
   (at most max_values values with those which replace the
   recurrence), and of J crude values at 64 bits; if the crude values
   show that no order will do, nothing else is computed.  Returns 0 if
   there is no result (no such order, a value which is not finite, or
   f(m) containing zero), and 1 otherwise. */
int _acb_hypgeom_inexact_taylor(acb_t res, slong * order, const acb_t z,
    void (*coeff)(acb_t, slong, const acb_t, slong, int, void *),
    void (*recur)(acb_t, const acb_t, const acb_t, slong, const acb_t, slong, void *),
    void * ctx, int real, slong prec, slong goal, slong max_order, slong max_values);

/* 1F1 by the series or the asymptotic expansion, chosen from the size of z
   only (accurate for parameters of moderate size); U and 2F1 likewise by
   the methods chosen from the location of z (the algorithms of
   acb_hypgeom_u and acb_hypgeom_2f1 without the cost model and the
   integrals; also called by the profile program p-catalog) */
void _acb_hypgeom_m_nointegration(acb_t res, const acb_t a, const acb_t b, const acb_t z, int regularized, slong prec);
void _acb_hypgeom_u_nointegration(acb_t res, const acb_t a, const acb_t b, const acb_t z, slong prec);
void _acb_hypgeom_2f1_nointegration(acb_t res, const acb_t a, const acb_t b, const acb_t c, const acb_t z, int flags, slong prec);
void _acb_hypgeom_bessel_i_nointegration(acb_t res, const acb_t nu, const acb_t z, int scaled, slong prec);
void _acb_hypgeom_bessel_k_nointegration(acb_t res, const acb_t nu, const acb_t z, int scaled, slong prec);

/* Numerical integration along steepest-descent contours (see sd.h):
   the Bessel function of the given kind (with ACB_HYPGEOM_KIND_BESSEL_JY,
   J and Y in res and res2; otherwise res2 is unused), I and K optionally
   scaled by exp(-+z), and the upper or lower incomplete gamma function.
   The result encloses the function on the input balls.  These return 0
   (leaving res undefined) if the parameters are unsupported or no
   contour is found. */
int _acb_hypgeom_bessel_integration(acb_t res, acb_t res2, int kind, const acb_t nu, const acb_t z, int scaled, slong prec);
int _acb_hypgeom_bessel_integration_contour(acb_t res, acb_t res2, int kind, const acb_t nu, const acb_t z, int scaled, slong prec);
/* flags of _acb_hypgeom_bessel_integration_flags and of the internal
   dispatcher _acb_hypgeom_bessel_flags: the integration fails rather
   than fall back to the quadrature (whose Gauss-Legendre nodes cost
   minutes at high precision: the start values of the bit-burst
   algorithm, the Hankel functions at high precision, the probe near a
   turning point) */
#define ACB_HYPGEOM_BESSEL_NOQUAD 1

/* The route of the Bessel dispatcher, for tests: while a record is set
   by _acb_hypgeom_bessel_trace_set (per thread; NULL to stop), each method attempt of
   the dispatcher is noted in it (a letter, the working precision and
   the depth of nesting: 1 for the outermost evaluation).  The letters:
   n the implementation without integration (series or expansion by
   its own choice), s the series, a the asymptotic expansion, x extreme
   arguments, i the integration, q the integration without the
   quadrature, b the bit-burst algorithm, d the band algorithm near the
   turning point, o the limit formula at integer order, r the
   recurrence at integer order, m the corners (monotone), p the midpoint
   with the Taylor bound, e the midpoint with the bound from the
   differential equation, c the midpoint with the Cauchy bound. */
#define ACB_HYPGEOM_BESSEL_TRACE_LEN 64
typedef struct
{
    slong n;            /* number of attempts (may exceed the length) */
    int depth;          /* current depth of nesting */
    char route[ACB_HYPGEOM_BESSEL_TRACE_LEN + 1];
    slong wp[ACB_HYPGEOM_BESSEL_TRACE_LEN];
    int level[ACB_HYPGEOM_BESSEL_TRACE_LEN];
}
acb_hypgeom_bessel_trace_struct;

/* (a function: a DLL cannot export thread-local data) */
void _acb_hypgeom_bessel_trace_set(acb_hypgeom_bessel_trace_struct * T);
int _acb_hypgeom_bessel_integration_flags(acb_t res, acb_t res2, int kind, const acb_t nu, const acb_t z, int scaled, slong prec, int flags);
void _acb_hypgeom_bessel_flags(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong prec, int flags);
int _acb_hypgeom_bessel_jy_band(acb_t res, int kind, const acb_t nu, const acb_t z, slong prec);
int _acb_hypgeom_gamma_incomplete_integration(acb_t res, const acb_t s, const acb_t z, int upper, slong prec);

/* acb_hypgeom_pfq_direct (n = -1) with the balls a, b of the rational
   parameters aq, bq, by the sums with rational parameters (pfq_direct.c) */
void _acb_hypgeom_pfq_direct_fmpq(acb_t res, acb_srcptr a, const fmpq * aq, slong p,
    acb_srcptr b, const fmpq * bq, slong q, const acb_t z, slong prec);

/* acb_hypgeom_u_asymp with a = b the ball of the rational aq, and
   acb_hypgeom_gamma_upper_asymp with s the ball of the rational sq, by
   the sums with the rational parameter (u_asymp.c, gamma_upper.c) */
void _acb_hypgeom_u_asymp_fmpq(acb_t res, const acb_t a, const fmpq_t aq,
    const acb_t z, slong n, slong prec);
void _acb_hypgeom_gamma_upper_asymp_fmpq(acb_t res, const acb_t s, const fmpq_t sq,
    const acb_t z, int regularized, slong prec);

/* the ball s of a context with an exact q to prec + 64 bits at least */
void _acb_hypgeom_gamma_ctx_prepare(acb_hypgeom_gamma_ctx_struct * ctx, slong prec);

/* Gamma(s) and 1 / Gamma(s), from the context ctx (or NULL) where s is its
   parameter (the pointer ctx->s), else computed (gamma_ctx.c) */
void _acb_hypgeom_gamma_of_s(acb_t res, const acb_t s, slong prec, acb_hypgeom_gamma_ctx_struct * ctx);
void _acb_hypgeom_rgamma_of_s(acb_t res, const acb_t s, slong prec, acb_hypgeom_gamma_ctx_struct * ctx);
acb_hypgeom_gamma_ctx_struct * _acb_hypgeom_gamma_ctx_mid(acb_hypgeom_gamma_ctx_struct * ctx);
/* Gamma(s, z) by the series 1F1(s, s+1, -z) (form_b = 0) or e^(-z)
   1F1(1, s+1, z), with Gamma(s) from the context (gamma_upper.c) */
void _acb_hypgeom_gamma_upper_1f1_ctx(acb_t res, const acb_t s, const acb_t z, int form_b,
    int regularized, slong prec, acb_hypgeom_gamma_ctx_struct * ctx);

/* the same with Gamma(s) from the context (or NULL) */
int _acb_hypgeom_gamma_incomplete_integration_ctx(acb_t res, const acb_t s, const acb_t z, int upper,
    slong prec, acb_hypgeom_gamma_ctx_struct * ctx);

/* Bounds for sup |F|, sup |dF/dz| and sup |dF/dnu| (F = J, Y, I or K),
   and for sup |F| and sup |dF/ds| (F an incomplete gamma function) over
   the input balls, from the L1 norms of the integrands along the same
   contours; these return 0 on failure (the bounds set to infinity). */
int _acb_hypgeom_bessel_integration_bounds(mag_t M, mag_t Dz, mag_t Dnu, int kind, const acb_t nu, const acb_t z);

/* the Taylor coefficients in nu of the Bessel function of the given
   kind (J, Y, H1, H2, I, K) for exact nu, z by the saddle-point series in
   series arithmetic; 0 where the planned contour needs another method */
/* the factor of |t_n| in the error bound of the first n terms of the
   asymptotic series of U*(a, b, z), for balls (u_asymp.c); b = NULL for
   b = 2a exactly, b = a (the same object) for b = a exactly */
int _acb_hypgeom_u_asymp_error(mag_t err, const acb_t a, const acb_t b, const acb_t z, slong n);

int _acb_hypgeom_bessel_integration_jet(acb_ptr res, int kind, const acb_t nu, const acb_t z, slong len, slong prec);
/* (with quad set, also where some pieces are left to the quadrature,
   in series arithmetic) */
int _acb_hypgeom_bessel_integration_jet_quad(acb_ptr res, int kind, const acb_t nu, const acb_t z,
    slong len, slong prec, int quad);

/* log2 of the envelope E (the L1 norms of the integrands along the
   planned contours, times the factors) of the Bessel function of the
   given kind, an estimate (accurate to O(1) also when huge); kappa =
   log2(E / |F|) measures the cancellation.  Returns 0 if not available. */
int _acb_hypgeom_bessel_log2_envelope(arb_t res, int kind, const acb_t nu, const acb_t z);
int _acb_hypgeom_gamma_incomplete_integration_bounds(mag_t M, mag_t Ds, const acb_t s, const acb_t z, int upper);

/* whether the ball z crosses the branch cut (-inf, 0) (z an identifier) */
#define ACB_HYPGEOM_CROSSES_CUT(z) (arb_contains_zero(acb_imagref(z)) \
    && !arb_is_exact(acb_imagref(z)) && !arb_is_positive(acb_realref(z)))

/* res (and res2 unless NULL) = the union of f over the parts Im >= 0 and
   Im <= 0 (side = 1, -1) of a ball z crossing the branch cut (-inf, 0) */
int _acb_hypgeom_split_at_cut(acb_t res, acb_t res2, const acb_t nu, const acb_t z, slong prec,
    int (*f)(acb_t, acb_t, const acb_t, const acb_t, int, slong, void *), void * param);

/* The integral of exp(k + lambda t + sum_{j < m} mu_j Log(al_j + be_j t))
   along a polygon with exact vertices (exp_log_integration.c).  Returns
   0 if the integral is not computed. */
int _acb_hypgeom_exp_log_path(acb_t res, const acb_t lambda, acb_srcptr mu, acb_srcptr al,
    acb_srcptr be, const acb_t konst, const acb_t g1, int m, int end0, int end1, acb_srcptr pts,
    slong np, const acb_t c, double logtol, slong prec);

/* The same for a polygon through a saddle point (close to 0, the base of
   the frame: t = base + delta, tal = bal + be base, tk = konst + lambda
   base), with the segment through it by the saddle-point series
   (exp_log_series.c) and the rest by the quadrature; returns 0 if the
   series does not apply (or the integral is not computed).  The mode
   is for testing (1: wherever it applies, -1: never). */
int _acb_hypgeom_exp_log_series(acb_t res, const acb_t lambda, acb_srcptr mu,
    acb_srcptr bal, acb_srcptr be, const acb_t konst, const acb_t base,
    acb_srcptr tal, const acb_t tk, const acb_t g1in, int m,
    int end0, int end1, acb_srcptr pts, slong np, const acb_t c, double logtol, slong prec);
int _acb_hypgeom_exp_log_series_segment(acb_t res, acb_t Wm, acb_t Wp, const acb_t lambda,
    acb_srcptr mu, acb_srcptr bal, acb_srcptr be, const acb_t konst, const acb_t base, int m,
    const acb_t dir, double Vabs, const acb_t c, double logtol, slong prec);
double _acb_hypgeom_exp_log_series_cost(const acb_t lambda, acb_srcptr mu, acb_srcptr al,
    acb_srcptr be, int m, slong prec, int real);
double _acb_hypgeom_exp_log_series_cost_d(const acb_t lambda, acb_srcptr mu, const double * alri,
    const double * beri, acb_srcptr bev, int m, slong prec, int real);
void _acb_hypgeom_exp_log_series_set_mode(int mode);
slong _acb_hypgeom_exp_log_series_count(void);

/* The integral of exp(lambda t + sum_j mu_j Log(al_j + be_j t)) over
   [0, 1], or over the ray from 0 in the direction dir (a Gaussian
   integer) if infinite, along a path of steepest descent.  Returns 0 if
   the integral is not computed. */
int _acb_hypgeom_integrate_exp_log(acb_t res, const acb_t dir, const acb_t lambda, acb_srcptr mu,
    acb_srcptr al, acb_srcptr be, int m, int end0, int end1, int infinite, double logscale,
    slong prec);

/* The same over the polygon from 0 by way of the exact number via to 1,
   in place of the segment [0, 1]: the continuation of the integral to
   the other side of a point where a term vanishes, if that point lies
   between the segment and the polygon.  The path is planned with the
   kernel as it is and, if none is found, with the singular points
   moved away from the side of via; in the other order if tilted is
   nonzero (a singular point on the segment or close to it). */
int _acb_hypgeom_integrate_exp_log_via(acb_t res, const acb_t via, const acb_t lambda, acb_srcptr mu,
    acb_srcptr al, acb_srcptr be, int m, int end0, int end1, double logscale, int tilted,
    slong prec);

/* The Euler integrals int_0^1 e^(z t) t^a1 (1 - t)^ba1 dt,
   Gamma(a) U(a, b, z) = int_0^inf e^(-z t) t^a1 (1 + t)^ba1 dt (a1 = a - 1,
   ba1 = b - a - 1; over a ray on which the integral converges) and
   int_0^1 t^b1 (1 - t)^cb1 (1 - z t)^nega dt for complex parameters with
   Re(a1), Re(ba1), Re(b1), Re(cb1) >= 0; these return 0 if the integral
   is not computed. */
int _acb_hypgeom_1f1_integral(acb_t res, const acb_t a1, const acb_t ba1, const acb_t z, slong prec);
int _acb_hypgeom_u_integral(acb_t res, const acb_t a1, const acb_t ba1, const acb_t z, slong prec);
int _acb_hypgeom_2f1_integral(acb_t res, const acb_t b1, const acb_t cb1, const acb_t nega,
    const acb_t z, slong prec);

/* M(a, b, z) (regularized: divided by Gamma(b)) for Re(a) >= 1 from the
   loop integral around 1 (euler_integration.c); returns 0 if not
   computed */
int _acb_hypgeom_2f1_loop_integration(acb_t res, const acb_t a, const acb_t b, const acb_t c,
    const acb_t z, int regularized, slong prec);
int _acb_hypgeom_1f1_loop_integration(acb_t res, const acb_t a, const acb_t b, const acb_t z,
    int regularized, slong prec);

/* U(a, b, z) for Re(b - a) >= 1 and Re(z) > 0 from the Hankel loop
   integral, as two rays from -1 (euler_integration.c); returns 0 if not
   computed */
int _acb_hypgeom_u_loop_integration(acb_t res, const acb_t a, const acb_t b, const acb_t z,
    slong prec);

/* acb_hypgeom_{1f1,u,2f1}_integration without the real-line integral for
   real input (for callers which have tried that already) */
void _acb_hypgeom_1f1_integration_paths(acb_t res, const acb_t a, const acb_t b, const acb_t z, int regularized, slong prec);
void _acb_hypgeom_u_integration_paths(acb_t res, const acb_t a, const acb_t b, const acb_t z, slong prec);
void _acb_hypgeom_2f1_integration_paths(acb_t res, const acb_t a, const acb_t b, const acb_t c, const acb_t z, int regularized, slong prec);
/* The integral of 1F1 (flags: regularized), U or 2F1 (flags as for
   acb_hypgeom_2f1) in place of best if more accurate (bestacc its
   accuracy): on the real line for real input, along the paths if the
   input is not real or the real integral reached less than enough bits.
   c is used only for 2F1. */
/* The bits of the parameter s (acb_bits, or those of the numerator and
   denominator) up to which the bit-burst kernels of Gamma(s, z) apply:
   for real s (gamma_upper_bb_fmpq.c) and for s in Q(i) or complex z
   (gamma_upper_bb_cz.c).  The leaves of the binary splitting grow with
   the bits of s.  Measured against the routes for s as a ball (31 Dec,
   s = s_0 + 2^-e): real s = 100000.25 + 2^-e at z = s/2, 1024 to 16384
   bits, 15 to 300 times faster up to p/8 bits; s = 3.25 + 2^-e 0.11 to
   0.65 of the time; complex s = 1/2 + 10i + 2^-e, z = 700.5 + 300i of
   full length at 4096 bits: 1.04 at 120 bits, 1.7 at 250, 2.7 at 500;
   at 16384 bits 0.48 at 500 bits, 2.3 at 1000 (the cap p/32 for these;
   z = 31.4, 314.25 at 16384 bits 0.1 to 0.4 up to p/32). */
#define ACB_HYPGEOM_GAMMA_BB_SBITS(prec) FLINT_MAX(64, (prec) / 8)
#define ACB_HYPGEOM_GAMMA_BB_CBITS(prec) FLINT_MAX(64, (prec) / 32)

#define ACB_HYPGEOM_EULER_1F1 0
#define ACB_HYPGEOM_EULER_U 1
#define ACB_HYPGEOM_EULER_2F1 2
void _acb_hypgeom_euler_integrate(acb_t best, slong * bestacc, int which,
    const acb_t a, const acb_t b, const acb_t c, const acb_t z, int flags,
    slong prec, slong enough);

/* Guard bits for z^nu / Gamma(nu + 1) and similar prefactors
   exp(nu log z - lgamma(nu + 1)) for large |nu|: the logarithms have
   size about |nu| (|log z| + log |nu|), so that their absolute error at
   wp bits is that much times 2^-wp (an estimate from the exponents of
   the midpoints; 0 for |nu| < 16). */
slong _acb_hypgeom_large_order_extra_bits(const acb_t nu, const acb_t z);

/* the same, at most 4 prec + 600 (beyond which the cost would be out of
   proportion: the result is then a wider ball) */
#define _BESSEL_ORDER_WP(prec, nu, z) \
    ((prec) + FLINT_MIN(_acb_hypgeom_large_order_extra_bits(nu, z), 4 * (prec) + 600))

/* 1/Gamma(1 + nu), respectively Gamma(1 + nu), to wp bits from the Bessel
   context ctx (or NULL) where nu is +- its order; return 0 (computing
   nothing) otherwise (bessel_ctx.c) */
int _acb_hypgeom_bessel_ctx_rgamma1(acb_t res, acb_hypgeom_bessel_ctx_struct * ctx, const acb_t nu, slong wp);
int _acb_hypgeom_bessel_ctx_gamma1(acb_t res, acb_hypgeom_bessel_ctx_struct * ctx, const acb_t nu, slong wp);

/* the series and the methods without integration with the context */
void _acb_hypgeom_bessel_j_0f1_ctx(acb_t res, const acb_t nu, const acb_t z, slong prec,
    acb_hypgeom_bessel_ctx_struct * ctx);
void _acb_hypgeom_bessel_i_0f1_ctx(acb_t res, const acb_t nu, const acb_t z, int scaled, slong prec,
    acb_hypgeom_bessel_ctx_struct * ctx);
void _acb_hypgeom_bessel_k_0f1_ctx(acb_t res, const acb_t nu, const acb_t z, int scaled, slong prec,
    acb_hypgeom_bessel_ctx_struct * ctx);
void _acb_hypgeom_bessel_j_nointegration_ctx(acb_t res, const acb_t nu, const acb_t z, slong prec,
    acb_hypgeom_bessel_ctx_struct * ctx);
void _acb_hypgeom_bessel_i_nointegration_ctx(acb_t res, const acb_t nu, const acb_t z, int scaled, slong prec,
    acb_hypgeom_bessel_ctx_struct * ctx);
void _acb_hypgeom_bessel_k_nointegration_ctx(acb_t res, const acb_t nu, const acb_t z, int scaled, slong prec,
    acb_hypgeom_bessel_ctx_struct * ctx);
void _acb_hypgeom_bessel_jy_nointegration_ctx(acb_t res1, acb_t res2, const acb_t nu, const acb_t z, slong prec,
    acb_hypgeom_bessel_ctx_struct * ctx);

/* Taylor steps for the bit-burst algorithm (bb_taylor.c): the terms
   y_n = a_n h^n of a Taylor series satisfy
   den(n) y_(n+d) = sum_(i<d) c_i(n) y_(n+d-1-i), with exact c_i(n) and
   exact positive den(n) from leaf(c, den, n, param). */
typedef struct
{
    slong d;
    void (*leaf)(acb_ptr c, arb_t den, slong n, const void * param);
    const void * param;
}
_acb_hypgeom_bbt_rec;

/* From X = (y_(d-1), ..., y_0): X = (y_(N+d-1), ..., y_N), S0 = sum_(n<N)
   y_n, S1 = sum_(n<N) n y_n. */
void _acb_hypgeom_bbt_sum(acb_ptr X, acb_t S0, acb_t S1, const _acb_hypgeom_bbt_rec * R, slong N, slong prec);

/* The same with c_i(n) and den(n) series in e of length m (exact; den(n)
   with nonzero constant term): leaf(c, den, n, param) sets c[i m + k],
   the coefficient of e^k of c_i(n), and den[k]; X[i m + k] the
   coefficient of e^k of the i-th entry of the state, S0, S1 of length m. */
typedef struct
{
    slong d;
    slong m;
    void (*leaf)(acb_ptr c, acb_ptr den, slong n, const void * param);
    const void * param;
}
_acb_hypgeom_bbt_rec_jet;

void _acb_hypgeom_bbt_sum_jet(acb_ptr X, acb_ptr S0, acb_ptr S1, const _acb_hypgeom_bbt_rec_jet * R, slong N, slong prec);

/* sum_k t_k as a series in e of length m, t_0 = 1, t_(k+1) / t_k =
   w prod_i (a_i + k + alpha_i e) / prod_j (b_j + k + beta_j e) (q > p, the
   k! among the b_j), for exact parameters of few bits and w of any
   precision, by rectangular splitting with exact short block numerators,
   with the bound of the tail (pfq_jet_rs.c); returns 0 if not applicable */
int _acb_hypgeom_pfq_jet_rs(acb_ptr res, acb_srcptr a, acb_srcptr alpha, slong p,
    acb_srcptr b, acb_srcptr beta, slong q, const acb_t w, slong m, slong prec);

/* the same for the first n terms (any p, q: also asymptotic series), at
   the working precision prec, without a bound for the rest; returns 0 if
   a block denominator vanishes */
int _acb_hypgeom_pfq_jet_rs_sum(acb_ptr res, acb_srcptr a, acb_srcptr alpha, slong p,
    acb_srcptr b, acb_srcptr beta, slong q, const acb_t w, slong n, slong m, slong prec);

/* The kernels of acb_hypgeom_pfq_sum with their own error bounds; each
   returns 0, without setting the outputs, where it does not apply */

#define _ACB_HYPGEOM_PFQ_SUM_DFLOAT_MAX 8

/*
    The same as acb_hypgeom_pfq_sum_forward, in double-double arithmetic
    (the plain d2 format of dfloat) with a priori error bounds: some 106
    bits of working precision independently of prec, which only sets the
    precision of the two final divisions. Returns 1 on success, and 0
    without setting the outputs if the method does not apply: more than
    _ACB_HYPGEOM_PFQ_SUM_DFLOAT_MAX (8) parameters of either kind, a
    parameter or z with a midpoint of more than 2^50 (respectively
    2^300), n > 2^30, factors z prod (a_i + k) or prod (b_i + k) outside
    [2^-400, 2^400], or no hardware support for the double-double
    arithmetic.

    The term and the partial sum are kept over a common denominator,
    T(k) = N_k / D_k and S(k) = U_k / D_k, updated by products and sums
    only; N and U on the one hand and D on the other are rescaled by
    powers of two. Every value carries a single error bound (a disk for
    complex numbers, which avoids the growth of complex boxes under
    repeated multiplication), which accounts for the input radii and the
    rounding errors of the double-double products and sums; the shifts
    a_i + k, b_i + k are computed with their exact errors, so that a
    series which terminates stops as in acb_hypgeom_pfq_sum_forward. Per
    term this is 4 to 6 times faster than the ball arithmetic at 64
    bits, with a fixed cost of about 0.5 us (1.5 us for complex numbers)
    for the conversions.
*/
int _acb_hypgeom_pfq_sum_dfloat(acb_t s, acb_t t, acb_srcptr a, slong p, acb_srcptr b, slong q,
    const acb_t z, slong n, slong prec);

/*
    The same as _acb_hypgeom_pfq_sum_dfloat, in nfloat arithmetic with P
    bits (prec + log2(n) + 4 rounded up to a whole number of words) and
    a priori error bounds from the nfloat rounding (at most two units in
    the last place per sum or product). The radii are doubles relative
    to the exponents of the values, which limits P to 896 bits; it
    returns 0 beyond, and for more than _ACB_HYPGEOM_PFQ_SUM_DFLOAT_MAX
    parameters of either kind, nonfinite input or n > 10^12. A shift a_i
    + k which cancels is formed exactly and rounded once. Per term it is
    2 to 3 times faster than the ball arithmetic up to 256 bits (1.5 to
    2.5 times for complex numbers) and 1.1 to 2 times from 300 to 600
    bits.
*/
int _acb_hypgeom_pfq_sum_nfloat(acb_t s, acb_t t, acb_srcptr a, slong p, acb_srcptr b, slong q,
    const acb_t z, slong n, slong prec);

#define _ACB_HYPGEOM_PFQ_SUM_BGS_MAX 8

/*
    The same sum by baby-step giant-step in the value domain (Bostan-
    Gaudry-Schost doubling). The product P_d(x) of d consecutive 2 x 2
    matrices of the recurrence (with the common denominator prod (b_i +
    k) taken out) has polynomial entries of degree at most max(p, q) d
    in x; their values on the progression x = i d are extended by
    Lagrange interpolation (a middle product of the samples in fixed
    point with an exact integer kernel, with error bounds from window
    sums of the kernel) and multiplied pointwise to give the values of
    P_2d, up to a block length D (chosen by a model of the cost; about
    sqrt(n / (4 max(p, q))) for large n), and the about n / D values of
    P_D are applied to the vector of the sum. A terminating series (a_i
    = -m, m < n - 1) is summed to its last term, with t = 0. This costs
    O(sqrt(n)) multiplications and O(log n) middle products of length
    O(sqrt(n)). Against acb_hypgeom_pfq_sum_fme (p, q <= 3, n = 30 to
    10^4, 1000 to 10^5 bits) it takes a median 0.62 of the time (0.75 at
    n = 30, 0.42 at n = 10^4), more only for 2F0 with 30 terms (1.1 to
    1.7 times), and it is more accurate (by 3 to 470 bits). The
    extrapolation amplifies the errors of the samples by about 3.5
    max(p, q) D bits (up to twice that with parameters large compared to
    max(p, q) D^2), which the working precision covers; any further loss
    shows in the radius. To keep the radii of the input from being
    amplified in the same way, inexact input is replaced by its midpoint
    and the effect of the radii is bounded separately, by sum_(k<n)
    |T(k)| rho_k exp(rho_k) where rho_k bounds the relative perturbation
    of the factors of T(k), evaluated in double arithmetic. Returns 0,
    leaving the output undefined, for more than
    _ACB_HYPGEOM_PFQ_SUM_BGS_MAX parameters of either kind, too few
    terms (n < 16 or about 4 max(p, q)), n > 10^12, nonfinite input, a
    b_i + k whose ball contains zero among the terms that are taken,
    values out of the range of the fixed-point arithmetic, and input
    whose radii are not small (relative perturbations of the terms over
    1/16) or too large for the double arithmetic of the bounds.
*/
int _acb_hypgeom_pfq_sum_bgs(acb_t s, acb_t t, acb_srcptr a, slong p, acb_srcptr b, slong q,
    const acb_t z, slong n, slong prec);

/* whether acb_hypgeom_pfq_sum_rs takes the sum with rational parameters
   (exact, real, short; no pole among the first n terms) */
int _acb_hypgeom_pfq_sum_rs_exact_params(acb_srcptr a, slong p, acb_srcptr b,
    slong q, slong n);

/* arb_hypgeom_sum_fmpq_arb_rs with a complex z (sum_fmpq_acb_rs.c) */
void _acb_hypgeom_sum_fmpq_acb_rs(acb_t res, const fmpq * a, slong alen,
    const fmpq * b, slong blen, const acb_t z, int reciprocal, slong N,
    slong prec);

/* the same in ball arithmetic only, and by rectangular splitting in fixed
   point (sum_fmpq_acb_fxrs.c; returns 0 if it does not apply) */
void _acb_hypgeom_sum_fmpq_acb_rs_balls(acb_t res, const fmpq * a, slong alen,
    const fmpq * b, slong blen, const acb_t z, int reciprocal, slong N,
    slong prec);
int _acb_hypgeom_sum_fmpq_acb_fxrs(acb_t res, const fmpq * a, slong alen,
    const fmpq * b, slong blen, const acb_t z, int reciprocal, slong N,
    slong prec);

/* several sums sharing the powers of w up to sign, as
   _arb_hypgeom_sum_fmpq_arb_fxrs_multi (0 if it does not apply to all),
   and the same with _acb_hypgeom_sum_fmpq_acb_rs one by one where it
   does not */
int _acb_hypgeom_sum_fmpq_acb_fxrs_multi(acb_ptr res, slong count,
    const fmpq * const * a, const slong * alen, const fmpq * const * b, const slong * blen,
    const int * negs, const acb_t z, int reciprocal, const slong * N, slong prec);
void _acb_hypgeom_sum_fmpq_acb_rs_multi(acb_ptr res, slong count,
    const fmpq * const * a, const slong * alen, const fmpq * const * b, const slong * blen,
    const int * negs, const acb_t z, int reciprocal, const slong * N, slong prec);

/* sum_(k<n) t_k(e) mod e^m, t_0 = 1, t_(k+1) = t_k w / (b + k + beta e),
   exact b, beta, w, by baby-step giant-step (pfq_sum_bgs.c); no tail; 0
   if not applicable */
int _acb_hypgeom_pfq_jet_bgs_sum(acb_ptr res, const acb_t b, const acb_t beta,
    const acb_t w, slong n, slong m, slong prec);

/* the same with p upper and q lower parameters, t_(k+1) = t_k w
   prod_i (a_i + k + alpha_i e) / prod_j (b_j + k + beta_j e), exact
   parameters and w (pfq_sum_bgs.c); no tail; 0 if not applicable */
int _acb_hypgeom_pfq_jet_bgs_sum_pq(acb_ptr res, acb_srcptr a, acb_srcptr alpha, slong p,
    acb_srcptr b, acb_srcptr beta, slong q, const acb_t w, slong n, slong m, slong prec);

/* z rounded to multiples of 2^-r, toward zero (exact) */
void _acb_hypgeom_bb_trunc(acb_t y, const acb_t z, slong r);

/* The bit-burst algorithm (kummer_bb.c).  The starting point z0: the
   truncation of an exact z to r bits after the binary point, returned
   (0 if not applicable: z0 = z, z0 = 0, |z| out of range, or close to the
   negative real axis from Re z < 0 with cut); with r at least
   32 + log2(pscale / |z| + 2) for the size pscale of the coefficients of
   the equation (|a| + |b|; 0 if not given). */
slong _acb_hypgeom_bb_start(acb_t z0, const acb_t z, int cut, double pscale);

/* From G and G' at zstart, the truncation of z at r bits: G and G' at z,
   for z G'' + (b - c z) G' - a c G = 0 (exact a, b, c, z, zstart);
   returns 0 on failure. */
int _acb_hypgeom_kummer_bb(acb_t G, acb_t G1, const acb_t a, const acb_t b,
    const acb_t c, const acb_t zstart, slong r, const acb_t z, slong wp);

/* The same with the parameters a / d, b / d (exact a, b; an integer
   d >= 1). */
int _acb_hypgeom_kummer_bb_q(acb_t G, acb_t G1, const acb_t a, const acb_t b, ulong d,
    const acb_t c, const acb_t zstart, slong r, const acb_t z, slong wp);

/* The same with a = a_0 + a_1 e, b = b_0 + b_1 e (exact, length 2) and
   G, G1 series in e of length m. */
int _acb_hypgeom_kummer_bb_jet(acb_ptr G, acb_ptr G1, acb_srcptr a, acb_srcptr b,
    const acb_t c, const acb_t zstart, slong r, const acb_t z, slong m, slong wp);

/* M(a, b, z) (regularized if set) and U(a, b, z) by the bit-burst
   algorithm for exact a, b of few bits and exact z of many bits
   (kummer_bb.c); return 0 if not applicable or not accurate */
int _acb_hypgeom_m_bb(acb_t res, const acb_t a, const acb_t b, const acb_t z,
    int regularized, slong prec);
int _acb_hypgeom_u_bb(acb_t res, const acb_t a, const acb_t b, const acb_t z, slong prec);
int _acb_hypgeom_mu_bb_preferred(const acb_t a, const acb_t b, const acb_t z, int is_u, slong prec);

/* J, Y, I, K (kind as in _acb_hypgeom_bessel_integration) by the
   bit-burst algorithm for exact nu of few bits and exact z of many bits
   (bessel_bb.c); returns 0 if not applicable or not accurate */
int _acb_hypgeom_bessel_bb(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong prec);
void _acb_hypgeom_bessel_ctx_prepare(acb_hypgeom_bessel_ctx_struct * ctx, slong prec);
int _acb_hypgeom_bessel_ctx_fmpqi(fmpqi_t q, acb_hypgeom_bessel_ctx_struct * ctx, const acb_t nu);
acb_srcptr _acb_hypgeom_bessel_ctx_neg(acb_hypgeom_bessel_ctx_struct * ctx, const acb_t nu);
int _acb_hypgeom_bessel_ctx_0f1(acb_t res, acb_hypgeom_bessel_ctx_struct * ctx, const acb_t nu, int e, const acb_t w, slong prec);
int _acb_hypgeom_bessel_ctx_0f1_pair(acb_t res1, acb_t res2, acb_hypgeom_bessel_ctx_struct * ctx, const acb_t nu, const acb_t w, slong prec);
int _acb_hypgeom_bessel_bb2(acb_t res, acb_t res1, int kind, int scaled, const acb_t nu, const acb_t z, slong prec);
int _acb_hypgeom_airy_bb(acb_t ai, acb_t aip, acb_t bi, acb_t bip, const acb_t z, slong prec);
int _acb_hypgeom_bessel_bb2_ctx(acb_t res, acb_t res1, int kind, int scaled, const acb_t nu, const acb_t z, slong prec, acb_hypgeom_bessel_ctx_struct * ctx);

/* Whether the bit-burst algorithm is expected to be the cheapest for J,
   Y, I, K at exact nu and exact z of many bits, with the estimated costs
   of the other methods multiplied by fother (bessel.c) */
int _acb_hypgeom_bessel_bb_better(int kind, const acb_t nu, const acb_t z, slong prec, double fother);
/* exact input, an order of at most prec / 256 bits, z of at least 256
   (bessel.c) */
int _acb_hypgeom_bessel_bb_candidate(const acb_t nu, const acb_t z, slong prec);
/* the series is worth considering (bessel.c) */
int _acb_hypgeom_bessel_series_plausible(double nser, double nlim, slong goal);
/* the cancellation of the 0F1 series of J or I as the dispatcher's
   model estimates it (bessel_model.c) */
double _acb_hypgeom_bessel_model_series_loss(int kind, const acb_t nu, const acb_t z, slong prec);
/* the range of the forward recurrence of Y_n, K_n (bessel.c) */
int _acb_hypgeom_bessel_yk_int_rec_range(int kind, double num, double zn, double kzmax, slong prec);
/* whether the terms of the Hankel expansion first grow for long (bessel.c) */
int _acb_hypgeom_bessel_asymp_grows_first(double num, double zn, slong prec);
/* the cancellation of the series of J in its implementation (bessel_model.c) */
double _acb_hypgeom_bessel_j_series_loss(double nr, double ni, double zr, double zi);
/* the largest term of the series of 0F1 (0f1.c) */
int _acb_hypgeom_0f1_log_max_term(double * lmax, slong * n, double ar, double ai,
    double wn, double tol, double kmax, int poles);
int _acb_hypgeom_bessel_yk_int_rec(acb_t res, int kind, const acb_t nu, const acb_t z, slong prec);
int _acb_hypgeom_bessel_yk_int_rec_jet(acb_ptr res, int kind, const acb_t nu, const acb_t z,
    slong len, slong prec);
int _acb_hypgeom_bessel_costs(double * c_first, int * asymp_first, double * c_int,
    int kind, const acb_t nu, const acb_t z, slong prec);

/* The same for the jets in the order: nu + e, e^k for k < len (exact nu
   of few bits, exact z of many bits); returns 0 if not applicable or not
   accurate */
int _acb_hypgeom_bessel_bb_jet(acb_ptr res, int kind, const acb_t nu, const acb_t z, slong len, slong prec);

/* Gamma(s, z) by the bit-burst algorithm for exact s of few bits and
   exact z of many bits (gamma_upper_bb.c); returns 0 if not applicable */
int _acb_hypgeom_gamma_upper_bb(acb_t res, const acb_t s, const acb_t z, slong prec);
/* Gamma(a, z) for rational a and exact real z > 0 with the real kernels of
   arb_hypgeom: the bit-burst algorithm and its start at z itself for z of
   few bits (gamma_upper_bb_fmpq.c; values and jets in a), and Legendre's
   continued fraction for z of few bits (gamma_upper_cf_fmpq.c); these
   return 0 if not applicable or short of the precision */
slong _acb_hypgeom_gamma_jet_regularized_bits(double s, double z, slong len, int regularized, int upper, slong prec);
int _acb_hypgeom_gamma_upper_bb_fmpq(arb_t res, const fmpq_t a, const arb_t z, slong prec);
double _acb_hypgeom_gamma_upper_bb_fmpq_zmin(const acb_t s, slong prec);
double _acb_hypgeom_gamma_upper_bb_fmpq_zmin_value(const acb_t s, slong prec);
int _acb_hypgeom_ei_bb(arb_t res, const arb_t x, slong prec);
int _acb_hypgeom_gamma_lower_negaxis_bb(arb_t res, const fmpq_t a, const arb_t w, slong prec);
int _acb_hypgeom_gamma_upper_bb_fmpq_jet(arb_ptr res, const fmpq_t a, const arb_t z,
    slong len, slong prec);
int _acb_hypgeom_gamma_upper_cf_fmpq(arb_t res, const fmpq_t a, const arb_t z, slong prec);
int _acb_hypgeom_gamma_upper_cf_fmpq_forward(arb_t res, const fmpq_t a, const arb_t z, slong prec);
slong _acb_hypgeom_gamma_upper_cf_steps(double z, slong prec);
int _acb_hypgeom_gamma_lower_bb_fmpq(arb_t res, const fmpq_t a, const arb_t z, slong prec);
int _acb_hypgeom_gamma_lower_bb_fmpq_jet(arb_ptr res, const fmpq_t a, const arb_t z, slong len, slong prec);
/* Gamma(s, z) for s in Q(i) \ Q and exact real z > 0 by the same pipeline with
   complex coefficients (gamma_upper_bb_cz.c); 0 if not applicable */
int _acb_hypgeom_gamma_upper_bb_fmpqi_pays(double sabs, double z, slong zbits, slong prec);
int _acb_hypgeom_gamma_upper_bb_fmpqi(acb_t res, const fmpqi_t s, const arb_t z, slong prec);

/* Gamma(s, z) for s in Q(i) of few bits, not a nonpositive integer, and
   exact complex z with Re(z) > 0, Im(z) != 0, by the same pipeline with a
   complex z (gamma_upper_bb_cz.c); 0 if not applicable */
int _acb_hypgeom_gamma_upper_bb_cz(acb_t res, const fmpqi_t s, const acb_t z, slong prec);
int _acb_hypgeom_gamma_lower_bb(acb_t res, const acb_t s, const acb_t z, slong prec);
/* the bits added to the precision of the series and expansions for
   arguments beyond the range of doubles (bessel.c) */
slong _acb_hypgeom_bessel_extreme_bits(const acb_t nu, const acb_t z, slong prec);
/* The most bits that the extreme arguments add to the precision for the
   exponentials e^(+-z), e^(+-iz) at |z| ~ 2^E (E bits): the cap of arb's
   sin and cos (MP_REAL_TRIG_MAGLIM), so that the cost stays polynomial in
   the precision and the size of the input; beyond, the results are the
   crude enclosures of the plain evaluation. */
#define ACB_HYPGEOM_EXTREME_MAGLIM(prec) FLINT_MAX(65536, 4 * (prec))

slong _acb_hypgeom_exp_prec(const arb_t x, slong prec);

/* the accuracy which inexact input permits, heuristically (bessel.c) */
slong _acb_hypgeom_bessel_attainable_accuracy(int kind, int scaled, const acb_t nu, const acb_t z, double num, double zn, slong prec);
int _acb_hypgeom_gamma_fmpqi_jet(acb_ptr res, const fmpqi_t s, slong len, slong prec);
/* the same by the saddle-point series (P3) for large Re(s); returns 0 if not applicable */
int _acb_hypgeom_gamma_fmpqi_saddle_jet(acb_ptr res, const fmpqi_t s, slong len, slong prec);
int _acb_hypgeom_gamma_exact_jet(acb_ptr res, const acb_t s, slong len, slong prec);

/* Whether that is expected to be the cheapest for exact s (not a
   positive integer) and exact z, with the estimated costs of the other
   methods multiplied by fother (gamma_incomplete.c) */
int _acb_hypgeom_gamma_upper_bb_better(const acb_t s, const acb_t z, slong prec, double fother);

/* The estimated cost of Gamma(s, z) for exact s, z by the cheapest method
   (in the units of the estimates of gamma_incomplete.c) */
double _acb_hypgeom_gamma_upper_cost(const acb_t s, const acb_t z, slong prec);

/* The bits of the size of the exponents (s - 1) log z and z
   (gamma_incomplete.c) */
slong _acb_hypgeom_exp_bits(const acb_t s, const acb_t z);

/* The same for the jets in s: s + e, e^k for k < len (regularized = 0);
   returns 0 if not applicable or not accurate */
int _acb_hypgeom_gamma_upper_bb_jet(acb_ptr res, const acb_t s, const acb_t z, slong len, slong prec);
int _acb_hypgeom_gamma_lower_bb_jet(acb_ptr res, const acb_t s, const acb_t z, slong len, slong prec);

/* Y_n (kind 1) or K_n (kind 3, also scaled) for an exact integer n with
   |n| >= 64 and |z|^2 << |n| from the truncated finite sum of the limit
   formula (bessel_int_order.c); returns 0 if not applicable. */
int _acb_hypgeom_bessel_yk_int_order(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong prec);
int _acb_hypgeom_bessel_yk_int_limit(acb_t res, int kind, int scaled, const acb_t nu, const acb_t z, slong prec);
int _acb_hypgeom_bessel_int_limit_P_d2(acb_t P0, acb_t P1, acb_t T, const acb_t x, ulong n, slong N, slong prec);

/* Taylor coefficients res[k] = F^(k)(x0) / k!, k < len, of a function F
   analytic on the disk of radius R around (every point of) x0, from its
   values on a circle by the DFT, with the aliasing bounded from one
   evaluation of F on that disk, or by bound(M, x, param), M >= sup |F|
   on the ball x, if not NULL (jet_dft.c); f(res, x, param, prec)
   encloses F on the ball x and returns 0 on failure.  The generic
   reference for parameter jets.  Returns 0 on failure. */
typedef int (*_acb_hypgeom_jet_func)(acb_t res, const acb_t x, void * param, slong prec);
typedef int (*_acb_hypgeom_jet_bound)(mag_t M, const acb_t x, void * param);
/* Whether a jet from a route other than the DFT is accepted: the
   constant coefficient to prec - 20 bits, the others to half the
   precision (relative to themselves, or in absolute terms relative to
   the largest coefficient: a coefficient small by a near symmetry gets
   no more from the DFT, whose error is absolute).  A jet extension of a
   scalar algorithm keeps a fraction of the accuracy of the value in the
   higher coefficients as a rule, and the DFT costs many evaluations at
   high precision. */
int _acb_hypgeom_jet_accepted(acb_srcptr res, slong len, slong prec);
int _acb_hypgeom_jet_dft(acb_ptr res, _acb_hypgeom_jet_func f, _acb_hypgeom_jet_bound bound,
    void * param, const acb_t x0, const mag_t R, slong len, slong prec);

/* F(nu(x), z(x)) mod x^len for kind J, Y, I or K (bessel_jet.c) */
void _acb_hypgeom_bessel_series(acb_ptr res, int kind, acb_srcptr nu, slong nulen,
    acb_srcptr z, slong zlen, slong len, slong prec);

/* Gamma(s, z) (upper) or gamma(s, z) from the expansion at the end point z
   (Watson's lemma) for exact s, z with |z - s| >> (prec |s|)^(1/2)
   (gamma_incomplete_endpoint.c); returns 0 if not applicable.  The number
   of terms, with the radius factor in *t, or 0 if it does not apply. */
int _acb_hypgeom_gamma_incomplete_endpoint(acb_t res, const acb_t s, const acb_t z, int upper, slong prec);
int _acb_hypgeom_gamma_incomplete_endpoint_ctx(acb_t res, const acb_t s, const acb_t z, int upper,
    slong prec, acb_hypgeom_gamma_ctx_struct * ctx);
slong _acb_hypgeom_gamma_endpoint_terms(double * t, double sr, double si, double zr, double zi, slong prec);
/* the jet of Gamma(s + e, z) in e by the same expansion (exact s, z) */
int _acb_hypgeom_gamma_incomplete_endpoint_jet(acb_ptr res, const acb_t s, const acb_t z, slong len, slong prec);

/* the jet of Gamma(s + e, z) by the saddle-point series (gamma_incomplete_integration.c) */
int _acb_hypgeom_gamma_incomplete_integration_jet(acb_ptr res, const acb_t s, const acb_t z, slong len, slong prec);

#endif
