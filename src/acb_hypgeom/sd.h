/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Fable 5.2

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Steepest-descent contours for integrals of exp(phi(w)) with

        phi(w) = alpha e^w + beta e^(-w) - nu w,

    planned in double precision with rigorous L1 bounds (sd_plan.c), and
    rigorous Gauss-Legendre quadrature along them (sd_integrate.c).  This
    covers the Schlafli integrals of the Bessel functions (alpha = -beta
    = zeta / 2) and the incomplete gamma functions in the logarithmic
    variable (alpha = -1, beta = 0, nu = -s).  The parameters must be
    doubles (below 2^1000); from 2^44 on, the double precision
    coordinates are relative to exact base points (frames, below).
    Private to acb_hypgeom.
*/

#ifndef ACB_HYPGEOM_SD_H
#define ACB_HYPGEOM_SD_H

#include <math.h>
#include "acb_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* the steps of a descent path: SD_MAXSTEPS, plus as many as the drop
   to the depth of the tolerance takes at the largest drop per step
   (at high precision: some tol / maxdrop steps) */
#define SD_MAXSTEPS 3000
#define SD_MAXSADDLES 13       /* including the starting point */
#define SD_MAXHALF (3 * SD_MAXSADDLES)
#define SD_MAXROUTE 10
#define SD_MAXPIECES (4 * SD_MAXROUTE)
#define SD_EPS 2.2e-16
#define SD_XMAX 650.0
#define SD_PI 3.14159265358979323846
#define SD_LN2 0.69314718055994530942

/* complex doubles */
typedef struct { double re, im; } cd;

static inline cd cd_make(double re, double im) { cd z; z.re = re; z.im = im; return z; }
static inline cd cd_add(cd a, cd b) { return cd_make(a.re + b.re, a.im + b.im); }
static inline cd cd_sub(cd a, cd b) { return cd_make(a.re - b.re, a.im - b.im); }
static inline cd cd_mul(cd a, cd b) { return cd_make(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re); }
static inline cd cd_scale(cd a, double s) { return cd_make(a.re * s, a.im * s); }
static inline cd cd_neg(cd a) { return cd_make(-a.re, -a.im); }
static inline cd cd_conj(cd a) { return cd_make(a.re, -a.im); }
static inline double cd_abs(cd a) { return hypot(a.re, a.im); }
static inline double cd_arg(cd a) { return atan2(a.im, a.re); }
static inline cd cd_expi(double t) { return cd_make(cos(t), sin(t)); }
static inline cd cd_div(cd a, cd b) { double d = b.re * b.re + b.im * b.im; return cd_make((a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d); }
static inline cd cd_exp(cd a) { return cd_scale(cd_expi(a.im), exp(a.re)); }

/* Frames.  For parameters of moderate size (below 2^44 or so), the
   vertices of the polygons are complex doubles, phi is evaluated at
   them directly, and there is a single frame with rel = 0 which stands
   for this.  For large parameters, the saddles are not resolved by
   doubles, and phi cannot be evaluated accurately near them in double
   precision.  The planning is then done in double precision in the
   variable d = w - w0 relative to a base point w0, an exact number
   with as many bits as needed (close to a saddle, or the starting
   point), using

       phi(w0 + d) - phi(w0) = a (e^d - 1 - d) + b (e^-d - 1 + d) + r d
                             = (a + b) (cosh d - 1) + (a - b) (sinh d - d) + r d

   (the second form for small d: a + b = phi''(w0) is small near a pair
   of close saddles), a = alpha e^w0, b = beta e^-w0, r = phi'(w0) =
   a - b - nu, where a, b, a + b and r are computed in acb arithmetic and
   rounded: each saddle has such a frame (rel = 1).  The vertices of a polygon are doubles d,
   standing for the exact points w0 + d, with w0 the base point of the
   frame of the polygon, and the reference values c are exact numbers
   (cx, the value of phi(w0) rounded). */
typedef struct
{
    int rel;
    cd w0;                   /* the base point (approximately; 0 if !rel) */
    cd a, b, r;              /* approximately (alpha, beta if !rel) */
    cd s, d;                 /* a + b and a - b, approximately (as computed
                                before rounding) */
    double aa, ab;           /* |a|, |b| */
    double ra, rb;           /* radii of a, b over the input balls */
    slong bprec;             /* the precision for the bounds in sd_bound.c */
    acb_struct base;         /* w0 (exact); only if rel */
    acb_struct cx;           /* phi(w0) for the midpoints of the parameters,
                                rounded (exact); only if rel */
}
sd_frame;

/* The problem: the midpoints of alpha, beta, nu as doubles and radii
   covering the input balls (and the rounding of the midpoints, unless
   big is set) */
typedef struct
{
    acb_srcptr xal, xnu, xstart;  /* the input balls */
    acb_srcptr xzstart;      /* e^start exactly if known (else NULL) */
    int sym;
    int big;                 /* large parameters: frames with rel = 1 */
    slong fprec;             /* the precision for computing the frames */
    slong bprec;             /* the precision for the bounds in sd_bound.c */
    cd al, be, nu;
    double ral, rbe, rnu;
    double aal, abe, anu;    /* absolute values */
    double arg_al, arg_mbe;  /* arg alpha, arg(-beta) */
    cd lin_dir;              /* direction of the linear valley ... */
    double lin_mu;           /* ... and its rate of decay (<= 0: none) */
    int has_start;           /* a finite starting point: */
    cd start;                /* its double approximation, */
    double start_rad;        /* and the radius around it of a disk
                                containing the starting point */
    double drop;             /* trace the descent paths finely until
                                exp(Re phi - top) < e^-drop */
    double tailtol;          /* ... and until the tails are below e^-tailtol
                                times the L1 norm of the polygon */
    double maxdrop;          /* the largest drop of Re phi per step */
    double pairw;            /* a pair of saddles on one descent path
                                within this many widths is one degenerate
                                saddle (8; less on a retry, see
                                bessel_integration.c) */
}
sd_problem;

/* The endpoints of a contour: the valleys

       SD_PLUS(k):   Re w -> +inf, Im w near pi - arg(alpha) + 2 pi k
       SD_MINUS(k):  Re w -> -inf, Im w near arg(-beta) + 2 pi k   (beta != 0)
       SD_LINEAR:    w -> inf in a direction e^(i theta) along which
                     Re(nu w) -> +inf while alpha e^w + beta e^(-w) stays
                     bounded (cos theta = 0, or cos theta < 0 if beta = 0)

   or the finite starting point of the problem; a descent path can
   also end at another saddle (SD_SADDLE, internally) */
#define SD_PLUS 1
#define SD_MINUS 2
#define SD_LINEAR 3
#define SD_SADDLE 4
#define SD_START 5

typedef struct { int type; int k; } sd_end;

static inline sd_end sd_end_make(int type, int k) { sd_end v; v.type = type; v.k = k; return v; }

/* A descent path from a saddle (or from the starting point), as a
   polygon, with estimates of the L1 norms for the weights

       1,   e^x + [beta != 0] e^(-x),   |w|       (x = Re w)

   as logarithms relative to top = Re phi at the saddle (in double
   precision; the rigorous bounds are computed by sd_bound.c) */
typedef struct
{
    int saddle;
    sd_end label;            /* where it ends: a valley for which the
                                tail was estimated to be small, or a
                                saddle; type 0 if the path could not be
                                traced */
    double logL[3];          /* L1 estimates with the tail, per weight */
    double logtail[3];       /* the tail estimates alone */
    cd * pts;                /* the vertices, from the saddle */
    int npts;
    int alloc;               /* the room for vertices in pts */
}
sd_half;

typedef struct
{
    cd w;                    /* the saddle (approximately, if the frame has
                                rel = 1) */
    const sd_frame * fr;     /* its frame, */
    cd d0;                   /* the saddle in the frame: w or 0, */
    double top;              /* and Re phi there as computed by _acb_hypgeom_sd_phi:
                                Re c or 0 */
    int kind;                /* 2: simple, 3: degenerate (cubic), 1: starting point */
    double width;            /* initial step length */
    double sep;              /* for kind 3: half the distance of the pair */
    cd c;                    /* phi(w); with frames with rel = 1, relative
                                to the reference value of the first saddle
                                and rounded */
    int nhalf;
    int half[3];
    int traced;
}
sd_saddle;

typedef struct
{
    sd_saddle saddles[SD_MAXSADDLES];
    sd_half halves[SD_MAXHALF];
    int nsaddles, nhalf;
    int big;
    sd_frame zero;           /* the frame with rel = 0 */
    /* if big: */
    sd_frame frames[SD_MAXSADDLES];  /* the frames of the saddles, */
    cd pos[SD_MAXSADDLES][SD_MAXSADDLES];  /* pos[i][j]: the saddle j in the
                                frame of the saddle i (rounded), */
    double dc[SD_MAXSADDLES][SD_MAXSADDLES];  /* and Re(c_i - c_j) (rounded) */
}
sd_work;

/* A contour between two ends: pieces to be integrated in the order of
   their vertices and added with signs.  The integrand on a piece is
   scaled by exp(-c) for an exact complex double c (the value of phi at
   the saddle, where |exp(phi - c)| <= 1 or so along the piece); the
   tails beyond the ends of each polygon are estimated to be about
   exp(logtail) relative to exp(Re c).  Pieces flagged with geom are to be divided
   by 1 - q, q = exp(-2 pi i sigma nu), where sigma is the sign of the
   imaginary part of the direction of the linear valley.  The polygons
   belong to the sd_work or to the contour. */
typedef struct
{
    const sd_frame * fr;     /* the frame of the vertices */
    const cd * pts;
    int npts;
    acb_srcptr v0;           /* if not NULL: the first vertex is this exact
                                number (not relative to the frame), which
                                pts[0] approximates */
    cd c;                    /* the reference value: this exact complex
                                double if cx is NULL; otherwise the exact
                                number cx, and c approximates its
                                difference to the reference value cref of
                                the contour */
    acb_srcptr cx;
    double top;              /* Re c in terms of the values of _acb_hypgeom_sd_phi in
                                the frame: Re c, or Re(cx - phi(w0)) */
    int sign;
    int geom;                /* to be divided by 1 - q (see _acb_hypgeom_sd_plan) */
    double logtail[2];
    sd_end end[2];           /* the ends of the polygon: a valley (the
                                integral continues along a ray from the
                                first or last vertex), or type 0 */
    int mid;                 /* for the two descent paths of a simple saddle
                                joined into one piece, from one valley to
                                another: the index of the saddle among the
                                vertices; otherwise -1 */
    int pair;                /* the saddle stands for a pair of close
                                saddles (a degenerate saddle of sd_work) */
}
sd_piece;

typedef struct
{
    sd_piece piece[SD_MAXPIECES];
    int npieces;
    double logL[3];          /* log of the L1 norms (absolute, or if big
                                relative to exp(Re cref); estimates,
                                see _acb_hypgeom_sd_contour_bounds) */
    cd * own[SD_MAXPIECES];  /* polygons belonging to the contour */
    int nown;
    int big;                 /* frames with rel = 1; then: */
    acb_struct cref;         /* the reference value (exact): logL and the
                                doubles c of the pieces are relative to it */
    acb_struct xown[SD_MAXPIECES];  /* exact vertices belonging to the contour */
    int nxown;
}
sd_contour;

/* phi, phi', phi'' at the point d of the frame F: at w = d if F->rel
   = 0; otherwise at w0 + d, and phi relative to phi(w0) */
void _acb_hypgeom_sd_phi(cd * phi, cd * d1, cd * d2, const sd_problem * P, const sd_frame * F, cd d);
/* phi''' there, given phi' */
cd _acb_hypgeom_sd_phi3(const sd_problem * P, const sd_frame * F, cd d, cd d1);
/* an allowance for the rounding of Re phi as computed by _acb_hypgeom_sd_phi, and
   (if F->rel) the size of the terms it is computed from */
double _acb_hypgeom_sd_margin(const sd_problem * P, const sd_frame * F, cd d);
double _acb_hypgeom_sd_relsize(const sd_frame * F, cd d);
/* an estimate of the logarithm of the integral of exp(Re phi - top)
   over the panel [da, db] (see sd_plan.c) */
double _acb_hypgeom_sd_panel(double g[2], const sd_problem * P, const sd_frame * F, cd da, cd db, double top);
/* |alpha| e^x + |beta| e^-x for xlo <= Re d <= xhi (an upper bound, up to
   rounding), and the same with the radii of alpha and beta */
double _acb_hypgeom_sd_size(const sd_frame * F, double xlo, double xhi);
double _acb_hypgeom_sd_ball(const sd_frame * F, double xlo, double xhi);
/* the vertex j of a piece and its reference value (exact) */
void _acb_hypgeom_sd_piece_vertex(acb_t w, const sd_piece * pc, slong j);
void _acb_hypgeom_sd_piece_c(acb_t c, const sd_piece * pc);
double _acb_hypgeom_sd_logaddexp(double a, double b);
void _acb_hypgeom_sd_mag_approx_exp_d(mag_t res, double L);

/* Rigorous bounds (sd_bound.c), in arb and mag arithmetic, valid for
   all alpha and nu in the given balls (beta = -alpha if sym, otherwise
   beta = 0).  With the bounds of the cubic kernel (sd_cubic.c,
   sdc_path_bounds and the ray bound) these are the functions whose
   results enter error bounds; everything else in the planning is
   heuristic.  The points w
   and the reference values c are complex numbers as such (not relative
   to a frame); prec is the working precision, which must exceed the
   number of bits of the values of phi by a margin (bprec of the
   problem and of its frames, SD_BOUND_PREC for moderate parameters). */
#define SD_BOUND_PREC 128

/* phi, phi', phi'', phi''' at w (d3 can be NULL) */
void _acb_hypgeom_sd_bound_phi(acb_t phi, acb_t d1, acb_t d2, acb_t d3, const acb_t alpha, int sym,
    const acb_t nu, const acb_t w, slong prec);

/* M >= |exp(phi(w) - c)| for |w - m| <= R (m can be a ball) */
void _acb_hypgeom_sd_bound_disk(mag_t M, const acb_t alpha, int sym, const acb_t nu,
    const acb_t m, const mag_t R, const acb_t c, slong prec);

/* res[k] >= the integral of g_k(w) |exp(phi(w) - c)| |dw| over the
   segment [a, b] (the endpoints can be balls), for the first nw of the
   weights 1, e^x + [sym] e^-x, |w| (x = Re w) */
void _acb_hypgeom_sd_bound_segment(mag_ptr res, int nw, const acb_t alpha, int sym, const acb_t nu,
    const acb_t a, const acb_t b, const acb_t c, slong prec);

/* The same over the ray from we into the valley end: horizontal for
   SD_PLUS and SD_MINUS, in the direction lin_dir for SD_LINEAR.
   Returns 0 if the ray is not certified to go downhill into the
   valley with the given index. */
int _acb_hypgeom_sd_bound_tail(mag_ptr res, int nw, const acb_t alpha, int sym, const acb_t nu,
    const acb_t we, const acb_t c, sd_end end, cd lin_dir, slong prec);

/* res >= the integral of |exp(phi - c)| |dw| along the polygon of the
   piece from its vertex j to its end (0: first, 1: last) and along the
   ray from there into the valley, if the piece ends in one.  Segments
   between non-adjacent vertices are used where their bounds are below
   exp(logtol); P (or NULL) is used to estimate which ones to try.
   Returns 0 if the ray is not certified. */
int _acb_hypgeom_sd_bound_end(mag_t res, const acb_t alpha, int sym, const acb_t nu,
    const sd_piece * pc, const acb_t c, int j, int end, cd lin_dir,
    const sd_problem * P, double logtol);

/* L[k] >= the integral of g_k(w) |exp(phi(w))| |dw| over the contour
   (polygons and tails, with the factors of the pieces flagged geom,
   and for k = 2 the derivative of that factor; with a starting point,
   a ball, also the segment from there to the first vertex).  Returns 0
   (with infinite bounds) if a tail is not certified. */
int _acb_hypgeom_sd_contour_bounds(mag_ptr L, const sd_contour * C, const sd_problem * P,
    const acb_t alpha, int sym, const acb_t nu, const acb_t start);

/* 1 if the contour, as a sum of oriented polygons with their signs (and
   the pieces flagged geom standing for their periodic sums), runs from
   vs to ve, with exact joins (see sd_bound.c); used by _acb_hypgeom_sd_plan to
   reject a wrong plan */
int _acb_hypgeom_sd_contour_check(const sd_contour * C, const sd_problem * P, const sd_work * W,
    sd_end vs, sd_end ve);

/* nu and alpha are given; beta = -alpha if sym, otherwise beta = 0.
   Returns 0 if the midpoints are too large or too small for the
   planning (they must be doubles).  The balls must stay valid while the
   problem is in use.  Frames with rel = 1 are used for parameters from
   2^44 (or a starting point where alpha e^w is as large); with
   _acb_hypgeom_sd_problem_init_frames and big = 1 they are used whatever the size
   of the parameters (for testing). */
int _acb_hypgeom_sd_problem_init(sd_problem * P, const acb_t alpha, int sym, const acb_t nu,
    const acb_t start, double drop, double tailtol, double maxdrop);
int _acb_hypgeom_sd_problem_init_frames(sd_problem * P, const acb_t alpha, int sym, const acb_t nu,
    const acb_t start, double drop, double tailtol, double maxdrop, int big);

/* the starting point of P as a ball, or NULL */
#define SD_PROBLEM_START(P) ((P)->has_start ? (P)->xstart : NULL)

void _acb_hypgeom_sd_work_init(sd_work * W, const sd_problem * P);
void _acb_hypgeom_sd_work_clear(sd_work * W);

/* A contour from the end a to the end b: a steepest-descent route, or
   if there is none and fixed is set, a polygon of straight segments.
   Returns 0 if none is found. */
int _acb_hypgeom_sd_plan(sd_contour * C, sd_work * W, const sd_problem * P, sd_end a, sd_end b, int fixed);
void _acb_hypgeom_sd_contour_clear(sd_contour * C);

/* res = the integral of exp(phi(w)) along the contour, enclosing the
   integral for all parameters in the balls alpha, nu (with the kernel and
   the starting point of P); the contour must have been planned for the
   problem P, initialized from these parameters or balls inside them (the
   jets take the disk in nu around P's), with drop and tailtol at least
   prec log(2) + 12.  Returns 0 on failure. */
int _acb_hypgeom_sd_integrate(acb_t res, const sd_contour * C, const sd_problem * P,
    const acb_t alpha, const acb_t nu, slong prec);
/* the same for the pieces i with sel[i] != 0 only (all if sel is NULL) */
int _acb_hypgeom_sd_integrate_pieces(acb_t res, const sd_contour * C, const sd_problem * P,
    const acb_t alpha, const acb_t nu, slong prec, const char * sel);

/* the same, for a bound of pieces far below the rest of the contour:
   with the tolerance at prec relative to the whole integral, however
   wide the balls */
int _acb_hypgeom_sd_integrate_pieces_bound(acb_t res, const sd_contour * C, const sd_problem * P,
    const acb_t alpha, const acb_t nu, slong prec, const char * sel);

/* the jets of length m in nu = nu_0 + e of the selected pieces, with the
   coefficients' errors from the disk |e| <= re (sd_integrate.c) */
int _acb_hypgeom_sd_integrate_pieces_jet(acb_ptr res, slong m, const mag_t re, const sd_contour * C,
    const sd_problem * P, const acb_t alpha, const acb_t nu, slong prec, const char * sel);

/* The same integral by the saddle-point series (sd_series.c), for the
   symmetric kernel (sym = 1) without a starting point (alpha and nu
   balls) or the other kernel with exact alpha, nu and starting point,
   and a contour whose pieces pass through simple saddles which are
   far enough from the other saddles for the series to reach the
   precision.  Returns 0 without computing anything if this is not the
   case, or if the estimated cost exceeds maxratio times the estimated
   cost of the quadrature.  Also the estimate of its cost at a saddle
   with |phi''| = absA and |nu / phi''| = q (microseconds on a typical
   machine; real: A and nu real, which costs less), infinite if it does
   not reach the precision, and a lower bound for that estimate, which
   is itself not free. */
int _acb_hypgeom_sd_series(acb_t res, const sd_contour * C, const sd_problem * P,
    const acb_t alpha, const acb_t nu, slong prec, double maxratio);

/* The policy of the front ends on the planned contour C from a to b for
   the problem P, at its parameters: the saddle-point series where it
   applies and is expected to cost less than maxratio times the
   quadrature (if series is set); for exact input (alpha, nu and the
   starting point, or e^start where known), a series result more than
   short bits short of prec is discarded, as a safeguard for the planning
   in double precision, which is heuristic; from replan_prec bits (0:
   never) such a result with at least prec/2 bits is first computed
   once more on a contour planned with the tails prec - acc + 64 bits
   deeper (the rigorous bound for the rest beyond the ends of the series
   can exceed the estimate of the plan by some hundred bits, while the
   Gauss-Legendre nodes at such precisions cost minutes); and otherwise
   the quadrature, unless noquad is set.  Returns 1 on success. */
typedef struct
{
    int series;
    double maxratio;
    slong short_bits;
    slong replan_prec;
    double maxdrop;
    int noquad;
}
sd_policy;

int _acb_hypgeom_sd_evaluate(acb_t res, const sd_contour * C, const sd_problem * P,
    sd_end a, sd_end b, slong prec, const sd_policy * pol);

/* the jet of length m in nu of the integral (exact parameters), with
   error bounds from the disk |e| <= re in nu by Cauchy: the series at
   the saddle points (Gaussian, rational points, cubic) and from a
   starting point in series arithmetic, and the pieces without a series,
   if quad is set, by the quadrature in series arithmetic
   (_acb_hypgeom_sd_integrate_pieces_jet); returns 0 otherwise, or -1 where the only
   obstacle was a piece that needs the quadrature where it is not allowed */
int _acb_hypgeom_sd_series_jet(acb_ptr res, slong m, const mag_t re, const sd_contour * C, const sd_problem * P,
    const acb_t alpha, const acb_t nu, slong prec, int quad);
/* The generic parts, also for the series of the exp-log integrals
   (exp_log_series.c).  For the integral of e^(-Lam v^2/2) rho(v) with rho
   analytic in |v| < 1, |rho| <= M on |v| = r, over the segment |v| <= V,
   against the sum of K terms with the Gaussian moments over the real
   line (Theorem 3.1): log (E1 + E3) in double precision (+inf unless
   0 < V < r < 1 and Lam r^2 > K), and rigorously (_acb_hypgeom_sd_series_e13: 0
   unless certified).  _acb_hypgeom_sd_series_choose: the least even K (with r, V)
   whose log bound fb(ctx, K, r, V) is below target, for log M ~ c3 r^3
   + c4 r^4 at small r, V <= Vmax; 0 if none up to Kmax.
   _acb_hypgeom_sd_series_sum_cost: the cost (microseconds, see _acb_hypgeom_sd_quad_cost) of the
   sum of K terms at the working precision wp, by the earlier estimate
   (to which the cost of the exp-log series was fitted). */
typedef double (* _sd_series_logb_func)(const void * ctx, double K, double r, double V);
double _acb_hypgeom_sd_series_log_e13_d(double logM, double Lam, double K, double r, double V);
int _acb_hypgeom_sd_series_e13(arb_t E, const arb_t logM, const arb_t Lam, slong K, double r, double V, slong prec);
slong _acb_hypgeom_sd_series_choose(double * rbest, double * Vbest, _sd_series_logb_func fb, const void * ctx,
    double c3, double c4, double Lam, double Vmax, double target, slong Kmax);
double _acb_hypgeom_sd_series_sum_cost(slong K, slong wp, int real);

double _acb_hypgeom_sd_series_cost(double absA, double q, int real, slong prec);
double _acb_hypgeom_sd_series_cost_lower(double absA, int real, slong prec);
double _acb_hypgeom_sd_series_cost_quick(double absA, double q, int real, slong prec);

/* The integral from the valley a to the valley b by the saddle-point
   series along a contour known in advance (no planning), for the
   symmetric kernel with exact alpha real or imaginary and nu real, where
   a real saddle with phi''^2 > 0 joins a and b (the horizontal line, or
   the vertical segment with two horizontal rays): I and K of real order
   and argument, J of real order nu > z > 0.  Returns 0 if this is not
   the case or the series does not reach the precision. */
int _acb_hypgeom_sd_series_line(acb_t res, const acb_t alpha, const acb_t nu, sd_end a, sd_end b, slong prec);

/* The same as res i^imag e^(-i pi nu m / 2) with res real (the phase
   of e^c and of the direction of the contour factored out). */
int _acb_hypgeom_sd_series_line_real(arb_t res, int * m, int * imag, const acb_t alpha, const acb_t nu,
    sd_end a, sd_end b, slong prec);

/* The majorant of the recurrence of the series (log2), for the
   precision of its sums */
void _acb_hypgeom_sd_series_majorant(double * lm, double aA, double anu, double adl, slong K);

/* The series with the cubic kernel e^(2A s^2 + (4 nu/3) s^3) at a saddle
   close to a turning point (sd_cubic.c): the plan (the descent paths of
   the kernel from the saddle in double precision, K, r, and the ends of
   the segment Gamma_V), and the sum with its error bound E1 + E3 (the
   integral of the piece is e^(phi(w_s)) 2 (S +- err) plus the rest of
   the contour from w_s + 2 atanh(sW[0]) and w_s + 2 atanh(sW[1])).
   With dl != 0 the expansion is at a point where phi' = dl (the factor
   e^(2 dl s / (1 - s^2)) in rho, or with airy, e^(2 dl s) in the kernel):
   with A = 0 at the turning point w_0 = pi i turn_k of the symmetric
   kernel when turn = 1, in place of w_s. */
typedef struct
{
    cd A, nu, c, dl;
    int airy;                /* the Airy kernel: 2 dl s in q, not in rho */
    cd lin;                  /* the linear coefficient of q: 2 dl or 0 */
    cd shint;                /* the direction of the saddle of phi of the
                                piece from the expansion point, or 0 */
    int turn;
    slong turn_k;
    double turn_h;           /* Re phi(w_s) - Re phi(w_0) (the cancellation
                                in the sum at w_0 where it is negative) */
    cd * path[2];
    double * re[2];
    double * seg[2];
    double * ls[2];
    double * vmax[2];
    double * out0[2];
    int npath[2];
    int valley[2];
    cd dir[2];
    int iW[2];
    int imin[2];             /* the least index of the end W of Gamma_V */
    cd sW[2];
    slong K, loss;
    double r, V, logtol;
}
sdc_plan;

/* Whether the cubic series at a turning point w_0 = pi i k, with A = 0
   and rational coefficients, applies (by binary splitting, from
   SD_TURN_PREC bits, for exact real alpha, nu and phi'(w_0) of at most
   prec / 64 bits; sd_series.c). */
#define SD_TURN_PREC 2048
int _acb_hypgeom_sd_turning_ok(const sd_problem * P, slong prec);

double _acb_hypgeom_sd_cubic_cost_est(double absA, double anu, slong prec);
slong _acb_hypgeom_sd_cubic_K_est(double anu, slong prec);
double _acb_hypgeom_sd_series_cost_start(double absA, double as0, slong prec);
int _acb_hypgeom_sd_cubic_plan(sdc_plan * pl, cd A, cd nu, cd dl, int airy, cd shint, cd e, cd e0, int pair,
    double logtol, double Vmax, slong Kmax);
int _acb_hypgeom_sd_cubic_reaches(cd A, cd nu, cd e, cd e0);
void _acb_hypgeom_sd_cubic_clear(sdc_plan * pl);
slong _acb_hypgeom_sd_cubic_loss(const sdc_plan * pl, const acb_t A, const acb_t nu);
int _acb_hypgeom_sd_cubic_sum(acb_t S, mag_t err, const sdc_plan * pl, const acb_t A, const acb_t nu,
    const acb_t dl, slong prec);
/* the jet in nu (length m) of the same sum, with the error bound for
   nu in the disk of radius re (sd_cubic.c) */
int _acb_hypgeom_sd_cubic_sum_jet(acb_ptr S, mag_t err, const sdc_plan * pl, const acb_t A, const acb_t nu,
    const acb_t dl, slong m, const mag_t re, slong prec);

/* The sum of the series at a point near the saddle with phi'' = a/D,
   nu = n/D, phi' = c/D (Gaussian integers a, n, c, D > 0): step by step
   or by binary splitting (sd_rational.c) */
void _acb_hypgeom_sd_series_sum_rational(acb_t S, const fmpzi_t a, const fmpzi_t n, const fmpzi_t c,
    const fmpz_t D, slong K, slong wp, int bsplit);
/* the jet in nu (length m) of the same sum, by binary splitting over
   Z[i][e] / e^m (nu = nu_0 + e at the same point) */
void _acb_hypgeom_sd_series_sum_rational_jet(acb_ptr S, slong m, const fmpzi_t a, const fmpzi_t n, const fmpzi_t c,
    const fmpz_t D, slong K, slong wp, int bsplit);
slong _acb_hypgeom_sd_rational_height(const arf_t x);
void _acb_hypgeom_sd_series_set_rational_mode(int mode);   /* for testing */
int _acb_hypgeom_sd_rational_convergent(fmpq_t z1, const arb_t z0, const arb_t xs);

/* The cost of the quadrature along the two descent paths of a saddle
   with the given number of bits in the arithmetic (microseconds on a
   typical machine). */
double _acb_hypgeom_sd_quad_cost(double bits);

/* Taylor chords (sd_chord.c): the integral of exp(phi(w) - c) along a
   straight chord [w_a, w_b] by a power series at its midpoint, with a
   local Gaussian, exponential or no kernel; planned in double precision
   (0 if no plan within the precision wpmax), then rigorous in ball
   arithmetic for the plan (the error of the truncation included). */
typedef struct
{
    int flip;                /* in -w (beta e^(-w) the larger exponential) */
    int mode;                /* 0: quadratic kernel, 1: linear, 2: none */
    slong K;                 /* terms */
    slong wp;                /* working precision */
    double rho;              /* radius of the Cauchy majorant in y */
    double lM;               /* estimate of log max |g| on |y| = rho */
    double logtol;           /* the tolerance (relative to e^c) */
    double cost;             /* estimate */
}
sd_chord_plan;

int _acb_hypgeom_sd_chord_plan(sd_chord_plan * pl, cd al, cd be, cd nu, cd c, cd wa, cd wb,
    double logtol, slong wpmax);
int _acb_hypgeom_sd_chord_integral(acb_t res, const sd_chord_plan * pl, const acb_t alpha, int sym,
    const acb_t nu, const acb_t wa, const acb_t wb, const acb_t cc);

/* By binary splitting, for exact data as Gaussian rationals (pairs of
   fmpq): alpha, nu, the centre zeta = e^(w_c) with w_c = Log zeta + 2 pi i m,
   and the ends x = e^w (plain mode; the plan from _acb_hypgeom_sd_chord_plan_bs with
   the doubles of the same points); the error of the truncation below
   about e^logtol relative to e^c. */
int _acb_hypgeom_sd_chord_plan_bs(sd_chord_plan * pl, cd al, cd be, cd nu, cd c, cd wa, cd wb,
    double logtol, slong wpmax);
int _acb_hypgeom_sd_chord_bs_integral(acb_t res, const sd_chord_plan * pl, const fmpq * alpha, int sym,
    const fmpq * nu, const fmpq * zeta, slong m, const fmpq * xa, const fmpq * xb,
    const acb_t cc, double logtol, slong prec);

#ifdef __cplusplus
}
#endif

#endif
