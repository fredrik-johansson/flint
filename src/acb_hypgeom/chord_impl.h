/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Private helpers of the Taylor chords (sd_chord.c, exp_log_chord.c):
   the simulations of the recurrences in double precision with binary
   exponents, and the precision of a step from its weight. */

#ifndef ACB_HYPGEOM_CHORD_IMPL_H
#define ACB_HYPGEOM_CHORD_IMPL_H

#include <math.h>
#include "acb.h"
#include "acb_hypgeom/sd.h"

/* complex doubles with a separate binary exponent, for the simulations
   of the recurrences in the plan: m 2^e, max(|Re m|, |Im m|) in [1/2, 1)
   (or e = SDT_ZE for zero); logs to about half a bit */
typedef struct { cd m; slong e; } sdt_x;

#define SDT_ZE (-(WORD(1) << 40))

static inline sdt_x
sdt_x_make(cd m, slong e)
{
    sdt_x r;
    double mx = FLINT_MAX(fabs(m.re), fabs(m.im));
    int ex;
    if (!(mx > 0.0) || !(mx < INFINITY))
    {
        r.m = cd_make(0.0, 0.0);
        r.e = SDT_ZE;
        return r;
    }
    frexp(mx, &ex);
    r.m = cd_make(ldexp(m.re, -ex), ldexp(m.im, -ex));
    r.e = e + ex;
    return r;
}

static inline sdt_x
sdt_x_scale(sdt_x x, cd c)
{
    if (x.e == SDT_ZE)
        return x;
    return sdt_x_make(cd_mul(x.m, c), x.e);
}

static inline double
sdt_x_log(sdt_x x)
{
    double mx;
    if (x.e == SDT_ZE)
        return -INFINITY;
    mx = FLINT_MAX(fabs(x.m.re), fabs(x.m.im));
    /* (log2 mx ~ 2 (mx - 1), mx in [1/2, 1)) */
    return (x.e + 2.0 * (mx - 1.0)) * SD_LN2;
}

/* sum of c_i x_i */
static inline sdt_x
sdt_x_lin(int n, const cd * c, const sdt_x * x)
{
    slong emax = SDT_ZE;
    cd s = cd_make(0.0, 0.0);
    int i;
    for (i = 0; i < n; i++)
        if (x[i].e > emax && (c[i].re != 0.0 || c[i].im != 0.0))
            emax = x[i].e;
    if (emax == SDT_ZE)
        return sdt_x_make(cd_make(0.0, 0.0), 0);
    for (i = 0; i < n; i++)
        if (x[i].e != SDT_ZE && x[i].e - emax > -1000)
        {
            cd t = cd_mul(c[i], x[i].m);
            s = cd_add(s, cd_make(ldexp(t.re, x[i].e - emax), ldexp(t.im, x[i].e - emax)));
        }
    return sdt_x_make(s, emax);
}

/* log x, x > 0, to about half a bit */
static inline double
sdt_flog(double x)
{
    int ex;
    double m = frexp(x, &ex);
    return (ex + 2.0 * (m - 1.0)) * SD_LN2;
}

/* max_i log |c_i x_i| */
static inline double
sdt_x_maxlog(int n, const cd * c, const sdt_x * x)
{
    double v = -INFINITY, ac;
    int i;
    for (i = 0; i < n; i++)
    {
        ac = FLINT_MAX(fabs(c[i].re), fabs(c[i].im));
        if (ac > 0.0)
            v = fmax(v, sdt_flog(ac) + sdt_x_log(x[i]));
    }
    return v;
}

/* log2 |x| (very negative for 0) */
static inline double
sdt_acb_log2(const acb_t x)
{
    mag_t m;
    double r;
    mag_init(m);
    acb_get_mag(m, x);
    r = mag_is_zero(m) ? -1e300 : mag_get_d_log2_approx(m);
    mag_clear(m);
    return r;
}

/* the precision for a quantity of size 2^lx whose rounding error reaches
   the result with weight 2^lw, the result needing 2^-lc absolute */
static inline slong
sdt_step_prec(double lx, double lw, double lc, slong wp)
{
    double p = lx + lw + lc;
    if (!(p < (double) wp))
        return wp;
    return FLINT_MAX((slong) p, 64);
}

static inline cd
sdt_acb_get_cd(const acb_t x)
{
    return cd_make(arf_get_d(arb_midref(acb_realref(x)), ARF_RND_NEAR),
                   arf_get_d(arb_midref(acb_imagref(x)), ARF_RND_NEAR));
}

#endif
