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
#include "acb_calc.h"
#include "acb_calc/impl.h"

double
_acb_calc_gl_nodes_est(double * bestX, const double * Xs, slong nX,
    double (* logM)(double X, void * data), void * data,
    double logh, double logtol, double slack, int stop)
{
    double best = INFINITY;
    slong ix;

    for (ix = 0; ix < nX; ix++)
    {
        double X = Xs[ix], rho = X + sqrt(X * X - 1.0), l, need;

        l = logM(X, data);
        if (isnan(l))
            break;

        /* (2n - 1) log rho >= log(64/15) + log M + log h - log(rho - 1) - logtol */
        need = log(64.0 / 15.0) + l + logh - log(rho - 1.0) - logtol + slack;
        need = 0.5 * (need / log(rho) + 1.0);

        if (need < best)
        {
            best = need;
            *bestX = X;
        }
        else if (stop == 2 || (stop == 1 && need > 1.5 * best + 2.0))
        {
            break;
        }
    }

    return best;
}

int
_acb_calc_gl_rule_index(double n, int imax)
{
    int i;

    for (i = 0; i <= imax; i++)
        if (_acb_calc_gl_steps[i] >= n)
            return i;

    return -1;
}
