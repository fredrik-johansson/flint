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
    The forward recurrence of pfq_sum_dfloat.c (see there), written once
    for real balls and complex disks.  The including file defines
    PFQ_D2_FUNC (the name), PFQ_D2_T (the ball type), PFQ_D2(op) (its
    operations set_acb, add_k, mul, add, is_exact_zero, head_zero, exp,
    small, scale, finish) and PFQ_D2_ONE, PFQ_D2_ZERO.
*/

static int
PFQ_D2_FUNC(acb_t s, acb_t t, acb_srcptr a, slong p, acb_srcptr b,
    slong q, const acb_t z, slong n, slong prec)
{
    PFQ_D2_T A[_ACB_HYPGEOM_PFQ_SUM_DFLOAT_MAX], B[_ACB_HYPGEOM_PFQ_SUM_DFLOAT_MAX], Z;
    PFQ_D2_T N, U, D, u, v, w;
    slong i, k, e, E1 = 0, E2 = 0;
    int tpole = 0;

    for (i = 0; i < p; i++)
        PFQ_D2(set_acb)(A + i, a + i);
    for (i = 0; i < q; i++)
        PFQ_D2(set_acb)(B + i, b + i);
    PFQ_D2(set_acb)(&Z, z);

    if (!(Z.r <= 1e300) || (!PFQ_D2(head_zero)(&Z) && !EXP_OK(PFQ_D2(exp)(&Z))))
        return 0;

    PFQ_D2_ONE(N);
    PFQ_D2_ZERO(U);
    PFQ_D2_ONE(D);

    for (k = 0; k < n; k++)
    {
        double kd = (double) k;

        u = Z;
        for (i = 0; i < p; i++)
        {
            PFQ_D2(add_k)(&w, A + i, kd);
            PFQ_D2(mul)(&u, &u, &w);
        }

        if (q > 0)
        {
            PFQ_D2(add_k)(&v, B + 0, kd);
            for (i = 1; i < q; i++)
            {
                PFQ_D2(add_k)(&w, B + i, kd);
                PFQ_D2(mul)(&v, &v, &w);
            }
        }
        else
        {
            PFQ_D2_ONE(v);
        }

        if ((!PFQ_D2(head_zero)(&u) && !EXP_OK(PFQ_D2(exp)(&u)))
            || (!PFQ_D2(head_zero)(&v) && !EXP_OK(PFQ_D2(exp)(&v))))
            return 0;

        /* (an exactly vanishing factor terminates the series: the
           remaining terms are zero, and the denominators which might
           vanish later are not taken; as acb_hypgeom_pfq_sum_forward) */
        if (PFQ_D2(is_exact_zero)(&u))
        {
            /* (a denominator vanishing at the same step, as for a = b =
               -m: the forward recurrence gives an indeterminate result;
               declined) */
            if (PFQ_D2(small)(&v))
                return 0;

            PFQ_D2(add)(&w, &U, &N);
            U = w;
            PFQ_D2_ZERO(N);
            break;
        }

        /* (a denominator which may vanish: at the last step only the
           next term has the pole, which is then indeterminate; before,
           declined) */
        if (PFQ_D2(small)(&v))
        {
            if (k < n - 1)
                return 0;
            PFQ_D2(add)(&w, &U, &N);
            U = w;
            tpole = 1;
            break;
        }

        PFQ_D2(add)(&w, &U, &N);
        PFQ_D2(mul)(&U, &w, &v);
        PFQ_D2(mul)(&N, &N, &u);
        PFQ_D2(mul)(&D, &D, &v);

        e = FLINT_MAX(PFQ_D2(exp)(&U), PFQ_D2(exp)(&N));
        if (e > 500 || (e < -500 && e > -1022))
        {
            PFQ_D2(scale)(&N, e);
            PFQ_D2(scale)(&U, e);
            E1 += e;
        }

        e = PFQ_D2(exp)(&D);
        if (e > 500 || (e < -500 && e > -1022))
        {
            PFQ_D2(scale)(&D, e);
            E2 += e;
        }

        if (!(N.r <= 1e300) || !(U.r <= 1e300) || !(D.r <= 1e300))
            return 0;
    }

    /* (U and N carry the scale 2^E1, D the scale 2^E2) */
    PFQ_D2(finish)(s, t, &U, &N, &D, E1 - E2, prec);
    if (tpole)
        acb_indeterminate(t);

    return 1;
}
