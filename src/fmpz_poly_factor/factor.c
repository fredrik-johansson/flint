/*
    Copyright (C) 2011 Andy Novocin
    Copyright (C) 2011 Sebastian Pancratz
    Copyright (C) 2026 Fredrik Johansson
    Copyright (C) 2026 Xuda Ye
    Copyright (C) 2026 Zhihan Zhang

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fpf_prof.h"
#include "thread_support.h"
#include <stdlib.h>
#include "fmpz.h"
#include "fmpz_poly.h"
#include "fmpz_poly_factor.h"

static void fmpz_poly_factor_deflation(fmpz_poly_factor_t fac,
                                       const fmpz_poly_t G, int deflation);

#define INFLATION_DIRECT_DEGREE 128

static void _fmpz_poly_factor_inflation(fmpz_poly_factor_t fac,
                                        const fmpz_poly_t T, ulong d,
                                        slong exp);

/* experimental: the inflations of independent factors in parallel */
typedef struct
{
    const fmpz_poly_struct * polys;
    const slong * exps;
    slong eslope;
    ulong d;
    fmpz_poly_factor_struct * out;
}
_infl_par_arg;

static void
_infl_par_worker(slong i, void * varg)
{
    _infl_par_arg * a = varg;
    _fmpz_poly_factor_inflation(a->out + i, a->polys + i, a->d, a->eslope * a->exps[i]);
}

static void
_fmpz_poly_factor_inflation_many(fmpz_poly_factor_t fac, const fmpz_poly_struct * polys,
                                 const slong * exps, slong num, ulong d, slong eslope)
{
    slong i, j;

    if (num >= 2 && flint_get_num_threads() > 1 && !getenv("FPF_NO_PARINFL"))
    {
        _infl_par_arg arg;
        fmpz_poly_factor_struct * out = flint_malloc(num * sizeof(fmpz_poly_factor_struct));
        for (i = 0; i < num; i++)
            fmpz_poly_factor_init(out + i);
        arg.polys = polys;
        arg.exps = exps;
        arg.eslope = eslope;
        arg.d = d;
        arg.out = out;
        flint_parallel_do(_infl_par_worker, &arg, num, 0, FLINT_PARALLEL_DYNAMIC);
        for (i = 0; i < num; i++)
        {
            for (j = 0; j < out[i].num; j++)
                fmpz_poly_factor_insert(fac, out[i].p + j, out[i].exp[j]);
            fmpz_poly_factor_clear(out + i);
        }
        flint_free(out);
    }
    else
    {
        for (i = 0; i < num; i++)
            _fmpz_poly_factor_inflation(fac, polys + i, d, eslope * exps[i]);
    }
}


static ulong
_smallest_prime_factor(ulong d)
{
    ulong t;
    if (d % 2 == 0)
        return 2;
    for (t = 3; t * t <= d; t += 2)
        if (d % t == 0)
            return t;
    return d;
}

/*
    Append the factorisation of T(x^d), with outer multiplicity exp, to fac,
    where T is irreducible over Q, primitive with positive leading
    coefficient.  Chains over the prime factors p of d via
    T(x^d) = U(x^(d/p)) with U = T(x^p): each prime step is either certified
    irreducible by _fmpz_poly_factor_inflation_is_irreducible_capelli
    (in which case no factorisation
    is performed at all) or handled by the generic machinery at degree
    p*deg(T), which is never larger, and usually much smaller, than the
    single call at degree d*deg(T) it replaces.
*/
static void
_fmpz_poly_factor_inflation(fmpz_poly_factor_t fac, const fmpz_poly_t T,
                            ulong d, slong exp)
{
    ulong p;
    fmpz_poly_t U;

    if (d == 1)
    {
        fmpz_poly_factor_insert(fac, T, exp);
        return;
    }

    /* T(0) != 0 is guaranteed: fmpz_poly_factor_deflation strips powers
       of x before deflating, and factors of U = T(x^p) with U(0) != 0
       again have nonzero constant term, so the invariant persists through
       the recursion below. */

    /* small total degree: factor T(x^d) directly; one modular
       factorisation and one lift are cheaper than the prime-by-prime
       Capelli tests and the factorisations in between */
    if (fmpz_poly_degree(T) * (slong) d <= INFLATION_DIRECT_DEGREE)
    {
        slong i;
        fmpz_poly_factor_t ufac;

        fmpz_poly_init(U);
        fmpz_poly_inflate(U, T, d);
        fmpz_poly_factor_init(ufac);
        fmpz_poly_factor_deflation(ufac, U, 0);
        for (i = 0; i < ufac->num; i++)
            fmpz_poly_factor_insert(fac, ufac->p + i, exp * ufac->exp[i]);
        fmpz_poly_factor_clear(ufac);
        fmpz_poly_clear(U);
        return;
    }

    p = _smallest_prime_factor(d);

    fmpz_poly_init(U);
    fmpz_poly_inflate(U, T, p);

    int capelli_ok;
#ifdef FPF_PROF
    double fpf_c0 = fpf_now();
#endif
    capelli_ok = getenv("FPF_NO_CAPELLI") ? 0 : _fmpz_poly_factor_inflation_is_irreducible_capelli(T, p);
#ifdef FPF_PROF
    if (getenv("FPF_TRACE"))
        flint_printf("  [capelli] deg %wd p %wu: %d, %.2f ms\n", fmpz_poly_degree(T), p, capelli_ok, 1e3 * (fpf_now() - fpf_c0));
#endif
    if (capelli_ok)
    {
        /* U = T(x^p) is certified irreducible */
        _fmpz_poly_factor_inflation(fac, U, d / p, exp);
    }
    else
    {
        slong i;
        fmpz_poly_factor_t ufac;

        fmpz_poly_factor_init(ufac);
        fmpz_poly_factor_deflation(ufac, U, 0);

        _fmpz_poly_factor_inflation_many(fac, ufac->p, ufac->exp, ufac->num, d / p, exp);

        fmpz_poly_factor_clear(ufac);
    }

    fmpz_poly_clear(U);
}

static void fmpz_poly_factor_deflation(fmpz_poly_factor_t fac, const fmpz_poly_t G, int deflation)
{
    const slong lenG = G->length;
    fmpz_poly_t g;

    fac->num = 0;

    if (lenG <= 1)
    {
        if (lenG < 1)
            fmpz_zero(&fac->c);
        else
            fmpz_set(&fac->c, G->coeffs + 0);
        return;
    }

    fmpz_poly_init(g);

    if (lenG < 5)
    {
        fmpz_poly_content(&fac->c, G);
        if (fmpz_sgn(fmpz_poly_lead(G)) < 0)
            fmpz_neg(&fac->c, &fac->c);
        fmpz_poly_scalar_divexact_fmpz(g, G, &fac->c);

        if (lenG < 3)
            fmpz_poly_factor_insert(fac, g, 1);
        else if (lenG == 3)
            _fmpz_poly_factor_quadratic(fac, g, 1);
        else
            _fmpz_poly_factor_cubic(fac, g, 1);
    }
    else
    {
        slong i, j, k, d;
        fmpz_poly_factor_t sq_fr_fac;

        /* Does a presearch for a factor of form x^k */
        for (k = 0; fmpz_is_zero(G->coeffs + k); k++) ;

        if (k != 0)
        {
            fmpz_poly_t t;

            fmpz_poly_init(t);
            fmpz_poly_set_coeff_ui(t, 1, 1);
            fmpz_poly_factor_insert(fac, t, k);
            fmpz_poly_clear(t);
        }

        fmpz_poly_shift_right(g, G, k);

        int rs;
        FPF_BEGIN(FPF_RADSUM);
        rs = (fmpz_is_one(fmpz_poly_lead(g)) && _fmpz_poly_factor_is_radical_sum(g));
        FPF_END(FPF_RADSUM);
        if (rs)
        {
            /* certified irreducible (translated Swinnerton-Dyer type) */
            fmpz_one(&fac->c);
            fmpz_poly_factor_insert(fac, g, 1);
        }
        else if (deflation && (d = fmpz_poly_deflation(G)) > 1)
        {
            fmpz_poly_factor_t gfac;
            fmpz_poly_factor_init(gfac);

            fmpz_poly_deflate(g, g, d);
            fmpz_poly_factor(gfac, g);
            fmpz_set(&fac->c, &gfac->c);

            /* Each gfac->p + i is irreducible; factor its inflation by
               chained Capelli certification instead of refactoring
               (gfac->p + i)(x^d) from scratch. */
            _fmpz_poly_factor_inflation_many(fac, gfac->p, gfac->exp, gfac->num, (ulong) d, 1);

            fmpz_poly_factor_clear(gfac);
        }
        else
        {
            /* Could make other tests for x-1 or simple things
               maybe take advantage of the composition algorithm */
            int sqf;
            FPF_BEGIN(FPF_SQFREE);
            sqf = _fmpz_poly_factor_squarefree_by_prime(g);
            FPF_END(FPF_SQFREE);
            if (sqf)
            {
                /* certified squarefree: skip the integer squarefree
                   decomposition, only remove the content */
                fmpz_poly_t h;
                fmpz_poly_init(h);
                fmpz_poly_content(&fac->c, g);
                if (fmpz_sgn(fmpz_poly_lead(g)) < 0)
                    fmpz_neg(&fac->c, &fac->c);
                fmpz_poly_scalar_divexact_fmpz(h, g, &fac->c);
                _fmpz_poly_factor_zassenhaus(fac, 1, h, 8, 1);
                fmpz_poly_clear(h);
            }
            else
            {
                fmpz_poly_factor_init(sq_fr_fac);
                fmpz_poly_factor_squarefree(sq_fr_fac, g);

                fmpz_set(&fac->c, &sq_fr_fac->c);

                /* Factor each square-free part */
                for (j = 0; j < sq_fr_fac->num; j++)
                {
                    _fmpz_poly_factor_zassenhaus(fac, sq_fr_fac->exp[j],
                                                           sq_fr_fac->p + j, 8, 1);
                }

                fmpz_poly_factor_clear(sq_fr_fac);
            }
        }
    }
    fmpz_poly_clear(g);
}

void fmpz_poly_factor(fmpz_poly_factor_t fac, const fmpz_poly_t G)
{
    FPF_BEGIN(FPF_TOTAL);
    fmpz_poly_factor_deflation(fac, G, 1);
    FPF_END(FPF_TOTAL);
}
