/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "test_helpers.h"
#include "fmpz_vec.h"
#include "fmpz_mat.h"
#include "thread_support.h"
#include "acb.h"
#include "acb_poly.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

/* random leaves (entries of s m (d + 1) d integers each, and q), with
   the scalar leaf for m = 1 */
typedef struct
{
    slong d, m, s, N;
    fmpz * all;
    fmpz * q;
}
tbr_ctx;

static void
tbr_leaf_jet(fmpz * c, fmpz_t qr, fmpz_t qi, slong k, const void * vctx)
{
    const tbr_ctx * t = vctx;
    slong L = t->s * t->m * (t->d + 1) * t->d;

    _fmpz_vec_set(c, t->all + k * L, L);
    fmpz_set(qr, t->q + 2 * k);
    if (qi != NULL)
        fmpz_set(qi, t->q + 2 * k + 1);
}

static void
tbr_leaf(fmpz_mat_t Tr, fmpz_mat_t Ti, fmpz_t qr, fmpz_t qi, slong k, const void * vctx)
{
    const tbr_ctx * t = vctx;
    slong L = t->s * t->m * (t->d + 1) * t->d, i, j;

    for (i = 0; i <= t->d; i++)
        for (j = 0; j < t->d; j++)
        {
            const fmpz * e = _ARB_HYPGEOM_BSPLIT_JET_ENTRY(t->all + k * L, t->d, t->m, t->s, 0, i, j);
            fmpz_set(fmpz_mat_entry(Tr, i, j), e);
            if (Ti != NULL)
                fmpz_set(fmpz_mat_entry(Ti, i, j), e + 1);
        }
    fmpz_set(qr, t->q + 2 * k);
    if (qi != NULL)
        fmpz_set(qi, t->q + 2 * k + 1);
}

/* The chunked binary splitting of bsplit_rec.c, scalar and jets (all the
   product branches: classical, dense, packed; real and Gaussian entries
   and denominators; threads), against the steps in power series
   arithmetic at a higher precision. */
TEST_FUNCTION_START(_arb_hypgeom_bsplit_rec, state)
{
    slong iter;

    for (iter = 0; iter < 200 * 0.1 * flint_test_multiplier(); iter++)
    {
        tbr_ctx t;
        _arb_hypgeom_bsplit_rec_struct rec;
        slong L, i, j, k, u, prec, refprec, bits;
        int cplx, qc, sparse, scalar, ok;
        acb_ptr X, S, X2, S2;
        acb_poly_struct * P, * Pn;
        acb_poly_t Ps, a, tmp;
        acb_t Q, q, e0;

        cplx = n_randint(state, 2);
        qc = cplx && n_randint(state, 2);
        sparse = n_randint(state, 2);
        t.d = 1 + n_randint(state, 4);
        t.m = 1 + n_randint(state, 6);
        t.s = cplx ? 2 : 1;
        scalar = (t.m == 1) && n_randint(state, 2);

        switch (n_randint(state, 4))
        {
            case 0: bits = 5 + n_randint(state, 30); t.N = 1 + n_randint(state, 200); prec = 64 + n_randint(state, 2000); break;
            case 1: bits = 200 + n_randint(state, 600); t.N = 1 + n_randint(state, 60); prec = 20000 + n_randint(state, 20000); break;
            case 2: bits = 3 + n_randint(state, 10); t.N = 1 + n_randint(state, 1500); prec = 5000 + n_randint(state, 10000); break;
            default: bits = 3000 + n_randint(state, 3000); t.N = 1 + n_randint(state, 12); prec = 20000 + n_randint(state, 20000); break;
        }

        L = t.s * t.m * (t.d + 1) * t.d;
        t.all = _fmpz_vec_init(L * t.N);
        t.q = _fmpz_vec_init(2 * t.N);
        for (k = 0; k < t.N; k++)
        {
            slong b = bits + (n_randint(state, 3) == 0 ? FLINT_BIT_COUNT(k + 1) : 0);
            for (i = 0; i < L; i++)
                if (!sparse || n_randint(state, 3) == 0)
                    fmpz_randtest(t.all + k * L + i, state, b);
            fmpz_randtest_not_zero(t.q + 2 * k, state, b);
            if (qc)
                fmpz_randtest(t.q + 2 * k + 1, state, b);
        }

        rec.d = t.d;
        rec.complex = cplx;
        rec.qcomplex = qc;
        rec.sparse = n_randint(state, 2);
        rec.chunk_min = n_randint(state, 40);
        rec.chunk_frac = 0.1 + 0.1 * n_randint(state, 9);
        rec.par_bits = n_randint(state, 2) ? 0 : 100 + n_randint(state, 100000);
        rec.leaf = tbr_leaf;
        rec.ctx = &t;
        rec.state_prec = NULL;
        rec.pctx = NULL;
        rec.m = t.m;
        rec.leaf_jet = tbr_leaf_jet;

        if (n_randint(state, 4) == 0)
            flint_set_num_threads(2);

        X = _acb_vec_init(t.d * t.m);
        S = _acb_vec_init(t.m);
        X2 = _acb_vec_init(t.d * t.m);
        S2 = _acb_vec_init(t.m);
        for (i = 0; i < t.d * t.m; i++)
        {
            acb_randtest(X + i, state, prec, 5);
            if (!cplx)
                arb_zero(acb_imagref(X + i));
        }
        for (i = 0; i < t.m; i++)
        {
            acb_randtest(S + i, state, prec, 5);
            if (!cplx)
                arb_zero(acb_imagref(S + i));
        }

        /* the reference, step by step */
        refprec = prec + 64;
        P = flint_malloc(sizeof(acb_poly_struct) * t.d);
        Pn = flint_malloc(sizeof(acb_poly_struct) * t.d);
        for (i = 0; i < t.d; i++)
        {
            acb_poly_init(P + i);
            acb_poly_init(Pn + i);
            for (u = 0; u < t.m; u++)
                acb_poly_set_coeff_acb(P + i, u, X + i * t.m + u);
        }
        acb_poly_init(Ps); acb_poly_init(a); acb_poly_init(tmp);
        acb_init(Q); acb_init(q); acb_init(e0);
        acb_one(Q);
        for (u = 0; u < t.m; u++)
            acb_poly_set_coeff_acb(Ps, u, S + u);
        for (k = 0; k < t.N; k++)
        {
            acb_set_fmpz_fmpz(q, t.q + 2 * k, t.q + 2 * k + 1);
            if (!qc)
                arb_zero(acb_imagref(q));
            acb_poly_scalar_mul(Ps, Ps, q, refprec);
            for (i = 0; i <= t.d; i++)
            {
                if (i < t.d)
                    acb_poly_zero(Pn + i);
                for (j = 0; j < t.d; j++)
                {
                    acb_poly_zero(a);
                    for (u = 0; u < t.m; u++)
                    {
                        const fmpz * e = _ARB_HYPGEOM_BSPLIT_JET_ENTRY(t.all + k * L, t.d, t.m, t.s, u, i, j);
                        arb_set_fmpz(acb_realref(e0), e);
                        if (cplx)
                            arb_set_fmpz(acb_imagref(e0), e + 1);
                        else
                            arb_zero(acb_imagref(e0));
                        acb_poly_set_coeff_acb(a, u, e0);
                    }
                    acb_poly_mullow(tmp, a, P + j, t.m, refprec);
                    if (i < t.d)
                        acb_poly_add(Pn + i, Pn + i, tmp, refprec);
                    else
                        acb_poly_add(Ps, Ps, tmp, refprec);
                }
            }
            for (i = 0; i < t.d; i++)
                acb_poly_swap(P + i, Pn + i);
            acb_mul(Q, Q, q, refprec);
        }
        acb_inv(Q, Q, refprec);
        for (i = 0; i < t.d; i++)
        {
            acb_poly_scalar_mul(P + i, P + i, Q, refprec);
            for (u = 0; u < t.m; u++)
                acb_poly_get_coeff_acb(X2 + i * t.m + u, P + i, u);
        }
        acb_poly_scalar_mul(Ps, Ps, Q, refprec);
        for (u = 0; u < t.m; u++)
            acb_poly_get_coeff_acb(S2 + u, Ps, u);

        if (scalar && (cplx || n_randint(state, 2)))
        {
            _arb_hypgeom_bsplit_rec_eval_acb(X, S, &rec, t.N, prec);
        }
        else if (scalar)
        {
            arb_ptr x = _arb_vec_init(t.d);
            arb_t s;
            arb_init(s);
            for (i = 0; i < t.d; i++)
                arb_set(x + i, acb_realref(X + i));
            arb_set(s, acb_realref(S));
            _arb_hypgeom_bsplit_rec_eval(x, s, &rec, t.N, prec);
            for (i = 0; i < t.d; i++)
                acb_set_arb(X + i, x + i);
            acb_set_arb(S, s);
            _arb_vec_clear(x, t.d);
            arb_clear(s);
        }
        else if (cplx || n_randint(state, 2))
        {
            _arb_hypgeom_bsplit_rec_jet_eval_acb(X, S, &rec, t.N, prec);
        }
        else
        {
            arb_ptr x = _arb_vec_init(t.d * t.m), s = _arb_vec_init(t.m);
            for (i = 0; i < t.d * t.m; i++)
                arb_set(x + i, acb_realref(X + i));
            for (i = 0; i < t.m; i++)
                arb_set(s + i, acb_realref(S + i));
            _arb_hypgeom_bsplit_rec_jet_eval(x, s, &rec, t.N, prec);
            for (i = 0; i < t.d * t.m; i++)
                acb_set_arb(X + i, x + i);
            for (i = 0; i < t.m; i++)
                acb_set_arb(S + i, s + i);
            _arb_vec_clear(x, t.d * t.m);
            _arb_vec_clear(s, t.m);
        }

        ok = 1;
        for (i = 0; i < t.d * t.m; i++)
            ok = ok && acb_overlaps(X + i, X2 + i);
        for (i = 0; i < t.m; i++)
            ok = ok && acb_overlaps(S + i, S2 + i);

        if (!ok)
        {
            flint_printf("FAIL: d = %wd, m = %wd, complex = %d, qcomplex = %d, sparse = %d, N = %wd, prec = %wd, scalar = %d\n\n",
                t.d, t.m, cplx, qc, rec.sparse, t.N, prec, scalar);
            flint_abort();
        }

        flint_set_num_threads(1);

        for (i = 0; i < t.d; i++)
        {
            acb_poly_clear(P + i);
            acb_poly_clear(Pn + i);
        }
        flint_free(P);
        flint_free(Pn);
        acb_poly_clear(Ps); acb_poly_clear(a); acb_poly_clear(tmp);
        acb_clear(Q); acb_clear(q); acb_clear(e0);
        _acb_vec_clear(X, t.d * t.m);
        _acb_vec_clear(S, t.m);
        _acb_vec_clear(X2, t.d * t.m);
        _acb_vec_clear(S2, t.m);
        _fmpz_vec_clear(t.all, L * t.N);
        _fmpz_vec_clear(t.q, 2 * t.N);
    }

    TEST_FUNCTION_END(state);
}
