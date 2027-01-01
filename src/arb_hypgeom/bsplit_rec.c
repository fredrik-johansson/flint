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
    Binary splitting for the sums of linear recurrences with integer or
    Gaussian integer coefficients, as in the saddle-point series (the
    Gamma function at large rational arguments, the rational points and
    the cubic kernel of the steepest-descent engine): a step k maps the
    state X (d entries) and the sum S to

        (X, S) -> (A_k X, q_k S + c_k X) / q_k,

    with T_k = [A_k; c_k] a (d + 1) x d matrix and q_k != 0.  Nodes are the
    exact products (T = [A2 A1; c2 A1 + q2 c1], q = q1 q2) over chunks of
    steps of about chunk_frac times the working precision in bits, which
    are applied to the state in ball arithmetic; the denominators are
    divided out at the end.
*/

#include "fmpz.h"
#include "fmpz_mat.h"
#include "fmpzi.h"
#include "thread_support.h"
#include "acb.h"
#include "arb_hypgeom.h"
#include "arb_hypgeom/impl.h"

/* the classical product, skipping zero entries (the leaf matrices of the
   recurrences are sparse, and so are the products low in the tree) */
static void
_fmpz_mat_mul_sparse(fmpz_mat_t C, const fmpz_mat_t A, const fmpz_mat_t B)
{
    slong i, j, k, n = fmpz_mat_ncols(A);

    for (i = 0; i < fmpz_mat_nrows(A); i++)
        for (j = 0; j < fmpz_mat_ncols(B); j++)
        {
            fmpz * c = fmpz_mat_entry(C, i, j);
            fmpz_zero(c);
            for (k = 0; k < n; k++)
            {
                const fmpz * x = fmpz_mat_entry(A, i, k);
                const fmpz * y = fmpz_mat_entry(B, k, j);
                if (!fmpz_is_zero(x) && !fmpz_is_zero(y))
                    fmpz_addmul(c, x, y);
            }
        }
}

void
_arb_hypgeom_bsplit_mat_mul(fmpz_mat_t C, const fmpz_mat_t A, const fmpz_mat_t B, int sparse)
{
    if (FLINT_MIN(FLINT_ABS(fmpz_mat_max_bits(A)), FLINT_ABS(fmpz_mat_max_bits(B))) >= ARB_HYPGEOM_BSPLIT_FFT_BITS
        && fmpz_mat_mul_fft_small(C, A, B))
        return;

    if (sparse)
        _fmpz_mat_mul_sparse(C, A, B);
    else
        fmpz_mat_mul(C, A, B);
}

typedef struct
{
    fmpz_mat_t Tr, Ti;   /* (d + 1) x d; Ti only for Gaussian entries */
    fmpz_t qr, qi;
}
bsr_node;

static void
bsr_node_init(bsr_node * N, const _arb_hypgeom_bsplit_rec_struct * rec)
{
    fmpz_mat_init(N->Tr, rec->d + 1, rec->d);
    fmpz_mat_init(N->Ti, rec->complex ? rec->d + 1 : 0, rec->complex ? rec->d : 0);
    fmpz_init(N->qr);
    fmpz_init(N->qi);
}

static void
bsr_node_clear(bsr_node * N)
{
    fmpz_mat_clear(N->Tr);
    fmpz_mat_clear(N->Ti);
    fmpz_clear(N->qr);
    fmpz_clear(N->qi);
}

static void
bsr_node_swap(bsr_node * N1, bsr_node * N2)
{
    fmpz_mat_swap(N1->Tr, N2->Tr);
    fmpz_mat_swap(N1->Ti, N2->Ti);
    fmpz_swap(N1->qr, N2->qr);
    fmpz_swap(N1->qi, N2->qi);
}

static void
bsr_leaf(bsr_node * N, slong k, const _arb_hypgeom_bsplit_rec_struct * rec)
{
    fmpz_mat_zero(N->Tr);
    if (rec->complex)
        fmpz_mat_zero(N->Ti);
    fmpz_zero(N->qi);
    rec->leaf(N->Tr, rec->complex ? N->Ti : NULL, N->qr, rec->qcomplex ? N->qi : NULL, k, rec->ctx);
}

/* (Pr + i Pi) = (Ar + i Ai)(Br + i Bi), classically, skipping zero parts
   (below the FFT threshold, where the entries are small and the matrices
   sparse: the sums of the three-product form would fill them) */
static void
bsr_mat_mul_gauss_classical(fmpz_mat_t Pr, fmpz_mat_t Pi, const fmpz_mat_t Ar, const fmpz_mat_t Ai,
    const fmpz_mat_t Br, const fmpz_mat_t Bi)
{
    slong i, j, k, n = fmpz_mat_ncols(Ar);
    fmpzi_t t;

    fmpzi_init(t);
    for (i = 0; i < fmpz_mat_nrows(Ar); i++)
        for (j = 0; j < fmpz_mat_ncols(Br); j++)
        {
            fmpz * re = fmpz_mat_entry(Pr, i, j);
            fmpz * im = fmpz_mat_entry(Pi, i, j);
            fmpz_zero(re);
            fmpz_zero(im);
            for (k = 0; k < n; k++)
            {
                const fmpz * ar = fmpz_mat_entry(Ar, i, k);
                const fmpz * ai = fmpz_mat_entry(Ai, i, k);
                const fmpz * br = fmpz_mat_entry(Br, k, j);
                const fmpz * bi = fmpz_mat_entry(Bi, k, j);

                if (!fmpz_is_zero(ar) && !fmpz_is_zero(ai) && !fmpz_is_zero(br) && !fmpz_is_zero(bi))
                {
                    /* both Gaussian: the complex product of fmpzi (shallow
                       copies of the entries, read only) */
                    fmpzi_struct x, y;
                    x.a = *ar; x.b = *ai;
                    y.a = *br; y.b = *bi;
                    fmpzi_mul(t, &x, &y);
                    fmpz_add(re, re, fmpzi_realref(t));
                    fmpz_add(im, im, fmpzi_imagref(t));
                    continue;
                }
                if (!fmpz_is_zero(ar))
                {
                    if (!fmpz_is_zero(br))
                        fmpz_addmul(re, ar, br);
                    if (!fmpz_is_zero(bi))
                        fmpz_addmul(im, ar, bi);
                }
                if (!fmpz_is_zero(ai))
                {
                    if (!fmpz_is_zero(bi))
                        fmpz_submul(re, ai, bi);
                    if (!fmpz_is_zero(br))
                        fmpz_addmul(im, ai, br);
                }
            }
        }
    fmpzi_clear(t);
}

/* N1 = N2 after N1 */
static void
bsr_combine(bsr_node * N1, const bsr_node * N2, const _arb_hypgeom_bsplit_rec_struct * rec)
{
    fmpz_mat_t P, Q, Rr, Ri;
    slong j, d = rec->d;
    int sparse = rec->sparse;

    fmpz_mat_init(P, d + 1, d);
    fmpz_mat_window_init(Rr, N1->Tr, 0, 0, d, d);

    if (!rec->complex)
    {
        _arb_hypgeom_bsplit_mat_mul(P, N2->Tr, Rr, sparse);
        for (j = 0; j < d; j++)
            fmpz_addmul(fmpz_mat_entry(P, d, j), N2->qr, fmpz_mat_entry(N1->Tr, d, j));
        fmpz_mat_swap(N1->Tr, P);
        fmpz_mat_window_clear(Rr);
    }
    else
    {
        fmpz_mat_t U, S2, S1;

        fmpz_mat_init(Q, d + 1, d);
        fmpz_mat_window_init(Ri, N1->Ti, 0, 0, d, d);

        if (sparse && FLINT_MIN(FLINT_MAX(FLINT_ABS(fmpz_mat_max_bits(N2->Tr)), FLINT_ABS(fmpz_mat_max_bits(N2->Ti))),
                FLINT_MAX(FLINT_ABS(fmpz_mat_max_bits(Rr)), FLINT_ABS(fmpz_mat_max_bits(Ri)))) < ARB_HYPGEOM_BSPLIT_FFT_BITS)
        {
            bsr_mat_mul_gauss_classical(P, Q, N2->Tr, N2->Ti, Rr, Ri);
        }
        else
        {
        /* (Tr2 + i Ti2)(Rr + i Ri) with three products:
           P = Tr2 Rr, Q = Ti2 Ri, U = (Tr2 + Ti2)(Rr + Ri),
           real part P - Q, imaginary part U - P - Q */
        fmpz_mat_init(U, d + 1, d);
        fmpz_mat_init(S2, d + 1, d);
        fmpz_mat_init(S1, d, d);
        fmpz_mat_add(S2, N2->Tr, N2->Ti);
        fmpz_mat_add(S1, Rr, Ri);
        _arb_hypgeom_bsplit_mat_mul(P, N2->Tr, Rr, sparse);
        _arb_hypgeom_bsplit_mat_mul(Q, N2->Ti, Ri, sparse);
        _arb_hypgeom_bsplit_mat_mul(U, S2, S1, sparse);
        fmpz_mat_sub(U, U, P);
        fmpz_mat_sub(U, U, Q);
        fmpz_mat_sub(P, P, Q);
        fmpz_mat_swap(Q, U);
        fmpz_mat_clear(U);
        fmpz_mat_clear(S2);
        fmpz_mat_clear(S1);
        }
        fmpz_mat_window_clear(Rr);
        fmpz_mat_window_clear(Ri);

        /* += q2 (row d of N1) */
        for (j = 0; j < d; j++)
        {
            fmpz_addmul(fmpz_mat_entry(P, d, j), N2->qr, fmpz_mat_entry(N1->Tr, d, j));
            fmpz_addmul(fmpz_mat_entry(Q, d, j), N2->qr, fmpz_mat_entry(N1->Ti, d, j));
            if (rec->qcomplex && !fmpz_is_zero(N2->qi))
            {
                fmpz_submul(fmpz_mat_entry(P, d, j), N2->qi, fmpz_mat_entry(N1->Ti, d, j));
                fmpz_addmul(fmpz_mat_entry(Q, d, j), N2->qi, fmpz_mat_entry(N1->Tr, d, j));
            }
        }

        fmpz_mat_swap(N1->Tr, P);
        fmpz_mat_swap(N1->Ti, Q);
        fmpz_mat_clear(Q);
    }

    fmpz_mat_clear(P);

    if (rec->qcomplex)
    {
        /* (qr1 + i qi1)(qr2 + i qi2) */
        fmpz_t t;
        fmpz_init(t);
        fmpz_fmms(t, N1->qr, N2->qr, N1->qi, N2->qi);
        fmpz_fmma(N1->qi, N1->qr, N2->qi, N1->qi, N2->qr);
        fmpz_swap(N1->qr, t);
        fmpz_clear(t);
    }
    else
    {
        fmpz_mul(N1->qr, N1->qr, N2->qr);
    }
}

static void
bsr_bsplit(bsr_node * R, const _arb_hypgeom_bsplit_rec_struct * rec, slong a, slong b)
{
    if (b - a == 1)
    {
        bsr_leaf(R, a, rec);
    }
    else
    {
        bsr_node N2;
        slong m = a + (b - a) / 2;

        bsr_node_init(&N2, rec);
        bsr_bsplit(R, rec, a, m);
        bsr_bsplit(&N2, rec, m, b);
        bsr_combine(R, &N2, rec);
        bsr_node_clear(&N2);
    }
}

/* callbacks for flint_parallel_binary_splitting (left operand in place) */
static void
bsr_par_init(void * x, void * args)
{
    bsr_node_init(x, args);
}

static void
bsr_par_clear(void * x, void * FLINT_UNUSED(args))
{
    bsr_node_clear(x);
}

static void
bsr_par_basecase(void * res, slong a, slong b, void * args)
{
    bsr_bsplit(res, args, a, b);
}

static void
bsr_par_merge(void * res, void * left, void * right, void * args)
{
    bsr_combine(left, right, args);
    if (res != left)
        bsr_node_swap(res, left);
}

static slong
bsr_leaf_bits(const _arb_hypgeom_bsplit_rec_struct * rec, slong k)
{
    bsr_node N;
    slong lb;

    bsr_node_init(&N, rec);
    bsr_leaf(&N, k, rec);
    lb = FLINT_MAX((slong) fmpz_bits(N.qr), FLINT_ABS(fmpz_mat_max_bits(N.Tr)));
    lb = FLINT_MAX(lb, (slong) fmpz_bits(N.qi));
    if (rec->complex)
        lb = FLINT_MAX(lb, FLINT_ABS(fmpz_mat_max_bits(N.Ti)));
    bsr_node_clear(&N);
    return FLINT_MAX(lb, 1);
}

/* the node of the chunk [l, l + len) */
static void
bsr_chunk(bsr_node * C, const _arb_hypgeom_bsplit_rec_struct * rec, slong l, slong len, slong lb)
{
    if (rec->par_bits > 0 && flint_get_num_threads() > 1 && len > 1)
    {
        slong cutoff = rec->par_bits / lb;
        flint_parallel_binary_splitting(C, bsr_par_basecase, bsr_par_merge,
            sizeof(bsr_node), bsr_par_init, bsr_par_clear,
            (void *) rec, l, l + len, FLINT_MAX(cutoff, 1), -1,
            FLINT_PARALLEL_BSPLIT_LEFT_INPLACE);
    }
    else
    {
        bsr_bsplit(C, rec, l, l + len);
    }
}

/* the length of the chunk from l at the state precision xprec */
static slong
bsr_chunk_len(slong * lb, const _arb_hypgeom_bsplit_rec_struct * rec, slong l, slong N, slong xprec)
{
    slong chunk_bits = (slong) (rec->chunk_frac * xprec) + 64, len;

    *lb = bsr_leaf_bits(rec, l);
    len = chunk_bits / *lb;
    len = FLINT_MAX(len, rec->chunk_min);
    return FLINT_MIN(len, N - l);
}

void
_arb_hypgeom_bsplit_rec_eval(arb_ptr X, arb_t S, const _arb_hypgeom_bsplit_rec_struct * rec,
    slong N, slong prec)
{
    slong d = rec->d, l, len, lb, i;
    bsr_node C;
    arb_ptr Y;
    arb_t Q;

    if (rec->complex || rec->qcomplex)
        flint_throw(FLINT_ERROR, "_arb_hypgeom_bsplit_rec_eval: Gaussian entries\n");

    bsr_node_init(&C, rec);
    Y = _arb_vec_init(d);
    arb_init(Q);
    arb_one(Q);

    for (l = 0; l < N; l += len)
    {
        slong xprec = rec->state_prec ? rec->state_prec(l, prec, rec->pctx) : prec;

        len = bsr_chunk_len(&lb, rec, l, N, xprec);
        bsr_chunk(&C, rec, l, len, lb);

        /* (X, S) <- (A X, q S + c X) */
        for (i = 0; i < d; i++)
            arb_dot_fmpz(Y + i, NULL, 0, X, 1, fmpz_mat_entry(C.Tr, i, 0), 1, d, xprec);
        arb_mul_fmpz(S, S, C.qr, prec);
        arb_dot_fmpz(S, S, 0, X, 1, fmpz_mat_entry(C.Tr, d, 0), 1, d, prec);
        _arb_vec_swap(X, Y, d);

        arb_mul_fmpz(Q, Q, C.qr, prec);
    }

    arb_inv(Q, Q, prec);
    _arb_vec_scalar_mul(X, X, d, Q, prec);
    arb_mul(S, S, Q, prec);

    bsr_node_clear(&C);
    _arb_vec_clear(Y, d);
    arb_clear(Q);
}

void
_arb_hypgeom_bsplit_rec_eval_acb(acb_ptr X, acb_t S, const _arb_hypgeom_bsplit_rec_struct * rec,
    slong N, slong prec)
{
    slong d = rec->d, l, len, lb, i;
    bsr_node C;
    acb_ptr Y;
    acb_t s, Qc;
    arb_t Q;

    bsr_node_init(&C, rec);
    Y = _acb_vec_init(d);
    acb_init(s);
    acb_init(Qc);
    arb_init(Q);
    arb_one(Q);
    acb_one(Qc);

    for (l = 0; l < N; l += len)
    {
        slong xprec = rec->state_prec ? rec->state_prec(l, prec, rec->pctx) : prec;

        len = bsr_chunk_len(&lb, rec, l, N, xprec);
        bsr_chunk(&C, rec, l, len, lb);

        /* (X, S) <- (A X, q S + c X) */
        if (rec->qcomplex)
        {
            acb_t qq;
            acb_init(qq);
            acb_set_fmpz_fmpz(qq, C.qr, C.qi);
            acb_mul(s, S, qq, prec);
            acb_mul(Qc, Qc, qq, prec);
            acb_clear(qq);
        }
        else
        {
            acb_mul_fmpz(s, S, C.qr, prec);
            arb_mul_fmpz(Q, Q, C.qr, prec);
        }

        for (i = 0; i <= d; i++)
        {
            acb_ptr y = (i < d) ? Y + i : s;
            slong p = (i < d) ? xprec : prec;

            if (i < d)
                acb_zero(y);

            /* re += Tr Xr - Ti Xi, im += Tr Xi + Ti Xr */
            arb_dot_fmpz(acb_realref(y), acb_realref(y), 0, acb_realref(X), 2,
                fmpz_mat_entry(C.Tr, i, 0), 1, d, p);
            arb_dot_fmpz(acb_imagref(y), acb_imagref(y), 0, acb_imagref(X), 2,
                fmpz_mat_entry(C.Tr, i, 0), 1, d, p);
            if (rec->complex)
            {
                arb_dot_fmpz(acb_realref(y), acb_realref(y), 1, acb_imagref(X), 2,
                    fmpz_mat_entry(C.Ti, i, 0), 1, d, p);
                arb_dot_fmpz(acb_imagref(y), acb_imagref(y), 0, acb_realref(X), 2,
                    fmpz_mat_entry(C.Ti, i, 0), 1, d, p);
            }
        }
        acb_swap(S, s);
        _acb_vec_swap(X, Y, d);
    }

    if (rec->qcomplex)
    {
        acb_inv(Qc, Qc, prec);
        _acb_vec_scalar_mul(X, X, d, Qc, prec);
        acb_mul(S, S, Qc, prec);
    }
    else
    {
        arb_inv(Q, Q, prec);
        for (i = 0; i < d; i++)
            acb_mul_arb(X + i, X + i, Q, prec);
        acb_mul_arb(S, S, Q, prec);
    }

    bsr_node_clear(&C);
    _acb_vec_clear(Y, d);
    acb_clear(s);
    acb_clear(Qc);
    arb_clear(Q);
}
