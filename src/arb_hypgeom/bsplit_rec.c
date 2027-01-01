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
    divided out at the end.  The jet versions take entries that are
    series in a parameter e, truncated at e^m (the jets of the same sums
    in the parameters), with the state and the sum series in e.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_poly.h"
#include "arb_poly.h"
#include "acb_poly.h"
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
    len = FLINT_MAX(len, FLINT_MAX(rec->chunk_min, 1));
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

/* Jets: the nodes over Z[e] / e^m or Z[i][e] / e^m, one array of the
   entries' series (_ARB_HYPGEOM_BSPLIT_JET_ENTRY; a Gaussian coefficient
   as an fmpzi).  Products: entry by entry, as truncated polynomial
   products, skipping zero entries (dense nodes, not rec->sparse: by
   products of the coefficient matrices); above ARB_HYPGEOM_BSPLIT_FFT_BITS (or
   ARB_HYPGEOM_BSPLIT_JET_DENSE_PACK_BITS for dense nodes),
   each entry's series packed into one integer by Kronecker substitution
   (a Gaussian coefficient a + bi in three slots a, b, 0: the product of
   two has a a', a b' + b a', b b' in its slots) and one product of
   integer matrices. */

/* dense nodes (not rec->sparse): packed products from this many bits
   (fmpz_mat_mul beats the classical product) */
#ifndef ARB_HYPGEOM_BSPLIT_JET_DENSE_PACK_BITS
#define ARB_HYPGEOM_BSPLIT_JET_DENSE_PACK_BITS 3000
#endif

/* the state update by polynomial products from this length */
#ifndef ARB_HYPGEOM_BSPLIT_JET_POLY_M
#define ARB_HYPGEOM_BSPLIT_JET_POLY_M 3
#endif

typedef struct
{
    fmpz * c;
    fmpz_t qr, qi;
}
bsrj_node;

#define BSRJ_S(rec) ((rec)->complex ? 2 : 1)
#define BSRJ_LEN(rec) (BSRJ_S(rec) * (rec)->m * ((rec)->d + 1) * (rec)->d)
#define BSRJ_E(c, rec, u, i, j) _ARB_HYPGEOM_BSPLIT_JET_ENTRY(c, (rec)->d, (rec)->m, BSRJ_S(rec), u, i, j)

static void
bsrj_node_init(bsrj_node * N, const _arb_hypgeom_bsplit_rec_struct * rec)
{
    N->c = _fmpz_vec_init(BSRJ_LEN(rec));
    fmpz_init(N->qr);
    fmpz_init(N->qi);
}

static void
bsrj_node_clear(bsrj_node * N, const _arb_hypgeom_bsplit_rec_struct * rec)
{
    _fmpz_vec_clear(N->c, BSRJ_LEN(rec));
    fmpz_clear(N->qr);
    fmpz_clear(N->qi);
}

static void
bsrj_node_swap(bsrj_node * N1, bsrj_node * N2)
{
    FLINT_SWAP(fmpz *, N1->c, N2->c);
    fmpz_swap(N1->qr, N2->qr);
    fmpz_swap(N1->qi, N2->qi);
}

static void
bsrj_leaf(bsrj_node * N, slong k, const _arb_hypgeom_bsplit_rec_struct * rec)
{
    _fmpz_vec_zero(N->c, BSRJ_LEN(rec));
    fmpz_zero(N->qi);
    rec->leaf_jet(N->c, N->qr, rec->qcomplex ? N->qi : NULL, k, rec->ctx);
}

/* the bits of the rows 0 .. rows - 1 */
static slong
bsrj_node_bits(const bsrj_node * N, const _arb_hypgeom_bsplit_rec_struct * rec, slong rows)
{
    return FLINT_ABS(_fmpz_vec_max_bits(N->c, BSRJ_S(rec) * rec->m * rows * rec->d));
}

/* the length of a series (Gaussian for s = 2) without its zero tail */
static slong
bsrj_len(const fmpz * a, slong m, slong s)
{
    while (m > 0 && fmpz_is_zero(a + s * (m - 1)) && (s == 1 || fmpz_is_zero(a + s * (m - 1) + 1)))
        m--;
    return m;
}

/* the series of entry (i, j) packed into f, and back (tmp: 3 m entries) */
static void
bsrj_pack(fmpz_t f, const fmpz * c, const _arb_hypgeom_bsplit_rec_struct * rec, slong i, slong j,
    flint_bitcnt_t w, fmpz * tmp)
{
    fmpz_poly_t P;
    slong u, m = rec->m, s = rec->complex ? 3 : 1;

    if (!rec->complex)
    {
        P->coeffs = (fmpz *) BSRJ_E(c, rec, 0, i, j);
        P->alloc = m;
        P->length = bsrj_len(P->coeffs, m, 1);
        fmpz_poly_bit_pack(f, P, w);
        return;
    }
    for (u = 0; u < m; u++)
    {
        const fmpz * e = BSRJ_E(c, rec, u, i, j);
        fmpz_set(tmp + s * u, e);
        fmpz_set(tmp + s * u + 1, e + 1);
        fmpz_zero(tmp + s * u + 2);
    }
    P->coeffs = tmp;
    P->alloc = s * m;
    P->length = s * m;
    _fmpz_poly_normalise(P);
    fmpz_poly_bit_pack(f, P, w);
}

static void
bsrj_unpack(fmpz * c, const _arb_hypgeom_bsplit_rec_struct * rec, slong i, slong j,
    const fmpz_t f, flint_bitcnt_t w, fmpz_poly_t P)
{
    slong u;

    fmpz_poly_bit_unpack(P, f, w);
    for (u = 0; u < rec->m; u++)
    {
        fmpz * e = BSRJ_E(c, rec, u, i, j);
        if (!rec->complex)
        {
            fmpz_poly_get_coeff_fmpz(e, P, u);
        }
        else
        {
            fmpz_poly_get_coeff_fmpz(e, P, 3 * u);
            fmpz_poly_get_coeff_fmpz(e + 1, P, 3 * u + 2);
            fmpz_sub(e, e, e + 1);
            fmpz_poly_get_coeff_fmpz(e + 1, P, 3 * u + 1);
        }
    }
}

/* N1 = N2 after N1: A = A2 A1, c = c2 A1 + q2 c1, q = q1 q2 */
static void
bsrj_combine(bsrj_node * N1, const bsrj_node * N2, const _arb_hypgeom_bsplit_rec_struct * rec)
{
    slong d = rec->d, m = rec->m, i, j, k, l, u, b1, b2;
    int complex = rec->complex;
    fmpz * P;

    P = _fmpz_vec_init(BSRJ_LEN(rec));

    b1 = bsrj_node_bits(N1, rec, d);
    b2 = bsrj_node_bits(N2, rec, d + 1);

    if ((m > 1 || complex || !rec->sparse) && FLINT_MIN(b1, b2) >=
        (rec->sparse ? ARB_HYPGEOM_BSPLIT_FFT_BITS : ARB_HYPGEOM_BSPLIT_JET_DENSE_PACK_BITS))
    {
        fmpz_mat_t L, R, M;
        fmpz_poly_t Q;
        fmpz * tmp;
        flint_bitcnt_t w = b1 + b2 + FLINT_BIT_COUNT(2 * d * m) + 3;

        fmpz_mat_init(L, d + 1, d);
        fmpz_mat_init(R, d, d);
        fmpz_mat_init(M, d + 1, d);
        fmpz_poly_init(Q);
        tmp = _fmpz_vec_init(3 * m);

        for (i = 0; i <= d; i++)
            for (j = 0; j < d; j++)
                bsrj_pack(fmpz_mat_entry(L, i, j), N2->c, rec, i, j, w, tmp);
        for (i = 0; i < d; i++)
            for (j = 0; j < d; j++)
                bsrj_pack(fmpz_mat_entry(R, i, j), N1->c, rec, i, j, w, tmp);
        _arb_hypgeom_bsplit_mat_mul(M, L, R, rec->sparse);
        for (i = 0; i <= d; i++)
            for (j = 0; j < d; j++)
                bsrj_unpack(P, rec, i, j, fmpz_mat_entry(M, i, j), w, Q);

        _fmpz_vec_clear(tmp, 3 * m);
        fmpz_poly_clear(Q);
        fmpz_mat_clear(L);
        fmpz_mat_clear(R);
        fmpz_mat_clear(M);
    }
    else if (!rec->sparse && !complex)
    {
        /* dense: by the coefficient matrices (fmpz_mat_mul) */
        fmpz_mat_struct * A, * B;
        fmpz_mat_t T, U;

        A = flint_malloc(sizeof(fmpz_mat_struct) * m);
        B = flint_malloc(sizeof(fmpz_mat_struct) * m);
        fmpz_mat_init(T, d + 1, d);
        fmpz_mat_init(U, d + 1, d);
        for (u = 0; u < m; u++)
        {
            fmpz_mat_init(A + u, d + 1, d);
            fmpz_mat_init(B + u, d, d);
            for (i = 0; i <= d; i++)
                for (j = 0; j < d; j++)
                {
                    fmpz_set(fmpz_mat_entry(A + u, i, j), BSRJ_E(N2->c, rec, u, i, j));
                    if (i < d)
                        fmpz_set(fmpz_mat_entry(B + u, i, j), BSRJ_E(N1->c, rec, u, i, j));
                }
        }
        for (k = 0; k < m; k++)
        {
            fmpz_mat_zero(U);
            for (u = 0; u <= k; u++)
            {
                if (fmpz_mat_is_zero(A + u) || fmpz_mat_is_zero(B + k - u))
                    continue;
                _arb_hypgeom_bsplit_mat_mul(T, A + u, B + k - u, 0);
                fmpz_mat_add(U, U, T);
            }
            for (i = 0; i <= d; i++)
                for (j = 0; j < d; j++)
                    fmpz_swap(BSRJ_E(P, rec, k, i, j), fmpz_mat_entry(U, i, j));
        }
        for (u = 0; u < m; u++)
        {
            fmpz_mat_clear(A + u);
            fmpz_mat_clear(B + u);
        }
        flint_free(A);
        flint_free(B);
        fmpz_mat_clear(T);
        fmpz_mat_clear(U);
    }
    else
    {
        slong s = BSRJ_S(rec);
        fmpz * T = _fmpz_vec_init(s * m);
        fmpzi_t g;

        fmpzi_init(g);
        for (i = 0; i <= d; i++)
            for (k = 0; k < d; k++)
            {
                fmpz * p = BSRJ_E(P, rec, 0, i, k);

                for (l = 0; l < d; l++)
                {
                    const fmpz * a = BSRJ_E(N2->c, rec, 0, i, l);
                    const fmpz * b = BSRJ_E(N1->c, rec, 0, l, k);
                    slong la = bsrj_len(a, m, s), lb, n;

                    if (la == 0)
                        continue;
                    lb = bsrj_len(b, m, s);
                    if (lb == 0)
                        continue;

                    if (la * lb <= 16)
                    {
                        for (u = 0; u < la; u++)
                            for (j = 0; j < lb && u + j < m; j++)
                            {
                                if (!complex)
                                {
                                    fmpz_addmul(p + u + j, a + u, b + j);
                                }
                                else
                                {
                                    const fmpzi_struct * x = (const fmpzi_struct *) (a + 2 * u);
                                    const fmpzi_struct * y = (const fmpzi_struct *) (b + 2 * j);
                                    if (fmpzi_is_zero(x) || fmpzi_is_zero(y))
                                        continue;
                                    fmpzi_mul(g, x, y);
                                    fmpzi_add((fmpzi_struct *) (p + 2 * (u + j)),
                                        (fmpzi_struct *) (p + 2 * (u + j)), g);
                                }
                            }
                    }
                    else
                    {
                        n = FLINT_MIN(m, la + lb - 1);
                        if (!complex)
                        {
                            if (la >= lb)
                                _fmpz_poly_mullow(T, a, la, b, lb, n);
                            else
                                _fmpz_poly_mullow(T, b, lb, a, la, n);
                            _fmpz_vec_add(p, p, T, n);
                        }
                        else
                        {
                            _fmpzi_poly_mulmid((fmpzi_struct *) T, (const fmpzi_struct *) a, la,
                                (const fmpzi_struct *) b, lb, 0, n);
                            _fmpz_vec_add(p, p, T, 2 * n);
                        }
                    }
                }
            }
        fmpzi_clear(g);
        _fmpz_vec_clear(T, s * m);
    }

    /* c += q2 c1 */
    if (!complex)
    {
        _fmpz_vec_scalar_addmul_fmpz(BSRJ_E(P, rec, 0, d, 0), BSRJ_E(N1->c, rec, 0, d, 0), m * d, N2->qr);
    }
    else
    {
        fmpzi_t q2, g;
        fmpzi_init(q2);
        fmpzi_init(g);
        fmpz_set(fmpzi_realref(q2), N2->qr);
        fmpz_set(fmpzi_imagref(q2), N2->qi);
        for (k = 0; k < m * d; k++)
        {
            const fmpzi_struct * c1 = (const fmpzi_struct *) BSRJ_E(N1->c, rec, 0, d, 0) + k;
            fmpzi_struct * p = (fmpzi_struct *) BSRJ_E(P, rec, 0, d, 0) + k;
            if (fmpzi_is_zero(c1))
                continue;
            fmpzi_mul(g, c1, q2);
            fmpzi_add(p, p, g);
        }
        fmpzi_clear(q2);
        fmpzi_clear(g);
    }

    FLINT_SWAP(fmpz *, N1->c, P);
    _fmpz_vec_clear(P, BSRJ_LEN(rec));

    if (rec->qcomplex)
    {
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
bsrj_bsplit(bsrj_node * R, const _arb_hypgeom_bsplit_rec_struct * rec, slong a, slong b)
{
    if (b - a == 1)
    {
        bsrj_leaf(R, a, rec);
    }
    else
    {
        bsrj_node N2;
        slong mid = a + (b - a) / 2;

        bsrj_node_init(&N2, rec);
        bsrj_bsplit(R, rec, a, mid);
        bsrj_bsplit(&N2, rec, mid, b);
        bsrj_combine(R, &N2, rec);
        bsrj_node_clear(&N2, rec);
    }
}

static void
bsrj_par_init(void * x, void * args)
{
    bsrj_node_init(x, args);
}

static void
bsrj_par_clear(void * x, void * args)
{
    bsrj_node_clear(x, args);
}

static void
bsrj_par_basecase(void * res, slong a, slong b, void * args)
{
    bsrj_bsplit(res, args, a, b);
}

static void
bsrj_par_merge(void * res, void * left, void * right, void * args)
{
    bsrj_combine(left, right, args);
    if (res != left)
        bsrj_node_swap(res, left);
}

static slong
bsrj_leaf_bits(const _arb_hypgeom_bsplit_rec_struct * rec, slong k)
{
    bsrj_node T;
    slong lb;

    bsrj_node_init(&T, rec);
    bsrj_leaf(&T, k, rec);
    lb = FLINT_MAX(bsrj_node_bits(&T, rec, rec->d + 1), (slong) fmpz_bits(T.qr));
    lb = FLINT_MAX(lb, (slong) fmpz_bits(T.qi));
    bsrj_node_clear(&T, rec);
    return FLINT_MAX(lb, 1);
}

/* the chunk length from l, by the leaf bits at its end (the leaves grow) */
static slong
bsrj_chunk_len(slong * lb, const _arb_hypgeom_bsplit_rec_struct * rec, slong l, slong N, slong xprec)
{
    slong chunk_bits = (slong) (rec->chunk_frac * xprec) + 64, len;

    *lb = bsrj_leaf_bits(rec, l);
    len = chunk_bits / *lb;
    len = FLINT_MAX(len, FLINT_MAX(rec->chunk_min, 1));
    len = FLINT_MIN(len, N - l);
    *lb = FLINT_MAX(*lb, bsrj_leaf_bits(rec, l + len - 1));
    len = chunk_bits / *lb;
    len = FLINT_MAX(len, FLINT_MAX(rec->chunk_min, 1));
    return FLINT_MIN(len, N - l);
}

static void
bsrj_chunk(bsrj_node * C, const _arb_hypgeom_bsplit_rec_struct * rec, slong l, slong len, slong lb)
{
    if (rec->par_bits > 0 && flint_get_num_threads() > 1 && len > 1)
    {
        slong cutoff = rec->par_bits / lb;
        flint_parallel_binary_splitting(C, bsrj_par_basecase, bsrj_par_merge,
            sizeof(bsrj_node), bsrj_par_init, bsrj_par_clear,
            (void *) rec, l, l + len, FLINT_MAX(cutoff, 1), -1,
            FLINT_PARALLEL_BSPLIT_LEFT_INPLACE);
    }
    else
    {
        bsrj_bsplit(C, rec, l, l + len);
    }
}

void
_arb_hypgeom_bsplit_rec_jet_eval(arb_ptr X, arb_ptr S, const _arb_hypgeom_bsplit_rec_struct * rec,
    slong N, slong prec)
{
    slong d = rec->d, m = rec->m, l, len, lb, i, j, k, u;
    bsrj_node C;
    arb_ptr Y, T, U;
    arb_t Q;

    if (rec->complex || rec->qcomplex)
        flint_throw(FLINT_ERROR, "_arb_hypgeom_bsplit_rec_jet_eval: Gaussian entries\n");

    bsrj_node_init(&C, rec);
    Y = _arb_vec_init((d + 1) * m);
    T = _arb_vec_init(m);
    U = _arb_vec_init(m);
    arb_init(Q);
    arb_one(Q);

    for (l = 0; l < N; l += len)
    {
        slong xprec = rec->state_prec ? rec->state_prec(l, prec, rec->pctx) : prec;

        len = bsrj_chunk_len(&lb, rec, l, N, xprec);
        bsrj_chunk(&C, rec, l, len, lb);

        /* (X, S) <- (A X, q S + c X) over series mod e^m: by dot products,
           or for longer series by polynomial products of the entries */
        _arb_vec_zero(Y, (d + 1) * m);
        if (m < ARB_HYPGEOM_BSPLIT_JET_POLY_M)
        {
            for (k = 0; k < m; k++)
                for (u = 0; u <= k; u++)
                    for (i = 0; i <= d; i++)
                        arb_dot_fmpz(Y + i * m + k, Y + i * m + k, 0, X + k - u, m,
                            BSRJ_E(C.c, rec, u, i, 0), m, d, (i < d) ? xprec : prec);
        }
        else
        {
            for (i = 0; i <= d; i++)
                for (j = 0; j < d; j++)
                {
                    const fmpz * e = BSRJ_E(C.c, rec, 0, i, j);
                    slong le = bsrj_len(e, m, 1);

                    if (le == 0)
                        continue;
                    for (u = 0; u < le; u++)
                        arb_set_fmpz(T + u, e + u);
                    _arb_poly_mullow(U, X + j * m, m, T, le, m, (i < d) ? xprec : prec);
                    _arb_vec_add(Y + i * m, Y + i * m, U, m, (i < d) ? xprec : prec);
                }
        }

        for (k = 0; k < m; k++)
        {
            arb_mul_fmpz(S + k, S + k, C.qr, prec);
            arb_add(S + k, S + k, Y + d * m + k, prec);
        }
        _arb_vec_swap(X, Y, d * m);
        arb_mul_fmpz(Q, Q, C.qr, prec);
    }

    arb_inv(Q, Q, prec);
    _arb_vec_scalar_mul(X, X, d * m, Q, prec);
    _arb_vec_scalar_mul(S, S, m, Q, prec);

    bsrj_node_clear(&C, rec);
    _arb_vec_clear(Y, (d + 1) * m);
    _arb_vec_clear(T, m);
    _arb_vec_clear(U, m);
    arb_clear(Q);
}

void
_arb_hypgeom_bsplit_rec_jet_eval_acb(acb_ptr X, acb_ptr S, const _arb_hypgeom_bsplit_rec_struct * rec,
    slong N, slong prec)
{
    slong d = rec->d, m = rec->m, s = BSRJ_S(rec), l, len, lb, i, j, k, u;
    bsrj_node C;
    acb_ptr Y, T, U;
    acb_t Qc, q;

    if (rec->qcomplex && !rec->complex)
        flint_throw(FLINT_ERROR, "_arb_hypgeom_bsplit_rec_jet_eval_acb: Gaussian q needs Gaussian entries\n");

    bsrj_node_init(&C, rec);
    Y = _acb_vec_init((d + 1) * m);
    T = _acb_vec_init(m);
    U = _acb_vec_init(m);
    acb_init(Qc);
    acb_init(q);
    acb_one(Qc);

    for (l = 0; l < N; l += len)
    {
        slong xprec = rec->state_prec ? rec->state_prec(l, prec, rec->pctx) : prec;

        len = bsrj_chunk_len(&lb, rec, l, N, xprec);
        bsrj_chunk(&C, rec, l, len, lb);

        _acb_vec_zero(Y, (d + 1) * m);
        if (m < ARB_HYPGEOM_BSPLIT_JET_POLY_M)
        {
            for (k = 0; k < m; k++)
                for (u = 0; u <= k; u++)
                    for (i = 0; i <= d; i++)
                    {
                        acb_ptr y = Y + i * m + k;
                        acb_srcptr x = X + k - u;
                        const fmpz * cr = BSRJ_E(C.c, rec, u, i, 0);
                        slong p = (i < d) ? xprec : prec;

                        /* re += Cr Xr - Ci Xi, im += Cr Xi + Ci Xr */
                        arb_dot_fmpz(acb_realref(y), acb_realref(y), 0, acb_realref(x), 2 * m, cr, s * m, d, p);
                        arb_dot_fmpz(acb_imagref(y), acb_imagref(y), 0, acb_imagref(x), 2 * m, cr, s * m, d, p);
                        if (rec->complex)
                        {
                            arb_dot_fmpz(acb_realref(y), acb_realref(y), 1, acb_imagref(x), 2 * m, cr + 1, 2 * m, d, p);
                            arb_dot_fmpz(acb_imagref(y), acb_imagref(y), 0, acb_realref(x), 2 * m, cr + 1, 2 * m, d, p);
                        }
                    }
        }
        else
        {
            for (i = 0; i <= d; i++)
                for (j = 0; j < d; j++)
                {
                    const fmpz * e = BSRJ_E(C.c, rec, 0, i, j);
                    slong le = bsrj_len(e, m, s);

                    if (le == 0)
                        continue;
                    for (u = 0; u < le; u++)
                    {
                        arb_set_fmpz(acb_realref(T + u), e + s * u);
                        if (s == 2)
                            arb_set_fmpz(acb_imagref(T + u), e + s * u + 1);
                        else
                            arb_zero(acb_imagref(T + u));
                    }
                    _acb_poly_mullow(U, X + j * m, m, T, le, m, (i < d) ? xprec : prec);
                    _acb_vec_add(Y + i * m, Y + i * m, U, m, (i < d) ? xprec : prec);
                }
        }

        if (rec->qcomplex)
        {
            acb_set_fmpz_fmpz(q, C.qr, C.qi);
            for (k = 0; k < m; k++)
            {
                acb_mul(S + k, S + k, q, prec);
                acb_add(S + k, S + k, Y + d * m + k, prec);
            }
            acb_mul(Qc, Qc, q, prec);
        }
        else
        {
            for (k = 0; k < m; k++)
            {
                acb_mul_fmpz(S + k, S + k, C.qr, prec);
                acb_add(S + k, S + k, Y + d * m + k, prec);
            }
            arb_mul_fmpz(acb_realref(Qc), acb_realref(Qc), C.qr, prec);
        }
        _acb_vec_swap(X, Y, d * m);
    }

    if (rec->qcomplex)
    {
        acb_inv(Qc, Qc, prec);
        _acb_vec_scalar_mul(X, X, d * m, Qc, prec);
        _acb_vec_scalar_mul(S, S, m, Qc, prec);
    }
    else
    {
        arb_inv(acb_realref(Qc), acb_realref(Qc), prec);
        for (i = 0; i < d * m; i++)
            acb_mul_arb(X + i, X + i, acb_realref(Qc), prec);
        for (k = 0; k < m; k++)
            acb_mul_arb(S + k, S + k, acb_realref(Qc), prec);
    }

    bsrj_node_clear(&C, rec);
    _acb_vec_clear(Y, (d + 1) * m);
    _acb_vec_clear(T, m);
    _acb_vec_clear(U, m);
    acb_clear(Qc);
    acb_clear(q);
}
