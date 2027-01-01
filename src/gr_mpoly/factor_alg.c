/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Factorization over a simple algebraic extension K = F[t]/(m) of a field
    F over which polynomials in several variables can be factored, by
    Trager's norm method: for A squarefree over K and a shift s making the
    norm N(x) = res_t(m(t), A(x_1, ..., x_v - s t, ..., x_n)) squarefree,
    the irreducible factors of A over K are gcd(A_s, N_i)(x_v + s t) for
    the irreducible factors N_i of N over F.
*/

#include "fmpz.h"
#include "fmpz_vec.h"
#include "mpoly.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mpoly.h"

/* shifts tried: 0 (if A is not defined over F), 1, -1, 2, -2, ... */
#define ALG_FACTOR_SHIFTS 24

/* B over F in n + 1 variables (t last) = A over K in n variables */
static int
_ext_to_base(gr_mpoly_t B, gr_mpoly_ctx_t Bctx, const gr_mpoly_t A,
            gr_mpoly_ctx_t Actx, const gr_mpoly_alg_ext_struct * ext)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(Actx), * F = ext->F;
    slong i, j, n = GR_MPOLY_NVARS(Actx), sz = K->sizeof_elem, fsz = F->sizeof_elem;
    ulong * e;
    gr_poly_t p;
    int status = GR_SUCCESS;

    if (A->bits > FLINT_BITS)
        return GR_UNABLE;

    e = flint_malloc((n + 1) * sizeof(ulong));
    gr_poly_init(p, F);
    status |= gr_mpoly_zero(B, Bctx);

    for (i = 0; i < A->length && status == GR_SUCCESS; i++)
    {
        gr_mpoly_get_term_exp_ui(e, A, i, Actx);
        status |= ext->get(p, GR_ENTRY(A->coeffs, i, sz), K, ext->data);
        for (j = p->length - 1; j >= 0 && status == GR_SUCCESS; j--)
        {
            gr_srcptr c = GR_ENTRY(p->coeffs, j, fsz);
            if (gr_is_zero(c, F) == T_TRUE)
                continue;
            e[n] = j;
            status |= gr_mpoly_push_term_scalar_ui(B, c, e, Bctx);
        }
    }

    gr_mpoly_sort_terms(B, Bctx);

    gr_poly_clear(p, F);
    flint_free(e);
    return status;
}

/* A over K (n variables) = B over F (n + 1 variables, t last), reduced
   modulo m */
static int
_base_to_ext(gr_mpoly_t A, gr_mpoly_ctx_t Actx, const gr_mpoly_t B,
            gr_mpoly_ctx_t Bctx, const gr_mpoly_alg_ext_struct * ext)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(Actx), * F = ext->F;
    slong i, j, k, n = GR_MPOLY_NVARS(Actx), sz = K->sizeof_elem, fsz = F->sizeof_elem;
    ulong * E;
    gr_poly_t p;
    int status = GR_SUCCESS;

    if (B->bits > FLINT_BITS)
        return GR_UNABLE;

    E = flint_malloc(FLINT_MAX(B->length, 1) * (n + 1) * sizeof(ulong));
    for (i = 0; i < B->length; i++)
        gr_mpoly_get_term_exp_ui(E + (n + 1) * i, B, i, Bctx);

    gr_poly_init(p, F);
    status |= gr_mpoly_zero(A, Actx);

    /* the terms with the same exponents in x are consecutive in lex order */
    for (i = 0; i < B->length && status == GR_SUCCESS; i = k)
    {
        for (k = i + 1; k < B->length; k++)
        {
            for (j = 0; j < n; j++)
                if (E[(n + 1) * k + j] != E[(n + 1) * i + j])
                    break;
            if (j < n)
                break;
        }

        status |= gr_poly_zero(p, F);
        for (j = i; j < k; j++)
            status |= gr_poly_set_coeff_scalar(p, E[(n + 1) * j + n],
                                            GR_ENTRY(B->coeffs, j, fsz), F);

        _gr_mpoly_push_exp_ui(A, E + (n + 1) * i, Actx);
        status |= ext->set(GR_ENTRY(A->coeffs, A->length - 1, sz), p, K, ext->data);
    }

    gr_mpoly_sort_terms(A, Actx);
    status |= gr_mpoly_combine_like_terms(A, Actx);

    gr_poly_clear(p, F);
    flint_free(E);
    return status;
}

/* B over F (n variables) = A over F (n + 1 variables, the last unused) */
static int
_drop_last_var(gr_mpoly_t B, gr_mpoly_ctx_t Bctx, const gr_mpoly_t A, gr_mpoly_ctx_t Actx)
{
    slong i, n = GR_MPOLY_NVARS(Bctx), sz = GR_MPOLY_CCTX(Actx)->sizeof_elem;
    ulong * e;
    int status = GR_SUCCESS;

    if (A->bits > FLINT_BITS)
        return GR_UNABLE;

    e = flint_malloc((n + 1) * sizeof(ulong));
    status |= gr_mpoly_zero(B, Bctx);
    for (i = 0; i < A->length && status == GR_SUCCESS; i++)
    {
        gr_mpoly_get_term_exp_ui(e, A, i, Actx);
        if (e[n] != 0)
            status = GR_UNABLE;
        else
            status |= gr_mpoly_push_term_scalar_ui(B, GR_ENTRY(A->coeffs, i, sz), e, Bctx);
    }
    gr_mpoly_sort_terms(B, Bctx);
    flint_free(e);
    return status;
}

/* A over F as a polynomial over K (same variables and ordering) */
static int
_base_to_ext_same(gr_mpoly_t A, gr_mpoly_ctx_t Actx, const gr_mpoly_t B,
            gr_mpoly_ctx_t Bctx, const gr_mpoly_alg_ext_struct * ext)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(Actx), * F = ext->F;
    slong i, sz = K->sizeof_elem, fsz = F->sizeof_elem;
    slong N = mpoly_words_per_exp(B->bits, GR_MPOLY_MCTX(Bctx));
    gr_poly_t p;
    int status = GR_SUCCESS;

    gr_poly_init(p, F);
    gr_mpoly_fit_length_reset_bits(A, B->length, B->bits, Actx);
    for (i = 0; i < B->length && status == GR_SUCCESS; i++)
    {
        status |= gr_poly_set_scalar(p, GR_ENTRY(B->coeffs, i, fsz), F);
        status |= ext->set(GR_ENTRY(A->coeffs, i, sz), p, K, ext->data);
    }
    mpoly_copy_monomials(A->exps, B->exps, B->length, N);
    _gr_mpoly_set_length(A, B->length, Actx);
    gr_poly_clear(p, F);
    return status;
}

/* whether all the coefficients of A lie in F; B is then A over F */
static int
_ext_in_base(int * in_base, gr_mpoly_t B, gr_mpoly_ctx_t Bctx, const gr_mpoly_t A,
            gr_mpoly_ctx_t Actx, const gr_mpoly_alg_ext_struct * ext)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(Actx), * F = ext->F;
    slong i, sz = K->sizeof_elem;
    slong N = mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(Actx));
    gr_poly_t p;
    int status = GR_SUCCESS;

    *in_base = 1;
    gr_poly_init(p, F);
    gr_mpoly_fit_length_reset_bits(B, A->length, A->bits, Bctx);
    for (i = 0; i < A->length && status == GR_SUCCESS && *in_base; i++)
    {
        status |= ext->get(p, GR_ENTRY(A->coeffs, i, sz), K, ext->data);
        if (p->length > 1)
            *in_base = 0;
        else if (p->length == 1)
            status |= gr_set(GR_ENTRY(B->coeffs, i, F->sizeof_elem), p->coeffs, F);
        else
            status |= gr_zero(GR_ENTRY(B->coeffs, i, F->sizeof_elem), F);
    }
    if (*in_base)
    {
        mpoly_copy_monomials(B->exps, A->exps, A->length, N);
        _gr_mpoly_set_length(B, A->length, Bctx);
    }
    else
    {
        _gr_mpoly_set_length(B, 0, Bctx);
    }
    gr_poly_clear(p, F);
    return status;
}

/* B = A(x_v + c) over K */
static int
_shift(gr_mpoly_t B, const gr_mpoly_t A, slong v, gr_srcptr c, gr_mpoly_ctx_t ctx)
{
    slong i, n = GR_MPOLY_NVARS(ctx);
    gr_mpoly_struct * V;
    gr_mpoly_struct ** C;
    gr_mpoly_t T;
    int status = GR_SUCCESS;

    V = flint_malloc(n * sizeof(gr_mpoly_struct));
    C = flint_malloc(n * sizeof(gr_mpoly_struct *));
    for (i = 0; i < n; i++)
    {
        gr_mpoly_init(V + i, ctx);
        status |= gr_mpoly_gen(V + i, i, ctx);
        C[i] = V + i;
    }
    gr_mpoly_init(T, ctx);
    status |= gr_mpoly_set_scalar(T, c, ctx);
    status |= gr_mpoly_add(V + v, V + v, T, ctx);

    status |= gr_mpoly_compose_gr_mpoly(T, A, C, ctx, ctx);
    gr_mpoly_swap(B, T, ctx);

    gr_mpoly_clear(T, ctx);
    for (i = 0; i < n; i++)
        gr_mpoly_clear(V + i, ctx);
    flint_free(V);
    flint_free(C);
    return status;
}

/*
    The irreducible factors over K of A, squarefree over K and primitive in
    x_v (every factor involving x_v), by the norms of the shifts s = s0,
    s0 + 1, ... (in the order 0, 1, -1, 2, -2, ...). GR_UNABLE if no shift
    gives a squarefree norm.
*/
static int
_trager(gr_mpoly_vec_t Af, const gr_mpoly_t A, slong v, slong s0,
                gr_mpoly_ctx_t ctx, const gr_mpoly_alg_ext_struct * ext)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx), * F = ext->F;
    slong i, j, n = GR_MPOLY_NVARS(ctx);
    gr_mpoly_ctx_t Bctx, Nctx;
    gr_mpoly_t As, B, M, N, D, G, T;
    gr_mpoly_vec_t fac;
    fmpz_vec_t exp;
    gr_ptr c, gen, cF;
    gr_poly_t p;
    int status = GR_UNABLE;

    gr_mpoly_ctx_init(Bctx, F, n + 1, ORD_LEX);
    _gr_mpoly_ctx_init_same_monomials(Nctx, F, ctx);
    gr_mpoly_init(As, ctx);
    gr_mpoly_init(B, Bctx);
    gr_mpoly_init(M, Bctx);
    gr_mpoly_init(N, Nctx);
    gr_mpoly_init(D, Nctx);
    gr_mpoly_init(G, ctx);
    gr_mpoly_init(T, ctx);
    gr_mpoly_vec_init(fac, 0, Nctx);
    fmpz_vec_init(exp, 0);
    c = gr_heap_init(K);
    gen = gr_heap_init(K);
    cF = gr_heap_init(F);
    gr_poly_init(p, F);

    /* m(t) and the generator t of K */
    {
        ulong * e = flint_calloc(n + 1, sizeof(ulong));
        int st = GR_SUCCESS;
        for (j = ext->m->length - 1; j >= 0; j--)
        {
            gr_srcptr mj = GR_ENTRY(ext->m->coeffs, j, F->sizeof_elem);
            if (gr_is_zero(mj, F) == T_TRUE)
                continue;
            e[n] = j;
            st |= gr_mpoly_push_term_scalar_ui(M, mj, e, Bctx);
        }
        flint_free(e);
        st |= gr_poly_gen(p, F);
        st |= ext->set(gen, p, K, ext->data);
        if (st != GR_SUCCESS)
        {
            status = st;
            goto cleanup;
        }
    }

    for (i = s0; i < ALG_FACTOR_SHIFTS; i++)
    {
        slong s = (i == 0) ? 0 : ((i % 2) ? (i + 1) / 2 : -(i / 2));
        int st;

        /* A_s = A(x_v - s t) */
        st = gr_mul_si(c, gen, -s, K);
        st |= _shift(As, A, v, c, ctx);
        st |= _ext_to_base(B, Bctx, As, ctx, ext);
        st |= gr_mpoly_resultant(B, M, B, n, Bctx);
        st |= _drop_last_var(N, Nctx, B, Bctx);
        if (st != GR_SUCCESS)
        {
            status = st;
            break;
        }

        /* the norm squarefree: prime to its derivative in x_v */
        st = gr_mpoly_derivative(D, N, v, Nctx);
        st |= gr_mpoly_gcd(D, N, D, Nctx);
        if (st != GR_SUCCESS)
        {
            status = st;
            break;
        }
        if (D->length != 1 || gr_mpoly_total_degree_si(D, Nctx) != 0)
            continue;

        status = gr_mpoly_factor(cF, fac, exp, N, 0, Nctx);
        if (status != GR_SUCCESS)
            break;

        gr_mpoly_vec_set_length(Af, 0, ctx);
        if (fac->length == 1)
        {
            gr_mpoly_vec_fit_length(Af, 1, ctx);
            status |= gr_mpoly_set(Af->entries + 0, A, ctx);
            Af->length = 1;
            break;
        }

        status |= gr_mul_si(c, gen, s, K);
        for (j = 0; j < fac->length && status == GR_SUCCESS; j++)
        {
            status |= _base_to_ext_same(T, ctx, fac->entries + j, Nctx, ext);
            status |= gr_mpoly_gcd(G, As, T, ctx);
            status |= _shift(G, G, v, c, ctx);
            gr_mpoly_vec_fit_length(Af, Af->length + 1, ctx);
            status |= gr_mpoly_canonical_associate(Af->entries + Af->length, NULL, G, ctx);
            Af->length++;
        }
        break;
    }

cleanup:
    gr_poly_clear(p, F);
    gr_heap_clear(c, K);
    gr_heap_clear(gen, K);
    gr_heap_clear(cF, F);
    gr_mpoly_vec_clear(fac, Nctx);
    fmpz_vec_clear(exp);
    gr_mpoly_clear(As, ctx);
    gr_mpoly_clear(B, Bctx);
    gr_mpoly_clear(M, Bctx);
    gr_mpoly_clear(N, Nctx);
    gr_mpoly_clear(D, Nctx);
    gr_mpoly_clear(G, ctx);
    gr_mpoly_clear(T, ctx);
    gr_mpoly_ctx_clear(Bctx);
    gr_mpoly_ctx_clear(Nctx);

    return status;
}

int
_gr_mpoly_factor_irred_alg(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx,
                                        const gr_mpoly_alg_ext_struct * ext)
{
    slong i, v, n = GR_MPOLY_NVARS(ctx);
    slong * degs;
    gr_mpoly_ctx_t Fctx;
    gr_mpoly_t AF;
    int in_base, status;

    if (A->length < 2 || n < 1)
    {
        gr_mpoly_vec_set_length(Af, 1, ctx);
        return gr_mpoly_set(Af->entries + 0, A, ctx);
    }

    /* the shift in a variable of least positive degree */
    degs = flint_malloc(n * sizeof(slong));
    gr_mpoly_degrees_si(degs, A, ctx);
    for (v = -1, i = 0; i < n; i++)
        if (degs[i] > 0 && (v < 0 || degs[i] < degs[v]))
            v = i;
    flint_free(degs);

    if (v < 0)
    {
        gr_mpoly_vec_set_length(Af, 1, ctx);
        return gr_mpoly_set(Af->entries + 0, A, ctx);
    }

    _gr_mpoly_ctx_init_same_monomials(Fctx, ext->F, ctx);
    gr_mpoly_init(AF, Fctx);

    status = _ext_in_base(&in_base, AF, Fctx, A, ctx, ext);

    if (status == GR_SUCCESS && !in_base)
    {
        status = _trager(Af, A, v, 0, ctx, ext);
    }
    else if (status == GR_SUCCESS)
    {
        /* the factors over F first, then each over K (with s != 0) */
        gr_mpoly_vec_t fac, t;
        fmpz_vec_t exp;
        gr_mpoly_t T;
        gr_ptr c;
        slong j;

        gr_mpoly_vec_init(fac, 0, Fctx);
        gr_mpoly_vec_init(t, 0, ctx);
        fmpz_vec_init(exp, 0);
        gr_mpoly_init(T, ctx);
        c = gr_heap_init(ext->F);

        status = gr_mpoly_factor(c, fac, exp, AF, 0, Fctx);
        gr_mpoly_vec_set_length(Af, 0, ctx);

        for (i = 0; i < fac->length && status == GR_SUCCESS; i++)
        {
            slong * d = flint_malloc(n * sizeof(slong));
            slong w;

            status |= _base_to_ext_same(T, ctx, fac->entries + i, Fctx, ext);
            gr_mpoly_degrees_si(d, T, ctx);
            for (w = -1, j = 0; j < n; j++)
                if (d[j] > 0 && (w < 0 || d[j] < d[w]))
                    w = j;
            flint_free(d);

            if (w < 0)
                continue;

            if (status == GR_SUCCESS)
                status = _trager(t, T, w, 1, ctx, ext);

            gr_mpoly_vec_fit_length(Af, Af->length + t->length, ctx);
            for (j = 0; j < t->length && status == GR_SUCCESS; j++)
            {
                gr_mpoly_swap(Af->entries + Af->length, t->entries + j, ctx);
                Af->length++;
            }
        }

        gr_heap_clear(c, ext->F);
        gr_mpoly_clear(T, ctx);
        fmpz_vec_clear(exp);
        gr_mpoly_vec_clear(fac, Fctx);
        gr_mpoly_vec_clear(t, ctx);
    }

    gr_mpoly_clear(AF, Fctx);
    gr_mpoly_ctx_clear(Fctx);

    return status;
}

int
_gr_mpoly_factor_core_alg(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx, void * data)
{
    return _gr_mpoly_factor_irred_alg(Af, A, ctx, (const gr_mpoly_alg_ext_struct *) data);
}

/* univariate factorization over K: the squarefree factorization, then
   the irreducible factors of each squarefree part */
int
_gr_poly_factor_alg(gr_ptr c, gr_vec_t fac, fmpz_vec_t mult, const gr_poly_t F,
                    const gr_mpoly_alg_ext_struct * ext, gr_ctx_t K)
{
    gr_ctx_t Pol;
    gr_mpoly_ctx_t ctx;
    gr_poly_vec_t sqf;
    fmpz_vec_t sqexp;
    gr_mpoly_t A;
    gr_mpoly_vec_t Af;
    gr_ptr lc;
    slong i, j, k, sz = K->sizeof_elem;
    int status;

    if (F->length == 0)
        return GR_DOMAIN;

    gr_ctx_init_gr_poly(Pol, K);
    gr_mpoly_ctx_init(ctx, K, 1, ORD_LEX);
    gr_poly_vec_init(sqf, 0, K);
    fmpz_vec_init(sqexp, 0);
    gr_mpoly_init(A, ctx);
    gr_mpoly_vec_init(Af, 0, ctx);
    lc = gr_heap_init(K);

    status = gr_poly_factor_squarefree(lc, sqf, sqexp, F, K);
    status |= gr_poly_set_scalar(c, GR_ENTRY(F->coeffs, F->length - 1, sz), K);

    gr_vec_set_length(fac, 0, Pol);
    fmpz_vec_set_length(mult, 0);

    for (i = 0; i < sqf->length && status == GR_SUCCESS; i++)
    {
        gr_poly_struct * f = sqf->entries + i;
        ulong e;

        /* f as a monic polynomial in one variable */
        status |= gr_mpoly_zero(A, ctx);
        for (j = f->length - 1; j >= 0 && status == GR_SUCCESS; j--)
        {
            gr_srcptr fj = GR_ENTRY(f->coeffs, j, sz);
            if (gr_is_zero(fj, K) == T_TRUE)
                continue;
            e = j;
            status |= gr_mpoly_push_term_scalar_ui(A, fj, &e, ctx);
        }
        status |= gr_mpoly_canonical_associate(A, NULL, A, ctx);

        if (status == GR_SUCCESS)
        {
            if (f->length == 2)
            {
                gr_mpoly_vec_set_length(Af, 1, ctx);
                gr_mpoly_swap(Af->entries + 0, A, ctx);
            }
            else
            {
                status = _gr_mpoly_factor_irred_alg(Af, A, ctx, ext);
            }
        }

        for (k = 0; k < Af->length && status == GR_SUCCESS; k++)
        {
            gr_mpoly_struct * a = Af->entries + k;
            gr_poly_t g;
            slong t;

            gr_poly_init(g, K);
            for (t = 0; t < a->length && status == GR_SUCCESS; t++)
            {
                gr_mpoly_get_term_exp_ui(&e, a, t, ctx);
                status |= gr_poly_set_coeff_scalar(g, e, GR_ENTRY(a->coeffs, t, sz), K);
            }
            status |= gr_vec_append(fac, g, Pol);
            fmpz_vec_append(mult, sqexp->entries + i);
            gr_poly_clear(g, K);
        }
    }

    gr_heap_clear(lc, K);
    gr_mpoly_vec_clear(Af, ctx);
    gr_mpoly_clear(A, ctx);
    fmpz_vec_clear(sqexp);
    gr_poly_vec_clear(sqf, K);
    gr_mpoly_ctx_clear(ctx);
    gr_ctx_clear(Pol);

    return status;
}
