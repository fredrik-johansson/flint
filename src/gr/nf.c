/*
    Copyright (C) 2023 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <stdlib.h>
#include <string.h>
#include "fexpr.h"
#include "fmpz.h"
#include "fmpq_poly.h"
#include "fmpz_mpoly.h"
#include "nf.h"
#include "nf_elem.h"
#include "fmpz_vec.h"
#include "fmpq_vec.h"
#include "fmpz_poly.h"
#include "nmod.h"
#include "nmod_poly.h"
#include "nmod_poly_factor.h"
#include "nmod_mat.h"
#include "fq_nmod.h"
#include "fq_nmod_mat.h"
#include "acb_poly.h"
#include "acb_mat.h"
#include "arb_fmpz_poly.h"
#include "ca/impl.h"
#include "gr.h"
#include "gr_generic.h"
#include "gr_vec.h"
#include "gr_mat.h"
#include "gr_poly.h"
#include "gr_mpoly.h"
#include "gr_generic.h"

typedef struct
{
    nf_struct * nf;
    char * var;
}
_gr_nf_ctx_t;

#define NF_CTX(ctx) (((_gr_nf_ctx_t *)(ctx))->nf)
#define NF_VAR(ctx) (((_gr_nf_ctx_t *)(ctx))->var)

/* (the size from which the modular determinant is used, measured) */
#define _GR_NF_DET_MODULAR_CUTOFF(d) 12
#define _GR_NF_SOLVE_MODULAR_CUTOFF(d) FLINT_MAX(16, (d) + 4)

static const char * default_var = "a";

static int
_gr_nf_ctx_write(gr_stream_t out, const gr_ctx_t ctx)
{
    int status = GR_SUCCESS;
    status |= gr_stream_write(out, "Number field ");
    status |= gr_stream_write_free(out, fmpq_poly_get_str_pretty(NF_CTX(ctx)->pol, NF_VAR(ctx)));
    return status;
}

static int _gr_nf_ctx_set_gen_name(gr_ctx_t ctx, const char * s)
{
    slong len;
    len = strlen(s);

    if (NF_VAR(ctx) == default_var)
        NF_VAR(ctx) = NULL;

    NF_VAR(ctx) = flint_realloc(NF_VAR(ctx), len + 1);
    memcpy(NF_VAR(ctx), s, len + 1);
    return GR_SUCCESS;
}

static int _gr_nf_ctx_set_gen_names(gr_ctx_t ctx, const char ** s)
{
    return _gr_nf_ctx_set_gen_name(ctx, s[0]);
}

static int
_gr_nf_ctx_gen_name(char ** name, slong i, gr_ctx_t ctx)
{
    if (i != 0)
        return GR_DOMAIN;

    char * var = NF_VAR(ctx);
    size_t len = strlen(var);
    * name = flint_malloc(len + 1);
    if (* name == NULL)
        return GR_UNABLE;
    strncpy(* name, var, len + 1);

    return GR_SUCCESS;
}

static void
_gr_nf_ctx_clear(gr_ctx_t ctx)
{
    nf_clear(NF_CTX(ctx));
    flint_free(NF_CTX(ctx));
    if (NF_VAR(ctx) != default_var)
        flint_free(NF_VAR(ctx));
}

static void
_gr_nf_init(nf_elem_t x, const gr_ctx_t ctx)
{
    nf_elem_init(x, NF_CTX(ctx));
}

static void
_gr_nf_clear(nf_elem_t x, const gr_ctx_t ctx)
{
    nf_elem_clear(x, NF_CTX(ctx));
}

static void
_gr_nf_swap(nf_elem_t x, nf_elem_t y, const gr_ctx_t ctx)
{
    nf_elem_t t;
    *t = *x;
    *x = *y;
    *y = *t;
}

static void
_gr_nf_set_shallow(nf_elem_t res, const nf_elem_t x, const gr_ctx_t ctx)
{
    *res = *x;
}

static int
_gr_nf_randtest(nf_elem_t res, flint_rand_t state, const gr_ctx_t ctx)
{
    switch (n_randint(state, 10))
    {
        case 0:
            nf_elem_randtest(res, state, 100, NF_CTX(ctx));
            break;
        default:
            nf_elem_randtest(res, state, 10, NF_CTX(ctx));
    }

    return GR_SUCCESS;
}

static int
_gr_nf_write(gr_stream_t out, const nf_elem_t x, const gr_ctx_t ctx)
{
    return gr_stream_write_free(out, nf_elem_get_str_pretty(x, NF_VAR(ctx), NF_CTX(ctx)));
}

static int
_gr_nf_gen(nf_elem_t x, const gr_ctx_t ctx)
{
    nf_elem_gen(x, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_zero(nf_elem_t x, const gr_ctx_t ctx)
{
    nf_elem_zero(x, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_one(nf_elem_t x, const gr_ctx_t ctx)
{
    nf_elem_one(x, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_set_si(nf_elem_t res, slong v, const gr_ctx_t ctx)
{
    nf_elem_set_si(res, v, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_set_ui(nf_elem_t res, ulong v, const gr_ctx_t ctx)
{
    nf_elem_set_ui(res, v, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_set_fmpz(nf_elem_t res, const fmpz_t v, const gr_ctx_t ctx)
{
    nf_elem_set_fmpz(res, v, NF_CTX(ctx));
    return GR_SUCCESS;
}

#if 0
static int
_gr_nf_set_fmpq(nf_elem_t res, const fmpq_t v, const gr_ctx_t ctx)
{
    nf_elem_set_fmpq(res, v, NF_CTX(ctx));
    return GR_SUCCESS;
}
#endif

static int
_gr_nf_set_other(nf_elem_t res, gr_ptr v, gr_ctx_t v_ctx, gr_ctx_t ctx)
{
    if (v_ctx->which_ring == GR_CTX_NF && ctx->which_ring == GR_CTX_NF)
    {
        if (fmpq_poly_equal(NF_CTX(v_ctx)->pol, NF_CTX(ctx)->pol))
        {
            nf_elem_set(res, v, NF_CTX(ctx));
            return GR_SUCCESS;
        }
/*
        else if (nf_elem_is_rational(v, NF_CTX(v_ctx)))
        {
            fmpq_t t;
            fmpq_init(t);
            nf_elem_get_fmpq(t, v, NF_CTX(v_ctx));
            nf_elem_set_fmpq(res, t, NF_CTX(ctx));
            fmpq_clear(t);
        }
*/
        else
        {
            return GR_UNABLE;
        }
    }

    return gr_generic_set_other(res, v, v_ctx, ctx);
}

static int
_gr_nf_get_fexpr(fexpr_t res, const nf_elem_t a, const gr_ctx_t ctx)
{
    fexpr_t var;
    fexpr_init(var);
    fexpr_set_symbol_str(var, NF_VAR(ctx));
    fexpr_set_nf_elem(res, a, NF_CTX(ctx), var);
    fexpr_clear(var);
    return GR_SUCCESS;
}

static int
_gr_nf_set_fexpr(nf_elem_t res, fexpr_vec_t inp, gr_vec_t out, const fexpr_t expr, gr_ctx_t ctx)
{
    fexpr_t var;
    nf_elem_t gen;
    int status;

    fexpr_init(var);

    fexpr_set_symbol_str(var, NF_VAR(ctx));
    nf_elem_init(gen, NF_CTX(ctx));
    nf_elem_gen(gen, NF_CTX(ctx));

    /* todo: pop after use? */
    fexpr_vec_append(inp, var);
    GR_MUST_SUCCEED(gr_vec_append(out, gen, ctx));

    fexpr_clear(var);
    nf_elem_clear(gen, NF_CTX(ctx));

    status = gr_generic_set_fexpr(res, inp, out, expr, ctx);

    return status;
}

static truth_t
_gr_nf_is_zero(const nf_elem_t x, const gr_ctx_t ctx)
{
    return nf_elem_is_zero(x, NF_CTX(ctx)) ? T_TRUE : T_FALSE;
}

static truth_t
_gr_nf_is_one(const nf_elem_t x, const gr_ctx_t ctx)
{
    return nf_elem_is_one(x, NF_CTX(ctx)) ? T_TRUE : T_FALSE;
}

static truth_t
_gr_nf_is_neg_one(const nf_elem_t x, const gr_ctx_t ctx)
{
    return nf_elem_equal_si(x, -1, NF_CTX(ctx)) ? T_TRUE : T_FALSE;
}

static truth_t
_gr_nf_equal(const nf_elem_t x, const nf_elem_t y, const gr_ctx_t ctx)
{
    return nf_elem_equal(x, y, NF_CTX(ctx)) ? T_TRUE : T_FALSE;
}

static int
_gr_nf_set(nf_elem_t res, const nf_elem_t x, const gr_ctx_t ctx)
{
    nf_elem_set(res, x, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_neg(nf_elem_t res, const nf_elem_t x, const gr_ctx_t ctx)
{
    nf_elem_neg(res, x, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_add(nf_elem_t res, const nf_elem_t x, const nf_elem_t y, const gr_ctx_t ctx)
{
    nf_elem_add(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_add_si(nf_elem_t res, const nf_elem_t x, slong y, const gr_ctx_t ctx)
{
    nf_elem_add_si(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}

/*
static int
_gr_nf_add_ui(nf_elem_t res, const nf_elem_t x, ulong y, const gr_ctx_t ctx)
{
    nf_elem_add_ui(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}
*/

static int
_gr_nf_add_fmpz(nf_elem_t res, const nf_elem_t x, const fmpz_t y, const gr_ctx_t ctx)
{
    nf_elem_add_fmpz(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_add_fmpq(nf_elem_t res, const nf_elem_t x, const fmpq_t y, const gr_ctx_t ctx)
{
    nf_elem_add_fmpq(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_sub(nf_elem_t res, const nf_elem_t x, const nf_elem_t y, const gr_ctx_t ctx)
{
    nf_elem_sub(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_sub_si(nf_elem_t res, const nf_elem_t x, slong y, const gr_ctx_t ctx)
{
    nf_elem_sub_si(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}

/*
static int
_gr_nf_sub_ui(nf_elem_t res, const nf_elem_t x, ulong y, const gr_ctx_t ctx)
{
    nf_elem_sub_ui(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}
*/

static int
_gr_nf_sub_fmpz(nf_elem_t res, const nf_elem_t x, const fmpz_t y, const gr_ctx_t ctx)
{
    nf_elem_sub_fmpz(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_sub_fmpq(nf_elem_t res, const nf_elem_t x, const fmpq_t y, const gr_ctx_t ctx)
{
    nf_elem_sub_fmpq(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_mul(nf_elem_t res, const nf_elem_t x, const nf_elem_t y, const gr_ctx_t ctx)
{
    nf_elem_mul(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_mul_si(nf_elem_t res, const nf_elem_t x, slong y, const gr_ctx_t ctx)
{
    nf_elem_scalar_mul_si(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}

/*
static int
_gr_nf_mul_ui(nf_elem_t res, const nf_elem_t x, ulong y, const gr_ctx_t ctx)
{
    nf_elem_scalar_mul_ui(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}
*/

static int
_gr_nf_mul_fmpz(nf_elem_t res, const nf_elem_t x, const fmpz_t y, const gr_ctx_t ctx)
{
    nf_elem_scalar_mul_fmpz(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_mul_fmpq(nf_elem_t res, const nf_elem_t x, const fmpq_t y, const gr_ctx_t ctx)
{
    nf_elem_scalar_mul_fmpq(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_mul_two(nf_elem_t res, const nf_elem_t x, const gr_ctx_t ctx)
{
    nf_elem_add(res, x, x, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_sqr(nf_elem_t res, const nf_elem_t x, const gr_ctx_t ctx)
{
    nf_elem_mul(res, x, x, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_inv(nf_elem_t res, const nf_elem_t x, const gr_ctx_t ctx)
{
    if (nf_elem_is_zero(x, NF_CTX(ctx)))
        return GR_DOMAIN;

    nf_elem_inv(res, x, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_div(nf_elem_t res, const nf_elem_t x, const nf_elem_t y, const gr_ctx_t ctx)
{
    if (nf_elem_is_zero(y, NF_CTX(ctx)))
        return GR_DOMAIN;
    nf_elem_div(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_div_si(nf_elem_t res, const nf_elem_t x, slong y, const gr_ctx_t ctx)
{
    if (y == 0)
        return GR_DOMAIN;
    nf_elem_scalar_div_si(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}

/*
static int
_gr_nf_div_ui(nf_elem_t res, const nf_elem_t x, ulong y, const gr_ctx_t ctx)
{
    if (y == 0)
        return GR_DOMAIN;
    nf_elem_scalar_div_ui(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}
*/

static int
_gr_nf_div_fmpz(nf_elem_t res, const nf_elem_t x, const fmpz_t y, const gr_ctx_t ctx)
{
    if (fmpz_is_zero(y))
        return GR_DOMAIN;
    nf_elem_scalar_div_fmpz(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_div_fmpq(nf_elem_t res, const nf_elem_t x, const fmpq_t y, const gr_ctx_t ctx)
{
    if (fmpq_is_zero(y))
        return GR_DOMAIN;
    nf_elem_scalar_div_fmpq(res, x, y, NF_CTX(ctx));
    return GR_SUCCESS;
}

static truth_t
_gr_nf_is_invertible(const nf_elem_t x, const gr_ctx_t ctx)
{
    return nf_elem_is_zero(x, NF_CTX(ctx)) ? T_FALSE : T_TRUE;
}

static int
_gr_nf_pow_ui(nf_elem_t res, const nf_elem_t x, ulong exp, const gr_ctx_t ctx)
{
    nf_elem_pow(res, x, exp, NF_CTX(ctx));
    return GR_SUCCESS;
}

static int
_gr_nf_numerator(nf_elem_t res, const nf_elem_t x, const gr_ctx_t ctx)
{
    if (NF_CTX(ctx)->flag & NF_LINEAR)
    {
        fmpz_set(LNF_ELEM_NUMREF(res), LNF_ELEM_NUMREF(x));
        fmpz_one(LNF_ELEM_DENREF(res));
    }
    else if (NF_CTX(ctx)->flag & NF_QUADRATIC)
    {
        fmpz_set(QNF_ELEM_NUMREF(res), QNF_ELEM_NUMREF(x));
        fmpz_set(QNF_ELEM_NUMREF(res) + 1, QNF_ELEM_NUMREF(x) + 1);
        fmpz_one(QNF_ELEM_DENREF(res));
    }
    else
    {
        fmpq_poly_set(NF_ELEM(res), NF_ELEM(x));
        fmpz_one(NF_ELEM_DENREF(res));
    }

    return GR_SUCCESS;
}

static int
_gr_nf_denominator(nf_elem_t res, const nf_elem_t x, const gr_ctx_t ctx)
{
    if (NF_CTX(ctx)->flag & NF_LINEAR)
    {
        fmpz_set(LNF_ELEM_NUMREF(res), LNF_ELEM_DENREF(x));
        fmpz_one(LNF_ELEM_DENREF(res));
    }
    else if (NF_CTX(ctx)->flag & NF_QUADRATIC)
    {
        fmpz_set(QNF_ELEM_NUMREF(res), QNF_ELEM_DENREF(x));
        fmpz_zero(QNF_ELEM_NUMREF(res) + 1);
        fmpz_one(QNF_ELEM_DENREF(res));
    }
    else
    {
        fmpq_poly_set_fmpz(NF_ELEM(res), NF_ELEM_DENREF(x));
        fmpz_one(NF_ELEM_DENREF(res));
    }

    return GR_SUCCESS;
}

/* todo: dot products, without intermediate reductions? */
/* todo: polynomial multiplication, etc. */



/* Factorization by Trager's norm method (gr_mpoly/factor_alg.c), the
   field as Q[a]/(m) */

static int
_gr_nf_ext_get(gr_poly_t res, gr_srcptr x, gr_ctx_t ctx, void * data)
{
    fmpq_poly_t t;
    int status;
    fmpq_poly_init(t);
    nf_elem_get_fmpq_poly(t, x, NF_CTX(ctx));
    status = gr_poly_set_fmpq_poly(res, t, (gr_ctx_struct *) data);
    fmpq_poly_clear(t);
    return status;
}

static int
_gr_nf_ext_set(gr_ptr res, const gr_poly_t p, gr_ctx_t ctx, void * FLINT_UNUSED(data))
{
    fmpq_poly_t t;
    slong i;
    fmpq_poly_init(t);
    for (i = 0; i < p->length; i++)
        fmpq_poly_set_coeff_fmpq(t, i, ((const fmpq *) p->coeffs) + i);
    nf_elem_set_fmpq_poly(res, t, NF_CTX(ctx));
    fmpq_poly_clear(t);
    return GR_SUCCESS;
}

typedef struct
{
    gr_ctx_t QQ;
    gr_poly_t m;
    gr_mpoly_alg_ext_struct ext;
}
_gr_nf_ext_struct;

static void
_gr_nf_ext_init(_gr_nf_ext_struct * E, gr_ctx_t ctx)
{
    gr_ctx_init_fmpq(E->QQ);
    gr_poly_init(E->m, E->QQ);
    GR_MUST_SUCCEED(gr_poly_set_fmpq_poly(E->m, NF_CTX(ctx)->pol, E->QQ));
    E->ext.F = E->QQ;
    E->ext.m = E->m;
    E->ext.get = _gr_nf_ext_get;
    E->ext.set = _gr_nf_ext_set;
    E->ext.data = E->QQ;
}

static void
_gr_nf_ext_clear(_gr_nf_ext_struct * E)
{
    gr_poly_clear(E->m, E->QQ);
    gr_ctx_clear(E->QQ);
}

static int
_gr_nf_poly_factor(gr_ptr c, gr_vec_t fac, fmpz_vec_t mult, gr_srcptr elt,
                      int FLINT_UNUSED(flags), gr_ctx_t ctx)
{
    _gr_nf_ext_struct E;
    int status;
    _gr_nf_ext_init(&E, ctx);
    status = _gr_poly_factor_alg(c, fac, mult, elt, &E.ext, ctx);
    _gr_nf_ext_clear(&E);
    return status;
}

static int
_gr_nf_mpoly_factor(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp,
        const gr_mpoly_t A, int FLINT_UNUSED(flags), gr_mpoly_ctx_t ctx)
{
    _gr_nf_ext_struct E;
    int status;
    _gr_nf_ext_init(&E, GR_MPOLY_CCTX(ctx));
    status = _gr_mpoly_factor_reduce(c, fac, exp, A, ctx, _gr_mpoly_factor_core_alg, &E.ext);
    _gr_nf_ext_clear(&E);
    return status;
}

/*
    Gcds over the number field: modular (_gr_mpoly_gcd_flat) over its flat
    field Q[a]/(m), m the defining polynomial with its denominators
    cleared; otherwise (small inputs) the generic algorithms.
*/

/* P = D A over Z (in x_1, ..., x_n, a), D the lcm of the denominators */
static int
_nf_ff_flat(fmpz_mpoly_struct * P, const gr_mpoly_t A, gr_mpoly_ctx_t ctx, gr_mpoly_flat_field_struct * FF)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    nf_struct * nf = NF_CTX(K);
    slong i, l, n = FF->n, sz = K->sizeof_elem;
    fmpq_poly_t q;
    fmpz_t D, c, v;
    ulong * e;

    if (A->bits > FLINT_BITS)
        return GR_UNABLE;

    fmpq_poly_init(q);
    fmpz_init(D);
    fmpz_init(c);
    fmpz_init(v);
    e = flint_calloc(n + 1, sizeof(ulong));

    fmpz_one(D);
    for (i = 0; i < A->length; i++)
    {
        nf_elem_get_fmpq_poly(q, GR_ENTRY(A->coeffs, i, sz), nf);
        fmpz_lcm(D, D, fmpq_poly_denref(q));
    }

    fmpz_mpoly_zero(P, FF->Z);
    for (i = 0; i < A->length; i++)
    {
        nf_elem_get_fmpq_poly(q, GR_ENTRY(A->coeffs, i, sz), nf);
        gr_mpoly_get_term_exp_ui(e, A, i, ctx);
        fmpz_divexact(c, D, fmpq_poly_denref(q));
        for (l = q->length - 1; l >= 0; l--)
        {
            if (fmpz_is_zero(q->coeffs + l))
                continue;
            e[n] = l;
            fmpz_mul(v, c, q->coeffs + l);
            fmpz_mpoly_push_term_fmpz_ui(P, v, e, FF->Z);
        }
    }
    fmpz_mpoly_sort_terms(P, FF->Z);
    fmpz_mpoly_combine_like_terms(P, FF->Z);

    flint_free(e);
    fmpz_clear(c);
    fmpz_clear(D);
    fmpz_clear(v);
    fmpq_poly_clear(q);
    return GR_SUCCESS;
}

/* A = P (not made canonical) */
static int
_nf_ff_unflat(gr_mpoly_t A, gr_mpoly_ctx_t ctx, const fmpz_mpoly_struct * P, gr_mpoly_flat_field_struct * FF)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    nf_struct * nf = NF_CTX(K);
    slong i, i0, l, n = FF->n;
    ulong * f, * e;
    fmpq_poly_t q;
    gr_ptr u;
    int status = GR_SUCCESS;

    f = flint_malloc((n + 1) * sizeof(ulong));
    e = flint_malloc(FLINT_MAX(n, 1) * sizeof(ulong));
    fmpq_poly_init(q);
    u = gr_heap_init(K);

    status |= gr_mpoly_zero(A, ctx);

    /* (lex with the x first: the terms of one monomial in x are consecutive) */
    for (i0 = 0; i0 < P->length && status == GR_SUCCESS; )
    {
        fmpz_mpoly_get_term_exp_ui(f, P, i0, FF->Z);
        memcpy(e, f, n * sizeof(ulong));
        fmpq_poly_zero(q);
        for (i = i0; i < P->length; i++)
        {
            fmpz_mpoly_get_term_exp_ui(f, P, i, FF->Z);
            for (l = 0; l < n; l++)
                if (f[l] != e[l])
                    break;
            if (l < n)
                break;
            fmpq_poly_set_coeff_fmpz(q, f[n], P->coeffs + i);
        }
        i0 = i;

        if (q->length >= nf->pol->length)
            fmpq_poly_rem(q, q, nf->pol);
        nf_elem_set_fmpq_poly(u, q, nf);
        if (!nf_elem_is_zero(u, nf))
            status |= gr_mpoly_push_term_scalar_ui(A, u, e, ctx);
    }

    gr_mpoly_sort_terms(A, ctx);
    status |= gr_mpoly_combine_like_terms(A, ctx);

    gr_heap_clear(u, K);
    fmpq_poly_clear(q);
    flint_free(f);
    flint_free(e);
    return status;
}

static void
_nf_ff_init(gr_mpoly_flat_field_struct * FF, gr_ctx_t ctx, slong n)
{
    nf_struct * nf = NF_CTX(ctx);
    slong l;
    fmpz_poly_t m;

    FF->n = n;
    FF->k = 1;
    FF->r = 0;
    FF->Z = flint_malloc(sizeof(fmpz_mpoly_ctx_struct));
    fmpz_mpoly_ctx_init(FF->Z, n + 1, ORD_LEX);
    FF->M = flint_malloc(sizeof(fmpz_mpoly_struct));
    FF->K = flint_malloc(sizeof(gr_ctx_struct *));
    FF->K[0] = ctx;
    FF->tmap = flint_malloc(sizeof(slong));
    FF->tback = flint_malloc((n + 1) * sizeof(slong));
    for (l = 0; l <= n; l++)
        FF->tback[l] = -1;
    FF->flat = _nf_ff_flat;
    FF->unflat = _nf_ff_unflat;
    FF->data = NULL;

    /* the defining polynomial with its denominator cleared, in a */
    fmpz_mpoly_init(FF->M, FF->Z);
    fmpz_poly_init(m);
    fmpq_poly_get_numerator(m, nf->pol);
    {
        ulong * f = flint_calloc(n + 1, sizeof(ulong));
        for (l = m->length - 1; l >= 0; l--)
        {
            if (fmpz_is_zero(m->coeffs + l))
                continue;
            f[n] = l;
            fmpz_mpoly_push_term_fmpz_ui(FF->M, m->coeffs + l, f, FF->Z);
        }
        flint_free(f);
    }
    fmpz_poly_clear(m);
}

static int
_gr_nf_gcd_core(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B,
            const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx, void * data)
{
    gr_mpoly_flat_field_struct FF;
    int status = GR_UNABLE;

    if (_gr_mpoly_gcd_flat_suits(fmpq_poly_degree(NF_CTX(GR_MPOLY_CCTX(ctx))->pol), A->length, B->length))
    {
        _nf_ff_init(&FF, GR_MPOLY_CCTX(ctx), GR_MPOLY_NVARS(ctx));
        status = _gr_mpoly_gcd_flat(G, Abar, Bbar, A, B, ctx, &FF);
        _gr_mpoly_flat_field_clear(&FF);
    }

    if (status == GR_UNABLE)
        status = _gr_mpoly_gcd_core_default(G, Abar, Bbar, A, B, L, ctx, data);

    return status;
}

static int
_gr_nf_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    return _gr_mpoly_gcd_cofactors_reduce(G, Abar, Bbar, A, B, ctx, _gr_nf_gcd_core, NULL);
}

static int
_gr_nf_poly_gcd(gr_ptr G, slong * lenG, gr_srcptr A, slong lenA,
        gr_srcptr B, slong lenB, gr_ctx_t ctx)
{
    int status = GR_UNABLE;

    if (lenB >= 2 && fmpq_poly_degree(NF_CTX(ctx)->pol) >= 2 &&
        _gr_poly_gcd_flat_suits(fmpq_poly_degree(NF_CTX(ctx)->pol), lenA, lenB))
    {
        gr_mpoly_flat_field_struct FF;
        gr_poly_t a, b, g;

        _nf_ff_init(&FF, ctx, 1);
        a->coeffs = (gr_ptr) A;
        a->length = a->alloc = lenA;
        b->coeffs = (gr_ptr) B;
        b->length = b->alloc = lenB;
        gr_poly_init(g, ctx);
        status = _gr_poly_gcd_flat(g, a, b, ctx, &FF);
        if (status == GR_SUCCESS)
        {
            _gr_vec_swap(G, g->coeffs, g->length, ctx);
            *lenG = g->length;
            /* (g now holds the old entries of G) */
            g->length = 0;
        }
        gr_poly_clear(g, ctx);
        _gr_mpoly_flat_field_clear(&FF);
    }

    if (status == GR_UNABLE)
        status = _gr_poly_gcd_generic(G, lenG, A, lenA, B, lenB, ctx);

    return status;
}

/*
    Modular linear algebra over the number field K = Q(a) = Q[a]/(m),
    m = c a^d + ... the defining polynomial with its denominators cleared
    (integral and primitive). With b = c a, which is integral with the
    monic minimal polynomial mt(x) = c^(d-1) m(x / c), the rows of a matrix
    scaled by integers have entries in Z[b]:

    - modulo a prime p not dividing c at which mt is squarefree,
      Z[b] / (p) = prod F_p[x] / (f_i) for the factors f_i of mt, in which
      the images are computed (nmod_mat, fq_nmod_mat) and combined by the
      Chinese remainder theorem (idempotents modulo mt);

    - the determinant of an integral matrix lies in Z[b]; its coordinates
      are bounded through the embeddings: |sigma_i(det)| <= H_i, the
      Hadamard bound of the conjugate matrix at the root beta_i of mt,
      and the coordinates are V^(-1) (sigma_i(det))_i, V the Vandermonde
      matrix of the roots (ball arithmetic), so that the Chinese remainder
      theorem over enough primes gives the determinant exactly;

    - the solution of A X = B has rational coordinates in the basis of
      powers of a, reconstructed by the Chinese remainder theorem and
      rational reconstruction; a reconstruction which predicts the image
      of the next prime is checked by the multiplication A X = B over K.
      A singular image at a prime is unlucky (discarded) unless the
      determinant, computed as above, is zero (GR_DOMAIN).
*/

typedef struct
{
    nmod_t mod;
    slong d;
    nmod_poly_t mt;
    slong nfac;
    nmod_poly_struct * fac;
    fq_nmod_ctx_struct * fq;
    nmod_poly_struct * idem;
}
_nf_modp_struct;

/* the integral data of nf: m (numerator of the defining polynomial), c, mt */
typedef struct
{
    slong d;
    fmpz_poly_t m;
    fmpz_t c;
    fmpz_poly_t mt;
}
_nf_int_struct;

static void
_nf_int_init(_nf_int_struct * I, const nf_t nf)
{
    slong j, d = fmpq_poly_degree(nf->pol);
    fmpz_t cp;

    I->d = d;
    fmpz_poly_init(I->m);
    fmpz_poly_init(I->mt);
    fmpz_init(I->c);
    fmpz_init(cp);
    fmpq_poly_get_numerator(I->m, nf->pol);
    fmpz_poly_primitive_part(I->m, I->m);
    fmpz_set(I->c, I->m->coeffs + d);
    /* mt = sum_j m_j c^(d-1-j) x^j + x^d */
    fmpz_one(cp);
    fmpz_poly_fit_length(I->mt, d + 1);
    for (j = d - 1; j >= 0; j--)
    {
        fmpz_poly_set_coeff_fmpz(I->mt, j, I->m->coeffs + j);
        fmpz_mul(I->mt->coeffs + j, I->mt->coeffs + j, cp);
        fmpz_mul(cp, cp, I->c);
    }
    fmpz_poly_set_coeff_ui(I->mt, d, 1);
    fmpz_clear(cp);
}

static void
_nf_int_clear(_nf_int_struct * I)
{
    fmpz_poly_clear(I->m);
    fmpz_poly_clear(I->mt);
    fmpz_clear(I->c);
}

/* 0 if p is unusable (divides c, or mt is not squarefree modulo p) */
static int
_nf_modp_init(_nf_modp_struct * P, const _nf_int_struct * I, ulong p)
{
    nmod_poly_factor_t fac;
    nmod_poly_t q, g, s, t;
    slong i;

    nmod_init(&P->mod, p);
    P->d = I->d;
    P->nfac = 0;
    P->fac = NULL;
    P->fq = NULL;
    P->idem = NULL;
    nmod_poly_init(P->mt, p);

    if (fmpz_fdiv_ui(I->c, p) == 0)
        return 0;

    fmpz_poly_get_nmod_poly(P->mt, I->mt);
    if (!nmod_poly_is_squarefree(P->mt))
        return 0;

    nmod_poly_factor_init(fac);
    nmod_poly_factor(fac, P->mt);
    P->nfac = fac->num;
    P->fac = flint_malloc(fac->num * sizeof(nmod_poly_struct));
    P->idem = flint_malloc(fac->num * sizeof(nmod_poly_struct));
    P->fq = flint_malloc(fac->num * sizeof(fq_nmod_ctx_struct));
    nmod_poly_init(q, p);
    nmod_poly_init(g, p);
    nmod_poly_init(s, p);
    nmod_poly_init(t, p);
    for (i = 0; i < fac->num; i++)
    {
        nmod_poly_init(P->fac + i, p);
        nmod_poly_init(P->idem + i, p);
        nmod_poly_make_monic(P->fac + i, fac->p + i);
        if (P->fac[i].length > 2)
            fq_nmod_ctx_init_modulus(P->fq + i, P->fac + i, "z");
        if (fac->num == 1)
            nmod_poly_one(P->idem + i);
        else
        {
            nmod_poly_div(q, P->mt, P->fac + i);
            nmod_poly_xgcd(g, s, t, q, P->fac + i);
            nmod_poly_mulmod(P->idem + i, q, s, P->mt);
        }
    }
    nmod_poly_clear(q);
    nmod_poly_clear(g);
    nmod_poly_clear(s);
    nmod_poly_clear(t);
    nmod_poly_factor_clear(fac);
    return 1;
}

static void
_nf_modp_clear(_nf_modp_struct * P)
{
    slong i;
    for (i = 0; i < P->nfac; i++)
    {
        if (P->fac[i].length > 2)
            fq_nmod_ctx_clear(P->fq + i);
        nmod_poly_clear(P->fac + i);
        nmod_poly_clear(P->idem + i);
    }
    flint_free(P->fac);
    flint_free(P->idem);
    flint_free(P->fq);
    nmod_poly_clear(P->mt);
}

/* res = sum_i v_i e_i modulo mt (v_i modulo f_i) */
static void
_nf_modp_combine(nmod_poly_t res, const nmod_poly_struct * v, const _nf_modp_struct * P)
{
    slong i;
    nmod_poly_t t;
    if (P->nfac == 1)
    {
        nmod_poly_set(res, v);
        return;
    }
    nmod_poly_init_mod(t, P->mod);
    nmod_poly_zero(res);
    for (i = 0; i < P->nfac; i++)
    {
        nmod_poly_mulmod(t, v + i, P->idem + i, P->mt);
        nmod_poly_add(res, res, t);
    }
    nmod_poly_clear(t);
}

/* the integral matrix over Z[b]: entry (i, j) of [A | B] times s_i (the
   scaling of row i: the lcm of the denominators of the row times
   c^(d-1)), as polynomials in b; s is the vector of the s_i */
static void
_nf_mat_integral(fmpz_poly_struct * E, fmpz * s, const gr_mat_t A, const gr_mat_t B,
        const _nf_int_struct * I, gr_ctx_t ctx)
{
    nf_struct * nf = NF_CTX(ctx);
    slong i, j, l, n = A->r, c = A->c, cb = (B == NULL) ? 0 : B->c, d = I->d;
    fmpq_poly_t q;
    fmpz_t L, t, cd;

    fmpq_poly_init(q);
    fmpz_init(L);
    fmpz_init(t);
    fmpz_init(cd);
    fmpz_pow_ui(cd, I->c, d - 1);

    for (i = 0; i < n; i++)
    {
        fmpz_one(L);
        for (j = 0; j < c + cb; j++)
        {
            gr_srcptr x = (j < c) ? gr_mat_entry_srcptr(A, i, j, ctx) : gr_mat_entry_srcptr(B, i, j - c, ctx);
            nf_elem_get_den(t, x, nf);
            fmpz_lcm(L, L, t);
        }
        fmpz_mul(s + i, L, cd);

        for (j = 0; j < c + cb; j++)
        {
            gr_srcptr x = (j < c) ? gr_mat_entry_srcptr(A, i, j, ctx) : gr_mat_entry_srcptr(B, i, j - c, ctx);
            fmpz_poly_struct * e = E + i * (c + cb) + j;
            nf_elem_get_fmpq_poly(q, x, nf);
            fmpz_divexact(t, L, fmpq_poly_denref(q));
            fmpz_poly_zero(e);
            /* coefficient of b^l: q_l (L / den) c^(d-1-l) */
            for (l = q->length - 1; l >= 0; l--)
            {
                fmpz_t u;
                if (fmpz_is_zero(q->coeffs + l))
                    continue;
                fmpz_init(u);
                fmpz_pow_ui(u, I->c, d - 1 - l);
                fmpz_mul(u, u, t);
                fmpz_mul(u, u, q->coeffs + l);
                fmpz_poly_set_coeff_fmpz(e, l, u);
                fmpz_clear(u);
            }
        }
    }

    fmpq_poly_clear(q);
    fmpz_clear(L);
    fmpz_clear(t);
    fmpz_clear(cd);
}

/* the image of the integral entry e in factor i: a polynomial modulo f_i */
static void
_nf_modp_entry(nmod_poly_t res, const fmpz_poly_t e, slong i, const _nf_modp_struct * P)
{
    fmpz_poly_get_nmod_poly(res, e);
    nmod_poly_rem(res, res, P->fac + i);
}

/* det of the n x n integral matrix E (row stride n) modulo p, as a
   polynomial modulo mt */
static void
_nf_modp_det(nmod_poly_t res, const fmpz_poly_struct * E, slong n, const _nf_modp_struct * P)
{
    slong i, j, k;
    nmod_poly_struct * v = flint_malloc(P->nfac * sizeof(nmod_poly_struct));
    nmod_poly_t t;

    nmod_poly_init_mod(t, P->mod);
    for (k = 0; k < P->nfac; k++)
    {
        nmod_poly_init_mod(v + k, P->mod);
        if (P->fac[k].length == 2)
        {
            nmod_mat_t M;
            nmod_mat_init(M, n, n, P->mod.n);
            for (i = 0; i < n; i++)
                for (j = 0; j < n; j++)
                {
                    _nf_modp_entry(t, E + i * n + j, k, P);
                    nmod_mat_entry(M, i, j) = (t->length == 0) ? 0 : t->coeffs[0];
                }
            nmod_poly_set_coeff_ui(v + k, 0, nmod_mat_det(M));
            nmod_mat_clear(M);
        }
        else
        {
            fq_nmod_ctx_struct * fq = P->fq + k;
            fq_nmod_mat_t M;
            slong * perm, rank;
            fq_nmod_t u;
            fq_nmod_mat_init(M, n, n, fq);
            fq_nmod_init(u, fq);
            perm = flint_malloc(FLINT_MAX(n, 1) * sizeof(slong));
            for (i = 0; i < n; i++)
                for (j = 0; j < n; j++)
                    _nf_modp_entry(fq_nmod_mat_entry(M, i, j), E + i * n + j, k, P);
            rank = fq_nmod_mat_lu(perm, M, 1, fq);
            if (rank < n)
                fq_nmod_zero(u, fq);
            else
            {
                slong parity = 0;
                fq_nmod_one(u, fq);
                for (i = 0; i < n; i++)
                    fq_nmod_mul(u, u, fq_nmod_mat_entry(M, i, i), fq);
                /* the sign of the permutation */
                for (i = 0; i < n; i++)
                    for (j = i + 1; j < n; j++)
                        parity ^= (perm[i] > perm[j]);
                if (parity)
                    fq_nmod_neg(u, u, fq);
            }
            nmod_poly_set(v + k, u);
            flint_free(perm);
            fq_nmod_clear(u, fq);
            fq_nmod_mat_clear(M, fq);
        }
    }
    _nf_modp_combine(res, v, P);
    for (k = 0; k < P->nfac; k++)
        nmod_poly_clear(v + k);
    flint_free(v);
    nmod_poly_clear(t);
}

/* an upper bound for the absolute values of the coordinates (in the basis
   of powers of b) of the determinant of the integral matrix E; 0 if it
   could not be computed */
static int
_nf_det_bound(fmpz_t bound, const fmpz_poly_struct * E, slong n, const _nf_int_struct * I)
{
    slong d = I->d, i, j, k, prec;
    int ok = 0;

    for (prec = 64; prec <= 1024 && !ok; prec *= 2)
    {
        acb_ptr roots = _acb_vec_init(d);
        arb_ptr H = _arb_vec_init(d);
        acb_mat_t V, W;
        arb_t t, u, rk;
        acb_t z;

        arb_init(t);
        arb_init(u);
        arb_init(rk);
        acb_init(z);
        acb_mat_init(V, d, d);
        acb_mat_init(W, d, d);

        arb_fmpz_poly_complex_roots(roots, I->mt, 0, prec);

        /* H_k = prod_i sqrt(sum_j |e_ij(beta_k)|^2) */
        for (k = 0; k < d; k++)
        {
            arb_one(H + k);
            for (i = 0; i < n; i++)
            {
                arb_zero(u);
                for (j = 0; j < n; j++)
                {
                    acb_zero(z);
                    arb_fmpz_poly_evaluate_acb(z, E + i * n + j, roots + k, prec);
                    acb_abs(t, z, prec);
                    arb_addmul(u, t, t, prec);
                }
                arb_sqrtpos(u, u, prec);
                arb_mul(H + k, H + k, u, prec);
            }
        }

        /* V[k][l] = beta_k^l; the coordinates are W (sigma_k(det))_k, W = V^(-1) */
        for (k = 0; k < d; k++)
        {
            acb_one(acb_mat_entry(V, k, 0));
            for (j = 1; j < d; j++)
                acb_mul(acb_mat_entry(V, k, j), acb_mat_entry(V, k, j - 1), roots + k, prec);
        }

        if (acb_mat_inv(W, V, prec))
        {
            arb_t best;
            arb_init(best);
            arb_zero(best);
            for (j = 0; j < d; j++)
            {
                arb_zero(u);
                for (k = 0; k < d; k++)
                {
                    acb_abs(t, acb_mat_entry(W, j, k), prec);
                    arb_addmul(u, t, H + k, prec);
                }
                arb_max(best, best, u, prec);
            }
            if (arb_is_finite(best))
            {
                arf_t ub;
                arf_init(ub);
                arb_get_ubound_arf(ub, best, prec);
                arf_get_fmpz(bound, ub, ARF_RND_CEIL);
                arf_clear(ub);
                ok = 1;
            }
            arb_clear(best);
        }

        _acb_vec_clear(roots, d);
        _arb_vec_clear(H, d);
        acb_mat_clear(V);
        acb_mat_clear(W);
        arb_clear(t);
        arb_clear(u);
        arb_clear(rk);
        acb_clear(z);
    }

    return ok;
}

/* det A = D / (prod s_i), D the determinant of the integral matrix (in b) */
static int
_gr_nf_mat_det_modular(gr_ptr res, const gr_mat_t A, gr_ctx_t ctx)
{
    nf_struct * nf = NF_CTX(ctx);
    slong n = A->r, d, i, j;
    _nf_int_struct I;
    fmpz_poly_struct * E;
    fmpz * s;
    fmpz_t bound, M, S, cj;
    fmpz_poly_t D;
    nmod_poly_t Dp;
    fmpq_poly_t q;
    ulong p;
    slong tries = 0;
    int status = GR_SUCCESS;

    _nf_int_init(&I, nf);
    d = I.d;
    E = flint_malloc(n * n * sizeof(fmpz_poly_struct));
    for (i = 0; i < n * n; i++)
        fmpz_poly_init(E + i);
    s = _fmpz_vec_init(n);
    fmpz_init(bound);
    fmpz_init(M);
    fmpz_init(S);
    fmpz_init(cj);
    fmpz_poly_init(D);
    fmpq_poly_init(q);

    _nf_mat_integral(E, s, A, NULL, &I, ctx);

    if (!_nf_det_bound(bound, E, n, &I))
    {
        status = GR_UNABLE;
        goto cleanup;
    }

    /* primes until M > 2 bound */
    fmpz_mul_2exp(bound, bound, 1);
    fmpz_add_ui(bound, bound, 1);
    fmpz_one(M);
    p = UWORD(1) << (FLINT_BITS - 2);
    while (fmpz_cmp(M, bound) <= 0)
    {
        _nf_modp_struct P;
        p = n_nextprime(p, 1);
        if (++tries > 1000 + 64 * fmpz_bits(bound))
        {
            /* (m not squarefree modulo any prime: not a field) */
            status = GR_UNABLE;
            goto cleanup;
        }
        if (_nf_modp_init(&P, &I, p))
        {
            nmod_poly_init(Dp, p);
            _nf_modp_det(Dp, E, n, &P);
            /* D = CRT(D mod M, Dp mod p), coefficientwise */
            for (j = 0; j < d; j++)
            {
                ulong v = (j < Dp->length) ? Dp->coeffs[j] : 0;
                fmpz_poly_get_coeff_fmpz(cj, D, j);
                fmpz_CRT_ui(cj, cj, M, v, p, 1);
                fmpz_poly_set_coeff_fmpz(D, j, cj);
            }
            fmpz_mul_ui(M, M, p);
            nmod_poly_clear(Dp);
        }
        _nf_modp_clear(&P);
    }

    /* det A = sum D_j (c a)^j / prod s_i */
    fmpz_one(S);
    for (i = 0; i < n; i++)
        fmpz_mul(S, S, s + i);
    fmpq_poly_zero(q);
    fmpz_one(cj);
    for (j = 0; j < d; j++)
    {
        fmpz_t u;
        fmpz_init(u);
        fmpz_poly_get_coeff_fmpz(u, D, j);
        fmpz_mul(u, u, cj);
        fmpq_poly_set_coeff_fmpz(q, j, u);
        fmpz_mul(cj, cj, I.c);
        fmpz_clear(u);
    }
    fmpq_poly_scalar_div_fmpz(q, q, S);
    nf_elem_set_fmpq_poly(res, q, nf);

cleanup:
    for (i = 0; i < n * n; i++)
        fmpz_poly_clear(E + i);
    flint_free(E);
    _fmpz_vec_clear(s, n);
    fmpz_clear(bound);
    fmpz_clear(M);
    fmpz_clear(S);
    fmpz_clear(cj);
    fmpz_poly_clear(D);
    fmpq_poly_clear(q);
    _nf_int_clear(&I);
    return status;
}

/* X (n x m, the coordinates in the basis of powers of a: X[(i m + j) d + l])
   modulo p = the solution of E[:, :n] X = E[:, n:] (row stride n + m);
   0 if the image is singular */
static int
_nf_modp_solve(nn_ptr X, const fmpz_poly_struct * E, slong n, slong m, const _nf_int_struct * I, const _nf_modp_struct * P)
{
    slong i, j, k, l, d = I->d, w = n + m;
    nmod_poly_struct * v;
    nmod_poly_t t, u;
    ulong cp, c = fmpz_get_nmod(I->c, P->mod);
    int ok = 1;

    /* v[(i m + j) nfac + k]: the component k of entry (i, j) */
    v = flint_malloc(FLINT_MAX(n * m * P->nfac, 1) * sizeof(nmod_poly_struct));
    for (i = 0; i < n * m * P->nfac; i++)
        nmod_poly_init_mod(v + i, P->mod);
    nmod_poly_init_mod(t, P->mod);
    nmod_poly_init_mod(u, P->mod);

    for (k = 0; k < P->nfac && ok; k++)
    {
        if (P->fac[k].length == 2)
        {
            nmod_mat_t M, R, Y;
            nmod_mat_init(M, n, n, P->mod.n);
            nmod_mat_init(R, n, m, P->mod.n);
            nmod_mat_init(Y, n, m, P->mod.n);
            for (i = 0; i < n; i++)
                for (j = 0; j < w; j++)
                {
                    _nf_modp_entry(t, E + i * w + j, k, P);
                    if (j < n)
                        nmod_mat_entry(M, i, j) = (t->length == 0) ? 0 : t->coeffs[0];
                    else
                        nmod_mat_entry(R, i, j - n) = (t->length == 0) ? 0 : t->coeffs[0];
                }
            ok = nmod_mat_solve(Y, M, R);
            for (i = 0; i < n && ok; i++)
                for (j = 0; j < m; j++)
                    nmod_poly_set_coeff_ui(v + (i * m + j) * P->nfac + k, 0, nmod_mat_entry(Y, i, j));
            nmod_mat_clear(M);
            nmod_mat_clear(R);
            nmod_mat_clear(Y);
        }
        else
        {
            fq_nmod_ctx_struct * fq = P->fq + k;
            fq_nmod_mat_t M, R, Y;
            fq_nmod_mat_init(M, n, n, fq);
            fq_nmod_mat_init(R, n, m, fq);
            fq_nmod_mat_init(Y, n, m, fq);
            for (i = 0; i < n; i++)
                for (j = 0; j < w; j++)
                    _nf_modp_entry((j < n) ? fq_nmod_mat_entry(M, i, j) : fq_nmod_mat_entry(R, i, j - n), E + i * w + j, k, P);
            ok = fq_nmod_mat_solve(Y, M, R, fq);
            for (i = 0; i < n && ok; i++)
                for (j = 0; j < m; j++)
                    nmod_poly_set(v + (i * m + j) * P->nfac + k, fq_nmod_mat_entry(Y, i, j));
            fq_nmod_mat_clear(M, fq);
            fq_nmod_mat_clear(R, fq);
            fq_nmod_mat_clear(Y, fq);
        }
    }

    /* combined, in the basis of b, then of a (b^l = c^l a^l) */
    for (i = 0; i < n && ok; i++)
        for (j = 0; j < m; j++)
        {
            _nf_modp_combine(u, v + (i * m + j) * P->nfac, P);
            cp = 1;
            for (l = 0; l < d; l++)
            {
                ulong y = (l < u->length) ? u->coeffs[l] : 0;
                X[(i * m + j) * d + l] = nmod_mul(y, cp, P->mod);
                cp = nmod_mul(cp, c, P->mod);
            }
        }

    for (i = 0; i < n * m * P->nfac; i++)
        nmod_poly_clear(v + i);
    flint_free(v);
    nmod_poly_clear(t);
    nmod_poly_clear(u);
    return ok;
}

#define _GR_NF_SOLVE_MAX_PRIMES 4000
#define _GR_NF_SOLVE_SINGULAR_TRIES 3

static int
_gr_nf_mat_nonsingular_solve_modular(gr_mat_t X, const gr_mat_t A, const gr_mat_t B, gr_ctx_t ctx)
{
    nf_struct * nf = NF_CTX(ctx);
    slong n = A->r, m = B->c, d, i, j, l, N, nprimes, singular = 0;
    _nf_int_struct I;
    fmpz_poly_struct * E;
    fmpz * s, * H;
    fmpq * Q;
    nn_ptr Xp;
    fmpz_t M;
    fmpq_poly_t q;
    gr_mat_t Y, AY;
    ulong p;
    int status = GR_UNABLE, have_cand = 0;

    _nf_int_init(&I, nf);
    d = I.d;
    N = n * m * d;
    E = flint_malloc(n * (n + m) * sizeof(fmpz_poly_struct));
    for (i = 0; i < n * (n + m); i++)
        fmpz_poly_init(E + i);
    s = _fmpz_vec_init(n);
    H = _fmpz_vec_init(N);
    Q = _fmpq_vec_init(N);
    Xp = flint_malloc(FLINT_MAX(N, 1) * sizeof(ulong));
    fmpz_init(M);
    fmpz_one(M);
    fmpq_poly_init(q);
    gr_mat_init(Y, n, m, ctx);
    gr_mat_init(AY, n, m, ctx);

    _nf_mat_integral(E, s, A, B, &I, ctx);

    p = UWORD(1) << (FLINT_BITS - 2);
    for (nprimes = 0; nprimes < _GR_NF_SOLVE_MAX_PRIMES; nprimes++)
    {
        _nf_modp_struct P;
        int ok;

        p = n_nextprime(p, 1);
        ok = _nf_modp_init(&P, &I, p);
        if (ok)
            ok = _nf_modp_solve(Xp, E, n, m, &I, &P);
        else
        {
            _nf_modp_clear(&P);
            continue;
        }
        _nf_modp_clear(&P);

        if (!ok)
        {
            /* singular modulo p: unlucky, unless A is singular */
            singular++;
            if (singular == _GR_NF_SOLVE_SINGULAR_TRIES)
            {
                gr_ptr det;
                GR_TMP_INIT(det, ctx);
                status = _gr_nf_mat_det_modular(det, A, ctx);
                if (status == GR_SUCCESS && gr_is_zero(det, ctx) == T_TRUE)
                    status = GR_DOMAIN;
                else
                    status = GR_UNABLE;
                GR_TMP_CLEAR(det, ctx);
                if (status == GR_DOMAIN)
                    goto cleanup;
            }
            continue;
        }

        /* a candidate which predicts this image is checked */
        if (have_cand)
        {
            int agree = 1;
            nmod_t mod;
            nmod_init(&mod, p);
            for (i = 0; i < N && agree; i++)
            {
                ulong den = fmpz_get_nmod(fmpq_denref(Q + i), mod);
                agree = (den != 0) && nmod_mul(fmpz_get_nmod(fmpq_numref(Q + i), mod), nmod_inv(den, mod), mod) == Xp[i];
            }
            if (agree)
            {
                for (i = 0; i < n; i++)
                    for (j = 0; j < m; j++)
                    {
                        fmpq_poly_zero(q);
                        for (l = 0; l < d; l++)
                            fmpq_poly_set_coeff_fmpq(q, l, Q + (i * m + j) * d + l);
                        nf_elem_set_fmpq_poly(gr_mat_entry_ptr(Y, i, j, ctx), q, nf);
                    }
                if (gr_mat_mul(AY, A, Y, ctx) == GR_SUCCESS && gr_mat_equal(AY, B, ctx) == T_TRUE)
                {
                    gr_mat_swap(X, Y, ctx);
                    status = GR_SUCCESS;
                    goto cleanup;
                }
            }
        }

        for (i = 0; i < N; i++)
            fmpz_CRT_ui(H + i, H + i, M, Xp[i], p, 0);
        fmpz_mul_ui(M, M, p);

        have_cand = 1;
        for (i = 0; i < N && have_cand; i++)
            have_cand = fmpq_reconstruct_fmpz(Q + i, H + i, M);
    }

cleanup:
    for (i = 0; i < n * (n + m); i++)
        fmpz_poly_clear(E + i);
    flint_free(E);
    _fmpz_vec_clear(s, n);
    _fmpz_vec_clear(H, N);
    _fmpq_vec_clear(Q, N);
    flint_free(Xp);
    fmpz_clear(M);
    fmpq_poly_clear(q);
    gr_mat_clear(Y, ctx);
    gr_mat_clear(AY, ctx);
    _nf_int_clear(&I);
    return status;
}

static int
_gr_nf_mat_nonsingular_solve(gr_mat_t X, const gr_mat_t A, const gr_mat_t B, gr_ctx_t ctx)
{
    slong n = A->r, d = fmpq_poly_degree(NF_CTX(ctx)->pol);

    if (n != A->c || B->r != n || X->r != n || X->c != B->c)
        return GR_DOMAIN;

    if (d >= 2 && B->c >= 1 && n >= _GR_NF_SOLVE_MODULAR_CUTOFF(d) && X != B)
    {
        int status = _gr_nf_mat_nonsingular_solve_modular(X, A, B, ctx);
        if (status != GR_UNABLE)
            return status;
    }

    /* (measured: fraction-free for fields of large degree, else LU) */
    if (d >= 8)
        return gr_mat_nonsingular_solve_fflu(X, A, B, ctx);
    return gr_mat_nonsingular_solve_lu(X, A, B, ctx);
}

/* the determinant: cofactors (n <= 4), modular for n >= 12, LU where the
   field is small compared to the matrix, else Berkowitz (measured:
   det 40 x 40 over Q(a) of degree 16 1.6 s (LU) -> 80 ms, 20 x 20 of
   degree 4 4.5 ms -> 1.6 ms) */
static int
_gr_nf_mat_det(gr_ptr res, const gr_mat_t A, gr_ctx_t ctx)
{
    slong n = A->r, d = fmpq_poly_degree(NF_CTX(ctx)->pol);

    if (n != A->c)
        return GR_DOMAIN;
    if (n <= 4 || d <= 1)
        return gr_mat_det_cofactor(res, A, ctx);
    if (n >= _GR_NF_DET_MODULAR_CUTOFF(d))
    {
        int status = _gr_nf_mat_det_modular(res, A, ctx);
        if (status == GR_SUCCESS)
            return status;
    }
    if (n >= 7 && n > 2 * d)
        return gr_mat_det_lu(res, A, ctx);
    return gr_mat_det_berkowitz(res, A, ctx);
}

int _nf_methods_initialized = 0;

gr_static_method_table _nf_methods;

/* the largest of the bit sizes of the numerator coefficients and the
   denominator of the representation */
static int
_gr_nf_height_bits(slong * res, const nf_elem_t x, const gr_ctx_t ctx)
{
    fmpq_poly_t t;
    fmpq_poly_init(t);
    nf_elem_get_fmpq_poly(t, x, NF_CTX(ctx));
    *res = FLINT_MAX(FLINT_ABS(_fmpz_vec_max_bits(t->coeffs, t->length)),
                                                (slong) fmpz_bits(t->den));
    fmpq_poly_clear(t);
    return GR_SUCCESS;
}

gr_method_tab_input _nf_methods_input[] =
{
    {GR_METHOD_CTX_WRITE,       (gr_funcptr) _gr_nf_ctx_write},
    {GR_METHOD_CTX_CLEAR,       (gr_funcptr) _gr_nf_ctx_clear},
    {GR_METHOD_CTX_IS_RING,     (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_COMMUTATIVE_RING, (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_INTEGRAL_DOMAIN,  (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_FIELD,            (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_UNIQUE_FACTORIZATION_DOMAIN,
                                (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_ALGEBRAICALLY_CLOSED, (gr_funcptr) gr_generic_ctx_predicate_false},
    {GR_METHOD_CTX_IS_RATIONAL_VECTOR_SPACE, (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_REAL_VECTOR_SPACE, (gr_funcptr) gr_generic_ctx_predicate_false},
    {GR_METHOD_CTX_IS_COMPLEX_VECTOR_SPACE, (gr_funcptr) gr_generic_ctx_predicate_false},
    {GR_METHOD_CTX_IS_FINITE,
                                (gr_funcptr) gr_generic_ctx_predicate_false},
    {GR_METHOD_CTX_IS_FINITE_CHARACTERISTIC,
                                (gr_funcptr) gr_generic_ctx_predicate_false},
    {GR_METHOD_CTX_IS_EXACT,    (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_IS_CANONICAL,
                                (gr_funcptr) gr_generic_ctx_predicate_true},
    {GR_METHOD_CTX_SET_GEN_NAME, (gr_funcptr) _gr_nf_ctx_set_gen_name},
    {GR_METHOD_CTX_SET_GEN_NAMES,(gr_funcptr) _gr_nf_ctx_set_gen_names},
    {GR_METHOD_CTX_NGENS,       (gr_funcptr) gr_generic_ctx_ngens_1},
    {GR_METHOD_CTX_GEN_NAME,    (gr_funcptr) _gr_nf_ctx_gen_name},
    {GR_METHOD_INIT,            (gr_funcptr) _gr_nf_init},
    {GR_METHOD_CLEAR,           (gr_funcptr) _gr_nf_clear},
    {GR_METHOD_SWAP,            (gr_funcptr) _gr_nf_swap},
    {GR_METHOD_SET_SHALLOW,     (gr_funcptr) _gr_nf_set_shallow},
    {GR_METHOD_RANDTEST,        (gr_funcptr) _gr_nf_randtest},
    {GR_METHOD_WRITE,           (gr_funcptr) _gr_nf_write},
    {GR_METHOD_ZERO,            (gr_funcptr) _gr_nf_zero},
    {GR_METHOD_ONE,             (gr_funcptr) _gr_nf_one},
    {GR_METHOD_GEN,             (gr_funcptr) _gr_nf_gen},
    {GR_METHOD_GENS,            (gr_funcptr) gr_generic_gens_single},
    {GR_METHOD_IS_ZERO,         (gr_funcptr) _gr_nf_is_zero},
    {GR_METHOD_IS_ONE,          (gr_funcptr) _gr_nf_is_one},
    {GR_METHOD_IS_NEG_ONE,      (gr_funcptr) _gr_nf_is_neg_one},
    {GR_METHOD_EQUAL,           (gr_funcptr) _gr_nf_equal},
    {GR_METHOD_SET,             (gr_funcptr) _gr_nf_set},
    {GR_METHOD_SET_SI,          (gr_funcptr) _gr_nf_set_si},
    {GR_METHOD_SET_UI,          (gr_funcptr) _gr_nf_set_ui},
    {GR_METHOD_SET_FMPZ,        (gr_funcptr) _gr_nf_set_fmpz},
    {GR_METHOD_SET_OTHER,       (gr_funcptr) _gr_nf_set_other},
    {GR_METHOD_SET_STR,     (gr_funcptr) gr_generic_set_str_balance_additions},

    {GR_METHOD_SET_FEXPR,       (gr_funcptr) _gr_nf_set_fexpr},
    {GR_METHOD_GET_FEXPR,       (gr_funcptr) _gr_nf_get_fexpr},

    {GR_METHOD_NEG,             (gr_funcptr) _gr_nf_neg},

    {GR_METHOD_ADD,             (gr_funcptr) _gr_nf_add},
/*    {GR_METHOD_ADD_UI,          (gr_funcptr) _gr_nf_add_ui}, */
    {GR_METHOD_ADD_SI,          (gr_funcptr) _gr_nf_add_si},
    {GR_METHOD_ADD_FMPZ,        (gr_funcptr) _gr_nf_add_fmpz},
    {GR_METHOD_ADD_FMPQ,        (gr_funcptr) _gr_nf_add_fmpq},

    {GR_METHOD_SUB,             (gr_funcptr) _gr_nf_sub},
/*    {GR_METHOD_SUB_UI,          (gr_funcptr) _gr_nf_sub_ui}, */
    {GR_METHOD_SUB_SI,          (gr_funcptr) _gr_nf_sub_si},
    {GR_METHOD_SUB_FMPZ,        (gr_funcptr) _gr_nf_sub_fmpz},
    {GR_METHOD_SUB_FMPQ,        (gr_funcptr) _gr_nf_sub_fmpq},

    {GR_METHOD_MUL,             (gr_funcptr) _gr_nf_mul},
/*    {GR_METHOD_MUL_UI,          (gr_funcptr) _gr_nf_mul_ui}, */
    {GR_METHOD_MUL_SI,          (gr_funcptr) _gr_nf_mul_si},
    {GR_METHOD_MUL_FMPZ,        (gr_funcptr) _gr_nf_mul_fmpz},
    {GR_METHOD_MUL_FMPQ,        (gr_funcptr) _gr_nf_mul_fmpq},

    {GR_METHOD_MUL_TWO,         (gr_funcptr) _gr_nf_mul_two},
    {GR_METHOD_SQR,             (gr_funcptr) _gr_nf_sqr},

    {GR_METHOD_DIV,             (gr_funcptr) _gr_nf_div},
/*    {GR_METHOD_DIV_UI,          (gr_funcptr) _gr_nf_div_ui}, */
    {GR_METHOD_DIV_SI,          (gr_funcptr) _gr_nf_div_si},
    {GR_METHOD_DIV_FMPZ,        (gr_funcptr) _gr_nf_div_fmpz},
    {GR_METHOD_DIV_FMPQ,        (gr_funcptr) _gr_nf_div_fmpq},

    {GR_METHOD_IS_INVERTIBLE,   (gr_funcptr) _gr_nf_is_invertible},
    {GR_METHOD_INV,             (gr_funcptr) _gr_nf_inv},

    {GR_METHOD_POW_UI,          (gr_funcptr) _gr_nf_pow_ui},

    {GR_METHOD_NUMERATOR,       (gr_funcptr) _gr_nf_numerator},
    {GR_METHOD_DENOMINATOR,     (gr_funcptr) _gr_nf_denominator},
    {GR_METHOD_MAT_DET,         (gr_funcptr) _gr_nf_mat_det},
    {GR_METHOD_MAT_NONSINGULAR_SOLVE, (gr_funcptr) _gr_nf_mat_nonsingular_solve},
    {GR_METHOD_POLY_GCD,        (gr_funcptr) _gr_nf_poly_gcd},
    {GR_METHOD_MPOLY_GCD,       (gr_funcptr) _gr_nf_mpoly_gcd},
    {GR_METHOD_POLY_FACTOR,     (gr_funcptr) _gr_nf_poly_factor},
    {GR_METHOD_MPOLY_FACTOR,    (gr_funcptr) _gr_nf_mpoly_factor},

    {GR_METHOD_HEIGHT_BITS,     (gr_funcptr) _gr_nf_height_bits},
    {0,                         (gr_funcptr) NULL},
};

/* todo: verify irreducibility? */
void
gr_ctx_init_nf(gr_ctx_t ctx, const fmpq_poly_t poly)
{
    ctx->which_ring = GR_CTX_NF;
    ctx->sizeof_elem = sizeof(nf_elem_struct);
    ctx->size_limit = WORD_MAX;

    NF_CTX(ctx) = flint_malloc(sizeof(nf_struct));
    nf_init(NF_CTX(ctx), poly);
    NF_VAR(ctx) = (char *) default_var;

    ctx->methods = _nf_methods;

    if (!_nf_methods_initialized)
    {
        gr_method_tab_init(_nf_methods, _nf_methods_input);
        _nf_methods_initialized = 1;
    }
}

void
gr_ctx_init_nf_fmpz_poly(gr_ctx_t ctx, const fmpz_poly_t poly)
{
    fmpq_poly_t f;
    fmpz one = 1;
    f->coeffs = poly->coeffs;
    f->alloc = poly->alloc;
    f->length = poly->length;
    *f->den = one;

    gr_ctx_init_nf(ctx, f);
}

void
_gr_ctx_init_nf_from_ref(gr_ctx_t ctx, const void * nfctx)
{
    ctx->which_ring = GR_CTX_NF;
    ctx->sizeof_elem = sizeof(nf_elem_struct);
    ctx->size_limit = WORD_MAX;

    NF_CTX(ctx) = (nf_struct *) nfctx;
    NF_VAR(ctx) = (char *) default_var;

    ctx->methods = _nf_methods;

    if (!_nf_methods_initialized)
    {
        gr_method_tab_init(_nf_methods, _nf_methods_input);
        _nf_methods_initialized = 1;
    }
}
