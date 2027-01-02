/*
    Copyright (C) 2020 Daniel Schultz
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Factorization over fields, after nmod_mpoly_factor (Daniel Schultz):
    the leading coefficient comes off as the constant, the content in each
    variable splits the polynomial into primitive factors, a separable
    factorization (Yun's algorithm in each variable, p-th roots in
    characteristic p) gives the multiplicities, compression removes unused
    and redundant variables, and a core factors what is left in two or more
    variables into irreducibles. One variable goes to the univariate
    factorization of the coefficient ring.
*/

#include "longlong.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "mpoly.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mpoly.h"

/* a list of factors with fmpz exponents */
typedef struct
{
    gr_mpoly_vec_struct p[1];
    fmpz_vec_struct e[1];
}
_fac_struct;

typedef _fac_struct _fac_t[1];

static void
_fac_init(_fac_t f, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_vec_init(f->p, 0, ctx);
    fmpz_vec_init(f->e, 0);
}

static void
_fac_clear(_fac_t f, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_vec_clear(f->p, ctx);
    fmpz_vec_clear(f->e);
}

static void
_fac_reset(_fac_t f)
{
    f->p->length = 0;
    fmpz_vec_set_length(f->e, 0);
}

static void
_fac_swap(_fac_t f, _fac_t g)
{
    FLINT_SWAP(_fac_struct, *f, *g);
}

/* appends a (swapped out, so a is left with some other value) ^ e */
static void
_fac_append_swap(_fac_t f, gr_mpoly_t a, const fmpz_t e, gr_mpoly_ctx_t ctx)
{
    slong n = f->p->length;
    gr_mpoly_vec_fit_length(f->p, n + 1, ctx);
    gr_mpoly_swap(f->p->entries + n, a, ctx);
    f->p->length = n + 1;
    fmpz_vec_append(f->e, e);
}

static void
_fac_append_swap_ui(_fac_t f, gr_mpoly_t a, ulong e, gr_mpoly_ctx_t ctx)
{
    fmpz_t t;
    fmpz_init_set_ui(t, e);
    _fac_append_swap(f, a, t, ctx);
    fmpz_clear(t);
}

static int
_is_scalar(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    slong N = mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(ctx));
    return A->length == 0 ||
           (A->length == 1 && mpoly_monomial_is_zero(A->exps, N));
}

static int
_monic(gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    return gr_mpoly_canonical_associate(A, NULL, B, ctx);
}

/* the characteristic p of a finite field (0 otherwise, also when unknown) */
static void
_field_char(fmpz_t p, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);

    if (gr_ctx_is_finite_characteristic(cctx) != T_TRUE ||
        gr_ctx_fq_prime(p, cctx) != GR_SUCCESS)
    {
        fmpz_zero(p);
    }
}

/* the monic gcd of A[0], ..., A[len - 1], the shortest first */
static int
_vec_content(gr_mpoly_t g, const gr_mpoly_struct * A, slong len, gr_mpoly_ctx_t ctx)
{
    slong i, j1, j2;
    int status = GR_SUCCESS;

    if (len <= 1)
        return (len == 1) ? _monic(g, A + 0, ctx) : gr_mpoly_zero(g, ctx);

    j1 = 0;
    j2 = 1;
    for (i = 2; i < len; i++)
    {
        if (A[i].length < A[j1].length)
            j1 = i;
        else if (A[i].length < A[j2].length)
            j2 = i;
    }

    status |= gr_mpoly_gcd(g, A + j1, A + j2, ctx);

    for (i = 0; i < len && status == GR_SUCCESS; i++)
    {
        if (i == j1 || i == j2)
            continue;
        if (_is_scalar(g, ctx))
            break;
        status |= gr_mpoly_gcd(g, g, A + i, ctx);
    }

    return status;
}

/*
    Content factorization: either a nontrivial split a = f g by the content
    of a in some variable left in vars_left (a bitset), returning 1, or the
    proof that a is primitive in all of them, returning 0. u has nvars
    initialized entries, vars room for nvars.
*/
static int
_split(int * split, gr_mpoly_t f, gr_mpoly_t g, const gr_mpoly_t a,
        fmpz_t vars_left, gr_mpoly_univar_struct * u, slong * vars,
        gr_mpoly_ctx_t ctx)
{
    slong i, j, v, nvars = GR_MPOLY_NVARS(ctx), mvars = 0;
    int status = GR_SUCCESS;

    *split = 0;

    for (v = 0; v < nvars; v++)
    {
        if (!fmpz_tstbit(vars_left, v))
            continue;
        status |= gr_mpoly_to_univar(u + v, a, v, ctx);
        vars[mvars++] = v;
    }

    if (status != GR_SUCCESS)
        return status;

    /* by decreasing length */
    for (i = 1; i < mvars; i++)
        for (j = i; j > 0 && u[vars[j]].length > u[vars[j - 1]].length; j--)
            FLINT_SWAP(slong, vars[j], vars[j - 1]);

    for (i = 0; i < mvars; i++)
    {
        v = vars[i];
        fmpz_clrbit(vars_left, v);

        if (u[v].length < 2)
            continue;

        status = _vec_content(g, u[v].coeffs, u[v].length, ctx);
        if (status != GR_SUCCESS)
            return status;

        if (g->length < 2)
            continue;

        status = gr_mpoly_divides(f, a, g, ctx);
        *split = 1;
        return status;
    }

    return GR_SUCCESS;
}

/* c = the leading coefficient of A (over Z, its content with the sign of
   the leading coefficient), and f = the monic (over Z, primitive with
   positive leading coefficients) factors of A primitive in each variable
   (variables with their powers first) */
static int
_factor_content(gr_ptr c, _fac_t f, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong nvars = mctx->nvars, v, t, num;
    gr_mpoly_univar_struct * u;
    gr_mpoly_struct * g;
    fmpz * gvars, * pows;
    slong * vars;
    slong galloc;
    int status = GR_SUCCESS;

    _fac_reset(f);

    if (A->length == 0)
        return gr_zero(c, cctx);

    if (cctx->which_ring == GR_CTX_FMPZ)
    {
        status |= _gr_vec_content(c, A->coeffs, A->length, cctx);
        if (fmpz_sgn((const fmpz *) A->coeffs) < 0)
            status |= gr_neg(c, c, cctx);
    }
    else
    {
        status |= gr_set(c, A->coeffs, cctx);
    }

    if (_is_scalar(A, ctx))
        return status;

    vars = FLINT_ARRAY_ALLOC(nvars, slong);
    u = FLINT_ARRAY_ALLOC(nvars, gr_mpoly_univar_struct);
    for (v = 0; v < nvars; v++)
        gr_mpoly_univar_init(u + v, ctx);
    pows = _fmpz_vec_init(nvars);

    /* a stack of factors still to split, each with its bitset of the
       variables not yet checked */
    galloc = nvars + 3;
    g = FLINT_ARRAY_ALLOC(galloc, gr_mpoly_struct);
    gvars = _fmpz_vec_init(galloc);
    for (t = 0; t < galloc; t++)
        gr_mpoly_init(g + t, ctx);

    if (cctx->which_ring == GR_CTX_FMPZ)
    {
        /* the primitive part */
        gr_mpoly_fit_length_reset_bits(g + 0, A->length, A->bits, ctx);
        status |= _gr_vec_divexact_scalar(g[0].coeffs, A->coeffs, A->length, c, cctx);
        mpoly_copy_monomials(g[0].exps, A->exps, A->length,
                                mpoly_words_per_exp(A->bits, mctx));
        _gr_mpoly_set_length(g + 0, A->length, ctx);
    }
    else
    {
        status |= _monic(g + 0, A, ctx);
    }

    /* the monomial divisor */
    mpoly_remove_var_powers(pows, g[0].exps, g[0].bits, g[0].length, mctx);
    for (v = 0; v < nvars && status == GR_SUCCESS; v++)
    {
        gr_mpoly_t x;
        if (fmpz_is_zero(pows + v))
            continue;
        gr_mpoly_init(x, ctx);
        status |= gr_mpoly_gen(x, v, ctx);
        _fac_append_swap(f, x, pows + v, ctx);
        gr_mpoly_clear(x, ctx);
    }

    if (status != GR_SUCCESS || g[0].length == 1)
        goto cleanup;

    fmpz_one(gvars + 0);
    fmpz_mul_2exp(gvars + 0, gvars + 0, nvars);
    fmpz_sub_ui(gvars + 0, gvars + 0, 1);
    num = 1;

    while (num > 0 && status == GR_SUCCESS)
    {
        int split;
        t = num - 1;

        if (t + 3 > galloc)
        {
            slong i, nalloc = FLINT_MAX(t + 3, 2 * galloc);
            g = flint_realloc(g, nalloc * sizeof(gr_mpoly_struct));
            gvars = flint_realloc(gvars, nalloc * sizeof(fmpz));
            for (i = galloc; i < nalloc; i++)
            {
                gr_mpoly_init(g + i, ctx);
                fmpz_init(gvars + i);
            }
            galloc = nalloc;
        }

        status |= _split(&split, g + t + 2, g + t + 1, g + t, gvars + t, u, vars, ctx);
        if (status != GR_SUCCESS)
            break;

        if (!split)
        {
            _fac_append_swap_ui(f, g + t, 1, ctx);
            num = t;
        }
        else
        {
            gr_mpoly_swap(g + t, g + t + 2, ctx);
            fmpz_set(gvars + t + 1, gvars + t);
            num = t + 2;
        }
    }

cleanup:
    for (t = 0; t < galloc; t++)
        gr_mpoly_clear(g + t, ctx);
    flint_free(g);
    _fmpz_vec_clear(gvars, galloc);
    _fmpz_vec_clear(pows, nvars);
    for (v = 0; v < nvars; v++)
        gr_mpoly_univar_clear(u + v, ctx);
    flint_free(u);
    flint_free(vars);

    return status;
}

/*
    Separable factorization of a monic A, primitive in each variable.

    a has zero derivative in the variables done (vars_left[v] = 0), and
    gcd(a, a') = 1 in the variable just taken. With sep, a is split further
    so that each factor f has, in each variable left, derivative zero or
    gcd(f, f') = 1.
*/
static int
_append_factor_sep(_fac_t f, gr_mpoly_t a, ulong k, const int * vars_left,
        int sep, gr_mpoly_t t, gr_mpoly_ctx_t ctx)
{
    slong v, i, org = f->p->length;
    int status = GR_SUCCESS;

    if (_is_scalar(a, ctx))
        return GR_SUCCESS;

    _fac_append_swap_ui(f, a, k, ctx);

    if (!sep)
        return GR_SUCCESS;

    for (v = 0; v < GR_MPOLY_NVARS(ctx); v++)
    {
        if (!vars_left[v])
            continue;

        i = org;
        while (i < f->p->length)
        {
            gr_mpoly_t h;

            status |= gr_mpoly_derivative(t, f->p->entries + i, v, ctx);
            if (status != GR_SUCCESS)
                return status;

            if (t->length == 0)
            {
                i++;
                continue;
            }

            gr_mpoly_init(h, ctx);
            status |= gr_mpoly_gcd_cofactors(h, f->p->entries + i, t,
                                                  f->p->entries + i, t, ctx);
            if (status != GR_SUCCESS)
            {
                gr_mpoly_clear(h, ctx);
                return status;
            }

            if (_is_scalar(h, ctx))
                i++;
            else
                _fac_append_swap_ui(f, h, k, ctx);

            gr_mpoly_clear(h, ctx);
        }
    }

    return status;
}

/* a = b c with b and c pairwise prime and monic: a pairwise prime
   factorization, by the gcds of their factors */
static int
_fac_mul_pairwise_prime(_fac_t a, const _fac_t b, const _fac_t c, gr_mpoly_ctx_t ctx)
{
    slong i, j, bn = b->p->length, cn = c->p->length;
    gr_mpoly_struct * g;
    gr_mpoly_t T;
    fmpz_t t;
    _fac_t r;
    int status = GR_SUCCESS;

    _fac_init(r, ctx);
    gr_mpoly_init(T, ctx);
    fmpz_init(t);

    g = FLINT_ARRAY_ALLOC(bn * cn + 1, gr_mpoly_struct);
    for (i = 0; i < bn * cn; i++)
        gr_mpoly_init(g + i, ctx);

    for (i = 0; i < bn && status == GR_SUCCESS; i++)
    for (j = 0; j < cn && status == GR_SUCCESS; j++)
    {
        status |= gr_mpoly_gcd(g + i * cn + j, b->p->entries + i, c->p->entries + j, ctx);
        if (status == GR_SUCCESS && !_is_scalar(g + i * cn + j, ctx))
        {
            fmpz_add(t, b->e->entries + i, c->e->entries + j);
            status |= gr_mpoly_set(T, g + i * cn + j, ctx);
            _fac_append_swap(r, T, t, ctx);
        }
    }

    for (i = 0; i < bn && status == GR_SUCCESS; i++)
    {
        status |= gr_mpoly_set(T, b->p->entries + i, ctx);
        for (j = 0; j < cn && status == GR_SUCCESS; j++)
            if (!_is_scalar(g + i * cn + j, ctx))
                status |= gr_mpoly_divides(T, T, g + i * cn + j, ctx);
        if (status == GR_SUCCESS && !_is_scalar(T, ctx))
            _fac_append_swap(r, T, b->e->entries + i, ctx);
    }

    for (j = 0; j < cn && status == GR_SUCCESS; j++)
    {
        status |= gr_mpoly_set(T, c->p->entries + j, ctx);
        for (i = 0; i < bn && status == GR_SUCCESS; i++)
            if (!_is_scalar(g + i * cn + j, ctx))
                status |= gr_mpoly_divides(T, T, g + i * cn + j, ctx);
        if (status == GR_SUCCESS && !_is_scalar(T, ctx))
            _fac_append_swap(r, T, c->e->entries + j, ctx);
    }

    if (status == GR_SUCCESS)
        _fac_swap(a, r);

    for (i = 0; i < bn * cn; i++)
        gr_mpoly_clear(g + i, ctx);
    flint_free(g);
    fmpz_clear(t);
    gr_mpoly_clear(T, ctx);
    _fac_clear(r, ctx);

    return status;
}

/* the p^k-th root of the coefficients of A, in place */
static int
_coeffs_pk_root(gr_mpoly_t A, ulong k, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, d, sz = cctx->sizeof_elem;
    ulong j;
    int status = GR_SUCCESS;

    /* the p-th root is the identity over prime fields */
    if (gr_ctx_fq_degree(&d, cctx) == GR_SUCCESS && d == 1)
        return GR_SUCCESS;

    for (i = 0; i < A->length; i++)
        for (j = 0; j < k; j++)
            status |= gr_fq_pth_root(GR_ENTRY(A->coeffs, i, sz),
                                     GR_ENTRY(A->coeffs, i, sz), cctx);

    return status;
}

static int
_factor_separable_rec(_fac_t f, const gr_mpoly_t A, int sep, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong nvars = mctx->nvars, v, var, j;
    ulong k;
    int * vars_left;
    fmpz * shift, * stride;
    fmpz_t p, g, gr, pk;
    gr_mpoly_t C, U, V, W, G;
    _fac_t Tf;
    int status = GR_SUCCESS;

    gr_mpoly_init(C, ctx);
    gr_mpoly_init(U, ctx);
    gr_mpoly_init(V, ctx);
    gr_mpoly_init(W, ctx);
    gr_mpoly_init(G, ctx);
    fmpz_init(p);
    fmpz_init(g);
    fmpz_init(gr);
    fmpz_init(pk);
    _fac_init(Tf, ctx);
    shift = _fmpz_vec_init(nvars);
    stride = _fmpz_vec_init(nvars);
    vars_left = FLINT_ARRAY_ALLOC(nvars, int);
    for (v = 0; v < nvars; v++)
        vars_left[v] = 1;

    _field_char(p, ctx);
    _fac_reset(f);
    status |= gr_mpoly_set(C, A, ctx);

    /* In characteristic 0, A primitive in each variable, the squarefree
       factorization in one variable is complete, and squarefree factors
       are prime to their derivatives (as in fmpz_mpoly_factor_squarefree):
       the first variable with a nonzero derivative, and no separability
       checks */
    if (fmpz_is_zero(p))
        sep = 0;

    for (j = 0; j < nvars && status == GR_SUCCESS; j++)
    {
        /* the next variable with the shortest derivative (in
           characteristic 0, the first one with a nonzero derivative) */
        var = -1;
        for (v = 0; v < nvars && status == GR_SUCCESS; v++)
        {
            if (!vars_left[v])
                continue;

            status |= gr_mpoly_derivative(U, C, v, ctx);

            if (var < 0 || U->length < G->length)
            {
                var = v;
                gr_mpoly_swap(G, U, ctx);
            }

            if (fmpz_is_zero(p) && G->length > 0)
                break;
        }

        if (status != GR_SUCCESS)
            break;

        vars_left[var] = 0;

        status |= gr_mpoly_gcd_cofactors(C, W, V, C, G, ctx);

        /* Yun's algorithm, the multiplicity k below p */
        for (k = 1; status == GR_SUCCESS &&
                    (fmpz_is_zero(p) || fmpz_cmp_ui(p, k + 1) > 0); k++)
        {
            status |= gr_mpoly_derivative(G, W, var, ctx);
            status |= gr_mpoly_sub(U, V, G, ctx);
            if (status != GR_SUCCESS || U->length == 0)
                break;

            status |= gr_mpoly_gcd_cofactors(G, W, V, W, U, ctx);
            status |= _append_factor_sep(f, G, k, vars_left, sep, U, ctx);

            if (status == GR_SUCCESS && !_is_scalar(W, ctx))
            {
                status |= gr_mpoly_divides(U, C, W, ctx);
                gr_mpoly_swap(C, U, ctx);
            }
        }

        if (status == GR_SUCCESS)
            status |= _append_factor_sep(f, W, k, vars_left, sep, U, ctx);

        /* nothing left to split */
        if (_is_scalar(C, ctx))
            break;
    }

    if (status != GR_SUCCESS || _is_scalar(C, ctx))
        goto cleanup;

    /* in characteristic p, C = D^(p^k): the p^k-th root of the exponents
       and of the coefficients */
    if (fmpz_is_zero(p))
    {
        status = GR_UNABLE;
        goto cleanup;
    }

    gr_mpoly_deflation(shift, stride, C, ctx);
    fmpz_zero(g);
    for (var = 0; var < nvars; var++)
    {
        fmpz_gcd(g, g, stride + var);
        fmpz_gcd(g, g, shift + var);
    }

    k = fmpz_remove(gr, g, p);
    if (k == 0)
    {
        status = GR_UNABLE;
        goto cleanup;
    }
    fmpz_pow_ui(pk, p, k);

    for (var = 0; var < nvars; var++)
    {
        fmpz_set(stride + var, pk);
        fmpz_zero(shift + var);
    }

    status |= gr_mpoly_deflate(C, C, shift, stride, ctx);
    status |= _coeffs_pk_root(C, k, ctx);
    status |= _factor_separable_rec(Tf, C, sep, ctx);

    if (status == GR_SUCCESS)
    {
        /* f *= Tf^pk */
        for (j = 0; j < Tf->e->length; j++)
            fmpz_mul(Tf->e->entries + j, Tf->e->entries + j, pk);
        status |= _fac_mul_pairwise_prime(f, f, Tf, ctx);
    }

cleanup:
    gr_mpoly_clear(C, ctx);
    gr_mpoly_clear(U, ctx);
    gr_mpoly_clear(V, ctx);
    gr_mpoly_clear(W, ctx);
    gr_mpoly_clear(G, ctx);
    fmpz_clear(p);
    fmpz_clear(g);
    fmpz_clear(gr);
    fmpz_clear(pk);
    _fac_clear(Tf, ctx);
    _fmpz_vec_clear(shift, nvars);
    _fmpz_vec_clear(stride, nvars);
    flint_free(vars_left);

    return status;
}

/*
    c and f such that A = c prod f_i^e_i, the f_i monic and squarefree;
    with sep, each f_i also primitive in each variable, with derivative
    zero or gcd(f_i, f_i') = 1 in each variable, and nonzero derivative in
    some variable
*/
static int
_factor_separable(gr_ptr c, _fac_t f, const gr_mpoly_t A, int sep, gr_mpoly_ctx_t ctx)
{
    slong i, j;
    _fac_t g, t;
    fmpz_t e;
    int status;

    status = _factor_content(c, f, A, ctx);
    if (status != GR_SUCCESS)
        return status;

    _fac_init(g, ctx);
    _fac_init(t, ctx);
    fmpz_init(e);

    for (j = 0; j < f->p->length && status == GR_SUCCESS; j++)
    {
        status |= _factor_separable_rec(t, f->p->entries + j, sep, ctx);

        for (i = 0; i < t->p->length && status == GR_SUCCESS; i++)
        {
            fmpz_mul(e, t->e->entries + i, f->e->entries + j);
            _fac_append_swap(g, t->p->entries + i, e, ctx);
        }
    }

    if (status == GR_SUCCESS)
        _fac_swap(f, g);

    fmpz_clear(e);
    _fac_clear(g, ctx);
    _fac_clear(t, ctx);

    return status;
}

/* exponents of at most one word */
static int
_repack_sp(gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    flint_bitcnt_t bits = mpoly_fix_bits(FLINT_BITS, mctx);
    ulong * exps;
    slong N;

    if (A->bits <= FLINT_BITS)
        return GR_SUCCESS;

    N = mpoly_words_per_exp(bits, mctx);
    exps = flint_malloc(N * FLINT_MAX(A->length, 1) * sizeof(ulong));
    if (!mpoly_repack_monomials(exps, bits, A->exps, A->bits, A->length, mctx))
    {
        flint_free(exps);
        return GR_UNABLE;
    }

    flint_free(A->exps);
    A->exps = exps;
    A->exps_alloc = N * FLINT_MAX(A->length, 1);
    A->bits = bits;
    return GR_SUCCESS;
}

/* L in Lctx (lex, M->mvars variables) = A compressed by M, monic */
static int
_compression_do(gr_mpoly_t L, gr_mpoly_ctx_t Lctx, const gr_mpoly_t A,
                                        const mpoly_compression_t M)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(Lctx);
    slong i, max_deg, mvars = M->mvars, nvars = M->nvars, LN;
    slong sz = cctx->sizeof_elem;
    flint_bitcnt_t Lbits;
    int status = GR_SUCCESS;

    max_deg = M->degs[0];
    for (i = 1; i < mvars; i++)
        max_deg = FLINT_MAX(max_deg, M->degs[i]);
    Lbits = mpoly_fix_bits(1 + FLINT_BIT_COUNT(max_deg), GR_MPOLY_MCTX(Lctx));

    gr_mpoly_fit_length_reset_bits(L, A->length, Lbits, Lctx);
    LN = mpoly_words_per_exp_sp(Lbits, GR_MPOLY_MCTX(Lctx));

    for (i = 0; i < A->length; i++)
    {
        status |= gr_set(GR_ENTRY(L->coeffs, i, sz), GR_ENTRY(A->coeffs, i, sz), cctx);
        mpoly_set_monomial_ui(L->exps + LN * i, (ulong *) M->exps + nvars * i,
                                                    Lbits, GR_MPOLY_MCTX(Lctx));
    }
    _gr_mpoly_set_length(L, A->length, Lctx);

    gr_mpoly_sort_terms(L, Lctx);
    status |= _monic(L, L, Lctx);
    return status;
}

/* A in Actx with Abits = L uncompressed by M, monic */
static int
_compression_undo(gr_mpoly_t A, flint_bitcnt_t Abits, gr_mpoly_ctx_t Actx,
             const gr_mpoly_t L, gr_mpoly_ctx_t Lctx, mpoly_compression_t M)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(Actx);
    slong i, k, l, nvars = GR_MPOLY_NVARS(Actx), mvars = GR_MPOLY_NVARS(Lctx);
    slong NA = mpoly_words_per_exp(Abits, GR_MPOLY_MCTX(Actx));
    slong NL = mpoly_words_per_exp(L->bits, GR_MPOLY_MCTX(Lctx));
    slong sz = cctx->sizeof_elem;
    slong * mins, * texps;
    int status = GR_SUCCESS;

    texps = FLINT_ARRAY_ALLOC(2 * nvars, slong);
    mins = texps + nvars;
    for (k = 0; k < nvars; k++)
        mins[k] = WORD_MAX;

    _slong_array_fit_length(&M->exps, &M->exps_alloc, L->length * nvars);
    gr_mpoly_fit_length_reset_bits(A, L->length, Abits, Actx);

    for (i = 0; i < L->length; i++)
    {
        status |= gr_set(GR_ENTRY(A->coeffs, i, sz), GR_ENTRY(L->coeffs, i, sz), cctx);
        mpoly_get_monomial_ui((ulong *) texps, L->exps + NL * i, L->bits, GR_MPOLY_MCTX(Lctx));
        for (k = 0; k < nvars; k++)
        {
            slong tot = M->deltas[k];
            for (l = 0; l < mvars; l++)
                tot += M->umat[k * nvars + l] * texps[l];
            M->exps[i * nvars + k] = tot;
            mins[k] = FLINT_MIN(mins[k], tot);
        }
    }

    for (i = 0; i < L->length; i++)
    {
        for (k = 0; k < nvars; k++)
            M->exps[i * nvars + k] -= mins[k];
        mpoly_set_monomial_ui(A->exps + NA * i, (ulong *) M->exps + i * nvars,
                                                    Abits, GR_MPOLY_MCTX(Actx));
    }
    _gr_mpoly_set_length(A, L->length, Actx);

    flint_free(texps);

    gr_mpoly_sort_terms(A, Actx);
    status |= _monic(A, A, Actx);
    return status;
}

/* the irreducible factors of a separable A in one variable, by the
   univariate factorization of the coefficient ring */
static int
_factor_univar(gr_mpoly_vec_t Af, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, j, n, sz = cctx->sizeof_elem, N = mpoly_words_per_exp(A->bits, mctx);
    gr_poly_t F, c;
    gr_poly_vec_t fac;
    fmpz_vec_t exp;
    ulong e;
    int status = GR_SUCCESS;

    gr_poly_init(F, cctx);
    gr_poly_init(c, cctx);
    gr_poly_vec_init(fac, 0, cctx);
    fmpz_vec_init(exp, 0);

    /* the degree of a term is its only exponent */
    for (i = 0; i < A->length; i++)
    {
        mpoly_get_monomial_ui(&e, A->exps + N * i, A->bits, mctx);
        status |= gr_poly_set_coeff_scalar(F, e, GR_ENTRY(A->coeffs, i, sz), cctx);
    }

    if (status == GR_SUCCESS)
        status |= GR_FACTOR_OP(cctx, POLY_FACTOR)(c, (gr_vec_struct *) fac,
                                                    exp, F, 0, cctx);

    if (status == GR_SUCCESS)
    {
        gr_mpoly_vec_set_length(Af, 0, ctx);
        for (i = 0; i < fac->length && status == GR_SUCCESS; i++)
        {
            gr_poly_struct * f = fac->entries + i;
            gr_mpoly_struct * a;

            if (!fmpz_is_one(exp->entries + i))
            {
                status = GR_UNABLE;
                break;
            }

            gr_mpoly_vec_fit_length(Af, Af->length + 1, ctx);
            a = Af->entries + Af->length;
            Af->length++;

            for (n = 0, j = 0; j < f->length; j++)
                n += (gr_is_zero(GR_ENTRY(f->coeffs, j, sz), cctx) != T_TRUE);

            gr_mpoly_fit_length_reset_bits(a, n, A->bits, ctx);
            for (n = 0, j = f->length - 1; j >= 0; j--)
            {
                if (gr_is_zero(GR_ENTRY(f->coeffs, j, sz), cctx) == T_TRUE)
                    continue;
                e = j;
                status |= gr_set(GR_ENTRY(a->coeffs, n, sz), GR_ENTRY(f->coeffs, j, sz), cctx);
                mpoly_set_monomial_ui(a->exps + N * n, &e, A->bits, mctx);
                n++;
            }
            _gr_mpoly_set_length(a, n, ctx);
            status |= _monic(a, a, ctx);
        }
    }

    gr_poly_clear(F, cctx);
    gr_poly_clear(c, cctx);
    gr_poly_vec_clear(fac, cctx);
    fmpz_vec_clear(exp);

    return status;
}

/* A monic, separable, every variable used: the irreducible factors */
static int
_factor_irred_compressed(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx,
                                gr_mpoly_factor_core_func core, void * data)
{
    int status;

    if (A->length < 2)
    {
        gr_mpoly_vec_set_length(Af, 1, ctx);
        gr_mpoly_swap(Af->entries + 0, A, ctx);
        return GR_SUCCESS;
    }

    status = _repack_sp(A, ctx);
    if (status != GR_SUCCESS)
        return status;

    if (GR_MPOLY_NVARS(ctx) < 2)
        return _factor_univar(Af, A, ctx);

    return core(Af, A, ctx, data);
}

/* f monic and squarefree: each factor made primitive in each variable, and
   with derivative zero or coprime to it in each variable; g is scratch */
static int
_refine_sep(gr_mpoly_vec_t f, gr_mpoly_vec_t g, gr_mpoly_ctx_t ctx)
{
    slong v, i, nvars = GR_MPOLY_NVARS(ctx);
    gr_mpoly_univar_t u;
    gr_mpoly_t t, h;
    int status = GR_SUCCESS;

    gr_mpoly_univar_init(u, ctx);
    gr_mpoly_init(t, ctx);
    gr_mpoly_init(h, ctx);

    for (v = 0; v < nvars && status == GR_SUCCESS; v++)
    {
        g->length = 0;
        for (i = 0; i < f->length && status == GR_SUCCESS; i++)
        {
            gr_mpoly_struct * gl;

            status |= gr_mpoly_to_univar(u, f->entries + i, v, ctx);
            gr_mpoly_vec_fit_length(g, g->length + 2, ctx);
            gl = g->entries + g->length;
            status |= _vec_content(gl, u->coeffs, u->length, ctx);
            if (status != GR_SUCCESS)
                break;

            if (_is_scalar(gl, ctx))
            {
                gr_mpoly_swap(gl, f->entries + i, ctx);
                g->length++;
            }
            else
            {
                status |= gr_mpoly_divides(gl + 1, f->entries + i, gl, ctx);
                g->length += _is_scalar(gl + 1, ctx) ? 1 : 2;
            }
        }

        FLINT_SWAP(gr_mpoly_vec_struct, *f, *g);
    }

    for (v = 0; v < nvars && status == GR_SUCCESS; v++)
    {
        i = 0;
        while (i < f->length && status == GR_SUCCESS)
        {
            status |= gr_mpoly_derivative(t, f->entries + i, v, ctx);
            if (status != GR_SUCCESS)
                break;
            if (t->length == 0)
            {
                i++;
                continue;
            }

            status |= gr_mpoly_gcd_cofactors(h, f->entries + i, t, f->entries + i, t, ctx);
            if (status != GR_SUCCESS)
                break;

            if (_is_scalar(h, ctx))
            {
                i++;
            }
            else
            {
                gr_mpoly_vec_fit_length(f, f->length + 1, ctx);
                gr_mpoly_swap(f->entries + f->length, h, ctx);
                f->length++;
            }
        }
    }

    gr_mpoly_univar_clear(u, ctx);
    gr_mpoly_clear(t, ctx);
    gr_mpoly_clear(h, ctx);

    return status;
}

/* whether every coefficient of A is proven nonzero, so that the stored
   support is that of the polynomial: the irreducibility by the Newton
   polytope (an indecomposable polytope) rests on it, and in a ring whose
   zero test can be undecided (tca) a stored coefficient may be zero */
static int
_support_proven(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, sz = cctx->sizeof_elem;

    for (i = 0; i < A->length; i++)
        if (gr_is_zero(GR_ENTRY(A->coeffs, i, sz), cctx) != T_FALSE)
            return 0;
    return 1;
}

/* A monic and separable: the irreducible factors, through compression */
static int
_factor_irred(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx,
                                gr_mpoly_factor_core_func core, void * data)
{
    slong i, j;
    flint_bitcnt_t Abits;
    mpoly_compression_t M;
    int status;

    if (A->length < 2)
    {
        gr_mpoly_vec_set_length(Af, 1, ctx);
        gr_mpoly_swap(Af->entries + 0, A, ctx);
        return GR_SUCCESS;
    }

    status = _repack_sp(A, ctx);
    if (status != GR_SUCCESS)
        return status;

    Abits = A->bits;

    mpoly_compression_init(M);
    mpoly_compression_set(M, A->exps, A->bits, A->length, GR_MPOLY_MCTX(ctx));

    if (M->is_irred && _support_proven(A, ctx))
    {
        gr_mpoly_vec_set_length(Af, 1, ctx);
        gr_mpoly_swap(Af->entries + 0, A, ctx);
    }
    else if (M->is_trivial)
    {
        status = _factor_irred_compressed(Af, A, ctx, core, data);
    }
    else
    {
        gr_mpoly_ctx_t Lctx;
        gr_mpoly_vec_t Lf, Lft, Lfs;

        gr_mpoly_ctx_init(Lctx, GR_MPOLY_CCTX(ctx), M->mvars, ORD_LEX);
        gr_mpoly_vec_init(Lf, 0, Lctx);
        gr_mpoly_vec_init(Lft, 1, Lctx);
        gr_mpoly_vec_init(Lfs, 0, Lctx);

        status |= _compression_do(Lft->entries + 0, Lctx, A, M);
        status |= _refine_sep(Lft, Lf, Lctx);

        if (status != GR_SUCCESS)
        {
        }
        else if (Lft->length == 1)
        {
            status = _factor_irred_compressed(Lf, Lft->entries + 0, Lctx, core, data);
        }
        else
        {
            Lf->length = 0;
            for (i = 0; i < Lft->length && status == GR_SUCCESS; i++)
            {
                status = _factor_irred(Lfs, Lft->entries + i, Lctx, core, data);
                gr_mpoly_vec_fit_length(Lf, Lf->length + Lfs->length, Lctx);
                for (j = 0; j < Lfs->length && status == GR_SUCCESS; j++)
                {
                    gr_mpoly_swap(Lf->entries + Lf->length, Lfs->entries + j, Lctx);
                    Lf->length++;
                }
            }
        }

        if (status == GR_SUCCESS)
        {
            gr_mpoly_vec_set_length(Af, Lf->length, ctx);
            for (i = 0; i < Lf->length; i++)
                status |= _compression_undo(Af->entries + i, Abits, ctx,
                                                  Lf->entries + i, Lctx, M);
        }

        gr_mpoly_vec_clear(Lf, Lctx);
        gr_mpoly_vec_clear(Lft, Lctx);
        gr_mpoly_vec_clear(Lfs, Lctx);
        gr_mpoly_ctx_clear(Lctx);
    }

    mpoly_compression_clear(M);

    return status;
}

/* each factor of f separable: replaced by its irreducible factors */
static int
_fac_irred(_fac_t f, gr_mpoly_ctx_t ctx, gr_mpoly_factor_core_func core, void * data)
{
    slong i, j;
    gr_mpoly_vec_t t;
    _fac_t g;
    int status = GR_SUCCESS;

    gr_mpoly_vec_init(t, 0, ctx);
    _fac_init(g, ctx);

    for (j = 0; j < f->p->length && status == GR_SUCCESS; j++)
    {
        status = _factor_irred(t, f->p->entries + j, ctx, core, data);
        for (i = 0; i < t->length && status == GR_SUCCESS; i++)
            _fac_append_swap(g, t->entries + i, f->e->entries + j, ctx);
    }

    if (status == GR_SUCCESS)
        _fac_swap(f, g);

    gr_mpoly_vec_clear(t, ctx);
    _fac_clear(g, ctx);

    return status;
}

/* appends to g the irreducible factors of f (compressed, without content),
   to the power e */
static int
_compressed_content_to_irred(_fac_t g, gr_mpoly_t f, const fmpz_t e,
        gr_mpoly_ctx_t ctx, gr_mpoly_factor_core_func core, void * data)
{
    slong j, k;
    _fac_t h;
    gr_mpoly_vec_t v;
    fmpz_t t;
    int status;

    _fac_init(h, ctx);
    gr_mpoly_vec_init(v, 0, ctx);
    fmpz_init(t);

    status = _factor_separable_rec(h, f, 1, ctx);

    for (j = 0; j < h->p->length && status == GR_SUCCESS; j++)
    {
        status = (h->p->length > 1)
                    ? _factor_irred(v, h->p->entries + j, ctx, core, data)
                    : _factor_irred_compressed(v, h->p->entries + j, ctx, core, data);

        for (k = 0; k < v->length && status == GR_SUCCESS; k++)
        {
            fmpz_mul(t, h->e->entries + j, e);
            _fac_append_swap(g, v->entries + k, t, ctx);
        }
    }

    fmpz_clear(t);
    _fac_clear(h, ctx);
    gr_mpoly_vec_clear(v, ctx);

    return status;
}

static int
_factor_reduce(gr_ptr c, _fac_t res, const gr_mpoly_t A, gr_mpoly_ctx_t ctx,
                                gr_mpoly_factor_core_func core, void * data)
{
    slong i, j;
    flint_bitcnt_t bits;
    _fac_t f, g;
    mpoly_compression_t M;
    int status;

    _fac_init(f, ctx);
    _fac_init(g, ctx);
    mpoly_compression_init(M);

    status = _factor_content(c, f, A, ctx);

    for (i = 0; i < f->p->length && status == GR_SUCCESS; i++)
    {
        gr_mpoly_struct * fi = f->p->entries + i;

        if (fi->length < 2)
        {
            _fac_append_swap(g, fi, f->e->entries + i, ctx);
            continue;
        }

        status = _repack_sp(fi, ctx);
        if (status != GR_SUCCESS)
            break;

        bits = fi->bits;
        mpoly_compression_set(M, fi->exps, bits, fi->length, GR_MPOLY_MCTX(ctx));

        if (M->is_irred && _support_proven(fi, ctx))
        {
            _fac_append_swap(g, fi, f->e->entries + i, ctx);
        }
        else if (M->is_trivial)
        {
            status = _compressed_content_to_irred(g, fi, f->e->entries + i, ctx, core, data);
        }
        else
        {
            gr_mpoly_ctx_t Lctx;
            gr_mpoly_t L, T;
            _fac_t h;
            gr_ptr hc;

            /* compression may have spoiled the content factorization */
            gr_mpoly_ctx_init(Lctx, GR_MPOLY_CCTX(ctx), M->mvars, ORD_LEX);
            gr_mpoly_init(L, Lctx);
            gr_mpoly_init(T, ctx);
            _fac_init(h, Lctx);
            hc = gr_heap_init(GR_MPOLY_CCTX(ctx));

            status |= _compression_do(L, Lctx, fi, M);

            if (status != GR_SUCCESS)
            {
            }
            else if (M->is_perm)
            {
                status = _compressed_content_to_irred(h, L, f->e->entries + i, Lctx, core, data);
                fmpz_one(f->e->entries + i);
            }
            else
            {
                status = _factor_separable(hc, h, L, 1, Lctx);
                if (status == GR_SUCCESS)
                    status = _fac_irred(h, Lctx, core, data);
            }

            for (j = 0; j < h->p->length && status == GR_SUCCESS; j++)
            {
                fmpz_t e;
                fmpz_init(e);
                fmpz_mul(e, f->e->entries + i, h->e->entries + j);
                status |= _compression_undo(T, bits, ctx, h->p->entries + j, Lctx, M);
                _fac_append_swap(g, T, e, ctx);
                fmpz_clear(e);
            }

            gr_heap_clear(hc, GR_MPOLY_CCTX(ctx));
            _fac_clear(h, Lctx);
            gr_mpoly_clear(L, Lctx);
            gr_mpoly_clear(T, ctx);
            gr_mpoly_ctx_clear(Lctx);
        }
    }

    if (status == GR_SUCCESS)
        _fac_swap(res, g);

    mpoly_compression_clear(M);
    _fac_clear(f, ctx);
    _fac_clear(g, ctx);

    return status;
}

/* the outputs from a list of factors */
static void
_fac_get(gr_mpoly_vec_t fac, fmpz_vec_t exp, _fac_t f, gr_mpoly_ctx_t ctx)
{
    slong i, n = f->p->length;

    gr_mpoly_vec_set_length(fac, n, ctx);
    fmpz_vec_set_length(exp, n);
    for (i = 0; i < n; i++)
    {
        gr_mpoly_swap(fac->entries + i, f->p->entries + i, ctx);
        fmpz_swap(exp->entries + i, f->e->entries + i);
    }
}

int
_gr_mpoly_factor_reduce(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp,
        const gr_mpoly_t A, gr_mpoly_ctx_t ctx,
        gr_mpoly_factor_core_func core, void * data)
{
    _fac_t f;
    int status;

    if (gr_ctx_is_field(GR_MPOLY_CCTX(ctx)) != T_TRUE &&
        GR_MPOLY_CCTX(ctx)->which_ring != GR_CTX_FMPZ)
        return GR_UNABLE;

    _fac_init(f, ctx);
    status = _factor_reduce(c, f, A, ctx, core, data);
    if (status == GR_SUCCESS)
        _fac_get(fac, exp, f, ctx);
    _fac_clear(f, ctx);

    return status;
}

/* the irreducible factors over F of A in two or more variables (as for a
   core), without extensions */
static int
_factor_core_field(gr_mpoly_vec_t Af, gr_mpoly_t A, unsigned int algo, gr_mpoly_ctx_t ctx)
{
    if (GR_MPOLY_NVARS(ctx) == 2)
        return _gr_mpoly_factor_irred_bivar(Af, A, ctx);

    return _gr_mpoly_factor_irred_multivar_algo(Af, A, algo, ctx);
}

/* B = A with the Frobenius x -> x^(p^e) applied to the coefficients */
static int
_mpoly_frobenius(gr_mpoly_t B, const gr_mpoly_t A, slong e, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    slong i, sz = K->sizeof_elem;
    int status = gr_mpoly_set(B, A, ctx);

    for (i = 0; i < B->length; i++)
        status |= gr_fq_frobenius(GR_ENTRY(B->coeffs, i, sz),
                                  GR_ENTRY(B->coeffs, i, sz), e, K);
    return status;
}

/*
    Af over F = the products of the orbits of the factors AfE over the
    extension E (of ext) under the Frobenius of E over F, which are the
    irreducible factors over F of the product. GR_UNABLE if the orbits do
    not close up (as for factors that are not all irreducible).
*/
int
_gr_mpoly_ext_frobenius_combine(gr_mpoly_vec_t Af, gr_mpoly_ctx_t ctx,
        const gr_mpoly_vec_t AfE, gr_mpoly_ctx_t Ectx, const gr_mpoly_ext_struct * ext)
{
    slong i, j;
    gr_mpoly_t f, h;
    char * used;
    int status = GR_SUCCESS;

    gr_mpoly_init(f, Ectx);
    gr_mpoly_init(h, Ectx);
    used = flint_calloc(FLINT_MAX(AfE->length, 1), 1);
    gr_mpoly_vec_set_length(Af, 0, ctx);

    for (i = 0; i < AfE->length && status == GR_SUCCESS; i++)
    {
        if (used[i])
            continue;
        used[i] = 1;

        /* the product of the orbit of AfE[i] */
        status |= gr_mpoly_set(f, AfE->entries + i, Ectx);
        status |= _mpoly_frobenius(h, AfE->entries + i, ext->d, Ectx);
        while (status == GR_SUCCESS &&
               gr_mpoly_equal(h, AfE->entries + i, Ectx) != T_TRUE)
        {
            for (j = 0; j < AfE->length; j++)
                if (!used[j] && gr_mpoly_equal(h, AfE->entries + j, Ectx) == T_TRUE)
                    break;
            if (j == AfE->length)
            {
                status = GR_UNABLE;
                break;
            }
            used[j] = 1;
            status |= gr_mpoly_mul(f, f, h, Ectx);
            status |= _mpoly_frobenius(h, h, ext->d, Ectx);
        }

        if (status == GR_SUCCESS)
        {
            gr_mpoly_vec_fit_length(Af, Af->length + 1, ctx);
            status |= _gr_mpoly_ext_map(Af->entries + Af->length, ctx,
                                                f, Ectx, ext, 1);
            Af->length++;
        }
    }

    flint_free(used);
    gr_mpoly_clear(f, Ectx);
    gr_mpoly_clear(h, Ectx);
    return status;
}

/* extensions tried: the first with at least EXT_FACTOR_MIN elements and
   EXT_FACTOR_PER_DEGREE times the product of the degree bounds */
#define EXT_FACTOR_MIN 64
#define EXT_FACTOR_PER_DEGREE 4
#define EXT_FACTOR_TRIES 8

/*
    Over a small finite field F = GF(q): the factors over an extension
    E = GF(q^k) with enough evaluation points, and the products of their
    orbits under the Frobenius of E over F, which are the irreducible
    factors over F.
*/
static int
_factor_core_extension(gr_mpoly_vec_t Af, gr_mpoly_t A, unsigned int algo, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * F = GR_MPOLY_CCTX(ctx);
    slong i, k, try, nvars = GR_MPOLY_NVARS(ctx);
    slong * degs;
    double need;
    fmpz_t q, qk;
    int status = GR_UNABLE;

    fmpz_init(q);
    fmpz_init(qk);
    if (gr_ctx_is_finite(F) != T_TRUE || gr_ctx_cardinality_fmpz(q, F) != GR_SUCCESS)
        goto cleanup;

    if (nvars == 2)
    {
        /* points y = alpha avoiding the discriminant of A */
        degs = FLINT_ARRAY_ALLOC(nvars, slong);
        gr_mpoly_degrees_si(degs, A, ctx);
        need = EXT_FACTOR_PER_DEGREE;
        for (i = 0; i < nvars; i++)
            need *= (double) (degs[i] + 1);
        need = FLINT_MAX(need, EXT_FACTOR_MIN);
        flint_free(degs);

        fmpz_set(qk, q);
        for (k = 1; fmpz_get_d(qk) < need; k++)
            fmpz_mul(qk, qk, q);
        k = FLINT_MAX(k, 2);
    }
    else
    {
        /* Wang's random points: as in the former
           nmod_mpoly_factor_irred_medprime, degree 1 + ceil(log_q(len + 1)) / 2, at least 2 */
        fmpz_t l;
        fmpz_init_set_ui(l, A->length + 1);
        k = 1 + fmpz_clog(l, q) / 2;
        k = FLINT_MAX(k, 2);
        fmpz_clear(l);
    }

    for (try = 0; try < EXT_FACTOR_TRIES; try++, k++)
    {
        gr_mpoly_ext_struct ext;
        gr_mpoly_ctx_t Ectx;
        gr_mpoly_t AE;
        gr_mpoly_vec_t AfE;

        if (_gr_mpoly_ext_init(&ext, F, k) != GR_SUCCESS)
            break;

        _gr_mpoly_ctx_init_same_monomials(Ectx, ext.E, ctx);
        gr_mpoly_init(AE, Ectx);
        gr_mpoly_vec_init(AfE, 0, Ectx);

        status = _gr_mpoly_ext_map(AE, Ectx, A, ctx, &ext, 0);
        if (status == GR_SUCCESS)
            status = _factor_core_field(AfE, AE, algo, Ectx);

        if (status == GR_SUCCESS)
            status = _gr_mpoly_ext_frobenius_combine(Af, ctx, AfE, Ectx, &ext);

        gr_mpoly_vec_clear(AfE, Ectx);
        gr_mpoly_clear(AE, Ectx);
        gr_mpoly_ctx_clear(Ectx);
        _gr_mpoly_ext_clear(&ext, F);

        if (status != GR_UNABLE)
            break;
    }

cleanup:
    fmpz_clear(q);
    fmpz_clear(qk);
    return status;
}

/* the generic core over finite fields, by the methods of algo in three or
   more variables (see _gr_mpoly_factor_irred_multivar_algo), through an
   extension when F has too few elements: Zassenhaus's method last, after
   the others have failed in the extensions too */
int
_gr_mpoly_factor_irred_generic_algo(gr_mpoly_vec_t Af, gr_mpoly_t A,
                                    unsigned int algo, gr_mpoly_ctx_t ctx)
{
    unsigned int wz = algo & (MPOLY_FACTOR_USE_WANG | MPOLY_FACTOR_USE_ZIP);
    int status = GR_UNABLE;

    /* Wang's and Zippel's methods, over F and its extensions; only then
       Zassenhaus's (exponential in the spurious local factors) */
    if (wz != 0)
    {
        status = _factor_core_field(Af, A, wz, ctx);
        if (status == GR_UNABLE)
            status = _factor_core_extension(Af, A, wz, ctx);
    }

    if (status == GR_UNABLE && (algo & MPOLY_FACTOR_USE_ZAS))
    {
        status = _factor_core_field(Af, A, MPOLY_FACTOR_USE_ZAS, ctx);
        if (status == GR_UNABLE)
            status = _factor_core_extension(Af, A, MPOLY_FACTOR_USE_ZAS, ctx);
    }

    return status;
}

int
_gr_mpoly_factor_irred_generic(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    return _gr_mpoly_factor_irred_generic_algo(Af, A, MPOLY_FACTOR_USE_ALL, ctx);
}

static int
_factor_core_generic(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx,
                                                    void * FLINT_UNUSED(data))
{
    return _gr_mpoly_factor_irred_generic(Af, A, ctx);
}

int
gr_mpoly_factor_generic(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp,
        const gr_mpoly_t A, int FLINT_UNUSED(flags), gr_mpoly_ctx_t ctx)
{
    return _gr_mpoly_factor_reduce(c, fac, exp, A, ctx, _factor_core_generic, NULL);
}

static int
_factor_core_algo(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx, void * data)
{
    return _gr_mpoly_factor_irred_generic_algo(Af, A, *(const unsigned int *) data, ctx);
}

/*
    The factorization by the methods of algo alone (in three or more
    variables): over finite fields, the generic reductions with the core
    restricted to them; over Z and Q, the typed cores of fmpz_mpoly_factor
    likewise. GR_UNABLE elsewhere, or where the methods fail.
*/
int
_gr_mpoly_factor_algo(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp,
        const gr_mpoly_t A, unsigned int algo, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);

    if (cctx->which_ring == GR_CTX_FMPZ)
        return _gr_fmpz_mpoly_factor_algo(c, fac, exp, A, algo, ctx);

    if (cctx->which_ring == GR_CTX_FMPQ)
        return _gr_fmpq_mpoly_factor_algo(c, fac, exp, A, algo, ctx);

    if (gr_ctx_is_finite(cctx) != T_TRUE || gr_ctx_is_field(cctx) != T_TRUE)
        return GR_UNABLE;

    return _gr_mpoly_factor_reduce(c, fac, exp, A, ctx, _factor_core_algo, &algo);
}

int
gr_mpoly_factor_wang(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp,
        const gr_mpoly_t A, int FLINT_UNUSED(flags), gr_mpoly_ctx_t ctx)
{
    return _gr_mpoly_factor_algo(c, fac, exp, A, MPOLY_FACTOR_USE_WANG, ctx);
}

int
gr_mpoly_factor_zippel(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp,
        const gr_mpoly_t A, int FLINT_UNUSED(flags), gr_mpoly_ctx_t ctx)
{
    return _gr_mpoly_factor_algo(c, fac, exp, A, MPOLY_FACTOR_USE_ZIP, ctx);
}

int
gr_mpoly_factor_zassenhaus(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp,
        const gr_mpoly_t A, int FLINT_UNUSED(flags), gr_mpoly_ctx_t ctx)
{
    return _gr_mpoly_factor_algo(c, fac, exp, A, MPOLY_FACTOR_USE_ZAS, ctx);
}

int
_gr_mpoly_factor_content(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp,
        const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    _fac_t f;
    int status;

    if (gr_ctx_is_field(GR_MPOLY_CCTX(ctx)) != T_TRUE &&
        GR_MPOLY_CCTX(ctx)->which_ring != GR_CTX_FMPZ)
        return GR_UNABLE;

    _fac_init(f, ctx);
    status = _factor_content(c, f, A, ctx);
    if (status == GR_SUCCESS)
        _fac_get(fac, exp, f, ctx);
    _fac_clear(f, ctx);

    return status;
}

int
_gr_mpoly_factor_separable(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp,
        const gr_mpoly_t A, int sep, gr_mpoly_ctx_t ctx)
{
    _fac_t f;
    int status;

    if (gr_ctx_is_field(GR_MPOLY_CCTX(ctx)) != T_TRUE &&
        GR_MPOLY_CCTX(ctx)->which_ring != GR_CTX_FMPZ)
        return GR_UNABLE;

    _fac_init(f, ctx);
    status = _factor_separable(c, f, A, sep, ctx);
    if (status == GR_SUCCESS)
        _fac_get(fac, exp, f, ctx);
    _fac_clear(f, ctx);

    return status;
}

int
gr_mpoly_factor_squarefree(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp,
        const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    return _gr_mpoly_factor_separable(c, fac, exp, A, 0, ctx);
}
