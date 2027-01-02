/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    tca fields: factorization of multivariate polynomials.

    The field of a tca context contains the roots of its polynomials, so
    the factorization over it is the absolute factorization over the
    algebraic closure of Q(t_1, ..., t_r), the t_j being the
    transcendental generators of the towers. After the reductions of
    _gr_mpoly_factor_reduce over the tca field (contents, separable
    factors, compression; univariate factors by tca_poly_factor), each
    factor A in two or more variables is factored as follows.

    1. The coefficients of A are brought to one tower U (the common tower,
       restricted to the generators they involve with the generators
       their definitions involve), whose algebraic steps are proven
       irreducible; L = Q(t)(a_1, ..., a_k) is its field. A flat field
       (gr_mpoly_flat_field_struct) describes L: the flat polynomials
       over Z in x, a, t are read off the flat data of the elements in U,
       and the moduli are those of the nested fields of U.

    2. A is factored over L by Trager's method (_gr_mpoly_factor_irred_flat):
       norms by iterated resultants over Z, factored by fmpz_mpoly_factor,
       and gcds over the tca field (whose flat arithmetic is much faster
       than that of the nested fields).

    3. Each factor P irreducible over L is split absolutely. It is
       absolutely irreducible if it has degree 1 in some variable, or if
       the gcd of its degrees and its total degree is 1 (a multiple of
       the number of absolute factors, which are conjugate). Otherwise,
       for a variable x_v of least degree and a point c of the other
       variables at which the fiber P(x_v, c) is squarefree of full
       degree, q is an irreducible factor over L of the fiber of least
       degree; if q is linear, P is absolutely irreducible. Otherwise a
       root b of q is adjoined to a copy U' of U (a proven step), P is
       factored over L(b), and the factor G through (b, c) is absolutely
       irreducible (it is the only absolute factor through that point, so
       it is fixed by the automorphisms fixing L(b)). The absolute factors
       are the images of G under the embeddings b -> beta of L(b) over L,
       beta running over the roots of q, which are found by the root
       finding of the tca field (structured roots such as sqrt(pi) where
       they apply): the flat polynomial of G is evaluated at b = beta.

    4. In the real fields, the absolute factors whose coefficients are not
       all real are multiplied by their complex conjugates.

    5. The factors are proven irreducible as polynomials over the numbers
       (_proven_irreducible): unless a factor is irreducible whatever the
       relations between the generators (one variable, total degree 1,
       degree 1 in a variable with a number as its coefficient; the
       reductions have already taken the indecomposable Newton polytopes),
       the transcendental generators of its coefficients must be proven
       algebraically independent, the formal field of their tower being
       then that of the numbers. Otherwise GR_UNABLE, or, with
       GR_FACTOR_PARTIAL, the factors as found; with that flag, a
       polynomial which cannot be split is also kept as it is.

    The towers may change under the computation (a relation found by a
    zero test): the flat fields record the layout of U and fail with
    GR_UNABLE when it changed, and the factorization is then repeated.
*/

#define _GNU_SOURCE

#include "nmod.h"
#include "nmod_poly.h"
#include "nmod_poly_factor.h"
#include "gr_mpoly.h"
#include "tca/impl.h"
#include "gr_tower/impl.h"

#define TCA_MPOLY_POINT_TRIES 32
#define TCA_MPOLY_ATTEMPTS 3
/* The effort limits on the total degrees of the norms (scaled in the
   unlimited mode) are the options GR_TOWER_OPT_MPOLY_FACTOR_DEGREE_LIMIT,
   for Trager's method over the field of the coefficients, and
   GR_TOWER_OPT_MPOLY_SPLIT_DEGREE_LIMIT, over its extensions for the
   absolute splitting (the gcds over the tca field with the factors of the
   norms, whose coefficients grow with the degree of the extension,
   dominate the cost). */

/* the flat field of a tower U of a tca field */
typedef struct
{
    gr_tower_flat_struct * U;
    fmpz_mpoly_ctx_struct * mctx;      /* U->mctx at the snapshot */
    ulong structure_version;
    ulong moduli_version;
    slong num_gens;                    /* U->T->num_gens at the snapshot (U may grow in place) */
    slong cap;
    slong * fmap;                      /* variable of U->mctx -> variable of Z (-1: none) */
    slong * zmap;                      /* variable of Z -> variable of U->mctx (-1: none) */
    gr_ctx_struct * ctx;               /* the tca field */
    int * stale;                       /* set when the tower changed */
}
_tca_snap_struct;

static int
_snap_valid(_tca_snap_struct * S)
{
    gr_tower_flat_struct * U = S->U;

    gr_tower_flat_ensure(U);
    if (U->mctx != S->mctx || U->T->structure_version != S->structure_version ||
        U->T->moduli_version != S->moduli_version)
    {
        if (S->stale != NULL)
            *S->stale = 1;
        return 0;
    }
    return 1;
}

/* num / den = the element x of the tca field, over Z (den may involve the
   algebraic generators: a nonzero element of L) */
static int
_ff_elem_get(fmpz_mpoly_t num, fmpz_mpoly_t den, gr_srcptr x, gr_mpoly_flat_field_struct * FF)
{
    _tca_snap_struct * S = FF->data;
    gr_tower_flat_struct * U = S->U;
    gr_ctx_struct * ctx = S->ctx;
    tca_struct * v;
    fmpz_mpoly_q_t t;
    int * used;
    slong i;
    int status = GR_SUCCESS;

    if (!_snap_valid(S))
        return GR_UNABLE;

    v = _tca_flat_view(x);
    fmpz_mpoly_q_init(t, U->mctx);
    if (v->F == U)
        fmpz_mpoly_q_set(t, &v->elem.flat.data, U->mctx);
    else
        status = _tca_map_element_used(t, &v->elem.flat.data, v->elem.flat.mctx, v->F, v->level, U, ctx);

    /* (the mapping may have changed U) */
    if (status == GR_SUCCESS && !_snap_valid(S))
        status = GR_UNABLE;

    if (status == GR_SUCCESS)
    {
        used = flint_malloc(FLINT_MAX(S->cap, 1) * sizeof(int));
        fmpz_mpoly_used_vars(used, fmpz_mpoly_q_numref(t), U->mctx);
        for (i = 0; i < S->cap; i++)
            if (used[i] && S->fmap[i] < 0)
                status = GR_UNABLE;
        fmpz_mpoly_used_vars(used, fmpz_mpoly_q_denref(t), U->mctx);
        for (i = 0; i < S->cap; i++)
            if (used[i] && S->fmap[i] < 0)
                status = GR_UNABLE;
        flint_free(used);
    }

    if (status == GR_SUCCESS)
    {
        fmpz_mpoly_compose_fmpz_mpoly_gen(num, fmpz_mpoly_q_numref(t), S->fmap, U->mctx, FF->Z);
        fmpz_mpoly_compose_fmpz_mpoly_gen(den, fmpz_mpoly_q_denref(t), S->fmap, U->mctx, FF->Z);
        if (den->length > 0 && fmpz_sgn(den->coeffs) < 0)
        {
            fmpz_mpoly_neg(num, num, FF->Z);
            fmpz_mpoly_neg(den, den, FF->Z);
        }
    }

    fmpz_mpoly_q_clear(t, U->mctx);
    return status;
}

/* res = the element p (a polynomial over Z in the a and t) of L */
static int
_ff_elem_set(tca_t res, const fmpz_mpoly_t p, gr_mpoly_flat_field_struct * FF)
{
    _tca_snap_struct * S = FF->data;
    gr_tower_flat_struct * U = S->U;
    gr_ctx_struct * ctx = S->ctx;
    fmpz_mpoly_q_t t;
    int status;

    if (!_snap_valid(S))
        return GR_UNABLE;

    if (fmpz_mpoly_is_fmpz(p, FF->Z))
    {
        fmpz_t c;
        fmpz_init(c);
        fmpz_mpoly_get_fmpz(c, p, FF->Z);
        status = _tca_set_fmpz(res, c, ctx);
        fmpz_clear(c);
        return status;
    }

    fmpz_mpoly_q_init(t, U->mctx);
    fmpz_mpoly_compose_fmpz_mpoly_gen(fmpz_mpoly_q_numref(t), p, S->zmap, FF->Z, U->mctx);
    fmpz_mpoly_one(fmpz_mpoly_q_denref(t), U->mctx);
    status = gr_tower_flat_reduce(t, U);
    if (status == GR_SUCCESS)
    {
        _tca_install(res, U, t, ctx);
        res->reduced_version = 0;
    }
    fmpz_mpoly_q_clear(t, U->mctx);
    return status;
}

/* L = lcm(L, d) over Z */
static void
_lcm(fmpz_mpoly_t L, const fmpz_mpoly_t d, const fmpz_mpoly_ctx_t Z)
{
    fmpz_mpoly_t g, t;
    fmpz_mpoly_init(g, Z);
    fmpz_mpoly_init(t, Z);
    fmpz_mpoly_gcd(g, L, d, Z);
    fmpz_mpoly_mul(t, L, d, Z);
    fmpz_mpoly_divides(L, t, g, Z);
    if (L->length > 0 && fmpz_sgn(L->coeffs) < 0)
        fmpz_mpoly_neg(L, L, Z);
    fmpz_mpoly_clear(g, Z);
    fmpz_mpoly_clear(t, Z);
}

/* P = D A over Z, D the lcm of the denominators (a unit of L) */
static int
_ff_flat(fmpz_mpoly_struct * P, const gr_mpoly_t A, gr_mpoly_ctx_t Actx, gr_mpoly_flat_field_struct * FF)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(Actx);
    slong i, l, n = FF->n, nz = FF->n + FF->k + FF->r, sz = K->sizeof_elem;
    fmpz_mpoly_struct * nums, * dens;
    fmpz_mpoly_t D, u;
    ulong * e, * f;
    int status = GR_SUCCESS;

    if (A->bits > FLINT_BITS)
        return GR_UNABLE;

    nums = flint_malloc(FLINT_MAX(A->length, 1) * sizeof(fmpz_mpoly_struct));
    dens = flint_malloc(FLINT_MAX(A->length, 1) * sizeof(fmpz_mpoly_struct));
    e = flint_malloc(FLINT_MAX(n, 1) * sizeof(ulong));
    f = flint_malloc(nz * sizeof(ulong));
    fmpz_mpoly_init(D, FF->Z);
    fmpz_mpoly_init(u, FF->Z);

    fmpz_mpoly_one(D, FF->Z);
    for (i = 0; i < A->length; i++)
    {
        fmpz_mpoly_init(nums + i, FF->Z);
        fmpz_mpoly_init(dens + i, FF->Z);
        if (status == GR_SUCCESS)
            status = _ff_elem_get(nums + i, dens + i, GR_ENTRY(A->coeffs, i, sz), FF);
        if (status == GR_SUCCESS && nums[i].length > 0)
            _lcm(D, dens + i, FF->Z);
    }

    fmpz_mpoly_zero(P, FF->Z);
    for (i = 0; i < A->length && status == GR_SUCCESS; i++)
    {
        if (nums[i].length == 0)
            continue;
        fmpz_mpoly_divides(u, D, dens + i, FF->Z);
        fmpz_mpoly_mul(u, u, nums + i, FF->Z);
        gr_mpoly_get_term_exp_ui(e, A, i, Actx);
        for (l = 0; l < u->length; l++)
        {
            fmpz_mpoly_get_term_exp_ui(f, u, l, FF->Z);
            memcpy(f, e, n * sizeof(ulong));
            fmpz_mpoly_push_term_fmpz_ui(P, u->coeffs + l, f, FF->Z);
        }
    }
    fmpz_mpoly_sort_terms(P, FF->Z);
    fmpz_mpoly_combine_like_terms(P, FF->Z);

    for (i = 0; i < A->length; i++)
    {
        fmpz_mpoly_clear(nums + i, FF->Z);
        fmpz_mpoly_clear(dens + i, FF->Z);
    }
    flint_free(nums);
    flint_free(dens);
    flint_free(e);
    flint_free(f);
    fmpz_mpoly_clear(D, FF->Z);
    fmpz_mpoly_clear(u, FF->Z);
    return status;
}

/* the coefficients of P (lex, x first) grouped by their monomials in x:
   for each group, set e to the monomial and c to the coefficient, and
   call fn */
typedef int (*_group_fn)(const ulong * e, const fmpz_mpoly_t c, void * arg);

static int
_ff_groups(const fmpz_mpoly_t P, gr_mpoly_flat_field_struct * FF, _group_fn fn, void * arg)
{
    slong i, i0, l, n = FF->n, nz = FF->n + FF->k + FF->r;
    ulong * f, * e;
    fmpz_mpoly_t c;
    int status = GR_SUCCESS;

    f = flint_malloc(nz * sizeof(ulong));
    e = flint_malloc(FLINT_MAX(n, 1) * sizeof(ulong));
    fmpz_mpoly_init(c, FF->Z);

    for (i0 = 0; i0 < P->length && status == GR_SUCCESS; )
    {
        fmpz_mpoly_get_term_exp_ui(f, P, i0, FF->Z);
        memcpy(e, f, n * sizeof(ulong));
        fmpz_mpoly_zero(c, FF->Z);
        for (i = i0; i < P->length; i++)
        {
            fmpz_mpoly_get_term_exp_ui(f, P, i, FF->Z);
            for (l = 0; l < n; l++)
                if (f[l] != e[l])
                    break;
            if (l < n)
                break;
            for (l = 0; l < n; l++)
                f[l] = 0;
            fmpz_mpoly_push_term_fmpz_ui(c, P->coeffs + i, f, FF->Z);
        }
        i0 = i;
        status = fn(e, c, arg);
    }

    fmpz_mpoly_clear(c, FF->Z);
    flint_free(f);
    flint_free(e);
    return status;
}

typedef struct
{
    gr_mpoly_struct * A;
    gr_mpoly_ctx_struct * Actx;
    gr_mpoly_flat_field_struct * FF;
    tca_struct * u;
}
_unflat_arg;

static int
_unflat_group(const ulong * e, const fmpz_mpoly_t c, void * arg)
{
    _unflat_arg * a = arg;
    _tca_snap_struct * S = a->FF->data;
    int status = _ff_elem_set(a->u, c, a->FF);
    if (status == GR_SUCCESS && _tca_is_zero(a->u, S->ctx) != T_TRUE)
        status = gr_mpoly_push_term_scalar_ui(a->A, a->u, e, a->Actx);
    return status;
}

static int
_ff_unflat(gr_mpoly_t A, gr_mpoly_ctx_t Actx, const fmpz_mpoly_struct * P, gr_mpoly_flat_field_struct * FF)
{
    _tca_snap_struct * S = FF->data;
    _unflat_arg a;
    tca_struct u;
    int status;

    _tca_init(&u, S->ctx);
    a.A = A;
    a.Actx = Actx;
    a.FF = FF;
    a.u = &u;
    status = gr_mpoly_zero(A, Actx);
    status |= _ff_groups(P, FF, _unflat_group, &a);
    gr_mpoly_sort_terms(A, Actx);
    status |= gr_mpoly_combine_like_terms(A, Actx);
    _tca_clear(&u, S->ctx);
    return status;
}

static void
_ff_clear(gr_mpoly_flat_field_struct * FF)
{
    _tca_snap_struct * S = FF->data;
    flint_free(S->fmap);
    flint_free(S->zmap);
    flint_free(S);
    _gr_mpoly_flat_field_clear(FF);
}

/* the flat field of the tower U (whose algebraic steps are proven) for
   polynomials in n variables */
static int
_ff_init_ext(gr_mpoly_flat_field_struct * FF, gr_tower_flat_struct * U, slong n, int * stale, gr_ctx_t ctx, int dynamic)
{
    gr_tower_struct * T = U->T;
    _tca_snap_struct * S;
    slong j, i, nz;
    int status;

    gr_tower_flat_ensure(U);
    if (dynamic)
        status = _gr_mpoly_flat_field_init_dynamic(FF, gr_tower_field(T), n);
    else
        status = _gr_mpoly_flat_field_init(FF, gr_tower_field(T), n);
    if (status != GR_SUCCESS)
        return status;

    if (FF->k != T->length || FF->r != T->num_trans)
    {
        _gr_mpoly_flat_field_clear(FF);
        return GR_UNABLE;
    }

    S = flint_malloc(sizeof(_tca_snap_struct));
    S->U = U;
    S->mctx = U->mctx;
    S->structure_version = T->structure_version;
    S->moduli_version = T->moduli_version;
    S->num_gens = T->num_gens;
    S->cap = U->cap;
    S->ctx = ctx;
    S->stale = stale;
    nz = n + FF->k + FF->r;
    S->fmap = flint_malloc(FLINT_MAX(U->cap, 1) * sizeof(slong));
    S->zmap = flint_malloc(FLINT_MAX(nz, 1) * sizeof(slong));
    for (i = 0; i < U->cap; i++)
        S->fmap[i] = -1;
    for (i = 0; i < nz; i++)
        S->zmap[i] = -1;
    for (j = 1; j <= FF->k; j++)
    {
        S->fmap[GR_TOWER_FLAT_VAR(U, j)] = n + FF->k - j;
        S->zmap[n + FF->k - j] = GR_TOWER_FLAT_VAR(U, j);
    }
    for (j = 1; j <= FF->r; j++)
    {
        S->fmap[GR_TOWER_FLAT_TVAR(U, j)] = n + FF->k + j - 1;
        S->zmap[n + FF->k + j - 1] = GR_TOWER_FLAT_TVAR(U, j);
    }

    FF->flat = _ff_flat;
    FF->unflat = _ff_unflat;
    FF->data = S;
    return GR_SUCCESS;
}

static int
_ff_init(gr_mpoly_flat_field_struct * FF, gr_tower_flat_struct * U, slong n, int * stale, gr_ctx_t ctx)
{
    return _ff_init_ext(FF, U, n, stale, ctx, 0);
}

/* whether the algebraic steps of T are proven, attempting proofs */
static int
_prove_steps(gr_tower_t T)
{
    slong j;

    for (j = 1; j <= T->length; j++)
    {
        gr_tower_gen_struct * g = GR_TOWER_STEP(T, j - 1);

        if (g->status == GR_TOWER_STATUS_PROVEN)
            continue;
        if (GR_TOWER_HAS_CAP(T, GR_TOWER_CAP_RATIONAL))
            gr_tower_prove_step_modular(T, j, GR_TOWER_LIMIT(T, GR_TOWER_OPT_MODULAR_TRIES));
        if (g->status != GR_TOWER_STATUS_PROVEN)
            gr_tower_prove_step_trager(T, j, GR_TOWER_LIMIT(T, GR_TOWER_OPT_FACTOR_DEGREE_LIMIT));
        if (g->status != GR_TOWER_STATUS_PROVEN)
            return _gr_tower_hit();
    }
    return 1;
}

/*
    The tower of the coefficients of A: the common tower, restricted to the
    generators they involve (with those of their definitions), its steps
    proven. NULL on failure.
*/
static gr_tower_flat_struct *
_coeff_tower2(const tca_struct * coeffs1, slong len1, const tca_struct * coeffs2, slong len2, int prove, gr_ctx_t ctx)
{
    slong len = len1 + len2;
    tca_ctx_struct * L = CA_CTX(ctx);
    gr_tower_flat_struct * U;
    slong i, lu, need = 0;
    fmpz_mpoly_q_t t;
    int * mark;
    slong * order_map;
    int status = GR_SUCCESS;

    U = NULL;
    lu = 0;
    for (i = 0; i < len; i++)
    {
        tca_struct * c = _tca_flat_view((i < len1) ? coeffs1 + i : coeffs2 + (i - len1));
        if (U == NULL)
        {
            U = c->F;
            lu = c->level;
        }
        else if (c->F == U)
            lu = FLINT_MAX(lu, c->level);
        else
        {
            U = _tca_common_tower(U, lu, c->F, c->level, ctx);
            if (U == NULL)
                return NULL;
            lu = U->T->num_gens;
        }
    }
    if (U == NULL || U == L->trivial)
        return L->trivial;

    /* the generators involved */
    gr_tower_flat_ensure(U);
    mark = flint_calloc(FLINT_MAX(U->T->num_gens, 1), sizeof(int));
    order_map = flint_malloc(sizeof(slong) * FLINT_MAX(U->T->num_gens, 1));
    fmpz_mpoly_q_init(t, U->mctx);
    for (i = 0; i < len && status == GR_SUCCESS; i++)
    {
        tca_struct * c = _tca_flat_view((i < len1) ? coeffs1 + i : coeffs2 + (i - len1));
        if (c->F == U)
            fmpz_mpoly_q_set(t, &c->elem.flat.data, U->mctx);
        else
            status = _tca_map_element_used(t, &c->elem.flat.data, c->elem.flat.mctx, c->F, c->level, U, ctx);
        if (status == GR_SUCCESS)
            _tca_mark_used_gens(mark, t, U->mctx, U->T);
    }
    fmpz_mpoly_q_clear(t, U->mctx);

    if (status == GR_SUCCESS)
    {
        _gr_tower_involved_gens_closure(mark, U->T);
        for (i = 0; i < U->T->num_gens; i++)
        {
            order_map[i] = mark[i] ? need : -1;
            need += (mark[i] != 0);
        }
        if (need < U->T->num_gens)
        {
            gr_tower_flat_struct * G = _tca_new_tower(ctx);
            gr_tower_set_subset(G->T, U->T, mark);
            gr_tower_flat_ensure(G);
            U = G;
        }
    }

    flint_free(mark);
    flint_free(order_map);

    if (status != GR_SUCCESS)
        return NULL;

    /* (the proofs may refine the steps in place) */
    if (prove && !_prove_steps(U->T))
        return NULL;

    return U;
}

static gr_tower_flat_struct *
_coeff_tower(const tca_struct * coeffs, slong len, gr_ctx_t ctx)
{
    return _coeff_tower2(coeffs, len, NULL, 0, 1, ctx);
}

/* the gcd of the degrees of P in each variable and of its total degree */
static slong
_degree_gcd(const gr_mpoly_t P, gr_mpoly_ctx_t ctx)
{
    slong i, n = GR_MPOLY_NVARS(ctx), g;
    slong * d = flint_malloc(n * sizeof(slong));
    gr_mpoly_degrees_si(d, P, ctx);
    g = gr_mpoly_total_degree_si(P, ctx);
    for (i = 0; i < n; i++)
        g = n_gcd(g, d[i]);
    flint_free(d);
    return g;
}

/* f = P(x_v = x, x_i = c_i) */
static int
_fiber(gr_poly_t f, const gr_mpoly_t P, slong v, const slong * c, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    slong i, j, n = GR_MPOLY_NVARS(ctx), sz = K->sizeof_elem;
    ulong * e = flint_malloc(n * sizeof(ulong));
    fmpz_t m, w;
    gr_ptr u;
    int status = GR_SUCCESS;

    fmpz_init(m);
    fmpz_init(w);
    u = gr_heap_init(K);
    status |= gr_poly_zero(f, K);
    for (i = 0; i < P->length && status == GR_SUCCESS; i++)
    {
        gr_mpoly_get_term_exp_ui(e, P, i, ctx);
        fmpz_one(m);
        for (j = 0; j < n; j++)
        {
            if (j == v || e[j] == 0)
                continue;
            fmpz_set_si(w, c[j]);
            fmpz_pow_ui(w, w, e[j]);
            fmpz_mul(m, m, w);
        }
        if (fmpz_is_zero(m))
            continue;
        status |= gr_mul_fmpz(u, GR_ENTRY(P->coeffs, i, sz), m, K);
        if (e[v] < (ulong) f->length)
            status |= gr_add(gr_poly_coeff_ptr(f, e[v], K), gr_poly_coeff_ptr(f, e[v], K), u, K);
        else
            status |= gr_poly_set_coeff_scalar(f, e[v], u, K);
    }
    _gr_poly_normalise(f, K);
    gr_heap_clear(u, K);
    fmpz_clear(m);
    fmpz_clear(w);
    flint_free(e);
    return status;
}

/* the polynomial f as a polynomial in the single variable of ctx1 */
static int
_poly_to_mpoly1(gr_mpoly_t A, const gr_poly_t f, gr_mpoly_ctx_t ctx1)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx1);
    slong j;
    ulong e;
    int status = gr_mpoly_zero(A, ctx1);
    for (j = f->length - 1; j >= 0 && status == GR_SUCCESS; j--)
    {
        gr_srcptr fj = gr_poly_coeff_srcptr(f, j, K);
        if (gr_is_zero(fj, K) == T_TRUE)
            continue;
        e = j;
        status |= gr_mpoly_push_term_scalar_ui(A, fj, &e, ctx1);
    }
    return status;
}

static int
_mpoly1_to_poly(gr_poly_t f, const gr_mpoly_t A, gr_mpoly_ctx_t ctx1)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx1);
    slong t;
    ulong e;
    int status = gr_poly_zero(f, K);
    for (t = 0; t < A->length && status == GR_SUCCESS; t++)
    {
        gr_mpoly_get_term_exp_ui(&e, A, t, ctx1);
        status |= gr_poly_set_coeff_scalar(f, e, GR_ENTRY(A->coeffs, t, K->sizeof_elem), K);
    }
    return status;
}

/* the tower U' = U(b), b a root of q (monic, irreducible over the field
   L of the flat field FF of U), as a proven step of a copy of the tower
   of L (U may have grown in place since the snapshot); NULL on failure */
static gr_tower_flat_struct *
_extension(const gr_poly_t q, gr_mpoly_flat_field_struct * FF, gr_ctx_t ctx)
{
    _tca_snap_struct * S = FF->data;
    gr_tower_flat_struct * U = S->U;
    gr_tower_flat_struct * G;
    gr_tower_struct * T;
    gr_ctx_struct * top;
    gr_poly_t qn;
    slong i, m = q->length - 1, prec;
    acb_ptr zs;
    int status = GR_SUCCESS, isolated = 0;

    if (!_snap_valid(S))
        return NULL;

    G = _tca_new_tower(ctx);
    gr_tower_set_prefix(G->T, U->T, S->num_gens);
    gr_tower_flat_ensure(G);
    T = G->T;
    top = gr_tower_field(T);

    /* q over the top field of G */
    gr_poly_init(qn, top);
    gr_poly_fit_length(qn, q->length, top);
    for (i = 0; i < q->length && status == GR_SUCCESS; i++)
    {
        tca_struct * c = _tca_flat_view(((tca_struct *) q->coeffs) + i);
        fmpz_mpoly_q_t t;
        fmpz_mpoly_q_init(t, G->mctx);
        if (c->F == G)
            fmpz_mpoly_q_set(t, &c->elem.flat.data, G->mctx);
        else
            status = _tca_map_element_used(t, &c->elem.flat.data, c->elem.flat.mctx, c->F, c->level, G, ctx);
        if (status == GR_SUCCESS)
            status = gr_tower_flat_get_nested_at(gr_poly_coeff_ptr(qn, i, top), t, T->length, G);
        fmpz_mpoly_q_clear(t, G->mctx);
    }
    _gr_poly_set_length(qn, q->length, top);

    /* a root, isolated numerically */
    zs = _acb_vec_init(m);
    for (prec = GR_TOWER_DEFAULT_PREC; status == GR_SUCCESS && !isolated && GR_TOWER_WITHIN_N(prec, 4096); prec *= 2)
    {
        acb_poly_t hz;
        acb_poly_init(hz);
        if (_gr_tower_poly_get_acb_poly(hz, qn, T->length, prec, T) == GR_SUCCESS)
            isolated = (acb_poly_find_roots(zs, hz, NULL, 0, prec) == m);
        acb_poly_clear(hz);
    }

    if (status == GR_SUCCESS && !isolated)
        status = GR_UNABLE;
    if (status == GR_SUCCESS)
        status = gr_tower_adjoin_algebraic(T, qn, zs, GR_TOWER_STATUS_PROVEN, NULL);
    if (status == GR_SUCCESS)
    {
        _tca_new_def(GR_TOWER_STEP(T, T->length - 1), T, ctx);
        gr_tower_flat_ensure(G);
    }

    _acb_vec_clear(zs, m);
    gr_poly_clear(qn, top);

    return (status == GR_SUCCESS) ? G : NULL;
}

typedef struct
{
    gr_mpoly_struct * A;
    gr_mpoly_ctx_struct * Actx;
    gr_mpoly_flat_field_struct * FF;    /* flat field of U (n variables) */
    gr_mpoly_flat_field_struct * FF2;   /* flat field of U(b) (n variables) */
    tca_struct * beta;
    slong * shift;                      /* variables of FF2->Z -> those of FF->Z */
}
_conj_arg;

/* the coefficient c (over Z in b, a, t) at b = beta */
static int
_conj_group(const ulong * e, const fmpz_mpoly_t c, void * arg)
{
    _conj_arg * a = arg;
    _tca_snap_struct * S = a->FF->data;
    gr_ctx_struct * ctx = S->ctx;
    fmpz_mpoly_univar_t W;
    fmpz_mpoly_t w;
    tca_struct u, s;
    slong i, j, deg;
    int status = GR_SUCCESS;

    fmpz_mpoly_univar_init(W, a->FF2->Z);
    fmpz_mpoly_init(w, a->FF->Z);
    _tca_init(&u, ctx);
    _tca_init(&s, ctx);

    /* (b is the variable n of FF2->Z) */
    fmpz_mpoly_to_univar(W, c, a->FF2->n, a->FF2->Z);
    deg = (W->length > 0) ? fmpz_get_si(W->exps + 0) : -1;
    status |= _tca_zero(&s, ctx);

    /* Horner: s = sum_i c_i beta^i */
    for (i = deg, j = 0; i >= 0 && status == GR_SUCCESS; i--)
    {
        status |= _tca_mul(&s, &s, a->beta, ctx);
        if (j < W->length && fmpz_get_si(W->exps + j) == i)
        {
            fmpz_mpoly_compose_fmpz_mpoly_gen(w, W->coeffs + j, a->shift, a->FF2->Z, a->FF->Z);
            status |= _ff_elem_set(&u, w, a->FF);
            status |= _tca_add(&s, &s, &u, ctx);
            j++;
        }
    }

    if (status == GR_SUCCESS && _tca_is_zero(&s, ctx) != T_TRUE)
        status = gr_mpoly_push_term_scalar_ui(a->A, &s, e, a->Actx);

    _tca_clear(&u, ctx);
    _tca_clear(&s, ctx);
    fmpz_mpoly_clear(w, a->FF->Z);
    fmpz_mpoly_univar_clear(W, a->FF2->Z);
    return status;
}

/* value mod l of the flat polynomial c (over Z in the a and t, the
   variables from n on) at the values vals[i - n] (vals of the variables
   n, ..., nz - 1, only those below lim being used) */
static ulong
_eval_mod(const fmpz_mpoly_t c, const ulong * vals, slong n, slong nz, nmod_t mod, const fmpz_mpoly_ctx_t Z)
{
    slong i, j;
    ulong * e = flint_malloc(nz * sizeof(ulong));
    ulong s = 0, t;

    for (i = 0; i < c->length; i++)
    {
        fmpz_mpoly_get_term_exp_ui(e, c, i, Z);
        t = fmpz_get_nmod(c->coeffs + i, mod);
        for (j = n; j < nz && t != 0; j++)
            if (e[j] != 0)
                t = nmod_mul(t, nmod_pow_ui(vals[j - n], e[j], mod), mod);
        s = nmod_add(s, t, mod);
    }
    flint_free(e);
    return s;
}

/*
    Whether P (irreducible over L, in n >= 2 variables) is certified to
    be absolutely irreducible by a reduction: for a place of the flat ring
    Z[a, t] / (M) to F_l (the t given random values, the a_j simple roots
    of the reduced moduli), if the reduction of (a unit multiple of) P
    has the degrees of P and is irreducible over F_{l^g}, g the gcd of the
    degrees of P, then P is absolutely irreducible. (A factorization over
    the algebraic closure of L would reduce, through a valuation ring
    dominating the place, to a factorization of the reduction over an
    extension of F_l with the same degrees, and the reduction, if
    irreducible over F_l with r absolute factors, splits over F_{l^r},
    r dividing g.) Returns 0 when no place among a few certifies it.
*/
#define TCA_MPOLY_MODULAR_TRIES 3
#define TCA_MPOLY_MODULAR_PLACES 200

static int
_modular_certificate(const gr_mpoly_t P, gr_mpoly_ctx_t Actx, gr_mpoly_flat_field_struct * FF, flint_rand_t state)
{
    slong n = FF->n, k = FF->k, r = FF->r, nz = n + k + r, g, try, places, i, j;
    slong * degs, * degs2;
    fmpz_mpoly_t PF, Mc;
    ulong * vals;
    int res = 0;

    if (P->length < 2)
        return 1;

    fmpz_mpoly_init(PF, FF->Z);
    fmpz_mpoly_init(Mc, FF->Z);
    vals = flint_malloc(FLINT_MAX(k + r, 1) * sizeof(ulong));
    degs = flint_malloc(2 * n * sizeof(slong));
    degs2 = degs + n;

    if (FF->flat(PF, P, Actx, FF) != GR_SUCCESS)
        goto cleanup;

    gr_mpoly_degrees_si(degs, P, Actx);
    g = gr_mpoly_total_degree_si(P, Actx);
    for (i = 0; i < n; i++)
        g = n_gcd(g, degs[i]);

    /* a place needs every M_j to have a simple root in F_l, which gets
       rare with several algebraic steps: the places are searched for
       (cheaply) apart from the tries, which count the factorizations */
    for (try = 0, places = 0; try < TCA_MPOLY_MODULAR_TRIES && !res &&
                                places < TCA_MPOLY_MODULAR_PLACES; places++)
    {
        ulong l = n_randprime(state, 24, 1);
        nmod_t mod;
        int ok = 1;

        nmod_init(&mod, l);

        /* the t (variables n + k, ...), then the a_1, ..., a_k */
        for (j = 0; j < r; j++)
            vals[k + j] = n_randint(state, l);
        for (j = 1; j <= k && ok; j++)
        {
            /* M_j at the values, as a polynomial in a_j (variable n + k - j) */
            nmod_poly_t m;
            nmod_poly_factor_t fr;
            slong t, var = n + k - j;
            ulong * e = flint_malloc(nz * sizeof(ulong));

            nmod_poly_init_mod(m, mod);
            nmod_poly_factor_init(fr);
            for (t = 0; t < FF->M[j - 1].length; t++)
            {
                ulong c;
                slong u;
                fmpz_mpoly_get_term_exp_ui(e, FF->M + j - 1, t, FF->Z);
                c = fmpz_get_nmod(FF->M[j - 1].coeffs + t, mod);
                for (u = n; u < nz && c != 0; u++)
                    if (u != var && e[u] != 0)
                        c = nmod_mul(c, nmod_pow_ui(vals[u - n], e[u], mod), mod);
                nmod_poly_set_coeff_ui(m, e[var], nmod_add(nmod_poly_get_coeff_ui(m, e[var]), c, mod));
            }
            ok = (nmod_poly_degree(m) == fmpz_mpoly_degree_si(FF->M + j - 1, var, FF->Z));
            if (ok)
            {
                nmod_poly_roots(fr, m, 1);
                ok = 0;
                for (t = 0; t < fr->num && !ok; t++)
                    if (fr->exp[t] == 1)
                    {
                        /* the root of x - r */
                        vals[var - n] = nmod_neg(nmod_poly_get_coeff_ui(fr->p + t, 0), mod);
                        ok = 1;
                    }
            }
            nmod_poly_factor_clear(fr);
            nmod_poly_clear(m);
            flint_free(e);
        }

        if (!ok)
            continue;
        try++;

        /* the reduction of P over F_{l^g} */
        {
            gr_ctx_t Fq;
            gr_mpoly_ctx_t Qctx;
            gr_mpoly_t Q;
            gr_mpoly_vec_t fac;
            fmpz_vec_t exp;
            gr_ptr c;
            ulong * e = flint_malloc(nz * sizeof(ulong));
            slong t;
            int status = GR_SUCCESS;

            gr_ctx_init_fq_nmod(Fq, l, g, "w");
            _gr_mpoly_ctx_init_same_monomials(Qctx, Fq, Actx);
            gr_mpoly_init(Q, Qctx);
            gr_mpoly_vec_init(fac, 0, Qctx);
            fmpz_vec_init(exp, 0);
            c = gr_heap_init(Fq);

            /* (PF is lex with the x first: the groups of one monomial in x) */
            for (t = 0; t < PF->length && status == GR_SUCCESS; )
            {
                slong t1;
                ulong v = 0;
                fmpz_mpoly_get_term_exp_ui(e, PF, t, FF->Z);
                fmpz_mpoly_zero(Mc, FF->Z);
                for (t1 = t; t1 < PF->length; t1++)
                {
                    ulong * e2 = flint_malloc(nz * sizeof(ulong));
                    int same;
                    fmpz_mpoly_get_term_exp_ui(e2, PF, t1, FF->Z);
                    same = (memcmp(e, e2, n * sizeof(ulong)) == 0);
                    flint_free(e2);
                    if (!same)
                        break;
                }
                for (i = t; i < t1; i++)
                {
                    fmpz_mpoly_t term;
                    fmpz_mpoly_init(term, FF->Z);
                    fmpz_mpoly_get_term(term, PF, i, FF->Z);
                    fmpz_mpoly_add(Mc, Mc, term, FF->Z);
                    fmpz_mpoly_clear(term, FF->Z);
                }
                v = _eval_mod(Mc, vals, n, nz, mod, FF->Z);
                if (v != 0)
                {
                    status |= gr_set_ui(c, v, Fq);
                    status |= gr_mpoly_push_term_scalar_ui(Q, c, e, Qctx);
                }
                t = t1;
            }
            gr_mpoly_sort_terms(Q, Qctx);
            status |= gr_mpoly_combine_like_terms(Q, Qctx);

            if (status == GR_SUCCESS)
            {
                gr_mpoly_degrees_si(degs2, Q, Qctx);
                ok = (gr_mpoly_total_degree_si(Q, Qctx) == gr_mpoly_total_degree_si(P, Actx));
                for (i = 0; i < n && ok; i++)
                    ok = (degs2[i] == degs[i]);
                if (ok && gr_mpoly_factor(c, fac, exp, Q, 0, Qctx) == GR_SUCCESS &&
                        fac->length == 1 && fmpz_is_one(exp->entries + 0))
                    res = 1;
            }

            gr_heap_clear(c, Fq);
            fmpz_vec_clear(exp);
            gr_mpoly_vec_clear(fac, Qctx);
            gr_mpoly_clear(Q, Qctx);
            gr_mpoly_ctx_clear(Qctx);
            gr_ctx_clear(Fq);
            flint_free(e);
        }
    }

cleanup:
    fmpz_mpoly_clear(PF, FF->Z);
    fmpz_mpoly_clear(Mc, FF->Z);
    flint_free(vals);
    flint_free(degs);
    return res;
}

/* the roots of q (squarefree), by the root finding of the field; for q a
   polynomial in x^d, as the d-th roots of the roots of the deflation
   (structured radicals) */
static int
_roots(gr_vec_t roots, const gr_poly_t q, gr_ctx_t ctx)
{
    slong i, k, d = 0, len = q->length;
    fmpz_vec_t mult;
    int status;

    fmpz_vec_init(mult, 0);
    for (i = 1; i < len; i++)
        if (_tca_is_zero(gr_poly_coeff_srcptr(q, i, ctx), ctx) != T_TRUE)
            d = n_gcd(d, i);

    if (d >= 2 && len >= 4)
    {
        gr_poly_t q1;
        gr_vec_t r1;
        tca_struct z, w;

        gr_poly_init(q1, ctx);
        gr_vec_init(r1, 0, ctx);
        _tca_init(&z, ctx);
        _tca_init(&w, ctx);
        status = GR_SUCCESS;
        for (i = 0; i < len && status == GR_SUCCESS; i += d)
            status = gr_poly_set_coeff_scalar(q1, i / d, gr_poly_coeff_srcptr(q, i, ctx), ctx);
        if (status == GR_SUCCESS)
            status = _tca_poly_roots(r1, mult, q1, 0, ctx);

        gr_vec_set_length(roots, 0, ctx);
        for (i = 0; i < r1->length && status == GR_SUCCESS; i++)
        {
            status = _tca_root_ui(&w, gr_vec_entry_ptr(r1, i, ctx), d, ctx);
            for (k = 0; k < d && status == GR_SUCCESS; k++)
            {
                if (k == 0)
                    status = gr_vec_append(roots, &w, ctx);
                else
                {
                    status = _tca_root_of_unity(&z, k, d, ctx);
                    status |= _tca_mul(&z, &z, &w, ctx);
                    status |= gr_vec_append(roots, &z, ctx);
                }
            }
        }
        _tca_clear(&z, ctx);
        _tca_clear(&w, ctx);
        gr_vec_clear(r1, ctx);
        gr_poly_clear(q1, ctx);
    }
    else
    {
        status = _tca_poly_roots(roots, mult, q, 0, ctx);
    }

    fmpz_vec_clear(mult);
    return status;
}

static int _absolute_full(gr_mpoly_vec_t Af, const gr_mpoly_t A, gr_mpoly_ctx_t Actx, int * stale, flint_rand_t state, slong depth, int partial);

/*
    Appends to Af the absolute factors of P (irreducible over the field L
    of U, canonical, in at least two variables).
*/
static int
_absolute_factors(gr_mpoly_vec_t Af, const gr_mpoly_t P, gr_mpoly_ctx_t Actx,
                    gr_tower_flat_struct * U, gr_mpoly_flat_field_struct * FF,
                    int * stale, flint_rand_t state, slong depth)
{
    gr_ctx_struct * ctx = GR_MPOLY_CCTX(Actx);
    slong i, j, n = GR_MPOLY_NVARS(Actx), v, dv, try, r;
    slong * degs, * c;
    gr_poly_t f, fd, g, q;
    gr_mpoly_ctx_t ctx1;
    gr_mpoly_t f1;
    gr_mpoly_vec_t qfac;
    int status = GR_SUCCESS, found = 0, irreducible = 0;

    degs = flint_malloc(n * sizeof(slong));
    c = flint_calloc(n, sizeof(slong));
    gr_mpoly_degrees_si(degs, P, Actx);
    for (v = -1, i = 0; i < n; i++)
        if (degs[i] > 0 && (v < 0 || degs[i] < degs[v]))
            v = i;
    dv = (v >= 0) ? degs[v] : 0;

    gr_poly_init(f, ctx);
    gr_poly_init(fd, ctx);
    gr_poly_init(g, ctx);
    gr_poly_init(q, ctx);
    gr_mpoly_ctx_init(ctx1, ctx, 1, ORD_LEX);
    gr_mpoly_init(f1, ctx1);
    gr_mpoly_vec_init(qfac, 0, ctx1);

    if (v < 0 || dv == 1 || _degree_gcd(P, Actx) == 1)
    {
        irreducible = 1;
        goto cleanup;
    }

    /* a certificate by a reduction modulo a prime */
    if (n >= 2 && _modular_certificate(P, Actx, FF, state))
    {
        irreducible = 1;
        goto cleanup;
    }

    /* a point where the fiber is squarefree of degree dv */
    for (try = 0; try < TCA_MPOLY_POINT_TRIES && status == GR_SUCCESS; try++)
    {
        slong R = 1 + try / 2;
        for (i = 0; i < n; i++)
            c[i] = (i == v) ? 0 : (slong) n_randint(state, 2 * R + 1) - R;

        status |= _fiber(f, P, v, c, Actx);
        if (status != GR_SUCCESS || f->length != dv + 1)
            continue;
        status |= gr_poly_derivative(fd, f, ctx);
        status |= gr_poly_gcd(g, f, fd, ctx);
        if (status != GR_SUCCESS || g->length != 1)
            continue;
        found = 1;
        break;
    }

    if (status == GR_SUCCESS && !found)
        status = GR_UNABLE;
    if (status != GR_SUCCESS)
        goto cleanup;

    /* an irreducible factor q of the fiber over L of least degree */
    {
        gr_mpoly_flat_field_struct FF1;

        status = _ff_init(&FF1, U, 1, stale, ctx);
        if (status == GR_SUCCESS)
        {
            status = _poly_to_mpoly1(f1, f, ctx1);
            status |= gr_mpoly_canonical_associate(f1, NULL, f1, ctx1);
            if (status == GR_SUCCESS)
                status = _gr_mpoly_factor_irred_flat(qfac, f1, ctx1, &FF1);
            _ff_clear(&FF1);
        }
        if (status != GR_SUCCESS)
            goto cleanup;

        for (j = -1, i = 0; i < qfac->length; i++)
            if (j < 0 || qfac->entries[i].length < qfac->entries[j].length ||
                    gr_mpoly_degree_si(qfac->entries + i, 0, ctx1) < gr_mpoly_degree_si(qfac->entries + j, 0, ctx1))
                j = i;
        if (j < 0 || gr_mpoly_degree_si(qfac->entries + j, 0, ctx1) <= 1)
        {
            /* a point of the fiber over L: P is absolutely irreducible */
            irreducible = 1;
            goto cleanup;
        }
        status = _mpoly1_to_poly(q, qfac->entries + j, ctx1);

        if (status != GR_SUCCESS)
            goto cleanup;
    }

    /* (the norms over L(b) have total degree [L(b) : Q(t)] deg(P)) */
    {
        slong D = q->length - 1;
        for (i = 1; i <= FF->k; i++)
            D *= fmpz_mpoly_degree_si(FF->M + i - 1, n + FF->k - i, FF->Z);
        if (!GR_TOWER_WITHIN(U->T, D * gr_mpoly_total_degree_si(P, Actx), GR_TOWER_OPT_MPOLY_SPLIT_DEGREE_LIMIT))
        {
            status = GR_UNABLE;
            goto cleanup;
        }
    }

    /* the factor of P over L(b) through (b, c), and its conjugates */
    {
        gr_tower_flat_struct * G;
        gr_mpoly_flat_field_struct FF2;
        gr_mpoly_vec_t Lfac;
        gr_vec_t roots;
        fmpz_vec_t rmult;
        tca_struct b, u;
        slong F_index = -1, start = Af->length, dF;
        slong * shift;

        gr_vec_init(roots, 0, ctx);
        _tca_init(&u, ctx);

        /* the roots of q, by the root finding of the field (which may
           find only some of them: those found are checked), before the
           extension (whose tower would serve to express them) */
        if (status == GR_SUCCESS && (_roots(roots, q, ctx) != GR_SUCCESS || roots->length != q->length - 1))
        {
            slong l, m = 0;
            for (l = 0; l < roots->length && status == GR_SUCCESS; l++)
            {
                status = gr_poly_evaluate(&u, q, gr_vec_entry_ptr(roots, l, ctx), ctx);
                if (status == GR_SUCCESS && _tca_is_zero(&u, ctx) == T_TRUE)
                    _tca_swap(gr_vec_entry_ptr(roots, m++, ctx), gr_vec_entry_ptr(roots, l, ctx), ctx);
            }
            gr_vec_set_length(roots, m, ctx);
        }

        G = (status == GR_SUCCESS) ? _extension(q, FF, ctx) : NULL;
        if (G == NULL || _ff_init(&FF2, G, n, stale, ctx) != GR_SUCCESS)
        {
            gr_vec_clear(roots, ctx);
            _tca_clear(&u, ctx);
            if (status == GR_SUCCESS)
                status = GR_UNABLE;
            goto cleanup;
        }

        gr_mpoly_vec_init(Lfac, 0, Actx);
        fmpz_vec_init(rmult, 0);
        _tca_init(&b, ctx);
        shift = flint_malloc((n + FF2.k + FF2.r) * sizeof(slong));

        _tca_set_gen(&b, G, G->T->length, ctx);

        status = _gr_mpoly_factor_irred_flat(Lfac, P, Actx, &FF2);


        for (i = 0; i < Lfac->length && status == GR_SUCCESS && F_index < 0; i++)
        {
            status |= _fiber(g, Lfac->entries + i, v, c, Actx);
            status |= gr_poly_evaluate(&u, g, &b, ctx);
            if (status == GR_SUCCESS && _tca_is_zero(&u, ctx) == T_TRUE)
                F_index = i;
        }
        if (status == GR_SUCCESS && F_index < 0)
            status = GR_UNABLE;

        dF = (F_index >= 0) ? gr_mpoly_degree_si(Lfac->entries + F_index, v, Actx) : 0;
        r = (dF > 0 && dv % dF == 0) ? dv / dF : 0;
        if (status == GR_SUCCESS && r == 0)
            status = GR_UNABLE;

        if (status == GR_SUCCESS && r == 1)
        {
            irreducible = 1;
        }
        else if (status == GR_SUCCESS)
        {
            fmpz_mpoly_t PG;
            _conj_arg a;

            fmpz_mpoly_init(PG, FF2.Z);
            status = FF2.flat(PG, Lfac->entries + F_index, Actx, &FF2);

            for (i = 0; i < n; i++)
                shift[i] = i;
            shift[n] = -1;
            for (i = n + 1; i < n + FF2.k + FF2.r; i++)
                shift[i] = i - 1;

            for (j = 0; j < roots->length && status == GR_SUCCESS && Af->length - start < r; j++)
            {
                gr_mpoly_struct * H;
                slong l;

                gr_mpoly_vec_fit_length(Af, Af->length + 1, Actx);
                H = Af->entries + Af->length;
                a.A = H;
                a.Actx = Actx;
                a.FF = FF;
                a.FF2 = &FF2;
                a.beta = gr_vec_entry_ptr(roots, j, ctx);
                a.shift = shift;
                status = gr_mpoly_zero(H, Actx);
                status |= _ff_groups(PG, &FF2, _conj_group, &a);
                gr_mpoly_sort_terms(H, Actx);
                status |= gr_mpoly_combine_like_terms(H, Actx);
                status |= gr_mpoly_canonical_associate(H, NULL, H, Actx);
                if (status != GR_SUCCESS)
                    break;
                if (gr_mpoly_degree_si(H, v, Actx) != dF)
                {
                    status = GR_UNABLE;
                    break;
                }
                for (l = start; l < Af->length; l++)
                {
                    truth_t eq = gr_mpoly_equal(Af->entries + l, H, Actx);
                    if (eq == T_UNKNOWN)
                        status = GR_UNABLE;
                    if (eq != T_FALSE)
                        break;
                }
                if (status == GR_SUCCESS && l == Af->length)
                    Af->length++;
            }

            /* when some conjugates are missing: the factor G itself (if
               none was found), and the cofactor of those found, factored
               in turn (or the last factor) */
            if (status == GR_SUCCESS && Af->length - start < r)
            {
                gr_mpoly_t Q;
                gr_mpoly_init(Q, Actx);

                if (Af->length == start)
                {
                    gr_mpoly_vec_fit_length(Af, Af->length + 1, Actx);
                    status = gr_mpoly_set(Af->entries + Af->length, Lfac->entries + F_index, Actx);
                    Af->length++;
                }

                status |= gr_mpoly_set(Q, P, Actx);
                for (j = start; j < Af->length && status == GR_SUCCESS; j++)
                    status = gr_mpoly_divides(Q, Q, Af->entries + j, Actx);

                if (status == GR_SUCCESS && r - (Af->length - start) == 1)
                {
                    gr_mpoly_vec_fit_length(Af, Af->length + 1, Actx);
                    status = gr_mpoly_canonical_associate(Af->entries + Af->length, NULL, Q, Actx);
                    Af->length++;
                }
                else if (status == GR_SUCCESS)
                {
                    slong start2 = Af->length;
                    status = _absolute_full(Af, Q, Actx, stale, state, depth + 1, 0);
                    if (status == GR_SUCCESS && Af->length - start2 != r - (start2 - start))
                        status = GR_UNABLE;
                }

                gr_mpoly_clear(Q, Actx);
            }

            if (status == GR_SUCCESS && Af->length - start != r)
                status = GR_UNABLE;

            fmpz_mpoly_clear(PG, FF2.Z);
        }

        flint_free(shift);
        _tca_clear(&b, ctx);
        _tca_clear(&u, ctx);
        gr_vec_clear(roots, ctx);
        fmpz_vec_clear(rmult);
        gr_mpoly_vec_clear(Lfac, Actx);
        _ff_clear(&FF2);
    }

cleanup:
    if (status == GR_SUCCESS && irreducible)
    {
        gr_mpoly_vec_fit_length(Af, Af->length + 1, Actx);
        status = gr_mpoly_set(Af->entries + Af->length, P, Actx);
        Af->length++;
    }

    gr_mpoly_vec_clear(qfac, ctx1);
    gr_mpoly_clear(f1, ctx1);
    gr_mpoly_ctx_clear(ctx1);
    gr_poly_clear(f, ctx);
    gr_poly_clear(fd, ctx);
    gr_poly_clear(g, ctx);
    gr_poly_clear(q, ctx);
    flint_free(degs);
    flint_free(c);
    return status;
}

/* whether g and f have the same monomials, and the enclosures zg of the
   coefficients of g overlap the conjugates of the enclosures zf of those
   of f */
static int
_conj_overlap(const gr_mpoly_t f, acb_srcptr zf, const gr_mpoly_t g, acb_srcptr zg, gr_mpoly_ctx_t Actx)
{
    slong i, n = GR_MPOLY_NVARS(Actx);
    ulong * e1, * e2;
    int ok = (f->length == g->length);
    acb_t t;

    e1 = flint_malloc(2 * n * sizeof(ulong));
    e2 = e1 + n;
    acb_init(t);
    for (i = 0; i < f->length && ok; i++)
    {
        gr_mpoly_get_term_exp_ui(e1, f, i, Actx);
        gr_mpoly_get_term_exp_ui(e2, g, i, Actx);
        ok = (memcmp(e1, e2, n * sizeof(ulong)) == 0);
        acb_conj(t, zf + i);
        ok = ok && acb_overlaps(t, zg + i);
    }
    acb_clear(t);
    flint_free(e1);
    return ok;
}

/*
    The factors over the real subfield: the absolute factors fixed by the
    complex conjugation, and the products of the others with their
    conjugates. The conjugate of each absolute factor is one of them,
    which is identified by the enclosures of the coefficients (the
    factors being distinct, the enclosures separate them at a high enough
    precision), so that no exact test of equality is needed.
*/
static int
_real_pairs(gr_mpoly_vec_t Af, gr_mpoly_ctx_t Actx)
{
    gr_ctx_struct * ctx = GR_MPOLY_CCTX(Actx);
    slong i, j, k, l, n = Af->length, sz = ctx->sizeof_elem, prec, num, cand;
    acb_ptr * z;
    slong * zlen;
    char * used;
    int status = GR_SUCCESS;

    used = flint_calloc(FLINT_MAX(n, 1), 1);
    z = flint_malloc(FLINT_MAX(n, 1) * sizeof(acb_ptr));
    zlen = flint_malloc(FLINT_MAX(n, 1) * sizeof(slong));
    for (i = 0; i < n; i++)
    {
        zlen[i] = FLINT_MAX(Af->entries[i].length, 1);
        z[i] = _acb_vec_init(zlen[i]);
    }

    for (i = k = 0; i < n && status == GR_SUCCESS; i++)
    {
        gr_mpoly_struct * f = Af->entries + i;

        if (used[i])
            continue;
        used[i] = 1;

        /* the conjugate of f among the unused factors (f itself included) */
        cand = -1;
        for (prec = 64; prec <= 8192 && status == GR_SUCCESS; prec *= 2)
        {
            for (j = i; j < n && status == GR_SUCCESS; j++)
                if (j == i || !used[j])
                    for (l = 0; l < Af->entries[j].length && status == GR_SUCCESS; l++)
                        status = _tca_get_acb_impl(z[j] + l, GR_ENTRY(Af->entries[j].coeffs, l, sz), prec, ctx);
            for (num = 0, j = i; j < n && status == GR_SUCCESS; j++)
                if ((j == i || !used[j]) && _conj_overlap(f, z[i], Af->entries + j, z[j], Actx))
                {
                    num++;
                    cand = j;
                }
            if (num == 1)
                break;
            cand = -1;
            if (num == 0)
                break;
        }

        if (status == GR_SUCCESS && cand < 0)
            status = GR_UNABLE;
        if (status != GR_SUCCESS)
            break;

        if (cand != i)
        {
            used[cand] = 1;
            status = gr_mpoly_mul(f, f, Af->entries + cand, Actx);
        }

        for (l = 0; l < f->length && status == GR_SUCCESS; l++)
            status = _tca_realify(GR_ENTRY(f->coeffs, l, sz), ctx);

        gr_mpoly_swap(Af->entries + k, f, Actx);
        k++;
    }

    for (i = 0; i < n; i++)
        _acb_vec_clear(z[i], zlen[i]);
    flint_free(z);
    flint_free(zlen);
    flint_free(used);
    Af->length = k;
    return status;
}

typedef struct
{
    int real;
    int stale;
    int partial;    /* GR_FACTOR_PARTIAL */
    int last;       /* the last attempt: no retry follows a stale tower */
}
_core_data;

/* appends to Af the absolute factors of A (squarefree and primitive in
   each variable): the factors over the field of the coefficients of A,
   each split absolutely. With partial set, a polynomial which cannot be
   split (a factor over that field which cannot be split absolutely, or
   A itself) is appended as it is, unless the tower became stale. */
static int
_absolute_full(gr_mpoly_vec_t Af, const gr_mpoly_t A, gr_mpoly_ctx_t Actx, int * stale, flint_rand_t state, slong depth, int partial)
{
    gr_ctx_struct * ctx = GR_MPOLY_CCTX(Actx);
    gr_tower_flat_struct * U;
    gr_mpoly_flat_field_struct FF;
    gr_mpoly_vec_t Lf;
    slong i, start = Af->length;
    int status;

    if (depth > GR_MPOLY_NVARS(Actx) + 8 + gr_mpoly_total_degree_si(A, Actx))
    {
        status = GR_UNABLE;
        goto unsplit;
    }

    U = _coeff_tower(A->coeffs, A->length, ctx);
    if (U == NULL)
    {
        status = GR_UNABLE;
        goto unsplit;
    }

    status = _ff_init(&FF, U, GR_MPOLY_NVARS(Actx), stale, ctx);
    if (status != GR_SUCCESS)
        goto unsplit;

    if (FF.k > 0)
    {
        slong D = 1;
        for (i = 1; i <= FF.k; i++)
            D *= fmpz_mpoly_degree_si(FF.M + i - 1, FF.n + FF.k - i, FF.Z);
        if (!GR_TOWER_WITHIN(U->T, D * gr_mpoly_total_degree_si(A, Actx), GR_TOWER_OPT_MPOLY_FACTOR_DEGREE_LIMIT))
        {
            _ff_clear(&FF);
            status = GR_UNABLE;
            goto unsplit;
        }
    }

    gr_mpoly_vec_init(Lf, 0, Actx);

    /* the factors over L, then each absolutely */
    status = _gr_mpoly_factor_irred_flat(Lf, A, Actx, &FF);
    for (i = 0; i < Lf->length && status == GR_SUCCESS; i++)
    {
        slong len = Af->length;

        status = _absolute_factors(Af, Lf->entries + i, Actx, U, &FF, stale, state, depth);

        if (status == GR_UNABLE && partial && !*stale)
        {
            gr_mpoly_vec_set_length(Af, len + 1, Actx);
            status = gr_mpoly_set(Af->entries + len, Lf->entries + i, Actx);
        }
    }

    gr_mpoly_vec_clear(Lf, Actx);
    _ff_clear(&FF);

unsplit:
    if (status == GR_UNABLE && partial && !*stale)
    {
        gr_mpoly_vec_set_length(Af, start + 1, Actx);
        status = gr_mpoly_set(Af->entries + start, A, Actx);
    }

    return status;
}

/* whether the transcendental generators of U are proven algebraically
   independent: by their status, or together by Schanuel's theorem */
int
_tca_tower_flat_independent(gr_tower_flat_struct * U)
{
    gr_tower_struct * T = U->T;
    int * mark;
    slong d;
    int res;

    for (d = 0; d < T->num_gens; d++)
        if (T->gens[d].kind != GR_TOWER_ALGEBRAIC && T->gens[d].status != GR_TOWER_STATUS_PROVEN)
            break;
    if (d == T->num_gens)
        return 1;

    mark = flint_malloc(sizeof(int) * T->num_gens);
    for (d = 0; d < T->num_gens; d++)
        mark[d] = 1;
    res = _gr_tower_schanuel_independent(mark, U);
    flint_free(mark);
    return res;
}

/*
    Whether the factor f, found irreducible (absolutely, or in the real
    field over the reals) by the formal arithmetic of the towers, is
    proven irreducible as a polynomial over the complex (or real) numbers.
    The formal field of a tower is isomorphic to the field of the numbers
    it represents when its algebraic steps are proven irreducible and its
    transcendental generators algebraically independent; the
    irreducibility of f over the algebraic closure of the formal field of
    its coefficients then holds for the numbers. Without the independence,
    a relation between the generators could make f reducible, except that
    a polynomial in one variable (over the complex field, of degree 1), of
    total degree 1, or of degree 1 in some variable whose coefficient is a
    number, is irreducible whatever the other coefficients, once the
    coefficients which make it so are proven nonzero.

    Only the tower U of the coefficients of f is tested, not the tower in
    which the factorization was computed: U is a subtower (with the
    generators in the definitions of its algebraic steps, and the steps
    proven irreducible), and the formal field K of U a subfield of the
    formal field L of the factorization. Irreducibility over the algebraic
    closure of L implies it over the algebraic closure of K, which is
    contained in it. When the transcendental generators of U are
    algebraically independent, K is isomorphic to the field of numbers it
    represents, and absolute irreducibility, which does not depend on the
    algebraically closed field containing K, holds over the complex
    numbers. In the real fields the isomorphism keeps the ordering (the
    signs are those of the numbers), and irreducibility over the real
    closure, absolute irreducibility or a product of two conjugate
    absolutely irreducible factors which are not real, holds over the
    reals in the same way. Relations among generators outside U do not
    matter: they do not change K.
*/
static int
_proven_irreducible(const gr_mpoly_t f, gr_mpoly_ctx_t Actx)
{
    gr_ctx_struct * ctx = GR_MPOLY_CCTX(Actx);
    slong n = GR_MPOLY_NVARS(Actx), i, v, nv, * degs, * e;
    gr_tower_flat_struct * U;
    int res = 0;

    degs = flint_malloc(2 * FLINT_MAX(n, 1) * sizeof(slong));
    e = degs + FLINT_MAX(n, 1);
    gr_mpoly_degrees_si(degs, f, Actx);

    for (nv = 0, i = 0; i < n; i++)
        nv += (degs[i] > 0);

    /* the shortcuts below rest on coefficients which are proven nonzero
       (a coefficient whose zero test is undecided may be zero, and f
       then reducible, as c x + y^2 - z^2 for c = 0) */
    if (gr_mpoly_total_degree_si(f, Actx) <= 1)
    {
        /* a linear form, nonconstant once one of its coefficients of
           degree 1 is proven nonzero */
        slong N = mpoly_words_per_exp(f->bits, GR_MPOLY_MCTX(Actx)), j, t;
        for (i = 0; i < f->length && !res; i++)
        {
            mpoly_get_monomial_si(e, f->exps + N * i, f->bits, GR_MPOLY_MCTX(Actx));
            for (t = 0, j = 0; j < n; j++)
                t += e[j];
            res = (t == 1 && gr_is_zero(GR_ENTRY(f->coeffs, i, ctx->sizeof_elem), ctx) == T_FALSE);
        }
        if (res)
            goto cleanup;
    }
    else if (nv <= 1)
    {
        /* one variable: the first term has the highest degree */
        if (gr_is_zero(f->coeffs, ctx) == T_FALSE)
        {
            res = 1;
            goto cleanup;
        }
    }

    /* degree 1 in x_v, the coefficient of x_v a number: x_v is the only
       monomial of f divisible by x_v */
    for (v = 0; v < n && !res; v++)
    {
        slong count = 0, total = 0, at = -1;

        if (degs[v] != 1)
            continue;

        for (i = 0; i < f->length; i++)
        {
            slong j, t = 0;
            mpoly_get_monomial_si(e, f->exps + mpoly_words_per_exp(f->bits, GR_MPOLY_MCTX(Actx)) * i,
                                    f->bits, GR_MPOLY_MCTX(Actx));
            for (j = 0; j < n; j++)
                t += e[j];
            if (e[v] == 1)
            {
                count++;
                total = t;
                at = i;
            }
        }
        res = (count == 1 && total == 1 &&
               gr_is_zero(GR_ENTRY(f->coeffs, at, ctx->sizeof_elem), ctx) == T_FALSE);
    }

    if (res)
        goto cleanup;

    U = _coeff_tower(f->coeffs, f->length, ctx);
    res = (U != NULL && _tca_tower_flat_independent(U));

cleanup:
    flint_free(degs);
    return res;
}

static int
_tca_mpoly_factor_core(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t Actx, void * data)
{
    _core_data * D = data;
    gr_ctx_struct * ctx = GR_MPOLY_CCTX(Actx);
    flint_rand_t state;
    slong i;
    int status;

    /* (the core holds the lock of the field; the reductions around it,
       and the univariate factorizations, are outermost operations, which
       in the real fields keep to the real subfield) */
    _tca_lock(ctx);
    flint_rand_init(state);

    /* in the unlimited mode, repeated with larger effort limits while
       they are hit; the partial results of GR_FACTOR_PARTIAL are then only
       taken once no limit stops the splitting */
    CA_RETRY_BEGIN
    gr_mpoly_vec_set_length(Af, 0, Actx);
    status = _absolute_full(Af, A, Actx, &D->stale, state, 0,
                                D->partial && !CA_UNLIMITED(ctx));
    CA_RETRY_END(status == GR_UNABLE && !D->stale)

    if (status == GR_SUCCESS && D->real)
        status = _real_pairs(Af, Actx);

    for (i = 0; i < Af->length && status == GR_SUCCESS; i++)
        status |= gr_mpoly_canonical_associate(Af->entries + i, NULL, Af->entries + i, Actx);

    /* by default, only factorizations proven irreducible are returned */
    for (i = 0; i < Af->length && status == GR_SUCCESS && !D->partial; i++)
        if (!_proven_irreducible(Af->entries + i, Actx))
            status = GR_UNABLE;

    /* with GR_FACTOR_PARTIAL, A unsplit rather than nothing (also when the
       tower became stale in the last attempt) */
    if (status == GR_UNABLE && D->partial && (!D->stale || D->last))
    {
        gr_mpoly_vec_set_length(Af, 1, Actx);
        status = gr_mpoly_canonical_associate(Af->entries, NULL, A, Actx);
    }

    flint_rand_clear(state);
    _tca_unlock(ctx);
    return status;
}

int
tca_mpoly_factor(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A,
                    int flags, gr_mpoly_ctx_t Actx)
{
    gr_ctx_struct * ctx = GR_MPOLY_CCTX(Actx);
    _core_data D;
    slong attempt;
    int status = GR_SUCCESS;

    D.real = (VIEW(ctx)->field_flags & TCA_REAL) != 0;
    D.partial = (flags & GR_FACTOR_PARTIAL) != 0;

    for (attempt = 0; attempt < TCA_MPOLY_ATTEMPTS; attempt++)
    {
        D.stale = 0;
        D.last = (attempt == TCA_MPOLY_ATTEMPTS - 1);
        status = _gr_mpoly_factor_reduce(c, fac, exp, A, Actx, _tca_mpoly_factor_core, &D);
        if (status != GR_UNABLE || !D.stale)
            break;
    }
    return status;
}

/*
    The factorization of a univariate polynomial by the same method (the
    fallback of tca_poly_factor when the root finding fails): the
    squarefree factorization, and the absolute factors of each squarefree
    factor as a polynomial in one variable (Trager's method over the field
    of the coefficients, and the extensions by the roots of its
    irreducible factors, whose conjugates are the roots found by the root
    finding where it succeeds, else found in turn over the extensions).
*/
int
_tca_poly_factor_absolute(gr_ptr c, gr_vec_t fac, fmpz_vec_t mult, const gr_poly_t poly, gr_ctx_t ctx)
{
    gr_ctx_t pctx;
    gr_mpoly_ctx_t ctx1;
    gr_poly_vec_t sqf;
    fmpz_vec_t sqexp;
    gr_mpoly_t A;
    gr_mpoly_vec_t Af;
    gr_poly_t g;
    gr_ptr lc;
    _core_data D;
    slong i, k, attempt;
    int status;

    if (poly->length == 0)
        return GR_DOMAIN;

    D.real = (VIEW(ctx)->field_flags & TCA_REAL) != 0;
    /* (the factors in one variable are proven irreducible in any case) */
    D.partial = 0;
    D.last = 0;

    gr_ctx_init_gr_poly(pctx, ctx);
    gr_mpoly_ctx_init(ctx1, ctx, 1, ORD_LEX);
    gr_poly_vec_init(sqf, 0, ctx);
    fmpz_vec_init(sqexp, 0);
    gr_mpoly_init(A, ctx1);
    gr_mpoly_vec_init(Af, 0, ctx1);
    gr_poly_init(g, ctx);
    lc = gr_heap_init(ctx);

    gr_vec_set_length(fac, 0, pctx);
    fmpz_vec_set_length(mult, 0);

    status = gr_poly_set_scalar(c, gr_poly_coeff_srcptr(poly, poly->length - 1, ctx), ctx);
    status |= gr_poly_factor_squarefree(lc, sqf, sqexp, poly, ctx);

    for (i = 0; i < sqf->length && status == GR_SUCCESS; i++)
    {
        gr_poly_struct * f = sqf->entries + i;

        if (f->length < 2)
            continue;

        status = _poly_to_mpoly1(A, f, ctx1);
        status |= gr_mpoly_canonical_associate(A, NULL, A, ctx1);

        for (attempt = 0; attempt < TCA_MPOLY_ATTEMPTS && status == GR_SUCCESS; attempt++)
        {
            D.stale = 0;
            gr_mpoly_vec_set_length(Af, 0, ctx1);
            status = _tca_mpoly_factor_core(Af, A, ctx1, &D);
            if (status == GR_SUCCESS)
                break;
            if (status == GR_UNABLE && D.stale)
                status = GR_SUCCESS;
        }
        if (status == GR_SUCCESS && attempt == TCA_MPOLY_ATTEMPTS)
            status = GR_UNABLE;

        for (k = 0; k < Af->length && status == GR_SUCCESS; k++)
        {
            status = _mpoly1_to_poly(g, Af->entries + k, ctx1);
            status |= gr_vec_append(fac, g, pctx);
            fmpz_vec_append(mult, sqexp->entries + i);
        }
    }

    gr_heap_clear(lc, ctx);
    gr_poly_clear(g, ctx);
    gr_mpoly_vec_clear(Af, ctx1);
    gr_mpoly_clear(A, ctx1);
    fmpz_vec_clear(sqexp);
    gr_poly_vec_clear(sqf, ctx);
    gr_mpoly_ctx_clear(ctx1);
    gr_ctx_clear(pctx);
    return status;
}

/* whether the coefficients are all rational */
static int
_tca_vec_rational(const tca_struct * v, slong len, gr_ctx_t ctx)
{
    slong i;
    for (i = 0; i < len; i++)
        if (!CA_IS_RATIONAL(v + i, CA_CTX(ctx)))
            return 0;
    return 1;
}

/* an upper bound for the degree [U : Q(t)] of the tower U of the
   coefficients, and the number of transcendental generators of the towers
   of the coefficients, before U is made (lock held): from their towers
   (at most 4 distinct ones); 0 if not found */
static slong
_tca_coeff_degree_bound(slong * r, const tca_struct * A, slong lenA, const tca_struct * B, slong lenB, gr_ctx_t ctx)
{
    gr_tower_flat_struct * F[4];
    slong i, j, nF = 0, D = 1;

    *r = 0;
    for (i = 0; i < lenA + lenB; i++)
    {
        const tca_struct * c = (i < lenA) ? A + i : B + (i - lenA);
        if (CA_IS_RATIONAL(c, CA_CTX(ctx)))
            continue;
        for (j = 0; j < nF; j++)
            if (F[j] == c->F)
                break;
        if (j == nF)
        {
            if (nF == 4)
                return 0;
            F[nF++] = c->F;
        }
    }

    for (j = 0; j < nF; j++)
    {
        slong d = gr_tower_degree(F[j]->T);
        if (d > WORD_MAX / 1024 / D)
            return 0;
        D *= d;
        *r += F[j]->T->num_trans;
    }

    return D;
}

/* the same for the multivariate gcd: the size cutoff of _gr_mpoly_gcd_flat
   over number fields */
static int
_tca_mpoly_gcd_small(const tca_struct * A, slong lenA, const tca_struct * B, slong lenB, gr_ctx_t ctx)
{
    slong D, r;

    D = _tca_coeff_degree_bound(&r, A, lenA, B, lenB, ctx);
    return D != 0 && r == 0 && !_gr_mpoly_gcd_flat_suits(D, lenA, lenB);
}

/*
    Gcds over the tca fields: modular (_gr_mpoly_gcd_flat) over the flat
    field of the tower of the coefficients. Its steps need not be proven
    irreducible: the images are taken over every factor of the reduced
    moduli, among which are those of the field of the numbers, their
    leading monomials must agree, and the result is checked by division
    over the tca field, so that it is the gcd over that field (when the
    factors disagree, the images are discarded and the generic algorithms
    are used in the end). The transcendental generator, whose values are
    sampled, must be proven independent of the others: otherwise a
    relation could make the gcd of the numbers larger than that of the
    formal field, which the images bound from above. Otherwise the
    generic algorithms, whose zero tests are decided (or fail).
*/
static int
_tca_gcd_core(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B,
            const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t Actx, void * data)
{
    gr_ctx_struct * ctx = GR_MPOLY_CCTX(Actx);
    gr_tower_flat_struct * U;
    gr_mpoly_flat_field_struct FF;
    int status = GR_UNABLE;

    /* (rational coefficients: the generic core, whose arithmetic takes
       the fast paths of the rational elements) */
    if (_tca_vec_rational(A->coeffs, A->length, ctx) && _tca_vec_rational(B->coeffs, B->length, ctx))
        return _gr_mpoly_gcd_core_default(G, Abar, Bbar, A, B, L, Actx, data);

    /* (the tower is referenced while in use: a tower made for the
       coefficients in which no element is left is then collected) */
    _tca_lock(ctx);
    U = _tca_mpoly_gcd_small(A->coeffs, A->length, B->coeffs, B->length, ctx) ? NULL :
            _coeff_tower2(A->coeffs, A->length, B->coeffs, B->length, 0, ctx);
    if (U != NULL)
    {
        _tca_ref(U);
        if (_gr_mpoly_flat_gcd_tower_suits(U->T->length, gr_tower_degree(U->T), A->length, B->length) &&
            _tca_tower_flat_independent(U) &&
            _ff_init_ext(&FF, U, GR_MPOLY_NVARS(Actx), NULL, ctx, 1) == GR_SUCCESS)
        {
            status = _gr_mpoly_gcd_flat(G, Abar, Bbar, A, B, Actx, &FF);
            _ff_clear(&FF);
        }
        _tca_unref(CA_CTX(ctx), U);
    }
    _tca_unlock(ctx);

    if (status == GR_UNABLE)
        status = _gr_mpoly_gcd_core_default(G, Abar, Bbar, A, B, L, Actx, data);

    return status;
}

int
tca_mpoly_gcd_cofactors(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t Actx)
{
    return _gr_mpoly_gcd_cofactors_reduce(G, Abar, Bbar, A, B, Actx, _tca_gcd_core, NULL);
}

/*
    The modular gcd is used over the tower U of the coefficients (D =
    [U : Q(t)], r transcendental generators) when D lenB (r = 0),
    respectively (D + 1) lenB (r = 1), exceeds these (measured crossovers
    with the subresultant algorithm over the tca field, whose dense
    arithmetic in number fields is fast for small polynomials: D = 2, 3, 4
    with r = 0, D = 1, 2 with r = 1); never for r >= 2.
*/
#define TCA_POLY_GCD_CUTOFF_0 48
#define TCA_POLY_GCD_CUTOFF_1 16

static int
_tca_poly_gcd_modular_suits(gr_tower_flat_struct * U, slong lenA, slong lenB)
{
    slong D = gr_tower_degree(U->T), r = U->T->num_trans;

    if (r >= 2)
        return 0;
    if (!_gr_mpoly_flat_gcd_tower_suits(U->T->length, D, lenA, lenB))
        return 0;
    if (!_gr_mpoly_flat_gcd_cutoffs)
        return 1;
    if (D > WORD_MAX / 4 / FLINT_MAX(lenB, 1))
        return 1;
    return (r == 0) ? (D * lenB > TCA_POLY_GCD_CUTOFF_0) : ((D + 1) * lenB > TCA_POLY_GCD_CUTOFF_1);
}

/* 1 if the subresultants are certainly preferred (lock held) */
static int
_tca_poly_gcd_small(const tca_struct * A, slong lenA, const tca_struct * B, slong lenB, gr_ctx_t ctx)
{
    slong D, r;

    if (lenB <= 2)
        return 1;
    if (!_gr_mpoly_flat_gcd_cutoffs)
        return 0;

    D = _tca_coeff_degree_bound(&r, A, lenA, B, lenB, ctx);
    if (D == 0 || D > WORD_MAX / 1024 / lenB)
        return 0;
    /* (r = 0 for the tower U when the towers of the coefficients have none;
       otherwise U has r >= 1 or the tighter cutoff holds) */
    return (r == 0) ? (D * lenB <= TCA_POLY_GCD_CUTOFF_0) : ((D + 1) * lenB <= TCA_POLY_GCD_CUTOFF_1);
}

int
_tca_poly_gcd(gr_ptr G, slong * lenG, gr_srcptr A, slong lenA, gr_srcptr B, slong lenB, gr_ctx_t ctx)
{
    int status = GR_UNABLE;

    /* (rational coefficients: the subresultants, with no tower) */
    if (lenB >= 2 && !(_tca_vec_rational(A, lenA, ctx) && _tca_vec_rational(B, lenB, ctx)))
    {
        gr_tower_flat_struct * U;
        gr_mpoly_flat_field_struct FF;

        _tca_lock(ctx);
        U = _tca_poly_gcd_small(A, lenA, B, lenB, ctx) ? NULL : _coeff_tower2(A, lenA, B, lenB, 0, ctx);
        if (U != NULL)
            _tca_ref(U);
        if (U != NULL && _tca_poly_gcd_modular_suits(U, lenA, lenB) &&
            _tca_tower_flat_independent(U) &&
            _ff_init_ext(&FF, U, 1, NULL, ctx, 1) == GR_SUCCESS)
        {
            gr_poly_t a, b, g;

            /* (shallow copies of the inputs) */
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
            _ff_clear(&FF);
        }
        if (U != NULL)
            _tca_unref(CA_CTX(ctx), U);
        _tca_unlock(ctx);
    }

    if (status == GR_UNABLE)
        status = _gr_poly_gcd_subresultant(G, lenG, A, lenA, B, lenB, ctx);

    return status;
}
