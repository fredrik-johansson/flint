/*
    Copyright (C) 2027 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Factorization over towers K_k / ... / K_1 / K_0 of simple algebraic
    extensions K_j = K_{j-1}[a_j] / (m_j) (gr_poly_quotient contexts, with
    irreducible monic moduli) of K_0 = Q or the rational function field
    Q(t_1, ..., t_r) (fmpz_mpoly_q). The computations over K_0 are done
    over Z: an element of K_k is a polynomial in a_k, ..., a_1 over K_0,
    which with its denominators cleared is a polynomial in a_k, ..., a_1,
    t_1, ..., t_r over Z ("flat"), and a polynomial A over K_k in
    x_1, ..., x_n becomes, up to a factor in K_0, a polynomial over Z in
    x, a, t. Over K_0 (k = 0), A is factored by fmpz_mpoly_factor, the
    factors in t alone being units. Over K_k (k >= 1), by Trager's
    method: for a shift theta = sum s_j a_j making the norm
    N = res_{a_1}(M_1, ... res_{a_k}(M_k, A(x_v - theta)) ...)
    (the flat moduli M_j) squarefree as a polynomial in x over K_0, the
    irreducible factors of A are gcd(A(x_v - theta), N_i)(x_v + theta) over
    K_k for the irreducible factors N_i of N (fmpz_mpoly_factor). The
    norm computed by iterated resultants is the norm of A from K_k to
    K_0 up to a factor in K_0 (the leading coefficients of the M_j being
    units), and the resultants are those of fmpz_mpoly (fast); the gcds
    are those of gr_mpoly over K_k.
*/

#include <string.h>
#include <stdlib.h>
#include "fmpz.h"
#include "fmpq.h"
#include "fmpz_vec.h"
#include "fmpz_mpoly.h"
#include "fmpz_mpoly_factor.h"
#include "fmpz_mpoly_q.h"
#include "mpoly.h"
#include "gr_vec.h"
#include "gr_generic.h"
#include "gr_poly.h"
#include "gr_mpoly.h"

#define TOWER_FACTOR_SHIFTS 16

/* the levels K[0], ..., K[k] of the tower of ctx (K[k] = ctx), or 0 if
   ctx is not such a tower: *k and *r (the number of variables of K_0) */
static int
_tower_levels(gr_ctx_struct ** K, slong * k, slong * r, gr_ctx_t ctx)
{
    gr_ctx_struct * L = ctx;
    slong j = 0;

    while (L->which_ring == GR_CTX_GR_POLY_QUOTIENT)
    {
        if (K != NULL)
            K[j] = L;
        j++;
        L = gr_poly_quotient_ctx_base(L);
    }

    if (L->which_ring == GR_CTX_FMPQ)
        *r = 0;
    else if (L->which_ring == GR_CTX_FMPZ_MPOLY_Q)
        *r = gr_ctx_fmpz_mpoly_q_mctx(L)->minfo->nvars;
    else
        return 0;

    *k = j;

    /* (K[0] first) */
    if (K != NULL)
    {
        slong i;
        for (i = 0; i < j / 2; i++)
            FLINT_SWAP(gr_ctx_struct *, K[i], K[j - 1 - i]);
        for (i = j; i >= 1; i--)
            K[i] = K[i - 1];
        K[0] = L;
    }

    return 1;
}

slong
_gr_mpoly_tower_depth(gr_ctx_t ctx)
{
    slong k, r;
    return _tower_levels(NULL, &k, &r, ctx) ? k : -1;
}

typedef gr_mpoly_flat_field_struct _tower_struct;

#define AVAR(T, j) ((T)->n + (T)->k - (j))

static int _flat_elem(fmpz_mpoly_t num, fmpz_mpoly_t den, gr_srcptr x, slong j, _tower_struct * T);
static int _flat_poly(fmpz_mpoly_t P, fmpz_mpoly_t den, const gr_poly_t p, slong var, slong j, _tower_struct * T);

/* L = lcm(L, d) */
static void
_lcm(fmpz_mpoly_t L, const fmpz_mpoly_t d, const fmpz_mpoly_ctx_t Z)
{
    fmpz_mpoly_t g, t;

    if (fmpz_mpoly_is_fmpz(d, Z) && fmpz_mpoly_is_fmpz(L, Z))
    {
        fmpz_t c;
        fmpz_init(c);
        fmpz_mpoly_get_fmpz(c, L, Z);
        if (fmpz_is_zero(c))
            fmpz_one(c);
        if (d->length > 0)
            fmpz_lcm(c, c, d->coeffs);
        fmpz_mpoly_set_fmpz(L, c, Z);
        fmpz_clear(c);
        return;
    }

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

static int _flat_mpoly(fmpz_mpoly_t P, const gr_mpoly_t A, gr_mpoly_ctx_t ctx, _tower_struct * T);
static int _unflat_mpoly(gr_mpoly_t A, gr_mpoly_ctx_t ctx, const fmpz_mpoly_t P, _tower_struct * T);

void
_gr_mpoly_flat_field_clear(gr_mpoly_flat_field_struct * T)
{
    slong j;
    for (j = 0; j < T->k; j++)
        fmpz_mpoly_clear(T->M + j, T->Z);
    flint_free(T->M);
    flint_free(T->K);
    flint_free(T->tmap);
    flint_free(T->tback);
    fmpz_mpoly_ctx_clear(T->Z);
    flint_free(T->Z);
}

/* the tower of ctx for polynomials in n variables; GR_UNABLE if ctx is not
   one (or a step is not known to be a field) */
static int
_flat_field_init(gr_mpoly_flat_field_struct * T, gr_ctx_t ctx, slong n, int require_field)
{
    slong j, i, k, r, nz;
    int status = GR_SUCCESS;

    if (!_tower_levels(NULL, &k, &r, ctx))
        return GR_UNABLE;
    if (require_field && k > 0 && gr_ctx_is_field(ctx) != T_TRUE)
        return GR_UNABLE;

    T->k = k;
    T->r = r;
    T->n = n;
    T->K = flint_malloc((k + 1) * sizeof(gr_ctx_struct *));
    _tower_levels(T->K, &k, &r, ctx);
    T->flat = _flat_mpoly;
    T->unflat = _unflat_mpoly;
    T->data = NULL;

    nz = n + k + r;
    T->Z = flint_malloc(sizeof(fmpz_mpoly_ctx_struct));
    fmpz_mpoly_ctx_init(T->Z, FLINT_MAX(nz, 1), ORD_LEX);
    T->tmap = flint_malloc(FLINT_MAX(r, 1) * sizeof(slong));
    T->tback = flint_malloc(FLINT_MAX(nz, 1) * sizeof(slong));
    for (i = 0; i < nz; i++)
        T->tback[i] = -1;
    for (i = 0; i < r; i++)
    {
        T->tmap[i] = n + k + i;
        T->tback[n + k + i] = i;
    }

    T->M = flint_malloc(FLINT_MAX(k, 1) * sizeof(fmpz_mpoly_struct));
    for (j = 0; j < k; j++)
        fmpz_mpoly_init(T->M + j, T->Z);

    for (j = 1; j <= k && status == GR_SUCCESS; j++)
    {
        fmpz_mpoly_t den;
        fmpz_mpoly_init(den, T->Z);
        status = _flat_poly(T->M + j - 1, den, gr_poly_quotient_ctx_modulus(T->K[j]), AVAR(T, j), j - 1, T);
        fmpz_mpoly_clear(den, T->Z);
    }

    if (status != GR_SUCCESS)
        _gr_mpoly_flat_field_clear(T);

    return status;
}

int
_gr_mpoly_flat_field_init(gr_mpoly_flat_field_struct * T, gr_ctx_t ctx, slong n)
{
    return _flat_field_init(T, ctx, n, 1);
}

/* (the steps need not be known to be fields: for algorithms whose results
   are checked in the ring) */
int
_gr_mpoly_flat_field_init_dynamic(gr_mpoly_flat_field_struct * T, gr_ctx_t ctx, slong n)
{
    return _flat_field_init(T, ctx, n, 0);
}

/* P / den = the polynomial p over K_j in the variable var of Z */
static int
_flat_poly(fmpz_mpoly_t P, fmpz_mpoly_t den, const gr_poly_t p, slong var, slong j, _tower_struct * T)
{
    gr_ctx_struct * Kj = T->K[j];
    slong e, len = p->length;
    fmpz_mpoly_struct * nums, * dens;
    fmpz_mpoly_t u, g;
    int status = GR_SUCCESS;

    nums = flint_malloc(FLINT_MAX(len, 1) * sizeof(fmpz_mpoly_struct));
    dens = flint_malloc(FLINT_MAX(len, 1) * sizeof(fmpz_mpoly_struct));
    fmpz_mpoly_init(u, T->Z);
    fmpz_mpoly_init(g, T->Z);

    fmpz_mpoly_one(den, T->Z);
    for (e = 0; e < len; e++)
    {
        fmpz_mpoly_init(nums + e, T->Z);
        fmpz_mpoly_init(dens + e, T->Z);
        if (status == GR_SUCCESS)
            status = _flat_elem(nums + e, dens + e, gr_poly_coeff_srcptr(p, e, Kj), j, T);
        if (status == GR_SUCCESS && nums[e].length > 0)
            _lcm(den, dens + e, T->Z);
    }

    fmpz_mpoly_zero(P, T->Z);
    fmpz_mpoly_gen(g, var, T->Z);
    for (e = 0; e < len && status == GR_SUCCESS; e++)
    {
        if (nums[e].length == 0)
            continue;
        fmpz_mpoly_divides(u, den, dens + e, T->Z);
        fmpz_mpoly_mul(u, u, nums + e, T->Z);
        if (e > 0)
        {
            fmpz_mpoly_t w;
            fmpz_mpoly_init(w, T->Z);
            fmpz_mpoly_pow_ui(w, g, e, T->Z);
            fmpz_mpoly_mul(u, u, w, T->Z);
            fmpz_mpoly_clear(w, T->Z);
        }
        fmpz_mpoly_add(P, P, u, T->Z);
    }

    for (e = 0; e < len; e++)
    {
        fmpz_mpoly_clear(nums + e, T->Z);
        fmpz_mpoly_clear(dens + e, T->Z);
    }
    flint_free(nums);
    flint_free(dens);
    fmpz_mpoly_clear(u, T->Z);
    fmpz_mpoly_clear(g, T->Z);
    return status;
}

/* num / den = x in K_j (den in the t alone, positive leading coefficient) */
static int
_flat_elem(fmpz_mpoly_t num, fmpz_mpoly_t den, gr_srcptr x, slong j, _tower_struct * T)
{
    if (j == 0)
    {
        if (T->K[0]->which_ring == GR_CTX_FMPQ)
        {
            fmpz_mpoly_set_fmpz(num, fmpq_numref((const fmpq *) x), T->Z);
            fmpz_mpoly_set_fmpz(den, fmpq_denref((const fmpq *) x), T->Z);
        }
        else
        {
            const fmpz_mpoly_q_struct * q = x;
            fmpz_mpoly_compose_fmpz_mpoly_gen(num, fmpz_mpoly_q_numref(q), T->tmap, gr_ctx_fmpz_mpoly_q_mctx(T->K[0]), T->Z);
            fmpz_mpoly_compose_fmpz_mpoly_gen(den, fmpz_mpoly_q_denref(q), T->tmap, gr_ctx_fmpz_mpoly_q_mctx(T->K[0]), T->Z);
            if (den->length > 0 && fmpz_sgn(den->coeffs) < 0)
            {
                fmpz_mpoly_neg(num, num, T->Z);
                fmpz_mpoly_neg(den, den, T->Z);
            }
        }
        return GR_SUCCESS;
    }
    else
    {
        gr_poly_t p;
        int status;
        gr_poly_init(p, T->K[j - 1]);
        status = gr_poly_quotient_get_poly(p, x, T->K[j]);
        if (status == GR_SUCCESS)
            status = _flat_poly(num, den, p, AVAR(T, j), j - 1, T);
        gr_poly_clear(p, T->K[j - 1]);
        return status;
    }
}

/* res in K_j = p (a polynomial in a_j, ..., a_1 and the t) */
int
_gr_mpoly_flat_field_unflat_elem(gr_ptr res, const fmpz_mpoly_struct * p, slong j, _tower_struct * T)
{
    if (j == 0)
    {
        if (T->K[0]->which_ring == GR_CTX_FMPQ)
        {
            if (!fmpz_mpoly_is_fmpz(p, T->Z))
                return GR_UNABLE;
            if (p->length == 0)
                fmpq_zero(res);
            else
                fmpq_set_fmpz(res, p->coeffs);
            return GR_SUCCESS;
        }
        else
        {
            fmpz_mpoly_q_struct * q = res;
            fmpz_mpoly_compose_fmpz_mpoly_gen(fmpz_mpoly_q_numref(q), p, T->tback, T->Z, gr_ctx_fmpz_mpoly_q_mctx(T->K[0]));
            fmpz_mpoly_one(fmpz_mpoly_q_denref(q), gr_ctx_fmpz_mpoly_q_mctx(T->K[0]));
            return GR_SUCCESS;
        }
    }
    else
    {
        gr_ctx_struct * B = T->K[j - 1];
        fmpz_mpoly_univar_t U;
        fmpz_mpoly_t c;
        gr_poly_t q;
        slong i;
        int status = GR_SUCCESS;

        fmpz_mpoly_univar_init(U, T->Z);
        fmpz_mpoly_init(c, T->Z);
        gr_poly_init(q, B);
        fmpz_mpoly_to_univar(U, p, AVAR(T, j), T->Z);
        for (i = 0; i < U->length && status == GR_SUCCESS; i++)
        {
            slong e = fmpz_get_si(U->exps + i);
            gr_poly_fit_length(q, e + 1, B);
            if (e + 1 > q->length)
            {
                slong l;
                for (l = q->length; l <= e; l++)
                    status |= gr_zero(gr_poly_coeff_ptr(q, l, B), B);
                _gr_poly_set_length(q, e + 1, B);
            }
            status |= _gr_mpoly_flat_field_unflat_elem(gr_poly_coeff_ptr(q, e, B), U->coeffs + i, j - 1, T);
        }
        _gr_poly_normalise(q, B);
        if (status == GR_SUCCESS)
            status = gr_poly_quotient_set_poly(res, q, T->K[j]);
        gr_poly_clear(q, B);
        fmpz_mpoly_clear(c, T->Z);
        fmpz_mpoly_univar_clear(U, T->Z);
        return status;
    }
}

/* P = D A over Z (D in K_0 clearing the denominators), A over K_k */
static int
_flat_mpoly(fmpz_mpoly_t P, const gr_mpoly_t A, gr_mpoly_ctx_t ctx, _tower_struct * T)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    slong i, l, n = T->n, nz = n + T->k + T->r, sz = K->sizeof_elem;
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
    fmpz_mpoly_init(D, T->Z);
    fmpz_mpoly_init(u, T->Z);

    fmpz_mpoly_one(D, T->Z);
    for (i = 0; i < A->length; i++)
    {
        fmpz_mpoly_init(nums + i, T->Z);
        fmpz_mpoly_init(dens + i, T->Z);
        if (status == GR_SUCCESS)
            status = _flat_elem(nums + i, dens + i, GR_ENTRY(A->coeffs, i, sz), T->k, T);
        if (status == GR_SUCCESS && nums[i].length > 0)
            _lcm(D, dens + i, T->Z);
    }

    fmpz_mpoly_zero(P, T->Z);
    for (i = 0; i < A->length && status == GR_SUCCESS; i++)
    {
        if (nums[i].length == 0)
            continue;
        fmpz_mpoly_divides(u, D, dens + i, T->Z);
        fmpz_mpoly_mul(u, u, nums + i, T->Z);
        gr_mpoly_get_term_exp_ui(e, A, i, ctx);
        for (l = 0; l < u->length; l++)
        {
            fmpz_mpoly_get_term_exp_ui(f, u, l, T->Z);
            memcpy(f, e, n * sizeof(ulong));
            fmpz_mpoly_push_term_fmpz_ui(P, u->coeffs + l, f, T->Z);
        }
    }
    fmpz_mpoly_sort_terms(P, T->Z);
    fmpz_mpoly_combine_like_terms(P, T->Z);

    for (i = 0; i < A->length; i++)
    {
        fmpz_mpoly_clear(nums + i, T->Z);
        fmpz_mpoly_clear(dens + i, T->Z);
    }
    flint_free(nums);
    flint_free(dens);
    flint_free(e);
    flint_free(f);
    fmpz_mpoly_clear(D, T->Z);
    fmpz_mpoly_clear(u, T->Z);
    return status;
}

/* A over K_k = P (a polynomial over Z in x, a, t; not made canonical) */
static int
_unflat_mpoly(gr_mpoly_t A, gr_mpoly_ctx_t ctx, const fmpz_mpoly_t P, _tower_struct * T)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    slong i, i0, l, n = T->n, nz = n + T->k + T->r;
    ulong * f, * e;
    fmpz_mpoly_t c;
    gr_ptr u;
    int status = GR_SUCCESS;

    f = flint_malloc(nz * sizeof(ulong));
    e = flint_malloc(FLINT_MAX(n, 1) * sizeof(ulong));
    fmpz_mpoly_init(c, T->Z);
    u = gr_heap_init(K);

    status |= gr_mpoly_zero(A, ctx);

    /* (lex with the x first: the terms of one monomial in x are consecutive) */
    for (i0 = 0; i0 < P->length && status == GR_SUCCESS; )
    {
        fmpz_mpoly_get_term_exp_ui(f, P, i0, T->Z);
        memcpy(e, f, n * sizeof(ulong));
        fmpz_mpoly_zero(c, T->Z);
        for (i = i0; i < P->length; i++)
        {
            fmpz_mpoly_get_term_exp_ui(f, P, i, T->Z);
            for (l = 0; l < n; l++)
                if (f[l] != e[l])
                    break;
            if (l < n)
                break;
            for (l = 0; l < n; l++)
                f[l] = 0;
            fmpz_mpoly_push_term_fmpz_ui(c, P->coeffs + i, f, T->Z);
        }
        i0 = i;

        status |= _gr_mpoly_flat_field_unflat_elem(u, c, T->k, T);
        if (status == GR_SUCCESS && gr_is_zero(u, K) != T_TRUE)
            status |= gr_mpoly_push_term_scalar_ui(A, u, e, ctx);
    }

    gr_mpoly_sort_terms(A, ctx);
    status |= gr_mpoly_combine_like_terms(A, ctx);

    gr_heap_clear(u, K);
    fmpz_mpoly_clear(c, T->Z);
    flint_free(f);
    flint_free(e);
    return status;
}

/* whether P involves some x */
static int
_has_x(const fmpz_mpoly_t P, _tower_struct * T)
{
    slong i;
    int res = 0;
    int * used = flint_malloc(FLINT_MAX(T->n + T->k + T->r, 1) * sizeof(int));
    fmpz_mpoly_used_vars(used, P, T->Z);
    for (i = 0; i < T->n; i++)
        res |= used[i];
    flint_free(used);
    return res;
}

/* the irreducible factors over K_0 of P (over Z): those involving some x,
   made monic over K_0, appended to Af, with multiplicities in exp
   (if exp is not NULL) */
static int
_factor_base(gr_mpoly_vec_t Af, fmpz_vec_t exp, const fmpz_mpoly_t P, gr_mpoly_ctx_t ctx, _tower_struct * T)
{
    fmpz_mpoly_factor_t f;
    slong i;
    int status = GR_SUCCESS;

    fmpz_mpoly_factor_init(f, T->Z);
    if (!fmpz_mpoly_factor(f, P, T->Z))
        status = GR_UNABLE;

    for (i = 0; i < f->num && status == GR_SUCCESS; i++)
    {
        gr_mpoly_struct * a;

        if (!_has_x(f->poly + i, T))
            continue;

        gr_mpoly_vec_fit_length(Af, Af->length + 1, ctx);
        a = Af->entries + Af->length;
        status |= T->unflat(a, ctx, f->poly + i, T);
        status |= gr_mpoly_canonical_associate(a, NULL, a, ctx);
        Af->length++;
        if (exp != NULL)
            fmpz_vec_append(exp, f->exp + i);
    }

    fmpz_mpoly_factor_clear(f, T->Z);
    return status;
}

/* the shifts tried: 0, then small combinations of the generators with
   growing coefficients (the norm is squarefree for all but finitely
   many shifts) */
static void
_shift_vec(slong * s, slong k, slong attempt)
{
    slong j, c;
    int nonzero = 0;

    if (attempt == 0)
    {
        for (j = 0; j < k; j++)
            s[j] = 0;
        return;
    }

    /* first multiples of the top generator alone (A_s stays sparse, and
       this suffices when the coefficients generate the field over the
       field below the top step) */
    if (attempt <= 3)
    {
        for (j = 0; j < k - 1; j++)
            s[j] = 0;
        s[k - 1] = (attempt == 1) ? 1 : ((attempt == 2) ? -1 : 2);
        return;
    }

    c = 1 + attempt / 4;
    for (j = 0; j < k; j++)
    {
        s[j] = ((attempt * (2 * j + 3) + j * j) % (2 * c + 1)) - c;
        nonzero |= (s[j] != 0);
    }
    if (!nonzero)
        s[k - 1] = 1;
}

/* Q = P(x_v + sign theta), theta = sum s_j a_j */
static void
_flat_shift(fmpz_mpoly_t Q, const fmpz_mpoly_t P, slong v, const slong * s, int sign, _tower_struct * T)
{
    slong i, nz = T->n + T->k + T->r;
    fmpz_mpoly_struct * V, ** C;
    fmpz_mpoly_t g;

    V = flint_malloc(nz * sizeof(fmpz_mpoly_struct));
    C = flint_malloc(nz * sizeof(fmpz_mpoly_struct *));
    fmpz_mpoly_init(g, T->Z);
    for (i = 0; i < nz; i++)
    {
        fmpz_mpoly_init(V + i, T->Z);
        fmpz_mpoly_gen(V + i, i, T->Z);
        C[i] = V + i;
    }
    for (i = 1; i <= T->k; i++)
    {
        fmpz_mpoly_gen(g, AVAR(T, i), T->Z);
        fmpz_mpoly_scalar_mul_si(g, g, sign * s[i - 1], T->Z);
        fmpz_mpoly_add(V + v, V + v, g, T->Z);
    }
    fmpz_mpoly_compose_fmpz_mpoly(g, P, C, T->Z, T->Z);
    fmpz_mpoly_swap(Q, g, T->Z);

    for (i = 0; i < nz; i++)
        fmpz_mpoly_clear(V + i, T->Z);
    flint_free(V);
    flint_free(C);
    fmpz_mpoly_clear(g, T->Z);
}

/* whether N is squarefree as a polynomial in x over K_0 (every factor of
   N with some x involving x_v) */
static int
_norm_squarefree(const fmpz_mpoly_t N, slong v, _tower_struct * T)
{
    fmpz_mpoly_t D, G;
    int res;

    fmpz_mpoly_init(D, T->Z);
    fmpz_mpoly_init(G, T->Z);
    fmpz_mpoly_derivative(D, N, v, T->Z);
    if (D->length == 0 || !fmpz_mpoly_gcd(G, N, D, T->Z))
        res = 0;
    else
        res = !_has_x(G, T);
    fmpz_mpoly_clear(D, T->Z);
    fmpz_mpoly_clear(G, T->Z);
    return res;
}

static int
_length_cmp(const void * a, const void * b)
{
    slong la = ((const fmpz_mpoly_struct *) a)->length;
    slong lb = ((const fmpz_mpoly_struct *) b)->length;
    return (la > lb) - (la < lb);
}

/*
    The irreducible factors over K_k of A (made canonical), A squarefree
    and primitive in each variable, in any number of variables (over K_0
    the factors of the flat polynomial, over K_k, k >= 1, Trager's method
    in a variable of least positive degree).
*/
int
_gr_mpoly_factor_irred_flat(gr_mpoly_vec_t Af, const gr_mpoly_t A, gr_mpoly_ctx_t ctx, gr_mpoly_flat_field_struct * T)
{
    slong i, v, n = GR_MPOLY_NVARS(ctx), k = T->k, attempt, dv;
    slong * degs, * s;
    fmpz_mpoly_t P, Ps, N;
    int status = GR_SUCCESS, done = 0;

    gr_mpoly_vec_set_length(Af, 0, ctx);

    if (A->length < 2)
    {
        gr_mpoly_vec_set_length(Af, 1, ctx);
        return gr_mpoly_canonical_associate(Af->entries + 0, NULL, A, ctx);
    }

    degs = flint_malloc(FLINT_MAX(n, 1) * sizeof(slong));
    gr_mpoly_degrees_si(degs, A, ctx);
    for (v = -1, i = 0; i < n; i++)
        if (degs[i] > 0 && (v < 0 || degs[i] < degs[v]))
            v = i;
    dv = (v >= 0) ? degs[v] : 0;
    flint_free(degs);

    if (v < 0 || (dv == 1 && n == 1))
    {
        gr_mpoly_vec_set_length(Af, 1, ctx);
        return gr_mpoly_canonical_associate(Af->entries + 0, NULL, A, ctx);
    }

    fmpz_mpoly_init(P, T->Z);
    fmpz_mpoly_init(Ps, T->Z);
    fmpz_mpoly_init(N, T->Z);
    s = flint_calloc(FLINT_MAX(k, 1), sizeof(slong));

    status = T->flat(P, A, ctx, T);

    if (status == GR_SUCCESS && k == 0)
    {
        status = _factor_base(Af, NULL, P, ctx, T);
        goto cleanup;
    }

    for (attempt = 0; attempt < TOWER_FACTOR_SHIFTS && status == GR_SUCCESS && !done; attempt++)
    {
        fmpz_mpoly_factor_t f;
        gr_mpoly_t As, G, H;
        slong j, total, nf;

        _shift_vec(s, k, attempt);
        _flat_shift(Ps, P, v, s, -1, T);

        /* the norm from K_k down to K_0 */
        fmpz_mpoly_set(N, Ps, T->Z);
        for (j = k; j >= 1 && status == GR_SUCCESS; j--)
            if (!fmpz_mpoly_resultant(N, T->M + j - 1, N, AVAR(T, j), T->Z))
                status = GR_UNABLE;
        if (status != GR_SUCCESS)
            break;

        if (!_norm_squarefree(N, v, T))
            continue;

        fmpz_mpoly_factor_init(f, T->Z);
        if (!fmpz_mpoly_factor(f, N, T->Z))
        {
            status = GR_UNABLE;
            fmpz_mpoly_factor_clear(f, T->Z);
            break;
        }

        /* the factors involving x, by increasing length */
        for (nf = 0, j = 0; j < f->num; j++)
            if (_has_x(f->poly + j, T))
                fmpz_mpoly_swap(f->poly + nf++, f->poly + j, T->Z);
        qsort(f->poly, nf, sizeof(fmpz_mpoly_struct), _length_cmp);

        done = 1;

        if (nf <= 1)
        {
            gr_mpoly_vec_set_length(Af, 1, ctx);
            status = gr_mpoly_canonical_associate(Af->entries + 0, NULL, A, ctx);
            fmpz_mpoly_factor_clear(f, T->Z);
            break;
        }

        gr_mpoly_init(As, ctx);
        gr_mpoly_init(G, ctx);
        gr_mpoly_init(H, ctx);

        /* gcd(A_s, N_i)(x_v + theta), each divided out of A_s, the last
           one the cofactor */
        status = T->unflat(As, ctx, Ps, T);
        total = 0;
        for (j = 0; j < nf && status == GR_SUCCESS; j++)
        {
            if (j == nf - 1)
            {
                status = gr_mpoly_set(G, As, ctx);
            }
            else
            {
                status = T->unflat(H, ctx, f->poly + j, T);
                /* (H reduced modulo A_s first: the norm factor has [K : K_0]
                   times the degree of the factor) */
                if (status == GR_SUCCESS)
                {
                    gr_mpoly_t Q;
                    gr_mpoly_init(Q, ctx);
                    status = gr_mpoly_divrem(Q, H, H, As, ctx);
                    gr_mpoly_clear(Q, ctx);
                }
                /* (modular, with the cofactor; otherwise by the
                   method of the field) */
                if (status == GR_SUCCESS)
                {
                    gr_mpoly_t Q;
                    gr_mpoly_init(Q, ctx);
                    status = _gr_mpoly_gcd_flat(G, Q, NULL, As, H, ctx, T);
                    if (status == GR_SUCCESS)
                    {
                        if (gr_mpoly_degree_si(G, v, ctx) >= 1)
                            gr_mpoly_swap(As, Q, ctx);
                    }
                    else if (status == GR_UNABLE)
                    {
                        status = gr_mpoly_gcd(G, As, H, ctx);
                        if (status == GR_SUCCESS && gr_mpoly_degree_si(G, v, ctx) >= 1)
                            status = gr_mpoly_divides(As, As, G, ctx);
                    }
                    gr_mpoly_clear(Q, ctx);
                }
            }

            if (status == GR_SUCCESS && gr_mpoly_degree_si(G, v, ctx) < 1)
                status = GR_UNABLE;   /* (not expected) */

            if (status == GR_SUCCESS)
            {
                status = T->flat(Ps, G, ctx, T);
                _flat_shift(Ps, Ps, v, s, 1, T);
                status |= T->unflat(H, ctx, Ps, T);
                status |= gr_mpoly_canonical_associate(H, NULL, H, ctx);
            }

            if (status == GR_SUCCESS)
            {
                total += gr_mpoly_degree_si(H, v, ctx);
                gr_mpoly_vec_fit_length(Af, Af->length + 1, ctx);
                gr_mpoly_swap(Af->entries + Af->length, H, ctx);
                Af->length++;
            }
        }

        if (status == GR_SUCCESS && total != dv)
            status = GR_UNABLE;

        gr_mpoly_clear(As, ctx);
        gr_mpoly_clear(G, ctx);
        gr_mpoly_clear(H, ctx);
        fmpz_mpoly_factor_clear(f, T->Z);
    }

    if (status == GR_SUCCESS && !done)
        status = GR_UNABLE;

cleanup:
    flint_free(s);
    fmpz_mpoly_clear(P, T->Z);
    fmpz_mpoly_clear(Ps, T->Z);
    fmpz_mpoly_clear(N, T->Z);
    return status;
}

int
_gr_mpoly_factor_irred_tower(gr_mpoly_vec_t Af, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    _tower_struct T;
    int status;

    status = _gr_mpoly_flat_field_init(&T, GR_MPOLY_CCTX(ctx), GR_MPOLY_NVARS(ctx));
    if (status != GR_SUCCESS)
        return status;
    status = _gr_mpoly_factor_irred_flat(Af, A, ctx, &T);
    _gr_mpoly_flat_field_clear(&T);
    return status;
}

int
_gr_mpoly_factor_core_tower(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx, void * FLINT_UNUSED(data))
{
    return _gr_mpoly_factor_irred_tower(Af, A, ctx);
}

/* over K_0: the factors of the flat polynomial, directly */
static int
_factor_base_full(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, gr_mpoly_ctx_t ctx, _tower_struct * T)
{
    gr_ctx_struct * K = GR_MPOLY_CCTX(ctx);
    fmpz_mpoly_t P;
    int status;

    gr_mpoly_vec_set_length(fac, 0, ctx);
    fmpz_vec_set_length(exp, 0);

    if (A->length == 0)
        return gr_zero(c, K);

    status = gr_set(c, A->coeffs, K);
    fmpz_mpoly_init(P, T->Z);
    status |= T->flat(P, A, ctx, T);
    if (status == GR_SUCCESS)
        status = _factor_base(fac, exp, P, ctx, T);
    fmpz_mpoly_clear(P, T->Z);
    return status;
}

int
gr_mpoly_factor_tower(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp,
                    const gr_mpoly_t A, int FLINT_UNUSED(flags), gr_mpoly_ctx_t ctx)
{
    _tower_struct T;
    int status;

    status = _gr_mpoly_flat_field_init(&T, GR_MPOLY_CCTX(ctx), GR_MPOLY_NVARS(ctx));
    if (status != GR_SUCCESS)
        return status;

    if (T.k == 0)
        status = _factor_base_full(c, fac, exp, A, ctx, &T);
    else
        status = _gr_mpoly_factor_reduce(c, fac, exp, A, ctx, _gr_mpoly_factor_core_tower, NULL);

    _gr_mpoly_flat_field_clear(&T);
    return status;
}

/* univariate: over K_0 directly, over K_k through the squarefree
   factorization and Trager's method in one variable */
int
gr_poly_factor_tower(gr_ptr c, gr_vec_t fac, fmpz_vec_t mult, const gr_poly_t F,
                    int FLINT_UNUSED(flags), gr_ctx_t K)
{
    gr_ctx_t Pol;
    gr_mpoly_ctx_t ctx;
    gr_poly_vec_t sqf;
    fmpz_vec_t sqexp, e;
    gr_mpoly_t A;
    gr_mpoly_vec_t Af;
    gr_ptr lc;
    slong i, j, k, sz = K->sizeof_elem;
    int status;

    if (F->length == 0)
        return GR_DOMAIN;
    if (_gr_mpoly_tower_depth(K) < 0)
        return GR_UNABLE;

    gr_ctx_init_gr_poly(Pol, K);
    gr_mpoly_ctx_init(ctx, K, 1, ORD_LEX);
    gr_poly_vec_init(sqf, 0, K);
    fmpz_vec_init(sqexp, 0);
    fmpz_vec_init(e, 0);
    gr_mpoly_init(A, ctx);
    gr_mpoly_vec_init(Af, 0, ctx);
    lc = gr_heap_init(K);

    gr_vec_set_length(fac, 0, Pol);
    fmpz_vec_set_length(mult, 0);
    status = gr_poly_set_scalar(c, GR_ENTRY(F->coeffs, F->length - 1, sz), K);

    if (_gr_mpoly_tower_depth(K) == 0)
    {
        /* (the polynomial as one in one variable, factored directly) */
        sqf->length = 0;
        gr_poly_vec_fit_length(sqf, 1, K);
        status |= gr_poly_set(sqf->entries + 0, F, K);
        sqf->length = 1;
        fmpz_vec_set_length(sqexp, 1);
        fmpz_one(sqexp->entries + 0);
    }
    else
    {
        status |= gr_poly_factor_squarefree(lc, sqf, sqexp, F, K);
    }

    for (i = 0; i < sqf->length && status == GR_SUCCESS; i++)
    {
        gr_poly_struct * f = sqf->entries + i;
        ulong ee;

        if (f->length < 2)
            continue;

        status |= gr_mpoly_zero(A, ctx);
        for (j = f->length - 1; j >= 0 && status == GR_SUCCESS; j--)
        {
            gr_srcptr fj = GR_ENTRY(f->coeffs, j, sz);
            if (gr_is_zero(fj, K) == T_TRUE)
                continue;
            ee = j;
            status |= gr_mpoly_push_term_scalar_ui(A, fj, &ee, ctx);
        }

        if (status != GR_SUCCESS)
            break;

        if (_gr_mpoly_tower_depth(K) == 0)
        {
            status = gr_mpoly_factor_tower(lc, Af, e, A, 0, ctx);
        }
        else
        {
            status = gr_mpoly_canonical_associate(A, NULL, A, ctx);
            fmpz_vec_set_length(e, 0);
            if (status == GR_SUCCESS)
                status = _gr_mpoly_factor_irred_tower(Af, A, ctx);
            for (k = 0; k < Af->length; k++)
                fmpz_vec_append(e, sqexp->entries + i);
        }

        for (k = 0; k < Af->length && status == GR_SUCCESS; k++)
        {
            gr_mpoly_struct * a = Af->entries + k;
            gr_poly_t g;
            slong t;

            gr_poly_init(g, K);
            for (t = 0; t < a->length && status == GR_SUCCESS; t++)
            {
                gr_mpoly_get_term_exp_ui(&ee, a, t, ctx);
                status |= gr_poly_set_coeff_scalar(g, ee, GR_ENTRY(a->coeffs, t, sz), K);
            }
            status |= gr_vec_append(fac, g, Pol);
            fmpz_vec_append(mult, e->entries + k);
            gr_poly_clear(g, K);
        }
    }

    gr_heap_clear(lc, K);
    gr_mpoly_vec_clear(Af, ctx);
    gr_mpoly_clear(A, ctx);
    fmpz_vec_clear(sqexp);
    fmpz_vec_clear(e);
    gr_poly_vec_clear(sqf, K);
    gr_mpoly_ctx_clear(ctx);
    gr_ctx_clear(Pol);

    return status;
}

/* the methods of the gr_poly_quotient rings: towers over Q or Q(t), and
   the generic versions otherwise (finite fields) */
int
_gr_poly_quotient_mpoly_factor(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp,
                    const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx)
{
    if (_gr_mpoly_tower_depth(GR_MPOLY_CCTX(ctx)) >= 0)
        return gr_mpoly_factor_tower(c, fac, exp, A, flags, ctx);
    return gr_mpoly_factor_generic(c, fac, exp, A, flags, ctx);
}

int
_gr_poly_quotient_poly_factor(gr_ptr c, gr_vec_t fac, fmpz_vec_t mult, const gr_poly_t F,
                    int flags, gr_ctx_t K)
{
    if (_gr_mpoly_tower_depth(K) >= 0)
        return gr_poly_factor_tower(c, fac, mult, F, flags, K);
    return gr_generic_poly_factor(c, fac, mult, F, flags, K);
}
