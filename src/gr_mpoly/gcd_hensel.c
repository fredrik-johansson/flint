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
    The GCD by Hensel lifting over a field K (after nmod_mpoly/gcd_hensel.c
    and nmod_mpoly_factor/mpoly_hlift.c, mpoly_pfrac.c), in any monomial
    order, with a main variable X = vars[0] and lifting variables
    vars[1], ..., vars[n]:

    with the contents in X removed and gamma = gcd(lc_X(A), lc_X(B)), find a
    point alpha with deg_X kept; a = A(alpha) = g abar, b = B(alpha) = g bbar
    in K[X]; take H = A, B or A + mu B with h = abar, bbar or abar + mu bbar
    prime to g; lift the factorization gamma H = (gamma-scaled g)(h) one
    variable at a time, imposing the leading coefficients gamma and lc_X(H);
    G = the primitive part of the lift of g, checked by division.
*/

#include "longlong.h"
#include "fmpz.h"
#include "mpoly.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mpoly.h"

/* helpers in the univariate form in var ********************************/

/* c = lc_var(A) (A nonzero), as a polynomial without var */
static int
_lc_var(gr_mpoly_t c, const gr_mpoly_t A, slong var, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_univar_t U;
    int status;

    gr_mpoly_univar_init(U, ctx);
    status = gr_mpoly_to_univar(U, A, var, ctx);
    if (status == GR_SUCCESS && U->length > 0)
        gr_mpoly_swap(c, U->coeffs + 0, ctx);
    else if (status == GR_SUCCESS)
        status = gr_mpoly_zero(c, ctx);
    gr_mpoly_univar_clear(U, ctx);
    return status;
}

/* c = the content of A in var (the gcd of its coefficients) */
static int
_content_var(gr_mpoly_t c, const gr_mpoly_t A, slong var, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_univar_t U;
    slong i;
    int status;

    gr_mpoly_univar_init(U, ctx);
    status = gr_mpoly_to_univar(U, A, var, ctx);
    status |= gr_mpoly_zero(c, ctx);
    for (i = 0; i < U->length && status == GR_SUCCESS; i++)
    {
        status |= gr_mpoly_gcd(c, c, U->coeffs + i, ctx);
        if (gr_mpoly_is_one(c, ctx) == T_TRUE)
            break;
    }
    gr_mpoly_univar_clear(U, ctx);
    return status;
}

/* R = A with its leading coefficient in var replaced by lc */
static int
_set_lc_var(gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t lc, slong var,
                                                        gr_mpoly_ctx_t ctx)
{
    gr_mpoly_univar_t U;
    int status;

    gr_mpoly_univar_init(U, ctx);
    status = gr_mpoly_to_univar(U, A, var, ctx);
    if (status == GR_SUCCESS && U->length > 0)
    {
        status |= gr_mpoly_set(U->coeffs + 0, lc, ctx);
        status |= gr_mpoly_from_univar(R, U, var, ctx);
    }
    gr_mpoly_univar_clear(U, ctx);
    return status;
}

/* sort perm (of the keys) in decreasing order, stably */
static void
_sort_keys_desc(slong * perm, slong * tmp, slong len, const ulong * keys,
                                        slong N, const ulong * cmpmask)
{
    slong width, i;

    for (width = 1; width < len; width *= 2)
    {
        for (i = 0; i < len; i += 2 * width)
        {
            slong a = i;
            slong b = FLINT_MIN(i + width, len);
            slong mid = b, right = FLINT_MIN(i + 2 * width, len);
            slong k = i;

            while (a < mid && b < right)
                tmp[k++] = mpoly_monomial_gt(keys + N * perm[b],
                            keys + N * perm[a], N, cmpmask) ? perm[b++] : perm[a++];
            while (a < mid)
                tmp[k++] = perm[a++];
            while (b < right)
                tmp[k++] = perm[b++];
        }

        for (i = 0; i < len; i++)
            perm[i] = tmp[i];
    }
}

/*
    The Taylor shift of the terms of a polynomial in var with
    coefficients in the other variables, by sorting: the terms (key_t, k_t)
    stand for coeff_t key_t var^(k_t), with keys of N words (bits <=
    FLINT_BITS). For each key the univariate polynomial sum_t coeff_t x^(k_t)
    (of length len, its k_t distinct) is shifted to sum_j c_j (x - c)^j,
    and c_j key goes to V[j] (in decreasing order of the keys) or, with
    out != NULL, c_j key var^j to out (unsorted).
*/
static int
_shift_terms(gr_mpoly_struct * V, gr_mpoly_t out, slong len, ulong * keys,
        const ulong * ks, gr_ptr coeffs, slong n, gr_srcptr c,
        flint_bitcnt_t bits, slong var, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong N = mpoly_words_per_exp(bits, mctx), sz = cctx->sizeof_elem;
    slong i, g, j;
    slong * perm, * tmp;
    ulong * cmpmask, * unit;
    gr_ptr p, q;
    int status = GR_SUCCESS;

    perm = flint_malloc(2 * n * sizeof(slong));
    tmp = perm + n;
    cmpmask = flint_malloc(2 * N * sizeof(ulong));
    unit = cmpmask + N;
    mpoly_get_cmpmask(cmpmask, N, bits, mctx);
    mpoly_gen_monomial_sp(unit, var, bits, mctx);
    for (i = 0; i < n; i++)
        perm[i] = i;
    _sort_keys_desc(perm, tmp, n, keys, N, cmpmask);

    GR_TMP_INIT_VEC(p, 2 * len, cctx);
    q = GR_ENTRY(p, len, sz);

    if (out == NULL)
        for (j = 0; j < len; j++)
        {
            gr_mpoly_fit_length_reset_bits(V + j, 1, bits, ctx);
            _gr_mpoly_set_length(V + j, 0, ctx);
        }
    else
    {
        gr_mpoly_fit_length_reset_bits(out, n, bits, ctx);
        _gr_mpoly_set_length(out, 0, ctx);
    }

    for (i = 0; i < n && status == GR_SUCCESS; i = g)
    {
        const ulong * key = keys + N * perm[i];

        for (g = i + 1; g < n && mpoly_monomial_equal(keys + N * perm[g], key, N); g++)
            ;

        status |= _gr_vec_zero(p, len, cctx);
        for (j = i; j < g; j++)
            status |= gr_set(GR_ENTRY(p, ks[perm[j]], sz), GR_ENTRY(coeffs, perm[j], sz), cctx);
        status |= _gr_poly_taylor_shift(q, p, len, c, cctx);

        for (j = 0; j < len; j++)
        {
            gr_mpoly_struct * W;
            gr_srcptr qj = GR_ENTRY(q, j, sz);

            if (gr_is_zero(qj, cctx) == T_TRUE)
                continue;
            W = (out == NULL) ? V + j : out;
            gr_mpoly_fit_length(W, W->length + 1, ctx);
            if (out == NULL)
                mpoly_monomial_set(W->exps + N * W->length, key, N);
            else
                mpoly_monomial_madd(W->exps + N * W->length, key, j, unit, N);
            status |= gr_set(GR_ENTRY(W->coeffs, W->length, sz), qj, cctx);
            W->length++;
        }
    }

    GR_TMP_CLEAR_VEC(p, 2 * len, cctx);
    flint_free(cmpmask);
    flint_free(perm);
    return status;
}

/*
    V[j] (j < len) = the coefficients of A in powers of (var - alpha),
    without var; GR_UNABLE if A has degree len or more in var.
*/
static int
_taylor(gr_mpoly_struct * V, slong len, const gr_mpoly_t A, slong var,
                                        gr_srcptr alpha, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_univar_t U;
    slong i, k, d;
    gr_mpoly_t t;
    int status;

    if (A->length > 0 && A->bits <= FLINT_BITS &&
            gr_is_zero(alpha, GR_MPOLY_CCTX(ctx)) != T_TRUE)
    {
        mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
        slong N = mpoly_words_per_exp(A->bits, mctx), off, sh;
        ulong mask = (-UWORD(1)) >> (FLINT_BITS - A->bits), * keys, * ks, * unit;

        status = GR_SUCCESS;
        keys = flint_malloc((N * A->length + A->length + N) * sizeof(ulong));
        ks = keys + N * A->length;
        unit = ks + A->length;
        mpoly_gen_monomial_offset_shift_sp(unit, &off, &sh, var, A->bits, mctx);
        d = 0;
        for (i = 0; i < A->length; i++)
        {
            ks[i] = (A->exps[N * i + off] >> sh) & mask;
            d = FLINT_MAX(d, (slong) ks[i]);
            mpoly_monomial_msub(keys + N * i, A->exps + N * i, ks[i], unit, N);
        }
        if (d >= len)
        {
            for (k = 0; k < len; k++)
                status |= gr_mpoly_zero(V + k, ctx);
            status = GR_UNABLE;
        }
        else
        {
            status = _shift_terms(V, NULL, d + 1, keys, ks, A->coeffs,
                                    A->length, alpha, A->bits, var, ctx);
            for (k = d + 1; k < len; k++)
                status |= gr_mpoly_zero(V + k, ctx);
        }
        flint_free(keys);
        return status;
    }

    gr_mpoly_univar_init(U, ctx);
    gr_mpoly_init(t, ctx);
    status = gr_mpoly_to_univar(U, A, var, ctx);

    for (k = 0; k < len; k++)
        status |= gr_mpoly_zero(V + k, ctx);

    if (status != GR_SUCCESS || U->length == 0)
        goto cleanup;

    d = fmpz_get_si(U->exps + 0);
    if (d >= len)
    {
        status = GR_UNABLE;
        goto cleanup;
    }

    for (i = 0; i < U->length; i++)
        gr_mpoly_swap(V + fmpz_get_si(U->exps + i), U->coeffs + i, ctx);

    /* the Taylor shift by alpha: repeated synthetic division */
    if (gr_is_zero(alpha, GR_MPOLY_CCTX(ctx)) == T_TRUE)
        goto cleanup;
    for (i = 0; i < d && status == GR_SUCCESS; i++)
        for (k = d - 1; k >= i; k--)
        {
            if (gr_mpoly_is_zero(V + k + 1, ctx) == T_TRUE)
                continue;
            status |= gr_mpoly_mul_scalar(t, V + k + 1, alpha, ctx);
            status |= gr_mpoly_add(V + k, V + k, t, ctx);
        }

cleanup:
    gr_mpoly_clear(t, ctx);
    gr_mpoly_univar_clear(U, ctx);
    return status;
}

/* A = sum_j V[j] (var - alpha)^j */
static int
_from_taylor(gr_mpoly_t A, const gr_mpoly_struct * V, slong len, slong var,
                                        gr_srcptr alpha, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_t xa, t;
    slong j;
    int status = GR_SUCCESS;

    if (gr_is_zero(alpha, GR_MPOLY_CCTX(ctx)) == T_TRUE)
    {
        /* A = sum_j V[j] var^j */
        gr_mpoly_univar_t U;
        slong k = 0;
        gr_mpoly_univar_init(U, ctx);
        gr_mpoly_univar_fit_length(U, len, ctx);
        for (j = len - 1; j >= 0; j--)
        {
            if (gr_mpoly_is_zero(V + j, ctx) == T_TRUE)
                continue;
            status |= gr_mpoly_set(U->coeffs + k, V + j, ctx);
            fmpz_set_si(U->exps + k, j);
            k++;
        }
        U->length = k;
        status |= gr_mpoly_from_univar(A, U, var, ctx);
        gr_mpoly_univar_clear(U, ctx);
        return status;
    }

    /* by sorting, when the exponents fit a word */
    {
        mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
        gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
        flint_bitcnt_t bits = 1 + FLINT_BIT_COUNT(FLINT_MAX(len - 1, 1));
        slong n = 0, N, i, m, sz = cctx->sizeof_elem;

        for (j = 0; j < len; j++)
        {
            bits = FLINT_MAX(bits, V[j].bits);
            n += V[j].length;
        }
        /* one more bit for the degree fields of key var^j */
        bits = mpoly_fix_bits(bits + 1, mctx);

        if (n == 0)
            return gr_mpoly_zero(A, ctx);

        if (bits <= FLINT_BITS)
        {
            ulong * keys, * ks;
            gr_ptr coeffs, c;

            N = mpoly_words_per_exp(bits, mctx);
            keys = flint_malloc((N + 1) * n * sizeof(ulong));
            ks = keys + N * n;
            coeffs = flint_malloc(n * sz);
            GR_TMP_INIT(c, cctx);

            /* the terms of all V[j], as shallow copies of the coefficients */
            i = 0;
            for (j = 0; j < len; j++)
            {
                if (V[j].length == 0)
                    continue;
                if (V[j].bits == bits)
                    memcpy(keys + N * i, V[j].exps, N * V[j].length * sizeof(ulong));
                else if (!mpoly_repack_monomials(keys + N * i, bits, V[j].exps,
                                                V[j].bits, V[j].length, mctx))
                    status = GR_UNABLE;
                memcpy(GR_ENTRY(coeffs, i, sz), V[j].coeffs, V[j].length * sz);
                for (m = 0; m < V[j].length; m++)
                    ks[i + m] = j;
                i += V[j].length;
            }

            status |= gr_neg(c, alpha, cctx);
            if (status == GR_SUCCESS)
            {
                gr_mpoly_init(t, ctx);
                status |= _shift_terms(NULL, t, len, keys, ks, coeffs, n, c, bits, var, ctx);
                gr_mpoly_sort_terms(t, ctx);
                gr_mpoly_swap(A, t, ctx);
                gr_mpoly_clear(t, ctx);
            }

            GR_TMP_CLEAR(c, cctx);
            flint_free(coeffs);
            flint_free(keys);
            return status;
        }
    }

    gr_mpoly_init(xa, ctx);
    gr_mpoly_init(t, ctx);
    status |= gr_mpoly_gen(xa, var, ctx);
    status |= gr_mpoly_set_scalar(t, alpha, ctx);
    status |= gr_mpoly_sub(xa, xa, t, ctx);
    status |= gr_mpoly_zero(t, ctx);
    for (j = len - 1; j >= 0 && status == GR_SUCCESS; j--)
    {
        status |= gr_mpoly_mul(t, t, xa, ctx);
        status |= gr_mpoly_add(t, t, V + j, ctx);
    }
    gr_mpoly_swap(A, t, ctx);
    gr_mpoly_clear(xa, ctx);
    gr_mpoly_clear(t, ctx);
    return status;
}

/* univariate conversions in X */
static int
_get_poly(gr_poly_t p, const gr_mpoly_t A, slong X, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, sz = cctx->sizeof_elem, d;
    int status = GR_SUCCESS;

    d = (A->length == 0) ? -1 : gr_mpoly_degree_si(A, X, ctx);
    gr_poly_fit_length(p, d + 1, cctx);
    status |= _gr_vec_zero(p->coeffs, d + 1, cctx);
    for (i = 0; i < A->length; i++)
    {
        slong e = mpoly_get_monomial_var_exp_si(A->exps + i *
                mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(ctx)), X, A->bits, GR_MPOLY_MCTX(ctx));
        status |= gr_add(GR_ENTRY(p->coeffs, e, sz), GR_ENTRY(p->coeffs, e, sz),
                                            GR_ENTRY(A->coeffs, i, sz), cctx);
    }
    _gr_poly_set_length(p, d + 1, cctx);
    _gr_poly_normalise(p, cctx);
    return status;
}

static int
_set_poly(gr_mpoly_t A, const gr_poly_t p, slong X, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, sz = cctx->sizeof_elem, nvars = GR_MPOLY_NVARS(ctx);
    ulong * e;
    int status = gr_mpoly_zero(A, ctx);

    e = flint_calloc(nvars, sizeof(ulong));
    for (i = p->length - 1; i >= 0; i--)
    {
        gr_srcptr c = GR_ENTRY(p->coeffs, i, sz);
        if (gr_is_zero(c, cctx) == T_TRUE)
            continue;
        e[X] = i;
        status |= gr_mpoly_push_term_scalar_ui(A, c, e, ctx);
    }
    flint_free(e);
    gr_mpoly_sort_terms(A, ctx);
    return status;
}

/* sums of many terms: a geobucket, level k holding at most 4^(k+1) terms */
#define GB_LEVELS 32

typedef struct
{
    gr_mpoly_struct p[GB_LEVELS];
    gr_mpoly_t t;
}
_gb_struct;

static void
_gb_init(_gb_struct * G, gr_mpoly_ctx_t ctx)
{
    slong k;
    for (k = 0; k < GB_LEVELS; k++)
        gr_mpoly_init(G->p + k, ctx);
    gr_mpoly_init(G->t, ctx);
}

static void
_gb_clear(_gb_struct * G, gr_mpoly_ctx_t ctx)
{
    slong k;
    for (k = 0; k < GB_LEVELS; k++)
        gr_mpoly_clear(G->p + k, ctx);
    gr_mpoly_clear(G->t, ctx);
}

static slong
_gb_level(slong len)
{
    slong k = 0;
    while (k < GB_LEVELS - 1 && len > (WORD(4) << (2 * k)))
        k++;
    return k;
}

/* G += A (subtract: G -= A); A is not changed */
static int
_gb_add(_gb_struct * G, gr_mpoly_t A, int subtract, gr_mpoly_ctx_t ctx)
{
    slong k = _gb_level(A->length);
    int status;

    if (subtract)
        status = gr_mpoly_sub(G->t, G->p + k, A, ctx);
    else
        status = gr_mpoly_add(G->t, G->p + k, A, ctx);
    gr_mpoly_swap(G->p + k, G->t, ctx);

    while (status == GR_SUCCESS && k < GB_LEVELS - 1 &&
                                    _gb_level(G->p[k].length) > k)
    {
        status |= gr_mpoly_add(G->t, G->p + k + 1, G->p + k, ctx);
        gr_mpoly_swap(G->p + k + 1, G->t, ctx);
        status |= gr_mpoly_zero(G->p + k, ctx);
        k++;
    }
    return status;
}

/* R = the sum, G emptied */
static int
_gb_empty(gr_mpoly_t R, _gb_struct * G, gr_mpoly_ctx_t ctx)
{
    slong k;
    int status = gr_mpoly_zero(R, ctx);

    for (k = 0; k < GB_LEVELS && status == GR_SUCCESS; k++)
    {
        if (G->p[k].length == 0)
            continue;
        status |= gr_mpoly_add(G->t, R, G->p + k, ctx);
        gr_mpoly_swap(R, G->t, ctx);
        status |= gr_mpoly_zero(G->p + k, ctx);
    }
    return status;
}

/* partial fractions for two factors *************************************/

/*
    For betas b0, b1 in X and vars[1..w] (prime to each other at the point),
    solves t = d0 b1 + d1 b0 with deg_X(d_i) < deg_X(b_i) and the degrees in
    vars[l] bounded by degs[l], level by level: at level l the expansion in
    (vars[l] - alpha[l - 1]).
*/
#define PFRAC_PREINV_MIN_DEG 32

typedef struct
{
    slong w;
    gr_mpoly_struct * mbetas;       /* (w + 1) * 2: betas at levels 0..w */
    gr_mpoly_struct * pcoeffs;      /* (w + 1) * 2 * (len): Taylor coefficients of the other beta */
    slong * plen;                   /* (w + 1) * 2 lengths */
    gr_poly_t dbeta[2];
    gr_poly_t inv[2];               /* inv_i b_(1-i) = 1 mod b_i */
    gr_poly_t binv[2];              /* 1 / rev(b_i) mod x^n, or empty */
    const slong * vars;
    gr_srcptr alpha;
    const slong * degs;
}
_pfrac_struct;

static int
_pfrac_init(_pfrac_struct * I, const gr_mpoly_struct * betas, slong w,
            const slong * vars, gr_srcptr alpha, const slong * degs, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, j, sz = cctx->sizeof_elem;
    gr_poly_t g;
    int status = GR_SUCCESS;

    I->w = w;
    I->vars = vars;
    I->alpha = alpha;
    I->degs = degs;
    I->mbetas = flint_malloc(2 * (w + 1) * sizeof(gr_mpoly_struct));
    I->plen = flint_calloc(2 * (w + 1), sizeof(slong));
    I->pcoeffs = NULL;
    for (i = 0; i < 2 * (w + 1); i++)
        gr_mpoly_init(I->mbetas + i, ctx);
    for (j = 0; j < 2; j++)
    {
        gr_poly_init(I->dbeta[j], cctx);
        gr_poly_init(I->inv[j], cctx);
        gr_poly_init(I->binv[j], cctx);
    }

    for (j = 0; j < 2; j++)
        status |= gr_mpoly_set(I->mbetas + 2 * w + j, betas + j, ctx);
    for (i = w - 1; i >= 0; i--)
        for (j = 0; j < 2; j++)
            status |= gr_mpoly_evaluate_one(I->mbetas + 2 * i + j,
                    I->mbetas + 2 * (i + 1) + j, vars[i + 1], GR_ENTRY(alpha, i, sz), ctx);

    /* the Taylor coefficients of the other beta at each level */
    {
        slong maxlen = 1;
        for (i = 1; i <= w; i++)
            maxlen = FLINT_MAX(maxlen, degs[i] + 1);
        I->pcoeffs = flint_malloc(2 * (w + 1) * maxlen * sizeof(gr_mpoly_struct));
        for (i = 0; i < 2 * (w + 1) * maxlen; i++)
            gr_mpoly_init(I->pcoeffs + i, ctx);
        for (i = 1; i <= w && status == GR_SUCCESS; i++)
            for (j = 0; j < 2; j++)
            {
                gr_mpoly_struct * P = I->pcoeffs + (2 * i + j) * maxlen;
                slong k;
                status |= _taylor(P, maxlen, I->mbetas + 2 * i + (1 - j), vars[i],
                                                    GR_ENTRY(alpha, i - 1, sz), ctx);
                for (k = maxlen; k > 0 && gr_mpoly_is_zero(P + k - 1, ctx) == T_TRUE; k--)
                    ;
                I->plen[2 * i + j] = k;
            }
        /* maxlen in plen[0], unused by level 0 */
        I->plen[0] = maxlen;
        if (status != GR_SUCCESS)
            return status;
    }

    /* the univariate inverses */
    gr_poly_init(g, cctx);
    for (j = 0; j < 2; j++)
        status |= _get_poly(I->dbeta[j], I->mbetas + j, vars[0], ctx);
    for (j = 0; j < 2 && status == GR_SUCCESS; j++)
    {
        gr_poly_t tmp;
        gr_poly_init(tmp, cctx);
        /* g = inv_j b_(1-j) + s b_j */
        status |= gr_poly_xgcd(g, I->inv[j], tmp, I->dbeta[1 - j], I->dbeta[j], cctx);
        if (status == GR_SUCCESS && (g->length != 1 || gr_is_one(g->coeffs, cctx) != T_TRUE))
            status = GR_UNABLE;
        gr_poly_clear(tmp, cctx);
    }

    /* for larger degrees, the inverses for the divisions of _pfrac, whose
       quotients have fewer than deg b0 + deg b1 terms */
    for (j = 0; j < 2 && status == GR_SUCCESS; j++)
    {
        slong n = I->dbeta[0]->length + I->dbeta[1]->length - 2;
        if (I->dbeta[j]->length - 1 < PFRAC_PREINV_MIN_DEG || n <= 0)
            continue;
        status |= gr_poly_reverse(g, I->dbeta[j], I->dbeta[j]->length, cctx);
        status |= gr_poly_inv_series(I->binv[j], g, n, cctx);
    }
    gr_poly_clear(g, cctx);

    return status;
}

static void
_pfrac_clear(_pfrac_struct * I, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, j, maxlen = I->plen[0];

    for (i = 0; i < 2 * (I->w + 1); i++)
        gr_mpoly_clear(I->mbetas + i, ctx);
    flint_free(I->mbetas);
    if (I->pcoeffs != NULL)
    {
        for (i = 0; i < 2 * (I->w + 1) * maxlen; i++)
            gr_mpoly_clear(I->pcoeffs + i, ctx);
        flint_free(I->pcoeffs);
    }
    flint_free(I->plen);
    for (j = 0; j < 2; j++)
    {
        gr_poly_clear(I->dbeta[j], cctx);
        gr_poly_clear(I->inv[j], cctx);
        gr_poly_clear(I->binv[j], cctx);
    }
}

/* r = t mod b, with the precomputed binv (if nonempty) */
static int
_rem_pre(gr_poly_t r, const gr_poly_t t, const gr_poly_t b, const gr_poly_t binv,
                                                    gr_poly_t q, gr_ctx_t cctx)
{
    slong lenQ = t->length - b->length + 1;
    int status;

    if (binv->length == 0 || lenQ <= 0 || lenQ > binv->length)
        return gr_poly_rem(r, t, b, cctx);

    gr_poly_fit_length(q, lenQ, cctx);
    gr_poly_fit_length(r, b->length - 1, cctx);
    status = _gr_poly_divrem_newton_n_preinv(q->coeffs, r->coeffs, t->coeffs,
                t->length, b->coeffs, b->length, binv->coeffs, binv->length, cctx);
    _gr_poly_set_length(r, b->length - 1, cctx);
    _gr_poly_normalise(r, cctx);
    return status;
}

/* the univariate step: d_j = t inv_j mod b_j, in X */
static int
_pfrac_univar(gr_poly_t d0, gr_poly_t d1, const gr_poly_t t,
                                    const _pfrac_struct * I, gr_ctx_t cctx)
{
    gr_poly_t q, u;
    gr_poly_struct * d[2];
    slong j;
    int status = GR_SUCCESS;

    /* the solution is exact only for deg t < deg b0 + deg b1 */
    if (t->length > I->dbeta[0]->length + I->dbeta[1]->length - 2)
        return GR_UNABLE;

    d[0] = d0;
    d[1] = d1;
    gr_poly_init(q, cctx);
    gr_poly_init(u, cctx);
    for (j = 0; j < 2 && status == GR_SUCCESS; j++)
    {
        status |= _rem_pre(d[j], t, I->dbeta[j], I->binv[j], q, cctx);
        status |= gr_poly_mul(q, d[j], I->inv[j], cctx);
        status |= _rem_pre(d[j], q, I->dbeta[j], I->binv[j], u, cctx);
    }
    gr_poly_clear(q, cctx);
    gr_poly_clear(u, cctx);
    return status;
}

/* d0, d1 with t = d0 b1 + d1 b0 at level l; GR_UNABLE if the degree
   bounds are exceeded */
static int
_pfrac(gr_mpoly_t d0, gr_mpoly_t d1, const gr_mpoly_t t, slong l,
                                    _pfrac_struct * I, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong sz = cctx->sizeof_elem, maxlen = I->plen[0];
    int status = GR_SUCCESS;
    gr_mpoly_struct * d[2];

    d[0] = d0;
    d[1] = d1;

    if (l == 0)
    {
        gr_poly_t tp, r[2];
        slong j;
        gr_poly_init(tp, cctx);
        gr_poly_init(r[0], cctx);
        gr_poly_init(r[1], cctx);
        status |= _get_poly(tp, t, I->vars[0], ctx);
        if (status == GR_SUCCESS)
            status = _pfrac_univar(r[0], r[1], tp, I, cctx);
        for (j = 0; j < 2 && status == GR_SUCCESS; j++)
            status |= _set_poly(d[j], r[j], I->vars[0], ctx);
        gr_poly_clear(tp, cctx);
        gr_poly_clear(r[0], cctx);
        gr_poly_clear(r[1], cctx);
        return status;
    }
    else
    {
        slong len = I->degs[l] + 1, k, j, i;
        gr_mpoly_struct * T, * D[2], * P[2];
        gr_mpoly_t s, u, nd0, nd1;
        _gb_struct GB;
        gr_srcptr a = GR_ENTRY(I->alpha, l - 1, sz);

        slong * nz, nnz = 0;

        T = flint_malloc(3 * len * sizeof(gr_mpoly_struct));
        nz = flint_malloc(len * sizeof(slong));
        D[0] = T + len;
        D[1] = D[0] + len;
        for (k = 0; k < 3 * len; k++)
            gr_mpoly_init(T + k, ctx);
        gr_mpoly_init(s, ctx);
        gr_mpoly_init(u, ctx);
        gr_mpoly_init(nd0, ctx);
        gr_mpoly_init(nd1, ctx);
        _gb_init(&GB, ctx);
        P[0] = I->pcoeffs + (2 * l + 0) * maxlen;
        P[1] = I->pcoeffs + (2 * l + 1) * maxlen;

        status |= _taylor(T, len, t, I->vars[l], a, ctx);

        for (k = 0; k < len && status == GR_SUCCESS; k++)
        {
            /* s = T_k - sum_{i < k} D_j[i] P_j[k - i] */
            status |= gr_mpoly_set(s, T + k, ctx);
            status |= _gb_add(&GB, s, 0, ctx);
            /* over the i < k where D[0][i] or D[1][i] is nonzero */
            for (i = 0; i < nnz; i++)
                for (j = 0; j < 2; j++)
                {
                    slong e = nz[i];
                    if (k - e >= I->plen[2 * l + j] || D[j][e].length == 0 ||
                            P[j][k - e].length == 0)
                        continue;
                    status |= gr_mpoly_mul(u, D[j] + e, P[j] + k - e, ctx);
                    status |= _gb_add(&GB, u, 1, ctx);
                }
            status |= _gb_empty(s, &GB, ctx);
            if (gr_mpoly_is_zero(s, ctx) == T_TRUE)
                continue;

            status |= _pfrac(nd0, nd1, s, l - 1, I, ctx);
            if (status != GR_SUCCESS)
                break;

            for (j = 0; j < 2; j++)
            {
                gr_mpoly_struct * nd = (j == 0) ? nd0 : nd1;
                if (gr_mpoly_is_zero(nd, ctx) == T_TRUE)
                    continue;
                if (k + I->plen[2 * l + j] - 1 > I->degs[l])
                {
                    status = GR_UNABLE;
                    break;
                }
                gr_mpoly_swap(D[j] + k, nd, ctx);
            }
            if (D[0][k].length != 0 || D[1][k].length != 0)
                nz[nnz++] = k;
        }

        if (status == GR_SUCCESS)
        {
            status |= _from_taylor(d0, D[0], len, I->vars[l], a, ctx);
            status |= _from_taylor(d1, D[1], len, I->vars[l], a, ctx);
        }

        for (k = 0; k < 3 * len; k++)
            gr_mpoly_clear(T + k, ctx);
        flint_free(T);
        flint_free(nz);
        gr_mpoly_clear(s, ctx);
        gr_mpoly_clear(u, ctx);
        gr_mpoly_clear(nd0, ctx);
        gr_mpoly_clear(nd1, ctx);
        _gb_clear(&GB, ctx);
        return status;
    }
}

/* sorted index lists of the nonzero Taylor coefficients */
static void
_insert_sorted(slong * L, slong * n, slong j)
{
    slong i = *n;
    while (i > 0 && L[i - 1] > j)
    {
        L[i] = L[i - 1];
        i--;
    }
    L[i] = j;
    (*n)++;
}

static void
_remove_sorted(slong * L, slong * n, slong j)
{
    slong i, k = 0;
    for (i = 0; i < *n; i++)
        if (L[i] != j)
            L[k++] = L[i];
    *n = k;
}

/*
    The lifting loop of _hlift2 for the first lifted variable (m = 1),
    whose Taylor coefficients B0[i], B1[i], Aq[i] are univariate in X:
    dense, the products (most of the time: as sparse products of dense
    univariate polynomials they took up to 85% of the gcd) by gr_poly_mul.
    Updates B0, B1 and the lengths *l0, *l1.
*/
static int
_hlift2_univar(gr_mpoly_struct * B0, gr_mpoly_struct * B1,
        const gr_mpoly_struct * Aq, slong len, slong * pl0, slong * pl1,
        slong deg, const _pfrac_struct * I, slong X, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, j, l0 = *pl0, l1 = *pl1;
    gr_poly_struct * P0, * P1;
    gr_poly_t t, u, d0, d1;
    int status = GR_SUCCESS;

    P0 = flint_malloc(2 * len * sizeof(gr_poly_struct));
    P1 = P0 + len;
    for (i = 0; i < 2 * len; i++)
        gr_poly_init(P0 + i, cctx);
    gr_poly_init(t, cctx);
    gr_poly_init(u, cctx);
    gr_poly_init(d0, cctx);
    gr_poly_init(d1, cctx);

    for (i = 0; i < l0; i++)
        status |= _get_poly(P0 + i, B0 + i, X, ctx);
    for (i = 0; i < l1; i++)
        status |= _get_poly(P1 + i, B1 + i, X, ctx);

    for (j = 1; j < len && status == GR_SUCCESS; j++)
    {
        /* t = A_j - sum_i B0[i] B1[j - i] */
        status |= _get_poly(t, Aq + j, X, ctx);
        for (i = FLINT_MAX(0, j - l1 + 1); i <= j && i < l0; i++)
        {
            if (P0[i].length == 0 || P1[j - i].length == 0)
                continue;
            status |= gr_poly_mul(u, P0 + i, P1 + j - i, cctx);
            status |= gr_poly_sub(t, t, u, cctx);
        }
        if (status != GR_SUCCESS || gr_poly_is_zero(t, cctx) == T_TRUE)
            continue;

        status |= _pfrac_univar(d0, d1, t, I, cctx);
        if (status != GR_SUCCESS)
            break;

        status |= gr_poly_add(P0 + j, P0 + j, d0, cctx);
        status |= gr_poly_add(P1 + j, P1 + j, d1, cctx);
        if (gr_poly_is_zero(P0 + j, cctx) != T_TRUE)
            l0 = FLINT_MAX(l0, j + 1);
        if (gr_poly_is_zero(P1 + j, cctx) != T_TRUE)
            l1 = FLINT_MAX(l1, j + 1);
        if ((l0 - 1) + (l1 - 1) > deg)
            status = GR_UNABLE;
    }

    if (status == GR_SUCCESS)
    {
        for (i = 0; i < l0; i++)
            status |= _set_poly(B0 + i, P0 + i, X, ctx);
        for (i = 0; i < l1; i++)
            status |= _set_poly(B1 + i, P1 + i, X, ctx);
        *pl0 = l0;
        *pl1 = l1;
    }

    for (i = 0; i < 2 * len; i++)
        gr_poly_clear(P0 + i, cctx);
    flint_free(P0);
    gr_poly_clear(t, cctx);
    gr_poly_clear(u, cctx);
    gr_poly_clear(d0, cctx);
    gr_poly_clear(d1, cctx);
    return status;
}

/*
    Lifts f0 f1 = A mod (vars[m] - alpha[m - 1]) to f0 f1 = A, the leading
    coefficients in X of f0, f1 being correct already; GR_UNABLE if that
    fails within the degree bound degs[m].
*/
static int
_hlift2(gr_mpoly_t f0, gr_mpoly_t f1, const gr_mpoly_t A, slong m,
        const slong * vars, gr_srcptr alpha, const slong * degs, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong len = degs[m] + 1, i, j, sz = cctx->sizeof_elem, l0, l1;
    gr_mpoly_struct * B0, * B1, * Aq, betas[2];
    gr_mpoly_t t, u, d0, d1;
    _gb_struct GB;
    _pfrac_struct I;
    gr_srcptr a = GR_ENTRY(alpha, m - 1, sz);
    int status = GR_SUCCESS, have_I = 0, dense;

    B0 = flint_malloc(3 * len * sizeof(gr_mpoly_struct));
    B1 = B0 + len;
    Aq = B1 + len;
    for (i = 0; i < 3 * len; i++)
        gr_mpoly_init(B0 + i, ctx);
    gr_mpoly_init(t, ctx);
    gr_mpoly_init(u, ctx);
    gr_mpoly_init(d0, ctx);
    gr_mpoly_init(d1, ctx);
    _gb_init(&GB, ctx);

    status |= _taylor(B0, len, f0, vars[m], a, ctx);
    status |= _taylor(B1, len, f1, vars[m], a, ctx);
    status |= _taylor(Aq, len, A, vars[m], a, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;

    betas[0] = B0[0];
    betas[1] = B1[0];
    status = _pfrac_init(&I, betas, m - 1, vars, alpha, degs, ctx);
    have_I = 1;
    if (status != GR_SUCCESS)
        goto cleanup;

    for (l0 = len; l0 > 0 && gr_mpoly_is_zero(B0 + l0 - 1, ctx) == T_TRUE; l0--) ;
    for (l1 = len; l1 > 0 && gr_mpoly_is_zero(B1 + l1 - 1, ctx) == T_TRUE; l1--) ;

    /* dense at a nonzero point, whose expansions are dense, or where the
       univariate factors B0[0], B1[0] fill a quarter of their lengths (at
       zero, sparse inputs stay sparse, where the heap products were up to
       1.2x faster) */
    dense = (m == 1 && (gr_is_zero(a, cctx) != T_TRUE ||
                4 * (B0[0].length + B1[0].length) >=
                    gr_mpoly_degree_si(B0, vars[0], ctx) +
                    gr_mpoly_degree_si(B1, vars[0], ctx) + 2));

    if (dense)
        status = _hlift2_univar(B0, B1, Aq, len, &l0, &l1, degs[m], &I, vars[0], ctx);

    /* the sparse loop, over the nonzero Taylor coefficients only (sparse
       inputs of high degree have few: the loop over all index pairs was
       1.7 times the time of the typed code at degree 32000) */
    if (!dense)
    {
        slong * nz0, * nz1, n0 = 0, n1 = 0, a0, k;

        nz0 = flint_malloc(2 * len * sizeof(slong));
        nz1 = nz0 + len;
        for (i = 0; i < l0; i++)
            if (B0[i].length != 0)
                nz0[n0++] = i;
        for (i = 0; i < l1; i++)
            if (B1[i].length != 0)
                nz1[n1++] = i;

        for (j = 1; j < len && status == GR_SUCCESS; j++)
        {
            /* t = A_j - sum_i B0[i] B1[j - i], over the shorter list */
            int any = (Aq[j].length != 0);
            status |= gr_mpoly_set(t, Aq + j, ctx);
            status |= _gb_add(&GB, t, 0, ctx);
            if (n0 <= n1)
            {
                for (a0 = 0; a0 < n0 && nz0[a0] <= j; a0++)
                {
                    k = j - nz0[a0];
                    if (k >= l1 || B1[k].length == 0)
                        continue;
                    status |= gr_mpoly_mul(u, B0 + nz0[a0], B1 + k, ctx);
                    status |= _gb_add(&GB, u, 1, ctx);
                    any = 1;
                }
            }
            else
            {
                for (a0 = 0; a0 < n1 && nz1[a0] <= j; a0++)
                {
                    k = j - nz1[a0];
                    if (k >= l0 || B0[k].length == 0)
                        continue;
                    status |= gr_mpoly_mul(u, B0 + k, B1 + nz1[a0], ctx);
                    status |= _gb_add(&GB, u, 1, ctx);
                    any = 1;
                }
            }
            status |= _gb_empty(t, &GB, ctx);
            if (!any || gr_mpoly_is_zero(t, ctx) == T_TRUE)
                continue;

            status |= _pfrac(d0, d1, t, m - 1, &I, ctx);
            if (status != GR_SUCCESS)
                break;

            /* B0[j], B1[j] may already be nonzero (from the Taylor
               expansion), then they are in the lists */
            {
                int was0 = (B0[j].length != 0 && j < l0), was1 = (B1[j].length != 0 && j < l1);
                status |= gr_mpoly_add(B0 + j, B0 + j, d0, ctx);
                status |= gr_mpoly_add(B1 + j, B1 + j, d1, ctx);
                if (gr_mpoly_is_zero(B0 + j, ctx) != T_TRUE)
                {
                    if (!was0)
                        _insert_sorted(nz0, &n0, j);
                    l0 = FLINT_MAX(l0, j + 1);
                }
                else if (was0)
                    _remove_sorted(nz0, &n0, j);
                if (gr_mpoly_is_zero(B1 + j, ctx) != T_TRUE)
                {
                    if (!was1)
                        _insert_sorted(nz1, &n1, j);
                    l1 = FLINT_MAX(l1, j + 1);
                }
                else if (was1)
                    _remove_sorted(nz1, &n1, j);
            }
            if ((l0 - 1) + (l1 - 1) > degs[m])
                status = GR_UNABLE;
        }

        flint_free(nz0);
    }

    /* the product has degree at most degs[m] (also when no correction
       was needed, the coefficients up to there vanishing): then exact */
    if (status == GR_SUCCESS && (l0 - 1) + (l1 - 1) > degs[m])
        status = GR_UNABLE;

    if (status == GR_SUCCESS)
    {
        status |= _from_taylor(f0, B0, l0, vars[m], a, ctx);
        status |= _from_taylor(f1, B1, l1, vars[m], a, ctx);
    }

cleanup:
    if (have_I)
        _pfrac_clear(&I, ctx);
    for (i = 0; i < 3 * len; i++)
        gr_mpoly_clear(B0 + i, ctx);
    flint_free(B0);
    gr_mpoly_clear(t, ctx);
    gr_mpoly_clear(u, ctx);
    gr_mpoly_clear(d0, ctx);
    gr_mpoly_clear(d1, ctx);
    _gb_clear(&GB, ctx);
    return status;
}

/* the driver *************************************************************/

#define HENSEL_ALPHA_TRIES 10

/* degrees above which the memory of the expansions (about 150 bytes per
   unit of degree) must be in proportion to the terms */
#define HENSEL_MAX_FREE_DEGREE (WORD(1) << 20)
#define HENSEL_MAX_DEGREE_PER_TERM 256
#define HENSEL_MU_TRIES 10

/*
    G = gcd(A, B) (with cofactors) for A, B primitive in X = vars[0] and
    with the variables vars[1..n] (all the others absent), over a field
    with random elements; GR_UNABLE where it fails.
*/
static int
_gcd_hensel_pp(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, const slong * vars, slong n,
            int only_zero, slong Xbound, gr_mpoly_ctx_t ctx)
{
    int which = 0;
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong sz = cctx->sizeof_elem, i, k, X = vars[0];
    slong Adeg, Bdeg, gdeg, Gdeg = (Xbound >= 0) ? Xbound : WORD_MAX, tries;
    gr_mpoly_struct * Aev, * Bev, * Hev, * Glc, * Hlc;
    gr_mpoly_t g, abar, bbar, hbar, t1, t2, H, F0, F1;
    gr_ptr alpha, mu, q;
    slong * degs;
    flint_rand_t state;
    int status = GR_SUCCESS, result = GR_UNABLE;

    flint_rand_init(state);
    GR_TMP_INIT_VEC(alpha, n, cctx);
    GR_TMP_INIT2(mu, q, cctx);
    Aev = flint_malloc(5 * (n + 1) * sizeof(gr_mpoly_struct));
    Bev = Aev + (n + 1);
    Hev = Bev + (n + 1);
    Glc = Hev + (n + 1);
    Hlc = Glc + (n + 1);
    for (i = 0; i < 5 * (n + 1); i++)
        gr_mpoly_init(Aev + i, ctx);
    gr_mpoly_init(g, ctx); gr_mpoly_init(abar, ctx); gr_mpoly_init(bbar, ctx);
    gr_mpoly_init(hbar, ctx); gr_mpoly_init(t1, ctx); gr_mpoly_init(t2, ctx);
    gr_mpoly_init(H, ctx); gr_mpoly_init(F0, ctx); gr_mpoly_init(F1, ctx);
    degs = flint_malloc((n + 1) * sizeof(slong));

    Adeg = gr_mpoly_degree_si(A, X, ctx);
    Bdeg = gr_mpoly_degree_si(B, X, ctx);

    for (tries = 0; tries < (only_zero ? 1 : HENSEL_ALPHA_TRIES) && status == GR_SUCCESS; tries++)
    {
        int lcok = 1;

        /* a point keeping deg_X: zero first, which keeps sparse inputs
           sparse in the expansions, then random (without a degree bound
           and with random points allowed, the image at zero only serves as
           the first witness of the degree, and the lift is at the second,
           random point) */
        for (i = 0; i < n; i++)
        {
            gr_ptr ai = GR_ENTRY(alpha, i, sz);
            if (tries == 0)
                status |= gr_zero(ai, cctx);
            else
            {
                status |= gr_randtest(ai, state, cctx);
                status |= gr_set_ui(q, n_randlimb(state), cctx);
                status |= gr_add(ai, ai, q, cctx);
            }
        }
        status |= gr_mpoly_set(Aev + n, A, ctx);
        status |= gr_mpoly_set(Bev + n, B, ctx);
        for (i = n - 1; i >= 0 && status == GR_SUCCESS; i--)
        {
            status |= gr_mpoly_evaluate_one(Aev + i, Aev + i + 1, vars[i + 1], GR_ENTRY(alpha, i, sz), ctx);
            status |= gr_mpoly_evaluate_one(Bev + i, Bev + i + 1, vars[i + 1], GR_ENTRY(alpha, i, sz), ctx);
            if (gr_mpoly_degree_si(Aev + i, X, ctx) != Adeg ||
                gr_mpoly_degree_si(Bev + i, X, ctx) != Bdeg)
                lcok = 0;
        }
        if (status != GR_SUCCESS)
            break;
        if (!lcok)
            continue;

        /* the univariate gcd */
        status |= gr_mpoly_gcd_cofactors(g, abar, bbar, Aev + 0, Bev + 0, ctx);
        if (status != GR_SUCCESS)
            break;
        gdeg = gr_mpoly_degree_si(g, X, ctx);

        if (gdeg == 0)
        {
            /* G is 1 */
            status |= gr_mpoly_set(Abar, A, ctx);
            status |= gr_mpoly_set(Bbar, B, ctx);
            status |= gr_mpoly_one(G, ctx);
            result = GR_SUCCESS;
            break;
        }
        /* an unlucky point gives too large a degree: the lifting or the
           final division fails then */
        if (gdeg > Gdeg)
            continue;
        /* a degree below the bound (or the least seen): lifted once a
           second point agrees, unless no other point is tried, as in the
           typed modules (a lift at an unlucky point, common over small
           fields, fails only late) */
        if (gdeg < Gdeg)
        {
            Gdeg = gdeg;
            if (!only_zero && tries + 1 < HENSEL_ALPHA_TRIES)
                continue;
        }

        if (gdeg == Adeg)
        {
            if (gr_mpoly_divides(Bbar, B, A, ctx) == GR_SUCCESS)
            {
                status |= gr_mpoly_set(G, A, ctx);
                status |= gr_mpoly_one(Abar, ctx);
                result = GR_SUCCESS;
                break;
            }
            continue;
        }
        if (gdeg == Bdeg)
        {
            if (gr_mpoly_divides(Abar, A, B, ctx) == GR_SUCCESS)
            {
                status |= gr_mpoly_set(G, B, ctx);
                status |= gr_mpoly_one(Bbar, ctx);
                result = GR_SUCCESS;
                break;
            }
            continue;
        }

        /* H = A + mu B with h = abar + mu bbar prime to g */
        {
            int found = 0, m;
            for (m = 0; m < HENSEL_MU_TRIES && !found && status == GR_SUCCESS; m++)
            {
                if (m == 0)
                    status |= gr_zero(mu, cctx);
                else if (m == 1)
                    status |= gr_one(mu, cctx);       /* (mu = infinity: H = B, below) */
                else
                {
                    status |= gr_randtest_not_zero(mu, state, cctx);
                }

                if (m == 1)
                    status |= gr_mpoly_set(hbar, bbar, ctx);
                else
                {
                    status |= gr_mpoly_mul_scalar(hbar, bbar, mu, ctx);
                    status |= gr_mpoly_add(hbar, hbar, abar, ctx);
                }
                if (gr_mpoly_degree_si(hbar, X, ctx) !=
                        ((m == 0) ? Adeg : (m == 1) ? Bdeg : FLINT_MAX(Adeg, Bdeg)) - gdeg)
                    continue;
                status |= gr_mpoly_gcd(t1, hbar, g, ctx);
                if (status == GR_SUCCESS && gr_mpoly_is_one(t1, ctx) == T_TRUE)
                {
                    found = 1;
                    which = m;
                    if (m == 0)
                        status |= gr_mpoly_set(H, A, ctx);
                    else if (m == 1)
                        status |= gr_mpoly_set(H, B, ctx);
                    else
                    {
                        status |= gr_mpoly_mul_scalar(H, B, mu, ctx);
                        status |= gr_mpoly_add(H, H, A, ctx);
                    }
                }
            }
            if (status != GR_SUCCESS)
                break;
            if (!found)
                continue;
        }

        /* gamma = gcd of the leading coefficients; gamma H */
        status |= _lc_var(t1, A, X, ctx);
        status |= _lc_var(t2, B, X, ctx);
        status |= gr_mpoly_gcd(Glc + n, t1, t2, ctx);
        status |= _lc_var(Hlc + n, H, X, ctx);
        if (gr_mpoly_is_one(Glc + n, ctx) != T_TRUE)
            status |= gr_mpoly_mul(H, H, Glc + n, ctx);
        status |= gr_mpoly_set(Hev + n, H, ctx);
        for (i = n - 1; i >= 0 && status == GR_SUCCESS; i--)
        {
            gr_srcptr ai = GR_ENTRY(alpha, i, sz);
            status |= gr_mpoly_evaluate_one(Hev + i, Hev + i + 1, vars[i + 1], ai, ctx);
            status |= gr_mpoly_evaluate_one(Glc + i, Glc + i + 1, vars[i + 1], ai, ctx);
            status |= gr_mpoly_evaluate_one(Hlc + i, Hlc + i + 1, vars[i + 1], ai, ctx);
            if (gr_mpoly_is_zero(Glc + i, ctx) == T_TRUE || gr_mpoly_is_zero(Hlc + i, ctx) == T_TRUE)
                lcok = 0;
        }
        if (status != GR_SUCCESS)
            break;
        if (!lcok)
            continue;

        for (i = 0; i <= n; i++)
            degs[i] = gr_mpoly_degree_si(H, vars[i], ctx);

        /* the univariate factors with the leading coefficients imposed */
        status |= _lc_var(t1, g, X, ctx);
        status |= gr_div(q, Glc[0].coeffs, t1->coeffs, cctx);
        status |= gr_mpoly_mul_scalar(F0, g, q, ctx);
        status |= _lc_var(t1, hbar, X, ctx);
        status |= gr_div(q, Hlc[0].coeffs, t1->coeffs, cctx);
        status |= gr_mpoly_mul_scalar(F1, hbar, q, ctx);
        if (status != GR_SUCCESS)
            break;

        for (k = 1; k <= n && status == GR_SUCCESS; k++)
        {
            status |= _set_lc_var(F0, F0, Glc + k, X, ctx);
            status |= _set_lc_var(F1, F1, Hlc + k, X, ctx);
            if (status != GR_SUCCESS)
                break;
            status = _hlift2(F0, F1, Hev + k, k, vars, alpha, degs, ctx);
        }
        if (status == GR_UNABLE)
        {
            status = GR_SUCCESS;
            continue;
        }
        if (status != GR_SUCCESS)
            break;

        /* G = pp(F0), checked by division */
        status |= _content_var(t1, F0, X, ctx);
        if (status != GR_SUCCESS || gr_mpoly_divides(G, F0, t1, ctx) != GR_SUCCESS)
        {
            status = GR_SUCCESS;
            continue;
        }
        /* the lift is exact: F0 F1 = gamma H, so with H = A or B its
           cofactor is F1 / lc_X(G) (lc_X(G) = gamma / content), and only
           the other input needs dividing, as in the typed modules */
        if (which == 0 || which == 1)
        {
            int ok;
            status |= _lc_var(t1, G, X, ctx);
            if (status != GR_SUCCESS)
                break;
            if (which == 0)
                ok = gr_mpoly_divides(Abar, F1, t1, ctx) == GR_SUCCESS &&
                     gr_mpoly_divides(Bbar, B, G, ctx) == GR_SUCCESS;
            else
                ok = gr_mpoly_divides(Bbar, F1, t1, ctx) == GR_SUCCESS &&
                     gr_mpoly_divides(Abar, A, G, ctx) == GR_SUCCESS;
            if (ok)
            {
                result = GR_SUCCESS;
                break;
            }
        }
        else if (gr_mpoly_divides(Abar, A, G, ctx) == GR_SUCCESS &&
            gr_mpoly_divides(Bbar, B, G, ctx) == GR_SUCCESS)
        {
            result = GR_SUCCESS;
            break;
        }
    }

    for (i = 0; i < 5 * (n + 1); i++)
        gr_mpoly_clear(Aev + i, ctx);
    flint_free(Aev);
    gr_mpoly_clear(g, ctx); gr_mpoly_clear(abar, ctx); gr_mpoly_clear(bbar, ctx);
    gr_mpoly_clear(hbar, ctx); gr_mpoly_clear(t1, ctx); gr_mpoly_clear(t2, ctx);
    gr_mpoly_clear(H, ctx); gr_mpoly_clear(F0, ctx); gr_mpoly_clear(F1, ctx);
    flint_free(degs);
    GR_TMP_CLEAR2(mu, q, cctx);
    GR_TMP_CLEAR_VEC(alpha, n, cctx);
    flint_rand_clear(state);

    return (status != GR_SUCCESS) ? status : result;
}

/*
    The gcd by Hensel lifting over a field with enough random elements,
    for A and B with the same variables present (at least two); the main
    variable X is the one of smallest degree (the univariate partial
    fractions in X, which every lifting step solves, then cost the least:
    on sparse bivariate inputs of degrees 400 the largest degree took up to
    50 times as long), the others lifted in order of increasing degree.
    The contents in X are handled recursively. G is not canonicalised.
    With only_zero, only the point zero is tried (which keeps sparse inputs
    sparse in the expansions): GR_UNABLE if it fails. With gbound (upper
    bounds on the degrees of the gcd in each variable, or NULL), the points
    giving more than gbound[X] are skipped.
*/
int
_gr_mpoly_gcd_hensel_bounded(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, int only_zero,
            const slong * gbound, gr_mpoly_ctx_t ctx)
{
    slong nvars = GR_MPOLY_NVARS(ctx), i, j, n, X;
    slong * degA, * degB, * vars;
    gr_mpoly_t cA, cB, cG, Ap, Bp, Gp, Ab, Bb;
    int status = GR_SUCCESS;

    /* the expansions need the degrees in a word, and memory in proportion
       to them */
    if (A->bits > FLINT_BITS || B->bits > FLINT_BITS)
        return GR_UNABLE;

    degA = flint_malloc(3 * nvars * sizeof(slong));
    degB = degA + nvars;
    vars = degB + nvars;
    gr_mpoly_degrees_si(degA, A, ctx);
    gr_mpoly_degrees_si(degB, B, ctx);

    X = -1;
    n = 0;
    for (i = 0; i < nvars; i++)
    {
        if (FLINT_MAX(degA[i], degB[i]) > HENSEL_MAX_FREE_DEGREE &&
            FLINT_MAX(degA[i], degB[i]) > HENSEL_MAX_DEGREE_PER_TERM * (double) (A->length + B->length))
        {
            flint_free(degA);
            return GR_UNABLE;
        }

        /* a variable of only one input: not for this algorithm (whose lift
           would miss it) */
        if ((degA[i] > 0) != (degB[i] > 0))
        {
            flint_free(degA);
            return GR_UNABLE;
        }
        if (degA[i] <= 0 || degB[i] <= 0)
            continue;
        if (X < 0 || FLINT_MIN(degA[i], degB[i]) < FLINT_MIN(degA[X], degB[X]))
            X = i;
    }
    if (X < 0 || status != GR_SUCCESS)
    {
        flint_free(degA);
        return GR_UNABLE;
    }
    vars[0] = X;
    for (i = 0; i < nvars; i++)
        if (i != X && degA[i] > 0 && degB[i] > 0)
        {
            /* insertion by increasing degree */
            for (j = n; j > 0 && FLINT_MAX(degA[vars[j]], degB[vars[j]]) >
                                    FLINT_MAX(degA[i], degB[i]); j--)
                vars[j + 1] = vars[j];
            vars[j + 1] = i;
            n++;
        }
    if (n == 0)
    {
        flint_free(degA);
        return GR_UNABLE;
    }

    gr_mpoly_init(cA, ctx); gr_mpoly_init(cB, ctx); gr_mpoly_init(cG, ctx);
    gr_mpoly_init(Ap, ctx); gr_mpoly_init(Bp, ctx); gr_mpoly_init(Gp, ctx);
    gr_mpoly_init(Ab, ctx); gr_mpoly_init(Bb, ctx);

    /* the contents in X */
    status |= _content_var(cA, A, X, ctx);
    status |= _content_var(cB, B, X, ctx);
    status |= gr_mpoly_gcd(cG, cA, cB, ctx);
    if (status == GR_SUCCESS)
    {
        status |= gr_mpoly_divexact(Ap, A, cA, ctx);
        status |= gr_mpoly_divexact(Bp, B, cB, ctx);
    }

    if (status == GR_SUCCESS)
        status = _gcd_hensel_pp(Gp, Ab, Bb, Ap, Bp, vars, n, only_zero,
                                (gbound != NULL) ? gbound[X] : -1, ctx);

    if (status == GR_SUCCESS)
    {
        /* G = cG Gp, Abar = (cA / cG) Ab, Bbar = (cB / cG) Bb */
        status |= gr_mpoly_mul(G, Gp, cG, ctx);
        if (Abar != NULL)
        {
            status |= gr_mpoly_divexact(cA, cA, cG, ctx);
            status |= gr_mpoly_mul(Abar, Ab, cA, ctx);
        }
        if (Bbar != NULL)
        {
            status |= gr_mpoly_divexact(cB, cB, cG, ctx);
            status |= gr_mpoly_mul(Bbar, Bb, cB, ctx);
        }
    }

    gr_mpoly_clear(cA, ctx); gr_mpoly_clear(cB, ctx); gr_mpoly_clear(cG, ctx);
    gr_mpoly_clear(Ap, ctx); gr_mpoly_clear(Bp, ctx); gr_mpoly_clear(Gp, ctx);
    gr_mpoly_clear(Ab, ctx); gr_mpoly_clear(Bb, ctx);
    flint_free(degA);

    return status;
}

int
_gr_mpoly_gcd_hensel(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, int only_zero, gr_mpoly_ctx_t ctx)
{
    return _gr_mpoly_gcd_hensel_bounded(G, Abar, Bbar, A, B, only_zero, NULL, ctx);
}
