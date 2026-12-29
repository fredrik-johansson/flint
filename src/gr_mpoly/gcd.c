/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <string.h>
#include "fmpz.h"
#include "fmpz_vec.h"
#include "mpoly.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mpoly.h"

/*
    The GCD dispatch: _gr_mpoly_gcd_cofactors_reduce does the cheap
    reductions that the typed modules shared: a gcd with a single term,
    cofactors that are monomials, essential parts (the polynomials divided
    by their monomial contents) without a common variable, a univariate gcd
    (gr_poly_gcd), and a variable of only one essential part (the gcd is
    then a gcd with the content in that variable). Exponents of more than a
    word are deflated and repacked first. What remains is deflated to the
    essential parts and their common stride and handed to a core: a typed
    module's (Brown, Zippel, Hensel), or the generic one below, which after
    a trial division takes the gcd of the contents with respect to one
    variable (by recursion) times the primitive part of the subresultant
    pseudo-GCD of the primitive parts. The cofactors are carried through
    every reduction.

    The generic version works over any exact coefficient ring that is a
    field or a unique factorization domain with gcds (GR_UNABLE otherwise);
    every result is made canonical as by gr_mpoly_canonical_associate.
*/

static int _gr_mpoly_gcd_rec(gr_mpoly_t G, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
static int _gcd_core_generic(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B,
            const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx, void * data);

static int
_is_field(gr_mpoly_ctx_t ctx)
{
    return gr_ctx_is_field(GR_MPOLY_CCTX(ctx)) == T_TRUE;
}

/* c = the content of the coefficients of A; over a field any nonzero
   constant will do, as the result is made canonical in the end */
static int
_coeff_content(gr_ptr c, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);

    if (_is_field(ctx))
        return gr_one(c, cctx);

    return _gr_vec_content(c, A->coeffs, A->length, cctx);
}

/* c = gcd(c, the coefficients of vec), stopping when it is one: starting
   from a small c this avoids the gcds of the large coefficients of vec */
static int
_content_chained(gr_ptr c, gr_srcptr vec, slong len, gr_ctx_t cctx)
{
    slong i, sz = cctx->sizeof_elem;
    int status = GR_SUCCESS;

    if (cctx->which_ring == GR_CTX_FMPZ)
    {
        _fmpz_vec_content_chained(c, vec, len, c);
        return GR_SUCCESS;
    }

    for (i = 0; i < len && status == GR_SUCCESS; i++)
    {
        if (gr_is_one(c, cctx) == T_TRUE)
            break;
        status |= gr_gcd(c, c, GR_ENTRY(vec, i, sz), cctx);
    }

    return status;
}

/* c = the gcd of the contents of the coefficients of A and B */
static int
_coeff_content2(gr_ptr c, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    gr_ptr t;
    int status;

    if (_is_field(ctx))
        return gr_one(c, cctx);

    /* the shorter first, then chained through the other */
    if (A->length > B->length)
    {
        const gr_mpoly_struct * T = A;
        A = B;
        B = T;
    }

    (void) t;
    status = _gr_vec_content(c, A->coeffs, A->length, cctx);
    status |= _content_chained(c, B->coeffs, B->length, cctx);

    return status;
}

/* G = u G with the unit u making G canonical, and the cofactors
   (either may be NULL) divided by u */
static int
_canonicalise(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong sz = cctx->sizeof_elem;
    gr_ptr u, v;
    int status;

    if (G->length == 0 || gr_is_one(G->coeffs, cctx) == T_TRUE)
        return GR_SUCCESS;

    GR_TMP_INIT2(u, v, cctx);
    status = gr_canonical_associate(G->coeffs, u, G->coeffs, cctx);
    if (gr_is_one(u, cctx) != T_TRUE)
    {
        status |= _gr_vec_mul_scalar(GR_ENTRY(G->coeffs, 1, sz), GR_ENTRY(G->coeffs, 1, sz),
                                                        G->length - 1, u, cctx);
        /* the cofactors times the inverse of the unit u, inverted once */
        if (Abar != NULL || Bbar != NULL)
            status |= gr_inv(v, u, cctx);
        if (Abar != NULL)
            status |= _gr_vec_mul_scalar(Abar->coeffs, Abar->coeffs, Abar->length, v, cctx);
        if (Bbar != NULL)
            status |= _gr_vec_mul_scalar(Bbar->coeffs, Bbar->coeffs, Bbar->length, v, cctx);
    }
    GR_TMP_CLEAR2(u, v, cctx);

    return status;
}

/* G = the gcd of the coefficients of A with respect to the variable of the
   univariate form, folded into G (which may start as zero) */
static int
_univar_content(gr_mpoly_t G, const gr_mpoly_univar_t A, gr_mpoly_ctx_t ctx,
                                gr_mpoly_gcd_core_func core, void * data)
{
    slong i;
    int status = GR_SUCCESS;

    for (i = 0; i < A->length && status == GR_SUCCESS; i++)
    {
        if (gr_mpoly_is_one(G, ctx) == T_TRUE)
            break;
        status |= _gr_mpoly_gcd_cofactors_reduce(G, NULL, NULL, G,
                                            A->coeffs + i, ctx, core, data);
    }

    return status;
}

/* Q = c x^e, exponents e as fmpz */
static int
_set_term_ffmpz(gr_mpoly_t Q, gr_srcptr c, const fmpz * e, flint_bitcnt_t bits, gr_mpoly_ctx_t ctx)
{
    gr_mpoly_fit_length_reset_bits(Q, 1, bits, ctx);
    mpoly_set_monomial_ffmpz(Q->exps, e, bits, GR_MPOLY_MCTX(ctx));
    _gr_mpoly_set_length(Q, 1, ctx);
    return gr_set(Q->coeffs, c, GR_MPOLY_CCTX(ctx));
}

/* Q = A / T for a single term T dividing every term of A (Q may be A) */
static int
_div_by_term(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t T, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong nvars = mctx->nvars;
    fmpz * e;
    int status = GR_SUCCESS;

    FLINT_ASSERT(T->length == 1 && Q != T);

    e = _fmpz_vec_init(nvars);
    mpoly_get_monomial_ffmpz(e, T->exps, T->bits, mctx);

    if (Q != A)
        status |= gr_mpoly_set(Q, A, ctx);
    if (gr_is_one(T->coeffs, cctx) != T_TRUE)
        status |= _gr_vec_divexact_scalar(Q->coeffs, Q->coeffs, Q->length, T->coeffs, cctx);
    mpoly_monomials_shift_right_ffmpz(Q->exps, Q->bits, Q->length, e, mctx);

    _fmpz_vec_clear(e, nvars);

    return status;
}

/* G = c x^e made canonical, for exponents e of at most FLINT_BITS bits */
static int
_set_term_canonical_ui(gr_mpoly_t G, gr_srcptr c, const ulong * e,
                                    flint_bitcnt_t bits, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    int status;

    gr_mpoly_fit_length_reset_bits(G, 1, bits, ctx);
    mpoly_set_monomial_ui(G->exps, e, bits, GR_MPOLY_MCTX(ctx));
    _gr_mpoly_set_length(G, 1, ctx);

    /* over a field the canonical term is monic */
    if (_is_field(ctx))
    {
        status = gr_one(G->coeffs, cctx);
    }
    else
    {
        gr_ptr u;
        GR_TMP_INIT(u, cctx);
        status = gr_canonical_associate(G->coeffs, u, c, cctx);
        GR_TMP_CLEAR(u, cctx);
    }

    return status;
}

/* Q = A / (c x^e) where this term divides every term of A, for exponents
   e of at most FLINT_BITS bits; c = NULL means one */
static int
_div_by_term_ui(gr_mpoly_t Q, const gr_mpoly_t A, gr_srcptr c,
                                        const ulong * e, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    int status = GR_SUCCESS;

    if (Q != A)
        status |= gr_mpoly_set(Q, A, ctx);
    if (c != NULL)
        status |= _gr_vec_divexact_scalar(Q->coeffs, Q->coeffs, Q->length, c, cctx);
    mpoly_monomials_shift_right_ui(Q->exps, Q->bits, Q->length, e, GR_MPOLY_MCTX(ctx));

    return status;
}

/* G = gcd(A, B) = c x^e is a term (exponents of at most FLINT_BITS bits),
   with the cofactors */
static int
_set_gcd_term_ui(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_srcptr c,
            const ulong * e, gr_mpoly_ctx_t ctx)
{
    gr_srcptr g;
    int status;

    status = _set_term_canonical_ui(G, c, e, FLINT_MIN(A->bits, B->bits), ctx);

    g = (gr_is_one(G->coeffs, GR_MPOLY_CCTX(ctx)) == T_TRUE) ? NULL : G->coeffs;
    if (Abar != NULL)
        status |= _div_by_term_ui(Abar, A, g, e, ctx);
    if (Bbar != NULL)
        status |= _div_by_term_ui(Bbar, B, g, e, ctx);

    return status;
}

/* B is a single term: the gcd is a term, its exponents the minima of the
   exponents and its coefficient the gcd of the coefficient contents */
static int
_gcd_term(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong nvars = mctx->nvars;
    flint_bitcnt_t bits = FLINT_MIN(A->bits, B->bits);
    fmpz * e;
    gr_ptr c;
    gr_mpoly_t M;
    int status;

    FLINT_ASSERT(A->length > 0);
    FLINT_ASSERT(B->length == 1);

    if (A->bits <= FLINT_BITS && B->bits <= FLINT_BITS)
    {
        ulong * Amin, * Bexp, * fields;
        slong j;
        TMP_INIT;

        TMP_START;
        Amin = TMP_ALLOC((2 * nvars + mctx->nfields) * sizeof(ulong));
        Bexp = Amin + nvars;
        fields = Bexp + nvars;

        /* the minima, word-parallel on the packed exponents */
        mpoly_min_fields_ui_sp(fields, A->exps, A->length, A->bits, mctx);
        mpoly_get_monomial_ui_unpacked_ui(Amin, fields, mctx);
        mpoly_get_monomial_ui(Bexp, B->exps, B->bits, mctx);
        for (j = 0; j < nvars; j++)
            Amin[j] = FLINT_MIN(Amin[j], Bexp[j]);

        GR_TMP_INIT(c, cctx);
        status = GR_SUCCESS;
        if (!_is_field(ctx))
        {
            /* gcd(b, content(A)), from b */
            status |= gr_set(c, B->coeffs, cctx);
            status |= _content_chained(c, A->coeffs, A->length, cctx);
        }
        if (status == GR_SUCCESS)
            status = _set_gcd_term_ui(G, Abar, Bbar, A, B, c, Amin, ctx);
        GR_TMP_CLEAR(c, cctx);

        TMP_END;
        return status;
    }

    GR_TMP_INIT(c, cctx);
    gr_mpoly_init(M, ctx);
    e = _fmpz_vec_init(2 * nvars);

    status = GR_SUCCESS;
    if (_is_field(ctx))
    {
        status |= gr_one(c, cctx);
    }
    else
    {
        status |= gr_set(c, B->coeffs, cctx);
        status |= _content_chained(c, A->coeffs, A->length, cctx);
    }
    status |= gr_mpoly_monomial_content(M, A, ctx);

    if (status == GR_SUCCESS && M->length != 0)
    {
        mpoly_get_monomial_ffmpz(e, M->exps, M->bits, mctx);
        mpoly_get_monomial_ffmpz(e + nvars, B->exps, B->bits, mctx);
        _fmpz_vec_min_inplace(e, e + nvars, nvars);

        status |= _set_term_ffmpz(G, c, e, bits, ctx);
        status |= gr_mpoly_canonical_associate(G, NULL, G, ctx);

        if (Abar != NULL)
            status |= _div_by_term(Abar, A, G, ctx);
        if (Bbar != NULL)
            status |= _div_by_term(Bbar, B, G, ctx);
    }
    else if (status == GR_SUCCESS)
    {
        status = GR_UNABLE;
    }

    _fmpz_vec_clear(e, 2 * nvars);
    gr_mpoly_clear(M, ctx);
    GR_TMP_CLEAR(c, cctx);

    return status;
}

/*
    A and B have the same length and the same spread of exponents. Check
    whether A = a mA P and B = b mB P for monomials mA, mB; if so, G is P
    up to the gcd of the coefficient contents, and the cofactors are terms.
*/
static int
_try_monomial_cofactors(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, int * done,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, nvars = mctx->nvars, sz = cctx->sizeof_elem;
    gr_ptr s, t, cA, g;
    fmpz * Abarexps;
    int status = GR_SUCCESS;

    *done = 0;

    FLINT_ASSERT(A->length == B->length);

    GR_TMP_INIT4(s, t, cA, g, cctx);

    /* the trailing terms first: the most likely to differ */
    for (i = A->length - 1; i > 0; i--)
    {
        status |= gr_mul(s, GR_ENTRY(A->coeffs, i, sz), B->coeffs, cctx);
        status |= gr_mul(t, GR_ENTRY(B->coeffs, i, sz), A->coeffs, cctx);
        if (status != GR_SUCCESS || gr_equal(s, t, cctx) != T_TRUE)
            goto cleanup;
    }

    Abarexps = _fmpz_vec_init(2 * nvars);

    if (mpoly_monomial_cofactors(Abarexps, Abarexps + nvars,
                        A->exps, A->bits, B->exps, B->bits, A->length, mctx))
    {
        status |= gr_mpoly_set(G, A, ctx);
        mpoly_monomials_shift_right_ffmpz(G->exps, G->bits, G->length,
                                                            Abarexps, mctx);

        if (!_is_field(ctx))
        {
            status |= _gr_vec_content(cA, A->coeffs, A->length, cctx);
            status |= _coeff_content2(g, A, B, ctx);
            status |= _gr_vec_divexact_scalar(G->coeffs, G->coeffs, G->length, cA, cctx);
            status |= _gr_vec_mul_scalar(G->coeffs, G->coeffs, G->length, g, cctx);
        }

        status |= gr_mpoly_canonical_associate(G, NULL, G, ctx);

        /* A = (A_0 / G_0) x^Abarexps G */
        if (Abar != NULL)
        {
            status |= gr_divexact(s, A->coeffs, G->coeffs, cctx);
            status |= _set_term_ffmpz(Abar, s, Abarexps, A->bits, ctx);
        }

        if (Bbar != NULL)
        {
            status |= gr_divexact(s, B->coeffs, G->coeffs, cctx);
            status |= _set_term_ffmpz(Bbar, s, Abarexps + nvars, B->bits, ctx);
        }

        *done = (status == GR_SUCCESS);
    }

    _fmpz_vec_clear(Abarexps, 2 * nvars);

cleanup:
    GR_TMP_CLEAR4(s, t, cA, g, cctx);

    return status;
}

/* the exponent of a variable in term i, for bits <= FLINT_BITS */
static ulong
_term_var_exp(const gr_mpoly_t A, slong i, slong off, slong shift, ulong mask, slong N)
{
    return (A->exps[N * i + off] >> shift) & mask;
}

/* a = A deflated in the variable v (A depends on no other variable after
   removing its monomial content): a[k] is the coefficient of x_v^(shift + k s) */
static int
_to_poly(gr_poly_t a, const gr_mpoly_t A, slong v, ulong shift, ulong s,
                                                        gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, off, sh, N = mpoly_words_per_exp(A->bits, mctx), sz = cctx->sizeof_elem;
    ulong mask = (-UWORD(1)) >> (FLINT_BITS - A->bits);
    slong len;
    int status = GR_SUCCESS;

    mpoly_gen_offset_shift_sp(&off, &sh, v, A->bits, mctx);

    len = (_term_var_exp(A, 0, off, sh, mask, N) - shift) / s + 1;
    gr_poly_fit_length(a, len, cctx);
    status |= _gr_vec_zero(a->coeffs, len, cctx);

    if (_gr_ctx_has_shallow_elements(cctx))
    {
        for (i = 0; i < A->length; i++)
        {
            ulong k = (_term_var_exp(A, i, off, sh, mask, N) - shift) / s;
            memcpy(GR_ENTRY(a->coeffs, k, sz), GR_ENTRY(A->coeffs, i, sz), sz);
        }
    }
    else
    {
        for (i = 0; i < A->length; i++)
        {
            ulong k = (_term_var_exp(A, i, off, sh, mask, N) - shift) / s;
            status |= gr_set(GR_ENTRY(a->coeffs, k, sz), GR_ENTRY(A->coeffs, i, sz), cctx);
        }
    }

    _gr_poly_set_length(a, len, cctx);

    return status;
}

/* G = x^e g(x_v^s), e a monomial of bits <= FLINT_BITS */
static int
_from_poly(gr_mpoly_t G, const gr_poly_t g, slong v, const ulong * e,
                        ulong s, flint_bitcnt_t bits, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, k, N, nvars = mctx->nvars, sz = cctx->sizeof_elem;
    int shallow = _gr_ctx_has_shallow_elements(cctx);
    ulong * t;
    int status = GR_SUCCESS;
    TMP_INIT;

    TMP_START;
    t = TMP_ALLOC(nvars * sizeof(ulong));
    for (i = 0; i < nvars; i++)
        t[i] = e[i];

    /* the degree may need more bits than the inputs */
    t[v] = e[v] + (g->length - 1) * s;
    bits = FLINT_MAX(bits, mpoly_exp_bits_required_ui(t, mctx));
    bits = mpoly_fix_bits(bits, mctx);
    N = mpoly_words_per_exp(bits, mctx);

    gr_mpoly_fit_length_reset_bits(G, g->length, bits, ctx);

    /* the terms differ only in x_v: higher powers first in every order */
    k = 0;
    for (i = g->length - 1; i >= 0; i--)
    {
        if (gr_is_zero(GR_ENTRY(g->coeffs, i, sz), cctx) == T_TRUE)
            continue;
        t[v] = e[v] + i * s;
        mpoly_set_monomial_ui(G->exps + N * k, t, bits, mctx);
        if (shallow)
            memcpy(GR_ENTRY(G->coeffs, k, sz), GR_ENTRY(g->coeffs, i, sz), sz);
        else
            status |= gr_set(GR_ENTRY(G->coeffs, k, sz), GR_ENTRY(g->coeffs, i, sz), cctx);
        k++;
    }
    _gr_mpoly_set_length(G, k, ctx);

    TMP_END;

    return status;
}

/* t = a / g exactly, lenA >= lenG; with a basecase division without
   inversions when g is monic and the quotient or g is short (the generic
   exact division inverts the leading and trailing coefficients, which
   costs more than the whole division for small polynomials over fmpz_mod) */
static int
_poly_divexact(gr_poly_t t, const gr_poly_t a, const gr_poly_t g, gr_ctx_t cctx)
{
    slong lenQ = a->length - g->length + 1, sz = cctx->sizeof_elem;
    gr_srcptr lc = GR_ENTRY(g->coeffs, g->length - 1, sz);
    int status;

    gr_poly_fit_length(t, lenQ, cctx);
    if (FLINT_MIN(lenQ, g->length) <= 32 && gr_is_one(lc, cctx) == T_TRUE)
        status = _gr_poly_div_basecase_preinv1(t->coeffs, a->coeffs, a->length,
                                                g->coeffs, g->length, lc, cctx);
    else
        status = _gr_poly_divexact(t->coeffs, a->coeffs, a->length,
                                                g->coeffs, g->length, cctx);
    _gr_poly_set_length(t, lenQ, cctx);

    return status;
}

/* ess(A) and ess(B) depend only on x_v: a univariate gcd. Not done (*done
   = 0) where the coefficient ring has no univariate gcd. */
static int
_try_univar(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, int * done,
            const gr_mpoly_t A, const gr_mpoly_t B,
            slong v, const ulong * Amax, const ulong * Amin,
            const ulong * Bmax, const ulong * Bmin, const ulong * Gmin,
            ulong s, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong j, nvars = GR_MPOLY_NVARS(ctx), sz = cctx->sizeof_elem;
    slong la = (Amax[v] - Amin[v]) / s + 1, lb = (Bmax[v] - Bmin[v]) / s + 1;
    slong tot = la + lb + FLINT_MIN(la, lb) + FLINT_MAX(la, lb);
    gr_poly_t a, b, g, t;
    gr_ptr block;
    ulong * e;
    int status;
    TMP_INIT;

    *done = 0;
    TMP_START;

    /* one block for the four polynomials, which never grow */
    GR_TMP_INIT_VEC(block, tot, cctx);
    a->coeffs = block;
    a->alloc = la;
    a->length = 0;
    b->coeffs = GR_ENTRY(block, la, sz);
    b->alloc = lb;
    b->length = 0;
    g->coeffs = GR_ENTRY(block, la + lb, sz);
    g->alloc = FLINT_MIN(la, lb);
    g->length = 0;
    t->coeffs = GR_ENTRY(block, la + lb + FLINT_MIN(la, lb), sz);
    t->alloc = FLINT_MAX(la, lb);
    t->length = 0;
    e = TMP_ALLOC(nvars * sizeof(ulong));

    status = _to_poly(a, A, v, Amin[v], s, ctx);
    status |= _to_poly(b, B, v, Bmin[v], s, ctx);

    /* the underscore functions: the result is made canonical below */
    if (status == GR_SUCCESS)
    {
        const gr_poly_struct * p = (a->length >= b->length) ? a : b;
        const gr_poly_struct * q = (a->length >= b->length) ? b : a;
        slong lenG;

        gr_poly_fit_length(g, q->length, cctx);
        if (_gr_poly_gcd(g->coeffs, &lenG, p->coeffs, p->length,
                                    q->coeffs, q->length, cctx) == GR_SUCCESS && lenG > 0)
        {
            _gr_poly_set_length(g, lenG, cctx);
            /* monic over a field, so that the cofactors need no inverses */
            if (_is_field(ctx) && gr_is_one(GR_ENTRY(g->coeffs, lenG - 1, cctx->sizeof_elem), cctx) != T_TRUE)
                status |= gr_poly_canonical_associate(g, NULL, g, cctx);
            status |= _from_poly(G, g, v, Gmin, s, FLINT_MIN(A->bits, B->bits), ctx);

            if (Abar != NULL)
            {
                for (j = 0; j < nvars; j++)
                    e[j] = Amin[j] - Gmin[j];
                status |= _poly_divexact(t, a, g, cctx);
                status |= _from_poly(Abar, t, v, e, s, A->bits, ctx);
            }

            if (Bbar != NULL)
            {
                for (j = 0; j < nvars; j++)
                    e[j] = Bmin[j] - Gmin[j];
                status |= _poly_divexact(t, b, g, cctx);
                status |= _from_poly(Bbar, t, v, e, s, B->bits, ctx);
            }

            status |= _canonicalise(G, Abar, Bbar, ctx);
            *done = (status == GR_SUCCESS);
        }
    }

    GR_TMP_CLEAR_VEC(block, tot, cctx);
    TMP_END;

    return status;
}

/* the cofactors (either may be NULL) by exact division */
static int
_cofactors_by_division(gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A,
                            const gr_mpoly_t B, const gr_mpoly_t G, gr_mpoly_ctx_t ctx)
{
    int status = GR_SUCCESS;

    if (Abar != NULL)
        status |= gr_mpoly_divides(Abar, A, G, ctx);
    if (Bbar != NULL && status == GR_SUCCESS)
        status |= gr_mpoly_divides(Bbar, B, G, ctx);

    /* the division should have been exact */
    if (status == GR_DOMAIN)
        status = GR_UNABLE;

    return status;
}

/*
    ess(B) depends on x_v only and ess(A) on more variables: B = m b(x_v^s)
    for a monomial m, every divisor of B is a monomial times a divisor of b,
    and a univariate d divides A exactly when it divides each coefficient of
    A as a polynomial in the variables other than x_v, so

        gcd(A, B) = x^Gmin gcd(b, the coefficients of A)(x_v^s),

    all univariate. This densifies, so only for deflated degrees up to
    UNIVAR_DIVISOR_MAX_DEG (about where it stops beating the recursion
    through _gcd_missing_var, measured over fmpz with p-gcd_univar).
*/
#define UNIVAR_DIVISOR_MAX_DEG 100

/* sort perm by the corresponding keys, using tmp as scratch */
static void
_sort_by_key(slong * perm, slong * tmp, slong len, const ulong * keys, slong N)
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
                tmp[k++] = mpoly_monomial_lt_nomask(keys + N * perm[b],
                                keys + N * perm[a], N) ? perm[b++] : perm[a++];
            while (a < mid)
                tmp[k++] = perm[a++];
            while (b < right)
                tmp[k++] = perm[b++];
        }

        for (i = 0; i < len; i++)
            perm[i] = tmp[i];
    }
}

/* c = the coefficient of A of the terms perm[i0 .. i1-1] in x_v, deflated */
static int
_group_poly(gr_poly_t c, const gr_mpoly_t A, const slong * perm, slong i0, slong i1,
        slong N, slong off, slong sh, ulong mask, ulong shift, ulong s, gr_ctx_t cctx)
{
    slong i, len = 0, sz = cctx->sizeof_elem;
    int status = GR_SUCCESS;

    for (i = i0; i < i1; i++)
        len = FLINT_MAX(len, (slong) ((((A->exps[N * perm[i] + off] >> sh) & mask) - shift) / s) + 1);

    gr_poly_fit_length(c, len, cctx);
    status |= _gr_vec_zero(c->coeffs, len, cctx);
    for (i = i0; i < i1; i++)
    {
        ulong k = (((A->exps[N * perm[i] + off] >> sh) & mask) - shift) / s;
        status |= gr_set(GR_ENTRY(c->coeffs, k, sz), GR_ENTRY(A->coeffs, perm[i], sz), cctx);
    }
    _gr_poly_set_length(c, len, cctx);
    _gr_poly_normalise(c, cctx);

    return status;
}

/* g = gcd(g, c), not canonical, using t as scratch; both nonzero */
static int
_poly_gcd_inplace(gr_poly_t g, gr_poly_t t, const gr_poly_t c, gr_ctx_t cctx)
{
    const gr_poly_struct * p = (g->length >= c->length) ? g : c;
    const gr_poly_struct * q = (g->length >= c->length) ? c : g;
    slong lenG;
    int status;

    gr_poly_fit_length(t, q->length, cctx);
    status = _gr_poly_gcd(t->coeffs, &lenG, p->coeffs, p->length, q->coeffs, q->length, cctx);
    if (status == GR_SUCCESS && lenG == 0)
        status = GR_UNABLE;
    _gr_poly_set_length(t, (status == GR_SUCCESS) ? lenG : 0, cctx);
    gr_poly_swap(g, t, cctx);

    return status;
}

/* g is a unit */
static int
_poly_is_unit(const gr_poly_t g, gr_ctx_t cctx)
{
    return g->length == 1 && gr_is_invertible(g->coeffs, cctx) == T_TRUE;
}

static int
_try_univar_divisor(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, int * done,
            const gr_mpoly_t A, const gr_mpoly_t B, slong v,
            const ulong * Amin, const ulong * Bmin, const ulong * Gmin,
            ulong s, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, j, Alen = A->length;
    slong N = mpoly_words_per_exp_sp(A->bits, mctx);
    slong off, sh;
    ulong mask = (-UWORD(1)) >> (FLINT_BITS - A->bits);
    ulong * oneexp, * keys;
    slong * perm, * scratch;
    gr_poly_t g, c, t;
    int status = GR_SUCCESS;
    TMP_INIT;

    *done = 0;

    TMP_START;
    oneexp = TMP_ALLOC(N * sizeof(ulong));
    mpoly_gen_monomial_sp(oneexp, v, A->bits, mctx);
    mpoly_gen_offset_shift_sp(&off, &sh, v, A->bits, mctx);

    gr_poly_init(g, cctx);
    gr_poly_init(c, cctx);
    gr_poly_init(t, cctx);

    keys = flint_malloc(N * Alen * sizeof(ulong));
    perm = flint_malloc(2 * Alen * sizeof(slong));
    scratch = perm + Alen;

    status |= _to_poly(g, B, v, Bmin[v], s, ctx);

    /* the coefficients of A in the other variables are the groups of terms
       with equal keys (exponents without x_v); the running gcd is usually
       trivial after the first group, so take that one before sorting */
    for (i = 0; i < Alen; i++)
    {
        ulong e = (A->exps[N * i + off] >> sh) & mask;
        mpoly_monomial_msub(keys + N * i, A->exps + N * i, e, oneexp, N);
    }

    j = 0;
    for (i = 0; i < Alen; i++)
        if (mpoly_monomial_equal(keys, keys + N * i, N))
            perm[j++] = i;

    status |= _group_poly(c, A, perm, 0, j, N, off, sh, mask, Amin[v], s, cctx);
    if (status == GR_SUCCESS && _poly_gcd_inplace(g, t, c, cctx) != GR_SUCCESS)
        goto cleanup;

    if (!_poly_is_unit(g, cctx))
    {
        for (i = 0; i < Alen; i++)
            perm[i] = i;
        _sort_by_key(perm, scratch, Alen, keys, N);

        for (i = 0; i < Alen && status == GR_SUCCESS && !_poly_is_unit(g, cctx); i = j)
        {
            for (j = i + 1; j < Alen && mpoly_monomial_equal(keys + N * perm[i],
                                                    keys + N * perm[j], N); j++)
                ;
            status |= _group_poly(c, A, perm, i, j, N, off, sh, mask, Amin[v], s, cctx);
            if (status == GR_SUCCESS && _poly_gcd_inplace(g, t, c, cctx) != GR_SUCCESS)
                goto cleanup;
        }
    }

    if (status == GR_SUCCESS)
    {
        status |= _from_poly(G, g, v, Gmin, s, FLINT_MIN(A->bits, B->bits), ctx);
        status |= _canonicalise(G, NULL, NULL, ctx);
        if (status == GR_SUCCESS)
            status |= _cofactors_by_division(Abar, Bbar, A, B, G, ctx);
        *done = (status == GR_SUCCESS);
    }

cleanup:
    flint_free(keys);
    flint_free(perm);
    gr_poly_clear(g, cctx);
    gr_poly_clear(c, cctx);
    gr_poly_clear(t, cctx);
    TMP_END;

    return status;
}


/* x_v is in ess(A) but not in ess(B): gcd(A, B) is gcd(B, the content of A
   with respect to x_v) times x_v^min(Amin_v, Bmin_v) */
static int
_gcd_missing_var(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
                    const gr_mpoly_t A, const gr_mpoly_t B,
                    slong v, ulong Aminv, ulong Bminv, gr_mpoly_ctx_t ctx,
                    gr_mpoly_gcd_core_func core, void * data)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_mpoly_univar_t Au;
    gr_mpoly_t M;
    ulong * e;
    int status;

    gr_mpoly_univar_init(Au, ctx);
    gr_mpoly_init(M, ctx);

    status = gr_mpoly_to_univar(Au, A, v, ctx);
    status |= gr_mpoly_set(G, B, ctx);
    if (status == GR_SUCCESS)
        status |= _univar_content(G, Au, ctx, core, data);

    /* the coefficients of Au are free of x_v, so is G */
    if (status == GR_SUCCESS && FLINT_MIN(Aminv, Bminv) != 0)
    {
        e = flint_calloc(mctx->nvars, sizeof(ulong));
        e[v] = FLINT_MIN(Aminv, Bminv);
        gr_mpoly_fit_length_reset_bits(M, 1, FLINT_MIN(A->bits, B->bits), ctx);
        mpoly_set_monomial_ui(M->exps, e, M->bits, mctx);
        status |= gr_one(M->coeffs, GR_MPOLY_CCTX(ctx));
        _gr_mpoly_set_length(M, 1, ctx);
        status |= gr_mpoly_mul_monomial(G, G, M, ctx);
        flint_free(e);
    }

    if (status == GR_SUCCESS)
        status |= _cofactors_by_division(Abar, Bbar, A, B, G, ctx);

    gr_mpoly_univar_clear(Au, ctx);
    gr_mpoly_clear(M, ctx);

    return status;
}

/*
    The core: every variable of A and B is in both, and A and B have no
    monomial content. If one primitive part divides the other polynomial,
    that is the gcd up to the coefficient contents; otherwise the gcd is
    taken by contents and a pseudo-GCD with respect to a variable x chosen
    to minimise max(deg_x A, deg_x B) times the total number of terms of
    the leading coefficients with respect to x (Alead[x] + Blead[x]). On
    random inputs in three and four variables this was 2 to 6 times faster
    in total, with fewer instances an order of magnitude slower, than the
    variable of smallest degree, Dec 2026 (src/gr_mpoly/profile/p-gcd.c).
*/
static int
_gcd_core_gcd(gr_mpoly_t G, const gr_mpoly_t A, const gr_mpoly_t B,
                const slong * Alead, const slong * Blead, gr_mpoly_ctx_t ctx)
{
    slong nvars = GR_MPOLY_NVARS(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong i, v, *Adeg, *Bdeg;
    int A_le_B, B_le_A;
    gr_mpoly_univar_t Au, Bu, Gu;
    gr_mpoly_t cA, cB, T;
    gr_ptr c, d;
    int status = GR_SUCCESS;

    if (!gr_mpoly_degrees_fit_si(A, ctx) || !gr_mpoly_degrees_fit_si(B, ctx))
        return GR_UNABLE;

    Adeg = flint_malloc(2 * nvars * sizeof(slong));
    Bdeg = Adeg + nvars;
    gr_mpoly_degrees_si(Adeg, A, ctx);
    gr_mpoly_degrees_si(Bdeg, B, ctx);

    gr_mpoly_univar_init(Au, ctx);
    gr_mpoly_univar_init(Bu, ctx);
    gr_mpoly_univar_init(Gu, ctx);
    gr_mpoly_init(cA, ctx);
    gr_mpoly_init(cB, ctx);
    gr_mpoly_init(T, ctx);
    GR_TMP_INIT2(c, d, cctx);

    /* trial division where the degrees allow it */
    A_le_B = B_le_A = 1;
    for (i = 0; i < nvars; i++)
    {
        A_le_B &= (Adeg[i] <= Bdeg[i]);
        B_le_A &= (Bdeg[i] <= Adeg[i]);
    }
    A_le_B &= (A->length <= B->length);
    B_le_A &= (B->length <= A->length);

    if (A_le_B || B_le_A)
    {
        const gr_mpoly_struct * P = A_le_B ? A : B;
        const gr_mpoly_struct * Q = A_le_B ? B : A;

        status |= _coeff_content(c, P, ctx);
        status |= gr_mpoly_set(cA, P, ctx);
        if (!_is_field(ctx))
            status |= _gr_vec_divexact_scalar(cA->coeffs, cA->coeffs, cA->length, c, cctx);
        if (status != GR_SUCCESS)
            goto cleanup;

        if (gr_mpoly_divides(T, Q, cA, ctx) == GR_SUCCESS)
        {
            if (!_is_field(ctx))
            {
                status |= _coeff_content2(d, A, B, ctx);
                status |= _gr_vec_mul_scalar(cA->coeffs, cA->coeffs, cA->length, d, cctx);
            }
            status |= gr_mpoly_canonical_associate(G, NULL, cA, ctx);
            goto cleanup;
        }
    }

    v = -1;
    {
        double m, best = 0;

        for (i = 0; i < nvars; i++)
        {
            if (Adeg[i] <= 0)
                continue;
            m = (double) FLINT_MAX(Adeg[i], Bdeg[i]) * (Alead[i] + Blead[i]);
            if (v < 0 || m < best)
            {
                v = i;
                best = m;
            }
        }
    }

    FLINT_ASSERT(Adeg[v] > 0 && Bdeg[v] > 0);

    status |= gr_mpoly_to_univar(Au, A, v, ctx);
    status |= gr_mpoly_to_univar(Bu, B, v, ctx);

    /* contents and primitive parts */
    status |= gr_mpoly_zero(cA, ctx);
    status |= gr_mpoly_zero(cB, ctx);
    status |= _univar_content(cA, Au, ctx, _gcd_core_generic, NULL);
    status |= _univar_content(cB, Bu, ctx, _gcd_core_generic, NULL);
    if (status != GR_SUCCESS)
        goto cleanup;

    if (gr_mpoly_is_one(cA, ctx) != T_TRUE)
        for (i = 0; i < Au->length && status == GR_SUCCESS; i++)
            status |= gr_mpoly_divides(Au->coeffs + i, Au->coeffs + i, cA, ctx);
    if (gr_mpoly_is_one(cB, ctx) != T_TRUE)
        for (i = 0; i < Bu->length && status == GR_SUCCESS; i++)
            status |= gr_mpoly_divides(Bu->coeffs + i, Bu->coeffs + i, cB, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;

    /* the gcd of the contents */
    status |= _gr_mpoly_gcd_rec(cA, cA, cB, ctx);

    /* the primitive part of the pseudo-GCD of the primitive parts */
    status |= gr_mpoly_univar_pseudo_gcd(Gu, Au, Bu, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;

    status |= gr_mpoly_zero(cB, ctx);
    status |= _univar_content(cB, Gu, ctx, _gcd_core_generic, NULL);
    if (gr_mpoly_is_one(cB, ctx) != T_TRUE)
        for (i = 0; i < Gu->length && status == GR_SUCCESS; i++)
            status |= gr_mpoly_divides(Gu->coeffs + i, Gu->coeffs + i, cB, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;
    status |= gr_mpoly_from_univar(T, Gu, v, ctx);

    status |= gr_mpoly_mul(T, T, cA, ctx);
    status |= gr_mpoly_canonical_associate(G, NULL, T, ctx);

cleanup:
    gr_mpoly_univar_clear(Au, ctx);
    gr_mpoly_univar_clear(Bu, ctx);
    gr_mpoly_univar_clear(Gu, ctx);
    gr_mpoly_clear(cA, ctx);
    gr_mpoly_clear(cB, ctx);
    gr_mpoly_clear(T, ctx);
    GR_TMP_CLEAR2(c, d, cctx);
    flint_free(Adeg);

    return status;
}


/* the generic core, with the cofactors by division */
static int
_gcd_core_generic(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B,
            const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx, void * data)
{
    int status;

    (void) data;

    status = _gcd_core_gcd(G, A, B, L->Alead, L->Blead, ctx);
    if (status == GR_SUCCESS)
        status = _cofactors_by_division(Abar, Bbar, A, B, G, ctx);

    return status;
}

/* Q = A with exponents (e - shift) / stride (stride nonzero), for
   exponents of at most FLINT_BITS bits; Q != A */
static int
_deflate_ui(gr_mpoly_t Q, const gr_mpoly_t A, const ulong * shift,
                            const ulong * stride, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, j, nvars = mctx->nvars, N = mpoly_words_per_exp(A->bits, mctx);
    ulong * t;
    int status;
    TMP_INIT;

    TMP_START;
    t = TMP_ALLOC(nvars * sizeof(ulong));

    gr_mpoly_fit_length_reset_bits(Q, A->length, A->bits, ctx);
    status = _gr_vec_set(Q->coeffs, A->coeffs, A->length, GR_MPOLY_CCTX(ctx));

    for (j = 0; j < nvars && stride[j] == 1; j++)
        ;

    if (j == nvars)
    {
        /* a shift only: subtract the packed monomial (the order stays) */
        ulong * m = TMP_ALLOC(N * sizeof(ulong));
        mpoly_set_monomial_ui(m, shift, A->bits, mctx);
        for (i = 0; i < A->length; i++)
            mpoly_monomial_sub_mp(Q->exps + N * i, A->exps + N * i, m, N);
        _gr_mpoly_set_length(Q, A->length, ctx);
    }
    else
    {
        for (i = 0; i < A->length; i++)
        {
            mpoly_get_monomial_ui(t, A->exps + N * i, A->bits, mctx);
            for (j = 0; j < nvars; j++)
                t[j] = (t[j] - shift[j]) / stride[j];
            mpoly_set_monomial_ui(Q->exps + N * i, t, A->bits, mctx);
        }
        _gr_mpoly_set_length(Q, A->length, ctx);

        if (mctx->ord != ORD_LEX)
            gr_mpoly_sort_terms(Q, ctx);
    }

    TMP_END;
    return status;
}

/* Q = A with exponents shift + stride e, for exponents of at most
   FLINT_BITS bits; returns 0 (and does nothing) if they overflow a word */
static int
_inflate_ui(int * ok, gr_mpoly_t Q, const gr_mpoly_t A, const ulong * shift,
                            const ulong * stride, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, j, nvars = mctx->nvars, N, NA = mpoly_words_per_exp(A->bits, mctx);
    flint_bitcnt_t bits;
    ulong * t, * deg;
    int status = GR_SUCCESS;
    TMP_INIT;

    *ok = 0;
    if (A->length == 0)
    {
        *ok = 1;
        return gr_mpoly_zero(Q, ctx);
    }

    TMP_START;
    t = TMP_ALLOC(2 * nvars * sizeof(ulong));
    deg = t + nvars;

    /* the degrees (A is nonzero, with exponents below 2^(FLINT_BITS - 1)) */
    mpoly_degrees_si((slong *) deg, A->exps, A->length, A->bits, mctx);
    for (j = 0; j < nvars; j++)
    {
        if (stride[j] != 0 && deg[j] > (UWORD_MAX / 2 - shift[j]) / stride[j])
            goto cleanup;
        deg[j] = shift[j] + stride[j] * deg[j];
    }

    bits = mpoly_fix_bits(FLINT_MAX(A->bits, mpoly_exp_bits_required_ui(deg, mctx)), mctx);
    if (bits > FLINT_BITS)
        goto cleanup;
    N = mpoly_words_per_exp(bits, mctx);

    gr_mpoly_fit_length_reset_bits(Q, A->length, bits, ctx);
    status = _gr_vec_set(Q->coeffs, A->coeffs, A->length, GR_MPOLY_CCTX(ctx));

    for (j = 0; j < nvars && stride[j] == 1; j++)
        ;

    if (j == nvars && bits == A->bits)
    {
        /* a shift only: add the packed monomial (the order stays) */
        ulong * m = TMP_ALLOC(N * sizeof(ulong));
        mpoly_set_monomial_ui(m, shift, bits, mctx);
        for (i = 0; i < A->length; i++)
            mpoly_monomial_add_mp(Q->exps + N * i, A->exps + N * i, m, N);
        _gr_mpoly_set_length(Q, A->length, ctx);
    }
    else
    {
        for (i = 0; i < A->length; i++)
        {
            mpoly_get_monomial_ui(t, A->exps + NA * i, A->bits, mctx);
            for (j = 0; j < nvars; j++)
                t[j] = shift[j] + stride[j] * t[j];
            mpoly_set_monomial_ui(Q->exps + N * i, t, bits, mctx);
        }
        _gr_mpoly_set_length(Q, A->length, ctx);

        if (mctx->ord != ORD_LEX)
            gr_mpoly_sort_terms(Q, ctx);
    }

    *ok = 1;

cleanup:
    TMP_END;
    return status;
}

/* inflate G, Abar, Bbar (deflated by the common stride and shifts Gshift,
   Ashift, Bshift) back, made canonical */
static int
_inflate3(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t G2, const gr_mpoly_t Abar2, const gr_mpoly_t Bbar2,
        const fmpz * Gshift, const fmpz * Ashift, const fmpz * Bshift,
        const fmpz * stride, gr_mpoly_ctx_t ctx)
{
    slong j, nvars = GR_MPOLY_NVARS(ctx);
    fmpz * s;
    int status;

    s = _fmpz_vec_init(nvars);

    status = gr_mpoly_inflate(G, G2, Gshift, stride, ctx);

    if (Abar != NULL)
    {
        for (j = 0; j < nvars; j++)
            fmpz_sub(s + j, Ashift + j, Gshift + j);
        status |= gr_mpoly_inflate(Abar, Abar2, s, stride, ctx);
    }

    if (Bbar != NULL)
    {
        for (j = 0; j < nvars; j++)
            fmpz_sub(s + j, Bshift + j, Gshift + j);
        status |= gr_mpoly_inflate(Bbar, Bbar2, s, stride, ctx);
    }

    /* the leading term may change in a degree order */
    if (GR_MPOLY_MCTX(ctx)->ord != ORD_LEX)
        status |= _canonicalise(G, Abar, Bbar, ctx);

    _fmpz_vec_clear(s, nvars);

    return status;
}

/* exponents of at most FLINT_BITS bits, lengths at least two */
static int
_gcd_small(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx,
        gr_mpoly_gcd_core_func core, void * data)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong j, nvars = mctx->nvars;
    ulong * Amax, * Amin, * Bmax, * Bmin, * stride, * Gmin;
    slong * Alead, * Atail, * Blead, * Btail;
    gr_mpoly_gcd_limits_struct L;
    slong v_both, v_other, v_A_only, v_B_only;
    int done, need_deflate;
    gr_ptr c;
    int status = GR_SUCCESS;
    TMP_INIT;

    FLINT_ASSERT(A->bits <= FLINT_BITS && B->bits <= FLINT_BITS);
    FLINT_ASSERT(A->length > 1 && B->length > 1);

    TMP_START;
    Amax = TMP_ALLOC(6 * nvars * sizeof(ulong));
    Amin = Amax + nvars;
    Bmax = Amin + nvars;
    Bmin = Bmax + nvars;
    stride = Bmin + nvars;
    Gmin = stride + nvars;
    Alead = TMP_ALLOC(4 * nvars * sizeof(slong));
    Atail = Alead + nvars;
    Blead = Atail + nvars;
    Btail = Blead + nvars;

    mpoly_gcd_info_limits(Amax, Amin, Alead, Atail,
                                    A->exps, A->bits, A->length, mctx);
    mpoly_gcd_info_limits(Bmax, Bmin, Blead, Btail,
                                    B->exps, B->bits, B->length, mctx);

    /* the cofactors may be monomials */
    if (A->length == B->length)
    {
        for (j = 0; j < nvars; j++)
            if (Amax[j] - Amin[j] != Bmax[j] - Bmin[j])
                break;

        if (j == nvars)
        {
            status = _try_monomial_cofactors(G, Abar, Bbar, &done, A, B, ctx);
            if (status != GR_SUCCESS || done)
                goto cleanup;
        }
    }

    for (j = 0; j < nvars; j++)
        Gmin[j] = FLINT_MIN(Amin[j], Bmin[j]);

    /* a variable of both ess(A) and ess(B) */
    v_both = -1;
    for (j = 0; j < nvars && v_both < 0; j++)
        if (Amax[j] > Amin[j] && Bmax[j] > Bmin[j])
            v_both = j;

    if (v_both < 0)
    {
        /* gcd(ess(A), ess(B)) is a constant: G is a term */
        GR_TMP_INIT(c, cctx);
        status = _coeff_content2(c, A, B, ctx);
        if (status == GR_SUCCESS)
            status = _set_gcd_term_ui(G, Abar, Bbar, A, B, c, Gmin, ctx);
        GR_TMP_CLEAR(c, cctx);

        goto cleanup;
    }

    mpoly_gcd_info_stride(stride, A->exps, A->bits, A->length, Amax, Amin,
                                  B->exps, B->bits, B->length, Bmax, Bmin, mctx);

    /* another variable of ess(A) or ess(B) */
    v_other = -1;
    for (j = 0; j < nvars && v_other < 0; j++)
        if (j != v_both && (Amax[j] > Amin[j] || Bmax[j] > Bmin[j]))
            v_other = j;

    if (v_other < 0)
    {
        status = _try_univar(G, Abar, Bbar, &done, A, B, v_both, Amax, Amin,
                                      Bmax, Bmin, Gmin, stride[v_both], ctx);
        if (status != GR_SUCCESS || done)
            goto cleanup;
    }

    /* ess(B) (or ess(A)) depends on x_v only, the other on more variables */
    {
        slong Aess = 0, Bess = 0;

        for (j = 0; j < nvars; j++)
        {
            Aess += (Amax[j] > Amin[j]);
            Bess += (Bmax[j] > Bmin[j]);
        }

        if ((Aess == 1 || Bess == 1) &&
            (Amax[v_both] - Amin[v_both]) / stride[v_both] <= UNIVAR_DIVISOR_MAX_DEG &&
            (Bmax[v_both] - Bmin[v_both]) / stride[v_both] <= UNIVAR_DIVISOR_MAX_DEG)
        {
            if (Bess == 1)
                status = _try_univar_divisor(G, Abar, Bbar, &done, A, B,
                            v_both, Amin, Bmin, Gmin, stride[v_both], ctx);
            else
                status = _try_univar_divisor(G, Bbar, Abar, &done, B, A,
                            v_both, Bmin, Amin, Gmin, stride[v_both], ctx);
            if (status != GR_SUCCESS || done)
                goto cleanup;
        }
    }

    /* a variable of only one of ess(A) and ess(B) */
    v_A_only = v_B_only = -1;
    for (j = 0; j < nvars && v_A_only < 0 && v_B_only < 0; j++)
    {
        if (Amax[j] > Amin[j] && Bmax[j] == Bmin[j])
            v_A_only = j;
        else if (Bmax[j] > Bmin[j] && Amax[j] == Amin[j])
            v_B_only = j;
    }

    if (v_A_only >= 0)
    {
        status = _gcd_missing_var(G, Abar, Bbar, A, B, v_A_only,
                                    Amin[v_A_only], Bmin[v_A_only], ctx, core, data);
        goto cleanup;
    }

    if (v_B_only >= 0)
    {
        status = _gcd_missing_var(G, Bbar, Abar, B, A, v_B_only,
                                    Bmin[v_B_only], Amin[v_B_only], ctx, core, data);
        goto cleanup;
    }

    /* every variable of ess(A) and ess(B) is in both: deflate to them */
    need_deflate = 0;
    for (j = 0; j < nvars; j++)
    {
        if (stride[j] == 0)
            stride[j] = 1;
        need_deflate |= (Amin[j] != 0 || Bmin[j] != 0 || stride[j] != 1);
    }

    /* the limits of the deflated polynomials, for the core */
    L.Alead = Alead;
    L.Atail = Atail;
    L.Blead = Blead;
    L.Btail = Btail;
    if (!need_deflate)
    {
        L.Amax = Amax;
        L.Bmax = Bmax;
        status = core(G, Abar, Bbar, A, B, &L, ctx, data);
    }
    else
    {
        gr_mpoly_t A2, B2, G2, Abar2, Bbar2;
        ulong * s2 = TMP_ALLOC(3 * nvars * sizeof(ulong));
        ulong * Amax2 = s2 + nvars, * Bmax2 = Amax2 + nvars;
        int ok = 1;

        for (j = 0; j < nvars; j++)
        {
            Amax2[j] = (Amax[j] - Amin[j]) / stride[j];
            Bmax2[j] = (Bmax[j] - Bmin[j]) / stride[j];
        }
        L.Amax = Amax2;
        L.Bmax = Bmax2;

        gr_mpoly_init(A2, ctx);
        gr_mpoly_init(B2, ctx);
        gr_mpoly_init(G2, ctx);
        gr_mpoly_init(Abar2, ctx);
        gr_mpoly_init(Bbar2, ctx);

        status |= _deflate_ui(A2, A, Amin, stride, ctx);
        status |= _deflate_ui(B2, B, Bmin, stride, ctx);
        if (status == GR_SUCCESS)
            status |= core(G2, (Abar != NULL) ? Abar2 : NULL,
                               (Bbar != NULL) ? Bbar2 : NULL, A2, B2, &L, ctx, data);

        /* inflate back: the exponents fit, as G and the cofactors divide
           A and B */
        if (status == GR_SUCCESS)
        {
            int ok1 = 1, ok2 = 1;

            status |= _inflate_ui(&ok, G, G2, Gmin, stride, ctx);
            if (Abar != NULL)
            {
                for (j = 0; j < nvars; j++)
                    s2[j] = Amin[j] - Gmin[j];
                status |= _inflate_ui(&ok1, Abar, Abar2, s2, stride, ctx);
            }
            if (Bbar != NULL)
            {
                for (j = 0; j < nvars; j++)
                    s2[j] = Bmin[j] - Gmin[j];
                status |= _inflate_ui(&ok2, Bbar, Bbar2, s2, stride, ctx);
            }
            FLINT_ASSERT(ok && ok1 && ok2);
            if (!(ok && ok1 && ok2))
                status |= GR_UNABLE;

            /* the leading term may change in a degree order */
            if (mctx->ord != ORD_LEX)
                status |= _canonicalise(G, Abar, Bbar, ctx);
        }

        gr_mpoly_clear(A2, ctx);
        gr_mpoly_clear(B2, ctx);
        gr_mpoly_clear(G2, ctx);
        gr_mpoly_clear(Abar2, ctx);
        gr_mpoly_clear(Bbar2, ctx);
    }

cleanup:
    TMP_END;

    return status;
}

/* repack A into FLINT_BITS, or fail */
static int
_repack_small(gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong N = mpoly_words_per_exp(FLINT_BITS, mctx);
    ulong * exps;

    if (A->bits <= FLINT_BITS)
        return 1;

    exps = flint_malloc(N * A->length * sizeof(ulong));
    if (!mpoly_repack_monomials(exps, FLINT_BITS, A->exps, A->bits, A->length, mctx))
    {
        flint_free(exps);
        return 0;
    }

    flint_free(A->exps);
    A->exps = exps;
    A->exps_alloc = N * A->length;
    A->bits = FLINT_BITS;
    return 1;
}

static int _reduce(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx,
        gr_mpoly_gcd_core_func core, void * data);

/* exponents of more than FLINT_BITS bits: deflate by the common stride
   and each shift, and see whether the results fit */
static int
_gcd_large(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx,
        gr_mpoly_gcd_core_func core, void * data)
{
    slong j, nvars = GR_MPOLY_NVARS(ctx);
    fmpz * Ashift, * stride, * Bshift, * Bstride, * Gshift;
    gr_mpoly_t A2, B2, G2, Abar2, Bbar2;
    int status = GR_SUCCESS;

    /* the cofactors may be monomials, whatever the exponents */
    if (A->length == B->length)
    {
        int done;

        status = _try_monomial_cofactors(G, Abar, Bbar, &done, A, B, ctx);
        if (status != GR_SUCCESS || done)
            return status;
    }

    Ashift = _fmpz_vec_init(5 * nvars);
    stride = Ashift + nvars;
    Bshift = stride + nvars;
    Bstride = Bshift + nvars;
    Gshift = Bstride + nvars;

    gr_mpoly_init(A2, ctx);
    gr_mpoly_init(B2, ctx);
    gr_mpoly_init(G2, ctx);
    gr_mpoly_init(Abar2, ctx);
    gr_mpoly_init(Bbar2, ctx);

    gr_mpoly_deflation(Ashift, stride, A, ctx);
    gr_mpoly_deflation(Bshift, Bstride, B, ctx);
    for (j = 0; j < nvars; j++)
    {
        fmpz_gcd(stride + j, stride + j, Bstride + j);
        if (fmpz_is_zero(stride + j))
            fmpz_one(stride + j);
        fmpz_set(Gshift + j, fmpz_cmp(Ashift + j, Bshift + j) <= 0 ? Ashift + j : Bshift + j);
    }

    status |= gr_mpoly_deflate(A2, A, Ashift, stride, ctx);
    status |= gr_mpoly_deflate(B2, B, Bshift, stride, ctx);

    if (status == GR_SUCCESS && _repack_small(A2, ctx) && _repack_small(B2, ctx))
        status |= _reduce(G2, (Abar != NULL) ? Abar2 : NULL,
                    (Bbar != NULL) ? Bbar2 : NULL, A2, B2, ctx, core, data);
    else
        status |= GR_UNABLE;

    if (status == GR_SUCCESS)
        status |= _inflate3(G, Abar, Bbar, G2, Abar2, Bbar2,
                                        Gshift, Ashift, Bshift, stride, ctx);

    gr_mpoly_clear(A2, ctx);
    gr_mpoly_clear(B2, ctx);
    gr_mpoly_clear(G2, ctx);
    gr_mpoly_clear(Abar2, ctx);
    gr_mpoly_clear(Bbar2, ctx);
    _fmpz_vec_clear(Ashift, 5 * nvars);

    return status;
}

/* A and B nonzero; no output aliases an input */
static int
_reduce(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx,
        gr_mpoly_gcd_core_func core, void * data)
{
    if (B->length == 1)
        return _gcd_term(G, Abar, Bbar, A, B, ctx);
    else if (A->length == 1)
        return _gcd_term(G, Bbar, Abar, B, A, ctx);
    else if (A->bits <= FLINT_BITS && B->bits <= FLINT_BITS)
        return _gcd_small(G, Abar, Bbar, A, B, ctx, core, data);
    else
        return _gcd_large(G, Abar, Bbar, A, B, ctx, core, data);
}

/* G = the canonical associate u B, and Bbar = 1/u */
static int
_gcd_with_zero(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
                                    const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    gr_ptr u;
    int status = GR_SUCCESS;

    if (Abar != NULL)
        status |= gr_mpoly_zero(Abar, ctx);

    GR_TMP_INIT(u, cctx);
    status |= gr_mpoly_set(G, B, ctx);
    status |= _canonicalise(G, NULL, NULL, ctx);
    if (Bbar != NULL)
    {
        /* B = G Bbar with Bbar the constant B_0 / G_0 */
        status |= gr_divexact(u, B->coeffs, G->coeffs, cctx);
        status |= gr_mpoly_set_scalar(Bbar, u, ctx);
    }
    GR_TMP_CLEAR(u, cctx);

    return status;
}

int
_gr_mpoly_gcd_cofactors_reduce(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
        const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx,
        gr_mpoly_gcd_core_func core, void * data)
{
    gr_mpoly_t T, TA, TB;
    gr_mpoly_struct * g, * abar, * bbar;
    int alias, status;

    alias = (G == A || G == B || Abar == A || Abar == B || Bbar == A || Bbar == B);

    g = alias ? T : G;
    abar = (Abar == NULL) ? NULL : alias ? TA : Abar;
    bbar = (Bbar == NULL) ? NULL : alias ? TB : Bbar;

    if (alias)
    {
        gr_mpoly_init(T, ctx);
        gr_mpoly_init(TA, ctx);
        gr_mpoly_init(TB, ctx);
    }

    if (A->length == 0 && B->length == 0)
    {
        status = gr_mpoly_zero(g, ctx);
        if (abar != NULL)
            status |= gr_mpoly_zero(abar, ctx);
        if (bbar != NULL)
            status |= gr_mpoly_zero(bbar, ctx);
    }
    else if (A->length == 0)
    {
        status = _gcd_with_zero(g, abar, bbar, B, ctx);
    }
    else if (B->length == 0)
    {
        status = _gcd_with_zero(g, bbar, abar, A, ctx);
    }
    else
    {
        status = _reduce(g, abar, bbar, A, B, ctx, core, data);
    }

    /* a division that should be exact was not: the ring is not what
       the algorithm needs */
    if (status == GR_DOMAIN)
        status = GR_UNABLE;

    if (alias)
    {
        if (status == GR_SUCCESS)
        {
            gr_mpoly_swap(G, T, ctx);
            if (Abar != NULL)
                gr_mpoly_swap(Abar, TA, ctx);
            if (Bbar != NULL)
                gr_mpoly_swap(Bbar, TB, ctx);
        }
        gr_mpoly_clear(T, ctx);
        gr_mpoly_clear(TA, ctx);
        gr_mpoly_clear(TB, ctx);
    }

    return status;
}

static int
_gr_mpoly_gcd_rec(gr_mpoly_t G, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    return _gr_mpoly_gcd_cofactors_reduce(G, NULL, NULL, A, B, ctx, _gcd_core_generic, NULL);
}

int
gr_mpoly_gcd_cofactors_generic(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);

    /* an exact integral domain with gcds */
    if (gr_ctx_is_exact(cctx) != T_TRUE ||
        (gr_ctx_is_field(cctx) != T_TRUE &&
         gr_ctx_is_unique_factorization_domain(cctx) != T_TRUE))
        return GR_UNABLE;

    return _gr_mpoly_gcd_cofactors_reduce(G, Abar, Bbar, A, B, ctx, _gcd_core_generic, NULL);
}
