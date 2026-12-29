/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "mpoly.h"
#include "gr_vec.h"
#include "gr_mpoly.h"

/*
    The generic GCD, by recursion on the variables: for a variable x in both
    A and B, gcd(A, B) is the gcd of their contents with respect to x (the
    gcds of their coefficients as polynomials in x, by recursion) times the
    primitive part of the subresultant pseudo-GCD of their primitive parts.
    It works over any exact coefficient ring that is a field or a unique
    factorization domain with gcds (GR_UNABLE otherwise); the result is
    made canonical with gr_mpoly_canonical_associate.
*/

static int _gr_mpoly_gcd_rec(gr_mpoly_t G, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);

/* G = the gcd of the coefficients of A with respect to the variable of the
   univariate form, folded into G (which may start as zero) */
static int
_univar_content(gr_mpoly_t G, const gr_mpoly_univar_t A, gr_mpoly_ctx_t ctx)
{
    slong i;
    int status = GR_SUCCESS;

    for (i = 0; i < A->length && status == GR_SUCCESS; i++)
    {
        if (gr_mpoly_is_one(G, ctx) == T_TRUE)
            break;
        status |= _gr_mpoly_gcd_rec(G, G, A->coeffs + i, ctx);
    }

    return status;
}

/* A is canonical and nonzero; the gcd with a constant b is the gcd of b
   and the content of the coefficients of A */
static int
_gcd_constant(gr_mpoly_t G, const gr_mpoly_t A, gr_srcptr b, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    gr_ptr c, t, u;
    int status;

    GR_TMP_INIT3(c, t, u, cctx);

    status = _gr_vec_content(c, A->coeffs, A->length, cctx);
    status |= gr_gcd(t, c, b, cctx);
    status |= gr_canonical_associate(c, u, t, cctx);
    if (status == GR_SUCCESS)
        status |= gr_mpoly_set_scalar(G, c, ctx);

    GR_TMP_CLEAR3(c, t, u, cctx);

    return status;
}

static int
_is_constant(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    return A->length == 1 && mpoly_monomial_is_zero(A->exps,
                            mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(ctx)));
}

static int
_gr_mpoly_gcd_rec(gr_mpoly_t G, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    slong nvars = GR_MPOLY_NVARS(ctx);
    slong i, v, *Adeg, *Bdeg;
    gr_mpoly_univar_t Au, Bu, Gu;
    gr_mpoly_t cA, cB, T;
    int status = GR_SUCCESS;

    if (A->length == 0)
        return gr_mpoly_canonical_associate(G, NULL, B, ctx);

    if (B->length == 0)
        return gr_mpoly_canonical_associate(G, NULL, A, ctx);

    if (_is_constant(B, ctx))
        return _gcd_constant(G, A, B->coeffs, ctx);

    if (_is_constant(A, ctx))
        return _gcd_constant(G, B, A->coeffs, ctx);

    if (!gr_mpoly_degrees_fit_si(A, ctx) || !gr_mpoly_degrees_fit_si(B, ctx))
        return GR_UNABLE;

    Adeg = flint_malloc(2 * nvars * sizeof(slong));
    Bdeg = Adeg + nvars;
    gr_mpoly_degrees_si(Adeg, A, ctx);
    gr_mpoly_degrees_si(Bdeg, B, ctx);

    /* a variable of both, of the smallest degree, else one of either */
    v = -1;
    for (i = 0; i < nvars; i++)
        if (Adeg[i] > 0 && Bdeg[i] > 0 &&
                (v < 0 || FLINT_MAX(Adeg[i], Bdeg[i]) < FLINT_MAX(Adeg[v], Bdeg[v])))
            v = i;

    gr_mpoly_univar_init(Au, ctx);
    gr_mpoly_univar_init(Bu, ctx);
    gr_mpoly_univar_init(Gu, ctx);
    gr_mpoly_init(cA, ctx);
    gr_mpoly_init(cB, ctx);
    gr_mpoly_init(T, ctx);

    if (v < 0)
    {
        /* each variable is in at most one of A and B: gcd(A, B) is the gcd
           of the content of A with respect to its variables and B */
        for (i = 0; i < nvars && Adeg[i] <= 0; i++)
            ;

        if (i < nvars)
        {
            status |= gr_mpoly_to_univar(Au, A, i, ctx);
            status |= _univar_content(cA, Au, ctx);
            if (status == GR_SUCCESS)
                status |= _gr_mpoly_gcd_rec(G, cA, B, ctx);
        }
        else
        {
            for (i = 0; i < nvars && Bdeg[i] <= 0; i++)
                ;
            FLINT_ASSERT(i < nvars);
            status |= gr_mpoly_to_univar(Bu, B, i, ctx);
            status |= _univar_content(cB, Bu, ctx);
            if (status == GR_SUCCESS)
                status |= _gr_mpoly_gcd_rec(G, A, cB, ctx);
        }

        goto cleanup;
    }

    status |= gr_mpoly_to_univar(Au, A, v, ctx);
    status |= gr_mpoly_to_univar(Bu, B, v, ctx);

    /* contents and primitive parts */
    status |= _univar_content(cA, Au, ctx);
    status |= _univar_content(cB, Bu, ctx);
    if (status != GR_SUCCESS)
        goto cleanup;

    for (i = 0; i < Au->length && status == GR_SUCCESS; i++)
        status |= gr_mpoly_divides(Au->coeffs + i, Au->coeffs + i, cA, ctx);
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
    status |= _univar_content(cB, Gu, ctx);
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
    flint_free(Adeg);

    /* a division that should be exact was not: the ring is not what
       the algorithm needs */
    if (status == GR_DOMAIN)
        status = GR_UNABLE;

    return status;
}

int
gr_mpoly_gcd_cofactors_generic(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    gr_mpoly_t T;
    int status;

    /* an exact integral domain with gcds */
    if (gr_ctx_is_exact(cctx) != T_TRUE ||
        (gr_ctx_is_field(cctx) != T_TRUE &&
         gr_ctx_is_unique_factorization_domain(cctx) != T_TRUE))
        return GR_UNABLE;

    gr_mpoly_init(T, ctx);

    status = _gr_mpoly_gcd_rec(T, A, B, ctx);

    if (status == GR_SUCCESS && (Abar != NULL || Bbar != NULL))
    {
        if (T->length == 0)
        {
            /* both zero */
            if (Abar != NULL)
                status |= gr_mpoly_zero(Abar, ctx);
            if (Bbar != NULL)
                status |= gr_mpoly_zero(Bbar, ctx);
        }
        else
        {
            if (Abar != NULL)
                status |= gr_mpoly_divides(Abar, A, T, ctx);
            if (Bbar != NULL)
                status |= gr_mpoly_divides(Bbar, B, T, ctx);
            if (status == GR_DOMAIN)
                status = GR_UNABLE;
        }
    }

    if (status == GR_SUCCESS)
        gr_mpoly_swap(G, T, ctx);

    gr_mpoly_clear(T, ctx);

    return status;
}
