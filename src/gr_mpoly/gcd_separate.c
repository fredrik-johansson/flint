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
#include "ulong_extras.h"
#include "mpoly.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mpoly.h"

/*
    Sparse GCD by separating terms (Huang and Monagan, ISSAC 2024), over a
    finite field K with enough elements.

    With A and B divided by their monomial contents, distinct random
    alpha_l, and a random vector s, the substitution

        phi: x_l -> (z - alpha_l) y^(s_l)

    maps a term c x^e to c (z - alpha)^e y^(s.e). A term of G whose s.e is
    met by no other term of G keeps its own coefficient in y,
    c prod (z - alpha_l)^(e_l), which reveals e and c (the roots alpha_l
    are distinct, and s.e must give back the degree in y). The bivariate
    image phi(G) is the GCD of phi(A) and phi(B) (with high probability),
    found by Brown's method: univariate GCDs in y at points z = b (monic,
    times gamma(b) with gamma the GCD of the leading coefficients in y),
    Newton interpolation in z (stopping when one more point changes
    nothing, at most deg gamma + a bound on the total degree of G + 1
    points), and the primitive part in y. The powers of y common to the
    images are removed first, so the image is phi(G) / y^v with v the
    smallest s.e of G, unknown: the candidates are the value of s.e - j
    most often met by the terms recovered in degree j and the values
    putting the known terms of least and largest s.e at the ends of the
    image; the one with the most evidence (recovered terms giving it,
    known terms whose images it matches exactly) wins, then the one
    leaving the fewest degrees unexplained.

    The scale of the image is fixed by its value at z = z0, y = 1, which
    is G at the point (z0 - alpha_l), the same for every s: so the images
    for different s are of the same multiple of G, and the terms found so
    far (G*) can be subtracted (the images minus phi(G*) have only the
    missing terms, which collide less: the iteration of the paper). When
    the difference is zero, G* divides A and B and has the degrees of
    rigorous upper bounds for those of G (from univariate images keeping
    the degrees), G* is the GCD. Wrong terms (from collisions that look
    like single terms) are corrected by later differences, where they
    show up as terms with the opposite coefficient.

    The size of the range of s (N) starts small and is twice or four times
    the number of degrees in y still unexplained; doubled when nothing
    new is found.
*/

#define SEP_MIN_CARDINALITY 65536
#define SEP_MAX_YDEG (WORD(1) << 22)
#define SEP_N0 16
#define SEP_ROUNDS 24
#define SEP_RESTARTS 2

/* A divided by its monomial content, exponents unpacked */
typedef struct
{
    slong length;
    ulong * exps;       /* length x nvars */
    gr_srcptr coeffs;
    ulong * deg;        /* the degree in each variable */
    ulong tdeg;
    ulong * ydeg;       /* s.e for each term */
    ulong ymin, ymax;
}
_sep_poly_struct;

typedef struct
{
    slong nvars;
    gr_ctx_struct * cctx;
    gr_mpoly_ctx_struct * ctx;
    flint_rand_struct * state;
    _sep_poly_struct * A;
    _sep_poly_struct * B;
    ulong * maxdeg;     /* max(deg A, deg B) in each variable */
    slong * bound;      /* upper bounds for the degrees of G */
    slong tbound;       /* upper bound for the total degree of G */
    ulong * s;
    gr_ptr alpha;       /* nvars distinct roots */
    gr_ptr z0;
    gr_ptr * pw;        /* (b - alpha_l)^k, k <= maxdeg[l] */
    gr_ptr tmp;
    /* the image: positions (degrees in y) and coefficients in z */
    slong hlen;
    slong halloc;
    slong * hpos;
    gr_poly_struct * hpoly;
    /* the difference with phi(G*) */
    slong dlen;
    slong dalloc;
    slong * dpos;
    gr_poly_struct * dpoly;
}
_sep_struct;

static int
_sep_rand(gr_ptr x, _sep_struct * W)
{
    int status;
    status = gr_randtest_not_zero(x, W->state, W->cctx);
    status |= gr_set_ui(W->tmp, n_randlimb(W->state), W->cctx);
    status |= gr_add(x, x, W->tmp, W->cctx);
    return status;
}

/* returns 0 if an exponent is too large */
static int
_sep_poly_init(_sep_poly_struct * S, ulong * mins, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(ctx);
    slong i, j, n = mctx->nvars, N = mpoly_words_per_exp(A->bits, mctx);
    int ok = 1;

    S->length = A->length;
    S->coeffs = A->coeffs;
    S->exps = flint_malloc(A->length * n * sizeof(ulong));
    S->deg = flint_calloc(n, sizeof(ulong));
    S->ydeg = flint_malloc(A->length * sizeof(ulong));
    S->tdeg = 0;

    for (i = 0; i < A->length; i++)
        mpoly_get_monomial_ui(S->exps + n * i, A->exps + N * i, A->bits, mctx);

    for (j = 0; j < n; j++)
    {
        mins[j] = UWORD_MAX;
        for (i = 0; i < A->length; i++)
            mins[j] = FLINT_MIN(mins[j], S->exps[n * i + j]);
    }

    for (i = 0; i < A->length; i++)
    {
        ulong td = 0;
        for (j = 0; j < n; j++)
        {
            ulong e = S->exps[n * i + j] - mins[j];
            S->exps[n * i + j] = e;
            if (e > SEP_MAX_YDEG)
                ok = 0;
            S->deg[j] = FLINT_MAX(S->deg[j], e);
            td += e;
        }
        S->tdeg = FLINT_MAX(S->tdeg, td);
    }

    return ok;
}

static void
_sep_poly_clear(_sep_poly_struct * S)
{
    flint_free(S->exps);
    flint_free(S->deg);
    flint_free(S->ydeg);
}

/* pw[l][k] = x_l^k for k <= maxdeg[l] */
static int
_sep_powers(_sep_struct * W, gr_srcptr x)
{
    slong l, k, sz = W->cctx->sizeof_elem;
    int status = GR_SUCCESS;

    for (l = 0; l < W->nvars; l++)
    {
        status |= gr_one(W->pw[l], W->cctx);
        for (k = 1; k <= (slong) W->maxdeg[l]; k++)
            status |= gr_mul(GR_ENTRY(W->pw[l], k, sz), GR_ENTRY(W->pw[l], k - 1, sz),
                                                    GR_ENTRY(x, l, sz), W->cctx);
    }

    return status;
}

/* the value c x^e of term i of S at the point of the powers, the variable
   skip (if any) left out */
static int
_sep_term_value(gr_ptr t, const _sep_struct * W, const _sep_poly_struct * S,
                                                        slong i, slong skip)
{
    slong l, n = W->nvars, sz = W->cctx->sizeof_elem;
    const ulong * e = S->exps + n * i;
    int status = gr_set(t, GR_ENTRY(S->coeffs, i, sz), W->cctx);

    for (l = 0; l < n; l++)
        if (l != skip && e[l] != 0)
            status |= gr_mul(t, t, GR_ENTRY(W->pw[l], e[l], sz), W->cctx);

    return status;
}

/*
    Upper bounds for the degrees of G in each variable (j < nvars) and for
    its total degree (j = nvars), from the univariate images with the other
    variables (all, for the total degree: x_l = beta_l t) at random points:
    an image keeping the degrees of A and B has a GCD divisible by the
    image of G, which keeps its degree.
*/
static int
_sep_bound(slong * bound, _sep_struct * W, slong j)
{
    gr_ctx_struct * cctx = W->cctx;
    _sep_poly_struct * S[2];
    slong n = W->nvars, sz = cctx->sizeof_elem, d[2], attempt, l, i, k;
    gr_ptr beta;
    gr_poly_t a[2], g;
    int status = GR_SUCCESS;

    S[0] = W->A;
    S[1] = W->B;
    d[0] = (j < n) ? (slong) W->A->deg[j] : (slong) W->A->tdeg;
    d[1] = (j < n) ? (slong) W->B->deg[j] : (slong) W->B->tdeg;

    *bound = FLINT_MIN(d[0], d[1]);
    if (*bound == 0)
        return GR_SUCCESS;

    GR_TMP_INIT_VEC(beta, n, cctx);
    gr_poly_init(a[0], cctx);
    gr_poly_init(a[1], cctx);
    gr_poly_init(g, cctx);

    for (attempt = 0; attempt < 4 && status == GR_SUCCESS; attempt++)
    {
        for (l = 0; l < n; l++)
            status |= _sep_rand(GR_ENTRY(beta, l, sz), W);
        status |= _sep_powers(W, beta);

        for (k = 0; k < 2; k++)
        {
            gr_poly_fit_length(a[k], d[k] + 1, cctx);
            status |= _gr_vec_zero(a[k]->coeffs, d[k] + 1, cctx);
            for (i = 0; i < S[k]->length; i++)
            {
                const ulong * e = S[k]->exps + n * i;
                slong m = 0;

                if (j < n)
                    m = e[j];
                else
                    for (l = 0; l < n; l++)
                        m += e[l];

                status |= _sep_term_value(W->tmp, W, S[k], i, j);
                status |= gr_add(GR_ENTRY(a[k]->coeffs, m, sz),
                                 GR_ENTRY(a[k]->coeffs, m, sz), W->tmp, cctx);
            }
            _gr_poly_set_length(a[k], d[k] + 1, cctx);
            _gr_poly_normalise(a[k], cctx);
        }

        if (status != GR_SUCCESS)
            break;
        if (a[0]->length != d[0] + 1 || a[1]->length != d[1] + 1)
            continue;

        status |= gr_poly_gcd(g, a[0], a[1], cctx);
        if (status == GR_SUCCESS)
            *bound = FLINT_MIN(*bound, g->length - 1);
        break;
    }

    gr_poly_clear(a[0], cctx);
    gr_poly_clear(a[1], cctx);
    gr_poly_clear(g, cctx);
    GR_TMP_CLEAR_VEC(beta, n, cctx);

    return status;
}

/* res = c prod (z - alpha_l)^(e_l) */
static int
_sep_expand(gr_poly_t res, gr_srcptr c, const ulong * e, const _sep_struct * W)
{
    gr_ctx_struct * cctx = W->cctx;
    slong l, k, i, len = 1, d = 0, sz = cctx->sizeof_elem;
    gr_ptr r;
    int status;

    for (l = 0; l < W->nvars; l++)
        d += e[l];

    gr_poly_fit_length(res, d + 1, cctx);
    r = res->coeffs;
    status = gr_set(r, c, cctx);

    for (l = 0; l < W->nvars; l++)
    {
        gr_srcptr a = GR_ENTRY(W->alpha, l, sz);

        for (k = 0; k < (slong) e[l]; k++)
        {
            /* times (z - a) */
            status |= gr_set(GR_ENTRY(r, len, sz), GR_ENTRY(r, len - 1, sz), cctx);
            for (i = len - 1; i >= 1; i--)
            {
                status |= gr_mul(W->tmp, a, GR_ENTRY(r, i, sz), cctx);
                status |= gr_sub(GR_ENTRY(r, i, sz), GR_ENTRY(r, i - 1, sz), W->tmp, cctx);
            }
            status |= gr_mul(r, a, r, cctx);
            status |= gr_neg(r, r, cctx);
            len++;
        }
    }

    _gr_poly_set_length(res, len, cctx);
    return status;
}

/*
    Whether f = c prod (z - alpha_l)^(e_l) with e_l <= bound[l]: then sets
    e and c. t and q are scratch.
*/
static int
_sep_recover(int * ok, ulong * e, gr_ptr c, const gr_poly_t f, _sep_struct * W,
                                                    gr_poly_t t, gr_poly_t q)
{
    gr_ctx_struct * cctx = W->cctx;
    slong l, i, len, sz = cctx->sizeof_elem;
    int status = GR_SUCCESS;

    *ok = 0;
    status |= gr_poly_set(t, f, cctx);
    len = t->length;
    if (len == 0)
        return status;

    for (l = 0; l < W->nvars; l++)
    {
        gr_srcptr a = GR_ENTRY(W->alpha, l, sz);

        e[l] = 0;
        while (len > 1 && (slong) e[l] < W->bound[l])
        {
            /* t = (z - a) q + r */
            gr_poly_fit_length(q, len - 1, cctx);
            status |= gr_set(GR_ENTRY(q->coeffs, len - 2, sz), GR_ENTRY(t->coeffs, len - 1, sz), cctx);
            for (i = len - 2; i >= 1; i--)
            {
                status |= gr_mul(W->tmp, a, GR_ENTRY(q->coeffs, i, sz), cctx);
                status |= gr_add(GR_ENTRY(q->coeffs, i - 1, sz), GR_ENTRY(t->coeffs, i, sz), W->tmp, cctx);
            }
            status |= gr_mul(W->tmp, a, q->coeffs, cctx);
            status |= gr_add(W->tmp, W->tmp, t->coeffs, cctx);
            if (status != GR_SUCCESS || gr_is_zero(W->tmp, cctx) != T_TRUE)
                break;
            _gr_poly_set_length(q, len - 1, cctx);
            gr_poly_swap(t, q, cctx);
            len--;
            e[l]++;
        }
    }

    if (len == 1)
    {
        *ok = 1;
        status |= gr_set(c, t->coeffs, cctx);
    }

    return status;
}

static slong
_sep_dot(const ulong * s, const ulong * e, slong n)
{
    slong l, r = 0;
    for (l = 0; l < n; l++)
        r += s[l] * e[l];
    return r;
}

static void
_sep_fit_h(_sep_struct * W, slong len)
{
    slong i;
    if (len <= W->halloc)
        return;
    len = FLINT_MAX(len, 2 * W->halloc);
    W->hpos = flint_realloc(W->hpos, len * sizeof(slong));
    W->hpoly = flint_realloc(W->hpoly, len * sizeof(gr_poly_struct));
    for (i = W->halloc; i < len; i++)
        gr_poly_init(W->hpoly + i, W->cctx);
    W->halloc = len;
}

static void
_sep_fit_d(_sep_struct * W, slong len)
{
    slong i;
    if (len <= W->dalloc)
        return;
    len = FLINT_MAX(len, 2 * W->dalloc);
    W->dpos = flint_realloc(W->dpos, len * sizeof(slong));
    W->dpoly = flint_realloc(W->dpoly, len * sizeof(gr_poly_struct));
    for (i = W->dalloc; i < len; i++)
        gr_poly_init(W->dpoly + i, W->cctx);
    W->dalloc = len;
}

/* the dense image a(y) of S at the point of the powers (S->ymin removed) */
static int
_sep_eval(gr_poly_t a, _sep_struct * W, const _sep_poly_struct * S)
{
    gr_ctx_struct * cctx = W->cctx;
    slong i, len = S->ymax - S->ymin + 1, sz = cctx->sizeof_elem;
    int status = GR_SUCCESS;

    gr_poly_fit_length(a, len, cctx);
    status |= _gr_vec_zero(a->coeffs, len, cctx);
    for (i = 0; i < S->length; i++)
    {
        gr_ptr c = GR_ENTRY(a->coeffs, S->ydeg[i] - S->ymin, sz);
        status |= _sep_term_value(W->tmp, W, S, i, -1);
        status |= gr_add(c, c, W->tmp, cctx);
    }
    _gr_poly_set_length(a, len, cctx);
    _gr_poly_normalise(a, cctx);

    return status;
}

/* the leading coefficient in y of phi(S) */
static int
_sep_lc(gr_poly_t lc, _sep_struct * W, const _sep_poly_struct * S, gr_poly_t t)
{
    slong i, sz = W->cctx->sizeof_elem;
    int status = gr_poly_zero(lc, W->cctx);

    for (i = 0; i < S->length; i++)
    {
        if (S->ydeg[i] != S->ymax)
            continue;
        status |= _sep_expand(t, GR_ENTRY(S->coeffs, i, sz), S->exps + W->nvars * i, W);
        status |= gr_poly_add(lc, lc, t, W->cctx);
    }

    return status;
}

static void
_sep_set_ydeg(_sep_poly_struct * S, const ulong * s, slong n)
{
    slong i;
    S->ymin = UWORD_MAX;
    S->ymax = 0;
    for (i = 0; i < S->length; i++)
    {
        S->ydeg[i] = _sep_dot(s, S->exps + n * i, n);
        S->ymin = FLINT_MIN(S->ymin, S->ydeg[i]);
        S->ymax = FLINT_MAX(S->ymax, S->ydeg[i]);
    }
}

/*
    The image H = phi(G) / (y^v mu) for the current s, with mu making its
    value at (z0, 1) one, into W->hpos (increasing), W->hpoly. Returns
    GR_UNABLE when this s fails (too many unlucky points, a vanishing
    value at z0), with *zero_mu set in the latter case.
*/
static int
_sep_image(_sep_struct * W, int * zero_mu)
{
    gr_ctx_struct * cctx = W->cctx;
    slong n = W->nvars, sz = cctx->sizeof_elem;
    slong npts_max, k, i, j, npos = 0, curdeg = -1, attempts, maxattempts;
    slong * pos = NULL, * where = NULL;
    gr_ptr * cf = NULL;
    gr_ptr xs, u, b, gb, w, bv;
    gr_poly_t lcA, lcB, gam, a, bb, g, t;
    int status = GR_SUCCESS, stable = 0;

    *zero_mu = 0;
    W->hlen = 0;

    gr_poly_init(lcA, cctx);
    gr_poly_init(lcB, cctx);
    gr_poly_init(gam, cctx);
    gr_poly_init(a, cctx);
    gr_poly_init(bb, cctx);
    gr_poly_init(g, cctx);
    gr_poly_init(t, cctx);

    status |= _sep_lc(lcA, W, W->A, t);
    status |= _sep_lc(lcB, W, W->B, t);
    status |= gr_poly_gcd(gam, lcA, lcB, cctx);
    if (status != GR_SUCCESS || gam->length == 0)
    {
        gr_poly_clear(lcA, cctx); gr_poly_clear(lcB, cctx); gr_poly_clear(gam, cctx);
        gr_poly_clear(a, cctx); gr_poly_clear(bb, cctx); gr_poly_clear(g, cctx);
        gr_poly_clear(t, cctx);
        return GR_UNABLE;
    }

    npts_max = gam->length - 1 + W->tbound + 1;
    maxattempts = 2 * npts_max + 20;

    GR_TMP_INIT_VEC(xs, npts_max, cctx);
    GR_TMP_INIT_VEC(u, npts_max, cctx);
    GR_TMP_INIT_VEC(bv, n, cctx);
    GR_TMP_INIT3(b, gb, w, cctx);

    k = 0;
    for (attempts = 0; attempts < maxattempts && !stable && k < npts_max; attempts++)
    {
        int nonzero = 0, bad = 0;

        status |= _sep_rand(b, W);
        for (i = 0; i < n && !bad; i++)
            bad = (gr_equal(b, GR_ENTRY(W->alpha, i, sz), cctx) == T_TRUE);
        for (i = 0; i < k && !bad; i++)
            bad = (gr_equal(b, GR_ENTRY(xs, i, sz), cctx) == T_TRUE);
        if (bad)
            continue;

        for (i = 0; i < n; i++)
            status |= gr_sub(GR_ENTRY(bv, i, sz), b, GR_ENTRY(W->alpha, i, sz), cctx);
        status |= _sep_powers(W, bv);
        status |= _sep_eval(a, W, W->A);
        status |= _sep_eval(bb, W, W->B);
        if (status != GR_SUCCESS)
            break;

        /* the leading coefficients must not vanish */
        if (a->length != (slong) (W->A->ymax - W->A->ymin) + 1 ||
            bb->length != (slong) (W->B->ymax - W->B->ymin) + 1)
            continue;

        status |= gr_poly_gcd(g, a, bb, cctx);
        if (status == GR_SUCCESS && g->length > 0)
            status |= gr_poly_make_monic(g, g, cctx);
        if (status != GR_SUCCESS)
            break;

        if (curdeg >= 0 && g->length - 1 > curdeg)
            continue;       /* unlucky */

        if (g->length - 1 < curdeg || curdeg < 0)
        {
            /* the first point, or the earlier ones were unlucky */
            for (i = 0; i < npos; i++)
            {
                _gr_vec_clear(cf[i], npts_max, cctx);
                flint_free(cf[i]);
            }
            npos = 0;
            k = 0;
            curdeg = g->length - 1;
            where = flint_realloc(where, (curdeg + 1) * sizeof(slong));
            for (j = 0; j <= curdeg; j++)
                where[j] = -1;
        }

        /* the value gamma(b) g(y), added to the Newton forms */
        status |= gr_poly_evaluate(gb, gam, b, cctx);
        status |= _gr_vec_mul_scalar(g->coeffs, g->coeffs, g->length, gb, cctx);

        for (j = 0; j <= curdeg; j++)
        {
            if (where[j] >= 0 || gr_is_zero(GR_ENTRY(g->coeffs, j, sz), cctx) == T_TRUE)
                continue;
            where[j] = npos;
            pos = flint_realloc(pos, (npos + 1) * sizeof(slong));
            cf = flint_realloc(cf, (npos + 1) * sizeof(gr_ptr));
            pos[npos] = j;
            cf[npos] = flint_malloc(npts_max * sz);
            _gr_vec_init(cf[npos], npts_max, cctx);
            npos++;
        }

        /* w = 1 / prod (b - x_i), u_i = b - x_i */
        status |= gr_one(w, cctx);
        for (i = 0; i < k; i++)
        {
            status |= gr_sub(GR_ENTRY(u, i, sz), b, GR_ENTRY(xs, i, sz), cctx);
            status |= gr_mul(w, w, GR_ENTRY(u, i, sz), cctx);
        }
        status |= gr_inv(w, w, cctx);
        if (status != GR_SUCCESS)
            break;

        for (i = 0; i < npos; i++)
        {
            gr_ptr c = cf[i];
            slong m;

            /* the current interpolant at b */
            if (k == 0)
                status |= gr_zero(W->tmp, cctx);
            else
            {
                status |= gr_set(W->tmp, GR_ENTRY(c, k - 1, sz), cctx);
                for (m = k - 2; m >= 0; m--)
                {
                    status |= gr_mul(W->tmp, W->tmp, GR_ENTRY(u, m, sz), cctx);
                    status |= gr_add(W->tmp, W->tmp, GR_ENTRY(c, m, sz), cctx);
                }
            }
            status |= gr_sub(W->tmp, GR_ENTRY(g->coeffs, pos[i], sz), W->tmp, cctx);
            status |= gr_mul(GR_ENTRY(c, k, sz), W->tmp, w, cctx);
            if (gr_is_zero(GR_ENTRY(c, k, sz), cctx) != T_TRUE)
                nonzero = 1;
        }

        status |= gr_set(GR_ENTRY(xs, k, sz), b, cctx);
        k++;

        if (k >= 2 && !nonzero)
            stable = 1;
    }

    if (status != GR_SUCCESS || !(stable || k == npts_max))
    {
        status |= GR_UNABLE;
        goto cleanup;
    }

    /* to the monomial basis, sorted by position */
    _sep_fit_h(W, npos);
    {
        slong next = 0;
        for (j = 0; j <= curdeg; j++)
        {
            gr_poly_struct * h;
            if (where[j] < 0)
                continue;
            i = where[j];
            h = W->hpoly + next;
            W->hpos[next] = j;
            gr_poly_fit_length(h, k, cctx);
            status |= _gr_poly_newton_basis_to_monomial(h->coeffs, xs, cf[i], k, cctx);
            _gr_poly_set_length(h, k, cctx);
            _gr_poly_normalise(h, cctx);
            if (h->length > 0)
                next++;
        }
        W->hlen = next;
    }

    if (W->hlen == 0)
    {
        status |= GR_UNABLE;
        goto cleanup;
    }

    /* the primitive part in y */
    status |= gr_poly_set(t, W->hpoly + 0, cctx);
    for (i = 1; i < W->hlen && t->length > 1; i++)
        status |= gr_poly_gcd(t, t, W->hpoly + i, cctx);
    if (t->length > 1)
        for (i = 0; i < W->hlen; i++)
            status |= gr_poly_divexact(W->hpoly + i, W->hpoly + i, t, cctx);

    /* the scale: one at (z0, 1) */
    status |= gr_zero(w, cctx);
    for (i = 0; i < W->hlen; i++)
    {
        status |= gr_poly_evaluate(gb, W->hpoly + i, W->z0, cctx);
        status |= gr_add(w, w, gb, cctx);
    }
    if (status != GR_SUCCESS || gr_is_zero(w, cctx) == T_TRUE)
    {
        *zero_mu = (status == GR_SUCCESS);
        status |= GR_UNABLE;
        goto cleanup;
    }
    status |= gr_inv(w, w, cctx);
    for (i = 0; i < W->hlen; i++)
        status |= gr_poly_mul_scalar(W->hpoly + i, W->hpoly + i, w, cctx);

cleanup:
    for (i = 0; i < npos; i++)
    {
        _gr_vec_clear(cf[i], npts_max, cctx);
        flint_free(cf[i]);
    }
    flint_free(cf);
    flint_free(pos);
    flint_free(where);
    GR_TMP_CLEAR3(b, gb, w, cctx);
    GR_TMP_CLEAR_VEC(bv, n, cctx);
    GR_TMP_CLEAR_VEC(u, npts_max, cctx);
    GR_TMP_CLEAR_VEC(xs, npts_max, cctx);
    gr_poly_clear(lcA, cctx);
    gr_poly_clear(lcB, cctx);
    gr_poly_clear(gam, cctx);
    gr_poly_clear(a, cctx);
    gr_poly_clear(bb, cctx);
    gr_poly_clear(g, cctx);
    gr_poly_clear(t, cctx);

    return status;
}

/* the known terms: exponents, positions s.e, images c (z - alpha)^e, sorted
   by position */
typedef struct
{
    slong length;
    ulong * exps;
    slong * ypos;
    slong * perm;
    gr_poly_struct * img;
}
_sep_known_struct;

static int
_sep_known_init(_sep_known_struct * K, const gr_mpoly_t Gs, _sep_struct * W)
{
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(W->ctx);
    slong i, j, n = W->nvars, N = mpoly_words_per_exp(Gs->bits, mctx);
    slong sz = W->cctx->sizeof_elem;
    int status = GR_SUCCESS;

    K->length = Gs->length;
    K->exps = flint_malloc((Gs->length * n + 1) * sizeof(ulong));
    K->ypos = flint_malloc((Gs->length + 1) * sizeof(slong));
    K->perm = flint_malloc((Gs->length + 1) * sizeof(slong));
    K->img = flint_malloc((Gs->length + 1) * sizeof(gr_poly_struct));

    for (i = 0; i < Gs->length; i++)
    {
        mpoly_get_monomial_ui(K->exps + n * i, Gs->exps + N * i, Gs->bits, mctx);
        K->ypos[i] = _sep_dot(W->s, K->exps + n * i, n);
        gr_poly_init(K->img + i, W->cctx);
        status |= _sep_expand(K->img + i, GR_ENTRY(Gs->coeffs, i, sz), K->exps + n * i, W);
        K->perm[i] = i;
    }

    /* by position (shell sort) */
    {
        slong gap;
        for (gap = Gs->length / 2; gap > 0; gap /= 2)
            for (i = gap; i < Gs->length; i++)
            {
                slong p = K->perm[i];
                for (j = i; j >= gap && K->ypos[K->perm[j - gap]] > K->ypos[p]; j -= gap)
                    K->perm[j] = K->perm[j - gap];
                K->perm[j] = p;
            }
    }

    return status;
}

static void
_sep_known_clear(_sep_known_struct * K, gr_ctx_t cctx)
{
    slong i;
    for (i = 0; i < K->length; i++)
        gr_poly_clear(K->img + i, cctx);
    flint_free(K->exps);
    flint_free(K->ypos);
    flint_free(K->perm);
    flint_free(K->img);
}

/* D = H - phi(G*) / y^v into W->dpos, W->dpoly (nonzero entries only);
   returns the number of entries */
static int
_sep_diff(slong * count, _sep_struct * W, const _sep_known_struct * K, slong v)
{
    gr_ctx_struct * cctx = W->cctx;
    slong i = 0, k = 0, len = 0;
    int status = GR_SUCCESS;

    _sep_fit_d(W, W->hlen + K->length);

    while (i < W->hlen || k < K->length)
    {
        slong p, kp = (k < K->length) ? K->ypos[K->perm[k]] - v : WORD_MAX;
        gr_poly_struct * d = W->dpoly + len;

        if (i < W->hlen && W->hpos[i] <= kp)
        {
            p = W->hpos[i];
            status |= gr_poly_set(d, W->hpoly + i, cctx);
            i++;
        }
        else
        {
            p = kp;
            status |= gr_poly_zero(d, cctx);
        }

        for ( ; k < K->length && K->ypos[K->perm[k]] - v == p; k++)
            status |= gr_poly_sub(d, d, K->img + K->perm[k], cctx);

        if (d->length > 0)
        {
            W->dpos[len] = p;
            len++;
        }
    }

    W->dlen = len;
    *count = len;
    return status;
}

/* the values s.e - j >= 0 for the terms recovered from H (in degree j),
   into cand */
static int
_sep_vote(slong * cand, slong * nc, _sep_struct * W, ulong * e, gr_ptr c,
                                                gr_poly_t t, gr_poly_t q)
{
    slong i;
    int status = GR_SUCCESS, ok;

    *nc = 0;
    for (i = 0; i < W->hlen; i++)
    {
        status |= _sep_recover(&ok, e, c, W->hpoly + i, W, t, q);
        if (ok)
        {
            slong d = _sep_dot(W->s, e, W->nvars) - W->hpos[i];
            if (d >= 0)
                cand[(*nc)++] = d;
        }
    }

    return status;
}

/* the evidence for v: the recovered terms giving v, and the known terms
   whose images are those of H in their degrees */
static slong
_sep_score(const _sep_struct * W, const _sep_known_struct * K, slong v,
                                            const slong * cand, slong nc)
{
    slong i, r = 0;

    for (i = 0; i < nc; i++)
        r += (cand[i] == v);

    for (i = 0; i < K->length; i++)
    {
        slong p = K->ypos[i] - v, lo = 0, hi = W->hlen - 1;

        while (lo <= hi)
        {
            slong mid = (lo + hi) / 2;
            if (W->hpos[mid] == p)
            {
                r += (gr_poly_equal(W->hpoly + mid, K->img + i, W->cctx) == T_TRUE);
                break;
            }
            else if (W->hpos[mid] < p)
                lo = mid + 1;
            else
                hi = mid - 1;
        }
    }

    return r;
}

/* G = u G canonical, the cofactors divided by u */
static int
_sep_canonicalise(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, gr_mpoly_ctx_t ctx)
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

/*
    G* (exponents without the monomial content gmin) is the GCD if it has
    the degree bounds and G* x^gmin divides A and B: then sets G and the
    cofactors and returns 1.
*/
static int
_sep_certify(int * done, gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t Gs, const ulong * gmin, const gr_mpoly_t A,
            const gr_mpoly_t B, _sep_struct * W)
{
    gr_mpoly_ctx_struct * mc = W->ctx;
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(mc);
    slong i, l, n = W->nvars, N = mpoly_words_per_exp(Gs->bits, mctx);
    slong sz = W->cctx->sizeof_elem;
    slong * deg;
    ulong * e;
    gr_mpoly_t T, QA, QB;
    int status = GR_SUCCESS, again;

    *done = 0;
    if (Gs->length == 0)
        return GR_SUCCESS;

    deg = flint_calloc(n, sizeof(slong));
    e = flint_malloc(n * sizeof(ulong));
    for (i = 0; i < Gs->length; i++)
    {
        mpoly_get_monomial_ui(e, Gs->exps + N * i, Gs->bits, mctx);
        for (l = 0; l < n; l++)
            deg[l] = FLINT_MAX(deg[l], (slong) e[l]);
    }

    /* the bounds may be too large (unlucky points): try once more */
    for (again = 0; again < 2; again++)
    {
        int tight = 1;
        for (l = 0; l < n; l++)
            if (deg[l] != W->bound[l])
                tight = 0;
        if (tight)
            break;
        if (again == 1)
        {
            flint_free(deg);
            flint_free(e);
            return GR_SUCCESS;
        }
        for (l = 0; l < n && status == GR_SUCCESS; l++)
            if (deg[l] < W->bound[l])
                status |= _sep_bound(W->bound + l, W, l);
    }

    gr_mpoly_init(T, mc);
    gr_mpoly_init(QA, mc);
    gr_mpoly_init(QB, mc);

    for (i = 0; i < Gs->length; i++)
    {
        mpoly_get_monomial_ui(e, Gs->exps + N * i, Gs->bits, mctx);
        for (l = 0; l < n; l++)
            e[l] += gmin[l];
        status |= gr_mpoly_push_term_scalar_ui(T, GR_ENTRY(Gs->coeffs, i, sz), e, mc);
    }
    gr_mpoly_sort_terms(T, mc);

    if (status == GR_SUCCESS &&
        gr_mpoly_divides(QA, A, T, mc) == GR_SUCCESS &&
        gr_mpoly_divides(QB, B, T, mc) == GR_SUCCESS)
    {
        *done = 1;
        gr_mpoly_swap(G, T, mc);
        if (Abar != NULL)
            gr_mpoly_swap(Abar, QA, mc);
        if (Bbar != NULL)
            gr_mpoly_swap(Bbar, QB, mc);
        status |= _sep_canonicalise(G, Abar, Bbar, mc);
    }

    gr_mpoly_clear(T, mc);
    gr_mpoly_clear(QA, mc);
    gr_mpoly_clear(QB, mc);
    flint_free(deg);
    flint_free(e);

    return status;
}

/* new distinct alpha and z0 */
static int
_sep_points(_sep_struct * W)
{
    slong i, j, sz = W->cctx->sizeof_elem;
    int status = GR_SUCCESS;

    for (i = 0; i <= W->nvars && status == GR_SUCCESS; i++)
    {
        gr_ptr x = (i < W->nvars) ? GR_ENTRY(W->alpha, i, sz) : W->z0;
        int bad;
        do {
            status |= _sep_rand(x, W);
            bad = 0;
            for (j = 0; j < i && !bad; j++)
                bad = (gr_equal(x, GR_ENTRY(W->alpha, j, sz), W->cctx) == T_TRUE);
        } while (bad && status == GR_SUCCESS);
    }

    return status;
}

int
_gr_mpoly_gcd_separate(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    gr_ctx_struct * cctx = GR_MPOLY_CCTX(ctx);
    slong n = GR_MPOLY_NVARS(ctx), sz = cctx->sizeof_elem;
    slong i, l, restart, round, N;
    _sep_struct W[1];
    _sep_poly_struct SA[1], SB[1];
    _sep_known_struct K[1];
    ulong * minA, * minB, * gmin, * e;
    flint_rand_t state;
    gr_mpoly_t Gs;
    gr_ptr c;
    fmpz_t q;
    int status = GR_SUCCESS, done = 0, okA, okB;

    if (A->length == 0 || B->length == 0 || n < 1 ||
        A->bits > FLINT_BITS || B->bits > FLINT_BITS ||
        gr_ctx_is_field(cctx) != T_TRUE || gr_ctx_is_finite(cctx) != T_TRUE)
        return GR_UNABLE;

    fmpz_init(q);
    if (gr_ctx_cardinality_fmpz(q, cctx) != GR_SUCCESS ||
        fmpz_cmp_ui(q, SEP_MIN_CARDINALITY) < 0)
    {
        fmpz_clear(q);
        return GR_UNABLE;
    }
    fmpz_clear(q);

    minA = flint_malloc(4 * n * sizeof(ulong));
    minB = minA + n;
    gmin = minB + n;
    e = gmin + n;

    okA = _sep_poly_init(SA, minA, A, ctx);
    okB = _sep_poly_init(SB, minB, B, ctx);
    for (l = 0; l < n; l++)
        gmin[l] = FLINT_MIN(minA[l], minB[l]);

    flint_rand_init(state);

    W->nvars = n;
    W->cctx = cctx;
    W->ctx = ctx;
    W->state = state;
    W->A = SA;
    W->B = SB;
    W->maxdeg = flint_malloc(n * sizeof(ulong));
    W->bound = flint_malloc(n * sizeof(slong));
    W->s = flint_malloc(n * sizeof(ulong));
    W->pw = flint_malloc(n * sizeof(gr_ptr));
    for (l = 0; l < n; l++)
    {
        W->maxdeg[l] = FLINT_MAX(SA->deg[l], SB->deg[l]);
        W->pw[l] = NULL;
    }
    W->hlen = W->halloc = 0;
    W->hpos = NULL;
    W->hpoly = NULL;
    W->dlen = W->dalloc = 0;
    W->dpos = NULL;
    W->dpoly = NULL;
    GR_TMP_INIT_VEC(W->alpha, n, cctx);
    GR_TMP_INIT3(W->z0, W->tmp, c, cctx);
    gr_mpoly_init(Gs, ctx);

    if (!okA || !okB)
    {
        status = GR_UNABLE;
        goto cleanup;
    }

    for (l = 0; l < n; l++)
    {
        W->pw[l] = flint_malloc((W->maxdeg[l] + 1) * sz);
        _gr_vec_init(W->pw[l], W->maxdeg[l] + 1, cctx);
    }

    /* the degree bounds */
    for (l = 0; l <= n && status == GR_SUCCESS; l++)
        status |= _sep_bound((l < n) ? W->bound + l : &W->tbound, W, l);
    if (status != GR_SUCCESS)
        goto cleanup;

    for (l = 0; l < n; l++)
        if (W->bound[l] != 0)
            break;

    if (l == n || W->tbound == 0)
    {
        /* the GCD is the monomial x^gmin */
        for (l = 0; l < n; l++)
        {
            W->bound[l] = 0;
            e[l] = 0;
        }
        status |= gr_one(c, cctx);
        status |= gr_mpoly_push_term_scalar_ui(Gs, c, e, ctx);
        status |= _sep_certify(&done, G, Abar, Bbar, Gs, gmin, A, B, W);
        if (!done)
            status |= GR_UNABLE;
        goto cleanup;
    }

    for (restart = 0; restart <= SEP_RESTARTS && !done && status == GR_SUCCESS; restart++)
    {
        status |= _sep_points(W);
        status |= gr_mpoly_zero(Gs, ctx);
        N = SEP_N0;

        for (round = 0; round < SEP_ROUNDS && !done && status == GR_SUCCESS; round++)
        {
            slong v = 0, count, ncand = 0, newterms = 0, j, nhc;
            slong cand[3], * hc;
            int zero_mu, ok;
            gr_poly_t t, qq;

            /* s, zero for the variables not in G */
            for (l = 0; l < n; l++)
                W->s[l] = (W->bound[l] == 0) ? 0 : n_randint(state, N);
            _sep_set_ydeg(SA, W->s, n);
            _sep_set_ydeg(SB, W->s, n);
            if (SA->ymax - SA->ymin > SEP_MAX_YDEG || SB->ymax - SB->ymin > SEP_MAX_YDEG)
            {
                status = GR_UNABLE;
                break;
            }

            status = _sep_image(W, &zero_mu);
            if (status != GR_SUCCESS)
            {
                status = GR_SUCCESS;
                if (zero_mu)
                {
                    /* G vanishes at the point of z0: start again */
                    status |= _sep_points(W);
                    status |= gr_mpoly_zero(Gs, ctx);
                }
                N = 2 * N;
                continue;
            }

            if (W->hlen == 1)
            {
                /* phi(G) / y^v in z alone: G = 1 (if the bounds say so), or
                   every term collided and the content removal lost them */
                if (W->hpoly[0].length == 1)
                {
                    gr_mpoly_t One;
                    gr_mpoly_init(One, ctx);
                    status |= gr_mpoly_one(One, ctx);
                    status |= _sep_certify(&done, G, Abar, Bbar, One, gmin, A, B, W);
                    gr_mpoly_clear(One, ctx);
                }
                continue;
            }

            gr_poly_init(t, cctx);
            gr_poly_init(qq, cctx);
            status |= _sep_known_init(K, Gs, W);

            /* the candidates for v: the most frequent value from the
               recovered terms, and the values putting the known terms of
               least and largest s.e at the ends of H; the one with the
               most evidence (then the fewest unexplained degrees) wins */
            hc = flint_malloc((W->hlen + 1) * sizeof(slong));
            status |= _sep_vote(hc, &nhc, W, e, c, t, qq);
            {
                slong best = 0, m, cnt;
                for (j = 0; j < nhc; j++)
                {
                    for (cnt = 0, m = 0; m < nhc; m++)
                        cnt += (hc[m] == hc[j]);
                    if (cnt > best)
                    {
                        best = cnt;
                        cand[0] = hc[j];
                        ncand = 1;
                    }
                }
            }
            if (K->length > 0)
            {
                slong cc[2], m;
                cc[0] = K->ypos[K->perm[0]] - W->hpos[0];
                cc[1] = K->ypos[K->perm[K->length - 1]] - W->hpos[W->hlen - 1];
                for (m = 0; m < 2; m++)
                {
                    for (j = 0; j < ncand && cand[j] != cc[m]; j++)
                        ;
                    if (cc[m] >= 0 && j == ncand)
                        cand[ncand++] = cc[m];
                }
            }

            if (ncand == 0)
            {
                flint_free(hc);
                _sep_known_clear(K, cctx);
                gr_poly_clear(t, cctx);
                gr_poly_clear(qq, cctx);
                N = 2 * N;
                continue;
            }

            {
                slong best_score = -1, best_count = WORD_MAX, sc;
                v = cand[0];
                for (j = 0; j < ncand; j++)
                {
                    sc = _sep_score(W, K, cand[j], hc, nhc);
                    status |= _sep_diff(&count, W, K, cand[j]);
                    if (sc > best_score || (sc == best_score && count < best_count))
                    {
                        best_score = sc;
                        best_count = count;
                        v = cand[j];
                    }
                }
            }
            flint_free(hc);
            status |= _sep_diff(&count, W, K, v);

            /* the terms of the difference */
            for (i = 0; i < W->dlen && status == GR_SUCCESS; i++)
            {
                status |= _sep_recover(&ok, e, c, W->dpoly + i, W, t, qq);
                if (ok && _sep_dot(W->s, e, n) - v == W->dpos[i])
                {
                    status |= gr_mpoly_push_term_scalar_ui(Gs, c, e, ctx);
                    newterms++;
                }
            }

            _sep_known_clear(K, cctx);
            gr_poly_clear(t, cctx);
            gr_poly_clear(qq, cctx);

            if (newterms > 0)
            {
                gr_mpoly_sort_terms(Gs, ctx);
                status |= gr_mpoly_combine_like_terms(Gs, ctx);
            }

            if (count == 0 || count == newterms)
            {
                /* everything is explained (now) */
                status |= _sep_certify(&done, G, Abar, Bbar, Gs, gmin, A, B, W);
                if (done)
                    break;
            }

            if (newterms == 0)
                N = 2 * N;
            else
                N = FLINT_MAX(SEP_N0, 4 * (count - newterms));
        }
    }

    if (status == GR_SUCCESS && !done)
        status = GR_UNABLE;

cleanup:
    for (l = 0; l < n; l++)
    {
        if (W->pw[l] != NULL)
        {
            _gr_vec_clear(W->pw[l], W->maxdeg[l] + 1, cctx);
            flint_free(W->pw[l]);
        }
    }
    flint_free(W->pw);
    for (i = 0; i < W->halloc; i++)
        gr_poly_clear(W->hpoly + i, cctx);
    flint_free(W->hpoly);
    flint_free(W->hpos);
    for (i = 0; i < W->dalloc; i++)
        gr_poly_clear(W->dpoly + i, cctx);
    flint_free(W->dpoly);
    flint_free(W->dpos);
    flint_free(W->maxdeg);
    flint_free(W->bound);
    flint_free(W->s);
    gr_mpoly_clear(Gs, ctx);
    GR_TMP_CLEAR3(W->z0, W->tmp, c, cctx);
    GR_TMP_CLEAR_VEC(W->alpha, n, cctx);
    flint_rand_clear(state);
    _sep_poly_clear(SA);
    _sep_poly_clear(SB);
    flint_free(minA);

    return status;
}
