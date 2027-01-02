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
    found by Brown's method: univariate GCDs in y at points z = b, scaled
    to the leading or trailing coefficient gamma(b) (gamma the GCD of
    those of phi(A) and phi(B)) or to a guess of the leading coefficient
    from the known terms, Newton interpolation of a random combination of
    the coefficients in y until one more point changes nothing (at most
    deg gamma + a bound on the total degree of G + 1 points), Lagrange
    interpolation of all, and the primitive part in y. The powers of y
    common to the images are removed first, so the image is phi(G) / y^v
    with v the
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

    As in the paper, the polynomial interpolated (the target) may be a
    cofactor instead of G: the one with the fewest terms in a first
    univariate image. The images of the cofactor are a(y) / g(y), its
    scale the leading (trailing) coefficient of phi(A); then G = A / Abar
    must divide B, with the same degree bounds as certificate.

    The entries of s are below N, which starts small (the degrees in y,
    hence the cost of the univariate GCDs, grow with N; collisions are
    rare with many variables) and is doubled when fewer than half the
    unexplained degrees in y give terms (the missing terms collide only
    among themselves).
*/

#define SEP_MIN_CARDINALITY 65536
#define SEP_MAX_YDEG (WORD(1) << 22)
#define SEP_N0 8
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
    slong * share;      /* the first variable whose exponent differs from
                           that of the previous term */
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
    int target;         /* the polynomial interpolated: 0 for G, 1 for
                           A / G, 2 for B / G (essential parts) */
    slong * rbound;     /* upper bounds for its degrees, */
    slong rtbound;      /* and its total degree */
    slong cnt[3];       /* the terms of the univariate images of G, A / G
                           and B / G by _sep_choose_target (-1: unknown) */
    ulong * s;
    gr_ptr alpha;       /* nvars distinct roots */
    gr_ptr z0;
    gr_ptr * pw;        /* (b - alpha_l)^k, k <= maxdeg[l] */
    gr_ptr pref;        /* products of powers, for _sep_eval */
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
    S->share = flint_malloc(A->length * sizeof(slong));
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

    for (i = 0; i < A->length; i++)
    {
        j = 0;
        if (i > 0)
            while (j < n - 1 && S->exps[n * i + j] == S->exps[n * (i - 1) + j])
                j++;
        S->share[i] = j;
    }

    return ok;
}

static void
_sep_poly_clear(_sep_poly_struct * S)
{
    flint_free(S->exps);
    flint_free(S->deg);
    flint_free(S->ydeg);
    flint_free(S->share);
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
    Whether f = c prod (z - alpha_l)^(e_l) with e_l <= rbound[l]: then sets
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
        while (len > 1 && (slong) e[l] < W->rbound[l])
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

/* the dense image a(y) of S at the point of the powers (S->ymin removed);
   the products of the powers over the first variables are shared by
   consecutive terms */
static int
_sep_eval(gr_poly_t a, _sep_struct * W, const _sep_poly_struct * S)
{
    gr_ctx_struct * cctx = W->cctx;
    slong i, l, n = W->nvars, len = S->ymax - S->ymin + 1, sz = cctx->sizeof_elem;
    gr_ptr pref = W->pref;
    int status = GR_SUCCESS;

    gr_poly_fit_length(a, len, cctx);
    status |= _gr_vec_zero(a->coeffs, len, cctx);
    for (i = 0; i < S->length; i++)
    {
        const ulong * e = S->exps + n * i;
        gr_ptr c = GR_ENTRY(a->coeffs, S->ydeg[i] - S->ymin, sz);

        for (l = S->share[i]; l < n; l++)
        {
            gr_ptr p = GR_ENTRY(pref, l, sz);
            if (l == 0)
                status |= gr_set(p, GR_ENTRY(W->pw[0], e[0], sz), cctx);
            else if (e[l] == 0)
                status |= gr_set(p, GR_ENTRY(pref, l - 1, sz), cctx);
            else
                status |= gr_mul(p, GR_ENTRY(pref, l - 1, sz), GR_ENTRY(W->pw[l], e[l], sz), cctx);
        }
        status |= gr_addmul(c, GR_ENTRY(S->coeffs, i, sz), GR_ENTRY(pref, n - 1, sz), cctx);
    }
    _gr_poly_set_length(a, len, cctx);
    _gr_poly_normalise(a, cctx);

    return status;
}

/* the leading (trailing, if trail) coefficient in y of phi(S) */
static int
_sep_end(gr_poly_t lc, _sep_struct * W, const _sep_poly_struct * S, int trail, gr_poly_t t)
{
    slong i, sz = W->cctx->sizeof_elem;
    ulong d = trail ? S->ymin : S->ymax;
    int status = gr_poly_zero(lc, W->cctx);

    for (i = 0; i < S->length; i++)
    {
        if (S->ydeg[i] != d)
            continue;
        status |= _sep_expand(t, GR_ENTRY(S->coeffs, i, sz), S->exps + W->nvars * i, W);
        status |= gr_poly_add(lc, lc, t, W->cctx);
    }

    return status;
}

/* gamma = the gcd of the leading (trailing) coefficients of phi(A) and
   phi(B) in y, a multiple of that of phi(G); for the cofactor targets,
   that of phi(A) or phi(B) */
static int
_sep_end_gcd(gr_poly_t gam, _sep_struct * W, int trail)
{
    gr_poly_t a, b, t;
    int status = GR_SUCCESS;

    gr_poly_init(a, W->cctx);
    gr_poly_init(b, W->cctx);
    gr_poly_init(t, W->cctx);
    if (W->target != 2)
        status |= _sep_end(a, W, W->A, trail, t);
    if (W->target != 1)
        status |= _sep_end(b, W, W->B, trail, t);
    if (W->target == 0)
        status |= gr_poly_gcd(gam, a, b, W->cctx);
    else
        gr_poly_swap(gam, (W->target == 1) ? a : b, W->cctx);
    gr_poly_clear(a, W->cctx);
    gr_poly_clear(b, W->cctx);
    gr_poly_clear(t, W->cctx);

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
    C[i k + l] = the coefficient of z^i in the Lagrange basis polynomial of
    the point x_l (of k points): the polynomial of degree < k with the
    values v at the points has the coefficients C v.
*/
static int
_sep_lagrange_matrix(gr_ptr C, gr_srcptr xs, slong k, gr_ctx_t cctx)
{
    slong i, l, sz = cctx->sizeof_elem;
    gr_ptr M, q, t;
    int status = GR_SUCCESS;

    GR_TMP_INIT_VEC(M, k + 1, cctx);
    GR_TMP_INIT_VEC(q, k, cctx);
    GR_TMP_INIT(t, cctx);

    /* M = prod (z - x_l) */
    status |= gr_one(M, cctx);
    for (l = 0; l < k; l++)
    {
        gr_srcptr x = GR_ENTRY(xs, l, sz);
        status |= gr_set(GR_ENTRY(M, l + 1, sz), GR_ENTRY(M, l, sz), cctx);
        for (i = l; i >= 1; i--)
        {
            status |= gr_mul(t, x, GR_ENTRY(M, i, sz), cctx);
            status |= gr_sub(GR_ENTRY(M, i, sz), GR_ENTRY(M, i - 1, sz), t, cctx);
        }
        status |= gr_mul(M, M, x, cctx);
        status |= gr_neg(M, M, cctx);
    }

    for (l = 0; l < k && status == GR_SUCCESS; l++)
    {
        gr_srcptr x = GR_ENTRY(xs, l, sz);

        /* q = M / (z - x), then divided by q(x) */
        status |= gr_set(GR_ENTRY(q, k - 1, sz), GR_ENTRY(M, k, sz), cctx);
        for (i = k - 1; i >= 1; i--)
        {
            status |= gr_mul(t, x, GR_ENTRY(q, i, sz), cctx);
            status |= gr_add(GR_ENTRY(q, i - 1, sz), GR_ENTRY(M, i, sz), t, cctx);
        }
        status |= _gr_poly_evaluate(t, q, k, x, cctx);
        status |= gr_inv(t, t, cctx);
        for (i = 0; i < k; i++)
            status |= gr_mul(GR_ENTRY(C, i * k + l, sz), GR_ENTRY(q, i, sz), t, cctx);
    }

    GR_TMP_CLEAR(t, cctx);
    GR_TMP_CLEAR_VEC(q, k, cctx);
    GR_TMP_CLEAR_VEC(M, k + 1, cctx);

    return status;
}

/* ways of scaling the image GCDs for the interpolation */
#define SEP_MAX_SCALES 2

typedef struct
{
    gr_poly_struct * sigma; /* the leading (trailing) coefficient wanted */
    int trail;
    slong limit;            /* at most this many points */
    int need_stable;        /* a guess: must stop early */
}
_sep_scale_struct;

/*
    The image H = phi(G) / (y^v mu) for the current s, with mu making its
    value at (z0, 1) one, into W->hpos (increasing), W->hpoly. The monic
    image GCDs g at the points b are scaled for each of the nsc ways in
    sc: to have the leading (trailing, if trail) coefficient sigma(b),
    where sigma is a multiple of that coefficient of phi(G) (as the GCD of
    those of phi(A) and phi(B)) or a guess of it (then with need_stable).
    The first way for which one more point changes nothing in the Newton
    interpolation of a random combination of the coefficients in y, or
    which reaches its limit of points without need_stable, wins, and all
    the coefficients are interpolated (Lagrange, by dot products). The
    points are shared, so a wrong guess costs no image GCDs. Returns
    GR_UNABLE when all fail (or too many points are unlucky, or the value
    at z0 vanishes: then *zero_mu is set).
*/
static int
_sep_image(_sep_struct * W, int * zero_mu, const _sep_scale_struct * sc, slong nsc)
{
    gr_ctx_struct * cctx = W->cctx;
    slong n = W->nvars, sz = cctx->sizeof_elem;
    slong k, i, j, o, m, npos = 0, curdeg = -1, imgdeg = -1, attempts, maxattempts, cap = 0;
    slong * pos = NULL, * where = NULL;
    gr_ptr * vals = NULL;   /* vals[i]: the values of position i at the points */
    gr_ptr rc = NULL;       /* the random combination */
    gr_ptr xs, u, b, w, d, bv, scale, nf, C, v;
    gr_poly_t a, bb, g, t, r;
    int alive[SEP_MAX_SCALES];
    int status = GR_SUCCESS, win = -1;

    FLINT_ASSERT(nsc >= 1 && nsc <= SEP_MAX_SCALES);

    *zero_mu = 0;
    W->hlen = 0;

    for (o = 0; o < nsc; o++)
    {
        alive[o] = 1;
        cap = FLINT_MAX(cap, sc[o].limit);
    }
    maxattempts = 2 * cap + 20;

    gr_poly_init(a, cctx);
    gr_poly_init(bb, cctx);
    gr_poly_init(g, cctx);
    gr_poly_init(t, cctx);
    gr_poly_init(r, cctx);
    GR_TMP_INIT_VEC(xs, cap, cctx);
    GR_TMP_INIT_VEC(u, cap, cctx);
    GR_TMP_INIT_VEC(bv, n, cctx);
    GR_TMP_INIT_VEC(scale, nsc * cap, cctx);    /* scale[o cap + k] */
    GR_TMP_INIT_VEC(nf, nsc * cap, cctx);       /* the Newton forms */
    GR_TMP_INIT4(b, w, d, v, cctx);

    k = 0;
    for (attempts = 0; attempts < maxattempts && win < 0; attempts++)
    {
        int bad = 0, any;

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

        if (W->target != 0)
        {
            /* the image of the cofactor, made monic */
            status |= gr_poly_divexact(t, (W->target == 1) ? a : bb, g, cctx);
            status |= gr_poly_make_monic(t, t, cctx);
            if (status != GR_SUCCESS)
                break;
        }

        if (g->length - 1 < curdeg || curdeg < 0)
        {
            /* the first point, or the earlier ones were unlucky */
            for (i = 0; i < npos; i++)
            {
                _gr_vec_clear(vals[i], cap, cctx);
                flint_free(vals[i]);
            }
            npos = 0;
            k = 0;
            curdeg = g->length - 1;
            imgdeg = (W->target == 0) ? curdeg : t->length - 1;
            where = flint_realloc(where, (imgdeg + 1) * sizeof(slong));
            for (j = 0; j <= imgdeg; j++)
                where[j] = -1;
        }

        if (W->target != 0)
            gr_poly_swap(g, t, cctx);   /* g is now the image of the target */

        /* the scales sigma(b) / (the coefficient at that end) */
        for (o = 0; o < nsc && !bad; o++)
        {
            gr_ptr c = GR_ENTRY(scale, o * cap + k, sz);
            if (!alive[o])
                continue;
            status |= gr_poly_evaluate(c, sc[o].sigma, b, cctx);
            if (sc[o].trail && status == GR_SUCCESS && gr_is_zero(c, cctx) != T_TRUE)
            {
                if (gr_is_zero(g->coeffs, cctx) == T_TRUE)
                    bad = 1;
                else
                    status |= gr_div(c, c, g->coeffs, cctx);
            }
            if (status == GR_SUCCESS && gr_is_zero(c, cctx) == T_TRUE)
                bad = 1;
        }
        if (status != GR_SUCCESS)
            break;
        if (bad)
            continue;

        /* new positions (zero at the earlier points), with random weights */
        for (j = 0; j <= imgdeg; j++)
        {
            if (where[j] >= 0 || gr_is_zero(GR_ENTRY(g->coeffs, j, sz), cctx) == T_TRUE)
                continue;
            where[j] = npos;
            pos = flint_realloc(pos, (npos + 1) * sizeof(slong));
            vals = flint_realloc(vals, (npos + 1) * sizeof(gr_ptr));
            pos[npos] = j;
            vals[npos] = flint_malloc(cap * sz);
            _gr_vec_init(vals[npos], cap, cctx);
            npos++;
        }
        if (r->length < npos)
        {
            gr_poly_fit_length(r, npos, cctx);
            for (i = r->length; i < npos; i++)
                status |= _sep_rand(GR_ENTRY(r->coeffs, i, sz), W);
            _gr_poly_set_length(r, npos, cctx);
        }
        rc = r->coeffs;

        /* the values, and their random combination d */
        status |= gr_zero(d, cctx);
        for (i = 0; i < npos; i++)
        {
            gr_srcptr c = GR_ENTRY(g->coeffs, pos[i], sz);
            status |= gr_set(GR_ENTRY(vals[i], k, sz), c, cctx);
            status |= gr_addmul(d, c, GR_ENTRY(rc, i, sz), cctx);
        }

        /* w = 1 / prod (b - x_i), u_i = b - x_i */
        status |= gr_one(w, cctx);
        for (i = 0; i < k; i++)
        {
            status |= gr_sub(GR_ENTRY(u, i, sz), b, GR_ENTRY(xs, i, sz), cctx);
            status |= gr_mul(w, w, GR_ENTRY(u, i, sz), cctx);
        }
        status |= gr_inv(w, w, cctx);
        status |= gr_set(GR_ENTRY(xs, k, sz), b, cctx);
        if (status != GR_SUCCESS)
            break;

        /* one Newton step for each way; a way wins by stopping early, or
           (without need_stable) by its limit; a guess dies at its limit */
        any = 0;
        for (o = 0; o < nsc && win < 0; o++)
        {
            gr_ptr c = GR_ENTRY(nf, o * cap, sz);

            if (!alive[o])
                continue;

            if (k == 0)
                status |= gr_zero(v, cctx);
            else
            {
                status |= gr_set(v, GR_ENTRY(c, k - 1, sz), cctx);
                for (m = k - 2; m >= 0; m--)
                {
                    status |= gr_mul(v, v, GR_ENTRY(u, m, sz), cctx);
                    status |= gr_add(v, v, GR_ENTRY(c, m, sz), cctx);
                }
            }
            status |= gr_neg(v, v, cctx);
            status |= gr_addmul(v, d, GR_ENTRY(scale, o * cap + k, sz), cctx);
            status |= gr_mul(GR_ENTRY(c, k, sz), v, w, cctx);

            if (k >= 1 && gr_is_zero(GR_ENTRY(c, k, sz), cctx) == T_TRUE)
                win = o;
            else if (k + 1 >= sc[o].limit)
            {
                if (sc[o].need_stable)
                    alive[o] = 0;
                else
                    win = o;
            }
            any |= alive[o];
        }
        k++;
        if (win < 0 && !any)
            break;
    }

    if (status != GR_SUCCESS || win < 0)
    {
        status |= GR_UNABLE;
        goto cleanup;
    }

    /* all the coefficients, sorted by position */
    GR_TMP_INIT_VEC(C, k * k, cctx);
    status |= _sep_lagrange_matrix(C, xs, k, cctx);
    _sep_fit_h(W, npos);
    {
        slong next = 0;
        for (j = 0; j <= imgdeg && status == GR_SUCCESS; j++)
        {
            gr_poly_struct * h;
            if (where[j] < 0)
                continue;
            i = where[j];
            h = W->hpoly + next;
            W->hpos[next] = j;
            status |= _gr_vec_mul(vals[i], vals[i], GR_ENTRY(scale, win * cap, sz), k, cctx);
            gr_poly_fit_length(h, k, cctx);
            for (m = 0; m < k; m++)
                status |= _gr_vec_dot(GR_ENTRY(h->coeffs, m, sz), NULL, 0,
                                GR_ENTRY(C, m * k, sz), vals[i], k, cctx);
            _gr_poly_set_length(h, k, cctx);
            _gr_poly_normalise(h, cctx);
            if (h->length > 0)
                next++;
        }
        W->hlen = next;
    }
    GR_TMP_CLEAR_VEC(C, k * k, cctx);

    if (status != GR_SUCCESS || W->hlen == 0)
    {
        status |= GR_UNABLE;
        goto cleanup;
    }

    /* the primitive part in y: the content is that of two coefficients,
       unless one of the others is not divisible by it */
    status |= gr_poly_gcd(t, W->hpoly + 0, W->hpoly + W->hlen - 1, cctx);
    if (t->length > 1)
    {
        for (i = 1; i < W->hlen - 1 && t->length > 1 && status == GR_SUCCESS; i++)
        {
            status |= gr_poly_divrem(a, bb, W->hpoly + i, t, cctx);
            if (bb->length != 0)
                status |= gr_poly_gcd(t, t, W->hpoly + i, cctx);
        }
        if (t->length > 1)
            for (i = 0; i < W->hlen; i++)
                status |= gr_poly_divexact(W->hpoly + i, W->hpoly + i, t, cctx);
    }

    /* the scale: one at (z0, 1) */
    status |= gr_zero(w, cctx);
    for (i = 0; i < W->hlen; i++)
    {
        status |= gr_poly_evaluate(b, W->hpoly + i, W->z0, cctx);
        status |= gr_add(w, w, b, cctx);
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
        _gr_vec_clear(vals[i], cap, cctx);
        flint_free(vals[i]);
    }
    flint_free(vals);
    flint_free(pos);
    flint_free(where);
    GR_TMP_CLEAR4(b, w, d, v, cctx);
    GR_TMP_CLEAR_VEC(nf, nsc * cap, cctx);
    GR_TMP_CLEAR_VEC(scale, nsc * cap, cctx);
    GR_TMP_CLEAR_VEC(bv, n, cctx);
    GR_TMP_CLEAR_VEC(u, cap, cctx);
    GR_TMP_CLEAR_VEC(xs, cap, cctx);
    gr_poly_clear(a, cctx);
    gr_poly_clear(bb, cctx);
    gr_poly_clear(g, cctx);
    gr_poly_clear(t, cctx);
    gr_poly_clear(r, cctx);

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
    Whether the target T* (exponents without the monomial content) gives
    the GCD: G = T* x^gmin dividing A and B (target 0), or G = A / (T*
    x^(minA - gmin)) dividing B (target 1, and symmetrically), with the
    degrees of G - gmin equal to the upper bounds (recomputed once if not):
    then sets G and the cofactors and *done.
*/
static int
_sep_certify(int * done, gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t Ts, const ulong * gmin, const ulong * minA,
            const ulong * minB, const gr_mpoly_t A, const gr_mpoly_t B,
            _sep_struct * W)
{
    gr_mpoly_ctx_struct * mc = W->ctx;
    mpoly_ctx_struct * mctx = GR_MPOLY_MCTX(mc);
    slong i, l, n = W->nvars, N;
    slong sz = W->cctx->sizeof_elem;
    slong * deg;
    ulong * e;
    gr_mpoly_t T, Gc, Q;
    int status = GR_SUCCESS, again, ok = 0, tight = 0;

    *done = 0;
    if (Ts->length == 0)
        return GR_SUCCESS;

    deg = flint_calloc(n, sizeof(slong));
    e = flint_malloc(n * sizeof(ulong));
    gr_mpoly_init(T, mc);
    gr_mpoly_init(Gc, mc);
    gr_mpoly_init(Q, mc);

    /* T = T* times its monomial */
    N = mpoly_words_per_exp(Ts->bits, mctx);
    for (i = 0; i < Ts->length; i++)
    {
        mpoly_get_monomial_ui(e, Ts->exps + N * i, Ts->bits, mctx);
        for (l = 0; l < n; l++)
            e[l] += (W->target == 0) ? gmin[l] : (W->target == 1) ?
                            minA[l] - gmin[l] : minB[l] - gmin[l];
        status |= gr_mpoly_push_term_scalar_ui(T, GR_ENTRY(Ts->coeffs, i, sz), e, mc);
    }
    gr_mpoly_sort_terms(T, mc);

    if (status != GR_SUCCESS)
        goto cleanup;

    if (W->target == 0)
        gr_mpoly_swap(Gc, T, mc);
    else if (gr_mpoly_divides(Gc, (W->target == 1) ? A : B, T, mc) != GR_SUCCESS)
        goto cleanup;

    /* the degrees of G, against the bounds (which may be too large, from
       unlucky points: then computed once more) */
    N = mpoly_words_per_exp(Gc->bits, mctx);
    for (i = 0; i < Gc->length; i++)
    {
        mpoly_get_monomial_ui(e, Gc->exps + N * i, Gc->bits, mctx);
        for (l = 0; l < n; l++)
            deg[l] = FLINT_MAX(deg[l], (slong) (e[l] - gmin[l]));
    }
    for (again = 0; again < 2 && status == GR_SUCCESS; again++)
    {
        tight = 1;
        for (l = 0; l < n; l++)
            if (deg[l] != W->bound[l])
                tight = 0;
        if (tight || again == 1)
            break;
        for (l = 0; l < n && status == GR_SUCCESS; l++)
            if (deg[l] < W->bound[l])
                status |= _sep_bound(W->bound + l, W, l);
    }
    if (!tight || status != GR_SUCCESS)
        goto cleanup;

    if (W->target == 0)
    {
        ok = (gr_mpoly_divides(T, A, Gc, mc) == GR_SUCCESS &&
              gr_mpoly_divides(Q, B, Gc, mc) == GR_SUCCESS);
        if (ok)
        {
            if (Abar != NULL)
                gr_mpoly_swap(Abar, T, mc);
            if (Bbar != NULL)
                gr_mpoly_swap(Bbar, Q, mc);
        }
    }
    else
    {
        ok = (gr_mpoly_divides(Q, (W->target == 1) ? B : A, Gc, mc) == GR_SUCCESS);
        if (ok)
        {
            gr_mpoly_struct * X = (W->target == 1) ? Abar : Bbar;
            gr_mpoly_struct * Y = (W->target == 1) ? Bbar : Abar;
            if (X != NULL)
                gr_mpoly_swap(X, T, mc);
            if (Y != NULL)
                gr_mpoly_swap(Y, Q, mc);
        }
    }

    if (ok)
    {
        *done = 1;
        gr_mpoly_swap(G, Gc, mc);
        status |= _sep_canonicalise(G, Abar, Bbar, mc);
    }

cleanup:
    gr_mpoly_clear(T, mc);
    gr_mpoly_clear(Gc, mc);
    gr_mpoly_clear(Q, mc);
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

static void
_sep_set_target(_sep_struct * W, int target)
{
    slong l;

    W->target = target;
    for (l = 0; l < W->nvars; l++)
        W->rbound[l] = (target == 0) ? W->bound[l] : (target == 1) ?
                            (slong) W->A->deg[l] : (slong) W->B->deg[l];
    W->rtbound = (target == 0) ? W->tbound : (target == 1) ?
                            (slong) W->A->tdeg : (slong) W->B->tdeg;
}

static slong
_sep_nonzero(const gr_poly_t a, gr_ctx_t cctx)
{
    slong i, c = 0;
    for (i = 0; i < a->length; i++)
        c += (gr_is_zero(GR_ENTRY(a->coeffs, i, cctx->sizeof_elem), cctx) != T_TRUE);
    return c;
}

/*
    The target with the fewest terms in its univariate image at a random
    point (for the current s): G, or a cofactor (the paper's choice of the
    smallest of G, A / G and B / G).
*/
static int
_sep_choose_target(_sep_struct * W)
{
    gr_ctx_struct * cctx = W->cctx;
    slong i, n = W->nvars, sz = cctx->sizeof_elem, attempt, cnt[3];
    gr_ptr b, bv;
    gr_poly_t a, bb, g, q;
    int status = GR_SUCCESS;

    _sep_set_target(W, 0);
    W->cnt[0] = W->cnt[1] = W->cnt[2] = -1;

    GR_TMP_INIT(b, cctx);
    GR_TMP_INIT_VEC(bv, n, cctx);
    gr_poly_init(a, cctx);
    gr_poly_init(bb, cctx);
    gr_poly_init(g, cctx);
    gr_poly_init(q, cctx);

    for (attempt = 0; attempt < 4 && status == GR_SUCCESS; attempt++)
    {
        status |= _sep_rand(b, W);
        for (i = 0; i < n; i++)
            status |= gr_sub(GR_ENTRY(bv, i, sz), b, GR_ENTRY(W->alpha, i, sz), cctx);
        status |= _sep_powers(W, bv);
        status |= _sep_eval(a, W, W->A);
        status |= _sep_eval(bb, W, W->B);
        if (status != GR_SUCCESS ||
            a->length != (slong) (W->A->ymax - W->A->ymin) + 1 ||
            bb->length != (slong) (W->B->ymax - W->B->ymin) + 1)
            continue;
        status |= gr_poly_gcd(g, a, bb, cctx);
        if (status != GR_SUCCESS)
            break;
        cnt[0] = _sep_nonzero(g, cctx);
        status |= gr_poly_divexact(q, a, g, cctx);
        cnt[1] = _sep_nonzero(q, cctx);
        status |= gr_poly_divexact(q, bb, g, cctx);
        cnt[2] = _sep_nonzero(q, cctx);
        if (status == GR_SUCCESS)
        {
            W->cnt[0] = cnt[0];
            W->cnt[1] = cnt[1];
            W->cnt[2] = cnt[2];
            if (cnt[1] < cnt[0] && cnt[1] <= cnt[2])
                _sep_set_target(W, 1);
            else if (cnt[2] < cnt[0] && cnt[2] < cnt[1])
                _sep_set_target(W, 2);
        }
        break;
    }

    gr_poly_clear(a, cctx);
    gr_poly_clear(bb, cctx);
    gr_poly_clear(g, cctx);
    gr_poly_clear(q, cctx);
    GR_TMP_CLEAR_VEC(bv, n, cctx);
    GR_TMP_CLEAR(b, cctx);

    return status;
}

int
_gr_mpoly_gcd_separate_ratio(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, double ratio,
            gr_mpoly_ctx_t ctx)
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
    W->rbound = flint_malloc(n * sizeof(slong));
    W->target = 0;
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
    GR_TMP_INIT_VEC(W->pref, n, cctx);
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

    /* with ratio: only if a cofactor has ratio times fewer terms than G in
       a univariate image, before the degree bounds (a test costing a few
       percent of the GCD; with s_l < SEP_N0, terms of G collide in the
       image, and the counts of G are the smaller) */
    if (ratio > 0)
    {
        for (l = 0; l < n; l++)
        {
            W->bound[l] = W->maxdeg[l];
            W->s[l] = (W->maxdeg[l] == 0) ? 0 : n_randint(state, SEP_N0);
        }
        W->tbound = FLINT_MAX(SA->tdeg, SB->tdeg);
        _sep_set_ydeg(SA, W->s, n);
        _sep_set_ydeg(SB, W->s, n);
        status |= _sep_points(W);
        status |= _sep_choose_target(W);
        if (status != GR_SUCCESS || W->target == 0 || W->cnt[W->target] < 0 ||
            (double) W->cnt[0] < ratio * (double) W->cnt[W->target])
        {
            status = GR_UNABLE;
            goto cleanup;
        }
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
        _sep_set_target(W, 0);
        status |= _sep_certify(&done, G, Abar, Bbar, Gs, gmin, minA, minB, A, B, W);
        if (!done)
            status |= GR_UNABLE;
        goto cleanup;
    }

    for (restart = 0; restart <= SEP_RESTARTS && !done && status == GR_SUCCESS; restart++)
    {
        status |= _sep_points(W);
        status |= gr_mpoly_zero(Gs, ctx);
        N = SEP_N0;

        /* the target, from a first s (zero for the variables not in G) */
        for (l = 0; l < n; l++)
            W->s[l] = (W->bound[l] == 0) ? 0 : n_randint(state, N);
        _sep_set_ydeg(SA, W->s, n);
        _sep_set_ydeg(SB, W->s, n);
        if (SA->ymax - SA->ymin > SEP_MAX_YDEG || SB->ymax - SB->ymin > SEP_MAX_YDEG)
        {
            status = GR_UNABLE;
            break;
        }
        status |= _sep_choose_target(W);

        for (round = 0; round < SEP_ROUNDS && !done && status == GR_SUCCESS; round++)
        {
            slong v = 0, count, ncand = 0, newterms = 0, j, nhc;
            slong cand[3], * hc;
            int zero_mu, ok, status_img;
            gr_poly_t t, qq, sigma, gt;

            /* s, zero for the variables not in the target */
            for (l = 0; l < n; l++)
                W->s[l] = (W->rbound[l] == 0) ? 0 : n_randint(state, N);
            _sep_set_ydeg(SA, W->s, n);
            _sep_set_ydeg(SB, W->s, n);
            if (SA->ymax - SA->ymin > SEP_MAX_YDEG || SB->ymax - SB->ymin > SEP_MAX_YDEG)
            {
                status = GR_UNABLE;
                break;
            }

            gr_poly_init(t, cctx);
            gr_poly_init(qq, cctx);
            gr_poly_init(sigma, cctx);
            gr_poly_init(gt, cctx);
            status |= _sep_known_init(K, Gs, W);

            /* the image: with the leading coefficient of phi(G*) as a guess
               for that of phi(G) (needing early termination), and with the
               GCD of the leading or trailing coefficients of phi(A) and
               phi(B), whichever has the lower degree */
            {
                _sep_scale_struct sc[2];
                slong nsc = 0;
                int trail;

                status |= _sep_end_gcd(sigma, W, 0);
                status |= _sep_end_gcd(gt, W, 1);
                trail = (gt->length > 0 && gt->length < sigma->length);
                if (trail)
                    gr_poly_swap(sigma, gt, cctx);

                if (K->length > 0)
                {
                    slong top = K->ypos[K->perm[K->length - 1]];
                    status |= gr_poly_zero(gt, cctx);
                    for (j = K->length - 1; j >= 0 && K->ypos[K->perm[j]] == top; j--)
                        status |= gr_poly_add(gt, gt, K->img + K->perm[j], cctx);
                    if (gt->length > 0)
                    {
                        sc[nsc].sigma = gt;
                        sc[nsc].trail = 0;
                        sc[nsc].limit = W->rtbound + 2;
                        sc[nsc].need_stable = 1;
                        nsc++;
                    }
                }

                sc[nsc].sigma = sigma;
                sc[nsc].trail = trail;
                sc[nsc].limit = sigma->length + W->rtbound;
                sc[nsc].need_stable = 0;
                nsc++;

                status_img = GR_UNABLE;
                zero_mu = 0;
                if (status == GR_SUCCESS && sigma->length > 0)
                    status_img = _sep_image(W, &zero_mu, sc, nsc);
            }

            if (status != GR_SUCCESS || status_img != GR_SUCCESS || W->hlen == 1)
            {
                if (status == GR_SUCCESS && status_img == GR_SUCCESS)
                {
                    /* phi(G) / y^v in z alone: G = 1 (if the bounds say so),
                       or every term collided and the content removal lost
                       them */
                    if (W->hpoly[0].length == 1)
                    {
                        gr_mpoly_t One;
                        gr_mpoly_init(One, ctx);
                        status |= gr_mpoly_one(One, ctx);
                        status |= _sep_certify(&done, G, Abar, Bbar, One, gmin, minA, minB, A, B, W);
                        gr_mpoly_clear(One, ctx);
                    }
                }
                else if (status == GR_SUCCESS)
                {
                    if (zero_mu)
                    {
                        /* G vanishes at the point of z0: start again */
                        status |= _sep_points(W);
                        status |= gr_mpoly_zero(Gs, ctx);
                    }
                    N = 2 * N;
                }
                _sep_known_clear(K, cctx);
                gr_poly_clear(t, cctx);
                gr_poly_clear(qq, cctx);
                gr_poly_clear(sigma, cctx);
                gr_poly_clear(gt, cctx);
                continue;
            }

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
                gr_poly_clear(sigma, cctx);
                gr_poly_clear(gt, cctx);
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
            gr_poly_clear(sigma, cctx);
            gr_poly_clear(gt, cctx);

            if (newterms > 0)
            {
                gr_mpoly_sort_terms(Gs, ctx);
                status |= gr_mpoly_combine_like_terms(Gs, ctx);
            }

            if (count == 0 || count == newterms)
            {
                /* everything is explained (now) */
                status |= _sep_certify(&done, G, Abar, Bbar, Gs, gmin, minA, minB, A, B, W);
                if (done)
                    break;
            }

            /* the remaining terms collide only among themselves: keep N
               while at least half the degrees give terms */
            if (2 * newterms < count)
                N = 2 * N;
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
    flint_free(W->rbound);
    flint_free(W->s);
    gr_mpoly_clear(Gs, ctx);
    GR_TMP_CLEAR3(W->z0, W->tmp, c, cctx);
    GR_TMP_CLEAR_VEC(W->pref, n, cctx);
    GR_TMP_CLEAR_VEC(W->alpha, n, cctx);
    flint_rand_clear(state);
    _sep_poly_clear(SA);
    _sep_poly_clear(SB);
    flint_free(minA);

    return status;
}

int
_gr_mpoly_gcd_separate(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar,
            const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    return _gr_mpoly_gcd_separate_ratio(G, Abar, Bbar, A, B, 0, ctx);
}
