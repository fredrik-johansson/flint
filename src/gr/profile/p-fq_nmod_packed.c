/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    The packed fq_nmod ring against the fq_nmod ring of the same field:
    elements, vectors, polynomials, matrices and multivariate polynomials
    through the generic gr code, plus the typed fq_nmod_mpoly for the last.
    Prints times in seconds and the ratio fq_nmod / packed.
*/

#include <string.h>
#include <time.h>
#include "ulong_extras.h"
#include "fq_nmod.h"
#include "fq_nmod_mpoly.h"
#include "gr.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mat.h"
#include "gr_mpoly.h"

static double
wall(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

#define TIME(res, stmt)                                                     \
    do {                                                                    \
        double _best = 1e300, _t;                                           \
        slong _reps = 1, _i;                                                \
        int _r;                                                             \
        for (;;)                                                            \
        {                                                                   \
            _t = wall();                                                    \
            for (_i = 0; _i < _reps; _i++) { stmt; }                        \
            _t = wall() - _t;                                               \
            if (_t > 0.02 || _reps >= (WORD(1) << 24)) break;               \
            _reps *= 2;                                                     \
        }                                                                   \
        for (_r = 0; _r < 3; _r++)                                          \
        {                                                                   \
            _t = wall();                                                    \
            for (_i = 0; _i < _reps; _i++) { stmt; }                        \
            _t = (wall() - _t) / _reps;                                     \
            if (_t < _best) _best = _t;                                     \
        }                                                                   \
        (res) = _best;                                                      \
    } while (0)

static void
report(const char * field, const char * op, double tf, double tp)
{
    flint_printf("%-16s %-22s %11.3e %11.3e %7.2f\n", field, op, tf, tp, tf / tp);
    fflush(stdout);
}

/* Nonzero random elements, the same in R for the same seed: drawn in the
   fq_nmod ring F and converted. */
static void
_randvec(gr_ptr v, slong len, gr_ctx_t R, gr_ctx_t F, ulong seed)
{
    flint_rand_t st;
    fq_nmod_t x;
    slong i;

    flint_rand_init(st);
    flint_rand_set_seed(st, seed, seed + 1);
    fq_nmod_init(x, GR_CTX_DATA_AS_PTR(F));
    for (i = 0; i < len; i++)
    {
        fq_nmod_rand_not_zero(x, st, GR_CTX_DATA_AS_PTR(F));
        GR_MUST_SUCCEED(gr_set_other(GR_ENTRY(v, i, R->sizeof_elem), x, F, R));
    }
    fq_nmod_clear(x, GR_CTX_DATA_AS_PTR(F));
    flint_rand_clear(st);
}

/* One operation on random data in ring R; returns the time. */
static double
time_op(gr_ctx_t R, gr_ctx_t F, const char * op, slong n, flint_rand_t state)
{
    gr_ptr a, b, c;
    gr_mat_t A, B, C;
    double t = 0;
    int status = GR_SUCCESS;
    slong m = (n < 1) ? 1 : n;

    GR_TMP_INIT_VEC(a, 2 * m, R);
    GR_TMP_INIT_VEC(b, 2 * m, R);
    GR_TMP_INIT_VEC(c, 4 * m, R);
    _randvec(a, 2 * m, R, F, 1);
    _randvec(b, 2 * m, R, F, 2);

    if (!strcmp(op, "mul"))
        TIME(t, status |= gr_mul(c, a, b, R));
    else if (!strcmp(op, "inv"))
        TIME(t, status |= gr_inv(c, a, R));
    else if (!strcmp(op, "vec_add"))
        TIME(t, status |= _gr_vec_add(c, a, b, n, R));
    else if (!strcmp(op, "vec_dot"))
        TIME(t, status |= _gr_vec_dot(c, NULL, 0, a, b, n, R));
    else if (!strcmp(op, "poly_mul"))
        TIME(t, status |= _gr_poly_mul(c, a, n, b, n, R));
    else if (!strcmp(op, "poly_divrem"))
    {
        status |= gr_one(GR_ENTRY(b, n - 1, R->sizeof_elem), R);
        TIME(t, status |= _gr_poly_divrem(c, GR_ENTRY(c, 2 * n, R->sizeof_elem), a, 2 * n, b, n, R));
    }
    else if (!strcmp(op, "mat_mul"))
    {
        gr_mat_init(A, n, n, R);
        gr_mat_init(B, n, n, R);
        gr_mat_init(C, n, n, R);
        _randvec(A->entries, n * n, R, F, 3);
        _randvec(B->entries, n * n, R, F, 4);
        TIME(t, status |= gr_mat_mul(C, A, B, R));
        gr_mat_clear(A, R);
        gr_mat_clear(B, R);
        gr_mat_clear(C, R);
    }

    if (status != GR_SUCCESS)
        flint_printf("# %s failed\n", op);

    GR_TMP_CLEAR_VEC(a, 2 * m, R);
    GR_TMP_CLEAR_VEC(b, 2 * m, R);
    GR_TMP_CLEAR_VEC(c, 4 * m, R);
    return t;
}

/* gr_mpoly products: generic code over the fq_nmod ring, the packed ring's
   kernel method, and fq_nmod_mpoly directly. */
static void
time_mpoly(const char * field, gr_ctx_t F, gr_ctx_t K, slong len, flint_rand_t state)
{
    gr_mpoly_ctx_t PF, PK;
    gr_mpoly_t a, b, c, ka, kb, kc;
    fq_nmod_mpoly_ctx_t tctx;
    fq_nmod_mpoly_t ta, tb, tc;
    double tf, tk, tt, tg;
    char name[40];

    gr_mpoly_ctx_init(PF, F, 4, ORD_DEGREVLEX);
    gr_mpoly_ctx_init(PK, K, 4, ORD_DEGREVLEX);
    gr_mpoly_init(a, PF); gr_mpoly_init(b, PF); gr_mpoly_init(c, PF);
    gr_mpoly_init(ka, PK); gr_mpoly_init(kb, PK); gr_mpoly_init(kc, PK);

    GR_MUST_SUCCEED(gr_mpoly_randtest_bound(a, state, len, 12, PF));
    GR_MUST_SUCCEED(gr_mpoly_randtest_bound(b, state, len, 12, PF));
    GR_MUST_SUCCEED(gr_mpoly_set_other(ka, a, PF, PK));
    GR_MUST_SUCCEED(gr_mpoly_set_other(kb, b, PF, PK));

    fq_nmod_mpoly_ctx_init(tctx, 4, ORD_DEGREVLEX, GR_CTX_DATA_AS_PTR(F));
    fq_nmod_mpoly_init(ta, tctx); fq_nmod_mpoly_init(tb, tctx); fq_nmod_mpoly_init(tc, tctx);
    fq_nmod_mpoly_randtest_bound(ta, state, len, 12, tctx);
    fq_nmod_mpoly_randtest_bound(tb, state, len, 12, tctx);

    TIME(tf, GR_MUST_SUCCEED(gr_mpoly_mul(c, a, b, PF)));
    TIME(tk, GR_MUST_SUCCEED(GR_MPOLY_BINARY_OP(K, MPOLY_MUL)(kc, ka, kb, PK)));
    TIME(tt, fq_nmod_mpoly_mul(tc, ta, tb, tctx));
    TIME(tg, GR_MUST_SUCCEED(gr_mpoly_mul(kc, ka, kb, PK)));

    flint_sprintf(name, "mpoly_mul %wd", len);
    report(field, name, tf, tk);
    flint_sprintf(name, "  generic over packed");
    report(field, name, tf, tg);

    fq_nmod_mpoly_clear(ta, tctx); fq_nmod_mpoly_clear(tb, tctx); fq_nmod_mpoly_clear(tc, tctx);
    fq_nmod_mpoly_ctx_clear(tctx);
    gr_mpoly_clear(a, PF); gr_mpoly_clear(b, PF); gr_mpoly_clear(c, PF);
    gr_mpoly_clear(ka, PK); gr_mpoly_clear(kb, PK); gr_mpoly_clear(kc, PK);
    gr_mpoly_ctx_clear(PF);
    gr_mpoly_ctx_clear(PK);
}

int
main(void)
{
    static const struct { ulong p; slong d; } fields[] = {
        {3, 5}, {UWORD(1073741789), 3}, {UWORD(4611686018427387847), 2}, {101, 12}};
    slong i;
    flint_rand_t state;

    flint_rand_init(state);
    flint_printf("%-16s %-22s %11s %11s %7s\n", "field", "operation", "fq_nmod", "packed", "ratio");

    for (i = 0; i < 4; i++)
    {
        gr_ctx_t F, K;
        char field[40];
        struct { const char * op; slong n; } ops[] = {
            {"mul", 1}, {"inv", 1}, {"vec_add", 100}, {"vec_dot", 100},
            {"poly_mul", 10}, {"poly_mul", 100}, {"poly_mul", 1000},
            {"poly_divrem", 100}, {"mat_mul", 30}};
        slong j;

        gr_ctx_init_fq_nmod(F, fields[i].p, fields[i].d, "a");
        _gr_ctx_init_fq_nmod_packed_from_ref(K, GR_CTX_DATA_AS_PTR(F));
        flint_sprintf(field, "%wu^%wd", fields[i].p, fields[i].d);
        if (fields[i].p > 1000)
            flint_sprintf(field, "2^%wd^%wd", (slong) FLINT_BIT_COUNT(fields[i].p), fields[i].d);

        for (j = 0; j < (slong) (sizeof(ops) / sizeof(ops[0])); j++)
        {
            char name[40];
            double tf = time_op(F, F, ops[j].op, ops[j].n, state);
            double tp = time_op(K, F, ops[j].op, ops[j].n, state);
            if (ops[j].n > 1)
                flint_sprintf(name, "%s %wd", ops[j].op, ops[j].n);
            else
                flint_sprintf(name, "%s", ops[j].op);
            report(field, name, tf, tp);
        }

        time_mpoly(field, F, K, 30, state);
        time_mpoly(field, F, K, 300, state);

        gr_ctx_clear(F);
    }

    flint_rand_clear(state);
    flint_cleanup_master();
    return 0;
}
