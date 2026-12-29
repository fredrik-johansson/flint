/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Rational function arithmetic in Q(x, y, z) and GF(p)(x, y, z), which
    leans on multivariate GCD: sums of fractions with unrelated
    denominators, a telescoping product, and determinants by Gaussian
    elimination.

    Usage: p-arith [q | mod]   (default: both)
*/

#include <string.h>
#include "profiler.h"
#include "fmpz.h"
#include "fmpz_mpoly_q.h"
#include "fmpz_mod_mpoly_q.h"

static const char * vars[] = {"x", "y", "z"};

static void
report(const char * field, const char * name, double t, slong numlen, slong denlen)
{
    flint_printf("%-4s %-22s %10.3f s   (num %wd terms, den %wd terms)\n", field, name, t, numlen, denlen);
    fflush(stdout);
}

static double
seconds(timeit_t t)
{
    return t->wall * 0.001;
}

#define TEMPLATE(Q, CTX_T, FIELD)                                              \
                                                                               \
static void                                                                    \
Q ## _set_str(Q ## _t r, const char * s, CTX_T ctx)                            \
{                                                                              \
    if (Q ## _set_str_pretty(r, s, vars, ctx))                                 \
        flint_abort();                                                         \
}                                                                              \
                                                                               \
/* sum_{k=1}^n (x^2 + k y) / ((x + k y + k^2 z + 1) (y - k z)) */              \
static void                                                                    \
Q ## _bench_sum(CTX_T ctx, slong n)                                            \
{                                                                              \
    Q ## _t s, t;                                                              \
    char str[200];                                                             \
    slong k;                                                                   \
    timeit_t timer;                                                            \
                                                                               \
    Q ## _init(s, ctx);                                                        \
    Q ## _init(t, ctx);                                                        \
    timeit_start(timer);                                                       \
    for (k = 1; k <= n; k++)                                                   \
    {                                                                          \
        flint_sprintf(str, "(x^2+%wd*y)/((x+%wd*y+%wd*z+1)*(y-%wd*z))",        \
            k, k, k * k, k);                                                   \
        Q ## _set_str(t, str, ctx);                                            \
        Q ## _add(s, s, t, ctx);                                               \
    }                                                                          \
    timeit_stop(timer);                                                        \
    report(FIELD, "sum", seconds(timer), s->num.length, s->den.length);        \
    Q ## _clear(s, ctx);                                                       \
    Q ## _clear(t, ctx);                                                       \
}                                                                              \
                                                                               \
/* sum_{k=1}^n 1 / (x + k)^2 / (y + k z)  with many common factors */          \
static void                                                                    \
Q ## _bench_sum_common(CTX_T ctx, slong n)                                     \
{                                                                              \
    Q ## _t s, t;                                                              \
    char str[200];                                                             \
    slong k;                                                                   \
    timeit_t timer;                                                            \
                                                                               \
    Q ## _init(s, ctx);                                                        \
    Q ## _init(t, ctx);                                                        \
    timeit_start(timer);                                                       \
    for (k = 1; k <= n; k++)                                                   \
    {                                                                          \
        flint_sprintf(str, "(x*y+z^%wd)/((x+%wd)^2*(y+%wd*z)*(x+y+z))",        \
            k % 4, k % 7, k % 5);                                              \
        Q ## _set_str(t, str, ctx);                                            \
        Q ## _add(s, s, t, ctx);                                               \
    }                                                                          \
    timeit_stop(timer);                                                        \
    report(FIELD, "sum_common", seconds(timer), s->num.length, s->den.length); \
    Q ## _clear(s, ctx);                                                       \
    Q ## _clear(t, ctx);                                                       \
}                                                                              \
                                                                               \
/* prod_{k=1}^n (x + k y + z^2) / (x + (k+1) y + z^2), which telescopes */     \
static void                                                                    \
Q ## _bench_product(CTX_T ctx, slong n)                                        \
{                                                                              \
    Q ## _t s, t;                                                              \
    char str[200];                                                             \
    slong k;                                                                   \
    timeit_t timer;                                                            \
                                                                               \
    Q ## _init(s, ctx);                                                        \
    Q ## _init(t, ctx);                                                        \
    Q ## _one(s, ctx);                                                         \
    timeit_start(timer);                                                       \
    for (k = 1; k <= n; k++)                                                   \
    {                                                                          \
        flint_sprintf(str, "(x+%wd*y+z^2)*(x*z+%wd)/((x+%wd*y+z^2)*(y*z+%wd))", \
            k, k, k + 1, k);                                                   \
        Q ## _set_str(t, str, ctx);                                            \
        Q ## _mul(s, s, t, ctx);                                               \
    }                                                                          \
    timeit_stop(timer);                                                        \
    report(FIELD, "product", seconds(timer), s->num.length, s->den.length);    \
    Q ## _clear(s, ctx);                                                       \
    Q ## _clear(t, ctx);                                                       \
}                                                                              \
                                                                               \
/* det of the n x n matrix with entries 1/(x + i y + j z + 1) + [i = j] x,    \
   by Gaussian elimination without pivoting */                                 \
static void                                                                    \
Q ## _bench_det(CTX_T ctx, slong n)                                            \
{                                                                              \
    Q ## _struct * M;                                                          \
    Q ## _t t, u, det;                                                         \
    char str[200];                                                             \
    slong i, j, k;                                                             \
    timeit_t timer;                                                            \
                                                                               \
    M = flint_malloc(sizeof(Q ## _struct) * n * n);                            \
    for (i = 0; i < n * n; i++)                                                \
        Q ## _init(M + i, ctx);                                                \
    Q ## _init(t, ctx);                                                        \
    Q ## _init(u, ctx);                                                        \
    Q ## _init(det, ctx);                                                      \
                                                                               \
    for (i = 0; i < n; i++)                                                    \
        for (j = 0; j < n; j++)                                                \
        {                                                                      \
            flint_sprintf(str, "1/(x+%wd*y+%wd*z+1)%s", i, j, i == j ? "+x" : ""); \
            Q ## _set_str(M + i * n + j, str, ctx);                            \
        }                                                                      \
                                                                               \
    timeit_start(timer);                                                       \
    Q ## _one(det, ctx);                                                       \
    for (k = 0; k < n; k++)                                                    \
    {                                                                          \
        Q ## _mul(det, det, M + k * n + k, ctx);                               \
        for (i = k + 1; i < n; i++)                                            \
        {                                                                      \
            Q ## _div(t, M + i * n + k, M + k * n + k, ctx);                   \
            for (j = k + 1; j < n; j++)                                        \
            {                                                                  \
                Q ## _mul(u, t, M + k * n + j, ctx);                           \
                Q ## _sub(M + i * n + j, M + i * n + j, u, ctx);               \
            }                                                                  \
        }                                                                      \
    }                                                                          \
    timeit_stop(timer);                                                        \
    report(FIELD, "det", seconds(timer), det->num.length, det->den.length);    \
                                                                               \
    for (i = 0; i < n * n; i++)                                                \
        Q ## _clear(M + i, ctx);                                               \
    flint_free(M);                                                             \
    Q ## _clear(t, ctx);                                                       \
    Q ## _clear(u, ctx);                                                       \
    Q ## _clear(det, ctx);                                                     \
}                                                                              \
                                                                               \
static void                                                                    \
Q ## _bench_all(CTX_T ctx, slong scale)                                        \
{                                                                              \
    Q ## _bench_sum(ctx, 20 + 10 * (scale - 1));                               \
    Q ## _bench_sum_common(ctx, 400 * scale);                                  \
    Q ## _bench_product(ctx, 150 * scale);                                     \
    Q ## _bench_det(ctx, 5 + (scale > 1));                                     \
}

TEMPLATE(fmpz_mpoly_q, fmpz_mpoly_ctx_t, "Q")
TEMPLATE(fmpz_mod_mpoly_q, fmpz_mod_mpoly_ctx_t, "GF")

int
main(int argc, char ** argv)
{
    int do_q = 1, do_mod = 1;

    if (argc > 1)
    {
        do_q = !strcmp(argv[1], "q");
        do_mod = !strcmp(argv[1], "mod");
    }

    flint_set_num_threads(1);

    if (do_q)
    {
        fmpz_mpoly_ctx_t ctx;
        fmpz_mpoly_ctx_init(ctx, 3, ORD_LEX);
        fmpz_mpoly_q_bench_all(ctx, 2);
        fmpz_mpoly_ctx_clear(ctx);
    }

    if (do_mod)
    {
        fmpz_mod_mpoly_ctx_t ctx;
        fmpz_t p;
        fmpz_init(p);
        fmpz_ui_pow_ui(p, 2, 100);
        fmpz_nextprime(p, p, 1);
        fmpz_mod_mpoly_ctx_init(ctx, 3, ORD_LEX, p);
        fmpz_mod_mpoly_q_bench_all(ctx, 1);
        fmpz_mod_mpoly_ctx_clear(ctx);
        fmpz_clear(p);
    }

    flint_cleanup_master();
    return 0;
}
