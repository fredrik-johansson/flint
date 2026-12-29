/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Times the public functions of the typed mpoly modules on fixed random
    inputs, so that two builds of the library can be compared by running the
    same binary against each of them (LD_LIBRARY_PATH).

    Usage: p-ops [ring ...]   (default: all rings)
    Rings: nmod62 nmod10 fmpz10 fmpz200 fmpz_mod60 fmpz_mod100 fq_nmod_p30_d3 fq_nmod_p3_d5

    With the environment variable P_OPS_ONLY=op1,op2,..., only those
    operations are timed, and with P_OPS_SHAPES=shape1,..., only those
    shapes (as named in the output). The inputs of a shape do not depend
    on the filters.

    Output: one line per measurement, tab separated:
        ring  operation  shape  seconds
    and lines starting with # (input and result lengths, failures).
    Each time is the best of five batches of at least 30 ms (of three runs
    for operations over 0.1 s, counting the calibration run). One thread.
*/

#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "ulong_extras.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_mod.h"
#include "nmod_poly.h"
#include "fq_nmod.h"
#include "nmod_mpoly.h"
#include "fmpz_mpoly.h"
#include "fmpz_mod_mpoly.h"
#include "fq_nmod_mpoly.h"

static double
wall(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

static volatile slong sink;

/* splitmix64, so that inputs do not depend on the library */
static ulong rnd_state;

static ulong
rnd(void)
{
    ulong z = (rnd_state += UWORD(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UWORD(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UWORD(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

/* Lengths of the inputs and of one result, printed as comments, so that
   two runs can be checked to have benchmarked the same thing. */
static void
check(const char * ring, const char * shape, slong a, slong b, slong c)
{
    flint_printf("# check\t%s\t%s\t%wd\t%wd\t%wd\n", ring, shape, a, b, c);
}

/* P_OPS_ONLY=name1,name2 times only those operations */
static const char * only_ops = NULL;
static const char * only_shapes = NULL;

static int
in_list(const char * list, const char * name)
{
    const char * s;
    size_t n = strlen(name);

    if (list == NULL)
        return 1;
    for (s = list; (s = strstr(s, name)) != NULL; s += n)
        if ((s == list || s[-1] == ',') && (s[n] == ',' || s[n] == '\0'))
            return 1;
    return 0;
}

#define shape_wanted(name) in_list(only_shapes, name)

#define op_wanted(op) in_list(only_ops, op)

#define TIME(res, stmt) TIME_OP(res, stmt)

#define TIME_OP(res, stmt)                                                  \
    do {                                                                    \
        double _best = 1e300, _t;                                           \
        slong _reps = 1, _i;                                                \
        int _r;                                                             \
        for (;;)                                                            \
        {                                                                   \
            _t = wall();                                                    \
            for (_i = 0; _i < _reps; _i++) { stmt; }                        \
            _t = wall() - _t;                                               \
            if (_t > 0.03 || _reps >= (WORD(1) << 20)) break;               \
            _reps *= 2;                                                     \
        }                                                                   \
        for (_r = 0; _r < (_t > 0.1 ? 2 : 5); _r++)                         \
        {                                                                   \
            _t = wall();                                                    \
            for (_i = 0; _i < _reps; _i++) { stmt; }                        \
            _t = (wall() - _t) / _reps;                                     \
            if (_t < _best) _best = _t;                                     \
        }                                                                   \
        (res) = _best;                                                      \
    } while (0)

static void
report(const char * ring, const char * op, const char * shape, double t)
{
    flint_printf("%s\t%s\t%s\t%.6e\n", ring, op, shape, t);
    fflush(stdout);
}

typedef struct
{
    const char * name;
    slong nvars;
    slong lenA;
    slong lenB;
    ulong exp_bound;
}
shape_t;

/* exp_bound is exclusive: exponents are < exp_bound */
static const shape_t shapes[] = {
    {"small_4v",   4,   30,   30,   7},
    {"medium_4v",  4,  300,  300,  11},
    {"large_4v",   4, 1000, 1000,  16},
    {"dense_4v",   4,  625,  625,   5},
    {"sparse_8v",  8,  200,  200,   4},
    {"high_2v",    2,  200,  200, 101},
};

#define NUM_SHAPES ((slong) (sizeof(shapes) / sizeof(shapes[0])))

typedef struct
{
    const char * name;
    slong nvars;
    slong lenG;
    slong lenAB;
    ulong exp_bound;
}
gcd_shape_t;

static const gcd_shape_t gcd_shapes[] = {
    {"gcd_small_3v",  3, 10, 10,  6},
    {"gcd_medium_3v", 3, 40, 40, 10},
    {"gcd_sparse_6v", 6, 20, 20,  5},
    {"gcd_dense_2v",  2, 60, 60, 12},
};

#define NUM_GCD_SHAPES ((slong) (sizeof(gcd_shapes) / sizeof(gcd_shapes[0])))

/* nmod, 62-bit prime */
#define MP(f) nmod_mpoly_ ## f
#define BN(f) nmod62_ ## f
#define RING "nmod62"
#define CTX_SETUP(ctx, n) nmod_mpoly_ctx_init(ctx, n, ORD_DEGREVLEX, n_nextprime(UWORD(1) << 62, 1))
#define CTX_CLEANUP(ctx) nmod_mpoly_ctx_clear(ctx)
#define PUSH_RANDOM_TERM(A, e, ctx) \
    nmod_mpoly_push_term_ui_ui(A, 1 + rnd() % ((ctx)->mod.n - 1), e, ctx)
#define EVAL_ONE(R, A, v, ctx) nmod_mpoly_evaluate_one_ui(R, A, v, 3, ctx)
#include "p-ops_template.h"
#undef BN
#undef RING
#undef CTX_SETUP

/* nmod, 10-bit prime */
#define BN(f) nmod10_ ## f
#define RING "nmod10"
#define CTX_SETUP(ctx, n) nmod_mpoly_ctx_init(ctx, n, ORD_DEGREVLEX, 1021)
#include "p-ops_template.h"
#undef MP
#undef BN
#undef RING
#undef CTX_SETUP
#undef CTX_CLEANUP
#undef PUSH_RANDOM_TERM
#undef EVAL_ONE

/* fmpz, 10-bit and 200-bit coefficients */
#define MP(f) fmpz_mpoly_ ## f
#define BN(f) fmpz10_ ## f
#define RING "fmpz10"
#define CTX_SETUP(ctx, n) fmpz_mpoly_ctx_init(ctx, n, ORD_DEGREVLEX)
#define CTX_CLEANUP(ctx) fmpz_mpoly_ctx_clear(ctx)
static fmpz_t tmp_coeff;
static fmpz_t eval_point;

/* random nonzero integer of at most b bits, random sign */
static void
rnd_fmpz(fmpz_t c, flint_bitcnt_t b)
{
    do
    {
        slong i;
        fmpz_zero(c);
        for (i = 0; i < (slong) (b + FLINT_BITS - 1) / FLINT_BITS; i++)
        {
            fmpz_mul_2exp(c, c, FLINT_BITS);
            fmpz_add_ui(c, c, rnd());
        }
        fmpz_fdiv_r_2exp(c, c, b);
    }
    while (fmpz_is_zero(c));
    if (rnd() & 1)
        fmpz_neg(c, c);
}

#define PUSH_RANDOM_TERM(A, e, ctx) \
    (rnd_fmpz(tmp_coeff, 10), fmpz_mpoly_push_term_fmpz_ui(A, tmp_coeff, e, ctx))
#define EVAL_ONE(R, A, v, ctx) (fmpz_set_ui(eval_point, 3), fmpz_mpoly_evaluate_one_fmpz(R, A, v, eval_point, ctx))
#include "p-ops_template.h"
#undef BN
#undef RING
#undef PUSH_RANDOM_TERM
#undef EVAL_ONE

#define BN(f) fmpz200_ ## f
#define RING "fmpz200"
#define PUSH_RANDOM_TERM(A, e, ctx) \
    (rnd_fmpz(tmp_coeff, 200), fmpz_mpoly_push_term_fmpz_ui(A, tmp_coeff, e, ctx))
#include "p-ops_template.h"
#undef MP
#undef BN
#undef RING
#undef CTX_SETUP
#undef CTX_CLEANUP
#undef PUSH_RANDOM_TERM
#undef EVAL_ONE

/* fmpz_mod, 60-bit and 100-bit primes */
static fmpz_t fmpz_mod_modulus;

#define MP(f) fmpz_mod_mpoly_ ## f
#define BN(f) fmpz_mod60_ ## f
#define RING "fmpz_mod60"
#define CTX_SETUP(ctx, n) fmpz_mod_mpoly_ctx_init(ctx, n, ORD_DEGREVLEX, fmpz_mod_modulus)
#define CTX_CLEANUP(ctx) fmpz_mod_mpoly_ctx_clear(ctx)
static void
push_fmpz_mod(fmpz_mod_mpoly_t A, const ulong * e, const fmpz_mod_mpoly_ctx_t ctx)
{
    do
    {
        rnd_fmpz(tmp_coeff, 160);
        fmpz_mod(tmp_coeff, tmp_coeff, fmpz_mod_modulus);
    }
    while (fmpz_is_zero(tmp_coeff));
    fmpz_mod_mpoly_push_term_fmpz_ui(A, tmp_coeff, e, ctx);
}

#define PUSH_RANDOM_TERM(A, e, ctx) push_fmpz_mod(A, e, ctx)
#define EVAL_ONE(R, A, v, ctx) (fmpz_set_ui(eval_point, 3), fmpz_mod_mpoly_evaluate_one_fmpz(R, A, v, eval_point, ctx))
#include "p-ops_template.h"
#undef BN
#undef RING

#define BN(f) fmpz_mod100_ ## f
#define RING "fmpz_mod100"
#include "p-ops_template.h"
#undef MP
#undef BN
#undef RING
#undef CTX_SETUP
#undef CTX_CLEANUP
#undef PUSH_RANDOM_TERM
#undef EVAL_ONE

/* fq_nmod */
static ulong fq_p;
static slong fq_d;

static void
fq_eval_one(fq_nmod_mpoly_t R, const fq_nmod_mpoly_t A, slong v, const fq_nmod_mpoly_ctx_t ctx)
{
    fq_nmod_t c;
    fq_nmod_init(c, ctx->fqctx);
    fq_nmod_gen(c, ctx->fqctx);
    fq_nmod_mpoly_evaluate_one_fq_nmod(R, A, v, c, ctx);
    fq_nmod_clear(c, ctx->fqctx);
}

static void
fq_ctx_setup(fq_nmod_mpoly_ctx_t ctx, slong n)
{
    fq_nmod_ctx_t fctx;
    fq_nmod_ctx_init_ui(fctx, fq_p, fq_d, "a");
    fq_nmod_mpoly_ctx_init(ctx, n, ORD_DEGREVLEX, fctx);
    fq_nmod_ctx_clear(fctx);
}

#define MP(f) fq_nmod_mpoly_ ## f
#define BN(f) fq_nmod_p30_d3_ ## f
#define RING "fq_nmod_p30_d3"
#define CTX_SETUP(ctx, n) fq_ctx_setup(ctx, n)
#define CTX_CLEANUP(ctx) fq_nmod_mpoly_ctx_clear(ctx)
static void
push_fq_nmod(fq_nmod_mpoly_t A, const ulong * e, const fq_nmod_mpoly_ctx_t ctx)
{
    fq_nmod_t c;
    slong i;
    fq_nmod_init(c, ctx->fqctx);
    do
    {
        fq_nmod_zero(c, ctx->fqctx);
        for (i = 0; i < fq_d; i++)
            nmod_poly_set_coeff_ui(c, i, rnd() % fq_p);
    }
    while (fq_nmod_is_zero(c, ctx->fqctx));
    fq_nmod_mpoly_push_term_fq_nmod_ui(A, c, e, ctx);
    fq_nmod_clear(c, ctx->fqctx);
}

#define PUSH_RANDOM_TERM(A, e, ctx) push_fq_nmod(A, e, ctx)
#define EVAL_ONE(R, A, v, ctx) fq_eval_one(R, A, v, ctx)
#include "p-ops_template.h"
#undef BN
#undef RING

#define BN(f) fq_nmod_p3_d5_ ## f
#define RING "fq_nmod_p3_d5"
#include "p-ops_template.h"
#undef MP
#undef BN
#undef RING
#undef CTX_SETUP
#undef CTX_CLEANUP
#undef PUSH_RANDOM_TERM
#undef EVAL_ONE

static int
wanted(int argc, char ** argv, const char * ring)
{
    int i;
    if (argc <= 1)
        return 1;
    for (i = 1; i < argc; i++)
        if (strcmp(argv[i], ring) == 0)
            return 1;
    return 0;
}

int
main(int argc, char ** argv)
{
    flint_set_num_threads(1);
    only_ops = getenv("P_OPS_ONLY");
    only_shapes = getenv("P_OPS_SHAPES");
    fmpz_init(fmpz_mod_modulus);
    fmpz_init(tmp_coeff);
    fmpz_init(eval_point);

#define RUN(name, setup, fn)                    \
    if (wanted(argc, argv, name))               \
    {                                           \
        setup;                                  \
        fn();                                   \
    }

    RUN("nmod62", (void) 0, nmod62_bench_all);
    RUN("nmod10", (void) 0, nmod10_bench_all);
    RUN("fmpz10", (void) 0, fmpz10_bench_all);
    RUN("fmpz200", (void) 0, fmpz200_bench_all);
    RUN("fmpz_mod60", (fmpz_set_ui(fmpz_mod_modulus, n_nextprime(UWORD(1) << 59, 1))), fmpz_mod60_bench_all);
    RUN("fmpz_mod100", (fmpz_ui_pow_ui(fmpz_mod_modulus, 2, 100), fmpz_nextprime(fmpz_mod_modulus, fmpz_mod_modulus, 1)), fmpz_mod100_bench_all);
    RUN("fq_nmod_p30_d3", (fq_p = n_nextprime(UWORD(1) << 30, 1), fq_d = 3), fq_nmod_p30_d3_bench_all);
    RUN("fq_nmod_p3_d5", (fq_p = 3, fq_d = 5), fq_nmod_p3_d5_bench_all);

    fmpz_clear(fmpz_mod_modulus);
    fmpz_clear(tmp_coeff);
    flint_cleanup_master();
    return 0;
}
