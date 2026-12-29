/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Differential test of the typed mpoly modules.

    Runs the public functions of nmod_mpoly, fmpz_mpoly, fmpz_mod_mpoly and
    fq_nmod_mpoly on fixed pseudorandom inputs and prints a hash of each
    result in canonical form (terms, exponents and coefficients; not the
    exponent packing). Factorizations are hashed with their factors sorted.
    Inputs come from a generator in this file, not from the library, so two
    builds of the library can be compared by running the same binary
    against each:

        LD_LIBRARY_PATH=/path/to/baseline ./mpoly_diff > base.txt
        LD_LIBRARY_PATH=/path/to/branch   ./mpoly_diff > branch.txt
        diff base.txt branch.txt

    Usage: mpoly_diff [-cases N] [ring ...]   (default: 300 cases, all rings)
    Output lines: ring  operation  case  hash
*/

#include <stdlib.h>
#include <string.h>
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
#include "nmod_mpoly_factor.h"
#include "fmpz_mpoly_factor.h"
#include "fmpz_mod_mpoly_factor.h"
#include "fq_nmod_mpoly_factor.h"

/* splitmix64 */
static ulong rnd_state;

static ulong
rnd(void)
{
    ulong z = (rnd_state += UWORD(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UWORD(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UWORD(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

/* FNV-1a over 64-bit words, with a final mix */
static ulong hash_init(void) { return UWORD(0xcbf29ce484222325); }

static ulong
hash_ui(ulong h, ulong x)
{
    h ^= x;
    h *= UWORD(0x100000001b3);
    h ^= h >> 29;
    return h;
}

static ulong hash_si(ulong h, slong x) { return hash_ui(h, (ulong) x); }

static ulong
hash_fmpz(ulong h, const fmpz_t x)
{
    char * s = fmpz_get_str(NULL, 16, x);
    size_t i;
    for (i = 0; s[i] != '\0'; i++)
        h = hash_ui(h, (unsigned char) s[i]);
    flint_free(s);
    return hash_ui(h, 0x2c);
}

static int
cmp_ulong(const void * a, const void * b)
{
    ulong x = *(const ulong *) a, y = *(const ulong *) b;
    return (x > y) - (x < y);
}

static void
out(const char * ring, const char * op, slong case_id, ulong h)
{
    flint_printf("%s\t%s\t%wd\t%016wx\n", ring, op, case_id, h);
}

static fmpz_t tmp_coeff;
static fmpz_t fmpz_mod_modulus;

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

/* nmod, with a prime or composite modulus */
static ulong nmod_modulus;
static int nmod_is_prime;

#define MP(f) nmod_mpoly_ ## f
#define BN(f) nmod_ ## f
#define RING ring_name
#define CTX_SETUP(ctx, n, ord) nmod_mpoly_ctx_init(ctx, n, ord, nmod_modulus)
#define CTX_CLEANUP(ctx) nmod_mpoly_ctx_clear(ctx)
#define PUSH_RANDOM_TERM(A, e, ctx) \
    nmod_mpoly_push_term_ui_ui(A, 1 + rnd() % ((ctx)->mod.n - 1), e, ctx)
#define HASH_TERM_COEFF(h, A, i, ctx) (h = hash_ui(h, (A)->coeffs[i]))
#define HASH_CONSTANT(h, f, ctx) (h = hash_ui(h, (f)->constant))
#define LC_INVERTIBLE(B, ctx) (n_gcd((B)->coeffs[0], (ctx)->mod.n) == 1)
#define EVAL_ONE(R, A, v, ctx) nmod_mpoly_evaluate_one_ui(R, A, v, 5, ctx)
#define IS_FIELD nmod_is_prime
#define HAS_GCD nmod_is_prime
#define HAS_FACTOR nmod_is_prime
#define HAS_DIVREM 1
#define HAS_MAKE_MONIC 1
#define DIVIDES_OK(ord) (nmod_is_prime || (ord) == ORD_LEX)
static const char * ring_name;
#include "mpoly_diff_ops.h"
#undef MP
#undef BN
#undef CTX_SETUP
#undef CTX_CLEANUP
#undef PUSH_RANDOM_TERM
#undef HASH_TERM_COEFF
#undef HASH_CONSTANT
#undef LC_INVERTIBLE
#undef EVAL_ONE
#undef IS_FIELD
#undef HAS_GCD
#undef HAS_FACTOR
#undef HAS_DIVREM
#undef HAS_MAKE_MONIC
#undef DIVIDES_OK

/* fmpz, with coefficients of a given size */
static flint_bitcnt_t coeff_bits;

#define MP(f) fmpz_mpoly_ ## f
#define BN(f) fmpz_ ## f
#define CTX_SETUP(ctx, n, ord) fmpz_mpoly_ctx_init(ctx, n, ord)
#define CTX_CLEANUP(ctx) fmpz_mpoly_ctx_clear(ctx)
#define PUSH_RANDOM_TERM(A, e, ctx) \
    (rnd_fmpz(tmp_coeff, coeff_bits), fmpz_mpoly_push_term_fmpz_ui(A, tmp_coeff, e, ctx))
#define HASH_TERM_COEFF(h, A, i, ctx) (h = hash_fmpz(h, (A)->coeffs + (i)))
#define HASH_CONSTANT(h, f, ctx) (h = hash_fmpz(hash_fmpz(h, (f)->constant), (f)->constant_den))
#define LC_INVERTIBLE(B, ctx) 1
#define EVAL_ONE(R, A, v, ctx) (fmpz_set_ui(tmp_coeff, 3), fmpz_mpoly_evaluate_one_fmpz(R, A, v, tmp_coeff, ctx))
#define IS_FIELD 0
#define HAS_GCD 1
#define HAS_FACTOR 1
#define HAS_DIVREM 1
#define HAS_MAKE_MONIC 0
#define DIVIDES_OK(ord) 1
#include "mpoly_diff_ops.h"
#undef MP
#undef BN
#undef CTX_SETUP
#undef CTX_CLEANUP
#undef PUSH_RANDOM_TERM
#undef HASH_TERM_COEFF
#undef HASH_CONSTANT
#undef LC_INVERTIBLE
#undef EVAL_ONE
#undef IS_FIELD
#undef HAS_GCD
#undef HAS_FACTOR
#undef HAS_DIVREM
#undef HAS_MAKE_MONIC
#undef DIVIDES_OK

/* fmpz_mod, with a prime or composite modulus */
static int fmpz_mod_is_prime;

static void
push_fmpz_mod(fmpz_mod_mpoly_t A, const ulong * e, const fmpz_mod_mpoly_ctx_t ctx)
{
    do
    {
        rnd_fmpz(tmp_coeff, fmpz_bits(fmpz_mod_modulus) + 20);
        fmpz_mod(tmp_coeff, tmp_coeff, fmpz_mod_modulus);
    }
    while (fmpz_is_zero(tmp_coeff));
    fmpz_mod_mpoly_push_term_fmpz_ui(A, tmp_coeff, e, ctx);
}

#define MP(f) fmpz_mod_mpoly_ ## f
#define BN(f) fmpz_mod_ ## f
#define CTX_SETUP(ctx, n, ord) fmpz_mod_mpoly_ctx_init(ctx, n, ord, fmpz_mod_modulus)
#define CTX_CLEANUP(ctx) fmpz_mod_mpoly_ctx_clear(ctx)
#define PUSH_RANDOM_TERM(A, e, ctx) push_fmpz_mod(A, e, ctx)
#define HASH_TERM_COEFF(h, A, i, ctx) (h = hash_fmpz(h, (A)->coeffs + (i)))
#define HASH_CONSTANT(h, f, ctx) (h = hash_fmpz(h, (f)->constant))
#define LC_INVERTIBLE(B, ctx) fmpz_mod_is_invertible((B)->coeffs, (ctx)->ffinfo)
#define EVAL_ONE(R, A, v, ctx) (fmpz_set_ui(tmp_coeff, 3), fmpz_mod_mpoly_evaluate_one_fmpz(R, A, v, tmp_coeff, ctx))
#define IS_FIELD fmpz_mod_is_prime
#define HAS_GCD fmpz_mod_is_prime
#define HAS_FACTOR fmpz_mod_is_prime
#define HAS_DIVREM 1
#define HAS_MAKE_MONIC 1
#define DIVIDES_OK(ord) (fmpz_mod_is_prime || (ord) == ORD_LEX)
#include "mpoly_diff_ops.h"
#undef MP
#undef BN
#undef CTX_SETUP
#undef CTX_CLEANUP
#undef PUSH_RANDOM_TERM
#undef HASH_TERM_COEFF
#undef HASH_CONSTANT
#undef LC_INVERTIBLE
#undef EVAL_ONE
#undef IS_FIELD
#undef HAS_GCD
#undef HAS_FACTOR
#undef HAS_DIVREM
#undef HAS_MAKE_MONIC
#undef DIVIDES_OK

/* fq_nmod */
static ulong fq_p;
static slong fq_d;

static void
fq_ctx_setup(fq_nmod_mpoly_ctx_t ctx, slong n, ordering_t ord)
{
    fq_nmod_ctx_t fctx;
    fq_nmod_ctx_init_ui(fctx, fq_p, fq_d, "a");
    fq_nmod_mpoly_ctx_init(ctx, n, ord, fctx);
    fq_nmod_ctx_clear(fctx);
}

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

static ulong
hash_fq_nmod(ulong h, const fq_nmod_t c, const fq_nmod_ctx_t ctx)
{
    slong i;
    for (i = 0; i < fq_nmod_ctx_degree(ctx); i++)
        h = hash_ui(h, nmod_poly_get_coeff_ui(c, i));
    return h;
}

static ulong
hash_fq_nmod_term(ulong h, const fq_nmod_mpoly_t A, slong i, const fq_nmod_mpoly_ctx_t ctx)
{
    fq_nmod_t c;
    fq_nmod_init(c, ctx->fqctx);
    fq_nmod_mpoly_get_term_coeff_fq_nmod(c, A, i, ctx);
    h = hash_fq_nmod(h, c, ctx->fqctx);
    fq_nmod_clear(c, ctx->fqctx);
    return h;
}

static void
fq_eval_one(fq_nmod_mpoly_t R, const fq_nmod_mpoly_t A, slong v, const fq_nmod_mpoly_ctx_t ctx)
{
    fq_nmod_t c;
    fq_nmod_init(c, ctx->fqctx);
    fq_nmod_gen(c, ctx->fqctx);
    fq_nmod_mpoly_evaluate_one_fq_nmod(R, A, v, c, ctx);
    fq_nmod_clear(c, ctx->fqctx);
}

#define MP(f) fq_nmod_mpoly_ ## f
#define BN(f) fq_nmod_ ## f
#define CTX_SETUP(ctx, n, ord) fq_ctx_setup(ctx, n, ord)
#define CTX_CLEANUP(ctx) fq_nmod_mpoly_ctx_clear(ctx)
#define PUSH_RANDOM_TERM(A, e, ctx) push_fq_nmod(A, e, ctx)
#define HASH_TERM_COEFF(h, A, i, ctx) (h = hash_fq_nmod_term(h, A, i, ctx))
#define HASH_CONSTANT(h, f, ctx) (h = hash_fq_nmod(h, (f)->constant, (ctx)->fqctx))
#define LC_INVERTIBLE(B, ctx) 1
#define EVAL_ONE(R, A, v, ctx) fq_eval_one(R, A, v, ctx)
#define IS_FIELD 1
#define HAS_GCD 1
#define HAS_FACTOR 1
#define HAS_DIVREM 1
#define HAS_MAKE_MONIC 1
#define DIVIDES_OK(ord) 1
#include "mpoly_diff_ops.h"
#undef MP
#undef BN
#undef CTX_SETUP
#undef CTX_CLEANUP
#undef PUSH_RANDOM_TERM
#undef HASH_TERM_COEFF
#undef HASH_CONSTANT
#undef LC_INVERTIBLE
#undef EVAL_ONE
#undef IS_FIELD
#undef HAS_GCD
#undef HAS_FACTOR
#undef HAS_DIVREM
#undef HAS_MAKE_MONIC
#undef DIVIDES_OK
#undef RING

static int
wanted(int argc, char ** argv, int first, const char * ring)
{
    int i;
    if (argc <= first)
        return 1;
    for (i = first; i < argc; i++)
        if (strcmp(argv[i], ring) == 0)
            return 1;
    return 0;
}

int
main(int argc, char ** argv)
{
    slong cases = 300;
    int first = 1;

    if (argc >= 3 && strcmp(argv[1], "-cases") == 0)
    {
        cases = atol(argv[2]);
        first = 3;
    }

    flint_set_num_threads(1);
    fmpz_init(tmp_coeff);
    fmpz_init(fmpz_mod_modulus);

#define RUN(name, setup, fn) \
    if (wanted(argc, argv, first, name)) { ring_name = name; setup; fn(cases); fflush(stdout); }

    RUN("nmod62", (nmod_modulus = n_nextprime(UWORD(1) << 62, 1), nmod_is_prime = 1), nmod_run_all);
    RUN("nmod10", (nmod_modulus = 1021, nmod_is_prime = 1), nmod_run_all);
    RUN("nmod_composite", (nmod_modulus = UWORD(1000000007) * 999983, nmod_is_prime = 0), nmod_run_all);
    RUN("fmpz10", (coeff_bits = 10), fmpz_run_all);
    RUN("fmpz200", (coeff_bits = 200), fmpz_run_all);
    RUN("fmpz_mod60", (fmpz_set_ui(fmpz_mod_modulus, n_nextprime(UWORD(1) << 59, 1)), fmpz_mod_is_prime = 1), fmpz_mod_run_all);
    RUN("fmpz_mod100", (fmpz_ui_pow_ui(fmpz_mod_modulus, 2, 100), fmpz_nextprime(fmpz_mod_modulus, fmpz_mod_modulus, 1), fmpz_mod_is_prime = 1), fmpz_mod_run_all);
    RUN("fmpz_mod_composite", (fmpz_ui_pow_ui(fmpz_mod_modulus, 3, 70), fmpz_mul_ui(fmpz_mod_modulus, fmpz_mod_modulus, 1000003), fmpz_mod_is_prime = 0), fmpz_mod_run_all);
    RUN("fq_nmod_p3_d5", (fq_p = 3, fq_d = 5), fq_nmod_run_all);
    RUN("fq_nmod_p30_d2", (fq_p = n_nextprime(UWORD(1) << 30, 1), fq_d = 2), fq_nmod_run_all);

    fmpz_clear(tmp_coeff);
    fmpz_clear(fmpz_mod_modulus);
    flint_cleanup_master();
    return 0;
}
