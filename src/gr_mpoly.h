/*
    Copyright (C) 2016-2017 William Hart
    Copyright (C) 2017-2020 Daniel Schultz
    Copyright (C) 2022 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifndef GR_MPOLY_H
#define GR_MPOLY_H

#ifdef GR_MPOLY_INLINES_C
#define GR_MPOLY_INLINE
#else
#define GR_MPOLY_INLINE static inline
#endif

#include "mpoly_types.h"
#include "gr_vec.h"

#if FLINT_WANT_ASSERT
# include "mpoly.h"
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef struct
{
    gr_ptr coeffs;
    ulong * exps;
    slong length;
    flint_bitcnt_t bits;    /* number of bits per exponent */
    slong coeffs_alloc;     /* abs size in ulong units */
    slong exps_alloc;       /* abs size in ulong units */
}
gr_mpoly_struct;

typedef gr_mpoly_struct gr_mpoly_t[1];

typedef struct
{
    gr_mpoly_struct * entries;
    slong alloc;
    slong length;
}
gr_mpoly_vec_struct;

typedef gr_mpoly_vec_struct gr_mpoly_vec_t[1];

/* sparse univariate polynomials with gr_mpoly coefficients, in decreasing
   order of the exponents; the layout of nmod_mpoly_univar_struct and the
   other typed univariate structs */
typedef struct
{
    gr_mpoly_struct * coeffs;
    fmpz * exps;
    slong alloc;
    slong length;
}
gr_mpoly_univar_struct;

typedef gr_mpoly_univar_struct gr_mpoly_univar_t[1];

typedef struct
{
    gr_ctx_struct * cctx;
    mpoly_ctx_struct * mctx;
    char ** vars;
} _gr_mpoly_ctx_struct;

typedef gr_ctx_struct gr_mpoly_ctx_struct;
typedef gr_mpoly_ctx_struct gr_mpoly_ctx_t[1];

#define GR_MPOLY_MCTX(ctx) (((_gr_mpoly_ctx_struct *) (ctx->data))->mctx)
#define GR_MPOLY_CCTX(ctx) (((_gr_mpoly_ctx_struct *) (ctx->data))->cctx)
#define GR_MPOLY_VARS(ctx) (((_gr_mpoly_ctx_struct *) (ctx->data))->vars)
#define GR_MPOLY_NVARS(ctx) (GR_MPOLY_MCTX(ctx)->nvars)

/* Context object */

void gr_mpoly_ctx_init_rand(gr_mpoly_ctx_t ctx, flint_rand_t state, gr_ctx_t base_ring, slong max_nvars);
void gr_mpoly_ctx_clear(gr_mpoly_ctx_t ctx);

void gr_mpoly_ctx_init(gr_mpoly_ctx_t ctx, gr_ctx_t base_ring, slong nvars, const ordering_t ord);
void gr_mpoly_ctx_init_rand(gr_mpoly_ctx_t ctx, flint_rand_t state, gr_ctx_t base_ring, slong max_nvars);

WARN_UNUSED_RESULT int gr_mpoly_ctx_set_gen_names(gr_mpoly_ctx_t ctx, const char ** s);
WARN_UNUSED_RESULT int gr_mpoly_gens(gr_vec_t res, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_gens_recursive(gr_vec_t vec, gr_mpoly_ctx_t ctx);

int gr_mpoly_ctx_write(gr_stream_t out, gr_mpoly_ctx_t ctx);
void gr_mpoly_ctx_clear(gr_mpoly_ctx_t ctx);

truth_t gr_mpoly_ctx_is_ring(gr_mpoly_ctx_t ctx);
truth_t gr_mpoly_ctx_is_zero_ring(gr_mpoly_ctx_t ctx);
truth_t gr_mpoly_ctx_is_commutative_ring(gr_mpoly_ctx_t ctx);
truth_t gr_mpoly_ctx_is_integral_domain(gr_mpoly_ctx_t ctx);
truth_t gr_mpoly_ctx_is_field(gr_mpoly_ctx_t ctx);
truth_t gr_mpoly_ctx_is_threadsafe(gr_mpoly_ctx_t ctx);

/* Views of the typed mpoly contexts.

   For a coefficient ring with typed mpoly kernels, GR_MPOLY_MCTX(ctx) is
   always the minfo field of a context of the matching typed module, so
   that a kernel can cast it and call typed code directly:

       nmod      (const nmod_mpoly_ctx_struct *) GR_MPOLY_MCTX(ctx)
       fmpz_mod  (const fmpz_mod_mpoly_ctx_struct *) GR_MPOLY_MCTX(ctx)
       any ring  (const fmpz_mpoly_ctx_struct *) GR_MPOLY_MCTX(ctx)

   gr_mpoly_ctx_init allocates such a context, and the views below point
   into the typed context they are made from. A view needs no clearing, and
   must not be used after the typed context or cctx is cleared.

   The one exception: _gr_mpoly_ctx_init_view on a bare mpoly_ctx_t (as in
   _nmod_mpoly_eval_all_ui and fmpz_mpoly_evaluate_all_fmpz_mod, whose
   monomial data may come from an fmpz_mpoly context) makes a view for
   functions that call no kernel, such as gr_mpoly_evaluate; such a view
   must not be passed to others. */

void _gr_mpoly_ctx_init_view(gr_mpoly_ctx_t ctx, gr_ctx_t cctx, const mpoly_ctx_struct * mctx);
void _gr_mpoly_ctx_update_base(gr_mpoly_ctx_t ctx);
void _gr_mpoly_ctx_init_same_monomials(gr_mpoly_ctx_t ctx, gr_ctx_t base_ring, const gr_mpoly_ctx_t other);
void _gr_mpoly_ctx_view_nmod_mpoly(gr_mpoly_ctx_t ctx, gr_ctx_t cctx, const nmod_mpoly_ctx_struct * tctx);
void _gr_mpoly_ctx_view_fmpz_mpoly(gr_mpoly_ctx_t ctx, gr_ctx_t cctx, const fmpz_mpoly_ctx_struct * tctx);
void _gr_mpoly_ctx_view_fmpz_mod_mpoly(gr_mpoly_ctx_t ctx, gr_ctx_t cctx, const fmpz_mod_mpoly_ctx_struct * tctx);
void _gr_mpoly_ctx_view_fq_nmod_mpoly(gr_mpoly_ctx_t ctx, gr_ctx_t cctx, const fq_nmod_mpoly_ctx_struct * tctx);

/* An fq_nmod_mpoly_struct is a gr_mpoly_struct over the packed fq_nmod
   ring of degree d once its coeffs_alloc, which counts words, is divided by
   d. These convert n consecutive structs in place, in each direction. */
GR_MPOLY_INLINE void
_gr_mpoly_from_fq_nmod_mpoly_inplace(void * A, slong n, slong d)
{
    slong i;
    for (i = 0; i < n; i++)
    {
        FLINT_ASSERT(((gr_mpoly_struct *) A)[i].coeffs_alloc % d == 0);
        ((gr_mpoly_struct *) A)[i].coeffs_alloc /= d;
    }
}

GR_MPOLY_INLINE void
_gr_mpoly_to_fq_nmod_mpoly_inplace(void * A, slong n, slong d)
{
    slong i;
    for (i = 0; i < n; i++)
        ((gr_mpoly_struct *) A)[i].coeffs_alloc *= d;
}

/* a read-only gr_mpoly_struct view of an fq_nmod_mpoly_struct */
GR_MPOLY_INLINE void
_gr_mpoly_shallow_from_fq_nmod_mpoly(gr_mpoly_t res, const void * A, slong d)
{
    *res = *((const gr_mpoly_struct *) A);
    res->coeffs_alloc /= d;
}


/* Memory management */

GR_MPOLY_INLINE
void gr_mpoly_init(gr_mpoly_t A, gr_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    A->coeffs = NULL;
    A->exps = NULL;
    A->length = 0;
    A->bits = MPOLY_MIN_BITS;
    A->coeffs_alloc = 0;
    A->exps_alloc = 0;
}

void gr_mpoly_init3(gr_mpoly_t A, slong alloc, flint_bitcnt_t bits, gr_mpoly_ctx_t ctx);
void gr_mpoly_init2( gr_mpoly_t A, slong alloc, gr_mpoly_ctx_t ctx);

GR_MPOLY_INLINE
void gr_mpoly_clear(gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    _gr_vec_clear(A->coeffs, A->coeffs_alloc, GR_MPOLY_CCTX(ctx));

    if (A->coeffs_alloc > 0)
        flint_free(A->coeffs);
    if (A->exps_alloc > 0)
        flint_free(A->exps);
}

void _gr_mpoly_fit_length(
    gr_ptr * coeffs,
    slong * coeffs_alloc,
    ulong ** exps,
    slong * exps_alloc,
    slong N,
    slong length,
    gr_ctx_t cctx);

void gr_mpoly_fit_length(gr_mpoly_t A, slong len, gr_mpoly_ctx_t ctx);
void gr_mpoly_fit_bits(gr_mpoly_t A, flint_bitcnt_t bits, gr_mpoly_ctx_t ctx);

void gr_mpoly_fit_length_fit_bits(
    gr_mpoly_t A,
    slong len,
    flint_bitcnt_t bits,
    gr_mpoly_ctx_t ctx);

void gr_mpoly_fit_length_reset_bits(
    gr_mpoly_t A,
    slong len,
    flint_bitcnt_t bits,
    gr_mpoly_ctx_t ctx);

/* todo: when to zero out coefficients? */
GR_MPOLY_INLINE
void _gr_mpoly_set_length(gr_mpoly_t A, slong newlen, gr_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    FLINT_ASSERT(newlen <= A->coeffs_alloc);
    FLINT_ASSERT(mpoly_words_per_exp(A->bits, GR_MPOLY_MCTX(ctx))*newlen <= A->exps_alloc);

    A->length = newlen;
}

GR_MPOLY_INLINE slong
gr_mpoly_length(const gr_mpoly_t x, gr_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    return x->length;
}

/* Basic manipulation */

void _gr_mpoly_normalise(gr_mpoly_t A, gr_mpoly_ctx_t ctx);

GR_MPOLY_INLINE
void gr_mpoly_swap(gr_mpoly_t A, gr_mpoly_t B, gr_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    FLINT_SWAP(gr_mpoly_struct, *A, *B);
}

GR_MPOLY_INLINE void
gr_mpoly_set_shallow(gr_mpoly_t res, const gr_mpoly_t poly, gr_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    *res = *poly;
}

/* Conversion to and from the layout of fmpz_mpoly_struct and
   fq_zech_mpoly_struct, which keep one allocation count for coefficients
   and exponents. nmod_mpoly_struct and fmpz_mod_mpoly_struct have the
   gr_mpoly layout and are cast directly. So does fq_nmod_mpoly_struct over
   the packed fq_nmod ring, except that its coeffs_alloc counts words: it is
   d times that of the gr_mpoly view.

   The swap exchanges the contents of A and B, converting each to the other
   layout without copying any data; B must point to an fmpz_mpoly_struct,
   or to an fq_zech_mpoly_struct when the coefficient ring is fq_zech.
   The shallow functions make a read-only alias, which must not be
   modified or cleared.

   The swap demotes the coefficients of A past its length, as the
   single-alloc layout requires, which takes time proportional to the
   allocation. The bounded swap demotes only those below hi, the caller
   promising that the others are demoted already. A wrapper can pass the
   larger of the length of B when it was swapped in (the single-alloc
   layout keeps the coefficients from there demoted) and a bound on the
   number of coefficients the operation writes. */

/* The layout of fmpz_mpoly_struct and fq_zech_mpoly_struct: coefficients
   0 to alloc - 1 are initialized (and past the length demoted), and exps
   holds alloc * N words, N being the words per exponent at the bits. */
typedef struct
{
    gr_ptr coeffs;
    ulong * exps;
    slong alloc;
    slong length;
    flint_bitcnt_t bits;
}
_gr_mpoly_single_alloc_struct;

void _gr_mpoly_swap_single_alloc(gr_mpoly_t A, void * B, gr_mpoly_ctx_t ctx);
void _gr_mpoly_swap_single_alloc_bounded(gr_mpoly_t A, void * B, slong hi, gr_mpoly_ctx_t ctx);
void _gr_mpoly_shallow_from_single_alloc(gr_mpoly_t res, const void * A, gr_mpoly_ctx_t ctx);
void _gr_mpoly_shallow_to_single_alloc(void * res, const gr_mpoly_t A, gr_mpoly_ctx_t ctx);

GR_MPOLY_INLINE void
_gr_mpoly_swap_fmpz_mpoly(gr_mpoly_t A, fmpz_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    _gr_mpoly_swap_single_alloc(A, B, ctx);
}

GR_MPOLY_INLINE void
_gr_mpoly_swap_fmpz_mpoly_bounded(gr_mpoly_t A, fmpz_mpoly_t B, slong hi, gr_mpoly_ctx_t ctx)
{
    _gr_mpoly_swap_single_alloc_bounded(A, B, hi, ctx);
}

GR_MPOLY_INLINE void
_gr_mpoly_shallow_from_fmpz_mpoly(gr_mpoly_t res, const fmpz_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    _gr_mpoly_shallow_from_single_alloc(res, A, ctx);
}

GR_MPOLY_INLINE void
_gr_mpoly_shallow_to_fmpz_mpoly(fmpz_mpoly_t res, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    _gr_mpoly_shallow_to_single_alloc(res, A, ctx);
}

/* Vector of gr_mpoly objects (gr_mpoly_vec_t).
   The ctx argument refers to the multivariate polynomial ring. */

void gr_mpoly_vec_init(gr_mpoly_vec_t vec, slong len, gr_mpoly_ctx_t ctx);
void gr_mpoly_vec_clear(gr_mpoly_vec_t vec, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_vec_set(gr_mpoly_vec_t res, const gr_mpoly_vec_t src, gr_mpoly_ctx_t ctx);
void gr_mpoly_vec_fit_length(gr_mpoly_vec_t vec, slong len, gr_mpoly_ctx_t ctx);
void gr_mpoly_vec_set_length(gr_mpoly_vec_t vec, slong len, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_vec_append(gr_mpoly_vec_t vec, const gr_mpoly_t f, gr_mpoly_ctx_t ctx);

GR_MPOLY_INLINE slong
gr_mpoly_vec_length(const gr_mpoly_vec_t vec, gr_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    return vec->length;
}

GR_MPOLY_INLINE gr_mpoly_struct *
gr_mpoly_vec_entry_ptr(gr_mpoly_vec_t vec, slong i, gr_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    return vec->entries + i;
}

GR_MPOLY_INLINE const gr_mpoly_struct *
gr_mpoly_vec_entry_srcptr(const gr_mpoly_vec_t vec, slong i, gr_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    return vec->entries + i;
}

WARN_UNUSED_RESULT int gr_mpoly_set(gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);

GR_MPOLY_INLINE WARN_UNUSED_RESULT
int gr_mpoly_zero(gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    _gr_mpoly_set_length(A, 0, ctx);
    return GR_SUCCESS;
}

truth_t gr_mpoly_is_zero(const gr_mpoly_t A, gr_mpoly_ctx_t ctx);

WARN_UNUSED_RESULT int gr_mpoly_gen(gr_mpoly_t A, slong var, gr_mpoly_ctx_t ctx);
truth_t gr_mpoly_is_gen(const gr_mpoly_t A, slong var, gr_mpoly_ctx_t ctx);

truth_t gr_mpoly_equal(const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);

/* Container operations */

void _gr_mpoly_push_exp_ui(gr_mpoly_t A, const ulong * exp, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_push_term_scalar_ui(gr_mpoly_t A, gr_srcptr c, const ulong * exp, gr_mpoly_ctx_t ctx);

void _gr_mpoly_push_exp_fmpz(gr_mpoly_t A, const fmpz * exp, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_push_term_scalar_fmpz(gr_mpoly_t A, gr_srcptr c, const fmpz * exp, gr_mpoly_ctx_t ctx);

void gr_mpoly_sort_terms(gr_mpoly_t A, gr_mpoly_ctx_t ctx);

/* The ring of gr_mpolys as an mpoly_void_ring (mpoly.h): failures of the
   void ring operations are or-ed into status. */
typedef struct
{
    gr_mpoly_ctx_struct * ctx;
    int status;
}
_gr_mpoly_void_ctx_struct;

typedef _gr_mpoly_void_ctx_struct _gr_mpoly_void_ctx_t[1];

void _gr_mpoly_void_ring_init(mpoly_void_ring_t R, _gr_mpoly_void_ctx_t vctx, gr_mpoly_ctx_t ctx);

/* Degrees */

GR_MPOLY_INLINE int
gr_mpoly_degrees_fit_si(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    return A->bits <= FLINT_BITS ? 1 : mpoly_degrees_fit_si(A->exps, A->length, A->bits, GR_MPOLY_MCTX(ctx));
}

GR_MPOLY_INLINE void
gr_mpoly_degrees_fmpz(fmpz ** degs, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    mpoly_degrees_pfmpz(degs, A->exps, A->length, A->bits, GR_MPOLY_MCTX(ctx));
}

GR_MPOLY_INLINE void
gr_mpoly_degrees_si(slong * degs, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    mpoly_degrees_si(degs, A->exps, A->length, A->bits, GR_MPOLY_MCTX(ctx));
}

GR_MPOLY_INLINE void
gr_mpoly_degree_fmpz(fmpz_t deg, const gr_mpoly_t A, slong var, gr_mpoly_ctx_t ctx)
{
    mpoly_degree_fmpz(deg, A->exps, A->length, A->bits, var, GR_MPOLY_MCTX(ctx));
}

GR_MPOLY_INLINE slong
gr_mpoly_degree_si(const gr_mpoly_t A, slong var, gr_mpoly_ctx_t ctx)
{
    return mpoly_degree_si(A->exps, A->length, A->bits, var, GR_MPOLY_MCTX(ctx));
}

GR_MPOLY_INLINE int
gr_mpoly_total_degree_fits_si(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    return mpoly_total_degree_fits_si(A->exps, A->length, A->bits, GR_MPOLY_MCTX(ctx));
}

GR_MPOLY_INLINE void
gr_mpoly_total_degree_fmpz(fmpz_t td, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    mpoly_total_degree_fmpz(td, A->exps, A->length, A->bits, GR_MPOLY_MCTX(ctx));
}

GR_MPOLY_INLINE slong
gr_mpoly_total_degree_si(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    return mpoly_total_degree_si(A->exps, A->length, A->bits, GR_MPOLY_MCTX(ctx));
}

GR_MPOLY_INLINE void
gr_mpoly_used_vars(int * used, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    mpoly_used_vars(used, A->exps, A->length, A->bits, GR_MPOLY_MCTX(ctx));
}

/* Access to term i; the exponent functions throw if i is out of range,
   and the setters leave the terms to be sorted by the caller. */

GR_MPOLY_INLINE int
gr_mpoly_term_exp_fits_ui(const gr_mpoly_t A, slong i, gr_mpoly_ctx_t ctx)
{
    return A->bits <= FLINT_BITS ? 1 : mpoly_term_exp_fits_ui(A->exps, A->bits, i, GR_MPOLY_MCTX(ctx));
}

GR_MPOLY_INLINE int
gr_mpoly_term_exp_fits_si(const gr_mpoly_t A, slong i, gr_mpoly_ctx_t ctx)
{
    return A->bits <= FLINT_BITS ? 1 : mpoly_term_exp_fits_si(A->exps, A->bits, i, GR_MPOLY_MCTX(ctx));
}

GR_MPOLY_INLINE void
gr_mpoly_get_term_exp_fmpz(fmpz ** exp, const gr_mpoly_t A, slong i, gr_mpoly_ctx_t ctx)
{
    mpoly_get_term_exp_fmpz(exp, A->exps, A->length, A->bits, i, GR_MPOLY_MCTX(ctx));
}

GR_MPOLY_INLINE void
gr_mpoly_get_term_exp_ui(ulong * exp, const gr_mpoly_t A, slong i, gr_mpoly_ctx_t ctx)
{
    mpoly_get_term_exp_ui(exp, A->exps, A->length, A->bits, i, GR_MPOLY_MCTX(ctx));
}

GR_MPOLY_INLINE void
gr_mpoly_get_term_exp_si(slong * exp, const gr_mpoly_t A, slong i, gr_mpoly_ctx_t ctx)
{
    mpoly_get_term_exp_si(exp, A->exps, A->length, A->bits, i, GR_MPOLY_MCTX(ctx));
}

GR_MPOLY_INLINE ulong
gr_mpoly_get_term_var_exp_ui(const gr_mpoly_t A, slong i, slong var, gr_mpoly_ctx_t ctx)
{
    return mpoly_get_term_var_exp_ui(A->exps, A->length, A->bits, i, var, GR_MPOLY_MCTX(ctx));
}

GR_MPOLY_INLINE slong
gr_mpoly_get_term_var_exp_si(const gr_mpoly_t A, slong i, slong var, gr_mpoly_ctx_t ctx)
{
    return mpoly_get_term_var_exp_si(A->exps, A->length, A->bits, i, var, GR_MPOLY_MCTX(ctx));
}

void gr_mpoly_set_term_exp_ui(gr_mpoly_t A, slong i, const ulong * exp, gr_mpoly_ctx_t ctx);
void gr_mpoly_set_term_exp_fmpz(gr_mpoly_t A, slong i, fmpz * const * exp, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_get_term(gr_mpoly_t M, const gr_mpoly_t A, slong i, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_get_term_monomial(gr_mpoly_t M, const gr_mpoly_t A, slong i, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_combine_like_terms(gr_mpoly_t A, gr_mpoly_ctx_t ctx);

truth_t gr_mpoly_is_canonical(const gr_mpoly_t A, gr_mpoly_ctx_t ctx);
void gr_mpoly_assert_canonical(const gr_mpoly_t A, gr_mpoly_ctx_t ctx);

/* Random generation */

int gr_mpoly_randtest_bits(gr_mpoly_t A, flint_rand_t state, slong length, flint_bitcnt_t exp_bits, gr_mpoly_ctx_t ctx);
int gr_mpoly_randtest_bound(gr_mpoly_t A, flint_rand_t state, slong length, ulong exp_bound, gr_mpoly_ctx_t ctx);

GR_MPOLY_INLINE WARN_UNUSED_RESULT int
_gr_mpoly_randtest_default(gr_mpoly_t res, flint_rand_t state, gr_mpoly_ctx_t ctx)
{
    return gr_mpoly_randtest_bits(res, state, n_randint(state, 5), 1 + n_randint(state, 3), ctx);
}

/* Input and output */

int gr_mpoly_write_pretty(gr_stream_t out, const gr_mpoly_t A, gr_mpoly_ctx_t ctx);
int gr_mpoly_write(gr_stream_t out, gr_mpoly_t poly, gr_mpoly_ctx_t ctx);
int gr_mpoly_print_pretty(const gr_mpoly_t A, gr_mpoly_ctx_t ctx);

/* Conversion */

WARN_UNUSED_RESULT int gr_mpoly_set_other(gr_mpoly_t res, gr_srcptr A, gr_ctx_t A_ctx, gr_mpoly_ctx_t ctx);

/* Constants */

WARN_UNUSED_RESULT int gr_mpoly_set_scalar(gr_mpoly_t A, gr_srcptr c, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_set_ui(gr_mpoly_t A, ulong c, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_set_si(gr_mpoly_t A, slong c, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_set_fmpz(gr_mpoly_t A, const fmpz_t c, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_set_fmpq(gr_mpoly_t A, const fmpq_t c, gr_mpoly_ctx_t ctx);

GR_MPOLY_INLINE WARN_UNUSED_RESULT
int gr_mpoly_one(gr_mpoly_t A, gr_mpoly_ctx_t ctx)
{
    return gr_mpoly_set_ui(A, 1, ctx);
}

truth_t gr_mpoly_is_one(const gr_mpoly_t A, gr_mpoly_ctx_t ctx);

/* Coefficient/exponent access */

WARN_UNUSED_RESULT int gr_mpoly_get_coeff_scalar_fmpz(gr_ptr c, const gr_mpoly_t A, const fmpz * exp, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_get_coeff_scalar_ui(gr_ptr c, const gr_mpoly_t A, const ulong * exp, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_get_coeff_vars_ui(gr_mpoly_t C, const gr_mpoly_t A, const slong * vars, const ulong * exps, slong length, gr_mpoly_ctx_t ctx);

WARN_UNUSED_RESULT int gr_mpoly_set_coeff_scalar_fmpz(gr_mpoly_t A, gr_srcptr c, const fmpz * exp, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_set_coeff_ui_fmpz(gr_mpoly_t A, ulong c, const fmpz * exp, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_set_coeff_si_fmpz(gr_mpoly_t A, slong c, const fmpz * exp, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_set_coeff_fmpz_fmpz(gr_mpoly_t A, const fmpz_t c, const fmpz * exp, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_set_coeff_fmpq_fmpz(gr_mpoly_t A, const fmpq_t c, const fmpz * exp, gr_mpoly_ctx_t ctx);

WARN_UNUSED_RESULT int gr_mpoly_set_coeff_scalar_ui(gr_mpoly_t poly, gr_srcptr c, const ulong * exp, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_set_coeff_ui_ui(gr_mpoly_t A, ulong c, const ulong * exp, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_set_coeff_si_ui(gr_mpoly_t A, slong c, const ulong * exp, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_set_coeff_fmpz_ui(gr_mpoly_t A, const fmpz_t c, const ulong * exp, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_set_coeff_fmpq_ui(gr_mpoly_t A, const fmpq_t c, const ulong * exp, gr_mpoly_ctx_t ctx);

/* Arithmetic */

WARN_UNUSED_RESULT int gr_mpoly_neg(gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
/* The arithmetic functions call the method of the coefficient ring
   (GR_METHOD_MPOLY_ADD and so on, see gr.h), whose default is the
   generic version; rings with a typed mpoly module install its kernels. */

WARN_UNUSED_RESULT int gr_mpoly_add_generic(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_sub_generic(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_mul_generic(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_sqr_generic(gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_divides_generic(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_divrem_generic(gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);

GR_MPOLY_INLINE WARN_UNUSED_RESULT int
gr_mpoly_add(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
{
    return GR_MPOLY_BINARY_OP(GR_MPOLY_CCTX(ctx), MPOLY_ADD)(A, B, C, ctx);
}

GR_MPOLY_INLINE WARN_UNUSED_RESULT int
gr_mpoly_sub(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
{
    return GR_MPOLY_BINARY_OP(GR_MPOLY_CCTX(ctx), MPOLY_SUB)(A, B, C, ctx);
}

GR_MPOLY_INLINE WARN_UNUSED_RESULT int
gr_mpoly_mul(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
{
    return GR_MPOLY_BINARY_OP(GR_MPOLY_CCTX(ctx), MPOLY_MUL)(A, B, C, ctx);
}
WARN_UNUSED_RESULT int gr_mpoly_mul_heap(gr_mpoly_t poly1, const gr_mpoly_t poly2, const gr_mpoly_t poly3, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_mul_heap_threaded(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_mul_monomial(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx);

WARN_UNUSED_RESULT int gr_mpoly_mul_scalar(gr_mpoly_t A, const gr_mpoly_t B, gr_srcptr c, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_mul_si(gr_mpoly_t A, const gr_mpoly_t B, slong c, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_mul_ui(gr_mpoly_t A, const gr_mpoly_t B, ulong c, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_mul_fmpz(gr_mpoly_t A, const gr_mpoly_t B, const fmpz_t c, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_mul_fmpq(gr_mpoly_t A, const gr_mpoly_t B, const fmpq_t c, gr_mpoly_ctx_t ctx);

GR_MPOLY_INLINE WARN_UNUSED_RESULT int
gr_mpoly_sqr(gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    return GR_MPOLY_UNARY_OP(GR_MPOLY_CCTX(ctx), MPOLY_SQR)(A, B, ctx);
}
WARN_UNUSED_RESULT int gr_mpoly_sqr_monomial(gr_mpoly_t poly1, const gr_mpoly_t poly2, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_sqr_commutative_heap(gr_mpoly_t poly1, const gr_mpoly_t poly2, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_sqr_commutative_heap_threaded(gr_mpoly_t poly1, const gr_mpoly_t poly2, gr_mpoly_ctx_t ctx);

WARN_UNUSED_RESULT int gr_mpoly_pow_ui_generic(gr_mpoly_t A, const gr_mpoly_t B, ulong k, gr_mpoly_ctx_t ctx);

GR_MPOLY_INLINE WARN_UNUSED_RESULT int
gr_mpoly_pow_ui(gr_mpoly_t A, const gr_mpoly_t B, ulong k, gr_mpoly_ctx_t ctx)
{
    return GR_MPOLY_POW_UI_OP(GR_MPOLY_CCTX(ctx), MPOLY_POW_UI)(A, B, k, ctx);
}

WARN_UNUSED_RESULT int gr_mpoly_sqrt(gr_mpoly_t Q, const gr_mpoly_t A, gr_mpoly_ctx_t ctx);
truth_t gr_mpoly_is_square(const gr_mpoly_t A, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_quadratic_root(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);

/* Composition */

WARN_UNUSED_RESULT int _gr_mpoly_compose_mat(gr_mpoly_t A, const gr_mpoly_t B, const fmpz_mat_struct * M, gr_mpoly_ctx_t ctxB, gr_mpoly_ctx_t ctxAC);
WARN_UNUSED_RESULT int gr_mpoly_compose_gr_mpoly_gen(gr_mpoly_t A, const gr_mpoly_t B, const slong * c, gr_mpoly_ctx_t ctxB, gr_mpoly_ctx_t ctxAC);
WARN_UNUSED_RESULT int gr_mpoly_compose_gr_mpoly_geobucket(gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_struct * const * C, gr_mpoly_ctx_t ctxB, gr_mpoly_ctx_t ctxAC);
WARN_UNUSED_RESULT int gr_mpoly_compose_gr_mpoly_horner(gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_struct * const * C, gr_mpoly_ctx_t ctxB, gr_mpoly_ctx_t ctxAC);
WARN_UNUSED_RESULT int gr_mpoly_compose_gr_mpoly(gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_struct * const * C, gr_mpoly_ctx_t ctxB, gr_mpoly_ctx_t ctxAC);
truth_t gr_mpoly_is_gr_poly(const gr_mpoly_t A, slong var, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_get_gr_poly(gr_poly_t B, const gr_mpoly_t A, slong var, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_set_gr_poly(gr_mpoly_t A, const gr_poly_t B, slong var, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_make_monic(gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_symmetric_gens(gr_mpoly_t res, ulong k, const slong * vars, slong n, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_symmetric(gr_mpoly_t res, ulong k, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_compose_gr_poly(gr_poly_t A, const gr_mpoly_t B, gr_poly_struct * const * C, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_pow_fmpz(gr_mpoly_t A, const gr_mpoly_t B, const fmpz_t k, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_pow_rmul(gr_mpoly_t A, const gr_mpoly_t B, ulong k, gr_mpoly_ctx_t ctx);

/* GCD: canonical (gr_mpoly_canonical_associate), the cofactors may be NULL */
/* the exponent limits of the inputs of a GCD core (their minima are zero):
   the maxima, and the numbers of terms at the maxima (the lengths of the
   leading coefficients) and at the minima, in each variable */
typedef struct
{
    const ulong * Amax;
    const ulong * Bmax;
    const slong * Alead;
    const slong * Atail;
    const slong * Blead;
    const slong * Btail;
}
gr_mpoly_gcd_limits_struct;

typedef int (*gr_mpoly_gcd_core_func)(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx, void * data);
WARN_UNUSED_RESULT int _gr_mpoly_gcd_brown(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_gcd_multimod(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_gcd_hensel(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, int only_zero, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_gcd_hensel_bounded(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, int only_zero, const slong * gbound, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_gcd_bma(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_gcd_zippel2(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_gcd_extension(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, const fmpz_t q, int zippel2, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_gcd_separate(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_gcd_separate_ratio(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, double ratio, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_gcd_cofactors_reduce(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx, gr_mpoly_gcd_core_func core, void * data);
WARN_UNUSED_RESULT int _gr_mpoly_gcd_cofactors_algo(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, unsigned int algo, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_gcd_cofactors_generic(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_gcd_core_default(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx, void * data);

/* the GCD by one algorithm (the cofactors may be NULL), GR_UNABLE where it fails */
WARN_UNUSED_RESULT int gr_mpoly_gcd_brown(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_gcd_zippel(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_gcd_zippel2(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_gcd_hensel(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_gcd_subresultant(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);

GR_MPOLY_INLINE WARN_UNUSED_RESULT int
gr_mpoly_gcd_cofactors(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    return GR_MPOLY_GCD_OP(GR_MPOLY_CCTX(ctx), MPOLY_GCD)(G, Abar, Bbar, A, B, ctx);
}

GR_MPOLY_INLINE WARN_UNUSED_RESULT int
gr_mpoly_gcd(gr_mpoly_t G, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    return GR_MPOLY_GCD_OP(GR_MPOLY_CCTX(ctx), MPOLY_GCD)(G, NULL, NULL, A, B, ctx);
}

/* Factorization over fields: A = c prod fac[i]^exp[i] with the factors
   monic (canonical) and irreducible, or squarefree and pairwise prime. A
   factorization core gets a monic, separable, primitive A in two or more
   variables, all used, with exponents of at most one word (and may
   clobber it), and sets Af to its irreducible factors. */
typedef int (*gr_mpoly_factor_core_func)(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx, void * data);
WARN_UNUSED_RESULT int _gr_mpoly_factor_reduce(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, gr_mpoly_ctx_t ctx, gr_mpoly_factor_core_func core, void * data);
WARN_UNUSED_RESULT int gr_mpoly_factor_generic(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_factor_content(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_factor_separable(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int sep, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_factor_squarefree(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_factor_irred_bivar(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_factor_irred_multivar(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_factor_irred_multivar_algo(gr_mpoly_vec_t Af, gr_mpoly_t A, unsigned int algo, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_factor_irred_generic(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_factor_irred_generic_algo(gr_mpoly_vec_t Af, gr_mpoly_t A, unsigned int algo, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_factor_algo(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, unsigned int algo, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_factor_wang(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_factor_zippel(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_factor_zassenhaus(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx);

/* Extensions GF(q^k) of finite fields GF(q) (internal): the field E, with
   the Frobenius of E over GF(q) the d-th power of the absolute Frobenius;
   k may be raised (over GF(p^d), to be prime to p) */
typedef struct
{
    gr_ctx_struct E[1];
    slong k;
    slong d;
    int prime;
    int embed;
    void * X;
}
gr_mpoly_ext_struct;

WARN_UNUSED_RESULT int _gr_mpoly_ext_init(gr_mpoly_ext_struct * ext, gr_ctx_t F, slong k);
WARN_UNUSED_RESULT int _gr_mpoly_ext_map(gr_mpoly_t B, gr_mpoly_ctx_t Bctx, const gr_mpoly_t A, gr_mpoly_ctx_t Actx, const gr_mpoly_ext_struct * ext, int down);
void _gr_mpoly_ext_clear(gr_mpoly_ext_struct * ext, gr_ctx_t F);

/* sparse interpolation: p = prod (z - w_j) of length n + 1; x with
   sum_j x_j w_j^i = b_i (i = 1, ..., n), GR_DOMAIN unless the w_j are
   distinct and nonzero */
WARN_UNUSED_RESULT int _gr_mpoly_ext_frobenius_combine(gr_mpoly_vec_t Af, gr_mpoly_ctx_t ctx, const gr_mpoly_vec_t AfE, gr_mpoly_ctx_t Ectx, const gr_mpoly_ext_struct * ext);

WARN_UNUSED_RESULT int _gr_mpoly_zip_master_poly(gr_ptr p, gr_srcptr w, slong n, gr_ctx_t cctx);
WARN_UNUSED_RESULT int _gr_mpoly_zip_tvand_solve(gr_ptr x, gr_srcptr w, gr_srcptr b, gr_srcptr p, slong n, gr_ctx_t cctx);

WARN_UNUSED_RESULT int gr_mpoly_resultant(gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, slong var, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_discriminant(gr_mpoly_t D, const gr_mpoly_t A, slong var, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_resultant_clear_den(gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, slong var, int check_cutoff, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_resultant_kronecker(gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, slong var, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_resultant_kronecker(gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, slong var, int check_cutoff, gr_mpoly_ctx_t ctx);

/* Factorization over a simple algebraic extension K = F[t]/(m) of a
   field F (internal): conversions between elements of K and polynomials
   over F of degree less than that of m (set reduces modulo m) */
typedef struct
{
    gr_ctx_struct * F;
    const gr_poly_struct * m;
    int (*get)(gr_poly_t res, gr_srcptr x, gr_ctx_t K, void * data);
    int (*set)(gr_ptr res, const gr_poly_t p, gr_ctx_t K, void * data);
    void * data;
}
gr_mpoly_alg_ext_struct;

WARN_UNUSED_RESULT int _gr_mpoly_factor_irred_alg(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx, const gr_mpoly_alg_ext_struct * ext);
WARN_UNUSED_RESULT int _gr_mpoly_factor_core_alg(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx, void * data);
WARN_UNUSED_RESULT int _gr_poly_factor_alg(gr_ptr c, gr_vec_t fac, fmpz_vec_t mult, const gr_poly_t F, const gr_mpoly_alg_ext_struct * ext, gr_ctx_t K);

/* Absolute factorization over qqbar (internal); data for the core points
   to an int, nonzero for the real algebraic numbers */
WARN_UNUSED_RESULT int _gr_mpoly_factor_irred_qqbar(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx, int real_only);
WARN_UNUSED_RESULT int _gr_mpoly_factor_core_qqbar(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx, void * data);

/* Factorization over Q(t_1, ..., t_r) (fmpz_mpoly_q) and over towers of
   gr_poly_quotient fields over Q or Q(t_1, ..., t_r), with the norms and
   the factorizations over the base computed over Z (internal). A field
   K = K_0(a_1, ..., a_k), K_0 = Q(t_1, ..., t_r), is described for
   polynomials in n variables by the flat ring Z[x_1, ..., x_n, a_k, ...,
   a_1, t_1, ..., t_r] (lex, the context Z), the moduli M[j - 1] of the
   a_j (polynomials in a_j, ..., a_1, t with the denominators cleared),
   and the conversions: flat sets P to u A for a unit u of K (P a
   polynomial over Z), unflat sets A to the image of P in K[x]. */
typedef struct gr_mpoly_flat_field_struct_tag
{
    slong n;
    slong k;
    slong r;
    fmpz_mpoly_ctx_struct * Z;
    fmpz_mpoly_struct * M;
    gr_ctx_struct ** K;         /* (the gr_poly_quotient tower K[0], ..., K[k]) */
    slong * tmap;
    slong * tback;
    int (*flat)(fmpz_mpoly_struct * P, const gr_mpoly_t A, gr_mpoly_ctx_t ctx, struct gr_mpoly_flat_field_struct_tag * FF);
    int (*unflat)(gr_mpoly_t A, gr_mpoly_ctx_t ctx, const fmpz_mpoly_struct * P, struct gr_mpoly_flat_field_struct_tag * FF);
    void * data;
}
gr_mpoly_flat_field_struct;

slong _gr_mpoly_tower_depth(gr_ctx_t K);
WARN_UNUSED_RESULT int _gr_mpoly_flat_field_init(gr_mpoly_flat_field_struct * FF, gr_ctx_t K, slong n);
WARN_UNUSED_RESULT int _gr_mpoly_flat_field_init_dynamic(gr_mpoly_flat_field_struct * FF, gr_ctx_t K, slong n);
void _gr_mpoly_flat_field_clear(gr_mpoly_flat_field_struct * FF);
WARN_UNUSED_RESULT int _gr_mpoly_flat_field_unflat_elem(gr_ptr res, const fmpz_mpoly_struct * p, slong j, gr_mpoly_flat_field_struct * FF);
WARN_UNUSED_RESULT int _gr_mpoly_factor_irred_flat(gr_mpoly_vec_t Af, const gr_mpoly_t A, gr_mpoly_ctx_t ctx, gr_mpoly_flat_field_struct * FF);
WARN_UNUSED_RESULT int _gr_mpoly_flat_gcd_modular(fmpz_mpoly_t G, const fmpz_mpoly_t A, const fmpz_mpoly_t B,
    const gr_mpoly_flat_field_struct * FF, int (*verify)(const fmpz_mpoly_t G, void * arg), void * arg);
extern FLINT_TLS_PREFIX slong _gr_mpoly_flat_gcd_prime_bits;
extern FLINT_TLS_PREFIX int _gr_mpoly_flat_gcd_cutoffs;
WARN_UNUSED_RESULT int _gr_mpoly_gcd_flat(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx, gr_mpoly_flat_field_struct * FF);
WARN_UNUSED_RESULT int _gr_poly_gcd_flat(gr_poly_t G, const gr_poly_t A, const gr_poly_t B, gr_ctx_t K, gr_mpoly_flat_field_struct * FF);
slong _gr_mpoly_flat_field_degree(const gr_mpoly_flat_field_struct * FF);
int _gr_poly_gcd_flat_suits(slong D, slong lenA, slong lenB);
int _gr_mpoly_gcd_flat_suits(slong D, slong lenA, slong lenB);
int _gr_mpoly_flat_gcd_tower_suits(slong k, slong D, slong lenA, slong lenB);
WARN_UNUSED_RESULT int _gr_poly_quotient_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_poly_quotient_poly_gcd(gr_ptr G, slong * lenG, gr_srcptr A, slong lenA, gr_srcptr B, slong lenB, gr_ctx_t K);
WARN_UNUSED_RESULT int _gr_fmpz_mpoly_q_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_fmpz_mpoly_q_poly_gcd(gr_ptr G, slong * lenG, gr_srcptr A, slong lenA, gr_srcptr B, slong lenB, gr_ctx_t K);
WARN_UNUSED_RESULT int _gr_mpoly_factor_irred_tower(gr_mpoly_vec_t Af, const gr_mpoly_t A, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_factor_core_tower(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx, void * data);
WARN_UNUSED_RESULT int gr_mpoly_factor_tower(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_poly_factor_tower(gr_ptr c, gr_vec_t fac, fmpz_vec_t mult, const gr_poly_t F, int flags, gr_ctx_t K);
WARN_UNUSED_RESULT int _gr_poly_quotient_mpoly_factor(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_poly_quotient_poly_factor(gr_ptr c, gr_vec_t fac, fmpz_vec_t mult, const gr_poly_t F, int flags, gr_ctx_t K);

/* Nested polynomial rings (gr_poly and gr_mpoly over polynomial rings),
   through the flat polynomials over the ground ring */
slong _gr_ctx_nested_poly_nvars(gr_ctx_struct ** ground, gr_ctx_t R);
WARN_UNUSED_RESULT int _gr_nested_get_flat(gr_mpoly_t B, gr_srcptr x, gr_ctx_t R, gr_mpoly_ctx_t fctx);
WARN_UNUSED_RESULT int _gr_nested_set_flat(gr_ptr x, gr_ctx_t R, const gr_mpoly_t B, gr_mpoly_ctx_t fctx);
WARN_UNUSED_RESULT int gr_mpoly_factor_nested(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_gcd_cofactors_nested(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_poly_factor_nested(gr_ptr c, gr_vec_t fac, fmpz_vec_t exp, gr_srcptr pol, int flags, gr_ctx_t cctx);
WARN_UNUSED_RESULT int _gr_poly_gcd_nested(gr_ptr G, slong * lenG, gr_srcptr A, slong lenA, gr_srcptr B, slong lenB, gr_ctx_t cctx);
WARN_UNUSED_RESULT int gr_mpoly_factor_method(gr_mpoly_t c, gr_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx);

GR_MPOLY_INLINE WARN_UNUSED_RESULT int
gr_mpoly_factor(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx)
{
    return GR_MPOLY_FACTOR_OP(GR_MPOLY_CCTX(ctx), MPOLY_FACTOR)(c, fac, exp, A, flags, ctx);
}

GR_MPOLY_INLINE WARN_UNUSED_RESULT int
gr_mpoly_divides(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    return GR_MPOLY_BINARY_OP(GR_MPOLY_CCTX(ctx), MPOLY_DIVIDES)(Q, A, B, ctx);
}
WARN_UNUSED_RESULT int gr_mpoly_divides_heap(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_divides_heap_threaded(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);

WARN_UNUSED_RESULT int gr_mpoly_divexact(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_divexact_heap_threaded(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);

WARN_UNUSED_RESULT int gr_mpoly_div(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_div_heap_threaded(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
GR_MPOLY_INLINE WARN_UNUSED_RESULT int
gr_mpoly_divrem(gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
{
    return GR_MPOLY_DIVREM_OP(GR_MPOLY_CCTX(ctx), MPOLY_DIVREM)(Q, R, A, B, ctx);
}
WARN_UNUSED_RESULT int gr_mpoly_divrem_heap(gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_divrem_heap_threaded(gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);

WARN_UNUSED_RESULT int gr_mpoly_div_weak(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_div_weak_heap_threaded(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_divrem_weak(gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_divrem_weak_heap_threaded(gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);

WARN_UNUSED_RESULT int gr_mpoly_divrem_ideal(gr_mpoly_vec_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_vec_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_divrem_ideal_heap_threaded(gr_mpoly_vec_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_vec_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_divrem_ideal_weak(gr_mpoly_vec_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_vec_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_divrem_ideal_weak_heap_threaded(gr_mpoly_vec_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_vec_t B, gr_mpoly_ctx_t ctx);

WARN_UNUSED_RESULT int gr_mpoly_quasidiv(gr_ptr scale, gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_quasidivrem(gr_ptr scale, gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_quasidivrem_heap(gr_ptr scale, gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);

WARN_UNUSED_RESULT int gr_mpoly_quasidivrem_ideal(gr_ptr scale, gr_mpoly_vec_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_vec_t B, gr_mpoly_ctx_t ctx);

/* Groebner bases */
WARN_UNUSED_RESULT int gr_mpoly_primitive_part(gr_mpoly_t res, const gr_mpoly_t A, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_spoly(gr_mpoly_t res, const gr_mpoly_t f, const gr_mpoly_t g, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_spoly_fraction_free(gr_mpoly_t res, const gr_mpoly_t f, const gr_mpoly_t g, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_reduction_monic_part(gr_mpoly_t res, const gr_mpoly_t f, const gr_mpoly_vec_t I, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_reduction_primitive_part(gr_mpoly_t res, const gr_mpoly_t f, const gr_mpoly_vec_t I, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_vec_set_monic_unique(gr_mpoly_vec_t G, const gr_mpoly_vec_t F, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_vec_set_primitive_unique(gr_mpoly_vec_t G, const gr_mpoly_vec_t F, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_buchberger_naive(gr_mpoly_vec_t G, const gr_mpoly_vec_t F, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_buchberger_naive_with_limits(gr_mpoly_vec_t G, const gr_mpoly_vec_t F, slong ideal_len_limit, slong poly_len_limit, slong poly_bits_limit, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_buchberger_naive_fraction_free(gr_mpoly_vec_t G, const gr_mpoly_vec_t F, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_buchberger_naive_fraction_free_with_limits(gr_mpoly_vec_t G, const gr_mpoly_vec_t F, slong ideal_len_limit, slong poly_len_limit, slong poly_bits_limit, gr_mpoly_ctx_t ctx);
truth_t gr_mpoly_vec_is_groebner(const gr_mpoly_vec_t G, const gr_mpoly_vec_t F, gr_mpoly_ctx_t ctx);
truth_t gr_mpoly_vec_is_autoreduced(const gr_mpoly_vec_t G, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_vec_autoreduction(gr_mpoly_vec_t G, const gr_mpoly_vec_t Gin, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_vec_autoreduction_groebner(gr_mpoly_vec_t G, const gr_mpoly_vec_t Gin, gr_mpoly_ctx_t ctx);

WARN_UNUSED_RESULT int gr_mpoly_inv(gr_mpoly_t res, const gr_mpoly_t poly, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_canonical_associate(gr_mpoly_t res, gr_mpoly_t u, const gr_mpoly_t poly, gr_mpoly_ctx_t ctx);

/* Derivative and integral */

WARN_UNUSED_RESULT int gr_mpoly_derivative(gr_mpoly_t A, const gr_mpoly_t B, slong var, gr_mpoly_ctx_t ctx);

WARN_UNUSED_RESULT int gr_mpoly_integral(gr_mpoly_t A, const gr_mpoly_t B, slong var, gr_mpoly_ctx_t ctx);

/* Whether elements of cctx are shallow: they own no memory, so they are
   copied by memcpy and need no initialisation or clearing (unused storage
   may hold anything), and they are zero exactly when all bytes are zero.
   Algorithms that move many coefficients use this to avoid a call per
   coefficient and the initialisation of storage they fill anyway. */
GR_MPOLY_INLINE int
_gr_ctx_has_shallow_elements(gr_ctx_t cctx)
{
    return cctx->which_ring == GR_CTX_NMOD ||
           cctx->which_ring == GR_CTX_NMOD8 ||
           cctx->which_ring == GR_CTX_NMOD32 ||
           cctx->which_ring == GR_CTX_FQ_NMOD_PACKED;
}

/* Univariate polynomials with multivariate coefficients */

void gr_mpoly_univar_init(gr_mpoly_univar_t A, gr_mpoly_ctx_t ctx);
void gr_mpoly_univar_clear(gr_mpoly_univar_t A, gr_mpoly_ctx_t ctx);
void gr_mpoly_univar_fit_length(gr_mpoly_univar_t A, slong length, gr_mpoly_ctx_t ctx);

GR_MPOLY_INLINE void
gr_mpoly_univar_zero(gr_mpoly_univar_t A, gr_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    A->length = 0;
}

GR_MPOLY_INLINE void
gr_mpoly_univar_swap(gr_mpoly_univar_t A, gr_mpoly_univar_t B, gr_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    FLINT_SWAP(gr_mpoly_univar_struct, *A, *B);
}

GR_MPOLY_INLINE slong
gr_mpoly_univar_length(const gr_mpoly_univar_t A, gr_mpoly_ctx_t FLINT_UNUSED(ctx))
{
    return A->length;
}

WARN_UNUSED_RESULT int gr_mpoly_univar_set(gr_mpoly_univar_t A, const gr_mpoly_univar_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_univar_resultant(gr_mpoly_t r, const gr_mpoly_univar_t A, const gr_mpoly_univar_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_univar_discriminant(gr_mpoly_t d, const gr_mpoly_univar_t A, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_univar_pseudo_gcd(gr_mpoly_univar_t G, const gr_mpoly_univar_t A, const gr_mpoly_univar_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_univar_set_coeff_ui(gr_mpoly_univar_t A, ulong e, const gr_mpoly_t c, gr_mpoly_ctx_t ctx);
int gr_mpoly_univar_degree_fits_si(const gr_mpoly_univar_t A, gr_mpoly_ctx_t ctx);
slong gr_mpoly_univar_get_term_exp_si(gr_mpoly_univar_t A, slong i, gr_mpoly_ctx_t ctx);

GR_MPOLY_INLINE WARN_UNUSED_RESULT int
gr_mpoly_univar_get_term_coeff(gr_mpoly_t c, const gr_mpoly_univar_t A, slong i, gr_mpoly_ctx_t ctx)
{
    FLINT_ASSERT((ulong) i < (ulong) A->length);
    return gr_mpoly_set(c, A->coeffs + i, ctx);
}

GR_MPOLY_INLINE void
gr_mpoly_univar_swap_term_coeff(gr_mpoly_t c, gr_mpoly_univar_t A, slong i, gr_mpoly_ctx_t ctx)
{
    FLINT_ASSERT((ulong) i < (ulong) A->length);
    gr_mpoly_swap(c, A->coeffs + i, ctx);
}

truth_t gr_mpoly_univar_is_canonical(const gr_mpoly_univar_t A, gr_mpoly_ctx_t ctx);
int gr_mpoly_univar_write_pretty(gr_stream_t out, const gr_mpoly_univar_t A, const char * x, gr_mpoly_ctx_t ctx);
int gr_mpoly_univar_print_pretty(const gr_mpoly_univar_t A, const char * x, gr_mpoly_ctx_t ctx);

WARN_UNUSED_RESULT int gr_mpoly_to_univar(gr_mpoly_univar_t A, const gr_mpoly_t B, slong var, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_mpoly_from_univar(gr_mpoly_t A, flint_bitcnt_t Abits, const gr_mpoly_univar_t B, slong var, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_from_univar(gr_mpoly_t A, const gr_mpoly_univar_t B, slong var, gr_mpoly_ctx_t ctx);

/* Deflation and inflation of exponents, and the monomial content */

void gr_mpoly_deflation(fmpz * shift, fmpz * stride, const gr_mpoly_t A, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_deflate(gr_mpoly_t A, const gr_mpoly_t B, const fmpz * shift, const fmpz * stride, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_inflate(gr_mpoly_t A, const gr_mpoly_t B, const fmpz * shift, const fmpz * stride, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_monomial_content(gr_mpoly_t M, const gr_mpoly_t A, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_term_content(gr_mpoly_t M, const gr_mpoly_t A, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_content_vars(gr_mpoly_t g, const gr_mpoly_t A, const slong * vars, slong num_vars, gr_mpoly_ctx_t ctx);

/* Evaluation */

WARN_UNUSED_RESULT int gr_mpoly_evaluate_one(gr_mpoly_t A, const gr_mpoly_t B, slong var, gr_srcptr val, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int gr_mpoly_evaluate(gr_ptr res, const gr_mpoly_t A, gr_srcptr vals, gr_mpoly_ctx_t ctx);

/* The same for univariates whose coefficients have the single-alloc
   layout (fmpz_mpoly_univar_struct, fq_zech_mpoly_univar_struct). The
   shallow alias allocates an array of its own, freed by
   _gr_mpoly_univar_shallow_clear. */
void _gr_mpoly_univar_swap_single_alloc(gr_mpoly_univar_t A, void * B, gr_mpoly_ctx_t ctx);
void _gr_mpoly_univar_shallow_from_single_alloc(gr_mpoly_univar_t res, const void * B, gr_mpoly_ctx_t ctx);
void _gr_mpoly_univar_shallow_clear(gr_mpoly_univar_t res, gr_mpoly_ctx_t ctx);

/* Kernel methods (GR_METHOD_MPOLY_ADD etc.) of particular coefficient rings.
   They return the same status as the generic gr_mpoly function, and fall back
   on it where the typed code does not apply (for example a leading
   coefficient that is not invertible). */

WARN_UNUSED_RESULT int _gr_nmod_mpoly_add(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_nmod_mpoly_sub(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_nmod_mpoly_mul(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_nmod_mpoly_divides(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_nmod_mpoly_divrem(gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);

WARN_UNUSED_RESULT int _gr_fmpz_mod_mpoly_mul(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_fmpz_mod_mpoly_divides(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);

WARN_UNUSED_RESULT int _gr_fmpz_mpoly_mul(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_fmpz_mpoly_divides(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_fmpz_mpoly_pow_ui(gr_mpoly_t A, const gr_mpoly_t B, ulong k, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_fmpz_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_nmod_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_fmpq_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_fmpz_mod_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_fmpz_mpoly_factor(fmpz_t c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_fmpq_mpoly_factor(fmpq_t c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_fmpz_mpoly_factor_algo(fmpz_t c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, unsigned int algo, gr_mpoly_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_fmpq_mpoly_factor_algo(fmpq_t c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, unsigned int algo, gr_mpoly_ctx_t ctx);

#ifdef __cplusplus
}
#endif

#endif
