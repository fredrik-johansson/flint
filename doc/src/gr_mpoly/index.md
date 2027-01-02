---
title: gr_mpoly.h
header: gr_mpoly.h
description: Sparse multivariate polynomials over any generic ring, with heap-based multiplication and division (also multithreaded), GCDs, factorisation, resultants and Gröbner bases, as a generic ring in its own right.
category: Generic rings
order: 9
---

This module implements sparse multivariate polynomials $f \in R[X_1,
\ldots, X_n]$ over a ring $R$ given by a generic context. A polynomial
is stored as an array of coefficients in $R$ and an array of packed
exponent vectors, sorted by a monomial ordering, in the same format as
`fmpz_mpoly` and the other multivariate modules ([](mpoly)). Unlike
`gr_poly`, the context of this module is the context of the polynomial
ring itself: a `gr_mpoly_ctx_t` is a `gr_ctx_t` whose elements are
`gr_mpoly_t`, so the polynomials can be used with the generic functions
(`gr_add`, `gr_mul`, `gr_div`, `gr_set_str`, ...), in matrices
(`gr_mat`), as coefficients of univariate polynomials and in any other
generic algorithm.

Products are computed with Johnson's heap algorithm and exact quotients
and divisions with remainder with the heap algorithm of Monagan and
Pearce [@MonPea2007; @MonPea2009], in parallel for large inputs over
thread-safe coefficient rings ([](algorithms/multivariate/multiplication),
[](algorithms/multivariate/division)). The module also computes GCDs
([](#gcd)), factorisations, resultants and Gröbner bases. The specialised
multivariate modules (`fmpz_mpoly`, `nmod_mpoly`, `fq_nmod_mpoly`, ...;
see [](algorithms/multivariate/overview)) use these GCDs and
factorisations through views of their polynomials, and keep faster
kernels for arithmetic over their rings, which `gr_mpoly` calls in turn.

## Types and conventions {#conventions}

::: type
gr_mpoly_struct
gr_mpoly_t

A multivariate polynomial: the fields are `coeffs` (an array of
coefficients in $R$), `exps` (the packed exponent vectors, `bits` bits
per exponent field), `length` (the number of terms), `bits`, and the
allocated sizes `coeffs_alloc` and `exps_alloc`. The terms are sorted
in decreasing order of their monomials with respect to the ordering of
the context, and no two terms have the same monomial. A `gr_mpoly_t` is
an array of one `gr_mpoly_struct`.
:::

A polynomial is *normalised* by removing terms whose coefficient is
provably zero. Over rings with undecidable zero tests (balls, exact
real numbers) a coefficient that may be zero is kept, as in $3xy^2 +
[\pm 0.01] xy$, so that the length and the degrees are upper bounds;
functions that need the exact term structure, such as division, return
`GR_UNABLE` for such inputs. Functions returning `int` return status
codes as described in [](gr), and functions without a leading
underscore allow aliasing of inputs and outputs.

::: type
gr_mpoly_ctx_struct
gr_mpoly_ctx_t

The context of a polynomial ring $R[X_1, \ldots, X_n]$. It is a
`gr_ctx_t`, so the generic `gr` functions can be used with it: `gr_add`
on `gr_mpoly_t` elements of this context is `gr_mpoly_add`. The
context data (of type `_gr_mpoly_ctx_struct`) consists of the
coefficient context `cctx`, which is not owned by the polynomial
context and must stay alive as long as it is used; an `mpoly_ctx_t`
`mctx` with the number of variables and the monomial ordering, which is
owned; and an optional array `vars` of names of the generators, set
with `gr_mpoly_ctx_set_gen_names` (by default `NULL`, meaning default
names). The names are used for printing, for parsing with `gr_set_str`
and for conversions between rings.
:::

::: macro
GR_MPOLY_CCTX(ctx)
GR_MPOLY_MCTX(ctx)
GR_MPOLY_VARS(ctx)
GR_MPOLY_NVARS(ctx)

The coefficient context, the `mpoly_ctx_struct` of the exponent format
and ordering, the array of generator names, and the number of variables
of a `gr_mpoly` context.
:::

## Contexts {#contexts}

::: function
void gr_mpoly_ctx_init(gr_mpoly_ctx_t ctx, gr_ctx_t base_ring, slong nvars, const ordering_t ord)

Initialises `ctx` as the ring of polynomials in `nvars` variables over
`base_ring`, with the monomial ordering `ord` (`ORD_LEX`, `ORD_DEGLEX`
or `ORD_DEGREVLEX`).
:::

::: function
void gr_mpoly_ctx_init_rand(gr_mpoly_ctx_t ctx, flint_rand_t state, gr_ctx_t base_ring, slong max_nvars)

Initialises `ctx` with a random number of variables between 0 and
`max_nvars` and a random ordering, for testing.
:::

::: function
void gr_mpoly_ctx_clear(gr_mpoly_ctx_t ctx)

Clears the context (but not the coefficient ring).
:::

::: function
int gr_mpoly_ctx_set_gen_names(gr_mpoly_ctx_t ctx, const char ** s)

Sets the names of the $n$ generators to copies of the strings `s[0]`,
…, `s[n-1]`.
:::

::: function
int gr_mpoly_ctx_write(gr_stream_t out, gr_mpoly_ctx_t ctx)
truth_t gr_mpoly_ctx_is_ring(gr_mpoly_ctx_t ctx)
truth_t gr_mpoly_ctx_is_zero_ring(gr_mpoly_ctx_t ctx)
truth_t gr_mpoly_ctx_is_commutative_ring(gr_mpoly_ctx_t ctx)
truth_t gr_mpoly_ctx_is_integral_domain(gr_mpoly_ctx_t ctx)
truth_t gr_mpoly_ctx_is_field(gr_mpoly_ctx_t ctx)
truth_t gr_mpoly_ctx_is_threadsafe(gr_mpoly_ctx_t ctx)

Context methods: a description of the ring, and structural predicates
inherited from the coefficient ring. The polynomial ring is a field
only if it has no variables and the coefficient ring is a field.
:::

### Views of typed contexts {#views}

The typed modules ([](nmod_mpoly), [](fmpz_mpoly), [](fmpz_mod_mpoly))
can call `gr_mpoly` code on their own polynomials through a view of their
context, and `gr_mpoly` can call their kernels the same way.

When the coefficient ring is `nmod` or `fmpz_mod`, the `mpoly_ctx_struct`
of a `gr_mpoly` context, `GR_MPOLY_MCTX(ctx)`, is always the `minfo` field
of a matching `nmod_mpoly_ctx_struct` or `fmpz_mod_mpoly_ctx_struct`:
`gr_mpoly_ctx_init` allocates one, and a view points into the typed
context it was made from. For any coefficient ring it can also be cast to
`fmpz_mpoly_ctx_struct`, which holds nothing else.

::: function
void _gr_mpoly_ctx_init_view(gr_mpoly_ctx_t ctx, gr_ctx_t cctx, const mpoly_ctx_struct * mctx)

Initialises `ctx` as the polynomial ring over `cctx` with the monomial
data `mctx`, by reference. The caller must ensure the property above for
`mctx`. The view must not be cleared, nor used after `cctx` or `mctx` is
cleared.
:::

::: function
void _gr_mpoly_ctx_init_same_monomials(gr_mpoly_ctx_t ctx, gr_ctx_t base_ring, const gr_mpoly_ctx_t other)

Initialises *ctx* over *base_ring* with the variables and ordering of
*other*, copying its monomial data instead of building it again (which
costs as much as a small GCD).
:::

::: function
void _gr_mpoly_ctx_update_base(gr_mpoly_ctx_t ctx)

After the base ring of *ctx* was initialised again in place as the same
kind of ring (`nmod` or `fmpz_mod` with another modulus), updates the
copy of it that *ctx* keeps for the typed kernels, so that one context
serves for several moduli.
:::

::: function
void _gr_mpoly_ctx_view_nmod_mpoly(gr_mpoly_ctx_t ctx, gr_ctx_t cctx, const nmod_mpoly_ctx_struct * tctx)
void _gr_mpoly_ctx_view_fmpz_mpoly(gr_mpoly_ctx_t ctx, gr_ctx_t cctx, const fmpz_mpoly_ctx_struct * tctx)
void _gr_mpoly_ctx_view_fmpz_mod_mpoly(gr_mpoly_ctx_t ctx, gr_ctx_t cctx, const fmpz_mod_mpoly_ctx_struct * tctx)
void _gr_mpoly_ctx_view_fq_nmod_mpoly(gr_mpoly_ctx_t ctx, gr_ctx_t cctx, const fq_nmod_mpoly_ctx_struct * tctx)

Sets `cctx` to the coefficient ring of the typed context `tctx`, and
`ctx` to a view of `tctx` over `cctx`. Neither needs clearing; both are
valid while `tctx` is. An `nmod_mpoly_struct` or `fmpz_mod_mpoly_struct`
over `tctx` can then be passed to `gr_mpoly` functions as a
`gr_mpoly_struct`, since the layouts agree. The view of an
`fq_nmod_mpoly` context is over the packed `fq_nmod` ring, and its
polynomials need the conversion of `coeffs_alloc` below.
:::

## Memory management {#memory}

::: function
void gr_mpoly_init(gr_mpoly_t A, gr_mpoly_ctx_t ctx)
void gr_mpoly_init2(gr_mpoly_t A, slong alloc, gr_mpoly_ctx_t ctx)
void gr_mpoly_init3(gr_mpoly_t A, slong alloc, flint_bitcnt_t bits, gr_mpoly_ctx_t ctx)

Initialise `A` as the zero polynomial; `init2` and `init3` allocate
space for `alloc` terms, with the default number of bits per exponent
or with `bits` bits.
:::

::: function
void gr_mpoly_clear(gr_mpoly_t A, gr_mpoly_ctx_t ctx)

Clears `A`.
:::

::: function
void gr_mpoly_fit_length(gr_mpoly_t A, slong len, gr_mpoly_ctx_t ctx)
void gr_mpoly_fit_bits(gr_mpoly_t A, flint_bitcnt_t bits, gr_mpoly_ctx_t ctx)
void gr_mpoly_fit_length_fit_bits(gr_mpoly_t A, slong len, flint_bitcnt_t bits, gr_mpoly_ctx_t ctx)
void gr_mpoly_fit_length_reset_bits(gr_mpoly_t A, slong len, flint_bitcnt_t bits, gr_mpoly_ctx_t ctx)

Ensure space for `len` terms, or exponent fields of at least `bits` bits
(repacking the existing exponents), or both. The *reset_bits* version
sets the number of bits to `bits` without preserving the exponents,
for use before writing a new polynomial.
:::

::: function
void _gr_mpoly_fit_length(gr_ptr * coeffs, slong * coeffs_alloc, ulong ** exps, slong * exps_alloc, slong N, slong length, gr_ctx_t cctx)

Grows the arrays `*coeffs` and `*exps` (with `N` words per exponent
vector) to hold at least `length` terms, updating the allocation
counters. Here `cctx` is the coefficient ring.
:::

::: function
void _gr_mpoly_set_length(gr_mpoly_t A, slong newlen, gr_mpoly_ctx_t ctx)
slong gr_mpoly_length(const gr_mpoly_t x, gr_mpoly_ctx_t ctx)

Set the number of terms of `A` (which must be allocated), without
normalising, and return the number of terms.
:::

::: function
void _gr_mpoly_normalise(gr_mpoly_t A, gr_mpoly_ctx_t ctx)

Removes the terms whose coefficient is provably zero. All functions
return normalised polynomials; this is for code that writes terms
directly.
:::

::: function
void gr_mpoly_swap(gr_mpoly_t A, gr_mpoly_t B, gr_mpoly_ctx_t ctx)
void gr_mpoly_set_shallow(gr_mpoly_t res, const gr_mpoly_t poly, gr_mpoly_ctx_t ctx)

Swap two polynomials in constant time, and make `res` a shallow copy of
`poly` sharing its arrays (which must then not be cleared twice).
:::

`fmpz_mpoly_struct` and `fq_zech_mpoly_struct` keep a single allocation
count for coefficients and exponents, and keep the coefficients past the
length demoted, so they are converted rather than cast:

::: function
void _gr_mpoly_swap_single_alloc(gr_mpoly_t A, void * B, gr_mpoly_ctx_t ctx)
void _gr_mpoly_swap_fmpz_mpoly(gr_mpoly_t A, fmpz_mpoly_t B, gr_mpoly_ctx_t ctx)

Swaps the contents of `A` and `B` in constant time apart from clearing
spare coefficients, converting each to the other layout without copying
any terms. `B` points to an `fmpz_mpoly_struct`, or to an
`fq_zech_mpoly_struct` when the coefficient ring is `fq_zech`. The usual
way to call code on one layout with an output in the other is to swap
the output into an empty polynomial, call, and swap back.

The single-alloc layout keeps the coefficients past the length demoted
(`fmpz_mpoly` writes small values there in place), so converting `A` to
it demotes all its allocated coefficients past its length, in time
proportional to the allocation.
:::

::: function
void _gr_mpoly_swap_single_alloc_bounded(gr_mpoly_t A, void * B, slong hi, gr_mpoly_ctx_t ctx)
void _gr_mpoly_swap_fmpz_mpoly_bounded(gr_mpoly_t A, fmpz_mpoly_t B, slong hi, gr_mpoly_ctx_t ctx)

The same, demoting only the coefficients of `A` below index `hi`; the
caller promises that the others are demoted already. A wrapper whose
output was swapped in with length $L$ and which writes at most $m$
coefficients passes $\max(L, m)$, so that a small result in a large
allocation costs no more than the result.
:::

::: function
void _gr_mpoly_shallow_from_single_alloc(gr_mpoly_t res, const void * A, gr_mpoly_ctx_t ctx)
void _gr_mpoly_shallow_to_single_alloc(void * res, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
void _gr_mpoly_shallow_from_fmpz_mpoly(gr_mpoly_t res, const fmpz_mpoly_t A, gr_mpoly_ctx_t ctx)
void _gr_mpoly_shallow_to_fmpz_mpoly(fmpz_mpoly_t res, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)

Sets `res` to a read-only alias of `A` in the other layout, for use as an
input. It must not be modified or cleared.
:::

::: function
void _gr_mpoly_from_fq_nmod_mpoly_inplace(void * A, slong n, slong d)
void _gr_mpoly_to_fq_nmod_mpoly_inplace(void * A, slong n, slong d)

An `fq_nmod_mpoly_struct` is a `gr_mpoly_struct` over the packed
`fq_nmod` ring of degree $d$, except that its `coeffs_alloc` counts
words. These convert the $n$ consecutive structs at `A` in place, from
the `fq_nmod_mpoly` count to the `gr_mpoly` one and back.
:::

::: function
int _gr_ctx_has_shallow_elements(gr_ctx_t cctx)

Whether the elements of `cctx` are shallow: they own no memory, so they
are copied with `memcpy` and need no initialisation or clearing (unused
storage may hold anything), and they are zero exactly when all their
bytes are zero. This holds for the `nmod`, `nmod8`, `nmod32` and packed
`fq_nmod` rings. Code that moves many coefficients uses it to avoid a
call per coefficient and the initialisation of storage it fills anyway.
:::

## Vectors of polynomials {#vectors}

::: type
gr_mpoly_vec_struct
gr_mpoly_vec_t

A resizable vector of polynomials over one context, with the fields
`entries`, `alloc` and `length`. It has the layout of a `gr_vec_t`
whose elements are polynomials, and can be cast to and from it.
:::

::: function
void gr_mpoly_vec_init(gr_mpoly_vec_t vec, slong len, gr_mpoly_ctx_t ctx)
void gr_mpoly_vec_clear(gr_mpoly_vec_t vec, gr_mpoly_ctx_t ctx)

Initialise `vec` as `len` zero polynomials, and clear it.
:::

::: function
gr_mpoly_struct * gr_mpoly_vec_entry_ptr(gr_mpoly_vec_t vec, slong i, gr_mpoly_ctx_t ctx)
const gr_mpoly_struct * gr_mpoly_vec_entry_srcptr(const gr_mpoly_vec_t vec, slong i, gr_mpoly_ctx_t ctx)
slong gr_mpoly_vec_length(const gr_mpoly_vec_t vec, gr_mpoly_ctx_t ctx)

Return a pointer to the entry with index $0 \le i <$ `length`, and the
length.
:::

::: function
void gr_mpoly_vec_fit_length(gr_mpoly_vec_t vec, slong len, gr_mpoly_ctx_t ctx)
void gr_mpoly_vec_set_length(gr_mpoly_vec_t vec, slong len, gr_mpoly_ctx_t ctx)
int gr_mpoly_vec_set(gr_mpoly_vec_t res, const gr_mpoly_vec_t src, gr_mpoly_ctx_t ctx)
int gr_mpoly_vec_append(gr_mpoly_vec_t vec, const gr_mpoly_t f, gr_mpoly_ctx_t ctx)

Allocate space for `len` entries, change the length (appending zero
polynomials), copy a vector, and append a copy of `f`.
:::

## Assignment, generators and comparisons {#basic}

::: function
int gr_mpoly_set(gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_zero(gr_mpoly_t A, gr_mpoly_ctx_t ctx)
int gr_mpoly_one(gr_mpoly_t A, gr_mpoly_ctx_t ctx)

Set `A` to a copy of `B`, to zero or to one.
:::

::: function
int gr_mpoly_set_scalar(gr_mpoly_t A, gr_srcptr c, gr_mpoly_ctx_t ctx)
int gr_mpoly_set_ui(gr_mpoly_t A, ulong c, gr_mpoly_ctx_t ctx)
int gr_mpoly_set_si(gr_mpoly_t A, slong c, gr_mpoly_ctx_t ctx)
int gr_mpoly_set_fmpz(gr_mpoly_t A, const fmpz_t c, gr_mpoly_ctx_t ctx)
int gr_mpoly_set_fmpq(gr_mpoly_t A, const fmpq_t c, gr_mpoly_ctx_t ctx)

Set `A` to the constant polynomial $c$.
:::

::: function
int gr_mpoly_set_other(gr_mpoly_t res, gr_srcptr A, gr_ctx_t A_ctx, gr_mpoly_ctx_t ctx)

Converts the element `A` of the ring `A_ctx` into the polynomial ring.

::: details
If `A_ctx` is a multivariate polynomial ring, the coefficients are
converted and the generators matched: by name if both rings have named
generators (every generator used in `A` must have a namesake in
`ctx`), and directly if both rings have the same number of unnamed
generators and the same ordering. Other cases are not supported.
Otherwise `A` is converted as a constant into the coefficient ring.
Absorbing the generators of nested rings, as from $R[x, y][s, t]$ to
$R[x, y, s, t]$, is not supported.
:::
:::

::: function
int gr_mpoly_gen(gr_mpoly_t A, slong var, gr_mpoly_ctx_t ctx)
int gr_mpoly_gens(gr_vec_t res, gr_mpoly_ctx_t ctx)
int gr_mpoly_gens_recursive(gr_vec_t vec, gr_mpoly_ctx_t ctx)

Set `A` to the generator with index `var` (from 0), `res` to the vector
of the generators $X_1, \ldots, X_n$, or `vec` to the generators of the
coefficient ring (recursively, as constants) followed by $X_1, \ldots,
X_n$.
:::

::: function
int gr_mpoly_symmetric_gens(gr_mpoly_t res, ulong k, const slong * vars, slong n, gr_mpoly_ctx_t ctx)
int gr_mpoly_symmetric(gr_mpoly_t res, ulong k, gr_mpoly_ctx_t ctx)

Sets `res` to the elementary symmetric polynomial $e_k$ in the `n`
distinct variables with indices `vars[0]`, ..., `vars[n-1]`,
respectively in all the variables of the ring: the sum of the
$\binom{n}{k}$ products of $k$ of the variables, $e_0 = 1$ and $e_k = 0$
for $k > n$.
:::

::: function
truth_t gr_mpoly_is_gr_poly(const gr_mpoly_t A, slong var, gr_mpoly_ctx_t ctx)
int gr_mpoly_get_gr_poly(gr_poly_t B, const gr_mpoly_t A, slong var, gr_mpoly_ctx_t ctx)
int gr_mpoly_set_gr_poly(gr_mpoly_t A, const gr_poly_t B, slong var, gr_mpoly_ctx_t ctx)

Converts between polynomials in the single variable with index `var` and
univariate polynomials (`gr_poly_t`) over the coefficient ring.
`gr_mpoly_is_gr_poly` returns whether `A` involves no other variable;
`gr_mpoly_get_gr_poly` returns `GR_DOMAIN` if it does, and `GR_UNABLE` if
the degree does not fit a `slong`. `gr_mpoly_set_gr_poly` sets `A` to
$B(X_{\mathrm{var}})$; it returns `GR_DOMAIN` if `var` is out of range.
:::

::: function
truth_t gr_mpoly_is_zero(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
truth_t gr_mpoly_is_one(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
truth_t gr_mpoly_is_gen(const gr_mpoly_t A, slong var, gr_mpoly_ctx_t ctx)
truth_t gr_mpoly_equal(const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)

Return whether `A` is zero, one, the generator with index `var`, or
equal to `B`, comparing terms and deciding coefficients in the
coefficient ring.
:::

## Random polynomials {#random}

::: function
int gr_mpoly_randtest_bits(gr_mpoly_t A, flint_rand_t state, slong length, flint_bitcnt_t exp_bits, gr_mpoly_ctx_t ctx)
int gr_mpoly_randtest_bound(gr_mpoly_t A, flint_rand_t state, slong length, ulong exp_bound, gr_mpoly_ctx_t ctx)
int _gr_mpoly_randtest_default(gr_mpoly_t res, flint_rand_t state, gr_mpoly_ctx_t ctx)

Set `A` to a random polynomial with up to `length` terms, with
exponents of up to `exp_bits` bits or less than `exp_bound`, and random
coefficients (`gr_randtest`). The *default* version, used for
`gr_randtest`, chooses small random parameters.
:::

## Input and output {#io}

::: function
int gr_mpoly_write_pretty(gr_stream_t out, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
int gr_mpoly_write(gr_stream_t out, gr_mpoly_t poly, gr_mpoly_ctx_t ctx)
int gr_mpoly_print_pretty(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)

Write the polynomial as an expression in the generator names of the
context, with the terms in decreasing order; `gr_mpoly_write` is the
same as `gr_mpoly_write_pretty`. Polynomials can be parsed with
`gr_set_str`.
:::

## Coefficients and terms {#terms}

::: function
int gr_mpoly_get_coeff_scalar_fmpz(gr_ptr c, const gr_mpoly_t A, const fmpz * exp, gr_mpoly_ctx_t ctx)
int gr_mpoly_get_coeff_scalar_ui(gr_ptr c, const gr_mpoly_t A, const ulong * exp, gr_mpoly_ctx_t ctx)

Set `c` to the coefficient of the monomial with exponent vector `exp`
(zero if there is no such term).
:::

::: function
int gr_mpoly_get_coeff_vars_ui(gr_mpoly_t C, const gr_mpoly_t A, const slong * vars, const ulong * exps, slong length, gr_mpoly_ctx_t ctx)

Sets `C` to the coefficient of $\prod_i x_{v_i}^{e_i}$ in `A` viewed as a
polynomial in the variables $x_{v_i}$ with coefficients in the other
variables, where $v_i$ = `vars[i]` and $e_i$ = `exps[i]` for
$0 \le i <$ `length`: the terms of `A` with exactly these exponents, the
exponents set to zero. The variables must be distinct; with
`length` zero, `C` is `A`. Returns `GR_DOMAIN` if a variable index is out
of range. `C` and `A` may alias.
:::

::: function
int gr_mpoly_set_coeff_scalar_fmpz(gr_mpoly_t A, gr_srcptr c, const fmpz * exp, gr_mpoly_ctx_t ctx)
int gr_mpoly_set_coeff_ui_fmpz(gr_mpoly_t A, ulong c, const fmpz * exp, gr_mpoly_ctx_t ctx)
int gr_mpoly_set_coeff_si_fmpz(gr_mpoly_t A, slong c, const fmpz * exp, gr_mpoly_ctx_t ctx)
int gr_mpoly_set_coeff_fmpz_fmpz(gr_mpoly_t A, const fmpz_t c, const fmpz * exp, gr_mpoly_ctx_t ctx)
int gr_mpoly_set_coeff_fmpq_fmpz(gr_mpoly_t A, const fmpq_t c, const fmpz * exp, gr_mpoly_ctx_t ctx)
int gr_mpoly_set_coeff_scalar_ui(gr_mpoly_t poly, gr_srcptr c, const ulong * exp, gr_mpoly_ctx_t ctx)
int gr_mpoly_set_coeff_ui_ui(gr_mpoly_t A, ulong c, const ulong * exp, gr_mpoly_ctx_t ctx)
int gr_mpoly_set_coeff_si_ui(gr_mpoly_t A, slong c, const ulong * exp, gr_mpoly_ctx_t ctx)
int gr_mpoly_set_coeff_fmpz_ui(gr_mpoly_t A, const fmpz_t c, const ulong * exp, gr_mpoly_ctx_t ctx)
int gr_mpoly_set_coeff_fmpq_ui(gr_mpoly_t A, const fmpq_t c, const ulong * exp, gr_mpoly_ctx_t ctx)

Set the coefficient of the monomial with exponent vector `exp` (given
as `fmpz` or `ulong` entries) to $c$, inserting or removing the term as
needed. Each call costs time linear in the number of terms; to build a
polynomial term by term, use the push functions below.
:::

::: function
void _gr_mpoly_push_exp_ui(gr_mpoly_t A, const ulong * exp, gr_mpoly_ctx_t ctx)
void _gr_mpoly_push_exp_fmpz(gr_mpoly_t A, const fmpz * exp, gr_mpoly_ctx_t ctx)
int gr_mpoly_push_term_scalar_ui(gr_mpoly_t A, gr_srcptr c, const ulong * exp, gr_mpoly_ctx_t ctx)
int gr_mpoly_push_term_scalar_fmpz(gr_mpoly_t A, gr_srcptr c, const fmpz * exp, gr_mpoly_ctx_t ctx)

Append a term with exponent vector `exp` at the end of `A`, increasing
the number of bits per exponent if necessary; the underscore versions
append only the monomial and leave the new coefficient for the caller
to set. The result is in general not sorted and may contain repeated
monomials or zero coefficients: call `gr_mpoly_sort_terms` and
`gr_mpoly_combine_like_terms` afterwards.
:::

::: function
int gr_mpoly_degrees_fit_si(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
void gr_mpoly_degrees_fmpz(fmpz ** degs, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
void gr_mpoly_degrees_si(slong * degs, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
void gr_mpoly_degree_fmpz(fmpz_t deg, const gr_mpoly_t A, slong var, gr_mpoly_ctx_t ctx)
slong gr_mpoly_degree_si(const gr_mpoly_t A, slong var, gr_mpoly_ctx_t ctx)
int gr_mpoly_total_degree_fits_si(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
void gr_mpoly_total_degree_fmpz(fmpz_t td, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
slong gr_mpoly_total_degree_si(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
void gr_mpoly_used_vars(int * used, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)

The degrees of `A` in each variable (the `fmpz` version takes an array of
pointers), in the variable `var`, and in total, $-1$ for the zero
polynomial, and whether they fit an `slong`; `gr_mpoly_used_vars` sets
`used[i]` to whether $x_i$ appears in `A`.
:::

::: function
int gr_mpoly_term_exp_fits_ui(const gr_mpoly_t A, slong i, gr_mpoly_ctx_t ctx)
int gr_mpoly_term_exp_fits_si(const gr_mpoly_t A, slong i, gr_mpoly_ctx_t ctx)
void gr_mpoly_get_term_exp_fmpz(fmpz ** exp, const gr_mpoly_t A, slong i, gr_mpoly_ctx_t ctx)
void gr_mpoly_get_term_exp_ui(ulong * exp, const gr_mpoly_t A, slong i, gr_mpoly_ctx_t ctx)
void gr_mpoly_get_term_exp_si(slong * exp, const gr_mpoly_t A, slong i, gr_mpoly_ctx_t ctx)
ulong gr_mpoly_get_term_var_exp_ui(const gr_mpoly_t A, slong i, slong var, gr_mpoly_ctx_t ctx)
slong gr_mpoly_get_term_var_exp_si(const gr_mpoly_t A, slong i, slong var, gr_mpoly_ctx_t ctx)

Whether the exponents of term $i$ of `A` fit a `ulong`, respectively an
`slong`, and the exponents of the term: all of them (the `fmpz`
version takes an array of pointers) or that of the variable `var`. The
get functions throw if $i$ is out of range; the `ui` and `si` versions
require the exponents to fit.
:::

::: function
void gr_mpoly_set_term_exp_fmpz(gr_mpoly_t A, slong i, fmpz * const * exp, gr_mpoly_ctx_t ctx)
void gr_mpoly_set_term_exp_ui(gr_mpoly_t A, slong i, const ulong * exp, gr_mpoly_ctx_t ctx)

Sets the exponents of term $i$ of `A`, repacking the exponents of `A`
if they need more bits. The terms may then be out of order or have equal
monomials: call `gr_mpoly_sort_terms` and `gr_mpoly_combine_like_terms`.
:::

::: function
int gr_mpoly_get_term(gr_mpoly_t M, const gr_mpoly_t A, slong i, gr_mpoly_ctx_t ctx)
int gr_mpoly_get_term_monomial(gr_mpoly_t M, const gr_mpoly_t A, slong i, gr_mpoly_ctx_t ctx)

Sets `M` to term $i$ of `A`, respectively to its monomial with
coefficient one (zero if one is zero in the coefficient ring). These
throw if $i$ is out of range.
:::

::: function
void gr_mpoly_sort_terms(gr_mpoly_t A, gr_mpoly_ctx_t ctx)
int gr_mpoly_combine_like_terms(gr_mpoly_t A, gr_mpoly_ctx_t ctx)

Sort the terms of `A` by the monomial ordering, and add the
coefficients of terms with equal monomials, removing provably zero
terms; the second assumes sorted terms.
:::

::: function
truth_t gr_mpoly_is_canonical(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
void gr_mpoly_assert_canonical(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)

Check that `A` is in canonical form: terms strictly sorted, exponents
fitting in the bit size, and no provably zero coefficients.
`gr_mpoly_assert_canonical` aborts with an error message otherwise.
:::

## Arithmetic {#arithmetic}

`gr_mpoly_add`, `gr_mpoly_sub`, `gr_mpoly_mul`, `gr_mpoly_sqr`,
`gr_mpoly_divides` and `gr_mpoly_divrem` call the kernel methods of the
coefficient ring (see [](#kernels)), so that over `nmod`, `fmpz_mod`,
`fmpz` and the packed `fq_nmod` ring they can use the algorithms of the
typed modules. The descriptions below are of the generic versions,
`gr_mpoly_add_generic` and so on, which are the defaults.

::: function
int gr_mpoly_neg(gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_add(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
int gr_mpoly_sub(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
int gr_mpoly_add_generic(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
int gr_mpoly_sub_generic(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)

Set `A` to $-B$, $B + C$ or $B - C$, by merging the sorted term lists.
:::

::: function
int gr_mpoly_mul_scalar(gr_mpoly_t A, const gr_mpoly_t B, gr_srcptr c, gr_mpoly_ctx_t ctx)
int gr_mpoly_mul_si(gr_mpoly_t A, const gr_mpoly_t B, slong c, gr_mpoly_ctx_t ctx)
int gr_mpoly_mul_ui(gr_mpoly_t A, const gr_mpoly_t B, ulong c, gr_mpoly_ctx_t ctx)
int gr_mpoly_mul_fmpz(gr_mpoly_t A, const gr_mpoly_t B, const fmpz_t c, gr_mpoly_ctx_t ctx)
int gr_mpoly_mul_fmpq(gr_mpoly_t A, const gr_mpoly_t B, const fmpq_t c, gr_mpoly_ctx_t ctx)

Set `A` to $B c$ for a scalar $c$ (removing terms that become zero).
:::

::: function
int gr_mpoly_make_monic(gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)

Sets `A` to `B` divided by its leading coefficient, returning `GR_DOMAIN`
if `B` is zero and the status of `gr_inv` if the leading coefficient is
not invertible or this cannot be decided.
:::

::: function
int gr_mpoly_mul(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
int gr_mpoly_mul_generic(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
int gr_mpoly_mul_heap(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
int gr_mpoly_mul_heap_threaded(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
int gr_mpoly_mul_monomial(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)

Set `A` to the product $BC$. The *heap* version uses Johnson's
algorithm, which merges the $|B|$ sorted rows $b_i C$ with a heap of
size $|B|$, with $O(|B| |C| \log |B|)$ monomial comparisons and memory
proportional to the output; the *heap_threaded* version divides the
output among threads. The *monomial* version requires $C$ to have one
term.

::: details
The generic multiplication squares when $B$ and $C$ are the same object
(see `gr_mpoly_sqr`), uses the monomial algorithm if one factor has a
single term, and otherwise the heap algorithm, threaded when $|B| |C| >
10000$, both have more than two terms and threads are available.
Products with more than the size limit of the context in terms return
`GR_UNABLE`.
:::
:::

::: function
int gr_mpoly_sqr(gr_mpoly_t poly1, const gr_mpoly_t poly2, gr_mpoly_ctx_t ctx)
int gr_mpoly_sqr_generic(gr_mpoly_t poly1, const gr_mpoly_t poly2, gr_mpoly_ctx_t ctx)
int gr_mpoly_sqr_monomial(gr_mpoly_t poly1, const gr_mpoly_t poly2, gr_mpoly_ctx_t ctx)
int gr_mpoly_sqr_commutative_heap(gr_mpoly_t poly1, const gr_mpoly_t poly2, gr_mpoly_ctx_t ctx)
int gr_mpoly_sqr_commutative_heap_threaded(gr_mpoly_t poly1, const gr_mpoly_t poly2, gr_mpoly_ctx_t ctx)

Set `poly1` to the square of `poly2`. The *commutative* versions
require a commutative (or approximately commutative) coefficient ring
and compute only the products $b_i b_j$ with $i \le j$, doubling the
off-diagonal ones; the generic multiplication uses them (threaded above
100 terms) and the monomial version for a single term.
`gr_mpoly_sqr_generic` calls `gr_mpoly_mul` with the operand repeated.
:::

## Powers {#powers}

::: function
int gr_mpoly_pow_ui(gr_mpoly_t A, const gr_mpoly_t B, ulong k, gr_mpoly_ctx_t ctx)
int gr_mpoly_pow_ui_generic(gr_mpoly_t A, const gr_mpoly_t B, ulong k, gr_mpoly_ctx_t ctx)
int gr_mpoly_pow_fmpz(gr_mpoly_t A, const gr_mpoly_t B, const fmpz_t k, gr_mpoly_ctx_t ctx)
int gr_mpoly_pow_rmul(gr_mpoly_t A, const gr_mpoly_t B, ulong k, gr_mpoly_ctx_t ctx)

Set `A` to $B^k$, with $B^0 = 1$. `gr_mpoly_pow_ui` calls the powering
method of the coefficient ring (see [](#kernels)), by default
`gr_mpoly_pow_ui_generic`, which powers a monomial directly and otherwise
uses `gr_mpoly_pow_rmul`: $B^2$ by squaring, then repeated multiplication
by $B$, which beats repeated squaring for sparse $B$. In a commutative
ring of known prime characteristic $p$ (`nmod` or `fmpz_mod` with a
prime modulus, or a finite field), for $k \ge p$ it writes
$k = \sum_i k_i p^i$ and uses $(\sum c x^e)^{p^i} = \sum c^{p^i}
x^{p^i e}$, so that only the powers $B^{k_i}$ with $k_i < p$ are computed
by multiplication; the coefficients are raised to the power $p^i$ with
`gr_fq_frobenius`, or not at all over $\mathbb{Z}/p\mathbb{Z}$.

For $k < 0$, `gr_mpoly_pow_fmpz` computes the power of a constant with
invertible coefficient, and otherwise returns `GR_DOMAIN` over integral
domains (only those constants are units) and `GR_UNABLE` over other
rings. For $k$ that does not
fit a `ulong` it handles monomials, and polynomials in prime
characteristic as above, and returns `GR_UNABLE` otherwise or if the
result would have more terms than the size limit of the context (or than
$10^{18}$).
:::

::: function
int gr_mpoly_sqrt(gr_mpoly_t Q, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)

Sets `Q` to a square root of `A` over an integral domain, returning
`GR_DOMAIN` if `A` is not a square and `GR_UNABLE` if this cannot be
decided (as when the ring is not known to be an integral domain, or a
square root of a coefficient cannot be computed). The leading
coefficient of `Q` is the square root of that of `A` chosen by `gr_sqrt`.

If 2 is not zero, the terms of `Q` are computed in the monomial order by
the heap algorithm of Monagan and Pearce (after the typed
`nmod_mpoly_sqrt_heap` of Daniel Schultz): each new term is the
coefficient of the leading monomial of $A - Q^2$ so far, divided by twice
the leading coefficient of `Q` (exactly, over an integral domain that is
not a field). A term of `Q` below the square root of the last term of
`A` proves that `A` is not a square, and when `Q` grows longer than `A`,
random evaluations (in an extension of a small finite field) may prove
it too. In characteristic 2, `A` is a square exactly when its exponents
are even and its coefficients squares, and the root is obtained by halving
the exponents and taking the square roots of the coefficients (the
Frobenius to the power $d - 1$ over $\mathbb{F}_{2^d}$).
:::

::: function
truth_t gr_mpoly_is_square(const gr_mpoly_t A, gr_mpoly_ctx_t ctx)

Returns whether `A` is a square, by `gr_mpoly_sqrt`: `T_UNKNOWN` when
that returns `GR_UNABLE`.
:::

::: function
int gr_mpoly_quadratic_root(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)

Sets `Q` to a solution of $Q^2 + A Q = B$ over a field, returning
`GR_DOMAIN` if there is none and `GR_UNABLE` if this cannot be decided.
If $A = 0$ this is `gr_mpoly_sqrt`. In odd characteristic it completes
the square, $Q = s - A/2$ with $s^2 = B + A^2/4$. In characteristic 2,
over a finite field $\mathbb{F}_{2^d}$ (after Daniel Schultz's
`fq_nmod_mpoly_quadratic_root`), it finds the terms of `Q` one at a time
with a heap holding $B$, $Q^2$ and $A Q$, solving $z^2 + z = c$ in
$\mathbb{F}_{2^d}$ with an element of trace 1 where the term of `Q` meets
the leading monomial of `A`; see
[](algorithms/multivariate/modp-factoring#quadratic).
:::

## GCD {#gcd}

::: function
int gr_mpoly_gcd(gr_mpoly_t G, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_gcd_cofactors(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_gcd_cofactors_generic(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)

Sets `G` to the greatest common divisor of `A` and `B`, made canonical
by `gr_mpoly_canonical_associate` (monic over a field, with positive
leading coefficient over $\mathbb{Z}$; zero if both are zero), and the
cofactors `Abar` $= A/G$ and `Bbar` $= B/G$, either of which may be `NULL`.
Outputs may alias inputs. Returns `GR_UNABLE` where the GCD cannot be
computed.

These call the GCD method of the coefficient ring (see [](#kernels)), by
default `gr_mpoly_gcd_cofactors_generic`, which requires an exact field or
unique factorization domain. The result is proven: every algorithm ends
with exact divisions and a degree or leading-monomial argument, and
returns `GR_UNABLE` rather than an unproven answer.

`gr_mpoly_gcd_cofactors_generic` is `_gr_mpoly_gcd_cofactors_reduce`
(zero and monomial inputs, monomial and variable contents, deflation,
variables of only one input, univariate inputs) with a generic core:

- over fields, Brown's dense interpolation (`_gr_mpoly_gcd_brown`, with
  Zippel's sparse images where the images are sparse); over finite fields
  also Hensel lifting (`_gr_mpoly_gcd_hensel`), Zippel's algorithm with two
  main variables (`_gr_mpoly_gcd_zippel2`), the separation of terms for a
  GCD with many more terms than a cofactor (`_gr_mpoly_gcd_separate`) and
  the computation in an extension of a small field
  (`_gr_mpoly_gcd_extension`), chosen by the
  rules of [](algorithms/multivariate/modp-gcd#choice);
- over $\mathbb{Z}$, the Berlekamp–Massey algorithm (`_gr_mpoly_gcd_bma`)
  for sparse inputs in five or more variables, else the multimodular
  algorithm (`_gr_mpoly_gcd_multimod`); over $\mathbb{Q}$ the same after
  clearing denominators;
- over other unique factorization domains, the GCD of the contents with
  respect to one variable (recursively) times the primitive part of the
  subresultant pseudo-GCD of the primitive parts (Ducos's algorithm, see
  `gr_mpoly_univar_pseudo_gcd`), the variable minimising its degree times
  the number of terms of the leading coefficients.

Over `nmod` and word-size `fmpz_mod` with prime moduli, `fmpz`, `fmpq`
and the packed `fq_nmod` ring, the methods call the typed modules
(`nmod_mpoly_gcd` and so on), which are themselves this generic GCD.
:::

::: function
int _gr_mpoly_gcd_brown(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx)

Brown's algorithm over a field, as a core for
`_gr_mpoly_gcd_cofactors_reduce` (whose description says what the inputs
satisfy): sets `G` and the cofactors (either may be `NULL`), or returns
`GR_UNABLE` if the field has too few elements for the evaluation points.
The GCDs of the images are computed by the dispatch with this core, or
directly by this algorithm when every variable of the images is in both
with minimum exponent zero; when only one variable is left, directly by
`_gr_poly_gcd`. Over finite fields of more than $2^{20}$ elements the
images of more than one variable are computed by a variant that stops as
soon as the GCD and both cofactors are stable, without a check, so the
result of that image is only likely. The result of this function is
still proved: by the check of the products (or divisions) with the
inputs, which replaces the degree criterion when such images were used,
and by one image computed exactly with the leading monomial of the
result, which shows that the common divisor found is the greatest one.
An image of a smaller leading monomial is computed again exactly, and
when the check fails after enough points, the points start over with
exact images. For large inputs in three or more variables, with threads
available (see `flint_set_num_threads`; at most a thread per eight
degrees of the main variable and per 1024 terms), the images are computed
in batches of one point per thread and then interpolated in order, and
the two products or divisions of a check run in parallel. Over finite fields,
when the first image GCD is sparse (in at least two variables), later
images are found from its support by Zippel's sparse interpolation
(univariate GCDs at powers of a random point and transposed Vandermonde
systems), falling back to the full image when that fails, if the
evaluations for an image (the points, at least the largest group of
terms of equal degree in the main variable, times the terms of the
inputs) cost less than the estimate of the dense recursion. The
univariate GCDs at the points of an image run together
(`gr_poly_gcd_batch`) while their remainder sequences have the same
lengths, as they do at random points: one inversion (Montgomery's trick)
serves the leading coefficients of all at each step, where each
Euclidean algorithm would invert its own (about 7% of the time of a GCD
over $\mathbb{Z}$ with 1024-bit coefficients, whose images had 5 to 8
points of degree 14).
:::

::: function
int _gr_mpoly_gcd_multimod(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)

The GCD over $\mathbb{Z}$ (with cofactors, either may be `NULL`) of
nonzero `A` and `B` with exponents of at most one word, by images modulo
word-size primes: with the contents removed and $\gamma$ the GCD of the
leading coefficients, the monic images computed by the generic GCD over
$\mathbb{Z}/p\mathbb{Z}$ are scaled to leading coefficient $\gamma$ and
combined by the Chinese remainder theorem over the primes whose images
have the smallest leading monomial, with the images of the cofactors.
Once the product of the primes exceeds $2 \gamma$ times the largest
coefficient of the inputs and the norms of the interpolated GCD $H$ and
cofactors $\bar A$, $\bar B$ show that $H \bar A = \gamma A$ and
$H \bar B = \gamma B$ hold over $\mathbb{Z}$ (twice the smaller of
$|H|_1 |\bar A|_\infty$ and $|H|_\infty |\bar A|_1$ below the product,
as in the former typed Brown algorithm over $\mathbb{Z}$), the primitive part of $H$ is
the GCD, with no division. After the first image, a GCD $1$ or one input
dividing the other is found at once, and when the image is sparse (and
the skeleton is cheap, as in `_gr_mpoly_gcd_brown`) the later ones come
from its support by Zippel's sparse interpolation over the new prime,
with the cofactors by exact division modulo $p$ (which also checks the
image), falling back to the full GCD. Once the coefficients of $H$ are
all at least 8 bits below the product $m$ of the primes, which an $H$
not yet determined gives with probability about $2^{-8}$ per
coefficient, the primitive part of $H$ is divided into both inputs over
$\mathbb{Z}$ instead, if these divisions (about the terms and words of
$H$ per term of the inputs) cost less than the primes the heights still
need: it is the GCD if it divides both (its leading monomial, that of an
image, bounds that of the GCD from above). After a failed try the next
waits for 8 more bits of $m$. A GCD thus needs the primes its
coefficients need, a small one a single image. Sets `G` canonical (with a positive leading
coefficient), or returns `GR_UNABLE`.

The degree estimates before the first image (which settle a GCD 1 or
one input dividing the other) work modulo the 20-bit prime 1048583 when
the degrees are below $2^{12}$, else modulo the first 62-bit prime. Where
the inputs have coefficients of more than one word, their residues come
by `_fmpz_vec_multi_mod_ui_batch`: the first two primes alone, then
batches doubling from 2 up to 256 primes and up to the number the
heights call for, then by a quarter of the primes so far. Each image is
merged into $H$ and
the cofactors with one inverse of the product of the earlier primes per
prime, the coefficients that the image leaves unchanged untouched.
Against one reduction and one `fmpz_CRT_ui` per coefficient and prime,
a 62-bit estimate prime and a division tried only once a prime leaves
$H$ unchanged: 0.79, 0.93 and 0.97 times the instructions on
$\gcd(GA, GB)$ in three variables with coefficients of 8192, 1024 and
256 bits; 0.78 to 0.94 on a GCD of 10-bit coefficients of inputs of 200
to 8000 bits, of which the division once $H$ is below the margin gives
0.87 to 0.98 (on GCDs of 10 to 1500 bits of inputs of 2000 bits); 0.83
to 0.88 on trivial GCDs.
:::

::: function
int _gr_mpoly_gcd_bma(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)

The sparse GCD over $\mathbb{Z}$ with Berlekamp–Massey of Hu and Monagan,
as the former typed Zippel2 over $\mathbb{Z}$ (the generic core over $\mathbb{Z}$ uses
it for inputs in at least five variables filling less than $1/n$ of their
degree boxes in $n$ variables),
for nonzero `A` and `B` in at least three variables with exponents of at
most one word. Two main variables $X, Y$ (of least degree, below
$2^{\mathrm{FLINT\_BITS}/2}$, else `GR_UNABLE`) are kept, the
others are replaced by a Kronecker substitution and evaluated at
successive powers of a primitive root modulo a smooth prime: the
bivariate image GCDs (by the GCD over `nmod`), scaled by the GCD $\gamma$
of the leading coefficients in $X, Y$, give for each coefficient a
sequence whose Berlekamp–Massey polynomial has as roots the powers whose
discrete logarithms (Pohlig–Hellman) are the Kronecker exponents. The
first of $\gamma G / \mathrm{lc}(G)$ and the corresponding multiples of the
cofactors to be recovered and confirmed at a random point gives the
support; the coefficients come from images modulo word-size primes on
that support (transposed Vandermonde systems) and the Chinese remainder
theorem. The contents in $X, Y$ are removed first. The result is checked
by division and by its leading monomial in $X, Y$ against the bound from
the images. When the Kronecker range of the degrees of `A` and `B` does
not fit in a word, only $\gamma G / \mathrm{lc}(G)$ is recovered, with
its degrees from trivariate images; when that does not fit either, the
Berlekamp–Massey phase works modulo a larger smooth prime (`fmpz_mod`).
Sets `G` canonical (with a positive leading coefficient) and
the cofactors (either may be `NULL`; no output may alias an input), or
returns `GR_UNABLE`.
:::

::: function
int _gr_mpoly_gcd_zippel2(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)

Zippel's algorithm with two main variables over a finite field with
enough points (used by the generic GCD in small fields, in their
extensions with Zech logarithms): bivariate image GCDs scaled by the GCD
of the leading coefficients in the main variables, dense interpolation in
the third variable and sparse interpolation (transposed Vandermonde
systems) in the others from the support of the previous level. The result
is proven by exact division and by its degrees in the main variables
against the exact images. Sets `G` (canonical) and the cofactors (either
may be `NULL`), or returns `GR_UNABLE`.
:::

::: function
int _gr_mpoly_gcd_extension(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, const fmpz_t q, int zippel2, gr_mpoly_ctx_t ctx)

The GCD and cofactors over a finite field of `q` elements through an
extension $GF(q^k)$ with enough points (see
[](algorithms/multivariate/modp-gcd#choice)), mapped back; with
`zippel2`, by `_gr_mpoly_gcd_zippel2` in the smallest such extension with
Zech logarithms (or in $F$ itself when it has enough points). Without
`zippel2`, returns `GR_UNABLE` if `q` is large enough not to need an
extension; with it, where the plain extension would have Zech logarithms
or no small one with them exists.
:::

::: function
int _gr_mpoly_ext_init(gr_mpoly_ext_struct * ext, gr_ctx_t F, slong k)
int _gr_mpoly_ext_map(gr_mpoly_t B, gr_mpoly_ctx_t Bctx, const gr_mpoly_t A, gr_mpoly_ctx_t Actx, const gr_mpoly_ext_struct * ext, int down)
void _gr_mpoly_ext_clear(gr_mpoly_ext_struct * ext, gr_ctx_t F)
int _gr_mpoly_ext_frobenius_combine(gr_mpoly_vec_t Af, gr_mpoly_ctx_t ctx, const gr_mpoly_vec_t AfE, gr_mpoly_ctx_t Ectx, const gr_mpoly_ext_struct * ext)

The extensions $E = GF(q^k)$ of a finite field $F$ used by the GCD and the
factorization: `_gr_mpoly_ext_init` makes $E$ and the embedding of $F$,
`_gr_mpoly_ext_map` maps a polynomial up to $E$, or with `down` back to $F$
(`GR_UNABLE` if a coefficient is not in $F$), and
`_gr_mpoly_ext_frobenius_combine` combines the irreducible factors over
$E$ of a polynomial over $F$ into those over $F$, as products over the
orbits of the Frobenius automorphism.
:::

::: function
int _gr_mpoly_zip_master_poly(gr_ptr p, gr_srcptr w, slong n, gr_ctx_t cctx)
int _gr_mpoly_zip_tvand_solve(gr_ptr x, gr_srcptr w, gr_srcptr b, gr_srcptr p, slong n, gr_ctx_t cctx)

The transposed Vandermonde systems of sparse interpolation:
`_gr_mpoly_zip_master_poly` sets `p` to $\prod_{i<n} (z - w_i)$ (length
$n + 1$), and `_gr_mpoly_zip_tvand_solve` solves
$\sum_j x_j w_j^{i+1} = b_i$, $i < n$, for distinct nonzero $w_j$ with that
polynomial (`GR_DOMAIN` if the system is singular).
:::

::: function
int _gr_mpoly_gcd_hensel(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, int only_zero, gr_mpoly_ctx_t ctx)
int _gr_mpoly_gcd_hensel_bounded(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, int only_zero, const slong * gbound, gr_mpoly_ctx_t ctx)

The GCD by Hensel lifting over a finite field, for `A` and `B` with the
same variables (at least two), exponents of at most one word and degrees
in proportion to their terms. The main
variable $X$ is the one of smallest $\min(\deg A, \deg B)$, which makes
the univariate partial fractions that every lifting step solves cheapest,
and the others are lifted in order of increasing degree; the contents in $X$ are removed
first (their GCD computed recursively). With a point $\alpha$ keeping the
degrees in $X$, the univariate GCD $g$ of the images, a multiple $H$ of
`A`, `B` or `A` + $\mu$ `B` whose image cofactor is prime to $g$, and
$\gamma$ the GCD of the leading coefficients in $X$, the factorization of
$\gamma H$ at $\alpha$ is lifted with the leading coefficients $\gamma$ and
$\mathrm{lc}_X(H)$ imposed (multivariate partial fractions by expansion in
$x_i - \alpha_i$), and `G` is the primitive part of the first factor,
checked by division. With `only_zero`, only the point zero is tried, which
keeps sparse inputs sparse in the expansions; otherwise zero, then random
points, where a degree of the image GCD below the least seen (or below
the bound) is lifted only once a second point agrees. With `gbound`
(upper bounds on the degrees of the GCD in each variable, or `NULL`), the
points giving a larger degree in $X$ are skipped. The first lifted
variable is lifted with dense univariate products at a nonzero point or
for dense images. Sets `G` (not canonical) and the cofactors, or returns
`GR_UNABLE`.
:::

::: function
int _gr_mpoly_gcd_separate(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int _gr_mpoly_gcd_separate_ratio(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, double ratio, gr_mpoly_ctx_t ctx)

The sparse GCD by separating terms of Huang and Monagan (ISSAC 2024), for
nonzero `A` and `B` with exponents of at most one word, over a finite
field of at least $2^{16}$ elements. The dispatch calls it when a cofactor
is much smaller than the GCD ([](algorithms/multivariate/modp-gcd#choice)),
through `_gr_mpoly_gcd_separate_ratio`, which returns `GR_UNABLE` unless
in a first univariate image a cofactor has `ratio` times fewer terms than
the GCD (with `ratio` 0, the same as `_gr_mpoly_gcd_separate`). With `A` and `B` divided by their monomial contents, distinct
random $\alpha_l$ and a random vector $s$, the substitution
$x_l \to (z - \alpha_l) y^{s_l}$ maps a term $c x^e$ to
$c \prod_l (z - \alpha_l)^{e_l} y^{s \cdot e}$: a term of `G` alone in its
degree in $y$ is recovered from its coefficient in $y$ (its roots give $e$,
checked against $s \cdot e$). The bivariate image is the GCD of the images
of `A` and `B` by Brown's method (univariate GCDs in $y$, interpolation in
$z$ with early termination, the primitive part in $y$), scaled to the
value one at a fixed point, so that the images for several $s$ are of the
same multiple of `G`: the terms found so far are subtracted, and the
next $s$ separates the missing ones. As in the paper, a cofactor is
interpolated instead of `G` when its univariate image has fewer terms.
When nothing is left, the candidate is checked by division and by degree
bounds from univariate images, which proves it is the GCD. Sets `G`
(canonical) and the cofactors (either may be `NULL`; no output may alias
an input), or returns `GR_UNABLE` (field too small, the bivariate degrees
too large, too many failures).
:::

::: function
int _gr_mpoly_gcd_cofactors_reduce(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx, gr_mpoly_gcd_core_func core, void * data)

The GCD dispatch shared by the generic version and the typed modules.
Sets `G` to the canonical GCD of `A` and `B` and the cofactors `Abar` and
`Bbar` (either may be `NULL`; outputs may alias inputs), by the cheap
reductions, which carry the cofactors through:

* a GCD with a single term (a term);
* cofactors that are monomials (detected from the coefficients and
  exponents, for exponents of any size);
* essential parts (the polynomials divided by their monomial contents)
  without a common variable (a term);
* essential parts in a single common variable (a univariate GCD by
  `_gr_poly_gcd`, deflated by the common stride);
* one essential part in a single variable and the other in more (the GCD
  of the univariate one and the coefficients of the other with respect
  to the remaining variables, for deflated degrees up to 100);
* a variable of only one essential part (the GCD of the other polynomial
  and the content in that variable, computed with the same core).

Exponents of more than one word are first deflated by the common stride
and each polynomial's shift, and repacked. Otherwise the inputs are
deflated to their essential parts and common strides and handed to
`core`, with `data`. Returns `GR_UNABLE` if the core fails (or if
exponents do not fit a word after deflation), and `GR_DOMAIN` is never
returned (a division that should be exact but is not gives
`GR_UNABLE`). The coefficient ring must be an exact field or a unique
factorization domain; the typed modules pass views of their contexts.

```c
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

typedef int (*gr_mpoly_gcd_core_func)(gr_mpoly_t G, gr_mpoly_t Abar,
    gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B,
    const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx, void * data);
```

A core receives nonzero `A` and `B` of at least two terms, with exponents
of at most `FLINT_BITS` bits, no monomial content, every variable of one
present in the other (in at least two variables) and common stride one,
together with their limits in `L`: the maximal exponent of each variable
(the minimal ones are zero) and the numbers of terms at the maximum (the
lengths of the leading coefficients) and at the minimum. Its outputs
alias neither input. It returns `GR_SUCCESS` with the canonical GCD and
the requested cofactors, or `GR_UNABLE`.
:::

::: function
int gr_mpoly_gcd_brown(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_gcd_zippel(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_gcd_zippel2(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_gcd_hensel(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_gcd_subresultant(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)

The GCD and cofactors as `gr_mpoly_gcd_cofactors_generic` gives them (the
same reductions, the same canonical result, either cofactor may be `NULL`),
with one algorithm alone in the core, for comparing algorithms and for
testing. Each returns `GR_UNABLE` where its algorithm fails or does not
apply, with no other algorithm tried; the default GCD is usually faster.

- `gr_mpoly_gcd_brown`: Brown's dense interpolation with dense images
  only; over $\mathbb{Z}$ the multimodular algorithm with such images,
  over $\mathbb{Q}$ the same after clearing denominators.
- `gr_mpoly_gcd_zippel`: Brown's interpolation with Zippel's sparse
  images wherever a skeleton is known (over $\mathbb{Z}$ and $\mathbb{Q}$
  likewise in the multimodular algorithm).
- `gr_mpoly_gcd_zippel2`: over finite fields, Zippel's algorithm with two
  main variables (`_gr_mpoly_gcd_zippel2`); over $\mathbb{Z}$ and
  $\mathbb{Q}$, the Berlekamp–Massey algorithm (`_gr_mpoly_gcd_bma`).
  With fewer than three variables present, as `gr_mpoly_gcd_brown`.
- `gr_mpoly_gcd_hensel`: over finite fields, Hensel lifting
  (`_gr_mpoly_gcd_hensel`); over $\mathbb{Z}$ and $\mathbb{Q}$, the
  multimodular algorithm with Hensel images.
- `gr_mpoly_gcd_subresultant`: the primitive part of the subresultant
  pseudo-remainder sequence (Ducos's algorithm), in any unique
  factorization domain or exact field.

Over a finite field too small for the algorithm, the computation moves to
an extension field, as in the default GCD. Brown's and Zippel's algorithms
work over exact fields, $\mathbb{Z}$ and $\mathbb{Q}$, Zippel2 and Hensel
lifting over finite fields, $\mathbb{Z}$ and $\mathbb{Q}$; elsewhere, and
over $\mathbb{Z}$ and $\mathbb{Q}$ with exponents of more than one word
(except in the Berlekamp–Massey algorithm), they return `GR_UNABLE`.
:::

::: function
int _gr_mpoly_gcd_cofactors_algo(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, unsigned int algo, gr_mpoly_ctx_t ctx)

For the algorithm-specific functions of the typed modules: with `algo` a
single one of `MPOLY_GCD_USE_BROWN`, `MPOLY_GCD_USE_ZIPPEL`,
`MPOLY_GCD_USE_ZIPPEL2`, `MPOLY_GCD_USE_HENSEL` and `MPOLY_GCD_USE_PRS`,
the function above for that algorithm; with `algo` zero or several of them,
`gr_mpoly_gcd_cofactors_generic`. The individual cores are
`_gr_mpoly_gcd_brown`, `_gr_mpoly_gcd_hensel`, `_gr_mpoly_gcd_zippel2`,
`_gr_mpoly_gcd_bma`, `_gr_mpoly_gcd_multimod` and
`_gr_mpoly_gcd_separate`.
:::

::: function
int _gr_mpoly_gcd_core_default(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_gcd_limits_struct * L, gr_mpoly_ctx_t ctx, void * data)

The core of `gr_mpoly_gcd_cofactors_generic`, for the cores of other
modules to fall back on.
:::

::: function
int _gr_mpoly_flat_gcd_modular(fmpz_mpoly_t G, const fmpz_mpoly_t A, const fmpz_mpoly_t B, const gr_mpoly_flat_field_struct * FF, int (*verify)(const fmpz_mpoly_t G, void * arg), void * arg)
int _gr_mpoly_gcd_flat(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx, gr_mpoly_flat_field_struct * FF)
int _gr_poly_gcd_flat(gr_poly_t G, const gr_poly_t A, const gr_poly_t B, gr_ctx_t K, gr_mpoly_flat_field_struct * FF)

Modular gcds over the field $L = K_0(a_1, \ldots, a_k)$ of a flat field
`FF` (see [](#factorization)), $K_0 = \mathbb{Q}$ or
$\mathbb{Q}(t)$, in the style of Monagan and van Hoeij and of
Encarnación. `_gr_mpoly_flat_gcd_modular` sets `G` to a polynomial over
$\mathbb{Z}$ in $x, a, t$ which is a unit multiple of the gcd over $L$ of
the nonzero flat polynomials `A` and `B` (which need not be reduced
modulo the moduli):

- modulo a prime $p$ of `FLINT_BITS - 2` bits and at a random point $t =
  \tau$, the algebra $R = \mathbb{F}_p[a] / (M(\tau))$ has dimension $D =
  [L : K_0]$ when the leading coefficients of the moduli do not vanish,
  and is a product of the fields $\mathbb{F}_p[\theta] / (f_i)$ when a
  random combination $\theta = a_k + c_{k-1} a_{k-1} + \cdots + c_1 a_1$
  has a squarefree minimal polynomial $\mu = \prod f_i$ of degree $D$
  (found with the matrix of the coordinates of the powers of $\theta$,
  by dense arithmetic in the triangular algebra; $\theta = a_1$ when $k =
  1$). The gcds of the images of `A` and `B` over these finite fields
  (`nmod_poly`, `fq_nmod_poly`, `nmod_mpoly` or `fq_nmod_mpoly`), made
  monic for lex, are combined by the Chinese remainder theorem modulo
  $\mu$ and brought back to the coordinates on the monomials $a^e$;
- an image is discarded if the leading coefficient (for lex in $x$) of
  `A` or `B` vanishes in some factor, if the lex-leading monomials of the
  gcds of the factors differ, or if its lex-leading monomial is larger
  than that of another image: where the leading coefficient does not
  vanish, the local ring of $L$ at the factor is regular, the monic gcd
  over $L$ reduces there and divides the image, so that an image of the
  least leading monomial is the image of the monic gcd, and an image of
  leading monomial 1 proves that the gcd is 1;
- the coordinates of the coefficients of the monic gcd, elements of
  $K_0$, are reconstructed: for $K_0 = \mathbb{Q}(t)$, by rational
  function reconstruction from the images at points $\tau$ (with the
  common denominator, made monic, found first; the numbers of points
  grow until the reconstruction predicts a further point, and the later
  primes use those of the first), then by the Chinese remainder theorem
  and rational reconstruction over $\mathbb{Q}$;
- a reconstruction which predicts the image of a further prime is passed
  to `verify`, which must check exactly that it divides `A` and `B` over
  $L$ (and may keep the quotients); the primes continue otherwise.

It returns `GR_UNABLE` when no verified gcd is found within a bound on
the number of primes (which grows with the sizes of the inputs and
moduli and the degree $D$) or after four failed checks, and for more
than one variable $t$; a context of `FF` with $k = 0$ uses
`fmpz_mpoly_gcd` directly. The moduli need not be irreducible: every
image is over all the factors of the reduced moduli, whose gcds must
have the same leading monomial, and the moduli reduced modulo $p$ must be
squarefree (so that the images of the factors of the field $L$ itself
are good when the leading coefficients do not vanish). The leading
monomial of an image is then at least that of the gcd over $L$, and a
candidate which divides `A` and `B` over $L$ is their gcd over $L$. Images over the factors of $R$
never invert a zero divisor, so reducible moduli modulo $p$ (at every
prime, for example for $\mathbb{Q}(\sqrt{2}, \sqrt{3})$) need no special
treatment.

`_gr_mpoly_gcd_flat` and `_gr_poly_gcd_flat` do this for the
polynomials `A` and `B` over a representation `ctx` (respectively `K`)
of $L$ whose flat field is `FF` (`FF->n` = 1 for `_gr_poly_gcd_flat`),
checking the candidates by division over $L$ (`gr_mpoly_divides`,
`gr_poly_divrem`), and set `G` to the canonical (monic) gcd and the
cofactors `Abar` and `Bbar` (either may be `NULL`; from the divisions of
the check). They return `GR_UNABLE` where the modular algorithm does,
and, with $K_0 = \mathbb{Q}$, for small inputs: when $D$ times the
length of the shorter input (univariate), respectively times the sum of
the lengths (multivariate), is at most `FLAT_GCD_POLY_CUTOFF` = 12,
respectively `FLAT_GCD_MPOLY_CUTOFF` = 80, the
Euclidean algorithm and Brown's algorithm over $L$ are faster. These
are the gcd methods of the `gr_poly_quotient` towers over $\mathbb{Q}$
and $\mathbb{Q}(t)$ which are fields (`_gr_poly_quotient_poly_gcd`,
`_gr_poly_quotient_mpoly_gcd`), of the number fields (`gr_ctx_init_nf`)
and of the tca fields (over the flat field of the tower of the
coefficients), which fall back on the generic algorithms where they
return `GR_UNABLE`.
:::

::: function
int _gr_fmpz_mpoly_q_poly_gcd(gr_ptr G, slong * lenG, gr_srcptr A, slong lenA, gr_srcptr B, slong lenB, gr_ctx_t K)
int _gr_fmpz_mpoly_q_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)

The methods `GR_METHOD_POLY_GCD` and `GR_METHOD_MPOLY_GCD` of the
rational function fields $\mathbb{Q}(t_1, \ldots, t_r)$
(`gr_ctx_init_fmpz_mpoly_q`): with the denominators cleared, the gcd
over $\mathbb{Z}[x, t]$ (`fmpz_mpoly_gcd`) is the gcd over
$\mathbb{Q}(t)$ up to a factor in $t$ alone (Gauss's lemma), made monic;
the cofactors are the exact quotients over $\mathbb{Z}$, scaled. This
replaces the Euclidean algorithm, respectively Brown's algorithm, over
the field, whose every operation normalizes a rational function by a
gcd (a univariate gcd of degree 10 over $\mathbb{Q}(t, u)$ took 0.4 s
instead of 0.1 ms).
:::

::: function
int _gr_poly_quotient_poly_gcd(gr_ptr G, slong * lenG, gr_srcptr A, slong lenA, gr_srcptr B, slong lenB, gr_ctx_t K)
int _gr_poly_quotient_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)

The methods `GR_METHOD_POLY_GCD` and `GR_METHOD_MPOLY_GCD` of the
`gr_poly_quotient` contexts: modular (`_gr_poly_gcd_flat`, respectively
`_gr_mpoly_gcd_flat` as the core of `_gr_mpoly_gcd_cofactors_reduce`)
over a tower of fields over $\mathbb{Q}$ or $\mathbb{Q}(t)$ known to be
a field, and otherwise (and where the modular algorithm returns
`GR_UNABLE`) the generic algorithms.
:::

::: function
int _gr_poly_quotient_poly_factor(gr_ptr c, gr_vec_t fac, fmpz_vec_t mult, const gr_poly_t F, int flags, gr_ctx_t K)
int _gr_poly_quotient_mpoly_factor(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx)

The methods `GR_METHOD_POLY_FACTOR` and `GR_METHOD_MPOLY_FACTOR` of the
`gr_poly_quotient` contexts: `gr_poly_factor_tower`, respectively
`gr_mpoly_factor_tower`, over towers over $\mathbb{Q}$ or
$\mathbb{Q}(t_1, \ldots, t_r)$, and the generic versions otherwise (finite
fields).
:::

::: function
slong _gr_mpoly_flat_field_degree(const gr_mpoly_flat_field_struct * FF)
int _gr_poly_gcd_flat_suits(slong D, slong lenA, slong lenB)
int _gr_mpoly_gcd_flat_suits(slong D, slong lenA, slong lenB)
int _gr_mpoly_flat_gcd_tower_suits(slong k, slong D, slong lenA, slong lenB)

The size tests of the modular gcds: the degree $D = [L : K_0]$ of the flat
field (saturating), and whether `_gr_poly_gcd_flat` and `_gr_mpoly_gcd_flat`
are used for inputs of the given lengths in a field of degree $D$
(`FLAT_GCD_POLY_CUTOFF`, `FLAT_GCD_MPOLY_CUTOFF`) and a tower of $k$
algebraic steps.
:::

::: function
int gr_mpoly_univar_pseudo_gcd(gr_mpoly_univar_t G, const gr_mpoly_univar_t A, const gr_mpoly_univar_t B, gr_mpoly_ctx_t ctx)

Sets `G` to a nonzero multiple of the GCD of the nonzero univariate
polynomials `A` and `B` over the fraction field of the coefficients, by
the subresultant algorithm of Ducos, which divides only exactly in the
coefficient ring.
:::

::: function
int gr_mpoly_univar_resultant(gr_mpoly_t r, const gr_mpoly_univar_t A, const gr_mpoly_univar_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_resultant(gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, slong var, gr_mpoly_ctx_t ctx)

Sets `r` to the resultant of the univariate polynomials `A` and `B` (with
coefficients in the ring of `ctx`), by the subresultant algorithm of
Ducos; respectively `R` to the resultant of `A` and `B` with respect to
the variable `var`, which does not occur in `R`. Over $\mathbb{Q}$,
`gr_mpoly_resultant` clears the denominators and works over
$\mathbb{Z}$. When the inputs are large enough it uses
`gr_mpoly_resultant_kronecker`, with a cutoff that depends on the ring;
otherwise, and over the rings where that does not apply, it uses
`gr_mpoly_univar_resultant`, which needs exact division in the
coefficient ring. Over other fields with a fraction domain
(`gr_ctx_fraction_domain`), it uses `_gr_mpoly_resultant_clear_den`
when both degrees in `var` are at least 2. The resultant of a zero
polynomial is zero.
:::

::: function
int _gr_mpoly_resultant_clear_den(gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, slong var, int check_cutoff, gr_mpoly_ctx_t ctx)

Over a coefficient field $K$ with a fraction domain $D$: the resultant
of $d_A A$ and $d_B B$ (the denominators of the coefficients cleared) over
$D$, by `gr_mpoly_resultant`, divided by $d_A^{\deg B} d_B^{\deg A}$.
Returns `GR_UNABLE` without a fraction domain, for degrees that do not fit
a `slong`, and, if `check_cutoff` is set, when a degree in `var` is below
2 (measured over $\mathbb{Q}(t)$ and $\operatorname{Frac}(\mathbb{Z}[x])$
in two variables: from degree 2, total degree 4 some 8 times faster
than the subresultants over the field).
:::

::: function
int gr_mpoly_resultant_kronecker(gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, slong var, gr_mpoly_ctx_t ctx)
int _gr_mpoly_resultant_kronecker(gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, slong var, int check_cutoff, gr_mpoly_ctx_t ctx)

Tries to set `R` to the resultant of `A` and `B` with respect to the
variable `var` by packing the other variables into one by Kronecker
substitution, after removing monomial factors and deflating, and
computing the resultant of the resulting dense bivariate polynomials.
Over a word-size prime field this is the algorithm of
`nmod_mpoly_resultant_kronecker`, and over $\mathbb{Z}$ the multimodular
algorithm of `fmpz_mpoly_resultant_kronecker`. Over the other finite
fields the packed variable is evaluated at distinct points where neither
leading coefficient vanishes, the univariate resultants are computed
there, and the result is interpolated, the evaluation and interpolation
going through product trees. Returns `GR_UNABLE`, leaving `R` unchanged,
if the ring is none of these (a field must be known to be one), if an
input is zero, has exponents of more than one word or degree 0 in `var`,
if the dense box of the resultant is too large, or if the field has too
few elements for the evaluation points. The underscore version also
returns `GR_UNABLE` when `check_cutoff` is set and the algorithm is not
expected to be faster than `gr_mpoly_univar_resultant`.
:::

::: function
int gr_mpoly_univar_discriminant(gr_mpoly_t d, const gr_mpoly_univar_t A, gr_mpoly_ctx_t ctx)
int gr_mpoly_discriminant(gr_mpoly_t D, const gr_mpoly_t A, slong var, gr_mpoly_ctx_t ctx)

Sets `d` to the discriminant of the univariate polynomial `A`,
respectively `D` to the discriminant of `A` with respect to the variable
`var`. With $n = \deg A$ and $m = \deg A'$ (less than $n - 1$ when the
characteristic divides $n$), this is
$(-1)^{n(n-1)/2} \operatorname{lc}(A)^{n-m-2} \operatorname{res}(A, A')$,
the power of the leading coefficient being an exact division when
$n - m - 2 < 0$; it is 0 if $A = 0$ or $A' = 0$, $1/a^2$ for a nonzero
constant $a$ (`GR_DOMAIN` if that is not in the ring) and 1 in degree 1.
`gr_mpoly_univar_discriminant` uses the subresultant algorithm and
`gr_mpoly_discriminant` the resultant of `gr_mpoly_resultant`.
:::

::: function
void _gr_mpoly_void_ring_init(mpoly_void_ring_t R, _gr_mpoly_void_ctx_t vctx, gr_mpoly_ctx_t ctx)

Sets up the ring of polynomials of `ctx` as an `mpoly_void_ring_t` for
the generic univariate algorithms of the `mpoly` module. Failures of the
void ring operations, which return no status, are or-ed into
`vctx->status`.
:::

## Factorization {#factorization}

The factorization functions work over fields (`GR_UNABLE` otherwise).
They write `A` as $c \prod_i f_i^{e_i}$ with $c$ the leading coefficient
of `A` (zero and no factors when `A` is zero) and the $f_i$ monic in the
ordering of the context. They follow the factorizations of Daniel
Schultz, formerly the typed code of `nmod_mpoly_factor`: the content of `A` with respect to each
variable splits it into factors primitive in every variable (the variables
of the monomial content coming first); a separable factorization by Yun's
algorithm in one variable after another (the one with the shortest
derivative first) gives the multiplicities below the characteristic $p$,
and the factors left with zero derivative in every variable are
$p^k$-th powers, whose $p^k$-th roots (of the exponents and, by the
Frobenius map, of the coefficients) are factored recursively; finally,
compression (see `mpoly_compression_set`) maps each factor to a ring in
fewer variables where possible, and a factor in one variable is factored
by the univariate factorization of the coefficient ring
(`GR_METHOD_POLY_FACTOR`).

::: function
int gr_mpoly_factor(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx)
int gr_mpoly_factor_generic(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx)

Sets `c`, `fac` and `exp` to the factorization of `A` into irreducible
factors, calling the kernel method `GR_METHOD_MPOLY_FACTOR`, whose default
is `gr_mpoly_factor_generic`. `flags` is 0, or `GR_FACTOR_PARTIAL` to
accept factors which could not be split further or not be proven
irreducible (see `gr_factor`); by default only proven factorizations are
returned. Over a field, `c` is the leading coefficient and the factors are
monic (canonical associates); over $\mathbb{Z}$ and other rings which are
not fields, `c` holds the content and sign and the factors are primitive
with canonical leading coefficient.
The generic version uses the reductions with the core
`_gr_mpoly_factor_irred_generic`, which handles finite fields: over other
fields it returns `GR_UNABLE` when a factor in two or more variables is
left. Over $\mathbb{Z}$ and $\mathbb{Q}$ the kernel methods call
`fmpz_mpoly_factor` (see [](#kernels)), and over polynomial rings the
factorization is that of the flat ring (see [](#nested)). The rational
function fields `fmpz_mpoly_q` and the towers of `gr_poly_quotient`
fields over them or over $\mathbb{Q}$ factor by `gr_mpoly_factor_tower`,
and the `tca` fields absolutely (`tca_mpoly_factor`). The factorizations of `nmod_mpoly`, `fmpz_mod_mpoly`,
`fq_nmod_mpoly` and (through `fq_nmod_mpoly`) `fq_zech_mpoly` are the
reductions (see `_gr_mpoly_factor_reduce`) with this core, and their
variants restricted to one method (`nmod_mpoly_factor_wang` and so on)
those of the functions below.
:::

::: function
int gr_mpoly_factor_wang(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx)
int gr_mpoly_factor_zippel(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx)
int gr_mpoly_factor_zassenhaus(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx)

The factorization as `gr_mpoly_factor` gives it (the same reductions and
the same normalization), with the factors left in three or more
variables found by one method alone, for comparing methods and for
testing: Wang's algorithm with dense Hensel lifting, with Zippel's sparse
lifting, or the multivariate Zassenhaus algorithm (see
`_gr_mpoly_factor_irred_multivar`). Over finite fields these use the
generic core restricted to that method (over extensions where the field
is too small), over $\mathbb{Z}$ and $\mathbb{Q}$ the typed cores of
`fmpz_mpoly_factor_wang` and the others; factors in two variables are
found by the bivariate algorithm in every case. They return `GR_UNABLE`
over other rings and where the method fails. `flags` is ignored.
:::

::: function
int _gr_mpoly_factor_algo(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, unsigned int algo, gr_mpoly_ctx_t ctx)

The functions above, for `algo` one of `MPOLY_FACTOR_USE_WANG`,
`MPOLY_FACTOR_USE_ZIP` and `MPOLY_FACTOR_USE_ZAS` (and the default
factorization for `MPOLY_FACTOR_USE_ALL`).
:::

::: function
int _gr_mpoly_factor_irred_generic(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx)
int _gr_mpoly_factor_irred_generic_algo(gr_mpoly_vec_t Af, gr_mpoly_t A, unsigned int algo, gr_mpoly_ctx_t ctx)
int _gr_mpoly_factor_irred_bivar(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx)

The irreducible factors of `A` in two variables (or, for
`_gr_mpoly_factor_irred_generic`, two or more variables), as for a
factorization core, over a finite field $F$. `_gr_mpoly_factor_irred_bivar` follows
the bivariate factorization of Daniel Schultz: $A$ is written in $F[y][x]$, $x$ being a
variable in which some exponent is not a multiple of the characteristic;
of the points $y = \alpha$ keeping the degree in $x$ and the
squarefreeness, the first two are tried and the one giving fewer factors
of the image kept; the factorization of the image is lifted to
$F[[y - \alpha]][x]$, linearly or (for many factors) by a Hensel tree
with quadratic steps; lattice reduction against the bounds on the
coefficients of $A g'/g$ for the true factors $g$ (van Hoeij) finds the
combinations of lifted factors that can be true factors, and Zassenhaus
recombination of these the true factors. It returns `GR_UNABLE` if no
point is found, that is when $F$ is too small;
`_gr_mpoly_factor_irred_generic` then factors $A$ over an extension
$GF(q^k)$ with at least 64 elements and 4 times the product of the
degree bounds (with Zech logarithms up to $2^{16}$ elements), and
multiplies the orbits of the factors under the Frobenius of
the extension over $F$, which are the irreducible factors over $F$. In
three or more variables it calls `_gr_mpoly_factor_irred_multivar_algo`
with Wang's and Zippel's methods, over $F$ and then over extensions as
above, and only if they fail with the Zassenhaus algorithm, likewise.
`_gr_mpoly_factor_irred_generic_algo` does the same with the methods of
the mask `algo` of `MPOLY_FACTOR_USE_*` bits.
:::

::: function
int _gr_mpoly_factor_irred_multivar(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx)
int _gr_mpoly_factor_irred_multivar_algo(gr_mpoly_vec_t Af, gr_mpoly_t A, unsigned int algo, gr_mpoly_ctx_t ctx)

The irreducible factors of `A` in three or more variables, as for a
factorization core, over a finite field $F$, following the factorization
of Daniel Schultz. In lexicographic order, with
the exponents of each variable divided by the largest power of the
characteristic dividing them all and a variable $x_0$ of stride one
first, $A$ is irreducible if it has degree one in some variable; if it
has degree two in some variable $x$, $A = a x^2 + b x + c$ factors (in odd
characteristic) if and only if $b^2 - 4 a c$ is a square $s^2$
(`gr_mpoly_sqrt`), as the primitive part of $2 a x + b + s$ and the
quotient. Otherwise the leading coefficient of $A$ in $x_0$ is factored, and Wang's
algorithm finds the factors: points $\alpha_i$ for $x_1, \ldots, x_n$
that keep the degrees and a squarefree image in $x_0$; the bivariate
image along a curve $x_i = \alpha_i + \beta_i y + \ldots$, factored by
the bivariate algorithm; the leading coefficients of the factors from
the factors of the leading coefficient of $A$ (Wang's method); and the
factors of the image lifted one variable at a time, by Hensel lifting
with partial fractions (quartic in the factors, or quintic for 20 or
more) or, from the third variable on, by Zippel's sparse lifting: the
factors at the points $x_k = \beta_k^t$ ($t = 1, 2, \ldots$) of the
variables already lifted beyond $x_1$, lifted in three variables densely
(at points of $x_1$, then interpolated), give the coefficients of the
monomials of the previous factors by transposed Vandermonde solves. As
in Schultz's code, dense polynomials (more than 0.005 of the
monomials up to the total degree) try Wang's lifting first, the others
Zippel's (which needs a field of at least 7 elements, larger than the
sum of the degrees); each first over $F$, then over extensions
$GF(q^k)$ whose degree grows with the logarithm of the number of terms,
the factors over $F$ being the products of the Frobenius orbits. If both
fail, the multivariate Zassenhaus algorithm follows, over $F$ and the
extensions of Wang's: the factors of the bivariate image in $x_0, x_1$ at
a random point are lifted one variable at a time with the leading
coefficient in $x_0$ of the target imposed on each (the target
multiplied by its power), no factorization of the leading coefficient
being needed, and where a lift fails, the subsets of the factors are
tried, the smallest first. It returns `GR_UNABLE` if all fail.

`_gr_mpoly_factor_irred_multivar_algo` tries only the methods of the mask
`algo` (`MPOLY_FACTOR_USE_WANG` for Wang's dense lifting,
`MPOLY_FACTOR_USE_ZIP` for Zippel's sparse lifting, `MPOLY_FACTOR_USE_ZAS`
for Zassenhaus's algorithm, `MPOLY_FACTOR_USE_ALL` for all, as
`_gr_mpoly_factor_irred_multivar`), and the quadratic case only with all
of them.
:::

::: function
int _gr_mpoly_factor_irred_alg(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx, const gr_mpoly_alg_ext_struct * ext)
int _gr_mpoly_factor_core_alg(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx, void * data)
int _gr_poly_factor_alg(gr_ptr c, gr_vec_t fac, fmpz_vec_t mult, const gr_poly_t F, const gr_mpoly_alg_ext_struct * ext, gr_ctx_t K)

Factorization over a simple algebraic extension $K = F[t]/(m)$ of a field
$F$ of characteristic zero over which polynomials in several variables
can be factored (`gr_mpoly_factor`), by Trager's norm method. The
extension is described by `ext`, of type `gr_mpoly_alg_ext_struct`: the
context `F` of the base field, the polynomial `m` over $F$ (irreducible
over $F$, not necessarily monic), and functions `get(res, x, K, data)`
and `set(res, p, K, data)` converting between an element of $K$ and a
polynomial over $F$ of degree less than that of $m$ (`set` reducing
modulo $m$), called with the field data `data`.

`_gr_mpoly_factor_irred_alg` sets `Af` to the irreducible factors over
$K$ of `A`, which must be squarefree and primitive in each variable (for
example the input of a factorization core), in any number of variables:
for a variable $x_v$ of least positive degree and a shift $s$, the norm
$N(x) = \operatorname{res}_t(m(t), A(x_1, \ldots, x_v - s t, \ldots,
x_n))$ over $F$ (`gr_mpoly_resultant`, after writing the coefficients as
polynomials in $t$), of total degree $[K : F]$ times that of $A$, is
computed for $s = 0, 1, -1, 2, -2, \ldots$ until it is squarefree (prime
to its derivative in $x_v$); its irreducible factors $N_i$ over $F$ then
give the irreducible factors $\gcd(A_s, N_i)(x_v + s t)$ of $A$ over $K$
(made canonical), and $A$ is irreducible if $N$ is. When the coefficients
of $A$ all lie in $F$, $A$ is first factored over $F$, and each factor
then over $K$ starting with $s = 1$ (for $s = 0$ the norm would be a
power). It returns `GR_UNABLE` if none of the first 24 shifts gives a
squarefree norm, or what the factorizations and GCDs over $F$ and $K$
return. `_gr_mpoly_factor_core_alg` is the same as a factorization core
(see `_gr_mpoly_factor_reduce`) with `data` pointing to the extension.
`_gr_poly_factor_alg` is the univariate factorization over $K$ with the
signature of `GR_METHOD_POLY_FACTOR`: the squarefree factorization
(`gr_poly_factor_squarefree`), then the factors of each squarefree factor
by `_gr_mpoly_factor_irred_alg` in one variable.

The number fields (`gr_ctx_init_nf`) factor in this way, as
$\mathbb{Q}[a]/(f)$ over $\mathbb{Q}$ (univariate polynomials through
their `GR_METHOD_POLY_FACTOR` method, multivariate polynomials through the
reductions with this core). The cost is dominated by the norm and its
factorization over $\mathbb{Q}$, a polynomial of total degree $[K :
\mathbb{Q}]$ times that of the input, which limits this to fields and
polynomials of moderate degree.
:::

::: function
int _gr_mpoly_factor_irred_qqbar(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx, int real_only)
int _gr_mpoly_factor_core_qqbar(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx, void * data)

The absolute factorization over the algebraic numbers (`qqbar`), which
the `qqbar` rings use as the core of `gr_mpoly_factor` (for the core,
`data` points to an `int` giving `real_only`). `A` is as for a core.
The coefficients of `A` generate a number field $K = \mathbb{Q}(\theta)$:
$\theta$ is built one coefficient $\alpha$ at a time, $\alpha$ being
expressed in the current field (`qqbar_express_in_field`, verified) or
else $\theta$ replaced by $\theta' = \theta + k \alpha$, with $\theta$
found in $\mathbb{Q}(\theta')$ as the root of the gcd of
$m_\theta(y)$ and $m_\alpha((\theta' - y) / k)$ when that gcd is linear.
`A` is factored over $K$ (`gr_ctx_init_nf`, Trager's method), and each
factor $P$ irreducible over $K$ is split absolutely. If the degrees of $P$
in the variables and its total degree have gcd 1 (they are multiples of
the number of absolute factors, which are conjugate), or $P$ has degree 1
in some variable, $P$ is absolutely irreducible. Otherwise, for a variable
$x_v$ of least degree and a random integer point $c$ of the other
variables at which the fiber $P(x_v, c)$ is squarefree of full degree, an
irreducible factor $q$ of the fiber over $K$ of least degree is taken; if
it is linear, $P$ is absolutely irreducible. Otherwise $L = K(\alpha)$
for a root $\alpha$ of $q$, with primitive element $\beta = \alpha + s
\theta$ whose minimal polynomial is the norm of $q(y - s \theta)$ (for
the first $s$ making it squarefree), and $\theta$ is found in $L$ as
above. The factor $F$ of $P$ over $L$ vanishing at $(\alpha, c)$ is
absolutely irreducible (the only absolute factor through that point, it
is fixed by the automorphisms fixing $L$), and the absolute factors of
$P$ are the images of $F$ under the embeddings $\beta \mapsto \beta_j$
of $L$ which restrict to the embedding of $K$ (the Galois group over $K$
acts transitively on the absolute factors and on the roots of $q$);
their coefficients are computed in `qqbar` (`qqbar_evaluate_fmpq_poly`).
With `real_only` the factors with coefficients that are not all real are
multiplied by their complex conjugates.

The cost is that of the factorization over $L$, of degree $[K :
\mathbb{Q}] \deg q$ (a norm of total degree $[L : \mathbb{Q}]$ times
that of $P$), and of the `qqbar` arithmetic on the coefficients of the
absolute factors, numbers of degree up to $[L : \mathbb{Q}]$; this
limits it to fields and factors of moderate degree. It returns
`GR_UNABLE` if no suitable point is found among 32 tries, or where the
factorizations over number fields do.
:::

::: function
int gr_mpoly_factor_tower(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx)
int gr_poly_factor_tower(gr_ptr c, gr_vec_t fac, fmpz_vec_t mult, const gr_poly_t F, int flags, gr_ctx_t K)

The factorization (with the conventions of `gr_mpoly_factor`, respectively
of `GR_METHOD_POLY_FACTOR`) over the rational function field
$K_0 = \mathbb{Q}(t_1, \ldots, t_r)$ (`gr_ctx_init_fmpz_mpoly_q`), which
uses them as its methods `GR_METHOD_MPOLY_FACTOR` and
`GR_METHOD_POLY_FACTOR`. The denominators of the coefficients are
cleared, giving a polynomial over $\mathbb{Z}$ in $x_1, \ldots, x_n, t_1,
\ldots, t_r$, which is factored by `fmpz_mpoly_factor`; the factors in
the $t_i$ alone are units, and the others, made monic over $K_0$, are the
irreducible factors over $K_0$ (by Gauss's lemma). `GR_UNABLE` is
returned for exponents of more than one word, or when
`fmpz_mpoly_factor` fails. The cost is that of the factorization over
$\mathbb{Z}$ in $n + r$ variables.

The same functions factor over a tower $K = K_k \supset \cdots \supset K_1
\supset K_0$ of fields $K_j = K_{j-1}[a_j]/(m_j)$ (`gr_poly_quotient`
contexts whose moduli are declared irreducible with `gr_ctx_set_is_field`,
so that `gr_ctx_is_field` gives `T_TRUE`) over $K_0 = \mathbb{Q}$ or
$K_0 = \mathbb{Q}(t_1, \ldots, t_r)$, and are the methods
`GR_METHOD_MPOLY_FACTOR` and `GR_METHOD_POLY_FACTOR` of the
`gr_poly_quotient` contexts (which fall back on the generic versions,
for example over finite fields, when the context is not such a tower).
After the reductions of `_gr_mpoly_factor_reduce` (and, in one variable,
the squarefree factorization), the irreducible factors are found by
Trager's method as in `_gr_mpoly_factor_irred_alg`, but with the
computations over $K_0$ done over $\mathbb{Z}$: an element of $K$ is a
polynomial in $a_k, \ldots, a_1$ over $K_0$, and a polynomial $A$ over
$K$ becomes, with its denominators cleared, a polynomial over
$\mathbb{Z}$ in $x, a, t$ (the flat polynomial). For a variable $x_v$ of
least positive degree and shifts $\theta = \sum_j s_j a_j$ (zero, then
$\pm a_k$ and $2 a_k$, then small combinations), the norm of $A(x_v - \theta)$ down to $K_0$ is the
iterated resultant with the flat moduli $M_k, \ldots, M_1$
(`fmpz_mpoly_resultant`); once it is squarefree in $x$ (prime to its
derivative in $x_v$ up to factors in $t$ alone), its irreducible factors
$N_i$ over $\mathbb{Z}$ involving $x$ give the irreducible factors
$\gcd(A(x_v - \theta), N_i)(x_v + \theta)$ of $A$ over $K$, the gcds
being the modular gcds `_gr_mpoly_gcd_flat` over $K$ (with $N_i$
reduced by `gr_mpoly_divrem` modulo $A(x_v - \theta)$ first; each factor
found is divided out, and the last one is the cofactor), or those of
`gr_mpoly_gcd` where they fail. `GR_UNABLE` is returned when
none of the first 16 shifts gives a squarefree norm. The norm has total
degree $[K : K_0]$ times that of $A$.
:::

::: function
int _gr_mpoly_flat_field_init(gr_mpoly_flat_field_struct * FF, gr_ctx_t K, slong n)
int _gr_mpoly_flat_field_init_dynamic(gr_mpoly_flat_field_struct * FF, gr_ctx_t K, slong n)
void _gr_mpoly_flat_field_clear(gr_mpoly_flat_field_struct * FF)
int _gr_mpoly_flat_field_unflat_elem(gr_ptr res, const fmpz_mpoly_struct * p, slong j, gr_mpoly_flat_field_struct * FF)
int _gr_mpoly_factor_irred_flat(gr_mpoly_vec_t Af, const gr_mpoly_t A, gr_mpoly_ctx_t ctx, gr_mpoly_flat_field_struct * FF)
int _gr_mpoly_factor_irred_tower(gr_mpoly_vec_t Af, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
int _gr_mpoly_factor_core_tower(gr_mpoly_vec_t Af, gr_mpoly_t A, gr_mpoly_ctx_t ctx, void * data)
slong _gr_mpoly_tower_depth(gr_ctx_t K)

The machinery of the above (internal). A *flat field* `FF`
(`gr_mpoly_flat_field_struct`) describes a field $K = K_0(a_1, \ldots,
a_k)$, $K_0 = \mathbb{Q}(t_1, \ldots, t_r)$, for polynomials in $n$
variables: the flat ring $\mathbb{Z}[x_1, \ldots, x_n, a_k, \ldots, a_1,
t_1, \ldots, t_r]$ (the context `FF->Z`, lex), the flat moduli `FF->M`
(the minimal polynomial of $a_j$ over $K_{j-1}$, a polynomial in $a_j,
\ldots, a_1, t$ with its denominators cleared), and the conversions
`FF->flat(P, A, ctx, FF)`, setting $P$ to $u A$ for some unit $u$ of $K$,
and `FF->unflat(A, ctx, P, FF)`, setting $A$ to the image of $P$ in
$K[x]$ (not made canonical). The coefficient ring of `ctx` is any
representation of $K$ in which the gcds are computed. `_gr_mpoly_flat_field_init`
sets up the flat field of a tower of `gr_poly_quotient` contexts over $K_0$
(`GR_UNABLE` if `K` is not one, or not known to be a field;
`_gr_mpoly_flat_field_init_dynamic` does not ask for the latter, for
the algorithms whose results are checked), and
`_gr_mpoly_flat_field_unflat_elem` converts a polynomial in $a_j, \ldots,
a_1, t$ to an element of $K_j$; the tca fields make their own flat
fields (with other conversions) over the towers of their elements.
`_gr_mpoly_factor_irred_flat` sets `Af` to the irreducible factors over
$K$, made canonical, of `A` (squarefree and primitive in each variable, in
any number of variables), by Trager's method as above (over $K_0$ itself,
$k = 0$, by `fmpz_mpoly_factor`); `_gr_mpoly_factor_irred_tower` and the
core `_gr_mpoly_factor_core_tower` do this for the tower of the
coefficient ring. `_gr_mpoly_tower_depth` returns the number $k$ of steps
of the tower `K` over $K_0$, or $-1$ if `K` is not such a tower.
:::

::: function
int gr_mpoly_factor_squarefree(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)

Sets `c`, `fac` and `exp` to a squarefree factorization of `A`: the
factors are squarefree and pairwise prime, though two of them may have
the same exponent.
:::

::: function
int _gr_mpoly_factor_content(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
int _gr_mpoly_factor_separable(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int sep, gr_mpoly_ctx_t ctx)

The first reductions of the factorization, over a field or over
$\mathbb{Z}$: `_gr_mpoly_factor_content` splits off the variables (with
their powers, first) and the contents with respect to each variable, so
that the factors are primitive in each variable; `_gr_mpoly_factor_separable`
also splits them into squarefree factors (`gr_mpoly_factor_squarefree` is
the case `sep` = 0), with `sep` nonzero further into factors whose
derivative in each variable is zero or prime to them, and nonzero in some
variable. The factors are monic, over $\mathbb{Z}$ primitive with positive
leading coefficients, and `c` is the leading coefficient of `A`, over
$\mathbb{Z}$ its content with the sign of the leading coefficient.
:::

::: function
int _gr_mpoly_factor_reduce(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, gr_mpoly_ctx_t ctx, gr_mpoly_factor_core_func core, void * data)

The factorization of `A` by the reductions above, with `core(Af, B, ctx,
data)` setting `Af` to the irreducible factors of each `B` left in two or
more variables, all of them used, which is monic, separable (in each
variable its derivative is zero or prime to it, and nonzero in some
variable), primitive in each variable, with exponents of at most one word;
`ctx` may be a context made by the reductions (in lexicographic order,
over the same coefficient ring), and the core may clobber `B`. The core
returns `GR_SUCCESS`, or `GR_UNABLE` to make the factorization fail.
:::

## Nested polynomial rings {#nested}

A polynomial ring built recursively from `gr_poly` and `gr_mpoly` rings,
such as $K[y][x]$ (`gr_ctx_init_gr_poly` over `gr_ctx_init_gr_poly`) or
$K[z, w][x, y]$ (`gr_ctx_init_gr_mpoly` over `gr_ctx_init_gr_mpoly`), is
isomorphic to the polynomial ring over its ground ring $K$ in all the
variables. The `gr_poly` and `gr_mpoly` rings, used as coefficient rings,
have GCD and factorization methods (`GR_METHOD_POLY_GCD`,
`GR_METHOD_POLY_FACTOR`, `GR_METHOD_MPOLY_GCD`, `GR_METHOD_MPOLY_FACTOR`)
which convert to this flat ring, with the outer variables first (the most
significant in lexicographic order, so that the order of the variables is
the one chosen by the user), compute there by the multivariate algorithms,
and convert back. The units of a polynomial ring being those of $K$, the
factorization is the same; the factors and the GCD are then made canonical
in the nested ring (`gr_canonical_associate`), the units going into the
constant. So `gr_factor` and `gr_gcd` work in $K[y][x]$, $K[y][x, z]$,
$K[x, y][z]$ and so on whenever they work over $K$ in several variables
($\mathbb{Z}$, $\mathbb{Q}$, finite fields, ... ; see
[](#factorization)); where the flat GCD does not apply, the univariate GCD
falls back on the generic algorithm.

::: function
slong _gr_ctx_nested_poly_nvars(gr_ctx_struct ** ground, gr_ctx_t R)

The number of variables of the nested polynomial ring `R` (0 if `R` is
neither a `gr_poly` nor a `gr_mpoly` ring); sets `ground` (if not
`NULL`) to its ground ring.
:::

::: function
int _gr_nested_get_flat(gr_mpoly_t B, gr_srcptr x, gr_ctx_t R, gr_mpoly_ctx_t fctx)
int _gr_nested_set_flat(gr_ptr x, gr_ctx_t R, const gr_mpoly_t B, gr_mpoly_ctx_t fctx)

Conversions between an element `x` of the nested polynomial ring `R` and
the polynomial `B` over its ground ring in the context `fctx`, which must
have the variables of `R` (outer first) in lexicographic order. They return
`GR_UNABLE` for exponents of more than one word.
:::

::: function
int gr_mpoly_factor_nested(gr_ptr c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx)
int gr_mpoly_gcd_cofactors_nested(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int _gr_poly_factor_nested(gr_ptr c, gr_vec_t fac, fmpz_vec_t exp, gr_srcptr pol, int flags, gr_ctx_t cctx)
int _gr_poly_gcd_nested(gr_ptr G, slong * lenG, gr_srcptr A, slong lenA, gr_srcptr B, slong lenB, gr_ctx_t cctx)

The methods above, with the signatures of `gr_mpoly_factor`,
`gr_mpoly_gcd_cofactors`, `GR_METHOD_POLY_FACTOR` and `_gr_poly_gcd`.
`_gr_poly_gcd_nested` falls back on `_gr_poly_gcd_generic` where the flat
GCD fails. Over a coefficient ring which is not a polynomial ring they call
the generic functions.
:::

::: function
int gr_mpoly_factor_method(gr_mpoly_t c, gr_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx)

The factorization method (`GR_METHOD_FACTOR`) of the ring of `gr_mpoly`
polynomials, so that `gr_factor` works there: `gr_mpoly_factor`, with
the constant `c` as a polynomial.
:::

## Division {#division}

::: function
int gr_mpoly_divides(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_divides_generic(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_divides_heap(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_divides_heap_threaded(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)

Checked exact division. If $B$ divides $A$, set $Q = A / B$ and return
`GR_SUCCESS`; if not, set $Q$ to zero and return `GR_DOMAIN`; if
divisibility cannot be decided, return `GR_UNABLE`. Division by zero
gives `GR_DOMAIN` (except in the zero ring).

::: details
The *heap* version is the heap division algorithm of Monagan and
Pearce, which stops as soon as a remainder term appears that the
leading monomial of $B$ does not divide. The *heap_threaded* version
splits the work among threads for large inputs over thread-safe rings
and otherwise calls the serial algorithm. The generic version handles a
single-term divisor directly, requires an integral domain for the
general case (`GR_UNABLE` otherwise, since this is also the method
behind `gr_div`), and uses the threaded version when $|A| > 500$, $|B| >
2$, the ring is thread-safe and threads are available.
:::
:::

::: function
int gr_mpoly_divexact(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_divexact_heap_threaded(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)

Set $Q = A / B$, assuming without checking that $B$ divides $A$, which
saves the divisibility checks. The default is threaded under the same
conditions as `gr_mpoly_divides`.
:::

::: function
int gr_mpoly_divrem(gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_divrem_generic(gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_divrem_heap(gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_divrem_heap_threaded(gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_div(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_div_heap_threaded(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)

Multivariate division with remainder: $A = QB + R$ where no monomial of
$R$ is divisible by the leading monomial of $B$. The *div* versions
return only $Q$. Over a field this always works; over other rings it
works whenever each division by the leading coefficient of $B$ that
occurs is exact, and returns `GR_DOMAIN` (with $Q$ and $R$ set to zero)
otherwise. The defaults use the threaded algorithm for $|A| > 500$,
$|B| > 2$ and a thread-safe ring when threads are available.
:::

::: function
int gr_mpoly_divrem_weak(gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_divrem_weak_heap_threaded(gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_div_weak(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_div_weak_heap_threaded(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)

Weak division with remainder over rings that are not fields: when a
coefficient division by the leading coefficient of $B$ is not exact,
the coefficients are divided with remainder (`gr_euclidean_divrem` in
the coefficient ring, the analogue of `fmpz_fdiv_qr` over $\Z$) and the
remainder is kept, instead of failing. The result satisfies $A = QB + R$, but monomials of $R$ may
still be divisible by the leading monomial of $B$.
:::

::: function
int gr_mpoly_divrem_ideal(gr_mpoly_vec_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_vec_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_divrem_ideal_heap_threaded(gr_mpoly_vec_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_vec_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_divrem_ideal_weak(gr_mpoly_vec_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_vec_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_divrem_ideal_weak_heap_threaded(gr_mpoly_vec_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_vec_t B, gr_mpoly_ctx_t ctx)

Division by a vector of divisors $B_1, \ldots, B_k$: $A = \sum_i Q_i B_i
+ R$, where no monomial of $R$ is divisible by any leading monomial
$\operatorname{lm}(B_i)$ (the multivariate division algorithm,
[@CLO2015, §2.3]); the result depends on the order of the divisors
unless they form a Gröbner basis. The *weak* versions accumulate inexact
coefficient remainders as for `gr_mpoly_divrem_weak`. The output vector
`Q` is resized to $k$ entries.
:::

::: function
int gr_mpoly_quasidivrem(gr_ptr scale, gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_quasidivrem_heap(gr_ptr scale, gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_quasidiv(gr_ptr scale, gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int gr_mpoly_quasidivrem_ideal(gr_ptr scale, gr_mpoly_vec_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_vec_t B, gr_mpoly_ctx_t ctx)

Pseudo-division: compute a scalar `scale` (an element of the coefficient
ring, a product of powers of leading coefficients of the divisors) with
$\mathit{scale} \cdot A = QB + R$, respectively $\mathit{scale} \cdot A
= \sum_i Q_i B_i + R$, and no monomial of $R$ divisible by a leading
monomial of the divisors. This divides over the fraction field of an
integral domain without leaving the ring.
:::

::: function
int gr_mpoly_inv(gr_mpoly_t res, const gr_mpoly_t poly, gr_mpoly_ctx_t ctx)

Sets `res` to the inverse of `poly` if it is a constant with an
invertible coefficient. Returns `GR_DOMAIN` if `poly` is zero (outside
the zero ring) or, over an integral domain, nonconstant; returns
`GR_UNABLE` if invertibility cannot be decided (over rings with
nilpotents a nonconstant polynomial can be a unit).
:::

::: function
int gr_mpoly_canonical_associate(gr_mpoly_t res, gr_mpoly_t u, const gr_mpoly_t poly, gr_mpoly_ctx_t ctx)

Sets `res` to the canonical associate of `poly`: `poly` multiplied by
the unit $c$ that makes its leading coefficient canonical in the
coefficient ring (`gr_canonical_associate`: monic over a field,
positive over $\Z$). If `u` is not `NULL` it is set to $c$, so that
$\mathit{res} = u \cdot \mathit{poly}$.
:::

## Gröbner bases {#groebner}

These functions compute Gröbner bases of ideals of $K[X_1, \ldots, X_n]$
where $K$ is a field or the fraction field of an integral domain $R$
with gcds, in two normalisations: *monic* over a field, and
*fraction-free* over $R$, where the polynomials are kept primitive in
$R[X_1, \ldots, X_n]$ with canonical leading coefficients (as by
`gr_canonical_associate`) and the ideal is that of the fraction field.
Both share one implementation of Buchberger's algorithm [@Buc1965],
following GROEBNERNEW2 of [@BW1993] with the criteria of Gebauer and
Möller [@GM1988] and the pair of smallest total degree of the lcm of the
leading monomials selected first; it is meant for small systems. See also
[@CLO2015]. The functions taking a vector of generators ignore its zero
entries.

::: function
int gr_mpoly_primitive_part(gr_mpoly_t res, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)

Sets `res` to `A` divided by the content of its coefficients
(`_gr_vec_content`) and by the unit making its leading coefficient
canonical; over a field this is the monic polynomial. The zero
polynomial is its own primitive part.
:::

::: function
int gr_mpoly_spoly(gr_mpoly_t res, const gr_mpoly_t f, const gr_mpoly_t g, gr_mpoly_ctx_t ctx)
int gr_mpoly_spoly_fraction_free(gr_mpoly_t res, const gr_mpoly_t f, const gr_mpoly_t g, gr_mpoly_ctx_t ctx)

Sets `res` to the S-polynomial of $f$ and $g$: with $L = \operatorname{lcm}(\operatorname{lm} f,
\operatorname{lm} g)$, $\frac{L}{\operatorname{lt} f} f -
\frac{L}{\operatorname{lt} g} g$ over a field, and for the
fraction-free version (used by the first over a ring that is not a field)
$\frac{cL}{\operatorname{lt} f} f - \frac{cL}{\operatorname{lt} g} g$
with $c = \operatorname{lcm}(\operatorname{lc} f, \operatorname{lc} g)$
(`gr_lcm`, or the product divided by `gr_gcd`). It is zero if $f$ or $g$
is zero.
:::

::: function
int gr_mpoly_reduction_monic_part(gr_mpoly_t res, const gr_mpoly_t f, const gr_mpoly_vec_t I, gr_mpoly_ctx_t ctx)
int gr_mpoly_reduction_primitive_part(gr_mpoly_t res, const gr_mpoly_t f, const gr_mpoly_vec_t I, gr_mpoly_ctx_t ctx)

Sets `res` to the remainder of $f$ on division by the polynomials `I`,
made monic (by `gr_mpoly_divrem_ideal`, over a field), respectively its
primitive part (by `gr_mpoly_quasidivrem_ideal`).
:::

::: function
int gr_mpoly_vec_set_monic_unique(gr_mpoly_vec_t G, const gr_mpoly_vec_t F, gr_mpoly_ctx_t ctx)
int gr_mpoly_vec_set_primitive_unique(gr_mpoly_vec_t G, const gr_mpoly_vec_t F, gr_mpoly_ctx_t ctx)

Sets `G` to the monic polynomials, respectively the primitive parts, of
the nonzero entries of `F`, without duplicates, in an unspecified order.
:::

::: function
int gr_mpoly_buchberger_naive(gr_mpoly_vec_t G, const gr_mpoly_vec_t F, gr_mpoly_ctx_t ctx)
int gr_mpoly_buchberger_naive_with_limits(gr_mpoly_vec_t G, const gr_mpoly_vec_t F, slong ideal_len_limit, slong poly_len_limit, slong poly_bits_limit, gr_mpoly_ctx_t ctx)
int gr_mpoly_buchberger_naive_fraction_free(gr_mpoly_vec_t G, const gr_mpoly_vec_t F, gr_mpoly_ctx_t ctx)
int gr_mpoly_buchberger_naive_fraction_free_with_limits(gr_mpoly_vec_t G, const gr_mpoly_vec_t F, slong ideal_len_limit, slong poly_len_limit, slong poly_bits_limit, gr_mpoly_ctx_t ctx)

Sets `G` to a Gröbner basis of the ideal generated by `F`: of monic
polynomials over a field (the first two return `GR_UNABLE` if the ring
is not known to be a field), respectively of primitive polynomials for
the ideal over the fraction field. The basis is in general not reduced;
see `gr_mpoly_vec_autoreduction_groebner`. Over $\Q$ both normalisations
work with the primitive integer polynomials over $\Z$, which is several
times faster than dividing over $\Q$.

The versions with limits return `GR_UNABLE` if the basis gets more than
`ideal_len_limit` elements, or a polynomial more than `poly_len_limit`
terms or coefficients of more than `poly_bits_limit` bits, as measured by
`gr_height_bits` (no bound applies where the ring defines no height; over
$\Q$ the bound applies to the integer polynomials). `G` then generates
the ideal but need not be a Gröbner basis. A single nonzero generator is
returned as the basis without checking the limits. `WORD_MAX` means no
limit. The algorithm also returns `GR_UNABLE` if a leading exponent does
not fit a `ulong`.
:::

::: function
truth_t gr_mpoly_vec_is_groebner(const gr_mpoly_vec_t G, const gr_mpoly_vec_t F, gr_mpoly_ctx_t ctx)

Returns whether `G` is a Gröbner basis (all S-polynomials reduce to zero)
and, if `F` is not `NULL`, whether every element of `F` reduces to zero
modulo `G`, so that `G` is a Gröbner basis of the ideal generated by `F`
if `G` is contained in it. Over a ring that is not a field, the
reductions are pseudo-divisions, so that this is over the fraction field.
:::

::: function
truth_t gr_mpoly_vec_is_autoreduced(const gr_mpoly_vec_t G, gr_mpoly_ctx_t ctx)
int gr_mpoly_vec_autoreduction(gr_mpoly_vec_t H, const gr_mpoly_vec_t F, gr_mpoly_ctx_t ctx)
int gr_mpoly_vec_autoreduction_groebner(gr_mpoly_vec_t H, const gr_mpoly_vec_t G, gr_mpoly_ctx_t ctx)

Tests whether the vector is autoreduced (inter-reduced): its elements
are normalised and no term of an element is divisible by the leading
monomial of another element; and sets `H` to the autoreduction of `F`,
reducing each element by the others until nothing changes. The
`groebner` version assumes that `G` is a Gröbner basis: it removes the
elements whose leading monomials are divisible by that of another and
reduces each remaining element once, which gives the reduced Gröbner
basis, unique up to the order of the entries. The elements are made monic
over a field and primitive otherwise.
:::

## Derivatives and integrals {#calculus}

::: function
int gr_mpoly_derivative(gr_mpoly_t A, const gr_mpoly_t B, slong var, gr_mpoly_ctx_t ctx)

Sets `A` to the partial derivative of `B` with respect to the variable
with index `var`.
:::

::: function
int gr_mpoly_integral(gr_mpoly_t A, const gr_mpoly_t B, slong var, gr_mpoly_ctx_t ctx)

Sets `A` to the integral of `B` with respect to the variable with index
`var`, with zero constant of integration; this divides coefficients by
the new exponents (`gr_div_ui`), which must be possible in the
coefficient ring.
:::

## Exponent transformations {#exponents}

::: function
void gr_mpoly_deflation(fmpz * shift, fmpz * stride, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)

For each variable $v$, let $S_v$ be the set of its exponents in `A`. Sets
`shift[v]` to $\min S_v$ and `stride[v]` to $\gcd \{ e - \min S_v : e \in
S_v \}$. If `A` is zero, all shifts and strides are zero.
:::

::: function
int gr_mpoly_deflate(gr_mpoly_t A, const gr_mpoly_t B, const fmpz * shift, const fmpz * stride, gr_mpoly_ctx_t ctx)
int gr_mpoly_inflate(gr_mpoly_t A, const gr_mpoly_t B, const fmpz * shift, const fmpz * stride, gr_mpoly_ctx_t ctx)

Sets `A` to `B` with each exponent $e_i$ of $x_i$ replaced by
$(e_i - s_i) / t_i$, respectively by $s_i + t_i e_i$, where $s_i$ and
$t_i$ are the entries of `shift` and `stride`, which must be
nonnegative. The division must be exact, and a zero stride gives the
exponent zero; inflation by a zero stride combines terms. Deflating by the
values of `gr_mpoly_deflation` and inflating gives back the polynomial.
:::

::: function
int gr_mpoly_monomial_content(gr_mpoly_t M, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)
int gr_mpoly_term_content(gr_mpoly_t M, const gr_mpoly_t A, gr_mpoly_ctx_t ctx)

Set `M` to zero if `A` is zero, and otherwise to the largest monomial
dividing every term of `A`, with coefficient one for
`gr_mpoly_monomial_content`, and with coefficient the content of the
coefficients of `A` (`_gr_vec_content`) for `gr_mpoly_term_content`.
The second is the canonical greatest common divisor of the terms, as
`gr_poly_gcd` returns the canonical associate. They differ only outside
fields (over a field the content is one), as `gr_poly_make_monic` and
`gr_poly_canonical_associate` do: over $\Z$ the coefficient of the
term content is the positive content, and in a ring without gcds (such
as $\Z/n\Z$ for composite $n$) only the monomial content is defined;
`gr_mpoly_term_content` then returns `GR_UNABLE`. The
typed modules follow the same conventions: `fmpz_mpoly_term_content` is
the term content, and the `term_content` functions over $\Z/n\Z$ and
finite fields are the monomial content.
:::

::: function
int gr_mpoly_content_vars(gr_mpoly_t g, const gr_mpoly_t A, const slong * vars, slong num_vars, gr_mpoly_ctx_t ctx)

Sets `g` to the greatest common divisor of the coefficients of `A`
viewed as a polynomial in the `num_vars` variables `vars[i]` with
coefficients in the other variables, as `gr_mpoly_gcd` normalizes it.
The result does not involve the variables in `vars`; with no variables
it is `A`. Returns `GR_DOMAIN` if a variable index is out of range. In
a lexicographic context with `vars` the first variables in order, the
coefficients are runs of consecutive terms and are not copied.
:::

## Evaluation {#evaluation}

::: function
int gr_mpoly_evaluate_one(gr_mpoly_t A, const gr_mpoly_t B, slong var, gr_srcptr val, gr_mpoly_ctx_t ctx)

Sets `A` to `B` evaluated at $x_{\mathit{var}} = \mathit{val}$, a
polynomial in the remaining variables. The coefficient ring must be
commutative. Powers of `val` are cached, and for rings with shallow
elements multiplied in with a single vector product. `A` and `B` may
alias.
:::

::: function
int gr_mpoly_evaluate(gr_ptr res, const gr_mpoly_t A, gr_srcptr vals, gr_mpoly_ctx_t ctx)

Sets `res` to the value of `A` at the point whose coordinates are the
`nvars` entries of the vector `vals`. The coefficient ring must be
commutative. With one variable, and no large gaps between the exponents,
this is Horner's rule. Otherwise the monomials are evaluated from a table
of powers of each value (for exponents below twice the length, unless the
degree in that variable is much larger) and from the powers
$v^{2^i}$, and combined with the coefficients by vector dot products; a
polynomial with at most four terms is evaluated with direct powers.
`res` may alias an entry of `vals`.
:::

## Composition {#composition}

::: function
int gr_mpoly_compose_gr_mpoly(gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_struct * const * C, gr_mpoly_ctx_t ctxB, gr_mpoly_ctx_t ctxAC)
int gr_mpoly_compose_gr_mpoly_horner(gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_struct * const * C, gr_mpoly_ctx_t ctxB, gr_mpoly_ctx_t ctxAC)
int gr_mpoly_compose_gr_mpoly_geobucket(gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_struct * const * C, gr_mpoly_ctx_t ctxB, gr_mpoly_ctx_t ctxAC)

Sets `A` to $B(C_0, \ldots, C_{n-1})$, where `B` belongs to `ctxB` and
`A` and the $n$ polynomials $C_i$ (one per variable of `ctxB`) to
`ctxAC`, which must have the same coefficient ring. `A` must not alias
`B`. If every $C_i$ is zero or a monomial times a scalar,
`gr_mpoly_compose_gr_mpoly` and the geobucket version map the exponents
of each term by a matrix and multiply its coefficient by the powers of the
scalars; otherwise the first uses the Horner version, which evaluates $B$
by a recursive Horner scheme (pulling out at each step the power of the
variable that saves the most work), and the geobucket version sums the
terms, products of powers of the $C_i$, in a geobucket. These return
`GR_UNABLE` for a power of a polynomial of several terms to an exponent
that does not fit an `slong`, as such a result would be too large.
:::

::: function
int gr_mpoly_compose_gr_mpoly_gen(gr_mpoly_t A, const gr_mpoly_t B, const slong * c, gr_mpoly_ctx_t ctxB, gr_mpoly_ctx_t ctxAC)

Sets `A` to `B` with the variable of index $i$ of `ctxB` replaced by the
variable of index `c[i]` of `ctxAC`, or by zero if `c[i]` is negative.
This is done term by term on the exponents, with a sort and a combination
of like terms unless the renaming is increasing and the orderings agree.
`A` may alias `B` if the contexts are the same.
:::

::: function
int _gr_mpoly_compose_mat(gr_mpoly_t A, const gr_mpoly_t B, const fmpz_mat_struct * M, gr_mpoly_ctx_t ctxB, gr_mpoly_ctx_t ctxAC)

Sets `A` to the image of `B` under the monomial map given by the matrix
`M`, as filled by `mpoly_compose_mat_gen` or
`mpoly_compose_mat_fill_column`: each unpacked monomial of `B` is
multiplied by `M`, terms whose image has a nonzero last entry are
dropped, and the result is sorted and combined. `A` must not alias `B`.
:::

::: function
int gr_mpoly_compose_gr_poly(gr_poly_t A, const gr_mpoly_t B, gr_poly_struct * const * C, gr_mpoly_ctx_t ctx)

Sets `A` to $B(C_0, \ldots, C_{n-1})$ for univariate polynomials $C_i$
over the coefficient ring, from the powers $C_i^{2^j}$ for the bits of
the degrees of $B$. Returns `GR_UNABLE` if a power would be too large to
allocate.
:::

## Univariate form {#univar}

::: type
gr_mpoly_univar_struct
gr_mpoly_univar_t

A sparse univariate polynomial in one of the variables, with `gr_mpoly`
coefficients in the other variables: arrays `coeffs` and `exps` (as
`fmpz`) of length `length`, with `alloc` entries allocated and
initialised, and exponents strictly decreasing. The layout is that of
`nmod_mpoly_univar_struct` and the univariate types of the other mpoly
modules, so those are cast or converted as their polynomials are.
:::

::: function
void gr_mpoly_univar_init(gr_mpoly_univar_t A, gr_mpoly_ctx_t ctx)
void gr_mpoly_univar_clear(gr_mpoly_univar_t A, gr_mpoly_ctx_t ctx)
void gr_mpoly_univar_fit_length(gr_mpoly_univar_t A, slong length, gr_mpoly_ctx_t ctx)
void gr_mpoly_univar_zero(gr_mpoly_univar_t A, gr_mpoly_ctx_t ctx)
void gr_mpoly_univar_swap(gr_mpoly_univar_t A, gr_mpoly_univar_t B, gr_mpoly_ctx_t ctx)
slong gr_mpoly_univar_length(const gr_mpoly_univar_t A, gr_mpoly_ctx_t ctx)
int gr_mpoly_univar_set(gr_mpoly_univar_t A, const gr_mpoly_univar_t B, gr_mpoly_ctx_t ctx)

Memory management and basic access; `gr_mpoly_univar_set` copies `B`.
:::

::: function
int gr_mpoly_univar_set_coeff_ui(gr_mpoly_univar_t A, ulong e, const gr_mpoly_t c, gr_mpoly_ctx_t ctx)

Sets the coefficient of $x^e$ to `c`, inserting or removing the term as
needed. `c` must not be a coefficient of `A`.
:::

::: function
int gr_mpoly_univar_degree_fits_si(const gr_mpoly_univar_t A, gr_mpoly_ctx_t ctx)
slong gr_mpoly_univar_get_term_exp_si(gr_mpoly_univar_t A, slong i, gr_mpoly_ctx_t ctx)
int gr_mpoly_univar_get_term_coeff(gr_mpoly_t c, const gr_mpoly_univar_t A, slong i, gr_mpoly_ctx_t ctx)
void gr_mpoly_univar_swap_term_coeff(gr_mpoly_t c, gr_mpoly_univar_t A, slong i, gr_mpoly_ctx_t ctx)

Whether the degree fits an `slong`, and the exponent and coefficient of
term `i`.
:::

::: function
truth_t gr_mpoly_univar_is_canonical(const gr_mpoly_univar_t A, gr_mpoly_ctx_t ctx)
int gr_mpoly_univar_write_pretty(gr_stream_t out, const gr_mpoly_univar_t A, const char * x, gr_mpoly_ctx_t ctx)
int gr_mpoly_univar_print_pretty(const gr_mpoly_univar_t A, const char * x, gr_mpoly_ctx_t ctx)

Checks the representation (exponents nonnegative and strictly
decreasing, coefficients canonical and nonzero), and writes `A` with the
main variable named `x`.
:::

::: function
int gr_mpoly_to_univar(gr_mpoly_univar_t A, const gr_mpoly_t B, slong var, gr_mpoly_ctx_t ctx)

Sets `A` to `B` as a polynomial in the variable of index `var`. The
coefficients have the exponent bits of `B` and do not depend on `var`.
:::

::: function
int _gr_mpoly_from_univar(gr_mpoly_t A, flint_bitcnt_t Abits, const gr_mpoly_univar_t B, slong var, gr_mpoly_ctx_t ctx)
int gr_mpoly_from_univar(gr_mpoly_t A, const gr_mpoly_univar_t B, slong var, gr_mpoly_ctx_t ctx)

Sets `A` to the polynomial represented by `B` in the variable of index
`var`, whose coefficients must not depend on `var`. The first version
packs the exponents into `Abits` bits, which must suffice; the second
chooses the bits.
:::

::: function
void _gr_mpoly_univar_swap_single_alloc(gr_mpoly_univar_t A, void * B, gr_mpoly_ctx_t ctx)
void _gr_mpoly_univar_shallow_from_single_alloc(gr_mpoly_univar_t res, const void * B, gr_mpoly_ctx_t ctx)
void _gr_mpoly_univar_shallow_clear(gr_mpoly_univar_t res, gr_mpoly_ctx_t ctx)

The layout conversions of [](#memory) for univariates whose coefficients
are `fmpz_mpoly_struct` or `fq_zech_mpoly_struct`: a swap of contents
converting every coefficient, and a read-only alias of the coefficients,
whose array is freed by `_gr_mpoly_univar_shallow_clear`.
:::

## Kernel methods {#kernels}

A coefficient ring can supply its own multivariate arithmetic through
the method table entries `GR_METHOD_MPOLY_ADD`, `GR_METHOD_MPOLY_SUB`,
`GR_METHOD_MPOLY_MUL`, `GR_METHOD_MPOLY_SQR`, `GR_METHOD_MPOLY_DIVIDES`,
`GR_METHOD_MPOLY_DIVREM`, `GR_METHOD_MPOLY_POW_UI`, `GR_METHOD_MPOLY_GCD` and
`GR_METHOD_MPOLY_FACTOR`. They are looked up
in the coefficient ring (`GR_MPOLY_BINARY_OP(cctx, MPOLY_MUL)` and so on)
but take `gr_mpoly` arguments and the `gr_mpoly` context, with the
signatures of `gr_mpoly_mul`, `gr_mpoly_sqr`, `gr_mpoly_divrem`,
`gr_mpoly_pow_ui`, `gr_mpoly_gcd_cofactors` and `gr_mpoly_factor`. They do no size checks. `gr_mpoly_add`,
`gr_mpoly_sub`, `gr_mpoly_mul`, `gr_mpoly_sqr`, `gr_mpoly_divides`,
`gr_mpoly_divrem`, `gr_mpoly_pow_ui`, `gr_mpoly_gcd_cofactors` and
`gr_mpoly_factor` call them; the defaults are
`gr_mpoly_add_generic` and so on, and `gr_mpoly_sqr_generic` calls the
multiplication method with a repeated operand. A kernel calls the generic
function, never the dispatching one, where it does not apply.

::: function
int _gr_nmod_mpoly_add(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
int _gr_nmod_mpoly_sub(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
int _gr_nmod_mpoly_mul(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
int _gr_nmod_mpoly_divides(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int _gr_nmod_mpoly_divrem(gr_mpoly_t Q, gr_mpoly_t R, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int _gr_fmpz_mod_mpoly_mul(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
int _gr_fmpz_mod_mpoly_divides(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int _gr_fmpz_mpoly_mul(gr_mpoly_t A, const gr_mpoly_t B, const gr_mpoly_t C, gr_mpoly_ctx_t ctx)
int _gr_fmpz_mpoly_divides(gr_mpoly_t Q, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int _gr_fmpz_mpoly_pow_ui(gr_mpoly_t A, const gr_mpoly_t B, ulong k, gr_mpoly_ctx_t ctx)
int _gr_nmod_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int _gr_fmpz_mod_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int _gr_fmpz_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int _gr_fmpq_mpoly_gcd(gr_mpoly_t G, gr_mpoly_t Abar, gr_mpoly_t Bbar, const gr_mpoly_t A, const gr_mpoly_t B, gr_mpoly_ctx_t ctx)
int _gr_fmpz_mpoly_factor(fmpz_t c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx)
int _gr_fmpq_mpoly_factor(fmpq_t c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, int flags, gr_mpoly_ctx_t ctx)
int _gr_fmpz_mpoly_factor_algo(fmpz_t c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, unsigned int algo, gr_mpoly_ctx_t ctx)
int _gr_fmpq_mpoly_factor_algo(fmpq_t c, gr_mpoly_vec_t fac, fmpz_vec_t exp, const gr_mpoly_t A, unsigned int algo, gr_mpoly_ctx_t ctx)

The kernel methods of the `nmod`, `fmpz_mod`, `fmpz` and `fmpq` rings,
which call the typed modules (`fmpq` only for the GCD and the
factorization, through `fmpz_mpoly_gcd` and `fmpz_mpoly_factor` on the
polynomials with denominators cleared, the factors then made monic and
`c` the leading coefficient; `fmpz_mod`
for the GCD only with a word-size modulus, which `fmpz_mod_mpoly`
computes over `nmod`, while for larger moduli `fmpz_mod_mpoly_gcd` calls
the generic GCD). They return what the generic function returns and fall
back on it where the typed code does not apply: a zero divisor, a leading
coefficient that is not invertible, or the zero ring. They also leave to
the generic code what it does faster: small squares (and over `fmpz_mod`
squares of fewer than 50 terms and products of fewer than 100 term
pairs; the typed multiplication and exact division over `fmpz_mod` only
add their dense algorithms to the generic heap algorithms, and its
division with remainder is the generic one), addition and
subtraction over `fmpz` and `fmpz_mod`, which have no kernel, exact
division over `fmpz` by divisors with coefficients of more than one word,
and divisions of dividends of fewer than 16 terms over `nmod`. For a modulus not
known to be prime, division uses the heap algorithm only, since the dense
algorithm of the typed modules also needs the leading coefficient in lex
order to be invertible. Division with remainder over `fmpz` has different
semantics in `fmpz_mpoly` and keeps the default. Powers over `fmpz` of
polynomials of three or more terms use the FPS algorithm of
`fmpz_mpoly_pow_fps`. The `_algo` factorizations take a mask of
`MPOLY_FACTOR_USE_*` bits: one of them for `fmpz_mpoly_factor_wang`,
`fmpz_mpoly_factor_zippel` or `fmpz_mpoly_factor_zassenhaus`, any other
for `fmpz_mpoly_factor`.
:::
