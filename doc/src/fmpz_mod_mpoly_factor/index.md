---
title: fmpz_mod_mpoly_factor.h
header: fmpz_mod_mpoly_factor.h
description: Factorisation of multivariate polynomials over $\mathbb{F}_p$ for a prime $p$ of any size, and the GCD and lifting machinery behind `fmpz_mod_mpoly`.
category: Multivariate polynomials
order: 10
---

This module factors polynomials of `fmpz_mod_mpoly.h` over a prime field
$\mathbb{F}_p$, where $p$ is given as an `fmpz`. Factorisations are stored
in an `fmpz_mod_mpoly_factor_t`, a constant times a product of powers of
polynomials, with the same interface as `nmod_mpoly_factor` (see
[](nmod_mpoly_factor)).

If $p$ fits in a word, the factorisation functions convert to `nmod_mpoly`
and use `nmod_mpoly_factor`. Otherwise they use the generic factorization
of `gr_mpoly` over $\mathbb{F}_p$ (see [](gr_mpoly#factorization)):
content removal, separable factorisation, bivariate factorisation by
Hensel lifting and recombination, and lifting by Wang's method or sparse
Hensel lifting [@Wan1978] [@MonTun2020] [@Zas1969]; as
$p > 2^{\bits}$, random evaluation points in $\mathbb{F}_p$ are good with
overwhelming probability. See
[](algorithms/multivariate/modp-factoring) for the methods and
[](algorithms/multivariate/hensel-lifting) for the lifting steps.

The header also declares the dense bivariate types and the GCD algorithms
used by `fmpz_mod_mpoly_gcd` ([](algorithms/multivariate/modp-gcd)),
documented in the internal section.

## Types and memory management {#types}

::: type
fmpz_mod_mpoly_factor_struct
fmpz_mod_mpoly_factor_t

A factorisation $c \prod_i f_i^{e_i}$, with the fields `constant` (an
`fmpz_t`), `poly` (the bases), `exp` (the `fmpz` exponents), `num` and
`alloc`.
:::

::: function
void fmpz_mod_mpoly_factor_init(fmpz_mod_mpoly_factor_t f, const fmpz_mod_mpoly_ctx_t ctx)

Initialises `f` as the empty product with constant 1.
:::

::: function
void fmpz_mod_mpoly_factor_clear(fmpz_mod_mpoly_factor_t f, const fmpz_mod_mpoly_ctx_t ctx)
void fmpz_mod_mpoly_factor_realloc(fmpz_mod_mpoly_factor_t f, slong alloc, const fmpz_mod_mpoly_ctx_t ctx)
void fmpz_mod_mpoly_factor_fit_length(fmpz_mod_mpoly_factor_t f, slong len, const fmpz_mod_mpoly_ctx_t ctx)

Free `f`, change its allocation to `alloc` factors, or ensure space for
`len` factors.
:::

## Basic manipulation {#basic}

::: function
void fmpz_mod_mpoly_factor_swap(fmpz_mod_mpoly_factor_t f, fmpz_mod_mpoly_factor_t g, const fmpz_mod_mpoly_ctx_t ctx)
void fmpz_mod_mpoly_factor_one(fmpz_mod_mpoly_factor_t f, const fmpz_mod_mpoly_ctx_t ctx)

Swap two factorisations, and set `f` to the empty product with constant
1.
:::

::: function
slong fmpz_mod_mpoly_factor_length(const fmpz_mod_mpoly_factor_t f, const fmpz_mod_mpoly_ctx_t ctx)
void fmpz_mod_mpoly_factor_get_constant_fmpz(fmpz_t c, const fmpz_mod_mpoly_factor_t f, const fmpz_mod_mpoly_ctx_t ctx)

Return the number of factors, and set `c` to the constant.
:::

::: function
void fmpz_mod_mpoly_factor_get_base(fmpz_mod_mpoly_t p, const fmpz_mod_mpoly_factor_t f, slong i, const fmpz_mod_mpoly_ctx_t ctx)
void fmpz_mod_mpoly_factor_swap_base(fmpz_mod_mpoly_t p, fmpz_mod_mpoly_factor_t f, slong i, const fmpz_mod_mpoly_ctx_t ctx)
slong fmpz_mod_mpoly_factor_get_exp_si(fmpz_mod_mpoly_factor_t f, slong i, const fmpz_mod_mpoly_ctx_t ctx)

Set `p` to the base of index $i$ or swap it with `p`, and return the
exponent of index $i$, which must fit an `slong`.
:::

::: function
void fmpz_mod_mpoly_factor_append_fmpz_swap(fmpz_mod_mpoly_factor_t f, fmpz_mod_mpoly_t A, const fmpz_t e, const fmpz_mod_mpoly_ctx_t ctx)

Appends the factor $A^e$ to `f`, swapping `A` into it (so `A` is
changed).
:::

::: function
int fmpz_mod_mpoly_factor_expand(fmpz_mod_mpoly_t A, const fmpz_mod_mpoly_factor_t f, const fmpz_mod_mpoly_ctx_t ctx)
int fmpz_mod_mpoly_factor_matches(const fmpz_mod_mpoly_t a, const fmpz_mod_mpoly_factor_t f, const fmpz_mod_mpoly_ctx_t ctx)

Set `A` to the product represented by `f` (returning 0 for negative or
too large exponents), and test whether `f` represents `a`.
:::

::: function
void fmpz_mod_mpoly_factor_sort(fmpz_mod_mpoly_factor_t f, const fmpz_mod_mpoly_ctx_t ctx)
int fmpz_mod_mpoly_factor_cmp(const fmpz_mod_mpoly_factor_t A, const fmpz_mod_mpoly_factor_t B, const fmpz_mod_mpoly_ctx_t ctx)

Sort the factors by exponent and then by base, and compare two
factorisations (constant, number of factors, then factor by factor).
:::

::: function
void fmpz_mod_mpoly_factor_print_pretty(const fmpz_mod_mpoly_factor_t f, const char ** vars, const fmpz_mod_mpoly_ctx_t ctx)

Prints the constant followed by one line `*(base)^exp` per factor.
:::

## Factorisation {#factorisation}

These functions assume that the modulus is prime, which is not checked.
They set `f` to a factorisation of `A` whose constant is the leading
coefficient of `A` and whose bases are monic, and return 1 for success
(0 only when exponents do not fit one word per field after removing the
content).

::: function
int fmpz_mod_mpoly_factor_content(fmpz_mod_mpoly_factor_t f, const fmpz_mod_mpoly_t A, const fmpz_mod_mpoly_ctx_t ctx)

Sets `f` to a factorisation into variables and polynomials primitive with
respect to every variable.
:::

::: function
int fmpz_mod_mpoly_factor_squarefree(fmpz_mod_mpoly_factor_t f, const fmpz_mod_mpoly_t A, const fmpz_mod_mpoly_ctx_t ctx)
int fmpz_mod_mpoly_factor_separable(fmpz_mod_mpoly_factor_t f, const fmpz_mod_mpoly_t A, const fmpz_mod_mpoly_ctx_t ctx, int sep)

Set `f` to a factorisation with squarefree, pairwise coprime bases. With
`sep` = 1, `fmpz_mod_mpoly_factor_separable` also makes each base $g$
satisfy $\partial g/\partial x_i = 0$ or $\gcd(g, \partial g/\partial
x_i) = 1$ for every variable, as `nmod_mpoly_factor_separable`.
:::

::: function
int fmpz_mod_mpoly_factor(fmpz_mod_mpoly_factor_t f, const fmpz_mod_mpoly_t A, const fmpz_mod_mpoly_ctx_t ctx)

Sets `f` to the factorisation of `A` into monic irreducible factors.
:::

::: function
int fmpz_mod_mpoly_factor_zassenhaus(fmpz_mod_mpoly_factor_t f, const fmpz_mod_mpoly_t A, const fmpz_mod_mpoly_ctx_t ctx)
int fmpz_mod_mpoly_factor_wang(fmpz_mod_mpoly_factor_t f, const fmpz_mod_mpoly_t A, const fmpz_mod_mpoly_ctx_t ctx)
int fmpz_mod_mpoly_factor_zippel(fmpz_mod_mpoly_factor_t f, const fmpz_mod_mpoly_t A, const fmpz_mod_mpoly_ctx_t ctx)
int fmpz_mod_mpoly_factor_algo(fmpz_mod_mpoly_factor_t f, const fmpz_mod_mpoly_t A, const fmpz_mod_mpoly_ctx_t ctx, unsigned int algo)

The same as `fmpz_mod_mpoly_factor`, kept for compatibility (see
`nmod_mpoly_factor_algo`); `algo` is ignored.
:::

## Internal functions {#internal}

These functions support the factorisation and the GCD algorithms of
`fmpz_mod_mpoly`. Their interfaces may change without notice.

### Dense and recursive types

::: type
fmpz_mod_bpoly_struct
fmpz_mod_bpoly_t
fmpz_mod_tpoly_struct
fmpz_mod_tpoly_t

A dense bivariate polynomial: an array (`coeffs`, `alloc`, `length`) of
`fmpz_mod_poly_struct`, the coefficient of index $i$ being the coefficient
of $x^i$ as a polynomial in $y$; and an array of bivariate polynomials
(used for lists of factors).
:::

::: type
fmpz_mod_mpolyu_struct
fmpz_mod_mpolyu_t
fmpz_mod_mpolyn_struct
fmpz_mod_mpolyn_t

Sparse univariate polynomials with `fmpz_mod_mpoly` coefficients, and
multivariate polynomials with `fmpz_mod_poly` coefficients in the last
variable, as the corresponding `nmod_mpoly` types.
:::

::: type
fmpz_mod_mpolyv_struct
fmpz_mod_mpolyv_t

Vectors of polynomials (`coeffs`, `alloc`, `length`), and precomputed
data for multivariate partial fractions.
:::

### Bivariate and sparse polynomials

::: function
void fmpz_mod_bpoly_init(fmpz_mod_bpoly_t A, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_clear(fmpz_mod_bpoly_t A, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_swap(fmpz_mod_bpoly_t A, fmpz_mod_bpoly_t B, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_fit_length(fmpz_mod_bpoly_t A, slong len, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_normalise(fmpz_mod_bpoly_t A, const fmpz_mod_ctx_t ctx)
int fmpz_mod_bpoly_is_canonical(const fmpz_mod_bpoly_t A, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_zero(fmpz_mod_bpoly_t A, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_one(fmpz_mod_bpoly_t A, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_set(fmpz_mod_bpoly_t A, const fmpz_mod_bpoly_t B, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_get_coeff(fmpz_t c, const fmpz_mod_bpoly_t A, slong e0, slong e1, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_set_coeff(fmpz_mod_bpoly_t A, slong xi, slong yi, const fmpz_t c, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_set_poly_gen0(fmpz_mod_bpoly_t A, const fmpz_mod_poly_t B, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_set_poly_gen1(fmpz_mod_bpoly_t A, const fmpz_mod_poly_t B, const fmpz_mod_ctx_t ctx)

Memory management, assignment, coefficient access, degrees in the main
(`gen0`) and the inner (`gen1`) variable, conversion from univariate
polynomials in either variable, and printing of dense bivariate
polynomials.
:::

::: function
void fmpz_mod_bpoly_add(fmpz_mod_bpoly_t A, const fmpz_mod_bpoly_t B, const fmpz_mod_bpoly_t C, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_sub(fmpz_mod_bpoly_t A, const fmpz_mod_bpoly_t B, const fmpz_mod_bpoly_t C, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_mul(fmpz_mod_bpoly_t A, const fmpz_mod_bpoly_t B, const fmpz_mod_bpoly_t C, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_mul_series(fmpz_mod_bpoly_t A, const fmpz_mod_bpoly_t B, const fmpz_mod_bpoly_t C, slong order, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_divrem_series(fmpz_mod_bpoly_t Q, fmpz_mod_bpoly_t R, const fmpz_mod_bpoly_t A, const fmpz_mod_bpoly_t B, slong order, const fmpz_mod_ctx_t ctx)
int fmpz_mod_bpoly_divides(fmpz_mod_bpoly_t Q, const fmpz_mod_bpoly_t A, const fmpz_mod_bpoly_t B, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_make_monic_series(fmpz_mod_bpoly_t A, const fmpz_mod_bpoly_t B, slong order, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_make_primitive(fmpz_mod_poly_t g, fmpz_mod_bpoly_t A, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_derivative_gen0(fmpz_mod_bpoly_t A, const fmpz_mod_bpoly_t B, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_taylor_shift_gen1(fmpz_mod_bpoly_t A, const fmpz_mod_bpoly_t B, const fmpz_t c, const fmpz_mod_ctx_t ctx)
void fmpz_mod_bpoly_reverse_vars(fmpz_mod_bpoly_t A, const fmpz_mod_bpoly_t B, const fmpz_mod_ctx_t ctx)

Arithmetic of bivariate polynomials: products, and products and division
with the inner variable truncated to `order` terms; exact division
(returning 1 if exact); making the polynomial monic as a series in the
inner variable, or removing its content `g` (a polynomial in the inner
variable); the derivative with respect to the main variable; the
substitutions $x \mapsto x + \alpha$ and $y \mapsto y + c$; and swapping
the variables.
:::

::: function
void fmpz_mod_tpoly_clear(fmpz_mod_tpoly_t A, const fmpz_mod_ctx_t ctx)
void fmpz_mod_tpoly_fit_length(fmpz_mod_tpoly_t A, slong len, const fmpz_mod_ctx_t ctx)

Memory management of arrays of bivariate polynomials.
:::

### Interpolation

::: function
int _fmpz_mod_zip_vand_solve(fmpz * coeffs, const fmpz * monomials, slong mlength, const fmpz * evals, slong elength, const fmpz * master, fmpz * scratch, const fmpz_mod_ctx_t ctx)

Sparse interpolation of polynomials with known support: the monomial
evaluations at powers of the evaluation points, the master polynomials
$\prod (z - m_i)$ of the monomial values (`product_roots`, returning the
maximum number of terms), the incremental evaluation of the next image,
and the solution of the transposed Vandermonde systems (returning 1 for
success and 0 or $-1$ if the images are inconsistent).
:::

### GCD algorithms

::: function
int _fmpz_mod_mpoly_gcd_algo(fmpz_mod_mpoly_t G, fmpz_mod_mpoly_t Abar, fmpz_mod_mpoly_t Bbar, const fmpz_mod_mpoly_t A, const fmpz_mod_mpoly_t B, const fmpz_mod_mpoly_ctx_t ctx, unsigned int algo)

Computes the GCD `G` and, if `Abar` and `Bbar` are not `NULL`, the
cofactors of the nonzero `A` and `B` with the algorithms in the bit mask
`algo` (`MPOLY_GCD_USE_BROWN`, `MPOLY_GCD_USE_HENSEL`,
`MPOLY_GCD_USE_ZIPPEL`, `MPOLY_GCD_USE_ZIPPEL2`, `MPOLY_GCD_USE_PRS` or
`MPOLY_GCD_USE_ALL`), by the generic GCD of `gr_mpoly` or the single
algorithm through `_gr_mpoly_gcd_cofactors_algo`. For a word-size modulus
it calls `_nmod_mpoly_gcd_algo`. Returns 1 for success.
:::

### Factoring algorithms

::: function
void _fmpz_mod_mpoly_factor_set_nmod_mpoly_factor(fmpz_mod_mpoly_factor_t f, const fmpz_mod_mpoly_ctx_t ctx, const nmod_mpoly_factor_t nf, const nmod_mpoly_ctx_t nctx)

Sets `f` to the factorisation `nf` computed in the `nmod_mpoly` context
`nctx` with the same modulus.
:::

::: function
void fmpz_mod_mpolyv_init(fmpz_mod_mpolyv_t A, const fmpz_mod_mpoly_ctx_t ctx)
void fmpz_mod_mpolyv_clear(fmpz_mod_mpolyv_t A, const fmpz_mod_mpoly_ctx_t ctx)
void fmpz_mod_mpolyv_swap(fmpz_mod_mpolyv_t A, fmpz_mod_mpolyv_t B, const fmpz_mod_mpoly_ctx_t ctx)
void fmpz_mod_mpolyv_fit_length(fmpz_mod_mpolyv_t A, slong length, const fmpz_mod_mpoly_ctx_t ctx)

Vectors of polynomials, and conversion between `B` and the coefficients
of its expansion in powers of `xalpha` $= x_j - \alpha$.
:::

::: function
int _fmpz_mod_mpoly_vec_content_mpoly(fmpz_mod_mpoly_t g, const fmpz_mod_mpoly_struct * A, slong Alen, const fmpz_mod_mpoly_ctx_t ctx)
void _fmpz_mod_mpoly_vec_divexact_mpoly(fmpz_mod_mpoly_struct * A, slong Alen, const fmpz_mod_mpoly_t c, const fmpz_mod_mpoly_ctx_t ctx)
void _fmpz_mod_mpoly_vec_mul_mpoly(fmpz_mod_mpoly_struct * A, slong Alen, const fmpz_mod_mpoly_t c, const fmpz_mod_mpoly_ctx_t ctx)

GCD of `Alen` polynomials (returning 1 for success), and exact division
or multiplication of all of them by `c`.
:::
