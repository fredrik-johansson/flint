---
title: fq_nmod_mpoly_factor.h
header: fq_nmod_mpoly_factor.h
description: Factorisation of multivariate polynomials over finite fields $\mathbb{F}_q$ of word-size characteristic, with extension-field methods for small fields.
category: Multivariate polynomials
order: 13
---

This module factors polynomials of `fq_nmod_mpoly.h` over $\mathbb{F}_q$,
$q = p^d$. A factorisation is stored in an `fq_nmod_mpoly_factor_t`, a
constant in $\mathbb{F}_q$ times a product of powers of polynomials, with
the same interface as `nmod_mpoly_factor` (see [](nmod_mpoly_factor)).

The algorithms are those of `nmod_mpoly_factor`, adapted to
$\mathbb{F}_q$. In the squarefree decomposition, a polynomial all of
whose exponents are divisible by $p^k$ is a $p^k$-th power; its root is
obtained by dividing the exponents by $p^k$ and applying the inverse of
the Frobenius automorphism $c \mapsto c^{p^k}$ to the coefficients, which
is $c \mapsto c^{p^{j}}$ with $j \equiv -k \pmod d$. The irreducible
factorisation evaluates at points of $\mathbb{F}_q$ when there are enough
of them (`smprime`), and otherwise over extensions $\mathbb{F}_{q^n}$
presented through the embeddings of `fq_nmod_mpoly.h` (`lgprime`),
combining the factors found there into factors over $\mathbb{F}_q$. See
[](algorithms/multivariate/modp-factoring) and
[](algorithms/multivariate/hensel-lifting).

## Types and memory management {#types}

::: type
fq_nmod_mpoly_factor_struct
fq_nmod_mpoly_factor_t

A factorisation $c \prod_i f_i^{e_i}$, with the fields `constant` (an
`fq_nmod_t`), `poly` (the bases), `exp` (the `fmpz` exponents), `num` and
`alloc`.
:::

::: function
void fq_nmod_mpoly_factor_init(fq_nmod_mpoly_factor_t f, const fq_nmod_mpoly_ctx_t ctx)
void fq_nmod_mpoly_factor_clear(fq_nmod_mpoly_factor_t f, const fq_nmod_mpoly_ctx_t ctx)

Initialise `f` as the empty product with constant 1, and free it.
:::

::: function
void fq_nmod_mpoly_factor_realloc(fq_nmod_mpoly_factor_t f, slong alloc, const fq_nmod_mpoly_ctx_t ctx)
void fq_nmod_mpoly_factor_fit_length(fq_nmod_mpoly_factor_t f, slong len, const fq_nmod_mpoly_ctx_t ctx)

Change the allocation of `f` to `alloc` factors, or ensure space for `len`
factors.
:::

## Basic manipulation {#basic}

::: function
void fq_nmod_mpoly_factor_swap(fq_nmod_mpoly_factor_t A, fq_nmod_mpoly_factor_t B, const fq_nmod_mpoly_ctx_t ctx)
void fq_nmod_mpoly_factor_set(fq_nmod_mpoly_factor_t a, const fq_nmod_mpoly_factor_t b, const fq_nmod_mpoly_ctx_t ctx)
void fq_nmod_mpoly_factor_one(fq_nmod_mpoly_factor_t a, const fq_nmod_mpoly_ctx_t ctx)

Swap two factorisations, copy `b` into `a`, and set `a` to the empty
product with constant 1.
:::

::: function
slong fq_nmod_mpoly_factor_length(const fq_nmod_mpoly_factor_t f, const fq_nmod_mpoly_ctx_t ctx)
void fq_nmod_mpoly_factor_get_constant_fq_nmod(fq_nmod_t c, const fq_nmod_mpoly_factor_t f, const fq_nmod_mpoly_ctx_t ctx)

Return the number of factors, and set `c` to the constant.
:::

::: function
void fq_nmod_mpoly_factor_get_base(fq_nmod_mpoly_t p, const fq_nmod_mpoly_factor_t f, slong i, const fq_nmod_mpoly_ctx_t ctx)
void fq_nmod_mpoly_factor_swap_base(fq_nmod_mpoly_t p, const fq_nmod_mpoly_factor_t f, slong i, const fq_nmod_mpoly_ctx_t ctx)
slong fq_nmod_mpoly_factor_get_exp_si(fq_nmod_mpoly_factor_t f, slong i, const fq_nmod_mpoly_ctx_t ctx)

Set `p` to the base of index $i$ or swap it with `p` (despite the `const`
in the prototype, `fq_nmod_mpoly_factor_swap_base` modifies `f`), and
return the exponent of index $i$, which must fit an `slong`.
:::

::: function
void fq_nmod_mpoly_factor_append_ui(fq_nmod_mpoly_factor_t f, const fq_nmod_mpoly_t A, ulong e, const fq_nmod_mpoly_ctx_t ctx)
void fq_nmod_mpoly_factor_append_fmpz(fq_nmod_mpoly_factor_t f, const fq_nmod_mpoly_t A, const fmpz_t e, const fq_nmod_mpoly_ctx_t ctx)

Append the factor $A^e$ to `f`, copying `A`.
:::

::: function
int fq_nmod_mpoly_factor_expand(fq_nmod_mpoly_t A, const fq_nmod_mpoly_factor_t f, const fq_nmod_mpoly_ctx_t ctx)
int fq_nmod_mpoly_factor_matches(const fq_nmod_mpoly_t a, const fq_nmod_mpoly_factor_t f, const fq_nmod_mpoly_ctx_t ctx)

Set `A` to the product represented by `f` (returning 0 for negative or
too large exponents), and test whether `f` represents `a`.
:::

::: function
void fq_nmod_mpoly_factor_sort(fq_nmod_mpoly_factor_t f, const fq_nmod_mpoly_ctx_t ctx)
int fq_nmod_mpoly_factor_cmp(const fq_nmod_mpoly_factor_t A, const fq_nmod_mpoly_factor_t B, const fq_nmod_mpoly_ctx_t ctx)

Sort the factors by exponent and then by base, and compare two
factorisations (constant, number of factors, then factor by factor).
:::

::: function
void fq_nmod_mpoly_factor_print_pretty(const fq_nmod_mpoly_factor_t f, const char ** vars, const fq_nmod_mpoly_ctx_t ctx)

Prints the constant followed by one line `*(base)^exp` per factor.
:::

## Factorisation {#factorisation}

These functions set `f` to a factorisation of `A` whose constant is the
leading coefficient of `A` and whose bases are monic, and return 1 for
success (0 only when exponents do not fit one word per field after
removing the content, or an algorithm runs out of extension fields).

::: function
int fq_nmod_mpoly_factor_content(fq_nmod_mpoly_factor_t f, const fq_nmod_mpoly_t A, const fq_nmod_mpoly_ctx_t ctx)

Sets `f` to a factorisation into variables and polynomials primitive with
respect to every variable.
:::

::: function
int fq_nmod_mpoly_factor_squarefree(fq_nmod_mpoly_factor_t f, const fq_nmod_mpoly_t A, const fq_nmod_mpoly_ctx_t ctx)
int fq_nmod_mpoly_factor_separable(fq_nmod_mpoly_factor_t f, const fq_nmod_mpoly_t A, const fq_nmod_mpoly_ctx_t ctx, int sep)

Set `f` to a factorisation with squarefree, pairwise coprime bases. With
`sep` = 1, `fq_nmod_mpoly_factor_separable` also makes each base $g$
satisfy $\partial g/\partial x_i = 0$ or $\gcd(g, \partial g/\partial
x_i) = 1$ for every variable, as `nmod_mpoly_factor_separable`.
:::

::: function
int fq_nmod_mpoly_factor(fq_nmod_mpoly_factor_t f, const fq_nmod_mpoly_t A, const fq_nmod_mpoly_ctx_t ctx)

Sets `f` to the factorisation of `A` into monic irreducible factors over
$\mathbb{F}_q$.
:::

::: function
int fq_nmod_mpoly_factor_zassenhaus(fq_nmod_mpoly_factor_t f, const fq_nmod_mpoly_t A, const fq_nmod_mpoly_ctx_t ctx)
int fq_nmod_mpoly_factor_wang(fq_nmod_mpoly_factor_t f, const fq_nmod_mpoly_t A, const fq_nmod_mpoly_ctx_t ctx)
int fq_nmod_mpoly_factor_zippel(fq_nmod_mpoly_factor_t f, const fq_nmod_mpoly_t A, const fq_nmod_mpoly_ctx_t ctx)
int fq_nmod_mpoly_factor_algo(fq_nmod_mpoly_factor_t f, const fq_nmod_mpoly_t A, const fq_nmod_mpoly_ctx_t ctx, unsigned int algo)

The same as `fq_nmod_mpoly_factor`, kept for compatibility (see
`nmod_mpoly_factor_algo`); `algo` is ignored.
:::

## Internal functions {#internal}

These functions are used by the factoring algorithms. Their interfaces
may change without notice.

### Bivariate polynomials over $\mathbb{F}_q$

The `n_fq_bpoly` functions work on `n_bpoly_t` (see [](n_poly)) whose
coefficients are univariate polynomials with $d$ words per coefficient,
the `n_fq` format.

### Multivariate lifting

::: type
fq_nmod_mpolyv_struct
fq_nmod_mpolyv_t

Vectors of polynomials (`coeffs`, `alloc`, `length`), and precomputed
data for multivariate partial fractions.
:::

::: function
void fq_nmod_mpolyv_init(fq_nmod_mpolyv_t A, const fq_nmod_mpoly_ctx_t ctx)
void fq_nmod_mpolyv_clear(fq_nmod_mpolyv_t A, const fq_nmod_mpoly_ctx_t ctx)
void fq_nmod_mpolyv_swap(fq_nmod_mpolyv_t A, fq_nmod_mpolyv_t B, const fq_nmod_mpoly_ctx_t ctx)
void fq_nmod_mpolyv_fit_length(fq_nmod_mpolyv_t A, slong length, const fq_nmod_mpoly_ctx_t ctx)

Vectors of polynomials, and conversion between `B` and the coefficients
of its expansion in powers of `xalpha` $= x_j - \alpha$.
:::

::: function
int _fq_nmod_mpoly_vec_content_mpoly(fq_nmod_mpoly_t g, const fq_nmod_mpoly_struct * A, slong Alen, const fq_nmod_mpoly_ctx_t ctx)
void _fq_nmod_mpoly_vec_divexact_mpoly(fq_nmod_mpoly_struct * A, slong Alen, const fq_nmod_mpoly_t c, const fq_nmod_mpoly_ctx_t ctx)
void _fq_nmod_mpoly_vec_mul_mpoly(fq_nmod_mpoly_struct * A, slong Alen, const fq_nmod_mpoly_t c, const fq_nmod_mpoly_ctx_t ctx)

GCD of `Alen` polynomials (returning 1 for success), and exact division
or multiplication of all of them by `c`.
:::
