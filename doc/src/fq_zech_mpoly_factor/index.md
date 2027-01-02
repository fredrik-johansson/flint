---
title: fq_zech_mpoly_factor.h
header: fq_zech_mpoly_factor.h
description: Factorisation of multivariate polynomials over small finite fields in Zech logarithm representation, and the bivariate and lifting machinery used by the `medprime` factoring algorithms of `nmod_mpoly`.
category: Multivariate polynomials
order: 15
---

This module factors polynomials of `fq_zech_mpoly.h`. The public
factorisation functions convert to `fq_nmod_mpoly` and call the
corresponding `fq_nmod_mpoly_factor` function, so their semantics are
those of [](fq_nmod_mpoly_factor). The rest of the module is a port of
the `smprime` factoring algorithms (bivariate factorisation, Wang's
leading coefficients, Hensel lifting, sparse lifting and Zassenhaus
recombination) to Zech logarithm arithmetic, which
`nmod_mpoly_factor_irred_medprime_*` uses to factor a polynomial over
$\mathbb{F}_p$ in an extension $\mathbb{F}_{p^k}$ with $p^k \le 10^6$
(see [](algorithms/multivariate/modp-factoring) and
[](algorithms/multivariate/hensel-lifting)).

## Types {#types}

::: type
fq_zech_mpoly_factor_struct
fq_zech_mpoly_factor_t

A factorisation $c \prod_i f_i^{e_i}$, with the fields `constant` (an
`fq_zech_t`), `poly`, `exp` (`fmpz` exponents), `num` and `alloc`.
:::

## Memory management and basic manipulation {#basic}

::: function
void fq_zech_mpoly_factor_init(fq_zech_mpoly_factor_t f, const fq_zech_mpoly_ctx_t ctx)
void fq_zech_mpoly_factor_clear(fq_zech_mpoly_factor_t f, const fq_zech_mpoly_ctx_t ctx)
void fq_zech_mpoly_factor_realloc(fq_zech_mpoly_factor_t f, slong alloc, const fq_zech_mpoly_ctx_t ctx)
void fq_zech_mpoly_factor_fit_length(fq_zech_mpoly_factor_t f, slong len, const fq_zech_mpoly_ctx_t ctx)

Initialise `f` as the empty product with constant 1, free it, change its
allocation to `alloc` factors, or ensure space for `len` factors.
:::

::: function
void fq_zech_mpoly_factor_swap(fq_zech_mpoly_factor_t A, fq_zech_mpoly_factor_t B, const fq_zech_mpoly_ctx_t ctx)
void fq_zech_mpoly_factor_one(fq_zech_mpoly_factor_t a, const fq_zech_mpoly_ctx_t ctx)

Swap two factorisations, and set `a` to the empty product with constant
1.
:::

::: function
void fq_zech_mpoly_factor_print_pretty(const fq_zech_mpoly_factor_t f, const char ** vars, const fq_zech_mpoly_ctx_t ctx)

Prints the constant followed by one line `*(base)^exp` per factor.
:::

## Factorisation {#factorisation}

::: function
int fq_zech_mpoly_factor(fq_zech_mpoly_factor_t f, const fq_zech_mpoly_t A, const fq_zech_mpoly_ctx_t ctx)
int fq_zech_mpoly_factor_zassenhaus(fq_zech_mpoly_factor_t f, const fq_zech_mpoly_t A, const fq_zech_mpoly_ctx_t ctx)
int fq_zech_mpoly_factor_wang(fq_zech_mpoly_factor_t f, const fq_zech_mpoly_t A, const fq_zech_mpoly_ctx_t ctx)
int fq_zech_mpoly_factor_zippel(fq_zech_mpoly_factor_t f, const fq_zech_mpoly_t A, const fq_zech_mpoly_ctx_t ctx)
int fq_zech_mpoly_factor_algo(fq_zech_mpoly_factor_t f, const fq_zech_mpoly_t A, const fq_zech_mpoly_ctx_t ctx, unsigned int algo)

Set `f` to the factorisation of `A` into monic irreducible factors, with
the constant equal to the leading coefficient of `A`, by
`fq_nmod_mpoly_factor` after conversion (the variants by
`fq_nmod_mpoly_factor_zassenhaus` and the others, restricted to one
method or to the mask `algo`). Return 1 for success, 0 where the methods
fail.
:::
