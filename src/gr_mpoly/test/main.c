/*
    Copyright (C) 2023 Albin Ahlbäck

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* Include functions *********************************************************/

/* (before gr.h, for gr_ctx_init_nf and gr_ctx_init_fmpz_mpoly_q) */
#include "fmpq_poly.h"
#include "fmpz_mpoly_q.h"

#include "t-add_sub.c"
#include "t-compose.c"
#include "t-content_vars.c"
#include "t-factor.c"
#include "t-factor_algorithms.c"
#include "t-factor_char0.c"
#include "t-factor_tower.c"
#include "t-gcd.c"
#include "t-gcd_algorithms.c"
#include "t-gcd_flat.c"
#include "t-gcd_paths.c"
#include "t-gen.c"
#include "t-get_coeff_vars_ui.c"
#include "t-get_set_coeff.c"
#include "t-get_set_is_gr_poly.c"
#include "t-groebner.c"
#include "t-get_term.c"
#include "t-integral.c"
#include "t-kernel_methods.c"
#include "t-pow.c"
#include "t-views.c"
#include "t-deflate.c"
#include "t-derivative.c"
#include "t-divexact.c"
#include "t-divides.c"
#include "t-divides_heap_threaded.c"
#include "t-divrem.c"
#include "t-divrem_heap_threaded.c"
#include "t-divrem_ideal.c"
#include "t-divrem_ideal_heap_threaded.c"
#include "t-evaluate.c"
#include "t-evaluate_one.c"
#include "t-quasidivrem.c"
#include "t-quasidivrem_ideal.c"
#include "t-vec.c"
#include "t-mul_heap.c"
#include "t-mul_heap_threaded.c"
#include "t-mul_monomial.c"
#include "t-nested.c"
#include "t-quadratic_root.c"
#include "t-sqr.c"
#include "t-sqr_commutative_heap.c"
#include "t-sqr_commutative_heap_threaded.c"
#include "t-resultant.c"
#include "t-ring.c"
#include "t-sqrt.c"
#include "t-symmetric.c"
#include "t-univar.c"

/* Array of test functions ***************************************************/

test_struct tests[] =
{
    TEST_FUNCTION(gr_mpoly_add_sub),
    TEST_FUNCTION(gr_mpoly_compose),
    TEST_FUNCTION(gr_mpoly_content_vars),
    TEST_FUNCTION(gr_mpoly_factor),
    TEST_FUNCTION(gr_mpoly_factor_algorithms),
    TEST_FUNCTION(gr_mpoly_factor_char0),
    TEST_FUNCTION(gr_mpoly_factor_tower),
    TEST_FUNCTION(gr_mpoly_gcd),
    TEST_FUNCTION(gr_mpoly_gcd_algorithms),
    TEST_FUNCTION(gr_mpoly_gcd_flat),
    TEST_FUNCTION(gr_mpoly_gcd_paths),
    TEST_FUNCTION(gr_mpoly_gen),
    TEST_FUNCTION(gr_mpoly_get_coeff_vars_ui),
    TEST_FUNCTION(gr_mpoly_get_set_coeff),
    TEST_FUNCTION(gr_mpoly_get_set_is_gr_poly),
    TEST_FUNCTION(gr_mpoly_groebner),
    TEST_FUNCTION(gr_mpoly_get_term),
    TEST_FUNCTION(gr_mpoly_integral),
    TEST_FUNCTION(gr_mpoly_kernel_methods),
    TEST_FUNCTION(gr_mpoly_pow),
    TEST_FUNCTION(gr_mpoly_views),
    TEST_FUNCTION(gr_mpoly_deflate),
    TEST_FUNCTION(gr_mpoly_derivative),
    TEST_FUNCTION(gr_mpoly_divexact),
    TEST_FUNCTION(gr_mpoly_divides),
    TEST_FUNCTION(gr_mpoly_divides_heap_threaded),
    TEST_FUNCTION(gr_mpoly_divrem),
    TEST_FUNCTION(gr_mpoly_divrem_heap_threaded),
    TEST_FUNCTION(gr_mpoly_divrem_ideal),
    TEST_FUNCTION(gr_mpoly_divrem_ideal_heap_threaded),
    TEST_FUNCTION(gr_mpoly_evaluate),
    TEST_FUNCTION(gr_mpoly_evaluate_one),
    TEST_FUNCTION(gr_mpoly_quasidivrem),
    TEST_FUNCTION(gr_mpoly_quasidivrem_ideal),
    TEST_FUNCTION(gr_mpoly_vec),
    TEST_FUNCTION(gr_mpoly_mul_heap),
    TEST_FUNCTION(gr_mpoly_mul_heap_threaded),
    TEST_FUNCTION(gr_mpoly_mul_monomial),
    TEST_FUNCTION(gr_mpoly_nested),
    TEST_FUNCTION(gr_mpoly_quadratic_root),
    TEST_FUNCTION(gr_mpoly_resultant),
    TEST_FUNCTION(gr_mpoly_ring),
    TEST_FUNCTION(gr_mpoly_sqr),
    TEST_FUNCTION(gr_mpoly_sqr_commutative_heap),
    TEST_FUNCTION(gr_mpoly_sqr_commutative_heap_threaded),
    TEST_FUNCTION(gr_mpoly_sqrt),
    TEST_FUNCTION(gr_mpoly_symmetric),
    TEST_FUNCTION(gr_mpoly_univar),
};

/* main function *************************************************************/

TEST_MAIN(tests)
