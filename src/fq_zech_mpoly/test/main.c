/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "t-add_sub.c"
#include "t-degrees_misc.c"
#include "t-gcd.c"
#include "t-get_coeff_vars_ui.c"
#include "t-mul_div.c"
#include "t-pow.c"
#include "t-scalar.c"
#include "t-terms.c"
#include "t-univar.c"

/* Array of test functions ************************************************/

test_struct tests[] =
{
    TEST_FUNCTION(fq_zech_mpoly_add_sub),
    TEST_FUNCTION(fq_zech_mpoly_degrees_misc),
    TEST_FUNCTION(fq_zech_mpoly_gcd),
    TEST_FUNCTION(fq_zech_mpoly_get_coeff_vars_ui),
    TEST_FUNCTION(fq_zech_mpoly_mul_div),
    TEST_FUNCTION(fq_zech_mpoly_pow),
    TEST_FUNCTION(fq_zech_mpoly_scalar),
    TEST_FUNCTION(fq_zech_mpoly_terms),
    TEST_FUNCTION(fq_zech_mpoly_univar)
};

/* main function *************************************************************/

TEST_MAIN(tests)
