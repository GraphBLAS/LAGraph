//------------------------------------------------------------------------------
// LAGraph_CFL_common: shared helpers for the CFL-r algorithm family
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause
//
// For additional details (including references to third party source code and
// other files) see the LICENSE file or contact permission@sei.cmu.edu. See
// Contributors.txt for a full list of contributors. Created, in part, with
// funding and support from the U.S. Government (see Acknowledgments.txt file).
// DM22-0790

// Contributed by Ekaterina Tenyaeva, Ilhom Kombaev,
// Semyon Grigorev, St. Petersburg State University.

//------------------------------------------------------------------------------

#include "LAGraphX.h"
#include "LG_internal.h"
#include "LAGraph_CFL_inner_try.h"
#include "LAGraph_CFL_msg.h"
#include "LAGraph_CFL_common.h"
#include <inttypes.h>

// See the documentation in LAGraph_CFL_common.h for details.
GrB_Info LAGraph_CFL_identity_matrix (GrB_Matrix *I, GrB_Index n)
{
    GrB_Vector v = NULL;
    #undef FREE_INNER
    #define FREE_INNER() { GrB_free (&v); }
    TRY_INNER_NOMSG (GrB_Vector_new (&v, GrB_BOOL, n));
    TRY_INNER_NOMSG (GrB_Vector_assign_BOOL (v, GrB_NULL, GrB_NULL, true, GrB_ALL, n, GrB_NULL));
    TRY_INNER_NOMSG (GrB_Matrix_diag (I, v, 0));
    GrB_free (&v);
    return GrB_SUCCESS;
}

// See the documentation in LAGraph_CFL_common.h for details.
GrB_Info LAGraph_CFL_nvals (GrB_Index *nvals, const GrB_Matrix A, void *context)
{
    (void)context;
    return GrB_Matrix_nvals (nvals, A);
}

// See the documentation in LAGraph_CFL_common.h for details.
GrB_Info LAGraph_CFL_bool_semiring (CFL_Semiring *semiring, char *msg)
{
#if LAGRAPH_SUITESPARSE
    semiring->type = GrB_BOOL;
    semiring->semiring = GrB_LOR_LAND_SEMIRING_BOOL;
    semiring->add = GxB_ANY_BOOL;
    semiring->init_path = GxB_PAIR_BOOL;
    semiring->bottom_scalar = NULL;
    semiring->get_nvals = LAGraph_CFL_nvals;
    GRB_TRY (GrB_Scalar_new (&semiring->bottom_scalar, GrB_BOOL));
    GRB_TRY (GrB_Scalar_setElement_BOOL (semiring->bottom_scalar, false));
    return GrB_SUCCESS;
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}

// See the documentation in LAGraph_CFL_common.h for details.
GrB_Info LAGraph_CFL_alloc_rule_arrays (GrB_Index **eps_rules,
    GrB_Index **term_rules, GrB_Index **bin_rules, GrB_Index rules_count,
    char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER() LAGraph_CFL_free_rule_arrays (eps_rules, term_rules, bin_rules)
    TRY_INNER (LAGraph_Calloc ((void **)eps_rules, rules_count, sizeof (GrB_Index), msg));
    TRY_INNER (LAGraph_Calloc ((void **)term_rules, rules_count, sizeof (GrB_Index), msg));
    TRY_INNER (LAGraph_Calloc ((void **)bin_rules, rules_count, sizeof (GrB_Index), msg));
    return GrB_SUCCESS;
}

// See the documentation in LAGraph_CFL_common.h for details.
void LAGraph_CFL_free_rule_arrays (GrB_Index **eps_rules,
    GrB_Index **term_rules, GrB_Index **bin_rules)
{
    LAGraph_Free ((void **)eps_rules, NULL);
    LAGraph_Free ((void **)term_rules, NULL);
    LAGraph_Free ((void **)bin_rules, NULL);
}

// See the documentation in LAGraph_CFL_common.h for details.
GrB_Info LAGraph_CFL_find_null_matrices (const GrB_Matrix *matrices,
    GrB_Index count, const char *label, char *msg, size_t *msg_len)
{
    bool found_null = false;
    for (GrB_Index i = 0; i < count; i++) {
        if (matrices[i] != NULL)
            continue;

        if (!found_null) {
            LAGraph_CFL_add_to_msg (msg, msg_len, __FILE__, __LINE__,
                "%s with these indexes are null: ", label);
            LAGraph_CFL_add_to_msg (msg, msg_len, __FILE__, __LINE__, "%" PRIu64, i);
        } else {
            LAGraph_CFL_add_to_msg (msg, msg_len, __FILE__, __LINE__, ", %" PRIu64, i);
        }

        found_null = true;
    }

    if (found_null) {
        return GrB_NULL_POINTER;
    }
    return GrB_SUCCESS;
}
