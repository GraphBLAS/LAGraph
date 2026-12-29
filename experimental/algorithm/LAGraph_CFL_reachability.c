//------------------------------------------------------------------------------
// LAGraph_CFL_reachability: Context-Free Language Reachability Matrix-Based
// Algorithm
// ------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Ilhom Kombaev, Semyon Grigorev,
// St. Petersburg State University.

//------------------------------------------------------------------------------

// Code is based on the matrix-based CFPQ algorithm described in the
// following dissertation: * Rustam Azimov, "Context-Free Path Querying
// Using Linear Algebra", Saint Petersburg State University, 2022, URL:
// https://disser.spbu.ru/files/2022/disser_azimov.pdf

#define LG_FREE_WORK                                                                     \
    {                                                                                    \
        GrB_free (&semiring.bottom_scalar);                                               \
    }

#include "LG_internal.h"
#include "LAGraph_CFL_reachability_internal.h"
#include "LAGraph_CFL_common.h"
#include <LAGraphX.h>

// See the documentation in LAGraphX.h for details.
GrB_Info LAGraph_CFL_reachability(
    // Output
    GrB_Matrix *outputs, // Array of matrices containing results.
                         // The size of the array must be equal to nonterms_count.
                         //
                         // outputs[k]: (i, j) = true if and only if there is a path
                         // from node i to node j whose edge labels form a word
                         // derivable from the non-terminal 'k' of the specified CFG.
    // Input
    const GrB_Matrix *adj_matrices, // Array of adjacency matrices representing the graph.
                                    // The length of this array is equal to the count of
                                    // terminals (terms_count).
                                    //
                                    // adj_matrices[t]: (i, j) == 1 if and only if there
                                    // is an edge between nodes i and j with the label of
                                    // the terminal corresponding to index 't' (where t is
                                    // in the range [0, terms_count - 1]).
    GrB_Index terms_count,            // The total number of terminal symbols in the CFG.
    GrB_Index nonterms_count, // The total number of non-terminal symbols in the CFG.
    const LAGraph_rule_WCNF *rules, // The rules of the CFG.
    GrB_Index rules_count,            // The total number of rules in the CFG.
    char *msg                       // Message string for error reporting.
) {
#if LAGRAPH_SUITESPARSE
    LG_CLEAR_MSG;
    CFL_Semiring semiring;
    GRB_TRY (LAGraph_CFL_bool_semiring (&semiring, msg));
    LG_TRY (LAGraph_CFL_reachability_core (outputs, adj_matrices, terms_count, nonterms_count, rules,
                             rules_count, &semiring, msg));
    LG_FREE_WORK;
    return GrB_SUCCESS;
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}