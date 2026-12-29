//------------------------------------------------------------------------------
// LAGraph_CFL_AllPaths_Kronecker_incr: Context-Free Language All Paths via
// Kronecker Product (incremental transitive closure)
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Arthur Kulik, Nizhny Novgorod State University;
// Ilhom Kombaev, Semyon Grigorev, St. Petersburg State
// University.

//------------------------------------------------------------------------------

// Code is based on the Kronecker-product CFPQ algorithm described in:
// Egor Orachev, Ilya Epelbaum, Rustam Azimov, Semyon Grigorev,
// "Context-Free Path Querying by Kronecker Product", Advances in Databases
// and Information Systems (ADBIS 2020), Lecture Notes in Computer Science,
// Springer, 2020, DOI: 10.1007/978-3-030-54832-2_6.

//------------------------------------------------------------------------------
// Algorithm overview
//
// Same Kronecker-product formulation as LAGraph_CFL_AllPaths_Kronecker (see
// that file for the combined-state space, the setup, and the ANY/PAIR
// semiring), but the search is organized as an incremental transitive
// closure instead of a multi-source BFS:
//
//   - Closure is the transitive closure of the combined transitions (the
//     terminal transitions plus every macro-transition discovered so far).
//   - Each outer iteration:
//     1. Frontier = DeltaM \ Closure, plus the compositions Closure * DeltaM
//        not yet in Closure (GrB_DESC_RSC / GrB_DESC_SC); Closure |= Frontier.
//        Then close Closure under the new transitions by repeatedly
//        computing NextFrontier = Frontier * Closure \ Closure until the
//        frontier is empty.
//     2. for every nonterminal nt, extract the rows of Closure belonging to
//        nt's start state (row_block) and compute delta = row_block *
//        final_sel[nt] masked against outputs[nt] (GrB_DESC_RSC): the new
//        (v -> v') pairs accepted by nt. Add delta to outputs[nt] and the
//        macro-transitions kron(nonterminal_matrices[nt], delta) to DeltaM.
//     3. stop when DeltaM is empty; otherwise merge DeltaM into adj_work and
//        repeat.
//
// Because Closure is transitively closed, the rows of nt's start state
// already contain every combined state reachable from it, so the accepted
// pairs are read off directly from Closure (all source vertices at once).
//
// Example: for the graph and the RSM, see the example in
// LAGraph_CFL_reachability_RSM.c; the query from source 0 reaches the
// combined states (q0, 0) -> (q1, 1) -> (q2, 2), so outputs[S] = {(0, 2)}
// (the word "ab").
//
//------------------------------------------------------------------------------

// Variant-specific workspace: Closure (the incremental transitive-closure
// reached set), in addition to the shared workspace released by
// LG_FREE_KRONECKER_WORK.
#define LG_FREE_WORK                                                         \
{                                                                            \
    GrB_free (&Closure);                                                     \
    LG_FREE_KRONECKER_WORK;                                                  \
}

#include "LAGraph_CFL_Kronecker_internal.h"
#include "LG_internal.h"
#include <LAGraphX.h>

// See the documentation in LAGraphX.h for details.
GrB_Info LAGraph_CFL_AllPaths_Kronecker_incr
(
    GrB_Matrix *M_transitions_out,
    GrB_Matrix *outputs,
    const GrB_Matrix *adj_matrices,
    const RSM *rsm,
    char *msg
)
{
#if LAGRAPH_SUITESPARSE

    KroneckerWorkspace ws = { 0 };
    GrB_Matrix DeltaM = NULL, Closure = NULL; // DeltaM: new Kronecker
                                              // transitions of the current sweep
    GrB_Matrix Frontier = NULL, NextFrontier = NULL;
    KRONECKER_FALSE_SCALAR(false_scalar);
    LG_CLEAR_MSG;

    LG_ASSERT_MSG (M_transitions_out != NULL, GrB_NULL_POINTER,
        "The output matrix pointer cannot be null.");
    *M_transitions_out = NULL;

    LG_TRY (LAGraph_CFL_Kronecker_setup (outputs, &ws, adj_matrices, rsm, msg));

    GRB_TRY (GrB_Matrix_new (&Closure, GrB_BOOL, ws.kronecker_dim, ws.kronecker_dim));
    GRB_TRY (GrB_Matrix_new (&Frontier, GrB_BOOL, ws.kronecker_dim, ws.kronecker_dim));
    GRB_TRY (GrB_Matrix_new (&NextFrontier, GrB_BOOL, ws.kronecker_dim,
        ws.kronecker_dim));
    GRB_TRY (GrB_Matrix_dup (&DeltaM, ws.adj_work));

    while (true)
    {
        // Step 1: bring the new transitions (DeltaM) into the closure.
        // Frontier = DeltaM \ Closure (RSC = replace + structure of the mask
        // + complement of the mask), plus the compositions Closure * DeltaM
        // not yet in Closure (SC = structure of the mask + complement of the
        // mask, accumulating into Frontier).
        GRB_TRY (GrB_assign (Frontier, Closure, NULL, DeltaM, GrB_ALL,
            ws.kronecker_dim, GrB_ALL, ws.kronecker_dim, GrB_DESC_RSC));
        GRB_TRY (GrB_mxm (Frontier, Closure, GxB_ANY_BOOL, GxB_ANY_PAIR_BOOL,
            Closure, DeltaM, GrB_DESC_SC));
        GRB_TRY (LAGraph_CFL_Kronecker_pattern_union (Closure, false_scalar, Frontier));

        // Close Closure under the new transitions: repeatedly extend it by
        // one multiplication with the current frontier until nothing new is
        // found.
        GrB_Index frontier_nvals;
        GRB_TRY (GrB_Matrix_nvals (&frontier_nvals, Frontier));
        while (frontier_nvals > 0)
        {
            GRB_TRY (GrB_mxm (NextFrontier, Closure, NULL, GxB_ANY_PAIR_BOOL,
                Frontier, Closure, GrB_DESC_RSC));
            GRB_TRY (LAGraph_CFL_Kronecker_pattern_union (Closure, false_scalar, NextFrontier));

            GrB_Matrix temp = Frontier;
            Frontier = NextFrontier;
            NextFrontier = temp;
            GRB_TRY (GrB_Matrix_nvals (&frontier_nvals, Frontier));
        }

        // Step 2: read off the (v -> v') pairs each nonterminal accepts in
        // this iteration, and turn them into new macro-transitions.
        GRB_TRY (GrB_Matrix_clear (DeltaM));
        LG_TRY (LAGraph_CFL_Kronecker_extract_pairs (DeltaM, outputs, Closure,
            ws.row_block, ws.delta, ws.final_sel, false_scalar, rsm->start_states, rsm,
            ws.nt_count, ws.g_dim, ws.kronecker_dim, msg));

        // Step 3: stop when no new macro-transitions appeared; otherwise
        // merge them into ws.adj_work and repeat.
        GrB_Index new_edges;
        GRB_TRY (GrB_Matrix_nvals (&new_edges, DeltaM));
        if (new_edges == 0) break;

        GRB_TRY (LAGraph_CFL_Kronecker_pattern_union (ws.adj_work, false_scalar, DeltaM));
    }

    *M_transitions_out = ws.adj_work;
    ws.adj_work = NULL;
    LG_FREE_WORK;
    return (GrB_SUCCESS);
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}
