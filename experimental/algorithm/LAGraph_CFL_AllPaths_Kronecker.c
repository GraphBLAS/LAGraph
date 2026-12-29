//------------------------------------------------------------------------------
// LAGraph_CFL_AllPaths_Kronecker: Context-Free Language All Paths via
// Kronecker Product (multi-source BFS)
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
// The query is answered on the Kronecker (tensor) product of the RSM state
// space and the graph vertex space: a combined state is a pair (q, v) of an
// RSM state q and a graph vertex v, stored as row q*g_dim + v of a
// kronecker_dim-by-kronecker_dim matrix (kronecker_dim = r_dim * g_dim).
//
// The combined transition matrix adj_work is built in the setup as the sum
// over terminals t of kron(rsm->terminal_matrices[t], adj_matrices[t]): a
// terminal transition q -> q' labeled t moves (q, v) to (q', v') whenever
// v -> v' is a t-edge of the graph. Nonterminals are not in adj_work
// initially; they are added as the query discovers the pairs they accept
// (below). A nonterminal whose start state is final accepts the empty word,
// so its transitions kron(nonterminal_matrices[nt], I) are added to adj_work
// up front and outputs[nt] starts as the identity.
//
// The main loop is a multi-source BFS over combined states. Frontier and
// Reach have one row per (nonterminal, source vertex) pair; row nt*g_dim + s
// tracks the combined states reached from the initial configuration
// (start_states[nt], s). Each sweep:
//   1. for every nonterminal nt, extract the frontier rows of nt (row_block)
//      and compute delta = row_block * final_sel[nt] under ANY/PAIR, masked
//      against outputs[nt] (GrB_DESC_RSC): the new (v -> v') pairs accepted
//      by nt in this sweep. Add delta to outputs[nt] and the macro-
//      transitions kron(nonterminal_matrices[nt], delta) to DeltaM: an entry
//      (q, v) -> (q', v') means "call nt at (q, v), accept v -> v', return
//      to q' at v'".
//   2. advance the frontier along the known transitions:
//      NextFrontier = (Frontier * adj_work) restricted to states not in
//      Reach (GrB_DESC_RSC), then add (Reach * DeltaM) restricted to states
//      not in Reach (GrB_DESC_SC): a new macro-transition may be entered
//      from any already-reached state, not only from the current frontier.
//   3. Reach |= NextFrontier; swap Frontier and NextFrontier.
// Sweeps stop when the frontier is empty.
//
// All operations use the Boolean ANY/PAIR semiring: ANY (OR) combines the
// alternative ways to reach a combined state, PAIR (AND) combines the two
// factors of a concatenation.
//
// Example: for the graph and the RSM, see the example in
// LAGraph_CFL_reachability_RSM.c; the query from source 0 reaches the
// combined states (q0, 0) -> (q1, 1) -> (q2, 2), so outputs[S] = {(0, 2)}
// (the word "ab").
//
//------------------------------------------------------------------------------

// Variant-specific workspace: start_matrix (the initial frontier seed) and
// Reach (the multi-source BFS reached set), in addition to the shared
// workspace released by LG_FREE_KRONECKER_WORK.
#define LG_FREE_WORK                                                         \
{                                                                            \
    GrB_free (&start_matrix);                                                \
    GrB_free (&Reach);                                                       \
    LG_FREE_KRONECKER_WORK;                                                  \
}

#include "LAGraph_CFL_Kronecker_internal.h"
#include "LG_internal.h"
#include "LAGraph_CFL_inner_try.h"
#include "LAGraph_CFL_maxdim.h"
#include "LAGraph_CFL_common.h"
#include <LAGraphX.h>

// See the documentation in LAGraphX.h for details.
GrB_Info LAGraph_CFL_AllPaths_Kronecker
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
    GrB_Matrix start_matrix = NULL, Reach = NULL;
    GrB_Matrix DeltaM = NULL; // DeltaM: new Kronecker transitions of the
                              // current sweep
    GrB_Matrix Frontier = NULL, NextFrontier = NULL;
    KRONECKER_FALSE_SCALAR (false_scalar);
    LG_CLEAR_MSG;

    LG_ASSERT_MSG (M_transitions_out != NULL, GrB_NULL_POINTER,
        "The output matrix pointer cannot be null.");
    *M_transitions_out = NULL;

    LG_TRY (LAGraph_CFL_Kronecker_setup (outputs, &ws, adj_matrices, rsm, msg));

    // The multi-source BFS frontier/reached matrices have one row per
    // (nonterminal, source vertex) pair; that row count must fit a GraphBLAS
    // matrix dimension.
    LG_ASSERT_MSG (product_fits (ws.nt_count, ws.g_dim), GrB_INVALID_VALUE,
        "The BFS frontier row count exceeds the GraphBLAS limit.");
    GrB_Index sources_count = (GrB_Index)ws.nt_count * ws.g_dim;

    GRB_TRY (GrB_Matrix_new (&start_matrix, GrB_BOOL, ws.nt_count, ws.r_dim));
    for (GrB_Index nt = 0; nt < ws.nt_count; ++nt)
    {
        GRB_TRY (GrB_Matrix_setElement_BOOL (start_matrix, true, nt,
            rsm->start_states [nt]));
    }
    GRB_TRY (GrB_Matrix_new (&DeltaM, GrB_BOOL, ws.kronecker_dim, ws.kronecker_dim));
    GRB_TRY (GrB_Matrix_new (&Frontier, GrB_BOOL, sources_count,
        ws.kronecker_dim));
    GRB_TRY (GrB_Matrix_new (&NextFrontier, GrB_BOOL, sources_count,
        ws.kronecker_dim));

    GRB_TRY (GrB_kronecker (Frontier, NULL, NULL, GxB_PAIR_BOOL, start_matrix,
        ws.identity_matrix, NULL));
    // dup into a NULL handle: preallocating Reach with GrB_Matrix_new first
    // would orphan the initial p/h storage, since GB_new reuses the header
    // without freeing it.
    GRB_TRY (GrB_Matrix_dup (&Reach, Frontier));

    GrB_Index frontier_nvals;
    GRB_TRY (GrB_Matrix_nvals (&frontier_nvals, Frontier));
    while (frontier_nvals > 0)
    {
        // Step 1: discover the (v -> v') pairs each nonterminal accepts in
        // this sweep, and turn them into macro-transitions.
        GRB_TRY (GrB_Matrix_clear (DeltaM));
        LG_TRY (LAGraph_CFL_Kronecker_extract_pairs (DeltaM, outputs, Frontier,
            ws.row_block, ws.delta, ws.final_sel, false_scalar, NULL, rsm, ws.nt_count,
            ws.g_dim, ws.kronecker_dim, msg));

        // Step 2: advance the frontier along the known transitions, keeping
        // only combined states not in Reach (RSC = replace + structure of
        // the mask + complement of the mask).
        GRB_TRY (GrB_mxm (NextFrontier, Reach, NULL, GxB_ANY_PAIR_BOOL,
            Frontier, ws.adj_work, GrB_DESC_RSC));

        GrB_Index new_edges;
        GRB_TRY (GrB_Matrix_nvals (&new_edges, DeltaM));
        if (new_edges > 0)
        {
            // Also advance along the new macro-transitions, from any reached
            // state (SC = structure of the mask + complement of the mask,
            // accumulating into NextFrontier). Merge them into ws.adj_work so
            // later sweeps can traverse them as ordinary transitions.
            GRB_TRY (GrB_mxm (NextFrontier, Reach, GxB_ANY_BOOL,
                GxB_ANY_PAIR_BOOL, Reach, DeltaM, GrB_DESC_SC));
            GRB_TRY (LAGraph_CFL_Kronecker_pattern_union (ws.adj_work, false_scalar, DeltaM));
        }

        // Step 3: mark the new states as reached and make them the frontier.
        GRB_TRY (LAGraph_CFL_Kronecker_pattern_union (Reach, false_scalar, NextFrontier));

        GrB_Matrix temp = Frontier;
        Frontier = NextFrontier;
        NextFrontier = temp;
        GRB_TRY (GrB_Matrix_nvals (&frontier_nvals, Frontier));
    }

    *M_transitions_out = ws.adj_work;
    ws.adj_work = NULL;
    LG_FREE_WORK;
    return (GrB_SUCCESS);
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}
