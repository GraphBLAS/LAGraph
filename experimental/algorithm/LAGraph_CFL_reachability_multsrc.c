//------------------------------------------------------------------------------
// LAGraph_CFL_reachability_multsrc: Multiple-Source Context-Free Language Reachability
// Matrix-Based Algorithm
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Ilhom Kombaev, Daniel Vlasenko,
// Semyon Grigorev, St. Petersburg State University.

//------------------------------------------------------------------------------

// Code is based on the "multiple-source CFPQ", described in the following paper:
//  * Arseny Terekhov et al., "Multiple-Source Context-Free Path Querying in Terms of
//  Linear Algebra"
//  * URL: https://openproceedings.org/2021/conf/edbt/p48.pdf

#define LG_FREE_WORK                                                                     \
    {                                                                                    \
        LAGraph_Free ((void **)&nnzs_reach, NULL);                                             \
        LAGraph_Free ((void **)&nnzs_src_reach_B, NULL);                                        \
        LAGraph_Free ((void **)&nnzs_src_reach_C, NULL);                                        \
        LAGraph_Free ((void **)&t_empty_flags, NULL);                                      \
        LAGraph_CFL_free_rule_arrays (&eps_rules, &term_rules, &bin_rules);                \
        GrB_free (&ones_vec);                                                             \
        LAGraph_Free ((void **)&reach_matrices, NULL);                                                  \
        LAGraph_Free ((void **)&src_reach_matrices, NULL);                                               \
        GrB_free (&MSrc);                                                                 \
        GrB_free (&M);                                                                    \
        GrB_free (&A);                                                                    \
        GrB_free (&B);                                                                    \
        GrB_free (&a);                                                                    \
        GrB_free (&true_scalar);                                                          \
        GrB_free (&semiring.bottom_scalar);                                               \
    }

// reach_matrices is only allocated after input validation, so
// reach_matrices != NULL implies nonterms_count > 0 and the loop bound below
// is safe.
#define LG_FREE_ALL                                                                      \
    {                                                                                    \
        if (reach_matrices != NULL)                                                                   \
        {                                                                                \
            for (GrB_Index i = 0; i < (GrB_Index)nonterms_count; i++) {                        \
                if (reach_matrices != NULL) GrB_free (&reach_matrices[i]);                                          \
                if (src_reach_matrices != NULL) GrB_free (&src_reach_matrices[i]);                                    \
            }                                                                            \
        }                                                                                \
                                                                                         \
        LG_FREE_WORK;                                                                    \
    }

#include "LG_internal.h"
#include "LAGraph_CFL_reachability_internal.h"
#include "LAGraph_CFL_common.h"
#include <LAGraphX.h>

// See the documentation in LAGraphX.h for details.
GrB_Info LAGraph_CFL_reachability_multsrc(
    // Output
    GrB_Matrix *output, // A handle for the matrix containing results.
                        //
                        // output: (i, j) = true if and only if there is a path
                        // from node i to node j whose edge labels form a word
                        // derivable from the specified CFG.
    // Input
    const GrB_Matrix *adj_matrices, // Array of adjacency matrices representing the graph.
                                    // The length of this array is equal to the count of
                                    // terminals (terms_count).
                                    //
                                    // adj_matrices[t]: (i, j) == 1 if and only if there
                                    // is an edge between nodes i and j with the label of
                                    // the terminal corresponding to index 't' (where t is
                                    // in the range [0, terms_count - 1]).
    const GrB_Index *sources,          // Array of source vertices
    GrB_Index num_sources,      // The total number of source vertices
    GrB_Index nonterminal,      // The nonterminal whose language defines the query:
                                // output contains the pairs (u, v) with u in sources
                                // and a u -> v path deriving nonterminal. Must be in
                                // the range [0, nonterms_count).
    GrB_Index terms_count,    // The total number of terminal symbols in the CFG.
    GrB_Index nonterms_count, // The total number of non-terminal symbols in the CFG.
    const LAGraph_rule_WCNF *rules, // The rules of the CFG.
    GrB_Index rules_count,             // The total number of rules in the CFG.
    char *msg                       // Message string for error reporting.
) {
#if LAGRAPH_SUITESPARSE
    // Declare workspace and clear the msg string, if not NULL
    GrB_Matrix *reach_matrices = NULL; // reach_matrices[k]: (i, j) = true iff a
                                       // path from i to j derives nonterminal k
    GrB_Matrix *src_reach_matrices = NULL; // src_reach_matrices[k]: (i, j) = true iff
                                           // i is a source and a path from i to j
                                           // derives nonterminal k
    GrB_Matrix MSrc = NULL; // scratch: copy of src_reach_matrices[nonterminal] for the final product
    GrB_Matrix M = NULL; // scratch: intermediate product in the binary-rule pass
    GrB_Matrix A = NULL; // scratch: diagonal matrix of source-reachable vertices
    GrB_Matrix B = NULL; // scratch: intermediate product in the binary-rule pass
    GrB_Vector a = NULL; // scratch: row vector of source-reachable vertices
    GrB_Index n; // number of vertices in the graph
    bool *t_empty_flags = NULL; // t_empty_flags[i] == true <=> reach_matrices[i] is empty
    GrB_Index *nnzs_reach = NULL;
    GrB_Index *nnzs_src_reach_B = NULL;
    GrB_Index *nnzs_src_reach_C = NULL;
    GrB_Index *eps_rules = NULL, eps_rules_count = 0;   // [Variable -> eps]
    GrB_Index *term_rules = NULL, term_rules_count = 0; // [Variable -> term]
    GrB_Index *bin_rules = NULL, bin_rules_count = 0;   // [Variable -> AB]
    LG_CLEAR_MSG;
    GrB_Scalar true_scalar = NULL;
    // Declared up front (with bottom_scalar NULL) so LG_FREE_WORK can release
    // it on error paths that precede the semiring construction below.
    CFL_Semiring semiring = {.bottom_scalar = NULL};
    GrB_Vector ones_vec = NULL;

    // multsrc-specific checks (the shared grammar/graph validation follows)
    LG_ASSERT_MSG (output != NULL, GrB_NULL_POINTER,
                  "The output matrix handle cannot be null.");
    LG_ASSERT_MSG (sources != NULL, GrB_NULL_POINTER,
                  "The source vertices array cannot be null.");
    LG_ASSERT_MSG (num_sources > 0, GrB_INVALID_VALUE,
                  "The number of source vertices must be greater than zero.");
    LG_ASSERT_MSG (nonterminal < nonterms_count, GrB_INVALID_VALUE,
                   "The query nonterminal is out of range [0, nonterms_count).");

    // Shared grammar/graph validation (counts, null matrices, rule well-formedness)
    LG_TRY (LAGraph_CFL_check_base_inputs (adj_matrices, terms_count, nonterms_count,
                                         rules, rules_count, msg));

    // The shared validation above already guarantees that all adjacency
    // matrices are square and mutually conformant (dimension errors surface
    // as GrB_DIMENSION_MISMATCH from LAGraph_CFL_check_adj_matrices); n is
    // the vertex count.
    GRB_TRY (GrB_Matrix_ncols (&n, adj_matrices[0]));

    // Every source vertex must be in the graph
    for (GrB_Index i = 0; i < num_sources; i++) {
        LG_ASSERT_MSGF (sources[i] < n, GrB_INVALID_VALUE,
                       "Source vertex %" PRIu64 " is out of range [0, %" PRIu64 ").", sources[i],
                       n);
    }

    GRB_TRY (GrB_Scalar_new (&true_scalar, GrB_BOOL));
    GRB_TRY (GrB_Scalar_setElement_BOOL (true_scalar, true));

    // Boolean reachability semiring (identical to single-source reachability);
    // the shared WCNF setup uses it to create and seed the reach matrices.
    GRB_TRY (LAGraph_CFL_bool_semiring (&semiring, msg));

    LG_TRY (LAGraph_Calloc ((void **)&reach_matrices, nonterms_count, sizeof (GrB_Matrix), msg));
    LG_TRY (LAGraph_Calloc ((void **)&src_reach_matrices, nonterms_count, sizeof (GrB_Matrix), msg));
    LG_TRY (LAGraph_Calloc ((void **)&t_empty_flags, nonterms_count, sizeof (bool), msg));

    GRB_TRY (GrB_Vector_new (&ones_vec, GrB_BOOL, n));
    GRB_TRY (GrB_Vector_assign_BOOL (ones_vec, GrB_NULL, GrB_NULL, true, GrB_ALL, n, NULL));

    LG_TRY (LAGraph_Calloc ((void **)&nnzs_reach, nonterms_count, sizeof (GrB_Index), msg));
    LG_TRY (LAGraph_Calloc ((void **)&nnzs_src_reach_B, nonterms_count, sizeof (GrB_Index), msg));
    LG_TRY (LAGraph_Calloc ((void **)&nnzs_src_reach_C, nonterms_count, sizeof (GrB_Index), msg));

    // Create the source-reach matrices (multsrc-specific); the reach matrices are
    // created and seeded by the shared WCNF setup below.
    for (GrB_Index i = 0; i < nonterms_count; i++) {
        GRB_TRY (GrB_Matrix_new (&src_reach_matrices[i], GrB_BOOL, n, n));
    }

    for (GrB_Index i = 0; i < num_sources; i++) {
        GRB_TRY (GrB_Matrix_setElement (src_reach_matrices[nonterminal], true, sources[i], sources[i]));
    }

    GRB_TRY (GrB_Matrix_dup (&MSrc, src_reach_matrices[nonterminal]));
    GRB_TRY (GrB_Matrix_new (&A, GrB_BOOL, n, n));
    GRB_TRY (GrB_Matrix_new (&B, GrB_BOOL, n, n));
    GRB_TRY (GrB_Vector_new (&a, GrB_BOOL, n));
    GRB_TRY (GrB_Matrix_new (&M, GrB_BOOL, n, n));

    LG_TRY (LAGraph_CFL_alloc_rule_arrays (&eps_rules, &term_rules, &bin_rules, rules_count, msg));

    // Create the reach matrices, classify the rules, and seed the terminal and
    // epsilon rules (shared WCNF setup, identical to single-source reachability).
    LG_TRY (LAGraph_CFL_reachability_setup_seeded (reach_matrices, t_empty_flags,
                                         eps_rules, &eps_rules_count,
                                         term_rules, &term_rules_count,
                                         bin_rules, &bin_rules_count,
                                         adj_matrices, terms_count, nonterms_count,
                                         rules, rules_count, &semiring, msg));

    // Rule [Variable -> Variable1 Variable2]: fixpoint over the binary rules
    // (Terekhov et al., Algorithm 1). For a rule A -> BC:
    //   M = TSrc_A * T_B        (source-rooted A-pairs extended by B)
    //   B = M * T_C             (extended further by C)
    //   T_A |= B                (A now reaches these pairs)
    //   TSrc_B |= TSrc_A        (every source of A is a source of B)
    //   TSrc_C |= diag(1^T M)   (every endpoint of M is a source of C: the
    //                            "diagonal-of-M" trick)
    // TSrc_X holds the "frontier of vertices of interest": the vertices from
    // which X can derive a path, restricted to paths that start in the source
    // set. Iterating until no matrix changes computes only the paths that
    // start from the (small) source set.
    bool changed = true;
    while (changed) {
        changed = false;
        for (GrB_Index i = 0; i < bin_rules_count; i++) {
            LAGraph_rule_WCNF bin_rule = rules[bin_rules[i]];

            GRB_TRY (GrB_mxm (M, GrB_NULL, GrB_NULL, GxB_ANY_PAIR_BOOL,
                            src_reach_matrices[bin_rule.nonterm], reach_matrices[bin_rule.prod_A], GrB_NULL));

            GRB_TRY (GrB_mxm (B, GrB_NULL, GrB_NULL, GxB_ANY_PAIR_BOOL, M,
                            reach_matrices[bin_rule.prod_B], GrB_NULL));

            GRB_TRY (GrB_eWiseAdd (reach_matrices[bin_rule.nonterm], GrB_NULL, GrB_NULL, GxB_ANY_BOOL,
                                 reach_matrices[bin_rule.nonterm], B, GrB_NULL));

            GRB_TRY (GrB_eWiseAdd (src_reach_matrices[bin_rule.prod_A], GrB_NULL, GrB_NULL, GxB_ANY_BOOL,
                                 src_reach_matrices[bin_rule.prod_A], src_reach_matrices[bin_rule.nonterm],
                                 GrB_NULL));

            // Update source vertices matrix to find appropriate paths only
            // M[i, j] == 1 => A[j, j] == 1
            GRB_TRY (
                GrB_vxm (a, GrB_NULL, GrB_NULL, GxB_ANY_PAIR_BOOL, ones_vec, M, GrB_NULL));
            // GxB_Matrix_diag clears A before building the diagonal, so the
            // matrix created before the loop is reused on every iteration.
            GRB_TRY (GxB_Matrix_diag (A, a, 0, GrB_NULL));
            GRB_TRY (GrB_eWiseAdd (src_reach_matrices[bin_rule.prod_B], GrB_NULL, GrB_NULL, GxB_ANY_BOOL,
                                 src_reach_matrices[bin_rule.prod_B], A, GrB_NULL));

            // Check if any of the matrices changed. If not, job is done.
            GrB_Index nnz_T, nnz_TSrc_B, nnz_TSrc_C;

            GRB_TRY (GrB_Matrix_nvals (&nnz_T, reach_matrices[bin_rule.nonterm]));
            GRB_TRY (GrB_Matrix_nvals (&nnz_TSrc_B, src_reach_matrices[bin_rule.prod_A]));
            GRB_TRY (GrB_Matrix_nvals (&nnz_TSrc_C, src_reach_matrices[bin_rule.prod_B]));

            changed = changed || (nnzs_reach[bin_rule.nonterm] != nnz_T);
            changed = changed || (nnzs_src_reach_B[bin_rule.prod_A] != nnz_TSrc_B);
            changed = changed || (nnzs_src_reach_C[bin_rule.prod_B] != nnz_TSrc_C);

            nnzs_reach[bin_rule.nonterm] = nnz_T;
            nnzs_src_reach_B[bin_rule.prod_A] = nnz_TSrc_B;
            nnzs_src_reach_C[bin_rule.prod_B] = nnz_TSrc_C;
        }
    }

    GRB_TRY (GrB_mxm (MSrc, GrB_NULL, GrB_NULL, GxB_ANY_PAIR_BOOL, MSrc, reach_matrices[nonterminal], GrB_NULL));

    GRB_TRY (GrB_Matrix_dup (output, MSrc));

    LG_FREE_ALL;

    return GrB_SUCCESS;
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}