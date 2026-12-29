//------------------------------------------------------------------------------
// LAGraph_CFL_reachability_multsrc_advanced: Optimized Multiple-Source
// Context-Free Language Reachability Matrix-Based Algorithm
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Ilhom Kombaev, Daniel Vlasenko,
// Semyon Grigorev, St. Petersburg State University.

//------------------------------------------------------------------------------

// Code is based on the "multiple-source CFPQ", described in the following paper:
//  * Arseny Terekhov et al., "Multiple-Source Context-Free Path Querying in Terms of Linear Algebra"
//  * URL: https://openproceedings.org/2021/conf/edbt/p48.pdf
// The optimized matrix operations are from:
// * Ilia Muravev, Semyon Grigorev, "FastMatrixCFPQ: an efficient
// linear-algebra-based approach to CFL-reachability", International Journal
// on Software Tools for Technology Transfer, 2026, URL:
// https://link.springer.com/article/10.1007/s10009-026-00864-y

#define LG_FREE_WORK                                                                     \
    {                                                                                    \
        for (GrB_Index i = 0; i < new_symbols_amount; i++) {                                \
            if (reach_matrices != NULL) CFL_matrix_free(&reach_matrices[i]);                                       \
            if (adj != NULL) CFL_matrix_free(&adj[i]);                                   \
            if (src_reach_matrices != NULL) CFL_matrix_free(&src_reach_matrices[i]);                                 \
        }                                                                                \
        CFL_matrix_free(&iden);                                                          \
        CFL_matrix_free(&MSrc);                                                          \
        CFL_matrix_free(&MSrc2);                                                         \
        CFL_matrix_free(&M);                                                             \
        CFL_matrix_free(&M2);                                                            \
        CFL_matrix_free(&M_vec);                                                         \
        CFL_matrix_free(&M2_vec);                                                        \
        CFL_matrix_free(&A);                                                             \
        LAGraph_Free ((void **) &nnzs_T, NULL);                                            \
        LAGraph_Free ((void **) &nnzs_TSrc, NULL);                                         \
        LAGraph_Free ((void **) &reach_matrices, NULL);                                                 \
        LAGraph_Free ((void **) &src_reach_matrices, NULL);                                              \
        LAGraph_Free ((void **) &adj, NULL);                                               \
        LAGraph_Free ((void **) &new_rules, NULL);                                         \
        LAGraph_Free ((void **) &to_new_symbols_map, NULL);                                \
        LAGraph_CFL_free_rule_arrays (&eps_rules, &term_rules, &bin_rules);                \
        LAGraph_Free ((void **) &unit_rules, NULL);                                        \
        LAGraph_Free ((void **) &is_nonterm, NULL);                                        \
        /* with LAGRAPH_CFL_OPT_BLOCK the adjacency matrices are rebuilt, otherwise aliased */       \
        if (new_adj_matrices != NULL && new_adj_matrices != adj_matrices) {              \
            for (GrB_Index i = 0; i < new_symbols_amount; i++) {                            \
                GrB_Matrix_free (&new_adj_matrices[i]);                                   \
            }                                                                            \
            LAGraph_Free ((void **) &new_adj_matrices, NULL);                              \
        }                                                                                \
        GrB_Vector_free (&ones_vec);                                                      \
        GrB_Vector_free (&a);                                                             \
        GrB_Vector_free (&a_vec);                                                         \
        GrB_Matrix_free (&new_adj_matrix);                                                \
        GrB_free (&true_scalar);                                                          \
    }

#define LG_FREE_ALL                                                                      \
    {                                                                                    \
        LG_FREE_WORK;                                                                    \
    }

#include "LAGraph_CFL_EWCNF_expand.h"
#include "LG_internal.h"
#include "LAGraph_CFL_optimized_matrix_opt.h"
#include "LAGraph_CFL_common.h"
#include <LAGraphX.h>
#include "LAGraph_CFL_inner_try.h"

// Folds a block vector into a single vector: a[j] = OR over the blocks i of
// a_vec[i * n + j]
static GrB_Info fold_block_vector(GrB_Vector a, GrB_Vector a_vec, GrB_Index n,
                                  char *msg) {
    GrB_Index *indices = NULL;
#undef FREE_INNER
#define FREE_INNER()                                                                     \
    {                                                                                    \
        LAGraph_Free ((void **)&indices, NULL);                                           \
    }

    GrB_Index nvals = 0;
    TRY_INNER (GrB_Vector_nvals (&nvals, a_vec));
    TRY_INNER (LAGraph_Calloc ((void **)&indices, nvals + 1, sizeof (GrB_Index), NULL));
    TRY_INNER (GrB_Vector_extractTuples_BOOL (indices, NULL, &nvals, a_vec));

    TRY_INNER (GrB_Vector_clear (a));
    for (GrB_Index k = 0; k < nvals; k++) {
        TRY_INNER (GrB_Vector_setElement_BOOL (a, true, indices[k] % n));
    }

    FREE_INNER();
    return GrB_SUCCESS;
}

// See the documentation in LAGraphX.h for details.
GrB_Info LAGraph_CFL_reachability_multsrc_advanced
(
    // Output
    GrB_Matrix *output, // A handle for the matrix containing results.
                        //
                        // output: (i, j) = true if and only if there is a path
                        // from node i to node j whose edge labels form a word
                        // derivable from the specified CFG.
    // Input
    const GrB_Matrix *adj_matrices, // Array of adjacency matrices representing the graph.
                                    // The length of this array is equal to the count of
                                    // symbols (symbols_amount).
                                    //
                                    // adj_matrices[t]: (i, j) == 1 if and only if there
                                    // is an edge between nodes i and j with the label of
                                    // the symbol corresponding to index 't' (where t is
                                    // in the range [0, symbols_amount - 1]).
    const GrB_Index *sources,           // Array of source vertices
    GrB_Index num_sources,                // The total number of source vertices
    GrB_Index nonterminal,      // The nonterminal whose language defines the query:
                                // output contains the pairs (u, v) with u in sources
                                // and a u -> v path deriving nonterminal. Must be a
                                // symbol on the left side of at least one rule.
    GrB_Index symbols_amount,           // The total number of terminals and nonterminals
    const LAGraph_rule_EWCNF *rules, // The rules of the CFG.
    GrB_Index rules_count,              // The total number of rules in the CFG.
    uint8_t optimizations,               // Optimizations mask
    char *msg                           // Message string for error reporting.
)
{
#if LAGRAPH_SUITESPARSE
    CFL_Matrix **reach_matrices = NULL;
    CFL_Matrix **adj = NULL;
    CFL_Matrix **src_reach_matrices = NULL;
    CFL_Matrix *MSrc = NULL;
    CFL_Matrix *MSrc2 = NULL;
    CFL_Matrix *M = NULL;
    CFL_Matrix *M2 = NULL;
    CFL_Matrix *M_vec = NULL;  // the products with a block vector, n x nk
    CFL_Matrix *M2_vec = NULL;
    CFL_Matrix *iden = NULL;
    CFL_Matrix *A = NULL;
    GrB_Vector a = NULL;
    GrB_Vector a_vec = NULL;
    GrB_Matrix identity_matrix = NULL;
    // Function-scoped so LG_FREE_WORK can release it if an error occurs
    // between a GrB_Matrix_dup and the ownership transfer into a CFL_Matrix.
    // Nulled after every successful transfer.
    GrB_Matrix new_adj_matrix = NULL;
    GrB_Index *nnzs_T = NULL;
    GrB_Index *nnzs_TSrc = NULL;
    LG_CLEAR_MSG;
    GrB_Scalar true_scalar = NULL;
    GrB_Vector ones_vec = NULL;

    // for LAGRAPH_CFL_OPT_BLOCK optimization
    GrB_Index new_symbols_amount = 0;
    GrB_Matrix *new_adj_matrices = NULL;
    LAGraph_rule_EWCNF *new_rules = NULL;
    GrB_Index new_rules_count = 0;
    CFL_Symbol *to_new_symbols_map = NULL;

    // Arrays for processing rules
    GrB_Index *eps_rules = NULL, eps_rules_count = 0;   // [Variable -> eps]
    GrB_Index *term_rules = NULL, term_rules_count = 0; // [Variable -> term]
    GrB_Index *unit_rules = NULL, unit_rules_count = 0; // [Variable -> Variable]
    GrB_Index *bin_rules = NULL, bin_rules_count = 0;   // [Variable -> AB]
    bool *is_nonterm = NULL;

    LG_ASSERT_MSG (num_sources > 0, GrB_INVALID_VALUE,
            "num_sources must be greater than zero.");
    LG_ASSERT_MSG (output != NULL, GrB_NULL_POINTER,
            "output must not be NULL.");
    LG_ASSERT_MSG (sources != NULL, GrB_NULL_POINTER,
            "sources must not be NULL.");
    LG_ASSERT_MSG (nonterminal < symbols_amount, GrB_INVALID_VALUE,
            "nonterminal must be in the range [0, symbols_amount).");

    // Validate the graph and the EWCNF grammar through the shared strong
    // validators. check_adj_matrices also derives the vertex count n.
    GrB_Index n;
    LG_TRY (LAGraph_CFL_check_adj_matrices (adj_matrices, symbols_amount, &n, msg));
    LG_TRY (LAGraph_CFL_check_grammar_input_ewcnf (symbols_amount, rules, rules_count, msg));

    // Every source vertex must be in the graph
    for (GrB_Index i = 0; i < num_sources; i++) {
        LG_ASSERT_MSGF (sources[i] < n, GrB_INVALID_VALUE,
                       "Source vertex %" PRIu64 " is out of range [0, %" PRIu64 ").",
                       sources[i], n);
    }

    GRB_TRY (LAGraph_CFL_EWCNF_get_new_symbols_map (rules, rules_count, symbols_amount, &to_new_symbols_map,
                            &new_symbols_amount, msg, optimizations));
    GRB_TRY (LAGraph_CFL_EWCNF_get_new_adj_matrices (adj_matrices, to_new_symbols_map, new_symbols_amount,
                             &new_adj_matrices, msg, optimizations));
    GRB_TRY (LAGraph_CFL_EWCNF_get_new_rules (rules, rules_count, to_new_symbols_map, new_symbols_amount,
                      &new_rules, &new_rules_count, msg, optimizations));

    GrB_Index new_S = to_new_symbols_map[nonterminal].base_index;

    GRB_TRY (LAGraph_CFL_alloc_rule_arrays (&eps_rules, &term_rules, &bin_rules, new_rules_count, msg));
    GRB_TRY (LAGraph_Calloc ((void **)&unit_rules, new_rules_count, sizeof (GrB_Index), msg));

    // Classify the mapped rules. They are guaranteed well-formed: the original
    // rules were validated above and the symbol mapping preserves rule structure.
    LAGraph_CFL_classify_rules_ewcnf (eps_rules, &eps_rules_count, term_rules, &term_rules_count,
                                      bin_rules, &bin_rules_count, new_rules, new_rules_count);

    // A term rule whose symbol is produced by some rule is a unit rule [Variable -> Variable]
    GRB_TRY (LAGraph_Calloc ((void **)&is_nonterm, new_symbols_amount, sizeof (bool), msg));
    for (GrB_Index i = 0; i < new_rules_count; i++) {
        is_nonterm[new_rules[i].nonterm] = true;
    }
    // The query symbol must be a nonterminal (on the left side of at least one
    // rule); the exploded rules cover the instances of indexed families.
    LG_ASSERT_MSGF (is_nonterm[to_new_symbols_map[nonterminal].base_index], GrB_INVALID_VALUE,
            "Symbol %" PRIu64 " is not a nonterminal (not on the left side of any rule).",
            nonterminal);
    for (GrB_Index i = 0; i < term_rules_count; i++) {
        if (is_nonterm[new_rules[term_rules[i]].prod_A]) {
            unit_rules[unit_rules_count++] = term_rules[i];
        }
    }

    GRB_TRY (GrB_Scalar_new (&true_scalar, GrB_BOOL));
    GRB_TRY (GrB_Scalar_setElement_BOOL (true_scalar, true));

    GRB_TRY (LAGraph_Calloc ((void **) &reach_matrices, new_symbols_amount, sizeof (CFL_Matrix), msg));
    GRB_TRY (LAGraph_Calloc ((void **) &adj, new_symbols_amount, sizeof (CFL_Matrix), msg));
    GRB_TRY (LAGraph_Calloc ((void **) &src_reach_matrices, new_symbols_amount, sizeof (CFL_Matrix), msg));

    GRB_TRY (LAGraph_Calloc ((void **) &nnzs_T, new_symbols_amount, sizeof (GrB_Index), msg));
    GRB_TRY (LAGraph_Calloc ((void **) &nnzs_TSrc, new_symbols_amount, sizeof (GrB_Index), msg));

    GRB_TRY (GrB_Vector_new (&ones_vec, GrB_BOOL, n));
    GRB_TRY (GrB_Vector_assign_BOOL (ones_vec, GrB_NULL, GrB_NULL, true, GrB_ALL, n, NULL));

    GRB_TRY (GrB_Matrix_diag (&identity_matrix, ones_vec, 0));
    GRB_TRY (CFL_matrix_from_base(&iden, identity_matrix));

    // Create nonterms matrices
    for (GrB_Index i = 0; i < new_symbols_amount; i++) {
        GRB_TRY (GrB_Matrix_dup (&new_adj_matrix, new_adj_matrices[i]));
        GRB_TRY (CFL_matrix_from_base(&adj[i], new_adj_matrix));
        new_adj_matrix = NULL; // ownership transferred to adj[i]

        GRB_TRY (GrB_Matrix_dup (&new_adj_matrix, new_adj_matrices[i]));
        if (optimizations & LAGRAPH_CFL_OPT_LAZY) {
            // CFL_matrix_from_base_lazy takes ownership of new_adj_matrix on
            // every path (frees it on failure). Null the local before the
            // call so the error cleanup cannot free it twice.
            GrB_Matrix lazy_base = new_adj_matrix;
            new_adj_matrix = NULL;
            GRB_TRY (CFL_matrix_from_base_lazy(&reach_matrices[i], lazy_base));
        } else {
            GRB_TRY (CFL_matrix_from_base(&reach_matrices[i], new_adj_matrix));
            new_adj_matrix = NULL; // ownership transferred to reach_matrices[i]
        }

        GRB_TRY (CFL_matrix_create(&src_reach_matrices[i], n, n));
    }

    for (GrB_Index i = 0; i < num_sources; i++) {
        GRB_TRY (GrB_Matrix_setElement (src_reach_matrices[new_S]->base, true, sources[i], sources[i]));
    }
    GRB_TRY (CFL_matrix_update(src_reach_matrices[new_S]));

    GRB_TRY (CFL_matrix_create(&MSrc, n, n));
    GRB_TRY (CFL_matrix_create(&MSrc2, n, n));
    GRB_TRY (CFL_matrix_create(&M, n, n));
    GRB_TRY (CFL_matrix_create(&M2, n, n));
    GRB_TRY (CFL_matrix_create(&A, n, n));
    GRB_TRY (CFL_dup(MSrc, src_reach_matrices[new_S], optimizations));
    GRB_TRY (GrB_Vector_new (&a, GrB_BOOL, n));

    // reach_matrices of an indexed symbol is a block vector nk x n, so its products are n x nk
    GrB_Index block_width = n;
    for (GrB_Index i = 0; i < new_symbols_amount; i++) {
        GRB_TRY (CFL_matrix_update(reach_matrices[i]));
        if (reach_matrices[i]->nrows > block_width) {
            block_width = reach_matrices[i]->nrows;
        }
    }
    if (block_width > n) {
        GRB_TRY (CFL_matrix_create(&M_vec, n, block_width));
        GRB_TRY (CFL_matrix_create(&M2_vec, n, block_width));
        GRB_TRY (GrB_Vector_new (&a_vec, GrB_BOOL, block_width));
    }

    // Rule [Variable -> term]
    for (GrB_Index i = 0; i < term_rules_count; i++) {
        LAGraph_rule_EWCNF term_rule = new_rules[term_rules[i]];

        GRB_TRY (CFL_wise(reach_matrices[term_rule.nonterm], reach_matrices[term_rule.nonterm], adj[term_rule.prod_A], true, optimizations));
    }

    // Rule [Variable -> eps]
    for (GrB_Index i = 0; i < eps_rules_count; i++) {
        LAGraph_rule_EWCNF eps_rule = new_rules[eps_rules[i]];

        GRB_TRY (CFL_wise(reach_matrices[eps_rule.nonterm], reach_matrices[eps_rule.nonterm], iden, true, optimizations));
    }

    // Rule [Variable -> Variable1 Variable2]
    bool changed = true;
    long iter = 0;
    while (changed) {
        iter++;

        changed = false;

        for (GrB_Index i = 0; i < bin_rules_count; i++) {
            LAGraph_rule_EWCNF bin_rule = new_rules[bin_rules[i]];

            // A product with a block vector stays a block vector, so the blocks are not mixed
            CFL_Matrix *M_rule = reach_matrices[bin_rule.prod_A]->block_type == CELL ? M : M_vec;
            CFL_Matrix *M2_rule = reach_matrices[bin_rule.nonterm]->block_type == CELL ? M2 : M2_vec;

            GRB_TRY (CFL_mxm(M_rule, reach_matrices[bin_rule.prod_A], src_reach_matrices[bin_rule.nonterm], false, true, optimizations));

            // Update source vertices matrix to find appropriate paths only
            // M[i, j] == 1 => A[j, j] == 1
            if (M_rule == M) {
                GRB_TRY (GrB_vxm (a, GrB_NULL, GrB_NULL, GxB_ANY_PAIR_BOOL, ones_vec, M->base, GrB_NULL));
            } else {
                GRB_TRY (GrB_vxm (a_vec, GrB_NULL, GrB_NULL, GxB_ANY_PAIR_BOOL, ones_vec, M_vec->base, GrB_NULL));
                GRB_TRY (fold_block_vector(a, a_vec, n, msg));
            }
            GRB_TRY (GxB_Matrix_diag (A->base, a, 0, GrB_NULL));
            GRB_TRY (CFL_matrix_update(A));

            GRB_TRY (CFL_mxm(M2_rule, reach_matrices[bin_rule.prod_B], M_rule, false, true, optimizations));

            // Keep only the new pairs, so the nvals of a lazy reach_matrices counts no duplicates
            GRB_TRY (CFL_rsub(M2_rule, reach_matrices[bin_rule.nonterm], optimizations));
            GRB_TRY (CFL_wise(reach_matrices[bin_rule.nonterm], reach_matrices[bin_rule.nonterm], M2_rule, false, optimizations));

            GRB_TRY (CFL_wise(src_reach_matrices[bin_rule.prod_A], src_reach_matrices[bin_rule.prod_A], src_reach_matrices[bin_rule.nonterm], false, optimizations));
            GRB_TRY (CFL_wise(src_reach_matrices[bin_rule.prod_B], src_reach_matrices[bin_rule.prod_B], A, false, optimizations));
        }

        // Rule [Variable -> Variable]: the paths of the produced symbol from the sources
        for (GrB_Index i = 0; i < unit_rules_count; i++) {
            LAGraph_rule_EWCNF unit_rule = new_rules[unit_rules[i]];

            CFL_Matrix *M2_rule = reach_matrices[unit_rule.nonterm]->block_type == CELL ? M2 : M2_vec;

            GRB_TRY (CFL_mxm(M2_rule, reach_matrices[unit_rule.prod_A], src_reach_matrices[unit_rule.nonterm], false, true, optimizations));
            GRB_TRY (CFL_rsub(M2_rule, reach_matrices[unit_rule.nonterm], optimizations));
            GRB_TRY (CFL_wise(reach_matrices[unit_rule.nonterm], reach_matrices[unit_rule.nonterm], M2_rule, false, optimizations));

            GRB_TRY (CFL_wise(src_reach_matrices[unit_rule.prod_A], src_reach_matrices[unit_rule.prod_A], src_reach_matrices[unit_rule.nonterm], false, optimizations));
        }

        // Check if any of the matrices changed. If not, job is done
        for (GrB_Index i = 0; i < new_symbols_amount; i++) {
            GrB_Index nnz_T, nnz_TSrc;

            GRB_TRY (CFL_matrix_update(reach_matrices[i]));
            GRB_TRY (CFL_matrix_update(src_reach_matrices[i]));

            nnz_T = reach_matrices[i]->nvals;
            nnz_TSrc = src_reach_matrices[i]->nvals;

            changed = changed || (nnzs_T[i] != nnz_T);
            changed = changed || (nnzs_TSrc[i] != nnz_TSrc);

            nnzs_T[i] = nnz_T;
            nnzs_TSrc[i] = nnz_TSrc;
        }
    }

    GRB_TRY (CFL_mxm(MSrc2, reach_matrices[new_S], MSrc, false, true, optimizations));

    // Get outputs matrix
    if (MSrc2->base_matrices_count == 0) {
        GRB_TRY (GrB_Matrix_dup (output, MSrc2->base));
    } else {
        // LCOV_EXCL_START - unreachable: MSrc2 is created non-lazy
        // (CFL_matrix_create), the lazy path of CFL_mxm always materializes
        // into a non-lazy accumulator, and matrix_dup_lazy routes a non-lazy
        // input through matrix_dup_empty, so MSrc2 always ends with
        // base_matrices_count == 0. Kept for robustness against future
        // changes to the lazy machinery.
        CFL_Matrix *res = NULL;
        GRB_TRY (CFL_matrix_to_base(&res, MSrc2, optimizations));
        GrB_Info info = GrB_Matrix_dup (output, res->base);
        // res is not covered by LG_FREE_WORK; release it before the cleanup.
        CFL_matrix_free(&res);
        if (info < GrB_SUCCESS) {
            LG_FREE_ALL;
            return info;
        }
        // LCOV_EXCL_STOP
    }

    LG_FREE_ALL;
    return GrB_SUCCESS;
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}
