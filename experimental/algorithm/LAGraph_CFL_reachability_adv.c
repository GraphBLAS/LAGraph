//------------------------------------------------------------------------------
// LAGraph_CFL_reachability_advanced: Context-Free Language Reachability
// Matrix-Based Algorithm
// ------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Ilhom Kombaev, Semyon Grigorev,
// St. Petersburg State University; Aleksey Churkin, Moscow
// Institute of Physics and Technology.

//------------------------------------------------------------------------------

// Code is based on the matrix-based CFPQ algorithm described in the
// following dissertation: * Rustam Azimov, "Context-Free Path Querying
// Using Linear Algebra", Saint Petersburg State University, 2022, URL:
// https://disser.spbu.ru/files/2022/disser_azimov.pdf
// The optimized matrix operations are from:
// * Ilia Muravev, Semyon Grigorev, "FastMatrixCFPQ: an efficient
// linear-algebra-based approach to CFL-reachability", International Journal
// on Software Tools for Technology Transfer, 2026, URL:
// https://link.springer.com/article/10.1007/s10009-026-00864-y

#define LG_FREE_WORK                                                                     \
    {                                                                                    \
        CFL_matrix_free(&iden);                                                          \
        GrB_free (&identity_matrix);                                                      \
        GrB_free (&new_adj_matrix);                                                       \
        LAGraph_Free ((void **)&to_new_symbols_map, NULL);                                \
        LAGraph_Free ((void **)&new_rules, NULL);                                         \
        LAGraph_Free ((void **)&used_symbols, NULL);                                      \
        LAGraph_Free ((void **)&nonterm_symbols, NULL);                                   \
        LAGraph_Free ((void **)&active_symbols, NULL);                                    \
        LAGraph_CFL_free_rule_arrays (&eps_rules, &term_rules, &bin_rules);               \
        for (GrB_Index i = 0; i < new_symbols_amount; i++) {                                \
            if (temp_matrices != NULL)                                                  \
                CFL_matrix_free(&temp_matrices[i]);                                      \
            if (delta_matrices != NULL)                                                 \
                CFL_matrix_free(&delta_matrices[i]);                                     \
            if (matrices != NULL)                                                       \
                CFL_matrix_free(&matrices[i]);                                           \
            if (new_adj_matrices != NULL && new_adj_matrices != adj_matrices) {         \
                GrB_free (&new_adj_matrices[i]);                                          \
            }                                                                            \
        }                                                                                \
        if (new_adj_matrices != adj_matrices) {                                          \
            LAGraph_Free ((void **)&new_adj_matrices, NULL);                              \
        }                                                                                \
        LAGraph_Free ((void **)&delta_matrices, NULL);                                    \
        LAGraph_Free ((void **)&matrices, NULL);                                          \
        LAGraph_Free ((void **)&temp_matrices, NULL);                                     \
    }

#define LG_FREE_ALL                                                                      \
    {                                                                                    \
        LG_FREE_WORK;                                                                    \
        if (outputs_initialized) {                                                       \
            for (GrB_Index k = 0; k < symbols_amount; k++) {                                \
                GrB_free (&outputs[k]);                                                   \
            }                                                                            \
        }                                                                                \
    }

#include "LAGraph_CFL_EWCNF_expand.h"
#include "LAGraph_CFL_optimized_matrix_opt.h"
#include "LG_internal.h"
#include <LAGraphX.h>
#include "LAGraph_CFL_inner_try.h"
#include "LAGraph_CFL_msg.h"
#include "LAGraph_CFL_common.h"

// Like GRB_TRY, but also records the current iteration and rule index in msg
// for diagnostics. Must be used inside the fixed-point loop, where iteration
// and i are in scope.
#define TRY_I(GrB_method)                                                                \
    {                                                                                    \
        GrB_Info LG_GrB_Info = GrB_method;                                               \
        if (LG_GrB_Info < GrB_SUCCESS) {                                                 \
            LAGraph_CFL_add_to_msg (msg, &msg_len, __FILE__, __LINE__,                                   \
                " (iteration %" PRIu64 ", i %" PRIu64 ")", iteration, i);                                \
            GRB_CATCH (LG_GrB_Info);                                                      \
        }                                                                                \
    }

// See the documentation in LAGraphX.h for details.
GrB_Info LAGraph_CFL_reachability_advanced(
    // Output
    GrB_Matrix *outputs, // Array of matrices containing results.
                         // The size of the array must be equal to the count
                         // of symbols (symbols_amount).
                         //
                         // Each matrix is square, with size equal to the number of
                         // vertices in the graph. Matrices are allocated by this
                         // method, the caller must free them.
                         //
                         // outputs[k]: (i, j) = true if and only if there is a path
                         // from node i to node j whose edge labels form a word
                         // derivable from the nonterminal 'k' of the specified CFG.
                         //
                         // Note: outputs[t] is NULL if the symbol 't' is not a
                         // nonterminal, i.e. it is not on the left side of any rule
                         // (terminals and symbols unused by rules).
    // Input
    const GrB_Matrix *adj_matrices, // Array of adjacency matrices representing the graph.
                                    // The length of this array is equal to the count of
                                    // symbols (symbols_amount).
                                    //
                                    // Each matrix is square, with size equal to the
                                    // number of vertices in the graph.
                                    //
                                    // adj_matrices[i]: (i, j) == 1 if and only if there
                                    // is an edge between nodes i and j with the label of
                                    // the symbol corresponding to index 'i' (where i is
                                    // in the range [0, symbols_amount - 1]).
                                    //
                                    // Note: adj_matrices[N], where N is the index of a
                                    // nonterminal, must be initialized as an empty square
                                    // matrix of the same size as the other adjacency
                                    // matrices (the number of vertices).
    GrB_Index symbols_amount,          // Count of terminal and nonterminals
    const LAGraph_rule_EWCNF *rules, // The rules of the CFG.
    GrB_Index rules_count,              // The total number of rules in the CFG.
    uint8_t optimizations,            // Optimizations flags
    char *msg                        // Message string for error reporting.
) {
    // Declare workspace and clear the msg string, if not NULL
    CFL_Matrix **delta_matrices = NULL, **matrices = NULL, **temp_matrices = NULL;
    CFL_Matrix *iden = NULL;
    GrB_Matrix identity_matrix = NULL;
    GrB_Matrix new_adj_matrix = NULL;

    // for LAGRAPH_CFL_OPT_BLOCK optimization
    GrB_Index new_symbols_amount = 0;
    GrB_Matrix *new_adj_matrices = NULL;
    LAGraph_rule_EWCNF *new_rules = NULL;
    GrB_Index new_rules_count = 0;
    CFL_Symbol *to_new_symbols_map = NULL;

    // Arrays for processing rules
    GrB_Index *eps_rules = NULL, eps_rules_count = 0;   // [Variable -> eps]
    GrB_Index *term_rules = NULL, term_rules_count = 0; // [Variable -> term]
    GrB_Index *bin_rules = NULL, bin_rules_count = 0;   // [Variable -> AB]

    // Symbols that appear in no rule never change, so the main loop skips them
    bool *used_symbols = NULL;
    // Only nonterminals (symbols on the left side of a rule) are given to the caller
    bool *nonterm_symbols = NULL;
    bool outputs_initialized = false;
    GrB_Index *active_symbols = NULL;
    GrB_Index active_symbols_count = 0;

    LG_CLEAR_MSG;
    size_t msg_len = 0; // For error formatting

    GRB_TRY (LAGraph_Calloc ((void **)&delta_matrices, symbols_amount, sizeof (CFL_Matrix *),
                       msg));
    GRB_TRY (LAGraph_Calloc ((void **)&matrices, symbols_amount, sizeof (CFL_Matrix *), msg));
    GRB_TRY (LAGraph_Calloc ((void **)&temp_matrices, symbols_amount, sizeof (CFL_Matrix *),
                       msg));

    LG_ASSERT_MSG (outputs != NULL, GrB_NULL_POINTER, "The outputs array cannot be null.");

    for (GrB_Index i = 0; i < symbols_amount; i++) {
        outputs[i] = NULL;
    }
    outputs_initialized = true;

    // Validate the graph and the EWCNF grammar through the shared strong
    // validators. check_adj_matrices also derives the vertex count n.
    GrB_Index n;
    LG_TRY (LAGraph_CFL_check_adj_matrices (adj_matrices, symbols_amount, &n, msg));
    LG_TRY (LAGraph_CFL_check_grammar_input_ewcnf (symbols_amount, rules, rules_count, msg));

    GRB_TRY (LAGraph_CFL_EWCNF_get_new_symbols_map (rules, rules_count, symbols_amount, &to_new_symbols_map,
                            &new_symbols_amount, msg, optimizations));
    GRB_TRY (LAGraph_CFL_EWCNF_get_new_adj_matrices (adj_matrices, to_new_symbols_map, new_symbols_amount,
                             &new_adj_matrices, msg, optimizations));
    GRB_TRY (LAGraph_CFL_EWCNF_get_new_rules (rules, rules_count, to_new_symbols_map, new_symbols_amount,
                      &new_rules, &new_rules_count, msg, optimizations));

    GRB_TRY (LAGraph_CFL_alloc_rule_arrays (&eps_rules, &term_rules, &bin_rules, new_rules_count, msg));

    // Process rules
    LAGraph_CFL_classify_rules_ewcnf (eps_rules, &eps_rules_count, term_rules, &term_rules_count,
                                      bin_rules, &bin_rules_count, new_rules, new_rules_count);

    // Collect symbols used by rules. An unused symbol is never read or written
    // by the algorithm, so its output is just a copy of its adjacency matrix.
    GRB_TRY (LAGraph_Calloc ((void **)&used_symbols, new_symbols_amount, sizeof (bool), msg));
    GRB_TRY (LAGraph_Calloc ((void **)&active_symbols, new_symbols_amount, sizeof (GrB_Index),
                       msg));
    GRB_TRY (LAGraph_Calloc ((void **)&nonterm_symbols, new_symbols_amount, sizeof (bool),
                       msg));

    for (GrB_Index i = 0; i < new_rules_count; i++) {
        LAGraph_rule_EWCNF rule = new_rules[i];
        used_symbols[rule.nonterm] = true;
        nonterm_symbols[rule.nonterm] = true;
        if (rule.prod_A != -1)
            used_symbols[rule.prod_A] = true;
        if (rule.prod_B != -1)
            used_symbols[rule.prod_B] = true;
    }

    for (GrB_Index i = 0; i < new_symbols_amount; i++) {
        if (used_symbols[i])
            active_symbols[active_symbols_count++] = i;
    }

    // Create symbol matrices
    for (GrB_Index k = 0; k < active_symbols_count; k++) {
        GrB_Index i = active_symbols[k];
        GrB_Index nrows;
        GRB_TRY (GrB_Matrix_nrows (&nrows, new_adj_matrices[i]));
        GrB_Index ncols;
        GRB_TRY (GrB_Matrix_ncols (&ncols, new_adj_matrices[i]));

        GRB_TRY (GrB_Matrix_dup (&new_adj_matrix, new_adj_matrices[i]));
        GRB_TRY (CFL_matrix_from_base(&delta_matrices[i], new_adj_matrix));
        new_adj_matrix = NULL; // Ownership transferred to delta_matrices[i].

        if (optimizations & LAGRAPH_CFL_OPT_LAZY) {
            GRB_TRY (CFL_matrix_create_lazy(&matrices[i], nrows, ncols));
        } else {
            GRB_TRY (CFL_matrix_create(&matrices[i], nrows, ncols));
        }

        GRB_TRY (CFL_matrix_create(&temp_matrices[i], nrows, ncols));
    }

    // Rule [Variable -> term]
    for (GrB_Index i = 0; i < term_rules_count; i++) {
        LAGraph_rule_EWCNF term_rule = new_rules[term_rules[i]];
        CFL_Matrix *nonterm_matrix = delta_matrices[term_rule.nonterm];
        CFL_Matrix *term_matrix = delta_matrices[term_rule.prod_A];

        GRB_TRY (CFL_wise(nonterm_matrix, nonterm_matrix, term_matrix, true, optimizations));
    }

    GRB_TRY (LAGraph_CFL_identity_matrix (&identity_matrix, n));
    GRB_TRY (CFL_matrix_from_base(&iden, identity_matrix));
    identity_matrix = NULL; // Ownership transferred to iden.

    // Rule [Variable -> eps]
    for (GrB_Index i = 0; i < eps_rules_count; i++) {
        LAGraph_rule_EWCNF eps_rule = new_rules[eps_rules[i]];
        CFL_Matrix *nonterm_matrix = delta_matrices[eps_rule.nonterm];

        GRB_TRY (CFL_wise(nonterm_matrix, nonterm_matrix, iden, true, optimizations));
    }

    // Rule [Variable -> Variable1 Variable2]
    bool changed = true;
    GrB_Index iteration = 0;
    while (changed) {
        iteration++;
        changed = false;

        for (GrB_Index k = 0; k < active_symbols_count; k++) {
            GrB_Index i = active_symbols[k];
            // temp_matrices are non-lazy (CFL_matrix_create), so CFL_clear
            // resets all of their storage; this avoids a free/recreate cycle
            // per active symbol per iteration.
            TRY_I (CFL_clear(temp_matrices[i], optimizations));
        }

        for (GrB_Index i = 0; i < bin_rules_count; i++) {
            LAGraph_rule_EWCNF bin_rule = new_rules[bin_rules[i]];
            CFL_Matrix *A = matrices[bin_rule.prod_A];
            CFL_Matrix *B = delta_matrices[bin_rule.prod_B];
            CFL_Matrix *C = temp_matrices[bin_rule.nonterm];

            TRY_I (CFL_mxm(C, A, B, true, false, optimizations));
        }

        for (GrB_Index k = 0; k < active_symbols_count; k++) {
            GrB_Index i = active_symbols[k];
            CFL_Matrix *A = delta_matrices[i];
            CFL_Matrix *C = matrices[i];

            TRY_I (CFL_wise(C, C, A, false, optimizations));
        }

        for (GrB_Index i = 0; i < bin_rules_count; i++) {
            LAGraph_rule_EWCNF bin_rule = new_rules[bin_rules[i]];
            CFL_Matrix *A = matrices[bin_rule.prod_B];
            CFL_Matrix *B = delta_matrices[bin_rule.prod_A];
            CFL_Matrix *C = temp_matrices[bin_rule.nonterm];

            TRY_I (CFL_mxm(C, A, B, true, true, optimizations));
        }

        // Rule [Variable -> term]
        for (GrB_Index i = 0; i < term_rules_count; i++) {
            LAGraph_rule_EWCNF term_rule = new_rules[term_rules[i]];
            CFL_Matrix *A = temp_matrices[term_rule.nonterm];
            CFL_Matrix *B = delta_matrices[term_rule.prod_A];

            TRY_I (CFL_wise(A, A, B, true, optimizations));
        }

        for (GrB_Index k = 0; k < active_symbols_count; k++) {
            GrB_Index i = active_symbols[k];
            TRY_I (CFL_dup(delta_matrices[i], temp_matrices[i], optimizations));
        }

        for (GrB_Index k = 0; k < active_symbols_count; k++) {
            GrB_Index i = active_symbols[k];
            CFL_Matrix *A = matrices[i];
            CFL_Matrix *C = delta_matrices[i];

            TRY_I (CFL_rsub(C, A, optimizations));
        }

        GrB_Index new_nnz = 0;
        for (GrB_Index k = 0; k < active_symbols_count; k++) {
            GrB_Index i = active_symbols[k];
            GRB_TRY (CFL_matrix_update(delta_matrices[i]));
            new_nnz += delta_matrices[i]->nvals;
        }

        if (new_nnz != 0) {
            changed = true;
        }
    }

    // get outputs matrices
    // Nonterminal matrices are moved to the caller, outputs of other symbols stay NULL
    for (GrB_Index i = 0; i < new_symbols_amount; i++) {
        if (!nonterm_symbols[i]) {
            continue;
        }

        CFL_Symbol sym = to_new_symbols_map[i];
        GRB_TRY (LAGraph_CFL_EWCNF_split_CFL_matrix (outputs + sym.base_index, matrices[i], optimizations));
    }

    LG_FREE_WORK;
    return GrB_SUCCESS;
}
