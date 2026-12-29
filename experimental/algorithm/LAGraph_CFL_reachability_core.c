//------------------------------------------------------------------------------
// LAGraph_CFL_reachability_core: Core Context-Free Path Querying Matrix-Based Algorithm
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Ekaterina Tenyaeva, Ilhom Kombaev,
// Semyon Grigorev, St. Petersburg State University.

//------------------------------------------------------------------------------

// Code is based on the matrix-based CFPQ algorithm described in the
// following dissertation: * Rustam Azimov, "Context-Free Path Querying
// Using Linear Algebra", Saint Petersburg State University, 2022, URL:
// https://disser.spbu.ru/files/2022/disser_azimov.pdf

#define LG_FREE_WORK                                                                     \
    {                                                                                    \
        LAGraph_Free ((void **)&nnzs, NULL);                                              \
        LAGraph_Free ((void **)&nonterm_matrices, NULL);                                  \
        LAGraph_Free ((void **)&t_empty_flags, NULL);                                     \
        LAGraph_CFL_free_rule_arrays (&eps_rules, &term_rules, &bin_rules);               \
    }

#define LG_FREE_ALL                                                                      \
    {                                                                                    \
        if (nonterm_matrices != NULL) {                                                  \
            for (GrB_Index i = 0; i < nonterms_count; i++) {                               \
                GrB_free (&nonterm_matrices[i]);                                          \
            }                                                                            \
        }                                                                                \
                                                                                         \
        LG_FREE_WORK;                                                                    \
    }

#include "LAGraph_CFL_reachability_internal.h"
#include "LG_internal.h"
#include "LAGraph_CFL_inner_try.h"
#include "LAGraph_CFL_common.h"
#include <LAGraphX.h>

// SEED_UNIT_RULE: seed one unit rule (A -> t or A -> eps) into the
// nonterminal matrix. Shared by the terminal and epsilon seeding loops in
// LAGraph_CFL_reachability_setup_seeded.
//
// init_path is invoked over the UNION of the patterns of the nonterminal
// matrix and the source matrix. At positions where the nonterminal matrix
// already has an entry but the source has none, the op would write the bottom
// value; accumulating with the semiring's add keeps the existing entry (bottom
// is the additive identity). Hence acc_op is GrB_NULL while the matrix is still
// empty and the semiring's add once it holds entries, so a nonterminal with
// several unit rules does not lose the entries of the rules seeded earlier.
// After seeding, the nonterminal is marked non-empty.
//
// The macro is agnostic to the rule type: it only reads rule.nonterm, which
// both LAGraph_rule_WCNF and LAGraph_rule_EWCNF provide, so the same body works
// over either. The source matrix (the terminal adjacency matrix or the identity
// matrix) is supplied by the caller.
#define SEED_UNIT_RULE(rule, src_matrix)                                      \
    {                                                                         \
        GrB_BinaryOp acc_op =                                                 \
            t_empty_flags [(rule).nonterm] ? GrB_NULL : semiring->add;        \
        LAGraph_CFL_seed_unit_rule (nonterm_matrices [(rule).nonterm], acc_op,\
            semiring->init_path, semiring->bottom_scalar, (src_matrix),       \
            false_scalar);                                                    \
        t_empty_flags [(rule).nonterm] = false;                               \
    }

// LAGraph_CFL_reachability_setup_seeded: shared WCNF setup for LAGraph_CFL_reachability_core and
// LAGraph_CFL_AllPaths (mode 0).
//
// Creates the per-nonterminal result matrices, classifies the rules, and seeds
// the terminal and epsilon rules into the matrices. See
// LAGraph_CFL_reachability_internal.h for the full contract.
GrB_Info LAGraph_CFL_reachability_setup_seeded(
    GrB_Matrix *nonterm_matrices,
    bool *t_empty_flags,
    GrB_Index *eps_rules, GrB_Index *eps_rules_count,
    GrB_Index *term_rules, GrB_Index *term_rules_count,
    GrB_Index *bin_rules, GrB_Index *bin_rules_count,
    const GrB_Matrix *adj_matrices,
    GrB_Index terms_count,
    GrB_Index nonterms_count,
    const LAGraph_rule_WCNF *rules,
    GrB_Index rules_count,
    const CFL_Semiring *semiring,
    char *msg)
{
#if LAGRAPH_SUITESPARSE
    GrB_Scalar false_scalar = NULL;
    GrB_Matrix identity_matrix = NULL;
    GrB_Index n = 0;

// Frees the helper's own temporaries. The caller-owned arrays
// (nonterm_matrices, t_empty_flags, rule-index arrays, including any
// partially created nonterm_matrices[i] matrices) are freed by the caller.
#undef FREE_INNER
#define FREE_INNER()                                                                     \
    {                                                                                    \
        GrB_free (&false_scalar);                                                         \
        GrB_free (&identity_matrix);                                                      \
    }

    TRY_INNER (GrB_Scalar_new (&false_scalar, GrB_BOOL));
    TRY_INNER (GrB_Scalar_setElement_BOOL (false_scalar, false));
    TRY_INNER (GrB_Matrix_ncols (&n, adj_matrices[0]));

    // Create nonterms matrices
    for (GrB_Index i = 0; i < nonterms_count; i++) {
        TRY_INNER (GrB_Matrix_new (&nonterm_matrices[i], semiring->type, n, n));
        t_empty_flags[i] = true;
    }

    LAGraph_CFL_classify_rules (eps_rules, eps_rules_count, term_rules, term_rules_count,
                               bin_rules, bin_rules_count, rules, rules_count);

    // Rule [Variable -> term]
    for (GrB_Index i = 0; i < *term_rules_count; i++) {
        LAGraph_rule_WCNF term_rule = rules[term_rules[i]];
        GrB_Index adj_matrix_nnz = 0;
        TRY_INNER (GrB_Matrix_nvals (&adj_matrix_nnz, adj_matrices[term_rule.prod_A]));

        if (adj_matrix_nnz == 0) {
            continue;
        }
        SEED_UNIT_RULE (term_rule, adj_matrices[term_rule.prod_A]);
    }

    TRY_INNER (LAGraph_CFL_identity_matrix (&identity_matrix, n));

    // Rule [Variable -> eps]
    for (GrB_Index i = 0; i < *eps_rules_count; i++) {
        LAGraph_rule_WCNF eps_rule = rules[eps_rules[i]];
        SEED_UNIT_RULE (eps_rule, identity_matrix);
    }

    FREE_INNER();
    return GrB_SUCCESS;
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}

// See the documentation in LAGraph_CFL_reachability_internal.h for details.
GrB_Info LAGraph_CFL_reachability_core(
    // Output
    GrB_Matrix
        *outputs, // Array of matrices containing results.
                  // The size of the array must be equal to nonterms_count.
                  //
                  // outputs[k]: (i, j) contains a corresponding semiring value if and
                  // only if there is a path from node i to node j whose edge labels form
                  // a word derivable from the non-terminal 'k' of the specified CFG.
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
    const CFL_Semiring *semiring,   // The algebraic structure that defines operations on
                                    // matrices for a specific problem
    char *msg                       // Message string for error reporting.
) {

#if LAGRAPH_SUITESPARSE
    // Declare workspace and clear the msg string, if not NULL
    GrB_Matrix *nonterm_matrices = NULL;
    bool *t_empty_flags = NULL; // t_empty_flags[i] == true <=> nonterm_matrices[i] is empty
    GrB_Index *nnzs = NULL;
    LG_CLEAR_MSG;

    // Arrays for processing rules
    GrB_Index *eps_rules = NULL, eps_rules_count = 0;   // [Variable -> eps]
    GrB_Index *term_rules = NULL, term_rules_count = 0; // [Variable -> term]
    GrB_Index *bin_rules = NULL, bin_rules_count = 0;   // [Variable -> AB]

    // Validate before allocating: bad inputs fail without leaving workspace
    // to clean up.
    LG_TRY (LAGraph_CFL_check_base_inputs (adj_matrices, terms_count, nonterms_count,
                                         rules, rules_count, msg));
    LG_ASSERT_MSG (outputs != NULL, GrB_NULL_POINTER, "The outputs array cannot be null.");
    LG_ASSERT_MSG (semiring != NULL, GrB_NULL_POINTER, "The semiring cannot be null.");

    LG_TRY (LAGraph_Calloc ((void **)&nonterm_matrices, nonterms_count, sizeof (GrB_Matrix), msg));
    LG_TRY (LAGraph_Calloc ((void **)&t_empty_flags, nonterms_count, sizeof (bool), msg));
    LG_TRY (LAGraph_CFL_alloc_rule_arrays (&eps_rules, &term_rules, &bin_rules, rules_count, msg));

    LG_TRY (LAGraph_CFL_reachability_setup_seeded (nonterm_matrices, t_empty_flags,
                                         eps_rules, &eps_rules_count,
                                         term_rules, &term_rules_count,
                                         bin_rules, &bin_rules_count,
                                         adj_matrices, terms_count, nonterms_count,
                                         rules, rules_count, semiring, msg));

    // Rule [Variable -> Variable1 Variable2]
    //
    // Convergence is detected by semiring->get_nvals: a sweep that leaves every
    // result matrix's get_nvals value unchanged is the last one. For the
    // min-height PathIndex semiring (used by LAGraph_CFL_single_path, where
    // get_nvals is GrB_Matrix_nvals) this is sound, because every entry is
    // created exactly once, at its minimum derivation height, and is never
    // updated afterwards:
    //
    //   Claim (induction on sweeps; sweep 0 is the terminal/epsilon seeding):
    //   at the end of sweep t, an entry (N, i, j) exists iff some derivation of
    //   height <= t+1 yields a path from i to j, and its stored value is the
    //   minimum height among such derivations.
    //     - Base: seeding creates exactly the height-1 entries, valued 1.
    //     - Step: a binary-rule candidate for split k is
    //       max(val(A, i, k), val(B, k, j)) + 1, the minimum height of a
    //       derivation whose two subtrees have height <= t+1; combining it with
    //       the previous value under the min-addition yields exactly the
    //       minimum over derivations of height <= t+2.
    //
    //   Consequence: an entry first created in sweep t stores a value <= t+1,
    //   while every derivation not yet reflected has height >= t+2, so the
    //   first-creation value is the global minimum. Later candidates are the
    //   heights of real derivations and can only be larger, so no value update
    //   ever occurs. The loop therefore stops precisely when no pair has its
    //   global minimum at the next height bound, and since values never change
    //   after creation, nnz-based change detection cannot miss an update.
    //
    // Cross-checked against a brute-force oracle in
    // test_CFL_single_path_convergence.c.
    LG_TRY (LAGraph_Calloc ((void **)&nnzs, nonterms_count, sizeof (GrB_Index), msg));
    bool changed = true;
    while (changed) {
        changed = false;
        for (GrB_Index i = 0; i < bin_rules_count; i++) {
            LAGraph_rule_WCNF bin_rule = rules[bin_rules[i]];

            // If one of matrices is empty then their product will be empty
            if (t_empty_flags[bin_rule.prod_A] || t_empty_flags[bin_rule.prod_B]) {
                continue;
            }

            GrB_BinaryOp acc_op =
                t_empty_flags[bin_rule.nonterm] ? GrB_NULL : semiring->add;
            GRB_TRY (GrB_mxm (nonterm_matrices[bin_rule.nonterm], GrB_NULL, acc_op,
                            semiring->semiring, nonterm_matrices[bin_rule.prod_A],
                            nonterm_matrices[bin_rule.prod_B], GrB_NULL));

            GrB_Index new_nnz;
            GRB_TRY (semiring->get_nvals(&new_nnz, nonterm_matrices[bin_rule.nonterm],
                                        semiring->context));
            if (new_nnz != 0) {
                t_empty_flags[bin_rule.nonterm] = false;
            }

            changed = changed || (nnzs[bin_rule.nonterm] != new_nnz);
            nnzs[bin_rule.nonterm] = new_nnz;
        }
    }

    for (GrB_Index i = 0; i < nonterms_count; i++) {
        outputs[i] = nonterm_matrices[i];
    }

    LG_FREE_WORK;
    return GrB_SUCCESS;
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}