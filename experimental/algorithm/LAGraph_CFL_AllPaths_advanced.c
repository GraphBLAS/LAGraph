//------------------------------------------------------------------------------
// LAGraph_CFL_AllPaths_advanced: Context-Free Language All Paths Algorithm
// (advanced, two-phase variant)
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Daniil Litvyakov, Nizhny Novgorod State University;
// Ilhom Kombaev, Semyon Grigorev, St. Petersburg State
// University.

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

//------------------------------------------------------------------------------
// Algorithm overview
//
// Two-phase variant of the all-paths CFPQ algorithm. Phase 1 (this file)
// computes, for every symbol, the closed Boolean reachability matrix with
// LAGraph_CFL_reachability_advanced (nonterminals) or uses the raw adjacency
// matrix (terminals). Phase 2 (the main loop below) decorates these closed
// relations with the intermediate-vertex data:
//   - terminal rule nt -> a:  all_paths[nt] |= adj[a] (each edge becomes a
//     path with no intermediate vertices);
//   - epsilon rule nt -> eps: all_paths[nt] |= I (the identity: a path from
//     a vertex to itself);
//   - binary rule nt -> AB:   all_paths[nt] |= reach[A] * reach[B] under the
//     AllPaths semiring: for every split vertex k, the A-path i -> k and the
//     B-path k -> j are concatenated into the nt-path i -> j.
// Because the phase-1 matrices are closed and fixed for the duration of
// phase 2, a single pass over the rules suffices (no fixpoint).
//
// Each output entry is an AllPathsElem: the sorted list of intermediate
// vertices of the paths between the pair (for a single path, the one middle
// vertex; for several, the array of middle vertices).
//
// Example:
//
// Graph:          0 --a--> 1 --b--> 2
// Grammar:        S -> aB | a,  B -> b | eps
// outputs[S] = { (0, 1) via "a", (0, 2) via "ab" (intermediate vertex 1) }.
//
//------------------------------------------------------------------------------

#define LG_FREE_WORK \
{ \
    if (outputs_reachability != NULL) { \
        for (GrB_Index i = 0; i < symbols_amount; i++) { \
            GrB_free (&outputs_reachability[i]); \
        } \
    } \
    LAGraph_Free ((void **)&outputs_reachability, NULL); \
    LAGraph_Free ((void **)&reachability_matrices, NULL); \
    LAGraph_Free ((void **)&all_paths_matrices, NULL); \
    GrB_free (&false_scalar); \
    GrB_free (&identity_matrix); \
    LAGraph_Free ((void **)&t_empty_flags, NULL); \
    LAGraph_Free ((void **)&nonterm_symbols, NULL); \
    LAGraph_CFL_free_rule_arrays (&eps_rules, &term_rules, &bin_rules); \
    LAGraph_Free ((void **)&new_rules, NULL); \
    free_AllPaths_algebra (&AllPaths_add, &AllPaths_monoid, &IAllPaths_mult, \
        &AllPaths_mult, &AllPaths_semiring, &AllPaths_set, &Theta, \
        &bottom_scalar); \
}

// On error the function releases the element type it created (GrB_free
// nulls the handle); on success the caller owns it. The type is freed last
// because it must outlive the matrices and operators.
#define LG_FREE_ALL \
{ \
    LG_FREE_WORK; \
    GrB_free (all_paths_ptr_t); \
}

#include "LAGraph_CFL_AllPaths_common.h"
#include "LG_internal.h"
#include "LAGraph_CFL_common.h"
#include <LAGraphX.h>
#include "LAGraph_CFL_EWCNF_expand.h"

// The AllPathsElem element algebra (merge/insert/add/mult/set and the
// matrix cleanup) and the UDT-operator string templates are shared with the
// WCNF variant in LAGraph_CFL_AllPaths_common.h/.c.

// See the documentation in LAGraphX.h for details.
GrB_Info LAGraph_CFL_AllPaths_advanced(
    GrB_Matrix *outputs,
    GrB_Type *all_paths_ptr_t,
    const GrB_Matrix *adj_matrices,
    GrB_Index symbols_amount,
    const LAGraph_rule_EWCNF *rules,
    GrB_Index rules_count,
    uint8_t optimizations,
    char *msg
)
{
    LG_CLEAR_MSG;

    GrB_Type AllPaths_type = NULL;

    GrB_Matrix* all_paths_matrices = NULL;
    GrB_Scalar false_scalar = NULL;
    GrB_Matrix* outputs_reachability = NULL;
    GrB_Matrix* reachability_matrices = NULL;
    bool* t_empty_flags = NULL;
    bool* nonterm_symbols = NULL;
    LAGraph_rule_EWCNF* new_rules = NULL;
    GrB_Index new_rules_count = 0;
    GrB_Index* eps_rules = NULL, eps_rules_count = 0;
    GrB_Index* term_rules = NULL, term_rules_count = 0;
    GrB_Index* bin_rules = NULL, bin_rules_count = 0;
    GrB_Matrix identity_matrix = NULL;

#if LAGRAPH_SUITESPARSE
    GrB_BinaryOp AllPaths_add = NULL;
    GrB_Monoid AllPaths_monoid = NULL;
    GxB_IndexBinaryOp IAllPaths_mult = NULL;
    GrB_BinaryOp AllPaths_mult = NULL;
    GrB_Semiring AllPaths_semiring = NULL;
    GrB_BinaryOp AllPaths_set = NULL;
    GrB_Scalar Theta = NULL;
    GrB_Scalar bottom_scalar = NULL;

    // Validate the inputs before building the algebra (fail fast; the type
    // is not created if the inputs are bad).
    LG_ASSERT_MSG (symbols_amount > 0, GrB_INVALID_VALUE,
                  "The number of symbols must be greater than zero.");
    LG_ASSERT_MSG (rules_count > 0, GrB_INVALID_VALUE,
                  "The number of rules must be greater than zero.");
    LG_ASSERT_MSG (outputs != NULL, GrB_NULL_POINTER, "The outputs array cannot be null.");

    // Build the shared AllPaths element algebra (UDT type, scalars, and the
    // add / monoid / mult / semiring / set operators). The two-phase variant
    // always uses the postprocessing multiplication operator.
    GRB_TRY (build_AllPaths_algebra (false, all_paths_ptr_t, &AllPaths_add,
        &AllPaths_monoid, &IAllPaths_mult, &AllPaths_mult, &AllPaths_semiring,
        &AllPaths_set, &Theta, &bottom_scalar));
    AllPaths_type = *all_paths_ptr_t;

    LG_TRY (LAGraph_Calloc ((void **)&outputs_reachability, symbols_amount, sizeof (GrB_Matrix), msg));
    LG_TRY (LAGraph_CFL_reachability_advanced (outputs_reachability, adj_matrices, symbols_amount, rules, rules_count, optimizations, msg));

    int32_t format;
    GRB_TRY (GrB_get (adj_matrices[0], &format, GrB_STORAGE_ORIENTATION_HINT));

    LG_TRY (LAGraph_Calloc ((void **)&reachability_matrices, symbols_amount, sizeof (GrB_Matrix), msg));
    for (GrB_Index i = 0; i < symbols_amount; i++) {
        reachability_matrices[i] = outputs_reachability[i] != NULL ? outputs_reachability[i] : adj_matrices[i];
        if (outputs_reachability[i] != NULL) {
            GRB_TRY (GrB_set (outputs_reachability[i], format,
                            GrB_STORAGE_ORIENTATION_HINT));
        }
    }

    LG_TRY (LAGraph_CFL_EWCNF_explode_rules (rules, rules_count, &new_rules, &new_rules_count, msg));

    // Only nonterminals (symbols on the left side of at least one rule) get
    // an output matrix; the other slots stay NULL (see the output contract
    // in LAGraphX.h). The exploded rules cover the full LHS set, including
    // the instances of indexed rule families.
    LG_TRY (LAGraph_Calloc ((void **)&nonterm_symbols, symbols_amount, sizeof (bool), msg));
    for (GrB_Index i = 0; i < new_rules_count; i++) {
        nonterm_symbols[new_rules[i].nonterm] = true;
    }

    LG_TRY (LAGraph_Calloc ((void **)&all_paths_matrices, symbols_amount, sizeof (GrB_Matrix), msg));
    GRB_TRY (GrB_Scalar_new (&false_scalar, GrB_BOOL));
    GRB_TRY (GrB_Scalar_setElement_BOOL (false_scalar, false));
    LG_TRY (LAGraph_Calloc ((void **)&t_empty_flags, symbols_amount, sizeof (bool), msg));

    GrB_Index n;
    bool found_n = false;
    for (GrB_Index i = 0; i < symbols_amount; i++) {
        if (adj_matrices[i] != NULL) {
            GRB_TRY (GrB_Matrix_ncols (&n, adj_matrices[i]));
            found_n = true;
            break;
        }
    }
    if (!found_n) { n = 0; }

    for (GrB_Index i = 0; i < symbols_amount; i++) {
        // The flag means "the reachability of symbol i is presumed empty".
        // It starts true for every symbol -- terminals included, although
        // they get no all-paths matrix -- because the bin-rule loop also
        // uses it to skip multiplications with an empty operand (which
        // contribute nothing). The nvals scan below clears the flag for
        // every symbol whose reachability is non-empty.
        t_empty_flags[i] = true;
        if (!nonterm_symbols[i]) {
            continue;
        }
        GRB_TRY (GrB_Matrix_new (&all_paths_matrices[i], AllPaths_type, n, n));
    }

    LG_TRY (LAGraph_CFL_alloc_rule_arrays (&eps_rules, &term_rules, &bin_rules, new_rules_count, msg));

    LAGraph_CFL_classify_rules_ewcnf (eps_rules, &eps_rules_count, term_rules, &term_rules_count,
                                      bin_rules, &bin_rules_count, new_rules, new_rules_count);

    for (GrB_Index i = 0; i < term_rules_count; i++) {
        LAGraph_rule_EWCNF term_rule = new_rules[term_rules[i]];
        if (adj_matrices[term_rule.prod_A] == NULL) continue;

        GrB_Index adj_matrix_nnz = 0;
        GRB_TRY (GrB_Matrix_nvals (&adj_matrix_nnz, adj_matrices[term_rule.prod_A]));
        if (adj_matrix_nnz == 0) continue;

        // Accumulate with add once all_paths_matrices is non-empty: the
        // init_path index-op is invoked over the union of the sparsity
        // patterns, and at positions where all_paths_matrices already has an
        // entry but this rule's edge does not exist it would otherwise
        // overwrite the existing entry (see CFL_reachability_core).
        GrB_BinaryOp acc_op = t_empty_flags[term_rule.nonterm] ? GrB_NULL : AllPaths_add;
        LAGraph_CFL_seed_unit_rule (all_paths_matrices[term_rule.nonterm], acc_op,
            AllPaths_set, bottom_scalar, adj_matrices[term_rule.prod_A],
            false_scalar);
        t_empty_flags[term_rule.nonterm] = false;
    }

    if (eps_rules_count > 0) {
        GRB_TRY (LAGraph_CFL_identity_matrix (&identity_matrix, n));

        for (GrB_Index i = 0; i < eps_rules_count; i++) {
            LAGraph_rule_EWCNF eps_rule = new_rules[eps_rules[i]];
            LAGraph_CFL_seed_unit_rule (all_paths_matrices[eps_rule.nonterm],
                GrB_NULL, AllPaths_set, bottom_scalar, identity_matrix,
                false_scalar);
            t_empty_flags[eps_rule.nonterm] = false;
        }
        GrB_free (&identity_matrix);
    }

    for (GrB_Index i = 0; i < symbols_amount; i++) {
        GrB_Index temp_nvals = 0;
        GRB_TRY (GrB_Matrix_nvals (&temp_nvals, reachability_matrices[i]));
        if (temp_nvals != 0) {
            t_empty_flags[i] = false;
        }
    }

    // Single pass over the binary rules: the inputs reachability_matrices
    // are precomputed and fixed for the duration of this loop (closed
    // Boolean reachability for nonterminals, raw adjacency for terminals),
    // so no fixpoint iteration is needed. Each rule nt -> AB contributes, in
    // one multiplication under the AllPaths semiring, every (i, j) pair with
    // an A-path i -> k and a B-path k -> j for all split vertices k; the
    // contributions of different rules are accumulated with AllPaths_add.
    for (GrB_Index i = 0; i < bin_rules_count; i++) {
        LAGraph_rule_EWCNF bin_rule = new_rules[bin_rules[i]];

        if (t_empty_flags[bin_rule.prod_A] || t_empty_flags[bin_rule.prod_B]) continue;

        GrB_BinaryOp acc_op = t_empty_flags[bin_rule.nonterm] ? GrB_NULL : AllPaths_add;
        GRB_TRY (GrB_mxm (
            all_paths_matrices[bin_rule.nonterm], GrB_NULL, acc_op,
            AllPaths_semiring, reachability_matrices[bin_rule.prod_A],
            reachability_matrices[bin_rule.prod_B],
            GrB_NULL
        ));
    }

    // All waits precede all transfers, so a wait failure does not leave the
    // outputs array partially populated.
    for (GrB_Index i = 0; i < symbols_amount; i++) {
        if (all_paths_matrices[i] != NULL) {
            GRB_TRY (GrB_Matrix_wait (all_paths_matrices[i], GrB_MATERIALIZE));
        }
    }
    for (GrB_Index i = 0; i < symbols_amount; i++) {
        outputs[i] = all_paths_matrices[i];
    }

    LG_FREE_WORK;
    return GrB_SUCCESS;
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}

// See the documentation in LAGraphX.h for details.
GrB_Info LAGraph_CFL_AllPaths_advanced_free_outputs(GrB_Matrix* outputs, GrB_Index symbols_amount, GrB_Type* all_paths_ptr_t)
{
#if LAGRAPH_SUITESPARSE
    if (outputs) {
        for (GrB_Index i = 0; i < symbols_amount; i++) {
            if (outputs[i] == NULL)
                continue;
            free_AllPaths_matrix(&outputs[i]);
            outputs[i] = NULL;
        }
        LAGraph_Free ((void **)&outputs, NULL);
    }
    GrB_free (all_paths_ptr_t);
    return GrB_SUCCESS;
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}
