//------------------------------------------------------------------------------
// LAGraph_CFL_AllPaths: Context-Free Language All Paths Algorithm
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

#define LG_FREE_WORK \
{ \
    if (mode == LAGRAPH_CFL_ALLPATHS_MODE_POSTPROCESSING) { \
        if (outputs_reachability != NULL) { \
            for (GrB_Index i = 0; i < nonterms_count; i++) { \
                GrB_free (&outputs_reachability[i]); \
            } \
        } \
        LAGraph_Free ((void **)&outputs_reachability, NULL); \
        LAGraph_Free ((void **)&nonterm_matrices, NULL); \
        LAGraph_Free ((void **)&t_empty_flags, NULL); \
        LAGraph_CFL_free_rule_arrays (&eps_rules, &term_rules, &bin_rules); \
    } \
    free_AllPaths_algebra (&AllPaths_add, &AllPaths_monoid, &IAllPaths_mult, \
        &AllPaths_mult, &AllPaths_semiring, &AllPaths_set, &Theta, \
        &bottom_scalar); \
    GrB_free (&AllPaths_monoid_get_nvals); \
    GrB_free (&AllPaths_add_get_nvals); \
}

// Frees the per-nonterminal result matrices on error. On success they are
// transferred to outputs and freed by the caller. The element type is freed
// last (it must outlive the matrices and operators); on error the function
// releases the type it created (GrB_free nulls the handle), on success the
// caller owns it.
#define LG_FREE_ALL \
{ \
    if (nonterm_matrices != NULL) { \
        for (GrB_Index i = 0; i < nonterms_count; i++) { \
            GrB_free (&nonterm_matrices[i]); \
        } \
    } \
    LG_FREE_WORK; \
    GrB_free (all_paths_ptr_t); \
}

#include "LAGraph_CFL_msg.h"
#include "LAGraph_CFL_reachability_internal.h"
#include "LAGraph_CFL_AllPaths_common.h"
#include "LG_internal.h"
#include "LAGraph_CFL_common.h"
#include <LAGraphX.h>

// The AllPathsElem element algebra (merge/insert/add/mult/set and the
// matrix cleanup) and the UDT-operator string templates are shared with the
// two-phase variant in LAGraph_CFL_AllPaths_common.h/.c; only the CFPQ-core
// change detector remains local to this file.

//Adding the count of all internal vertices in a reduction
static void add_get_nvals_all_paths(AllPathsElem *z, const AllPathsElem *x, const AllPathsElem *y)
{
    z->n = x->n + y->n;
}

// Context for get_nvals_all_paths: the element type and the reduction
// monoid used to sum the counts of internal vertices over all entries of a
// matrix. Held by the caller (the LAGraph_CFL_AllPaths frame) and passed
// through CFL_Semiring.context, so the callback needs no global state.
typedef struct {
    GrB_Type type;
    GrB_Monoid monoid;
} AllPaths_nvals_context;

// Change detector for the AllPaths fixpoint loop (passed as CFL_Semiring.get_nvals).
//
// Unlike the PathIndex case, a plain entry count (GrB_Matrix_nvals) is NOT a
// valid change detector here: AllPathsElem elements are sets of witness paths,
// so an existing entry can grow (gain new intermediate vertices) without the
// matrix gaining a new entry. This function instead sums the per-entry path
// counts (the "n" field) over the whole matrix via a GrB_reduce, so any value
// growth is observed as a change.
//
// Cost: one full GrB_reduce per call, i.e. O(nnz) per binary rule per sweep.
// This is paid only while the fixpoint is still changing, and is the price of
// correct convergence detection for set-valued elements.
static GrB_Info get_nvals_all_paths(GrB_Index *nvals, const GrB_Matrix A, void *context)
{
    AllPaths_nvals_context *ctx = (AllPaths_nvals_context *)context;
    GrB_Scalar s = NULL;
    GrB_Scalar_new (&s, ctx->type);
    GrB_Info info = GrB_reduce (s, NULL, ctx->monoid, A, NULL);

    if (info != GrB_SUCCESS)
    {
        // LCOV_EXCL_START - a GrB_reduce failure is GraphBLAS-internal and
        // cannot be injected through the LAGraph allocator hooks.
        GrB_free (&s);
        return info;
        // LCOV_EXCL_STOP
    }

    AllPathsElem result = {0};
    info = GrB_Scalar_extractElement_UDT (&result, s);
    if (info == GrB_NO_VALUE)
    {
        result.n = 0;
    }
    else if (info != GrB_SUCCESS)
    {
        // LCOV_EXCL_START - a GrB_Scalar_extractElement_UDT error (other than
        // GrB_NO_VALUE) is GraphBLAS-internal and cannot be injected.
        GrB_free (&s);
        return info;
        // LCOV_EXCL_STOP
    }

    *nvals = result.n;
    GrB_free (&s);
    return GrB_SUCCESS;
}

// See the documentation in LAGraphX.h for details.
GrB_Info LAGraph_CFL_AllPaths(
    // Output
    GrB_Matrix *outputs, // Array of matrices containing results.
                         // The size of the array must be equal to nonterms_count.
                         // Matrix elements are ordered arrays of intermediate vertices type AllPathsElem.
                         // Before free outputs[k], you need to free arrays from all matrix elements.
                         // For all values of M from the array of the matrix element
                         // outputs[k] on the I row of the J column:
                         // There are paths from I to M by nonterminal N1 and from M to J by nonterminal N2,
                         // and A->N1 N2 where outputs[k] corresponds to nonterminal A.
                         // GrB_INDEX_MAX in the array is a special value for A->eps and A->t.
    // AllPaths type - elements of the output matrices.
    GrB_Type *all_paths_ptr_t,      // Pass a pointer to GrB_Type.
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
    GrB_Index nonterms_count,         // The total number of non-terminal symbols in the CFG.
    const LAGraph_rule_WCNF *rules, // The rules of the CFG.
    GrB_Index rules_count,            // The total number of rules in the CFG.
    uint8_t mode,                    // LAGRAPH_CFL_ALLPATHS_MODE_POSTPROCESSING (prefer)
                                    // or LAGRAPH_CFL_ALLPATHS_MODE_CORE
    char *msg                       // Message string for error reporting.
)
{
    LG_CLEAR_MSG;
    size_t msg_len = 0; // For error formatting
    GrB_Matrix* nonterm_matrices = NULL;
    GrB_Matrix* outputs_reachability = NULL;
    bool* t_empty_flags = NULL; // t_empty_flags[i] == true <=> nonterm_matrices[i] is empty
    // Arrays for processing rules
    GrB_Index* eps_rules = NULL, eps_rules_count = 0;   // [Variable -> eps]
    GrB_Index* term_rules = NULL, term_rules_count = 0; // [Variable -> term]
    GrB_Index* bin_rules = NULL, bin_rules_count = 0;   // [Variable -> AB]

#if LAGRAPH_SUITESPARSE
    // Create a semiring for the CFPQ core and postprocessing modes
    GrB_Type AllPaths_type = NULL;
    GrB_BinaryOp AllPaths_add = NULL;
    GrB_BinaryOp AllPaths_add_get_nvals = NULL;
    GrB_Monoid AllPaths_monoid = NULL;
    GrB_Monoid AllPaths_monoid_get_nvals = NULL;
    GxB_IndexBinaryOp IAllPaths_mult = NULL;
    GrB_BinaryOp AllPaths_mult = NULL;
    GrB_Semiring AllPaths_semiring = NULL;
    GrB_BinaryOp AllPaths_set = NULL;
    GrB_Scalar Theta = NULL;
    GrB_Scalar bottom_scalar = NULL;

    // Validate the mode before building the algebra (fail fast).
    if (mode != LAGRAPH_CFL_ALLPATHS_MODE_CORE &&
        mode != LAGRAPH_CFL_ALLPATHS_MODE_POSTPROCESSING) {
        LAGraph_CFL_add_to_msg (msg, &msg_len, __FILE__, __LINE__,
            "Mode must be 0(postprocessing) or 1(CFPQ Core)");
        LG_FREE_WORK;
        return GrB_INVALID_VALUE;
    }

    // Validate the outputs before building the algebra (fail fast; the type
    // is not created if the inputs are bad).
    LG_ASSERT_MSG (outputs != NULL, GrB_NULL_POINTER, "The outputs array cannot be null.");

    // Build the shared AllPaths element algebra (UDT type, scalars, and the
    // add / monoid / mult / semiring / set operators). The get_nvals reduction
    // monoid below is specific to this file's fixpoint change detector.
    GRB_TRY (build_AllPaths_algebra (mode == LAGRAPH_CFL_ALLPATHS_MODE_CORE,
        all_paths_ptr_t, &AllPaths_add, &AllPaths_monoid, &IAllPaths_mult,
        &AllPaths_mult, &AllPaths_semiring, &AllPaths_set, &Theta,
        &bottom_scalar));
    AllPaths_type = *all_paths_ptr_t;

    AllPathsElem bottom = { 0 };

    GRB_TRY (GrB_BinaryOp_new (
        &AllPaths_add_get_nvals,
        (void*)add_get_nvals_all_paths,
        AllPaths_type,
        AllPaths_type,
        AllPaths_type));

    GRB_TRY (GrB_Monoid_new_UDT (
        &AllPaths_monoid_get_nvals,
        AllPaths_add_get_nvals,
        (void*)(&bottom)));

    AllPaths_nvals_context nvals_context = {
        .type = AllPaths_type,
        .monoid = AllPaths_monoid_get_nvals };

    CFL_Semiring semiring = {
        .type = AllPaths_type,
        .semiring = AllPaths_semiring,
        .add = AllPaths_add,
        .init_path = AllPaths_set,
        .bottom_scalar = bottom_scalar,
        .get_nvals = get_nvals_all_paths,
        .context = &nvals_context };

    // CFPQ core mode
    if (mode == LAGRAPH_CFL_ALLPATHS_MODE_CORE) {
        LG_TRY (LAGraph_CFL_reachability_core (outputs, adj_matrices, terms_count, nonterms_count, rules, rules_count, &semiring, msg));
    }
    // postprocessing mode
    else if (mode == LAGRAPH_CFL_ALLPATHS_MODE_POSTPROCESSING) {
        LG_TRY (LAGraph_Calloc ((void **)&outputs_reachability, nonterms_count, sizeof (GrB_Matrix), msg));
        LG_TRY (LAGraph_CFL_reachability (outputs_reachability, adj_matrices, terms_count, \
          nonterms_count, rules, rules_count, \
          msg));

        LG_TRY (LAGraph_Calloc ((void **)&nonterm_matrices, nonterms_count, sizeof (GrB_Matrix), msg));
        LG_TRY (LAGraph_Calloc ((void **)&t_empty_flags, nonterms_count, sizeof (bool), msg));
        LG_TRY (LAGraph_CFL_alloc_rule_arrays (&eps_rules, &term_rules, &bin_rules, rules_count, msg));

        LG_TRY (LAGraph_CFL_reachability_setup_seeded (nonterm_matrices, t_empty_flags,
          eps_rules, &eps_rules_count,
          term_rules, &term_rules_count,
          bin_rules, &bin_rules_count,
          adj_matrices, terms_count, nonterms_count,
          rules, rules_count, &semiring, msg));

        // Mark non-empty matrices based on the reachability closure: a
        // nonterminal with a non-empty reachability matrix can produce paths, so
        // its result matrix must accumulate (rather than overwrite) in the
        // binary-rule pass below.
        for (GrB_Index i = 0; i < nonterms_count; i++)
        {
            GrB_Index temp_nvals = 0;
            GRB_TRY (GrB_Matrix_nvals (&temp_nvals, outputs_reachability[i]));
            if (temp_nvals != 0) {
                t_empty_flags[i] = false;
            }
        }

        // Rule [Variable -> A B]
        for (GrB_Index i = 0; i < bin_rules_count; i++)
        {
            LAGraph_rule_WCNF bin_rule = rules[bin_rules[i]];

            // If one of matrices is empty then their product will be empty
            if (t_empty_flags[bin_rule.prod_A] || t_empty_flags[bin_rule.prod_B]) continue;

            GrB_BinaryOp acc_op = t_empty_flags[bin_rule.nonterm] ? GrB_NULL : semiring.add;
            GRB_TRY (GrB_mxm (nonterm_matrices[bin_rule.nonterm], GrB_NULL, acc_op,
                semiring.semiring, outputs_reachability[bin_rule.prod_A], outputs_reachability[bin_rule.prod_B],
                GrB_NULL));
        }

        // Materialize before handing the matrices to the caller: the
        // fixpoint loop leaves them with possibly-deferred operations
        // pending, and each AllPathsElem owns a dynamically allocated
        // array that the caller will read by iterating the matrix. Waiting
        // to MATERIALIZE guarantees every element is in its final state.
        // All waits precede all transfers, so a wait failure frees the
        // matrices while they are still function-owned (LG_FREE_ALL) and
        // leaves outputs untouched.
        for (GrB_Index i = 0; i < nonterms_count; i++)
        {
            GRB_TRY (GrB_Matrix_wait (nonterm_matrices[i], GrB_MATERIALIZE));
        }
        for (GrB_Index i = 0; i < nonterms_count; i++)
        {
            outputs[i] = nonterm_matrices[i];
        }
    } // End of postprocessing mode
    LG_FREE_WORK;
    return GrB_SUCCESS;
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}

// See the documentation in LAGraphX.h for details.
GrB_Info LAGraph_CFL_AllPaths_free_outputs(GrB_Matrix* outputs, GrB_Index nonterms_count, GrB_Type* all_paths_ptr_t)
{
#if LAGRAPH_SUITESPARSE
    if (outputs) {
        for (GrB_Index i = 0; i < nonterms_count; i++) {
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
