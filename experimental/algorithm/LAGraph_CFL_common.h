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

#ifndef LAGRAPH_CFL_COMMON_H
#define LAGRAPH_CFL_COMMON_H

#include <LAGraphX.h>

// <complex.h> (pulled in by GraphBLAS.h) defines I as the imaginary unit;
// undefine it so I can be used as an identifier, as LG_internal.h does.
#undef I

// LAGraph_CFL_identity_matrix: create the n x n Boolean identity matrix.
//
// Builds an all-true diagonal vector and converts it with GrB_Matrix_diag.
// *I must be NULL on entry; on return it owns the newly created matrix,
// which the caller must free.
GrB_Info LAGraph_CFL_identity_matrix (GrB_Matrix *I, GrB_Index n) ;

// LAGraph_CFL_nvals: generic CFL_reachability_get_nvals callback returning
// the number of entries of a matrix (emptiness decided by nnz). The context
// is unused. Used by the Boolean reachability variants (single-source and
// multiple-source) and by the single-path algorithm.
GrB_Info LAGraph_CFL_nvals (GrB_Index *nvals, const GrB_Matrix A, void *context) ;

// LAGraph_CFL_bool_semiring: fill in the Boolean reachability CFL_Semiring
// (ANY/PAIR over GrB_BOOL) shared by the single-source and multiple-source
// reachability algorithms.
//
// The bundle's bottom_scalar is created here and stored in
// semiring->bottom_scalar; the caller owns it and must free it (e.g. in
// LG_FREE_WORK). On failure semiring->bottom_scalar is NULL, so freeing it
// unconditionally is safe.
GrB_Info LAGraph_CFL_bool_semiring (CFL_Semiring *semiring, char *msg) ;

// LAGraph_CFL_alloc_rule_arrays: allocate the eps/term/bin rule-index arrays
// produced by LAGraph_CFL_classify_rules / LAGraph_CFL_classify_rules_ewcnf.
//
// Each array is sized rules_count entries. On success the three output
// pointers hold freshly allocated (zero-initialized) arrays. On failure the
// arrays allocated so far are released and all three output pointers are left
// NULL, so the caller's cleanup (LAGraph_CFL_free_rule_arrays) is safe either
// way.
GrB_Info LAGraph_CFL_alloc_rule_arrays (GrB_Index **eps_rules,
    GrB_Index **term_rules, GrB_Index **bin_rules, GrB_Index rules_count,
    char *msg) ;

// LAGraph_CFL_free_rule_arrays: release the arrays allocated by
// LAGraph_CFL_alloc_rule_arrays. Null-safe; each pointer is set to NULL.
void LAGraph_CFL_free_rule_arrays (GrB_Index **eps_rules,
    GrB_Index **term_rules, GrB_Index **bin_rules) ;

// LAGraph_CFL_find_null_matrices: scan a matrix array for NULL entries.
//
// Appends "<label> with these indexes are null: i, j, ..." to msg (comma-
// separated indexes) and returns GrB_NULL_POINTER if any entry is null,
// GrB_SUCCESS otherwise. msg_len tracks the caller's msg buffer (see
// LAGraph_CFL_add_to_msg); msg must be empty on entry.
GrB_Info LAGraph_CFL_find_null_matrices (const GrB_Matrix *matrices,
    GrB_Index count, const char *label, char *msg, size_t *msg_len) ;

#if LAGRAPH_SUITESPARSE
// LAGraph_CFL_seed_unit_rule: seed the nonterminal matrix M with the sparsity
// pattern of SRC via the init_path operator (unit-rule seeding, A -> t or
// A -> eps):
//
//     M = acc_op (M, init_path (M, SRC))     over the union of the patterns
//
// init_path is invoked over the union of the patterns of M and SRC; acc_op
// (GrB_NULL when M is empty, the semiring's add otherwise) keeps the entries
// of M at positions where SRC has no entry. bottom_scalar / false_scalar are
// the (unused) operand scalars of M and SRC.
static inline GrB_Info LAGraph_CFL_seed_unit_rule (GrB_Matrix M,
    GrB_BinaryOp acc_op, GrB_BinaryOp init_path, GrB_Scalar bottom_scalar,
    GrB_Matrix SRC, GrB_Scalar false_scalar)
{
    return GxB_eWiseUnion (M, GrB_NULL, acc_op, init_path, M, bottom_scalar,
        SRC, false_scalar, GrB_NULL);
}
#endif

#endif
