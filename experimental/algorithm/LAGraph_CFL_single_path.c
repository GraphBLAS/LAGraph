//------------------------------------------------------------------------------
// LAGraph_CFL_single_path: Context-Free Language Single Path Algorithm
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
        GrB_free (&bottom_scalar);                                                        \
        GrB_free (&IPathIndex_set);                                                       \
        GrB_free (&IPathIndex_mult);                                                      \
        GrB_free (&PathIndex_set);                                                        \
        GrB_free (&PathIndex_mult);                                                       \
        GrB_free (&PathIndex_add);                                                        \
        GrB_free (&PathIndex_semiring);                                                   \
        GrB_free (&Theta);                                                                \
        GrB_free (&PathIndex_monoid);                                                     \
    }

// On error the function releases the element type it created (GrB_free
// nulls the handle); on success the caller owns it. The type is freed last
// because it must outlive the operators.
#define LG_FREE_ALL \
{ \
    LG_FREE_WORK; \
    GrB_free (path_index_t); \
}

#include "LG_internal.h"
#include "LAGraph_CFL_common.h"
#include "LAGraph_CFL_reachability_internal.h"
#include <LAGraphX.h>

static void add_path_index(PathIndex *z, const PathIndex *x, const PathIndex *y) {
    // If one is ⊥, then we take another.
    //
    // LCOV_EXCL on the x-is-⊥ branch: a stored PathIndex is never ⊥. Every
    // producer of a stored value yields height >= 1 (the set op writes
    // height = 1 on an existing edge; mult and add of non-⊥ values yield
    // height >= 1), and the set op produces ⊥ only at positions where the
    // accumulator already holds a real value (GxB_eWiseUnion runs over the
    // union of the patterns), which the y-is-⊥ branch below absorbs. The
    // branch is kept for the algebraic contract (⊥ must be the additive
    // identity).
    if (x->height == 0 && x->middle == 0) {
        *z = *y; // LCOV_EXCL_LINE
    } else if (y->height == 0 && y->middle == 0) {
        *z = *x;
    }
    // Take the path with the minimum height
    else if (x->height < y->height ||
             (x->height == y->height && x->middle <= y->middle)) {
        *z = *x;
    } else {
        *z = *y;
    }
}

static void mult_path_index(PathIndex *z, const PathIndex *x, GrB_Index ix, GrB_Index jx,
                     const PathIndex *y, GrB_Index iy, GrB_Index jy, const void *theta) {
    // Concatenation with ⊥ gives ⊥.
    // LCOV_EXCL on the ⊥ branch: mult is only ever called on stored values,
    // which are never ⊥ (see the invariant noted in add_path_index above).
    // Kept for the algebraic contract.
    if ((x->height == 0 && x->middle == 0) || (y->height == 0 && y->middle == 0)) {
        z->height = 0; // LCOV_EXCL_LINE
        z->middle = 0; // LCOV_EXCL_LINE
    } else {
        z->middle = jx;
        z->height = (x->height > y->height ? x->height : y->height) + 1;
    }
}

static void set_path_index(PathIndex *z, const PathIndex *x, GrB_Index ix, GrB_Index jx,
                    const bool *edge_exist, GrB_Index i_edge, GrB_Index j_edge,
                    const void *theta) {
    if (*edge_exist) {
        z->middle = ix;
        z->height = 1;
    } else {
        z->middle = 0;
        z->height = 0;
    }
}

// Layout definition of the PathIndex UDT, passed to GxB_Type_new so the
// type carries its own layout (portable across backends; the mult index-op
// defn below references PathIndex and relies on this typedef).
#define PATH_INDEX_DEFN \
"typedef struct{GrB_Index middle;GrB_Index height;}PathIndex;"

#define MULT_PATH_INDEX_DEFN                                                             \
    "void mult_path_index(                                                  \n"          \
    "    PathIndex *z,                                                      \n"          \
    "    const PathIndex *x, GrB_Index ix, GrB_Index jx,                    \n"          \
    "    const PathIndex *y, GrB_Index iy, GrB_Index jy,                    \n"          \
    "    const void *theta)                                                 \n"          \
    "{                                                                      \n"          \
    "    if ((x->height == 0 && x->middle == 0) ||                           \n"         \
    "        (y->height == 0 && y->middle == 0))                             \n"         \
    "    {                                                                  \n"          \
    "        z->height = 0;                                                 \n"          \
    "        z->middle = 0;                                                 \n"          \
    "    }                                                                  \n"          \
    "    else                                                               \n"          \
    "    {                                                                  \n"          \
    "        z->middle = jx;                                                \n"          \
    "        z->height = (x->height > y->height ?                           \n"          \
    "                     x->height : y->height) + 1;                       \n"          \
    "    }                                                                  \n"          \
    "}"

// See the documentation in LAGraphX.h for details.
GrB_Info LAGraph_CFL_single_path(
    // Output
    GrB_Matrix
        *outputs, // Array of matrices containing results.
                  // The size of the array must be equal to nonterms_count.
                  //
                  // outputs[k]: (i, j) contains a PathIndex structure if and only if
                  // there is a path from node i to node j whose edge labels form a word
                  // derivable from the non-terminal 'k' of the specified CFG.
    GrB_Type *path_index_t, // PathIndex type - elements of the output matrices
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
    // Semiring components
    GrB_BinaryOp PathIndex_add = NULL;
    GrB_Monoid PathIndex_monoid = NULL;
    GxB_IndexBinaryOp IPathIndex_mult = NULL;
    GrB_BinaryOp PathIndex_mult = NULL;
    GrB_Semiring PathIndex_semiring = NULL;
    GxB_IndexBinaryOp IPathIndex_set = NULL;
    GrB_BinaryOp PathIndex_set = NULL;
    GrB_Scalar Theta = NULL;
    GrB_Scalar bottom_scalar = NULL;

    // Release a stale type from a previous call (the caller is expected to
    // pass a NULL handle; see LAGraph_CFL_AllPaths for the same idiom).
    //
    // Ownership on error: once GxB_Type_new succeeds, *path_index_t is set and
    // is released by this function's error path (LG_FREE_ALL frees it last,
    // after the semiring objects, and nulls the handle). On success the
    // caller owns the type.
    GrB_free (path_index_t);
    GRB_TRY (GxB_Type_new (path_index_t, sizeof (PathIndex), "PathIndex", PATH_INDEX_DEFN));
    GrB_Type PathIndex_type = *path_index_t;

    // Theta cannot be NULL
    GRB_TRY (GrB_Scalar_new (&Theta, GrB_BOOL));
    GRB_TRY (GrB_Scalar_setElement_BOOL (Theta, false));

    PathIndex bottom = {0, 0};
    GRB_TRY (GrB_Scalar_new (&bottom_scalar, PathIndex_type));
    GRB_TRY (GrB_Scalar_setElement_UDT (bottom_scalar, (void *)(&bottom)));

    // Create semiring
    GRB_TRY (GrB_BinaryOp_new (&PathIndex_add, (void *)add_path_index, PathIndex_type,
                             PathIndex_type, PathIndex_type));

    GRB_TRY (GrB_Monoid_new_UDT (
        &PathIndex_monoid, PathIndex_add,
        (void *)(&bottom))); // ⊥ - neutral element for the addition operation

    GRB_TRY (GxB_IndexBinaryOp_new (&IPathIndex_mult, (void *)mult_path_index,
                                  PathIndex_type, PathIndex_type, PathIndex_type,
                                  GrB_BOOL, "mult_path_index", MULT_PATH_INDEX_DEFN));

    GRB_TRY (GxB_BinaryOp_new_IndexOp (&PathIndex_mult, IPathIndex_mult, Theta));

    GRB_TRY (GrB_Semiring_new (&PathIndex_semiring, PathIndex_monoid, PathIndex_mult));

    // No defn string: with a JITable type, GraphBLAS would compile the op
    // from the defn and never call the C function (which is the single
    // source of truth). The set op runs only in setup, so the JIT gain is
    // negligible; see the AllPaths family, whose set op is likewise
    // registered without a defn.
    GRB_TRY (GxB_IndexBinaryOp_new (&IPathIndex_set, (void *)set_path_index, PathIndex_type,
                                  PathIndex_type, GrB_BOOL, GrB_BOOL, "set_path_index",
                                  NULL));

    GRB_TRY (GxB_BinaryOp_new_IndexOp (&PathIndex_set, IPathIndex_set, Theta));

    CFL_Semiring semiring = {.type = PathIndex_type,
                             .semiring = PathIndex_semiring,
                             .add = PathIndex_add,
                             .init_path = PathIndex_set,
                             .bottom_scalar = bottom_scalar,
                             // Entry-count change detection: sound for PathIndex because
                             // every entry is created exactly once at its minimum height
                             // and never updated (proof at the fixpoint loop in
                             // LAGraph_CFL_reachability_core).
                             .get_nvals = LAGraph_CFL_nvals};
    LG_TRY (LAGraph_CFL_reachability_core (outputs, adj_matrices, terms_count, nonterms_count, rules,
                             rules_count, &semiring, msg));
    LG_FREE_WORK;
    return GrB_SUCCESS;
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}