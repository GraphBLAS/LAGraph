//------------------------------------------------------------------------------
// LAGraph_CFL_AllPaths_common: shared element algebra for the AllPaths
// (WCNF) and AllPaths_adv (two-phase) CFL algorithms.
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

// Contributed by Daniil Litvyakov, Nizhny Novgorod State University;
// Ilhom Kombaev, Semyon Grigorev, St. Petersburg State
// University.

//------------------------------------------------------------------------------

// The AllPathsElem element algebra shared by LAGraph_CFL_AllPaths (WCNF,
// built on the CFPQ core) and LAGraph_CFL_AllPaths_advanced (two-phase variant).
// Both algorithms store, at each (i, j), an AllPathsElem: the sorted list of
// intermediate vertices of the witness paths from i to j. These helpers
// implement the set-union "add", the "multiply", the "set", and the cleanup
// of those elements. They are the single source of truth for that algebra,
// together with the JIT source templates below, which serialize the UDT
// operators for GraphBLAS.

#ifndef LAGRAPH_CFL_ALLPATHS_COMMON_H
#define LAGRAPH_CFL_ALLPATHS_COMMON_H

#include <LAGraphX.h>

//------------------------------------------------------------------------------
// JIT source templates for the AllPathsElem UDT operators.
//
// These strings are the JIT-side twins of the C implementations in
// LAGraph_CFL_AllPaths_common.c (mult_all_paths / mult_all_paths_post) and of
// the AllPathsElem definition in LAGraphX.h. Keep them in sync with those
// definitions: if a C body or the struct layout changes, the matching
// template must change with it.

// The AllPathsElem struct layout, as seen by the JIT compiler.
#define ALL_PATHS_ELEM_DEFN \
"typedef struct{GrB_Index n;union{GrB_Index single_elem;GrB_Index* middle;}data;}AllPathsElem;"

// JIT twin of mult_all_paths (the CFPQ-core multiplication operator).
#define MULT_ALL_PATHS_DEFN                                                        \
"static void mult_all_paths(AllPathsElem *z, \n"      \
"                     const AllPathsElem *x, GrB_Index ix, GrB_Index jx, \n"      \
"                     const AllPathsElem *y, GrB_Index iy, GrB_Index jy, \n"      \
"                     const void *theta) \n"      \
"{ \n"      \
"  z->data.single_elem = jx; \n"      \
"  z->n = 1; \n"      \
"}"

// JIT twin of mult_all_paths_post (the two-phase multiplication operator).
#define MULT_ALL_PATHS_POST_DEFN                                                   \
"static void mult_all_paths_post(AllPathsElem *z, \n"      \
"                     const void *x, GrB_Index ix, GrB_Index jx, \n"      \
"                     const void *y, GrB_Index iy, GrB_Index jy, \n"      \
"                     const void *theta) \n"      \
"{ \n"      \
"  z->data.single_elem = jx; \n"      \
"  z->n = 1; \n"      \
"}"

// Merge two sorted arrays of intermediate vertices into one sorted array.
// Ownership: consumes its inputs. Frees a and b and returns a freshly
// allocated merged array; the caller transfers ownership of a and b here.
// Invariant: na >= 1 and nb >= 1 (the first elements a[0]/b[0] are read
// unconditionally below).
GrB_Index *merge_all_paths (GrB_Index *n, GrB_Index *a, const GrB_Index na,
                            GrB_Index *b, const GrB_Index nb) ;

// Insert value into the sorted array arr, keeping it sorted.
// Ownership: grows arr in place via realloc, or returns it unchanged when
// value is already present. The caller transfers ownership of arr here.
// Handles len == 0 (produces a one-element array).
GrB_Index *insert_all_paths (GrB_Index *n, GrB_Index *arr, const GrB_Index len,
                             const GrB_Index value) ;

// The additive operator of the AllPaths semiring: the set union of the two
// intermediate-vertex lists.
void add_all_paths (AllPathsElem *z, AllPathsElem *x, AllPathsElem *y) ;

// Multiplication operator of the CFPQ-core variant: AllPathsElem x AllPathsElem.
void mult_all_paths (AllPathsElem *z, const AllPathsElem *x, GrB_Index ix,
                     GrB_Index jx, const AllPathsElem *y, GrB_Index iy,
                     GrB_Index jy, const void *theta) ;

// Multiplication operator of the postprocessing/two-phase variant: both
// operands are BOOL reachability entries (registered with xtype = ytype =
// GrB_BOOL), so both operand types are void* in the index-op signature and
// their values are unused. The _post suffix distinguishes it from the
// CFPQ-core mult (AllPathsElem x AllPathsElem).
void mult_all_paths_post (AllPathsElem *z, const void *x, GrB_Index ix,
                          GrB_Index jx, const void *y, GrB_Index iy,
                          GrB_Index jy, const void *theta) ;

// The set operator: marks a path coming from a terminal (A->t) or epsilon
// (A->eps) rule with the GrB_INDEX_MAX sentinel.
void set_all_paths (AllPathsElem *z, const AllPathsElem *x,
                    const bool *edge_exist) ;

// Iterate a matrix of AllPathsElem and free each element's middle array, then
// free the matrix itself.
void free_AllPaths_matrix (GrB_Matrix *ptr_output) ;

#if LAGRAPH_SUITESPARSE
// build_AllPaths_algebra: construct the shared AllPaths element algebra.
//
// Recreates the AllPathsElem UDT type in *all_paths_ptr_t (the caller owns
// that handle and releases it via its *_free_outputs, so it is not freed here
// on error), then builds the scalars and the add / monoid / mult / semiring /
// set operators. `core` selects the multiplication operator: true uses
// mult_all_paths (the CFPQ-core AllPathsElem x AllPathsElem operator), false
// uses mult_all_paths_post (the two-phase operator over BOOL reachability
// entries). On success the eight out-parameters hold the created objects,
// which the caller owns and must free; on error they are left NULL.
GrB_Info build_AllPaths_algebra (bool core, GrB_Type *all_paths_ptr_t,
    GrB_BinaryOp *AllPaths_add, GrB_Monoid *AllPaths_monoid,
    GxB_IndexBinaryOp *IAllPaths_mult, GrB_BinaryOp *AllPaths_mult,
    GrB_Semiring *AllPaths_semiring, GrB_BinaryOp *AllPaths_set,
    GrB_Scalar *Theta, GrB_Scalar *bottom_scalar) ;

// free_AllPaths_algebra: release the eight operators built by
// build_AllPaths_algebra, in reverse creation order. The handles are passed
// by pointer (GrB_free is null-safe and nulls each handle, so a partially
// built algebra is safe to pass). all_paths_ptr_t is owned by the caller and
// is not released here.
void free_AllPaths_algebra (GrB_BinaryOp *AllPaths_add, GrB_Monoid *AllPaths_monoid,
    GxB_IndexBinaryOp *IAllPaths_mult, GrB_BinaryOp *AllPaths_mult,
    GrB_Semiring *AllPaths_semiring, GrB_BinaryOp *AllPaths_set,
    GrB_Scalar *Theta, GrB_Scalar *bottom_scalar) ;
#endif

#endif
