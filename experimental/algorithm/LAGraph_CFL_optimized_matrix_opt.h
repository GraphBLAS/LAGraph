//------------------------------------------------------------------------------
// LAGraph_CFL_optimized_matrix_opt: Header with operations for
// Optimized Context-Free Language Reachability Matrix-Based Algorithm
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

// Contributed by Daniel Vlasenko, Ilhom Kombaev,
// Semyon Grigorev, St. Petersburg State University.

//------------------------------------------------------------------------------

// Code is an implementation of optimized matrix operations for CFL_reachability
// algorithms, described in the following paper:
// * Ilia Muravev, Semyon Grigorev, "FastMatrixCFPQ: an efficient
// linear-algebra-based approach to CFL-reachability", International Journal
// on Software Tools for Technology Transfer, 2026, URL:
// https://link.springer.com/article/10.1007/s10009-026-00864-y
// and based on the python implementation from:
// https://github.com/FormalLanguageConstrainedPathQuerying/CFPQ_PyAlgo/tree/murav/optimize-matrix

#ifndef LAGRAPH_CFL_OPTIMIZED_MATRIX_OPT_H
#define LAGRAPH_CFL_OPTIMIZED_MATRIX_OPT_H

#include <GraphBLAS.h>

// Several square matrices can be concatenated into a horizontal or vertical vector of
// matrices for fast multiplication
//
// [CELL]      - the matrix is square: n x n
// [VEC_HORIZ] - the matrix is a horizontal block vector: n x (n * k),
//               where k is the number of concatenated matrices
// [VEC_VERT]  - the matrix is a vertical block vector: (n * k) x n,
//               where k is the number of concatenated matrices
enum CFL_Matrix_block { CELL, VEC_HORIZ, VEC_VERT };

// Matrix wrapper for CFL reachability algorithms with optional optimizations.
// The optimization flags are not stored in the wrapper: every operation takes
// them as a parameter, so the same CFL_Matrix can be used with different
// optimization masks.
typedef struct CFL_Matrix {
    GrB_Matrix base; // Underlying GrB_Matrix
    // Fields of base matrix
    GrB_Index nvals;
    GrB_Index nrows;
    GrB_Index ncols;
    // Fields of format optimization
    GrB_Matrix base_row;
    GrB_Matrix base_col;
    int32_t format;
    bool is_both;
    // Fields of lazy addition optimization
    struct CFL_Matrix **base_matrices;
    GrB_Index base_matrices_count;
    bool is_lazy;
    // Fields of block optimization
    enum CFL_Matrix_block block_type;
} CFL_Matrix;

// Creates a CFL_Matrix wrapping an already-initialized GrB_Matrix.
// On success, *matrix is set to a newly allocated CFL_Matrix.
GrB_Info CFL_matrix_from_base(CFL_Matrix **matrix, GrB_Matrix base);

// Creates a lazy CFL_Matrix wrapping an already-initialized GrB_Matrix.
// Takes ownership of base on every path (frees it on failure).
// On success, *matrix is set to a newly allocated CFL_Matrix.
GrB_Info CFL_matrix_from_base_lazy(CFL_Matrix **matrix, GrB_Matrix base);

// Creates an empty CFL_Matrix of the given dimensions.
// The underlying GrB_Matrix is allocated internally.
// On success, *matrix is set to a newly allocated CFL_Matrix.
GrB_Info CFL_matrix_create(CFL_Matrix **matrix, GrB_Index nrows, GrB_Index ncols);

// Creates an empty lazy CFL_Matrix of the given dimensions.
// The underlying GrB_Matrix is allocated internally.
// On success, *matrix is set to a newly allocated CFL_Matrix.
GrB_Info CFL_matrix_create_lazy(CFL_Matrix **matrix, GrB_Index nrows, GrB_Index ncols);

// Free a CFL_Matrix and sets *matrix to NULL
GrB_Info CFL_matrix_free(CFL_Matrix **matrix);

// Recomputes internal fields (nvals, nrows, ncols, format, block_type, etc...)
// from the current state of the underlying base matrix
GrB_Info CFL_matrix_update(CFL_Matrix *matrix);

// Computes the matrix product output = first * second (or second * first when
// swap is true), optionally accumulating into the existing entries of output.
GrB_Info CFL_mxm(CFL_Matrix *output, CFL_Matrix *first, CFL_Matrix *second, bool accum,
                 bool swap, uint8_t optimizations);

// Computes the element-wise union output = first + second, optionally
// accumulating into the existing entries of output.
GrB_Info CFL_wise(CFL_Matrix *output, CFL_Matrix *first, CFL_Matrix *second, bool accum,
                  uint8_t optimizations);

// Computes C = B \ A, i.e. C(i, j) = true iff B(i, j) = true and A(i, j) = false.
GrB_Info CFL_rsub(CFL_Matrix *output, CFL_Matrix *mask, uint8_t optimizations);

// Duplicates a CFL_Matrix into output.
GrB_Info CFL_dup(CFL_Matrix *output, CFL_Matrix *input, uint8_t optimizations);

// Converts a matrix (lazy or regular) into its evaluated base form by merging
// all underlying base matrices. If the input matrix is not lazy, returns its copy
//
// Parameters:
//   matrix_p       - [out] Pointer that will hold the created matrix
//   input          - [in]  Pointer to the source matrix (may be lazy).
//   optimizations  - [in]  Bitmask specifying enabled optimizations.
GrB_Info CFL_matrix_to_base(
    // output
    CFL_Matrix **matrix_p,
    // input
    CFL_Matrix *matrix, uint8_t optimizations);

// Moves the underlying base matrix out of a matrix (lazy or regular) without
// copying it. A lazy matrix is first merged into its largest base matrix.
// The source matrix doesn't own the extracted matrix anymore, but it still must be
// freed with CFL_matrix_free
//
// Parameters:
//   base           - [out] Extracted matrix. Caller must free
//   matrix         - [in]  Pointer to the source matrix (may be lazy).
//   optimizations  - [in]  Bitmask specifying enabled optimizations.
GrB_Info CFL_matrix_extract_base(
    // output
    GrB_Matrix *base,
    // input
    CFL_Matrix *matrix, uint8_t optimizations);

// Removes all entries from a CFL_Matrix.
GrB_Info CFL_clear(CFL_Matrix *A, uint8_t optimizations);

#endif