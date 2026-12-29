//------------------------------------------------------------------------------
// LAGraph_CFL_optimized_matrix_opt: Implementation of operations for
// Optimized Context-Free Language Reachability Matrix-Based Algorithm
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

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

#include "LAGraph_CFL_optimized_matrix_opt.h"
#include "LG_internal.h"
#include "LAGraph_CFL_inner_try.h"
#include <LAGraphX.h>


#define TO_COL(matrix) GrB_set(matrix, GrB_COLMAJOR, GrB_STORAGE_ORIENTATION_HINT)
#define TO_ROW(matrix) GrB_set(matrix, GrB_ROWMAJOR, GrB_STORAGE_ORIENTATION_HINT)

// Tuning constants for the format and lazy-addition optimizations.
//
// MXM_FORMAT_SIZE_RATIO: when the operand that would need reorientation is
// smaller than the other operand divided by this ratio, the format conversion
// is skipped and the product is computed in the native formats.
#define MXM_FORMAT_SIZE_RATIO 3.0
// LAZY_MERGE_MIN_NNZ: operand sizes are floored at this value in the lazy
// merge comparability test, so that very small matrices remain mergeable.
#define LAZY_MERGE_MIN_NNZ 10
// LAZY_MERGE_FACTOR: two lazy components are merged when their (floored) sizes
// differ by at most this factor.
#define LAZY_MERGE_FACTOR 10
// LAZY_INITIAL_CAPACITY: initial capacity of the base_matrices array of a lazy
// matrix; it grows as components are added.
#define LAZY_INITIAL_CAPACITY 40

// Frees the stale copy after a write into one format only
static GrB_Info matrix_drop_other_format(CFL_Matrix *matrix) {
    if (!matrix->is_both) {
        return GrB_SUCCESS;
    }

    if (matrix->base == matrix->base_row) {
        TRY_INNER_NOMSG (GrB_Matrix_free (&matrix->base_col));
    } else {
        TRY_INNER_NOMSG (GrB_Matrix_free (&matrix->base_row));
    }
    matrix->is_both = false;

    return GrB_SUCCESS;
}

GrB_Info matrix_to_format(CFL_Matrix *matrix, int32_t format, bool is_both) {
    TRY_INNER_NOMSG (CFL_matrix_update(matrix));

    // Matrix contain both formats so just switch base matrix
    if (matrix->is_both) {
        matrix->base = format == GrB_ROWMAJOR ? matrix->base_row : matrix->base_col;
        matrix->format = format;
        return GrB_SUCCESS;
    }

    // No changes required
    if (matrix->format == format) {
        return GrB_SUCCESS;
    }

    // Matrix contain just one matrix and format is not same
    GrB_Matrix new_matrix, old_matrix;
    bool fresh_allocated = false; // true while `new_matrix` holds a fresh allocation

    // Frees `new_matrix` only while it holds a fresh allocation that has not
    // yet been transferred to `matrix` (once transferred, the matrix owns it;
    // in the non-is_both branch `new_matrix` merely aliases an existing base).
#undef FREE_INNER
#define FREE_INNER()                                                                     \
    {                                                                                    \
        if (fresh_allocated) {                                                           \
            GrB_free (&new_matrix);                                                       \
        }                                                                                \
    }

    if (matrix->format == GrB_ROWMAJOR) {
        new_matrix = matrix->base_col;
        old_matrix = matrix->base_row;
    } else {
        new_matrix = matrix->base_row;
        old_matrix = matrix->base_col;
    }

    if (is_both) {
        TRY_INNER_NOMSG (GrB_Matrix_new (&new_matrix, GrB_BOOL, matrix->nrows, matrix->ncols));
        fresh_allocated = true;
        TRY_INNER_NOMSG (GrB_set (new_matrix, format, GrB_STORAGE_ORIENTATION_HINT));
        TRY_INNER_NOMSG (GrB_Matrix_assign (new_matrix, GrB_NULL, GrB_NULL, old_matrix, GrB_ALL,
                              matrix->nrows, GrB_ALL, matrix->ncols, GrB_NULL));
        if (format == GrB_ROWMAJOR) {
            matrix->base_row = new_matrix;
            matrix->base_col = matrix->base;
        } else {
            matrix->base_row = matrix->base;
            matrix->base_col = new_matrix;
        }
        matrix->is_both = true;
        matrix->base = new_matrix;
        fresh_allocated = false; // ownership transferred to `matrix`
    } else {
        if (format == GrB_ROWMAJOR) {
            matrix->base_row = matrix->base;
            matrix->base_col = NULL;
            TRY_INNER_NOMSG (TO_ROW(matrix->base));
        } else {
            matrix->base_row = NULL;
            matrix->base_col = matrix->base;
            TRY_INNER_NOMSG (TO_COL(matrix->base));
        }
    }

    matrix->format = format;

    TRY_INNER_NOMSG (CFL_matrix_update(matrix));

    return GrB_SUCCESS;

#undef FREE_INNER
#define FREE_INNER()
}

// clear methods

GrB_Info matrix_clear(CFL_Matrix *A) {
    TRY_INNER_NOMSG (GrB_Matrix_clear (A->base));
    TRY_INNER_NOMSG (CFL_matrix_update(A));
    return GrB_SUCCESS;
}

GrB_Info matrix_clear_format(CFL_Matrix *A, uint8_t optimizations) {
    if (!(optimizations & LAGRAPH_CFL_OPT_FORMAT)) {
        TRY_INNER_NOMSG (matrix_clear(A));
        return GrB_SUCCESS;
    }

    if (!A->is_both) {
        TRY_INNER_NOMSG (matrix_clear(A));
        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (matrix_to_format(A, GrB_ROWMAJOR, false));
    TRY_INNER_NOMSG (matrix_clear(A));

    TRY_INNER_NOMSG (matrix_to_format(A, GrB_COLMAJOR, false));
    TRY_INNER_NOMSG (matrix_clear(A));

    return GrB_SUCCESS;
}

GrB_Info matrix_clear_empty(CFL_Matrix *A, uint8_t optimizations) {
    if (!(optimizations & LAGRAPH_CFL_OPT_EMPTY)) {
        TRY_INNER_NOMSG (matrix_clear_format(A, optimizations));
        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (CFL_matrix_update(A));
    if (A->nvals == 0) {
        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (matrix_clear_format(A, optimizations));
    return GrB_SUCCESS;
}

// duplicate methods

GrB_Info matrix_dup(CFL_Matrix *output, CFL_Matrix *input) {
    if (output == input) {
        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (GrB_Matrix_apply (output->base, GrB_NULL, GrB_NULL, GrB_IDENTITY_BOOL, input->base,
                         GrB_NULL));
    TRY_INNER_NOMSG (CFL_matrix_update(output));

    return GrB_SUCCESS;
}

GrB_Info matrix_dup_format(CFL_Matrix *output, CFL_Matrix *input, uint8_t optimizations) {
    if (!(optimizations & LAGRAPH_CFL_OPT_FORMAT)) {
        TRY_INNER_NOMSG (matrix_dup(output, input));
        return GrB_SUCCESS;
    }

    if (!output->is_both) {
        TRY_INNER_NOMSG (CFL_matrix_update(output));
        TRY_INNER_NOMSG (CFL_matrix_update(input));
        CFL_Matrix *larger = output->nvals > input->nvals ? output : input;

        TRY_INNER_NOMSG (matrix_to_format(output, larger->format, false));
        TRY_INNER_NOMSG (matrix_to_format(input, larger->format, false));

        TRY_INNER_NOMSG (matrix_dup(output, input));

        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (matrix_to_format(output, GrB_ROWMAJOR, false));
    TRY_INNER_NOMSG (matrix_dup(output, input));
    TRY_INNER_NOMSG (matrix_to_format(output, GrB_COLMAJOR, false));
    TRY_INNER_NOMSG (matrix_dup(output, input));

    return GrB_SUCCESS;
}

GrB_Info matrix_dup_empty(CFL_Matrix *output, CFL_Matrix *input, uint8_t optimizations) {
    if (!(optimizations & LAGRAPH_CFL_OPT_EMPTY)) {
        TRY_INNER_NOMSG (matrix_dup_format(output, input, optimizations));
        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (CFL_matrix_update(input));
    if (input->nvals == 0) {
        TRY_INNER_NOMSG (matrix_clear_empty(output, optimizations));
        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (matrix_dup_format(output, input, optimizations));
    return GrB_SUCCESS;
}

GrB_Info matrix_dup_lazy(CFL_Matrix *output, CFL_Matrix *input, uint8_t optimizations) {
    if (!(optimizations & LAGRAPH_CFL_OPT_LAZY)) {
        TRY_INNER_NOMSG (matrix_dup_empty(output, input, optimizations));
        return GrB_SUCCESS;
    }

    if (!input->is_lazy) {
        TRY_INNER_NOMSG (matrix_dup_empty(output, input, optimizations));
        return GrB_SUCCESS;
    }

    // output must be a lazy matrix; is_lazy guarantees base_matrices is
    // allocated (with capacity >= base_matrices_count).
    if (!output->is_lazy) {
        return GrB_INVALID_OBJECT;
    }

    GrB_Index old_count = output->base_matrices_count;

    // On failure, release the components created by the grow loop below and
    // restore the original count. (A failed realloc leaves the old array
    // unchanged, so there is nothing to release in that case.)
#undef FREE_INNER
#define FREE_INNER()                                                                     \
    {                                                                                    \
        for (GrB_Index i = old_count; i < output->base_matrices_count; i++) {            \
            CFL_matrix_free(&output->base_matrices[i]);                                  \
        }                                                                                \
        output->base_matrices_count = old_count;                                         \
    }

    // Grow the component array to input's count, creating fresh full-size
    // components for the new slots (realloc alone would leave them
    // uninitialized).
    if (old_count < input->base_matrices_count) {
        GrB_Info info = LAGraph_Realloc ((void **)&output->base_matrices,
                                        input->base_matrices_count, old_count,
                                        sizeof (CFL_Matrix *), NULL);
        if (info < GrB_SUCCESS) {
            FREE_INNER();
            return info;
        }
        for (GrB_Index i = old_count; i < input->base_matrices_count; i++) {
            output->base_matrices[i] = NULL;
            TRY_INNER_NOMSG (CFL_matrix_create(&output->base_matrices[i], input->nrows,
                                 input->ncols));
            output->base_matrices_count++;
        }
    }

    for (GrB_Index i = 0; i < input->base_matrices_count; i++) {
        TRY_INNER_NOMSG (matrix_dup_empty(output->base_matrices[i], input->base_matrices[i],
                             optimizations));
    }

    // Shrink: release the components that input does not have (the copy loop
    // only touched [0, input->base_matrices_count)). Each slot is nulled by
    // its own free, so a later failure cannot free it twice.
    for (GrB_Index i = input->base_matrices_count; i < old_count; i++) {
        TRY_INNER_NOMSG (CFL_matrix_free(&output->base_matrices[i]));
    }
    output->base_matrices_count = input->base_matrices_count;

    return GrB_SUCCESS;

#undef FREE_INNER
#define FREE_INNER()
}

GrB_Info block_matrix_hyper_rotate_i(CFL_Matrix *matrix, enum CFL_Matrix_block format);

GrB_Info matrix_dup_block(CFL_Matrix *output, CFL_Matrix *input, uint8_t optimizations) {
    if (!(optimizations & LAGRAPH_CFL_OPT_BLOCK)) {
        TRY_INNER_NOMSG (matrix_dup_lazy(output, input, optimizations));
        return GrB_SUCCESS;
    }

    if (output->block_type == CELL && input->block_type == CELL) {
        TRY_INNER_NOMSG (matrix_dup_lazy(output, input, optimizations));
        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (block_matrix_hyper_rotate_i(input, output->block_type));
    TRY_INNER_NOMSG (matrix_dup_lazy(output, input, optimizations));
    return GrB_SUCCESS;
}

// block optimization specific methods

GrB_Info block_matrix_hyper_rotate_i(CFL_Matrix *matrix, enum CFL_Matrix_block format) {
#if LAGRAPH_SUITESPARSE
    if (matrix->is_lazy) {
        for (GrB_Index i = 0; i < matrix->base_matrices_count; i++) {
            TRY_INNER_NOMSG (block_matrix_hyper_rotate_i(matrix->base_matrices[i], format));
        }

        TRY_INNER_NOMSG (CFL_matrix_update(matrix));
        return GrB_SUCCESS;
    }

    if (matrix->block_type == CELL) {
        return GrB_SUCCESS;
    }

    if (matrix->block_type == format) {
        return GrB_SUCCESS;
    }

    GrB_Scalar scalar_true = NULL;
    GrB_Index *nrows = NULL;
    GrB_Index *ncols = NULL;

    // NOTE: the temporary `new` matrix is deliberately NOT freed here: once it is
    // built it is transferred to `matrix` (base/base_row/base_col), so freeing it
    // on error would leave the matrix with dangling pointers (or double-free it).
    // If a failure occurs before the transfer, `new` leaks; that is an acceptable
    // trade-off on the rare OOM/error path.
#undef FREE_INNER
#define FREE_INNER()                                                                     \
    {                                                                                    \
        LAGraph_Free ((void **)&nrows, NULL);                                             \
        LAGraph_Free ((void **)&ncols, NULL);                                             \
        GrB_free (&scalar_true);                                                          \
    }

    TRY_INNER_NOMSG (GrB_Scalar_new (&scalar_true, GrB_BOOL));
    TRY_INNER_NOMSG (GrB_Scalar_setElement_BOOL (scalar_true, true));

    TRY_INNER_NOMSG (CFL_matrix_update(matrix));

    TRY_INNER_NOMSG (LAGraph_Calloc ((void **)&nrows, matrix->nvals, sizeof (GrB_Index), NULL));
    TRY_INNER_NOMSG (LAGraph_Calloc ((void **)&ncols, matrix->nvals, sizeof (GrB_Index), NULL));

    TRY_INNER_NOMSG (GrB_Matrix_extractTuples_BOOL (nrows, ncols, NULL, &matrix->nvals, matrix->base));

    if (matrix->block_type == VEC_VERT) {
        for (GrB_Index i = 0; i < matrix->nvals; i++) {
            ncols[i] = ncols[i] + nrows[i] / matrix->ncols * matrix->ncols;
            nrows[i] = nrows[i] % matrix->ncols;
        }
    } else {
        for (GrB_Index i = 0; i < matrix->nvals; i++) {
            nrows[i] = nrows[i] + ncols[i] / matrix->nrows * matrix->nrows;
            ncols[i] = ncols[i] % matrix->nrows;
        }
    }

    GrB_Matrix new;
    TRY_INNER_NOMSG (GrB_Matrix_new (&new, GrB_BOOL, matrix->ncols, matrix->nrows));
    if (matrix->is_both) {
        TRY_INNER_NOMSG (GxB_Matrix_build_Scalar (new, nrows, ncols, scalar_true, matrix->nvals));
        TRY_INNER_NOMSG (GrB_Matrix_free (&matrix->base_row));
        TRY_INNER_NOMSG (GrB_Matrix_free (&matrix->base_col));
        matrix->base = new;
        matrix->base_row = new;
        TRY_INNER_NOMSG (TO_ROW(matrix->base));
        TRY_INNER_NOMSG (GrB_Matrix_new (&new, GrB_BOOL, matrix->ncols, matrix->nrows));
        TRY_INNER_NOMSG (TO_COL(new));
        TRY_INNER_NOMSG (GxB_Matrix_build_Scalar (new, nrows, ncols, scalar_true, matrix->nvals));
        matrix->base_col = new;
        matrix->format = GrB_ROWMAJOR;
    } else {
        TRY_INNER_NOMSG (GrB_Matrix_free (&matrix->base));
        matrix->base = new;
        if (matrix->base_row != NULL) {
            TRY_INNER_NOMSG (GxB_Matrix_build_Scalar (new, nrows, ncols, scalar_true, matrix->nvals));
            matrix->base_row = new;
        } else {
            TRY_INNER_NOMSG (TO_COL(new));
            TRY_INNER_NOMSG (GxB_Matrix_build_Scalar (new, nrows, ncols, scalar_true, matrix->nvals));
            matrix->base_col = new;
        }
        matrix->format = matrix->base_row != NULL ? GrB_ROWMAJOR : GrB_COLMAJOR;
    }
    TRY_INNER_NOMSG (CFL_matrix_update(matrix));

    FREE_INNER();

    return GrB_SUCCESS;

#undef FREE_INNER
#define FREE_INNER()
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}

GrB_Info block_matrix_to_diag(CFL_Matrix *diag, CFL_Matrix *input) {
#if LAGRAPH_SUITESPARSE
    if (input->block_type == CELL) {
        return GrB_SUCCESS;
    }

    GrB_Scalar scalar_true = NULL;
    GrB_Index *rows = NULL;
    GrB_Index *cols = NULL;

#undef FREE_INNER
#define FREE_INNER()                                                                     \
    {                                                                                    \
        LAGraph_Free ((void **)&rows, NULL);                                              \
        LAGraph_Free ((void **)&cols, NULL);                                              \
        GrB_free (&scalar_true);                                                          \
    }

    TRY_INNER_NOMSG (GrB_Scalar_new (&scalar_true, GrB_BOOL));
    TRY_INNER_NOMSG (GrB_Scalar_setElement_BOOL (scalar_true, true));

    TRY_INNER_NOMSG (CFL_matrix_update(input));

    TRY_INNER_NOMSG (LAGraph_Calloc ((void **)&rows, input->nvals, sizeof (GrB_Index), NULL));
    TRY_INNER_NOMSG (LAGraph_Calloc ((void **)&cols, input->nvals, sizeof (GrB_Index), NULL));
    TRY_INNER_NOMSG (GrB_Matrix_extractTuples_BOOL (rows, cols, NULL, &input->nvals, input->base));

    if (input->block_type == VEC_HORIZ) {
        for (GrB_Index i = 0; i < input->nvals; i++) {
            rows[i] = rows[i] + cols[i] / input->nrows * input->nrows;
        }
    }

    if (input->block_type == VEC_VERT) {
        for (GrB_Index i = 0; i < input->nvals; i++) {
            cols[i] = cols[i] + rows[i] / input->ncols * input->ncols;
        }
    }

    TRY_INNER_NOMSG (GxB_Matrix_build_Scalar (diag->base, rows, cols, scalar_true, input->nvals));
    TRY_INNER_NOMSG (CFL_matrix_update(diag));

    FREE_INNER();

    return GrB_SUCCESS;

#undef FREE_INNER
#define FREE_INNER()
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}

GrB_Info block_matrix_reduce(CFL_Matrix *matrix, CFL_Matrix *input, uint8_t optimizations) {
#if LAGRAPH_SUITESPARSE
    if (input->block_type == CELL) {
        TRY_INNER_NOMSG (matrix_dup_block(matrix, input, optimizations));
        return GrB_SUCCESS;
    }

    GrB_Scalar scalar_true = NULL;
    GrB_Index *rows = NULL;
    GrB_Index *cols = NULL;

#undef FREE_INNER
#define FREE_INNER()                                                                     \
    {                                                                                    \
        LAGraph_Free ((void **)&rows, NULL);                                              \
        LAGraph_Free ((void **)&cols, NULL);                                              \
        GrB_free (&scalar_true);                                                          \
    }

    TRY_INNER_NOMSG (GrB_Scalar_new (&scalar_true, GrB_BOOL));
    TRY_INNER_NOMSG (GrB_Scalar_setElement_BOOL (scalar_true, true));

    TRY_INNER_NOMSG (CFL_matrix_update(input));

    TRY_INNER_NOMSG (LAGraph_Calloc ((void **)&rows, input->nvals, sizeof (GrB_Index), NULL));
    TRY_INNER_NOMSG (LAGraph_Calloc ((void **)&cols, input->nvals, sizeof (GrB_Index), NULL));
    TRY_INNER_NOMSG (GrB_Matrix_extractTuples_BOOL (rows, cols, NULL, &input->nvals, input->base));

    if (input->block_type == VEC_VERT) {
        for (GrB_Index i = 0; i < input->nvals; i++) {
            rows[i] = rows[i] % input->ncols;
        }
    }

    if (input->block_type == VEC_HORIZ) {
        for (GrB_Index i = 0; i < input->nvals; i++) {
            cols[i] = cols[i] % input->nrows;
        }
    }

    TRY_INNER_NOMSG (GxB_Matrix_build_Scalar (matrix->base, rows, cols, scalar_true, input->nvals));
    TRY_INNER_NOMSG (CFL_matrix_update(matrix));

    FREE_INNER();

    return GrB_SUCCESS;

#undef FREE_INNER
#define FREE_INNER()
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}

GrB_Info block_matrix_repeat_into_vector(CFL_Matrix *matrix, CFL_Matrix *input,
                                         GrB_Index block_count) {
#if LAGRAPH_SUITESPARSE
    GrB_Matrix *tiles = NULL;

#undef FREE_INNER
#define FREE_INNER()                                                                     \
    {                                                                                    \
        LAGraph_Free ((void **)&tiles, NULL);                                             \
    }

    TRY_INNER_NOMSG (LAGraph_Calloc ((void **)&tiles, block_count, sizeof (GrB_Matrix), NULL));
    for (GrB_Index i = 0; i < block_count; i++) {
        tiles[i] = input->base;
    }

    if (matrix->block_type == VEC_VERT) {
        TRY_INNER_NOMSG (GxB_Matrix_concat (matrix->base, tiles, block_count, 1, GrB_NULL));
    } else {
        TRY_INNER_NOMSG (GxB_Matrix_concat (matrix->base, tiles, 1, block_count, GrB_NULL));
    }
    TRY_INNER_NOMSG (CFL_matrix_update(matrix));

    FREE_INNER();

    return GrB_SUCCESS;

#undef FREE_INNER
#define FREE_INNER()
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}

// lazy optimization specific methods

GrB_Info matrix_wise_empty(CFL_Matrix *output, CFL_Matrix *first, CFL_Matrix *second, bool accum,
                           uint8_t optimizations);

GrB_Info matrix_sort_lazy(CFL_Matrix *A, bool reverse) {
    for (GrB_Index i = 0; i < A->base_matrices_count; i++) {
        for (GrB_Index j = i + 1; j < A->base_matrices_count; j++) {
            CFL_Matrix *first = reverse ? A->base_matrices[i] : A->base_matrices[j];
            CFL_Matrix *second = reverse ? A->base_matrices[j] : A->base_matrices[i];
            TRY_INNER_NOMSG (CFL_matrix_update(first));
            TRY_INNER_NOMSG (CFL_matrix_update(second));

            if (first->nvals < second->nvals) {
                CFL_Matrix *temp = A->base_matrices[i];
                A->base_matrices[i] = A->base_matrices[j];
                A->base_matrices[j] = temp;
            }
        }
    }

    return GrB_SUCCESS;
}

GrB_Info CFL_matrix_to_base(CFL_Matrix **matrix_p, CFL_Matrix *input, uint8_t optimizations) {
    CFL_Matrix *result = NULL;
    CFL_Matrix *matrix = NULL;
    CFL_Matrix *acc = NULL;

    // `matrix` owns its base_matrices (freed transitively by CFL_matrix_free);
    // `result`/`acc` are nulled once ownership is transferred to the caller.
#undef FREE_INNER
#define FREE_INNER()                                                                     \
    {                                                                                    \
        CFL_matrix_free(&result);                                                        \
        CFL_matrix_free(&matrix);                                                        \
        CFL_matrix_free(&acc);                                                           \
    }

    if (!input->is_lazy) {
        TRY_INNER_NOMSG (CFL_matrix_create(&result, input->nrows, input->ncols));
        TRY_INNER_NOMSG (CFL_dup(result, input, optimizations));
        *matrix_p = result;
        result = NULL; // ownership transferred to the caller

        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (CFL_matrix_create_lazy(&matrix, input->nrows, input->ncols));
    GrB_Info info = LAGraph_Realloc ((void **)&matrix->base_matrices,
                                    input->base_matrices_count,
                                    matrix->base_matrices_count, sizeof (CFL_Matrix *), NULL);
    if (info < GrB_SUCCESS) {
        FREE_INNER();
        return info;
    }
    TRY_INNER_NOMSG (CFL_matrix_free(&matrix->base_matrices[0]));
    matrix->base_matrices_count = 0;

    for (GrB_Index i = 0; i < input->base_matrices_count; i++) {
        CFL_Matrix *base;
        TRY_INNER_NOMSG (CFL_matrix_create(&base, input->nrows, input->ncols));
        matrix->base_matrices[i] = base;
        matrix->base_matrices_count++;
    }

    TRY_INNER_NOMSG (CFL_matrix_update(matrix));
    TRY_INNER_NOMSG (CFL_dup(matrix, input, optimizations));
    TRY_INNER_NOMSG (matrix_sort_lazy(matrix, false));

    TRY_INNER_NOMSG (CFL_matrix_create(&acc, input->nrows, input->ncols));
    for (GrB_Index j = 0; j < matrix->base_matrices_count; j++) {
        TRY_INNER_NOMSG (CFL_wise(acc, acc, matrix->base_matrices[j], false, optimizations));
    }

    TRY_INNER_NOMSG (CFL_matrix_free(&matrix));

    *matrix_p = acc;
    acc = NULL; // ownership transferred to the caller

    return GrB_SUCCESS;

#undef FREE_INNER
#define FREE_INNER()
}

GrB_Info CFL_matrix_extract_base(GrB_Matrix *base, CFL_Matrix *matrix, uint8_t optimizations) {
    if (matrix->is_lazy) {
        // GraphBLAS never adds sparse matrices in-place: each addition builds a new
        // matrix, so its cost depends on the size of both operands. Smaller base
        // matrices are summed first (from the smallest one), and the largest base
        // matrix is added only once at the end
        TRY_INNER_NOMSG (matrix_sort_lazy(matrix, false));

        GrB_Index last = matrix->base_matrices_count - 1;
        CFL_Matrix *largest = matrix->base_matrices[last];
        if (last > 0) {
            CFL_Matrix *acc = matrix->base_matrices[0];
            for (GrB_Index i = 1; i < last; i++) {
                TRY_INNER_NOMSG (CFL_wise(acc, acc, matrix->base_matrices[i], false, optimizations));
            }

            TRY_INNER_NOMSG (CFL_wise(largest, largest, acc, false, optimizations));
        }

        TRY_INNER_NOMSG (CFL_matrix_extract_base(base, largest, optimizations));
        return GrB_SUCCESS;
    }

    // Matrix contains both formats, so free the one that is not extracted
    if (matrix->is_both) {
        GrB_Matrix other =
            matrix->base == matrix->base_row ? matrix->base_col : matrix->base_row;
        TRY_INNER_NOMSG (GrB_Matrix_free (&other));
    }

    *base = matrix->base;
    matrix->base = NULL;
    matrix->base_row = NULL;
    matrix->base_col = NULL;
    matrix->is_both = false;
    matrix->nvals = 0;

    return GrB_SUCCESS;
}

GrB_Info matrix_combine_lazy(CFL_Matrix *A, GrB_Index threshold, uint8_t optimizations) {
    CFL_Matrix **new_matrices = NULL;
    bool swapped = false;

    // Frees the staging array only while `A->base_matrices` still owns the
    // matrices it points to (after the swap, the array itself is
    // A->base_matrices and must not be freed here).
#undef FREE_INNER
#define FREE_INNER()                                                                     \
    {                                                                                    \
        if (!swapped) {                                                                  \
            LAGraph_Free ((void **)&new_matrices, NULL);                                  \
        }                                                                                \
    }

    TRY_INNER_NOMSG (LAGraph_Calloc ((void **)&new_matrices, A->base_matrices_count,
                       sizeof (CFL_Matrix *), NULL));

    GrB_Index new_size = 0;

    TRY_INNER_NOMSG (matrix_sort_lazy(A, false));

    for (GrB_Index i = 0; i < A->base_matrices_count; i++) {
        TRY_INNER_NOMSG (CFL_matrix_update(A->base_matrices[i]));
        if (new_size == 0 || A->base_matrices[i]->nvals > threshold) {
            new_matrices[new_size++] = A->base_matrices[i];
            continue;
        }

        TRY_INNER_NOMSG (matrix_wise_empty(new_matrices[new_size - 1], new_matrices[new_size - 1],
                              A->base_matrices[i], false, optimizations));
        TRY_INNER_NOMSG (CFL_matrix_free(&A->base_matrices[i]));
    }

    TRY_INNER_NOMSG (LAGraph_Free ((void **)&A->base_matrices, NULL));
    A->base_matrices = new_matrices;
    A->base_matrices_count = new_size;
    swapped = true;
    TRY_INNER_NOMSG (CFL_matrix_update(A));

    return GrB_SUCCESS;

#undef FREE_INNER
#define FREE_INNER()
}

// create and update methods
GrB_Info CFL_matrix_update(CFL_Matrix *matrix) {
    if (!matrix->is_lazy) {
        TRY_INNER_NOMSG (GrB_Matrix_nvals (&matrix->nvals, matrix->base));
    } else {
        GrB_Index new_nnz = 0;
        for (GrB_Index i = 0; i < matrix->base_matrices_count; i++) {
            TRY_INNER_NOMSG (GrB_Matrix_nvals (&(matrix->base_matrices[i]->nvals),
                                 matrix->base_matrices[i]->base));
            new_nnz += matrix->base_matrices[i]->nvals;
        }

        matrix->nvals = new_nnz;
    }

    if (!matrix->is_lazy) {
        TRY_INNER_NOMSG (GrB_Matrix_nrows (&matrix->nrows, matrix->base));
        TRY_INNER_NOMSG (GrB_Matrix_ncols (&matrix->ncols, matrix->base));
    } else {
        TRY_INNER_NOMSG (GrB_Matrix_nrows (&matrix->nrows, matrix->base_matrices[0]->base));
        TRY_INNER_NOMSG (GrB_Matrix_ncols (&matrix->ncols, matrix->base_matrices[0]->base));
    }

    if (matrix->nrows == matrix->ncols)
        matrix->block_type = CELL;
    else
        matrix->block_type = matrix->nrows > matrix->ncols ? VEC_VERT : VEC_HORIZ;

    return GrB_SUCCESS;
}

// Create optimizied matrix from base GrB_Matrix
// Input: base
// Output: matrix
GrB_Info CFL_matrix_from_base(CFL_Matrix **matrix, GrB_Matrix base) {
    CFL_Matrix *result = NULL;

    // On failure only the wrapper struct is freed; `base` remains owned by the
    // caller (see CFL_matrix_create / CFL_matrix_from_base_lazy).
#undef FREE_INNER
#define FREE_INNER()                                                                     \
    {                                                                                    \
        LAGraph_Free ((void **)&result, NULL);                                            \
    }

    TRY_INNER_NOMSG (LAGraph_Calloc ((void **)&result, 1, sizeof (CFL_Matrix), NULL));

    result->base = base;
    result->nvals = 0; // We will get actual info in update function
    result->nrows = 0;
    result->ncols = 0;

    // Read the actual storage orientation instead of assuming row-major:
    // matrix_to_format trusts `format` and skips the conversion when it
    // already matches, so a wrong assumption would corrupt the bookkeeping
    // (the house idiom is LAGraph_scc.c: GrB_get + GrB_STORAGE_ORIENTATION_HINT).
    int32_t orientation;
    TRY_INNER_NOMSG (GrB_get (base, &orientation, GrB_STORAGE_ORIENTATION_HINT));
    result->format = orientation;
    // Record the base in the slot matching its actual orientation so the
    // bookkeeping is self-consistent (matrix_to_format / matrix_drop_other_format
    // rely on base_row/base_col matching `format`).
    if (orientation == GrB_ROWMAJOR) {
        result->base_row = base;
        result->base_col = NULL;
    } else {
        result->base_row = NULL;
        result->base_col = base;
    }
    result->is_both = false;

    // Lazy addition optimization fields
    result->is_lazy = false;
    result->base_matrices = NULL;
    result->base_matrices_count = 0;

    // Block optimization fields
    result->block_type = CELL;

    TRY_INNER_NOMSG (CFL_matrix_update(result));
    *matrix = result;
    result = NULL; // ownership transferred to the caller

    return GrB_SUCCESS;

#undef FREE_INNER
#define FREE_INNER()
}

// Create optimizied lazy matrix from base GrB_Matrix
// Input: base
// Output: matrix_p that holds new allocated matrix.
//
// Base matrix will be in array of lazy matrix
GrB_Info CFL_matrix_from_base_lazy(CFL_Matrix **matrix_p, GrB_Matrix base) {
    // Takes ownership of base on every path: on success base is stored in the
    // lazy matrix (base_matrices[0]->base); on any failure base is freed here.
    CFL_Matrix *result = NULL;
    GrB_Info info = CFL_matrix_from_base(&result, base);
    if (info < GrB_SUCCESS) {
        GrB_Matrix_free (&base);
        return info;
    }

    info = CFL_matrix_from_base(matrix_p, base);
    if (info < GrB_SUCCESS) {
        CFL_matrix_free(&result); // frees base
        return info;
    }

    CFL_Matrix *matrix = *matrix_p;
    // base is owned by result (stored in base_matrices[0] below); detach it
    // from matrix so it is never freed twice.
    matrix->base = NULL;
    matrix->is_lazy = true;
    info = LAGraph_Calloc (
        (void **)&matrix->base_matrices, LAZY_INITIAL_CAPACITY, sizeof (CFL_Matrix *),
        NULL); // Initial storage; addition and copying resize it as needed.
    if (info < GrB_SUCCESS) {
        // base_matrices not allocated; result still owns base
        CFL_matrix_free(&result);
        CFL_matrix_free(matrix_p);
        return info;
    }
    matrix->base_matrices[0] = result;
    matrix->base_matrices_count = 1;
    info = CFL_matrix_update(matrix);
    if (info < GrB_SUCCESS) {
        // matrix owns result via base_matrices[0]; freeing matrix frees result+base
        // LCOV_EXCL_START - CFL_matrix_update only issues GrB queries
        // (nvals/nrows/ncols); a failure there is GraphBLAS-internal and cannot
        // be injected through the LAGraph allocator hooks.
        CFL_matrix_free(matrix_p);
        return info;
        // LCOV_EXCL_STOP
    }

    return GrB_SUCCESS;
}

GrB_Info CFL_matrix_create(CFL_Matrix **matrix, GrB_Index nrows, GrB_Index ncols) {
    GrB_Matrix _result = NULL;
    TRY_INNER_NOMSG (GrB_Matrix_new (&_result, GrB_BOOL, nrows, ncols));
    GrB_Info info = CFL_matrix_from_base(matrix, _result);
    if (info < GrB_SUCCESS) {
        GrB_Matrix_free (&_result);
    }

    return info;
}

GrB_Info CFL_matrix_create_lazy(CFL_Matrix **matrix, GrB_Index nrows, GrB_Index ncols) {
    GrB_Matrix _result = NULL;
    TRY_INNER_NOMSG (GrB_Matrix_new (&_result, GrB_BOOL, nrows, ncols));
    // Unlike CFL_matrix_create, _result is NOT freed here on failure:
    // CFL_matrix_from_base_lazy takes ownership of it on every path.
    TRY_INNER_NOMSG (CFL_matrix_from_base_lazy(matrix, _result));

    return GrB_SUCCESS;
}

GrB_Info CFL_matrix_free(CFL_Matrix **matrix_p) {
    if (*matrix_p == NULL) {
        return GrB_SUCCESS;
    }

    CFL_Matrix *matrix = *matrix_p;
    if (matrix->is_both) {
        TRY_INNER_NOMSG (GrB_Matrix_free (&(matrix->base_col)));
        TRY_INNER_NOMSG (GrB_Matrix_free (&(matrix->base_row)));
    } else {
        TRY_INNER_NOMSG (GrB_Matrix_free (&(matrix->base)));
    }

    for (GrB_Index i = 0; i < matrix->base_matrices_count; i++) {
        TRY_INNER_NOMSG (CFL_matrix_free(&(matrix->base_matrices[i])));
    }
    TRY_INNER_NOMSG (LAGraph_Free ((void **)&matrix->base_matrices, NULL));
    TRY_INNER_NOMSG (LAGraph_Free ((void **)matrix_p, NULL));

    return GrB_SUCCESS;
}

// mxm operations

// Boolean reachability product: ANY (OR) combines the alternative
// intermediate vertices, PAIR (AND) requires both halves of the
// concatenation to hold.
GrB_Info matrix_mxm(CFL_Matrix *output, CFL_Matrix *first, CFL_Matrix *second, bool accum,
                    bool swap) {
#if LAGRAPH_SUITESPARSE
    CFL_Matrix *left = swap ? second : first;
    CFL_Matrix *right = swap ? first : second;

    TRY_INNER_NOMSG (GrB_mxm (output->base, GrB_NULL, accum ? GxB_ANY_BOOL : GrB_NULL,
                GxB_ANY_PAIR_BOOL, left->base, right->base, GrB_NULL));
    TRY_INNER_NOMSG (matrix_drop_other_format(output));
    TRY_INNER_NOMSG (CFL_matrix_update(output));

    return GrB_SUCCESS;
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}

// Storage-orientation heuristic for LAGRAPH_CFL_OPT_FORMAT: when the
// left operand is strictly sparser than the right, the product is
// computed with all operands (and the output) oriented row-major;
// otherwise column-major.
static int32_t mxm_desired_orientation(GrB_Index left_nvals, GrB_Index right_nvals) {
    return left_nvals < right_nvals ? GrB_ROWMAJOR : GrB_COLMAJOR;
}

GrB_Info matrix_mxm_format(CFL_Matrix *output, CFL_Matrix *first, CFL_Matrix *second, bool accum,
                           bool swap, uint8_t optimizations) {
    if (!(optimizations & LAGRAPH_CFL_OPT_FORMAT)) {
        TRY_INNER_NOMSG (matrix_mxm(output, first, second, accum, swap));
        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (CFL_matrix_update(first));
    TRY_INNER_NOMSG (CFL_matrix_update(second));
    GrB_Index left_nvals = swap ? second->nvals : first->nvals;
    GrB_Index right_nvals = swap ? first->nvals : second->nvals;

    int32_t desired_orientation = mxm_desired_orientation(left_nvals, right_nvals);

    if (!first->is_both && first->format != desired_orientation &&
        !(first->nvals > second->nvals / MXM_FORMAT_SIZE_RATIO)) {
        TRY_INNER_NOMSG (matrix_mxm(output, first, second, accum, swap));
        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (matrix_to_format(first, desired_orientation, true));
    TRY_INNER_NOMSG (matrix_to_format(second, desired_orientation, false));
    TRY_INNER_NOMSG (matrix_to_format(output, desired_orientation, false));
    TRY_INNER_NOMSG (matrix_mxm(output, first, second, accum, swap));

    return GrB_SUCCESS;
}

GrB_Info matrix_mxm_empty(CFL_Matrix *output, CFL_Matrix *first, CFL_Matrix *second, bool accum,
                          bool swap, uint8_t optimizations) {
    if (!(optimizations & LAGRAPH_CFL_OPT_EMPTY)) {
        TRY_INNER_NOMSG (matrix_mxm_format(output, first, second, accum, swap, optimizations));
        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (CFL_matrix_update(first));
    TRY_INNER_NOMSG (CFL_matrix_update(second));

    if (first->nvals == 0 || second->nvals == 0) {
        if (accum) {
            return GrB_SUCCESS;
        }

        TRY_INNER_NOMSG (CFL_matrix_update(output));
        if (output->nvals == 0) {
            return GrB_SUCCESS;
        }

        TRY_INNER_NOMSG (matrix_clear_empty(output, optimizations));
        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (matrix_mxm_format(output, first, second, accum, swap, optimizations));
    return GrB_SUCCESS;
}

GrB_Info matrix_mxm_lazy(CFL_Matrix *output, CFL_Matrix *first, CFL_Matrix *second, bool accum,
                         bool swap, uint8_t optimizations) {
    if (!(optimizations & LAGRAPH_CFL_OPT_LAZY)) {
        TRY_INNER_NOMSG (matrix_mxm_empty(output, first, second, accum, swap, optimizations));
        return GrB_SUCCESS;
    }

    if (!first->is_lazy) {
        TRY_INNER_NOMSG (matrix_mxm_empty(output, first, second, accum, swap, optimizations));
        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (CFL_matrix_update(second));

    TRY_INNER_NOMSG (matrix_combine_lazy(first, second->nvals, optimizations));
    TRY_INNER_NOMSG (matrix_sort_lazy(first, false));

    GrB_Matrix *accs = NULL;
    CFL_Matrix **acc_matrices = NULL;
    GrB_Index acc_matrices_filled = 0; // number of wrappers created in acc_matrices
    GrB_Matrix acc = NULL;
    CFL_Matrix *acc_matrix = NULL;

    // accs[i] is owned by acc_matrices[i] once wrapped; the arrays are freed
    // null-safely (LAGraph_Free nulls them); `acc` is nulled once wrapped into
    // acc_matrix, so it is freed here only if it was never wrapped.
#undef FREE_INNER
#define FREE_INNER()                                                                     \
    {                                                                                    \
        if (acc_matrices != NULL) {                                                      \
            for (GrB_Index i = 0; i < acc_matrices_filled; i++) {                           \
                CFL_matrix_free(&acc_matrices[i]);                                       \
            }                                                                            \
        }                                                                                \
        LAGraph_Free ((void **)&accs, NULL);                                              \
        LAGraph_Free ((void **)&acc_matrices, NULL);                                      \
        CFL_matrix_free(&acc_matrix);                                                    \
        GrB_free (&acc);                                                                  \
    }

    TRY_INNER_NOMSG (LAGraph_Calloc ((void **)&accs, first->base_matrices_count, sizeof (GrB_Matrix),
                       NULL));
    TRY_INNER_NOMSG (LAGraph_Calloc ((void **)&acc_matrices, first->base_matrices_count,
                       sizeof (CFL_Matrix *), NULL));
    for (GrB_Index i = 0; i < first->base_matrices_count; i++) {
        TRY_INNER_NOMSG (GrB_Matrix_new (&accs[i], GrB_BOOL, swap ? second->nrows : first->nrows,
                           swap ? first->ncols : second->ncols));
        GrB_Info info = CFL_matrix_from_base(&acc_matrices[i], accs[i]);
        if (info < GrB_SUCCESS) {
            GrB_free (&accs[i]); // not wrapped; free the bare matrix
            FREE_INNER();
            return info;
        }
        acc_matrices_filled = i + 1;
    }

    for (GrB_Index i = 0; i < first->base_matrices_count; i++) {
        TRY_INNER_NOMSG (matrix_mxm_empty(acc_matrices[i], first->base_matrices[i], second, false,
                             swap, optimizations));
    }

    TRY_INNER_NOMSG (GrB_Matrix_new (&acc, GrB_BOOL, swap ? second->nrows : first->nrows,
                       swap ? first->ncols : second->ncols));
    TRY_INNER_NOMSG (CFL_matrix_from_base(&acc_matrix, acc));
    acc = NULL; // ownership transferred to acc_matrix

    for (GrB_Index i = 0; i < first->base_matrices_count; i++) {
        TRY_INNER_NOMSG (matrix_wise_empty(acc_matrix, acc_matrix, acc_matrices[i], false,
                              optimizations));
        TRY_INNER_NOMSG (CFL_matrix_free(&acc_matrices[i]));
    }
    LAGraph_Free ((void **)&accs, NULL);
    LAGraph_Free ((void **)&acc_matrices, NULL);

    if (accum) {
        TRY_INNER_NOMSG (matrix_wise_empty(output, output, acc_matrix, false, optimizations));
    } else {
        TRY_INNER_NOMSG (matrix_dup_block(output, acc_matrix, optimizations));
    }

    TRY_INNER_NOMSG (CFL_matrix_free(&acc_matrix));

    return GrB_SUCCESS;

#undef FREE_INNER
#define FREE_INNER()
}

GrB_Info matrix_wise_block(CFL_Matrix *output, CFL_Matrix *first, CFL_Matrix *second, bool accum,
                           uint8_t optimizations);

GrB_Info matrix_mxm_block(CFL_Matrix *output, CFL_Matrix *first, CFL_Matrix *second, bool accum,
                          bool swap, uint8_t optimizations) {
    if (!(optimizations & LAGRAPH_CFL_OPT_BLOCK)) {
        TRY_INNER_NOMSG (matrix_mxm_lazy(output, first, second, accum, swap, optimizations));
        return GrB_SUCCESS;
    }

    CFL_Matrix *temp = NULL;
    CFL_Matrix *diag = NULL;

#undef FREE_INNER
#define FREE_INNER()                                                                     \
    {                                                                                    \
        CFL_matrix_free(&temp);                                                          \
        CFL_matrix_free(&diag);                                                          \
    }

    if (first->block_type == CELL && second->block_type == CELL) {
        if (output->block_type == CELL) {
            TRY_INNER_NOMSG (matrix_mxm_lazy(output, first, second, accum, swap, optimizations));
            return GrB_SUCCESS;
        }

        // N_i -> A B: compute the square product and add it to every output block.
        TRY_INNER_NOMSG (CFL_matrix_create(&temp, swap ? second->nrows : first->nrows,
                              swap ? first->ncols : second->ncols));
        GrB_Info info = matrix_mxm_lazy(temp, first, second, false, swap, optimizations);
        if (info >= GrB_SUCCESS && !accum) {
            info = matrix_clear_empty(output, optimizations);
        }
        if (info >= GrB_SUCCESS) {
            info = matrix_wise_block(output, output, temp, false, optimizations);
        }
        TRY_INNER_NOMSG (CFL_matrix_free(&temp));
        return info;
    }

    if (first->block_type == CELL) {
        TRY_INNER_NOMSG (block_matrix_hyper_rotate_i(second, swap ? VEC_VERT : VEC_HORIZ));
        TRY_INNER_NOMSG (block_matrix_hyper_rotate_i(output, swap ? VEC_VERT : VEC_HORIZ));

        TRY_INNER_NOMSG (CFL_matrix_create(&temp, swap ? second->nrows : first->nrows,
                              swap ? first->ncols : second->ncols));
        TRY_INNER_NOMSG (matrix_mxm_lazy(temp, first, second, accum, swap, optimizations));
        if (!accum) {
            TRY_INNER_NOMSG (matrix_clear_empty(output, optimizations));
        }
        TRY_INNER_NOMSG (matrix_wise_block(output, output, temp, false, optimizations));
        TRY_INNER_NOMSG (CFL_matrix_free(&temp));

        return GrB_SUCCESS;
    }

    if (second->block_type == CELL) {
        TRY_INNER_NOMSG (block_matrix_hyper_rotate_i(first, swap ? VEC_HORIZ : VEC_VERT));
        TRY_INNER_NOMSG (block_matrix_hyper_rotate_i(output, swap ? VEC_HORIZ : VEC_VERT));

        TRY_INNER_NOMSG (CFL_matrix_create(&temp, swap ? second->nrows : first->nrows,
                              swap ? first->ncols : second->ncols));
        TRY_INNER_NOMSG (matrix_mxm_lazy(temp, first, second, accum, swap, optimizations));
        if (!accum) {
            TRY_INNER_NOMSG (matrix_clear_empty(output, optimizations));
        }
        TRY_INNER_NOMSG (matrix_wise_block(output, output, temp, false, optimizations));
        TRY_INNER_NOMSG (CFL_matrix_free(&temp));

        return GrB_SUCCESS;
    }

    GrB_Index size = first->nrows > first->ncols ? first->nrows : first->ncols;

    TRY_INNER_NOMSG (CFL_matrix_create(&diag, size, size));
    TRY_INNER_NOMSG (block_matrix_to_diag(diag, second));
    TRY_INNER_NOMSG (CFL_matrix_update(diag));

    TRY_INNER_NOMSG (block_matrix_hyper_rotate_i(first, swap ? VEC_VERT : VEC_HORIZ));
    TRY_INNER_NOMSG (block_matrix_hyper_rotate_i(output, swap ? VEC_VERT : VEC_HORIZ));

    TRY_INNER_NOMSG (CFL_matrix_create(&temp, first->nrows, first->ncols));
    TRY_INNER_NOMSG (matrix_mxm_lazy(temp, first, diag, false, swap, optimizations));
    if (!accum) {
        TRY_INNER_NOMSG (matrix_clear_empty(output, optimizations));
    }
    TRY_INNER_NOMSG (matrix_wise_block(output, output, temp, false, optimizations));

    TRY_INNER_NOMSG (CFL_matrix_free(&temp));
    TRY_INNER_NOMSG (CFL_matrix_free(&diag));

    return GrB_SUCCESS;

#undef FREE_INNER
#define FREE_INNER()
}

// wise operations

GrB_Info matrix_wise(CFL_Matrix *output, CFL_Matrix *first, CFL_Matrix *second, bool accum) {
#if LAGRAPH_SUITESPARSE
    GrB_BinaryOp accum_op = accum ? GxB_ANY_BOOL : GrB_NULL;
    if (output == first)
        accum_op = GrB_NULL;

    TRY_INNER_NOMSG (CFL_matrix_update(first));
    TRY_INNER_NOMSG (CFL_matrix_update(second));
    TRY_INNER_NOMSG (CFL_matrix_update(output));

    TRY_INNER_NOMSG (GrB_Matrix_eWiseAdd_BinaryOp (output->base, GrB_NULL, accum_op, GxB_ANY_BOOL,
                                     first->base, second->base, GrB_NULL));

    TRY_INNER_NOMSG (CFL_matrix_update(output));

    return GrB_SUCCESS;
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}

GrB_Info matrix_wise_format(CFL_Matrix *output, CFL_Matrix *first, CFL_Matrix *second, bool accum,
                            uint8_t optimizations) {
    if (!(optimizations & LAGRAPH_CFL_OPT_FORMAT)) {
        TRY_INNER_NOMSG (matrix_wise(output, first, second, accum));
        return GrB_SUCCESS;
    }

    if (!output->is_both) {
        TRY_INNER_NOMSG (CFL_matrix_update(output));
        TRY_INNER_NOMSG (CFL_matrix_update(first));
        TRY_INNER_NOMSG (CFL_matrix_update(second));

        CFL_Matrix *larger = output->nvals > first->nvals ? output : first;
        larger = larger->nvals > second->nvals ? larger : second;

        TRY_INNER_NOMSG (matrix_to_format(output, larger->format, false));
        TRY_INNER_NOMSG (matrix_to_format(first, larger->format, false));
        TRY_INNER_NOMSG (matrix_to_format(second, larger->format, false));

        TRY_INNER_NOMSG (matrix_wise(output, first, second, accum));

        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (matrix_to_format(output, GrB_ROWMAJOR, false));
    TRY_INNER_NOMSG (matrix_to_format(first, output->format, false));
    TRY_INNER_NOMSG (matrix_to_format(second, output->format, false));

    TRY_INNER_NOMSG (matrix_wise(output, first, second, accum));

    TRY_INNER_NOMSG (matrix_to_format(output, GrB_COLMAJOR, false));
    TRY_INNER_NOMSG (matrix_to_format(first, output->format, false));
    TRY_INNER_NOMSG (matrix_to_format(second, output->format, false));

    TRY_INNER_NOMSG (matrix_wise(output, first, second, accum));

    return GrB_SUCCESS;
}

GrB_Info matrix_wise_empty(CFL_Matrix *output, CFL_Matrix *first, CFL_Matrix *second, bool accum,
                           uint8_t optimizations) {
    if (!(optimizations & LAGRAPH_CFL_OPT_EMPTY)) {
        TRY_INNER_NOMSG (matrix_wise_format(output, first, second, accum, optimizations));
        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (CFL_matrix_update(first));
    TRY_INNER_NOMSG (CFL_matrix_update(second));
    TRY_INNER_NOMSG (CFL_matrix_update(output));

    if (output == first) {
        if (first->nvals == 0) {
            TRY_INNER_NOMSG (matrix_dup_empty(first, second, optimizations));
            return GrB_SUCCESS;
        }

        if (second->nvals == 0) {
            return GrB_SUCCESS;
        }

        TRY_INNER_NOMSG (matrix_wise_format(output, first, second, accum, optimizations));
        return GrB_SUCCESS;
    }

    if (first->nvals == 0 && second->nvals == 0) {
        if (accum || output->nvals == 0) {
            return GrB_SUCCESS;
        }

        TRY_INNER_NOMSG (matrix_clear_empty(output, optimizations));
        return GrB_SUCCESS;
    }

    if (first->nvals == 0) {
        if (accum) {
            TRY_INNER_NOMSG (matrix_wise_empty(output, output, second, false, optimizations));
            return GrB_SUCCESS;
        }

        TRY_INNER_NOMSG (matrix_dup_empty(output, second, optimizations));
        return GrB_SUCCESS;
    }

    if (second->nvals == 0) {
        if (accum) {
            TRY_INNER_NOMSG (matrix_wise_empty(output, output, first, false, optimizations));
            return GrB_SUCCESS;
        }

        TRY_INNER_NOMSG (matrix_dup_empty(output, first, optimizations));
        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (matrix_wise_format(output, first, second, accum, optimizations));
    return GrB_SUCCESS;
}

GrB_Info matrix_wise_lazy(CFL_Matrix *output, CFL_Matrix *first, CFL_Matrix *second, bool accum,
                          uint8_t optimizations) {
    if (!(optimizations & LAGRAPH_CFL_OPT_LAZY)) {
        TRY_INNER_NOMSG (matrix_wise_empty(output, first, second, accum, optimizations));
        return GrB_SUCCESS;
    }

    if (!first->is_lazy && !second->is_lazy) {
        TRY_INNER_NOMSG (matrix_wise_empty(output, first, second, accum, optimizations));
        return GrB_SUCCESS;
    }

    if (!first->is_lazy && second->is_lazy) {
        for (GrB_Index i = 0; i < second->base_matrices_count; i++) {
            TRY_INNER_NOMSG (matrix_wise_empty(output, first, second->base_matrices[i], true,
                                  optimizations));
        }

        return GrB_SUCCESS;
    }

    // first is lazy: the merge below folds `second` into first's base matrices
    // in place, so it only yields the correct result when output == first. A
    // distinct output would be silently left stale, so reject it, consistent
    // with the BLOCK path in matrix_wise_block.
    if (output != first) {
        return GrB_INVALID_VALUE;
    }

    CFL_Matrix *other = NULL;
    bool other_merged = false;

    // Frees `other` only while it has not been merged into first->base_matrices
    // (once merged, `first` owns it).
#undef FREE_INNER
#define FREE_INNER()                                                                     \
    {                                                                                    \
        if (!other_merged) {                                                             \
            CFL_matrix_free(&other);                                                     \
        }                                                                                \
    }

    TRY_INNER_NOMSG (CFL_matrix_create(&other, output->nrows, output->ncols));
    TRY_INNER_NOMSG (matrix_dup_empty(other, second, optimizations));

    // Reserve before merging so allocation failure leaves the components intact.
    GrB_Info info = LAGraph_Realloc ((void **)&first->base_matrices,
                                    first->base_matrices_count + 1,
                                    first->base_matrices_count, sizeof (CFL_Matrix *), NULL);
    if (info < GrB_SUCCESS) {
        FREE_INNER();
        return info;
    }

    while (true) {
        // A merge changes other's size and can make another component comparable.
        GrB_Index other_nvals = other->nvals >= LAZY_MERGE_MIN_NNZ ? other->nvals
                                                                : LAZY_MERGE_MIN_NNZ;
        bool found = false;

        for (GrB_Index i = 0; i < first->base_matrices_count; i++) {
            TRY_INNER_NOMSG (CFL_matrix_update(first->base_matrices[i]));
            GrB_Index self_nvals = first->base_matrices[i]->nvals >= LAZY_MERGE_MIN_NNZ
                                    ? first->base_matrices[i]->nvals
                                    : LAZY_MERGE_MIN_NNZ;

            if (other_nvals / LAZY_MERGE_FACTOR <= self_nvals &&
                self_nvals <= other_nvals * LAZY_MERGE_FACTOR) {
                TRY_INNER_NOMSG (matrix_wise_empty(other, other, first->base_matrices[i], accum,
                                      optimizations));
                TRY_INNER_NOMSG (CFL_matrix_free(&first->base_matrices[i]));
                for (GrB_Index j = i + 1; j < first->base_matrices_count; j++) {
                    first->base_matrices[j - 1] = first->base_matrices[j];
                }
                first->base_matrices_count--;
                found = true;
                break;
            }
        }

        if (found) {
            continue;
        }

        first->base_matrices[first->base_matrices_count++] = other;
        other_merged = true; // ownership transferred to `first`
        break;
    }

    TRY_INNER_NOMSG (matrix_sort_lazy(first, false));
    TRY_INNER_NOMSG (CFL_matrix_update(output));

    return GrB_SUCCESS;

#undef FREE_INNER
#define FREE_INNER()
}

// - Any operation on two hyper vectors is performed block-wise
// - When hyper vector is added in-place to a cell, then sum of hyper vector's blocks is
// added to a cell
// - When cell is added in-place to a hyper vector, then cell is added to each of
// hyper vector's blocks
GrB_Info matrix_wise_block(CFL_Matrix *output, CFL_Matrix *first, CFL_Matrix *second, bool accum,
                           uint8_t optimizations) {
    if (!(optimizations & LAGRAPH_CFL_OPT_BLOCK)) {
        TRY_INNER_NOMSG (matrix_wise_lazy(output, first, second, accum, optimizations));
        return GrB_SUCCESS;
    }

    if (output != first) {
        return GrB_INVALID_VALUE;
    }

    CFL_Matrix *temp_reduced = NULL;
    CFL_Matrix *temp_vector = NULL;

#undef FREE_INNER
#define FREE_INNER()                                                                     \
    {                                                                                    \
        CFL_matrix_free(&temp_reduced);                                                  \
        CFL_matrix_free(&temp_vector);                                                   \
    }

    if (first->block_type == CELL && second->block_type == CELL) {
        TRY_INNER_NOMSG (matrix_wise_lazy(output, first, second, accum, optimizations));
        return GrB_SUCCESS;
    }

    // second is vector
    if (first->block_type == CELL) {
        TRY_INNER_NOMSG (CFL_matrix_create(&temp_reduced, first->nrows, first->ncols));
        TRY_INNER_NOMSG (block_matrix_reduce(temp_reduced, second, optimizations));

        TRY_INNER_NOMSG (matrix_wise_lazy(output, first, temp_reduced, accum, optimizations));
        TRY_INNER_NOMSG (CFL_matrix_free(&temp_reduced));

        return GrB_SUCCESS;
    }

    // first is vector
    if (second->block_type == CELL) {
        TRY_INNER_NOMSG (CFL_matrix_create(&temp_vector, first->nrows, first->ncols));

        GrB_Index block_count = 0;
        if (first->nrows > first->ncols) {
            block_count = first->nrows / first->ncols;
        } else {
            block_count = first->ncols / first->nrows;
        }
        TRY_INNER_NOMSG (block_matrix_repeat_into_vector(temp_vector, second, block_count));
        TRY_INNER_NOMSG (block_matrix_hyper_rotate_i(temp_vector, first->block_type));
        TRY_INNER_NOMSG (matrix_wise_lazy(output, first, temp_vector, accum, optimizations));

        TRY_INNER_NOMSG (CFL_matrix_free(&temp_vector));

        return GrB_SUCCESS;
    }

    // both are vector
    TRY_INNER_NOMSG (block_matrix_hyper_rotate_i(second, first->block_type));
    TRY_INNER_NOMSG (matrix_wise_lazy(output, first, second, accum, optimizations));

    return GrB_SUCCESS;

#undef FREE_INNER
#define FREE_INNER()
}

// rsub methods

// Set difference: output := output \ mask. GrB_eWiseAdd(C, Mask, accum, op,
// A, B, desc) computes C<Mask> = accum(C, A op B); with RSC (replace +
// structure of the mask + complement of the mask) the effective mask is
// ~struct(mask), so only the entries of output that are structurally absent
// from mask survive (ANY(output, output) = output).
GrB_Info matrix_rsub(CFL_Matrix *output, CFL_Matrix *mask) {
#if LAGRAPH_SUITESPARSE
    TRY_INNER_NOMSG (GrB_eWiseAdd (output->base, mask->base, GrB_NULL, GxB_ANY_BOOL, output->base,
                     output->base, GrB_DESC_RSC));
    TRY_INNER_NOMSG (matrix_drop_other_format(output));

    TRY_INNER_NOMSG (CFL_matrix_update(output));

    return GrB_SUCCESS;
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}

GrB_Info matrix_rsub_format(CFL_Matrix *output, CFL_Matrix *mask, uint8_t optimizations) {
    if (!(optimizations & LAGRAPH_CFL_OPT_FORMAT)) {
        TRY_INNER_NOMSG (matrix_rsub(output, mask));
        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (CFL_matrix_update(output));
    TRY_INNER_NOMSG (CFL_matrix_update(mask));

    CFL_Matrix *larger_matrix = output->nvals > mask->nvals ? output : mask;
    TRY_INNER_NOMSG (matrix_to_format(output, larger_matrix->format, false));
    TRY_INNER_NOMSG (matrix_to_format(mask, larger_matrix->format, false));

    TRY_INNER_NOMSG (matrix_rsub(output, mask));

    return GrB_SUCCESS;
}

GrB_Info matrix_rsub_empty(CFL_Matrix *output, CFL_Matrix *mask, uint8_t optimizations) {
    if (!(optimizations & LAGRAPH_CFL_OPT_EMPTY)) {
        TRY_INNER_NOMSG (matrix_rsub_format(output, mask, optimizations));
        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (CFL_matrix_update(mask));
    TRY_INNER_NOMSG (CFL_matrix_update(output));
    if (mask->nvals == 0 || output->nvals == 0) {
        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (matrix_rsub_format(output, mask, optimizations));

    return GrB_SUCCESS;
}

GrB_Info matrix_rsub_lazy(CFL_Matrix *output, CFL_Matrix *mask, uint8_t optimizations) {
    if (!(optimizations & LAGRAPH_CFL_OPT_LAZY)) {
        TRY_INNER_NOMSG (matrix_rsub_empty(output, mask, optimizations));
        return GrB_SUCCESS;
    }

    if (!mask->is_lazy) {
        TRY_INNER_NOMSG (matrix_rsub_empty(output, mask, optimizations));
        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (CFL_matrix_update(output));
    TRY_INNER_NOMSG (matrix_combine_lazy(mask, output->nvals, optimizations));
    TRY_INNER_NOMSG (matrix_sort_lazy(mask, true));

    for (GrB_Index i = 0; i < mask->base_matrices_count; i++) {
        TRY_INNER_NOMSG (matrix_rsub_empty(output, mask->base_matrices[i], optimizations));
    }

    return GrB_SUCCESS;
}

GrB_Info matrix_rsub_block(CFL_Matrix *output, CFL_Matrix *mask, uint8_t optimizations) {
    if (!(optimizations & LAGRAPH_CFL_OPT_BLOCK)) {
        TRY_INNER_NOMSG (matrix_rsub_lazy(output, mask, optimizations));
        return GrB_SUCCESS;
    }

    if ((output->block_type == CELL && mask->block_type != CELL) ||
        (output->block_type != CELL && mask->block_type == CELL)) {
        return GrB_INVALID_VALUE;
    }

    if (output->block_type == CELL) {
        TRY_INNER_NOMSG (matrix_rsub_lazy(output, mask, optimizations));
        return GrB_SUCCESS;
    }

    TRY_INNER_NOMSG (block_matrix_hyper_rotate_i(output, mask->block_type));
    TRY_INNER_NOMSG (matrix_rsub_lazy(output, mask, optimizations));

    return GrB_SUCCESS;
}

// order of optimizations: block -> lazy -> empty -> format

GrB_Info CFL_mxm(CFL_Matrix *output, CFL_Matrix *first, CFL_Matrix *second, bool accum, bool swap,
                 uint8_t optimizations) {
    TRY_INNER_NOMSG (CFL_matrix_update(first));
    TRY_INNER_NOMSG (CFL_matrix_update(second));
    TRY_INNER_NOMSG (CFL_matrix_update(output));

    TRY_INNER_NOMSG (matrix_mxm_block(output, first, second, accum, swap, optimizations));

    TRY_INNER_NOMSG (CFL_matrix_update(output));
    return GrB_SUCCESS;
}

GrB_Info CFL_wise(CFL_Matrix *output, CFL_Matrix *first, CFL_Matrix *second, bool accum,
                  uint8_t optimizations) {
    TRY_INNER_NOMSG (CFL_matrix_update(first));
    TRY_INNER_NOMSG (CFL_matrix_update(second));
    TRY_INNER_NOMSG (CFL_matrix_update(output));

    TRY_INNER_NOMSG (matrix_wise_block(output, first, second, accum, optimizations));

    TRY_INNER_NOMSG (CFL_matrix_update(output));

    return GrB_SUCCESS;
}

GrB_Info CFL_rsub(CFL_Matrix *output, CFL_Matrix *mask, uint8_t optimizations) {
    TRY_INNER_NOMSG (CFL_matrix_update(mask));
    TRY_INNER_NOMSG (CFL_matrix_update(output));

    TRY_INNER_NOMSG (matrix_rsub_block(output, mask, optimizations));

    TRY_INNER_NOMSG (CFL_matrix_update(output));
    return GrB_SUCCESS;
}

GrB_Info CFL_dup(CFL_Matrix *output, CFL_Matrix *input, uint8_t optimizations) {
    TRY_INNER_NOMSG (CFL_matrix_update(output));
    TRY_INNER_NOMSG (CFL_matrix_update(input));

    TRY_INNER_NOMSG (matrix_dup_block(output, input, optimizations));

    TRY_INNER_NOMSG (CFL_matrix_update(output));
    return GrB_SUCCESS;
}

GrB_Info CFL_clear(CFL_Matrix *A, uint8_t optimizations) {
    TRY_INNER_NOMSG (CFL_matrix_update(A));

    TRY_INNER_NOMSG (matrix_clear_empty(A, optimizations));

    TRY_INNER_NOMSG (CFL_matrix_update(A));
    return GrB_SUCCESS;
}
