//------------------------------------------------------------------------------
// LAGraph/experimental/test/LAGraph_CFL_reachability.c: test cases for
// operations for Optimized Context-Free Language Reachability Matrix-Based
// Algorithm
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Ilhom Kombaev, Semyon Grigorev,
// St. Petersburg State University.

//------------------------------------------------------------------------------

#include "../experimental/algorithm/LAGraph_CFL_optimized_matrix_opt.h"
#include <LAGraph.h>
#include <LAGraphX.h>
#include <LAGraph_test.h>
#include <LG_test.h>
#include <acutest.h>
#include <stdio.h>

#define NOT_OK(method) TEST_CHECK(method != 0)

#define OPT_N_FLAGS 16

char msg[LAGRAPH_MSG_LEN];

typedef CFL_Matrix Matrix;
typedef enum CFL_Matrix_block Matrix_block;

extern GrB_Info matrix_to_format(Matrix *matrix, int32_t format, bool is_bool);
extern GrB_Info matrix_clear_format(Matrix *A, uint8_t optimizations);
extern GrB_Info matrix_dup_format(Matrix *output, Matrix *input, uint8_t optimizations);
extern GrB_Info block_matrix_hyper_rotate_i(Matrix *matrix_p,
                                            enum CFL_Matrix_block format);
extern GrB_Info block_matrix_to_diag(Matrix *diag, Matrix *input);
extern GrB_Info block_matrix_reduce(Matrix *matrix, Matrix *input, uint8_t optimizations);
extern GrB_Info matrix_combine_lazy(Matrix *matrix, GrB_Index threshold,
                                    uint8_t optimizations);

// extern GrB_Info matrix_clear_empty(Matrix *A, uint8_t optimizations);
// extern GrB_Info matrix_mxm_empty(Matrix *output, Matrix *first, Matrix *second,
//                                  bool accum, bool swap, uint8_t optimizations);
// extern GrB_Info matrix_wise_empty(Matrix *output, Matrix *first, Matrix *second,
//                                   bool accum, uint8_t optimizations);

//------------------------------------------------------------------------------
// helpers
//------------------------------------------------------------------------------

static void setup(void) {
    OK(LAGraph_Init (msg));
    TEST_MSG(msg);
}

static void teardown(void) {
    OK(LAGraph_Finalize (msg));
    TEST_MSG(msg);
}

// 0  1  .. 0
// 1  0  .. 0
// .. .. .. ..
// 0  0  .. 0
static GrB_Info make_simple_matrix(Matrix **M, int n) {
    GrB_Matrix A;
    OK(GrB_Matrix_new (&A, GrB_BOOL, n, n));
    OK(GrB_Matrix_setElement_BOOL (A, true, 0, 1));
    OK(GrB_Matrix_setElement_BOOL (A, true, 1, 0));

    CFL_matrix_from_base(M, A);
    return GrB_SUCCESS;
}

// 1  0  .. 0
// 0  1  .. 0
// .. .. .. ..
// 0  0  .. 0
static GrB_Info make_simple_matrix_inverted(Matrix **M, int n) {
    GrB_Matrix A;
    OK(GrB_Matrix_new (&A, GrB_BOOL, n, n));
    OK(GrB_Matrix_setElement_BOOL (A, true, 0, 0));
    OK(GrB_Matrix_setElement_BOOL (A, true, 1, 1));

    CFL_matrix_from_base(M, A);
    return GrB_SUCCESS;
}

// 1  1  .. 1
// 1  1  .. 1
// .. .. .. ..
// 1  1  .. 1
static GrB_Info make_ones_matrix(Matrix **M, int n) {
    GrB_Matrix A;
    OK(GrB_Matrix_new (&A, GrB_BOOL, n, n));

    for (GrB_Index i = 0; i < n; i++) {
        for (GrB_Index j = 0; j < n; j++) {
            OK(GrB_Matrix_setElement_BOOL (A, true, i, j));
        }
    }

    OK(CFL_matrix_from_base(M, A));
    return GrB_SUCCESS;
}

// TODO: make free variadic function
static GrB_Info free_matrix(Matrix **M) {
    OK(CFL_matrix_free(M));
    return GrB_SUCCESS;
}

static bool compare_matrices(Matrix *first, Matrix *second) {
    Matrix *A, *B, *C;
    OK(CFL_matrix_to_base(&A, first, LAGRAPH_CFL_OPT_LAZY));
    OK(CFL_matrix_to_base(&B, second, LAGRAPH_CFL_OPT_LAZY));
    OK(CFL_matrix_create(&C, A->nrows, A->ncols));

    if (A->nvals != B->nvals) {
        OK(CFL_matrix_free(&A));
        OK(CFL_matrix_free(&B));
        OK(CFL_matrix_free(&C));

        return false;
    }

    OK(GrB_eWiseMult (C->base, GrB_NULL, false, GrB_EQ_BOOL, A->base, B->base, GrB_NULL));
    OK(CFL_matrix_update(C));

    bool result = C->nvals == A->nvals;

    OK(CFL_matrix_free(&A));
    OK(CFL_matrix_free(&B));
    OK(CFL_matrix_free(&C));

    return result;
}

static void test_compare_matrices_function(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    {
        Matrix *A, *B;
        make_simple_matrix(&A, 5);
        CFL_matrix_create(&B, 5, 5);

        TEST_CHECK(!compare_matrices(A, B));

        CFL_matrix_free(&A);
        CFL_matrix_free(&B);
    }

    {
        Matrix *A, *B;
        make_simple_matrix(&A, 5);
        make_simple_matrix_inverted(&B, 5);

        TEST_CHECK(!compare_matrices(A, B));
        TEST_CHECK(compare_matrices(A, A));
        TEST_CHECK(compare_matrices(B, B));

        CFL_matrix_free(&A);
        CFL_matrix_free(&B);
    }

    teardown();
#endif
}

//------------------------------------------------------------------------------
// Сreation and Free
//------------------------------------------------------------------------------

static void test_CFL_create_free(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    {
        Matrix *A;
        OK(CFL_matrix_create(&A, 4, 8));
        TEST_CHECK(A->nvals == 0);
        TEST_CHECK(A->nrows == 4);
        TEST_CHECK(A->ncols == 8);
        TEST_CHECK(A->base != NULL);

        OK(CFL_matrix_free(&A));
        TEST_CHECK(A == NULL);
    }

    {
        GrB_Matrix A_base = NULL;
        OK(GrB_Matrix_new (&A_base, GrB_BOOL, 4, 8));
        OK(GrB_Matrix_setElement_BOOL (A_base, true, 1, 1));

        Matrix *A;
        OK(CFL_matrix_from_base(&A, A_base));
        TEST_CHECK(A->nvals == 1);
        TEST_CHECK(A->nrows == 4);
        TEST_CHECK(A->ncols == 8);
        TEST_CHECK(A->base != NULL);
        TEST_CHECK(A->base == A_base);

        OK(CFL_matrix_free(&A));
        TEST_CHECK(A == NULL);
    }

    {
        Matrix *A;
        OK(CFL_matrix_create_lazy(&A, 4, 8));
        TEST_CHECK(A->nvals == 0);
        TEST_CHECK(A->nrows == 4);
        TEST_CHECK(A->ncols == 8);
        TEST_CHECK(A->base == NULL);
        TEST_CHECK(A->is_lazy == true);
        TEST_CHECK(A->base_matrices_count != 0);
        TEST_CHECK(A->base_matrices[0] != NULL);
        TEST_CHECK(A->base_matrices[0]->nvals == 0);
        TEST_CHECK(A->base_matrices[0]->nrows == 4);
        TEST_CHECK(A->base_matrices[0]->ncols == 8);

        OK(CFL_matrix_free(&A));
        TEST_CHECK(A == NULL);
    }

    {
        GrB_Matrix A_base = NULL;
        OK(GrB_Matrix_new (&A_base, GrB_BOOL, 4, 8));
        OK(GrB_Matrix_setElement_BOOL (A_base, true, 1, 1));

        Matrix *A;
        OK(CFL_matrix_from_base_lazy(&A, A_base));
        TEST_CHECK(A->nvals == 1);
        TEST_CHECK(A->nrows == 4);
        TEST_CHECK(A->ncols == 8);
        TEST_CHECK(A->base == NULL);
        TEST_CHECK(A->is_lazy == true);
        TEST_CHECK(A->base_matrices_count != 0);
        TEST_CHECK(A->base_matrices[0] != NULL);
        TEST_CHECK(A->base_matrices[0]->nvals == 1);
        TEST_CHECK(A->base_matrices[0]->nrows == 4);
        TEST_CHECK(A->base_matrices[0]->ncols == 8);

        OK(CFL_matrix_free(&A));
        TEST_CHECK(A == NULL);
    }

    teardown();
#endif
}

//------------------------------------------------------------------------------
// Multiplication
//------------------------------------------------------------------------------

static void test_CFL_mxm(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    for (int mask = 0; mask < OPT_N_FLAGS; mask++) {
        Matrix *A, *B, *C;
        make_simple_matrix(&A, 2);
        make_simple_matrix(&B, 2);
        matrix_to_format(A, GrB_ROWMAJOR, true);
        CFL_matrix_create(&C, 2, 2);

        OK(CFL_mxm(C, A, B, false, false, mask));
        TEST_MSG("matrix_mxm_opt failed for mask=%d", mask);

        GrB_Index nvals = 0;
        OK(GrB_Matrix_nvals (&nvals, C->base));
        TEST_CHECK(nvals == 2);
        TEST_CHECK(C->nvals == 2);
        TEST_MSG("Unexpected empty result, mask=%d", mask);

        free_matrix(&A);
        free_matrix(&B);
        free_matrix(&C);
    }

    teardown();
#endif
}

//------------------------------------------------------------------------------
// Wise
//------------------------------------------------------------------------------

static void test_CFL_wise(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    for (int mask = 0; mask < OPT_N_FLAGS; mask++) {
        Matrix *A, *B;
        OK(make_simple_matrix(&A, 2));
        OK(make_simple_matrix(&B, 2));
        OK(matrix_to_format(A, GrB_ROWMAJOR, true));

        OK(CFL_wise(A, A, B, false, mask));
        TEST_MSG("matrix_wise failed for mask=%d", mask);

        GrB_Index nvals = 0;
        OK(GrB_Matrix_nvals (&nvals, A->base));
        TEST_CHECK(nvals == 2);
        TEST_CHECK(A->nvals == 2);
        TEST_MSG("Unexpected empty result, mask=%d", mask);

        OK(free_matrix(&A));
        OK(free_matrix(&B));
    }

    teardown();
#endif
}

//------------------------------------------------------------------------------
// Rsub
//------------------------------------------------------------------------------

static void test_CFL_rsub(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    for (int mask = 0; mask < OPT_N_FLAGS; mask++) {
        Matrix *A, *B;
        OK(make_simple_matrix(&A, 2));
        OK(make_simple_matrix(&B, 2));
        OK(matrix_to_format(A, GrB_ROWMAJOR, true));

        OK(CFL_rsub(A, B, mask));
        TEST_MSG("matrix_rsub failed for mask=%d", mask);

        GrB_Index nvals = 0;
        OK(GrB_Matrix_nvals (&nvals, A->base));
        TEST_CHECK(nvals == 0);
        TEST_CHECK(A->nvals == 0);
        TEST_MSG("Unexpected non-empty result, mask=%d", mask);

        OK(free_matrix(&A));
        OK(free_matrix(&B));
    }

    teardown();
#endif
}

//------------------------------------------------------------------------------
// Clear
//------------------------------------------------------------------------------

static void test_CFL_clear(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    for (int mask = 0; mask < OPT_N_FLAGS; mask++) {
        Matrix *A;
        make_simple_matrix(&A, 3);

        OK(CFL_clear(A, mask));
        GrB_Index nvals;
        TEST_CHECK(A->nvals == 0);

        OK(free_matrix(&A));
    }

    teardown();
#endif
}

//------------------------------------------------------------------------------
// Duplicate
//------------------------------------------------------------------------------

static void test_CFL_dup(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    for (int mask = 0; mask < OPT_N_FLAGS; mask++) {
        Matrix *A, *B;
        OK(make_simple_matrix(&A, 3));
        OK(CFL_matrix_create(&B, 3, 3));

        OK(CFL_dup(A, B, mask));

        GrB_Index nvals_A, nvals_B;
        OK(GrB_Matrix_nvals (&nvals_A, A->base));
        OK(GrB_Matrix_nvals (&nvals_B, B->base));

        TEST_CHECK(nvals_A == nvals_B);
        TEST_CHECK(A->nvals == B->nvals);
        OK(free_matrix(&A));
        OK(free_matrix(&B));
    }

    teardown();
#endif
}

static void test_CFL_dup_same(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    Matrix *A;
    OK(make_simple_matrix(&A, 3));
    OK(CFL_dup(A, A, 0));

    OK(free_matrix(&A));

    teardown();
#endif
}

//------------------------------------------------------------------------------
// Format optimization
//------------------------------------------------------------------------------

static void test_CFL_format_create_rowmajor_matrix(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    Matrix *A;
    OK(make_simple_matrix(&A, 5));
    TEST_CHECK(A->is_both == false);
    TEST_CHECK(A->base_col == NULL);
    TEST_CHECK(A->base_row != NULL);
    TEST_CHECK(A->base == A->base_row);
    TEST_CHECK(A->format == GrB_ROWMAJOR);

    OK(free_matrix(&A));

    teardown();
#endif
}

// CFL_matrix_from_base must record the base's actual storage orientation,
// not assume row-major (matrix_to_format trusts the recorded format).
static void test_CFL_format_from_base_orientation(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    // A row-major base (the GraphBLAS default) keeps format == GrB_ROWMAJOR
    // and records the base in base_row.
    {
        GrB_Matrix base;
        OK(GrB_Matrix_new (&base, GrB_BOOL, 5, 5));
        Matrix *A;
        OK(CFL_matrix_from_base(&A, base));
        TEST_CHECK(A->format == GrB_ROWMAJOR);
        TEST_CHECK(A->base_row == base);
        TEST_CHECK(A->base_col == NULL);
        TEST_CHECK(A->base == A->base_row);
        OK(CFL_matrix_free(&A));
    }

    // A column-major base must yield format == GrB_COLMAJOR with the base
    // recorded in base_col (pre-fix the format was hardcoded to GrB_ROWMAJOR
    // and the base was always recorded in base_row, contradicting the format).
    {
        GrB_Matrix base;
        OK(GrB_Matrix_new (&base, GrB_BOOL, 5, 5));
        OK(GrB_set (base, GrB_COLMAJOR, GrB_STORAGE_ORIENTATION_HINT));
        Matrix *A;
        OK(CFL_matrix_from_base(&A, base));
        TEST_CHECK(A->format == GrB_COLMAJOR);
        TEST_CHECK(A->base_row == NULL);
        TEST_CHECK(A->base_col == base);
        TEST_CHECK(A->base == A->base_col);

        // The contradictory bookkeeping used to make this conversion call
        // GrB_Matrix_new on a non-NULL handle (GrB_INVALID_VALUE). It must
        // now succeed and produce a consistent both-formats matrix.
        OK(matrix_to_format(A, GrB_ROWMAJOR, true));
        TEST_CHECK(A->is_both == true);
        TEST_CHECK(A->base_row != NULL);
        TEST_CHECK(A->base_col != NULL);
        TEST_CHECK(A->base == A->base_row);
        TEST_CHECK(A->format == GrB_ROWMAJOR);
        OK(CFL_matrix_free(&A));
    }

    teardown();
#endif
}

static void test_CFL_format_to_format(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    Matrix *A;
    OK(make_simple_matrix(&A, 5));

    // same
    OK(matrix_to_format(A, GrB_ROWMAJOR, false));
    TEST_CHECK(A->is_both == false);
    TEST_CHECK(A->base_col == NULL);
    TEST_CHECK(A->base_row != NULL);
    TEST_CHECK(A->base == A->base_row);
    TEST_CHECK(A->format == GrB_ROWMAJOR);

    // switch to another
    OK(matrix_to_format(A, GrB_COLMAJOR, false));
    TEST_CHECK(A->is_both == false);
    TEST_CHECK(A->base_col != NULL);
    TEST_CHECK(A->base_row == NULL);
    TEST_CHECK(A->base == A->base_col);
    TEST_CHECK(A->format == GrB_COLMAJOR);

    // create both matrices, same format
    OK(matrix_to_format(A, GrB_COLMAJOR, true));
    TEST_CHECK(A->is_both == false);
    TEST_CHECK(A->base_col != NULL);
    TEST_CHECK(A->base_row == NULL);
    TEST_CHECK(A->base == A->base_col);
    TEST_CHECK(A->format == GrB_COLMAJOR);

    // switch to another, both
    OK(matrix_to_format(A, GrB_ROWMAJOR, true));
    TEST_CHECK(A->is_both == true);
    TEST_CHECK(A->base_col != NULL);
    TEST_CHECK(A->base_row != NULL);
    TEST_CHECK(A->base == A->base_row);
    TEST_CHECK(A->format == GrB_ROWMAJOR);

    // switch to another, when matrix already in both state
    OK(matrix_to_format(A, GrB_COLMAJOR, true));
    TEST_CHECK(A->is_both == true);
    TEST_CHECK(A->base_col != NULL);
    TEST_CHECK(A->base_row != NULL);
    TEST_CHECK(A->base == A->base_col);
    TEST_CHECK(A->format == GrB_COLMAJOR);

    OK(free_matrix(&A));

    teardown();
#endif
}

static void test_CFL_format_clear_format(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    Matrix *A;
    OK(make_simple_matrix(&A, 5));
    OK(matrix_to_format(A, GrB_ROWMAJOR, true));

    // create matrix in both state
    OK(matrix_to_format(A, GrB_COLMAJOR, true));
    OK(matrix_clear_format(A, LAGRAPH_CFL_OPT_FORMAT));

    TEST_CHECK(A->nvals == 0);

    // NULL Matrix
    GrB_Matrix old_base = A->base;
    GrB_Matrix old_base_row = A->base_row;
    GrB_Matrix old_base_col = A->base_col;
    A->base = NULL;
    A->base_row = NULL;
    A->base_col = NULL;
    NOT_OK(matrix_clear_format(A, LAGRAPH_CFL_OPT_FORMAT));

    A->base = old_base;
    A->base_row = old_base_row;
    A->base_col = old_base_col;
    OK(CFL_matrix_free(&A));

    teardown();
#endif
}

static void test_CFL_format_dup_format(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    Matrix *A, *B;
    OK(make_simple_matrix(&A, 5));
    OK(CFL_matrix_create(&B, 5, 5));

    // create matrix in both state
    OK(matrix_to_format(A, GrB_COLMAJOR, true));
    OK(matrix_dup_format(A, B, LAGRAPH_CFL_OPT_FORMAT));

    TEST_CHECK(A->nvals == B->nvals);
    TEST_CHECK(A->base != B->base);

    TEST_CHECK(compare_matrices(A, B));

    // NULL Matrix
    GrB_Matrix old_base = A->base;
    GrB_Matrix old_base_row = A->base_row;
    GrB_Matrix old_base_col = A->base_col;
    A->base = NULL;
    A->base_row = NULL;
    A->base_col = NULL;
    NOT_OK(matrix_dup_format(A, B, LAGRAPH_CFL_OPT_FORMAT));

    A->base = old_base;
    A->base_row = old_base_row;
    A->base_col = old_base_col;
    OK(CFL_matrix_free(&A));
    OK(CFL_matrix_free(&B));

    // Without optimization flag
    make_simple_matrix(&A, 5);
    CFL_matrix_create(&B, 5, 5);
    OK(matrix_to_format(A, GrB_COLMAJOR, true));
    OK(matrix_dup_format(A, B, 0));
    OK(CFL_matrix_free(&A));
    OK(CFL_matrix_free(&B));

    teardown();
#endif
}

static void test_CFL_format_mxm_second_greather_then_k(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    Matrix *A, *B, *C;
    CFL_matrix_create(&A, 5, 5);
    make_ones_matrix(&B, 5);
    CFL_matrix_create(&C, 5, 5);

    OK(matrix_to_format(A, GrB_COLMAJOR, false));
    OK(CFL_mxm(C, A, B, false, false, LAGRAPH_CFL_OPT_FORMAT));
    TEST_CHECK(C->nvals == 0);

    OK(free_matrix(&A));
    OK(free_matrix(&B));
    OK(free_matrix(&C));

    teardown();
#endif
}

static void test_CFL_format_wise_when_both(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    Matrix *A, *B;

    OK(CFL_matrix_create(&A, 5, 5));
    OK(make_ones_matrix(&B, 5));

    OK(matrix_to_format(A, GrB_COLMAJOR, true));
    OK(CFL_wise(A, A, B, false, LAGRAPH_CFL_OPT_FORMAT));
    TEST_CHECK(A->nvals == 25);

    // NULL Matrix
    GrB_Matrix old_base = A->base;
    GrB_Matrix old_base_row = A->base_row;
    GrB_Matrix old_base_col = A->base_col;
    A->base = NULL;
    A->base_row = NULL;
    A->base_col = NULL;
    NOT_OK(CFL_wise(A, A, B, false, LAGRAPH_CFL_OPT_FORMAT));
    A->base = old_base;
    A->base_row = old_base_row;
    A->base_col = old_base_col;

    OK(CFL_matrix_free(&A));
    OK(CFL_matrix_free(&B));

    teardown();
#endif
}

// An mxm whose output already holds both orientations drops the redundant
// format (matrix_drop_other_format), leaving the output in a single format.
static void test_CFL_mxm_drops_other_format(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    Matrix *A, *B, *C;
    make_simple_matrix(&A, 2);
    make_simple_matrix(&B, 2);
    CFL_matrix_create(&C, 2, 2);

    // First mxm: the output holds both orientations with base == base_col, so
    // the drop frees base_row.
    OK(matrix_to_format(C, GrB_COLMAJOR, true));
    TEST_CHECK(C->is_both == true);
    OK(CFL_mxm(C, A, B, false, false, 0));
    TEST_CHECK(C->is_both == false);
    TEST_MSG("mxm did not drop the redundant format (col-major base)");

    // Second mxm: re-establish both orientations with base == base_row, so the
    // drop frees base_col (the other branch of matrix_drop_other_format).
    OK(matrix_to_format(C, GrB_ROWMAJOR, true));
    TEST_CHECK(C->is_both == true);
    OK(CFL_mxm(C, A, B, false, false, 0));
    TEST_CHECK(C->is_both == false);
    TEST_MSG("mxm did not drop the redundant format (row-major base)");

    free_matrix(&A);
    free_matrix(&B);
    free_matrix(&C);

    teardown();
#endif
}

// Duplicating a lazy matrix into a non-lazy output is rejected with
// GrB_INVALID_OBJECT (matrix_dup_lazy requires a lazy destination).
static void test_CFL_dup_lazy_into_nonlazy(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    Matrix *input, *output;
    OK(CFL_matrix_create_lazy(&input, 5, 5));
    TEST_CHECK(input->is_lazy == true);
    OK(CFL_matrix_create(&output, 5, 5));
    TEST_CHECK(output->is_lazy == false);

    GrB_Info info = CFL_dup(output, input, LAGRAPH_CFL_OPT_LAZY);
    TEST_CHECK(info == GrB_INVALID_OBJECT);
    TEST_MSG("dup lazy into non-lazy: expected GrB_INVALID_OBJECT, got %d", (int)info);

    OK(CFL_matrix_free(&input));
    OK(CFL_matrix_free(&output));

    teardown();
#endif
}

//------------------------------------------------------------------------------
// Empty optimization
//------------------------------------------------------------------------------

static void test_CFL_empty_clear_empty_matrix(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    Matrix *A;
    CFL_matrix_create(&A, 5, 5);

    OK(CFL_clear(A, LAGRAPH_CFL_OPT_EMPTY));
    TEST_CHECK(A->nvals == 0);

    OK(CFL_matrix_free(&A));

    teardown();
#endif
}

static void test_CFL_empty_dup(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    Matrix *A, *B;
    CFL_matrix_create(&A, 5, 5);
    make_ones_matrix(&B, 5);

    OK(CFL_dup(A, B, LAGRAPH_CFL_OPT_EMPTY));
    TEST_CHECK(A->nvals == 25);

    OK(CFL_matrix_free(&A));
    OK(CFL_matrix_free(&B));

    teardown();
#endif
}

static void test_CFL_empty_mxm_one_is_empty(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    Matrix *A, *B, *C;

    // accum
    CFL_matrix_create(&A, 5, 5);
    make_ones_matrix(&B, 5);
    make_ones_matrix(&C, 5);

    OK(CFL_mxm(C, A, B, true, false, LAGRAPH_CFL_OPT_EMPTY));
    TEST_CHECK(C->nvals == 25);

    OK(CFL_matrix_free(&A));
    OK(CFL_matrix_free(&B));
    OK(CFL_matrix_free(&C));

    // without accum
    CFL_matrix_create(&A, 5, 5);
    make_ones_matrix(&B, 5);
    make_ones_matrix(&C, 5);

    OK(CFL_mxm(C, A, B, false, false, LAGRAPH_CFL_OPT_EMPTY));
    TEST_CHECK(C->nvals == 0);

    OK(CFL_matrix_free(&A));
    OK(CFL_matrix_free(&B));
    OK(CFL_matrix_free(&C));

    // output empty
    CFL_matrix_create(&A, 5, 5);
    make_ones_matrix(&B, 5);
    CFL_matrix_create(&C, 5, 5);

    OK(CFL_mxm(C, A, B, false, false, LAGRAPH_CFL_OPT_EMPTY));
    TEST_CHECK(C->nvals == 0);

    OK(CFL_matrix_free(&A));
    OK(CFL_matrix_free(&B));
    OK(CFL_matrix_free(&C));

    teardown();
#endif
}

// wise(C, A, B, accum)
// matrix may be empty and full
// we have 16 states
static void test_CFL_empty_wise(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    Matrix *A, *B, *C;

    for (GrB_Index is_first_empty = 0; is_first_empty < 2; is_first_empty++) {
        for (GrB_Index is_second_empty = 0; is_second_empty < 2; is_second_empty++) {
            for (GrB_Index is_output_empty = 0; is_output_empty < 2; is_output_empty++) {
                for (GrB_Index is_accum = 0; is_accum < 2; is_accum++) {

                    is_first_empty ? CFL_matrix_create(&A, 5, 5)
                                   : make_ones_matrix(&A, 5);
                    is_second_empty ? CFL_matrix_create(&B, 5, 5)
                                    : make_ones_matrix(&B, 5);
                    is_output_empty ? CFL_matrix_create(&C, 5, 5)
                                    : make_ones_matrix(&C, 5);

                    CFL_wise(C, A, B, is_accum, LAGRAPH_CFL_OPT_EMPTY);

                    TEST_CHECK(A->nvals == (is_first_empty ? 0 : 25));
                    TEST_CHECK(B->nvals == (is_second_empty ? 0 : 25));

                    if (is_first_empty && is_second_empty) {
                        if (!is_accum) {
                            TEST_CHECK(C->nvals == 0);
                        } else {
                            TEST_CHECK(C->nvals == (is_output_empty ? 0 : 25));
                        }
                    } else {
                        TEST_CHECK(C->nvals == 25);
                    }

                    OK(CFL_matrix_free(&A));
                    OK(CFL_matrix_free(&B));
                    OK(CFL_matrix_free(&C));
                }
            }
        }
    }

    // if output equal first argument (iadd)
    for (GrB_Index is_first_empty = 0; is_first_empty < 2; is_first_empty++) {
        for (GrB_Index is_second_empty = 0; is_second_empty < 2; is_second_empty++) {
            for (GrB_Index is_accum = 0; is_accum < 2; is_accum++) {
                is_first_empty ? CFL_matrix_create(&A, 5, 5) : make_ones_matrix(&A, 5);
                is_second_empty ? CFL_matrix_create(&B, 5, 5) : make_ones_matrix(&B, 5);

                CFL_wise(A, A, B, is_accum, LAGRAPH_CFL_OPT_EMPTY);

                TEST_CHECK(B->nvals == (is_second_empty ? 0 : 25));

                if (is_second_empty) {
                    TEST_CHECK(A->nvals == (is_first_empty ? 0 : 25));
                } else {
                    TEST_CHECK(A->nvals == 25);
                }

                OK(CFL_matrix_free(&A));
                OK(CFL_matrix_free(&B));
            }
        }
    }

    teardown();
#endif
}

static void test_CFL_empty_rsub_both_empty(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    Matrix *A, *B;
    OK(CFL_matrix_create(&A, 5, 5));
    OK(CFL_matrix_create(&B, 5, 5));

    OK(CFL_rsub(A, B, LAGRAPH_CFL_OPT_EMPTY));
    TEST_CHECK(A->nvals == 0);

    OK(free_matrix(&A));
    OK(free_matrix(&B));

    teardown();
#endif
}

//------------------------------------------------------------------------------
// Lazy optimization
//------------------------------------------------------------------------------

static void test_CFL_lazy_create(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    Matrix *A;
    CFL_matrix_create_lazy(&A, 5, 5);
    TEST_CHECK(A->base_matrices != NULL);
    TEST_CHECK(A->base_matrices_count == 1);
    TEST_CHECK(A->is_lazy == true);
    TEST_CHECK(A->nvals == 0);

    OK(free_matrix(&A));

    teardown();
#endif
}

// Create lazy matrix
// 1 0 0 0 .. 0 (count of 1: 1)
// 1 1 0 0 .. 0 (count of 1: 11)
// 1 1 1 0 .. 0 (count of 1: 111)
// . . . . .. .
// 0 0 0 0 .. 0
static GrB_Info make_lazy_matrix(Matrix **M, GrB_Index base_matrices_count) {
    GrB_Index n = 0;
    Matrix *base_matrices[base_matrices_count];
    // 1 -> 1, 2 -> 11, 3 -> 111, 4 -> 1111
    for (GrB_Index i = 0; i < base_matrices_count; i++) {
        n *= 10;
        n++;
    }

    GrB_Index tmp_n = 0;
    for (GrB_Index i = 0; i < base_matrices_count; i++) {
        tmp_n *= 10;
        tmp_n++;
        GrB_Matrix base_matrix;
        OK(GrB_Matrix_new (&base_matrix, GrB_BOOL, n, n));
        for (GrB_Index j = 0; j < tmp_n; j++) {
            // i+1 for future testing of sorting matrices
            OK(GrB_Matrix_setElement_BOOL (base_matrix, true,
                                          (i + 1) % base_matrices_count, j));
        }

        OK(CFL_matrix_from_base(&base_matrices[(i + 1) % base_matrices_count],
                                base_matrix));
    }

    Matrix *result = *M;
    OK(CFL_matrix_create_lazy(&result, n, n));

    // CFL_matrix_create_lazy installs a wrapper (owning a fresh empty base
    // matrix) in base_matrices[0]; release it before installing the test's
    // own wrappers, or that wrapper and its base matrix would be orphaned.
    OK(CFL_matrix_free(&result->base_matrices[0]));

    result->base_matrices_count = base_matrices_count;
    for (GrB_Index i = 0; i < base_matrices_count; i++) {
        result->base_matrices[i] = base_matrices[i];
    }

    OK(CFL_matrix_update(result));
    *M = result;

    return GrB_SUCCESS;
}

static void test_CFL_lazy_mxm(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    for (GrB_Index is_accum = 0; is_accum < 2; is_accum++) {
        for (GrB_Index is_reverse = 0; is_reverse < 2; is_reverse++) {
            Matrix *A, *B, *C;
            OK(make_lazy_matrix(&A, 4));
            OK(make_ones_matrix(&B, 1111));
            OK(CFL_matrix_create(&C, 1111, 1111));

            Matrix *A_base, *B_base, *C_base;
            OK(CFL_matrix_to_base(&A_base, A, LAGRAPH_CFL_OPT_LAZY));
            OK(CFL_matrix_to_base(&B_base, B, LAGRAPH_CFL_OPT_LAZY));
            OK(CFL_matrix_to_base(&C_base, C, LAGRAPH_CFL_OPT_LAZY));

            OK(CFL_mxm(C, A, B, is_accum, is_reverse, LAGRAPH_CFL_OPT_LAZY));
            OK(CFL_mxm(C_base, A_base, B_base, is_accum, is_reverse, 0));

            TEST_CHECK(compare_matrices(C, C_base));

            OK(free_matrix(&A));
            OK(free_matrix(&B));
            OK(free_matrix(&C));
            OK(free_matrix(&A_base));
            OK(free_matrix(&B_base));
            OK(free_matrix(&C_base));
        }
    }

    for (GrB_Index is_accum = 0; is_accum < 2; is_accum++) {
        for (GrB_Index is_reverse = 0; is_reverse < 2; is_reverse++) {
            Matrix *A, *B, *C;
            make_lazy_matrix(&A, 4);
            CFL_matrix_create(&B, 1111, 1111);
            CFL_matrix_create(&C, 1111, 1111);

            Matrix *A_base, *B_base, *C_base;
            OK(CFL_matrix_to_base(&A_base, A, LAGRAPH_CFL_OPT_LAZY));
            OK(CFL_matrix_to_base(&B_base, B, LAGRAPH_CFL_OPT_LAZY));
            OK(CFL_matrix_to_base(&C_base, C, LAGRAPH_CFL_OPT_LAZY));

            OK(CFL_mxm(C, A, B, is_accum, is_reverse, LAGRAPH_CFL_OPT_LAZY));
            OK(CFL_mxm(C_base, A_base, B_base, is_accum, is_reverse, 0));

            TEST_CHECK(compare_matrices(C, C_base));

            OK(free_matrix(&A));
            OK(free_matrix(&B));
            OK(free_matrix(&C));
            OK(free_matrix(&A_base));
            OK(free_matrix(&B_base));
            OK(free_matrix(&C_base));
        }
    }

    teardown();
#endif
}

static void test_CFL_lazy_wise(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    for (GrB_Index is_accum = 0; is_accum < 2; is_accum++) {
        Matrix *A, *B, *C;
        make_lazy_matrix(&A, 4);
        CFL_matrix_create(&B, 1111, 1111);
        CFL_matrix_create(&C, 1111, 1111);

        Matrix *A_base, *B_base, *C_base;
        OK(CFL_matrix_to_base(&A_base, A, LAGRAPH_CFL_OPT_LAZY));
        OK(CFL_matrix_to_base(&B_base, B, LAGRAPH_CFL_OPT_LAZY));
        OK(CFL_matrix_to_base(&C_base, C, LAGRAPH_CFL_OPT_LAZY));

        // A distinct output with a lazy first is rejected (the in-place lazy
        // merge only yields a correct result when output == first), consistent
        // with the BLOCK path.
        TEST_CHECK(CFL_wise(C, A, B, false, LAGRAPH_CFL_OPT_LAZY) == GrB_INVALID_VALUE);

        // In-place lazy wise (output == first).
        OK(CFL_wise(A, A, B, is_accum, LAGRAPH_CFL_OPT_LAZY));
        OK(CFL_wise(C_base, A_base, B_base, is_accum, 0));

        TEST_CHECK(compare_matrices(A, C_base));

        OK(free_matrix(&A));
        OK(free_matrix(&B));
        OK(free_matrix(&C));
        OK(free_matrix(&A_base));
        OK(free_matrix(&B_base));
        OK(free_matrix(&C_base));
    }

    for (GrB_Index is_accum = 0; is_accum < 2; is_accum++) {
        Matrix *A, *B, *C;
        CFL_matrix_create(&A, 1111, 1111);
        make_lazy_matrix(&B, 4);
        CFL_matrix_create(&C, 1111, 1111);

        Matrix *A_base, *B_base, *C_base;
        OK(CFL_matrix_to_base(&A_base, A, LAGRAPH_CFL_OPT_LAZY));
        OK(CFL_matrix_to_base(&B_base, B, LAGRAPH_CFL_OPT_LAZY));
        OK(CFL_matrix_to_base(&C_base, C, LAGRAPH_CFL_OPT_LAZY));

        OK(CFL_wise(C, A, B, is_accum, LAGRAPH_CFL_OPT_LAZY));
        OK(CFL_wise(C_base, A_base, B_base, is_accum, 0));

        TEST_CHECK(compare_matrices(C, C_base));

        OK(free_matrix(&A));
        OK(free_matrix(&B));
        OK(free_matrix(&C));
        OK(free_matrix(&A_base));
        OK(free_matrix(&B_base));
        OK(free_matrix(&C_base));
    }

    teardown();
#endif
}

// Components occupy disjoint ranges of positions in a 64-by-64 matrix.
static void make_component(Matrix **matrix, GrB_Index offset, GrB_Index count) {
    OK(CFL_matrix_create(matrix, 64, 64));
    for (GrB_Index i = offset; i < offset + count; i++) {
        OK(GrB_Matrix_setElement_BOOL ((*matrix)->base, true, i / 64, i % 64));
    }
    OK(CFL_matrix_update(*matrix));
}

static void make_lazy_components(Matrix **matrix, const GrB_Index *counts, GrB_Index count) {
    OK(CFL_matrix_create_lazy(matrix, 64, 64));
    OK(CFL_matrix_free(&(*matrix)->base_matrices[0]));
    (*matrix)->base_matrices_count = 0;
    OK(LAGraph_Realloc ((void **)&(*matrix)->base_matrices, count, 1,
                       sizeof (Matrix *), msg));
    GrB_Index offset = 0;
    for (GrB_Index i = 0; i < count; i++) {
        make_component(&(*matrix)->base_matrices[i], offset, counts[i]);
        (*matrix)->base_matrices_count++;
        offset += counts[i];
    }
    OK(CFL_matrix_update(*matrix));
}

static void test_CFL_lazy_merge_chain(void) {
#if LAGRAPH_SUITESPARSE
    setup();
    for (uint8_t mask = LAGRAPH_CFL_OPT_LAZY; mask < OPT_N_FLAGS; mask++) {
        if (!(mask & LAGRAPH_CFL_OPT_LAZY)) continue;
        const GrB_Index counts[] = {100, 1100};
        Matrix *A, *B, *expected;
        make_lazy_components(&A, counts, 2);
        make_component(&B, 1200, 90);
        make_component(&expected, 0, 1290);

        OK(CFL_wise(A, A, B, false, mask));
        TEST_CHECK(A->base_matrices_count == 1);
        TEST_CHECK(A->nvals == 1290);
        TEST_CHECK(compare_matrices(A, expected));

        OK(CFL_matrix_free(&A));
        OK(CFL_matrix_free(&B));
        OK(CFL_matrix_free(&expected));
    }
    teardown();
#endif
}

static void test_CFL_lazy_many_components(void) {
#if LAGRAPH_SUITESPARSE
    setup();
    for (uint8_t mask = LAGRAPH_CFL_OPT_LAZY; mask < OPT_N_FLAGS; mask++) {
        if (!(mask & LAGRAPH_CFL_OPT_LAZY)) continue;
        GrB_Index counts[60];
        for (GrB_Index i = 0; i < 60; i++) counts[i] = 1;
        Matrix *A, *B, *base, *expected;
        make_lazy_components(&A, counts, 60);

        OK(matrix_combine_lazy(A, 0, mask));
        TEST_CHECK(A->base_matrices_count == 60);
        OK(CFL_matrix_to_base(&base, A, mask));
        make_component(&expected, 0, 60);
        TEST_CHECK(compare_matrices(base, expected));
        OK(CFL_matrix_free(&base));
        OK(CFL_matrix_free(&expected));

        make_component(&B, 60, 1000);
        OK(CFL_wise(A, A, B, false, mask));
        TEST_CHECK(A->base_matrices_count == 61);
        TEST_CHECK(A->nvals == 1060);
        make_component(&expected, 0, 1060);
        TEST_CHECK(compare_matrices(A, expected));

        OK(CFL_matrix_free(&A));
        OK(CFL_matrix_free(&B));
        OK(CFL_matrix_free(&expected));
    }
    teardown();
#endif
}

// Checks that the extracted matrix is the same GrB_Matrix as the source one (it is
// moved, not copied) and that it has the expected entries
static void check_extracted_base(Matrix *A, GrB_Matrix source, GrB_Index count,
                                 uint8_t mask) {
    GrB_Matrix base = NULL;
    OK(CFL_matrix_extract_base(&base, A, mask));
    TEST_CHECK(base == source);
    TEST_MSG("Mask: %d", mask);

    Matrix *result, *expected;
    OK(CFL_matrix_from_base(&result, base));
    make_component(&expected, 0, count);
    TEST_CHECK(compare_matrices(result, expected));
    TEST_MSG("Mask: %d", mask);

    OK(CFL_matrix_free(&result));
    OK(CFL_matrix_free(&expected));
}

static void test_CFL_extract_base(void) {
#if LAGRAPH_SUITESPARSE
    setup();
    for (uint8_t mask = 0; mask < OPT_N_FLAGS; mask++) {
        // regular matrix
        {
            Matrix *A;
            make_component(&A, 0, 100);
            check_extracted_base(A, A->base, 100, mask);
            TEST_CHECK(A->base == NULL);
            OK(CFL_matrix_free(&A));
        }

        // matrix with both formats
        {
            Matrix *A;
            make_component(&A, 0, 100);
            OK(matrix_to_format(A, GrB_COLMAJOR, true));
            TEST_CHECK(A->is_both);
            check_extracted_base(A, A->base_col, 100, mask);
            TEST_CHECK(A->base_row == NULL && A->base_col == NULL);
            OK(CFL_matrix_free(&A));
        }

        // lazy matrix is merged into its largest base matrix
        {
            const GrB_Index counts[] = {10, 1000, 100};
            Matrix *A;
            make_lazy_components(&A, counts, 3);
            check_extracted_base(A, A->base_matrices[1]->base, 1110, mask);
            OK(CFL_matrix_free(&A));
        }
    }
    teardown();
#endif
}

static void *fail_lazy_realloc(void *p, size_t size) {
    (void)p;
    (void)size;
    return NULL;
}

static void test_CFL_lazy_growth_failure(void) {
#if LAGRAPH_SUITESPARSE
    OK(LG_brutal_setup (msg));
    Matrix *A, *B;
    OK(CFL_matrix_create_lazy(&A, 64, 64));
    make_component(&B, 0, 1);
    // Warm up GraphBLAS before checking the allocation count.
    OK(CFL_wise(A, A, B, false, LAGRAPH_CFL_OPT_LAZY));
    int64_t baseline = LG_nmalloc;
    LAGraph_Realloc_function = fail_lazy_realloc;
    GrB_Info info = CFL_wise(A, A, B, false, LAGRAPH_CFL_OPT_LAZY);
    LAGraph_Realloc_function = LG_brutal_realloc;

    TEST_CHECK(info == GrB_OUT_OF_MEMORY);
    TEST_CHECK(LG_nmalloc == baseline);
    TEST_CHECK(A->base_matrices_count == 1);
    TEST_CHECK(A->nvals == 1);

    OK(CFL_matrix_free(&A));
    OK(CFL_matrix_free(&B));

    const GrB_Index counts[] = {1, 1000};
    make_lazy_components(&A, counts, 2);
    Matrix *base = NULL;
    OK(CFL_matrix_to_base(&base, A, LAGRAPH_CFL_OPT_LAZY));
    OK(CFL_matrix_free(&base));
    baseline = LG_nmalloc;
    LAGraph_Realloc_function = fail_lazy_realloc;
    info = CFL_matrix_to_base(&base, A, LAGRAPH_CFL_OPT_LAZY);
    LAGraph_Realloc_function = LG_brutal_realloc;

    TEST_CHECK(info == GrB_OUT_OF_MEMORY);
    TEST_CHECK(base == NULL);
    TEST_CHECK(LG_nmalloc == baseline);
    TEST_CHECK(A->base_matrices_count == 2);
    TEST_CHECK(A->nvals == 1001);
    OK(CFL_matrix_free(&A));
    OK(LG_brutal_teardown (msg));
#endif
}

// Dup'ing a lazy matrix with more components than the output has must grow
// the output's component array (creating fresh full-size components), and
// dup'ing one with fewer must release the surplus components.
static void test_CFL_lazy_dup_grow_shrink(void) {
#if LAGRAPH_SUITESPARSE
    setup();
    for (uint8_t mask = LAGRAPH_CFL_OPT_LAZY; mask < OPT_N_FLAGS; mask++) {
        if (!(mask & LAGRAPH_CFL_OPT_LAZY)) continue;

        // Grow: 50-component input into a fresh 1-component lazy output. The
        // initial capacity is 40, so pre-fix this wrote out of bounds (and
        // dereferenced the NULL slots in between).
        {
            GrB_Index counts[50];
            for (GrB_Index i = 0; i < 50; i++) counts[i] = 1;
            Matrix *A, *C, *expected;
            make_lazy_components(&A, counts, 50);
            OK(CFL_matrix_create_lazy(&C, 64, 64));
            OK(CFL_dup(C, A, mask));
            TEST_CHECK(C->base_matrices_count == 50);
            TEST_CHECK(C->nvals == 50);
            make_component(&expected, 0, 50);
            TEST_CHECK(compare_matrices(C, expected));
            OK(CFL_matrix_free(&C));
            OK(CFL_matrix_free(&expected));
            OK(CFL_matrix_free(&A));
        }

        // Shrink: 3-component input into the 50-component output; pre-fix the
        // 47 surplus components leaked.
        {
            GrB_Index counts[50];
            for (GrB_Index i = 0; i < 50; i++) counts[i] = 1;
            const GrB_Index small_counts[] = {1, 2, 3};
            Matrix *A, *C, *S, *expected;
            make_lazy_components(&A, counts, 50);
            OK(CFL_matrix_create_lazy(&C, 64, 64));
            OK(CFL_dup(C, A, mask));
            make_lazy_components(&S, small_counts, 3);
            OK(CFL_dup(C, S, mask));
            TEST_CHECK(C->base_matrices_count == 3);
            TEST_CHECK(C->nvals == 6);
            make_component(&expected, 0, 6);
            TEST_CHECK(compare_matrices(C, expected));
            OK(CFL_matrix_free(&C));
            OK(CFL_matrix_free(&S));
            OK(CFL_matrix_free(&expected));
            OK(CFL_matrix_free(&A));
        }
    }
    teardown();
#endif
}

// A failed grow in matrix_dup_lazy must leave the output intact (original
// count, no leaked components).
static void test_CFL_lazy_dup_growth_failure(void) {
#if LAGRAPH_SUITESPARSE
    OK(LG_brutal_setup (msg));
    GrB_Index counts[50];
    for (GrB_Index i = 0; i < 50; i++) counts[i] = 1;
    Matrix *A, *C;
    make_lazy_components(&A, counts, 50);
    OK(CFL_matrix_create_lazy(&C, 64, 64));

    // Warm up the exact code path (a successful small grow) before checking
    // the allocation count.
    {
        const GrB_Index warm_counts[] = {1, 1};
        Matrix *W1, *W2;
        make_lazy_components(&W1, warm_counts, 2);
        OK(CFL_matrix_create_lazy(&W2, 64, 64));
        OK(CFL_dup(W2, W1, LAGRAPH_CFL_OPT_LAZY));
        OK(CFL_matrix_free(&W2));
        OK(CFL_matrix_free(&W1));
    }

    int64_t baseline = LG_nmalloc;
    LAGraph_Realloc_function = fail_lazy_realloc;
    GrB_Info info = CFL_dup(C, A, LAGRAPH_CFL_OPT_LAZY);
    LAGraph_Realloc_function = LG_brutal_realloc;

    TEST_CHECK(info == GrB_OUT_OF_MEMORY);
    TEST_CHECK(LG_nmalloc == baseline);
    TEST_CHECK(C->base_matrices_count == 1);
    TEST_CHECK(C->nvals == 0);

    OK(CFL_matrix_free(&C));
    OK(CFL_matrix_free(&A));
    OK(LG_brutal_teardown (msg));
#endif
}

// Allocation failures in the CFL_Matrix constructors must return
// GrB_OUT_OF_MEMORY and leak nothing. The brutal allocator tracks both
// LAGraph and GraphBLAS resources; the LAGraph_Calloc_function hook fails the
// N-th Calloc to walk the error paths in order.
static size_t calloc_count, calloc_fail_at;

static void *fail_calloc(size_t n, size_t size)
{
    if (++calloc_count == calloc_fail_at)
    {
        return NULL;
    }
    return LG_brutal_calloc (n, size);
}

static void test_CFL_matrix_create_allocation_failure(void)
{
#if LAGRAPH_SUITESPARSE
    OK(LG_brutal_setup (msg));

    // Warm up GraphBLAS caches with a successful construction before taking
    // allocation baselines.
    {
        GrB_Matrix base = NULL;
        OK(GrB_Matrix_new (&base, GrB_BOOL, 4, 4));
        Matrix *M = NULL;
        OK(CFL_matrix_from_base_lazy (&M, base));
        OK(CFL_matrix_free (&M));
    }

    // CFL_matrix_from_base_lazy: Calloc #1 = the first CFL_matrix_from_base
    // wrapper, #2 = the second, #3 = the base_matrices array.
    for (size_t fail_at = 1; fail_at <= 3; fail_at++)
    {
        // from_base_lazy takes ownership of base and frees it on failure, so
        // the baseline is taken before base is created.
        int64_t baseline = LG_nmalloc;
        GrB_Matrix base = NULL;
        OK(GrB_Matrix_new (&base, GrB_BOOL, 4, 4));
        calloc_count = 0;
        calloc_fail_at = fail_at;
        LAGraph_Calloc_function = fail_calloc;
        Matrix *M = NULL;
        GrB_Info info = CFL_matrix_from_base_lazy (&M, base);
        LAGraph_Calloc_function = LG_brutal_calloc;
        TEST_CHECK(info == GrB_OUT_OF_MEMORY);
        TEST_MSG("from_base_lazy fail_at %zu: %s", fail_at, msg);
        TEST_CHECK(LG_nmalloc == baseline);
        TEST_MSG("from_base_lazy fail_at %zu: LG_nmalloc %" PRId64
                 " baseline %" PRId64, fail_at, LG_nmalloc, baseline);
    }

    // CFL_matrix_create: Calloc #1 = the CFL_matrix_from_base wrapper.
    {
        int64_t baseline = LG_nmalloc;
        calloc_count = 0;
        calloc_fail_at = 1;
        LAGraph_Calloc_function = fail_calloc;
        Matrix *M = NULL;
        GrB_Info info = CFL_matrix_create (&M, 4, 4);
        LAGraph_Calloc_function = LG_brutal_calloc;
        TEST_CHECK(info == GrB_OUT_OF_MEMORY);
        TEST_MSG("create fail_at 1: %s", msg);
        TEST_CHECK(LG_nmalloc == baseline);
        TEST_MSG("create fail_at 1: LG_nmalloc %" PRId64
                 " baseline %" PRId64, LG_nmalloc, baseline);
    }

    OK(LG_brutal_teardown (msg));
#endif
}

// Allocation failure in the lazy mxm accumulator setup must return
// GrB_OUT_OF_MEMORY and leak nothing. With a one-component lazy first
// operand, the LAGraph_Calloc sequence of CFL_mxm (LAZY, no BLOCK) is:
// #1 the matrix_combine_lazy staging array, #2 the accs array,
// #3 the acc_matrices array, #4 the first CFL_matrix_from_base wrapper.
static void test_CFL_mxm_lazy_allocation_failure(void)
{
#if LAGRAPH_SUITESPARSE
    OK(LG_brutal_setup (msg));

    const GrB_Index counts[] = {100};
    Matrix *A, *B, *C;
    make_lazy_components(&A, counts, 1);
    make_component(&B, 0, 10);
    OK(CFL_matrix_create(&C, 64, 64));

    // Warm up the exact code path with a successful product.
    OK(CFL_mxm(C, A, B, false, false, LAGRAPH_CFL_OPT_LAZY));
    OK(CFL_matrix_free(&C));
    OK(CFL_matrix_create(&C, 64, 64));

    int64_t baseline = LG_nmalloc;
    calloc_count = 0;
    calloc_fail_at = 4;
    LAGraph_Calloc_function = fail_calloc;
    GrB_Info info = CFL_mxm(C, A, B, false, false, LAGRAPH_CFL_OPT_LAZY);
    LAGraph_Calloc_function = LG_brutal_calloc;
    TEST_CHECK(info == GrB_OUT_OF_MEMORY);
    TEST_MSG("mxm_lazy fail_at 4: %s", msg);
    TEST_CHECK(LG_nmalloc == baseline);
    TEST_MSG("mxm_lazy fail_at 4: LG_nmalloc %" PRId64
             " baseline %" PRId64, LG_nmalloc, baseline);

    OK(CFL_matrix_free(&C));
    OK(CFL_matrix_free(&A));
    OK(CFL_matrix_free(&B));
    OK(LG_brutal_teardown (msg));
#endif
}

static void test_CFL_lazy_rsub(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    // {
    //     Matrix *A, *B;
    //     OK(make_lazy_matrix(&A, 4));
    //     OK(CFL_matrix_create(&B, 1111, 1111));

    //     Matrix *A_base, *B_base;
    //     OK(CFL_matrix_to_base(&A_base, A, LAGRAPH_CFL_OPT_LAZY));
    //     OK(CFL_matrix_to_base(&B_base, B, LAGRAPH_CFL_OPT_LAZY));

    //     OK(CFL_rsub(A, B, LAGRAPH_CFL_OPT_LAZY));
    //     OK(CFL_rsub(A_base, B_base, 0));

    //     TEST_CHECK(compare_matrices(A, A_base));

    //     OK(free_matrix(&A));
    //     OK(free_matrix(&B));
    //     OK(free_matrix(&A_base));
    //     OK(free_matrix(&B_base));
    // }

    {
        Matrix *A, *B;
        OK(CFL_matrix_create(&A, 1111, 1111));
        OK(make_lazy_matrix(&B, 4));

        Matrix *A_base, *B_base;
        OK(CFL_matrix_to_base(&A_base, A, LAGRAPH_CFL_OPT_LAZY));
        OK(CFL_matrix_to_base(&B_base, B, LAGRAPH_CFL_OPT_LAZY));

        OK(CFL_rsub(A, B, LAGRAPH_CFL_OPT_LAZY));
        OK(CFL_rsub(A_base, B_base, 0));

        TEST_CHECK(compare_matrices(A, A_base));

        OK(free_matrix(&A));
        OK(free_matrix(&B));
        OK(free_matrix(&A_base));
        OK(free_matrix(&B_base));
    }

    teardown();
#endif
}

//------------------------------------------------------------------------------
// Block optimization
//------------------------------------------------------------------------------

// Create block vector
// 1 1 0 0 0 0 .
// 0 1 1 0 0 0 .
// 0 0 1 1 0 0 .
// 0 0 0 1 1 0 .
// 0 0 0 0 1 1 .
// 1 0 0 0 0 1 .
// 1 1 0 0 0 0 .
// . . . . . . .
static GrB_Info make_block_vector(Matrix **M, GrB_Index n, GrB_Index alpha,
                                  Matrix_block format) {
    GrB_Matrix result;
    switch (format) {
    case CELL:
        OK(GrB_Matrix_new (&result, GrB_BOOL, n, n));
        for (GrB_Index i = 0; i < n; i++) {
            for (GrB_Index j = 0; j < n; j++) {
                bool value = j == (i % n) || j == ((i + 1) % n) ? true : false;
                if (!value)
                    continue;

                OK(GrB_Matrix_setElement_BOOL (result, value, i, j));
            }
        }

        OK(CFL_matrix_from_base(M, result));
        break;
    case VEC_VERT:
        OK(GrB_Matrix_new (&result, GrB_BOOL, n * alpha, n));
        for (GrB_Index i = 0; i < n * alpha; i++) {
            for (GrB_Index j = 0; j < n; j++) {
                bool value = j == (i + 2 % n) || j == ((i + 3) % n) ? true : false;
                if (!value)
                    continue;

                OK(GrB_Matrix_setElement_BOOL (result, value, i, j));
            }
        }

        OK(CFL_matrix_from_base(M, result));
        break;
    case VEC_HORIZ:
        OK(GrB_Matrix_new (&result, GrB_BOOL, n, n * alpha));
        for (GrB_Index i = 0; i < n; i++) {
            for (GrB_Index j = 0; j < n * alpha; j++) {
                bool value = j == (i + 5 % n) || j == ((i + 6) % n) ? true : false;
                if (!value)
                    continue;

                OK(GrB_Matrix_setElement_BOOL (result, value, i, j));
                TEST_MSG("%d %d %d %d %d", value, i, j, n, n * alpha);
            }
        }

        OK(CFL_matrix_from_base(M, result));
        break;
    }

    return GrB_SUCCESS;
}

static void test_CFL_block_mxm(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    for (GrB_Index is_accum = 0; is_accum < 2; is_accum++) {
        for (GrB_Index is_reverse = 0; is_reverse < 2; is_reverse++) {
            for (GrB_Index first_format = 0; first_format < 3; first_format++) {
                for (GrB_Index second_format = 0; second_format < 3; second_format++) {
                    Matrix *A, *B;
                    OK(make_block_vector(&A, 20, 20, first_format));
                    OK(make_block_vector(&B, 20, 20, second_format));

                    Matrix *C;
                    if (first_format != CELL && second_format != CELL) {
                        GrB_Index nrows = first_format == VEC_HORIZ ? 20 : 20 * 20;
                        GrB_Index ncols = first_format == VEC_HORIZ ? 20 * 20 : 20;
                        CFL_matrix_create(&C, nrows, ncols);
                    } else {
                        CFL_matrix_create(&C, first_format == CELL ? 20 : 20 * 20,
                                          second_format == CELL ? 20 : 20 * 20);
                    }

                    OK(CFL_mxm(C, A, B, is_accum, is_reverse, LAGRAPH_CFL_OPT_BLOCK));

                    OK(free_matrix(&A));
                    OK(free_matrix(&B));
                    OK(free_matrix(&C));
                }
            }
        }
    }

    teardown();
#endif
}

static void test_CFL_block_mxm_cells_into_vector(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    for (GrB_Index mask = LAGRAPH_CFL_OPT_BLOCK; mask < OPT_N_FLAGS; mask++) {
        for (GrB_Index format = VEC_HORIZ; format <= VEC_VERT; format++) {
            for (GrB_Index is_accum = 0; is_accum < 2; is_accum++) {
                for (GrB_Index is_reverse = 0; is_reverse < 2; is_reverse++) {
                    for (GrB_Index is_empty = 0; is_empty < 2; is_empty++) {
                        Matrix *A, *B, *C, *expected;
                        if (mask & LAGRAPH_CFL_OPT_LAZY) {
                            OK(CFL_matrix_create_lazy(&A, 3, 3));
                        } else {
                            OK(CFL_matrix_create(&A, 3, 3));
                        }
                        GrB_Matrix base_A = A->is_lazy ? A->base_matrices[0]->base : A->base;
                        if (!is_empty) {
                            OK(GrB_Matrix_setElement_BOOL (base_A, true, 0, 1));
                        }
                        OK(CFL_matrix_create(&B, 3, 3));
                        OK(GrB_Matrix_setElement_BOOL (B->base, true, 1, 2));
                        OK(GrB_Matrix_setElement_BOOL (B->base, true, 2, 0));

                        GrB_Index nrows = format == VEC_VERT ? 9 : 3;
                        GrB_Index ncols = format == VEC_HORIZ ? 9 : 3;
                        OK(CFL_matrix_create(&C, nrows, ncols));
                        OK(CFL_matrix_create(&expected, nrows, ncols));
                        for (GrB_Index i = 0; i < 3; i++) {
                            GrB_Index row_offset = format == VEC_VERT ? 3 * i : 0;
                            GrB_Index col_offset = format == VEC_HORIZ ? 3 * i : 0;
                            OK(GrB_Matrix_setElement_BOOL (C->base, true, row_offset, col_offset));
                            if (is_accum) {
                                OK(GrB_Matrix_setElement_BOOL (expected->base, true,
                                                              row_offset, col_offset));
                            }
                            if (!is_empty) {
                                OK(GrB_Matrix_setElement_BOOL (expected->base, true,
                                                              row_offset + (is_reverse ? 2 : 0),
                                                              col_offset + (is_reverse ? 1 : 2)));
                            }
                        }

                        GrB_Info info = CFL_mxm(C, A, B, is_accum, is_reverse, mask);
                        OK(info);
                        if (info == GrB_SUCCESS) {
                            TEST_CHECK(compare_matrices(C, expected));
                        }
                        TEST_MSG("Mask: %" PRIu64 ", format: %" PRIu64 ", accum: %" PRIu64
                                 ", reverse: %" PRIu64 ", empty: %" PRIu64,
                                 mask, format, is_accum, is_reverse, is_empty);

                        OK(free_matrix(&A));
                        OK(free_matrix(&B));
                        OK(free_matrix(&C));
                        OK(free_matrix(&expected));
                    }
                }
            }
        }
    }

    teardown();
#endif
}

static void test_CFL_block_dup(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    Matrix *A, *B;

    {
        make_block_vector(&A, 20, 20, VEC_HORIZ);
        CFL_matrix_create(&B, 20 * 20, 20);

        OK(CFL_dup(B, A, LAGRAPH_CFL_OPT_BLOCK));
        TEST_CHECK(B->nvals == A->nvals);

        OK(free_matrix(&A));
        OK(free_matrix(&B));
    }

    {
        make_block_vector(&A, 20, 20, VEC_VERT);
        CFL_matrix_create(&B, 20 * 20, 20);

        OK(CFL_dup(B, A, LAGRAPH_CFL_OPT_BLOCK));
        TEST_CHECK(B->nvals == A->nvals);

        OK(free_matrix(&A));
        OK(free_matrix(&B));
    }

    {
        make_block_vector(&A, 20, 20, VEC_HORIZ);
        CFL_matrix_create(&B, 20, 20 * 20);

        OK(CFL_dup(B, A, LAGRAPH_CFL_OPT_BLOCK));
        TEST_CHECK(B->nvals == A->nvals);

        OK(free_matrix(&A));
        OK(free_matrix(&B));
    }

    {
        make_block_vector(&A, 20, 20, VEC_VERT);
        CFL_matrix_create(&B, 20, 20 * 20);

        OK(CFL_dup(B, A, LAGRAPH_CFL_OPT_BLOCK));
        TEST_CHECK(B->nvals == A->nvals);

        OK(free_matrix(&A));
        OK(free_matrix(&B));
    }

    teardown();
#endif
}

static void test_CFL_block_wise(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    {
        Matrix *A, *B, *C;
        OK(make_block_vector(&A, 20, 20, VEC_HORIZ));
        OK(make_block_vector(&B, 20, 20, VEC_HORIZ));
        OK(make_block_vector(&C, 20, 20, VEC_HORIZ));

        TEST_CHECK(CFL_wise(C, A, B, false, LAGRAPH_CFL_OPT_BLOCK) == GrB_INVALID_VALUE);

        OK(free_matrix(&A));
        OK(free_matrix(&B));
        OK(free_matrix(&C));
    }

    for (GrB_Index is_accum = 0; is_accum < 2; is_accum++) {
        for (GrB_Index is_reverse = 0; is_reverse < 2; is_reverse++) {
            for (GrB_Index first_format = 0; first_format < 3; first_format++) {
                for (GrB_Index second_format = 0; second_format < 3; second_format++) {
                    Matrix *A, *B;
                    OK(make_block_vector(&A, 20, 20, first_format));
                    OK(make_block_vector(&B, 20, 20, second_format));

                    OK(CFL_wise(A, A, B, is_accum, LAGRAPH_CFL_OPT_BLOCK));

                    OK(free_matrix(&A));
                    OK(free_matrix(&B));
                }
            }
        }
    }

    teardown();
#endif
}

static void test_CFL_block_rsub(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    for (GrB_Index is_accum = 0; is_accum < 2; is_accum++) {
        for (GrB_Index is_reverse = 0; is_reverse < 2; is_reverse++) {
            for (GrB_Index first_format = 0; first_format < 3; first_format++) {
                for (GrB_Index second_format = 0; second_format < 3; second_format++) {
                    Matrix *A, *B;
                    OK(make_block_vector(&A, 20, 20, first_format));
                    OK(make_block_vector(&B, 20, 20, second_format));

                    if ((first_format != CELL && second_format == CELL) ||
                        (first_format == CELL && second_format != CELL)) {
                        TEST_CHECK(CFL_rsub(A, B, LAGRAPH_CFL_OPT_BLOCK) == GrB_INVALID_VALUE);
                    } else {
                        OK(CFL_rsub(A, B, LAGRAPH_CFL_OPT_BLOCK));
                    }

                    OK(free_matrix(&A));
                    OK(free_matrix(&B));
                }
            }
        }
    }

    teardown();
#endif
}

static void test_CFL_block_hyper_rotate(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    // lazy
    {
        Matrix *A;
        OK(CFL_matrix_create_lazy(&A, 20 * 20, 20));

        OK(CFL_matrix_free(&A->base_matrices[0]));
        A->base_matrices_count = 0;

        Matrix *A0, *A1, *A2;
        CFL_matrix_create(&A0, 20 * 20, 20);
        CFL_matrix_create(&A1, 20 * 20, 20);
        CFL_matrix_create(&A2, 20 * 20, 20);

        A->base_matrices[0] = A0;
        A->base_matrices[1] = A1;
        A->base_matrices[2] = A2;
        A->base_matrices_count = 3;
        OK(CFL_matrix_update(A));

        OK(block_matrix_hyper_rotate_i(A, VEC_HORIZ));
        TEST_CHECK(A->nrows == 20);
        TEST_CHECK(A->ncols == 20 * 20);

        OK(free_matrix(&A));
        // free_matrix(&A0);
        // free_matrix(&A1);
        // free_matrix(&A2);
    }

    // cell
    {
        Matrix *A;
        CFL_matrix_create(&A, 5, 5);

        OK(block_matrix_hyper_rotate_i(A, VEC_HORIZ));

        OK(free_matrix(&A));
    }

    // VERT
    {
        Matrix *A;
        make_block_vector(&A, 5, 5, VEC_VERT);
        TEST_CHECK(A->nvals != 0);
        TEST_CHECK(A->is_lazy != true);

        OK(block_matrix_hyper_rotate_i(A, VEC_HORIZ));

        OK(free_matrix(&A));
    }

    // Format
    {
        Matrix *A;
        make_block_vector(&A, 5, 5, VEC_VERT);
        matrix_to_format(A, GrB_COLMAJOR, true);

        OK(block_matrix_hyper_rotate_i(A, VEC_HORIZ));
        TEST_CHECK(A->nvals != 0);
        TEST_CHECK(A->is_both = true);

        GrB_Index nrows_A, ncols_A, nrows_B, ncols_B;
        OK(GrB_Matrix_nrows (&nrows_A, A->base_row));
        OK(GrB_Matrix_ncols (&ncols_A, A->base_row));
        OK(GrB_Matrix_nrows (&nrows_B, A->base_col));
        OK(GrB_Matrix_ncols (&ncols_B, A->base_col));

        TEST_CHECK(nrows_A == nrows_B);
        TEST_CHECK(ncols_A == ncols_B);

        OK(block_matrix_hyper_rotate_i(A, VEC_VERT));

        OK(GrB_Matrix_nrows (&nrows_A, A->base_row));
        OK(GrB_Matrix_ncols (&ncols_A, A->base_row));
        OK(GrB_Matrix_nrows (&nrows_B, A->base_col));
        OK(GrB_Matrix_ncols (&ncols_B, A->base_col));

        TEST_CHECK(nrows_A == nrows_B);
        TEST_CHECK(ncols_A == ncols_B);

        OK(free_matrix(&A));
    }

    teardown();
#endif
}

static void test_CFL_block_to_diag(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    {
        Matrix *A, *B;
        OK(CFL_matrix_create(&A, 5, 5));
        OK(CFL_matrix_create(&B, 5, 5));

        GrB_Index nvals_before, nvals_after;

        OK(GrB_Matrix_nvals (&nvals_before, A->base));
        OK(block_matrix_to_diag(A, B));
        OK(GrB_Matrix_nvals (&nvals_after, A->base));

        // A didn't change
        TEST_CHECK(nvals_after == nvals_before);

        OK(free_matrix(&A));
        OK(free_matrix(&B));
    }

    teardown();
#endif
}

static void test_CFL_block_to_reduce(void) {
#if LAGRAPH_SUITESPARSE
    setup();

    Matrix *A, *B;
    OK(CFL_matrix_create(&A, 5, 5));
    OK(make_ones_matrix(&B, 5));

    // cell matrix cause just dup
    OK(block_matrix_reduce(A, B, LAGRAPH_CFL_OPT_BLOCK));
    TEST_CHECK(A->nvals == B->nvals);

    OK(free_matrix(&A));
    OK(free_matrix(&B));

    teardown();
#endif
}

//------------------------------------------------------------------------------
// TEST LIST
//------------------------------------------------------------------------------

TEST_LIST = {
    {"test_CFL_format_wise_when_both", test_CFL_format_wise_when_both},
    {"test_CFL_mxm_drops_other_format", test_CFL_mxm_drops_other_format},
    {"test_CFL_dup_lazy_into_nonlazy", test_CFL_dup_lazy_into_nonlazy},
    {"test_compare_matrices_function", test_compare_matrices_function},
    {"test CFL create and free", test_CFL_create_free},
    {"test CFL mxm", test_CFL_mxm},
    {"test CFL clear", test_CFL_clear},
    {"test CFL dup", test_CFL_dup},
    {"test_CFL_dup_same", test_CFL_dup_same},
    {"test_CFL_wise", test_CFL_wise},
    {"test_CFL_rsub", test_CFL_rsub},
    {"test_CFL_format_create_rowmajor_matrix", test_CFL_format_create_rowmajor_matrix},
    {"test_CFL_format_from_base_orientation", test_CFL_format_from_base_orientation},
    {"test_CFL_format_to_format", test_CFL_format_to_format},
    {"test_CFL_format_clear_format", test_CFL_format_clear_format},
    {"test_CFL_format_dup_format", test_CFL_format_dup_format},
    {"test_CFL_format_mxm_second_greather_then_k",
     test_CFL_format_mxm_second_greather_then_k},
    {"test_CFL_empty_clear_empty_matrix", test_CFL_empty_clear_empty_matrix},
    {"test_CFL_empty_dup", test_CFL_empty_dup},
    {"test_CFL_empty_mxm_one_is_empty", test_CFL_empty_mxm_one_is_empty},
    {"test_CFL_empty_wise", test_CFL_empty_wise},
    {"test_CFL_empty_rsub_both_empty", test_CFL_empty_rsub_both_empty},
    {"test_CFL_lazy_create", test_CFL_lazy_create},
    {"test_CFL_lazy_mxm", test_CFL_lazy_mxm},
    {"test_CFL_lazy_wise", test_CFL_lazy_wise},
    {"test_CFL_lazy_merge_chain", test_CFL_lazy_merge_chain},
    {"test_CFL_lazy_many_components", test_CFL_lazy_many_components},
    {"test_CFL_lazy_dup_grow_shrink", test_CFL_lazy_dup_grow_shrink},
    {"test_CFL_extract_base", test_CFL_extract_base},
#if !defined(GRAPHBLAS_HAS_CUDA)
    {"test_CFL_lazy_growth_failure", test_CFL_lazy_growth_failure},
    {"test_CFL_lazy_dup_growth_failure", test_CFL_lazy_dup_growth_failure},
    {"test_CFL_matrix_create_allocation_failure",
     test_CFL_matrix_create_allocation_failure},
    {"test_CFL_mxm_lazy_allocation_failure",
     test_CFL_mxm_lazy_allocation_failure},
#endif
    {"test_CFL_lazy_rsub", test_CFL_lazy_rsub},
    {"test_CFL_block_mxm", test_CFL_block_mxm},
    {"test_CFL_block_mxm_cells_into_vector", test_CFL_block_mxm_cells_into_vector},
    {"test_CFL_block_wise", test_CFL_block_wise},
    {"test_CFL_block_rsub", test_CFL_block_rsub},
    {"test_CFL_block_dup", test_CFL_block_dup},
    {"test_CFL_block_hyper_rotate", test_CFL_block_hyper_rotate},
    {"test_CFL_block_to_diag", test_CFL_block_to_diag},
    {"test_CFL_block_to_reduce", test_CFL_block_to_reduce},
    {NULL, NULL}};
