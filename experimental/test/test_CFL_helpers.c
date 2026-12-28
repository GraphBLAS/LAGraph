//------------------------------------------------------------------------------
// LAGraph/experimental/test/test_CFL_helpers.c: test cases for the shared
// CFL-r helpers (LAGraph_CFL_common, LAGraph_CFL_msg, LAGraph_CFL_RSM_common)
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

//------------------------------------------------------------------------------

#include "../algorithm/LAGraph_CFL_common.h"
#include "../algorithm/LAGraph_CFL_msg.h"
#include "../algorithm/LAGraph_CFL_RSM_internal.h"
#include <LAGraph.h>
#include <LAGraphX.h>
#include <LAGraph_test.h>
#include <LG_CFL_test.h>
#include <LG_CFL_test_data.h>
#include <LG_test.h>
#include <GraphBLAS.h>
#include <acutest.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

char msg[LAGRAPH_MSG_LEN];

void setup(void) { LAGraph_Init(msg); }

void teardown(void) { LAGraph_Finalize(msg); }

// Check that the Boolean vector `result` holds exactly `expected`.
static void check_vector_set(GrB_Vector result, const GrB_Index *expected,
                             GrB_Index n_expected, const char *test_name)
{
    GrB_Index nvals = 0;
    OK(GrB_Vector_nvals (&nvals, result));
    TEST_CHECK (nvals == n_expected);
    TEST_MSG ("%s: expected %" PRIu64 " entries, got %" PRIu64, test_name,
              n_expected, nvals);
    if (nvals == 0) return;
    GrB_Index *idx = (GrB_Index *)malloc (nvals * sizeof (GrB_Index));
    bool *val = (bool *)malloc (nvals * sizeof (bool));
    if (!TEST_CHECK(idx != NULL && val != NULL)) { free (idx); free (val); return; }
    OK(GrB_Vector_extractTuples_BOOL (idx, val, &nvals, result));
    for (GrB_Index k = 0; k < nvals; k++)
    {
        TEST_CHECK (val[k]);
        TEST_MSG ("%s: entry %" PRIu64 " must be true", test_name, idx[k]);
        bool found = false;
        for (GrB_Index j = 0; j < n_expected; j++)
            if (expected[j] == idx[k]) found = true;
        TEST_CHECK (found);
        TEST_MSG ("%s: unexpected entry %" PRIu64, test_name, idx[k]);
    }
    free (idx);
    free (val);
}

//------------------------------------------------------------------------------
// LAGraph_CFL_add_to_msg: prefix on first append, plain append afterwards,
// NULL-buffer tolerance, and no-op once the buffer is full.
//------------------------------------------------------------------------------
void test_CFL_add_to_msg(void)
{
    setup();

    char buf[LAGRAPH_MSG_LEN];
    size_t len = 0;
    buf[0] = '\0';
    LAGraph_CFL_add_to_msg (buf, &len, "test.c", 42, "hello %" PRIu64, (GrB_Index)7);
    TEST_CHECK (strcmp (buf, "LAGraph failure (file test.c, line 42): hello 7") == 0);
    TEST_MSG ("buf = %s", buf);
    TEST_CHECK (len == strlen (buf));

    LAGraph_CFL_add_to_msg (buf, &len, "other.c", 9, " world");
    TEST_CHECK (strcmp (buf, "LAGraph failure (file test.c, line 42): hello 7 world") == 0);
    TEST_CHECK (len == strlen (buf));

    // NULL buffer: accepted and ignored, *msg_len untouched.
    size_t null_len = 0;
    LAGraph_CFL_add_to_msg (NULL, &null_len, "test.c", 1, "ignored");
    TEST_CHECK (null_len == 0);

    // A full buffer ignores further appends.
    memset (buf, 'x', LAGRAPH_MSG_LEN);
    buf[LAGRAPH_MSG_LEN - 1] = '\0';
    len = LAGRAPH_MSG_LEN;
    LAGraph_CFL_add_to_msg (buf, &len, "test.c", 1, "extra");
    TEST_CHECK (len == LAGRAPH_MSG_LEN);
    TEST_CHECK (buf[0] == 'x' && buf[LAGRAPH_MSG_LEN - 2] == 'x');

    // An over-long first append is truncated to the buffer, and the next
    // append is a no-op.
    buf[0] = '\0';
    len = 0;
    char long_frag[400];
    memset (long_frag, 'y', sizeof (long_frag) - 1);
    long_frag[sizeof (long_frag) - 1] = '\0';
    LAGraph_CFL_add_to_msg (buf, &len, "test.c", 1, "%s", long_frag);
    TEST_CHECK (strlen (buf) == LAGRAPH_MSG_LEN - 1);
    TEST_CHECK (len >= LAGRAPH_MSG_LEN);
    size_t before = len;
    LAGraph_CFL_add_to_msg (buf, &len, "test.c", 1, "extra");
    TEST_CHECK (len == before);

    teardown();
}

//------------------------------------------------------------------------------
// LAGraph_CFL_identity_matrix / LAGraph_CFL_nvals.
//------------------------------------------------------------------------------
void test_CFL_identity_matrix_and_nvals(void)
{
    setup();

    GrB_Matrix I = NULL;
    OK(LAGraph_CFL_identity_matrix (&I, 0));
    GrB_Index nv = 99;
    OK(LAGraph_CFL_nvals (&nv, I, NULL));
    TEST_CHECK (nv == 0);
    GrB_free (&I);

    OK(LAGraph_CFL_identity_matrix (&I, 3));
    OK(LAGraph_CFL_nvals (&nv, I, NULL));
    TEST_CHECK (nv == 3);
    GrB_Index idx[3], idx_col[3];
    bool val[3];
    GrB_Index n = 3;
    OK(GrB_Matrix_extractTuples_BOOL (idx, idx_col, val, &n, I));
    for (GrB_Index k = 0; k < 3; k++)
    {
        TEST_CHECK (val[k] && idx[k] == idx_col[k]);
        TEST_MSG ("identity entry (%" PRIu64 ", %" PRIu64 ")", idx[k], idx_col[k]);
    }
    GrB_free (&I);

    GrB_Matrix A = NULL;
    OK(GrB_Matrix_new (&A, GrB_BOOL, 2, 2));
    OK(GrB_Matrix_setElement_BOOL (A, true, 0, 1));
    OK(GrB_Matrix_setElement_BOOL (A, true, 1, 1));
    OK(LAGraph_CFL_nvals (&nv, A, NULL));
    TEST_CHECK (nv == 2);
    GrB_free (&A);

    teardown();
}

//------------------------------------------------------------------------------
// LAGraph_CFL_bool_semiring: field values and the false bottom scalar.
//------------------------------------------------------------------------------
void test_CFL_bool_semiring(void)
{
#if LAGRAPH_SUITESPARSE
    setup();

    CFL_Semiring semiring;
    memset (&semiring, 0, sizeof (semiring));
    OK(LAGraph_CFL_bool_semiring (&semiring, msg));
    TEST_CHECK (semiring.type == GrB_BOOL);
    TEST_CHECK (semiring.semiring == GrB_LOR_LAND_SEMIRING_BOOL);
    TEST_CHECK (semiring.add == GxB_ANY_BOOL);
    TEST_CHECK (semiring.init_path == GxB_PAIR_BOOL);
    TEST_CHECK (semiring.get_nvals == LAGraph_CFL_nvals);
    bool bottom = true;
    OK(GrB_Scalar_extractElement_BOOL (&bottom, semiring.bottom_scalar));
    TEST_CHECK (!bottom);
    GrB_free (&semiring.bottom_scalar);

    teardown();
#endif
}

//------------------------------------------------------------------------------
// LAGraph_CFL_alloc_rule_arrays / LAGraph_CFL_free_rule_arrays, including
// failure of each of the three allocations.
//------------------------------------------------------------------------------
static size_t helpers_calloc_count, helpers_calloc_fail_at;

static void *fail_helpers_calloc(size_t n, size_t size)
{
    if (++helpers_calloc_count == helpers_calloc_fail_at) return NULL;
    return LG_brutal_calloc (n, size);
}

void test_CFL_alloc_rule_arrays(void)
{
    setup();

    GrB_Index *eps = NULL, *term = NULL, *bin = NULL;
    OK(LAGraph_CFL_alloc_rule_arrays (&eps, &term, &bin, 0, msg));
    LAGraph_CFL_free_rule_arrays (&eps, &term, &bin);
    TEST_CHECK (eps == NULL && term == NULL && bin == NULL);

    OK(LAGraph_CFL_alloc_rule_arrays (&eps, &term, &bin, 3, msg));
    TEST_CHECK (eps != NULL && term != NULL && bin != NULL);
    if (eps != NULL && term != NULL && bin != NULL)
        for (GrB_Index i = 0; i < 3; i++)
            TEST_CHECK (eps[i] == 0 && term[i] == 0 && bin[i] == 0);
    LAGraph_CFL_free_rule_arrays (&eps, &term, &bin);
    TEST_CHECK (eps == NULL && term == NULL && bin == NULL);

    teardown();
}

void test_CFL_alloc_rule_arrays_allocation_failure(void)
{
#if LAGRAPH_SUITESPARSE
    OK(LG_brutal_setup (msg));

    int64_t baseline = LG_nmalloc;

    for (size_t fail_at = 1; fail_at <= 3; fail_at++)
    {
        GrB_Index *eps = NULL, *term = NULL, *bin = NULL;
        helpers_calloc_count = 0;
        helpers_calloc_fail_at = fail_at;
        LAGraph_Calloc_function = fail_helpers_calloc;
        GrB_Info info = LAGraph_CFL_alloc_rule_arrays (&eps, &term, &bin, 3, msg);
        LAGraph_Calloc_function = LG_brutal_calloc;
        TEST_CHECK (info == GrB_OUT_OF_MEMORY);
        TEST_MSG ("fail_at %zu: info %d, msg %s", fail_at, (int)info, msg);
        // All three pointers must be left NULL and nothing leaked.
        TEST_CHECK (eps == NULL && term == NULL && bin == NULL);
        TEST_CHECK (LG_nmalloc == baseline);
        TEST_MSG ("fail_at %zu: LG_nmalloc %" PRId64 ", baseline %" PRId64,
                  fail_at, LG_nmalloc, baseline);
    }

    OK(LG_brutal_teardown (msg));
#endif
}

//------------------------------------------------------------------------------
// LAGraph_CFL_find_null_matrices: no nulls, one null, several nulls.
//------------------------------------------------------------------------------
void test_CFL_find_null_matrices(void)
{
    setup();

    GrB_Matrix m0 = NULL, m1 = NULL, m2 = NULL;
    OK(GrB_Matrix_new (&m0, GrB_BOOL, 2, 2));
    OK(GrB_Matrix_new (&m1, GrB_BOOL, 2, 2));
    OK(GrB_Matrix_new (&m2, GrB_BOOL, 2, 2));

    char buf[LAGRAPH_MSG_LEN];
    size_t len = 0;
    buf[0] = '\0';
    GrB_Matrix all[] = {m0, m1, m2};
    OK(LAGraph_CFL_find_null_matrices (all, 0, "adj", buf, &len));
    OK(LAGraph_CFL_find_null_matrices (all, 3, "adj", buf, &len));
    TEST_CHECK (len == 0 && buf[0] == '\0');

    GrB_Matrix one_null[] = {m0, NULL, m2};
    len = 0; buf[0] = '\0';
    TEST_CHECK (LAGraph_CFL_find_null_matrices (one_null, 3, "adj", buf, &len)
                == GrB_NULL_POINTER);
    TEST_CHECK (strstr (buf, "adj with these indexes are null: 1") != NULL);
    TEST_MSG ("buf = %s", buf);

    GrB_Matrix two_nulls[] = {NULL, m1, NULL};
    len = 0; buf[0] = '\0';
    TEST_CHECK (LAGraph_CFL_find_null_matrices (two_nulls, 3, "term", buf, &len)
                == GrB_NULL_POINTER);
    TEST_CHECK (strstr (buf, "term with these indexes are null: 0, 2") != NULL);
    TEST_MSG ("buf = %s", buf);

    GrB_free (&m0);
    GrB_free (&m1);
    GrB_free (&m2);
    teardown();
}

//------------------------------------------------------------------------------
// cfl_rsm_check_inputs: valid inputs, and each validator's error arm.
//------------------------------------------------------------------------------
void test_CFL_rsm_check_inputs(void)
{
    setup();

    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;
    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {0, 1};
    GrB_Index V = 0;
    OK(cfl_rsm_check_inputs (rsm, graph_term, sources, 2, &V, msg));
    TEST_CHECK (V == graph->n);

    TEST_CHECK (cfl_rsm_check_inputs (NULL, graph_term, sources, 2, &V, msg)
                == GrB_NULL_POINTER);
    TEST_CHECK (cfl_rsm_check_inputs (rsm, NULL, sources, 2, &V, msg)
                == GrB_NULL_POINTER);
    TEST_CHECK (cfl_rsm_check_inputs (rsm, graph_term, sources, 0, &V, msg)
                == GrB_INVALID_VALUE);
    TEST_CHECK (cfl_rsm_check_inputs (rsm, graph_term, NULL, 1, &V, msg)
                == GrB_NULL_POINTER);
    GrB_Index bad_source[] = {graph->n};
    TEST_CHECK (cfl_rsm_check_inputs (rsm, graph_term, bad_source, 1, &V, msg)
                == GrB_INVALID_INDEX);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// cfl_rsm_finalize_result / cfl_rsm_extract_reachable on a hand-built
// summary: reachable[j] = OR_i summary[i][j] * source_indicator[i].
//------------------------------------------------------------------------------
void test_CFL_rsm_finalize_result(void)
{
    setup();

    // Summary (3 x 3): row 1 reaches columns 0 and 2; other rows empty.
    GrB_Matrix summary = NULL;
    OK(GrB_Matrix_new (&summary, GrB_BOOL, 3, 3));
    OK(GrB_Matrix_setElement_BOOL (summary, true, 1, 0));
    OK(GrB_Matrix_setElement_BOOL (summary, true, 1, 2));

    GrB_Index sources[] = {1};
    const GrB_Index expected[] = {0, 2};
    GrB_Vector result = NULL;
    OK(cfl_rsm_finalize_result (&result, summary, sources, 1, msg));
    check_vector_set (result, expected, 2, "finalize {1}");
    GrB_free (&result);

    // Source 0 alone reaches nothing; both sources together behave as {1}.
    GrB_Index sources01[] = {0, 1};
    OK(cfl_rsm_finalize_result (&result, summary, sources01, 2, msg));
    check_vector_set (result, expected, 2, "finalize {0,1}");
    GrB_free (&result);

    // extract_reachable fills a caller-allocated vector.
    OK(GrB_Vector_new (&result, GrB_BOOL, 3));
    OK(cfl_rsm_extract_reachable (&result, summary, sources, 1, msg));
    check_vector_set (result, expected, 2, "extract {1}");
    GrB_free (&result);

    GrB_free (&summary);
    teardown();
}

//------------------------------------------------------------------------------
// cfl_rsm_finalize_result with the LAGraph_Malloc for the source-indicator
// values failing: the error must propagate and the reachable vector must
// be left allocated for the caller to free, with no leak.
//------------------------------------------------------------------------------
static size_t helpers_malloc_count, helpers_malloc_fail_at;

static void *fail_helpers_malloc(size_t size)
{
    if (++helpers_malloc_count == helpers_malloc_fail_at) return NULL;
    return LG_brutal_malloc (size);
}

void test_CFL_rsm_finalize_result_allocation_failure(void)
{
#if LAGRAPH_SUITESPARSE
    OK(LG_brutal_setup (msg));

    GrB_Matrix summary = NULL;
    OK(GrB_Matrix_new (&summary, GrB_BOOL, 2, 2));
    OK(GrB_Matrix_setElement_BOOL (summary, true, 1, 0));
    int64_t baseline = LG_nmalloc;

    GrB_Index sources[] = {1};
    helpers_malloc_count = 0;
    helpers_malloc_fail_at = 1;
    LAGraph_Malloc_function = fail_helpers_malloc;
    GrB_Vector result = NULL;
    GrB_Info info = cfl_rsm_finalize_result (&result, summary, sources, 1, msg);
    LAGraph_Malloc_function = LG_brutal_malloc;
    TEST_CHECK (info == GrB_OUT_OF_MEMORY);
    TEST_MSG ("info %d, msg %s", (int)info, msg);
    // The reachable vector was allocated before the failing call; the
    // caller owns it on error and must free it.
    TEST_CHECK (result != NULL);
    GrB_free (&result);
    TEST_CHECK (LG_nmalloc == baseline);
    TEST_MSG ("LG_nmalloc %" PRId64 ", baseline %" PRId64, LG_nmalloc, baseline);

    GrB_free (&summary);
    OK(LG_brutal_teardown (msg));
#endif
}

TEST_LIST = {
    {"CFL_helpers_add_to_msg", test_CFL_add_to_msg},
    {"CFL_helpers_identity_matrix_and_nvals", test_CFL_identity_matrix_and_nvals},
    {"CFL_helpers_bool_semiring", test_CFL_bool_semiring},
    {"CFL_helpers_alloc_rule_arrays", test_CFL_alloc_rule_arrays},
    {"CFL_helpers_alloc_rule_arrays_allocation_failure",
     test_CFL_alloc_rule_arrays_allocation_failure},
    {"CFL_helpers_find_null_matrices", test_CFL_find_null_matrices},
    {"CFL_helpers_rsm_check_inputs", test_CFL_rsm_check_inputs},
    {"CFL_helpers_rsm_finalize_result", test_CFL_rsm_finalize_result},
    {"CFL_helpers_rsm_finalize_result_allocation_failure",
     test_CFL_rsm_finalize_result_allocation_failure},
    {NULL, NULL}};
