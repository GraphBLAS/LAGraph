//------------------------------------------------------------------------------
// LAGraph/experimental/test/test_CFL_extract_single_path.c: test cases for the
// Context-Free Language Single Path Extraction Algorithm
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

//------------------------------------------------------------------------------

#include "../experimental/algorithm/LAGraph_CFL_single_path_internal.h"
#include <LAGraphX.h>
#include <LAGraph_test.h>
#include <LG_Xtest.h>
#include <LG_test.h>
#include <LG_CFL_test.h>
#include <LG_CFL_test_data.h>
#include <acutest.h>
#include <inttypes.h>
#include <stdio.h>
#include <string.h>

char msg[LAGRAPH_MSG_LEN];

void setup() { LAGraph_Init(msg); }

void teardown(void) { LAGraph_Finalize(msg); }

//------------------------------------------------------------------------------
// Path-array helpers (local: the Path/PathArray types are specific to the
// single-path extraction algorithm).
//------------------------------------------------------------------------------

typedef enum  // Path type
{ empty = 0,     // Empty path - through a rule with eps
  non_empty = 1, // Path with non-zero length
  non_exist = 2  // Path does not exist
} Type_of_path;

bool is_empty_path(Path path) { return path.len == 0 && path.edges == NULL; }

bool is_non_empty_path(Path path, const GrB_Matrix *adj_matrices)
{
    if (path.len == 0)
    {
        return false;
    }
    for (GrB_Index i = 0; i < path.len; i++)
    {
        Edge cur_edge = path.edges[i];
        bool edge_exist;
        if (GrB_Matrix_extractElement_BOOL (&edge_exist, adj_matrices[cur_edge.label],
                                           cur_edge.start, cur_edge.end) != GrB_SUCCESS)
        {
            return false;
        }
    }
    return true;
}

bool is_path_array_correct(const PathArray *paths, GrB_Index expected_path_cnt)
{
    if (expected_path_cnt == 0)
    {
        return paths->capacity == 0 && paths->count == 0 && paths->paths == NULL;
    }
    return paths->capacity >= expected_path_cnt && paths->count == expected_path_cnt &&
           paths->paths != NULL;
}

// Format a path as "len: N path: r->(t)->c ..." (the original test format).
char *path_to_str(Path path)
{
    char *result_str = NULL;
    // 15 - size of "%ld->(%d)->%ld "
    // 15 - size of "len: %" PRIu64 " path: "
    // we need 16 + len * 15
    LAGraph_Malloc ((void **)&result_str, 15 + path.len * 15, sizeof (char), msg);
    result_str[0] = '\0';

    sprintf (result_str + strlen (result_str), "len: %" PRIu64 " path: ", path.len);

    if (path.len > 0)
    {
        for (GrB_Index i = 0; i < path.len; i++)
        {
            sprintf (result_str + strlen (result_str), "%" PRIu64 "->(%" PRIu64 ")->%" PRIu64 " ",
                    path.edges[i].start, path.edges[i].label, path.edges[i].end);
        }
    }

    return result_str;
}

//===================================
// Full path test with fixed vertices
//===================================

void test_CFL_extract_single_path_two_cycle_fixed(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;
    GrB_Index expected_path_cnt[16] = {1, 0, 0, 1, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 0};
    char *expected_path[16] = {
        "len: 12 path: 0->(0)->1 1->(0)->2 2->(0)->0 0->(0)->1 1->(0)->2 2->(0)->0 "
        "0->(1)->3 3->(1)->0 0->(1)->3 3->(1)->0 0->(1)->3 3->(1)->0 ",
        "",
        "",
        "len: 6 path: 0->(0)->1 1->(0)->2 2->(0)->0 0->(1)->3 3->(1)->0 0->(1)->3 ",
        "len: 4 path: 1->(0)->2 2->(0)->0 0->(1)->3 3->(1)->0 ",
        "",
        "",
        "len: 10 path: 1->(0)->2 2->(0)->0 0->(0)->1 1->(0)->2 2->(0)->0 0->(1)->3 "
        "3->(1)->0 0->(1)->3 3->(1)->0 0->(1)->3 ",
        "len: 8 path: 2->(0)->0 0->(0)->1 1->(0)->2 2->(0)->0 0->(1)->3 3->(1)->0 "
        "0->(1)->3 3->(1)->0 ",
        "",
        "",
        "len: 2 path: 2->(0)->0 0->(1)->3 ",
        "",
        "",
        "",
        ""};

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;
    PathArray paths = {0};

    OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, grammar->terms_count,
                               grammar->nonterms_count, grammar->rules, grammar->rules_count,
                               msg));

    for (GrB_Index st = 0; st < 4; st++)
    {
        for (GrB_Index en = 0; en < 4; en++)
        {
            GrB_Index idx = st * 4 + en;

            GrB_Info info = LAGraph_CFL_extract_single_path (&paths, st, en, 0, adj_matrices,
                                                            outputs, grammar->terms_count,
                                                            grammar->nonterms_count,
                                                            grammar->rules,
                                                            grammar->rules_count, msg);
            TEST_CHECK(info == GrB_SUCCESS);
            TEST_MSG("Retval = %d (%s)", info, msg);
            TEST_CHECK(is_path_array_correct(&paths, expected_path_cnt[idx]));
            TEST_MSG("Path array invalid");
            if (paths.count != 0)
            {
                char *actual = path_to_str(paths.paths[0]);
                TEST_CHECK(strcmp(expected_path[idx], actual) == 0);
                TEST_MSG("Wrong path. Actual: %s", actual);
                LAGraph_Free ((void **)&actual, NULL);
            }
            LAGraph_CFL_extract_single_path_free_outputs (&paths);
        }
    }

    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    GrB_free (&path_index_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

//==========================================
// Path type test with fixed vertices
//==========================================

void test_CFL_extract_single_path_cycle_fixed(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aS;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_one_cycle;
    GrB_Index expected_path_cnt[9] = {1, 1, 1, 1, 1, 1, 1, 1, 1};
    int expected_path[9] = {empty,     non_empty, non_empty, non_empty, empty,
                            non_empty, non_empty, non_empty, empty};

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;
    PathArray paths = {0};

    OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, grammar->terms_count,
                               grammar->nonterms_count, grammar->rules, grammar->rules_count,
                               msg));

    for (GrB_Index st = 0; st < 3; st++)
    {
        for (GrB_Index en = 0; en < 3; en++)
        {
            GrB_Index idx = st * 3 + en;

            GrB_Info info = LAGraph_CFL_extract_single_path (&paths, st, en, 0, adj_matrices,
                                                            outputs, grammar->terms_count,
                                                            grammar->nonterms_count,
                                                            grammar->rules,
                                                            grammar->rules_count, msg);
            TEST_CHECK(info == GrB_SUCCESS);
            TEST_MSG("Retval = %d (%s)", info, msg);
            TEST_CHECK(is_path_array_correct(&paths, expected_path_cnt[idx]));
            TEST_MSG("Path array invalid");
            if (paths.count != 0)
            {
                TEST_ASSERT(expected_path[idx] != non_exist);
                if (expected_path[idx] == empty)
                {
                    TEST_CHECK(is_empty_path(paths.paths[0]));
                    TEST_MSG("Path should be empty but isn't");
                }
                else
                {
                    TEST_CHECK(is_non_empty_path(paths.paths[0], adj_matrices));
                    TEST_MSG("Path should be non-empty but isn't");
                }
            }
            LAGraph_CFL_extract_single_path_free_outputs (&paths);
        }
    }

    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    GrB_free (&path_index_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_extract_single_path_labels_more_than_nonterms_fixed(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_2;
    GrB_Index expected_path_cnt[9] = {0, 1, 0, 0, 0, 0, 0, 0, 0};
    int expected_path[9] = {non_exist, non_empty, non_exist, non_exist, non_exist,
                            non_exist, non_exist, non_exist, non_exist};

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;
    PathArray paths = {0};

    OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, grammar->terms_count,
                               grammar->nonterms_count, grammar->rules, grammar->rules_count,
                               msg));

    for (GrB_Index st = 0; st < 3; st++)
    {
        for (GrB_Index en = 0; en < 3; en++)
        {
            GrB_Index idx = st * 3 + en;

            GrB_Info info = LAGraph_CFL_extract_single_path (&paths, st, en, 0, adj_matrices,
                                                            outputs, grammar->terms_count,
                                                            grammar->nonterms_count,
                                                            grammar->rules,
                                                            grammar->rules_count, msg);
            TEST_CHECK(info == GrB_SUCCESS);
            TEST_MSG("Retval = %d (%s)", info, msg);
            TEST_CHECK(is_path_array_correct(&paths, expected_path_cnt[idx]));
            TEST_MSG("Path array invalid");
            if (paths.count != 0)
            {
                TEST_ASSERT(expected_path[idx] != non_exist);
                if (expected_path[idx] == empty)
                {
                    TEST_CHECK(is_empty_path(paths.paths[0]));
                    TEST_MSG("Path should be empty but isn't");
                }
                else
                {
                    TEST_CHECK(is_non_empty_path(paths.paths[0], adj_matrices));
                    TEST_MSG("Path should be non-empty but isn't");
                }
            }
            LAGraph_CFL_extract_single_path_free_outputs (&paths);
        }
    }

    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    GrB_free (&path_index_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_extract_single_path_complex_grammar_fixed(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_complex;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_1;
    GrB_Index expected_path_cnt[64] = {0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 0,
                                    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                                    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                                    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    int expected_path[64] = {
        non_exist, non_exist, non_exist, non_exist, non_exist, non_exist, non_exist,
        non_empty, non_exist, non_exist, non_exist, non_exist, non_exist, non_exist,
        non_empty, non_exist, non_exist, non_exist, non_exist, non_exist, non_exist,
        non_exist, non_exist, non_exist, non_exist, non_exist, non_exist, non_exist,
        non_exist, non_exist, non_exist, non_exist, non_exist, non_exist, non_exist,
        non_exist, non_exist, non_exist, non_exist, non_exist, non_exist, non_exist,
        non_exist, non_exist, non_exist, non_exist, non_exist, non_exist, non_exist,
        non_exist, non_exist, non_exist, non_exist, non_exist, non_exist, non_exist,
        non_exist, non_exist, non_exist, non_exist, non_exist, non_exist, non_exist,
        non_exist};

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;
    PathArray paths = {0};

    OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, grammar->terms_count,
                               grammar->nonterms_count, grammar->rules, grammar->rules_count,
                               msg));

    for (GrB_Index st = 0; st < 8; st++)
    {
        for (GrB_Index en = 0; en < 8; en++)
        {
            GrB_Index idx = st * 8 + en;

            GrB_Info info = LAGraph_CFL_extract_single_path (&paths, st, en, 0, adj_matrices,
                                                            outputs, grammar->terms_count,
                                                            grammar->nonterms_count,
                                                            grammar->rules,
                                                            grammar->rules_count, msg);
            TEST_CHECK(info == GrB_SUCCESS);
            TEST_MSG("Retval = %d (%s)", info, msg);
            TEST_CHECK(is_path_array_correct(&paths, expected_path_cnt[idx]));
            TEST_MSG("Path array invalid");
            if (paths.count != 0)
            {
                TEST_ASSERT(expected_path[idx] != non_exist);
                if (expected_path[idx] == empty)
                {
                    TEST_CHECK(is_empty_path(paths.paths[0]));
                    TEST_MSG("Path should be empty but isn't");
                }
                else
                {
                    TEST_CHECK(is_non_empty_path(paths.paths[0], adj_matrices));
                    TEST_MSG("Path should be non-empty but isn't");
                }
            }
            LAGraph_CFL_extract_single_path_free_outputs (&paths);
        }
    }

    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    GrB_free (&path_index_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

// The path_index_matrices were built with a different grammar: a hard error,
// not a silent "no path" result.
void test_CFL_extract_single_path_inappropriate_grammar(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_grammar_wcnf *other_grammar = &LG_CFL_data_grammar_aS;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;
    PathArray paths = {0};

    OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, grammar->terms_count,
                               grammar->nonterms_count, grammar->rules, grammar->rules_count,
                               msg));

    GrB_Index st = 0, en = 0;
    GrB_Info info = LAGraph_CFL_extract_single_path (&paths, st, en, 0, adj_matrices, outputs,
                                                    other_grammar->terms_count,
                                                    other_grammar->nonterms_count,
                                                    other_grammar->rules,
                                                    other_grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("Retval = %d (%s)", info, msg);
    TEST_CHECK(is_path_array_correct(&paths, 0));
    TEST_MSG("Path array invalid after error");

    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    GrB_free (&path_index_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

// The path_index_matrices were built with a different graph: a hard error,
// not a silent "no path" result.
void test_CFL_extract_single_path_inappropriate_graph(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;
    const LG_CFL_graph *other_graph = &LG_CFL_data_graph_4;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;
    PathArray paths = {0};

    OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, grammar->terms_count,
                               grammar->nonterms_count, grammar->rules, grammar->rules_count,
                               msg));

    GrB_Index st = 0, en = 0;
    GrB_Matrix *other_adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (other_graph, &other_adj_matrices, msg));
    GrB_Info info = LAGraph_CFL_extract_single_path (&paths, st, en, 0, other_adj_matrices,
                                                    outputs, grammar->terms_count,
                                                    grammar->nonterms_count, grammar->rules,
                                                    grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("Retval = %d (%s)", info, msg);
    TEST_CHECK(is_path_array_correct(&paths, 0));
    TEST_MSG("Path array invalid after error");

    LG_CFL_free_adj_matrices (other_adj_matrices, other_graph->n_labels);
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    GrB_free (&path_index_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

//==========================================
// Path type test with NULL vertices
//==========================================

void test_CFL_extract_single_path_tree_all(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_tree;
    int expected_path[20] = {non_empty, non_empty, non_empty, non_empty, non_empty,
                             non_empty, non_empty, non_empty, non_empty, non_empty,
                             non_empty, non_empty, non_empty, non_empty, non_empty,
                             non_empty, non_empty, non_empty, non_empty, non_empty};

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;
    PathArray paths = {0};

    OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, grammar->terms_count,
                               grammar->nonterms_count, grammar->rules, grammar->rules_count,
                               msg));

    GrB_Info info = LAGraph_CFL_extract_single_path (&paths, GrB_INVALID_INDEX, GrB_INVALID_INDEX, 0, adj_matrices, outputs,
                                                    grammar->terms_count, grammar->nonterms_count,
                                                    grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    TEST_MSG("Retval = %d (%s)", info, msg);
    TEST_CHECK(is_path_array_correct(&paths, 20));
    TEST_MSG("Path array invalid");
    for (GrB_Index i = 0; i < paths.count; i++)
    {
        TEST_ASSERT(expected_path[i] != non_exist);
        if (expected_path[i] == empty)
        {
            TEST_CHECK(is_empty_path(paths.paths[i]));
            TEST_MSG("Path should be empty but isn't");
        }
        else
        {
            TEST_CHECK(is_non_empty_path(paths.paths[i], adj_matrices));
            TEST_MSG("Path should be non-empty but isn't");
        }
    }

    LAGraph_CFL_extract_single_path_free_outputs (&paths);
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    GrB_free (&path_index_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_extract_single_path_line_all(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_line;
    int expected_path[2] = {non_empty, non_empty};

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;
    PathArray paths = {0};

    OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, grammar->terms_count,
                               grammar->nonterms_count, grammar->rules, grammar->rules_count,
                               msg));

    GrB_Info info = LAGraph_CFL_extract_single_path (&paths, GrB_INVALID_INDEX, GrB_INVALID_INDEX, 0, adj_matrices, outputs,
                                                    grammar->terms_count, grammar->nonterms_count,
                                                    grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    TEST_MSG("Retval = %d (%s)", info, msg);
    TEST_CHECK(is_path_array_correct(&paths, 2));
    TEST_MSG("Path array invalid");
    for (GrB_Index i = 0; i < paths.count; i++)
    {
        TEST_ASSERT(expected_path[i] != non_exist);
        if (expected_path[i] == empty)
        {
            TEST_CHECK(is_empty_path(paths.paths[i]));
            TEST_MSG("Path should be empty but isn't");
        }
        else
        {
            TEST_CHECK(is_non_empty_path(paths.paths[i], adj_matrices));
            TEST_MSG("Path should be non-empty but isn't");
        }
    }

    LAGraph_CFL_extract_single_path_free_outputs (&paths);
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    GrB_free (&path_index_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_extract_single_path_two_nodes_cycle_all_starts(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_3;
    int expected_path[2] = {non_empty, non_empty};

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;
    PathArray paths = {0};

    OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, grammar->terms_count,
                               grammar->nonterms_count, grammar->rules, grammar->rules_count,
                               msg));

    // End is fixed at vertex 0 and start = GrB_INVALID_INDEX
    GrB_Index ed = 0;
    GrB_Info info = LAGraph_CFL_extract_single_path (&paths, GrB_INVALID_INDEX, ed, 0, adj_matrices, outputs,
                                                    grammar->terms_count, grammar->nonterms_count,
                                                    grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    TEST_MSG("Retval = %d (%s)", info, msg);
    TEST_CHECK(is_path_array_correct(&paths, 2));
    TEST_MSG("Path array invalid");
    for (GrB_Index i = 0; i < paths.count; i++)
    {
        TEST_ASSERT(expected_path[i] != non_exist);
        if (expected_path[i] == empty)
        {
            TEST_CHECK(is_empty_path(paths.paths[i]));
            TEST_MSG("Path should be empty but isn't");
        }
        else
        {
            TEST_CHECK(is_non_empty_path(paths.paths[i], adj_matrices));
            TEST_MSG("Path should be non-empty but isn't");
        }
    }

    LAGraph_CFL_extract_single_path_free_outputs (&paths);
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    GrB_free (&path_index_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_extract_single_path_with_empty_adj_matrix_all(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aS;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_4;
    int expected_path[2] = {empty, empty};

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;
    PathArray paths = {0};

    OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, grammar->terms_count,
                               grammar->nonterms_count, grammar->rules, grammar->rules_count,
                               msg));

    GrB_Info info = LAGraph_CFL_extract_single_path (&paths, GrB_INVALID_INDEX, GrB_INVALID_INDEX, 0, adj_matrices, outputs,
                                                    grammar->terms_count, grammar->nonterms_count,
                                                    grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    TEST_MSG("Retval = %d (%s)", info, msg);
    TEST_CHECK(is_path_array_correct(&paths, 2));
    TEST_MSG("Path array invalid");
    for (GrB_Index i = 0; i < paths.count; i++)
    {
        TEST_ASSERT(expected_path[i] != non_exist);
        if (expected_path[i] == empty)
        {
            TEST_CHECK(is_empty_path(paths.paths[i]));
            TEST_MSG("Path should be empty but isn't");
        }
        else
        {
            TEST_CHECK(is_non_empty_path(paths.paths[i], adj_matrices));
            TEST_MSG("Path should be non-empty but isn't");
        }
    }

    LAGraph_CFL_extract_single_path_free_outputs (&paths);
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    GrB_free (&path_index_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

//===========================
// Tests with invalid result
//===========================

void test_CFL_extract_single_path_invalid_rules(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    // Mutable copy of the rules: the test corrupts rules[0] in place.
    LAGraph_rule_WCNF *rules = NULL;
    LAGraph_Malloc ((void **)&rules, grammar->rules_count, sizeof (LAGraph_rule_WCNF), msg);
    TEST_ASSERT(rules != NULL);
    memcpy (rules, grammar->rules, grammar->rules_count * sizeof (LAGraph_rule_WCNF));

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;
    PathArray paths = {0};

    OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, grammar->terms_count,
                               grammar->nonterms_count, rules, grammar->rules_count, msg));

    GrB_Index st = 1, en = 2;

    // Rule [Variable -> _ B]
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 0, .prod_A = -1, .prod_B = 1};
    GrB_Info info = LAGraph_CFL_extract_single_path (&paths, st, en, 0, adj_matrices, outputs,
                                                    grammar->terms_count, grammar->nonterms_count,
                                                    rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("Retval = %d (%s)", info, msg);
    TEST_CHECK(is_path_array_correct(&paths, 0));
    TEST_MSG("Path array invalid after error");

    // Rule [_ -> A B]
    rules[0] = (LAGraph_rule_WCNF){.nonterm = -1, .prod_A = 1, .prod_B = 2};
    info = LAGraph_CFL_extract_single_path (&paths, st, en, 0, adj_matrices, outputs,
                                           grammar->terms_count, grammar->nonterms_count, rules,
                                           grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("Retval = %d (%s)", info, msg);
    TEST_CHECK(is_path_array_correct(&paths, 0));
    TEST_MSG("Path array invalid after error");

    // Rule [C -> A B], where C >= nonterms_count
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 10, .prod_A = 1, .prod_B = 2};
    info = LAGraph_CFL_extract_single_path (&paths, st, en, 0, adj_matrices, outputs,
                                           grammar->terms_count, grammar->nonterms_count, rules,
                                           grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("Retval = %d (%s)", info, msg);
    TEST_CHECK(is_path_array_correct(&paths, 0));
    TEST_MSG("Path array invalid after error");

    // Rule [S -> A B], where A >= nonterms_count
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 0, .prod_A = 10, .prod_B = 2};
    info = LAGraph_CFL_extract_single_path (&paths, st, en, 0, adj_matrices, outputs,
                                           grammar->terms_count, grammar->nonterms_count, rules,
                                           grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("Retval = %d (%s)", info, msg);
    TEST_CHECK(is_path_array_correct(&paths, 0));
    TEST_MSG("Path array invalid after error");

    // Rule [C -> t], where t >= terms_count
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 0, .prod_A = 10, .prod_B = -1};
    info = LAGraph_CFL_extract_single_path (&paths, st, en, 0, adj_matrices, outputs,
                                           grammar->terms_count, grammar->nonterms_count, rules,
                                           grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("Retval = %d (%s)", info, msg);
    TEST_CHECK(is_path_array_correct(&paths, 0));
    TEST_MSG("Path array invalid after error");

    LAGraph_Free ((void **)&rules, NULL);
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    GrB_free (&path_index_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

// adj_matrices, outputs, rules should not be NULL
void test_CFL_extract_single_path_null_pointers(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;
    GrB_Index st = 1, en = 2;
    GrB_Info info;

    // adj_matrices[0] = NULL; adj_matrices[1] = NULL;
    {
        GrB_Matrix *adj_matrices = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
        GrB_Type path_index_t = NULL;
        PathArray paths = {0};

        OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, grammar->terms_count,
                                   grammar->nonterms_count, grammar->rules,
                                   grammar->rules_count, msg));

        GrB_free (&adj_matrices[0]);
        GrB_free (&adj_matrices[1]);
        info = LAGraph_CFL_extract_single_path (&paths, st, en, 0, adj_matrices, outputs,
                                               grammar->terms_count, grammar->nonterms_count,
                                               grammar->rules, grammar->rules_count, msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_MSG("Retval = %d (%s)", info, msg);
        TEST_CHECK(is_path_array_correct(&paths, 0));
        TEST_MSG("Path array invalid after error");

        LG_CFL_free_outputs (outputs, grammar->nonterms_count);
        GrB_free (&path_index_t);
        LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    }

    // adj_matrices = NULL;
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
        PathArray paths = {0};

        info = LAGraph_CFL_extract_single_path (&paths, st, en, 0, NULL, outputs,
                                               grammar->terms_count, grammar->nonterms_count,
                                               grammar->rules, grammar->rules_count, msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_MSG("Retval = %d (%s)", info, msg);
        TEST_CHECK(is_path_array_correct(&paths, 0));
        TEST_MSG("Path array invalid after error");

        LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    }

    // outputs = NULL;
    {
        GrB_Matrix *adj_matrices = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
        PathArray paths = {0};

        info = LAGraph_CFL_extract_single_path (&paths, st, en, 0, adj_matrices, NULL,
                                               grammar->terms_count, grammar->nonterms_count,
                                               grammar->rules, grammar->rules_count, msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_MSG("Retval = %d (%s)", info, msg);
        TEST_CHECK(is_path_array_correct(&paths, 0));
        TEST_MSG("Path array invalid after error");

        LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    }

    // grammar.rules = NULL;
    {
        GrB_Matrix *adj_matrices = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
        PathArray paths = {0};

        info = LAGraph_CFL_extract_single_path (&paths, st, en, 0, adj_matrices, outputs,
                                               grammar->terms_count, grammar->nonterms_count,
                                               NULL, grammar->rules_count, msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_MSG("Retval = %d (%s)", info, msg);
        TEST_CHECK(is_path_array_correct(&paths, 0));
        TEST_MSG("Path array invalid after error");

        LG_CFL_free_outputs (outputs, grammar->nonterms_count);
        LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    }

    teardown();
#endif
}

// A path_index_matrices array whose entry is NULL (while the array itself is
// valid) is rejected with GrB_NULL_POINTER. This drives the null-entry
// reporting loop in LAGraph_CFL_extract_single_path.
void test_CFL_extract_single_path_null_path_index(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;
    GrB_Index st = 1, en = 2;
    GrB_Info info;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;
    PathArray paths = {0};

    OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, grammar->terms_count,
                               grammar->nonterms_count, grammar->rules,
                               grammar->rules_count, msg));

    // Null out one path-index matrix (the array itself stays valid).
    GrB_free (&outputs[0]);
    outputs[0] = NULL;

    info = LAGraph_CFL_extract_single_path (&paths, st, en, 0, adj_matrices, outputs,
                                           grammar->terms_count, grammar->nonterms_count,
                                           grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_NULL_POINTER);
    TEST_MSG("Retval = %d (%s)", info, msg);
    TEST_CHECK(is_path_array_correct(&paths, 0));
    TEST_MSG("Path array invalid after error");

    // Restore the slot so the shared free helper sees a valid (empty) matrix.
    OK(GrB_Matrix_new (&outputs[0], path_index_t, graph->n, graph->n));
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    GrB_free (&path_index_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_extract_single_path_vertex_out_the_graph(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;
    PathArray paths = {0};

    OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, grammar->terms_count,
                               grammar->nonterms_count, grammar->rules, grammar->rules_count,
                               msg));

    GrB_Index st = 4; // Vertex outside the graph
    GrB_Index en = 2;
    GrB_Info info = LAGraph_CFL_extract_single_path (&paths, st, en, 0, adj_matrices, outputs,
                                                    grammar->terms_count, grammar->nonterms_count,
                                                    grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_INDEX);
    TEST_MSG("Retval = %d (%s)", info, msg);
    TEST_CHECK(is_path_array_correct(&paths, 0));
    TEST_MSG("Path array invalid after error");

    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    GrB_free (&path_index_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

//------------------------------------------------------------------------------
// An out-of-range end vertex is rejected with GrB_INVALID_INDEX and a
// descriptive message (the start vertex is covered by the test above).
//------------------------------------------------------------------------------
void test_CFL_extract_single_path_end_vertex_out_the_graph(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;
    PathArray paths = {0};

    OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, grammar->terms_count,
                               grammar->nonterms_count, grammar->rules, grammar->rules_count,
                               msg));

    GrB_Index st = 2;
    GrB_Index en = 4; // Vertex outside the graph
    GrB_Info info = LAGraph_CFL_extract_single_path (&paths, st, en, 0, adj_matrices, outputs,
                                                    grammar->terms_count, grammar->nonterms_count,
                                                    grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_INDEX);
    TEST_MSG("Retval = %d (%s)", info, msg);
    TEST_CHECK(msg[0] != '\0'); // the error must be descriptive
    TEST_MSG("Expected a non-empty message, got: %s", msg);
    TEST_CHECK(is_path_array_correct(&paths, 0));
    TEST_MSG("Path array invalid after error");

    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    GrB_free (&path_index_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

//------------------------------------------------------------------------------
// A3: a negative nonterminal index is rejected (the lower bound of the
// [0, nonterms_count) range is validated, not only the upper bound).
//------------------------------------------------------------------------------
void test_CFL_extract_single_path_negative_nonterm(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;
    PathArray paths = {0};

    OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, grammar->terms_count,
                               grammar->nonterms_count, grammar->rules, grammar->rules_count,
                               msg));

    GrB_Index st = 0, en = 1;
    GrB_Info info = LAGraph_CFL_extract_single_path (&paths, st, en, -1, adj_matrices, outputs,
                                                    grammar->terms_count, grammar->nonterms_count,
                                                    grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("Retval = %d (%s)", info, msg);
    TEST_CHECK(is_path_array_correct(&paths, 0));
    TEST_MSG("Path array invalid after error");

    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    GrB_free (&path_index_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

//------------------------------------------------------------------------------
// JA10: an empty (0 x 0) graph has no paths; the algorithm returns success
// with an empty PathArray instead of underflowing n - 1.
//------------------------------------------------------------------------------
void test_CFL_extract_single_path_empty_graph(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_empty;

    // A 0 x 0 graph: one empty adjacency matrix per terminal.
    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;
    PathArray paths = {0};

    OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, grammar->terms_count,
                               grammar->nonterms_count, grammar->rules, grammar->rules_count,
                               msg));

    // start = end = GrB_INVALID_INDEX: all pairs of the (empty) vertex set.
    GrB_Info info = LAGraph_CFL_extract_single_path (&paths, GrB_INVALID_INDEX, GrB_INVALID_INDEX, 0, adj_matrices, outputs,
                                                    grammar->terms_count, grammar->nonterms_count,
                                                    grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    TEST_MSG("Retval = %d (%s)", info, msg);
    TEST_CHECK(is_path_array_correct(&paths, 0));
    TEST_MSG("Path array invalid");

    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    GrB_free (&path_index_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

//------------------------------------------------------------------------------
// JA11: a path-index matrix inconsistent with the grammar/graph is a hard
// error (GrB_INVALID_VALUE), not a silent "no path". A height-1 entry is
// planted at (0, 2) in the matrix of nonterminal A: A derives only the single
// terminal 'a', and the graph has no 'a' (nor 'b') edge from 0 to 2, so no
// rule can explain the entry.
//------------------------------------------------------------------------------
void test_CFL_extract_single_path_inconsistent_path_index(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;
    PathArray paths = {0};

    OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, grammar->terms_count,
                               grammar->nonterms_count, grammar->rules, grammar->rules_count,
                               msg));

    PathIndex fake = {.middle = 0, .height = 1};
    // The generic setter dispatches a void * operand to the UDT variant.
    OK(GrB_Matrix_setElement (outputs[1], (void *)&fake, 0, 2));

    GrB_Index st = 0, en = 2;
    GrB_Info info = LAGraph_CFL_extract_single_path (&paths, st, en, 1, adj_matrices, outputs,
                                                    grammar->terms_count, grammar->nonterms_count,
                                                    grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("Retval = %d (%s)", info, msg);
    TEST_CHECK(is_path_array_correct(&paths, 0));
    TEST_MSG("Path array invalid after error");

    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    GrB_free (&path_index_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

//------------------------------------------------------------------------------
// The path-index matrices were built from grammar G1 (B -> C D), but the
// extraction runs under grammar G2 (B -> c): the stored height-2 index of B
// at (1, 3) has no binary rule left to explain it, so the right-half
// recursion fails with GrB_INVALID_VALUE and the caller must release the
// already-extracted left half before propagating the error.
//------------------------------------------------------------------------------
void test_CFL_extract_single_path_inconsistent_right_half(void)
{
#if LAGRAPH_SUITESPARSE
    setup();

    // G1 (build): S -> AB, A -> a, B -> CD, C -> c, D -> d.
    // Terms: [0 a] [1 c] [2 d]; nonterms: [0 S] [1 A] [2 B] [3 C] [4 D].
    const LAGraph_rule_WCNF rules_g1[] = {
        {0, 1, 2}, {1, 0, -1}, {2, 3, 4}, {3, 1, -1}, {4, 2, -1}
    };
    // G2 (extract): S -> AB, A -> a, B -> c.
    // Terms: [0 a] [1 c]; nonterms: [0 S] [1 A] [2 B].
    const LAGraph_rule_WCNF rules_g2[] = {
        {0, 1, 2}, {1, 0, -1}, {2, 1, -1}
    };
    // Graph: 0 -(a)-> 1 -(c)-> 2 -(d)-> 3.
    const LG_CFL_edge edges[] = {
        {0, 1, 0}, {1, 2, 1}, {2, 3, 2}
    };
    const LG_CFL_graph graph = {4, 3, edges, 3};

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (&graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, 5, msg));
    GrB_Type path_index_t = NULL;

    OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, 3, 5,
                                rules_g1, 5, msg));

    // G2 classification: no eps rules; term rules 1 (A -> a) and 2 (B -> c);
    // binary rule 0 (S -> AB).
    const GrB_Index term_rules[] = {1, 2};
    const GrB_Index bin_rules[] = {0};
    Path path = {0};
    GrB_Info info = LAGraph_CFL_extract_single_path_internal (&path, 0, 3, 0,
                                adj_matrices, outputs, 2, 3, rules_g2,
                                NULL, 0, term_rules, 2, bin_rules, 1, msg);
    TEST_CHECK (info == GrB_INVALID_VALUE);
    TEST_MSG ("Retval = %d (%s)", info, msg);
    TEST_CHECK (is_empty_path (path));
    TEST_MSG ("Path must be empty after error");

    LG_CFL_free_outputs (outputs, 5);
    GrB_free (&path_index_t);
    LG_CFL_free_adj_matrices (adj_matrices, 3);
    teardown();
#endif
}

//------------------------------------------------------------------------------
// Allocation failure in the final edge-array assembly of a successful
// extraction must return GrB_OUT_OF_MEMORY and release the sub-path edges.
// For the height-2 path S(0, 2) the LAGraph_Calloc sequence is: #1 the left
// half (A -> a), #2 the right half (B -> b), #3 the merged output array.
//------------------------------------------------------------------------------
static size_t extract_calloc_count, extract_calloc_fail_at;

static void *fail_extract_calloc(size_t n, size_t size)
{
    if (++extract_calloc_count == extract_calloc_fail_at)
    {
        return NULL;
    }
    return LG_brutal_calloc (n, size);
}

void test_CFL_extract_single_path_allocation_failure(void)
{
#if LAGRAPH_SUITESPARSE
    OK(LG_brutal_setup (msg));

    // S -> AB, A -> a, B -> b. Terms: [0 a] [1 b]; nonterms: [0 S] [1 A] [2 B].
    const LAGraph_rule_WCNF rules[] = {
        {0, 1, 2}, {1, 0, -1}, {2, 1, -1}
    };
    // Graph: 0 -(a)-> 1 -(b)-> 2.
    const LG_CFL_edge edges[] = {
        {0, 1, 0}, {1, 2, 1}
    };
    const LG_CFL_graph graph = {3, 2, edges, 2};

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (&graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, 3, msg));
    GrB_Type path_index_t = NULL;

    OK(LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices, 2, 3,
                                rules, 3, msg));

    const GrB_Index term_rules[] = {1, 2};
    const GrB_Index bin_rules[] = {0};

    // Warm up: a successful extraction of the height-2 path S(0, 2).
    {
        Path path = {0};
        OK(LAGraph_CFL_extract_single_path_internal (&path, 0, 2, 0,
                               adj_matrices, outputs, 2, 3, rules,
                               NULL, 0, term_rules, 2, bin_rules, 1, msg));
        TEST_CHECK (path.len == 2);
        LAGraph_Free ((void **)&path.edges, NULL);
    }

    int64_t baseline = LG_nmalloc;
    extract_calloc_count = 0;
    extract_calloc_fail_at = 3;
    LAGraph_Calloc_function = fail_extract_calloc;
    Path path = {0};
    GrB_Info info = LAGraph_CFL_extract_single_path_internal (&path, 0, 2, 0,
                               adj_matrices, outputs, 2, 3, rules,
                               NULL, 0, term_rules, 2, bin_rules, 1, msg);
    LAGraph_Calloc_function = LG_brutal_calloc;
    TEST_CHECK (info == GrB_OUT_OF_MEMORY);
    TEST_MSG ("extract fail_at 3: %s", msg);
    TEST_CHECK (LG_nmalloc == baseline);
    TEST_MSG ("extract fail_at 3: LG_nmalloc %" PRId64
              " baseline %" PRId64, LG_nmalloc, baseline);
    // len is assigned before the failing Calloc; the edges array must not
    // have been allocated (the sub-path edges were released above).
    TEST_CHECK (path.edges == NULL);
    TEST_MSG ("Edges array must be NULL after error");

    LG_CFL_free_outputs (outputs, 3);
    GrB_free (&path_index_t);
    LG_CFL_free_adj_matrices (adj_matrices, 2);
    OK(LG_brutal_teardown (msg));
#endif
}

TEST_LIST = {
#if LAGRAPH_SUITESPARSE
    {"CFL_extract_single_path_two_cycle_fixed",
     test_CFL_extract_single_path_two_cycle_fixed},
    {"CFL_extract_single_path_cycle_fixed", test_CFL_extract_single_path_cycle_fixed},
    {"CFL_extract_single_path_labels_more_than_nonterms_fixed",
     test_CFL_extract_single_path_labels_more_than_nonterms_fixed},
    {"CFL_extract_single_path_complex_grammar_fixed",
     test_CFL_extract_single_path_complex_grammar_fixed},
    {"CFL_extract_single_path_tree_all", test_CFL_extract_single_path_tree_all},
    {"CFL_extract_single_path_line_all", test_CFL_extract_single_path_line_all},
    {"CFL_extract_single_path_two_nodes_cycle_all_starts",
     test_CFL_extract_single_path_two_nodes_cycle_all_starts},
    {"CFL_extract_single_path_with_empty_adj_matrix_all",
     test_CFL_extract_single_path_with_empty_adj_matrix_all},
    {"CFL_extract_single_path_inappropriate_grammar",
     test_CFL_extract_single_path_inappropriate_grammar},
    {"CFL_extract_single_path_inappropriate_graph",
     test_CFL_extract_single_path_inappropriate_graph},
    {"CFL_extract_single_path_invalid_rules", test_CFL_extract_single_path_invalid_rules},
    {"CFL_extract_single_path_null_pointers", test_CFL_extract_single_path_null_pointers},
    {"CFL_extract_single_path_null_path_index",
     test_CFL_extract_single_path_null_path_index},
    {"CFL_extract_single_path_vertex_out_the_graph",
     test_CFL_extract_single_path_vertex_out_the_graph},
    {"CFL_extract_single_path_end_vertex_out_the_graph",
     test_CFL_extract_single_path_end_vertex_out_the_graph},
    {"CFL_extract_single_path_negative_nonterm",
     test_CFL_extract_single_path_negative_nonterm},
    {"CFL_extract_single_path_empty_graph",
     test_CFL_extract_single_path_empty_graph},
    {"CFL_extract_single_path_inconsistent_path_index",
     test_CFL_extract_single_path_inconsistent_path_index},
    {"CFL_extract_single_path_inconsistent_right_half",
     test_CFL_extract_single_path_inconsistent_right_half},
    {"CFL_extract_single_path_allocation_failure",
     test_CFL_extract_single_path_allocation_failure},
#endif
    {NULL, NULL}};
