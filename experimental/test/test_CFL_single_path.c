//------------------------------------------------------------------------------
// LAGraph/experimental/test/test_CFL_single_path.c: test cases for the
// Context-Free Language single-witness-path algorithm
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

//------------------------------------------------------------------------------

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

// Format the PathIndex-UDT result matrix as
// "(r, c): middle=m height=h (r, c): middle=m height=h ...".
static char *output_to_str(GrB_Matrix M)
{
    GrB_Index nnz = 0;
    OK(GrB_Matrix_nvals (&nnz, M));
    GrB_Index *row = NULL;
    GrB_Index *col = NULL;
    PathIndex *val = NULL;
    LAGraph_Malloc ((void **)&row, nnz, sizeof (GrB_Index), msg);
    LAGraph_Malloc ((void **)&col, nnz, sizeof (GrB_Index), msg);
    LAGraph_Malloc ((void **)&val, nnz, sizeof (PathIndex), msg);

    OK(GrB_Matrix_extractTuples_UDT (row, col, val, &nnz, M));

    char *result_str = NULL;
    // 33 - size of "(%ld, %ld): middle=%ld height=%d "
    LAGraph_Malloc ((void **)&result_str, nnz * 33, sizeof (char), msg);
    result_str[0] = '\0';

    for (GrB_Index i = 0; i < nnz; i++)
    {
        sprintf (result_str + strlen (result_str),
                "(%" PRIu64 ", %" PRIu64 "): middle=%" PRIu64 " height=%" PRIu64 " ",
                row[i], col[i], val[i].middle, val[i].height);
    }

    LAGraph_Free ((void **)&row, NULL);
    LAGraph_Free ((void **)&col, NULL);
    LAGraph_Free ((void **)&val, NULL);

    return result_str;
}

// Check that the UDT result matrix equals the expected string.
#define check_result(matrix, expected)                                                   \
    do                                                                                   \
    {                                                                                    \
        char *actual = output_to_str(matrix);                                            \
        TEST_CHECK(actual != NULL && strcmp(expected, actual) == 0);                     \
        if (actual != NULL)                                                              \
        {                                                                                \
            TEST_MSG("expected: %s\nactual:   %s", expected, actual);                    \
            LAGraph_Free ((void **)&actual, NULL);                                         \
        }                                                                                \
    } while (0)

//====================
// Tests with valid result
//====================

void test_CFL_single_path_cycle(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aS;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_one_cycle;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;

    GrB_Info info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                            grammar->terms_count, grammar->nonterms_count,
                                            grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(outputs[0],
                     "(0, 0): middle=0 height=1 "
                     "(0, 1): middle=0 height=1 "
                     "(0, 2): middle=1 height=2 "
                     "(1, 0): middle=2 height=2 "
                     "(1, 1): middle=1 height=1 "
                     "(1, 2): middle=1 height=1 "
                     "(2, 0): middle=2 height=1 "
                     "(2, 1): middle=0 height=2 "
                     "(2, 2): middle=2 height=1 ");
    }
    else
    {
        TEST_MSG("cycle: single_path failed: %s", msg);
    }

    GrB_free (&path_index_t);
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_single_path_two_cycle(void)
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

    GrB_Info info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                            grammar->terms_count, grammar->nonterms_count,
                                            grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(outputs[0],
                     "(0, 0): middle=1 height=12 "
                     "(0, 3): middle=1 height=6 "
                     "(1, 0): middle=2 height=4 "
                     "(1, 3): middle=2 height=10 "
                     "(2, 0): middle=0 height=8 "
                     "(2, 3): middle=0 height=2 ");
    }
    else
    {
        TEST_MSG("two_cycle: single_path failed: %s", msg);
    }

    GrB_free (&path_index_t);
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_single_path_labels_more_than_nonterms(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_2;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;

    GrB_Info info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                            grammar->terms_count, grammar->nonterms_count,
                                            grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(outputs[0], "(0, 1): middle=0 height=2 ");
    }
    else
    {
        TEST_MSG("labels_more_than_nonterms: single_path failed: %s", msg);
    }

    GrB_free (&path_index_t);
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_single_path_complex_grammar(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_complex;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_1;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;

    GrB_Info info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                            grammar->terms_count, grammar->nonterms_count,
                                            grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(outputs[0],
                     "(0, 7): middle=4 height=4 "
                     "(1, 6): middle=2 height=5 ");
    }
    else
    {
        TEST_MSG("complex_grammar: single_path failed: %s", msg);
    }

    GrB_free (&path_index_t);
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_single_path_tree(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_tree;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;

    GrB_Info info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                            grammar->terms_count, grammar->nonterms_count,
                                            grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(outputs[0],
                     "(0, 0): middle=2 height=2 "
                     "(0, 1): middle=2 height=2 "
                     "(0, 3): middle=2 height=4 "
                     "(0, 4): middle=2 height=4 "
                     "(1, 0): middle=2 height=2 "
                     "(1, 1): middle=2 height=2 "
                     "(1, 3): middle=2 height=4 "
                     "(1, 4): middle=2 height=4 "
                     "(2, 2): middle=6 height=2 "
                     "(2, 5): middle=6 height=2 "
                     "(3, 0): middle=5 height=4 "
                     "(3, 1): middle=5 height=4 "
                     "(3, 3): middle=5 height=2 "
                     "(3, 4): middle=5 height=2 "
                     "(4, 0): middle=5 height=4 "
                     "(4, 1): middle=5 height=4 "
                     "(4, 3): middle=5 height=2 "
                     "(4, 4): middle=5 height=2 "
                     "(5, 2): middle=6 height=2 "
                     "(5, 5): middle=6 height=2 ");
    }
    else
    {
        TEST_MSG("tree: single_path failed: %s", msg);
    }

    GrB_free (&path_index_t);
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_single_path_line(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_line;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;

    GrB_Info info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                            grammar->terms_count, grammar->nonterms_count,
                                            grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(outputs[0],
                     "(0, 4): middle=1 height=4 "
                     "(1, 3): middle=2 height=2 ");
    }
    else
    {
        TEST_MSG("line: single_path failed: %s", msg);
    }

    GrB_free (&path_index_t);
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_single_path_two_nodes_cycle(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_3;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;

    GrB_Info info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                            grammar->terms_count, grammar->nonterms_count,
                                            grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(outputs[0],
                     "(0, 0): middle=1 height=4 "
                     "(1, 0): middle=0 height=2 ");
    }
    else
    {
        TEST_MSG("two_nodes_cycle: single_path failed: %s", msg);
    }

    GrB_free (&path_index_t);
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_single_path_with_empty_adj_matrix(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aS;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_4;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type path_index_t = NULL;

    GrB_Info info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                            grammar->terms_count, grammar->nonterms_count,
                                            grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(outputs[0],
                     "(0, 0): middle=0 height=1 "
                     "(1, 1): middle=1 height=1 ");
    }
    else
    {
        TEST_MSG("with_empty_adj_matrix: single_path failed: %s", msg);
    }

    GrB_free (&path_index_t);
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

//====================
// Tests with invalid result
//====================

void test_CFL_single_path_invalid_rules(void)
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

    // Rule [Variable -> _ B]
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 0, .prod_A = -1, .prod_B = 1};
    GrB_Info info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                            grammar->terms_count, grammar->nonterms_count,
                                            rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // Rule [_ -> A B]
    rules[0] = (LAGraph_rule_WCNF){.nonterm = -1, .prod_A = 1, .prod_B = 2};
    info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                   grammar->terms_count, grammar->nonterms_count, rules,
                                   grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // Rule [C -> A B], where C >= nonterms_count
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 10, .prod_A = 1, .prod_B = 2};
    info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                   grammar->terms_count, grammar->nonterms_count, rules,
                                   grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // Rule [S -> A B], where A >= nonterms_count
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 0, .prod_A = 10, .prod_B = 2};
    info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                   grammar->terms_count, grammar->nonterms_count, rules,
                                   grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // Rule [C -> t], where t >= terms_count
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 0, .prod_A = 10, .prod_B = -1};
    info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                   grammar->terms_count, grammar->nonterms_count, rules,
                                   grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    LAGraph_Free ((void **)&rules, NULL);
    GrB_free (&path_index_t);
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_single_path_null_pointers(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;
    GrB_Info info;
    GrB_Type path_index_t = NULL;

    // adj_matrices[0] = NULL; adj_matrices[1] = NULL;
    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_free (&adj_matrices[0]);
    GrB_free (&adj_matrices[1]);
    info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                   grammar->terms_count, grammar->nonterms_count,
                                   grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_NULL_POINTER);
    TEST_MSG("info = %d (%s)", info, msg);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    adj_matrices = NULL;

    // adj_matrices = NULL;
    info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                   grammar->terms_count, grammar->nonterms_count,
                                   grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_NULL_POINTER);
    TEST_MSG("info = %d (%s)", info, msg);

    // outputs = NULL;
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    outputs = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                   grammar->terms_count, grammar->nonterms_count,
                                   grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_NULL_POINTER);
    TEST_MSG("info = %d (%s)", info, msg);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    adj_matrices = NULL;

    // grammar.rules = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                   grammar->terms_count, grammar->nonterms_count, NULL,
                                   grammar->rules_count, msg);
    TEST_CHECK(info == GrB_NULL_POINTER);
    TEST_MSG("info = %d (%s)", info, msg);
    GrB_free (&path_index_t);
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);

    teardown();
#endif
}

TEST_LIST = {
#if LAGRAPH_SUITESPARSE
    {"CFL_reachability_cycle", test_CFL_single_path_cycle},
    {"CFL_path_two_cycle", test_CFL_single_path_two_cycle},
    {"CFL_single_path_labels_more_than_nonterms",
     test_CFL_single_path_labels_more_than_nonterms},
    {"CFL_single_path_complex_grammar", test_CFL_single_path_complex_grammar},
    {"CFL_single_path_tree", test_CFL_single_path_tree},
    {"CFL_single_path_line", test_CFL_single_path_line},
    {"CFL_single_path_two_nodes_cycle", test_CFL_single_path_two_nodes_cycle},
    {"CFL_single_path_with_empty_adj_matrix", test_CFL_single_path_with_empty_adj_matrix},
    {"CFL_single_path_invalid_rules", test_CFL_single_path_invalid_rules},
    {"CFL_single_path_null_pointers", test_CFL_single_path_null_pointers},
#endif
    {NULL, NULL}};
