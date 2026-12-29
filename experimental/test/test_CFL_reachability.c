//------------------------------------------------------------------------------
// LAGraph/experimental/test/test_CFL_reachability.c: test cases for the
// Context-Free Language Reachability matrix-based algorithm
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Ilhom Kombaev, Semyon Grigorev,
// St. Petersburg State University.

//------------------------------------------------------------------------------

#include <LAGraphX.h>
#include <LAGraph_test.h>
#include <LG_Xtest.h>
#include <LG_test.h>
#include <LG_CFL_test.h>
#include <LG_CFL_test_data.h>
#include <acutest.h>
#include <stdio.h>
#include <string.h>

char msg[LAGRAPH_MSG_LEN];

void setup() { LAGraph_Init(msg); }

void teardown(void) { LAGraph_Finalize(msg); }

// Check that the Boolean result matrix equals the expected "(r, c) ..." string.
#define check_result(matrix, expected)                                                   \
    do                                                                                   \
    {                                                                                    \
        char *actual = LG_CFL_bool_matrix_to_str (matrix, msg);                           \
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

void test_CFL_reachability_cycle(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aS;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_one_cycle;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));

    GrB_Info info = LAGraph_CFL_reachability (outputs, adj_matrices, grammar->terms_count,
                                             grammar->nonterms_count, grammar->rules,
                                             grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(outputs[0],
                     "(0, 0) (0, 1) (0, 2) (1, 0) (1, 1) (1, 2) (2, 0) (2, 1) (2, 2)");
    }
    else
    {
        TEST_MSG("cycle: reachability failed: %s", msg);
    }

    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_reachability_two_cycle(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));

    GrB_Info info = LAGraph_CFL_reachability (outputs, adj_matrices, grammar->terms_count,
                                             grammar->nonterms_count, grammar->rules,
                                             grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(outputs[0], "(0, 0) (0, 3) (1, 0) (1, 3) (2, 0) (2, 3)");
    }
    else
    {
        TEST_MSG("two_cycle: reachability failed: %s", msg);
    }

    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_reachability_labels_more_than_nonterms(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_2;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));

    GrB_Info info = LAGraph_CFL_reachability (outputs, adj_matrices, grammar->terms_count,
                                             grammar->nonterms_count, grammar->rules,
                                             grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(outputs[0], "(0, 1)");
    }
    else
    {
        TEST_MSG("labels_more_than_nonterms: reachability failed: %s", msg);
    }

    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_reachability_complex_grammar(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_complex;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_1;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));

    GrB_Info info = LAGraph_CFL_reachability (outputs, adj_matrices, grammar->terms_count,
                                             grammar->nonterms_count, grammar->rules,
                                             grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(outputs[0], "(0, 7) (1, 6)");
    }
    else
    {
        TEST_MSG("complex_grammar: reachability failed: %s", msg);
    }

    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_reachability_tree(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_tree;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));

    GrB_Info info = LAGraph_CFL_reachability (outputs, adj_matrices, grammar->terms_count,
                                             grammar->nonterms_count, grammar->rules,
                                             grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(outputs[0],
                     "(0, 0) (0, 1) (0, 3) (0, 4) (1, 0) (1, 1) (1, 3) (1, 4) (2, 2) (2, 5) "
                     "(3, 0) (3, 1) (3, 3) (3, 4) (4, 0) (4, 1) (4, 3) (4, 4) (5, 2) (5, 5)");
    }
    else
    {
        TEST_MSG("tree: reachability failed: %s", msg);
    }

    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_reachability_line(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_line;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));

    GrB_Info info = LAGraph_CFL_reachability (outputs, adj_matrices, grammar->terms_count,
                                             grammar->nonterms_count, grammar->rules,
                                             grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(outputs[0], "(0, 4) (1, 3)");
    }
    else
    {
        TEST_MSG("line: reachability failed: %s", msg);
    }

    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_reachability_two_nodes_cycle(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_3;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));

    GrB_Info info = LAGraph_CFL_reachability (outputs, adj_matrices, grammar->terms_count,
                                             grammar->nonterms_count, grammar->rules,
                                             grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(outputs[0], "(0, 0) (1, 0)");
    }
    else
    {
        TEST_MSG("two_nodes_cycle: reachability failed: %s", msg);
    }

    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_reachability_with_empty_adj_matrix(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aS;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_4;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));

    GrB_Info info = LAGraph_CFL_reachability (outputs, adj_matrices, grammar->terms_count,
                                             grammar->nonterms_count, grammar->rules,
                                             grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(outputs[0], "(0, 0) (1, 1)");
    }
    else
    {
        TEST_MSG("with_empty_adj_matrix: reachability failed: %s", msg);
    }

    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

//====================
// Tests with invalid result
//====================

void test_CFL_reachability_invalid_rules(void)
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

    // Rule [Variable -> _ B]
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 0, .prod_A = -1, .prod_B = 1};
    GrB_Info info = LAGraph_CFL_reachability (outputs, adj_matrices, grammar->terms_count,
                                             grammar->nonterms_count, rules,
                                             grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // Rule [_ -> A B]
    rules[0] = (LAGraph_rule_WCNF){.nonterm = -1, .prod_A = 1, .prod_B = 2};
    info = LAGraph_CFL_reachability (outputs, adj_matrices, grammar->terms_count,
                                    grammar->nonterms_count, rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // Rule [C -> A B], where C >= nonterms_count
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 10, .prod_A = 1, .prod_B = 2};
    info = LAGraph_CFL_reachability (outputs, adj_matrices, grammar->terms_count,
                                    grammar->nonterms_count, rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // Rule [S -> A B], where A >= nonterms_count
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 0, .prod_A = 10, .prod_B = 2};
    info = LAGraph_CFL_reachability (outputs, adj_matrices, grammar->terms_count,
                                    grammar->nonterms_count, rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // Rule [C -> t], where t >= terms_count
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 0, .prod_A = 10, .prod_B = -1};
    info = LAGraph_CFL_reachability (outputs, adj_matrices, grammar->terms_count,
                                    grammar->nonterms_count, rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    LAGraph_Free ((void **)&rules, NULL);
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_reachability_many_invalid_rules(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    // 200 invalid rules: the comma-separated index list in the error message
    // overflows LAGRAPH_MSG_LEN and must truncate safely (regression test for
    // the size_t underflow in ADD_INDEX_TO_ERROR_RULE).
    LAGraph_rule_WCNF *rules = NULL;
    OK(LG_CFL_build_invalid_rules (200, &rules, msg));

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));

    GrB_Info info = LAGraph_CFL_reachability (outputs, adj_matrices, grammar->terms_count,
                                             grammar->nonterms_count, rules, 200, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    if (info != GrB_INVALID_VALUE)
    {
        TEST_MSG("many_invalid_rules: expected GrB_INVALID_VALUE, got %d (%s)", info, msg);
    }

    LAGraph_Free ((void **)&rules, NULL);
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_reachability_null_pointers(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;
    GrB_Info info;

    // adj_matrices[0] = NULL; adj_matrices[1] = NULL;
    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_free (&adj_matrices[0]);
    GrB_free (&adj_matrices[1]);
    info = LAGraph_CFL_reachability (outputs, adj_matrices, grammar->terms_count,
                                    grammar->nonterms_count, grammar->rules,
                                    grammar->rules_count, msg);
    TEST_CHECK(info == GrB_NULL_POINTER);
    TEST_MSG("info = %d (%s)", info, msg);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    adj_matrices = NULL;

    // adj_matrices = NULL;
    info = LAGraph_CFL_reachability (outputs, adj_matrices, grammar->terms_count,
                                    grammar->nonterms_count, grammar->rules,
                                    grammar->rules_count, msg);
    TEST_CHECK(info == GrB_NULL_POINTER);
    TEST_MSG("info = %d (%s)", info, msg);

    // outputs = NULL;
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    outputs = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    info = LAGraph_CFL_reachability (outputs, adj_matrices, grammar->terms_count,
                                    grammar->nonterms_count, grammar->rules,
                                    grammar->rules_count, msg);
    TEST_CHECK(info == GrB_NULL_POINTER);
    TEST_MSG("info = %d (%s)", info, msg);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    adj_matrices = NULL;

    // grammar.rules = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    info = LAGraph_CFL_reachability (outputs, adj_matrices, grammar->terms_count,
                                    grammar->nonterms_count, NULL, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_NULL_POINTER);
    TEST_MSG("info = %d (%s)", info, msg);
    LG_CFL_free_outputs (outputs, grammar->nonterms_count);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);

    teardown();
#endif
}

TEST_LIST = {{"CFL_reachability_complex_grammar", test_CFL_reachability_complex_grammar},
             {"CFL_reachability_cycle", test_CFL_reachability_cycle},
             {"CFL_reachability_two_cycle", test_CFL_reachability_two_cycle},
             {"CFL_reachability_labels_more_than_nonterms",
              test_CFL_reachability_labels_more_than_nonterms},
             {"CFL_reachability_tree", test_CFL_reachability_tree},
             {"CFL_reachability_line", test_CFL_reachability_line},
             {"CFL_reachability_two_nodes_cycle", test_CFL_reachability_two_nodes_cycle},
             {"CFG_reach_basic_invalid_rules", test_CFL_reachability_invalid_rules},
             {"CFG_reach_many_invalid_rules", test_CFL_reachability_many_invalid_rules},
             {"test_CFL_reachability_with_empty_adj_matrix",
              test_CFL_reachability_with_empty_adj_matrix},
             #if !defined ( GRAPHBLAS_HAS_CUDA )
             {"CFG_reachability_null_pointers", test_CFL_reachability_null_pointers},
             #endif
             {NULL, NULL}};
