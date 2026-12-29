//------------------------------------------------------------------------------
// LAGraph/experimental/test/test_CFL_reachability_multsrc.c: test cases for
// Multiple-Source Context-Free Language Reachability Matrix-Based Algorithm
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Daniel Vlasenko, Ilhom Kombaev,
// Semyon Grigorev, St. Petersburg State University.

//------------------------------------------------------------------------------

/*
 * Note:
 * Tests than end with *_allsrc are the same as tests for CFL_reachability, with
 * all vertices selected as sources. Their behaviour should be identical to
 * CFL_reachability.
 */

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
// Tests with all vertices as sources
//====================

void test_CFL_reachability_cycle_allsrc(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aS_no_eps;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_one_cycle;
    GrB_Index src[] = {0, 1, 2};
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix output = GrB_NULL;

    GrB_Info info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                                     grammar->terms_count,
                                                     grammar->nonterms_count, grammar->rules,
                                                     grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(output,
                     "(0, 0) (0, 1) (0, 2) (1, 0) (1, 1) (1, 2) (2, 0) (2, 1) (2, 2)");
    }
    else
    {
        TEST_MSG("cycle_allsrc: multsrc failed: %s", msg);
    }

    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    GrB_free (&output);
    teardown();
#endif
}

void test_CFL_reachability_two_cycle_allsrc(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;
    GrB_Index src[] = {0, 1, 2, 3};
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix output = GrB_NULL;

    GrB_Info info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                                     grammar->terms_count,
                                                     grammar->nonterms_count, grammar->rules,
                                                     grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(output, "(0, 0) (0, 3) (1, 0) (1, 3) (2, 0) (2, 3)");
    }
    else
    {
        TEST_MSG("two_cycle_allsrc: multsrc failed: %s", msg);
    }

    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    GrB_free (&output);
    teardown();
#endif
}

void test_CFL_reachability_labels_more_than_nonterms_allsrc(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_2;
    GrB_Index src[] = {0, 1, 2};
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix output = GrB_NULL;

    GrB_Info info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                                     grammar->terms_count,
                                                     grammar->nonterms_count, grammar->rules,
                                                     grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(output, "(0, 1)");
    }
    else
    {
        TEST_MSG("labels_more_than_nonterms_allsrc: multsrc failed: %s", msg);
    }

    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    GrB_free (&output);
    teardown();
#endif
}

void test_CFL_reachability_complex_grammar_allsrc(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_complex;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_1;
    GrB_Index src[] = {0, 1, 2, 3, 4, 5, 6, 7};
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix output = GrB_NULL;

    GrB_Info info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                                     grammar->terms_count,
                                                     grammar->nonterms_count, grammar->rules,
                                                     grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(output, "(0, 7) (1, 6)");
    }
    else
    {
        TEST_MSG("complex_grammar_allsrc: multsrc failed: %s", msg);
    }

    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    GrB_free (&output);
    teardown();
#endif
}

void test_CFL_reachability_tree_allsrc(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_tree;
    GrB_Index src[] = {0, 1, 2, 3, 4, 5, 6};
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix output = GrB_NULL;

    GrB_Info info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                                     grammar->terms_count,
                                                     grammar->nonterms_count, grammar->rules,
                                                     grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(output,
                     "(0, 0) (0, 1) (0, 3) (0, 4) (1, 0) (1, 1) (1, 3) (1, 4) (2, 2) (2, 5) "
                     "(3, 0) (3, 1) (3, 3) (3, 4) (4, 0) (4, 1) (4, 3) (4, 4) (5, 2) (5, 5)");
    }
    else
    {
        TEST_MSG("tree_allsrc: multsrc failed: %s", msg);
    }

    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    GrB_free (&output);
    teardown();
#endif
}

void test_CFL_reachability_line_allsrc(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_line;
    GrB_Index src[] = {0, 1, 2, 3, 4};
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix output = GrB_NULL;

    GrB_Info info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                                     grammar->terms_count,
                                                     grammar->nonterms_count, grammar->rules,
                                                     grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(output, "(0, 4) (1, 3)");
    }
    else
    {
        TEST_MSG("line_allsrc: multsrc failed: %s", msg);
    }

    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    GrB_free (&output);
    teardown();
#endif
}

void test_CFL_reachability_two_nodes_cycle_allsrc(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_3;
    GrB_Index src[] = {0, 1};
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix output = GrB_NULL;

    GrB_Info info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                                     grammar->terms_count,
                                                     grammar->nonterms_count, grammar->rules,
                                                     grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(output, "(0, 0) (1, 0)");
    }
    else
    {
        TEST_MSG("two_nodes_cycle_allsrc: multsrc failed: %s", msg);
    }

    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    GrB_free (&output);
    teardown();
#endif
}

//================================
// Tests with some vertices as sources
//================================

void test_CFL_reachability_tree_msrc(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_tree;
    GrB_Index src[] = {2, 3};
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix output = GrB_NULL;

    GrB_Info info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                                     grammar->terms_count,
                                                     grammar->nonterms_count, grammar->rules,
                                                     grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(output, "(2, 2) (2, 5) (3, 0) (3, 1) (3, 3) (3, 4)");
    }
    else
    {
        TEST_MSG("tree_msrc: multsrc failed: %s", msg);
    }

    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    GrB_free (&output);
    teardown();
#endif
}

void test_CFL_reachability_allin_1_4(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aS_no_eps;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_whirlpool;
    GrB_Index src[] = {1, 4};
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix output = GrB_NULL;

    GrB_Info info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                                     grammar->terms_count,
                                                     grammar->nonterms_count, grammar->rules,
                                                     grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(output,
                     "(1, 0) (1, 1) (1, 2) (1, 3) (1, 4) (1, 5) (4, 0) (4, 1) (4, 2) (4, 3) "
                     "(4, 4) (4, 5)");
    }
    else
    {
        TEST_MSG("allin_1_4: multsrc failed: %s", msg);
    }

    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    GrB_free (&output);
    teardown();
#endif
}

//================================
// Tests with one source vertex
//================================

void test_CFL_reachability_cycle_onesrc(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aS_no_eps;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_one_cycle;
    GrB_Index src[] = {0};
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix output = GrB_NULL;

    GrB_Info info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                                     grammar->terms_count,
                                                     grammar->nonterms_count, grammar->rules,
                                                     grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(output, "(0, 0) (0, 1) (0, 2)");
    }
    else
    {
        TEST_MSG("cycle_onesrc: multsrc failed: %s", msg);
    }

    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    GrB_free (&output);
    teardown();
#endif
}

void test_CFL_reachability_allin_0(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aS_no_eps;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_whirlpool;
    GrB_Index src[] = {0};
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix output = GrB_NULL;

    GrB_Info info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                                     grammar->terms_count,
                                                     grammar->nonterms_count, grammar->rules,
                                                     grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(output, "");
    }
    else
    {
        TEST_MSG("allin_0: multsrc failed: %s", msg);
    }

    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    GrB_free (&output);
    teardown();
#endif
}

void test_CFL_reachability_allout_0(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aS_no_eps;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_allout;
    GrB_Index src[] = {0};
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix output = GrB_NULL;

    GrB_Info info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                                     grammar->terms_count,
                                                     grammar->nonterms_count, grammar->rules,
                                                     grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(output, "(0, 1) (0, 2) (0, 3) (0, 4)");
    }
    else
    {
        TEST_MSG("allout_0: multsrc failed: %s", msg);
    }

    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    GrB_free (&output);
    teardown();
#endif
}

void test_CFL_reachability_allout_1(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aS_no_eps;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_allout;
    GrB_Index src[] = {1};
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix output = GrB_NULL;

    GrB_Info info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                                     grammar->terms_count,
                                                     grammar->nonterms_count, grammar->rules,
                                                     grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(output, "");
    }
    else
    {
        TEST_MSG("allout_1: multsrc failed: %s", msg);
    }

    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    GrB_free (&output);
    teardown();
#endif
}

//====================
// Tests with invalid parameters
//====================

void test_CFL_reachability_invalid_rules(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb_eps;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    // Mutable copy of the rules: the test corrupts rules[0] in place.
    LAGraph_rule_WCNF *rules = NULL;
    LAGraph_Malloc ((void **)&rules, grammar->rules_count, sizeof (LAGraph_rule_WCNF), msg);
    TEST_ASSERT(rules != NULL);
    memcpy (rules, grammar->rules, grammar->rules_count * sizeof (LAGraph_rule_WCNF));

    GrB_Index src[] = {0};
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix output = GrB_NULL;

    // Rule [Variable -> _ B]
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 0, .prod_A = -1, .prod_B = 1};
    GrB_Info info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                                     grammar->terms_count,
                                                     grammar->nonterms_count, rules,
                                                     grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // Rule [_ -> A B]
    rules[0] = (LAGraph_rule_WCNF){.nonterm = -1, .prod_A = 1, .prod_B = 2};
    info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                            grammar->terms_count, grammar->nonterms_count, rules,
                                            grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // Rule [C -> A B], where C >= nonterms_count
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 10, .prod_A = 1, .prod_B = 2};
    info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                            grammar->terms_count, grammar->nonterms_count, rules,
                                            grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // Rule [C -> t], where t >= terms_count
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 0, .prod_A = 10, .prod_B = -1};
    info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                            grammar->terms_count, grammar->nonterms_count, rules,
                                            grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    LAGraph_Free ((void **)&rules, NULL);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    GrB_free (&output);
    teardown();
#endif
}

// At least one rule of form S -> _ and
// at least one source node should be present.
// nonterms_count, rules_count, src_count > 0
void test_CFL_reachability_invalid_params(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    GrB_Index src[] = {0, 1, 2};
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix output = GrB_NULL;

    // src_count = 0
    GrB_Info info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, 0, 0,
                                                     grammar->terms_count,
                                                     grammar->nonterms_count, grammar->rules,
                                                     grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // nonterms_count = 0
    info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                            grammar->terms_count, 0, grammar->rules,
                                            grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // rules_count = 0
    info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                            grammar->terms_count, grammar->nonterms_count,
                                            grammar->rules, 0, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    GrB_free (&output);
    teardown();
#endif
}

// D3: a source vertex outside the graph is rejected
void test_CFL_reachability_src_out_of_range(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    GrB_Index src[] = {4}; // the graph has 4 vertices: 0..3
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix output = GrB_NULL;

    GrB_Info info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                                     grammar->terms_count,
                                                     grammar->nonterms_count, grammar->rules,
                                                     grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    GrB_free (&output);
    teardown();
#endif
}

// output, rules, adj_matrices, src should not be NULL
void test_CFL_reachability_null_params(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    GrB_Index src[] = {0, 1, 2};
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix output = GrB_NULL;

    // adj_matrices = NULL
    GrB_Info info = LAGraph_CFL_reachability_multsrc (&output, NULL, src, src_count, 0,
                                                     grammar->terms_count,
                                                     grammar->nonterms_count, grammar->rules,
                                                     grammar->rules_count, msg);
    TEST_CHECK(info == GrB_NULL_POINTER);
    TEST_MSG("info = %d (%s)", info, msg);

    // src = NULL
    info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, NULL, src_count, 0,
                                            grammar->terms_count, grammar->nonterms_count,
                                            grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_NULL_POINTER);
    TEST_MSG("info = %d (%s)", info, msg);

    // rules = NULL
    info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                            grammar->terms_count, grammar->nonterms_count,
                                            NULL, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_NULL_POINTER);
    TEST_MSG("info = %d (%s)", info, msg);

    // output = NULL
    info = LAGraph_CFL_reachability_multsrc (NULL, adj_matrices, src, src_count, 0,
                                            grammar->terms_count, grammar->nonterms_count,
                                            grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_NULL_POINTER);
    TEST_MSG("info = %d (%s)", info, msg);

    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    GrB_free (&output);
    teardown();
#endif
}

// A grammar with an epsilon rule (S -> eps) drives the eps-rule seeding loop in
// LAGraph_CFL_reachability_multsrc. On the line 0 -a-> 1 -b-> 2 the language
// {eps} U {a^n b^n : n >= 1} accepts the diagonal (eps) and the path 0->2
// ("ab"). Expected: (0,0) (0,2) (1,1) (2,2).
void test_CFL_reachability_eps_rule(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb_eps;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_ab_line;
    GrB_Index src[] = {0, 1, 2};
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix output = GrB_NULL;

    GrB_Info info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src, src_count, 0,
                                                     grammar->terms_count,
                                                     grammar->nonterms_count, grammar->rules,
                                                     grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(output, "(0, 0) (0, 2) (1, 1) (2, 2)");
    }
    else
    {
        TEST_MSG("eps_rule: multsrc failed: %s", msg);
    }

    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    GrB_free (&output);
    teardown();
#endif
}

//------------------------------------------------------------------------------
// Explicit query nonterminal: the aSb grammar (S -> AB | AC, C -> SB,
// A -> a, B -> b; nonterminals S=0, A=1, B=2, C=3) on graph_2
// (0 -a-> 0, 0 -b-> 1, 1 -x-> 2; label x is unused by the grammar).
// A derives exactly "a" and B derives exactly "b", so:
//   nonterminal = A (1), sources = {0} -> { (0, 0) }
//   nonterminal = B (2), sources = {0} -> { (0, 1) }
//   nonterminal = B (2), sources = {1} -> { }
// An out-of-range nonterminal is rejected with GrB_INVALID_VALUE.
//------------------------------------------------------------------------------
void test_CFL_reachability_multsrc_nonterminal_param(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_2;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));

    GrB_Index src0[] = {0};
    GrB_Index src1[] = {1};
    GrB_Matrix output = GrB_NULL;

    // A (nonterminal 1) derives "a": the only a-edge is 0 -> 0.
    GrB_Info info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src0, 1, 1,
                                                     grammar->terms_count,
                                                     grammar->nonterms_count, grammar->rules,
                                                     grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(output, "(0, 0)");
    }
    else
    {
        TEST_MSG("nonterminal_param A: multsrc failed: %s", msg);
    }
    GrB_free (&output);

    // B (nonterminal 2) derives "b": the only b-edge is 0 -> 1.
    output = GrB_NULL;
    info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src0, 1, 2,
                                            grammar->terms_count,
                                            grammar->nonterms_count, grammar->rules,
                                            grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(output, "(0, 1)");
    }
    else
    {
        TEST_MSG("nonterminal_param B from 0: multsrc failed: %s", msg);
    }
    GrB_free (&output);

    // The same query from source 1: no b-edge starts at 1.
    output = GrB_NULL;
    info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src1, 1, 2,
                                            grammar->terms_count,
                                            grammar->nonterms_count, grammar->rules,
                                            grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(output, "");
    }
    else
    {
        TEST_MSG("nonterminal_param B from 1: multsrc failed: %s", msg);
    }
    GrB_free (&output);

    // Out-of-range nonterminal is rejected.
    output = GrB_NULL;
    info = LAGraph_CFL_reachability_multsrc (&output, adj_matrices, src0, 1,
                                            grammar->nonterms_count,
                                            grammar->terms_count,
                                            grammar->nonterms_count, grammar->rules,
                                            grammar->rules_count, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("nonterminal_param out-of-range: expected GrB_INVALID_VALUE, got %d: %s",
             info, msg);

    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

TEST_LIST = {
    // Tests from LAGraph_CFL_reachability as special cases
    {"test_CFL_reachability_cycle_allsrc", test_CFL_reachability_cycle_allsrc},
    {"CFL_reachability_two_cycle_allsrc", test_CFL_reachability_two_cycle_allsrc},
    {"CFL_reachability_labels_more_than_nonterms_allsrc",
     test_CFL_reachability_labels_more_than_nonterms_allsrc},
    {"CFL_reachability_complex_grammar_allsrc",
     test_CFL_reachability_complex_grammar_allsrc},
    {"CFL_reachability_tree_allsrc", test_CFL_reachability_tree_allsrc},
    {"CFL_reachability_line_allsrc", test_CFL_reachability_line_allsrc},
    {"CFL_reachability_two_nodes_cycle_allsrc",
     test_CFL_reachability_two_nodes_cycle_allsrc},
    //  Tests for some source vertices.
    {"CFL_reachability_cycle_onesrc", test_CFL_reachability_cycle_onesrc},
    {"CFL_reachability_tree_msrc", test_CFL_reachability_tree_msrc},
    {"CFL_reachability_allin_0", test_CFL_reachability_allin_0},
    {"CFL_reachability_allin_1_4", test_CFL_reachability_allin_1_4},
    {"CFL_reachability_allout_0", test_CFL_reachability_allout_0},
    {"CFL_reachability_allout_1", test_CFL_reachability_allout_1},
    //  Tests with an epsilon rule
    {"CFL_reachability_eps_rule", test_CFL_reachability_eps_rule},
    //  Explicit query nonterminal
    {"CFL_reachability_multsrc_nonterminal_param",
     test_CFL_reachability_multsrc_nonterminal_param},
    //  Tests with invalid parameters
    {"CFL_reachability_invalid_rules", test_CFL_reachability_invalid_rules},
    {"CFL_reachability_invalid_params", test_CFL_reachability_invalid_params},
    {"CFL_reachability_src_out_of_range", test_CFL_reachability_src_out_of_range},
    {"CFL_reachability_null_params", test_CFL_reachability_null_params},
    {NULL, NULL}};
