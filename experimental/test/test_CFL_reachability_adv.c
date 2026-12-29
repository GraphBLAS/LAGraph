//------------------------------------------------------------------------------
// LAGraph/experimental/test/test_CFL_reachability_adv.c: test cases for the
// Advanced Context-Free Language Reachability Matrix-Based Algorithm
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Ilhom Kombaev, Semyon Grigorev,
// St. Petersburg State University; Aleksey Churkin, Moscow
// Institute of Physics and Technology.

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

// Check that the Boolean result matrix of symbol `sym` equals `expected`.
#define check_result(sym, expected)                                                      \
    do                                                                                   \
    {                                                                                    \
        char *actual = LG_CFL_bool_matrix_to_str (outputs[sym], msg);                     \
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

void test_CFL_indexed(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_reach_adv_indexed_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_reach_adv_5;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, 0, grammar->symbols_amount, &adj_matrices, msg));

    for (GrB_Index mask = 0; mask < 16; mask++)
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

        GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices,
                                                     grammar->symbols_amount, grammar->rules,
                                                     grammar->rules_count, mask, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        TEST_MSG("mask = %" PRIu64 ", info = %d (%s)", mask, info, msg);
        if (info == GrB_SUCCESS)
        {
            check_result(4, "(0, 2)");
        }

        LG_CFL_free_outputs (outputs, grammar->symbols_amount);
    }

    LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
    teardown();
#endif
}

void test_CFL_indexed_2(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_reach_adv_indexed2_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_reach_adv_7;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, 0, grammar->symbols_amount, &adj_matrices, msg));

    for (GrB_Index mask = 0; mask < 16; mask++)
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

        GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices,
                                                     grammar->symbols_amount, grammar->rules,
                                                     grammar->rules_count, mask, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        TEST_MSG("mask = %" PRIu64 ", info = %d (%s)", mask, info, msg);
        if (info == GrB_SUCCESS)
        {
            check_result(4, "(0, 0) (0, 1) (1, 1)");
        }

        LG_CFL_free_outputs (outputs, grammar->symbols_amount);
    }

    LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
    teardown();
#endif
}

void test_CFL_indexed_nonterm_only(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_reach_adv_nonterm_only_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_reach_adv_nonterm_only;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, 0, grammar->symbols_amount, &adj_matrices, msg));

    GrB_Matrix expected = NULL;
    OK(GrB_Matrix_new (&expected, GrB_BOOL, graph->n, graph->n));
    OK(GrB_Matrix_setElement_BOOL (expected, true, 0, 2));
    OK(GrB_Matrix_setElement_BOOL (expected, true, 2, 1));

    for (GrB_Index mask = 0; mask < 16; mask++)
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

        GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices,
                                                     grammar->symbols_amount, grammar->rules,
                                                     grammar->rules_count, mask, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        TEST_MSG("mask = %" PRIu64 ", info = %d (%s)", mask, info, msg);
        if (info == GrB_SUCCESS)
        {
            for (GrB_Index i = 0; i < (GrB_Index)grammar->symbols_amount; i++)
            {
                if (i >= 2)
                {
                    // Terminals have no outputs.
                    TEST_CHECK(outputs[i] == NULL);
                    TEST_MSG("mask = %" PRIu64 ", symbol = %" PRIu64, mask, i);
                    continue;
                }

                bool equal = false;
                OK(LAGraph_Matrix_IsEqual (&equal, outputs[i], expected, msg));
                TEST_CHECK(equal);
                TEST_MSG("mask = %" PRIu64 ", symbol = %" PRIu64, mask, i);
            }
        }

        LG_CFL_free_outputs (outputs, grammar->symbols_amount);
    }

    GrB_free (&expected);
    LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
    teardown();
#endif
}

void test_CFL_indexed_simple(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_reach_adv_indexed_simple_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_reach_adv_6;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, 0, grammar->symbols_amount, &adj_matrices, msg));

    for (GrB_Index mask = 0; mask < 16; mask++)
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

        GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices,
                                                     grammar->symbols_amount, grammar->rules,
                                                     grammar->rules_count, mask, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        TEST_MSG("mask = %" PRIu64 ", info = %d (%s)", mask, info, msg);
        if (info == GrB_SUCCESS)
        {
            check_result(3, "(0, 1)");
        }

        LG_CFL_free_outputs (outputs, grammar->symbols_amount);
    }

    LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
    teardown();
#endif
}

void test_CFL_indexed_simple_exploded(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_reach_adv_indexed_exploded_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_reach_adv_6;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, 0, grammar->symbols_amount, &adj_matrices, msg));

    for (GrB_Index mask = 0; mask < 16; mask++)
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

        GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices,
                                                     grammar->symbols_amount, grammar->rules,
                                                     grammar->rules_count, mask, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        TEST_MSG("mask = %" PRIu64 ", info = %d (%s)", mask, info, msg);
        if (info == GrB_SUCCESS)
        {
            check_result(3, "(0, 1)");
        }

        LG_CFL_free_outputs (outputs, grammar->symbols_amount);
    }

    LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
    teardown();
#endif
}

void test_CFL_reachability_cycle(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_aS_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_one_cycle;
    const uint8_t mask = 15;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, grammar->nonterms_count, grammar->symbols_amount,
                                       &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

    GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices, grammar->symbols_amount,
                                                 grammar->rules, grammar->rules_count, mask, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    TEST_MSG("mask = %u, info = %d (%s)", mask, info, msg);
    if (info == GrB_SUCCESS)
    {
        check_result(0, "(0, 0) (0, 1) (0, 2) (1, 0) (1, 1) (1, 2) (2, 0) (2, 1) (2, 2)");
    }

    LG_CFL_free_outputs (outputs, grammar->symbols_amount);
    LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
    teardown();
#endif
}

void test_CFL_reachability_two_cycle(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_aSb_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, grammar->nonterms_count, grammar->symbols_amount,
                                       &adj_matrices, msg));

    for (GrB_Index mask = 0; mask < 16; mask++)
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

        GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices,
                                                     grammar->symbols_amount, grammar->rules,
                                                     grammar->rules_count, mask, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        TEST_MSG("mask = %" PRIu64 ", info = %d (%s)", mask, info, msg);
        if (info == GrB_SUCCESS)
        {
            check_result(0, "(0, 0) (0, 3) (1, 0) (1, 3) (2, 0) (2, 3)");
        }

        LG_CFL_free_outputs (outputs, grammar->symbols_amount);
    }

    LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
    teardown();
#endif
}

void test_CFL_reachability_indexed_rules(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_reach_adv_indexed_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_reach_adv_5;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, 0, grammar->symbols_amount, &adj_matrices, msg));

    for (GrB_Index mask = 0; mask < 16; mask++)
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

        GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices,
                                                     grammar->symbols_amount, grammar->rules,
                                                     grammar->rules_count, mask, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        TEST_MSG("mask = %" PRIu64 ", info = %d (%s)", mask, info, msg);
        if (info == GrB_SUCCESS)
        {
            // Terminals a, b_0 and b_1 are not nonterminals, so they have no outputs.
            for (GrB_Index i = 0; i < 3; i++)
            {
                TEST_CHECK(outputs[i] == NULL);
                TEST_MSG("mask = %" PRIu64 ", symbol = %" PRIu64, mask, i);
            }
            check_result(3, "");
        }

        LG_CFL_free_outputs (outputs, grammar->symbols_amount);
    }

    LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
    teardown();
#endif
}

// The graph has one more label than the grammar has terminals: the extra
// label slot (index 6) is unused by any rule.
void test_CFL_reachability_labels_more_than_nonterms(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_aSb_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_2;
    const int32_t symbols_amount = grammar->symbols_amount + 1;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, grammar->nonterms_count, symbols_amount,
                                       &adj_matrices, msg));

    for (GrB_Index mask = 0; mask < 16; mask++)
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, symbols_amount, msg));

        GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices, symbols_amount,
                                                     grammar->rules, grammar->rules_count, mask,
                                                     msg);
        TEST_CHECK(info == GrB_SUCCESS);
        TEST_MSG("mask = %" PRIu64 ", info = %d (%s)", mask, info, msg);
        if (info == GrB_SUCCESS)
        {
            check_result(0, "(0, 1)");
        }

        LG_CFL_free_outputs (outputs, symbols_amount);
    }

    LG_CFL_free_adj_matrices (adj_matrices, symbols_amount);
    teardown();
#endif
}

void test_CFL_reachability_complex_grammar(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_complex_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_1;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, grammar->nonterms_count, grammar->symbols_amount,
                                       &adj_matrices, msg));

    for (GrB_Index mask = 0; mask < 16; mask++)
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

        GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices,
                                                     grammar->symbols_amount, grammar->rules,
                                                     grammar->rules_count, mask, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        TEST_MSG("mask = %" PRIu64 ", info = %d (%s)", mask, info, msg);
        if (info == GrB_SUCCESS)
        {
            check_result(0, "(0, 7) (1, 6)");
        }

        LG_CFL_free_outputs (outputs, grammar->symbols_amount);
    }

    LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
    teardown();
#endif
}

void test_CFL_reachability_tree(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_aSb_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_tree;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, grammar->nonterms_count, grammar->symbols_amount,
                                       &adj_matrices, msg));

    for (GrB_Index mask = 0; mask < 16; mask++)
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

        GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices,
                                                     grammar->symbols_amount, grammar->rules,
                                                     grammar->rules_count, mask, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        TEST_MSG("mask = %" PRIu64 ", info = %d (%s)", mask, info, msg);
        if (info == GrB_SUCCESS)
        {
            check_result(
                0, "(0, 0) (0, 1) (0, 3) (0, 4) (1, 0) (1, 1) (1, 3) (1, 4) (2, 2) (2, 5) "
                   "(3, 0) (3, 1) (3, 3) (3, 4) (4, 0) (4, 1) (4, 3) (4, 4) (5, 2) (5, 5)");
        }

        LG_CFL_free_outputs (outputs, grammar->symbols_amount);
    }

    LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
    teardown();
#endif
}

void test_CFL_reachability_line(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_aSb_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_line;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, grammar->nonterms_count, grammar->symbols_amount,
                                       &adj_matrices, msg));

    for (GrB_Index mask = 0; mask < 16; mask++)
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

        GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices,
                                                     grammar->symbols_amount, grammar->rules,
                                                     grammar->rules_count, mask, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        TEST_MSG("mask = %" PRIu64 ", info = %d (%s)", mask, info, msg);
        if (info == GrB_SUCCESS)
        {
            check_result(0, "(0, 4) (1, 3)");
        }

        LG_CFL_free_outputs (outputs, grammar->symbols_amount);
    }

    LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
    teardown();
#endif
}

void test_CFL_reachability_two_nodes_cycle(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_aSb_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_3;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, grammar->nonterms_count, grammar->symbols_amount,
                                       &adj_matrices, msg));

    for (GrB_Index mask = 0; mask < 16; mask++)
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

        GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices,
                                                     grammar->symbols_amount, grammar->rules,
                                                     grammar->rules_count, mask, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        TEST_MSG("mask = %" PRIu64 ", info = %d (%s)", mask, info, msg);
        if (info == GrB_SUCCESS)
        {
            check_result(0, "(0, 0) (1, 0)");
        }

        LG_CFL_free_outputs (outputs, grammar->symbols_amount);
    }

    LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
    teardown();
#endif
}

// The graph has one more label than the grammar has terminals: the extra
// label slot (index 2) is unused by any rule.
void test_CFL_reachability_with_empty_adj_matrix(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_aS_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_4;
    const int32_t symbols_amount = grammar->symbols_amount + 1;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, grammar->nonterms_count, symbols_amount,
                                       &adj_matrices, msg));

    for (GrB_Index mask = 0; mask < 16; mask++)
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, symbols_amount, msg));

        GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices, symbols_amount,
                                                     grammar->rules, grammar->rules_count, mask,
                                                     msg);
        TEST_CHECK(info == GrB_SUCCESS);
        TEST_MSG("mask = %" PRIu64 ", info = %d (%s)", mask, info, msg);
        if (info == GrB_SUCCESS)
        {
            check_result(0, "(0, 0) (1, 1)");
        }

        LG_CFL_free_outputs (outputs, symbols_amount);
    }

    LG_CFL_free_adj_matrices (adj_matrices, symbols_amount);
    teardown();
#endif
}

// Only nonterminals (symbols on the left side of a rule) have outputs. Outputs of
// terminals and symbols that appear in no rule must be NULL.
void test_CFL_reachability_unused_symbols(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_reach_adv_unused_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_reach_adv_unused;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, 0, grammar->symbols_amount, &adj_matrices, msg));

    GrB_Matrix expected[8] = {NULL};
    OK(GrB_Matrix_new (&expected[0], GrB_BOOL, graph->n, graph->n));
    OK(GrB_Matrix_setElement_BOOL (expected[0], true, 1, 3));
    OK(GrB_Matrix_setElement_BOOL (expected[0], true, 0, 0));
    OK(GrB_Matrix_new (&expected[5], GrB_BOOL, graph->n, graph->n));
    OK(GrB_Matrix_setElement_BOOL (expected[5], true, 1, 0));
    OK(GrB_Matrix_new (&expected[7], GrB_BOOL, graph->n, graph->n));
    OK(GrB_Matrix_setElement_BOOL (expected[7], true, 3, 1));

    for (GrB_Index mask = 0; mask < 16; mask++)
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

        GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices,
                                                     grammar->symbols_amount, grammar->rules,
                                                     grammar->rules_count, mask, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        TEST_MSG("mask = %" PRIu64 ", info = %d (%s)", mask, info, msg);
        if (info == GrB_SUCCESS)
        {
            for (GrB_Index i = 0; i < (GrB_Index)grammar->symbols_amount; i++)
            {
                if (expected[i] == NULL)
                {
                    TEST_CHECK(outputs[i] == NULL);
                    TEST_MSG("mask = %" PRIu64 ", symbol = %" PRIu64, mask, i);
                    continue;
                }

                bool equal = false;
                OK(LAGraph_Matrix_IsEqual (&equal, outputs[i], expected[i], msg));
                TEST_CHECK(equal);
                TEST_MSG("mask = %" PRIu64 ", symbol = %" PRIu64, mask, i);
            }
        }

        LG_CFL_free_outputs (outputs, grammar->symbols_amount);
    }

    for (GrB_Index i = 0; i < 8; i++)
    {
        GrB_free (&expected[i]);
    }
    LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
    teardown();
#endif
}

void test_CFL_reachability_unused_symbols_indexed(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_reach_adv_unused_indexed_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_reach_adv_unused_indexed;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, 0, grammar->symbols_amount, &adj_matrices, msg));

    GrB_Matrix expected[9] = {NULL};
    OK(GrB_Matrix_new (&expected[3], GrB_BOOL, graph->n, graph->n));
    OK(GrB_Matrix_setElement_BOOL (expected[3], true, 0, 2));
    OK(GrB_Matrix_new (&expected[4], GrB_BOOL, graph->n, graph->n));
    OK(GrB_Matrix_setElement_BOOL (expected[4], true, 0, 0));

    for (GrB_Index mask = 0; mask < 16; mask++)
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

        GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices,
                                                     grammar->symbols_amount, grammar->rules,
                                                     grammar->rules_count, mask, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        TEST_MSG("mask = %" PRIu64 ", info = %d (%s)", mask, info, msg);
        if (info == GrB_SUCCESS)
        {
            for (GrB_Index i = 0; i < (GrB_Index)grammar->symbols_amount; i++)
            {
                if (expected[i] == NULL)
                {
                    TEST_CHECK(outputs[i] == NULL);
                    TEST_MSG("mask = %" PRIu64 ", symbol = %" PRIu64, mask, i);
                    continue;
                }

                bool equal = false;
                OK(LAGraph_Matrix_IsEqual (&equal, outputs[i], expected[i], msg));
                TEST_CHECK(equal);
                TEST_MSG("mask = %" PRIu64 ", symbol = %" PRIu64, mask, i);
            }
        }

        LG_CFL_free_outputs (outputs, grammar->symbols_amount);
    }

    for (GrB_Index i = 0; i < 9; i++)
    {
        GrB_free (&expected[i]);
    }
    LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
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
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_aSb_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    // Mutable copy of the rules: the test corrupts rules[0] in place.
    LAGraph_rule_EWCNF *rules = NULL;
    LAGraph_Malloc ((void **)&rules, grammar->rules_count, sizeof (LAGraph_rule_EWCNF), msg);
    TEST_ASSERT(rules != NULL);
    memcpy (rules, grammar->rules, grammar->rules_count * sizeof (LAGraph_rule_EWCNF));

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, grammar->nonterms_count, grammar->symbols_amount,
                                       &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

    const LAGraph_rule_EWCNF invalid_rules[] = {
        {0, -1, 1, 0, 0}, // Missing first RHS symbol.
        {-1, 1, 2, 0, 0},
        {-2, 1, 2, 0, 0},
        {6, 1, 2, 0, 0}, // Symbol indices must be less than six.
        {0, -2, 2, 0, 0},
        {0, 6, 2, 0, 0},
        {0, 1, -2, 0, 0},
        {0, 1, 6, 0, 0},
        {0, 6, -1, 0, 0},
        // Valid base indices, but indexed groups extend beyond the symbol array.
        {5, 1, 2, 2, LAGraph_EWCNF_INDEX_NONTERM},
        {0, 5, 2, 2, LAGraph_EWCNF_INDEX_PROD_A},
        {0, 1, 5, 2, LAGraph_EWCNF_INDEX_PROD_B},
        {0, 1, 2, UINT32_MAX, LAGraph_EWCNF_INDEX_PROD_A},
        // indexed and indexed_count must agree (one set, the other zero).
        {0, 1, 2, 0, LAGraph_EWCNF_INDEX_PROD_A},
        {0, 1, 2, 2, 0},
    };

    for (GrB_Index mask = 0; mask < 16; mask++)
    {
        for (GrB_Index i = 0; i < sizeof (invalid_rules) / sizeof (invalid_rules[0]); i++)
        {
            rules[0] = invalid_rules[i];
            GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices,
                                                         grammar->symbols_amount, rules,
                                                         grammar->rules_count, mask, msg);
            TEST_CHECK(info == GrB_INVALID_VALUE);
            TEST_CHECK(strstr(msg, "Rule with index 0") != NULL);
            TEST_MSG("mask = %" PRIu64 ", invalid rule = %" PRIu64 ", info = %d (%s)", mask, i, info, msg);
        }
    }

    LAGraph_Free ((void **)&rules, NULL);
    LG_CFL_free_outputs (outputs, grammar->symbols_amount);
    LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
    teardown();
#endif
}

// Fail one LAGraph allocation while the brutal allocator tracks both LAGraph
// and GraphBLAS resources. GraphBLAS allocations remain enabled for cleanup.
static size_t calloc_count, calloc_fail_at;

static void *fail_calloc(size_t n, size_t size)
{
    if (++calloc_count == calloc_fail_at)
    {
        return NULL;
    }
    return LG_brutal_calloc (n, size);
}

void test_CFL_reachability_allocation_failure(void)
{
#if LAGRAPH_SUITESPARSE
    OK(LG_brutal_setup (msg));

    GrB_Matrix adj[3] = {NULL}, result[3] = {NULL};
    for (GrB_Index i = 0; i < 3; i++)
    {
        OK(GrB_Matrix_new (&adj[i], GrB_BOOL, 3, 3));
    }
    OK(GrB_Matrix_setElement_BOOL (adj[1], true, 0, 1));
    OK(GrB_Matrix_setElement_BOOL (adj[2], true, 1, 2));
    for (GrB_Index i = 0; i < 3; i++)
    {
        OK(GrB_Matrix_wait (adj[i], GrB_MATERIALIZE));
    }

    LAGraph_rule_EWCNF rule = {0, 1, 2, 0, 0};
    // Warm up GraphBLAS caches before taking the allocation baseline.
    OK(LAGraph_CFL_reachability_advanced (result, adj, 3, &rule, 1, 0, msg));
    for (GrB_Index i = 0; i < 3; i++)
    {
        OK(GrB_free (&result[i]));
    }
    // First three workspace arrays, symbol/rule setup, then a temporary matrix
    // inside the first fixed-point iteration (allocation 16, through TRY_I).
    const size_t failures[] = {1, 2, 3, 4, 5, 6, 16, 0};
    int64_t baseline = LG_nmalloc;
    for (GrB_Index i = 0; i < sizeof (failures) / sizeof (failures[0]); i++)
    {
        calloc_count = 0;
        calloc_fail_at = failures[i];
        LAGraph_Calloc_function = fail_calloc;
        GrB_Info info = LAGraph_CFL_reachability_advanced (result, adj, 3, &rule, 1, 0, msg);
        LAGraph_Calloc_function = LG_brutal_calloc;
        TEST_CHECK(info == (calloc_fail_at == 0 ? GrB_SUCCESS : GrB_OUT_OF_MEMORY));
        TEST_MSG("Failed allocation: %zu, retval: %d", calloc_fail_at, info);
        for (GrB_Index j = 0; j < 3; j++)
        {
            OK(GrB_free (&result[j]));
        }
        TEST_CHECK(LG_nmalloc == baseline);
        TEST_MSG("Failed allocation: %zu, live allocations: %" PRId64
                 ", expected: %" PRId64,
                 calloc_fail_at, LG_nmalloc, baseline);
    }

    for (GrB_Index i = 0; i < 3; i++)
    {
        OK(GrB_free (&adj[i]));
    }
    OK(LG_brutal_teardown (msg));
#endif
}

void test_CFL_reachability_null_msg(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_aSb_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    for (GrB_Index mask = 0; mask < 16; mask++)
    {
        // A NULL msg is accepted on the success path.
        {
            GrB_Matrix *adj_matrices = NULL;
            OK(LG_CFL_build_adj_matrices_joint (graph, grammar->nonterms_count,
                                               grammar->symbols_amount, &adj_matrices, msg));
            GrB_Matrix *outputs = NULL;
            OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

            OK(LAGraph_CFL_reachability_advanced (outputs, adj_matrices, grammar->symbols_amount,
                                            grammar->rules, grammar->rules_count, mask, NULL));

            LG_CFL_free_outputs (outputs, grammar->symbols_amount);
            LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
        }

        // A NULL msg is accepted on the error path.
        {
            GrB_Matrix *adj_matrices = NULL;
            OK(LG_CFL_build_adj_matrices_joint (graph, grammar->nonterms_count,
                                               grammar->symbols_amount, &adj_matrices, msg));
            GrB_Matrix *outputs = NULL;
            OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

            GrB_free (&adj_matrices[0]);
            GrB_free (&adj_matrices[1]);
            GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices,
                                                         grammar->symbols_amount, grammar->rules,
                                                         grammar->rules_count, mask, NULL);
            TEST_CHECK(info == GrB_NULL_POINTER);
            TEST_MSG("mask = %" PRIu64 ", info = %d", mask, info);

            LG_CFL_free_outputs (outputs, grammar->symbols_amount);
            LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
        }
    }

    teardown();
#endif
}

// adj_matrices, outputs, rules should not be NULL
void test_CFL_reachability_null_pointers(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_aSb_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;
    GrB_Info info;

    // adj_matrices[0] = NULL; adj_matrices[1] = NULL;
    {
        GrB_Matrix *adj_matrices = NULL;
        OK(LG_CFL_build_adj_matrices_joint (graph, grammar->nonterms_count,
                                           grammar->symbols_amount, &adj_matrices, msg));
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

        GrB_free (&adj_matrices[0]);
        GrB_free (&adj_matrices[1]);
        info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices, grammar->symbols_amount,
                                            grammar->rules, grammar->rules_count, 0, msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_CHECK(strstr(msg, "Adjacency matrices with these indexes are null: 0, 1") != NULL);
        TEST_MSG("info = %d (%s)", info, msg);

        LG_CFL_free_outputs (outputs, grammar->symbols_amount);
        LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
    }

    // adj_matrices = NULL;
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

        info = LAGraph_CFL_reachability_advanced (outputs, NULL, grammar->symbols_amount,
                                            grammar->rules, grammar->rules_count, 0, msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_CHECK(strstr(msg, "The adjacency matrices array cannot be null.") != NULL);
        TEST_MSG("info = %d (%s)", info, msg);

        LG_CFL_free_outputs (outputs, grammar->symbols_amount);
    }

    // outputs = NULL;
    {
        GrB_Matrix *adj_matrices = NULL;
        OK(LG_CFL_build_adj_matrices_joint (graph, grammar->nonterms_count,
                                           grammar->symbols_amount, &adj_matrices, msg));

        info = LAGraph_CFL_reachability_advanced (NULL, adj_matrices, grammar->symbols_amount,
                                            grammar->rules, grammar->rules_count, 0, msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_CHECK(strstr(msg, "The outputs array cannot be null.") != NULL);
        TEST_MSG("info = %d (%s)", info, msg);

        LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
    }

    // grammar.rules = NULL;
    {
        GrB_Matrix *adj_matrices = NULL;
        OK(LG_CFL_build_adj_matrices_joint (graph, grammar->nonterms_count,
                                           grammar->symbols_amount, &adj_matrices, msg));
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

        info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices, grammar->symbols_amount,
                                            NULL, grammar->rules_count, 0, msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_CHECK(strstr(msg, "The rules array cannot be null.") != NULL);
        TEST_MSG("info = %d (%s)", info, msg);

        LG_CFL_free_outputs (outputs, grammar->symbols_amount);
        LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
    }

    teardown();
#endif
}

// A symbol of an indexed family that a rule also uses alone breaks constraint 1 of
// LAGraph_rule_EWCNF. LAGRAPH_CFL_OPT_BLOCK used to lose the pair (0, 2) here silently; it must be an error
// for every mask. Without the rule X -> [_0 the grammar is valid and gives (0, 2).
void test_CFL_reachability_mixed_indexed_symbol(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_reach_adv_mixed_indexed_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_reach_adv_mixed_indexed;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, 0, grammar->symbols_amount, &adj_matrices, msg));

    for (GrB_Index with_plain = 0; with_plain < 2; with_plain++)
    {
        // The X -> [_0 rule is LAST in the shared grammar: a smaller rules_count
        // omits it.
        const GrB_Index rules_count = with_plain ? grammar->rules_count
                                              : grammar->rules_count - 1;

        for (GrB_Index mask = 0; mask < 16; mask++)
        {
            GrB_Matrix *outputs = NULL;
            OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

            GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices,
                                                         grammar->symbols_amount, grammar->rules,
                                                         rules_count, mask, msg);
            if (with_plain)
            {
                TEST_CHECK(info == GrB_INVALID_VALUE);
                TEST_CHECK(strstr(msg, "Symbol 6 is used both in an indexed family") != NULL);
                TEST_MSG("mask = %" PRIu64 ", info = %d (%s)", mask, info, msg);
            }
            else
            {
                TEST_CHECK(info == GrB_SUCCESS);
                TEST_MSG("mask = %" PRIu64 ", info = %d (%s)", mask, info, msg);
                if (info == GrB_SUCCESS)
                {
                    check_result(0, "(0, 2)");
                }
            }

            LG_CFL_free_outputs (outputs, grammar->symbols_amount);
        }
    }

    LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
    teardown();
#endif
}

// Unit rule (S -> A): the language of S must equal the language of A.
// Grammar: S -> A; A -> a; A -> a S (language a+). Graph: 3-cycle 0->1->2->0
// with all edges labeled a. Every pair of vertices has a path of length >= 1,
// so both outputs[0] and outputs[1] must be the full 3x3 matrix, and the
// terminal (2) and unused symbol (3) slots must remain NULL.
void test_CFL_reachability_unit_rules(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_unit_ewcnf;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_one_cycle;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, grammar->nonterms_count, grammar->symbols_amount,
                                       &adj_matrices, msg));

    for (GrB_Index mask = 0; mask < 16; mask++)
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->symbols_amount, msg));

        GrB_Info info = LAGraph_CFL_reachability_advanced (outputs, adj_matrices,
                                                     grammar->symbols_amount, grammar->rules,
                                                     grammar->rules_count, mask, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        TEST_MSG("mask = %" PRIu64 ", info = %d (%s)", mask, info, msg);
        if (info == GrB_SUCCESS)
        {
            check_result(0, "(0, 0) (0, 1) (0, 2) (1, 0) (1, 1) (1, 2) (2, 0) (2, 1) (2, 2)");
            check_result(1, "(0, 0) (0, 1) (0, 2) (1, 0) (1, 1) (1, 2) (2, 0) (2, 1) (2, 2)");
            TEST_CHECK(outputs[2] == NULL);
            TEST_CHECK(outputs[3] == NULL);
            TEST_MSG("mask = %" PRIu64 ", unit-rule outputs", mask);
        }

        LG_CFL_free_outputs (outputs, grammar->symbols_amount);
    }

    LG_CFL_free_adj_matrices (adj_matrices, grammar->symbols_amount);
    teardown();
#endif
}

TEST_LIST = {
    {"CFG_reachability_indexed", test_CFL_indexed},
    {"CFG_reachability_indexed_2", test_CFL_indexed_2},
    {"CFG_reachability_indexed_nonterm_only", test_CFL_indexed_nonterm_only},
    {"CFL_reachability_complex_grammar", test_CFL_reachability_complex_grammar},
    {"CFG_reachability_indexed_simple", test_CFL_indexed_simple},
    {"CFG_reachability_indexed_simple_exploded", test_CFL_indexed_simple_exploded},
    {"CFL_reachability_cycle", test_CFL_reachability_cycle},
    {"CFG_reachability_indexed_rules", test_CFL_reachability_indexed_rules},
    {"CFL_reachability_two_cycle", test_CFL_reachability_two_cycle},
    {"CFL_reachability_labels_more_than_nonterms",
     test_CFL_reachability_labels_more_than_nonterms},
    {"CFL_reachability_tree", test_CFL_reachability_tree},
    {"CFL_reachability_line", test_CFL_reachability_line},
    {"CFL_reachability_two_nodes_cycle", test_CFL_reachability_two_nodes_cycle},
    {"CFL_reachability_unit_rules", test_CFL_reachability_unit_rules},
    {"CFG_reach_basic_invalid_rules", test_CFL_reachability_invalid_rules},
    {"CFL_reachability_mixed_indexed_symbol", test_CFL_reachability_mixed_indexed_symbol},
    {"test_CFL_reachability_with_empty_adj_matrix",
     test_CFL_reachability_with_empty_adj_matrix},
#if !defined(GRAPHBLAS_HAS_CUDA)
    {"CFL_reachability_unused_symbols", test_CFL_reachability_unused_symbols},
    {"CFL_reachability_unused_symbols_indexed",
     test_CFL_reachability_unused_symbols_indexed},
    {"CFG_reachability_allocation_failure", test_CFL_reachability_allocation_failure},
    {"CFG_reachability_null_msg", test_CFL_reachability_null_msg},
    {"CFG_reachability_null_pointers", test_CFL_reachability_null_pointers},
#endif
    {NULL, NULL}};
