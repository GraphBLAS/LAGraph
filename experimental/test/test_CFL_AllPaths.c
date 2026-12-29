//------------------------------------------------------------------------------
// LAGraph/experimental/test/test_CFL_AllPaths.c: test cases for the
// Context-Free Language All Paths Matrix-Based Algorithm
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

// Check that the set-valued result matrix for `nonterm` equals `expected`.
// The formatting lives in the shared test layer (LG_CFL_allpaths_to_str); on
// failure msg holds "expected: ...\nactual: ..." for the TEST_MSG below.
#define check_result(nonterm, expected)                                                  \
    do                                                                                   \
    {                                                                                    \
        TEST_CHECK(LG_CFL_check_allpaths_expected (outputs[nonterm], expected, msg));     \
        TEST_MSG("%s", msg);                                                             \
    } while (0)

//====================
// Tests with valid result
//====================

void test_CFL_AllPaths_cycle(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aS;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_one_cycle;
    uint8_t mode = 1;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count,
                                         grammar->rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(0, "(0, 0):[0,1,2,INDEX_MAX] (0, 1):[0,1,2,INDEX_MAX] (0, 2):[0,1,2] "
                        "(1, 0):[0,1,2] (1, 1):[0,1,2,INDEX_MAX] (1, 2):[0,1,2,INDEX_MAX] "
                        "(2, 0):[0,1,2,INDEX_MAX] (2, 1):[0,1,2] (2, 2):[0,1,2,INDEX_MAX]");
    }
    else
    {
        TEST_MSG("cycle: AllPaths failed: %s", msg);
    }

    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_AllPaths_two_cycle(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;
    uint8_t mode = 1;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count,
                                         grammar->rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(0, "(0, 0):[1] (0, 3):[1] (1, 0):[2] (1, 3):[2] (2, 0):[0] (2, 3):[0]");
        check_result(1, "(0, 1):[INDEX_MAX] (1, 2):[INDEX_MAX] (2, 0):[INDEX_MAX]");
    }
    else
    {
        TEST_MSG("two_cycle: AllPaths failed: %s", msg);
    }

    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

// Regression: a nonterminal with two terminal rules. Before the seeding fix,
// the second GxB_eWiseUnion (acc = GrB_NULL) invoked the position-dependent
// set op at positions where only the first rule had an entry and overwrote it
// with the bottom value, so A(0, 1) was lost. Both modes must report both
// entries.
void test_CFL_AllPaths_two_terminal_rules(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_two_term_rules;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_two_term_rules;

    // Single-edge paths carry no middle vertex: INDEX_MAX.
    // mode = 0
    {
        GrB_Matrix *adj_matrices = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
        GrB_Type all_paths_t = NULL;

        GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                             grammar->terms_count, grammar->nonterms_count,
                                             grammar->rules, grammar->rules_count, 0, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        if (info == GrB_SUCCESS)
        {
            check_result(0, "(0, 1):[INDEX_MAX] (1, 0):[INDEX_MAX]");
        }
        else
        {
            TEST_MSG("two_terminal_rules (mode 0): AllPaths failed: %s", msg);
        }

        LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
        LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    }

    // mode = 1
    {
        GrB_Matrix *adj_matrices = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
        GrB_Type all_paths_t = NULL;

        GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                             grammar->terms_count, grammar->nonterms_count,
                                             grammar->rules, grammar->rules_count, 1, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        if (info == GrB_SUCCESS)
        {
            check_result(0, "(0, 1):[INDEX_MAX] (1, 0):[INDEX_MAX]");
        }
        else
        {
            TEST_MSG("two_terminal_rules (mode 1): AllPaths failed: %s", msg);
        }

        LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
        LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    }

    teardown();
#endif
}

void test_CFL_AllPaths_labels_more_than_nonterms(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_2;
    uint8_t mode = 1;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count,
                                         grammar->rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(0, "(0, 1):[0]");
        check_result(1, "(0, 0):[INDEX_MAX]");
        check_result(2, "(0, 1):[INDEX_MAX]");
        check_result(3, "");
    }
    else
    {
        TEST_MSG("labels_more_than_nonterms: AllPaths failed: %s", msg);
    }

    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_AllPaths_complex_grammar(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_complex;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_1;
    uint8_t mode = 1;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count,
                                         grammar->rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(0, "(0, 7):[1,4] (1, 6):[2]");
        check_result(1, "(0, 4):[2]");
        check_result(6, "(3, 6):[5] (4, 5):[3] (5, 7):[6]");
        check_result(
            7, "(0, 1):[INDEX_MAX] (1, 2):[INDEX_MAX] (2, 3):[INDEX_MAX] (3, 4):[INDEX_MAX]");
    }
    else
    {
        TEST_MSG("complex_grammar: AllPaths failed: %s", msg);
    }

    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_AllPaths_tree(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_tree;
    uint8_t mode = 1;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count,
                                         grammar->rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(
            0, "(0, 0):[2] (0, 1):[2] (0, 3):[2] (0, 4):[2] (1, 0):[2] (1, 1):[2] (1, 3):[2] "
               "(1, 4):[2] (2, 2):[6] (2, 5):[6] (3, 0):[5] (3, 1):[5] (3, 3):[5] (3, 4):[5] "
               "(4, 0):[5] (4, 1):[5] (4, 3):[5] (4, 4):[5] (5, 2):[6] (5, 5):[6]");
        check_result(1, "(0, 2):[INDEX_MAX] (1, 2):[INDEX_MAX] (2, 6):[INDEX_MAX] (3, "
                        "5):[INDEX_MAX] (4, 5):[INDEX_MAX] (5, 6):[INDEX_MAX]");
    }
    else
    {
        TEST_MSG("tree: AllPaths failed: %s", msg);
    }

    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_AllPaths_line(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_line;
    uint8_t mode = 1;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count,
                                         grammar->rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(0, "(0, 4):[1] (1, 3):[2]");
        check_result(1, "(0, 1):[INDEX_MAX] (1, 2):[INDEX_MAX]");
        check_result(2, "(2, 3):[INDEX_MAX] (3, 4):[INDEX_MAX]");
        check_result(3, "(1, 4):[3]");
    }
    else
    {
        TEST_MSG("line: AllPaths failed: %s", msg);
    }

    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_AllPaths_two_nodes_cycle(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_3;
    uint8_t mode = 1;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count,
                                         grammar->rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(0, "(0, 0):[1] (1, 0):[0]");
        check_result(1, "(0, 1):[INDEX_MAX] (1, 0):[INDEX_MAX]");
        check_result(2, "(0, 0):[INDEX_MAX]");
        check_result(3, "(0, 0):[0] (1, 0):[0]");
    }
    else
    {
        TEST_MSG("two_nodes_cycle: AllPaths failed: %s", msg);
    }

    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

//------------------------------------------------------------------------------
// Multi-witness: the abcd grammar (S -> AB | CD, A -> a, B -> b, C -> c,
// D -> d) on the multi-witness fixture, where eight components make the two
// binary rules contribute different numbers of split vertices to the same S
// pair. This drives every branch of the AllPathsElem combination helpers
// (merge / insert / equal / different); the expected S value is shared with
// the AllPaths_adv multi-witness test (LG_CFL_MULTI_WITNESS_S_EXPECTED).
//------------------------------------------------------------------------------
void test_CFL_AllPaths_multi_witness(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_abcd;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_multi_witness;
    uint8_t mode = 1;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count,
                                         grammar->rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(0, LG_CFL_MULTI_WITNESS_S_EXPECTED);
    }
    else
    {
        TEST_MSG("multi_witness: AllPaths failed: %s", msg);
    }

    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_AllPaths_with_empty_adj_matrix(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aS;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_4;
    uint8_t mode = 1;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count,
                                         grammar->rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(0, "(0, 0):[0,INDEX_MAX] (1, 1):[1,INDEX_MAX]");
    }
    else
    {
        TEST_MSG("with_empty_adj_matrix: AllPaths failed: %s", msg);
    }

    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

//====================
// Tests with invalid result
//====================

void test_CFL_AllPaths_invalid_rules(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;
    uint8_t mode = 1;

    // Mutable copy of the rules: the test corrupts rules[0] in place.
    LAGraph_rule_WCNF *rules = NULL;
    LAGraph_Malloc ((void **)&rules, grammar->rules_count, sizeof (LAGraph_rule_WCNF), msg);
    TEST_ASSERT(rules != NULL);
    memcpy (rules, grammar->rules, grammar->rules_count * sizeof (LAGraph_rule_WCNF));

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    // Rule [Variable -> _ B]
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 0, .prod_A = -1, .prod_B = 1};
    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count, rules,
                                         grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // Rule [_ -> A B]
    rules[0] = (LAGraph_rule_WCNF){.nonterm = -1, .prod_A = 1, .prod_B = 2};
    info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices, grammar->terms_count,
                                grammar->nonterms_count, rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // Rule [C -> A B], where C >= nonterms_count
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 10, .prod_A = 1, .prod_B = 2};
    info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices, grammar->terms_count,
                                grammar->nonterms_count, rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // Rule [S -> A B], where A >= nonterms_count
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 0, .prod_A = 10, .prod_B = 2};
    info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices, grammar->terms_count,
                                grammar->nonterms_count, rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // Rule [C -> t], where t >= terms_count
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 0, .prod_A = 10, .prod_B = -1};
    info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices, grammar->terms_count,
                                grammar->nonterms_count, rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    LAGraph_Free ((void **)&rules, NULL);
    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

//------------------------------------------------------------------------------
// Invalid mode: only 0 (postprocessing) and 1 (CFPQ core) are accepted.
//------------------------------------------------------------------------------
void test_CFL_AllPaths_invalid_mode(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count,
                                         grammar->rules, grammar->rules_count, 2, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_AllPaths_null_pointers(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;
    uint8_t mode = 1;
    GrB_Info info;

    // adj_matrices[0] = NULL; adj_matrices[1] = NULL;
    {
        GrB_Matrix *adj_matrices = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
        GrB_Type all_paths_t = NULL;

        GrB_free (&adj_matrices[0]);
        GrB_free (&adj_matrices[1]);
        info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices, grammar->terms_count,
                                    grammar->nonterms_count, grammar->rules,
                                    grammar->rules_count, mode, msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_MSG("info = %d (%s)", info, msg);

        LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
        LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    }

    // adj_matrices = NULL;
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
        GrB_Type all_paths_t = NULL;

        info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, NULL, grammar->terms_count,
                                    grammar->nonterms_count, grammar->rules,
                                    grammar->rules_count, mode, msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_MSG("info = %d (%s)", info, msg);

        LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    }

    // outputs = NULL;
    {
        GrB_Matrix *adj_matrices = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
        GrB_Type all_paths_t = NULL;

        info = LAGraph_CFL_AllPaths (NULL, &all_paths_t, adj_matrices, grammar->terms_count,
                                    grammar->nonterms_count, grammar->rules,
                                    grammar->rules_count, mode, msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_MSG("info = %d (%s)", info, msg);

        LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    }

    // grammar.rules = NULL;
    {
        GrB_Matrix *adj_matrices = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
        GrB_Type all_paths_t = NULL;

        info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices, grammar->terms_count,
                                    grammar->nonterms_count, NULL, grammar->rules_count, mode,
                                    msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_MSG("info = %d (%s)", info, msg);

        LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
        LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    }

    teardown();
#endif
}

//====================
// Post-processing (mode = 0) variants
//====================

void test_CFL_AllPathsPost_cycle(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aS;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_one_cycle;
    uint8_t mode = 0;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count,
                                         grammar->rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(0, "(0, 0):[0,1,2,INDEX_MAX] (0, 1):[0,1,2,INDEX_MAX] (0, 2):[0,1,2] "
                        "(1, 0):[0,1,2] (1, 1):[0,1,2,INDEX_MAX] (1, 2):[0,1,2,INDEX_MAX] "
                        "(2, 0):[0,1,2,INDEX_MAX] (2, 1):[0,1,2] (2, 2):[0,1,2,INDEX_MAX]");
    }
    else
    {
        TEST_MSG("Post_cycle: AllPaths failed: %s", msg);
    }

    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_AllPathsPost_two_cycle(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;
    uint8_t mode = 0;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count,
                                         grammar->rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(0, "(0, 0):[1] (0, 3):[1] (1, 0):[2] (1, 3):[2] (2, 0):[0] (2, 3):[0]");
        check_result(1, "(0, 1):[INDEX_MAX] (1, 2):[INDEX_MAX] (2, 0):[INDEX_MAX]");
    }
    else
    {
        TEST_MSG("Post_two_cycle: AllPaths failed: %s", msg);
    }

    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_AllPathsPost_labels_more_than_nonterms(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_2;
    uint8_t mode = 0;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count,
                                         grammar->rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(0, "(0, 1):[0]");
        check_result(1, "(0, 0):[INDEX_MAX]");
        check_result(2, "(0, 1):[INDEX_MAX]");
        check_result(3, "");
    }
    else
    {
        TEST_MSG("Post_labels_more_than_nonterms: AllPaths failed: %s", msg);
    }

    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_AllPathsPost_complex_grammar(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_complex;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_1;
    uint8_t mode = 0;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count,
                                         grammar->rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(0, "(0, 7):[1,4] (1, 6):[2]");
        check_result(1, "(0, 4):[2]");
        check_result(6, "(3, 6):[5] (4, 5):[3] (5, 7):[6]");
        check_result(
            7, "(0, 1):[INDEX_MAX] (1, 2):[INDEX_MAX] (2, 3):[INDEX_MAX] (3, 4):[INDEX_MAX]");
    }
    else
    {
        TEST_MSG("Post_complex_grammar: AllPaths failed: %s", msg);
    }

    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_AllPathsPost_tree(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_tree;
    uint8_t mode = 0;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count,
                                         grammar->rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(
            0, "(0, 0):[2] (0, 1):[2] (0, 3):[2] (0, 4):[2] (1, 0):[2] (1, 1):[2] (1, 3):[2] "
               "(1, 4):[2] (2, 2):[6] (2, 5):[6] (3, 0):[5] (3, 1):[5] (3, 3):[5] (3, 4):[5] "
               "(4, 0):[5] (4, 1):[5] (4, 3):[5] (4, 4):[5] (5, 2):[6] (5, 5):[6]");
        check_result(1, "(0, 2):[INDEX_MAX] (1, 2):[INDEX_MAX] (2, 6):[INDEX_MAX] (3, "
                        "5):[INDEX_MAX] (4, 5):[INDEX_MAX] (5, 6):[INDEX_MAX]");
    }
    else
    {
        TEST_MSG("Post_tree: AllPaths failed: %s", msg);
    }

    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_AllPathsPost_line(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_line;
    uint8_t mode = 0;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count,
                                         grammar->rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(0, "(0, 4):[1] (1, 3):[2]");
        check_result(1, "(0, 1):[INDEX_MAX] (1, 2):[INDEX_MAX]");
        check_result(2, "(2, 3):[INDEX_MAX] (3, 4):[INDEX_MAX]");
        check_result(3, "(1, 4):[3]");
    }
    else
    {
        TEST_MSG("Post_line: AllPaths failed: %s", msg);
    }

    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_AllPathsPost_two_nodes_cycle(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_3;
    uint8_t mode = 0;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count,
                                         grammar->rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(0, "(0, 0):[1] (1, 0):[0]");
        check_result(1, "(0, 1):[INDEX_MAX] (1, 0):[INDEX_MAX]");
        check_result(2, "(0, 0):[INDEX_MAX]");
        check_result(3, "(0, 0):[0] (1, 0):[0]");
    }
    else
    {
        TEST_MSG("Post_two_nodes_cycle: AllPaths failed: %s", msg);
    }

    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

//------------------------------------------------------------------------------
// Post-processing (mode = 0) variant of the multi-witness test: the same
// fixture and the same expected S value as test_CFL_AllPaths_multi_witness.
//------------------------------------------------------------------------------
void test_CFL_AllPathsPost_multi_witness(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_abcd;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_multi_witness;
    uint8_t mode = 0;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count,
                                         grammar->rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(0, LG_CFL_MULTI_WITNESS_S_EXPECTED);
    }
    else
    {
        TEST_MSG("Post_multi_witness: AllPaths failed: %s", msg);
    }

    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_AllPathsPost_with_empty_adj_matrix(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aS;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_4;
    uint8_t mode = 0;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count,
                                         grammar->rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS)
    {
        check_result(0, "(0, 0):[0,INDEX_MAX] (1, 1):[1,INDEX_MAX]");
    }
    else
    {
        TEST_MSG("Post_with_empty_adj_matrix: AllPaths failed: %s", msg);
    }

    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_AllPathsPost_invalid_rules(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;
    uint8_t mode = 0;

    // Mutable copy of the rules: the test corrupts rules[0] in place.
    LAGraph_rule_WCNF *rules = NULL;
    LAGraph_Malloc ((void **)&rules, grammar->rules_count, sizeof (LAGraph_rule_WCNF), msg);
    TEST_ASSERT(rules != NULL);
    memcpy (rules, grammar->rules, grammar->rules_count * sizeof (LAGraph_rule_WCNF));

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
    GrB_Type all_paths_t = NULL;

    // Rule [Variable -> _ B]
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 0, .prod_A = -1, .prod_B = 1};
    GrB_Info info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices,
                                         grammar->terms_count, grammar->nonterms_count, rules,
                                         grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // Rule [_ -> A B]
    rules[0] = (LAGraph_rule_WCNF){.nonterm = -1, .prod_A = 1, .prod_B = 2};
    info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices, grammar->terms_count,
                                grammar->nonterms_count, rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // Rule [C -> A B], where C >= nonterms_count
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 10, .prod_A = 1, .prod_B = 2};
    info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices, grammar->terms_count,
                                grammar->nonterms_count, rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // Rule [S -> A B], where A >= nonterms_count
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 0, .prod_A = 10, .prod_B = 2};
    info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices, grammar->terms_count,
                                grammar->nonterms_count, rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    // Rule [C -> t], where t >= terms_count
    rules[0] = (LAGraph_rule_WCNF){.nonterm = 0, .prod_A = 10, .prod_B = -1};
    info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices, grammar->terms_count,
                                grammar->nonterms_count, rules, grammar->rules_count, mode, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("info = %d (%s)", info, msg);

    LAGraph_Free ((void **)&rules, NULL);
    LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

void test_CFL_AllPathsPost_null_pointers(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;
    uint8_t mode = 0;
    GrB_Info info;

    // adj_matrices[0] = NULL; adj_matrices[1] = NULL;
    {
        GrB_Matrix *adj_matrices = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
        GrB_Type all_paths_t = NULL;

        GrB_free (&adj_matrices[0]);
        GrB_free (&adj_matrices[1]);
        info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices, grammar->terms_count,
                                    grammar->nonterms_count, grammar->rules,
                                    grammar->rules_count, mode, msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_MSG("info = %d (%s)", info, msg);

        LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
        LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    }

    // adj_matrices = NULL;
    {
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
        GrB_Type all_paths_t = NULL;

        info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, NULL, grammar->terms_count,
                                    grammar->nonterms_count, grammar->rules,
                                    grammar->rules_count, mode, msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_MSG("info = %d (%s)", info, msg);

        LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
    }

    // outputs = NULL;
    {
        GrB_Matrix *adj_matrices = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
        GrB_Type all_paths_t = NULL;

        info = LAGraph_CFL_AllPaths (NULL, &all_paths_t, adj_matrices, grammar->terms_count,
                                    grammar->nonterms_count, grammar->rules,
                                    grammar->rules_count, mode, msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_MSG("info = %d (%s)", info, msg);

        LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    }

    // grammar.rules = NULL;
    {
        GrB_Matrix *adj_matrices = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, grammar->nonterms_count, msg));
        GrB_Type all_paths_t = NULL;

        info = LAGraph_CFL_AllPaths (outputs, &all_paths_t, adj_matrices, grammar->terms_count,
                                    grammar->nonterms_count, NULL, grammar->rules_count, mode,
                                    msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_MSG("info = %d (%s)", info, msg);

        LAGraph_CFL_AllPaths_free_outputs (outputs, grammar->nonterms_count, &all_paths_t);
        LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    }

    teardown();
#endif
}

TEST_LIST = {
#if LAGRAPH_SUITESPARSE
    {"CFL_AllPaths_complex_grammar", test_CFL_AllPaths_complex_grammar},
    {"CFL_AllPaths_cycle", test_CFL_AllPaths_cycle},
    {"CFL_AllPaths_two_cycle", test_CFL_AllPaths_two_cycle},
    {"CFL_AllPaths_two_terminal_rules", test_CFL_AllPaths_two_terminal_rules},
    {"CFL_AllPaths_labels_more_than_nonterms",
     test_CFL_AllPaths_labels_more_than_nonterms},
    {"CFL_AllPaths_tree", test_CFL_AllPaths_tree},
    {"CFL_AllPaths_line", test_CFL_AllPaths_line},
    {"CFL_AllPaths_two_nodes_cycle", test_CFL_AllPaths_two_nodes_cycle},
    {"CFL_AllPaths_multi_witness", test_CFL_AllPaths_multi_witness},
    {"CFL_AllPaths_basic_invalid_rules", test_CFL_AllPaths_invalid_rules},
    {"CFL_AllPaths_invalid_mode", test_CFL_AllPaths_invalid_mode},
    {"CFL_AllPaths_with_empty_adj_matrix", test_CFL_AllPaths_with_empty_adj_matrix},
    {"CFL_AllPaths_null_pointers", test_CFL_AllPaths_null_pointers},
    {"CFL_AllPathsPost_complex_grammar", test_CFL_AllPathsPost_complex_grammar},
    {"CFL_AllPathsPost_cycle", test_CFL_AllPathsPost_cycle},
    {"CFL_AllPathsPost_two_cycle", test_CFL_AllPathsPost_two_cycle},
    {"CFL_AllPathsPost_labels_more_than_nonterms",
     test_CFL_AllPathsPost_labels_more_than_nonterms},
    {"CFL_AllPathsPost_tree", test_CFL_AllPathsPost_tree},
    {"CFL_AllPathsPost_line", test_CFL_AllPathsPost_line},
    {"CFL_AllPathsPost_two_nodes_cycle", test_CFL_AllPathsPost_two_nodes_cycle},
    {"CFL_AllPathsPost_multi_witness", test_CFL_AllPathsPost_multi_witness},
    {"CFL_AllPathsPost_basic_invalid_rules", test_CFL_AllPathsPost_invalid_rules},
    {"CFL_AllPathsPost_with_empty_adj_matrix",
     test_CFL_AllPathsPost_with_empty_adj_matrix},
    {"CFL_AllPathsPost_null_pointers", test_CFL_AllPathsPost_null_pointers},
#endif
    {NULL, NULL}};
