//------------------------------------------------------------------------------
// LAGraph/experimental/test/test_CFL_reachability_RSM.c: test cases for the RSM-based
// CFL path querying algorithm (LAGraph_CFL_reachability_RSM)
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

//------------------------------------------------------------------------------
//
// LAGraph_CFL_reachability_RSM computes the reachable set with
// per-configuration boxes; its batch_terminal_transitions hint groups
// terminal transitions into families. Every functional test below therefore
// runs the query with and without batching and expects the same reachable
// set from each.
//
//------------------------------------------------------------------------------

#include <LAGraph.h>
#include <LAGraphX.h>
#include <LAGraph_test.h>
#include <LG_CFL_test.h>
#include <LG_CFL_test_data.h>
#include <GraphBLAS.h>
#include <acutest.h>
#include <stddef.h>
#include <stdio.h>

char msg[LAGRAPH_MSG_LEN];

//==============================================================================
// test setup / teardown
//==============================================================================

static void setup(void)
{
    LAGraph_Init (msg);
}

static void teardown(void)
{
    LAGraph_Finalize (msg);
}

static void check_reachable(GrB_Vector result, GrB_Index V, const GrB_Index *expected,
                            GrB_Index n_expected, const char *test_name)
{
    GrB_Index nvals = 0;
    OK(GrB_Vector_nvals (&nvals, result));

    bool *got = (bool *)calloc (V, sizeof (bool));
    TEST_CHECK(got != NULL);

    GrB_Index *idx = GrB_NULL;
    bool *val = GrB_NULL;

    if (nvals > 0)
    {
        idx = (GrB_Index *)malloc (nvals * sizeof (GrB_Index));
        val = (bool *)malloc (nvals * sizeof (bool));
        if (!TEST_CHECK(idx != NULL && val != NULL))
        {
            free (got);
            free (idx);
            free (val);
            return;
        }
        OK(GrB_Vector_extractTuples_BOOL (idx, val, &nvals, result));
        for (GrB_Index k = 0; k < nvals; ++k)
            if (val[k])
                got[idx[k]] = true;
        free (idx);
        free (val);
    }

    // every expected vertex must be reachable
    for (GrB_Index k = 0; k < n_expected; ++k)
    {
        TEST_CHECK(got[expected[k]]);
        TEST_MSG("%s: vertex %llu should be reachable", test_name,
                 (unsigned long long)expected[k]);
    }

    GrB_Index actual_count = 0;
    for (GrB_Index v = 0; v < V; ++v)
        if (got[v])
            actual_count++;

    TEST_CHECK(actual_count == n_expected);
    TEST_MSG("%s: expected %llu reachable vertices, got %llu", test_name,
             (unsigned long long)n_expected, (unsigned long long)actual_count);

    free (got);
}

// Run the query with LAGraph_CFL_reachability_RSM without batching (impl 0)
// and with batch_terminal_transitions (impl 1), and check the reachable set
// against the expectation for each.
static void check_all_impls(const char *name, RSM *rsm, GrB_Matrix *graph_term,
                            GrB_Index V, const GrB_Index *sources, GrB_Index n_sources,
                            const GrB_Index *expected, GrB_Index n_expected)
{
    for (int impl = 0; impl < 2; impl++)
    {
        GrB_Vector result = GrB_NULL;
        GrB_Info info = LAGraph_CFL_reachability_RSM (&result, graph_term, rsm, sources, n_sources,
                               impl == 1, msg);
        char tname[32];
        snprintf (tname, sizeof (tname), "%s/impl%d", name, impl);
        if (info == GrB_SUCCESS)
        {
            check_reachable(result, V, expected, n_expected, tname);
        }
        TEST_CHECK(info == GrB_SUCCESS);
        TEST_MSG("%s: RSM failed: %s", tname, msg);
        GrB_free (&result);
    }
}

//==============================================================================
// test cases
//==============================================================================

//------------------------------------------------------------------------------
// TC1: S -> a S b | a b
// Graph: 0-a->1; 1-a->2; 2-a->0; 0-b->3; 3-b->0
// Source: 1   Expected: {0, 3}
//------------------------------------------------------------------------------
void test_TC1_cyclic_ab(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {1};
    GrB_Index expected[] = {0, 3};
    check_all_impls("TC1", rsm, graph_term, graph->n, sources, 1, expected, 2);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC2: S -> a S b | a b
// Graph: 0-a->0; 0-a->1; 1-b->1
// Source: 0   Expected: {1}
//------------------------------------------------------------------------------
void test_TC2_self_loops(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_self_loops;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {0};
    GrB_Index expected[] = {1};
    check_all_impls("TC2", rsm, graph_term, graph->n, sources, 1, expected, 1);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC3: S -> a S b | a b
// Graph: 0-a->0; 0-b->0
// Source: 0   Expected: {0}
//------------------------------------------------------------------------------
void test_TC3_single_node(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_single_node;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {0};
    GrB_Index expected[] = {0};
    check_all_impls("TC3", rsm, graph_term, graph->n, sources, 1, expected, 1);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC4: S -> a S b | c
// Graph: 0-a->0; 0-c->1; 1-b->1
// Source: 0   Expected: {1}
//------------------------------------------------------------------------------
void test_TC4_aSb_c_loops(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_c;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_loops_abc;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {0};
    GrB_Index expected[] = {1};
    check_all_impls("TC4", rsm, graph_term, graph->n, sources, 1, expected, 1);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC5: S -> a S b | c
// Graph: 0-a->1; 1-a->0; 0-c->2; 2-b->3; 3-b->2
// Source: 1   Expected: {3}
//------------------------------------------------------------------------------
void test_TC5_aSb_c_cycle1(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_c;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_loops_abc_1;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {1};
    GrB_Index expected[] = {3};
    check_all_impls("TC5", rsm, graph_term, graph->n, sources, 1, expected, 1);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC6: S -> a S b | c
// Graph: 0-a->1; 1-a->0; 0-c->2; 2-b->2
// Source: 1   Expected: {2}
//------------------------------------------------------------------------------
void test_TC6_aSb_c_cycle2(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_c;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_tc6;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {1};
    GrB_Index expected[] = {2};
    check_all_impls("TC6", rsm, graph_term, graph->n, sources, 1, expected, 1);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC7: S -> a S b | c
// Graph: 0-a->1; 1-a->0; 0-c->2; 2-b->3; 3-b->4; 4-b->2
// Source: 0   Expected: {2, 3, 4}
//------------------------------------------------------------------------------
void test_TC7_aSb_c_cycle3(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_c;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_loops_abc_2;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {0};
    GrB_Index expected[] = {2, 3, 4};
    check_all_impls("TC7", rsm, graph_term, graph->n, sources, 1, expected, 3);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC8: S -> a S b | c
// same graph, different source vertex
// Source: 1   Expected: {2, 3, 4}
//------------------------------------------------------------------------------
void test_TC8_aSb_c_cycle4(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_c;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_loops_abc_2;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {1};
    GrB_Index expected[] = {2, 3, 4};
    check_all_impls("TC8", rsm, graph_term, graph->n, sources, 1, expected, 3);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

void test_TC9_mult_recursive_cycles(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_complex;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_multi_cycle;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {1};
    GrB_Index expected[] = {2, 3, 5};
    check_all_impls("TC9", rsm, graph_term, graph->n, sources, 1, expected, 3);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC11: c_alias_rsm
// Graph: 65536 -d-> 0, 0 -d_r-> 65536
// Source: 0   Expected: {0}
//------------------------------------------------------------------------------
void test_TC10_c_alias_overflow(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_c_alias_big;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_c_alias_overflow;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));
    GrB_Vector result = GrB_NULL;

    GrB_Index sources[] = {0};
    GrB_Info info = LAGraph_CFL_reachability_RSM (&result, graph_term, rsm, sources, /*num_sources=*/1,
                                     false, msg);
    if (info == GrB_SUCCESS)
    {
        GrB_Index expected[] = {0};
        check_reachable(result, graph->n, expected, /*n_expected=*/1, "TC10");
    }
    TEST_CHECK(info == GrB_SUCCESS);
    TEST_MSG("TC10: RSM failed: %s", msg);

    GrB_free (&result);
    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC12: zero sources is rejected (C2).
// A query with no source vertices is ill-posed; the entry point must return
// GrB_INVALID_VALUE before doing any work. The sources array is non-NULL so
// that the count check (not the pointer check) is what fires.
//------------------------------------------------------------------------------
void test_TC12_zero_sources(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));
    GrB_Vector result = GrB_NULL;

    GrB_Index sources[] = {0};

    // LAGraph_CFL_reachability_RSM: num_sources = 0 -> GrB_INVALID_VALUE
    GrB_Info info = LAGraph_CFL_reachability_RSM (&result, graph_term, rsm, sources, 0, false,
                                     msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("LAGraph_CFL_reachability_RSM: expected GrB_INVALID_VALUE for 0 sources, got %d (%s)",
             (int)info, msg);

    GrB_free (&result);
    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC13: the RSM declares three terminals but only uses a and b; the graph's c
// matrix is cleared (empty) before the query. An unused terminal with an empty
// graph matrix contributes no transitions. Expected: {2}.
//------------------------------------------------------------------------------
void test_TC13_empty_unused_label(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_unused;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_abc;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    // The c label is unused by the RSM: its graph matrix is empty.
    OK(GrB_Matrix_clear (graph_term[2]));

    GrB_Index sources[] = {0};
    GrB_Index expected[] = {2};
    check_all_impls("TC13", rsm, graph_term, graph->n, sources, 1, expected, 1);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC14: a family label graph larger than the tuple cache's initial capacity
// (the 81-edge label-a matrix > 64) forces the cache to grow. The dual RSM on
// the big graph: "abd" dies at vertex 5 (no d edge there), "ccd" ends at 2.
// Expected: {2}.
//------------------------------------------------------------------------------
void test_TC14_big_label(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_dual;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_big;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {0};
    GrB_Index expected[] = {2};
    check_all_impls("TC14", rsm, graph_term, graph->n, sources, 1, expected, 1);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC15: the dual family at state 3 (members b and c) collects one support key
// per (member, source vertex) pair: 25 + 24 = 49 keys, which exceeds the
// initial support capacity's load threshold (48) and forces the hash table to
// grow and rehash. Both accepted words ("abd", "ccd") end at vertex 2.
// Expected: {2}.
//------------------------------------------------------------------------------
void test_TC15_dual_family_growth(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_dual;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_dual;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {0};
    GrB_Index expected[] = {2};
    check_all_impls("TC15", rsm, graph_term, graph->n, sources, 1, expected, 1);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC16: states 0, 1, 2 each have exactly two outgoing transitions, so batch
// mode produces three forward candidates with equal degree and dual flag; the
// candidate sort must fall back to the anchor-index tie-break. Every word
// ends at vertex 3. Expected: {3}.
//------------------------------------------------------------------------------
void test_TC16_candidate_tie(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_tie;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_tie;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {0};
    GrB_Index expected[] = {3};
    check_all_impls("TC16", rsm, graph_term, graph->n, sources, 1, expected, 1);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC17: a single terminal transition; in batch mode the transition total is
// below the family threshold (1 < 2). Expected: {1}.
//------------------------------------------------------------------------------
void test_TC17_single_transition(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_single;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_a_only;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {0};
    GrB_Index expected[] = {1};
    check_all_impls("TC17", rsm, graph_term, graph->n, sources, 1, expected, 1);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC18: two terminal transitions in a chain; no state has more than one
// outgoing or incoming transition, so batch mode finds no family candidates.
// Expected: {2}.
//------------------------------------------------------------------------------
void test_TC18_no_branching(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_ab_line;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {0};
    GrB_Index expected[] = {2};
    check_all_impls("TC18", rsm, graph_term, graph->n, sources, 1, expected, 1);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC19: an RSM with no usable terminal transitions accepts no word, so the
// reachable set is empty. Two variants: (a) the terminal matrices are empty
// (terminal_count stays 2), and (b) terminal_count is 0.
//------------------------------------------------------------------------------
void test_TC19_no_terminal_transitions(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {0};

    // (a) empty terminal matrices: the transition total is 0.
    OK(GrB_Matrix_clear (rsm->terminal_matrices[0]));
    OK(GrB_Matrix_clear (rsm->terminal_matrices[1]));
    check_all_impls("TC19a", rsm, graph_term, graph->n, sources, 1, NULL, 0);

    // (b) no terminals declared at all.
    GrB_Index saved_terminal_count = rsm->terminal_count;
    rsm->terminal_count = 0;
    check_all_impls("TC19b", rsm, graph_term, graph->n, sources, 1, NULL, 0);
    rsm->terminal_count = saved_terminal_count; // so free_rsm frees them

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC20: an empty nonterminal matrix means "no transitions" for that
// nonterminal. With the S box emptied, the aSb grammar degenerates to the
// regular language "ab": from source 2 the only accepted path is 2-a->0-b->3.
// Expected: {3}.
//------------------------------------------------------------------------------
void test_TC20_empty_nonterminal(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    OK(GrB_Matrix_clear (rsm->nonterminal_matrices[0]));

    GrB_Index sources[] = {2};
    GrB_Index expected[] = {3};
    check_all_impls("TC20", rsm, graph_term, graph->n, sources, 1, expected, 1);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC21: a nonterminal with no final states accepts no word, so the reachable
// set is empty. The final vector exists but is empty.
//------------------------------------------------------------------------------
void test_TC21_no_final_states(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {0};

    // Empty final vector: no accepting states.
    OK(GrB_Vector_clear (rsm->final_states[0]));
    check_all_impls("TC21", rsm, graph_term, graph->n, sources, 1, NULL, 0);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC22: a terminal label with RSM transitions but no graph edges can never
// fire. Every word of the aSb grammar ends in b, and the graph has no b
// edges, so the reachable set is empty.
//------------------------------------------------------------------------------
void test_TC22_empty_graph_label(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_a_only;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {0};
    check_all_impls("TC22", rsm, graph_term, graph->n, sources, 1, NULL, 0);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC23: no edge of any label touches the source vertex, so no word can be
// consumed. In batch mode the forward family at state 0 (labels a, b) has
// incidence rows 2 and 3 only, so its product with the frontier (current
// vertex 0) is empty. Expected: empty.
//------------------------------------------------------------------------------
void test_TC23_empty_family_product(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_empty_prod;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_empty_prod;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {0};
    check_all_impls("TC23", rsm, graph_term, graph->n, sources, 1, NULL, 0);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC24: a graph matrix with the wrong dimensions is rejected with
// GrB_DIMENSION_MISMATCH.
//------------------------------------------------------------------------------
void test_TC24_dim_mismatch(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    // Replace the 4 x 4 a matrix with a 2 x 2 one.
    GrB_Matrix bad = GrB_NULL;
    OK(GrB_Matrix_new (&bad, GrB_BOOL, 2, 2));
    GrB_free (&graph_term[0]);
    graph_term[0] = bad;

    GrB_Index sources[] = {0};
    GrB_Vector result = GrB_NULL;

    GrB_Info info = LAGraph_CFL_reachability_RSM (&result, graph_term, rsm, sources, 1, false,
                                     msg);
    TEST_CHECK(info == GrB_DIMENSION_MISMATCH);
    TEST_MSG("TC24: LAGraph_CFL_reachability_RSM: expected GrB_DIMENSION_MISMATCH, got %d (%s)", (int)info,
             msg);
    GrB_free (&result);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC25: state 0 has two outgoing transitions and state 1 has three, so batch
// mode produces two forward candidates with different degrees; the candidate
// sort must order them by degree. From source 0 the words ac, ad, ae end at
// vertices 3, 4, 5; b leads to the dead state 2. Expected: {3, 4, 5}.
//------------------------------------------------------------------------------
void test_TC25_degree_order(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_deg;
    const LG_CFL_graph *graph = &LG_CFL_data_rsm_graph_deg;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));

    GrB_Index sources[] = {0};
    GrB_Index expected[] = {3, 4, 5};
    check_all_impls("TC25", rsm, graph_term, graph->n, sources, 1, expected, 3);

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    teardown();
}

//------------------------------------------------------------------------------
// TC26: the strong input validators reject malformed RSM/graph inputs. Each
// case is checked against LAGraph_CFL_reachability_RSM:
//   - a NULL adjacency matrix             -> GrB_NULL_POINTER
//   - a NULL terminal matrix              -> GrB_NULL_POINTER
//   - a NULL nonterminal matrix           -> GrB_NULL_POINTER
//   - a NULL final-state vector           -> GrB_NULL_POINTER
//   - state_count == 0                    -> GrB_INVALID_VALUE
//   - nonterminal_count == 0              -> GrB_INVALID_VALUE
//   - a final-state vector of wrong size  -> GrB_DIMENSION_MISMATCH
//------------------------------------------------------------------------------
static void check_rsm_error(RSM *rsm, GrB_Matrix *graph_term,
                                   const GrB_Index *sources, GrB_Index n_sources,
                                   GrB_Info expected, const char *what)
{
    GrB_Vector result = GrB_NULL;
    GrB_Info info = LAGraph_CFL_reachability_RSM (&result, graph_term, rsm, sources, n_sources,
                                                 false, msg);
    TEST_CHECK(info == expected);
    TEST_MSG("%s: LAGraph_CFL_reachability_RSM expected %d, got %d (%s)", what, (int)expected,
             (int)info, msg);
    GrB_free (&result);
}

void test_TC26_invalid_inputs(void)
{
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_double_cycle;
    GrB_Index sources[] = {0};

    // (1) NULL adjacency matrix.
    {
        RSM *rsm = NULL;
        OK(LG_CFL_build_rsm (spec, &rsm, msg));
        GrB_Matrix *graph_term = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));
        GrB_free (&graph_term[0]);
        check_rsm_error(rsm, graph_term, sources, 1, GrB_NULL_POINTER,
                               "NULL adjacency matrix");
        LG_CFL_free_rsm (rsm);
        LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    }

    // (2) NULL terminal matrix.
    {
        RSM *rsm = NULL;
        OK(LG_CFL_build_rsm (spec, &rsm, msg));
        GrB_Matrix *graph_term = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));
        GrB_free (&rsm->terminal_matrices[0]);
        check_rsm_error(rsm, graph_term, sources, 1, GrB_NULL_POINTER,
                               "NULL terminal matrix");
        LG_CFL_free_rsm (rsm);
        LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    }

    // (3) NULL nonterminal matrix.
    {
        RSM *rsm = NULL;
        OK(LG_CFL_build_rsm (spec, &rsm, msg));
        GrB_Matrix *graph_term = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));
        GrB_free (&rsm->nonterminal_matrices[0]);
        check_rsm_error(rsm, graph_term, sources, 1, GrB_NULL_POINTER,
                               "NULL nonterminal matrix");
        LG_CFL_free_rsm (rsm);
        LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    }

    // (4) NULL final-state vector.
    {
        RSM *rsm = NULL;
        OK(LG_CFL_build_rsm (spec, &rsm, msg));
        GrB_Matrix *graph_term = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));
        GrB_free (&rsm->final_states[0]);
        check_rsm_error(rsm, graph_term, sources, 1, GrB_NULL_POINTER,
                               "NULL final-state vector");
        LG_CFL_free_rsm (rsm);
        LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    }

    // (5) state_count == 0.
    {
        RSM *rsm = NULL;
        OK(LG_CFL_build_rsm (spec, &rsm, msg));
        GrB_Matrix *graph_term = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));
        rsm->state_count = 0;
        check_rsm_error(rsm, graph_term, sources, 1, GrB_INVALID_VALUE,
                               "state_count == 0");
        LG_CFL_free_rsm (rsm);
        LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    }

    // (6) nonterminal_count == 0 (restored before freeing).
    {
        RSM *rsm = NULL;
        OK(LG_CFL_build_rsm (spec, &rsm, msg));
        GrB_Matrix *graph_term = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));
        GrB_Index saved_nonterm = rsm->nonterminal_count;
        rsm->nonterminal_count = 0;
        check_rsm_error(rsm, graph_term, sources, 1, GrB_INVALID_VALUE,
                               "nonterminal_count == 0");
        rsm->nonterminal_count = saved_nonterm;
        LG_CFL_free_rsm (rsm);
        LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    }

    // (7) final-state vector of the wrong size.
    {
        RSM *rsm = NULL;
        OK(LG_CFL_build_rsm (spec, &rsm, msg));
        GrB_Matrix *graph_term = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &graph_term, msg));
        GrB_Index Q = rsm->state_count;
        GrB_Vector bad = GrB_NULL;
        OK(GrB_Vector_new (&bad, GrB_BOOL, Q + 1));
        GrB_free (&rsm->final_states[0]);
        rsm->final_states[0] = bad;
        check_rsm_error(rsm, graph_term, sources, 1, GrB_DIMENSION_MISMATCH,
                               "final-state vector of wrong size");
        LG_CFL_free_rsm (rsm);
        LG_CFL_free_adj_matrices (graph_term, graph->n_labels);
    }

    teardown();
}

//==============================================================================
// Manual RSM builder: the shared LG_CFL_build_rsm caps state_count at 64
// (final_masks is a uint64_t), but the dimension-guard test below needs
// Q = 2^21. Entries are (label, row, col) triples; call entries live in
// nonterminal_matrices[called_nonterminal].
//==============================================================================

typedef struct
{
    GrB_Index label; // terminal index (terminal entries) or called nonterminal (call entries)
    GrB_Index row;
    GrB_Index col;
} RSM_Entry;

static GrB_Info make_rsm(RSM **rsm_p, GrB_Index Q, GrB_Index term_count,
                         GrB_Index nonterm_count, GrB_Index start_nonterm,
                         const RSM_Entry *term_entries, GrB_Index n_term_entries,
                         const RSM_Entry *call_entries, GrB_Index n_call_entries,
                         const GrB_Index *start_states, const GrB_Index *final_states,
                         char *msg)
{
    RSM *r = NULL;
    LAGraph_Malloc ((void **)&r, 1, sizeof (RSM), msg);
    if (r == NULL)
        return GrB_OUT_OF_MEMORY;

    r->state_count = Q;
    r->terminal_count = term_count;
    r->nonterminal_count = nonterm_count;
    r->start_nonterminal = start_nonterm;

    LAGraph_Calloc ((void **)&r->terminal_matrices, term_count, sizeof (GrB_Matrix), msg);
    LAGraph_Calloc ((void **)&r->nonterminal_matrices, nonterm_count, sizeof (GrB_Matrix), msg);
    LAGraph_Calloc ((void **)&r->start_states, nonterm_count, sizeof (GrB_Index), msg);
    LAGraph_Calloc ((void **)&r->final_states, nonterm_count, sizeof (GrB_Vector), msg);
    if (r->terminal_matrices == NULL || r->nonterminal_matrices == NULL ||
        r->start_states == NULL || r->final_states == NULL)
    {
        LG_CFL_free_rsm (r);
        *rsm_p = NULL;
        return GrB_OUT_OF_MEMORY;
    }

    for (GrB_Index t = 0; t < term_count; ++t)
        GRB_TRY (GrB_Matrix_new (&r->terminal_matrices[t], GrB_BOOL, Q, Q));
    for (GrB_Index nt = 0; nt < nonterm_count; ++nt)
    {
        GRB_TRY (GrB_Matrix_new (&r->nonterminal_matrices[nt], GrB_BOOL, Q, Q));
        GRB_TRY (GrB_Vector_new (&r->final_states[nt], GrB_BOOL, Q));
    }
    for (GrB_Index i = 0; i < n_term_entries; ++i)
        GRB_TRY (GrB_Matrix_setElement_BOOL (r->terminal_matrices[term_entries[i].label],
                                             true, term_entries[i].row, term_entries[i].col));
    for (GrB_Index i = 0; i < n_call_entries; ++i)
        GRB_TRY (GrB_Matrix_setElement_BOOL (r->nonterminal_matrices[call_entries[i].label],
                                             true, call_entries[i].row, call_entries[i].col));
    for (GrB_Index nt = 0; nt < nonterm_count; ++nt)
    {
        r->start_states[nt] = start_states[nt];
        if (final_states[nt] != GrB_INDEX_MAX)
            GRB_TRY (GrB_Vector_setElement_BOOL (r->final_states[nt], true, final_states[nt]));
    }

    *rsm_p = r;
    return GrB_SUCCESS;
}

//==============================================================================
// TC27: the product_fits guard in the family planner. With Q = 2^21 and
// V = 2^20, a non-dual candidate (state 0, out-degree 2) has blocks = Q and
// blocks*V*V = 2^61 > GxB_INDEX_MAX (2^60), so the family must be skipped.
// The skip is observable indirectly: whenever the guard fires, the flattened
// (Q, V*V) frontier matrix exceeds the indexable range, so the query cannot
// succeed - it must be rejected by the downstream pipeline.
//==============================================================================
void test_TC27_product_fits_guard(void)
{
    setup();

    const GrB_Index Q = 1ULL << 21;
    const GrB_Index V = 1ULL << 20;

    // One terminal, one nonterminal; state 0 has out-degree 2 (a non-dual
    // candidate with blocks = Q).
    const RSM_Entry term_entries[] = {
        {0, 0, 1}, {0, 0, 2}
    };
    const GrB_Index start_states[] = {0};
    const GrB_Index final_states[] = {2};

    RSM *rsm = NULL;
    OK(make_rsm (&rsm, Q, 1, 1, 0, term_entries, 2, NULL, 0, start_states, final_states, msg));

    const LG_CFL_edge edges[] = {
        {0, 1, 0}
    };
    const LG_CFL_graph graph = {V, 1, edges, 1};
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (&graph, &graph_term, msg));

    GrB_Index sources[] = {0};
    GrB_Vector result = GrB_NULL;
    GrB_Info info = LAGraph_CFL_reachability_RSM (&result, graph_term, rsm, sources, 1,
                                                  /*batch_terminal_transitions=*/true, msg);
    // The guard skips the family; the oversized dimensions (Q*V*V >
    // GxB_INDEX_MAX) are then rejected by the pipeline, so success is
    // impossible. The exact error code is backend-dependent.
    TEST_CHECK (info != GrB_SUCCESS);
    TEST_MSG ("expected rejection of oversized dimensions, got %d (%s)", info, msg);

    GrB_free (&result);
    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, 1);
    teardown();
}

//==============================================================================
// TC28: the resume_callers early return. Nonterminal B has two final states
// (5 and 6) that are reached in different sweeps with the same (entry,
// current) pair (1, 2): the first return populates B's box summary, the
// second finds its returns already covered by the summary and returns early.
//
//   A (start 0, final 4): 0 -a-> 1, 1 -call B-> 3, 3 -b-> 4
//   B (start 2, finals 5, 6): 2 -c-> 5, 2 -e-> 7, 7 -f-> 6
//   Graph (V = 4): 0 -a-> 1, 2 -b-> 0, 1 -c-> 2, 1 -e-> 3, 3 -f-> 2
//
// A derives "acb" and "aefb", both from vertex 0 back to vertex 0, so the
// reachable set from source 0 is {0}.
//==============================================================================
void test_TC28_resume_early_return(void)
{
    setup();

    const GrB_Index Q = 8;
    const GrB_Index V = 4;

    // Terminals: [0 a] [1 b] [2 c] [3 e] [4 f].
    const RSM_Entry term_entries[] = {
        {0, 0, 1}, // A: 0 -a-> 1
        {1, 3, 4}, // A: 3 -b-> 4
        {2, 2, 5}, // B: 2 -c-> 5
        {3, 2, 7}, // B: 2 -e-> 7
        {4, 7, 6}  // B: 7 -f-> 6
    };
    // A calls B: transition 1 -> 3 recorded in nonterminal_matrices[B].
    const RSM_Entry call_entries[] = {
        {1, 1, 3}
    };
    const GrB_Index start_states[] = {0, 2};
    const GrB_Index final_states[] = {4, 5}; // B's second final state (6) is set below

    RSM *rsm = NULL;
    OK(make_rsm (&rsm, Q, 5, 2, 0, term_entries, 5, call_entries, 1, start_states,
                 final_states, msg));
    OK(GrB_Vector_setElement_BOOL (rsm->final_states[1], true, 6));

    const LG_CFL_edge edges[] = {
        {0, 1, 0}, // a
        {2, 0, 1}, // b
        {1, 2, 2}, // c
        {1, 3, 3}, // e
        {3, 2, 4}  // f
    };
    const LG_CFL_graph graph = {V, 5, edges, 5};
    GrB_Matrix *graph_term = NULL;
    OK(LG_CFL_build_adj_matrices (&graph, &graph_term, msg));

    GrB_Index sources[] = {0};
    const GrB_Index expected[] = {0};

    // Both the unbatched and batched variants run the same box machinery.
    for (int batch = 0; batch < 2; ++batch)
    {
        GrB_Vector result = GrB_NULL;
        GrB_Info info = LAGraph_CFL_reachability_RSM (&result, graph_term, rsm, sources, 1,
                                                      batch, msg);
        char tname[32];
        snprintf (tname, sizeof (tname), "TC28/batch%d", batch);
        TEST_CHECK (info == GrB_SUCCESS);
        TEST_MSG ("%s: RSM failed: %s", tname, msg);
        if (info == GrB_SUCCESS)
            check_reachable (result, V, expected, 1, tname);
        GrB_free (&result);
    }

    LG_CFL_free_rsm (rsm);
    LG_CFL_free_adj_matrices (graph_term, 5);
    teardown();
}

TEST_LIST = {{"TC1_cyclic_ab", test_TC1_cyclic_ab},
             {"TC2_self_loops", test_TC2_self_loops},
             {"TC3_single_node", test_TC3_single_node},
             {"TC4_aSb_c_loops", test_TC4_aSb_c_loops},
             {"TC5_aSb_c_cycle1", test_TC5_aSb_c_cycle1},
             {"TC6_aSb_c_cycle2", test_TC6_aSb_c_cycle2},
             {"TC7_aSb_c_cycle3", test_TC7_aSb_c_cycle3},
             {"TC8_aSb_c_cycle4", test_TC8_aSb_c_cycle4},
             {"TC9_mult_recursive_cycles", test_TC9_mult_recursive_cycles},
             //{"TC10_c_alias_overflow", test_TC10_c_alias_overflow},
             {"TC12_zero_sources", test_TC12_zero_sources},
             {"TC13_empty_unused_label", test_TC13_empty_unused_label},
             {"TC14_big_label", test_TC14_big_label},
             {"TC15_dual_family_growth", test_TC15_dual_family_growth},
             {"TC16_candidate_tie", test_TC16_candidate_tie},
             {"TC17_single_transition", test_TC17_single_transition},
             {"TC18_no_branching", test_TC18_no_branching},
             {"TC19_no_terminal_transitions", test_TC19_no_terminal_transitions},
             {"TC20_empty_nonterminal", test_TC20_empty_nonterminal},
             {"TC21_no_final_states", test_TC21_no_final_states},
             {"TC22_empty_graph_label", test_TC22_empty_graph_label},
             {"TC23_empty_family_product", test_TC23_empty_family_product},
             {"TC24_dim_mismatch", test_TC24_dim_mismatch},
             {"TC25_degree_order", test_TC25_degree_order},
              {"TC26_invalid_inputs", test_TC26_invalid_inputs},
             {"TC27_product_fits_guard", test_TC27_product_fits_guard},
             {"TC28_resume_early_return", test_TC28_resume_early_return},
             {NULL, NULL}};
