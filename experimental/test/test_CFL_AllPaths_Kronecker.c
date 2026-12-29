//------------------------------------------------------------------------------
// LAGraph/experimental/test/test_CFL_AllPaths_Kronecker.c: test cases for the
// Kronecker-product All-Pairs CFL reachability algorithms
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Arthur Kulik, Nizhny Novgorod State University;
// Ilhom Kombaev, Semyon Grigorev, St. Petersburg State
// University.

//------------------------------------------------------------------------------
//
// Both LAGraph_CFL_AllPaths_Kronecker (multi-source BFS) and
// LAGraph_CFL_AllPaths_Kronecker_incr (incremental transitive closure) share
// one signature and one setup; only the search strategy differs. Every
// correctness test below therefore runs both variants and expects identical
// results. The expected results are either the CFG_bench ground truth (156),
// hand-computed, or obtained by cross-checking against the independent
// WCNF-based LAGraph_CFL_reachability.
//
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

// The two Kronecker variants share one signature; index 0 is the multi-source
// BFS variant, index 1 the incremental-closure variant.
static GrB_Info (*kron_variants[2])(GrB_Matrix *, GrB_Matrix *, const GrB_Matrix *,
                                    const RSM *, char *) = {
    LAGraph_CFL_AllPaths_Kronecker,
    LAGraph_CFL_AllPaths_Kronecker_incr,
};

//====================
// Correctness
//====================

// Ground truth from CFG_bench (configs/for_test.csv): on the c_alias call
// graph (wc.g) with the c_alias RSM, the nnz of the start nonterminal's output
// is 156. Both variants must agree, and every nonterminal slot must be filled.
void test_CFL_Kron_ground_truth(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_c_alias_rsm;
    const LG_CFL_graph *graph = &LG_CFL_data_wc_g;

    for (int variant = 0; variant < 2; variant++)
    {
        RSM *rsm = NULL;
        OK(LG_CFL_build_rsm (spec, &rsm, msg));
        GrB_Matrix *adj = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &adj, msg));
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, (int32_t)rsm->nonterminal_count, msg));
        GrB_Matrix M_transitions = NULL;

        GrB_Info info = kron_variants[variant](&M_transitions, outputs, adj,
                                               rsm, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        TEST_MSG("variant %d: %s", variant, msg);
        if (info == GrB_SUCCESS)
        {
            // M_transitions is the (Q*V) x (Q*V) transition matrix of the
            // RSM expanded over the graph.
            TEST_CHECK(M_transitions != NULL);
            if (M_transitions != NULL)
            {
                GrB_Index dim = rsm->state_count * graph->n;
                GrB_Index nrows = 0, ncols = 0;
                OK(GrB_Matrix_nrows (&nrows, M_transitions));
                OK(GrB_Matrix_ncols (&ncols, M_transitions));
                TEST_CHECK(nrows == dim && ncols == dim);
                TEST_MSG("variant %d: M_transitions %" PRIu64 "x%" PRIu64
                         " (want %" PRIu64 ")", variant, (uint64_t)nrows,
                         (uint64_t)ncols, (uint64_t)dim);
                // The expanded-RSM transition matrix must have the expected
                // form (lifted terminal transitions present, nothing outside
                // the allowed blocks).
                TEST_CHECK(LG_CFL_check_kron_transitions_form (M_transitions,
                                                               adj, rsm, msg));
                TEST_MSG("variant %d: M_transitions form check: %s", variant, msg);
            }
            // Every nonterminal slot is filled.
            for (GrB_Index nt = 0; nt < rsm->nonterminal_count; nt++)
            {
                TEST_CHECK(outputs[nt] != NULL);
            }
            TEST_CHECK(LG_CFL_check_nnz (outputs[rsm->start_nonterminal],
                                        LG_CFL_DATA_C_ALIAS_KRON_NNZ, msg));
            TEST_MSG("variant %d: nnz(outputs[S]) check: %s", variant, msg);
        }

        GrB_free (&M_transitions);
        LG_CFL_free_outputs (outputs, (int32_t)rsm->nonterminal_count);
        LG_CFL_free_adj_matrices (adj, graph->n_labels);
        LG_CFL_free_rsm (rsm);
    }
    teardown();
#endif
}

// Differential: the RSM-based Kronecker algorithms must agree with the
// independent WCNF-based LAGraph_CFL_reachability on the same aSb language
// (S -> aSb | ab), for the start nonterminal, on several graphs.
void test_CFL_Kron_differential(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_aSb;
    const LG_CFL_rsm *rsm_spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graphs[] = {
        &LG_CFL_data_graph_double_cycle,
        &LG_CFL_data_graph_tree,
        &LG_CFL_data_graph_line,
    };

    for (GrB_Index g = 0; g < sizeof (graphs) / sizeof (graphs[0]); g++)
    {
        for (int variant = 0; variant < 2; variant++)
        {
            // Reference: WCNF-based reachability.
            GrB_Matrix *adj_ref = NULL;
            OK(LG_CFL_build_adj_matrices (graphs[g], &adj_ref, msg));
            GrB_Matrix *ref = NULL;
            OK(LG_CFL_init_outputs (&ref, grammar->nonterms_count, msg));
            GrB_Info ref_info = LAGraph_CFL_reachability (
                ref, adj_ref, (int64_t)grammar->terms_count,
                (int64_t)grammar->nonterms_count, grammar->rules,
                (int64_t)grammar->rules_count, msg);
            TEST_CHECK(ref_info == GrB_SUCCESS);
            TEST_MSG("graph %" PRIu64 ": reachability: %s", g, msg);

            // Kronecker on the equivalent RSM.
            RSM *rsm = NULL;
            OK(LG_CFL_build_rsm (rsm_spec, &rsm, msg));
            GrB_Matrix *adj = NULL;
            OK(LG_CFL_build_adj_matrices (graphs[g], &adj, msg));
            GrB_Matrix *outputs = NULL;
            OK(LG_CFL_init_outputs (&outputs, (int32_t)rsm->nonterminal_count, msg));
            GrB_Matrix M_transitions = NULL;
            GrB_Info info = kron_variants[variant](&M_transitions, outputs, adj,
                                                   rsm, msg);
            TEST_CHECK(info == GrB_SUCCESS);
            TEST_MSG("graph %" PRIu64 " variant %d: %s", g, variant, msg);
            if (ref_info == GrB_SUCCESS && info == GrB_SUCCESS)
            {
                // Both compute the aSb reachability for the start nonterminal.
                bool equal = false;
                OK(LAGraph_Matrix_IsEqual (&equal, ref[0], outputs[0], msg));
                TEST_CHECK(equal);
                TEST_MSG("graph %" PRIu64 " variant %d: equality: %s", g, variant, msg);
                TEST_CHECK(LG_CFL_check_kron_transitions_form (M_transitions,
                                                               adj, rsm, msg));
                TEST_MSG("graph %" PRIu64 " variant %d: M_transitions form "
                         "check: %s", g, variant, msg);
            }

            GrB_free (&M_transitions);
            LG_CFL_free_outputs (outputs, (int32_t)rsm->nonterminal_count);
            LG_CFL_free_adj_matrices (adj, graphs[g]->n_labels);
            LG_CFL_free_rsm (rsm);
            LG_CFL_free_outputs (ref, grammar->nonterms_count);
            LG_CFL_free_adj_matrices (adj_ref, graphs[g]->n_labels);
        }
    }
    teardown();
#endif
}

// Hand-computed: the documented LAGraph_CFL_reachability example. With the aSb
// grammar, outputs[S] = {(0, 3), (0, 4), (1, 2), (1, 3)}.
void test_CFL_Kron_hand_computed(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_reach_example;
    const GrB_Index exp_rows[] = {0, 0, 1, 1};
    const GrB_Index exp_cols[] = {3, 4, 2, 3};

    for (int variant = 0; variant < 2; variant++)
    {
        RSM *rsm = NULL;
        OK(LG_CFL_build_rsm (spec, &rsm, msg));
        GrB_Matrix *adj = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &adj, msg));
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, (int32_t)rsm->nonterminal_count, msg));
        GrB_Matrix M_transitions = NULL;

        GrB_Info info = kron_variants[variant](&M_transitions, outputs, adj,
                                               rsm, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        if (info == GrB_SUCCESS)
        {
            TEST_CHECK(LG_CFL_check_pairs (outputs[0], exp_rows, exp_cols, 4, msg));
            TEST_MSG("variant %d: %s", variant, msg);
        }

        GrB_free (&M_transitions);
        LG_CFL_free_outputs (outputs, (int32_t)rsm->nonterminal_count);
        LG_CFL_free_adj_matrices (adj, graph->n_labels);
        LG_CFL_free_rsm (rsm);
    }
    teardown();
#endif
}

// Empty word: a nonterminal whose start state is final accepts the empty word.
// S -> eps gives the identity; S -> a* gives the reflexive-transitive closure
// of the a-edges. Both exercise the "start state is final" setup branch.
void test_CFL_Kron_empty_word(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_graph *graph = &LG_CFL_data_graph_allout; // 5 vertices, a: 0->1..4

    // S -> eps: outputs[S] is the 5-diagonal identity.
    {
        const LG_CFL_rsm *spec = &LG_CFL_data_rsm_epsilon;
        const GrB_Index exp_rows[] = {0, 1, 2, 3, 4};
        const GrB_Index exp_cols[] = {0, 1, 2, 3, 4};
        for (int variant = 0; variant < 2; variant++)
        {
            RSM *rsm = NULL;
            OK(LG_CFL_build_rsm (spec, &rsm, msg));
            GrB_Matrix *adj = NULL;
            OK(LG_CFL_build_adj_matrices (graph, &adj, msg));
            GrB_Matrix *outputs = NULL;
            OK(LG_CFL_init_outputs (&outputs, (int32_t)rsm->nonterminal_count, msg));
            GrB_Matrix M_transitions = NULL;
            GrB_Info info = kron_variants[variant](&M_transitions, outputs, adj,
                                                   rsm, msg);
            TEST_CHECK(info == GrB_SUCCESS);
            if (info == GrB_SUCCESS)
            {
                TEST_CHECK(LG_CFL_check_pairs (outputs[0], exp_rows, exp_cols, 5, msg));
                TEST_MSG("epsilon variant %d: %s", variant, msg);
            }
            GrB_free (&M_transitions);
            LG_CFL_free_outputs (outputs, (int32_t)rsm->nonterminal_count);
            LG_CFL_free_adj_matrices (adj, graph->n_labels);
            LG_CFL_free_rsm (rsm);
        }
    }

    // S -> a*: outputs[S] is the RT-closure of the a-edges: the 5 diagonal
    // pairs plus (0, 1)..(0, 4).
    {
        const LG_CFL_rsm *spec = &LG_CFL_data_rsm_astar;
        const GrB_Index exp_rows[] = {0, 0, 0, 0, 0, 1, 2, 3, 4};
        const GrB_Index exp_cols[] = {0, 1, 2, 3, 4, 1, 2, 3, 4};
        for (int variant = 0; variant < 2; variant++)
        {
            RSM *rsm = NULL;
            OK(LG_CFL_build_rsm (spec, &rsm, msg));
            GrB_Matrix *adj = NULL;
            OK(LG_CFL_build_adj_matrices (graph, &adj, msg));
            GrB_Matrix *outputs = NULL;
            OK(LG_CFL_init_outputs (&outputs, (int32_t)rsm->nonterminal_count, msg));
            GrB_Matrix M_transitions = NULL;
            GrB_Info info = kron_variants[variant](&M_transitions, outputs, adj,
                                                   rsm, msg);
            TEST_CHECK(info == GrB_SUCCESS);
            if (info == GrB_SUCCESS)
            {
                TEST_CHECK(LG_CFL_check_pairs (outputs[0], exp_rows, exp_cols, 9, msg));
                TEST_MSG("astar variant %d: %s", variant, msg);
            }
            GrB_free (&M_transitions);
            LG_CFL_free_outputs (outputs, (int32_t)rsm->nonterminal_count);
            LG_CFL_free_adj_matrices (adj, graph->n_labels);
            LG_CFL_free_rsm (rsm);
        }
    }
    teardown();
#endif
}

// Self-loops: graph_3 has a b-self-loop (0 -> 0). With the aSb grammar,
// outputs[S] = {(0, 0), (1, 0)} (the self-loop enables the aabb / aaabbb
// paths that reach the diagonal).
void test_CFL_Kron_self_loop(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_3; // a: 0->1,1->0; b: 0->0
    const GrB_Index exp_rows[] = {0, 1};
    const GrB_Index exp_cols[] = {0, 0};

    for (int variant = 0; variant < 2; variant++)
    {
        RSM *rsm = NULL;
        OK(LG_CFL_build_rsm (spec, &rsm, msg));
        GrB_Matrix *adj = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &adj, msg));
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, (int32_t)rsm->nonterminal_count, msg));
        GrB_Matrix M_transitions = NULL;

        GrB_Info info = kron_variants[variant](&M_transitions, outputs, adj,
                                               rsm, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        if (info == GrB_SUCCESS)
        {
            TEST_CHECK(LG_CFL_check_pairs (outputs[0], exp_rows, exp_cols, 2, msg));
            TEST_MSG("variant %d: %s", variant, msg);
        }

        GrB_free (&M_transitions);
        LG_CFL_free_outputs (outputs, (int32_t)rsm->nonterminal_count);
        LG_CFL_free_adj_matrices (adj, graph->n_labels);
        LG_CFL_free_rsm (rsm);
    }
    teardown();
#endif
}

// Empty graph: a 0-vertex graph yields 0 x 0 (empty) outputs.
void test_CFL_Kron_empty_graph(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_empty; // 0 x 0, 2 labels

    for (int variant = 0; variant < 2; variant++)
    {
        RSM *rsm = NULL;
        OK(LG_CFL_build_rsm (spec, &rsm, msg));
        GrB_Matrix *adj = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &adj, msg));
        GrB_Matrix *outputs = NULL;
        OK(LG_CFL_init_outputs (&outputs, (int32_t)rsm->nonterminal_count, msg));
        GrB_Matrix M_transitions = NULL;

        GrB_Info info = kron_variants[variant](&M_transitions, outputs, adj,
                                               rsm, msg);
        TEST_CHECK(info == GrB_SUCCESS);
        if (info == GrB_SUCCESS)
        {
            TEST_CHECK(outputs[0] != NULL);
            if (outputs[0] != NULL)
            {
                GrB_Index nnz = 0;
                OK(GrB_Matrix_nvals (&nnz, outputs[0]));
                TEST_CHECK(nnz == 0);
            }
        }

        GrB_free (&M_transitions);
        LG_CFL_free_outputs (outputs, (int32_t)rsm->nonterminal_count);
        LG_CFL_free_adj_matrices (adj, graph->n_labels);
        LG_CFL_free_rsm (rsm);
    }
    teardown();
#endif
}

//====================
// Error paths
//====================

// NULL arguments are rejected before any allocation.
void test_CFL_Kron_null_pointers(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_3;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *adj = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, (int32_t)rsm->nonterminal_count, msg));
    GrB_Matrix M = NULL;
    GrB_Info info;

    for (int variant = 0; variant < 2; variant++)
    {
        info = kron_variants[variant](NULL, outputs, adj, rsm, msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_MSG("variant %d M_transitions_out=NULL: %s", variant, msg);

        info = kron_variants[variant](&M, NULL, adj, rsm, msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_MSG("variant %d outputs=NULL: %s", variant, msg);

        info = kron_variants[variant](&M, outputs, NULL, rsm, msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_MSG("variant %d adj=NULL: %s", variant, msg);

        info = kron_variants[variant](&M, outputs, adj, NULL, msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_MSG("variant %d rsm=NULL: %s", variant, msg);
    }

    LG_CFL_free_outputs (outputs, (int32_t)rsm->nonterminal_count);
    LG_CFL_free_adj_matrices (adj, graph->n_labels);
    LG_CFL_free_rsm (rsm);
    teardown();
#endif
}

// Invalid (but non-NULL) inputs are rejected with the documented error code.
// The malformed-RSM cases shallow-copy a valid RSM and corrupt one field at a
// time; fields that are dereferenced (start_states, the matrices) get a
// private copy first so the shared RSM is left intact.
void test_CFL_Kron_invalid_inputs(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_rsm *spec = &LG_CFL_data_rsm_aSb_ab;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_3;

    RSM *rsm = NULL;
    OK(LG_CFL_build_rsm (spec, &rsm, msg));
    GrB_Matrix *adj = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj, msg));
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, (int32_t)rsm->nonterminal_count, msg));
    GrB_Matrix M = NULL;
    GrB_Info info;

    // Every adj_matrices[t] must be non-null.
    {
        GrB_Matrix *adj2 = NULL;
        OK(LG_CFL_build_adj_matrices (graph, &adj2, msg));
        GrB_free (&adj2[0]);
        info = kron_variants[0](&M, outputs, adj2, rsm, msg);
        TEST_CHECK(info == GrB_NULL_POINTER);
        TEST_MSG("adj[0]=NULL: %s", msg);
        LG_CFL_free_adj_matrices (adj2, graph->n_labels);
    }

    RSM bad = *rsm;

    bad.nonterminal_count = 0;
    info = kron_variants[0](&M, outputs, adj, &bad, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("nonterminal_count=0: %s", msg);
    bad = *rsm;

    bad.terminal_matrices = NULL;
    info = kron_variants[0](&M, outputs, adj, &bad, msg);
    TEST_CHECK(info == GrB_NULL_POINTER);
    TEST_MSG("terminal_matrices=NULL: %s", msg);
    bad = *rsm;

    bad.nonterminal_matrices = NULL;
    info = kron_variants[0](&M, outputs, adj, &bad, msg);
    TEST_CHECK(info == GrB_NULL_POINTER);
    TEST_MSG("nonterminal_matrices=NULL: %s", msg);
    bad = *rsm;

    bad.start_states = NULL;
    info = kron_variants[0](&M, outputs, adj, &bad, msg);
    TEST_CHECK(info == GrB_NULL_POINTER);
    TEST_MSG("start_states=NULL: %s", msg);
    bad = *rsm;

    bad.final_states = NULL;
    info = kron_variants[0](&M, outputs, adj, &bad, msg);
    TEST_CHECK(info == GrB_NULL_POINTER);
    TEST_MSG("final_states=NULL: %s", msg);
    bad = *rsm;

    // start_states[0] out of range [0, Q).
    {
        GrB_Index *ss = NULL;
        OK(LAGraph_Malloc ((void **)&ss, 1, sizeof (GrB_Index), msg));
        ss[0] = rsm->state_count;
        bad.start_states = ss;
        info = kron_variants[0](&M, outputs, adj, &bad, msg);
        TEST_CHECK(info == GrB_INVALID_INDEX);
        TEST_MSG("start_states[0] out of range: %s", msg);
        LAGraph_Free ((void **)&ss, NULL);
        bad = *rsm;
    }

    // terminal_matrices[0] not Q x Q.
    {
        GrB_Matrix small = NULL;
        OK(GrB_Matrix_new (&small, GrB_BOOL, 1, 1));
        GrB_Matrix *tm = NULL;
        OK(LAGraph_Malloc ((void **)&tm, rsm->terminal_count, sizeof (GrB_Matrix), msg));
        for (GrB_Index t = 0; t < rsm->terminal_count; t++)
        {
            tm[t] = rsm->terminal_matrices[t];
        }
        tm[0] = small;
        bad.terminal_matrices = tm;
        info = kron_variants[0](&M, outputs, adj, &bad, msg);
        TEST_CHECK(info == GrB_DIMENSION_MISMATCH);
        TEST_MSG("terminal_matrices[0] not QxQ: %s", msg);
        GrB_free (&small);
        LAGraph_Free ((void **)&tm, NULL);
        bad = *rsm;
    }

    // nonterminal_matrices[0] not Q x Q.
    {
        GrB_Matrix small = NULL;
        OK(GrB_Matrix_new (&small, GrB_BOOL, 1, 1));
        GrB_Matrix *nm = NULL;
        OK(LAGraph_Malloc ((void **)&nm, rsm->nonterminal_count, sizeof (GrB_Matrix), msg));
        for (GrB_Index nt = 0; nt < rsm->nonterminal_count; nt++)
        {
            nm[nt] = rsm->nonterminal_matrices[nt];
        }
        nm[0] = small;
        bad.nonterminal_matrices = nm;
        info = kron_variants[0](&M, outputs, adj, &bad, msg);
        TEST_CHECK(info == GrB_DIMENSION_MISMATCH);
        TEST_MSG("nonterminal_matrices[0] not QxQ: %s", msg);
        GrB_free (&small);
        LAGraph_Free ((void **)&nm, NULL);
        bad = *rsm;
    }

    // The adjacency matrices must be square. (These two run last: the setup
    // clears the outputs slots before failing here, so the shared `outputs`
    // array is left all-NULL and freed as such below.)
    {
        GrB_Matrix *adj_ns = NULL;
        OK(LAGraph_Malloc ((void **)&adj_ns, 2, sizeof (GrB_Matrix), msg));
        OK(GrB_Matrix_new (&adj_ns[0], GrB_BOOL, 2, 3));
        OK(GrB_Matrix_new (&adj_ns[1], GrB_BOOL, 2, 3));
        info = kron_variants[0](&M, outputs, adj_ns, rsm, msg);
        TEST_CHECK(info == GrB_DIMENSION_MISMATCH);
        TEST_MSG("adj not square: %s", msg);
        GrB_free (&adj_ns[0]);
        GrB_free (&adj_ns[1]);
        LAGraph_Free ((void **)&adj_ns, NULL);
    }

    // Later adjacency matrices must match the first one's dimensions.
    {
        GrB_Matrix *adj_inc = NULL;
        OK(LAGraph_Malloc ((void **)&adj_inc, 2, sizeof (GrB_Matrix), msg));
        OK(GrB_Matrix_new (&adj_inc[0], GrB_BOOL, 2, 2));
        OK(GrB_Matrix_new (&adj_inc[1], GrB_BOOL, 3, 3));
        info = kron_variants[0](&M, outputs, adj_inc, rsm, msg);
        TEST_CHECK(info == GrB_DIMENSION_MISMATCH);
        TEST_MSG("adj[1] incompatible: %s", msg);
        GrB_free (&adj_inc[0]);
        GrB_free (&adj_inc[1]);
        LAGraph_Free ((void **)&adj_inc, NULL);
    }

    LG_CFL_free_outputs (outputs, (int32_t)rsm->nonterminal_count);
    LG_CFL_free_adj_matrices (adj, graph->n_labels);
    LG_CFL_free_rsm (rsm);
    teardown();
#endif
}

TEST_LIST = {
    {"CFL_Kron_ground_truth", test_CFL_Kron_ground_truth},
    {"CFL_Kron_differential", test_CFL_Kron_differential},
    {"CFL_Kron_hand_computed", test_CFL_Kron_hand_computed},
    {"CFL_Kron_empty_word", test_CFL_Kron_empty_word},
    {"CFL_Kron_self_loop", test_CFL_Kron_self_loop},
    {"CFL_Kron_empty_graph", test_CFL_Kron_empty_graph},
    {"CFL_Kron_null_pointers", test_CFL_Kron_null_pointers},
    {"CFL_Kron_invalid_inputs", test_CFL_Kron_invalid_inputs},
    {NULL, NULL}};
