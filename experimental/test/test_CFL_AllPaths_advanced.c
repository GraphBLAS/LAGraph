//------------------------------------------------------------------------------
// LAGraph/experimental/test/test_CFL_AllPaths_advanced.c: test cases for the
// optimized all-pairs CFL path information algorithm (EWCNF)
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Ilhom Kombaev, Semyon Grigorev,
// St. Petersburg State University.

//------------------------------------------------------------------------------
//
// LAGraph_CFL_AllPaths_advanced computes, for every symbol of an EWCNF grammar,
// the matrix whose (i, j) element is an AllPathsElem listing the middle
// vertices of the witness paths from i to j labeled by a word derivable from
// the symbol. The correctness tests below anchor the result three ways:
// hand-computed values, a differential comparison against the independent
// WCNF-based LAGraph_CFL_AllPaths, and invariance under the optimization
// mask (bits 0-3 are implementation hints and must not change the result).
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

char msg[LAGRAPH_MSG_LEN];

void setup() { LAGraph_Init(msg); }

void teardown(void) { LAGraph_Finalize(msg); }

//------------------------------------------------------------------------------
// Compare two AllPathsElem matrices element by element: same structure and
// same (sorted) middle-vertex lists at every position. The element arrays
// belong to the matrices and are not freed here.
//------------------------------------------------------------------------------
static void check_allpaths_equal(const char *name, GrB_Matrix A, GrB_Matrix B)
{
    GrB_Index na = 0, nb = 0;
    OK(GrB_Matrix_nvals (&na, A));
    OK(GrB_Matrix_nvals (&nb, B));
    TEST_CHECK(na == nb);
    TEST_MSG("%s: nnz mismatch: %" PRIu64 " vs %" PRIu64, name,
             (uint64_t)na, (uint64_t)nb);
    if (na != nb || na == 0)
    {
        return;
    }

    GrB_Index *ra = NULL, *ca = NULL, *rb = NULL, *cb = NULL;
    AllPathsElem *va = NULL, *vb = NULL;
    OK(LAGraph_Malloc ((void **)&ra, na, sizeof (GrB_Index), msg));
    OK(LAGraph_Malloc ((void **)&ca, na, sizeof (GrB_Index), msg));
    OK(LAGraph_Malloc ((void **)&va, na, sizeof (AllPathsElem), msg));
    OK(LAGraph_Malloc ((void **)&rb, na, sizeof (GrB_Index), msg));
    OK(LAGraph_Malloc ((void **)&cb, na, sizeof (GrB_Index), msg));
    OK(LAGraph_Malloc ((void **)&vb, na, sizeof (AllPathsElem), msg));
    GrB_Index nna = na, nnb = nb;
    OK(GrB_Matrix_extractTuples_UDT (ra, ca, va, &nna, A));
    OK(GrB_Matrix_extractTuples_UDT (rb, cb, vb, &nnb, B));

    // Sort both by (row, col); the element arrays are owned by the matrices,
    // so swapping the structs only moves pointers.
    for (GrB_Index i = 0; i < na; i++)
    {
        for (GrB_Index j = i + 1; j < na; j++)
        {
            if (ra[j] < ra[i] || (ra[j] == ra[i] && ca[j] < ca[i]))
            {
                GrB_Index t = ra[i]; ra[i] = ra[j]; ra[j] = t;
                t = ca[i]; ca[i] = ca[j]; ca[j] = t;
                AllPathsElem e = va[i]; va[i] = va[j]; va[j] = e;
            }
        }
    }
    for (GrB_Index i = 0; i < nb; i++)
    {
        for (GrB_Index j = i + 1; j < nb; j++)
        {
            if (rb[j] < rb[i] || (rb[j] == rb[i] && cb[j] < cb[i]))
            {
                GrB_Index t = rb[i]; rb[i] = rb[j]; rb[j] = t;
                t = cb[i]; cb[i] = cb[j]; cb[j] = t;
                AllPathsElem e = vb[i]; vb[i] = vb[j]; vb[j] = e;
            }
        }
    }

    for (GrB_Index i = 0; i < na; i++)
    {
        TEST_CHECK(ra[i] == rb[i] && ca[i] == cb[i]);
        TEST_CHECK(va[i].n == vb[i].n);
        if (ra[i] != rb[i] || ca[i] != cb[i] || va[i].n != vb[i].n)
        {
            TEST_MSG("%s: position (%" PRIu64 ", %" PRIu64 ") differs: n=%"
                     PRIu64 " vs n=%" PRIu64, name, (uint64_t)ra[i],
                     (uint64_t)ca[i], (uint64_t)va[i].n, (uint64_t)vb[i].n);
            continue;
        }
        if (va[i].n == 1)
        {
            TEST_CHECK(va[i].data.single_elem == vb[i].data.single_elem);
            if (va[i].data.single_elem != vb[i].data.single_elem)
            {
                TEST_MSG("%s: (%" PRIu64 ", %" PRIu64 ") single elem %"
                         PRIu64 " vs %" PRIu64, name, (uint64_t)ra[i],
                         (uint64_t)ca[i], (uint64_t)va[i].data.single_elem,
                         (uint64_t)vb[i].data.single_elem);
            }
        }
        else
        {
            for (GrB_Index k = 0; k < va[i].n; k++)
            {
                TEST_CHECK(va[i].data.middle[k] == vb[i].data.middle[k]);
            }
            TEST_MSG("%s: (%" PRIu64 ", %" PRIu64 ") middle-vertex lists "
                     "differ", name, (uint64_t)ra[i], (uint64_t)ca[i]);
        }
    }

    LAGraph_Free ((void **)&ra, NULL);
    LAGraph_Free ((void **)&ca, NULL);
    LAGraph_Free ((void **)&va, NULL);
    LAGraph_Free ((void **)&rb, NULL);
    LAGraph_Free ((void **)&cb, NULL);
    LAGraph_Free ((void **)&vb, NULL);
}

//------------------------------------------------------------------------------
// Check the structure (positions only) of an AllPathsElem matrix: it must
// contain exactly the given (row, col) pairs.
//------------------------------------------------------------------------------
static void check_udt_positions(const char *name, GrB_Matrix M,
                                const GrB_Index *rows, const GrB_Index *cols,
                                GrB_Index n_expected)
{
    GrB_Index nvals = 0;
    OK(GrB_Matrix_nvals (&nvals, M));
    TEST_CHECK(nvals == (GrB_Index)n_expected);
    TEST_MSG("%s: expected %" PRIu64 " entries, got %" PRIu64, name,
             (uint64_t)n_expected, (uint64_t)nvals);
    if (nvals != n_expected || nvals == 0)
    {
        return;
    }
    GrB_Index *r = NULL, *c = NULL;
    AllPathsElem *v = NULL;
    OK(LAGraph_Malloc ((void **)&r, nvals, sizeof (GrB_Index), msg));
    OK(LAGraph_Malloc ((void **)&c, nvals, sizeof (GrB_Index), msg));
    OK(LAGraph_Malloc ((void **)&v, nvals, sizeof (AllPathsElem), msg));
    GrB_Index nn = nvals;
    OK(GrB_Matrix_extractTuples_UDT (r, c, v, &nn, M));
    for (GrB_Index i = 0; i < nvals; i++)
    {
        for (GrB_Index j = i + 1; j < nvals; j++)
        {
            if (r[j] < r[i] || (r[j] == r[i] && c[j] < c[i]))
            {
                GrB_Index t = r[i]; r[i] = r[j]; r[j] = t;
                t = c[i]; c[i] = c[j]; c[j] = t;
            }
        }
    }
    for (GrB_Index i = 0; i < nvals; i++)
    {
        TEST_CHECK(r[i] == rows[i] && c[i] == cols[i]);
        TEST_MSG("%s: position (%" PRIu64 ", %" PRIu64 "), want (%" PRIu64
                 ", %" PRIu64, name, (uint64_t)r[i], (uint64_t)c[i],
                 (uint64_t)rows[i], (uint64_t)cols[i]);
    }
    LAGraph_Free ((void **)&r, NULL);
    LAGraph_Free ((void **)&c, NULL);
    LAGraph_Free ((void **)&v, NULL);
}

//------------------------------------------------------------------------------
// Run LAGraph_CFL_AllPaths_advanced on the given grammar/graph and return the
// outputs (plus the element type); the caller frees them via
// LAGraph_CFL_AllPaths_advanced_free_outputs.
//------------------------------------------------------------------------------
static GrB_Info run_allpaths_adv(const LG_CFL_grammar_ewcnf *grammar,
                                 const GrB_Matrix *adj_matrices,
                                 uint8_t mask, GrB_Matrix **outputs,
                                 GrB_Type *all_paths_t)
{
    *outputs = NULL;
    OK(LAGraph_Calloc ((void **)outputs, grammar->symbols_amount,
                      sizeof (GrB_Matrix), msg));
    return LAGraph_CFL_AllPaths_advanced (*outputs, all_paths_t, adj_matrices,
                                    grammar->symbols_amount, grammar->rules,
                                    grammar->rules_count, mask, msg);
}

//====================
// Correctness
//====================

//------------------------------------------------------------------------------
// Hand-computed: the two-edge line 0 -a-> 1 -b-> 2 with the aSb grammar
// (EWCNF layout, nonterminals first: S=0, A=1, B=2, C=3, a=4, b=5).
//
//   S(0,2) = {1}        the only S-witness path is 0 -> 1 -> 2 ("ab");
//                        its single middle vertex is 1
//   A(0,1) = {INDEX_MAX}  A -> a is a terminal rule (no middle vertex)
//   B(1,2) = {INDEX_MAX}  B -> b is a terminal rule (no middle vertex)
//   C is an empty matrix; the terminal slots (4, 5) are NULL.
//------------------------------------------------------------------------------
void test_CFL_AllPaths_advanced_hand_computed(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_aSb_ewcnf;
    const GrB_Index symbols_amount = grammar->symbols_amount;

    // Nonterminals-first layout: the nonterminal slots [0, 4) stay empty,
    // terminal a -> slot 4, terminal b -> slot 5.
    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (&LG_CFL_data_graph_ab_line,
                                       grammar->nonterms_count,
                                       (int32_t)symbols_amount, &adj_matrices,
                                       msg));

    GrB_Type all_paths_t = NULL;
    GrB_Matrix *outputs = NULL;
    GrB_Info info = run_allpaths_adv(grammar, adj_matrices, 0, &outputs,
                                     &all_paths_t);
    TEST_CHECK(info == GrB_SUCCESS);
    TEST_MSG("hand_computed: AllPaths_adv failed: %s", msg);
    if (info == GrB_SUCCESS)
    {
        // S(0,2) = {1}
        check_udt_positions("hand_computed S", outputs[0],
                            (GrB_Index[]){0}, (GrB_Index[]){2}, 1);
        {
            GrB_Index row, col;
            AllPathsElem val;
            GrB_Index n = 1;
            OK(GrB_Matrix_extractTuples_UDT (&row, &col, &val, &n, outputs[0]));
            TEST_CHECK(val.n == 1 && val.data.single_elem == 1);
            TEST_MSG("hand_computed: S(0,2) middle vertex (want 1): %s", msg);
        }
        // A(0,1) = {INDEX_MAX}, B(1,2) = {INDEX_MAX}
        check_udt_positions("hand_computed A", outputs[1],
                            (GrB_Index[]){0}, (GrB_Index[]){1}, 1);
        check_udt_positions("hand_computed B", outputs[2],
                            (GrB_Index[]){1}, (GrB_Index[]){2}, 1);
        {
            GrB_Index row, col;
            AllPathsElem val;
            GrB_Index n = 1;
            OK(GrB_Matrix_extractTuples_UDT (&row, &col, &val, &n, outputs[1]));
            TEST_CHECK(val.n == 1 && val.data.single_elem == GrB_INDEX_MAX);
            n = 1;
            OK(GrB_Matrix_extractTuples_UDT (&row, &col, &val, &n, outputs[2]));
            TEST_CHECK(val.n == 1 && val.data.single_elem == GrB_INDEX_MAX);
            TEST_MSG("hand_computed: A/B terminal-rule entries (want "
                     "INDEX_MAX): %s", msg);
        }
        // C is an empty matrix; the terminal slots are NULL.
        for (GrB_Index s = 0; s < symbols_amount; s++)
        {
            if (s == 0 || s == 1 || s == 2)
            {
                continue;
            }
            if (s < (GrB_Index)grammar->nonterms_count)
            {
                GrB_Index nnz = 0;
                OK(GrB_Matrix_nvals (&nnz, outputs[s]));
                TEST_CHECK(nnz == 0);
            }
            else
            {
                TEST_CHECK(outputs[s] == NULL);
            }
            TEST_MSG("hand_computed: symbol %" PRIu64
                     " should be empty (or NULL)", (uint64_t)s);
        }
    }

    OK(LAGraph_CFL_AllPaths_advanced_free_outputs (outputs, symbols_amount,
                                             &all_paths_t));
    outputs = NULL;
    all_paths_t = NULL;
    LG_CFL_free_adj_matrices (adj_matrices, (int32_t)symbols_amount);
    teardown();
#endif
}

//------------------------------------------------------------------------------
// Differential: the EWCNF-based LAGraph_CFL_AllPaths_advanced must agree with the
// independent WCNF-based LAGraph_CFL_AllPaths (mode 0) on the same aSb
// grammar, for every nonterminal, on several graphs.
//
// Symbol correspondence: WCNF nonterminal k <-> EWCNF symbol k (the aSb
// EWCNF grammar is nonterminals-first: S=0, A=1, B=2, C=3, a=4, b=5).
//------------------------------------------------------------------------------
void test_CFL_AllPaths_advanced_differential(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *wcnf = &LG_CFL_data_grammar_aSb;
    const LG_CFL_grammar_ewcnf *ewcnf = &LG_CFL_data_grammar_aSb_ewcnf;
    const GrB_Index symbols_amount = ewcnf->symbols_amount;
    const LG_CFL_graph *graphs[] = {
        &LG_CFL_data_graph_double_cycle,
        &LG_CFL_data_graph_tree,
        &LG_CFL_data_graph_line,
    };

    for (GrB_Index g = 0; g < sizeof (graphs) / sizeof (graphs[0]); g++)
    {
        // Reference: WCNF-based AllPaths (mode 0).
        GrB_Matrix *adj_ref = NULL;
        OK(LG_CFL_build_adj_matrices (graphs[g], &adj_ref, msg));
        GrB_Type ref_type = NULL;
        GrB_Matrix *ref = NULL;
        OK(LAGraph_Calloc ((void **)&ref, wcnf->nonterms_count,
                          sizeof (GrB_Matrix), msg));
        GrB_Info ref_info = LAGraph_CFL_AllPaths (ref, &ref_type, adj_ref,
                                                 wcnf->terms_count,
                                                 wcnf->nonterms_count,
                                                 wcnf->rules,
                                                 wcnf->rules_count, 0, msg);
        TEST_CHECK(ref_info == GrB_SUCCESS);
        TEST_MSG("graph %" PRIu64 ": AllPaths: %s", g, msg);

        // Optimized: EWCNF-based AllPaths_adv (mask 0). The aSb EWCNF
        // grammar is nonterminals-first, so the terminal slots start at
        // nonterms_count.
        GrB_Matrix *adj = NULL;
        OK(LG_CFL_build_adj_matrices_joint (graphs[g], ewcnf->nonterms_count,
                                           (int32_t)symbols_amount, &adj, msg));
        GrB_Type adv_type = NULL;
        GrB_Matrix *adv = NULL;
        GrB_Info adv_info = run_allpaths_adv(ewcnf, adj, 0, &adv, &adv_type);
        TEST_CHECK(adv_info == GrB_SUCCESS);
        TEST_MSG("graph %" PRIu64 ": AllPaths_adv: %s", g, msg);

        if (ref_info == GrB_SUCCESS && adv_info == GrB_SUCCESS)
        {
            for (int64_t nt = 0; nt < wcnf->nonterms_count; nt++)
            {
                char name[32];
                snprintf (name, sizeof (name), "graph %" PRIu64 " nt %" PRId64, g, nt);
                check_allpaths_equal(name, ref[nt], adv[nt]);
            }
        }

        OK(LAGraph_CFL_AllPaths_free_outputs (ref, wcnf->nonterms_count,
                                             &ref_type));
        ref = NULL;
        ref_type = NULL;
        OK(LAGraph_CFL_AllPaths_advanced_free_outputs (adv, symbols_amount,
                                                 &adv_type));
        adv = NULL;
        adv_type = NULL;
        LG_CFL_free_adj_matrices (adj, (int32_t)symbols_amount);
        LG_CFL_free_adj_matrices (adj_ref, graphs[g]->n_labels);
    }
    teardown();
#endif
}

//------------------------------------------------------------------------------
// Mask invariance: the optimizations bitmask (bits 0-3) consists of
// implementation hints; the result must be identical for every mask. Run the
// query with all 16 masks and compare each result against the mask-0 result.
//------------------------------------------------------------------------------
void test_CFL_AllPaths_advanced_mask_invariance(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_aSb_ewcnf;
    const GrB_Index symbols_amount = grammar->symbols_amount;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_tree;

    // Nonterminals-first layout: the terminal slots start at nonterms_count.
    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, grammar->nonterms_count,
                                       (int32_t)symbols_amount,
                                       &adj_matrices, msg));

    // Mask 0: the reference result, kept alive for the comparisons.
    GrB_Type ref_type = NULL;
    GrB_Matrix *ref = NULL;
    GrB_Info info = run_allpaths_adv(grammar, adj_matrices, 0, &ref, &ref_type);
    TEST_CHECK(info == GrB_SUCCESS);
    TEST_MSG("mask_invariance: mask 0 failed: %s", msg);

    if (info == GrB_SUCCESS)
    {
        for (uint8_t mask = 1; mask < 16; mask++)
        {
            GrB_Type adv_type = NULL;
            GrB_Matrix *adv = NULL;
            info = run_allpaths_adv(grammar, adj_matrices, mask, &adv,
                                    &adv_type);
            TEST_CHECK(info == GrB_SUCCESS);
            TEST_MSG("mask_invariance: mask %d failed: %s", (int)mask, msg);
            if (info == GrB_SUCCESS)
            {
                for (GrB_Index s = 0; s < symbols_amount; s++)
                {
                    char name[48];
                    snprintf (name, sizeof (name), "mask %d symbol %" PRIu64,
                             (int)mask, (uint64_t)s);
                    if (ref[s] == NULL || adv[s] == NULL)
                    {
                        // Non-nonterminal slots must be NULL for every mask.
                        TEST_CHECK(ref[s] == NULL && adv[s] == NULL);
                        TEST_MSG("%s: NULL-slot mismatch", name);
                        continue;
                    }
                    check_allpaths_equal(name, ref[s], adv[s]);
                }
            }
            OK(LAGraph_CFL_AllPaths_advanced_free_outputs (adv, symbols_amount,
                                                     &adv_type));
            adv = NULL;
            adv_type = NULL;
        }
    }

    OK(LAGraph_CFL_AllPaths_advanced_free_outputs (ref, symbols_amount, &ref_type));
    ref = NULL;
    ref_type = NULL;
    LG_CFL_free_adj_matrices (adj_matrices, (int32_t)symbols_amount);
    teardown();
#endif
}

//------------------------------------------------------------------------------
// Multi-witness: the abcd grammar (EWCNF, nonterminals first: S=0..D=4,
// a=5..d=8) on the multi-witness fixture, where eight components make the two
// binary rules contribute different numbers of split vertices to the same S
// pair. This drives every branch of the AllPathsElem combination helpers
// (merge / insert / equal / different). The expected S value is shared with
// the WCNF-based multi-witness test (LG_CFL_MULTI_WITNESS_S_EXPECTED), which
// also anchors the adv result against the independent WCNF implementation.
//------------------------------------------------------------------------------
void test_CFL_AllPaths_advanced_multi_witness(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_abcd_ewcnf;
    const GrB_Index symbols_amount = grammar->symbols_amount;

    // Nonterminals-first layout: the terminal slots start at nonterms_count.
    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (&LG_CFL_data_graph_multi_witness,
                                       grammar->nonterms_count,
                                       (int32_t)symbols_amount, &adj_matrices,
                                       msg));

    GrB_Type all_paths_t = NULL;
    GrB_Matrix *outputs = NULL;
    GrB_Info info = run_allpaths_adv(grammar, adj_matrices, 0, &outputs,
                                     &all_paths_t);
    TEST_CHECK(info == GrB_SUCCESS);
    TEST_MSG("multi_witness: AllPaths_adv failed: %s", msg);
    if (info == GrB_SUCCESS)
    {
        TEST_CHECK(LG_CFL_check_allpaths_expected (outputs[0],
                                                  LG_CFL_MULTI_WITNESS_S_EXPECTED,
                                                  msg));
        TEST_MSG("multi_witness: %s", msg);
    }

    OK(LAGraph_CFL_AllPaths_advanced_free_outputs (outputs, symbols_amount,
                                             &all_paths_t));
    outputs = NULL;
    all_paths_t = NULL;
    LG_CFL_free_adj_matrices (adj_matrices, (int32_t)symbols_amount);
    teardown();
#endif
}

//------------------------------------------------------------------------------
// Epsilon rules: the aS grammar (S -> SS | a | eps; EWCNF: S=0, a=1) on the
// one-cycle graph. The eps rule seeds the diagonal with INDEX_MAX, and the
// binary rule S -> SS then adds every split vertex k with an S-path i -> k
// and k -> j (eps counts as a path, so the diagonal splits in too). The
// result is anchored two ways: against the hand-computed values (identical to
// the WCNF-based Post_cycle expectation) and differentially against the
// independent WCNF-based LAGraph_CFL_AllPaths (mode 0).
//------------------------------------------------------------------------------
void test_CFL_AllPaths_advanced_eps(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *wcnf = &LG_CFL_data_grammar_aS;
    const LG_CFL_grammar_ewcnf *ewcnf = &LG_CFL_data_grammar_aS_ewcnf;
    const GrB_Index symbols_amount = ewcnf->symbols_amount;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_one_cycle;

    // Reference: WCNF-based AllPaths (mode 0).
    GrB_Matrix *adj_ref = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_ref, msg));
    GrB_Type ref_type = NULL;
    GrB_Matrix *ref = NULL;
    OK(LAGraph_Calloc ((void **)&ref, wcnf->nonterms_count,
                      sizeof (GrB_Matrix), msg));
    GrB_Info ref_info = LAGraph_CFL_AllPaths (ref, &ref_type, adj_ref,
                                             wcnf->terms_count,
                                             wcnf->nonterms_count, wcnf->rules,
                                             wcnf->rules_count, 0, msg);
    TEST_CHECK(ref_info == GrB_SUCCESS);
    TEST_MSG("eps: AllPaths: %s", msg);

    // Optimized: EWCNF-based AllPaths_adv (mask 0). Nonterminals-first
    // layout: the terminal slot starts at nonterms_count.
    GrB_Matrix *adj = NULL;
    OK(LG_CFL_build_adj_matrices_joint (graph, ewcnf->nonterms_count,
                                       (int32_t)symbols_amount, &adj, msg));
    GrB_Type adv_type = NULL;
    GrB_Matrix *adv = NULL;
    GrB_Info adv_info = run_allpaths_adv(ewcnf, adj, 0, &adv, &adv_type);
    TEST_CHECK(adv_info == GrB_SUCCESS);
    TEST_MSG("eps: AllPaths_adv: %s", msg);

    if (ref_info == GrB_SUCCESS && adv_info == GrB_SUCCESS)
    {
        check_allpaths_equal("eps S", ref[0], adv[0]);
        TEST_CHECK(LG_CFL_check_allpaths_expected (
            adv[0],
            "(0, 0):[0,1,2,INDEX_MAX] (0, 1):[0,1,2,INDEX_MAX] (0, 2):[0,1,2] "
            "(1, 0):[0,1,2] (1, 1):[0,1,2,INDEX_MAX] (1, 2):[0,1,2,INDEX_MAX] "
            "(2, 0):[0,1,2,INDEX_MAX] (2, 1):[0,1,2] (2, 2):[0,1,2,INDEX_MAX]",
            msg));
        TEST_MSG("eps: %s", msg);
    }

    OK(LAGraph_CFL_AllPaths_free_outputs (ref, wcnf->nonterms_count, &ref_type));
    ref = NULL;
    ref_type = NULL;
    OK(LAGraph_CFL_AllPaths_advanced_free_outputs (adv, symbols_amount, &adv_type));
    adv = NULL;
    adv_type = NULL;
    LG_CFL_free_adj_matrices (adj, (int32_t)symbols_amount);
    LG_CFL_free_adj_matrices (adj_ref, graph->n_labels);
    teardown();
#endif
}

//------------------------------------------------------------------------------
// Indexed rules: the indexed grammar (S -> A_i b_i, A_i -> a_i, i = 0, 1;
// symbols S=0, A_1=1, A_2=2, a_3=3, a_4=4, b_5=5, b_6=6) on the indexed
// fixture. The two indexed rules explode into four ordinary rules covering
// all three index flags (NONTERM, PROD_A, PROD_B). Expected:
//   S(0,2) = {1,3}, A_1(0,1) = {INDEX_MAX}, A_2(0,3) = {INDEX_MAX},
//   all other symbols empty.
//------------------------------------------------------------------------------
void test_CFL_AllPaths_advanced_indexed(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_indexed_ewcnf;
    const GrB_Index symbols_amount = grammar->symbols_amount;

    // Joint layout: nonterminals S=0, A_1=1, A_2=2 first, then the terminal
    // slots a_3=3, a_4=4, b_5=5, b_6=6 (graph labels 0..3).
    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (&LG_CFL_data_graph_indexed, 3,
                                       (int32_t)symbols_amount, &adj_matrices,
                                       msg));

    GrB_Type all_paths_t = NULL;
    GrB_Matrix *outputs = NULL;
    GrB_Info info = run_allpaths_adv(grammar, adj_matrices, 0, &outputs,
                                     &all_paths_t);
    TEST_CHECK(info == GrB_SUCCESS);
    TEST_MSG("indexed: AllPaths_adv failed: %s", msg);
    if (info == GrB_SUCCESS)
    {
        TEST_CHECK(LG_CFL_check_allpaths_expected (outputs[0], "(0, 2):[1,3]",
                                                  msg));
        TEST_MSG("indexed: S: %s", msg);
        TEST_CHECK(LG_CFL_check_allpaths_expected (outputs[1],
                                                  "(0, 1):[INDEX_MAX]", msg));
        TEST_MSG("indexed: A_1: %s", msg);
        TEST_CHECK(LG_CFL_check_allpaths_expected (outputs[2],
                                                  "(0, 3):[INDEX_MAX]", msg));
        TEST_MSG("indexed: A_2: %s", msg);
        for (GrB_Index s = 3; s < symbols_amount; s++)
        {
            TEST_CHECK(outputs[s] == NULL);
            TEST_MSG("indexed: terminal slot %" PRIu64 " should be NULL",
                     (uint64_t)s);
        }
    }

    OK(LAGraph_CFL_AllPaths_advanced_free_outputs (outputs, symbols_amount,
                                             &all_paths_t));
    outputs = NULL;
    all_paths_t = NULL;
    LG_CFL_free_adj_matrices (adj_matrices, (int32_t)symbols_amount);
    teardown();
#endif
}

//====================
// Regression
//====================

//------------------------------------------------------------------------------
// Regression: a nonterminal with two terminal rules (EWCNF).
//
// Symbols: 0 = a, 1 = b (terminals), 2 = A (nonterminal).
// Rules:   A -> a, A -> b.
// Graph:   0 -a-> 1, 1 -b-> 0.
//
// Expected: A(0,1) = {INDEX_MAX}, A(1,0) = {INDEX_MAX} (single-edge paths
// carry no middle vertex). Before the terminal-rule seeding fix, the second
// GxB_eWiseUnion (acc = GrB_NULL) invoked the position-dependent set op at
// positions where only the first rule had an entry and overwrote it with the
// bottom value, so A(0,1) was lost.
//------------------------------------------------------------------------------

void test_CFL_AllPaths_advanced_two_terminal_rules(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar =
        &LG_CFL_data_grammar_allpaths_adv_two_term_rules_ewcnf;
    const GrB_Index symbols_amount = grammar->symbols_amount;

    // Joint layout: terminals a=0, b=1 at their own symbol indices, the
    // nonterminal slot A=2 stays empty.
    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (&LG_CFL_data_graph_two_term_rules, 0,
                                       (int32_t)symbols_amount, &adj_matrices,
                                       msg));

    GrB_Type all_paths_t = NULL;
    GrB_Matrix *outputs = NULL;
    OK(LAGraph_Calloc ((void **)&outputs, symbols_amount, sizeof (GrB_Matrix),
                      msg));

    GrB_Info info = LAGraph_CFL_AllPaths_advanced (outputs, &all_paths_t, adj_matrices,
                                             symbols_amount, grammar->rules,
                                             grammar->rules_count, 0, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS) {
        // Terminal slots are NULL (no rule has a terminal on the
        // left-hand side); the nonterminal slot A is filled.
        TEST_CHECK(outputs[0] == NULL && outputs[1] == NULL);
        TEST_CHECK(outputs[2] != NULL);
        if (outputs[2] != NULL) {
            GrB_Index nnz = 0;
            OK(GrB_Matrix_nvals (&nnz, outputs[2]));
            TEST_CHECK(nnz == 2);
            if (nnz == 2) {
                GrB_Index row[2], col[2];
                AllPathsElem vals[2];
                OK(GrB_Matrix_extractTuples_UDT (row, col, vals, &nnz, outputs[2]));
                for (GrB_Index e = 0; e < nnz; e++) {
                    TEST_CHECK(vals[e].n == 1 &&
                               vals[e].data.single_elem == GrB_INDEX_MAX);
                    if (!(vals[e].n == 1 &&
                          vals[e].data.single_elem == GrB_INDEX_MAX)) {
                        TEST_MSG("two_terminal_rules: A(%" PRIu64 ",%" PRIu64
                                 ") n=%" PRIu64 " (entry destroyed by second "
                                 "terminal-rule seeding?)",
                                 (uint64_t) row[e], (uint64_t) col[e],
                                 (uint64_t) vals[e].n);
                    }
                }
            }
        }
    }
    else {
        TEST_MSG("two_terminal_rules: AllPaths_adv failed: %s", msg);
    }

    // Frees the element arrays, the matrices, the handle array, and the type.
    OK(LAGraph_CFL_AllPaths_advanced_free_outputs (outputs, symbols_amount, &all_paths_t));
    outputs = NULL;
    all_paths_t = NULL;
    LG_CFL_free_adj_matrices (adj_matrices, (int32_t)symbols_amount);
    teardown();
#endif
}

//------------------------------------------------------------------------------
// Regression: indexed binary rules whose terminal operand has no edges.
//
// Grammar (EWCNF, jointly numbered): A -> A a_i, B -> b_i A (i = 0, 1),
// A -> c. Symbols: A=0, B=1, a_2=2, a_3=3, b_4=4, b_5=5, c=6. The graph has
// edges only for index instance 0 (a_2: 1->2, b_4: 2->0, c: 0->1); instance
// 1 (a_3, b_5) is empty.
//
// The bin-rule loop skips a multiplication when either operand's
// reachability is empty (t_empty_flags). That flag must start true for
// terminals as well as nonterminals: before the fix, terminals kept the
// calloc'd false value, so the empty-instance rules (A -> A a_3, B -> b_5 A)
// were multiplied out with an empty operand -- a no-op for the result but a
// 2-3x slowdown on CFG_bench's aa-grammar graphs, where hundreds of indexed
// terminal instances are empty. This test pins the skip and the result.
//
// Expected: A = {(0,1):[INDEX_MAX], (0,2):[1]}, B = {(2,1):[0], (2,2):[0]},
// terminal slots NULL.
//------------------------------------------------------------------------------
void test_CFL_AllPaths_advanced_empty_indexed_terminal(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar =
        &LG_CFL_data_grammar_allpaths_adv_empty_indexed_ewcnf;
    const GrB_Index symbols_amount = grammar->symbols_amount;

    // Joint layout: nonterminals A=0, B=1 first, then the terminal slots
    // a_2=2, a_3=3, b_4=4, b_5=5, c=6 (graph labels 0..4).
    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (&LG_CFL_data_graph_allpaths_adv_empty_indexed,
                                       grammar->nonterms_count,
                                       (int32_t)symbols_amount, &adj_matrices, msg));

    GrB_Type all_paths_t = NULL;
    GrB_Matrix *outputs = NULL;
    GrB_Info info = run_allpaths_adv (grammar, adj_matrices, 0, &outputs,
                                      &all_paths_t);
    TEST_CHECK (info == GrB_SUCCESS);
    TEST_MSG ("empty_indexed_terminal: AllPaths_adv failed: %s", msg);
    if (info == GrB_SUCCESS)
    {
        TEST_CHECK (LG_CFL_check_allpaths_expected (outputs[0],
            "(0, 1):[INDEX_MAX] (0, 2):[1]", msg));
        TEST_MSG ("empty_indexed_terminal: A: %s", msg);
        TEST_CHECK (LG_CFL_check_allpaths_expected (outputs[1],
            "(2, 1):[0] (2, 2):[0]", msg));
        TEST_MSG ("empty_indexed_terminal: B: %s", msg);
        for (GrB_Index s = 2; s < symbols_amount; s++)
        {
            TEST_CHECK (outputs[s] == NULL);
            TEST_MSG ("empty_indexed_terminal: terminal slot %" PRIu64
                      " should be NULL", (uint64_t)s);
        }
    }

    OK (LAGraph_CFL_AllPaths_advanced_free_outputs (outputs, symbols_amount,
                                                    &all_paths_t));
    outputs = NULL;
    all_paths_t = NULL;
    LG_CFL_free_adj_matrices (adj_matrices, (int32_t)symbols_amount);
    teardown();
#endif
}

//------------------------------------------------------------------------------
// Invalid inputs: an out-of-range rule symbol, a zero symbol count, and a
// NULL outputs array are all rejected. On every error return the UDT type
// handle is NULL: the function frees the type it created (and nulls the
// handle) or never creates one; see the ownership contract in LAGraphX.h.
//------------------------------------------------------------------------------
void test_CFL_AllPaths_advanced_invalid_inputs(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_ewcnf *grammar = &LG_CFL_data_grammar_aSb_ewcnf;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices_joint (&LG_CFL_data_graph_ab_line,
                                       grammar->nonterms_count,
                                       (int32_t)grammar->symbols_amount, &adj_matrices,
                                       msg));

    // Mutable copy of the rules: the test corrupts rules[0] in place.
    LAGraph_rule_EWCNF *rules = NULL;
    LAGraph_Malloc ((void **)&rules, grammar->rules_count, sizeof (LAGraph_rule_EWCNF), msg);
    TEST_ASSERT(rules != NULL);
    memcpy (rules, grammar->rules, grammar->rules_count * sizeof (LAGraph_rule_EWCNF));

    // 1. Out-of-range production symbol. Fails after the type is created, so
    //    this exercises the error-path release of the type.
    rules[0].prod_A = grammar->symbols_amount;
    GrB_Type all_paths_t = NULL;
    GrB_Matrix *outputs = NULL;
    OK(LAGraph_Calloc ((void **)&outputs, grammar->symbols_amount,
                      sizeof (GrB_Matrix), msg));
    GrB_Info info = LAGraph_CFL_AllPaths_advanced (outputs, &all_paths_t, adj_matrices,
                                    grammar->symbols_amount, rules,
                                    grammar->rules_count, 0, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("invalid rule: info = %d (%s)", info, msg);
    TEST_CHECK(all_paths_t == NULL);
    // free_outputs releases the handle array itself, so each case below
    // allocates a fresh one.
    LAGraph_CFL_AllPaths_advanced_free_outputs (outputs, grammar->symbols_amount,
                                                &all_paths_t);
    rules[0].prod_A = 1; // restore (S -> AB)

    // 2. Zero symbol count. Fails before the type is created.
    all_paths_t = NULL;
    outputs = NULL;
    OK(LAGraph_Calloc ((void **)&outputs, grammar->symbols_amount,
                      sizeof (GrB_Matrix), msg));
    info = LAGraph_CFL_AllPaths_advanced (outputs, &all_paths_t, adj_matrices,
                                          0, rules, grammar->rules_count, 0, msg);
    TEST_CHECK(info == GrB_INVALID_VALUE);
    TEST_MSG("zero symbols: info = %d (%s)", info, msg);
    TEST_CHECK(all_paths_t == NULL);
    LAGraph_CFL_AllPaths_advanced_free_outputs (outputs, grammar->symbols_amount,
                                                &all_paths_t);

    // 3. NULL outputs array. Fails before the type is created.
    all_paths_t = NULL;
    info = LAGraph_CFL_AllPaths_advanced (NULL, &all_paths_t, adj_matrices,
                                          grammar->symbols_amount, rules,
                                          grammar->rules_count, 0, msg);
    TEST_CHECK(info == GrB_NULL_POINTER);
    TEST_MSG("null outputs: info = %d (%s)", info, msg);
    TEST_CHECK(all_paths_t == NULL);

    LAGraph_Free ((void **)&rules, NULL);
    LG_CFL_free_adj_matrices (adj_matrices, (int32_t)grammar->symbols_amount);
    teardown();
#endif
}

//------------------------------------------------------------------------------
// free_outputs must tolerate NULL slots in the outputs array (a partially
// populated array): they are skipped, the handle array is released, and a
// NULL element type is a no-op.
//------------------------------------------------------------------------------
void test_CFL_AllPaths_advanced_free_null_slot(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    GrB_Matrix *outputs = NULL;
    OK(LAGraph_Calloc ((void **)&outputs, 2, sizeof (GrB_Matrix), msg));
    GrB_Type all_paths_t = NULL;

    GrB_Info info = LAGraph_CFL_AllPaths_advanced_free_outputs (outputs, 2,
                                                          &all_paths_t);
    TEST_CHECK(info == GrB_SUCCESS);
    TEST_MSG("free_outputs with NULL slots failed: %s", msg);

    outputs = NULL;
    all_paths_t = NULL;
    teardown();
#endif
}

TEST_LIST = {
    {"CFL_AllPaths_advanced_hand_computed", test_CFL_AllPaths_advanced_hand_computed},
    {"CFL_AllPaths_advanced_differential", test_CFL_AllPaths_advanced_differential},
    {"CFL_AllPaths_advanced_mask_invariance", test_CFL_AllPaths_advanced_mask_invariance},
    {"CFL_AllPaths_advanced_multi_witness", test_CFL_AllPaths_advanced_multi_witness},
    {"CFL_AllPaths_advanced_eps", test_CFL_AllPaths_advanced_eps},
    {"CFL_AllPaths_advanced_indexed", test_CFL_AllPaths_advanced_indexed},
    {"CFL_AllPaths_advanced_two_terminal_rules",
     test_CFL_AllPaths_advanced_two_terminal_rules},
    {"CFL_AllPaths_advanced_empty_indexed_terminal",
     test_CFL_AllPaths_advanced_empty_indexed_terminal},
    {"CFL_AllPaths_advanced_invalid_inputs",
     test_CFL_AllPaths_advanced_invalid_inputs},
    {"CFL_AllPaths_advanced_free_null_slot", test_CFL_AllPaths_advanced_free_null_slot},
    {NULL, NULL}};
