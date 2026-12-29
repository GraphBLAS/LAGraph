//------------------------------------------------------------------------------
// LAGraph/experimental/test/test_CFL_single_path_convergence.c: differential
// test for the LAGraph_CFL_reachability_core convergence metric used by
// LAGraph_CFL_single_path.
//
// The core loop stops when no result matrix gains a new ENTRY (nnz-based
// change detection). For the min-height PathIndex semiring this is sound only
// if an entry can never be created at a non-minimal height and later improved
// in a sweep that the loop fails to run. This test checks exactly that
// property against a brute-force oracle that computes the true minimum
// derivation height for every (nonterminal, i, j) with exact min semantics
// (no early stopping).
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
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_N 6
#define MAX_TERMS 3
#define MAX_NONTERMS 5
#define MAX_RULES 15
#define INF_HEIGHT 0x7fffffff

char msg[LAGRAPH_MSG_LEN];

void setup(void) { LAGraph_Init(msg); }
void teardown(void) { LAGraph_Finalize(msg); }

//------------------------------------------------------------------------------
// Brute-force oracle: minimum derivation height for every (nonterm, i, j).
//
// h[a][i][j] = min height of a derivation tree of nonterminal a spanning the
// path i -> ... -> j, or INF_HEIGHT if no such derivation exists.
//
// Computed as a monotone dataflow to fixpoint: seed with eps/terminal rules
// (height 1), then repeatedly relax binary rules
//     h[a][i][j] = min(h[a][i][j], min_k max(h[b][i][k], h[c][k][j]) + 1)
// until stable. Heights only decrease and are bounded below by 1, so the
// fixpoint is the exact minimum (a minimum derivation's subderivations are
// themselves minimum, so the relaxation is complete).
//------------------------------------------------------------------------------

static GrB_Index oracle_h[MAX_NONTERMS][MAX_N][MAX_N];

static void oracle_compute(
    int n, int nonterms, const LAGraph_rule_WCNF *rules, int rules_count,
    const bool adj[MAX_TERMS][MAX_N][MAX_N])
{
    for (int a = 0; a < nonterms; a++) {
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                oracle_h[a][i][j] = INF_HEIGHT;
            }
        }
    }

    for (int r = 0; r < rules_count; r++) {
        LAGraph_rule_WCNF rule = rules[r];
        if (rule.prod_A == -1 && rule.prod_B == -1) {
            // eps rule: height 1 on the diagonal
            for (int i = 0; i < n; i++) {
                oracle_h[rule.nonterm][i][i] = 1;
            }
        }
        else if (rule.prod_B == -1) {
            // terminal rule: height 1 where the edge exists
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    if (adj[rule.prod_A][i][j]) {
                        oracle_h[rule.nonterm][i][j] = 1;
                    }
                }
            }
        }
    }

    bool changed = true;
    int iter = 0;
    while (changed) {
        TEST_CHECK(iter++ < 10000); // convergence is guaranteed; safety net
        changed = false;
        for (int r = 0; r < rules_count; r++) {
            LAGraph_rule_WCNF rule = rules[r];
            if (rule.prod_A == -1 || rule.prod_B == -1) {
                continue;
            }
            for (int i = 0; i < n; i++) {
                for (int k = 0; k < n; k++) {
                    for (int j = 0; j < n; j++) {
                        GrB_Index ha = oracle_h[rule.prod_A][i][k];
                        GrB_Index hb = oracle_h[rule.prod_B][k][j];
                        if (ha == INF_HEIGHT || hb == INF_HEIGHT) {
                            continue;
                        }
                        GrB_Index cand = (ha > hb ? ha : hb) + 1;
                        if (cand < oracle_h[rule.nonterm][i][j]) {
                            oracle_h[rule.nonterm][i][j] = cand;
                            changed = true;
                        }
                    }
                }
            }
        }
    }
}

//------------------------------------------------------------------------------
// CYK: can nonterminal `a` derive the terminal word w[0..len-1]?
//------------------------------------------------------------------------------

static bool cyk_derives(
    int a, const int *w, int len, int nonterms, const LAGraph_rule_WCNF *rules,
    int rules_count)
{
    // dp[span][i][a]: a derives w[i .. i+span)
    static bool dp[MAX_N + 1][MAX_N][MAX_NONTERMS];
    memset (dp, 0, sizeof (dp));

    // Base: eps rules hold at every position; terminal rules where the
    // letter matches.
    for (int r = 0; r < rules_count; r++) {
        LAGraph_rule_WCNF rule = rules[r];
        if (rule.prod_A == -1 && rule.prod_B == -1) {
            for (int i = 0; i <= len; i++) {
                dp[0][i][rule.nonterm] = true;
            }
        }
        else if (rule.prod_B == -1) {
            for (int i = 0; i < len; i++) {
                if (rule.prod_A == w[i]) {
                    dp[1][i][rule.nonterm] = true;
                }
            }
        }
    }

    // Binary rules, in increasing span order. With eps rules the split point
    // k may be 0 or span, and a rule A -> BC with B => eps makes dp[span][i]
    // depend on itself, so each cell is relaxed to fixpoint.
    for (int span = 0; span <= len; span++) {
        for (int i = 0; i + span <= len; i++) {
            bool changed = true;
            while (changed) {
                changed = false;
                for (int r = 0; r < rules_count; r++) {
                    LAGraph_rule_WCNF rule = rules[r];
                    if (rule.prod_A == -1 || rule.prod_B == -1) {
                        continue;
                    }
                    if (dp[span][i][rule.nonterm]) {
                        continue;
                    }
                    for (int k = 0; k <= span; k++) {
                        if (dp[k][i][rule.prod_A] && dp[span - k][i + k][rule.prod_B]) {
                            dp[span][i][rule.nonterm] = true;
                            changed = true;
                            break;
                        }
                    }
                }
            }
        }
    }
    return dp[len][0][a];
}

//------------------------------------------------------------------------------
// Deterministic RNG (splitmix64) for reproducible random instances.
//------------------------------------------------------------------------------

static uint64_t rng_state = 0;

static uint64_t rng_next(void)
{
    rng_state += 0x9e3779b97f4a7c15ULL;
    uint64_t z = rng_state;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static int rng_below(int max)
{
    return (int) (rng_next() % (uint64_t) max);
}

//------------------------------------------------------------------------------
// One random-instance trial: build graph + WCNF grammar, run
// LAGraph_CFL_single_path, compare every entry against the oracle, then
// verify LAGraph_CFL_extract_single_path end-to-end for the start
// nonterminal (edge existence, contiguity, and grammar membership of the
// extracted word).
//------------------------------------------------------------------------------

static void run_random_trial(int trial)
{
    int n = 1 + rng_below(MAX_N);
    int terms = 1 + rng_below(MAX_TERMS);
    int nonterms = 1 + rng_below(MAX_NONTERMS);
    int rules_count = 0;
    static LAGraph_rule_WCNF rules[MAX_RULES];
    static bool adj[MAX_TERMS][MAX_N][MAX_N];

    // Random WCNF grammar: 1-3 rules per nonterminal
    for (int a = 0; a < nonterms; a++) {
        int per_nonterm = 1 + rng_below(3);
        for (int r = 0; r < per_nonterm && rules_count < MAX_RULES; r++) {
            LAGraph_rule_WCNF rule = {a, -1, -1, 0};
            int kind = rng_below(100);
            if (kind < 25) {
                // eps
            }
            else if (kind < 65) {
                rule.prod_A = rng_below(terms); // terminal
            }
            else {
                rule.prod_A = rng_below(nonterms);
                rule.prod_B = rng_below(nonterms); // binary
            }
            rules[rules_count++] = rule;
        }
    }

    // Random graph: each (terminal, i, j) edge present with p = 0.25
    memset (adj, 0, sizeof (adj));
    for (int t = 0; t < terms; t++) {
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                adj[t][i][j] = (rng_below(100) < 25);
            }
        }
    }

    // Build adjacency matrices
    GrB_Matrix *adj_matrices = NULL;
    OK(LAGraph_Malloc ((void **) &adj_matrices, terms, sizeof (GrB_Matrix), msg));
    for (int t = 0; t < terms; t++) {
        OK(GrB_Matrix_new (&adj_matrices[t], GrB_BOOL, n, n));
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                if (adj[t][i][j]) {
                    OK(GrB_Matrix_setElement_BOOL (adj_matrices[t], true, i, j));
                }
            }
        }
    }

    // Oracle
    oracle_compute(n, nonterms, rules, rules_count, adj);

    // Algorithm
    GrB_Type path_index_t = NULL;
    GrB_Matrix *outputs = NULL;
    OK(LAGraph_Calloc ((void **) &outputs, nonterms, sizeof (GrB_Matrix), msg));
    GrB_Info info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                            terms, nonterms, rules, rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info != GrB_SUCCESS) {
        TEST_MSG("trial %d: single_path failed: %s", trial, msg);
        goto cleanup;
    }

    // Compare every (nonterm, i, j) against the oracle
    for (int a = 0; a < nonterms; a++) {
        GrB_Index nnz = 0;
        OK(GrB_Matrix_nvals (&nnz, outputs[a]));
        GrB_Index *row = NULL, *col = NULL;
        PathIndex *vals = NULL;
        if (nnz > 0) {
            OK(LAGraph_Malloc ((void **) &row, nnz, sizeof (GrB_Index), msg));
            OK(LAGraph_Malloc ((void **) &col, nnz, sizeof (GrB_Index), msg));
            OK(LAGraph_Malloc ((void **) &vals, nnz, sizeof (PathIndex), msg));
            OK(GrB_Matrix_extractTuples_UDT (row, col, vals, &nnz, outputs[a]));
        }
        for (GrB_Index e = 0; e < nnz; e++) {
            int i = (int) row[e], j = (int) col[e];
            TEST_CHECK(oracle_h[a][i][j] != INF_HEIGHT);
            if (oracle_h[a][i][j] == INF_HEIGHT) {
                TEST_MSG("trial %d: FALSE POSITIVE: nonterm %d (%d,%d) present "
                         "but oracle has no derivation", trial, a, i, j);
                continue;
            }
            TEST_CHECK(vals[e].height == oracle_h[a][i][j]);
            if (vals[e].height != oracle_h[a][i][j]) {
                TEST_MSG("trial %d: HEIGHT MISMATCH: nonterm %d (%d,%d): "
                         "algorithm %d, oracle %d (n=%d terms=%d nonterms=%d "
                         "rules=%d)", trial, a, i, j, (int) vals[e].height,
                         (int)oracle_h[a][i][j], n, terms, nonterms, rules_count);
            }
        }
        // False negatives: oracle entry with no algorithm entry
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                if (oracle_h[a][i][j] == INF_HEIGHT) {
                    continue;
                }
                bool present = false;
                for (GrB_Index e = 0; e < nnz; e++) {
                    if ((int) row[e] == i && (int) col[e] == j) {
                        present = true;
                        break;
                    }
                }
                TEST_CHECK(present);
                if (!present) {
                    TEST_MSG("trial %d: FALSE NEGATIVE: nonterm %d (%d,%d) "
                             "missing (oracle height %d)", trial, a, i, j,
                             (int)oracle_h[a][i][j]);
                }
            }
        }
        LAGraph_Free ((void **) &row, NULL);
        LAGraph_Free ((void **) &col, NULL);
        LAGraph_Free ((void **) &vals, NULL);
    }

    // End-to-end: extract paths for the start nonterminal (0) and verify
    // each one: edge existence, contiguity, and grammar membership.
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (oracle_h[0][i][j] == INF_HEIGHT) {
                continue;
            }
            GrB_Index start = i, end = j;
            PathArray paths = {NULL, 0, 0};
            info = LAGraph_CFL_extract_single_path (&paths, start, end, 0,
                                                   adj_matrices, outputs, terms,
                                                   nonterms, rules, rules_count,
                                                   msg);
            TEST_CHECK(info == GrB_SUCCESS || info == GrB_NO_VALUE);
            if (info == GrB_SUCCESS) {
                TEST_CHECK(paths.count == 1);
                if (paths.count == 1) {
                    Path p = paths.paths[0];
                    // Consistency: a non-empty path must have an edges array.
                    // (Empty paths from eps-only derivations may carry a
                    // zero-length edges array; see the extract contract note.)
                    TEST_CHECK(p.len == 0 || p.edges != NULL);
                    bool contiguous = (p.len == 0) || (p.edges[0].start == i);
                    int word[MAX_N];
                    for (GrB_Index e = 0; e < p.len; e++) {
                        Edge ed = p.edges[e];
                        TEST_CHECK(ed.label < terms);
                        TEST_CHECK(ed.start < n && ed.end < n);
                        TEST_CHECK(adj[ed.label][ed.start][ed.end]);
                        if (e + 1 < p.len) {
                            contiguous = contiguous && (ed.end == p.edges[e + 1].start);
                        }
                        word[e] = (int) ed.label;
                    }
                    contiguous = contiguous && (p.len == 0 || p.edges[p.len - 1].end == j);
                    TEST_CHECK(contiguous);
                    TEST_CHECK(cyk_derives(0, word, (int) p.len, nonterms, rules,
                                           rules_count));
                    if (!cyk_derives(0, word, (int) p.len, nonterms, rules,
                                     rules_count)) {
                        TEST_MSG("trial %d: extracted word for (%d,%d) is not "
                                 "derivable from nonterminal 0", trial, i, j);
                    }
                }
                LAGraph_CFL_extract_single_path_free_outputs (&paths);
            }
        }
    }

cleanup:
    for (int a = 0; a < nonterms; a++) {
        GrB_free (&outputs[a]);
    }
    LAGraph_Free ((void **) &outputs, NULL);
    GrB_free (&path_index_t);
    for (int t = 0; t < terms; t++) {
        GrB_free (&adj_matrices[t]);
    }
    LAGraph_Free ((void **) &adj_matrices, NULL);
}

//------------------------------------------------------------------------------
// Test 1: 200 random instances against the oracle.
//------------------------------------------------------------------------------

void test_convergence_random(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    rng_state = 42;
    for (int trial = 0; trial < 200; trial++) {
        run_random_trial(trial);
    }
    teardown();
#endif
}

//------------------------------------------------------------------------------
// Test 2: competing derivations — the stored value must be the MINIMUM
// height among all derivations of the same (i, j).
//
// Path graph 0 -> 1 -> ... -> 10, every edge labeled 'a'.
//
//   D  -> a          (1 edge,  height 1)
//   C1 -> a          (1 edge,  height 1)
//   C2 -> C1 D       (2 edges, height 2)
//   C3 -> C2 D       (3 edges, height 3)
//   C4 -> C3 D       (4 edges, height 4)
//   C5 -> C4 D       (5 edges, height 5)
//   B1 -> a          (1 edge,  height 1)
//   B2 -> B1 B1      (2 edges, height 2)
//   B4 -> B2 B2      (4 edges, height 3)
//   B8 -> B4 B4      (8 edges, height 4)
//   X  -> B8 D       (9 edges, height 5)   <- the minimum
//   X  -> C5 C4      (9 edges, height 6)
//
// Note: balanced-tree heights grow LOGARITHMICALLY (B8 has height 4, not 7),
// so the B8-D derivation beats the C5-C4 derivation. X(0,9) and X(1,10)
// must be stored at height 5 with middle 8 and 9 respectively.
//------------------------------------------------------------------------------

void test_convergence_nasty(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_conv_nasty;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_conv_path;
    const int nonterms = grammar->nonterms_count;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));

    GrB_Type path_index_t = NULL;
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, nonterms, msg));
    GrB_Info info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                            grammar->terms_count, nonterms,
                                            grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS) {
        // X has exactly two entries: (0,9) and (1,10), both at height 5
        GrB_Index nnz = 0;
        OK(GrB_Matrix_nvals (&nnz, outputs[0]));
        TEST_CHECK(nnz == 2);
        if (nnz == 2) {
            GrB_Index row[2], col[2];
            PathIndex vals[2];
            OK(GrB_Matrix_extractTuples_UDT (row, col, vals, &nnz, outputs[0]));
            for (int e = 0; e < 2; e++) {
                TEST_CHECK(vals[e].height == 5);
                if (vals[e].height != 5) {
                    TEST_MSG("nasty: X(%ld,%ld) height %d, expected 5 "
                             "(min over competing derivations not taken?)",
                             (long) row[e], (long) col[e], (int) vals[e].height);
                }
            }
        }
    }
    else {
        TEST_MSG("nasty: single_path failed: %s", msg);
    }

    GrB_free (&path_index_t);
    LG_CFL_free_outputs (outputs, nonterms);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

//------------------------------------------------------------------------------
// Test 3: regression for the terminal-rule seeding bug (CFL_reachability_core).
//
// A nonterminal with SEVERAL terminal rules: seeding the second rule must not
// destroy the entries of the first. Before the fix, the second GxB_eWiseUnion
// (acc = GrB_NULL) invoked the position-dependent set op at positions where
// only T had an entry (edge absent for the second terminal) and overwrote the
// existing entry with the bottom value (height 0).
//
// Grammar: A -> a, A -> b.  Edges: a(0,1), b(1,0).
// Expected: A(0,1) = {middle:0, height:1}, A(1,0) = {middle:1, height:1}.
//------------------------------------------------------------------------------

void test_convergence_two_terminal_rules(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_conv_two_term_rules;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_two_term_rules;
    const int nonterms = grammar->nonterms_count;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));

    GrB_Type path_index_t = NULL;
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, nonterms, msg));
    GrB_Info info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                            grammar->terms_count, nonterms,
                                            grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS) {
        GrB_Index nnz = 0;
        OK(GrB_Matrix_nvals (&nnz, outputs[0]));
        TEST_CHECK(nnz == 2);
        if (nnz == 2) {
            GrB_Index row[2], col[2];
            PathIndex vals[2];
            OK(GrB_Matrix_extractTuples_UDT (row, col, vals, &nnz, outputs[0]));
            for (int e = 0; e < 2; e++) {
                // every entry must be a real height-1 path, never the bottom
                TEST_CHECK(vals[e].height == 1);
                if (vals[e].height != 1) {
                    TEST_MSG("two_terminal_rules: A(%ld,%ld) height %d, "
                             "expected 1 (entry destroyed by second "
                             "terminal-rule seeding?)",
                             (long) row[e], (long) col[e], (int) vals[e].height);
                }
            }
        }
    }
    else {
        TEST_MSG("two_terminal_rules: single_path failed: %s", msg);
    }

    GrB_free (&path_index_t);
    LG_CFL_free_outputs (outputs, nonterms);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

//------------------------------------------------------------------------------
// Test 4: regression variant — three terminal rules sharing a nonterminal,
// with overlapping and disjoint edges, plus a binary rule consuming the
// nonterminal (the destroyed-entry bug also poisons downstream products).
//
// Grammar:
//   A -> a, A -> b, A -> c
//   S -> A A
// Edges: a(0,1), b(1,2), c(0,2).
// Expected:
//   A(0,1) = {0,1}, A(1,2) = {1,1}, A(0,2) = {0,1}
//   S(0,2) = {1,2}  (via A(0,1) A(1,2))
//------------------------------------------------------------------------------

void test_convergence_three_terminal_rules(void)
{
#if LAGRAPH_SUITESPARSE
    setup();
    const LG_CFL_grammar_wcnf *grammar = &LG_CFL_data_grammar_conv_three_term_rules;
    const LG_CFL_graph *graph = &LG_CFL_data_graph_conv_three_term_rules;
    const int nonterms = grammar->nonterms_count;

    GrB_Matrix *adj_matrices = NULL;
    OK(LG_CFL_build_adj_matrices (graph, &adj_matrices, msg));

    GrB_Type path_index_t = NULL;
    GrB_Matrix *outputs = NULL;
    OK(LG_CFL_init_outputs (&outputs, nonterms, msg));
    GrB_Info info = LAGraph_CFL_single_path (outputs, &path_index_t, adj_matrices,
                                            grammar->terms_count, nonterms,
                                            grammar->rules, grammar->rules_count, msg);
    TEST_CHECK(info == GrB_SUCCESS);
    if (info == GrB_SUCCESS) {
        // A: exactly three height-1 entries
        GrB_Index nnz = 0;
        OK(GrB_Matrix_nvals (&nnz, outputs[0]));
        TEST_CHECK(nnz == 3);
        if (nnz == 3) {
            GrB_Index row[3], col[3];
            PathIndex vals[3];
            OK(GrB_Matrix_extractTuples_UDT (row, col, vals, &nnz, outputs[0]));
            for (int e = 0; e < 3; e++) {
                TEST_CHECK(vals[e].height == 1);
                if (vals[e].height != 1) {
                    TEST_MSG("three_terminal_rules: A(%ld,%ld) height %d, "
                             "expected 1", (long) row[e], (long) col[e],
                             (int) vals[e].height);
                }
            }
        }
        // S: exactly one entry, (0,2) at height 2
        nnz = 0;
        OK(GrB_Matrix_nvals (&nnz, outputs[1]));
        TEST_CHECK(nnz == 1);
        if (nnz == 1) {
            GrB_Index row[1], col[1];
            PathIndex vals[1];
            OK(GrB_Matrix_extractTuples_UDT (row, col, vals, &nnz, outputs[1]));
            TEST_CHECK(row[0] == 0 && col[0] == 2 && vals[0].height == 2);
            if (!(row[0] == 0 && col[0] == 2 && vals[0].height == 2)) {
                TEST_MSG("three_terminal_rules: S(%ld,%ld) height %d, "
                         "expected S(0,2) height 2", (long) row[0], (long) col[0],
                         (int) vals[0].height);
            }
        }
    }
    else {
        TEST_MSG("three_terminal_rules: single_path failed: %s", msg);
    }

    GrB_free (&path_index_t);
    LG_CFL_free_outputs (outputs, nonterms);
    LG_CFL_free_adj_matrices (adj_matrices, graph->n_labels);
    teardown();
#endif
}

TEST_LIST = {
    {"CFL_single_path_convergence_random", test_convergence_random},
    {"CFL_single_path_convergence_nasty", test_convergence_nasty},
    {"CFL_single_path_convergence_two_terminal_rules",
     test_convergence_two_terminal_rules},
    {"CFL_single_path_convergence_three_terminal_rules",
     test_convergence_three_terminal_rules},
    {NULL, NULL}};
