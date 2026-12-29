//------------------------------------------------------------------------------
// LAGraph/experimental/test/test_CFL_reachability_multsrc_advanced.c: test cases for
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
 * all vertices selected as sources. Their behaviour should be identical to CFL_reachability.
*/

#include <LAGraphX.h>
#include <LAGraph_test.h>
#include <LG_Xtest.h>
#include <LG_test.h>
#include <acutest.h>
#include <stdio.h>

#define MIN_MASK 0b0000
#define MAX_MASK 0b1111

#define run_algorithm(optimizations)                                                                  \
    LAGraph_CFL_reachability_multsrc_advanced (&output, adj_matrices, src, src_count, 0,              \
        grammar.terms_count + grammar.nonterms_count, grammar.rules, grammar.rules_count, \
        optimizations, msg)

// Variant of run_algorithm with an explicit query nonterminal.
#define run_algorithm_nt(optimizations, nonterminal)                                                  \
    LAGraph_CFL_reachability_multsrc_advanced (&output, adj_matrices, src, src_count, nonterminal,    \
        grammar.terms_count + grammar.nonterms_count, grammar.rules, grammar.rules_count, \
        optimizations, msg)

#define check_error(optimizations, error)                                                               \
    {                                                                                    \
        retval = run_algorithm(optimizations);                                                        \
        TEST_CHECK(retval == error);                                                     \
        TEST_MSG("%d (retval) != %d (error) (%s)", retval, error, msg);                                       \
    }

// The algorithm creates the output matrix on every call; check_result releases it so
// the next call in the mask loop starts from a NULL handle.
#define check_result(result)                                                             \
    {                                                                                    \
        char *expected = output_to_str(0);                                               \
        TEST_CHECK(strcmp(result, expected) == 0);                                       \
        TEST_MSG("Wrong result. Actual: %s", expected);                                  \
        LAGraph_Free ((void **)&expected, NULL);                                           \
        GrB_free (&output);                                                               \
    }

typedef struct {
    GrB_Index nonterms_count;
    GrB_Index terms_count;
    GrB_Index rules_count;
    LAGraph_rule_EWCNF *rules;
} grammar_t;

GrB_Matrix *adj_matrices = NULL;
int n_adj_matrices = 0;
GrB_Matrix output = NULL;
grammar_t grammar = {0, 0, 0, NULL};
char msg[LAGRAPH_MSG_LEN];

void setup() { LAGraph_Init(msg); }

void teardown(void) { LAGraph_Finalize(msg); }

char *output_to_str(GrB_Index nonterm) {
    GrB_Index nnz = 0;
    OK(GrB_Matrix_nvals (&nnz, output));
    GrB_Index *row = NULL ;
    GrB_Index *col = NULL ;
    bool *val = NULL ;
    LAGraph_Malloc ((void **) &row, nnz, sizeof (GrB_Index), msg) ;
    LAGraph_Malloc ((void **) &col, nnz, sizeof (GrB_Index), msg) ;
    LAGraph_Malloc ((void **) &val, nnz, sizeof (GrB_Index), msg) ;

    GrB_set (output, GrB_ROWMAJOR, GrB_STORAGE_ORIENTATION_HINT);
    OK(GrB_Matrix_extractTuples (row, col, val, &nnz, output));

    // 11 - size of " (%ld, %ld)"
    char *result_str = NULL ;
    LAGraph_Malloc ((void **) &result_str, 11*nnz, sizeof (char), msg) ;

    result_str[0] = '\0';
    for (GrB_Index i = 0; i < nnz; i++) {
        sprintf (result_str + strlen (result_str), i == 0 ?
            "(%" PRIu64 ", %" PRIu64 ")" : " (%" PRIu64 ", %" PRIu64 ")",
            row[i], col[i]);
    }

    LAGraph_Free ((void **) &row, NULL);
    LAGraph_Free ((void **) &col, NULL);
    LAGraph_Free ((void **) &val, NULL);

    return result_str;
}

void free_workspace() {
    // Free by n_adj_matrices, not grammar.terms_count: the advanced API numbers
    // terminals and nonterminals jointly, so the array holds both.
    for (GrB_Index i = 0; i < n_adj_matrices; i++) {
        GrB_free (&adj_matrices[i]);
    }
    LAGraph_Free ((void **) &adj_matrices, NULL);
    n_adj_matrices = 0;

    GrB_free (&output);

    LAGraph_Free ((void **) &grammar.rules, NULL);
    grammar = (grammar_t){0, 0, 0, NULL};
}

//================================
// Grammars
//================================

// S -> aSb | ab in WCNF
//
// Terms: [4 a] [5 b]
// Nonterms: [0 S] [1 A] [2 B] [3 C]
// S -> AB [0 1 2 0]
// S -> AC [0 1 3 0]
// C -> SB [3 0 2 0]
// A -> a  [1 4 -1 0]
// B -> b  [2 5 -1 0]
void init_grammar_aSb() {
    LAGraph_rule_EWCNF *rules = NULL;
    LAGraph_Calloc ((void **)&rules, 5, sizeof (LAGraph_rule_EWCNF), msg);

    rules[0] = (LAGraph_rule_EWCNF){0, 1, 2, 0, 0};
    rules[1] = (LAGraph_rule_EWCNF){0, 1, 3, 0, 0};
    rules[2] = (LAGraph_rule_EWCNF){3, 0, 2, 0, 0};
    rules[3] = (LAGraph_rule_EWCNF){1, 4, -1, 0, 0};
    rules[4] = (LAGraph_rule_EWCNF){2, 5, -1, 0, 0};

    grammar = (grammar_t){
        .nonterms_count = 4, .terms_count = 2, .rules_count = 5, .rules = rules};
}

// S -> aS | a | eps in WCNF
//
// Terms: [1 a]
// Nonterms: [0 S]
// S -> SS [0 0 0 0]
// S -> a  [0 1 -1 0]
// S -> eps [0 -1 -1 0]
void init_grammar_aS() {
    LAGraph_rule_EWCNF *rules = NULL;
    LAGraph_Calloc ((void **)&rules, 3, sizeof (LAGraph_rule_EWCNF), msg);

    rules[0] = (LAGraph_rule_EWCNF){0, 0, 0, 0};
    rules[1] = (LAGraph_rule_EWCNF){0, 1, -1, 0};
    rules[2] = (LAGraph_rule_EWCNF){0, -1, -1, 0};

    grammar = (grammar_t){
        .nonterms_count = 1, .terms_count = 1, .rules_count = 3, .rules = rules};
}

// Grammar with a unit rule, the language is a+
//
// Terms: [2 a] [3 b]
// Nonterms: [0 S] [1 A]
// S -> A      [0 1 -1]
// A -> a      [1 2 -1]
// A -> a S    [1 2 0]
void init_grammar_unit() {
    LAGraph_rule_EWCNF *rules = NULL;
    LAGraph_Calloc ((void **)&rules, 3, sizeof (LAGraph_rule_EWCNF), msg);

    rules[0] = (LAGraph_rule_EWCNF){0, 1, -1, 0, 0};
    rules[1] = (LAGraph_rule_EWCNF){1, 2, -1, 0, 0};
    rules[2] = (LAGraph_rule_EWCNF){1, 2, 0, 0, 0};

    grammar = (grammar_t){
        .nonterms_count = 2, .terms_count = 2, .rules_count = 3, .rules = rules};
}

// Indexed grammar, the language is a_i b_i with the same index
//
// Terms: [3 a_0] [4 a_1] [5 b_0] [6 b_1]
// Nonterms: [0 S] [1 A_0] [2 A_1]
// S -> A_i b_i    [0 1 5 2 INDEX_PROD_A | INDEX_PROD_B]
// A_i -> a_i      [1 3 -1 2 INDEX_NONTERM | INDEX_PROD_A]
void init_grammar_indexed() {
    LAGraph_rule_EWCNF *rules = NULL;
    LAGraph_Calloc ((void **)&rules, 2, sizeof (LAGraph_rule_EWCNF), msg);

    rules[0] = (LAGraph_rule_EWCNF){0, 1, 5, 2, LAGraph_EWCNF_INDEX_PROD_A | LAGraph_EWCNF_INDEX_PROD_B};
    rules[1] = (LAGraph_rule_EWCNF){1, 3, -1, 2, LAGraph_EWCNF_INDEX_NONTERM | LAGraph_EWCNF_INDEX_PROD_A};

    grammar = (grammar_t){
        .nonterms_count = 3, .terms_count = 4, .rules_count = 2, .rules = rules};
}

// Graph for the indexed grammar: 0 -a_0-> 1 -b_0-> 2 and 1 -b_1-> 3, so only (0, 2) is derived
void init_graph_indexed() {
    n_adj_matrices = grammar.nonterms_count + grammar.terms_count;
    LAGraph_Calloc ((void **)&adj_matrices, n_adj_matrices, sizeof (GrB_Matrix), msg);
    GrB_Index N = 4;

    for (GrB_Index i = 0; i < n_adj_matrices; i++) {
        GrB_Matrix_new (&adj_matrices[i], GrB_BOOL, N, N);
    }

    OK(GrB_Matrix_setElement (adj_matrices[3], true, 0, 1)); // a_0
    OK(GrB_Matrix_setElement (adj_matrices[5], true, 1, 2)); // b_0
    OK(GrB_Matrix_setElement (adj_matrices[6], true, 1, 3)); // b_1
}

// Complex grammar
// aaaabbbb or aaabbb
//
// Terms: [25 a] [26 b]
// Nonterms: [0 S] [n Sn]
// S -> S1 S2       [0 1 2 0]
// S -> S15 S16     [0 15 16 0]
// S1 -> S3 S4      [1 3 4 0]
// S2 -> S5 S6      [2 5 6 0]
// S3 -> S7 S8      [3 7 8 0]
// S4 -> S9 S10     [4 9 10 0]
// S5 -> S11 S12    [5 11 12 0]
// S6 -> S13 S14    [6 13 14 0]
// S16 -> S17 S18   [16 17 18 0]
// S17 -> S19 S20   [17 19 20 0]
// S18 -> S21 S22   [18 21 22 0]
// S22 -> S23 S24   [22 23 24 0]
// S7 -> a          [7 25 -1 0]
// S8 -> a          [8 25 -1 0]
// S9 -> a          [9 25 -1 0]
// S10 -> a         [10 25 -1 0]
// S11 -> b         [11 26 -1 0]
// S12 -> b         [12 26 -1 0]
// S13 -> b         [13 26 -1 0]
// S14 -> b         [14 26 -1 0]
// S15 -> a         [15 25 -1 0]
// S19 -> a         [19 25 -1 0]
// S20 -> a         [20 25 -1 0]
// S21 -> b         [21 26 -1 0]
// S23 -> b         [23 26 -1 0]
// S24 -> b         [24 26 -1 0]
void init_grammar_complex() {
    LAGraph_rule_EWCNF *rules = NULL;
    LAGraph_Calloc ((void **)&rules, 26, sizeof (LAGraph_rule_EWCNF), msg);

    rules[0] = (LAGraph_rule_EWCNF){0, 1, 2, 0, 0};
    rules[1] = (LAGraph_rule_EWCNF){0, 15, 16, 0, 0};
    rules[2] = (LAGraph_rule_EWCNF){1, 3, 4, 0, 0};
    rules[3] = (LAGraph_rule_EWCNF){2, 5, 6, 0, 0};
    rules[4] = (LAGraph_rule_EWCNF){3, 7, 8, 0, 0};
    rules[5] = (LAGraph_rule_EWCNF){4, 9, 10, 0, 0};
    rules[6] = (LAGraph_rule_EWCNF){5, 11, 12, 0, 0};
    rules[7] = (LAGraph_rule_EWCNF){6, 13, 14, 0, 0};
    rules[8] = (LAGraph_rule_EWCNF){16, 17, 18, 0, 0};
    rules[9] = (LAGraph_rule_EWCNF){17, 19, 20, 0, 0};
    rules[10] = (LAGraph_rule_EWCNF){18, 21, 22, 0, 0};
    rules[11] = (LAGraph_rule_EWCNF){22, 23, 24, 0, 0};
    rules[12] = (LAGraph_rule_EWCNF){7, 25, -1, 0, 0};
    rules[13] = (LAGraph_rule_EWCNF){8, 25, -1, 0, 0};
    rules[14] = (LAGraph_rule_EWCNF){9, 25, -1, 0, 0};
    rules[15] = (LAGraph_rule_EWCNF){10, 25, -1, 0, 0};
    rules[16] = (LAGraph_rule_EWCNF){11, 26, -1, 0, 0};
    rules[17] = (LAGraph_rule_EWCNF){12, 26, -1, 0, 0};
    rules[18] = (LAGraph_rule_EWCNF){13, 26, -1, 0, 0};
    rules[19] = (LAGraph_rule_EWCNF){14, 26, -1, 0, 0};
    rules[20] = (LAGraph_rule_EWCNF){15, 25, -1, 0, 0};
    rules[21] = (LAGraph_rule_EWCNF){19, 25, -1, 0, 0};
    rules[22] = (LAGraph_rule_EWCNF){20, 25, -1, 0, 0};
    rules[23] = (LAGraph_rule_EWCNF){21, 26, -1, 0, 0};
    rules[24] = (LAGraph_rule_EWCNF){23, 26, -1, 0, 0};
    rules[25] = (LAGraph_rule_EWCNF){24, 26, -1, 0, 0};

    grammar = (grammar_t){
        .nonterms_count = 25, .terms_count = 2, .rules_count = 26, .rules = rules};
}

//================================
// Graphs without vertex labels
//================================

// Graph:
//
// 0 -a-> 1
// 1 -a-> 2
// 2 -a-> 0
// 0 -b-> 3
// 3 -b-> 0
void init_graph_double_cycle() {
    n_adj_matrices = grammar.nonterms_count + grammar.terms_count;
    LAGraph_Calloc ((void **)&adj_matrices, n_adj_matrices, sizeof (GrB_Matrix), msg);
    GrB_Index N = 4;

    GrB_Matrix adj_matrix_a, adj_matrix_b;
    OK(GrB_Matrix_new (&adj_matrix_a, GrB_BOOL, N, N));
    OK(GrB_Matrix_new (&adj_matrix_b, GrB_BOOL, N, N));

    OK(GrB_Matrix_setElement (adj_matrix_a, true, 0, 1));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 1, 2));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 2, 0));

    OK(GrB_Matrix_setElement (adj_matrix_b, true, 0, 3));
    OK(GrB_Matrix_setElement (adj_matrix_b, true, 3, 0));

    adj_matrices[grammar.nonterms_count + 0] = adj_matrix_a;
    adj_matrices[grammar.nonterms_count + 1] = adj_matrix_b;

    for (GrB_Index i = 0; i < grammar.nonterms_count; i++) {
        GrB_Matrix_new (&adj_matrices[i], GrB_BOOL, N, N);
    }
}

// Graph:
//
// 0 -a-> 1
// 1 -a-> 2
// 2 -a-> 3
// 3 -a-> 4
// 3 -b-> 5
// 4 -b-> 3
// 5 -b-> 6
// 6 -b-> 7
void init_graph_1() {
    n_adj_matrices = grammar.nonterms_count + grammar.terms_count;
    LAGraph_Calloc ((void **)&adj_matrices, n_adj_matrices, sizeof (GrB_Matrix), msg);
    GrB_Index N = 8;

    GrB_Matrix adj_matrix_a, adj_matrix_b;
    OK(GrB_Matrix_new (&adj_matrix_a, GrB_BOOL, N, N));
    OK(GrB_Matrix_new (&adj_matrix_b, GrB_BOOL, N, N));

    OK(GrB_Matrix_setElement (adj_matrix_a, true, 0, 1));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 1, 2));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 2, 3));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 3, 4));

    OK(GrB_Matrix_setElement (adj_matrix_b, true, 3, 5));
    OK(GrB_Matrix_setElement (adj_matrix_b, true, 4, 3));
    OK(GrB_Matrix_setElement (adj_matrix_b, true, 5, 6));
    OK(GrB_Matrix_setElement (adj_matrix_b, true, 6, 7));

    adj_matrices[grammar.nonterms_count + 0] = adj_matrix_a;
    adj_matrices[grammar.nonterms_count + 1] = adj_matrix_b;

    for (GrB_Index i = 0; i < grammar.nonterms_count; i++) {
        GrB_Matrix_new (&adj_matrices[i], GrB_BOOL, N, N);
    }
}

// Graph:
//
// 0 -a-> 2
// 1 -a-> 2
// 3 -a-> 5
// 4 -a-> 5
// 2 -a-> 6
// 5 -a-> 6
// 2 -b-> 0
// 2 -b-> 1
// 5 -b-> 3
// 5 -b-> 4
// 6 -b-> 2
// 6 -b-> 5
void init_graph_tree() {
    n_adj_matrices = grammar.nonterms_count + grammar.terms_count;
    LAGraph_Calloc ((void **)&adj_matrices, n_adj_matrices, sizeof (GrB_Matrix), msg);
    GrB_Index N = 7;

    GrB_Matrix adj_matrix_a, adj_matrix_b;
    OK(GrB_Matrix_new (&adj_matrix_a, GrB_BOOL, N, N));
    OK(GrB_Matrix_new (&adj_matrix_b, GrB_BOOL, N, N));

    OK(GrB_Matrix_setElement (adj_matrix_a, true, 0, 2));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 1, 2));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 3, 5));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 4, 5));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 2, 6));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 5, 6));

    OK(GrB_Matrix_setElement (adj_matrix_b, true, 2, 0));
    OK(GrB_Matrix_setElement (adj_matrix_b, true, 2, 1));
    OK(GrB_Matrix_setElement (adj_matrix_b, true, 5, 3));
    OK(GrB_Matrix_setElement (adj_matrix_b, true, 5, 4));
    OK(GrB_Matrix_setElement (adj_matrix_b, true, 6, 2));
    OK(GrB_Matrix_setElement (adj_matrix_b, true, 6, 5));

    adj_matrices[grammar.nonterms_count + 0] = adj_matrix_a;
    adj_matrices[grammar.nonterms_count + 1] = adj_matrix_b;

    for (GrB_Index i = 0; i < grammar.nonterms_count; i++) {
        GrB_Matrix_new (&adj_matrices[i], GrB_BOOL, N, N);
    }
}

// Graph:
//
// 0 -a-> 1
// 1 -a-> 2
// 2 -a-> 0
void init_graph_one_cycle() {
    n_adj_matrices = grammar.nonterms_count + grammar.terms_count;
    LAGraph_Calloc ((void **)&adj_matrices, n_adj_matrices, sizeof (GrB_Matrix), msg);
    GrB_Index N = 3;

    GrB_Matrix adj_matrix_a;
    GrB_Matrix_new (&adj_matrix_a, GrB_BOOL, N, N);

    OK(GrB_Matrix_setElement (adj_matrix_a, true, 0, 1));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 1, 2));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 2, 0));

    adj_matrices[grammar.nonterms_count + 0] = adj_matrix_a;

    for (GrB_Index i = 0; i < grammar.nonterms_count; i++) {
        GrB_Matrix_new (&adj_matrices[i], GrB_BOOL, N, N);
    }
}

// Graph:

// 0 -a-> 1
// 1 -a-> 2
// 2 -b-> 3
// 3 -b-> 4
void init_graph_line() {
    n_adj_matrices = grammar.nonterms_count + grammar.terms_count;
    LAGraph_Calloc ((void **)&adj_matrices, n_adj_matrices, sizeof (GrB_Matrix), msg);
    GrB_Index N = 5;

    GrB_Matrix adj_matrix_a, adj_matrix_b;
    GrB_Matrix_new (&adj_matrix_a, GrB_BOOL, N, N);
    GrB_Matrix_new (&adj_matrix_b, GrB_BOOL, N, N);

    OK(GrB_Matrix_setElement (adj_matrix_a, true, 0, 1));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 1, 2));

    OK(GrB_Matrix_setElement (adj_matrix_b, true, 2, 3));
    OK(GrB_Matrix_setElement (adj_matrix_b, true, 3, 4));

    adj_matrices[grammar.nonterms_count + 0] = adj_matrix_a;
    adj_matrices[grammar.nonterms_count + 1] = adj_matrix_b;

    for (GrB_Index i = 0; i < grammar.nonterms_count; i++) {
        GrB_Matrix_new (&adj_matrices[i], GrB_BOOL, N, N);
    }
}

// Graph:

// 0 -a-> 0
// 0 -b-> 1
// 1 -c-> 2
void init_graph_2() {
    // The graph provides 3 label matrices although the grammar may have fewer
    // terminals; size the array to fit the labels (the extra matrix is never
    // accessed by the algorithm).
    n_adj_matrices = grammar.nonterms_count + 3;
    LAGraph_Calloc ((void **)&adj_matrices, n_adj_matrices, sizeof (GrB_Matrix), msg);
    GrB_Index N = 3;

    GrB_Matrix adj_matrix_a, adj_matrix_b, adj_matrix_c;
    GrB_Matrix_new (&adj_matrix_a, GrB_BOOL, N, N);
    GrB_Matrix_new (&adj_matrix_b, GrB_BOOL, N, N);
    GrB_Matrix_new (&adj_matrix_c, GrB_BOOL, N, N);

    OK(GrB_Matrix_setElement (adj_matrix_a, true, 0, 0));
    OK(GrB_Matrix_setElement (adj_matrix_b, true, 0, 1));
    OK(GrB_Matrix_setElement (adj_matrix_c, true, 1, 2));

    adj_matrices[grammar.nonterms_count + 0] = adj_matrix_a;
    adj_matrices[grammar.nonterms_count + 1] = adj_matrix_b;
    adj_matrices[grammar.nonterms_count + 2] = adj_matrix_c;

    for (GrB_Index i = 0; i < grammar.nonterms_count; i++) {
        GrB_Matrix_new (&adj_matrices[i], GrB_BOOL, N, N);
    }
}

// Graph:

// 0 -a-> 1
// 1 -a-> 0
// 0 -b-> 0
void init_graph_3() {
    n_adj_matrices = grammar.nonterms_count + grammar.terms_count;
    LAGraph_Calloc ((void **)&adj_matrices, n_adj_matrices, sizeof (GrB_Matrix), msg);
    GrB_Index N = 2;

    GrB_Matrix adj_matrix_a, adj_matrix_b;
    GrB_Matrix_new (&adj_matrix_a, GrB_BOOL, N, N);
    GrB_Matrix_new (&adj_matrix_b, GrB_BOOL, N, N);

    OK(GrB_Matrix_setElement (adj_matrix_a, true, 0, 1));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 1, 0));
    OK(GrB_Matrix_setElement (adj_matrix_b, true, 0, 0));

    adj_matrices[grammar.nonterms_count + 0] = adj_matrix_a;
    adj_matrices[grammar.nonterms_count + 1] = adj_matrix_b;

    for (GrB_Index i = 0; i < grammar.nonterms_count; i++) {
        GrB_Matrix_new (&adj_matrices[i], GrB_BOOL, N, N);
    }
}

// Graph:
//
// 1 -a-> 0
// 2 -a-> 0
// 3 -a-> 0
// 4 -a-> 0
// 5 -a-> 0
// 1 -a-> 2
// 2 -a-> 3
// 3 -a-> 4
// 4 -a-> 5
// 5 -a-> 1
void init_graph_whirlpool() {
    n_adj_matrices = grammar.nonterms_count + grammar.terms_count;
    LAGraph_Calloc ((void **) &adj_matrices, n_adj_matrices, sizeof (GrB_Matrix), msg) ;

    GrB_Index N = 6;
    GrB_Matrix adj_matrix_a;
    OK(GrB_Matrix_new (&adj_matrix_a, GrB_BOOL, N, N));

    OK(GrB_Matrix_setElement (adj_matrix_a, true, 1, 0));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 2, 0));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 3, 0));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 4, 0));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 5, 0));

    OK(GrB_Matrix_setElement (adj_matrix_a, true, 1, 2));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 2, 3));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 3, 4));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 4, 5));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 5, 1));

    adj_matrices[grammar.nonterms_count + 0] = adj_matrix_a;

    for (GrB_Index i = 0; i < grammar.nonterms_count; i++) {
        GrB_Matrix_new (&adj_matrices[i], GrB_BOOL, N, N);
    }
}

// Graph:
//
// 0 -a-> 1
// 0 -a-> 2
// 0 -a-> 3
// 0 -a-> 4
// 0 -b-> 0
void init_graph_allout() {
    // The graph provides 2 label matrices although the grammar may have fewer
    // terminals; size the array to fit the labels (the extra matrix is never
    // accessed by the algorithm).
    n_adj_matrices = grammar.nonterms_count + 2;
    LAGraph_Calloc ((void **) &adj_matrices, n_adj_matrices, sizeof (GrB_Matrix), msg) ;

    GrB_Index N = 5;
    GrB_Matrix adj_matrix_a, adj_matrix_b;
    OK(GrB_Matrix_new (&adj_matrix_a, GrB_BOOL, N, N));
    OK(GrB_Matrix_new (&adj_matrix_b, GrB_BOOL, N, N));

    OK(GrB_Matrix_setElement (adj_matrix_a, true, 0, 1));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 0, 2));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 0, 3));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 0, 2));
    OK(GrB_Matrix_setElement (adj_matrix_a, true, 0, 4));

    OK(GrB_Matrix_setElement (adj_matrix_b, true, 0, 0));

    adj_matrices[grammar.nonterms_count + 0] = adj_matrix_a;
    adj_matrices[grammar.nonterms_count + 1] = adj_matrix_b;

    for (GrB_Index i = 0; i < grammar.nonterms_count; i++) {
        GrB_Matrix_new (&adj_matrices[i], GrB_BOOL, N, N);
    }
}

//================================
// Tests with all vertices as sources
//================================

void test_CFL_reachability_cycle_allsrc(void) {
    setup();
    GrB_Info retval;
    GrB_Index src[] = { 0, 1, 2 };
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);
    init_grammar_aS();
    init_graph_one_cycle();

    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        OK(run_algorithm(mask));
        check_result("(0, 0) (0, 1) (0, 2) (1, 0) (1, 1) (1, 2) (2, 0) (2, 1) (2, 2)");
    }

    free_workspace();
    teardown();
}

void test_CFL_reachability_two_cycle_allsrc(void) {
    setup();
    GrB_Info retval;
    GrB_Index src[] = { 0, 1, 2, 3 };
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);
    init_grammar_aSb();
    init_graph_double_cycle();

    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        OK(run_algorithm(mask));
        check_result("(0, 0) (0, 3) (1, 0) (1, 3) (2, 0) (2, 3)");
    }

    free_workspace();
    teardown();
}

void test_CFL_reachability_labels_more_than_nonterms_allsrc(void) {
    setup();
    GrB_Info retval;
    GrB_Index src[] = { 0, 1, 2 };
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);
    init_grammar_aSb();
    init_graph_2();

    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        OK(run_algorithm(mask));
        check_result("(0, 1)");
    }

    free_workspace();
    teardown();
}

void test_CFL_reachability_complex_grammar_allsrc(void) {
    setup();
    GrB_Info retval;
    GrB_Index src[] = { 0, 1, 2, 3, 4, 5, 6, 7 };
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);
    
    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        init_grammar_complex();
        init_graph_1();

        OK(run_algorithm(mask));
        check_result("(0, 7) (1, 6)");

        free_workspace();
    }

    teardown();
}

void test_CFL_reachability_tree_allsrc(void) {
    setup();
    GrB_Info retval;
    GrB_Index src[] = { 0, 1, 2, 3, 4, 5, 6 };
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);
    init_grammar_aSb();
    init_graph_tree();

    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        OK(run_algorithm(mask));
        check_result("(0, 0) (0, 1) (0, 3) (0, 4) (1, 0) (1, 1) (1, 3) (1, 4) (2, 2) (2, 5) "
                    "(3, 0) (3, 1) (3, 3) (3, 4) (4, 0) (4, 1) (4, 3) (4, 4) (5, 2) (5, 5)");
    }

    free_workspace();
    teardown();
}

void test_CFL_reachability_line_allsrc(void) {
    setup();
    GrB_Info retval;
    GrB_Index src[] = { 0, 1, 2, 3, 4 };
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);
    init_grammar_aSb();
    init_graph_line();

    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        OK(run_algorithm(mask));
        check_result("(0, 4) (1, 3)");
    }

    free_workspace();
    teardown();
}

void test_CFL_reachability_two_nodes_cycle_allsrc(void) {
    setup();
    GrB_Info retval;
    GrB_Index src[] = { 0, 1 };
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);
    init_grammar_aSb();
    init_graph_3();

    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        OK(run_algorithm(mask));
        check_result("(0, 0) (1, 0)");
    }

    free_workspace();
    teardown();
}

//================================
// Tests with some vertices as sources
//================================

void test_CFL_reachability_tree_msrc(void) {
    setup();
    GrB_Info retval;
    GrB_Index src[] = { 2, 3 };
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);
    init_grammar_aSb();
    init_graph_tree();

    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        OK(run_algorithm(mask));
        check_result("(2, 2) (2, 5) (3, 0) (3, 1) (3, 3) (3, 4)");
    }

    free_workspace();
    teardown();
}

void test_CFL_reachability_allin_1_4(void) {
    setup();
    GrB_Info retval;
    GrB_Index src[] = { 1, 4 };
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);
    init_grammar_aS();
    init_graph_whirlpool();

    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        OK(run_algorithm(mask));
        check_result("(1, 0) (1, 1) (1, 2) (1, 3) (1, 4) (1, 5) (4, 0) (4, 1) (4, 2) (4, 3) (4, 4) (4, 5)");
    }

    free_workspace();
    teardown();
}

//================================
// Tests with one source vertex
//================================

void test_CFL_reachability_cycle_onesrc(void) {
    setup();
    GrB_Info retval;
    GrB_Index src[] = { 0 };
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);
    init_grammar_aS();
    init_graph_one_cycle();

    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        OK(run_algorithm(mask));
        check_result("(0, 0) (0, 1) (0, 2)");
    }

    free_workspace();
    teardown();
}

void test_CFL_reachability_allin_0(void) {
    setup();
    GrB_Info retval;
    GrB_Index src[] = { 0 };
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);
    init_grammar_aS(); // eps rule -> 0 is reachable
    init_graph_whirlpool();

    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        OK(run_algorithm(mask));
        check_result("(0, 0)");
    }

    free_workspace();
    teardown();
}

void test_CFL_reachability_allout_0(void) {
    setup();
    GrB_Info retval;
    GrB_Index src[] = { 0 };
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    init_grammar_aS(); // eps rule -> 0 is reachable
    init_graph_allout();

    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        OK(run_algorithm(mask));
        check_result("(0, 0) (0, 1) (0, 2) (0, 3) (0, 4)");
    }

    free_workspace();
    teardown();
}

void test_CFL_reachability_allout_1(void) {
    setup();
    GrB_Info retval;
    GrB_Index src[] = { 1 };
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    init_grammar_aS(); // eps rule -> 1 is reachable
    init_graph_allout();

    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        OK(run_algorithm(mask));
        check_result("(1, 1)");
    }

    free_workspace();
    teardown();
}

//====================
// Tests with invalid parameters
//====================

// The unit rule S -> A must pass the sources of S to A and the paths of A back to S
// The blocks of an indexed symbol must not be mixed up by the products
void test_CFL_reachability_indexed_msrc(void) {
    setup();
    GrB_Info retval;
    GrB_Index src[] = { 0 };
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);
    init_grammar_indexed();
    init_graph_indexed();

    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        OK(run_algorithm(mask));
        check_result("(0, 2)");
    }

    free_workspace();
    teardown();
}

void test_CFL_reachability_unit_rule_msrc(void) {
    setup();
    GrB_Info retval;
    GrB_Index src[] = { 0 };
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);
    init_grammar_unit();
    init_graph_line();

    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        OK(run_algorithm(mask));
        check_result("(0, 1) (0, 2)");
    }

    free_workspace();
    teardown();
}

void test_CFL_reachability_invalid_rules(void) {
    setup();
    GrB_Info retval;

    GrB_Index src[] = { 0 };
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    init_grammar_aSb();
    init_graph_double_cycle();

    // Run every invalid-rule case under all optimization masks: the LAGRAPH_CFL_OPT_BLOCK
    // path maps symbols before validation and must stay in bounds.
    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        grammar.rules[0] =
            (LAGraph_rule_EWCNF){.nonterm = 0, .prod_A = -1, .prod_B = 1, .indexed_count = 0};
        check_error(mask, GrB_INVALID_VALUE);

        // Rule [_ -> A B]
        grammar.rules[0] =
            (LAGraph_rule_EWCNF){.nonterm = -1, .prod_A = 1, .prod_B = 2, .indexed_count = 0};
        check_error(mask, GrB_INVALID_VALUE);

        // Rule [C -> A B], where C >= nonterms_count
        grammar.rules[0] =
            (LAGraph_rule_EWCNF){.nonterm = 10, .prod_A = 1, .prod_B = 2, .indexed_count = 0};
        check_error(mask, GrB_INVALID_VALUE);

        // Rule [C -> t], where t >= terms_count
        grammar.rules[0] =
            (LAGraph_rule_EWCNF){.nonterm = 0, .prod_A = 10, .prod_B = -1, .indexed_count = 0};
        check_error(mask, GrB_INVALID_VALUE);
    }

    free_workspace();
    teardown();
}

// At least one rule of form S -> _ and
// at least one source node should be present.
// nonterms_count, rules_count, src_count > 0
void test_CFL_reachability_invalid_params(void) {
    setup();
    GrB_Info retval;
    GrB_Index src[] = { 0, 1, 2 };
    int32_t src_count = 0;

    init_grammar_aSb();
    init_graph_double_cycle();

    // Run under all optimization masks: with nonterms_count = 0 the rules
    // reference symbols beyond symbols_amount, which must be rejected without
    // out-of-bounds accesses in the LAGRAPH_CFL_OPT_BLOCK symbol mapping.
    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        src_count = 0;
        check_error(mask, GrB_INVALID_VALUE);
        src_count = sizeof (src) / sizeof (GrB_Index);

        int32_t temp = grammar.nonterms_count;
        grammar.nonterms_count = 0;
        check_error(mask, GrB_INVALID_VALUE);
        grammar.nonterms_count = temp;

        temp = grammar.rules_count;
        grammar.rules_count = 0;
        check_error(mask, GrB_INVALID_VALUE);
        grammar.rules_count = temp;
    }

    free_workspace();
    teardown();
}

// B2: a source vertex outside the graph is rejected (under every
// optimization mask)
void test_CFL_reachability_src_out_of_range(void) {
    setup();
    GrB_Info retval;

    GrB_Index src[] = { 4 }; // the graph has 4 vertices: 0..3
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);

    init_grammar_aSb();
    init_graph_double_cycle();

    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        check_error(mask, GrB_INVALID_VALUE);
    }

    free_workspace();
    teardown();
}

// output, rules, adj_matrices, src should not be NULL
void test_CFL_reachability_null_params(void) {
    setup();
    GrB_Info retval;

    GrB_Index _src[] = { 0, 1, 2 };
    GrB_Index* src = _src;
    int32_t src_count = sizeof (_src) / sizeof (GrB_Index);

    init_grammar_aSb();
    init_graph_double_cycle();

    GrB_Matrix *temp_m = adj_matrices;
    adj_matrices = NULL;
    check_error(0, GrB_NULL_POINTER);
    adj_matrices = temp_m;

    GrB_Index *temp_src = src;
    src = NULL;
    check_error(0, GrB_NULL_POINTER);
    src = temp_src;

    LAGraph_rule_EWCNF *temp_rules = grammar.rules;
    grammar.rules = NULL;
    check_error(0, GrB_NULL_POINTER);
    grammar.rules = temp_rules;

    #undef run_algorithm
    #define run_algorithm(optimizations)                                                                  \
    LAGraph_CFL_reachability_multsrc_advanced (NULL, adj_matrices, src, src_count, 0,              \
        grammar.terms_count + grammar.nonterms_count, grammar.rules, grammar.rules_count, \
        optimizations, msg)
    check_error(0, GrB_NULL_POINTER);

    free_workspace();
    teardown();
}

#undef run_algorithm
#define run_algorithm(optimizations)                                                                  \
    LAGraph_CFL_reachability_multsrc_advanced (&output, adj_matrices, src, src_count, 0,              \
        grammar.terms_count + grammar.nonterms_count, grammar.rules, grammar.rules_count, \
        optimizations, msg)

// A valid adj_matrices array with individual NULL entries is rejected with
// GrB_NULL_POINTER. Two NULL entries drive both the first-null and the
// subsequent-null branches of the null-reporting loop.
void test_CFL_reachability_null_adj_entry(void) {
    setup();
    GrB_Info retval;

    GrB_Index _src[] = { 0, 1, 2 };
    GrB_Index* src = _src;
    int32_t src_count = sizeof (_src) / sizeof (GrB_Index);

    init_grammar_aSb();
    init_graph_double_cycle();

    // Null out the two terminal adjacency matrices (the array stays valid).
    GrB_free (&adj_matrices[grammar.nonterms_count + 0]);
    adj_matrices[grammar.nonterms_count + 0] = NULL;
    GrB_free (&adj_matrices[grammar.nonterms_count + 1]);
    adj_matrices[grammar.nonterms_count + 1] = NULL;

    check_error(0, GrB_NULL_POINTER);

    free_workspace();
    teardown();
}

//------------------------------------------------------------------------------
// Explicit query nonterminal: the aSb grammar (nonterminals S=0, A=1, B=2,
// C=3; terminals a=4, b=5) on graph_2 (0 -a-> 0, 0 -b-> 1, 1 -c-> 2; c is
// unused by the grammar). A derives exactly "a" and B derives exactly "b",
// so:
//   nonterminal = A (1), sources = {0} -> { (0, 0) }
//   nonterminal = B (2), sources = {0} -> { (0, 1) }
//   nonterminal = B (2), sources = {1} -> { }
// A terminal symbol (a = 4) and an out-of-range symbol (6) are rejected
// with GrB_INVALID_VALUE.
//------------------------------------------------------------------------------
void test_CFL_reachability_multsrc_nonterminal_param(void) {
    setup();
    GrB_Info retval;
    GrB_Index src[] = { 0 };
    int32_t src_count = sizeof (src) / sizeof (GrB_Index);
    init_grammar_aSb();
    init_graph_2();

    // A (nonterminal 1) derives "a": the only a-edge is 0 -> 0.
    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        OK(run_algorithm_nt(mask, 1));
        check_result("(0, 0)");
    }

    // B (nonterminal 2) derives "b": the only b-edge is 0 -> 1.
    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        OK(run_algorithm_nt(mask, 2));
        check_result("(0, 1)");
    }

    // The same query from source 1: no b-edge starts at 1.
    src[0] = 1;
    for (GrB_Index mask = MIN_MASK; mask <= MAX_MASK; mask++) {
        OK(run_algorithm_nt(mask, 2));
        check_result("");
    }

    // A terminal symbol is not a valid query nonterminal.
    retval = run_algorithm_nt(0, 4);
    TEST_CHECK(retval == GrB_INVALID_VALUE);
    TEST_MSG("terminal symbol: expected GrB_INVALID_VALUE, got %d: %s",
             retval, msg);
    TEST_CHECK(output == NULL);

    // An out-of-range symbol is rejected.
    retval = run_algorithm_nt(0, grammar.terms_count + grammar.nonterms_count);
    TEST_CHECK(retval == GrB_INVALID_VALUE);
    TEST_MSG("out-of-range: expected GrB_INVALID_VALUE, got %d: %s",
             retval, msg);
    TEST_CHECK(output == NULL);

    free_workspace();
    teardown();
}


TEST_LIST = {
             // Tests from LAGraph_CFL_reachability as special cases
             {"CFL_reachability_cycle_allsrc", test_CFL_reachability_cycle_allsrc},
             {"CFL_reachability_two_cycle_allsrc", test_CFL_reachability_two_cycle_allsrc},
             {"CFL_reachability_labels_more_than_nonterms_allsrc", test_CFL_reachability_labels_more_than_nonterms_allsrc},
             {"CFL_reachability_complex_grammar_allsrc", test_CFL_reachability_complex_grammar_allsrc},
             {"CFL_reachability_tree_allsrc", test_CFL_reachability_tree_allsrc},
             {"CFL_reachability_line_allsrc", test_CFL_reachability_line_allsrc},
             {"CFL_reachability_two_nodes_cycle_allsrc", test_CFL_reachability_two_nodes_cycle_allsrc},
             //  Tests for some source vertices.
             {"CFL_reachability_cycle_onesrc", test_CFL_reachability_cycle_onesrc},
             {"CFL_reachability_tree_msrc", test_CFL_reachability_tree_msrc},
             {"CFL_reachability_allin_0", test_CFL_reachability_allin_0},
             {"CFL_reachability_allin_1_4", test_CFL_reachability_allin_1_4},
             {"CFL_reachability_allout_0", test_CFL_reachability_allout_0},
             {"CFL_reachability_allout_1", test_CFL_reachability_allout_1},
             {"CFL_reachability_unit_rule_msrc", test_CFL_reachability_unit_rule_msrc},
             {"CFL_reachability_indexed_msrc", test_CFL_reachability_indexed_msrc},
             //  Explicit query nonterminal
             {"CFL_reachability_multsrc_nonterminal_param",
              test_CFL_reachability_multsrc_nonterminal_param},
            //  Tests with invalid parameters
             {"CFL_reachability_invalid_rules", test_CFL_reachability_invalid_rules},
             {"CFL_reachability_invalid_params", test_CFL_reachability_invalid_params},
             {"CFL_reachability_src_out_of_range", test_CFL_reachability_src_out_of_range},
             {"CFL_reachability_null_params", test_CFL_reachability_null_params},
             {"CFL_reachability_null_adj_entry", test_CFL_reachability_null_adj_entry},
             {NULL, NULL}
            };
