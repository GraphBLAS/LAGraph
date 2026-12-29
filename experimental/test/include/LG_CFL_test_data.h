//------------------------------------------------------------------------------
// LG_CFL_test_data: shared test-data database for the CFL-r (CFPQ) tests
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause
//
// Static specifications of every graph, grammar, and RSM used by the CFL-r
// test files, plus the expected results for the ground-truth cases. All CFL-r
// test files reference these specs instead of defining local fixtures, so a
// fixture is defined exactly once and any change is visible everywhere.
//
// Conventions:
// - WCNF grammars: terminals are numbered 0 .. terms_count-1 and nonterminals
//   0 .. nonterms_count-1 in SEPARATE namespaces (the rule form
//   disambiguates: binary rules reference nonterminals, terminal rules
//   reference terminals). This matches the LAGraph_rule_WCNF contract.
// - EWCNF grammars: terminals and nonterminals are numbered jointly in
//   [0, symbols_amount); the adv-family algorithms infer nonterminals from
//   the rule left sides.
// - Graphs: edge.label is the label/symbol index. LG_CFL_build_adj_matrices
//   places label t at adj_matrices[t] (WCNF layout: t = terminal t; or the
//   general "label = index" layout for jointly numbered graphs, where
//   n_labels = symbols_amount). LG_CFL_build_adj_matrices_joint places label
//   t at adj_matrices[term_offset + t] (adv "nonterminals first" layout).
// - CFG_bench WCNF grammars are in STRICT WCNF: every rule is binary,
//   terminal, or epsilon. Unit productions (A -> B) are expanded as
//   A -> B EPS with a shared EPS -> epsilon nonterminal; terminals embedded
//   in binary rules are wrapped in dedicated NT_<t> -> t nonterminals. This
//   mirrors the normalization CFG_bench applies before calling the
//   algorithms.
// - RSM specs use the LG_CFL_rsm form: transitions are (kind, sym, from, to)
//   with kind 0 = terminal, 1 = nonterminal; final states are bit masks.

#ifndef LG_CFL_TEST_DATA_H
#define LG_CFL_TEST_DATA_H

#include "LG_CFL_test.h"

//------------------------------------------------------------------------------
// CFG_bench ground-truth data
//------------------------------------------------------------------------------

// The C alias-analysis call graph from CFG_bench (data/graphs/c_alias_analysis/
// wc.g): 332 vertices, 4 labels (a=0, a_r=1, d=2, d_r=3), 538 edges.
extern const LG_CFL_graph LG_CFL_data_wc_g;

// c_alias.cnf / c_alias.rsm (CFG_bench). Strict-WCNF form of the grammar.
// Terminals: a=0, a_r=1, d=2, d_r=3. Nonterminals: S=4, V1=5, V3=6, V2_V3=7,
// V2=8, a_r_V1=9, V=10, V_d=11, EPS=12, NT_a=13, NT_a_r=14, NT_d=15,
// NT_d_r=16. Start: S=4.
extern const LG_CFL_grammar_wcnf LG_CFL_data_c_alias_wcnf;
// The RSM's terminal order matches LG_CFL_data_wc_g's label order
// (a=0, a_r=1, d=2, d_r=3). In general, an RSM's terminal indices must match
// the label indices of the graph it is run against.
extern const LG_CFL_rsm LG_CFL_data_c_alias_rsm;

// Expected result of LAGraph_CFL_AllPaths_Kronecker (both variants) on
// (LG_CFL_data_c_alias_rsm, LG_CFL_data_wc_g): nnz of outputs[S] (=4).
// Ground truth from CFG_bench (configs/for_test.csv).
#define LG_CFL_DATA_C_ALIAS_KRON_NNZ 156

// aa.cnf / aa.rsm (CFG_bench): the balanced call/return grammar.
// Terminals: a=0, call_i=1, ret_i=2. Nonterminals: A=3, B=4, AR_i=5, NT_a=6,
// NT_call_i=7, NT_ret_i=8. Start: A=3.
extern const LG_CFL_grammar_wcnf LG_CFL_data_aa_wcnf;
extern const LG_CFL_rsm LG_CFL_data_aa_rsm;

// java_points_to.cnf / .rsm (CFG_bench). Terminals: alloc=0, assign=1,
// alloc_r=2, assign_r=3, load_i=4, store_r_i=5, st_PTh_i=6, ld_r_FTh_i=7,
// store_i=8, load_r_i=9. Nonterminals: PT=10, PTh=11, FT=12, FTh=13, Al=14,
// Al_st_PTh_i=15, Al_ld_r_FTh_i=16, st_PTh_i=17, ld_r_FTh_i=18, Al_store_i=19,
// Al_load_r_i=20, NT_alloc=21, NT_assign=22, NT_alloc_r=23, NT_assign_r=24,
// NT_load_i=25, NT_store_r_i=26, NT_st_PTh_i=27, NT_ld_r_FTh_i=28,
// NT_store_i=29, NT_load_r_i=30. Start: PT=10.
extern const LG_CFL_grammar_wcnf LG_CFL_data_java_pto_wcnf;
extern const LG_CFL_rsm LG_CFL_data_java_pto_rsm;

// nested_parentheses_subClassOf_type.cnf / .rsm (CFG_bench). Terminals:
// subClassOf=0, subClassOf_r=1, type=2, type_r=3. Nonterminals: S=4, H1=5,
// H4=6, NT_subClassOf=7, NT_subClassOf_r=8, NT_type=9, NT_type_r=10.
// Start: S=4.
extern const LG_CFL_grammar_wcnf LG_CFL_data_nested_parens_wcnf;
extern const LG_CFL_rsm LG_CFL_data_nested_parens_rsm;

// vf.cnf / vf.rsm (CFG_bench). Terminals: d=0, d_r=1, f_i=2, f_r_i=3, a=4,
// a_r=5. Nonterminals: M=6, DV=7, V=8, FV_i=9, A=10, A_r=11, EPS=12, NT_d=13,
// NT_d_r=14, NT_f_i=15, NT_f_r_i=16, NT_a=17, NT_a_r=18. Start: V=8.
extern const LG_CFL_grammar_wcnf LG_CFL_data_vf_wcnf;
extern const LG_CFL_rsm LG_CFL_data_vf_rsm;

//------------------------------------------------------------------------------
// Shared WCNF-layout graphs (used by the AllPaths / single_path /
// reachability / extract_single_path / multsrc / RSM test files)
//------------------------------------------------------------------------------

// 4 vertices: a: 0->1, 1->2, 2->0; b: 0->3, 3->0.
extern const LG_CFL_graph LG_CFL_data_graph_double_cycle;
// 8 vertices: a: 0->1->2->3->4; b: 3->5, 4->3, 5->6, 6->7.
extern const LG_CFL_graph LG_CFL_data_graph_1;
// 7 vertices: a: 0->2, 1->2, 3->5, 4->5, 2->6, 5->6; b: the reverse edges.
extern const LG_CFL_graph LG_CFL_data_graph_tree;
// 3 vertices: a: 0->1->2->0.
extern const LG_CFL_graph LG_CFL_data_graph_one_cycle;
// 5 vertices: a: 0->1, 1->2; b: 2->3, 3->4.
extern const LG_CFL_graph LG_CFL_data_graph_line;
// 3 vertices: a: 0->0; b: 0->1; c: 1->2.
extern const LG_CFL_graph LG_CFL_data_graph_2;
// 2 vertices: a: 0->1, 1->0; b: 0->0.
extern const LG_CFL_graph LG_CFL_data_graph_3;
// 2 vertices: a: (empty); b: 0->1, 1->0.
extern const LG_CFL_graph LG_CFL_data_graph_4;
// 2 vertices: a: 0->1; b: 1->0.
extern const LG_CFL_graph LG_CFL_data_graph_two_term_rules;
// 6 vertices, 1 label: a: 1->0, 2->0, 3->0, 4->0, 5->0, 1->2, 2->3, 3->4,
// 4->5, 5->1 (the multsrc "whirlpool" graph).
extern const LG_CFL_graph LG_CFL_data_graph_whirlpool;
// 5 vertices, 1 label: a: 0->1, 0->2, 0->3, 0->4 (the multsrc "allout"
// graph; the original test sets 0->2 twice, which collapses to one edge).
extern const LG_CFL_graph LG_CFL_data_graph_allout;
// 5 vertices, 2 labels: a: 0->1, 0->2, 0->3, 0->4; b: 0->0.
extern const LG_CFL_graph LG_CFL_data_graph_allout_adv;
// 0 x 0 graph with 2 (empty) label slots.
extern const LG_CFL_graph LG_CFL_data_graph_empty;
// 11 vertices, 1 label: a: i -> i+1 for i = 0..9 (the convergence "nasty"
// path graph).
extern const LG_CFL_graph LG_CFL_data_graph_conv_path;
// 3 vertices, 3 labels: a: 0->1; b: 1->2; c: 0->2 (the convergence
// three-terminal-rules graph).
extern const LG_CFL_graph LG_CFL_data_graph_conv_three_term_rules;

//------------------------------------------------------------------------------
// RSM test graphs (test_CFL_reachability_RSM.c)
//------------------------------------------------------------------------------

// 2 vertices: a: 0->0, 0->1; b: 1->1.
extern const LG_CFL_graph LG_CFL_data_rsm_graph_self_loops;
// 2 vertices: a: 0->0; b: 0->0.
extern const LG_CFL_graph LG_CFL_data_rsm_graph_single_node;
// 2 vertices: a: 0->0; b: 0->0; c: 0->1.
extern const LG_CFL_graph LG_CFL_data_rsm_graph_loops_abc;
// 4 vertices: a: 0->1, 1->0; b: 2->3, 3->2; c: 0->2.
extern const LG_CFL_graph LG_CFL_data_rsm_graph_loops_abc_1;
// 5 vertices: a: 0->1, 1->0; b: 2->3, 3->4, 4->2; c: 0->2.
extern const LG_CFL_graph LG_CFL_data_rsm_graph_loops_abc_2;
// 6 vertices: a: 0->1, 1->2, 2->0; b: 2->3, 3->2; c: 3->4, 4->5, 5->3;
// d: 5->2, 2->5.
extern const LG_CFL_graph LG_CFL_data_rsm_graph_multi_cycle;
// 65537 vertices, 4 labels: a: 0->65536; b: 65536->0; c, d: empty.
extern const LG_CFL_graph LG_CFL_data_rsm_graph_c_alias_overflow;
// 3 vertices: a: 0->1, 1->0; b: 2->2; c: 0->2.
extern const LG_CFL_graph LG_CFL_data_rsm_graph_tc6;
// 9 vertices: a = complete digraph (81 edges); b: 5->6; c: 0->1, 1->2;
// d: 2->2, 8->8 (see the .c file).
extern const LG_CFL_graph LG_CFL_data_rsm_graph_big;
// 25 vertices for LG_CFL_data_rsm_dual: a: 0->1; b: 25-cycle on 0..24;
// c: path 0..24; d: self-loops at 2 and 24 (see the .c file).
extern const LG_CFL_graph LG_CFL_data_rsm_graph_dual;
// 4 vertices for LG_CFL_data_rsm_tie: a: 0->1; b: 0->2; c, d: 1->3;
// e, f: 2->3.
extern const LG_CFL_graph LG_CFL_data_rsm_graph_tie;
// 4 vertices for LG_CFL_data_rsm_empty_prod: a: 2->2; b: 2->3; c: 1->1;
// d: 2->2 (no edge touches vertex 0).
extern const LG_CFL_graph LG_CFL_data_rsm_graph_empty_prod;
// 3 vertices: a: 0->1; b: 1->2; c: empty.
extern const LG_CFL_graph LG_CFL_data_rsm_graph_abc;
// 2 vertices: a: 0->1, 1->0; b: empty.
extern const LG_CFL_graph LG_CFL_data_rsm_graph_a_only;
// 6 vertices for LG_CFL_data_rsm_deg: a: 0->1; b: 0->2; c: 1->3; d: 1->4;
// e: 1->5.
extern const LG_CFL_graph LG_CFL_data_rsm_graph_deg;

//------------------------------------------------------------------------------
// Adv-family inline graphs (jointly numbered; label = absolute symbol index,
// build with LG_CFL_build_adj_matrices and n_labels = symbols_amount)
//------------------------------------------------------------------------------

// 3 vertices, 4 symbols: a(2): 0->1; b(3): 1->2, 2->0.
extern const LG_CFL_graph LG_CFL_data_graph_reach_adv_nonterm_only;
// 4 vertices, 8 symbols: x(1): 0->3, 3->0; a(2): 0->1, 1->2; b(4): 2->3,
// 3->0; z(6): 2->2.
extern const LG_CFL_graph LG_CFL_data_graph_reach_adv_unused;
// 3 vertices, 9 symbols: a(0): 0->1; b_0(1): 1->2; b_1(2): 1->0; u_0(5):
// 0->0; u_1(7): 2->1.
extern const LG_CFL_graph LG_CFL_data_graph_reach_adv_unused_indexed;
// 3 vertices, 10 symbols: [_1(7): 0->1; ]_1(9): 1->2.
extern const LG_CFL_graph LG_CFL_data_graph_reach_adv_mixed_indexed;
// 3 vertices, 3 symbols: (1): 0->1; (2): 1->2.
extern const LG_CFL_graph LG_CFL_data_graph_reach_adv_alloc_fail;
// 3 vertices, 3 symbols: (0): 0->1; (2): 1->2.
extern const LG_CFL_graph LG_CFL_data_graph_reach_adv_5;
// 3 vertices, 2 symbols: (1): 0->1.
extern const LG_CFL_graph LG_CFL_data_graph_reach_adv_6;
// 3 vertices, 3 symbols: (0): 0->1, 0->2, 1->2; (2): 1->0, 2->1.
extern const LG_CFL_graph LG_CFL_data_graph_reach_adv_7;
// 4 vertices, 7 symbols: a_0(3): 0->1; b_0(5): 1->2; b_1(6): 1->3.
extern const LG_CFL_graph LG_CFL_data_graph_multsrc_adv_indexed;

//------------------------------------------------------------------------------
// WCNF grammars
//------------------------------------------------------------------------------

// S -> AB | AC; C -> SB; A -> a; B -> b. Terms: a=0, b=1.
// Nonterms: S=0, A=1, B=2, C=3.
extern const LG_CFL_grammar_wcnf LG_CFL_data_grammar_aSb;
// S -> SS | a | eps. Term: a=0. Nonterm: S=0.
extern const LG_CFL_grammar_wcnf LG_CFL_data_grammar_aS;
// S -> SS | a (no epsilon rule). Term: a=0. Nonterm: S=0.
extern const LG_CFL_grammar_wcnf LG_CFL_data_grammar_aS_no_eps;
// aSb plus S -> eps. Terms: a=0, b=1. Nonterms: S=0, A=1, B=2, C=3.
extern const LG_CFL_grammar_wcnf LG_CFL_data_grammar_aSb_eps;
// 25 nonterminals S..S24, terms a=0, b=1; 26 rules (see the .c file).
extern const LG_CFL_grammar_wcnf LG_CFL_data_grammar_complex;
// A -> a (index 0); A -> b (index 1). Terms: a=0, b=1. Nonterm: A=0.
extern const LG_CFL_grammar_wcnf LG_CFL_data_grammar_two_term_rules;
// Convergence "nasty" grammar: 11 nonterminals (X=0, D=1, C1..C5=2..6,
// B1=7, B2=8, B4=9, B8=10), term a=0; 12 rules (see the .c file).
extern const LG_CFL_grammar_wcnf LG_CFL_data_grammar_conv_nasty;
// A -> a | b | c; S -> AA. Terms: a=0, b=1, c=2. Nonterms: A=0, S=1.
extern const LG_CFL_grammar_wcnf LG_CFL_data_grammar_conv_three_term_rules;
// A -> a; A -> b (both index 0). Terms: a=0, b=1. Nonterm: A=0.
extern const LG_CFL_grammar_wcnf LG_CFL_data_grammar_conv_two_term_rules;

//------------------------------------------------------------------------------
// EWCNF grammars (jointly numbered symbols)
//------------------------------------------------------------------------------

// aSb, nonterms first: S=0, A=1, B=2, C=3; a=4, b=5.
extern const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_aSb_ewcnf;
// S -> SS | a | eps: S=0; a=1.
extern const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_aS_ewcnf;
// complex, nonterms first: S..S24 = 0..24; a=25, b=26.
extern const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_complex_ewcnf;
// S -> A; A -> a; A -> a S: S=0, A=1; a=2, b=3.
extern const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_unit_ewcnf;
// S -> A_i b_i (indexed); A_i -> a_i (indexed): S=0, A_0=1, A_1=2;
// a_0=3, a_1=4, b_0=5, b_1=6.
extern const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_indexed_ewcnf;
// S_i -> a b_i (indexed): a=0, b_0=1, b_1=2; S_0=3, S_1=4.
extern const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_reach_adv_indexed_ewcnf;
// S_i -> a_i b_i (indexed): a_0=0, a_1=1, b_0=2, b_1=3; S_0=4, S_1=5.
extern const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_reach_adv_indexed2_ewcnf;
// S_i -> a_i (indexed): a_0=0, a_1=1; S_0=2, S_1=3.
extern const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_reach_adv_indexed_simple_ewcnf;
// S_0 -> a_0; S_1 -> a_1 (the exploded form of the previous): a_0=0, a_1=1;
// S_0=2, S_1=3.
extern const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_reach_adv_indexed_exploded_ewcnf;
// S_0 -> a b; S_1 -> b a: S_0=0, S_1=1; a=2, b=3.
extern const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_reach_adv_nonterm_only_ewcnf;
// S -> a b | a T; T -> S b; C -> b a: S=0, x=1, a=2, y=3, b=4, T=5, z=6,
// C=7 (x, y, z are unused symbols).
extern const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_reach_adv_unused_ewcnf;
// S_i -> a b_i (indexed): a=0, b_0=1, b_1=2, S_0=3, S_1=4, u_0=5, u_1=6,
// u_2=7, v=8 (u_*, v unused).
extern const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_reach_adv_unused_indexed_ewcnf;
// S -> C_i D_i (indexed); C_i -> [_i (indexed); D_i -> ]_i (indexed); and,
// LAST so that a smaller rules_count omits it: X -> [_0. Symbols: S=0,
// C_0=1, C_1=2, D_0=3, D_1=4, X=5; [_0=6, [_1=7, ]_0=8, ]_1=9.
extern const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_reach_adv_mixed_indexed_ewcnf;
// S -> A B: S=0, A=1, B=2.
extern const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_reach_adv_alloc_fail_ewcnf;
// A -> a; A -> b: a=0, b=1; A=2 (nonterminal AFTER the terminals).
extern const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_allpaths_adv_two_term_rules_ewcnf;

//------------------------------------------------------------------------------
// RSMs (test_CFL_reachability_RSM.c)
//------------------------------------------------------------------------------

// S -> a S b | a b: Q=4; a: 0->1; b: 1->3, 2->3; S: 1->2; start 0; final {3}.
extern const LG_CFL_rsm LG_CFL_data_rsm_aSb_ab;
// S -> a S b | c: Q=4; a: 0->1; b: 2->3; c: 0->3; S: 1->2; start 0;
// final {3}.
extern const LG_CFL_rsm LG_CFL_data_rsm_aSb_c;
// S -> X | Y | S X | S Y; X -> a S b | a b; Y -> c S d | c d: Q=11,
// 4 terminals, 3 nonterminals (see the .c file).
extern const LG_CFL_rsm LG_CFL_data_rsm_complex;
// Expanded c_alias RSM (S and V boxes in disjoint state ranges): Q=8,
// terminals d_r=0, d=1, a=2, a_r=3; nonterminals S=0, V=1 (see the .c file).
extern const LG_CFL_rsm LG_CFL_data_rsm_c_alias_big;
// S -> a S b | a b with a third, unused terminal c (terminal_count = 3).
extern const LG_CFL_rsm LG_CFL_data_rsm_aSb_unused;
// S -> a : a single terminal transition 0 -> 1; final {1}.
extern const LG_CFL_rsm LG_CFL_data_rsm_single;
// S -> a b : transitions a: 0->1, b: 1->2; final {2}; no branching state.
extern const LG_CFL_rsm LG_CFL_data_rsm_ab;
// S -> a b d | c c d : a, c: 0->{1,2}; b: 1->3; c: 2->3; d: 3->4; final {4}.
// Batch mode builds one forward family (anchor 0) and one dual family
// (anchor 3).
extern const LG_CFL_rsm LG_CFL_data_rsm_dual;
// S -> a c | a d | b e | b f : states 0, 1, 2 each have two outgoing
// transitions; final {3, 4}.
extern const LG_CFL_rsm LG_CFL_data_rsm_tie;
// S -> a c | b d : a, b: 0->{1,2}; c: 1->3; d: 2->3; final {3}.
extern const LG_CFL_rsm LG_CFL_data_rsm_empty_prod;
// S -> a c | a d | a e | b : a, b: 0->{1,2}; c, d, e: 1->{3,4,5}; final {3,4,5}.
// State 0 has degree 2 and state 1 has degree 3, so batch mode produces two
// forward candidates with different degrees (see the .c file).
extern const LG_CFL_rsm LG_CFL_data_rsm_deg;

//------------------------------------------------------------------------------
// AllPaths / AllPaths_adv test fixtures (test_CFL_AllPaths.c,
// test_CFL_AllPaths_advanced.c)
//------------------------------------------------------------------------------

// A two-edge line 0 -a-> 1 -b-> 2 (see the .c file).
extern const LG_CFL_graph LG_CFL_data_graph_ab_line;

// Multi-witness graph for the abcd grammar: nine components engineered so
// the two binary rules contribute different numbers of split vertices to the
// same S pair (see the .c file for the expected S values).
extern const LG_CFL_graph LG_CFL_data_graph_multi_witness;
// S -> AB | CD, A -> a, B -> b, C -> c, D -> d (WCNF; a=0..d=3, S=0..D=4).
extern const LG_CFL_grammar_wcnf LG_CFL_data_grammar_abcd;
// The same grammar in EWCNF (nonterminals first: S=0..D=4, a=5..d=8).
extern const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_abcd_ewcnf;
// Two disjoint "a then b" lines for the indexed grammar (see the .c file).
extern const LG_CFL_graph LG_CFL_data_graph_indexed;
// A -> A a_i, B -> b_i A (indexed), A -> c: A=0, B=1, a_2=2, a_3=3, b_4=4,
// b_5=5, c=6. Only index instance 0 has edges (see the .c file).
extern const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_allpaths_adv_empty_indexed_ewcnf;
// 3 vertices, 5 labels: a_2: 1->2; b_4: 2->0; c: 0->1; a_3, b_5 empty.
extern const LG_CFL_graph LG_CFL_data_graph_allpaths_adv_empty_indexed;

//------------------------------------------------------------------------------
// Kron test fixtures (test_CFL_AllPaths_Kronecker.c)
//------------------------------------------------------------------------------

// The documented LAGraph_CFL_reachability example: 6 vertices, a=0, b=1. With
// the aSb grammar the expected outputs[S] is {(0, 3), (0, 4), (1, 2), (1, 3)}.
extern const LG_CFL_graph LG_CFL_data_graph_reach_example;
// S -> a* : one state that is both start and final, with an a-self-loop.
extern const LG_CFL_rsm LG_CFL_data_rsm_astar;
// S -> eps : only the empty word is accepted (start state is final, no
// productive transition).
extern const LG_CFL_rsm LG_CFL_data_rsm_epsilon;

#endif
