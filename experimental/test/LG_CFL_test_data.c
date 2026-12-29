//------------------------------------------------------------------------------
// LG_CFL_test_data.c: shared test-data database for the CFL-r (CFPQ) tests
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

#include "LG_CFL_test_data.h"

//------------------------------------------------------------------------------
// CFG_bench ground-truth data
//------------------------------------------------------------------------------

// The C alias-analysis call graph from CFG_bench
// (data/graphs/c_alias_analysis/wc.g): 332 vertices, 4 labels
// (a=0, a_r=1, d=2, d_r=3), 538 edges.
static const LG_CFL_edge LG_CFL_data_wc_g_edges[] = {


    {0, 1, 0},
    {1, 0, 1},
    {2, 2, 0},
    {2, 2, 1},
    {5, 6, 0},
    {6, 5, 1},
    {7, 8, 0},
    {8, 7, 1},
    {16, 19, 0},
    {19, 16, 1},
    {20, 21, 0},
    {21, 20, 1},
    {24, 25, 0},
    {25, 24, 1},
    {34, 35, 0},
    {35, 34, 1},
    {36, 18, 0},
    {18, 36, 1},
    {38, 39, 0},
    {39, 38, 1},
    {0, 36, 0},
    {36, 0, 1},
    {51, 52, 0},
    {52, 51, 1},
    {53, 54, 0},
    {54, 53, 1},
    {55, 56, 0},
    {56, 55, 1},
    {57, 58, 0},
    {58, 57, 1},
    {65, 66, 0},
    {66, 65, 1},
    {73, 74, 0},
    {74, 73, 1},
    {73, 2, 0},
    {2, 73, 1},
    {87, 87, 0},
    {87, 87, 1},
    {90, 91, 0},
    {91, 90, 1},
    {87, 91, 0},
    {91, 87, 1},
    {97, 98, 0},
    {98, 97, 1},
    {23, 43, 0},
    {43, 23, 1},
    {20, 2, 0},
    {2, 20, 1},
    {106, 107, 0},
    {107, 106, 1},
    {6, 90, 0},
    {90, 6, 1},
    {108, 33, 0},
    {33, 108, 1},
    {114, 65, 0},
    {65, 114, 1},
    {119, 65, 0},
    {65, 119, 1},
    {124, 125, 0},
    {125, 124, 1},
    {4, 39, 0},
    {39, 4, 1},
    {131, 33, 0},
    {33, 131, 1},
    {98, 132, 0},
    {132, 98, 1},
    {66, 66, 0},
    {66, 66, 1},
    {135, 136, 0},
    {136, 135, 1},
    {8, 66, 0},
    {66, 8, 1},
    {148, 8, 0},
    {8, 148, 1},
    {16, 149, 0},
    {149, 16, 1},
    {55, 18, 0},
    {18, 55, 1},
    {165, 166, 0},
    {166, 165, 1},
    {39, 48, 0},
    {48, 39, 1},
    {112, 106, 0},
    {106, 112, 1},
    {177, 178, 0},
    {178, 177, 1},
    {183, 184, 0},
    {184, 183, 1},
    {191, 52, 0},
    {52, 191, 1},
    {55, 36, 0},
    {36, 55, 1},
    {58, 57, 0},
    {57, 58, 1},
    {196, 87, 0},
    {87, 196, 1},
    {68, 197, 0},
    {197, 68, 1},
    {211, 66, 0},
    {66, 211, 1},
    {212, 18, 0},
    {18, 212, 1},
    {124, 122, 0},
    {122, 124, 1},
    {217, 52, 0},
    {52, 217, 1},
    {24, 87, 0},
    {87, 24, 1},
    {218, 219, 0},
    {219, 218, 1},
    {220, 52, 0},
    {52, 220, 1},
    {188, 122, 0},
    {122, 188, 1},
    {226, 91, 0},
    {91, 226, 1},
    {87, 25, 0},
    {25, 87, 1},
    {2, 74, 0},
    {74, 2, 1},
    {124, 232, 0},
    {232, 124, 1},
    {16, 71, 0},
    {71, 16, 1},
    {76, 29, 0},
    {29, 76, 1},
    {235, 168, 0},
    {168, 235, 1},
    {29, 76, 0},
    {76, 29, 1},
    {66, 237, 0},
    {237, 66, 1},
    {238, 52, 0},
    {52, 238, 1},
    {249, 194, 0},
    {194, 249, 1},
    {212, 36, 0},
    {36, 212, 1},
    {84, 39, 0},
    {39, 84, 1},
    {25, 87, 0},
    {87, 25, 1},
    {250, 154, 0},
    {154, 250, 1},
    {252, 82, 0},
    {82, 252, 1},
    {254, 24, 0},
    {24, 254, 1},
    {33, 200, 0},
    {200, 33, 1},
    {18, 18, 0},
    {18, 18, 1},
    {261, 106, 0},
    {106, 261, 1},
    {262, 219, 0},
    {219, 262, 1},
    {265, 39, 0},
    {39, 265, 1},
    {270, 52, 0},
    {52, 270, 1},
    {273, 39, 0},
    {39, 273, 1},
    {112, 107, 0},
    {107, 112, 1},
    {277, 12, 0},
    {12, 277, 1},
    {66, 211, 0},
    {211, 66, 1},
    {6, 91, 0},
    {91, 6, 1},
    {279, 112, 0},
    {112, 279, 1},
    {74, 2, 0},
    {2, 74, 1},
    {282, 39, 0},
    {39, 282, 1},
    {283, 284, 0},
    {284, 283, 1},
    {219, 287, 0},
    {287, 219, 1},
    {168, 235, 0},
    {235, 168, 1},
    {132, 87, 0},
    {87, 132, 1},
    {18, 36, 0},
    {36, 18, 1},
    {208, 144, 0},
    {144, 208, 1},
    {299, 146, 0},
    {146, 299, 1},
    {170, 39, 0},
    {39, 170, 1},
    {91, 91, 0},
    {91, 91, 1},
    {302, 65, 0},
    {65, 302, 1},
    {306, 225, 0},
    {225, 306, 1},
    {308, 309, 0},
    {309, 308, 1},
    {106, 106, 0},
    {106, 106, 1},
    {237, 66, 0},
    {66, 237, 1},
    {211, 237, 0},
    {237, 211, 1},
    {46, 63, 0},
    {63, 46, 1},
    {304, 16, 0},
    {16, 304, 1},
    {314, 309, 0},
    {309, 314, 1},
    {107, 106, 0},
    {106, 107, 1},
    {316, 73, 0},
    {73, 316, 1},
    {91, 90, 0},
    {90, 91, 1},
    {319, 1, 0},
    {1, 319, 1},
    {57, 57, 0},
    {57, 57, 1},
    {323, 52, 0},
    {52, 323, 1},
    {0, 18, 0},
    {18, 0, 1},
    {3, 4, 2},
    {4, 3, 3},
    {9, 10, 2},
    {10, 9, 3},
    {11, 12, 2},
    {12, 11, 3},
    {13, 14, 2},
    {14, 13, 3},
    {15, 16, 2},
    {16, 15, 3},
    {17, 18, 2},
    {18, 17, 3},
    {22, 23, 2},
    {23, 22, 3},
    {26, 27, 2},
    {27, 26, 3},
    {28, 29, 2},
    {29, 28, 3},
    {30, 31, 2},
    {31, 30, 3},
    {32, 33, 2},
    {33, 32, 3},
    {37, 1, 2},
    {1, 37, 3},
    {40, 41, 2},
    {41, 40, 3},
    {42, 43, 2},
    {43, 42, 3},
    {44, 45, 2},
    {45, 44, 3},
    {10, 46, 2},
    {46, 10, 3},
    {47, 48, 2},
    {48, 47, 3},
    {49, 50, 2},
    {50, 49, 3},
    {59, 60, 2},
    {60, 59, 3},
    {61, 53, 2},
    {53, 61, 3},
    {62, 63, 2},
    {63, 62, 3},
    {60, 64, 2},
    {64, 60, 3},
    {67, 68, 2},
    {68, 67, 3},
    {69, 58, 2},
    {58, 69, 3},
    {70, 71, 2},
    {71, 70, 3},
    {72, 66, 2},
    {66, 72, 3},
    {75, 76, 2},
    {76, 75, 3},
    {77, 78, 2},
    {78, 77, 3},
    {79, 80, 2},
    {80, 79, 3},
    {81, 82, 2},
    {82, 81, 3},
    {83, 84, 2},
    {84, 83, 3},
    {85, 86, 2},
    {86, 85, 3},
    {88, 89, 2},
    {89, 88, 3},
    {92, 93, 2},
    {93, 92, 3},
    {94, 95, 2},
    {95, 94, 3},
    {96, 52, 2},
    {52, 96, 3},
    {99, 100, 2},
    {100, 99, 3},
    {101, 102, 2},
    {102, 101, 3},
    {103, 104, 2},
    {104, 103, 3},
    {105, 57, 2},
    {57, 105, 3},
    {109, 110, 2},
    {110, 109, 3},
    {111, 112, 2},
    {112, 111, 3},
    {113, 6, 2},
    {6, 113, 3},
    {115, 116, 2},
    {116, 115, 3},
    {117, 118, 2},
    {118, 117, 3},
    {43, 55, 2},
    {55, 43, 3},
    {120, 38, 2},
    {38, 120, 3},
    {121, 122, 2},
    {122, 121, 3},
    {123, 19, 2},
    {19, 123, 3},
    {126, 127, 2},
    {127, 126, 3},
    {128, 129, 2},
    {129, 128, 3},
    {80, 130, 2},
    {130, 80, 3},
    {133, 134, 2},
    {134, 133, 3},
    {137, 138, 2},
    {138, 137, 3},
    {139, 140, 2},
    {140, 139, 3},
    {141, 142, 2},
    {142, 141, 3},
    {143, 144, 2},
    {144, 143, 3},
    {145, 146, 2},
    {146, 145, 3},
    {147, 8, 2},
    {8, 147, 3},
    {150, 35, 2},
    {35, 150, 3},
    {151, 152, 2},
    {152, 151, 3},
    {153, 154, 2},
    {154, 153, 3},
    {155, 156, 2},
    {156, 155, 3},
    {157, 158, 2},
    {158, 157, 3},
    {159, 160, 2},
    {160, 159, 3},
    {161, 149, 2},
    {149, 161, 3},
    {162, 54, 2},
    {54, 162, 3},
    {163, 164, 2},
    {164, 163, 3},
    {167, 168, 2},
    {168, 167, 3},
    {169, 170, 2},
    {170, 169, 3},
    {171, 39, 2},
    {39, 171, 3},
    {172, 107, 2},
    {107, 172, 3},
    {173, 174, 2},
    {174, 173, 3},
    {175, 176, 2},
    {176, 175, 3},
    {179, 180, 2},
    {180, 179, 3},
    {181, 166, 2},
    {166, 181, 3},
    {156, 182, 2},
    {182, 156, 3},
    {158, 185, 2},
    {185, 158, 3},
    {186, 65, 2},
    {65, 186, 3},
    {187, 188, 2},
    {188, 187, 3},
    {189, 190, 2},
    {190, 189, 3},
    {192, 135, 2},
    {135, 192, 3},
    {193, 194, 2},
    {194, 193, 3},
    {195, 34, 2},
    {34, 195, 3},
    {198, 125, 2},
    {125, 198, 3},
    {199, 200, 2},
    {200, 199, 3},
    {201, 90, 2},
    {90, 201, 3},
    {202, 91, 2},
    {91, 202, 3},
    {203, 204, 2},
    {204, 203, 3},
    {160, 205, 2},
    {205, 160, 3},
    {206, 21, 2},
    {21, 206, 3},
    {207, 208, 2},
    {208, 207, 3},
    {209, 210, 2},
    {210, 209, 3},
    {213, 214, 2},
    {214, 213, 3},
    {215, 216, 2},
    {216, 215, 3},
    {221, 222, 2},
    {222, 221, 3},
    {223, 177, 2},
    {177, 223, 3},
    {224, 225, 2},
    {225, 224, 3},
    {227, 228, 2},
    {228, 227, 3},
    {229, 36, 2},
    {36, 229, 3},
    {230, 189, 2},
    {189, 230, 3},
    {231, 87, 2},
    {87, 231, 3},
    {233, 234, 2},
    {234, 233, 3},
    {236, 74, 2},
    {74, 236, 3},
    {239, 240, 2},
    {240, 239, 3},
    {241, 242, 2},
    {242, 241, 3},
    {243, 244, 2},
    {244, 243, 3},
    {245, 2, 2},
    {2, 245, 3},
    {246, 247, 2},
    {247, 246, 3},
    {248, 178, 2},
    {178, 248, 3},
    {251, 132, 2},
    {132, 251, 3},
    {253, 211, 2},
    {211, 253, 3},
    {255, 256, 2},
    {256, 255, 3},
    {257, 250, 2},
    {250, 257, 3},
    {258, 106, 2},
    {106, 258, 3},
    {259, 232, 2},
    {232, 259, 3},
    {260, 212, 2},
    {212, 260, 3},
    {125, 249, 2},
    {249, 125, 3},
    {263, 264, 2},
    {264, 263, 3},
    {266, 267, 2},
    {267, 266, 3},
    {268, 98, 2},
    {98, 268, 3},
    {269, 94, 2},
    {94, 269, 3},
    {271, 272, 2},
    {272, 271, 3},
    {204, 274, 2},
    {274, 204, 3},
    {275, 276, 2},
    {276, 275, 3},
    {278, 263, 2},
    {263, 278, 3},
    {280, 281, 2},
    {281, 280, 3},
    {285, 286, 2},
    {286, 285, 3},
    {288, 219, 2},
    {219, 288, 3},
    {289, 136, 2},
    {136, 289, 3},
    {290, 197, 2},
    {197, 290, 3},
    {291, 235, 2},
    {235, 291, 3},
    {292, 56, 2},
    {56, 292, 3},
    {293, 294, 2},
    {294, 293, 3},
    {295, 287, 2},
    {287, 295, 3},
    {296, 297, 2},
    {297, 296, 3},
    {298, 278, 2},
    {278, 298, 3},
    {300, 301, 2},
    {301, 300, 3},
    {303, 304, 2},
    {304, 303, 3},
    {305, 184, 2},
    {184, 305, 3},
    {182, 307, 2},
    {307, 182, 3},
    {310, 299, 2},
    {299, 310, 3},
    {311, 309, 2},
    {309, 311, 3},
    {240, 312, 2},
    {312, 240, 3},
    {313, 237, 2},
    {237, 313, 3},
    {315, 283, 2},
    {283, 315, 3},
    {317, 73, 2},
    {73, 317, 3},
    {318, 308, 2},
    {308, 318, 3},
    {320, 284, 2},
    {284, 320, 3},
    {18, 321, 2},
    {321, 18, 3},
    {322, 24, 2},
    {24, 322, 3},
    {324, 325, 2},
    {325, 324, 3},
    {326, 327, 2},
    {327, 326, 3},
    {328, 25, 2},
    {25, 328, 3},
    {329, 330, 2},
    {330, 329, 3},
    {331, 271, 2},
    {271, 331, 3},


};

const LG_CFL_graph LG_CFL_data_wc_g = {
    .n = 332,
    .n_labels = 4,
    .edges = LG_CFL_data_wc_g_edges,
    .n_edges = sizeof(LG_CFL_data_wc_g_edges) / sizeof(LG_CFL_data_wc_g_edges[0]),
};

//------------------------------------------------------------------------------
// c_alias (CFG_bench): strict-WCNF grammar
//------------------------------------------------------------------------------

static const LAGraph_rule_WCNF LG_CFL_data_c_alias_rules[] = {
    {4, 16, 11, 0},   // S      -> NT_d_r V_d
    {5, -1, -1, 0},   // V1     -> eps
    {6, 13, 7, 0},    // V3     -> NT_a V2_V3
    {7, 8, 6, 0},     // V2_V3  -> V2 V3
    {8, 4, 12, 0},    // V2     -> S EPS
    {9, 14, 5, 0},    // a_r_V1 -> NT_a_r V1
    {10, 5, 7, 0},    // V      -> V1 V2_V3
    {6, -1, -1, 0},   // V3     -> eps
    {8, -1, -1, 0},   // V2     -> eps
    {11, 10, 15, 0},  // V_d    -> V NT_d
    {5, 8, 9, 0},     // V1     -> V2 a_r_V1
    {12, -1, -1, 0},  // EPS    -> eps
    {13, 0, -1, 0},   // NT_a   -> a
    {14, 1, -1, 0},   // NT_a_r -> a_r
    {15, 2, -1, 0},   // NT_d   -> d
    {16, 3, -1, 0},   // NT_d_r -> d_r
};

const LG_CFL_grammar_wcnf LG_CFL_data_c_alias_wcnf = {
    .terms_count = 4,
    .nonterms_count = 13,
    .rules = LG_CFL_data_c_alias_rules,
    .rules_count = sizeof(LG_CFL_data_c_alias_rules) / sizeof(LG_CFL_data_c_alias_rules[0]),
};

//------------------------------------------------------------------------------
// c_alias (CFG_bench): RSM
//------------------------------------------------------------------------------

// Terminal order matches LG_CFL_data_wc_g's label order: a=0, a_r=1, d=2,
// d_r=3 (an RSM's terminal indices must match the label indices of the graph
// it is run against). State indices are GLOBAL: box S occupies states 0..3,
// box V states 4..7.
static const LG_CFL_rsm_transition LG_CFL_data_c_alias_rsm_tr[] = {
    // box S (nt 0): start 0, final {3}
    {0, 3, 0, 1},  // 0 --d_r--> 1
    {1, 1, 1, 2},  // 1 --V--> 2
    {0, 2, 2, 3},  // 2 --d--> 3
    // box V (nt 1): start 4, final {4,5,6,7}
    {0, 0, 4, 6},  // 0 --a--> 2
    {0, 1, 4, 4},  // 0 --a_r--> 0
    {1, 0, 4, 5},  // 0 --S--> 1
    {0, 1, 5, 4},  // 1 --a_r--> 0
    {0, 0, 5, 6},  // 1 --a--> 2
    {0, 0, 6, 6},  // 2 --a--> 2
    {1, 0, 6, 7},  // 2 --S--> 3
    {0, 0, 7, 6},  // 3 --a--> 2
};

static const GrB_Index LG_CFL_data_c_alias_rsm_start[] = {0, 4};
static const uint64_t LG_CFL_data_c_alias_rsm_final[] = {1u << 3, 0xFu << 4};

const LG_CFL_rsm LG_CFL_data_c_alias_rsm = {
    .state_count = 8,
    .terminal_count = 4,
    .nonterminal_count = 2,
    .start_nonterminal = 0,
    .transitions = LG_CFL_data_c_alias_rsm_tr,
    .n_transitions = sizeof(LG_CFL_data_c_alias_rsm_tr) / sizeof(LG_CFL_data_c_alias_rsm_tr[0]),
    .start_states = LG_CFL_data_c_alias_rsm_start,
    .final_masks = LG_CFL_data_c_alias_rsm_final,
};

//------------------------------------------------------------------------------
// aa (CFG_bench): strict-WCNF grammar
//------------------------------------------------------------------------------

static const LAGraph_rule_WCNF LG_CFL_data_aa_rules[] = {
    {3, 3, 4, 0},    // A         -> A B
    {3, 3, 6, 0},    // A         -> A NT_a
    {4, 7, 5, 0},    // B         -> NT_call_i AR_i
    {5, 3, 8, 0},    // AR_i      -> A NT_ret_i
    {6, 0, -1, 0},   // NT_a      -> a
    {7, 1, -1, 0},   // NT_call_i -> call_i
    {8, 2, -1, 0},   // NT_ret_i  -> ret_i
};

const LG_CFL_grammar_wcnf LG_CFL_data_aa_wcnf = {
    .terms_count = 3,
    .nonterms_count = 6,
    .rules = LG_CFL_data_aa_rules,
    .rules_count = sizeof(LG_CFL_data_aa_rules) / sizeof(LG_CFL_data_aa_rules[0]),
};

//------------------------------------------------------------------------------
// aa (CFG_bench): RSM
//------------------------------------------------------------------------------

static const LG_CFL_rsm_transition LG_CFL_data_aa_rsm_tr[] = {
    {0, 0, 0, 0},  // 0   --a--> 0
    {0, 1, 0, 1},  // 0   --call_i--> p_i
    {1, 0, 1, 2},  // p_i --A--> q_i
    {0, 2, 2, 0},  // q_i --ret_i--> 0
};

static const GrB_Index LG_CFL_data_aa_rsm_start[] = {0};
static const uint64_t LG_CFL_data_aa_rsm_final[] = {1u << 0};

const LG_CFL_rsm LG_CFL_data_aa_rsm = {
    .state_count = 3,
    .terminal_count = 3,
    .nonterminal_count = 1,
    .start_nonterminal = 0,
    .transitions = LG_CFL_data_aa_rsm_tr,
    .n_transitions = sizeof(LG_CFL_data_aa_rsm_tr) / sizeof(LG_CFL_data_aa_rsm_tr[0]),
    .start_states = LG_CFL_data_aa_rsm_start,
    .final_masks = LG_CFL_data_aa_rsm_final,
};

//------------------------------------------------------------------------------
// java_points_to (CFG_bench): strict-WCNF grammar
//------------------------------------------------------------------------------

static const LAGraph_rule_WCNF LG_CFL_data_java_pto_rules[] = {
    {10, 11, 21, 0},  // PT            -> PTh NT_alloc
    {11, 22, 11, 0},  // PTh           -> NT_assign PTh
    {12, 23, 13, 0},  // FT            -> NT_alloc_r FTh
    {13, 24, 13, 0},  // FTh           -> NT_assign_r FTh
    {14, 10, 12, 0},  // Al            -> PT FT
    {10, 0, -1, 0},   // PT            -> alloc
    {12, 2, -1, 0},   // FT            -> alloc_r
    {11, 1, -1, 0},   // PTh           -> assign
    {13, 3, -1, 0},   // FTh           -> assign_r
    {11, 25, 15, 0},  // PTh           -> NT_load_i Al_st_PTh_i
    {13, 26, 16, 0},  // FTh           -> NT_store_r_i Al_ld_r_FTh_i
    {15, 14, 27, 0},  // Al_st_PTh_i   -> Al NT_st_PTh_i
    {16, 14, 28, 0},  // Al_ld_r_FTh_i -> Al NT_ld_r_FTh_i
    {17, 29, 10, 0},  // st_PTh_i      -> NT_store_i PT
    {18, 30, 13, 0},  // ld_r_FTh_i    -> NT_load_r_i FTh
    {11, 25, 19, 0},  // PTh           -> NT_load_i Al_store_i
    {19, 14, 29, 0},  // Al_store_i    -> Al NT_store_i
    {13, 26, 20, 0},  // FTh           -> NT_store_r_i Al_load_r_i
    {20, 14, 30, 0},  // Al_load_r_i   -> Al NT_load_r_i
    {21, 0, -1, 0},   // NT_alloc      -> alloc
    {22, 1, -1, 0},   // NT_assign     -> assign
    {23, 2, -1, 0},   // NT_alloc_r    -> alloc_r
    {24, 3, -1, 0},   // NT_assign_r   -> assign_r
    {25, 4, -1, 0},   // NT_load_i     -> load_i
    {26, 5, -1, 0},   // NT_store_r_i  -> store_r_i
    {27, 6, -1, 0},   // NT_st_PTh_i   -> st_PTh_i
    {28, 7, -1, 0},   // NT_ld_r_FTh_i -> ld_r_FTh_i
    {29, 8, -1, 0},   // NT_store_i    -> store_i
    {30, 9, -1, 0},   // NT_load_r_i   -> load_r_i
};

const LG_CFL_grammar_wcnf LG_CFL_data_java_pto_wcnf = {
    .terms_count = 10,
    .nonterms_count = 21,
    .rules = LG_CFL_data_java_pto_rules,
    .rules_count = sizeof(LG_CFL_data_java_pto_rules) / sizeof(LG_CFL_data_java_pto_rules[0]),
};

//------------------------------------------------------------------------------
// java_points_to (CFG_bench): RSM
//------------------------------------------------------------------------------

// State indices are GLOBAL: box PointsTo occupies states 0..3, box FlowsTo
// states 4..7, box Alias states 8..10.
static const LG_CFL_rsm_transition LG_CFL_data_java_pto_rsm_tr[] = {
    // box PointsTo (nt 0): start 0, final {1}
    {0, 0, 0, 0},  // 0   --assign--> 0
    {0, 1, 0, 1},  // 0   --alloc--> 1
    {0, 2, 0, 2},  // 0   --load_i--> p_i
    {1, 2, 2, 3},  // p_i --Alias--> q_i
    {0, 3, 3, 0},  // q_i --store_i--> 0
    // box FlowsTo (nt 1): start 4, final {5}
    {0, 4, 4, 5},  // 0   --alloc_r--> 1
    {0, 5, 5, 6},  // 1   --store_r_i--> p_i
    {1, 2, 6, 7},  // p_i --Alias--> q_i
    {0, 6, 7, 5},  // q_i --load_r_i--> 1
    {0, 7, 5, 5},  // 1   --assign_r--> 1
    // box Alias (nt 2): start 8, final {10}
    {1, 0, 8, 9},  // 0 --PointsTo--> 1
    {1, 1, 9, 10}, // 1 --FlowsTo--> 2
};

static const GrB_Index LG_CFL_data_java_pto_rsm_start[] = {0, 4, 8};
static const uint64_t LG_CFL_data_java_pto_rsm_final[] = {1u << 1, 1u << 5, 1u << 10};

const LG_CFL_rsm LG_CFL_data_java_pto_rsm = {
    .state_count = 11,
    .terminal_count = 8,
    .nonterminal_count = 3,
    .start_nonterminal = 0,
    .transitions = LG_CFL_data_java_pto_rsm_tr,
    .n_transitions = sizeof(LG_CFL_data_java_pto_rsm_tr) / sizeof(LG_CFL_data_java_pto_rsm_tr[0]),
    .start_states = LG_CFL_data_java_pto_rsm_start,
    .final_masks = LG_CFL_data_java_pto_rsm_final,
};

//------------------------------------------------------------------------------
// nested_parentheses_subClassOf_type (CFG_bench): strict-WCNF grammar
//------------------------------------------------------------------------------

static const LAGraph_rule_WCNF LG_CFL_data_nested_parens_rules[] = {
    {4, 5, 7, 0},    // S    -> H1 NT_subClassOf
    {4, 8, 7, 0},    // S    -> NT_subClassOf_r NT_subClassOf
    {4, 6, 9, 0},    // S    -> H4 NT_type
    {4, 10, 9, 0},   // S    -> NT_type_r NT_type
    {5, 8, 4, 0},    // H1   -> NT_subClassOf_r S
    {6, 10, 4, 0},   // H4   -> NT_type_r S
    {7, 0, -1, 0},   // NT_subClassOf   -> subClassOf
    {8, 1, -1, 0},   // NT_subClassOf_r -> subClassOf_r
    {9, 2, -1, 0},   // NT_type         -> type
    {10, 3, -1, 0},  // NT_type_r       -> type_r
};

const LG_CFL_grammar_wcnf LG_CFL_data_nested_parens_wcnf = {
    .terms_count = 4,
    .nonterms_count = 7,
    .rules = LG_CFL_data_nested_parens_rules,
    .rules_count = sizeof(LG_CFL_data_nested_parens_rules) / sizeof(LG_CFL_data_nested_parens_rules[0]),
};

//------------------------------------------------------------------------------
// nested_parentheses_subClassOf_type (CFG_bench): RSM
//------------------------------------------------------------------------------

static const LG_CFL_rsm_transition LG_CFL_data_nested_parens_rsm_tr[] = {
    {0, 0, 0, 1},  // 0 --type_r--> 1
    {0, 1, 1, 2},  // 1 --type--> 2
    {0, 2, 0, 3},  // 0 --subClassOf_r--> 3
    {0, 3, 3, 2},  // 3 --subClassOf--> 2
    {1, 0, 3, 5},  // 3 --S--> 5
    {0, 3, 5, 2},  // 5 --subClassOf--> 2
    {1, 0, 1, 4},  // 1 --S--> 4
    {0, 1, 4, 2},  // 4 --type--> 2
};

static const GrB_Index LG_CFL_data_nested_parens_rsm_start[] = {0};
static const uint64_t LG_CFL_data_nested_parens_rsm_final[] = {1u << 2};

const LG_CFL_rsm LG_CFL_data_nested_parens_rsm = {
    .state_count = 6,
    .terminal_count = 4,
    .nonterminal_count = 1,
    .start_nonterminal = 0,
    .transitions = LG_CFL_data_nested_parens_rsm_tr,
    .n_transitions = sizeof(LG_CFL_data_nested_parens_rsm_tr) / sizeof(LG_CFL_data_nested_parens_rsm_tr[0]),
    .start_states = LG_CFL_data_nested_parens_rsm_start,
    .final_masks = LG_CFL_data_nested_parens_rsm_final,
};

//------------------------------------------------------------------------------
// vf (CFG_bench): strict-WCNF grammar
//------------------------------------------------------------------------------

static const LAGraph_rule_WCNF LG_CFL_data_vf_rules[] = {
    {6, 7, 13, 0},    // M    -> DV NT_d
    {7, 14, 8, 0},    // DV   -> NT_d_r V
    {8, 11, 8, 0},    // V    -> A_r V
    {8, 8, 10, 0},    // V    -> V A
    {8, 9, 15, 0},    // V    -> FV_i NT_f_i
    {8, 6, 12, 0},    // V    -> M EPS
    {8, -1, -1, 0},   // V    -> eps
    {9, 16, 8, 0},    // FV_i -> NT_f_r_i V
    {10, 17, 6, 0},   // A    -> NT_a M
    {10, 4, -1, 0},   // A    -> a
    {10, -1, -1, 0},  // A    -> eps
    {11, 6, 18, 0},   // A_r  -> M NT_a_r
    {11, 5, -1, 0},   // A_r  -> a_r
    {11, -1, -1, 0},  // A_r  -> eps
    {12, -1, -1, 0},  // EPS  -> eps
    {13, 0, -1, 0},   // NT_d     -> d
    {14, 1, -1, 0},   // NT_d_r   -> d_r
    {15, 2, -1, 0},   // NT_f_i   -> f_i
    {16, 3, -1, 0},   // NT_f_r_i -> f_r_i
    {17, 4, -1, 0},   // NT_a     -> a
    {18, 5, -1, 0},   // NT_a_r   -> a_r
};

const LG_CFL_grammar_wcnf LG_CFL_data_vf_wcnf = {
    .terms_count = 6,
    .nonterms_count = 13,
    .rules = LG_CFL_data_vf_rules,
    .rules_count = sizeof(LG_CFL_data_vf_rules) / sizeof(LG_CFL_data_vf_rules[0]),
};

//------------------------------------------------------------------------------
// vf (CFG_bench): RSM
//------------------------------------------------------------------------------

// State indices are GLOBAL: box M occupies states 0..3, box V states 4..11
// (local states 0,1,2,3,4,5,p_i,q_i map to 4,5,6,7,8,9,10,11).
static const LG_CFL_rsm_transition LG_CFL_data_vf_rsm_tr[] = {
    // box M (nt 0): start 0, final {3}
    {0, 0, 0, 1},  // 0 --d_r--> 1
    {1, 1, 1, 2},  // 1 --V--> 2
    {0, 1, 2, 3},  // 2 --d--> 3
    // box V (nt 1): start 4, final {4,5,6,7,8}
    {1, 1, 4, 5},  // 0   --V--> 1
    {1, 0, 4, 8},  // 0   --M--> 4
    {0, 2, 4, 9},  // 0   --a_r--> 5
    {0, 2, 8, 9},  // 4   --a_r--> 5
    {1, 1, 9, 5},  // 5   --V--> 1
    {0, 3, 5, 6},  // 1   --a--> 2
    {1, 0, 6, 7},  // 2   --M--> 3
    {0, 4, 4, 10}, // 0   --f_r_i--> p_i
    {1, 1, 10, 11}, // p_i --V--> q_i
    {0, 5, 11, 7}, // q_i --f_i--> 3
};

static const GrB_Index LG_CFL_data_vf_rsm_start[] = {0, 4};
static const uint64_t LG_CFL_data_vf_rsm_final[] = {1u << 3, 0xFu << 4};

const LG_CFL_rsm LG_CFL_data_vf_rsm = {
    .state_count = 12,
    .terminal_count = 6,
    .nonterminal_count = 2,
    .start_nonterminal = 1,
    .transitions = LG_CFL_data_vf_rsm_tr,
    .n_transitions = sizeof(LG_CFL_data_vf_rsm_tr) / sizeof(LG_CFL_data_vf_rsm_tr[0]),
    .start_states = LG_CFL_data_vf_rsm_start,
    .final_masks = LG_CFL_data_vf_rsm_final,
};

//------------------------------------------------------------------------------
// Shared WCNF-layout graphs
//------------------------------------------------------------------------------


static const LG_CFL_edge LG_CFL_data_graph_double_cycle_edges[] = {
    {0, 1, 0},
    {1, 2, 0},
    {2, 0, 0},
    {0, 3, 1},
    {3, 0, 1},
};

const LG_CFL_graph LG_CFL_data_graph_double_cycle = {
    .n = 4,
    .n_labels = 2,
    .edges = LG_CFL_data_graph_double_cycle_edges,
    .n_edges = sizeof(LG_CFL_data_graph_double_cycle_edges) / sizeof(LG_CFL_data_graph_double_cycle_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_graph_1_edges[] = {
    {0, 1, 0},
    {1, 2, 0},
    {2, 3, 0},
    {3, 4, 0},
    {3, 5, 1},
    {4, 3, 1},
    {5, 6, 1},
    {6, 7, 1},
};

const LG_CFL_graph LG_CFL_data_graph_1 = {
    .n = 8,
    .n_labels = 2,
    .edges = LG_CFL_data_graph_1_edges,
    .n_edges = sizeof(LG_CFL_data_graph_1_edges) / sizeof(LG_CFL_data_graph_1_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_graph_tree_edges[] = {
    {0, 2, 0},
    {1, 2, 0},
    {3, 5, 0},
    {4, 5, 0},
    {2, 6, 0},
    {5, 6, 0},
    {2, 0, 1},
    {2, 1, 1},
    {5, 3, 1},
    {5, 4, 1},
    {6, 2, 1},
    {6, 5, 1},
};

const LG_CFL_graph LG_CFL_data_graph_tree = {
    .n = 7,
    .n_labels = 2,
    .edges = LG_CFL_data_graph_tree_edges,
    .n_edges = sizeof(LG_CFL_data_graph_tree_edges) / sizeof(LG_CFL_data_graph_tree_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_graph_one_cycle_edges[] = {
    {0, 1, 0},
    {1, 2, 0},
    {2, 0, 0},
};

const LG_CFL_graph LG_CFL_data_graph_one_cycle = {
    .n = 3,
    .n_labels = 1,
    .edges = LG_CFL_data_graph_one_cycle_edges,
    .n_edges = sizeof(LG_CFL_data_graph_one_cycle_edges) / sizeof(LG_CFL_data_graph_one_cycle_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_graph_line_edges[] = {
    {0, 1, 0},
    {1, 2, 0},
    {2, 3, 1},
    {3, 4, 1},
};

const LG_CFL_graph LG_CFL_data_graph_line = {
    .n = 5,
    .n_labels = 2,
    .edges = LG_CFL_data_graph_line_edges,
    .n_edges = sizeof(LG_CFL_data_graph_line_edges) / sizeof(LG_CFL_data_graph_line_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_graph_2_edges[] = {
    {0, 0, 0},
    {0, 1, 1},
    {1, 2, 2},
};

const LG_CFL_graph LG_CFL_data_graph_2 = {
    .n = 3,
    .n_labels = 3,
    .edges = LG_CFL_data_graph_2_edges,
    .n_edges = sizeof(LG_CFL_data_graph_2_edges) / sizeof(LG_CFL_data_graph_2_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_graph_3_edges[] = {
    {0, 1, 0},
    {1, 0, 0},
    {0, 0, 1},
};

const LG_CFL_graph LG_CFL_data_graph_3 = {
    .n = 2,
    .n_labels = 2,
    .edges = LG_CFL_data_graph_3_edges,
    .n_edges = sizeof(LG_CFL_data_graph_3_edges) / sizeof(LG_CFL_data_graph_3_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_graph_4_edges[] = {
    {0, 1, 1},
    {1, 0, 1},
};

const LG_CFL_graph LG_CFL_data_graph_4 = {
    .n = 2,
    .n_labels = 2,
    .edges = LG_CFL_data_graph_4_edges,
    .n_edges = sizeof(LG_CFL_data_graph_4_edges) / sizeof(LG_CFL_data_graph_4_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_graph_two_term_rules_edges[] = {
    {0, 1, 0},
    {1, 0, 1},
};

const LG_CFL_graph LG_CFL_data_graph_two_term_rules = {
    .n = 2,
    .n_labels = 2,
    .edges = LG_CFL_data_graph_two_term_rules_edges,
    .n_edges = sizeof(LG_CFL_data_graph_two_term_rules_edges) / sizeof(LG_CFL_data_graph_two_term_rules_edges[0]),
};


// 6 vertices, 1 label: a: 1->0, 2->0, 3->0, 4->0, 5->0, 1->2, 2->3, 3->4,
// 4->5, 5->1 (the multsrc "whirlpool" graph).
static const LG_CFL_edge LG_CFL_data_graph_whirlpool_edges[] = {
    {1, 0, 0},
    {2, 0, 0},
    {3, 0, 0},
    {4, 0, 0},
    {5, 0, 0},
    {1, 2, 0},
    {2, 3, 0},
    {3, 4, 0},
    {4, 5, 0},
    {5, 1, 0},
};

const LG_CFL_graph LG_CFL_data_graph_whirlpool = {
    .n = 6,
    .n_labels = 1,
    .edges = LG_CFL_data_graph_whirlpool_edges,
    .n_edges = sizeof(LG_CFL_data_graph_whirlpool_edges) / sizeof(LG_CFL_data_graph_whirlpool_edges[0]),
};


// 5 vertices, 1 label: a: 0->1, 0->2, 0->3, 0->4 (the multsrc "allout"
// graph; the original test sets 0->2 twice, which collapses to one edge).
static const LG_CFL_edge LG_CFL_data_graph_allout_edges[] = {
    {0, 1, 0},
    {0, 2, 0},
    {0, 3, 0},
    {0, 4, 0},
};

const LG_CFL_graph LG_CFL_data_graph_allout = {
    .n = 5,
    .n_labels = 1,
    .edges = LG_CFL_data_graph_allout_edges,
    .n_edges = sizeof(LG_CFL_data_graph_allout_edges) / sizeof(LG_CFL_data_graph_allout_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_graph_allout_adv_edges[] = {
    {0, 1, 0},
    {0, 2, 0},
    {0, 3, 0},
    {0, 4, 0},
    {0, 0, 1},
};

const LG_CFL_graph LG_CFL_data_graph_allout_adv = {
    .n = 5,
    .n_labels = 2,
    .edges = LG_CFL_data_graph_allout_adv_edges,
    .n_edges = sizeof(LG_CFL_data_graph_allout_adv_edges) / sizeof(LG_CFL_data_graph_allout_adv_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_graph_empty_edges[] = {

};

const LG_CFL_graph LG_CFL_data_graph_empty = {
    .n = 0,
    .n_labels = 2,
    .edges = LG_CFL_data_graph_empty_edges,
    .n_edges = sizeof(LG_CFL_data_graph_empty_edges) / sizeof(LG_CFL_data_graph_empty_edges[0]),
};

// 11 vertices, 1 label: a: i -> i+1 for i = 0..9 (the convergence "nasty"
// path graph).
static const LG_CFL_edge LG_CFL_data_graph_conv_path_edges[] = {
    {0, 1, 0},
    {1, 2, 0},
    {2, 3, 0},
    {3, 4, 0},
    {4, 5, 0},
    {5, 6, 0},
    {6, 7, 0},
    {7, 8, 0},
    {8, 9, 0},
    {9, 10, 0},
};

const LG_CFL_graph LG_CFL_data_graph_conv_path = {
    .n = 11,
    .n_labels = 1,
    .edges = LG_CFL_data_graph_conv_path_edges,
    .n_edges = sizeof(LG_CFL_data_graph_conv_path_edges) / sizeof(LG_CFL_data_graph_conv_path_edges[0]),
};

// 3 vertices, 3 labels: a: 0->1; b: 1->2; c: 0->2 (the convergence
// three-terminal-rules graph).
static const LG_CFL_edge LG_CFL_data_graph_conv_three_term_rules_edges[] = {
    {0, 1, 0},
    {1, 2, 1},
    {0, 2, 2},
};

const LG_CFL_graph LG_CFL_data_graph_conv_three_term_rules = {
    .n = 3,
    .n_labels = 3,
    .edges = LG_CFL_data_graph_conv_three_term_rules_edges,
    .n_edges = sizeof(LG_CFL_data_graph_conv_three_term_rules_edges) / sizeof(LG_CFL_data_graph_conv_three_term_rules_edges[0]),
};


//------------------------------------------------------------------------------
// RSM test graphs
//------------------------------------------------------------------------------


static const LG_CFL_edge LG_CFL_data_rsm_graph_self_loops_edges[] = {
    {0, 0, 0},
    {0, 1, 0},
    {1, 1, 1},
};

const LG_CFL_graph LG_CFL_data_rsm_graph_self_loops = {
    .n = 2,
    .n_labels = 2,
    .edges = LG_CFL_data_rsm_graph_self_loops_edges,
    .n_edges = sizeof(LG_CFL_data_rsm_graph_self_loops_edges) / sizeof(LG_CFL_data_rsm_graph_self_loops_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_rsm_graph_single_node_edges[] = {
    {0, 0, 0},
    {0, 0, 1},
};

const LG_CFL_graph LG_CFL_data_rsm_graph_single_node = {
    .n = 2,
    .n_labels = 2,
    .edges = LG_CFL_data_rsm_graph_single_node_edges,
    .n_edges = sizeof(LG_CFL_data_rsm_graph_single_node_edges) / sizeof(LG_CFL_data_rsm_graph_single_node_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_rsm_graph_loops_abc_edges[] = {
    {0, 0, 0},
    {0, 0, 1},
    {0, 1, 2},
};

const LG_CFL_graph LG_CFL_data_rsm_graph_loops_abc = {
    .n = 2,
    .n_labels = 3,
    .edges = LG_CFL_data_rsm_graph_loops_abc_edges,
    .n_edges = sizeof(LG_CFL_data_rsm_graph_loops_abc_edges) / sizeof(LG_CFL_data_rsm_graph_loops_abc_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_rsm_graph_loops_abc_1_edges[] = {
    {0, 1, 0},
    {1, 0, 0},
    {2, 3, 1},
    {3, 2, 1},
    {0, 2, 2},
};

const LG_CFL_graph LG_CFL_data_rsm_graph_loops_abc_1 = {
    .n = 4,
    .n_labels = 3,
    .edges = LG_CFL_data_rsm_graph_loops_abc_1_edges,
    .n_edges = sizeof(LG_CFL_data_rsm_graph_loops_abc_1_edges) / sizeof(LG_CFL_data_rsm_graph_loops_abc_1_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_rsm_graph_loops_abc_2_edges[] = {
    {0, 1, 0},
    {1, 0, 0},
    {2, 3, 1},
    {3, 4, 1},
    {4, 2, 1},
    {0, 2, 2},
};

const LG_CFL_graph LG_CFL_data_rsm_graph_loops_abc_2 = {
    .n = 5,
    .n_labels = 3,
    .edges = LG_CFL_data_rsm_graph_loops_abc_2_edges,
    .n_edges = sizeof(LG_CFL_data_rsm_graph_loops_abc_2_edges) / sizeof(LG_CFL_data_rsm_graph_loops_abc_2_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_rsm_graph_multi_cycle_edges[] = {
    {0, 1, 0},
    {1, 2, 0},
    {2, 0, 0},
    {2, 3, 1},
    {3, 2, 1},
    {3, 4, 2},
    {4, 5, 2},
    {5, 3, 2},
    {5, 2, 3},
    {2, 5, 3},
};

const LG_CFL_graph LG_CFL_data_rsm_graph_multi_cycle = {
    .n = 6,
    .n_labels = 4,
    .edges = LG_CFL_data_rsm_graph_multi_cycle_edges,
    .n_edges = sizeof(LG_CFL_data_rsm_graph_multi_cycle_edges) / sizeof(LG_CFL_data_rsm_graph_multi_cycle_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_rsm_graph_c_alias_overflow_edges[] = {
    {0, 65536, 0},
    {65536, 0, 1},
};

const LG_CFL_graph LG_CFL_data_rsm_graph_c_alias_overflow = {
    .n = 65537,
    .n_labels = 4,
    .edges = LG_CFL_data_rsm_graph_c_alias_overflow_edges,
    .n_edges = sizeof(LG_CFL_data_rsm_graph_c_alias_overflow_edges) / sizeof(LG_CFL_data_rsm_graph_c_alias_overflow_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_rsm_graph_tc6_edges[] = {
    {0, 1, 0},
    {1, 0, 0},
    {2, 2, 1},
    {0, 2, 2},
};

const LG_CFL_graph LG_CFL_data_rsm_graph_tc6 = {
    .n = 3,
    .n_labels = 3,
    .edges = LG_CFL_data_rsm_graph_tc6_edges,
    .n_edges = sizeof(LG_CFL_data_rsm_graph_tc6_edges) / sizeof(LG_CFL_data_rsm_graph_tc6_edges[0]),
};


//------------------------------------------------------------------------------
// Adv-family inline graphs (label = absolute symbol index)
//------------------------------------------------------------------------------


static const LG_CFL_edge LG_CFL_data_graph_reach_adv_nonterm_only_edges[] = {
    {0, 1, 2},
    {1, 2, 3},
    {2, 0, 3},
};

const LG_CFL_graph LG_CFL_data_graph_reach_adv_nonterm_only = {
    .n = 3,
    .n_labels = 4,
    .edges = LG_CFL_data_graph_reach_adv_nonterm_only_edges,
    .n_edges = sizeof(LG_CFL_data_graph_reach_adv_nonterm_only_edges) / sizeof(LG_CFL_data_graph_reach_adv_nonterm_only_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_graph_reach_adv_unused_edges[] = {
    {0, 3, 1},
    {3, 0, 1},
    {0, 1, 2},
    {1, 2, 2},
    {2, 3, 4},
    {3, 0, 4},
    {2, 2, 6},
};

const LG_CFL_graph LG_CFL_data_graph_reach_adv_unused = {
    .n = 4,
    .n_labels = 8,
    .edges = LG_CFL_data_graph_reach_adv_unused_edges,
    .n_edges = sizeof(LG_CFL_data_graph_reach_adv_unused_edges) / sizeof(LG_CFL_data_graph_reach_adv_unused_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_graph_reach_adv_unused_indexed_edges[] = {
    {0, 1, 0},
    {1, 2, 1},
    {1, 0, 2},
    {0, 0, 5},
    {2, 1, 7},
};

const LG_CFL_graph LG_CFL_data_graph_reach_adv_unused_indexed = {
    .n = 3,
    .n_labels = 9,
    .edges = LG_CFL_data_graph_reach_adv_unused_indexed_edges,
    .n_edges = sizeof(LG_CFL_data_graph_reach_adv_unused_indexed_edges) / sizeof(LG_CFL_data_graph_reach_adv_unused_indexed_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_graph_reach_adv_mixed_indexed_edges[] = {
    {0, 1, 7},
    {1, 2, 9},
};

const LG_CFL_graph LG_CFL_data_graph_reach_adv_mixed_indexed = {
    .n = 3,
    .n_labels = 10,
    .edges = LG_CFL_data_graph_reach_adv_mixed_indexed_edges,
    .n_edges = sizeof(LG_CFL_data_graph_reach_adv_mixed_indexed_edges) / sizeof(LG_CFL_data_graph_reach_adv_mixed_indexed_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_graph_reach_adv_alloc_fail_edges[] = {
    {0, 1, 1},
    {1, 2, 2},
};

const LG_CFL_graph LG_CFL_data_graph_reach_adv_alloc_fail = {
    .n = 3,
    .n_labels = 3,
    .edges = LG_CFL_data_graph_reach_adv_alloc_fail_edges,
    .n_edges = sizeof(LG_CFL_data_graph_reach_adv_alloc_fail_edges) / sizeof(LG_CFL_data_graph_reach_adv_alloc_fail_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_graph_reach_adv_5_edges[] = {
    {0, 1, 0},
    {1, 2, 2},
};

const LG_CFL_graph LG_CFL_data_graph_reach_adv_5 = {
    .n = 3,
    .n_labels = 3,
    .edges = LG_CFL_data_graph_reach_adv_5_edges,
    .n_edges = sizeof(LG_CFL_data_graph_reach_adv_5_edges) / sizeof(LG_CFL_data_graph_reach_adv_5_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_graph_reach_adv_6_edges[] = {
    {0, 1, 1},
};

const LG_CFL_graph LG_CFL_data_graph_reach_adv_6 = {
    .n = 3,
    .n_labels = 2,
    .edges = LG_CFL_data_graph_reach_adv_6_edges,
    .n_edges = sizeof(LG_CFL_data_graph_reach_adv_6_edges) / sizeof(LG_CFL_data_graph_reach_adv_6_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_graph_reach_adv_7_edges[] = {
    {0, 1, 0},
    {0, 2, 0},
    {1, 2, 0},
    {1, 0, 2},
    {2, 1, 2},
};

const LG_CFL_graph LG_CFL_data_graph_reach_adv_7 = {
    .n = 3,
    .n_labels = 3,
    .edges = LG_CFL_data_graph_reach_adv_7_edges,
    .n_edges = sizeof(LG_CFL_data_graph_reach_adv_7_edges) / sizeof(LG_CFL_data_graph_reach_adv_7_edges[0]),
};


static const LG_CFL_edge LG_CFL_data_graph_multsrc_adv_indexed_edges[] = {
    {0, 1, 3},
    {1, 2, 5},
    {1, 3, 6},
};

const LG_CFL_graph LG_CFL_data_graph_multsrc_adv_indexed = {
    .n = 4,
    .n_labels = 7,
    .edges = LG_CFL_data_graph_multsrc_adv_indexed_edges,
    .n_edges = sizeof(LG_CFL_data_graph_multsrc_adv_indexed_edges) / sizeof(LG_CFL_data_graph_multsrc_adv_indexed_edges[0]),
};


//------------------------------------------------------------------------------
// WCNF grammars
//------------------------------------------------------------------------------


static const LAGraph_rule_WCNF LG_CFL_data_grammar_aSb_rules[] = {
    {0, 1, 2, 0},   // S -> AB
    {0, 1, 3, 0},   // S -> AC
    {3, 0, 2, 0},   // C -> SB
    {1, 0, -1, 0},   // A -> a
    {2, 1, -1, 0},   // B -> b
};

const LG_CFL_grammar_wcnf LG_CFL_data_grammar_aSb = {
    .terms_count = 2,
    .nonterms_count = 4,
    .rules = LG_CFL_data_grammar_aSb_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_aSb_rules) / sizeof(LG_CFL_data_grammar_aSb_rules[0]),
};


static const LAGraph_rule_WCNF LG_CFL_data_grammar_aS_rules[] = {
    {0, 0, 0, 0},   // S -> SS
    {0, 0, -1, 0},   // S -> a
    {0, -1, -1, 0},   // S -> eps
};

const LG_CFL_grammar_wcnf LG_CFL_data_grammar_aS = {
    .terms_count = 1,
    .nonterms_count = 1,
    .rules = LG_CFL_data_grammar_aS_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_aS_rules) / sizeof(LG_CFL_data_grammar_aS_rules[0]),
};


static const LAGraph_rule_WCNF LG_CFL_data_grammar_aS_no_eps_rules[] = {
    {0, 0, 0, 0},   // S -> SS
    {0, 0, -1, 0},   // S -> a
};

const LG_CFL_grammar_wcnf LG_CFL_data_grammar_aS_no_eps = {
    .terms_count = 1,
    .nonterms_count = 1,
    .rules = LG_CFL_data_grammar_aS_no_eps_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_aS_no_eps_rules) / sizeof(LG_CFL_data_grammar_aS_no_eps_rules[0]),
};


static const LAGraph_rule_WCNF LG_CFL_data_grammar_aSb_eps_rules[] = {
    {0, 1, 2, 0},   // S -> AB
    {0, 1, 3, 0},   // S -> AC
    {3, 0, 2, 0},   // C -> SB
    {1, 0, -1, 0},   // A -> a
    {2, 1, -1, 0},   // B -> b
    {0, -1, -1, 0},   // S -> eps
};

const LG_CFL_grammar_wcnf LG_CFL_data_grammar_aSb_eps = {
    .terms_count = 2,
    .nonterms_count = 4,
    .rules = LG_CFL_data_grammar_aSb_eps_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_aSb_eps_rules) / sizeof(LG_CFL_data_grammar_aSb_eps_rules[0]),
};


static const LAGraph_rule_WCNF LG_CFL_data_grammar_complex_rules[] = {
    {0, 1, 2, 0},   // S -> S1 S2
    {0, 15, 16, 0},   // S -> S15 S16
    {1, 3, 4, 0},   // S1 -> S3 S4
    {2, 5, 6, 0},   // S2 -> S5 S6
    {3, 7, 8, 0},   // S3 -> S7 S8
    {4, 9, 10, 0},   // S4 -> S9 S10
    {5, 11, 12, 0},   // S5 -> S11 S12
    {6, 13, 14, 0},   // S6 -> S13 S14
    {16, 17, 18, 0},   // S16 -> S17 S18
    {17, 19, 20, 0},   // S17 -> S19 S20
    {18, 21, 22, 0},   // S18 -> S21 S22
    {22, 23, 24, 0},   // S22 -> S23 S24
    {7, 0, -1, 0},   // S7 -> a
    {8, 0, -1, 0},   // S8 -> a
    {9, 0, -1, 0},   // S9 -> a
    {10, 0, -1, 0},   // S10 -> a
    {11, 1, -1, 0},   // S11 -> b
    {12, 1, -1, 0},   // S12 -> b
    {13, 1, -1, 0},   // S13 -> b
    {14, 1, -1, 0},   // S14 -> b
    {15, 0, -1, 0},   // S15 -> a
    {19, 0, -1, 0},   // S19 -> a
    {20, 0, -1, 0},   // S20 -> a
    {21, 1, -1, 0},   // S21 -> b
    {23, 1, -1, 0},   // S23 -> b
    {24, 1, -1, 0},   // S24 -> b
};

const LG_CFL_grammar_wcnf LG_CFL_data_grammar_complex = {
    .terms_count = 2,
    .nonterms_count = 25,
    .rules = LG_CFL_data_grammar_complex_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_complex_rules) / sizeof(LG_CFL_data_grammar_complex_rules[0]),
};


static const LAGraph_rule_WCNF LG_CFL_data_grammar_two_term_rules_rules[] = {
    {0, 0, -1, 0},   // A -> a
    {0, 1, -1, 1},   // A -> b
};

const LG_CFL_grammar_wcnf LG_CFL_data_grammar_two_term_rules = {
    .terms_count = 2,
    .nonterms_count = 1,
    .rules = LG_CFL_data_grammar_two_term_rules_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_two_term_rules_rules) / sizeof(LG_CFL_data_grammar_two_term_rules_rules[0]),
};


static const LAGraph_rule_WCNF LG_CFL_data_grammar_conv_nasty_rules[] = {
    {1, 0, -1, 0},   // D  -> a
    {2, 0, -1, 0},   // C1 -> a
    {7, 0, -1, 0},   // B1 -> a
    {3, 2, 1, 0},   // C2 -> C1 D
    {4, 3, 1, 0},   // C3 -> C2 D
    {5, 4, 1, 0},   // C4 -> C3 D
    {6, 5, 1, 0},   // C5 -> C4 D
    {8, 7, 7, 0},   // B2 -> B1 B1
    {9, 8, 8, 0},   // B4 -> B2 B2
    {10, 9, 9, 0},   // B8 -> B4 B4
    {0, 10, 1, 0},   // X  -> B8 D
    {0, 6, 5, 0},   // X  -> C5 C4
};

const LG_CFL_grammar_wcnf LG_CFL_data_grammar_conv_nasty = {
    .terms_count = 1,
    .nonterms_count = 11,
    .rules = LG_CFL_data_grammar_conv_nasty_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_conv_nasty_rules) / sizeof(LG_CFL_data_grammar_conv_nasty_rules[0]),
};


static const LAGraph_rule_WCNF LG_CFL_data_grammar_conv_three_term_rules_rules[] = {
    {0, 0, -1, 0},   // A -> a
    {0, 1, -1, 0},   // A -> b
    {0, 2, -1, 0},   // A -> c
    {1, 0, 0, 0},   // S -> A A
};

const LG_CFL_grammar_wcnf LG_CFL_data_grammar_conv_three_term_rules = {
    .terms_count = 3,
    .nonterms_count = 2,
    .rules = LG_CFL_data_grammar_conv_three_term_rules_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_conv_three_term_rules_rules) / sizeof(LG_CFL_data_grammar_conv_three_term_rules_rules[0]),
};

// A -> a; A -> b (both index 0; the convergence two-terminal-rules grammar).
static const LAGraph_rule_WCNF LG_CFL_data_grammar_conv_two_term_rules_rules[] = {
    {0, 0, -1, 0},   // A -> a
    {0, 1, -1, 0},   // A -> b
};

const LG_CFL_grammar_wcnf LG_CFL_data_grammar_conv_two_term_rules = {
    .terms_count = 2,
    .nonterms_count = 1,
    .rules = LG_CFL_data_grammar_conv_two_term_rules_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_conv_two_term_rules_rules) / sizeof(LG_CFL_data_grammar_conv_two_term_rules_rules[0]),
};


//------------------------------------------------------------------------------
// EWCNF grammars (jointly numbered symbols)
//------------------------------------------------------------------------------


static const LAGraph_rule_EWCNF LG_CFL_data_grammar_aSb_ewcnf_rules[] = {
    {0, 1, 2, 0, 0},   // S -> AB
    {0, 1, 3, 0, 0},   // S -> AC
    {3, 0, 2, 0, 0},   // C -> SB
    {1, 4, -1, 0, 0},   // A -> a
    {2, 5, -1, 0, 0},   // B -> b
};

const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_aSb_ewcnf = {
    .symbols_amount = 6,
    .nonterms_count = 4,
    .rules = LG_CFL_data_grammar_aSb_ewcnf_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_aSb_ewcnf_rules) / sizeof(LG_CFL_data_grammar_aSb_ewcnf_rules[0]),
};


static const LAGraph_rule_EWCNF LG_CFL_data_grammar_aS_ewcnf_rules[] = {
    {0, 0, 0, 0, 0},   // S -> SS
    {0, 1, -1, 0, 0},   // S -> a
    {0, -1, -1, 0, 0},   // S -> eps
};

const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_aS_ewcnf = {
    .symbols_amount = 2,
    .nonterms_count = 1,
    .rules = LG_CFL_data_grammar_aS_ewcnf_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_aS_ewcnf_rules) / sizeof(LG_CFL_data_grammar_aS_ewcnf_rules[0]),
};


static const LAGraph_rule_EWCNF LG_CFL_data_grammar_complex_ewcnf_rules[] = {
    {0, 1, 2, 0, 0},   // S -> S1 S2
    {0, 15, 16, 0, 0},   // S -> S15 S16
    {1, 3, 4, 0, 0},   // S1 -> S3 S4
    {2, 5, 6, 0, 0},   // S2 -> S5 S6
    {3, 7, 8, 0, 0},   // S3 -> S7 S8
    {4, 9, 10, 0, 0},   // S4 -> S9 S10
    {5, 11, 12, 0, 0},   // S5 -> S11 S12
    {6, 13, 14, 0, 0},   // S6 -> S13 S14
    {16, 17, 18, 0, 0},   // S16 -> S17 S18
    {17, 19, 20, 0, 0},   // S17 -> S19 S20
    {18, 21, 22, 0, 0},   // S18 -> S21 S22
    {22, 23, 24, 0, 0},   // S22 -> S23 S24
    {7, 25, -1, 0, 0},   // S7 -> a
    {8, 25, -1, 0, 0},   // S8 -> a
    {9, 25, -1, 0, 0},   // S9 -> a
    {10, 25, -1, 0, 0},   // S10 -> a
    {11, 26, -1, 0, 0},   // S11 -> b
    {12, 26, -1, 0, 0},   // S12 -> b
    {13, 26, -1, 0, 0},   // S13 -> b
    {14, 26, -1, 0, 0},   // S14 -> b
    {15, 25, -1, 0, 0},   // S15 -> a
    {19, 25, -1, 0, 0},   // S19 -> a
    {20, 25, -1, 0, 0},   // S20 -> a
    {21, 26, -1, 0, 0},   // S21 -> b
    {23, 26, -1, 0, 0},   // S23 -> b
    {24, 26, -1, 0, 0},   // S24 -> b
};

const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_complex_ewcnf = {
    .symbols_amount = 27,
    .nonterms_count = 25,
    .rules = LG_CFL_data_grammar_complex_ewcnf_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_complex_ewcnf_rules) / sizeof(LG_CFL_data_grammar_complex_ewcnf_rules[0]),
};


static const LAGraph_rule_EWCNF LG_CFL_data_grammar_unit_ewcnf_rules[] = {
    {0, 1, -1, 0, 0},   // S -> A (unit rule)
    {1, 2, -1, 0, 0},   // A -> a
    {1, 2, 0, 0, 0},   // A -> a S
};

const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_unit_ewcnf = {
    .symbols_amount = 4,
    .nonterms_count = 2,
    .rules = LG_CFL_data_grammar_unit_ewcnf_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_unit_ewcnf_rules) / sizeof(LG_CFL_data_grammar_unit_ewcnf_rules[0]),
};


static const LAGraph_rule_EWCNF LG_CFL_data_grammar_indexed_ewcnf_rules[] = {
    {0, 1, 5, 2, LAGraph_EWCNF_INDEX_PROD_A | LAGraph_EWCNF_INDEX_PROD_B},   // S -> A_i b_i
    {1, 3, -1, 2, LAGraph_EWCNF_INDEX_NONTERM | LAGraph_EWCNF_INDEX_PROD_A},   // A_i -> a_i
};

const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_indexed_ewcnf = {
    .symbols_amount = 7,
    .nonterms_count = 3,
    .rules = LG_CFL_data_grammar_indexed_ewcnf_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_indexed_ewcnf_rules) / sizeof(LG_CFL_data_grammar_indexed_ewcnf_rules[0]),
};


static const LAGraph_rule_EWCNF LG_CFL_data_grammar_reach_adv_indexed_ewcnf_rules[] = {
    {3, 0, 1, 2, LAGraph_EWCNF_INDEX_NONTERM | LAGraph_EWCNF_INDEX_PROD_B},   // S_i -> a b_i
};

const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_reach_adv_indexed_ewcnf = {
    .symbols_amount = 5,
    .nonterms_count = 2,
    .rules = LG_CFL_data_grammar_reach_adv_indexed_ewcnf_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_reach_adv_indexed_ewcnf_rules) / sizeof(LG_CFL_data_grammar_reach_adv_indexed_ewcnf_rules[0]),
};


static const LAGraph_rule_EWCNF LG_CFL_data_grammar_reach_adv_indexed2_ewcnf_rules[] = {
    {4, 0, 2, 2, LAGraph_EWCNF_INDEX_NONTERM | LAGraph_EWCNF_INDEX_PROD_A | LAGraph_EWCNF_INDEX_PROD_B},   // S_i -> a_i b_i
};

const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_reach_adv_indexed2_ewcnf = {
    .symbols_amount = 6,
    .nonterms_count = 2,
    .rules = LG_CFL_data_grammar_reach_adv_indexed2_ewcnf_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_reach_adv_indexed2_ewcnf_rules) / sizeof(LG_CFL_data_grammar_reach_adv_indexed2_ewcnf_rules[0]),
};


static const LAGraph_rule_EWCNF LG_CFL_data_grammar_reach_adv_indexed_simple_ewcnf_rules[] = {
    {2, 0, -1, 2, LAGraph_EWCNF_INDEX_NONTERM | LAGraph_EWCNF_INDEX_PROD_A},   // S_i -> a_i
};

const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_reach_adv_indexed_simple_ewcnf = {
    .symbols_amount = 4,
    .nonterms_count = 2,
    .rules = LG_CFL_data_grammar_reach_adv_indexed_simple_ewcnf_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_reach_adv_indexed_simple_ewcnf_rules) / sizeof(LG_CFL_data_grammar_reach_adv_indexed_simple_ewcnf_rules[0]),
};


static const LAGraph_rule_EWCNF LG_CFL_data_grammar_reach_adv_indexed_exploded_ewcnf_rules[] = {
    {2, 0, -1, 0, 0},   // S_0 -> a_0
    {3, 1, -1, 0, 0},   // S_1 -> a_1
};

const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_reach_adv_indexed_exploded_ewcnf = {
    .symbols_amount = 4,
    .nonterms_count = 2,
    .rules = LG_CFL_data_grammar_reach_adv_indexed_exploded_ewcnf_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_reach_adv_indexed_exploded_ewcnf_rules) / sizeof(LG_CFL_data_grammar_reach_adv_indexed_exploded_ewcnf_rules[0]),
};


static const LAGraph_rule_EWCNF LG_CFL_data_grammar_reach_adv_nonterm_only_ewcnf_rules[] = {
    {0, 2, 3, 2, LAGraph_EWCNF_INDEX_NONTERM},   // S_0 -> a b
    {0, 3, 2, 2, LAGraph_EWCNF_INDEX_NONTERM},   // S_0 -> b a
};

const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_reach_adv_nonterm_only_ewcnf = {
    .symbols_amount = 4,
    .nonterms_count = 2,
    .rules = LG_CFL_data_grammar_reach_adv_nonterm_only_ewcnf_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_reach_adv_nonterm_only_ewcnf_rules) / sizeof(LG_CFL_data_grammar_reach_adv_nonterm_only_ewcnf_rules[0]),
};


static const LAGraph_rule_EWCNF LG_CFL_data_grammar_reach_adv_unused_ewcnf_rules[] = {
    {0, 2, 4, 0, 0},   // S -> a b
    {0, 2, 5, 0, 0},   // S -> a T
    {5, 0, 4, 0, 0},   // T -> S b
    {7, 4, 2, 0, 0},   // C -> b a
};

const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_reach_adv_unused_ewcnf = {
    .symbols_amount = 8,
    .nonterms_count = 3,
    .rules = LG_CFL_data_grammar_reach_adv_unused_ewcnf_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_reach_adv_unused_ewcnf_rules) / sizeof(LG_CFL_data_grammar_reach_adv_unused_ewcnf_rules[0]),
};


static const LAGraph_rule_EWCNF LG_CFL_data_grammar_reach_adv_unused_indexed_ewcnf_rules[] = {
    {3, 0, 1, 2, LAGraph_EWCNF_INDEX_NONTERM | LAGraph_EWCNF_INDEX_PROD_B},   // S_i -> a b_i
};

const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_reach_adv_unused_indexed_ewcnf = {
    .symbols_amount = 9,
    .nonterms_count = 2,
    .rules = LG_CFL_data_grammar_reach_adv_unused_indexed_ewcnf_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_reach_adv_unused_indexed_ewcnf_rules) / sizeof(LG_CFL_data_grammar_reach_adv_unused_indexed_ewcnf_rules[0]),
};


static const LAGraph_rule_EWCNF LG_CFL_data_grammar_reach_adv_mixed_indexed_ewcnf_rules[] = {
    {0, 1, 3, 2, LAGraph_EWCNF_INDEX_PROD_A | LAGraph_EWCNF_INDEX_PROD_B},   // S -> C_i D_i
    {1, 6, -1, 2, LAGraph_EWCNF_INDEX_NONTERM | LAGraph_EWCNF_INDEX_PROD_A},   // C_i -> [_i
    {3, 8, -1, 2, LAGraph_EWCNF_INDEX_NONTERM | LAGraph_EWCNF_INDEX_PROD_A},   // D_i -> ]_i
    {5, 6, -1, 0, 0},   // X -> [_0 (LAST: omitted when rules_count = 3)
};

const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_reach_adv_mixed_indexed_ewcnf = {
    .symbols_amount = 10,
    .nonterms_count = 6,
    .rules = LG_CFL_data_grammar_reach_adv_mixed_indexed_ewcnf_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_reach_adv_mixed_indexed_ewcnf_rules) / sizeof(LG_CFL_data_grammar_reach_adv_mixed_indexed_ewcnf_rules[0]),
};


static const LAGraph_rule_EWCNF LG_CFL_data_grammar_reach_adv_alloc_fail_ewcnf_rules[] = {
    {0, 1, 2, 0, 0},   // S -> A B
};

const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_reach_adv_alloc_fail_ewcnf = {
    .symbols_amount = 3,
    .nonterms_count = 1,
    .rules = LG_CFL_data_grammar_reach_adv_alloc_fail_ewcnf_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_reach_adv_alloc_fail_ewcnf_rules) / sizeof(LG_CFL_data_grammar_reach_adv_alloc_fail_ewcnf_rules[0]),
};


static const LAGraph_rule_EWCNF LG_CFL_data_grammar_allpaths_adv_two_term_rules_ewcnf_rules[] = {
    {2, 0, -1, 0, 0},   // A -> a
    {2, 1, -1, 0, 0},   // A -> b
};

const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_allpaths_adv_two_term_rules_ewcnf = {
    .symbols_amount = 3,
    .nonterms_count = 1,
    .rules = LG_CFL_data_grammar_allpaths_adv_two_term_rules_ewcnf_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_allpaths_adv_two_term_rules_ewcnf_rules) / sizeof(LG_CFL_data_grammar_allpaths_adv_two_term_rules_ewcnf_rules[0]),
};


//------------------------------------------------------------------------------
// RSMs (test_CFL_reachability_RSM.c)
//------------------------------------------------------------------------------


static const LG_CFL_rsm_transition LG_CFL_data_rsm_aSb_ab_tr[] = {
    {0, 0, 0, 1},   // a: 0 -> 1
    {0, 1, 1, 3},   // b: 1 -> 3
    {0, 1, 2, 3},   // b: 2 -> 3
    {1, 0, 1, 2},   // S: 1 -> 2
};

static const GrB_Index LG_CFL_data_rsm_aSb_ab_start[] = {0};
static const uint64_t LG_CFL_data_rsm_aSb_ab_final[] = {1u << 3};

const LG_CFL_rsm LG_CFL_data_rsm_aSb_ab = {
    .state_count = 4,
    .terminal_count = 2,
    .nonterminal_count = 1,
    .start_nonterminal = 0,
    .transitions = LG_CFL_data_rsm_aSb_ab_tr,
    .n_transitions = sizeof(LG_CFL_data_rsm_aSb_ab_tr) / sizeof(LG_CFL_data_rsm_aSb_ab_tr[0]),
    .start_states = LG_CFL_data_rsm_aSb_ab_start,
    .final_masks = LG_CFL_data_rsm_aSb_ab_final,
};


static const LG_CFL_rsm_transition LG_CFL_data_rsm_aSb_c_tr[] = {
    {0, 0, 0, 1},   // a: 0 -> 1
    {0, 1, 2, 3},   // b: 2 -> 3
    {0, 2, 0, 3},   // c: 0 -> 3
    {1, 0, 1, 2},   // S: 1 -> 2
};

static const GrB_Index LG_CFL_data_rsm_aSb_c_start[] = {0};
static const uint64_t LG_CFL_data_rsm_aSb_c_final[] = {1u << 3};

const LG_CFL_rsm LG_CFL_data_rsm_aSb_c = {
    .state_count = 4,
    .terminal_count = 3,
    .nonterminal_count = 1,
    .start_nonterminal = 0,
    .transitions = LG_CFL_data_rsm_aSb_c_tr,
    .n_transitions = sizeof(LG_CFL_data_rsm_aSb_c_tr) / sizeof(LG_CFL_data_rsm_aSb_c_tr[0]),
    .start_states = LG_CFL_data_rsm_aSb_c_start,
    .final_masks = LG_CFL_data_rsm_aSb_c_final,
};


static const LG_CFL_rsm_transition LG_CFL_data_rsm_complex_tr[] = {
    {0, 0, 3, 4},   // a: 3 -> 4
    {0, 1, 4, 6},   // b: 4 -> 6
    {0, 1, 5, 6},   // b: 5 -> 6
    {0, 2, 7, 8},   // c: 7 -> 8
    {0, 3, 8, 10},   // d: 8 -> 10
    {0, 3, 9, 10},   // d: 9 -> 10
    {1, 0, 0, 1},   // S: 0 -> 1
    {1, 0, 4, 5},   // S: 4 -> 5
    {1, 0, 8, 9},   // S: 8 -> 9
    {1, 1, 0, 2},   // X: 0 -> 2
    {1, 1, 1, 2},   // X: 1 -> 2
    {1, 2, 0, 2},   // Y: 0 -> 2
    {1, 2, 1, 2},   // Y: 1 -> 2
};

static const GrB_Index LG_CFL_data_rsm_complex_start[] = {0, 3, 7};
static const uint64_t LG_CFL_data_rsm_complex_final[] = {1u << 2, 1u << 6, 1u << 10};

const LG_CFL_rsm LG_CFL_data_rsm_complex = {
    .state_count = 11,
    .terminal_count = 4,
    .nonterminal_count = 3,
    .start_nonterminal = 0,
    .transitions = LG_CFL_data_rsm_complex_tr,
    .n_transitions = sizeof(LG_CFL_data_rsm_complex_tr) / sizeof(LG_CFL_data_rsm_complex_tr[0]),
    .start_states = LG_CFL_data_rsm_complex_start,
    .final_masks = LG_CFL_data_rsm_complex_final,
};


static const LG_CFL_rsm_transition LG_CFL_data_rsm_c_alias_big_tr[] = {
    {0, 0, 0, 1},   // d_r: 0 -> 1
    {0, 1, 2, 3},   // d: 2 -> 3
    {0, 2, 4, 6},   // a: 4 -> 6
    {0, 2, 5, 6},   // a: 5 -> 6
    {0, 2, 6, 6},   // a: 6 -> 6
    {0, 2, 7, 6},   // a: 7 -> 6
    {0, 3, 4, 4},   // a_r: 4 -> 4
    {0, 3, 5, 4},   // a_r: 5 -> 4
    {1, 0, 4, 5},   // S: 4 -> 5
    {1, 0, 6, 7},   // S: 6 -> 7
    {1, 1, 1, 2},   // V: 1 -> 2
};

static const GrB_Index LG_CFL_data_rsm_c_alias_big_start[] = {0, 4};
static const uint64_t LG_CFL_data_rsm_c_alias_big_final[] = {1u << 3, 0xFu << 4};

const LG_CFL_rsm LG_CFL_data_rsm_c_alias_big = {
    .state_count = 8,
    .terminal_count = 4,
    .nonterminal_count = 2,
    .start_nonterminal = 0,
    .transitions = LG_CFL_data_rsm_c_alias_big_tr,
    .n_transitions = sizeof(LG_CFL_data_rsm_c_alias_big_tr) / sizeof(LG_CFL_data_rsm_c_alias_big_tr[0]),
    .start_states = LG_CFL_data_rsm_c_alias_big_start,
    .final_masks = LG_CFL_data_rsm_c_alias_big_final,
};


// S -> a S b | a b with a third, unused terminal c (terminal_count = 3).
// Used to run a query whose graph has a NULL adjacency matrix for an unused
// label (TC13).
static const LG_CFL_rsm_transition LG_CFL_data_rsm_aSb_unused_tr[] = {
    {0, 0, 0, 1},   // a: 0 -> 1
    {0, 1, 1, 3},   // b: 1 -> 3
    {0, 1, 2, 3},   // b: 2 -> 3
    {1, 0, 1, 2},   // S: 1 -> 2
};

static const GrB_Index LG_CFL_data_rsm_aSb_unused_start[] = {0};
static const uint64_t LG_CFL_data_rsm_aSb_unused_final[] = {1u << 3};

const LG_CFL_rsm LG_CFL_data_rsm_aSb_unused = {
    .state_count = 4,
    .terminal_count = 3,
    .nonterminal_count = 1,
    .start_nonterminal = 0,
    .transitions = LG_CFL_data_rsm_aSb_unused_tr,
    .n_transitions = sizeof(LG_CFL_data_rsm_aSb_unused_tr) / sizeof(LG_CFL_data_rsm_aSb_unused_tr[0]),
    .start_states = LG_CFL_data_rsm_aSb_unused_start,
    .final_masks = LG_CFL_data_rsm_aSb_unused_final,
};


// S -> a : a single terminal transition (TC17).
static const LG_CFL_rsm_transition LG_CFL_data_rsm_single_tr[] = {
    {0, 0, 0, 1},   // a: 0 -> 1
};

static const GrB_Index LG_CFL_data_rsm_single_start[] = {0};
static const uint64_t LG_CFL_data_rsm_single_final[] = {1u << 1};

const LG_CFL_rsm LG_CFL_data_rsm_single = {
    .state_count = 2,
    .terminal_count = 1,
    .nonterminal_count = 1,
    .start_nonterminal = 0,
    .transitions = LG_CFL_data_rsm_single_tr,
    .n_transitions = sizeof(LG_CFL_data_rsm_single_tr) / sizeof(LG_CFL_data_rsm_single_tr[0]),
    .start_states = LG_CFL_data_rsm_single_start,
    .final_masks = LG_CFL_data_rsm_single_final,
};


// S -> a b : two terminal transitions in a chain; no state has more than one
// outgoing or incoming transition, so batch mode finds no family candidates
// (TC18).
static const LG_CFL_rsm_transition LG_CFL_data_rsm_ab_tr[] = {
    {0, 0, 0, 1},   // a: 0 -> 1
    {0, 1, 1, 2},   // b: 1 -> 2
};

static const GrB_Index LG_CFL_data_rsm_ab_start[] = {0};
static const uint64_t LG_CFL_data_rsm_ab_final[] = {1u << 2};

const LG_CFL_rsm LG_CFL_data_rsm_ab = {
    .state_count = 3,
    .terminal_count = 2,
    .nonterminal_count = 1,
    .start_nonterminal = 0,
    .transitions = LG_CFL_data_rsm_ab_tr,
    .n_transitions = sizeof(LG_CFL_data_rsm_ab_tr) / sizeof(LG_CFL_data_rsm_ab_tr[0]),
    .start_states = LG_CFL_data_rsm_ab_start,
    .final_masks = LG_CFL_data_rsm_ab_final,
};


// S -> a b d | c c d : state 0 has two outgoing transitions (a, c) and state
// 3 has two incoming ones (b, c), so batch mode builds one forward family
// (anchor 0) and one dual family (anchor 3). The dual family's support holds
// one key per (member, source vertex) pair of its members' label graphs; with
// the LG_CFL_data_rsm_graph_dual fixture that is 25 + 24 = 49 keys, which
// forces the support hash table to grow (TC15).
static const LG_CFL_rsm_transition LG_CFL_data_rsm_dual_tr[] = {
    {0, 0, 0, 1},   // a: 0 -> 1
    {0, 2, 0, 2},   // c: 0 -> 2
    {0, 1, 1, 3},   // b: 1 -> 3
    {0, 2, 2, 3},   // c: 2 -> 3
    {0, 3, 3, 4},   // d: 3 -> 4
};

static const GrB_Index LG_CFL_data_rsm_dual_start[] = {0};
static const uint64_t LG_CFL_data_rsm_dual_final[] = {1u << 4};

const LG_CFL_rsm LG_CFL_data_rsm_dual = {
    .state_count = 5,
    .terminal_count = 4,
    .nonterminal_count = 1,
    .start_nonterminal = 0,
    .transitions = LG_CFL_data_rsm_dual_tr,
    .n_transitions = sizeof(LG_CFL_data_rsm_dual_tr) / sizeof(LG_CFL_data_rsm_dual_tr[0]),
    .start_states = LG_CFL_data_rsm_dual_start,
    .final_masks = LG_CFL_data_rsm_dual_final,
};


// S -> a c | a d | b e | b f : states 0, 1, 2 each have exactly two outgoing
// transitions, so batch mode produces three forward candidates with equal
// degree and dual flag; the candidate sort falls back to the anchor-index
// tie-break (TC16).
static const LG_CFL_rsm_transition LG_CFL_data_rsm_tie_tr[] = {
    {0, 0, 0, 1},   // a: 0 -> 1
    {0, 1, 0, 2},   // b: 0 -> 2
    {0, 2, 1, 3},   // c: 1 -> 3
    {0, 3, 1, 4},   // d: 1 -> 4
    {0, 4, 2, 3},   // e: 2 -> 3
    {0, 5, 2, 4},   // f: 2 -> 4
};

static const GrB_Index LG_CFL_data_rsm_tie_start[] = {0};
static const uint64_t LG_CFL_data_rsm_tie_final[] = {(1u << 3) | (1u << 4)};

const LG_CFL_rsm LG_CFL_data_rsm_tie = {
    .state_count = 5,
    .terminal_count = 6,
    .nonterminal_count = 1,
    .start_nonterminal = 0,
    .transitions = LG_CFL_data_rsm_tie_tr,
    .n_transitions = sizeof(LG_CFL_data_rsm_tie_tr) / sizeof(LG_CFL_data_rsm_tie_tr[0]),
    .start_states = LG_CFL_data_rsm_tie_start,
    .final_masks = LG_CFL_data_rsm_tie_final,
};


// S -> a c | a d | a e | b : state 0 has two outgoing transitions and state
// 1 has three, so batch mode produces two forward candidates with DIFFERENT
// degrees; the candidate sort orders them by degree (TC25).
static const LG_CFL_rsm_transition LG_CFL_data_rsm_deg_tr[] = {
    {0, 0, 0, 1},   // a: 0 -> 1
    {0, 1, 0, 2},   // b: 0 -> 2
    {0, 2, 1, 3},   // c: 1 -> 3
    {0, 3, 1, 4},   // d: 1 -> 4
    {0, 4, 1, 5},   // e: 1 -> 5
};

static const GrB_Index LG_CFL_data_rsm_deg_start[] = {0};
static const uint64_t LG_CFL_data_rsm_deg_final[] = {(1u << 3) | (1u << 4) | (1u << 5)};

const LG_CFL_rsm LG_CFL_data_rsm_deg = {
    .state_count = 6,
    .terminal_count = 5,
    .nonterminal_count = 1,
    .start_nonterminal = 0,
    .transitions = LG_CFL_data_rsm_deg_tr,
    .n_transitions = sizeof(LG_CFL_data_rsm_deg_tr) / sizeof(LG_CFL_data_rsm_deg_tr[0]),
    .start_states = LG_CFL_data_rsm_deg_start,
    .final_masks = LG_CFL_data_rsm_deg_final,
};


// 6 vertices for the degree-order RSM (LG_CFL_data_rsm_deg): a: 0->1;
// b: 0->2; c: 1->3; d: 1->4; e: 1->5. From source 0 the words ac, ad, ae
// end at 3, 4, 5 respectively; b leads to the dead state 2.
static const LG_CFL_edge LG_CFL_data_rsm_graph_deg_edges[] = {
    {0, 1, 0},   // a
    {0, 2, 1},   // b
    {1, 3, 2},   // c
    {1, 4, 3},   // d
    {1, 5, 4},   // e
};
const LG_CFL_graph LG_CFL_data_rsm_graph_deg = {
    .n = 6,
    .n_labels = 5,
    .edges = LG_CFL_data_rsm_graph_deg_edges,
    .n_edges = sizeof(LG_CFL_data_rsm_graph_deg_edges) / sizeof(LG_CFL_data_rsm_graph_deg_edges[0]),
};


// S -> a c | b d : state 0 has two outgoing transitions (a, b), so batch mode
// builds a forward family whose incidence rows (the source vertices of the
// family labels' graph edges) miss the frontier's current vertex, yielding an
// empty family product (TC23).
static const LG_CFL_rsm_transition LG_CFL_data_rsm_empty_prod_tr[] = {
    {0, 0, 0, 1},   // a: 0 -> 1
    {0, 1, 0, 2},   // b: 0 -> 2
    {0, 2, 1, 3},   // c: 1 -> 3
    {0, 3, 2, 3},   // d: 2 -> 3
};

static const GrB_Index LG_CFL_data_rsm_empty_prod_start[] = {0};
static const uint64_t LG_CFL_data_rsm_empty_prod_final[] = {1u << 3};

const LG_CFL_rsm LG_CFL_data_rsm_empty_prod = {
    .state_count = 4,
    .terminal_count = 4,
    .nonterminal_count = 1,
    .start_nonterminal = 0,
    .transitions = LG_CFL_data_rsm_empty_prod_tr,
    .n_transitions = sizeof(LG_CFL_data_rsm_empty_prod_tr) / sizeof(LG_CFL_data_rsm_empty_prod_tr[0]),
    .start_states = LG_CFL_data_rsm_empty_prod_start,
    .final_masks = LG_CFL_data_rsm_empty_prod_final,
};


// 9 vertices, label a = the complete digraph (all 81 ordered pairs, including
// self-loops), label b = the single edge 5 -> 6. The 81-entry label-a matrix
// is larger than the tuple cache's initial capacity (64), so reading it grows
// the cache (TC14).
static const LG_CFL_edge LG_CFL_data_rsm_graph_big_edges[] = {
    {0, 0, 0}, {0, 1, 0}, {0, 2, 0}, {0, 3, 0}, {0, 4, 0}, {0, 5, 0}, {0, 6, 0}, {0, 7, 0}, {0, 8, 0},
    {1, 0, 0}, {1, 1, 0}, {1, 2, 0}, {1, 3, 0}, {1, 4, 0}, {1, 5, 0}, {1, 6, 0}, {1, 7, 0}, {1, 8, 0},
    {2, 0, 0}, {2, 1, 0}, {2, 2, 0}, {2, 3, 0}, {2, 4, 0}, {2, 5, 0}, {2, 6, 0}, {2, 7, 0}, {2, 8, 0},
    {3, 0, 0}, {3, 1, 0}, {3, 2, 0}, {3, 3, 0}, {3, 4, 0}, {3, 5, 0}, {3, 6, 0}, {3, 7, 0}, {3, 8, 0},
    {4, 0, 0}, {4, 1, 0}, {4, 2, 0}, {4, 3, 0}, {4, 4, 0}, {4, 5, 0}, {4, 6, 0}, {4, 7, 0}, {4, 8, 0},
    {5, 0, 0}, {5, 1, 0}, {5, 2, 0}, {5, 3, 0}, {5, 4, 0}, {5, 5, 0}, {5, 6, 0}, {5, 7, 0}, {5, 8, 0},
    {6, 0, 0}, {6, 1, 0}, {6, 2, 0}, {6, 3, 0}, {6, 4, 0}, {6, 5, 0}, {6, 6, 0}, {6, 7, 0}, {6, 8, 0},
    {7, 0, 0}, {7, 1, 0}, {7, 2, 0}, {7, 3, 0}, {7, 4, 0}, {7, 5, 0}, {7, 6, 0}, {7, 7, 0}, {7, 8, 0},
    {8, 0, 0}, {8, 1, 0}, {8, 2, 0}, {8, 3, 0}, {8, 4, 0}, {8, 5, 0}, {8, 6, 0}, {8, 7, 0}, {8, 8, 0},
    {5, 6, 1},   // b
    {0, 1, 2}, {1, 2, 2},   // c
    {2, 2, 3}, {8, 8, 3},   // d
};
const LG_CFL_graph LG_CFL_data_rsm_graph_big = {
    .n = 9,
    .n_labels = 4,
    .edges = LG_CFL_data_rsm_graph_big_edges,
    .n_edges = sizeof(LG_CFL_data_rsm_graph_big_edges) / sizeof(LG_CFL_data_rsm_graph_big_edges[0]),
};


// 25 vertices for the dual-family RSM (LG_CFL_data_rsm_dual):
//   a: 0 -> 1
//   b: the 25-cycle 0 -> 1 -> ... -> 24 -> 0
//   c: the path 0 -> 1 -> ... -> 24
//   d: self-loops at 2 and 24
// With source 0 both accepted words ("abd" and "ccd") end at vertex 2, so the
// expected reachable set is {2}. The dual family at state 3 (members b and c)
// collects one support key per (member, source vertex) pair: 25 + 24 = 49
// keys, which exceeds the initial support capacity's load threshold (48) and
// forces the support hash table to grow (TC15).
static const LG_CFL_edge LG_CFL_data_rsm_graph_dual_edges[] = {
    {0, 1, 0},   // a
    {0, 1, 1}, {1, 2, 1}, {2, 3, 1}, {3, 4, 1}, {4, 5, 1}, {5, 6, 1}, {6, 7, 1}, {7, 8, 1},
    {8, 9, 1}, {9, 10, 1}, {10, 11, 1}, {11, 12, 1}, {12, 13, 1}, {13, 14, 1}, {14, 15, 1},
    {15, 16, 1}, {16, 17, 1}, {17, 18, 1}, {18, 19, 1}, {19, 20, 1}, {20, 21, 1}, {21, 22, 1},
    {22, 23, 1}, {23, 24, 1}, {24, 0, 1},   // b: 25-cycle on 0..24
    {0, 1, 2}, {1, 2, 2}, {2, 3, 2}, {3, 4, 2}, {4, 5, 2}, {5, 6, 2}, {6, 7, 2}, {7, 8, 2},
    {8, 9, 2}, {9, 10, 2}, {10, 11, 2}, {11, 12, 2}, {12, 13, 2}, {13, 14, 2}, {14, 15, 2},
    {15, 16, 2}, {16, 17, 2}, {17, 18, 2}, {18, 19, 2}, {19, 20, 2}, {20, 21, 2}, {21, 22, 2},
    {22, 23, 2}, {23, 24, 2},   // c: path 0..24
    {2, 2, 3}, {24, 24, 3},   // d
};
const LG_CFL_graph LG_CFL_data_rsm_graph_dual = {
    .n = 25,
    .n_labels = 4,
    .edges = LG_CFL_data_rsm_graph_dual_edges,
    .n_edges = sizeof(LG_CFL_data_rsm_graph_dual_edges) / sizeof(LG_CFL_data_rsm_graph_dual_edges[0]),
};


// 4 vertices for the candidate-tie RSM (LG_CFL_data_rsm_tie): every word
// (ac, ad, be, bf) ends at vertex 3, so the expected reachable set is {3}.
static const LG_CFL_edge LG_CFL_data_rsm_graph_tie_edges[] = {
    {0, 1, 0},   // a
    {0, 2, 1},   // b
    {1, 3, 2},   // c
    {1, 3, 3},   // d
    {2, 3, 4},   // e
    {2, 3, 5},   // f
};
const LG_CFL_graph LG_CFL_data_rsm_graph_tie = {
    .n = 4,
    .n_labels = 6,
    .edges = LG_CFL_data_rsm_graph_tie_edges,
    .n_edges = sizeof(LG_CFL_data_rsm_graph_tie_edges) / sizeof(LG_CFL_data_rsm_graph_tie_edges[0]),
};


// 4 vertices for the empty-product RSM (LG_CFL_data_rsm_empty_prod): no edge
// of any label touches vertex 0, so no word can be consumed from source 0 and
// the expected reachable set is empty. In batch mode the forward family at
// state 0 (labels a, b) has incidence rows 2 and 3 only, so its product with
// the frontier (current vertex 0) is empty (TC23).
static const LG_CFL_edge LG_CFL_data_rsm_graph_empty_prod_edges[] = {
    {2, 2, 0},   // a
    {2, 3, 1},   // b
    {1, 1, 2},   // c
    {2, 2, 3},   // d
};
const LG_CFL_graph LG_CFL_data_rsm_graph_empty_prod = {
    .n = 4,
    .n_labels = 4,
    .edges = LG_CFL_data_rsm_graph_empty_prod_edges,
    .n_edges = sizeof(LG_CFL_data_rsm_graph_empty_prod_edges) / sizeof(LG_CFL_data_rsm_graph_empty_prod_edges[0]),
};


// 3 vertices, labels a, b, c; label c has no edges (TC13 nulls the c matrix
// out after building it).
static const LG_CFL_edge LG_CFL_data_rsm_graph_abc_edges[] = {
    {0, 1, 0},   // a
    {1, 2, 1},   // b
};
const LG_CFL_graph LG_CFL_data_rsm_graph_abc = {
    .n = 3,
    .n_labels = 3,
    .edges = LG_CFL_data_rsm_graph_abc_edges,
    .n_edges = sizeof(LG_CFL_data_rsm_graph_abc_edges) / sizeof(LG_CFL_data_rsm_graph_abc_edges[0]),
};


// 2 vertices, labels a, b; label b has no edges, so no word of the aSb
// grammar (all of which end in b) can be consumed (TC22).
static const LG_CFL_edge LG_CFL_data_rsm_graph_a_only_edges[] = {
    {0, 1, 0},   // a
    {1, 0, 0},   // a
};
const LG_CFL_graph LG_CFL_data_rsm_graph_a_only = {
    .n = 2,
    .n_labels = 2,
    .edges = LG_CFL_data_rsm_graph_a_only_edges,
    .n_edges = sizeof(LG_CFL_data_rsm_graph_a_only_edges) / sizeof(LG_CFL_data_rsm_graph_a_only_edges[0]),
};

//------------------------------------------------------------------------------
// AllPaths / AllPaths_adv test fixtures (test_CFL_AllPaths.c,
// test_CFL_AllPaths_advanced.c)
//------------------------------------------------------------------------------

// A two-edge line 0 -a-> 1 -b-> 2: with the aSb grammar the only S-witness
// path is 0 -> 1 -> 2 (the word "ab"), whose single middle vertex is 1.
static const LG_CFL_edge LG_CFL_data_graph_ab_line_edges[] = {
    {0, 1, 0},   // a: 0 -> 1
    {1, 2, 1},   // b: 1 -> 2
};
const LG_CFL_graph LG_CFL_data_graph_ab_line = {
    .n = 3,
    .n_labels = 2,
    .edges = LG_CFL_data_graph_ab_line_edges,
    .n_edges = sizeof(LG_CFL_data_graph_ab_line_edges) / sizeof(LG_CFL_data_graph_ab_line_edges[0]),
};

// Multi-witness graph for the abcd grammar (S -> AB | CD, A -> a, B -> b,
// C -> c, D -> d; a=0, b=1, c=2, d=3). Nine independent components, each
// engineered so that the two binary rules contribute different numbers of
// split vertices to the same S pair, exercising every branch of the
// AllPathsElem combination helpers (merge / insert / equal / different):
//
//   S(0,4)  = {1,2,3,6}    AB splits {1,2,6}, CD splits {1,3}
//   S(6,8)  = {7,8,9,10,11}  AB splits {7,10,11}, CD splits {8,9}
//   S(12,14) = {13}         AB split {13}, CD split {13} (equal)
//   S(15,17) = {16,18}      AB splits {16,18}, CD split {16} (duplicate)
//   S(19,25) = {20,21,22,23,24}  AB splits {22,23,24}, CD splits {20,21}
//   S(26,28) = {27,28,29,30,31}  AB splits {27,29,31}, CD splits {28,29,30}
//   S(32,34) = {33,35,36}   AB split {33}, CD splits {35,36}
//   S(37,40) = {38,39,41,42}  AB splits {38,39}, CD splits {41,42}
//   S(43,45) = {43,44}      AB split {44}, CD split {43} (x > y in the
//                            two-singleton add, via the c self-loop 43 -> 43)
//
// The eighth component is the only one whose CD split set lies entirely above
// its AB split set, which is what drives the "b has a remainder" tail of the
// merge helper. Vertex 6 is shared by the first two components on purpose
// (it is both a split of S(0,4) and the source of S(6,8)); no
// cross-component S pair exists.
static const LG_CFL_edge LG_CFL_data_graph_multi_witness_edges[] = {
    // S(0,4): AB {1,2,6}, CD {1,3}
    {0, 1, 0}, {0, 2, 0}, {0, 6, 0},
    {1, 4, 1}, {2, 4, 1}, {6, 4, 1},
    {0, 1, 2}, {0, 3, 2},
    {1, 4, 3}, {3, 4, 3},
    // S(6,8): AB {7,10,11}, CD {8,9}
    {6, 7, 0}, {6, 10, 0}, {6, 11, 0},
    {7, 8, 1}, {10, 8, 1}, {11, 8, 1},
    {6, 8, 2}, {6, 9, 2},
    {8, 8, 3}, {9, 8, 3},
    // S(12,14): AB {13}, CD {13}
    {12, 13, 0}, {13, 14, 1},
    {12, 13, 2}, {13, 14, 3},
    // S(15,17): AB {16,18}, CD {16}
    {15, 16, 0}, {15, 18, 0},
    {16, 17, 1}, {18, 17, 1},
    {15, 16, 2},
    {16, 17, 3},
    // S(19,25): AB {22,23,24}, CD {20,21}
    {19, 22, 0}, {19, 23, 0}, {19, 24, 0},
    {22, 25, 1}, {23, 25, 1}, {24, 25, 1},
    {19, 20, 2}, {19, 21, 2},
    {20, 25, 3}, {21, 25, 3},
    // S(26,28): AB {27,29,31}, CD {28,29,30}
    {26, 27, 0}, {26, 29, 0}, {26, 31, 0},
    {27, 28, 1}, {29, 28, 1}, {31, 28, 1},
    {26, 28, 2}, {26, 29, 2}, {26, 30, 2},
    {28, 28, 3}, {29, 28, 3}, {30, 28, 3},
    // S(32,34): AB {33}, CD {35,36}
    {32, 33, 0}, {33, 34, 1},
    {32, 35, 2}, {32, 36, 2},
    {35, 34, 3}, {36, 34, 3},
    // S(37,40): AB {38,39}, CD {41,42}
    {37, 38, 0}, {37, 39, 0},
    {38, 40, 1}, {39, 40, 1},
    {37, 41, 2}, {37, 42, 2},
    {41, 40, 3}, {42, 40, 3},
    // S(43,45): AB {44}, CD {43}
    {43, 44, 0},
    {44, 45, 1},
    {43, 43, 2},
    {43, 45, 3},
};
const LG_CFL_graph LG_CFL_data_graph_multi_witness = {
    .n = 46,
    .n_labels = 4,
    .edges = LG_CFL_data_graph_multi_witness_edges,
    .n_edges = sizeof(LG_CFL_data_graph_multi_witness_edges) / sizeof(LG_CFL_data_graph_multi_witness_edges[0]),
};

// The abcd grammar in WCNF: S -> AB | CD, A -> a, B -> b, C -> c, D -> d.
// a=0, b=1, c=2, d=3; S=0, A=1, B=2, C=3, D=4.
static const LAGraph_rule_WCNF LG_CFL_data_grammar_abcd_rules[] = {
    {0, 1, 2, 0},   // S -> AB
    {0, 3, 4, 0},   // S -> CD
    {1, 0, -1, 0},   // A -> a
    {2, 1, -1, 0},   // B -> b
    {3, 2, -1, 0},   // C -> c
    {4, 3, -1, 0},   // D -> d
};
const LG_CFL_grammar_wcnf LG_CFL_data_grammar_abcd = {
    .terms_count = 4,
    .nonterms_count = 5,
    .rules = LG_CFL_data_grammar_abcd_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_abcd_rules) / sizeof(LG_CFL_data_grammar_abcd_rules[0]),
};

// The abcd grammar in EWCNF (nonterminals first, as in aSb_ewcnf):
// S=0, A=1, B=2, C=3, D=4, a=5, b=6, c=7, d=8.
static const LAGraph_rule_EWCNF LG_CFL_data_grammar_abcd_ewcnf_rules[] = {
    {0, 1, 2, 0, 0},   // S -> AB
    {0, 3, 4, 0, 0},   // S -> CD
    {1, 5, -1, 0, 0},   // A -> a
    {2, 6, -1, 0, 0},   // B -> b
    {3, 7, -1, 0, 0},   // C -> c
    {4, 8, -1, 0, 0},   // D -> d
};
const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_abcd_ewcnf = {
    .symbols_amount = 9,
    .nonterms_count = 5,
    .rules = LG_CFL_data_grammar_abcd_ewcnf_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_abcd_ewcnf_rules) / sizeof(LAGraph_rule_EWCNF),
};

// Two disjoint "a then b" lines for the indexed grammar
// (LG_CFL_data_grammar_indexed_ewcnf: S -> A_i b_i, A_i -> a_i, i = 0, 1;
// symbols S=0, A_1=1, A_2=2, a_3=3, a_4=4, b_5=5, b_6=6). Graph labels are
// a_3=0, a_4=1, b_5=2, b_6=3, so the joint layout uses term_offset = 3.
// With that grammar: S(0,2) = {1,3}, A_1(0,1) = {INDEX_MAX},
// A_2(0,3) = {INDEX_MAX}, all other symbols empty.
static const LG_CFL_edge LG_CFL_data_graph_indexed_edges[] = {
    {0, 1, 0},   // a_3: 0 -> 1
    {1, 2, 2},   // b_5: 1 -> 2
    {0, 3, 1},   // a_4: 0 -> 3
    {3, 2, 3},   // b_6: 3 -> 2
};
const LG_CFL_graph LG_CFL_data_graph_indexed = {
    .n = 4,
    .n_labels = 4,
    .edges = LG_CFL_data_graph_indexed_edges,
    .n_edges = sizeof(LG_CFL_data_graph_indexed_edges) / sizeof(LG_CFL_data_graph_indexed_edges[0]),
};

// Regression fixture for the bin-rule empty-operand skip (see
// test_CFL_AllPaths_advanced_empty_indexed_terminal). Mirrors the shape of
// CFG_bench's aa grammar: indexed binary rules with a terminal operand
// (A -> A a_i, B -> b_i A) plus a base terminal rule (A -> c). Only index
// instance 0 has edges; instance 1 (a_3, b_5) is empty, so the exploded
// rules A -> A a_3 and B -> b_5 A must be skipped by the empty-operand
// optimization. Symbols: A=0, B=1, a_2=2, a_3=3, b_4=4, b_5=5, c=6.
static const LAGraph_rule_EWCNF LG_CFL_data_grammar_allpaths_adv_empty_indexed_ewcnf_rules[] = {
    {0, 0, 2, 2, LAGraph_EWCNF_INDEX_PROD_B},   // A -> A a_i
    {1, 4, 0, 2, LAGraph_EWCNF_INDEX_PROD_A},   // B -> b_i A
    {0, 6, -1, 0, 0},                            // A -> c
};
const LG_CFL_grammar_ewcnf LG_CFL_data_grammar_allpaths_adv_empty_indexed_ewcnf = {
    .symbols_amount = 7,
    .nonterms_count = 2,
    .rules = LG_CFL_data_grammar_allpaths_adv_empty_indexed_ewcnf_rules,
    .rules_count = sizeof(LG_CFL_data_grammar_allpaths_adv_empty_indexed_ewcnf_rules) / sizeof(LAGraph_rule_EWCNF),
};

// 3 vertices, 5 labels: a_2=0: 1->2; b_4=2: 2->0; c=4: 0->1; a_3=1 and
// b_5=3 are empty. Joint layout (term_offset = 2): adj[2]=a_2, adj[3]=a_3,
// adj[4]=b_4, adj[5]=b_5, adj[6]=c. Expected: A = {(0,1):[INDEX_MAX],
// (0,2):[1]}, B = {(2,1):[0], (2,2):[0]}.
static const LG_CFL_edge LG_CFL_data_graph_allpaths_adv_empty_indexed_edges[] = {
    {1, 2, 0},   // a_2: 1 -> 2
    {2, 0, 2},   // b_4: 2 -> 0
    {0, 1, 4},   // c: 0 -> 1
};
const LG_CFL_graph LG_CFL_data_graph_allpaths_adv_empty_indexed = {
    .n = 3,
    .n_labels = 5,
    .edges = LG_CFL_data_graph_allpaths_adv_empty_indexed_edges,
    .n_edges = sizeof(LG_CFL_data_graph_allpaths_adv_empty_indexed_edges) / sizeof(LG_CFL_data_graph_allpaths_adv_empty_indexed_edges[0]),
};

//------------------------------------------------------------------------------
// Kron test fixtures (test_CFL_AllPaths_Kronecker.c)
//------------------------------------------------------------------------------

// The documented LAGraph_CFL_reachability example (see the header): 6
// vertices, a=0, b=1. With the aSb grammar (S -> aSb | ab) the expected
// outputs[S] is {(0, 3), (0, 4), (1, 2), (1, 3)}.
static const LG_CFL_edge LG_CFL_data_graph_reach_example_edges[] = {
    {0, 1, 0},   // a: 0 -> 1
    {1, 2, 0},   // a: 1 -> 2
    {2, 3, 1},   // b: 2 -> 3
    {3, 4, 1},   // b: 3 -> 4
    {1, 5, 0},   // a: 1 -> 5
    {5, 2, 1},   // b: 5 -> 2
};
const LG_CFL_graph LG_CFL_data_graph_reach_example = {
    .n = 6,
    .n_labels = 2,
    .edges = LG_CFL_data_graph_reach_example_edges,
    .n_edges = sizeof(LG_CFL_data_graph_reach_example_edges) / sizeof(LG_CFL_data_graph_reach_example_edges[0]),
};

// S -> a* : state 0 is both the start state and a final state (so the empty
// word is accepted) and has an a-self-loop. Exercises the "start state is
// final" branch of LAGraph_CFL_Kronecker_setup.
static const LG_CFL_rsm_transition LG_CFL_data_rsm_astar_tr[] = {
    {0, 0, 0, 0},   // a: 0 -> 0
};
static const GrB_Index LG_CFL_data_rsm_astar_start[] = {0};
static const uint64_t LG_CFL_data_rsm_astar_final[] = {1u << 0};

const LG_CFL_rsm LG_CFL_data_rsm_astar = {
    .state_count = 1,
    .terminal_count = 1,
    .nonterminal_count = 1,
    .start_nonterminal = 0,
    .transitions = LG_CFL_data_rsm_astar_tr,
    .n_transitions = sizeof(LG_CFL_data_rsm_astar_tr) / sizeof(LG_CFL_data_rsm_astar_tr[0]),
    .start_states = LG_CFL_data_rsm_astar_start,
    .final_masks = LG_CFL_data_rsm_astar_final,
};

// S -> eps : state 0 is both the start state and the only final state and has
// no outgoing transition, so only the empty word is accepted. State 1 is a
// dead state; its a-self-loop is unreachable from the start state (it exists
// only to keep the transition array non-empty).
static const LG_CFL_rsm_transition LG_CFL_data_rsm_epsilon_tr[] = {
    {0, 0, 1, 1},   // a: 1 -> 1 (dead state)
};
static const GrB_Index LG_CFL_data_rsm_epsilon_start[] = {0};
static const uint64_t LG_CFL_data_rsm_epsilon_final[] = {1u << 0};

const LG_CFL_rsm LG_CFL_data_rsm_epsilon = {
    .state_count = 2,
    .terminal_count = 1,
    .nonterminal_count = 1,
    .start_nonterminal = 0,
    .transitions = LG_CFL_data_rsm_epsilon_tr,
    .n_transitions = sizeof(LG_CFL_data_rsm_epsilon_tr) / sizeof(LG_CFL_data_rsm_epsilon_tr[0]),
    .start_states = LG_CFL_data_rsm_epsilon_start,
    .final_masks = LG_CFL_data_rsm_epsilon_final,
};
