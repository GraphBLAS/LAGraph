//------------------------------------------------------------------------------
// LAGraph_CFL_classify_rules: Rule Classification for CFL-r Algorithms
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Ekaterina Tenyaeva, Ilhom Kombaev,
// Semyon Grigorev, St. Petersburg State University.

//------------------------------------------------------------------------------

// Code is based on the matrix-based CFPQ algorithm described in the
// following dissertation: * Rustam Azimov, "Context-Free Path Querying
// Using Linear Algebra", Saint Petersburg State University, 2022, URL:
// https://disser.spbu.ru/files/2022/disser_azimov.pdf

//------------------------------------------------------------------------------
// LAGraph_CFL_classify_rules: groups the rules of a WCNF grammar by type
// (epsilon / terminal / binary) into caller-allocated index arrays. The rules
// are assumed to be validated (e.g., by LAGraph_CFL_check_grammar_input).
//------------------------------------------------------------------------------

#include "LG_internal.h"
#include <LAGraphX.h>

// Shared classification loop. Instantiated per rule type because
// LAGraph_rule_WCNF and LAGraph_rule_EWCNF have different strides and must
// not be cast between (see LAGraphX.h); the macro expands the loop with the
// correct element type at each call site. The six eps/term/bin array and
// count parameters must be in scope under those exact names.
#define CFL_CLASSIFY_RULES(rules, rules_count)                                   \
    for (GrB_Index i = 0; i < (rules_count); i++) {                              \
        if ((rules)[i].prod_A == -1)      eps_rules[(*eps_count)++]  = i;        \
        else if ((rules)[i].prod_B == -1) term_rules[(*term_count)++] = i;       \
        else                              bin_rules[(*bin_count)++]  = i;        \
    }

// See the documentation in LAGraphX.h for details.
void LAGraph_CFL_classify_rules(
    // Output
    GrB_Index *eps_rules,  // Array of eps-rules
    GrB_Index *eps_count,  // Number of epsilon rules
    GrB_Index *term_rules, // Array of term-rules
    GrB_Index *term_count, // Number of terminal rules
    GrB_Index *bin_rules,  // Array of bin-rules
    GrB_Index *bin_count,  // Number of binary rules
    // Input
    const LAGraph_rule_WCNF *rules, // Array of all rules
    GrB_Index rules_count             // Number of rules
) {
    CFL_CLASSIFY_RULES(rules, rules_count);
}

// See the documentation in LAGraphX.h for details.
void LAGraph_CFL_classify_rules_ewcnf(
    // Output
    GrB_Index *eps_rules,  // Array of eps-rules
    GrB_Index *eps_count,  // Number of epsilon rules
    GrB_Index *term_rules, // Array of term-rules
    GrB_Index *term_count, // Number of terminal rules
    GrB_Index *bin_rules,  // Array of bin-rules
    GrB_Index *bin_count,  // Number of binary rules
    // Input
    const LAGraph_rule_EWCNF *rules, // Array of all rules
    GrB_Index rules_count             // Number of rules
) {
    CFL_CLASSIFY_RULES(rules, rules_count);
}
