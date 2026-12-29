//------------------------------------------------------------------------------
// LAGraph/experimental/test/test_CFL_EWCNF_expand.c: test cases for the
// EWCNF rule-expansion helpers (LAGraph_CFL_EWCNF_get_new_symbols et al.)
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

//------------------------------------------------------------------------------

#include "../experimental/algorithm/LAGraph_CFL_EWCNF_expand.h"
#include <LAGraphX.h>
#include <LAGraph_test.h>
#include <LG_test.h>
#include <acutest.h>
#include <inttypes.h>
#include <stdio.h>

char msg[LAGRAPH_MSG_LEN];

void setup(void) { LAGraph_Init(msg); }

void teardown(void) { LAGraph_Finalize(msg); }

//------------------------------------------------------------------------------
// Out-of-range symbol indices are skipped by the mapping builder (they are
// rejected later by the rule validation); the mapping itself must stay
// well-formed: every in-range symbol gets exactly one entry, in first-use
// order for symbols that appear in a rule and in index order for the rest.
//------------------------------------------------------------------------------
void test_CFL_EWCNF_get_new_symbols_out_of_range(void)
{
#if LAGRAPH_SUITESPARSE
    setup();

    // Symbols: [0 S] [1 A] [2 a]. Rule 0 references symbol 5, which is out
    // of range for symbols_amount = 3 and must be skipped.
    const LAGraph_rule_EWCNF rules[] = {
        {0, 5, -1, 0, 0},
        {1, 2, -1, 0, 0}
    };
    const GrB_Index symbols_amount = 3;

    CFL_Symbol *symbols = NULL;
    GrB_Index size = 0;
    OK(LAGraph_CFL_EWCNF_get_new_symbols (rules, 2, symbols_amount, &symbols, &size, msg));

    TEST_CHECK (size == 3);
    TEST_MSG ("size = %" PRIu64 " (expected 3)", size);
    if (size == 3)
    {
        // First-use order: S (rule 0 lhs), A (rule 1 lhs), a (rule 1 rhs).
        TEST_CHECK (symbols[0].base_index == 0 && symbols[0].index == 0 &&
                    symbols[0].count == 0);
        TEST_CHECK (symbols[1].base_index == 1 && symbols[1].index == 1 &&
                    symbols[1].count == 0);
        TEST_CHECK (symbols[2].base_index == 2 && symbols[2].index == 2 &&
                    symbols[2].count == 0);
        TEST_MSG ("mapping: (%" PRIu64 ", %" PRIu64 ", %" PRIu64 ") "
                  "(%" PRIu64 ", %" PRIu64 ", %" PRIu64 ") "
                  "(%" PRIu64 ", %" PRIu64 ", %" PRIu64 ")",
                  symbols[0].base_index, symbols[0].index, symbols[0].count,
                  symbols[1].base_index, symbols[1].index, symbols[1].count,
                  symbols[2].base_index, symbols[2].index, symbols[2].count);
    }

    LAGraph_Free ((void **)&symbols, NULL);
    teardown();
#endif
}

TEST_LIST = {
#if LAGRAPH_SUITESPARSE
    {"CFL_EWCNF_get_new_symbols_out_of_range",
     test_CFL_EWCNF_get_new_symbols_out_of_range},
#endif
    {NULL, NULL}};
