//----------------------------------------------------------------------------
// LAGraph_CFL_rule_error: shared error-reporting structures for CFL
// grammar checks
//----------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause
//
// For additional details (including references to third party source code and
// other files) see the LICENSE file or contact permission@sei.cmu.edu. See
// Contributors.txt for a full list of contributors. Created, in part, with
// funding and support from the U.S. Government (see Acknowledgments.txt file).
// DM22-0790

#ifndef LAGRAPH_CFL_RULE_ERROR_H
#define LAGRAPH_CFL_RULE_ERROR_H

#include <stdio.h>
#include <inttypes.h>
#include <LAGraph.h> // LAGRAPH_MSG_LEN

// Structure for collecting rule check errors.
// Used by grammar check code to accumulate error information: `count` is the
// number of invalid rules and `indices_str` holds their comma-separated
// indexes.
typedef struct {
    GrB_Index count;
    size_t len_indices_str;
    char indices_str[LAGRAPH_MSG_LEN];
} LAGraph_rule_error_s;

// Appends the index i of an invalid rule to rule->indices_str
// (comma-separated, no trailing comma).
//
// snprintf returns the length that WOULD have been written, so once the list
// overflows the buffer, len_indices_str exceeds LAGRAPH_MSG_LEN. The guard
// (mirroring LAGraph_CFL_add_to_msg in LAGraph_CFL_msg.h) makes every subsequent append a no-op,
// so LAGRAPH_MSG_LEN - len_indices_str can never underflow. The buffer stays
// NUL-terminated: snprintf with a size >= 1 always terminates within it.
// rule.count keeps counting all invalid rules regardless of truncation.
#define ADD_INDEX_TO_ERROR_RULE(rule, i)                                                 \
    {                                                                                    \
        if (rule.len_indices_str < LAGRAPH_MSG_LEN)                                      \
        {                                                                                \
            rule.len_indices_str +=                                                      \
                snprintf(rule.indices_str + rule.len_indices_str,                        \
                         LAGRAPH_MSG_LEN - rule.len_indices_str,                         \
                         rule.count == 0 ? "%" PRId64 : ", %" PRId64, i);                \
        }                                                                                \
        rule.count++;                                                                    \
    }

#endif
