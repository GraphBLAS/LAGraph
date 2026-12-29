//------------------------------------------------------------------------------
// LAGraph_CFL_EWCNF_expand: shared helpers for expanding indexed (EWCNF)
// grammar rules and remapping symbols for the optimized CFL reachability
// algorithms
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause
//
// For additional details (including references to third party source code and
// other files) see the LICENSE file or contact permission@sei.cmu.edu. See
// Contributors.txt for a full list of contributors. Created, in part, with
// funding and support from the U.S. Government (see Acknowledgments.txt file).
// DM22-0790

#ifndef LAGRAPH_CFL_EWCNF_EXPAND_H
#define LAGRAPH_CFL_EWCNF_EXPAND_H

#include <LAGraphX.h>
#include "LAGraph_CFL_optimized_matrix_opt.h"

// Entry of the symbol mapping built by LAGraph_CFL_EWCNF_get_new_symbols:
//   index      - the index of the symbol in the new numeration
//   base_index - the original index of the first symbol in the indexed group
//   count      - the number of indexed symbols in the group (0 if not indexed)
typedef struct {
    GrB_Index index;
    GrB_Index base_index;
    GrB_Index count;
} CFL_Symbol;

// Constraint 1 of LAGraph_rule_EWCNF: a symbol indexed in one rule must be
// indexed in every rule where it appears. Finds a symbol that is a member of
// an indexed family (base .. base+count-1) and is also used alone;
// *mixed = -1 if there is none.
//
// Parameters:
//   rules          - [in]  Array of EWCNF rules
//   rules_count    - [in]  Number of rules
//   symbols_amount - [in]  Total number of symbols (terminals + nonterminals)
//   mixed          - [out] Index of the offending symbol, or -1 if there is none
//   msg            - [in]  Message string for error reporting
GrB_Info LAGraph_CFL_EWCNF_find_mixed_symbol(
    const LAGraph_rule_EWCNF *rules, GrB_Index rules_count, GrB_Index symbols_amount,
    int64_t *mixed, char *msg);

// When using the LAGRAPH_CFL_OPT_BLOCK optimization, indexed symbols must be grouped
// together. This produces a mapping: [old_index -> (new_index, base_index,
// indexed_count)]
//   - new_index:     the index of the symbol in the new numeration
//   - base_index:    the original index of the first symbol in the indexed group
//   - indexed_count: the number of indexed symbols in the group (0 if not indexed)
//
// Example:
//   (0) S   -> (0, 0, 0)  - non-indexed symbol
//   (1) A_0 -> (1, 1, 3)  - indexed group of 3, starting at old index 1
//   (2) A_1 ->              }
//   (3) A_2 ->              } members of the A group
//   (4) B_0 -> (2, 4, 2)  - indexed group of 2, starting at old index 4
//   (5) B_1 ->             } member of the B group
//   (6) C   -> (3, 6, 0)  - non-indexed symbol
//   (7) a   -> (4, 7, 0)  - non-indexed symbol
//
// This mapping is used to build a compact matrix array and to expand
// production rules, both with and without the LAGRAPH_CFL_OPT_BLOCK optimization.
//
// Out-of-range symbol indices are skipped (they are rejected later by the rule
// validation); the mapping itself is always well-formed.
//
// Parameters:
//   rules          - [in]  Array of EWCNF rules
//   rules_count    - [in]  Number of rules
//   symbols_amount - [in]  Total number of symbols (terminals + nonterminals)
//   symbols        - [out] Allocated array of CFL_Symbol. Caller must free
//   size           - [out] Number of entries in *symbols
//   msg            - [in]  Message string for error reporting
GrB_Info LAGraph_CFL_EWCNF_get_new_symbols(
    const LAGraph_rule_EWCNF *rules, GrB_Index rules_count, GrB_Index symbols_amount,
    CFL_Symbol **symbols, GrB_Index *size, char *msg);

// Expands indexed grammar rules into a set of concrete rules.
//
//   Before: A_i -> B_i C     (indexed_count = 3)
//           D   -> E F
//   After:  A_0 -> B_0 C
//           A_1 -> B_1 C
//           A_2 -> B_2 C
//           D   -> E F
//
// Parameters:
//   rules          - [in]  Array of EWCNF rules
//   rules_count    - [in]  Number of rules
//   new_rules      - [out] Allocated array of concrete rules. Caller must free
//   new_rules_count- [out] Number of rules written to *new_rules
//   msg            - [in]  Message string for error reporting
GrB_Info LAGraph_CFL_EWCNF_explode_rules(
    const LAGraph_rule_EWCNF *rules, GrB_Index rules_count,
    LAGraph_rule_EWCNF **new_rules, GrB_Index *new_rules_count, char *msg);

// Moves a CFL_Matrix into an array of GrB_Matrix matrices
//
// If the matrix is not a horizontal or vertical block vector (i.e., it is a
// square matrix), the underlying GrB_Matrix is moved into outputs[0] without
// copying
//
// Otherwise, the matrix is split into square sub-matrices of size
// (graph_size x graph_size)
//
// Parameters:
//   outputs       - [out] Caller-allocated array of GrB_Matrix to write results
//                         into. Must have enough space for all sub-matrices
//   matrix        - [in]  Source CFL_Matrix to move. It doesn't own its base
//                         matrix after the call, but it still must be freed
//                         with CFL_matrix_free
//   optimizations - [in]  Bitmask specifying enabled optimizations
GrB_Info LAGraph_CFL_EWCNF_split_CFL_matrix(
    GrB_Matrix *outputs, CFL_Matrix *matrix, uint8_t optimizations);

// Builds the mapping [old_index -> (new_index, base_index, indexed_count)]
// See LAGraph_CFL_EWCNF_get_new_symbols() for a detailed description of the
// mapping format
//
// Without LAGRAPH_CFL_OPT_BLOCK the mapping is the identity (each symbol maps to itself).
//
// Parameters:
//   rules          - [in]  Array of EWCNF rules
//   rules_count    - [in]  Number of rules
//   symbols_amount - [in]  Total number of symbols (terminals + nonterminals)
//   map            - [out] Allocated array of CFL_Symbol. Caller must free
//   size           - [out] Number of entries in map
//   msg            - [in]  Message string for error reporting
//   optimizations  - [in]  Bitmask specifying enabled optimizations
GrB_Info LAGraph_CFL_EWCNF_get_new_symbols_map(
    const LAGraph_rule_EWCNF *rules, GrB_Index rules_count, GrB_Index symbols_amount,
    CFL_Symbol **map, GrB_Index *size, char *msg, uint8_t optimizations);

// Builds a new array of adjacency matrices according to the symbol mapping
//
// Parameters:
//   new_adj_matrices_p - [out] Resulting matrix array. Caller must free
//                              (only if LAGRAPH_CFL_OPT_BLOCK is set; otherwise it aliases
//                              adj_matrices)
//   adj_matrices       - [in]  Original array of adjacency matrices
//   map                - [in]  Symbol mapping
//   map_size           - [in]  Number of entries in map
//   msg                - [in]  Message string for error reporting
//   optimizations      - [in]  Bitmask specifying enabled optimizations
GrB_Info LAGraph_CFL_EWCNF_get_new_adj_matrices(
    const GrB_Matrix *adj_matrices, CFL_Symbol *map, GrB_Index map_size,
    GrB_Matrix **new_adj_matrices_p, char *msg, uint8_t optimizations);

// Remaps rule symbol indices according to the symbol mapping
//
// Parameters:
//   rules           - [in]  Array of EWCNF rules
//   rules_count     - [in]  Number of rules
//   map             - [in]  Symbol mapping
//   map_size        - [in]  Number of entries in map
//   new_rules       - [out] Allocated output rule array. Caller must free
//   new_rules_count - [out] Number of rules written to new_rules
//   msg             - [in]  Message string for error reporting
//   optimizations   - [in]  Bitmask specifying enabled optimizations
GrB_Info LAGraph_CFL_EWCNF_get_new_rules(
    const LAGraph_rule_EWCNF *rules, GrB_Index rules_count, CFL_Symbol *map,
    GrB_Index map_size, LAGraph_rule_EWCNF **new_rules, GrB_Index *new_rules_count,
    char *msg, uint8_t optimizations);

#endif
