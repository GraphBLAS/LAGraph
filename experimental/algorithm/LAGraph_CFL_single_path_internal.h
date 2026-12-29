//----------------------------------------------------------------------------
// LAGraph_CFL_single_path_internal: internal helpers for the
// LAGraph_CFL_extract_single_path algorithm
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

#ifndef LAGRAPH_CFL_SINGLE_PATH_INTERNAL_H
#define LAGRAPH_CFL_SINGLE_PATH_INTERNAL_H

#include <LAGraphX.h>

// LAGraph_CFL_extract_single_path_internal: internal helper for
// LAGraph_CFL_extract_single_path.
//
// Extracts a path for a fixed (start, end) vertex pair.
//
// The classified rule arrays (eps/term/bin) are computed once by the public
// wrapper and passed in, so the recursion does not re-classify the rules at
// every level.
GrB_Info LAGraph_CFL_extract_single_path_internal(
    // Output
    Path *output, // A path extracted from a graph that forms a word produced by the rules of the grammar.
                  //
                  // If the path is not found, it is equal to the empty path: len = 0, path = NULL and GrB_NO_VALUE is returned.
                  // If the path is empty, i.e., formed by the rule: nonterminal -> eps, then the empty path: len = 0, path = NULL and GrB_SUCCESS is returned.
    // Input
    GrB_Index start,                       // Source vertex of a graph path.
    GrB_Index end,                         // Destination vertex of a graph path.
    GrB_Index nonterm,                       // Non-terminal symbol to derive paths for.
    const GrB_Matrix *adj_matrices,        // Array of adjacency matrices representing the graph.
                                           // The length of this array is equal to the count of
                                           // terminals (terms_count).
                                           //
                                           // adj_matrices[t]: (i, j) == 1 if and only if there
                                           // is an edge between nodes i and j with the label of
                                           // the terminal corresponding to index 't' (where t is
                                           // in the range [0, terms_count - 1]).
    const GrB_Matrix *path_index_matrices, // Matrices containing information about existing paths for each non-terminal
                                           //
                                           // outputs[k]: (i, j) contains a PathIndex structure if and only if there is a path
                                           // from node i to node j whose edge labels form a word
                                           // derivable from the non-terminal 'k' of the specified CFG.
    GrB_Index terms_count,                   // The total number of terminal symbols in the CFG.
    GrB_Index nonterms_count,                // The total number of non-terminal symbols in the CFG.
    const LAGraph_rule_WCNF *rules,        // The rules of the CFG.
    const GrB_Index *eps_rules,            // Indices of the eps rules ([Variable -> eps]).
    GrB_Index eps_rules_count,             // Number of eps rules.
    const GrB_Index *term_rules,           // Indices of the term rules ([Variable -> term]).
    GrB_Index term_rules_count,            // Number of term rules.
    const GrB_Index *bin_rules,            // Indices of the binary rules ([Variable -> AB]).
    GrB_Index bin_rules_count,             // Number of binary rules.
    char *msg                              // Message string for error reporting.
);

#endif
