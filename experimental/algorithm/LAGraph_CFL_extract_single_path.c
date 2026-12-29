//------------------------------------------------------------------------------
// LAGraph_CFL_extract_single_path: Context-Free Language Single Path Extraction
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

#define LG_FREE_WORK                                                                     \
    {                                                                                    \
        LAGraph_CFL_free_rule_arrays (&eps_rules, &term_rules, &bin_rules);               \
    }

#define LG_FREE_ALL                                                                      \
    {                                                                                    \
        LAGraph_Free ((void **)&output->paths, NULL);                                     \
        output->count = 0;                                                               \
        output->capacity = 0;                                                            \
        LG_FREE_WORK;                                                                    \
    }

#include "LG_internal.h"
#include <LAGraphX.h>
#include "LAGraph_CFL_msg.h"
#include "LAGraph_CFL_common.h"
#include "LAGraph_CFL_single_path_internal.h"

// See the documentation in LAGraphX.h for details.
GrB_Info LAGraph_CFL_extract_single_path(
    // Output
    PathArray *output, // Array of extracted paths.
                       // When both start and end are fixed (not
                       // GrB_INVALID_INDEX), the array contains at most one path.
                       // When start or end is GrB_INVALID_INDEX (or both), the
                       // array may contain multiple paths — one for each valid
                       // pair.
    // Input
    GrB_Index start,   // Source vertex of a graph path, in the range [0, n),
                       // where n is the number of vertices of the graph
                       // (GrB_INVALID_INDEX is returned otherwise).
                       // Pass GrB_INVALID_INDEX to get paths from all vertices
                       // of the graph.
    GrB_Index end,     // Destination vertex of a graph path, in the range [0, n),
                       // where n is the number of vertices of the graph
                       // (GrB_INVALID_INDEX is returned otherwise).
                       // Pass GrB_INVALID_INDEX to get paths to all vertices of
                       // the graph.
    GrB_Index nonterminal,  // Non-terminal symbol to derive paths for.
    const GrB_Matrix *adj_matrices, // Array of adjacency matrices representing the graph.
                                    // The length of this array is equal to the count of
                                    // terminals (terms_count).
                                    //
                                    // adj_matrices[t]: (i, j) == 1 if and only if there
                                    // is an edge between nodes i and j with the label of
                                    // the terminal corresponding to index 't' (where t is
                                    // in the range [0, terms_count - 1]).
    const GrB_Matrix
        *path_index_matrices, // Matrices containing information about existing paths for
                              // each non-terminal
                              //
                              // outputs[k]: (i, j) contains a PathIndex structure if and
                              // only if there is a path from node i to node j whose edge
                              // labels form a word derivable from the non-terminal 'k' of
                              // the specified CFG.
    GrB_Index terms_count,    // The total number of terminal symbols in the CFG.
    GrB_Index nonterms_count, // The total number of non-terminal symbols in the CFG.
    const LAGraph_rule_WCNF *rules, // The rules of the CFG.
    GrB_Index rules_count,            // The total number of rules in the CFG.
    char *msg                       // Message string for error reporting.
) {
    LG_CLEAR_MSG;
    size_t msg_len = 0; // For error formatting
    GrB_Info info;
    output->count = 0;
    output->paths = NULL;
    // Initial capacity 1, since most often looking for exactly 1 path with a fixed start
    // and end
    output->capacity = 1;
    // Classified rule arrays (allocated below, once, for the whole extraction).
    GrB_Index *eps_rules = NULL, eps_rules_count = 0;   // [Variable -> eps]
    GrB_Index *term_rules = NULL, term_rules_count = 0; // [Variable -> term]
    GrB_Index *bin_rules = NULL, bin_rules_count = 0;   // [Variable -> AB]

    LG_TRY (LAGraph_CFL_check_base_inputs (adj_matrices, terms_count, nonterms_count,
                                         rules, rules_count, msg));
    LG_ASSERT_MSG (nonterminal < nonterms_count, GrB_INVALID_VALUE,
                  "The start non-terminal must be in the range [0, nonterms_count).");
    LG_ASSERT_MSG (path_index_matrices != NULL, GrB_NULL_POINTER,
                  "The path_index_matrices array cannot be null.");

    // Find null path_index_matrices matrices
    LG_TRY (LAGraph_CFL_find_null_matrices (path_index_matrices, nonterms_count,
        "path_index_matrices matrices", msg, &msg_len));

    GrB_Index n;
    GRB_TRY (GrB_Matrix_nrows (&n, adj_matrices[0]));

    // An empty graph has no paths; return an empty PathArray (count = 0).
    // Reset capacity as well, so the returned PathArray has the same shape as
    // the one produced by the "no paths found" path below (via LG_FREE_ALL).
    if (n == 0) {
        output->capacity = 0;
        return GrB_SUCCESS;
    }

    // Fixed vertices must be in the graph. (An out-of-range vertex would
    // otherwise only fail inside the helper via extractElement - without a
    // message - or, if path_index_matrices is larger than the graph, go
    // unnoticed.)
    if (start != (GrB_Index) GrB_INVALID_INDEX) {
        LG_ASSERT_MSGF (start < n, GrB_INVALID_INDEX,
                       "The start vertex %" PRIu64 " is out of range [0, %" PRIu64 ").",
                       start, n);
    }
    if (end != (GrB_Index) GrB_INVALID_INDEX) {
        LG_ASSERT_MSGF (end < n, GrB_INVALID_INDEX,
                       "The end vertex %" PRIu64 " is out of range [0, %" PRIu64 ").",
                       end, n);
    }

    // Classify the rules once for the whole extraction: the recursive helper
    // receives the arrays instead of re-classifying at every level.
    LG_TRY (LAGraph_CFL_alloc_rule_arrays (&eps_rules, &term_rules, &bin_rules, rules_count, msg));
    LAGraph_CFL_classify_rules (eps_rules, &eps_rules_count, term_rules, &term_rules_count,
                               bin_rules, &bin_rules_count, rules, rules_count);

    GrB_Index start_begin = (start == (GrB_Index) GrB_INVALID_INDEX) ? 0 : start;
    GrB_Index start_end = (start == (GrB_Index) GrB_INVALID_INDEX) ? n - 1 : start;
    GrB_Index end_begin = (end == (GrB_Index) GrB_INVALID_INDEX) ? 0 : end;
    GrB_Index end_end = (end == (GrB_Index) GrB_INVALID_INDEX) ? n - 1 : end;

    LG_TRY (LAGraph_Calloc ((void **)&output->paths, output->capacity, sizeof (Path), msg));

    for (GrB_Index st = start_begin; st <= start_end; st++) {
        for (GrB_Index en = end_begin; en <= end_end; en++) {
            Path path;

            // Function that extracts one path with fixed start and end
            info = LAGraph_CFL_extract_single_path_internal (
                &path, st, en, nonterminal, adj_matrices, path_index_matrices, terms_count,
                nonterms_count, rules, eps_rules, eps_rules_count, term_rules,
                term_rules_count, bin_rules, bin_rules_count, msg);
            if (info == GrB_SUCCESS) {
                if (output->count == output->capacity) {
                    LG_TRY (LAGraph_Realloc ((void **)&output->paths, output->capacity * 2,
                                           output->capacity, sizeof (Path), msg));
                    output->capacity *= 2;
                }
                output->paths[output->count++] = path;
            } else if (info != GrB_NO_VALUE) // GrB_NO_VALUE is the absence of a path, not
                                             // an error
            {
                LG_FREE_ALL;
                return info;
            }
        }
    }

    // No paths found - free previously allocated memory
    if (output->count == 0) {
        LG_FREE_ALL;
    }

    LG_FREE_WORK;
    return GrB_SUCCESS;
}

// See the documentation in LAGraphX.h for details.
GrB_Info LAGraph_CFL_extract_single_path_free_outputs(PathArray *output)
{
    if (output != NULL)
    {
        if (output->paths != NULL)
        {
            for (GrB_Index i = 0; i < output->count; i++)
            {
                LAGraph_Free ((void **)&output->paths[i].edges, NULL);
            }
        }
        LAGraph_Free ((void **)&output->paths, NULL);
        output->count = 0;
        output->capacity = 0;
    }
    return GrB_SUCCESS;
}