//------------------------------------------------------------------------------
// LAGraph_CFL_Kronecker_internal: internal helpers shared by the
// LAGraph_CFL_AllPaths_Kronecker variants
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

#ifndef LAGRAPH_CFL_KRONECKER_INTERNAL_H
#define LAGRAPH_CFL_KRONECKER_INTERNAL_H

#include <LAGraphX.h>

//------------------------------------------------------------------------------
// KroneckerWorkspace: the workspace built by LAGraph_CFL_Kronecker_setup and
// shared by the LAGraph_CFL_AllPaths_Kronecker variants
//------------------------------------------------------------------------------
//
// Zero-initialize before calling setup; on success the fields are owned by the
// caller and released by LAGraph_CFL_Kronecker_free_workspace. The per-sweep
// matrices (DeltaM, Frontier, NextFrontier) and the pattern-union scalar are
// allocated by the variant, not setup, and stay variant locals.
typedef struct
{
    GrB_Index nt_count;         // Number of nonterminals (rsm->nonterminal_count)
    GrB_Index g_dim;            // Number of vertices of the graph
    GrB_Index r_dim;            // Number of RSM states (rsm->state_count)
    GrB_Index kronecker_dim;    // r_dim * g_dim
    GrB_Matrix identity_matrix; // g_dim x g_dim identity matrix
    GrB_Matrix adj_work;        // kronecker_dim x kronecker_dim accumulated
                                // Kronecker transitions of the product automaton
    GrB_Matrix row_block;       // g_dim x kronecker_dim workspace for the row
                                // block of the frontier/closure of one nonterminal
    GrB_Matrix delta;           // g_dim x g_dim workspace for the new (v -> v')
                                // pairs of one nonterminal in a single sweep
    GrB_Matrix final_column;    // r_dim x 1 final-state column of one nonterminal
    GrB_Matrix *final_sel;      // final_sel[nt] = kron(final_states[nt], I_g),
                                // kronecker_dim x g_dim; allocated by setup
} KroneckerWorkspace;

// LAGraph_CFL_Kronecker_free_workspace: release the workspace built by
// LAGraph_CFL_Kronecker_setup. Null-safe and idempotent, so a partially built
// workspace is safe to pass.
static inline void LAGraph_CFL_Kronecker_free_workspace (KroneckerWorkspace *ws)
{
    GrB_free (&ws->identity_matrix);
    GrB_free (&ws->adj_work);
    GrB_free (&ws->row_block);
    GrB_free (&ws->delta);
    GrB_free (&ws->final_column);
    if (ws->final_sel != NULL)
    {
        for (GrB_Index k = 0; k < ws->nt_count; ++k)
        {
            GrB_free (&ws->final_sel [k]);
        }
        LAGraph_Free ((void **) &ws->final_sel, NULL);
    }
}

//------------------------------------------------------------------------------
// Shared cleanup macros for the LAGraph_CFL_AllPaths_Kronecker variants
//------------------------------------------------------------------------------
//
// LG_FREE_KRONECKER_WORK releases the workspace common to both variants: the
// per-sweep matrices (DeltaM, Frontier, NextFrontier) and the pattern-union
// scalar (false_scalar), followed by the setup-built KroneckerWorkspace (ws),
// via LAGraph_CFL_Kronecker_free_workspace. It is expanded inside each entry
// function, where those locals and ws are in scope. GrB_free / LAGraph_Free
// are null-safe, so listing every resource is correct even when an early
// allocation failed. Each variant defines its own LG_FREE_WORK as its
// variant-specific frees followed by LG_FREE_KRONECKER_WORK.
#define LG_FREE_KRONECKER_WORK                                               \
{                                                                            \
    GrB_free (&DeltaM);                                                      \
    GrB_free (&false_scalar);                                                \
    GrB_free (&Frontier);                                                    \
    GrB_free (&NextFrontier);                                                \
    LAGraph_CFL_Kronecker_free_workspace (&ws);                              \
}

// LG_FREE_ALL releases the workspace plus the output arguments. It is
// identical for both variants, so it lives here. It references the per-file
// LG_FREE_WORK (defined before this header in each variant file) and the
// entry function's outputs, ws, and M_transitions_out locals.
#define LG_FREE_ALL                                                          \
{                                                                            \
    LG_FREE_WORK;                                                            \
    for (GrB_Index k = 0; outputs != NULL && k < ws.nt_count; ++k)           \
    {                                                                        \
        GrB_free (&outputs [k]);                                             \
    }                                                                        \
    if (M_transitions_out != NULL) GrB_free (M_transitions_out);             \
}

//------------------------------------------------------------------------------
// KRONECKER_FALSE_SCALAR: declare and initialize the pattern-union scalar
//------------------------------------------------------------------------------
//
// Declares the `name` GrB_Scalar local and initializes it to false. It is used
// with GxB_LOR_BOOL in the GxB_eWiseUnion calls: LOR with the false (additive
// identity) weights makes the union a pure pattern union that preserves
// values. GxB_ANY_BOOL must not be used there: it returns its second operand,
// so the positions present only in the first operand would be written as
// explicit false. The scalar must be released by the variant's LG_FREE_WORK.
// Expand right after the entry function's local declarations: LG_FREE_ALL
// (via LG_FREE_KRONECKER_WORK) references the scalar, so it must be in scope
// before the first LG_FREE_ALL expansion, and GRB_TRY (from LG_internal.h)
// must be available.
#define KRONECKER_FALSE_SCALAR(name)                                         \
    GrB_Scalar name = NULL;                                                  \
    GRB_TRY (GrB_Scalar_new (&name, GrB_BOOL));                              \
    GRB_TRY (GrB_Scalar_setElement_BOOL (name, false));

#if LAGRAPH_SUITESPARSE
// LAGraph_CFL_Kronecker_pattern_union: X |= Y, the in-place pattern union of
// Y into X (Boolean OR of the sparsity patterns, values preserved).
//
// This is the idiom the Kronecker variants use to merge new transitions or
// states into an accumulated matrix. false_scalar is the
// KRONECKER_FALSE_SCALAR: with GxB_LOR_BOOL, weighting both operands by the
// additive identity makes the union a pure pattern union (see the note above
// on why GxB_ANY_BOOL must not be used).
static inline GrB_Info LAGraph_CFL_Kronecker_pattern_union (GrB_Matrix X,
    GrB_Scalar false_scalar, GrB_Matrix Y)
{
    return GxB_eWiseUnion (X, NULL, NULL, GxB_LOR_BOOL, X, false_scalar,
        Y, false_scalar, NULL);
}
#endif

// LAGraph_CFL_Kronecker_setup: shared setup for
// LAGraph_CFL_AllPaths_Kronecker and LAGraph_CFL_AllPaths_Kronecker_incr.
//
// Validates the inputs (the adjacency matrices are square and conformant and
// number rsm->terminal_count, the RSM is complete and well-formed), builds
// the g_dim x g_dim identity matrix, accumulates the terminal Kronecker
// transitions into adj_work, and initializes outputs[nt] and the
// per-nonterminal selection matrices final_sel[nt].
//
// The workspace out parameter is the address of the caller's
// zero-initialized KroneckerWorkspace; this function fills its fields and
// creates the matrices they hold. final_sel is allocated by this function.
// On success, everything created is owned by the caller. On error, everything
// created is freed and the workspace fields are left NULL (outputs[nt] is set
// to NULL for all nt after validation, before any allocation).
GrB_Info LAGraph_CFL_Kronecker_setup
(
    // In/out
    GrB_Matrix *outputs, // outputs[nt] is initialized for nt in [0, nt_count)
    // Out
    KroneckerWorkspace *ws, // setup-built workspace (see KroneckerWorkspace)
    // In
    const GrB_Matrix *adj_matrices, // Adjacency matrices of the terminals
                                    // (one per rsm->terminal_count)
    const RSM *rsm, // The RSM of the CFG
    char *msg // Message string for error reporting
);

// LAGraph_CFL_Kronecker_extract_pairs: shared per-nonterminal pair extraction
// for the LAGraph_CFL_AllPaths_Kronecker variants.
//
// For each nonterminal nt, extracts the row block of `src` belonging to nt,
// computes the new (v -> v') pairs it accepts in this sweep
// (delta = row_block * final_sel[nt], masked against outputs[nt] with
// GrB_DESC_RSC), adds them to outputs[nt] (pattern union), and adds the
// corresponding macro-transitions kron(nonterminal_matrices[nt], delta) to
// DeltaM. DeltaM must be cleared by the caller before this call.
//
// row_start[nt] is the first row of nt's block in `src`, in units of g_dim.
// Pass NULL to use row_start[nt] = nt (one block per nonterminal, as in the
// multi-source BFS variant); the incremental variant passes rsm->start_states
// (one block per RSM start state). row_block and delta are caller-owned
// workspaces (g_dim x kronecker_dim and g_dim x g_dim). This function
// allocates nothing, so on error it only reports to msg and returns the code;
// the caller wraps the call in LG_TRY to release its own workspace.
GrB_Info LAGraph_CFL_Kronecker_extract_pairs
(
    GrB_Matrix DeltaM, // out: new macro-transitions accumulated here
    GrB_Matrix *outputs, // in/out: outputs[nt] gains the new pairs
    GrB_Matrix src, // in: Frontier (BFS) or Closure (incremental)
    GrB_Matrix row_block, // workspace: g_dim x kronecker_dim
    GrB_Matrix delta, // workspace: g_dim x g_dim
    GrB_Matrix *final_sel, // in: final_sel[nt]
    GrB_Scalar false_scalar, // in: false scalar for the pattern union
    const GrB_Index *row_start, // in: row_start[nt]; NULL => row_start[nt] = nt
    const RSM *rsm, // The RSM of the CFG
    GrB_Index nt_count, // Number of nonterminals
    GrB_Index g_dim, // Number of vertices of the graph
    GrB_Index kronecker_dim, // r_dim * g_dim
    char *msg // Message string for error reporting
);

#endif
