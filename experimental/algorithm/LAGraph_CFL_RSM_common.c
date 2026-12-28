//------------------------------------------------------------------------------
// LAGraph_CFL_RSM_common: shared helpers for the RSM reachability family
// (LAGraph_CFL_reachability_RSM)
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

// Contributed by Viacheslav Davletshin, Ilhom Kombaev,
// Semyon Grigorev, St. Petersburg State University.

//------------------------------------------------------------------------------

#include "LAGraphX.h"
#include "LG_internal.h"
#include "LAGraph_CFL_RSM_internal.h"

// See the documentation in LAGraph_CFL_RSM_internal.h for details.
GrB_Info cfl_rsm_extract_reachable(GrB_Vector *reachable, GrB_Matrix summary,
                                   const GrB_Index *sources, GrB_Index num_sources,
                                   char *msg)
{
    GrB_Index V;
    GrB_Vector mask = GrB_NULL;
    bool *vals = NULL;
    #undef FREE_INNER
    #define FREE_INNER() { LAGraph_Free ((void **)&vals, NULL); GrB_free (&mask); }
    TRY_INNER (GrB_Matrix_nrows (&V, summary));
    TRY_INNER (GrB_Vector_new (&mask, GrB_BOOL, V));
    TRY_INNER (LAGraph_Malloc ((void **)&vals, num_sources, sizeof (bool), msg));
    for (GrB_Index i = 0; i < num_sources; ++i)
        vals[i] = true;
    TRY_INNER (GrB_Vector_build_BOOL (mask, sources, vals, num_sources, GrB_LOR));
    TRY_INNER (GrB_mxv (*reachable, NULL, NULL, GrB_LOR_LAND_SEMIRING_BOOL, summary, mask,
                       GrB_DESC_T0));
    // Success: release the temporary source indicator (FREE_INNER covers errors).
    LAGraph_Free ((void **)&vals, NULL);
    GrB_free (&mask);
    return GrB_SUCCESS;
}

// See the documentation in LAGraph_CFL_RSM_internal.h for details.
GrB_Info cfl_rsm_finalize_result(GrB_Vector *reachable, GrB_Matrix start_summary,
                                 const GrB_Index *sources, GrB_Index num_sources, char *msg)
{
    GrB_Index V;
    // *reachable is owned by the caller's error sweep (freed on failure), so
    // this helper frees nothing of its own; the no-op FREE_INNER also detaches
    // the binding left by the preceding helper.
    #undef FREE_INNER
    #define FREE_INNER()
    TRY_INNER (GrB_Matrix_nrows (&V, start_summary));
    TRY_INNER (GrB_Vector_new (reachable, GrB_BOOL, V));
    TRY_INNER (cfl_rsm_extract_reachable(reachable, start_summary, sources, num_sources, msg));
    return GrB_SUCCESS;
}

// See the documentation in LAGraph_CFL_RSM_internal.h for details.
GrB_Info cfl_rsm_check_inputs(const RSM *rsm, const GrB_Matrix *adj_matrices,
                              const GrB_Index *sources, GrB_Index num_sources,
                              GrB_Index *V, char *msg)
{
    // Allocates nothing; the no-op FREE_INNER also detaches the binding left
    // by the preceding helper.
    #undef FREE_INNER
    #define FREE_INNER()

    // Shared strong validators: the RSM struct and the adjacency matrices.
    // check_adj_matrices derives the vertex count V from adj_matrices[0]; it
    // checks adj_matrices[0] plus one matrix per terminal (adj_matrices[0]
    // alone when there are no terminals, so V is always defined).
    TRY_INNER (LAGraph_CFL_check_rsm (rsm, msg));
    GrB_Index adj_count = (rsm->terminal_count > 0) ? rsm->terminal_count : 1;
    TRY_INNER (LAGraph_CFL_check_adj_matrices (adj_matrices, adj_count, V, msg));

    // RSM-specific: source count/range and the flattened workspace dimension.
    TRY_INNER (LAGraph_CFL_check_rsm_sources (rsm, sources, num_sources, *V, msg));

    return GrB_SUCCESS;
}
