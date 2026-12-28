//----------------------------------------------------------------------------
// LAGraph_CFL_RSM_internal: shared helpers for the RSM reachability family
// (LAGraph_CFL_reachability_RSM)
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

#ifndef LAGRAPH_CFL_RSM_INTERNAL_H
#define LAGRAPH_CFL_RSM_INTERNAL_H

#include <GraphBLAS.h>
#include "LAGraph_CFL_inner_try.h"

// cfl_rsm_extract_reachable: compute the reachable-vertex result shared by the
// RSM reachability family.
//
//     *reachable = summary^T (x) source_indicator(sources)     (Boolean OR-AND)
//
// where summary is the V x V (entry, exit) summary matrix of the start
// nonterminal, and source_indicator(sources) is the size-V vector that is true
// exactly at the given sources. *reachable must already be allocated (size V)
// by the caller; this helper only fills it. The source indicator is built as a
// temporary and released on every path.
GrB_Info cfl_rsm_extract_reachable(GrB_Vector *reachable, GrB_Matrix summary,
                                   const GrB_Index *sources, GrB_Index num_sources,
                                   char *msg);

// cfl_rsm_finalize_result: the shared result finalization of the RSM
// reachability family: allocate *reachable (size V, where V is the row count
// of start_summary) and fill it via cfl_rsm_extract_reachable. *reachable is
// owned by the caller's error sweep: on failure it is left allocated (or NULL
// if the allocation itself failed) for the caller to free.
GrB_Info cfl_rsm_finalize_result(GrB_Vector *reachable, GrB_Matrix start_summary,
                                 const GrB_Index *sources, GrB_Index num_sources,
                                 char *msg);

// cfl_rsm_check_inputs: the shared input validation of the source-based RSM
// reachability family, composed from the public validators in
// LAGraph_CFL_check_base_inputs.c:
//   1. LAGraph_CFL_check_rsm on the RSM struct;
//   2. LAGraph_CFL_check_adj_matrices on adj_matrices[0] plus one matrix per
//      terminal (adj_matrices[0] alone when there are no terminals), which
//      derives the vertex count into *V;
//   3. LAGraph_CFL_check_rsm_sources on the source list and the flattened
//      workspace dimension.
// On success *V holds the vertex count and GrB_SUCCESS is returned; on error
// a message is appended to msg and the failing validator's code is returned.
GrB_Info cfl_rsm_check_inputs(const RSM *rsm, const GrB_Matrix *adj_matrices,
                              const GrB_Index *sources, GrB_Index num_sources,
                              GrB_Index *V, char *msg);

#endif
