//----------------------------------------------------------------------------
// LAGraph_CFL_maxdim: shared "does a*b fit a GraphBLAS matrix dimension"
// helper, used by the RSM and Kronecker CFL algorithms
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

#ifndef LAGRAPH_CFL_MAXDIM_H
#define LAGRAPH_CFL_MAXDIM_H

#include <GraphBLAS.h>
#include <stdbool.h>

// Largest matrix dimension the GraphBLAS backend can address. GxB_INDEX_MAX
// is available from GraphBLAS 10.3.0 onward; older backends cap out lower.
#if GxB_VERSION_MAJOR > 10 || (GxB_VERSION_MAJOR == 10 && GxB_VERSION_MINOR >= 3)
#define CFL_MAX_DIM ((GrB_Index)GxB_INDEX_MAX)
#else
#define CFL_MAX_DIM ((GrB_Index)(1ULL << 60))
#endif

// product_fits: true if a*b does not exceed CFL_MAX_DIM (the largest GraphBLAS
// matrix dimension). b == 0 is treated as fitting (empty product).
static inline bool product_fits(GrB_Index a, GrB_Index b)
{
    return b == 0 || a <= CFL_MAX_DIM / b;
}

#endif
