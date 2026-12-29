//----------------------------------------------------------------------------
// LAGraph_CFL_inner_try: shared error-handling macros for CFL-r helper
// functions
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

#ifndef LAGRAPH_CFL_INNER_TRY_H
#define LAGRAPH_CFL_INNER_TRY_H

#include "LG_internal.h"   // for LG_ERROR_MSG

//------------------------------------------------------------------------------
// Error handling for CFL-r helper functions
//------------------------------------------------------------------------------
//
// LAGraph's house idiom is: a top-level function owns all of its resources,
// defines LG_FREE_ALL (via LG_FREE_WORK), and checks every GraphBLAS/LAGraph
// call with GRB_TRY / LG_TRY, whose GRB_CATCH / LAGRAPH_CATCH record the error
// in msg, run LG_FREE_ALL, and return the code.
//
// A helper function in the same file cannot reuse LG_FREE_ALL (that macro is
// already bound to the entry function's locals), so it releases its own
// workspace through a per-function FREE_INNER() hook instead. The macros below
// are the helper-level counterparts of GRB_TRY / LG_ASSERT_MSG: they differ
// from the house macros only in the cleanup hook (FREE_INNER vs LG_FREE_ALL)
// and, for the *_NOMSG variant, in not touching msg.
//
// Two axes determine which macro a helper uses:
//   - does the helper have a `msg` in scope?  -> TRY_INNER vs TRY_INNER_NOMSG
//   - does the helper own workspace to free?  -> define FREE_INNER() or not
//
// FREE_INNER() defaults to a no-op. A helper that uses the macros below must
// bind FREE_INNER() to its own scope: a helper that allocates local resources
// #defines FREE_INNER() { ... } to free them (placed right before the first
// allocation that needs cleanup); a helper that allocates nothing uses the
// no-op. Two equivalent styles are in use:
//
//   - Self-contained (most files): each helper opens with a leading
//     "#undef FREE_INNER" + "#define FREE_INNER() { ... }" (or an empty
//     "#define FREE_INNER()") and does not reset it; the next helper redefines
//     it. This mirrors the house LG_FREE_WORK / LG_FREE_ALL convention (see
//     LAGraph_Hdip_Fiedler.c, LAGraph_Coarsen_Matching.c,
//     LAGr_MaximumMatching.c).
//   - Reset (LAGraph_CFL_optimized_matrix_opt.c): an allocating helper also
//     resets FREE_INNER() to the no-op at the end ("#undef FREE_INNER" + empty
//     "#define"), so a following no-alloc helper inherits the no-op.
//
// e.g.:
//     #undef FREE_INNER
//     #define FREE_INNER() { LAGraph_Free((void **)&a, NULL); GrB_free(&M); }
//
// The free primitives are null-safe and the body names the helper's own locals,
// so a helper whose FREE_INNER() is mis-bound inherits a body referencing locals
// absent from its scope: a compile error, not silent corruption.
//
// All variants test `info < GrB_SUCCESS`, so GrB_NO_VALUE (1) is treated as
// success, matching GRB_TRY.
//
// Note: use GRB_TRY / LG_TRY (with LG_FREE_ALL) instead when the function is
// the top-level entry point, not a helper.

// FREE_INNER: per-function cleanup hook, invoked by the macros below on error.
// The free primitives used (LAGraph_Free / GrB_free / CFL_matrix_free) are
// null-safe, so listing every possibly-allocated resource is correct even when
// an early allocation failed. Defaults to a no-op for helpers that allocate
// nothing.
#ifndef FREE_INNER
#define FREE_INNER()
#endif

// Helper WITH a `msg` in scope: record the failing call in msg, release the
// function's local workspace via FREE_INNER(), and return the error code.
#define TRY_INNER(GrB_method)                                                            \
    {                                                                                    \
        GrB_Info LG_GrB_Info = GrB_method;                                               \
        if (LG_GrB_Info < GrB_SUCCESS) {                                                 \
            LG_ERROR_MSG ("LAGraph failure (file %s, line %d): info: %d", __FILE__,       \
                         __LINE__, LG_GrB_Info);                                         \
            FREE_INNER();                                                                \
            return (LG_GrB_Info);                                                        \
        }                                                                                \
    }

// Helper WITHOUT a `msg` in scope: release the function's local workspace via
// FREE_INNER() and propagate the error code. The caller (which has a msg) wraps
// the call in GRB_TRY and records the message there.
#define TRY_INNER_NOMSG(GrB_method)                                                       \
    {                                                                                    \
        GrB_Info LG_GrB_Info = GrB_method;                                               \
        if (LG_GrB_Info < GrB_SUCCESS) {                                                 \
            FREE_INNER();                                                                \
            return (LG_GrB_Info);                                                        \
        }                                                                                \
    }

// Helper-level assertion with a printf-style message: on failure, record the
// message in msg, release the function's local workspace via FREE_INNER(), and
// return the given error status. Counterpart of LG_ASSERT_MSGF.
#define ASSERT_INNER_MSGF(expression, error_status, expression_format, ...)              \
    {                                                                                    \
        if (!(expression)) {                                                             \
            LG_ERROR_MSG ("LAGraph failure (file %s, line %d): "                           \
                         expression_format, __FILE__, __LINE__, __VA_ARGS__);            \
            FREE_INNER();                                                                \
            return (error_status);                                                       \
        }                                                                                \
    }

// Helper-level assertion with a plain message string. Counterpart of LG_ASSERT_MSG.
#define ASSERT_INNER_MSG(expression, error_status, expression_message)                   \
    ASSERT_INNER_MSGF (expression, error_status, "%s", expression_message)

#endif
