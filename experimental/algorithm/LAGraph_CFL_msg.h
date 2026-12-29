//----------------------------------------------------------------------------
// LAGraph_CFL_msg: shared msg-buffer append helper for the CFL-r family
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

#ifndef LAGRAPH_CFL_MSG_H
#define LAGRAPH_CFL_MSG_H

#include <stdarg.h>
#include <stddef.h>
#include <stdio.h>
#include "LAGraph.h"   // for LAGRAPH_MSG_LEN

//------------------------------------------------------------------------------
// LAGraph_CFL_add_to_msg: append a printf-style fragment to the LAGraph msg
// buffer.
//
// If *msg_len is 0 on entry, the fragment is prefixed with
// "LAGraph failure (file %s, line %d): " using the file and line passed by
// the caller (pass __FILE__ and __LINE__). Appends are truncated at
// LAGRAPH_MSG_LEN; once the buffer is full, further appends are no-ops.
// A NULL msg buffer is accepted and ignored.

static inline void LAGraph_CFL_add_to_msg (char *msg, size_t *msg_len,
    const char *file, int line, const char *fmt, ...)
{
    va_list args;
    if (msg != NULL && *msg_len == 0)
    {
        *msg_len += snprintf (msg, LAGRAPH_MSG_LEN,
            "LAGraph failure (file %s, line %d): ", file, line);
    }
    if (msg != NULL && *msg_len < LAGRAPH_MSG_LEN)
    {
        va_start (args, fmt);
        *msg_len += vsnprintf (msg + *msg_len, LAGRAPH_MSG_LEN - *msg_len,
            fmt, args);
        va_end (args);
    }
}

#endif
