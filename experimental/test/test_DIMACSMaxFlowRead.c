//------------------------------------------------------------------------------
// experimental/test/test_DIMACSMaxFlowRead: tests for LAGraph_DIMACSMaxFlowRead
//------------------------------------------------------------------------------

// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause
//
// For additional details (including references to third party source code and
// other files) see the LICENSE file or contact permission@sei.cmu.edu. See
// Contributors.txt for a full list of contributors. Created, in part, with
// funding and support from the U.S. Government (see Acknowledgments.txt file).
// DM22-0790

//------------------------------------------------------------------------------

#include <acutest.h>
#include <LAGraphX.h>
#include <LAGraph_test.h>
#include <stdio.h>
#include <LG_Xtest.h>
#include "LG_internal.h"

char msg [LAGRAPH_MSG_LEN] ;

static FILE *make_tmpfile (const char *content)
{
    FILE *f = tmpfile ( ) ;
    TEST_CHECK (f != NULL) ;
    if (f != NULL)
    {
        TEST_CHECK (fputs (content, f) >= 0) ;
        TEST_CHECK (fflush (f) == 0) ;
        rewind (f) ;
    }
    return (f) ;
}

//------------------------------------------------------------------------------
// test_DIMACSMaxFlowRead_valid
//------------------------------------------------------------------------------

void test_DIMACSMaxFlowRead_valid (void)
{
    OK (LAGraph_Init (msg)) ;

    // Case 1: minimal DIMACS13 graph with format specifiers in comment
    const char *minimal =
        "c comment with %s %n %x format specifiers\n"
        "p max 2 1\n"
        "n 1 s\n"
        "n 2 t\n"
        "a 1 2 10\n" ;

    GrB_Matrix A = NULL ;
    GrB_Index s = 99, t = 99 ;
    FILE *f = make_tmpfile (minimal) ;
    OK (LAGraph_DIMACSMaxFlowRead (&A, &s, &t, f, msg)) ;
    OK (fclose (f)) ;

    TEST_CHECK (s == 0) ;
    TEST_CHECK (t == 1) ;
    GrB_Index nrows = 0, ncols = 0, nvals = 0 ;
    OK (GrB_Matrix_nrows (&nrows, A)) ;
    OK (GrB_Matrix_ncols (&ncols, A)) ;
    OK (GrB_Matrix_nvals (&nvals, A)) ;
    TEST_CHECK (nrows == 2 && ncols == 2 && nvals == 1) ;
    int32_t w = 0 ;
    OK (GrB_Matrix_extractElement_INT32 (&w, A, 0, 1)) ;
    TEST_CHECK (w == 10) ;
    OK (GrB_free (&A)) ;

    // Case 2: 4-node network with blank lines, comments, and known max flow 26
    const char *network =
        "c 4-node network with known max flow 26\n"
        "p max 4 5\n"
        "\n"
        "n 1 s\n"
        "n 4 t\n"
        "a 1 2 16\n"
        "a 1 3 13\n"
        "a 2 3 10\n"
        "a 2 4 12\n"
        "a 3 4 14\n" ;

    f = make_tmpfile (network) ;
    OK (LAGraph_DIMACSMaxFlowRead (&A, &s, &t, f, msg)) ;
    OK (fclose (f)) ;

    TEST_CHECK (s == 0) ;
    TEST_CHECK (t == 3) ;
    OK (GrB_Matrix_nrows (&nrows, A)) ;
    OK (GrB_Matrix_ncols (&ncols, A)) ;
    OK (GrB_Matrix_nvals (&nvals, A)) ;
    TEST_CHECK (nrows == 4 && ncols == 4 && nvals == 5) ;

    OK (GrB_Matrix_extractElement_INT32 (&w, A, 0, 1)) ;
    TEST_CHECK (w == 16) ;
    OK (GrB_Matrix_extractElement_INT32 (&w, A, 0, 2)) ;
    TEST_CHECK (w == 13) ;
    OK (GrB_Matrix_extractElement_INT32 (&w, A, 1, 2)) ;
    TEST_CHECK (w == 10) ;
    OK (GrB_Matrix_extractElement_INT32 (&w, A, 1, 3)) ;
    TEST_CHECK (w == 12) ;
    OK (GrB_Matrix_extractElement_INT32 (&w, A, 2, 3)) ;
    TEST_CHECK (w == 14) ;

#if LG_SUITESPARSE_GRAPHBLAS_V10
    LAGraph_Graph G = NULL ;
    OK (LAGraph_New (&G, &A, LAGraph_ADJACENCY_DIRECTED, msg)) ;
    OK (LAGraph_Cached_AT (G, msg)) ;
    OK (LAGraph_Cached_EMin (G, msg)) ;
    double flow = 0.0 ;
    OK (LAGr_MaxFlow (&flow, NULL, NULL, G, s, t, msg)) ;
    TEST_CHECK (flow == 26.0) ;
    OK (LAGraph_Delete (&G, msg)) ;
#else
    OK (GrB_free (&A)) ;
#endif

    // Case 3: zero-edge DIMACS graph
    const char *zero_edges =
        "p max 2 0\n"
        "n 1 s\n"
        "n 2 t\n" ;

    f = make_tmpfile (zero_edges) ;
    OK (LAGraph_DIMACSMaxFlowRead (&A, &s, &t, f, msg)) ;
    OK (fclose (f)) ;

    TEST_CHECK (s == 0) ;
    TEST_CHECK (t == 1) ;
    OK (GrB_Matrix_nrows (&nrows, A)) ;
    OK (GrB_Matrix_ncols (&ncols, A)) ;
    OK (GrB_Matrix_nvals (&nvals, A)) ;
    TEST_CHECK (nrows == 2 && ncols == 2 && nvals == 0) ;
    OK (GrB_free (&A)) ;

    OK (LAGraph_Finalize (msg)) ;
}

//------------------------------------------------------------------------------
// test_DIMACSMaxFlowRead_failures
//------------------------------------------------------------------------------

void test_DIMACSMaxFlowRead_failures (void)
{
    OK (LAGraph_Init (msg)) ;

    GrB_Matrix A = NULL ;
    GrB_Index s = 0, t = 0 ;
    FILE *f = make_tmpfile ("p max 2 0\nn 1 s\nn 2 t\n") ;

    // NULL pointer arguments
    TEST_CHECK (LAGraph_DIMACSMaxFlowRead (NULL, &s, &t, f, msg)
        == GrB_NULL_POINTER) ;
    TEST_CHECK (LAGraph_DIMACSMaxFlowRead (&A, NULL, &t, f, msg)
        == GrB_NULL_POINTER) ;
    TEST_CHECK (LAGraph_DIMACSMaxFlowRead (&A, &s, NULL, f, msg)
        == GrB_NULL_POINTER) ;
    TEST_CHECK (LAGraph_DIMACSMaxFlowRead (&A, &s, &t, NULL, msg)
        == GrB_NULL_POINTER) ;
    OK (fclose (f)) ;

    const char *invalid_cases [ ] =
    {
        // duplicate p line
        "p max 2 0\np max 2 0\nn 1 s\nn 2 t\n",
        // n before p
        "n 1 s\np max 2 0\nn 2 t\n",
        // a before p
        "a 1 2 5\np max 2 1\nn 1 s\nn 2 t\n",
        // missing s
        "p max 2 1\nn 2 t\na 1 2 5\n",
        // missing t
        "p max 2 1\nn 1 s\na 1 2 5\n",
        // duplicate s
        "p max 2 0\nn 1 s\nn 2 s\nn 2 t\n",
        // duplicate t
        "p max 2 0\nn 1 s\nn 1 t\nn 2 t\n",
        // invalid node type
        "p max 2 0\nn 1 x\nn 2 t\n",
        // out-of-bounds 1-based node IDs
        "p max 2 1\nn 0 s\nn 2 t\na 1 2 5\n",
        "p max 2 1\nn 1 s\nn 3 t\na 1 2 5\n",
        "p max 2 1\nn 1 s\nn 2 t\na 0 2 5\n",
        "p max 2 1\nn 1 s\nn 2 t\na 1 3 5\n",
        // edge count mismatch (too few)
        "p max 2 2\nn 1 s\nn 2 t\na 1 2 5\n",
        // edge count mismatch (too many)
        "p max 2 1\nn 1 s\nn 2 t\na 1 2 5\na 2 1 3\n",
        // format-string payloads on p, n, a lines
        "p %n%n%s\nn 1 s\nn 2 t\n",
        "p max 2 0\nn %n%s\nn 2 t\n",
        "p max 2 1\nn 1 s\nn 2 t\na %n%s\n",
        NULL
    } ;

    for (int k = 0 ; invalid_cases [k] != NULL ; k++)
    {
        f = make_tmpfile (invalid_cases [k]) ;
        int status = LAGraph_DIMACSMaxFlowRead (&A, &s, &t, f, msg) ;
        TEST_CHECK (status == GrB_INVALID_VALUE) ;
        TEST_MSG ("invalid case %d: expected GrB_INVALID_VALUE, got %d [%s]",
            k, status, msg) ;
        TEST_CHECK (A == NULL) ;
        OK (fclose (f)) ;
        GrB_free (&A) ;
    }

    // duplicate arc (rejected by GrB_Matrix_build_INT32 with NULL dup)
    f = make_tmpfile ("p max 2 2\nn 1 s\nn 2 t\na 1 2 5\na 1 2 5\n") ;
    int status = LAGraph_DIMACSMaxFlowRead (&A, &s, &t, f, msg) ;
    TEST_CHECK (status != GrB_SUCCESS) ;
    TEST_CHECK (A == NULL) ;
    OK (fclose (f)) ;
    GrB_free (&A) ;

    OK (LAGraph_Finalize (msg)) ;
}

//------------------------------------------------------------------------------
// TEST_LIST
//------------------------------------------------------------------------------

TEST_LIST =
{
    { "DIMACSMaxFlowRead_valid", test_DIMACSMaxFlowRead_valid },
    { "DIMACSMaxFlowRead_failures", test_DIMACSMaxFlowRead_failures },
    { NULL, NULL }
} ;
