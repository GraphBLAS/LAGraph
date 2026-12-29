//------------------------------------------------------------------------------
// LAGraphX.h: include file for LAGraph experimental code
//------------------------------------------------------------------------------

// LAGraph, (c) 2019-2025 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause
//
// For additional details (including references to third party source code and
// other files) see the LICENSE file or contact permission@sei.cmu.edu. See
// Contributors.txt for a full list of contributors. Created, in part, with
// funding and support from the U.S. Government (see Acknowledgments.txt file).
// DM22-0790

//------------------------------------------------------------------------------

#ifndef LAGRAPHX_H
#define LAGRAPHX_H

#include <GraphBLAS.h>
#include <LAGraph.h>

void     GB_Global_hack_set (int k, int64_t hack) ;
int64_t  GB_Global_hack_get (int k) ;

#if ( _MSC_VER && !__INTEL_COMPILER && LGX_DLL )
    #ifdef LGX_LIBRARY
        // compiling LAGraph itself, exporting symbols to user apps
        #define LAGRAPHX_PUBLIC __declspec ( dllexport )
    #else
        // compiling the user application, importing symbols from LAGraph
        #define LAGRAPHX_PUBLIC __declspec ( dllimport )
    #endif
#else
    // for other compilers
    #define LAGRAPHX_PUBLIC
#endif

//==============================================================================
// for C++ applications:
//==============================================================================

#if defined ( __cplusplus )
extern "C"
{
#endif

//==============================================================================
// Experimental methods: in experimental/algorithm and experimental/utility
//==============================================================================

// Do not rely on these in production.  These methods are still under
// development, and is intended only for illustration or testing, not
// benchmarking.  Do not use for benchmarking without asking the authors.

#if defined ( COVERAGE )
// for testing only
LAGRAPHX_PUBLIC extern bool random_hack ;
#endif

LAGRAPHX_PUBLIC
GrB_Info LAGraph_Random_Matrix    // random matrix of any built-in type
(
    // output
    GrB_Matrix *A,      // A is constructed on output
    // input
    GrB_Type type,      // type of matrix to construct
    GrB_Index nrows,    // # of rows of A
    GrB_Index ncols,    // # of columns of A
    double density,     // density: build a sparse matrix with
                        // density*nrows*cols values if not INFINITY;
                        // build a dense matrix if INFINITY.
    uint64_t seed,      // random number seed
    char *msg
) ;

//****************************************************************************
// binary file I/O
//****************************************************************************

// The LAGraph *.lagraph file consists of an ASCII JSON header, followed by
// one or more serialized "blobs" created by GrB_Matrix_serialize (or
// GxB_Matrix_serialize if using SuiteSparse:GraphBLAS).  The file can only be
// read back into LAGraph when using the same GraphBLAS library used to create
// it.

// To create a binary file containing one or more GrB_Matrix objects, the user
// application must first open the file f, create the ascii JSON header with
// LAGraph_SWrite_Header*, and then write one or more binary serialized
// GrB_Matrix blobs from  using LAGraph_SWrite_Matrix.

// Example:

/*
    // serialize the matrices A (of type GrB_FP64) and B (of type GrB_BOOL)
    void *Ablob, *Bblob ;
    GrB_Index Ablob_size, Bblob_size ;
    GxB_Matrix_serialize (&Ablob, &Ablob_size, A, NULL) ;
    GxB_Matrix_serialize (&Bblob, &Bblob_size, B, NULL) ;

    // open the file and write the JSON header
    FILE *f = fopen ("mymatrices.lagraph", "w") ;
    LAGraph_SWrite_HeaderStart (f, "mystuff", msg) ;
    LAGraph_SWrite_HeaderItem (f, LAGraph_matrix_kind, "A", "double", 0,
        Ablob_size, msg) ;
    LAGraph_SWrite_HeaderItem (f, LAGraph_matrix_kind, "B", "bool", 0,
        Bblob_size, msg) ;
    LAGraph_SWrite_HeaderEnd (f, msg) ;

    // write the matrices in binary
    LAGraph_SWrite_Item (f, Ablob, Ablob_size, msg) ;
    LAGraph_SWrite_Item (f, Bblob, Bblob_size, msg) ;

    fclose (f) ;
*/

typedef enum
{
    LAGraph_unknown_kind = -1,  // unknown kind
    LAGraph_matrix_kind = 0,    // a serialized GrB_Matrix
    LAGraph_vector_kind = 1,    // a serialized GrB_Vector (SS:GrB only)
    LAGraph_text_kind = 2,      // text (char *), possibly compressed
}
LAGraph_Contents_kind ;

typedef struct
{
    // serialized matrix/vector, or pointer to text, and its size
    void *blob ;
    size_t blob_size ;

    // kind of item: matrix, vector, text, or unknown
    LAGraph_Contents_kind kind ;

    // if kind is text: compression used
    // -1: none, 0: default for library, 1000: LZ4, 200x: LZ4HC:x
    int compression ;

    // name of the object
    char name [LAGRAPH_MAX_NAME_LEN+4] ;

    // if kind is matrix or vector: type name
    char type_name [LAGRAPH_MAX_NAME_LEN+4] ;
}
LAGraph_Contents ;

LAGRAPHX_PUBLIC
int LAGraph_SWrite_HeaderStart  // write the first part of the JSON header
(
    FILE *f,                    // file to write to
    const char *name,           // name of this collection of matrices
    char *msg
) ;

LAGRAPHX_PUBLIC
int LAGraph_SWrite_HeaderItem   // write a single item to the JSON header
(
    // inputs:
    FILE *f,                    // file to write to
    LAGraph_Contents_kind kind, // matrix, vector, or text
    const char *name,           // name of the matrix/vector/text; matrices from
                                // sparse.tamu.edu use the form "Group/Name"
    const char *type,           // name of type of the matrix/vector
    int compression,            // text compression method
    GrB_Index blob_size,        // exact size of serialized blob for this item
    char *msg
) ;

LAGRAPHX_PUBLIC
int LAGraph_SWrite_HeaderItem   // write a single item to the JSON header
(
    // inputs:
    FILE *f,                    // file to write to
    LAGraph_Contents_kind kind, // matrix, vector, or text
    const char *name,           // name of the matrix/vector/text; matrices from
                                // sparse.tamu.edu use the form "Group/Name"
    const char *type,           // name of type of the matrix/vector
    // todo: text not yet supported by LAGraph_SWrithe_HeaderItem
    int compression,            // text compression method
    GrB_Index blob_size,        // exact size of serialized blob for this item
    char *msg
) ;

LAGRAPHX_PUBLIC
int LAGraph_SWrite_HeaderEnd    // write the end of the JSON header
(
    FILE *f,                    // file to write to
    char *msg
) ;

LAGRAPHX_PUBLIC
int LAGraph_SWrite_Item  // write the serialized blob of a matrix/vector/text
(
    // input:
    FILE *f,                // file to write to
    const void *blob,       // serialized blob from G*B_Matrix_serialize
    GrB_Index blob_size,    // exact size of the serialized blob
    char *msg
) ;

LAGRAPHX_PUBLIC
int LAGraph_SRead   // read a set of matrices from a *.lagraph file
(
    FILE *f,                        // file to read from
    // output
    char **collection,              // name of collection (allocated string)
    LAGraph_Contents **Contents,    // array contents of contents
    GrB_Index *ncontents,           // # of items in the Contents array
    char *msg
) ;

LAGRAPHX_PUBLIC
void LAGraph_SFreeContents      // free the Contents returned by LAGraph_SRead
(
    // input/output
    LAGraph_Contents **Contents,    // array of size ncontents
    GrB_Index ncontents
) ;

LAGRAPHX_PUBLIC
int LAGraph_SSaveSet            // save a set of matrices from a *.lagraph file
(
    // inputs:
    char *filename,             // name of file to write to
    GrB_Matrix *Set,            // array of GrB_Matrix of size nmatrices
    GrB_Index nmatrices,        // # of matrices to write to *.lagraph file
//  todo: handle vectors and text in LAGraph_SSaveSet
    char *collection,           // name of this collection of matrices
    char *msg
) ;

int LAGraph_SLoadSet            // load a set of matrices from a *.lagraph file
(
    // input:
    char *filename,             // name of file to read from
    // outputs:
    GrB_Matrix **Set_handle,        // array of GrB_Matrix of size nmatrices
    GrB_Index *nmatrices_handle,    // # of matrices loaded from *.lagraph file
//  todo: handle vectors and text in LAGraph_SLoadSet
//  GrB_Vector **Set_handle,        // array of GrB_Vector of size nvector
//  GrB_Index **nvectors_handle,    // # of vectors loaded from *.lagraph file
//  char **Text_handle,             // array of pointers to (char *) strings
//  GrB_Index **ntext_handle,       // # of texts loaded from *.lagraph file
    char **collection_handle,   // name of this collection of matrices
    char *msg
) ;

LAGRAPHX_PUBLIC
void LAGraph_SFreeSet           // free a set of matrices
(
    // input/output
    GrB_Matrix **Set_handle,    // array of GrB_Matrix of size nmatrices
    GrB_Index nmatrices         // # of matrices in the set
) ;

LAGRAPHX_PUBLIC
int LAGraph_Incidence_Matrix
(
    GrB_Matrix *result,
    LAGraph_Graph graph,
    char *msg
) ;

LAGRAPHX_PUBLIC
int LAGraph_Hash_Vector
(
    uint64_t *hash,
    GrB_Vector v,
    char *msg
) ;

LAGRAPHX_PUBLIC
int LAGraph_FastAssign_Monoid
(
    // output
    // Vector to be built (or assigned): initialized with correct dimensions.
    GrB_Vector c, 
    // inputs
    const GrB_Vector mask,
    const GrB_BinaryOp accum, 
    const GrB_Vector I_vec, // Indecies  (duplicates allowed)
    const GrB_Vector X_vec, // Values
    // Optional (Give me a ramp with size > x.size for faster calculations) 
    const GrB_Vector ramp, 
    const GrB_Monoid dup, // Applied to duplicates
    const GrB_Descriptor desc,
    char *msg
) ;

LAGRAPHX_PUBLIC
int LAGraph_FastAssign_Semiring
(
    // output
    // Vector to be built (or assigned): initialized with correct dimensions.
    GrB_Vector c, 
    // inputs
    const GrB_Vector mask,
    const GrB_BinaryOp accum, 
    const GrB_Vector I_vec, // Indecies  (duplicates allowed)
    const GrB_Vector X_vec, // Values
    // Optional (Give me a ramp with size > x.size for faster calculations) 
    const GrB_Vector ramp, 
    // monoid is applied to duplicates. Binary op should be SECOND.
    const GrB_Semiring dup, 
    const GrB_Descriptor desc,
    char *msg
) ;

//****************************************************************************
// Algorithms
//****************************************************************************

//****************************************************************************
/**
 * Given a symmetric graph A with no-self edges, compute all k-trusses of A.
 *
 * @param[out]  Cset    size n, output k-truss subgraphs.
 * @param[out]  kmax    smallest k where k-truss is empty
 * @param[out]  ntris   Array of size n (on input), ntris [k] is num triangles in k-truss
 * @param[out]  nedges  Array of size n (on input), nedges [k] is num edges in k-truss
 * @param[out]  nstepss Array of size n (on input), nstepss [k] is num steps for k-truss
 * @param[in]   G       input graph, A, not modified.  Must be undirected
 *                      or directed with symmetric structure, no self edges.
 * @param[in,out] msg   any error messages.
 *
 * @retval GrB_SUCCESS      if completed successfully (equal or not)
 * @retval GrB_NULL_POINTER if kmax, ntris, nedges, nsteps is NULL
 */
LAGRAPHX_PUBLIC
int LAGraph_AllKTruss   // compute all k-trusses of a graph
(
    // outputs
    GrB_Matrix *Cset,   // size n, output k-truss subgraphs
    int64_t *kmax,      // smallest k where k-truss is empty
    int64_t *ntris,     // size max(n,4), ntris [k] is #triangles in k-truss
    int64_t *nedges,    // size max(n,4), nedges [k] is #edges in k-truss
    int64_t *nstepss,   // size max(n,4), nstepss [k] is #steps for k-truss
    // input
    LAGraph_Graph G,    // input graph
    char *msg
) ;

//****************************************************************************
/**
 * Given an undirected graph G with no-self edges, LAGraph_KTruss finds the
 * k-truss subgraph of G.
 *
 * @param[out]  C       k-truss subgraph, of type GrB_UINT32
 * @param[in]   G       input graph, not modified
 * @param[in]   k       the truss to find
 * @param[in,out] msg   any error messages.
 *
 * @retval GrB_SUCCESS      if completed successfully (equal or not)
 * @retval GrB_NULL_POINTER if C or C_type is NULL
 * @return Any GraphBLAS errors that may have been encountered
 */
LAGRAPHX_PUBLIC
int LAGraph_KTruss      // compute the k-truss of a graph
(
    // outputs:
    GrB_Matrix *C,      // output k-truss subgraph, C
    // inputs:
    LAGraph_Graph G,    // input graph
    uint32_t k,         // find the k-truss, where k >= 3
    char *msg
) ;

//****************************************************************************
// Connected components
//****************************************************************************

/**
 * Determine connected components in an undirected graph.
 *
 * @param[out] result    array of component identifiers for each vertex (allocated
 *                       by the algorithm, ownership returned to caller).
 * @param[in]  A         the graph (symmetric)
 * @param[in]  sanitize  If true, test to ensure A is symmetric
 * @param[in,out] msg    any error messages.
 *
 * @retval GrB_SUCCESS      if completed successfully
 * @retval GrB_NULL_POINTER if result is NULL
 */
LAGRAPHX_PUBLIC
int LAGraph_cc_lacc (
    GrB_Vector *result,
    GrB_Matrix A,
    bool sanitize,
    char *msg
) ;

//****************************************************************************
// Bellman Ford variants
//****************************************************************************

/**
 * Bellman-Ford single source shortest paths, returning just the shortest path
 * lengths.
 *
 * @param[out]  pd_output    the pointer to the vector of distance (created internally)
 * @param[in]   A            matrix for the graph
 * @param[in]   s            index of the source
 *
 * @retval GrB_SUCCESS        if completed successfully
 * @retval GrB_NULL_POINTER   If pd_output or A is NULL
 * @retval GrB_INVALID_VALUE  if A is not square, s is not a valid vertex index
 * @retval GrB_NO_VALUE       if A has a negative weight cycle
 */
LAGRAPHX_PUBLIC
GrB_Info LAGraph_BF_basic
(
    GrB_Vector *pd_output,
    const GrB_Matrix A,
    const GrB_Index s
) ;

/**
 * Bellman-Ford single source shortest paths, returning just the shortest path
 * lengths.
 *
 * @param[out]  pd_output    the pointer to the vector of distance (created internally)
 * @param[in]   A            matrix for the graph (optional-ish)
 * @param[in]   AT           transpose of A (optional-ish)
 * @param[in]   s            index of the source
 *
 * @retval GrB_SUCCESS        if completed successfully
 * @retval GrB_NULL_POINTER   If pd_output is NULL or both A and AT are NULL
 * @retval GrB_INVALID_VALUE  if A is not square, s is not a valid vertex index
 * @retval GrB_NO_VALUE       if A has a negative weight cycle
 *
 */
LAGRAPHX_PUBLIC
GrB_Info LAGraph_BF_basic_pushpull
(
    GrB_Vector *pd_output,
    const GrB_Matrix A,
    const GrB_Matrix AT,
    const GrB_Index s
) ;

/**
 * Bellman-Ford single source shortest paths, returning just the shortest path
 * lengths.
 *
 * @param[out]  pd_output    the pointer to the vector of distance (created internally)
 * @param[in]   AT           transposed adjacency matrix for the graph
 * @param[in]   s            index of the source
 *
 * @retval GrB_SUCCESS        if completed successfully
 * @retval GrB_NULL_POINTER   If pd_output or AT is NULL
 * @retval GrB_INVALID_VALUE  if A is not square, s is not a valid vertex index
 * @retval GrB_NO_VALUE       if A has a negative weight cycle
 *
 */
LAGRAPHX_PUBLIC
GrB_Info LAGraph_BF_basic_mxv
(
    GrB_Vector *pd_output,      //the pointer to the vector of distance
    const GrB_Matrix AT,        //transposed adjacency matrix for the graph
    const GrB_Index s           //given index of the source
) ;

/**
 * Bellman-Ford single source shortest paths, returning both the path lengths
 * and the shortest-path tree.
 *
 * @param[out]  pd_output    the pointer to the vector of distance (created internally)
 * @param[out]  ppi_output   the pointer to the vector of parent (created internally)
 * @param[out]  ph_output    the pointer to the vector of hops (created internally)
 * @param[in]   A            adjacency matrix for the graph
 * @param[in]   s            index of the source
 *
 * @retval GrB_SUCCESS        if completed successfully
 * @retval GrB_NULL_POINTER   If pd_output, ppi_output, ph_output, or A is NULL
 * @retval GrB_INVALID_VALUE  if A is not square, s is not a valid vertex index
 * @retval GrB_OUT_OF_MEMORY  if allocation fails
 * @retval GrB_NO_VALUE       if A has a negative weight cycle
 *
 */
LAGRAPHX_PUBLIC
GrB_Info LAGraph_BF_full
(
    GrB_Vector *pd_output,
    GrB_Vector *ppi_output,
    GrB_Vector *ph_output,
    const GrB_Matrix A,
    const GrB_Index s
) ;

/**
 * Bellman-Ford single source shortest paths, returning both the path lengths
 * and the shortest-path tree.
 *
 * @param[out]  pd_output    the pointer to the vector of distance (created internally)
 * @param[out]  ppi_output   the pointer to the vector of parent (created internally)
 * @param[out]  ph_output    the pointer to the vector of hops (created internally)
 * @param[in]   A            adjacency matrix for the graph
 * @param[in]   s            index of the source
 *
 * @retval GrB_SUCCESS        if completed successfully
 * @retval GrB_NULL_POINTER   If pd_output, ppi_output, ph_output, or A is NULL
 * @retval GrB_INVALID_VALUE  if A is not square, s is not a valid vertex index
 * @retval GrB_OUT_OF_MEMORY  if allocation fails
 * @retval GrB_NO_VALUE       if A has a negative weight cycle
 *
 */
LAGRAPHX_PUBLIC
GrB_Info LAGraph_BF_full1
(
    GrB_Vector *pd_output,
    GrB_Vector *ppi_output,
    GrB_Vector *ph_output,
    const GrB_Matrix A,
    const GrB_Index s
) ;

/**
 * Bellman-Ford single source shortest paths, returning both the path lengths
 * and the shortest-path tree.
 *
 * @param[out]  pd_output    the pointer to the vector of distance (created internally)
 * @param[out]  ppi_output   the pointer to the vector of parent (created internally)
 * @param[out]  ph_output    the pointer to the vector of hops (created internally)
 * @param[in]   A            adjacency matrix for the graph
 * @param[in]   s            index of the source
 *
 * @retval GrB_SUCCESS        if completed successfully
 * @retval GrB_NULL_POINTER   If pd_output, ppi_output, ph_output, or A is NULL
 * @retval GrB_INVALID_VALUE  if A is not square, s is not a valid vertex index
 * @retval GrB_OUT_OF_MEMORY  if allocation fails
 * @retval GrB_NO_VALUE       if A has a negative weight cycle
 *
 */
LAGRAPHX_PUBLIC
GrB_Info LAGraph_BF_full1a
(
    GrB_Vector *pd_output,
    GrB_Vector *ppi_output,
    GrB_Vector *ph_output,
    const GrB_Matrix A,
    const GrB_Index s
) ;

/**
 * Bellman-Ford single source shortest paths, returning both the path lengths
 * and the shortest-path tree.
 *
 * @param[out]  pd_output    the pointer to the vector of distance (created internally)
 * @param[out]  ppi_output   the pointer to the vector of parent (created internally)
 * @param[out]  ph_output    the pointer to the vector of hops (created internally)
 * @param[in]   A            adjacency matrix for the graph
 * @param[in]   s            index of the source
 *
 * @retval GrB_SUCCESS        if completed successfully
 * @retval GrB_NULL_POINTER   If pd_output, ppi_output, ph_output, or A is NULL
 * @retval GrB_INVALID_VALUE  if A is not square, s is not a valid vertex index
 * @retval GrB_OUT_OF_MEMORY  if allocation fails
 * @retval GrB_NO_VALUE       if A has a negative weight cycle
 *
 */
LAGRAPHX_PUBLIC
GrB_Info LAGraph_BF_full2
(
    GrB_Vector *pd_output,      //the pointer to the vector of distance
    GrB_Vector *ppi_output,     //the pointer to the vector of parent
    GrB_Vector *ph_output,      //the pointer to the vector of hops
    const GrB_Matrix A,         //matrix for the graph
    const GrB_Index s           //given index of the source
) ;

/**
 * Bellman-Ford single source shortest paths, returning both the path lengths
 * and the shortest-path tree.
 *
 * @param[out]  pd_output    the pointer to the vector of distance (created internally)
 * @param[out]  ppi_output   the pointer to the vector of parent (created internally)
 * @param[out]  ph_output    the pointer to the vector of hops (created internally)
 * @param[in]   AT           transpose of the adjacency matrix for the graph
 * @param[in]   s            index of the source
 *
 * @retval GrB_SUCCESS        if completed successfully
 * @retval GrB_NULL_POINTER   If pd_output, ppi_output, ph_output, or AT is NULL
 * @retval GrB_INVALID_VALUE  if A is not square, s is not a valid vertex index
 * @retval GrB_OUT_OF_MEMORY  if allocation fails
 * @retval GrB_NO_VALUE       if A has a negative weight cycle
 *
 */
LAGRAPHX_PUBLIC
GrB_Info LAGraph_BF_full_mxv
(
    GrB_Vector *pd_output,
    GrB_Vector *ppi_output,
    GrB_Vector *ph_output,
    const GrB_Matrix AT,
    const GrB_Index s
) ;

/**
 * Bellman-Ford single source shortest paths, returning both the path lengths
 * and the shortest-path tree (integer weights).
 *
 * @param[out]  pd       pointer to distance vector d, d(k) = shortest distance
 *                       between s and k if k is reachable from s
 * @param[out]  ppi      pointer to parent index vector pi, pi(k) = parent of
 *                       node k in the shortest path tree
 * @param[in]   s        index of the source
 * @param[in]   n        number of nodes
 * @param[in]   nz       number of edges
 * @param[in]   Ilist    row index vector (size n)
 * @param[in]   J        column index vector (size nz)
 * @param[in]   W        weight vector (size nz), W(i) = weight of edge
 *                       (Ilist(i),J(i))
 *
 * @retval GrB_SUCCESS        if completed successfully
 * @retval GrB_NULL_POINTER   If pd, ppi, Ilist, J, or W is NULL
 * @retval GrB_INVALID_VALUE  if s is not a valid vertex index
 * @retval GrB_OUT_OF_MEMORY  if allocation fails.
 * @retval GrB_NO_VALUE       if A has a negative weight cycle
 *
 */
LAGRAPHX_PUBLIC
GrB_Info LAGraph_BF_pure_c
(
    int32_t **pd,

    int64_t **ppi,

    const int64_t s,
    const int64_t n,
    const int64_t nz,
    const int64_t *Ilist,
    const int64_t *J,
    const int32_t *W
) ;

/**
 * Bellman-Ford single source shortest paths, returning both the path lengths
 * and the shortest-path tree (double weights).
 *
 * @param[out]  pd       pointer to distance vector d, d(k) = shortest distance
 *                       between s and k if k is reachable from s
 * @param[out]  ppi      pointer to parent index vector pi, pi(k) = parent of
 *                       node k in the shortest path tree
 * @param[in]   s        index of the source
 * @param[in]   n        number of nodes
 * @param[in]   nz       number of edges
 * @param[in]   Ilist    row index vector (size n)
 * @param[in]   J        column index vector (size nz)
 * @param[in]   W        weight vector (size nz), W(i) = weight of edge
 *                       (Ilist(i),J(i))
 *
 * @retval GrB_SUCCESS        if completed successfully
 * @retval GrB_NULL_POINTER   If pd, ppi, Ilist, J, or W is NULL
 * @retval GrB_INVALID_VALUE  if s is not a valid vertex index
 * @retval GrB_OUT_OF_MEMORY  if allocation fails.
 * @retval GrB_NO_VALUE       if A has a negative weight cycle
 *
 */
LAGRAPHX_PUBLIC
GrB_Info LAGraph_BF_pure_c_double
(
    double **pd,

    int64_t **ppi,

    const int64_t s,
    const int64_t n,
    const int64_t nz,
    const int64_t *Ilist,
    const int64_t *J,
    const double  *W
) ;

//****************************************************************************
/**
 * Community detection using label propagation algorithm
 *
 * @param[out]  CDLP_handle  community vector
 * @param[in]   G            the graph
 * @param[in]   itermax      max number of iterations (0 computes nothing)
 * @param[in,out] msg        any error messages.
 *
 * @retval GrB_SUCCESS        if completed successfully
 * @retval GrB_NULL_POINTER   If t or CDLP_handle is NULL
 * @retval GrB_INVALID_OBJECT If A is not stored in CSR format
 * @retval GrB_OUT_OF_MEMORY  if allocation fails.
 * @retval GrB_NO_VALUE       if A has a negative weight cycle
 */
LAGRAPHX_PUBLIC
int LAGraph_cdlp
(
    GrB_Vector *CDLP_handle,
    LAGraph_Graph G,
    int itermax,
    char *msg
) ;

LAGRAPHX_PUBLIC
int LAGraph_cdlp_withsort
(
    GrB_Vector *CDLP_handle,
    LAGraph_Graph G,
    int itermax,
    char *msg
) ;


//------------------------------------------------------------------------------
// LAGr_PageRankGX: PageRank as defined in LDBC Graphalytics (GX)
//------------------------------------------------------------------------------

/** LAGr_PageRankGX: computes the PageRank of a directed graph G as defined in
 * the LDBC Graphalytics benchmark.
 *
 * @param[out] centrality   centrality(i) is the PageRank of node i.
 * @param[out] iters        number of iterations taken.
 * @param[in] G             input graph.
 * @param[in] damping       damping factor (typically 0.85).
 * @param[in] itermax       maximum number of iterations (typically 100).
 * @param[in,out] msg       any error messages.
 *
 * @retval GrB_SUCCESS if successful.
 * @retval GrB_NULL_POINTER if G, centrality, and/our iters are NULL.
 * @retval LAGRAPH_NOT_CACHED if G->AT is required but not present,
 *      or if G->out_degree is not present.
 * @retval LAGRAPH_INVALID_GRAPH Graph is invalid
 *              (@sphinxref{LAGraph_CheckGraph} failed).
 * @returns any GraphBLAS errors that may have been encountered.
 */
LAGRAPHX_PUBLIC
int LAGr_PageRankGX
(
    // output:
    GrB_Vector *centrality,
    int *iters,
    // input:
    const LAGraph_Graph G,
    float damping,
    int itermax,
    char *msg
) ;

//****************************************************************************
/**
 * Sparse deep neural network inference. Performs ReLU inference using input
 * feature vectors Y0.
 *
 * @param[out]  Yhandle      Y, created on output
 * @param[in]   W            W [0..nlayers-1], each nneurons-by-nneurons
 * @param[in]   Bias         Bias [0..nlayers-1], diagonal nneurons-by-nneurons
 * @param[in]   nlayers      number of layers
 * @param[in]   Y0           input features: nfeatures-by-nneurons
 *
 * @retval GrB_SUCCESS         if completed successfully
 * @retval GrB_NOT_IMPLEMENTED vanilla version has not been implemented yet
 * @retval GrB_NULL_POINTER    If Yhandle, W, Bias, or Y0 is NULL
 * @retval GrB_DOMAIN_MISMATCH if type of Y0 is not FP32 or FP64, or the types of
 *                             W or Bias arent the same as Y0
 */
LAGRAPHX_PUBLIC
GrB_Info LAGraph_dnn
(
    // output
    GrB_Matrix *Yhandle,
    // input: not modified
    GrB_Matrix *W,
    GrB_Matrix *Bias,
    int nlayers,
    GrB_Matrix Y0
) ;

//****************************************************************************
/**
 * Compute all-pairs shortest paths using Floyd-Warshall method
 *
 * @param[in]   G       input graph, with edge weights
 * @param[out]  D       output graph, created on output
 * @param[out]  D_type  type of scalar stored in D (see source for explanation)
 *
 * @retval GrB_SUCCESS         if completed successfully
 * @retval GrB_NOT_IMPLEMENTED vanilla version has not been implemented yet
 * @retval GrB_NULL_POINTER    If D or D_type is NULL
 * @retval GrB_INVALID_VALUE   If G is not square
 */
LAGRAPHX_PUBLIC
GrB_Info LAGraph_FW
(
    const GrB_Matrix G,
    GrB_Matrix *D,
    GrB_Type   *D_type
) ;

//****************************************************************************
/**
 * Compute the local clustering coefficient for all nodes in a graph.
 *
 * @param[out]  LCC_handle   output vector holding coefficients
 * @param[in]   G            the graph
 * @param[in,out] msg        any error messages.
 *
 * @retval GrB_SUCCESS        if completed successfully
 * @retval GrB_NOT_IMPLEMENTED vanilla version has not been implemented yet
 * @retval GrB_NULL_POINTER   If LCC_handle or LCC_type is NULL
 * @retval GrB_INVALID_VALUE  If A is not stored in CSR format
 */
LAGRAPHX_PUBLIC
int LAGraph_lcc            // compute lcc for all nodes in A
(
    GrB_Vector *LCC_handle,     // output vector
    LAGraph_Graph G,            // input graph
    char *msg
) ;

//****************************************************************************

LAGRAPHX_PUBLIC
int LAGraph_msf
(
    GrB_Matrix *forest_edges, // output: an unsymmetrical matrix, containing
                        // the edges in the spanning forest
    GrB_Vector *componentId,  // output: The connected component of each node
    GrB_Matrix A,       // input matrix
    bool sanitize,      // if true, ensure A is symmetric
    char *msg
) ;

//****************************************************************************

LAGRAPHX_PUBLIC
int LAGraph_scc (
    GrB_Vector *result,     // output: array of component identifiers
    GrB_Matrix A,           // input matrix
    char *msg
) ;

//****************************************************************************
LAGRAPHX_PUBLIC
int LAGraph_RegularPathQuery    // nodes reachable from the starting by the
                                // path satisfying regular expression
(
    // output:
    GrB_Vector *reachable,      // reachable(i) = true if node i is reachable
                                // from one of the starting nodes by a path
                                // satisfying regular constraints
    // input:
    LAGraph_Graph *R,           // input non-deterministic finite automaton
                                // adjacency matrix decomposition
    size_t nl,                  // total label count, # of matrices graph and
                                // NFA adjacency matrix decomposition
    const GrB_Index *QS,        // starting states in NFA
    size_t nqs,                 // number of starting states in NFA
    const GrB_Index *QF,        // final states in NFA
    size_t nqf,                 // number of final states in NFA
    LAGraph_Graph *G,           // input graph adjacency matrix decomposition
    const GrB_Index *S,         // source vertices to start searching paths
    size_t ns,                  // number of source vertices
    char *msg                   // LAGraph output message
);
//****************************************************************************
LAGRAPHX_PUBLIC
int LAGraph_VertexCentrality_Triangle       // vertex triangle-centrality
(
    // outputs:
    GrB_Vector *centrality,     // centrality(i): triangle centrality of i
    uint64_t *ntriangles,       // # of triangles in the graph
    // inputs:
    int method,                 // 0, 1, 2, or 3
    LAGraph_Graph G,            // input graph
    char *msg
) ;

//****************************************************************************
LAGRAPHX_PUBLIC
int LAGraph_MaximalIndependentSet       // maximal independent set
(
    // outputs:
    GrB_Vector *mis,            // mis(i) = true if i is in the set
    // inputs:
    LAGraph_Graph G,            // input graph
    uint64_t seed,              // random number seed
    GrB_Vector ignore_node,     // if NULL, no nodes are ignored.  Otherwise
                                // ignore_node(i) = true if node i is to be
                                // ignored, and not treated as a candidate
                                // added to maximal independent set.
    char *msg
) ;

LAGRAPHX_PUBLIC
int LG_CC_FastSV5           // SuiteSparse:GraphBLAS method, with GxB extensions
(
    // output
    GrB_Vector *component,  // output: array of component identifiers
    // inputs
    LAGraph_Graph G,        // input graph, modified then restored
    char *msg
) ;

//------------------------------------------------------------------------------
// kcore algorithms
//------------------------------------------------------------------------------

LAGRAPHX_PUBLIC
int LAGraph_KCore_All
(
    // outputs:
    GrB_Vector *decomp,     // kcore decomposition
    uint64_t *kmax,
    // inputs:
    LAGraph_Graph G,            // input graph
    char *msg
) ;

LAGRAPHX_PUBLIC
int LAGraph_KCore
(
    // outputs:
    GrB_Vector *decomp,     // kcore decomposition
    // inputs:
    LAGraph_Graph G,        // input graph
    uint64_t k,             //k level to compare to
    char *msg
) ;

LAGRAPHX_PUBLIC
int LAGraph_KCore_Decompose
(
    // outputs:
    GrB_Matrix *D,              // kcore decomposition
    // inputs:
    LAGraph_Graph G,            // input graph
    GrB_Vector decomp,         // input decomposition matrix
    uint64_t k,
    char *msg
) ;

//------------------------------------------------------------------------------
// counting graphlets
//------------------------------------------------------------------------------

LAGRAPHX_PUBLIC
int LAGraph_FastGraphletTransform
(
    // outputs:
    GrB_Matrix *F_net,  // 16-by-n matrix of graphlet counts
    // inputs:
    LAGraph_Graph G,
    bool compute_d_15,  // probably this makes most sense
    char *msg
) ;

//------------------------------------------------------------------------------
// matching and coarsening
//------------------------------------------------------------------------------

typedef enum
{
    LAGraph_Matching_unweighted = 0,
    LAGraph_Matching_heavy = 1,
    LAGraph_Matching_light = 2,
}
LAGraph_Matching_kind ;

LAGRAPHX_PUBLIC
int LAGraph_MaximalMatching
(
    // outputs:
    GrB_Vector *matching,
    // inputs:
    GrB_Matrix E,                         // incidence matrix, not part of LAGraph_Graph (for now)
    GrB_Matrix E_t,                       // incidence transposed
    LAGraph_Matching_kind matching_type,  // refer to above enum
    uint64_t seed,                        // random number seed
    char *msg
) ;

LAGRAPHX_PUBLIC
int LAGraph_Coarsen_Matching
(
    // outputs:
    GrB_Matrix *coarsened,                  // coarsened adjacency
    GrB_Vector *parent_result,              // description in LAGraph_CoarsenMatching
    GrB_Vector *newlabel_result,            // description in LAGraph_CoarsenMatching
    GrB_Vector *inv_newlabel_result,        // description in LAGraph_CoarsenMatching
    // inputs:
    LAGraph_Graph G,
    LAGraph_Matching_kind matching_type,     // refer to above enum
    bool preserve_mapping,                   // preserve initial namespace of nodes
    bool combine_weights,                    // whether to sum edge weights or just keep the pattern
    uint64_t seed,                           // used for matching
    char *msg
) ;

LAGRAPHX_PUBLIC
int LAGraph_SquareClustering
(
    // outputs:
    GrB_Vector *square_clustering,
    // inputs:
    LAGraph_Graph G,
    char *msg
) ;

//------------------------------------------------------------------------------
// Algorithms for working with CFGs and graphs
//------------------------------------------------------------------------------
//
// CFL-r (context-free language reachability) API: family overview and
// common conventions.
//
// Problem: given a graph whose edges are labeled with terminal symbols and
// a context-free grammar (CFG), determine which pairs of vertices are
// connected by a path whose edge labels form a word of the language.
//
// Running example
// ===============
// The canonical CFL-r example, reused by the individual function docs below,
// is the balanced-word grammar over a small graph:
//
// Graph:
// ┌───┐   ┌───┐   ┌───┐   ┌───┐   ┌───┐
// │ 0 ├───► 1 ├───► 2 ├───► 3 ├───► 4 │
// └───┘ a └─┬─┘ a └─▲─┘ b └───┘ b └───┘
//           │       │
//           │ ┌───┐ │
//          a└─► 5 ├─┘b
//             └───┘
//
// Grammar: S -> aSb | ab        (language { a^n b^n : n >= 1 })
//
// The pairs reachable from S are:
//   (0, 4) via "aabb"  (0-1-2-3-4)
//   (0, 3) via "aabb"  (0-1-5-2-3)
//   (1, 3) via "ab"    (1-2-3)
//   (1, 2) via "ab"    (1-5-2)
// Pairs such as (1, 4) are absent: "abb" and "abbb" are not in the language.
//
// The WCNF and EWCNF families take this grammar directly. The RSM
// family takes the equivalent RSM for the same language:
//   q0 --a--> q1, q1 --S--> q1, q1 --b--> q2 (final).
//
// Families
// ========
// The algorithms split into three families by language specification
// (input representation):
//
//   1. WCNF family (LAGraph_rule_WCNF rules, built on LAGraph_CFL_reachability_core):
//        LAGraph_CFL_reachability           reachability per nonterminal
//        LAGraph_CFL_reachability_multsrc   reachability, multiple sources
//        LAGraph_CFL_AllPaths               all-paths info per nonterminal
//        LAGraph_CFL_single_path            one witness path per pair
//        LAGraph_CFL_extract_single_path    materialize a witness path
//      Input:  adj_matrices[t] per terminal t; WCNF rules;
//              terms_count / nonterms_count / rules_count (GrB_Index).
//      Output: outputs[k] per nonterminal k; handle array of size
//              nonterms_count, allocated by the caller.
//      Validation: shared validators (LAGraph_CFL_check_base_inputs).
//
//   2. EWCNF "adv" family (LAGraph_rule_EWCNF rules, optimized matrix layer):
//        LAGraph_CFL_reachability_advanced
//        LAGraph_CFL_AllPaths_advanced
//        LAGraph_CFL_reachability_multsrc_advanced
//      Input:  adj_matrices[s] per symbol s (terminals and nonterminals
//              share one numbering); EWCNF rules; symbols_amount /
//              rules_count (GrB_Index); uint8_t optimization bitmask.
//      Output: outputs[k] per symbol k; handle array of size symbols_amount,
//              allocated by the caller; slots for symbols that are not
//              nonterminals are NULL.
//      Validation: shared validators (check_adj_matrices +
//                  check_grammar_input_ewcnf).
//
//   3. RSM family (RSM struct, no CFG rules):
//        LAGraph_CFL_reachability_RSM            single reachable set
//        LAGraph_CFL_AllPaths_Kronecker          all-pairs (Kronecker
//                                                product method, multi-source
//                                                BFS)
//        LAGraph_CFL_AllPaths_Kronecker_incr     all-pairs (Kronecker
//                                                product method, incremental
//                                                transitive closure)
//      Input:  RSM (regular structured grammar) + adj_matrices[t] per terminal
//              (rsm->terminal_count of them); reachability_RSM also takes
//              sources[] / num_sources / V.
//      Output: reachability_RSM allocates a single reachable vector; the
//              Kronecker variants allocate outputs[nt] per nonterminal +
//              *M_transitions_out, with a caller-allocated handle array of
//              size rsm->nonterminal_count.
//      Validation: shared validators (check_rsm + check_adj_matrices).
//
// Rule formats (WCNF vs EWCNF)
// ============================
// LAGraph_rule_WCNF encodes classic Weak Chomsky Normal Form:
//   N -> AB (A, B nonterminals), N -> a (terminal), N -> eps.
// Terminals and nonterminals are numbered in separate ranges:
// nonterminals in [0, nonterms_count), terminals in [0, terms_count).
//
// LAGraph_rule_EWCNF encodes Extended WCNF: RHS symbols may be terminals or
// nonterminals (one shared numbering in [0, symbols_amount)), unary rules
// N -> X are allowed, and indexed rule families (N_i -> A_i B) are
// supported. EWCNF is strictly more expressive: the adv family requires it,
// the WCNF family requires WCNF. There is no conversion helper: WCNF embeds
// into EWCNF trivially, but EWCNF does not always reduce to WCNF (unary
// rules, indexed families).
//
// Output contract and lifecycle (all families)
// ============================================
// The contract is uniform:
//   - the CALLER allocates the output handle array (LAGraph_Calloc),
//   - the FUNCTION allocates the matrices/vectors and fills the array,
//   - the CALLER frees everything after use.
// Per-family details:
//   - WCNF family:  array size nonterms_count; every slot is filled.
//   - adv family:   array size symbols_amount; slots for symbols that are
//                   not nonterminals are NULL (skip them when freeing).
//   - RSM family:   no array; the function allocates *reachable, the caller
//                   frees it with GrB_free. On error return, *reachable is
//                   NULL.
//   - Kronecker:    array size rsm->nonterminal_count; every slot is filled,
//                   plus *M_transitions_out (also function-allocated).
// Custom element types (AllPaths, AllPaths_adv, single_path): the function
// creates a GrB_Type handle passed out via all_paths_ptr_t / path_index_t.
// The type must outlive the output matrices: free the matrices first, then
// the type (or use the _free_outputs helpers, which do both). On error
// return the function frees the type itself and nulls the handle (pass a
// NULL-initialized handle; do not free it again).
//
// Free helpers
// ============
//   LAGraph_CFL_AllPaths_free_outputs      WCNF AllPaths matrices + type
//   LAGraph_CFL_AllPaths_advanced_free_outputs  adv AllPaths matrices + type
//   LAGraph_CFL_extract_single_path_free_outputs  the PathArray returned by
//                                                 LAGraph_CFL_extract_single_path
// For all other algorithms, free manually: GrB_free each non-NULL output
// matrix/vector, then free the handle array (LAGraph_Free).
//
// LAGraph_CFL_AllPaths mode parameter
// ===================================
//   mode = 0 - postprocessing ("prefer"): the CFPQ core runs with a semiring
//             that records preferred intermediate vertices, then a
//             postprocessing pass builds the full AllPathsElem arrays.
//   mode = 1 - CFPQ core: the core semiring computes the AllPathsElem
//             arrays directly.
//
// Count types
// ===========
// Every count and index in the CFL-r public API (terms_count,
// nonterms_count, rules_count, symbols_amount, num_sources, and
// the rule-classification arrays/counts) is GrB_Index, matching the
// GraphBLAS dimension/index type that the adjacency matrices and output
// arrays use. The only signed integers left in the API are the rule symbol
// ids (LAGraph_rule_WCNF / LAGraph_rule_EWCNF nonterm/prod_A/prod_B), which
// use -1 as a sentinel and therefore must stay signed.
//
// Error semantics
// ===============
// Every entry point returns GrB_Info and takes a char *msg buffer of at
// least LAGRAPH_MSG_LEN bytes (may be NULL). On success the buffer is
// cleared; on failure it contains a human-readable description.
//
// Input validation
// ================
// Every family validates its inputs through the shared strong validators in
// LAGraph_CFL_check_base_inputs.c, so the checks are uniform across families
// and cannot drift:
//   - LAGraph_CFL_check_adj_matrices: the per-symbol adjacency matrices
//     (array non-NULL, every matrix non-NULL, adj_matrices[0] square defining
//     the vertex count V, every matrix V x V);
//   - LAGraph_CFL_check_grammar_input: a WCNF grammar (WCNF family);
//   - LAGraph_CFL_check_grammar_input_ewcnf: an EWCNF grammar (adv family);
//   - LAGraph_CFL_check_rsm: an RSM struct (RSM family:
//     state/nonterminal counts positive, every terminal/nonterminal matrix
//     non-NULL and Q x Q, every start state in range, every final-state
//     vector non-NULL with size Q);
//   - LAGraph_CFL_check_base_inputs: the WCNF convenience (adjacency matrices
//     + WCNF grammar).
// Each family adds its own domain-specific checks on top: the RSM family
// checks the sources and the start nonterminal for reachability_RSM; the
// all-pairs (Kronecker) RSM algorithms check terminal_count == terms_count
// and that the Q x V Kronecker dimension fits in a GraphBLAS matrix.
//------------------------------------------------------------------------------

// Production rule of Context-free grammar in Weak Chomsky Normal Form
// Rule defined by tuple of [NONTERM, PROD_A, PROD_B] in Weak Chomsky Normal Form
// Variable -> eps: [NONTERM, -1, -1]
// Variable -> term: [NONTERM, TERM, -1]
// Variable -> AB: [NONTERM, TERM1, TERM2]
//
// Example:
// Terms: [0 a] [1 b]
// Nonterms: [0 S] [1 A] [2 B] [3 C]
// S -> AB [0 1 2]
// S -> AC [0 1 3]
// C -> SB [3 0 2]
// A -> a  [1 0 -1]
// B -> b  [2 1 -1]
// S -> eps [0 -1 -1]
//
// Warning:
// Variable -> _ B: [NONTERM, -1, TERM] is not valid rule and may causes errors
 typedef struct {
    int32_t nonterm; // prod_A != -1 && prod_B != -1 => Type of Rule is [Variable -> AB]
    int32_t prod_A;  // prod_A == -1 && prod_B == -1 => Type of Rule is [Variable -> eps]
    int32_t prod_B;  // prod_A != -1 && prod_B == -1 => Type of Rule is [Variable -> term]
 } LAGraph_rule_WCNF;


typedef GrB_Info (*CFL_reachability_get_nvals)(GrB_Index *nvals, const GrB_Matrix A,
    void *context);

// Semiring bundle parameterizing LAGraph_CFL_reachability_core and the WCNF family.
// Each field selects the GraphBLAS object the core uses for a specific
// problem variant (reachability, all-paths, single-path, ...).
typedef struct
{
    GrB_Type type; // Element type of the output matrices.
    GrB_Semiring semiring; // Semiring for the matrix products (GrB_mxm).
    GrB_BinaryOp add; // Accumulator for the matrix products and unions.
    GrB_BinaryOp init_path; // Function for defining elements used to describe information about paths of length 0 and 1.
                            // Depends on the specific task, therefore it is included in this structure.
    CFL_reachability_get_nvals get_nvals; // Callback returning the number of entries of a
                              // matrix (used for emptiness checks).
    void *context; // Opaque pointer passed to get_nvals; holds any state the
                   // callback needs (must outlive the call that uses it).
    GrB_Scalar bottom_scalar; // Scalar holding the "no path" (bottom) value,
                              // used to initialize path information.
} CFL_Semiring;

// Modes of LAGraph_CFL_AllPaths
#define LAGRAPH_CFL_ALLPATHS_MODE_POSTPROCESSING 0
#define LAGRAPH_CFL_ALLPATHS_MODE_CORE 1

// Edge of the graph from vertex start to vertex end with terminal label
typedef struct
{
    GrB_Index start;
    GrB_Index label;
    GrB_Index end;
} Edge;

// A single graph path: an ordered array of `len` edges.
//
// The `edges` array is allocated by LAGraph_CFL_extract_single_path and is
// owned by the caller, which must free it (see the PathArray ownership note).
typedef struct
{
    Edge *edges; // Array of `len` edges (caller-owned; free with LAGraph_Free).
    GrB_Index len; // Number of edges in the path.
} Path;

// An array of paths, as returned by LAGraph_CFL_extract_single_path.
//
// Ownership: the caller owns the `paths` array and, for every i in
// [0, count), the paths[i].edges array. Release the result with
// LAGraph_CFL_extract_single_path_free_outputs (it frees paths[i].edges
// for i in [0, count) and then paths). Entries in [count, capacity) are
// uninitialized and must not be freed.
typedef struct
{
    Path *paths; // Array of paths (caller-owned).
    GrB_Index count; // Number of valid paths; paths[i] is valid for i in [0, count).
    GrB_Index capacity; // Allocated length of the paths array (>= count).
} PathArray;

// Structure for storing single path information (element type of the
// LAGraph_CFL_single_path output matrices).
//
// A PathIndex value at (i, j) describes one witness path from i to j
// compactly: the path can be split at the auxiliary vertex `middle` into
// two shorter paths, and `height` bounds the derivation tree height, which
// LAGraph_CFL_extract_single_path uses to reconstruct the actual path.
typedef struct
{
    GrB_Index middle; // Auxiliary vertex for merging paths
    GrB_Index height;  // Minimum height of the derivation tree of the string formed by this path from a nonterminal
} PathIndex;

// Element type of the LAGraph_CFL_AllPaths output matrices.
//
// An AllPathsElem value at (i, j) stores the ordered list of intermediate
// vertices through which all witness paths from i to j pass:
//   - n == 1: the single intermediate vertex is in data.single_elem;
//   - n > 1:  data.middle is a malloc'ed array of n sorted vertices
//             (freed by LAGraph_CFL_AllPaths_free_outputs).
typedef struct
{
    GrB_Index n;
    union
    {
        GrB_Index single_elem;
        GrB_Index* middle;
    } data;
} AllPathsElem;

// LAGraph_CFL_AllPaths: All-Pairs Context-Free Language Path Information
//
// Computes, for every nonterminal, the matrix of all witness paths whose edge
// labels form a word derivable from that nonterminal.
//
// Example:
//
// Graph:
// ┌───┐   ┌───┐   ┌───┐   ┌───┐   ┌───┐
// │ 0 ├───► 1 ├───► 2 ├───► 3 ├───► 4 │
// └───┘ a └─┬─┘ a └─▲─┘ b └───┘ b └───┘
//           │       │
//           │ ┌───┐ │
//          a└─► 5 ├─┘b
//             └───┘
//
// Grammar: S -> aSb | ab
//
// outputs[S](1, 3) holds the witness path 1 -> 2 -> 3 (intermediate vertex 2),
// and outputs[S](1, 2) holds 1 -> 5 -> 2 (intermediate vertex 5): both spell
// "ab", which is in the language. (1, 4) is absent because "abb"/"abbb" are
// not. For a recursive rule such as S -> aSb, the stored intermediates capture
// every nesting level of the derivation.
//
// all_paths_ptr_t is a pointer to the type of elements of the outputs matrices.
// Use GrB_free(all_paths_ptr_t) after you finish working with the outputs matrices.
// Important: Do not free all_paths_ptr_t until all work with the output matrices is complete.
// Accessing matrices after freeing their type is undefined behavior.
// On error return the function frees the type and nulls *all_paths_ptr_t.
LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_AllPaths(
    // Output
    GrB_Matrix *outputs, // Array of matrices containing results.
                         // The size of the array must be equal to nonterms_count.
                         // Matrix elements are ordered arrays of intermediate vertices type AllPathsElem.
                         // Before free outputs[k], you need to free arrays from all matrix elements.
                         // For all values of M from the array of the matrix element
                         // outputs[k] on the I row of the J column:
                         // There are paths from I to M by nonterminal N1 and from M to J by nonterminal N2,
                         // and A->N1 N2 where outputs[k] corresponds to nonterminal A.
                         // GrB_INDEX_MAX in the array is a special value for A->eps and A->t.
    // AllPaths type - elements of the output matrices.
    GrB_Type *all_paths_ptr_t,      // Pass a pointer to GrB_Type.
    // Input
    const GrB_Matrix *adj_matrices, // Array of adjacency matrices representing the graph.
                                    // The length of this array is equal to the count of
                                    // terminals (terms_count).
                                    //
                                    // adj_matrices[t]: (i, j) == 1 if and only if there
                                    // is an edge between nodes i and j with the label of
                                    // the terminal corresponding to index 't' (where t is
                                    // in the range [0, terms_count - 1]).
    GrB_Index terms_count,            // The total number of terminal symbols in the CFG.
    GrB_Index nonterms_count,         // The total number of non-terminal symbols in the CFG.
    const LAGraph_rule_WCNF *rules, // The rules of the CFG.
    GrB_Index rules_count,            // The total number of rules in the CFG.
    uint8_t mode,                   // LAGRAPH_CFL_ALLPATHS_MODE_POSTPROCESSING or
                                    // LAGRAPH_CFL_ALLPATHS_MODE_CORE
    char *msg                       // Message string for error reporting.
);

// Free outputs and all_paths_ptr_t after you have finished working with the output matrices from LAGraph_CFL_AllPaths.
// do outputs = NULL, all_paths_ptr_t = NULL after LAGraph_CFL_AllPaths_free_outputs
LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_AllPaths_free_outputs(
  GrB_Matrix* outputs,
  GrB_Index nonterms_count,
  GrB_Type* all_paths_ptr_t
);

// LAGraph_CFL_single_path: Context-Free Language Single Path Matrix-Based Algorithm
//
// This function computes, for each non-terminal and each pair of vertices (u, v) in the graph
// (represented by adjacency matrices), one path from u to v where the edge labels form
// a word from the language generated by the context-free grammar (represented by `rules`)
// with the minimum derivation tree height.
//
// Terminals and non-terminals are enumerated by integers starting from zero.
// The start non-terminal is the non-terminal with index 0.
//
// Note: This function does not compute the actual path, only information about it (represented by the PathIndex structure).
// To reconstruct the full path as PathArray and Path structures, use the LAGraph_CFL_extract_single_path function.
//
// Important: Do not free path_index_t until all work with the output matrices is complete.
// Accessing matrices after freeing their type is undefined behavior.
// On error return the function frees the type and nulls *path_index_t.
//
// Example:
//
// Graph:
// ┌───┐   ┌───┐   ┌───┐   ┌───┐   ┌───┐
// │ 0 ├───► 1 ├───► 2 ├───► 3 ├───► 4 │
// └───┘ a └─┬─┘ a └─▲─┘ b └───┘ b └───┘
//           │       │
//           │ ┌───┐ │
//          a└─► 5 ├─┘b
//             └───┘
//
// Grammar: S -> aSb | ab
//
// There are paths from node [1] to node [3] and from node [1] to node [2] that form the word "ab" ([1]-a->[2]-b->[3]
// and [1]-a->[5]-b->[2]). The word "ab" is in the language generated by our context-free grammar, so the pairs (1, 3)
// and (1, 2) will contain the corresponding path information.
//
// In contrast, the path from node [1] to node [4] forms the word "abb" ([1]-a->[2]-b->[3]-b->[4])
// and the word "abbb" ([1]-a->[5]-b->[2]-b->[3]-b->[4]). The words "abb" and "abbb" are not in the language,
// so the pair (1, 4) will not contain any path information.
//
// With this graph and grammar, information about the found paths from the start
// non-terminal will be stored in the following matrix entries:
// (0, 4) - because there exists a path (0-1-2-3-4) that forms the word "aabb"
// (1, 3) - because there exists a path (1-2-3) that forms "ab"
// (1, 2) - because there exists a path (1-5-2) that forms the word "ab"
// (0, 3) - because there exists a path (0-1-5-2-3) that forms the word "aabb"

LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_single_path(
    // Output
    GrB_Matrix *outputs,    // Array of matrices containing results.
                            // The size of the array must be equal to nonterms_count.
                            //
                            // outputs[k]: (i, j) contains a PathIndex structure if and only if there is a path
                            // from node i to node j whose edge labels form a word
                            // derivable from the non-terminal 'k' of the specified CFG.
    GrB_Type *path_index_t, // PathIndex type - elements of the output matrices
    // Input
    const GrB_Matrix *adj_matrices, // Array of adjacency matrices representing the graph.
                                    // The length of this array is equal to the count of
                                    // terminals (terms_count).
                                    //
                                    // adj_matrices[t]: (i, j) == 1 if and only if there
                                    // is an edge between nodes i and j with the label of
                                    // the terminal corresponding to index 't' (where t is
                                    // in the range [0, terms_count - 1]).
    GrB_Index terms_count,            // The total number of terminal symbols in the CFG.
    GrB_Index nonterms_count,         // The total number of non-terminal symbols in the CFG.
    const LAGraph_rule_WCNF *rules, // The rules of the CFG.
    GrB_Index rules_count,            // The total number of rules in the CFG.
    char *msg                       // Message string for error reporting.
);

// LAGraph_CFL_extract_single_path: Context-Free Language Single Path Extraction Algorithm
//
// For a given pair of vertices (start, end) and a non-terminal symbol (nonterminal),
// this function extracts a single path corresponding to a string with the minimum derivation tree height.
//
// The vertex parameters are optional:
//   - Passing GrB_INVALID_INDEX for start extracts paths from all possible
//     start vertices
//   - Passing GrB_INVALID_INDEX for end extracts paths to all possible end
//     vertices
//   - Passing GrB_INVALID_INDEX for both extracts one path for every pair of
//     vertices in the graph
// In all cases, results are returned as a PathArray containing one Path per pair.
//
// Terminals and non-terminals are enumerated by integers starting from zero.
// The nonterminal to extract paths for is given by the `nonterminal` parameter.
//
// Note: This function must be called after LAGraph_CFL_single_path. The output
// from that function (path_index_matrices) is used as the basis for path extraction.
//
// Example:
//
// Graph:
// ┌───┐   ┌───┐   ┌───┐   ┌───┐   ┌───┐
// │ 0 ├───► 1 ├───► 2 ├───► 3 ├───► 4 │
// └───┘ a └─┬─┘ a └─▲─┘ b └───┘ b └───┘
//           │       │
//           │ ┌───┐ │
//          a└─► 5 ├─┘b
//             └───┘
//
// Grammar: S -> aSb | ab | eps
//
// For non-terminal S (index 0) with different start/end parameters, the function extracts the following paths:
//
// 1. Single path extraction (start = 0, end = 4):
//    Returns path: 0 -a-> 1 -a-> 2 -b-> 3 -b-> 4 (word "aabb")
//
// 2. Epsilon path (start = end):
//    For any vertex v, calling with start = v, end = v returns an empty path (word eps)
//
// 3. No path exists (start = 0, end = 5):
//    No path from 0 to 5 forms a word of the language, so the pair (0, 5) is
//    not included in the returned PathArray. The function returns GrB_SUCCESS;
//    when no pair has a path, the PathArray is empty (count = 0).
//
// 4. Multiple paths (start = GrB_INVALID_INDEX, end = 3):
//    Returns PathArray containing all paths to vertex 3:
//    - (0, 3): 0 -a-> 1 -a-> 5 -b-> 2 -b-> 3 (word "aabb")
//    - (1, 3): 1 -a-> 2 -b-> 3 (word "ab")
//    - (3, 3): empty path (word eps)

LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_extract_single_path(
    // Output
    PathArray *output, // Array of extracted paths.
                       // When both start and end are fixed (not GrB_INVALID_INDEX),
                       // the array contains at most one path.
                       // When start or end is GrB_INVALID_INDEX (or both), the array
                       // may contain multiple paths — one for each valid pair.
                       // The caller owns the result and must free it with
                       // LAGraph_CFL_extract_single_path_free_outputs (see the
                       // PathArray struct).
    // Input
    GrB_Index start,                       // Source vertex of a graph path, in the range [0, n),
                                           // where n is the number of vertices of the graph
                                           // (GrB_INVALID_INDEX is returned otherwise).
                                           // Pass GrB_INVALID_INDEX to get paths from all
                                           // vertices of the graph.
    GrB_Index end,                         // Destination vertex of a graph path, in the range [0, n),
                                           // where n is the number of vertices of the graph
                                           // (GrB_INVALID_INDEX is returned otherwise).
                                           // Pass GrB_INVALID_INDEX to get paths to all
                                           // vertices of the graph.
    GrB_Index nonterminal,                   // Non-terminal symbol to derive paths for.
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
    GrB_Index rules_count,                   // The total number of rules in the CFG.
    char *msg                              // Message string for error reporting.
);

// Frees the PathArray returned by LAGraph_CFL_extract_single_path: the
// edges array of every valid path (i in [0, count)), then the paths array
// itself. Sets output->paths to NULL and count/capacity to 0. A NULL
// output is a no-op.
LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_extract_single_path_free_outputs(
  PathArray* output
);

// This function groups rules of a context-free grammar in Weak Chomsky Normal Form
// (represented by LAGraph_rule_WCNF structure) by their type:
//   - epsilon rules (prod_A == -1 && prod_B == -1)
//   - terminal rules (prod_A != -1 && prod_B == -1)
//   - binary rules   (prod_A != -1 && prod_B != -1)
//
// It also counts the number of rules of each type.
//
// Important: This function does not validate the rules.
// It assumes prior validation (e.g., by LAGraph_CFL_check_grammar_input).
// The caller must allocate the three index arrays with at least rules_count
// elements each; on return, the count outputs hold the number of rules of
// each type, and their sum equals rules_count.

LAGRAPHX_PUBLIC
void LAGraph_CFL_classify_rules(
    // Output
    GrB_Index *eps_rules,  // Array of eps-rules
    GrB_Index *eps_count,  // Number of epsilon rules
    GrB_Index *term_rules, // Array of term-rules
    GrB_Index *term_count, // Number of terminal rules
    GrB_Index *bin_rules,  // Array of bin-rules
    GrB_Index *bin_count,  // Number of binary rules
    // Input
    const LAGraph_rule_WCNF *rules, // Array of all rules
    GrB_Index rules_count             // Number of rules
);

// LAGraph_CFL_check_grammar_input: Checks the input CFL grammar
//
// Checks:
//   - The rule array is not NULL
//   - Valid number of terms/non-terms/rules (> 0)
//   - Correctly formed grammar rules in WCNF format
//
// If an error occurs: adds a message to the msg buffer,
// returns the corresponding GrB_Info

LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_check_grammar_input(
    GrB_Index terms_count,            // Number of terminal symbols
    GrB_Index nonterms_count,         // Number of non-terminal symbols
    const LAGraph_rule_WCNF *rules, // Array of rules
    GrB_Index rules_count,            // Number of rules in the grammar
    char *msg                       // Message string for error reporting
);

// LAGraph_CFL_check_adj_matrices: Checks the per-symbol adjacency matrices
//
// The graph is given as an array of adjacency matrices, one per symbol. This
// validator enforces the invariants that hold for every CFL-r family:
//   - the array is not NULL and has at least one matrix;
//   - every matrix is non-NULL;
//   - adj_matrices[0] is square, and its dimension is the vertex count V;
//   - every matrix is V x V (mutually conformant).
// On success *out_V (if non-NULL) receives the vertex count V.
//
// If an error occurs: adds a message to the msg buffer,
// returns the corresponding GrB_Info

LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_check_adj_matrices(
    const GrB_Matrix *adj_matrices, // Adjacency matrix array
    GrB_Index count,                // Number of adjacency matrices (>= 1)
    GrB_Index *out_V,               // [out] vertex count, or NULL
    char *msg                       // Message string for error reporting
);

// LAGraph_CFL_check_base_inputs: Checks the input graph and CFL grammar for
// algorithms working with it. Equivalent to calling
// LAGraph_CFL_check_adj_matrices + LAGraph_CFL_check_grammar_input. See those
// two functions for details.
LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_check_base_inputs(
    const GrB_Matrix *adj_matrices, // Adjacency matrix array for terminals
    GrB_Index terms_count,            // Number of terminal symbols
    GrB_Index nonterms_count,         // Number of non-terminal symbols
    const LAGraph_rule_WCNF *rules, // Array of rules
    GrB_Index rules_count,            // Number of rules in the grammar
    char *msg                       // Message string for error reporting
);

// RSM (recursive state machine): an equivalent representation of a CFG in
// which every nonterminal is a finite-state machine over one common state
// set of size state_count.
//
// A word w is derived from nonterminal nt if and only if there is a path
// from start_states[nt] to some state in final_states[nt] whose transitions
// are labeled by w: a transition may either consume a terminal (via
// terminal_matrices[t]) or call another nonterminal (via
// nonterminal_matrices[nt']).
typedef struct
{
    GrB_Index state_count; // Size of the common state set (Q).
    GrB_Index terminal_count; // Number of terminal symbols.
    GrB_Index nonterminal_count; // Number of nonterminal symbols.
    GrB_Index start_nonterminal; // Nonterminal whose language defines the query.
    GrB_Matrix *terminal_matrices; // terminal_matrices[t]: Q x Q transitions
                                   // consumed on terminal t.
    GrB_Matrix *nonterminal_matrices; // nonterminal_matrices[nt]: Q x Q
                                      // transitions that call nonterminal nt.
    GrB_Index *start_states; // start_states[nt]: initial state of nt's machine.
    GrB_Vector *final_states; // final_states[nt]: accepting states of nt's
                              // machine (vector over the state set).
} RSM;

// LAGraph_CFL_check_rsm: Checks an RSM struct
//
// Enforces the invariants that hold for the RSM family:
//   - the struct is not NULL;
//   - state_count > 0 and nonterminal_count > 0;
//   - the terminal_matrices and nonterminal_matrices arrays are non-NULL and
//     every element is non-NULL and Q x Q (Q = state_count);
//   - start_states is non-NULL and every start_states[nt] < Q;
//   - final_states is non-NULL and every final_states[nt] is non-NULL with
//     size Q.
// (reachability_RSM additionally checks start_nonterminal and the sources;
// the all-pairs (Kronecker) algorithms additionally check
// terminal_count == terms_count.)
//
// If an error occurs: adds a message to the msg buffer,
// returns the corresponding GrB_Info

LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_check_rsm(
    const RSM *rsm, // RSM struct to validate
    char *msg       // Message string for error reporting
);

// LAGraph_CFL_check_rsm_sources: Checks the RSM sources and the flattened
// workspace dimension for the source-based RSM reachability family
//
// Validates the RSM-specific invariants that depend on the source list and the
// vertex count V (which the caller derives via LAGraph_CFL_check_adj_matrices):
//   - start_nonterminal < nonterminal_count;
//   - num_sources > 0 and sources is non-NULL;
//   - num_sources <= V;
//   - the flattened QV x V workspace fits in a GraphBLAS matrix
//     (product_fits(V, V) and product_fits(Q, V), where Q = state_count);
//   - every sources[i] < V.
//
// Must be called after LAGraph_CFL_check_rsm and LAGraph_CFL_check_adj_matrices
// (the latter derives V). If an error occurs: adds a message to the msg buffer,
// returns the corresponding GrB_Info.

LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_check_rsm_sources(
    const RSM *rsm,             // RSM struct to validate
    const GrB_Index *sources,   // source vertices
    GrB_Index num_sources,      // number of sources
    GrB_Index V,                // vertex count (derived by check_adj_matrices)
    char *msg                   // Message string for error reporting
);

// LAGraph_CFL_reachability_RSM: Context-Free Language Reachability via a Recursive
// State Machine
//
// Determines the set of vertices reachable from the given sources by a path
// whose edge labels form a word derived from rsm->start_nonterminal.
//
// Parameters:
//   reachable: (output) vector of size V; reachable[v] is true if and only
//              if v is reachable as described above. Allocated by this
//              function; the caller frees it with GrB_free. On error return
//              *reachable is NULL.
//   adj_matrices: (input) array of V x V adjacency matrices, one per terminal;
//              adj_matrices[t](i, j) is true if and only if there is an edge
//              i -> j labeled with terminal t. The array and adj_matrices[0]
//              must be non-NULL; the vertex count V is read from
//              adj_matrices[0]'s dimensions. When rsm->terminal_count is 0,
//              adj_matrices[0] is still required (it supplies V) and no
//              terminal matrices are consulted.
//   rsm: (input) the recursive state machine (see the RSM struct). The query
//              nonterminal is rsm->start_nonterminal: unlike the other CFL
//              families, which take an explicit nonterminal parameter, the
//              RSM family specifies it as part of the machine.
//   sources: (input) array of source vertices.
//   num_sources: (input) number of source vertices (must be > 0).
//   batch_terminal_transitions: (input) implementation hint; when true,
//              terminal transitions are applied in batches.
//   msg: (input/output) error message buffer of LAGRAPH_MSG_LEN bytes.
LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_reachability_RSM(GrB_Vector *reachable, const GrB_Matrix *adj_matrices, const RSM *rsm,
                          const GrB_Index *sources, GrB_Index num_sources,
                          bool batch_terminal_transitions, char *msg);

// LAGraph_CFL_AllPaths_Kronecker: All-Pairs CFL Reachability via the
// Kronecker Product of the RSM and the Graph
//
// Computes, for every nonterminal nt of the RSM, the matrix outputs[nt]
// where (i, j) is true if and only if there is a path from vertex i to
// vertex j whose edge labels form a word derived from nt.
//
// Despite the AllPaths_ name, outputs[nt] are Boolean reachability
// relations, not path witnesses: unlike LAGraph_CFL_AllPaths and
// LAGraph_CFL_AllPaths_advanced, which store the witnessing middle edges
// per entry, no witness is stored here. Concrete paths can nevertheless be
// reconstructed from M_transitions_out together with the RSM and the graph:
// walk a product path from a start configuration of the query nonterminal
// to a final configuration; a terminal-lifted step ((p,i) -> (q,j)) is the
// graph edge i -> j itself, and a macro-step ((p,i) --nt--> (q,j)) expands
// recursively into a product path of nt from its start configuration at i
// to a final configuration at j (one exists whenever the step does).
//
// Parameters:
//   M_transitions_out: (output) the transition matrix of the RSM expanded
//              over the graph: a (Q*V) x (Q*V) matrix over the flattened
//              (state, vertex) configurations; entry ((p,i), (q,j)) is true
//              if and only if the expanded RSM has a transition from
//              (p,i) to (q,j) — either terminal-lifted (p --t--> q in the
//              RSM and a t-edge i -> j in the graph) or a nonterminal
//              macro-transition (p --nt--> q in the RSM whose language
//              realizes i -> j). Allocated by this function; the caller
//              frees it.
//   outputs: (output) array of rsm->nonterminal_count matrices, allocated
//              by the caller (LAGraph_Calloc); every slot is filled. The
//              caller frees each matrix and the array.
//   adj_matrices: (input) array of rsm->terminal_count V x V adjacency
//              matrices, one per terminal; adj_matrices[t](i, j) is true if
//              and only if there is an edge i -> j labeled with terminal t.
//   rsm: (input) the recursive state machine (see the RSM struct).
//   msg: (input/output) error message buffer of LAGRAPH_MSG_LEN bytes.
LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_AllPaths_Kronecker(GrB_Matrix *M_transitions_out, GrB_Matrix *outputs,
                                        const GrB_Matrix *adj_matrices,
                                        const RSM *rsm, char *msg);

// LAGraph_CFL_AllPaths_Kronecker_incr: incremental variant of
// LAGraph_CFL_AllPaths_Kronecker.
//
// Computes the same outputs using an incremental closure update over the
// accumulated Kronecker product instead of a frontier BFS. Parameters and
// the output contract are identical to LAGraph_CFL_AllPaths_Kronecker.
LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_AllPaths_Kronecker_incr(GrB_Matrix *M_transitions_out, GrB_Matrix *outputs,
                                             const GrB_Matrix *adj_matrices,
                                             const RSM *rsm, char *msg);

// LAGraph_CFL_reachability_multsrc: Multiple-Source Context-Free Language Reachability
// Matrix-Based Algorithm
//
// This function determines the set of vertex pairs (u, v) in a graph (represented by
// adjacency matrices) such that u is in the given set of source vertices `sources`, and
// there is a path from u to v, where the edge labels form a word from the language
// generated by the context-free grammar (represented by `rules`) and derivable from
// the nonterminal `nonterminal`.
//
// Example:
//
// Graph:          0 --a--> 1 --b--> 2
// Grammar:        S -> aB | a,  B -> b | eps
// Sources:        {0}
// Nonterminal:    S
// output = { (0, 1), (0, 2) }: 0 reaches 1 via "a" and 2 via "ab".
LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_reachability_multsrc
(
    // Output
    GrB_Matrix *output, // A handle for the matrix containing results.
                        // The function creates the matrix; the handle must be
                        // NULL on entry and is freed by the caller.
                        //
                        // output: (i, j) = true if and only if there is a path
                        // from node i to node j whose edge labels form a word
                        // derivable from the specified CFG.
    // Input
    const GrB_Matrix *adj_matrices, // Array of adjacency matrices representing the graph.
                                    // The length of this array is equal to the count of
                                    // terminals (terms_count).
                                    //
                                    // adj_matrices[t]: (i, j) == 1 if and only if there
                                    // is an edge between nodes i and j with the label of
                                    // the terminal corresponding to index 't' (where t is
                                    // in the range [0, terms_count - 1]).
    const GrB_Index *sources,     // Array of source vertices
    GrB_Index num_sources,              // The total number of source vertices
    GrB_Index nonterminal,        // The nonterminal whose language defines the query:
                                   // output contains the pairs (u, v) with u in
                                   // sources and a u -> v path deriving nonterminal.
                                   // Must be in the range [0, nonterms_count).
    GrB_Index terms_count,            // The total number of terminal symbols in the CFG.
    GrB_Index nonterms_count,         // The total number of non-terminal symbols in the CFG.
    const LAGraph_rule_WCNF *rules, // The rules of the CFG.
    GrB_Index rules_count,             // The total number of rules in the CFG.
    char *msg                       // Message string for error reporting.
);

// Flags for indecies of EWCNF rules
enum {
    LAGraph_EWCNF_INDEX_NONTERM = 1 << 0,
    LAGraph_EWCNF_INDEX_PROD_A  = 1 << 1,
    LAGraph_EWCNF_INDEX_PROD_B = 1 << 2,
};

// Production rule of Context-free grammar in Extended Weak Chomsky Normal Form
//
// All grammar symbols (terminal and nonterminals) are presented by natural numbers from range [0; symbols_amount).
//
// Rule without indecies defined by tuple of [NONTERM, PROD_A, PROD_B, INDEXED_COUNT, INDEXED]
// in Extended Weak Chomsky Normal Form where INDEXED_COUNT and INDEXED are zero:
// Variable -> eps: [NONTERM, -1, -1, 0, 0]
// Variable -> X: [NONTERM, PROD_X, -1, 0, 0]
// Variable -> X Y: [NONTERM, PROD_X, PROD_Y, 0, 0]
//
// Where X, Y are arbitrary grammar symbols (terminal or nonterminal)
//
// Example:
// Nonterms: [0 S] [1 A] [2 B] [3 C]
// Terms: [4 a] [5 b]
// S -> A B  [0  1  2 0 0]
// S -> A b  [0  1  5 0 0]
// S -> a B  [0  4  2 0 0]
// S -> C    [0  3 -1 0 0]
// A -> a    [1  4 -1 0 0]
// B -> b    [2  5 -1 0 0]
// C -> b    [3  5 -1 0 0]
// S -> eps  [0 -1 -1 0 0]
//
// Warning: 
// Variable -> _ B: [NONTERM, -1, PROD_B, INDEXED_COUNT, INDEXED] is not valid rule and may causes errors
//
// --------------- Indexed rules --------------- 
// Rule may represent a family of indexed productions of size `indexed_count`.
//
// Indexed symbols are specified by 'indexed' bit mask
// Posible indexed forms:
// 
//   1) N   -> A_i B        [N, A, B, INDEXED_COUNT, INDEX_PROD_A]
//   2) N   -> A B_i        [N, A, B, INDEXED_COUNT, INDEX_PROD_A]
//   3) N   -> A_i B_i      [N, A, B, INDEXED_COUNT, INDEX_PROD_A | INDEX_PROD_B]
//   4) N_i -> A B          [N, A, B, INDEXED_COUNT, INDEX_NONTERM]
//   5) N_i -> A_i B        [N, A, B, INDEXED_COUNT, INDEX_NONTERM | INDEX_PROD_A]
//   6) N_i -> A B_i        [N, A, B, INDEXED_COUNT, INDEX_NONTERM | INDEX_PROD_B]
//   7) N_i -> A_i B_i      [N, A, B, INDEXED_COUNT, INDEX_NONTERM | INDEX_PROD_A | INDEX_PROD_B]
//
// There are constraints about indexed rules:
// 
// 1) If symbol A is indexed in one rule, it must be indexed
//    in all rules where it appears.
// 2) If multiple symbols are indexed in the same rule,
//    their indexed_count must be equal.
// 3) Indexed symbols must be numbered consecutively:
//    A_0, A_1, ..., A_{k-1} -> [base, base+1, ..., base+k-1]
// 4) For indexed rules, base symbol A must represent by A_0.
//
// Actual rules are expanded as:
//
// for i in range [0; indexed_count)
// N[_i] -> A[_i] B[_i]    (only for symbols marked as indexed)
//
// Example:
// Z -> X_i Y (represented by [Z; X, Y, 3, INDEX_PROD_A]) expanded as:
// 
// Z -> X_0 Y
// Z -> X_1 Y
// Z -> X_2 Y
//
// --------------- Difference from standard Weak Chomsky Normal Form (WCNF) ---------------
//
// Standard WCNF allows only:
//   N -> A B   (A,B are nonterminals)
//   N -> a     (a are terminal)
//   N -> eps
//
// EWCNF allows:
//   N -> X Y   (X are terminal or nonterminal, Y are terminal or nonterminal)
//   N -> X     (X are terminal or nonterminal)
//   N -> eps
//   and indexed rules.
 typedef struct {
    int32_t nonterm;       // LHS nonterminal symbol id
    int32_t prod_A;        // first RHS symbol id or -1
    int32_t prod_B;        // second RHS symbol id or -1
    GrB_Index indexed_count; // Number of indexed rules (zero if not indexed)
    uint8_t indexed;        // Bitmask of indexed symbols
} LAGraph_rule_EWCNF;

// LAGraph_CFL_classify_rules_ewcnf: groups the rules of an Extended Weak
// Chomsky Normal Form grammar (represented by LAGraph_rule_EWCNF structures)
// by their type:
//   - epsilon rules (prod_A == -1 && prod_B == -1)
//   - terminal rules (prod_A != -1 && prod_B == -1)
//   - binary rules   (prod_A != -1 && prod_B != -1)
//
// It also counts the number of rules of each type.
//
// This is the EWCNF counterpart of LAGraph_CFL_classify_rules. The two rule
// structs are not interchangeable: although they share the first three
// fields, LAGraph_rule_WCNF elements are 24 bytes while LAGraph_rule_EWCNF
// elements are 32, so an EWCNF array must not be cast to
// const LAGraph_rule_WCNF * (array indexing would use the wrong stride).
//
// Important: This function does not validate the rules.
// It assumes prior validation (e.g., by LAGraph_CFL_check_grammar_input_ewcnf).
// The caller must allocate the three index arrays with at least rules_count
// elements each; on return, the count outputs hold the number of rules of
// each type, and their sum equals rules_count.

LAGRAPHX_PUBLIC
void LAGraph_CFL_classify_rules_ewcnf(
    // Output
    GrB_Index *eps_rules,  // Array of eps-rules
    GrB_Index *eps_count,  // Number of epsilon rules
    GrB_Index *term_rules, // Array of term-rules
    GrB_Index *term_count, // Number of terminal rules
    GrB_Index *bin_rules,  // Array of bin-rules
    GrB_Index *bin_count,  // Number of binary rules
    // Input
    const LAGraph_rule_EWCNF *rules, // Array of all rules
    GrB_Index rules_count             // Number of rules
);

// LAGraph_CFL_check_grammar_input_ewcnf: Checks an EWCNF grammar
//
// Checks:
//   - The rule array is not NULL
//   - Valid number of symbols/rules (> 0)
//   - Correctly formed grammar rules in EWCNF format (symbol ranges, indexed
//     groups in range, and no symbol used both in an indexed family and alone)
//
// If an error occurs: adds a message to the msg buffer,
// returns the corresponding GrB_Info

LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_check_grammar_input_ewcnf(
    GrB_Index symbols_amount,        // Total number of symbols
    const LAGraph_rule_EWCNF *rules, // Array of rules
    GrB_Index rules_count,           // Number of rules
    char *msg                        // Message string for error reporting
);

// LAGraph_CFL_reachability: Context-Free Language Reachability Matrix-Based Algorithm
//
// This function determines the set of vertex pairs (u, v) in a graph (represented by
// adjacency matrices) such that there is a path from u to v, where the edge labels form a
// word from the language generated by the context-free grammar (represented by `rules`).
//
// Terminals and non-terminals are enumerated by integers starting from zero.
// The start non-terminal is the non-terminal with index 0.
//
// Example:
//
// Graph:
// ┌───┐   ┌───┐   ┌───┐   ┌───┐   ┌───┐
// │ 0 ├───► 1 ├───► 2 ├───► 3 ├───► 4 │
// └───┘ a └─┬─┘ a └─▲─┘ b └───┘ b └───┘
//           │       │
//           │ ┌───┐ │
//          a└─► 5 ├─┘b
//             └───┘
//
// Grammar: S -> aSb | ab
//
// There are paths from node [1] to node [3] and from node [1] to node [2] that form the
// word "ab" ([1]-a->[2]-b->[3] and [1]-a->[5]-b->[2]). The word "ab" is in the language
// generated by our context-free grammar, so the pairs (1, 3) and (1, 2) will be included
// in the result.
//
// Note: It doesn't matter how many paths exist from node [A] to node [B] that form a word
// in the language. If at least one path exists, the pair ([A], [B]) will be included in
// the result.
//
// In contrast, the path from node [1] to node [4] forms the word "abb"
// ([1]-a->[2]-b->[3]-b->[4]) and the word "abbb" ([1]-a->[5]-b->[2]-b->[3]-b->[4]).
// The words "abb" and "abbb" are not in the language, so the pair (1, 4) will not be
// included in the result.
//
// With this graph and grammar, we obtain the following results:
// (0, 4) - because there exists a path (0-1-2-3-4) that forms the word "aabb"
// (1, 3) - because there exists a path (1-2-3) that forms "ab"
// (1, 2) - because there exists a path (1-5-2) that forms the word "ab"
// (0, 3) - because there exists a path (0-1-5-2-3) that forms the word "aabb"

LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_reachability
(
    // Output
    GrB_Matrix *outputs, // Array of matrices containing results.
                         // The size of the array must be equal to nonterms_count.
                         //
                         // outputs[k]: (i, j) = true if and only if there is a path
                         // from node i to node j whose edge labels form a word
                         // derivable from the non-terminal 'k' of the specified CFG.
    // Input
    const GrB_Matrix *adj_matrices, // Array of adjacency matrices representing the graph.
                                    // The length of this array is equal to the count of
                                    // terminals (terms_count).
                                    //
                                    // adj_matrices[t]: (i, j) == 1 if and only if there
                                    // is an edge between nodes i and j with the label of
                                    // the terminal corresponding to index 't' (where t is
                                    // in the range [0, terms_count - 1]).
    GrB_Index terms_count,            // The total number of terminal symbols in the CFG.
    GrB_Index nonterms_count,         // The total number of non-terminal symbols in the CFG.
    const LAGraph_rule_WCNF *rules, // The rules of the CFG.
    GrB_Index rules_count,            // The total number of rules in the CFG.
    char *msg                       // Message string for error reporting.
) ;

// Optimization flags for the EWCNF "adv" family (LAGraph_CFL_reachability_advanced,
// LAGraph_CFL_AllPaths_advanced, LAGraph_CFL_reachability_multsrc_advanced).
// The optimizations parameter is a bitmask of these flags (implementation
// hints; 0 disables all).
enum {
    LAGRAPH_CFL_OPT_EMPTY  = 1 << 0, // skip operations on empty matrices
    LAGRAPH_CFL_OPT_FORMAT = 1 << 1, // manage storage formats
    LAGRAPH_CFL_OPT_LAZY   = 1 << 2, // lazy matrix updates
    LAGRAPH_CFL_OPT_BLOCK  = 1 << 3, // block optimization for indexed symbols
};

// LAGraph_CFL_reachability_advanced: Context-Free Language Reachability Matrix-Based
// Algorithm
//
// This function determines the set of vertex pairs (u, v) in a graph (represented by
// adjacency matrices) such that there is a path from u to v, where the edge labels
// form a word from the language generated by the context-free grammar (represented by
// `rules`).
//
// Terminals and non-terminals are enumerated by integers starting from zero.
// The start non-terminal is the non-terminal with index 0.
//
// Example:
//
// Graph:
// ┌───┐   ┌───┐   ┌───┐   ┌───┐   ┌───┐
// │ 0 ├───► 1 ├───► 2 ├───► 3 ├───► 4 │
// └───┘ a └─┬─┘ a └─▲─┘ b └───┘ b └───┘
//           │       │
//           │ ┌───┐ │
//          a└─► 5 ├─┘b
//             └───┘
//
// Grammar: S -> aSb | ab
//
// There are paths from node [1] to node [3] and from node [1] to node [2] that form
// the word "ab" ([1]-a->[2]-b->[3] and [1]-a->[5]-b->[2]). The word "ab" is in the
// language generated by our context-free grammar, so the pairs (1, 3) and (1, 2) will
// be included in the result.
//
// Note: It doesn't matter how many paths exist from node [A] to node [B] that form a
// word in the language. If at least one path exists, the pair ([A], [B]) will be
// included in the result.
//
// In contrast, the path from node [1] to node [4] forms the word "abb"
// ([1]-a->[2]-b->[3]-b->[4]) and the word "abbb" ([1]-a->[5]-b->[2]-b->[3]-b->[4]).
// The words "abb" and "abbb" are not in the language, so the pair (1, 4) will not be
// included in the result.
//
// With this graph and grammar, we obtain the following results:
// (0, 4) - because there exists a path (0-1-2-3-4) that forms the word "aabb"
// (1, 3) - because there exists a path (1-2-3) that forms "ab"
// (1, 2) - because there exists a path (1-5-2) that forms the word "ab"
// (0, 3) - because there exists a path (0-1-5-2-3) that forms the word "aabb"
LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_reachability_advanced
(
    // Output
    GrB_Matrix *outputs, // Array of matrices containing results.
                         // The size of the array must be equal to the count
                         // of symbols (symbols_amount).
                         //
                         // Each matrix is square, with size equal to the number of
                         // vertices in the graph. Matrices are allocated by this
                         // method, the caller must free them.
                         //
                         // outputs[k]: (i, j) = true if and only if there is a path
                         // from node i to node j whose edge labels form a word
                         // derivable from the nonterminal 'k' of the specified CFG.
                         //
                         // Note: outputs[t] is NULL if the symbol 't' is not a
                         // nonterminal, i.e. it is not on the left side of any rule
                         // (terminals and symbols unused by rules).
    // Input
    const GrB_Matrix *adj_matrices, // Array of adjacency matrices representing the graph.
                                    // The length of this array is equal to the count of
                                    // symbols (symbols_amount).
                                    //
                                    // Each matrix is square, with size equal to the
                                    // number of vertices in the graph.
                                    //
                                    // adj_matrices[i]: (i, j) == 1 if and only if there
                                    // is an edge between nodes i and j with the label of
                                    // the symbol corresponding to index 'i' (where i is
                                    // in the range [0, symbols_amount - 1]).
                                    //
                                    // Note: adj_matrices[N], where N is the index of a
                                    // nonterminal, must be initialized as an empty square
                                    // matrix of the same size as the other adjacency
                                    // matrices (the number of vertices).
    GrB_Index symbols_amount,          // Count of terminal and nonterminals
    const LAGraph_rule_EWCNF *rules, // The rules of the CFG.
    GrB_Index rules_count,              // The total number of rules in the CFG.
    uint8_t optimizations,            // Bitmask of LAGRAPH_CFL_OPT_* flags
    char *msg                        // Message string for error reporting.
) ;

// LAGraph_CFL_AllPaths_advanced: Optimized All-Pairs CFL Path Information
// (Extended WCNF, optimized matrix layer)
//
// Computes, for every nonterminal of the CFG (a symbol on the left side
// of at least one rule), the matrix outputs[k] whose (i, j) element is an
// AllPathsElem describing all witness paths from i to j whose edge labels
// form a word derivable from the nonterminal k.
//
// Parameters:
//   outputs: (output) array of symbols_amount matrices, allocated by the
//              caller (LAGraph_Calloc); the function allocates the matrices.
//              Slots for symbols that are not on the left side of any rule
//              are NULL (skip them when freeing).
//              The caller frees them via
//              LAGraph_CFL_AllPaths_advanced_free_outputs.
//   all_paths_ptr_t: (output) the GrB_Type of the matrix elements
//              (AllPathsElem), created by this function. Must outlive the
//              output matrices; freed by LAGraph_CFL_AllPaths_advanced_free_outputs.
//   adj_matrices: (input) array of adjacency matrices, one per symbol
//              (terminals and nonterminals share one numbering); see
//              LAGraph_CFL_reachability_advanced for the exact contract.
//   symbols_amount: (input) count of terminals and nonterminals.
//   rules: (input) the rules of the CFG in EWCNF.
//   rules_count: (input) the total number of rules in the CFG.
//   optimizations: (input) bitmask of LAGRAPH_CFL_OPT_* flags (implementation
//              hints; 0 disables all).
//   msg: (input/output) message string for error reporting.
LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_AllPaths_advanced(
    GrB_Matrix *outputs,
    GrB_Type *all_paths_ptr_t,
    const GrB_Matrix *adj_matrices,
    GrB_Index symbols_amount,
    const LAGraph_rule_EWCNF *rules,
    GrB_Index rules_count,
    uint8_t optimizations,
    char *msg
);

// Free outputs and all_paths_ptr_t after you have finished working with the
// output matrices from LAGraph_CFL_AllPaths_advanced. Frees the element arrays of
// every non-NULL output matrix, the matrices themselves, the handle array,
// and finally the element type. Set outputs = NULL and all_paths_ptr_t =
// NULL after the call.
LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_AllPaths_advanced_free_outputs(
  GrB_Matrix* outputs,
  GrB_Index symbols_amount,
  GrB_Type* all_paths_ptr_t
);
// `LAGraph_CFL_reachability_multsrc_advanced`: Optimized Multiple-Source Context-Free
// Language Reachability Matrix-Based Algorithm
//
// This function determines the set of vertex pairs (u, v) in a graph (represented by
// `adj_matrices`) such that u is in the given set of source vertices `sources`, and
// there is a path from u to v, where the edge labels form a word from the language
// generated by the context-free grammar (represented by `rules`).
//
// Terminals and non-terminals are enumerated by integers starting from zero.
// The query nonterminal is given by the `nonterminal` parameter (it must be
// a symbol on the left side of at least one rule).
//
// Example:
//
// Graph:
// ┌───┐   ┌───┐   ┌───┐   ┌───┐   ┌───┐
// │ 0 ├───► 1 ├───► 2 ├───► 3 ├───► 4 │
// └───┘ a └─┬─┘ a └─▲─┘ b └───┘ b └───┘
//           │       │
//           │ ┌───┐ │
//          a└─► 5 ├─┘b
//             └───┘
//
// Grammar: S -> aSb | ab
//
// Src: { 0 }
//
// There are paths from node [1] to node [3] and from node [1] to node [2] that form
// the word "ab" ([1]-a->[2]-b->[3] and [1]-a->[5]-b->[2]). The word "ab" is in the
// language generated by our context-free grammar, so the pairs (1, 3) and (1, 2)
// would be included in the result if node 1 were a source. Since the sources are
// { 0 }, however, they are not included in the result.
//
// Note: It doesn't matter how many paths exist from node [A] to node [B] that form a
// word in the language. If at least one path exists, the pair ([A], [B]) will be
// included in the result.
//
// In contrast, the path from node [1] to node [4] forms the word "abb"
// ([1]-a->[2]-b->[3]-b->[4]) and the word "abbb" ([1]-a->[5]-b->[2]-b->[3]-b->[4]).
// The words "abb" and "abbb" are not in the language, so the pair (1, 4) will not be
// included in the result.
//
// With this graph, this grammar and these sources, we obtain the following results:
// (0, 4) - because there exists a path (0-1-2-3-4) that forms the word "aabb"
// and starts from 0
// (0, 3) - because there exists a path (0-1-5-2-3) that forms the word "aabb"
// and starts from 0
LAGRAPHX_PUBLIC
GrB_Info LAGraph_CFL_reachability_multsrc_advanced
(
    // Output
    GrB_Matrix *output, // A handle for the matrix containing results.
                        // The function creates the matrix; the handle must be
                        // NULL on entry and is freed by the caller.
                        //
                        // output: (i, j) = true if and only if there is a path
                        // from node i to node j whose edge labels form a word
                        // derivable from the specified CFG.
    // Input
    const GrB_Matrix *adj_matrices, // Array of adjacency matrices representing the graph.
                                    // The length of this array is equal to the count of
                                    // symbols (symbols_amount).
                                    //
                                    // adj_matrices[t]: (i, j) == 1 if and only if there
                                    // is an edge between nodes i and j with the label of
                                    // the symbol corresponding to index 't' (where t is
                                    // in the range [0, symbols_amount - 1]).
    const GrB_Index *sources,      // Array of source vertices
    GrB_Index num_sources,                // The total number of source vertices
    GrB_Index nonterminal,        // The nonterminal whose language defines the query:
                                   // output contains the pairs (u, v) with u in
                                   // sources and a u -> v path deriving nonterminal.
                                   // Must be a symbol on the left side of at least
                                   // one rule.
    GrB_Index symbols_amount,           // The total number of terminals and nonterminals
    const LAGraph_rule_EWCNF *rules, // The rules of the CFG.
    GrB_Index rules_count,              // The total number of rules in the CFG.
    uint8_t optimizations,               // Bitmask of LAGRAPH_CFL_OPT_* flags
    char *msg                           // Message string for error reporting.
);



//------------------------------------------------------------------------------
// a simple example of an algorithm
//------------------------------------------------------------------------------

LAGRAPHX_PUBLIC
int LAGraph_HelloWorld // a simple algorithm, just for illustration
(
    // output
    GrB_Matrix *Yhandle,    // Y, created on output
    // input: not modified
    LAGraph_Graph G,
    char *msg
) ;

//------------------------------------------------------------------------------
// run a breadth first search for multiple source nodes
//------------------------------------------------------------------------------

LAGRAPHX_PUBLIC
int LAGraph_MultiSourceBFS 
(
    // outputs:
    GrB_Matrix    *level,
    GrB_Matrix    *parent,
    // inputs:
    const LAGraph_Graph G,
    GrB_Vector      src,
    char          *msg
) ;

//------------------------------------------------------------------------------
// estimate the diameter of a graph
//------------------------------------------------------------------------------

LAGRAPHX_PUBLIC
int LAGraph_EstimateDiameter
(
    // outputs:
    GrB_Index    *diameter,
    GrB_Vector    *peripheral,
    // inputs:
    const LAGraph_Graph G,
    GrB_Index    maxSrcs,
    GrB_Index    maxLoops,
    uint64_t     seed,          // seed for randomization
    char          *msg
) ;

//------------------------------------------------------------------------------
// find the exact diameter of a graph
//------------------------------------------------------------------------------

LAGRAPHX_PUBLIC
int LAGraph_ExactDiameter
(
    // outputs:
    GrB_Index    *diameter,
    GrB_Vector    *peripheral,
    GrB_Vector    *eccentricity,
    // inputs:
    const LAGraph_Graph G,
    GrB_Index      k,
    char          *msg
) ;

//------------------------------------------------------------------------------
// HDIP_Fiedler
//------------------------------------------------------------------------------

//------------------------------------------------------------------------------
// applies a Householder Reflection
//------------------------------------------------------------------------------

LAGRAPHX_PUBLIC
int LAGraph_Happly // happly Checked for pointer issues
(
    // outputs:
    GrB_Vector y, // y output of Householder reflection on x.
    // inputs:
    GrB_Vector u, // u, the vector used for application of householder
    GrB_Vector x, // x, the vector on which householder reflection is applied
    float alpha,  // the scalar alpha used for application of householder
    // error msg
    char *msg
);

//------------------------------------------------------------------------------
// Compute H*M*H*x = (M-u*x'-x*u)*x
//------------------------------------------------------------------------------

LAGRAPHX_PUBLIC
int LAGraph_hmhx // hmhx checked for pointer issues
(
    // outputs:
    GrB_Vector z, // z output of hmhx
    // inputs:
    GrB_Matrix M, // Matrix used in hmhx
    GrB_Vector u, // Vector u used for happly
    GrB_Vector x, // Vector x used for happly
    float alpha,  // the scalar alpha used for happly
    char *msg
);

//------------------------------------------------------------------------------
// Euclidean normalization on a vector
//------------------------------------------------------------------------------

LAGRAPHX_PUBLIC
int LAGraph_norm2 // norm2 checked for pointer mistakes
(
    // outputs:
    float norm2,
    // inputs:
    GrB_Vector v,
    // error msg
    char *msg
);

//------------------------------------------------------------------------------
// Computes Laplacian of a Matrix
//------------------------------------------------------------------------------

LAGRAPHX_PUBLIC
int LAGraph_Laplacian // compute the Laplacian matrix
(
    //  outputs:
    GrB_Matrix *Lap, // the output Laplacian matrix
    float *inform,    // infinity norm of Lap
    // inputs:
    GrB_Matrix G, // input matrix, symmetric
    char *msg
);

//------------------------------------------------------------------------------
// Preconditioned Conjugate Gradient
//------------------------------------------------------------------------------

LAGRAPHX_PUBLIC
int LAGraph_mypcg2(
    // outputs
    GrB_Vector *steper,
    GrB_Index *k_result,
    // inputs:
    GrB_Matrix L, // input matrix, symmetric, result from Laplacian
    GrB_Vector u, // vector u will be passed into another function to create Householder reflection
    float malpha, // This float
    GrB_Matrix invdiag,
    GrB_Vector b,
    float tol,
    float maxit,
    // error msging
    char *msg
);

//------------------------------------------------------------------------------
// Computes the Fiedler Vector
//------------------------------------------------------------------------------

LAGRAPHX_PUBLIC
int LAGraph_Hdip_Fiedler // compute the Hdip_Fiedler
(
    // outputs:
    GrB_Vector *iters, // Stores number of inner and outer iterations
    float *lamb,       // Lambda of hdip_fiedler
    GrB_Vector *x,     // the hdip fielder result vector
    // inputs:
    GrB_Matrix L, // input matrix, symmetric, result from Laplacian
    float InfNorm,
    GrB_Vector kmax,
    float emax,
    float tol,
    char *msg
);

//------------------------------------------------------------------------------
// for GPU development
//------------------------------------------------------------------------------

LAGRAPHX_PUBLIC
int LAGr_TriangleCount_GPU
(
    // output:
    uint64_t                   *ntriangles,
    // input:
    const LAGraph_Graph         G,
    LAGr_TriangleCount_Method  *method,
    LAGr_TriangleCount_Presort *presort,
    char                       *msg
) ;

//------------------------------------------------------------------------------
// Hubs and Authorities
//------------------------------------------------------------------------------

LAGRAPHX_PUBLIC
int LAGr_HITS
(
    GrB_Vector *hubs,
    GrB_Vector *authorities,
    int *iters,
    const LAGraph_Graph G,
    float tol,
    int itermax,
    char *msg 
) ;

//------------------------------------------------------------------------------
// edge betweenness centrality
//------------------------------------------------------------------------------

LAGRAPHX_PUBLIC
int LAGr_EdgeBetweennessCentrality
(
    // output:
    GrB_Matrix *centrality,     // centrality(i): betweeness centrality of i
    // input:
    LAGraph_Graph G,            // input graph
    GrB_Vector sources,         // source vertices to compute shortest paths (if NULL or empty, use all vertices)
    char *msg
) ;

//------------------------------------------------------------------------------
// graph clustering with quality metrics
//------------------------------------------------------------------------------

LAGRAPHX_PUBLIC
int LAGr_PeerPressureClustering(
    // output:
    GrB_Vector *c_f,      // final clustering vector
    // input:
    bool normalize,       // if true, normalize the input graph via out-degree
    bool make_undirected, // if true, make G undirected which generally leads to a coarser partitioning
    double thresh,        // Threshold for convergence (percent of vertices that changed clusters)
    int max_iter,         // Maximum number of iterations
    LAGraph_Graph G,      // input graph
    char *msg
);

LAGRAPHX_PUBLIC
int LAGr_MarkovClustering(
    // output:
    GrB_Vector *c_f,              // final clustering vector
    // input
    int e,                        // expansion coefficient
    int i,                        // inflation coefficient
    double pruning_threshold,     // threshold for pruning values
    double convergence_threshold, // MSE threshold for convergence
    int max_iter,                 // maximum iterations
    LAGraph_Graph G,              // input graph
    char *msg
);

LAGRAPHX_PUBLIC
int LAGr_PartitionQuality(
    // Outputs
    double *cov,     // Coverage
    double *perf,    // Performance
    // Inputs
    GrB_Vector c,    // Cluster vector where c[i] = j means vertex i is in cluster j
    LAGraph_Graph G, // original graph
    char *msg
);

LAGRAPHX_PUBLIC
int LAGr_Modularity(
    // Outputs
    double *mod_handle, // Modularity
    // Inputs
    double gamma,       // Resolution parameter
    GrB_Vector c,       // Cluster vector where c[i] = j means vertex i is in cluster j
    LAGraph_Graph G,    // original graph
    char *msg
) ;

LAGRAPHX_PUBLIC
int LAGraph_argminmax
(
    // output
    GrB_Vector *x,              // min/max value in each row/col of A
    GrB_Vector *p,              // index of min/max value in each row/col of A
    // input
    GrB_Matrix A,
    int dim,                    // dim=1: cols of A, dim=2: rows of A
    bool is_min,
    char *msg
) ; 


LAGRAPHX_PUBLIC
int LAGr_MaximumMatching(
    // outputs
    GrB_Vector
        *mateC_handle, // mateC(j) = i : Column j of the C subset is matched to
                       // row i of the R subset (ignored on input)
    GrB_Vector *mateR_handle, // mateR(i) = j : Row i of the R subset is matched
                              // to column j of the C subset (ignored on input)
    // inputs
    GrB_Matrix A, // input adjacency matrix, TODO: this should be a LAGraph of a
                  // BIPARTITE kind
    GrB_Matrix
        AT, // trasnpose of the input adjacency matrix, NULL if not provided
    GrB_Vector mate_init, // input only, not modified, ignored if NULL
    bool col_init, // flag to indicate if the initial matching is provided from
                   // the columns' or from the rows' perspective, ignored if
                   // mate_init is NULL
    char *msg);
//------------------------------------------------------------------------------
// LAGraph_RichClubCoefficient: Compute Rich Club Coefficient of Graph
//------------------------------------------------------------------------------

LAGRAPHX_PUBLIC
int LAGraph_RichClubCoefficient
(
    GrB_Vector *rich_club_coefficents, //output
    LAGraph_Graph G, //input graph
    char *msg
) ;

//------------------------------------------------------------------------------
// LAGraph_SwapEdges: Randomize Graph while maintaining degree sequence. 
//------------------------------------------------------------------------------
LAGRAPHX_PUBLIC
int LAGraph_SwapEdges
(
    // output
    LAGraph_Graph *G_new,  // A new graph with the same degree for each node
    double *pQ,            // Actual Swaps proformed per edge
    // input: not modified
    const LAGraph_Graph G, // Graph to be randomized.
    double Q,              // Swaps per edge
    char *msg
) ;

#define LAGRAPH_INSUFFICIENT_SWAPS 2100

LAGRAPHX_PUBLIC
int LAGr_SwapEdges
(
    // output
    LAGraph_Graph *G_new,   // A new graph with the same degree for each node
    uint64_t *pSwaps,       // Actual number of Swaps proformed
    // input: not modified
    const LAGraph_Graph G,  // Graph to be randomized.
    double loopTry,         // Percent of edges to involve per loop [0,1]
    double loopMin,         // Minimum Swaps percent per loop [0,1)
    uint64_t totSwaps,      // Desired Swaps
    uint64_t seed,          // Random Seed 
    char *msg
) ;

LAGRAPHX_PUBLIC
int LG_CC_FastSV7_FA // SuiteSparse:GraphBLAS method, with GxB extensions
(
    // output:
    GrB_Vector *component,  // component(i)=r if node is in the component r
    // input:
    LAGraph_Graph G,        // input graph (modified then restored)
    char *msg
) ;

LAGRAPH_PUBLIC
int LAGr_BreadthFirstSearch_Extended
(
    // output:
    GrB_Vector *level,
    GrB_Vector *parent,
    // input:
    const LAGraph_Graph G,
    GrB_Index src,
    int64_t max_level,  // < 0: no limit; otherwise, stop at this level
    int64_t dest,       // < 0: no destination; otherwise, stop if dest
                        // node is reached
    bool many_expected, // if true, the result is expected to include a fair
                        // portion of the graph.  If false, the result (parent
                        // and level) is expected to be very sparse.
    char *msg
) ;

//------------------------------------------------------------------------------
// coloring algorithms
//------------------------------------------------------------------------------

LAGRAPHX_PUBLIC
int LAGraph_coloring_independent_set
(
    // output
    GrB_Vector *color,
    int *num_colors,

    // input
    LAGraph_Graph G,
    char *msg
) ;

LAGRAPHX_PUBLIC
int LAGraph_coloring_MIS
(
    // output
    GrB_Vector *color,
    int *num_colors,

    // input
    LAGraph_Graph G,
    char *msg
) ;

LAGRAPHX_PUBLIC
int LAGr_MaxFlow(
    //outputs
    double* f,
    GrB_Matrix* flow_mtx,
    //inputs
    LAGraph_Graph G,
    GrB_Index src, //source node index
    GrB_Index sink, // sink node index
    //inout
    char* msg
);


#if defined ( __cplusplus )
}
#endif

#endif
