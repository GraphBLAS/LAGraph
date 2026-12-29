//------------------------------------------------------------------------------
// LAGraph_CFL_AllPaths_common: shared element algebra for the AllPaths
// (WCNF) and AllPaths_adv (two-phase) CFL algorithms.
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Daniil Litvyakov, Nizhny Novgorod State University;
// Ilhom Kombaev, Semyon Grigorev, St. Petersburg State
// University.

//------------------------------------------------------------------------------

#include "LAGraph_CFL_AllPaths_common.h"
#include "LAGraph_CFL_inner_try.h"
#include "LG_internal.h"
#include <string.h>

// Element algebra for the AllPaths UDT type.
//
// OOM policy: add_all_paths is a GraphBLAS UDT operator callback (void
// return) and cannot propagate allocation failures to the caller. The
// house convention is that operator callbacks do not allocate (no UDT
// operator in LAGraph does); these helpers are the exception, so an OOM
// inside them is fatal by design. LAGraph_Malloc/LAGraph_Realloc leave the
// destination NULL / the old block unchanged on failure, which makes the
// failure a deterministic crash (a NULL dereference in merge_all_paths, an
// out-of-bounds write in insert_all_paths) rather than a silently
// corrupted result.
//
//Merging two ordered arrays of internal vertices in the add function.
// Ownership: consumes its inputs. Frees a and b and returns a freshly
// allocated merged array; the caller transfers ownership of a and b here.
// Invariant: na >= 1 and nb >= 1 (the first elements a[0]/b[0] are read
// unconditionally below).
// The allocations are unchecked by design; see the OOM policy above.
GrB_Index *merge_all_paths (GrB_Index *n, GrB_Index *a, const GrB_Index na,
                            GrB_Index *b, const GrB_Index nb)
{
    GrB_Index *tmp = NULL ;
    LAGraph_Malloc ((void **) &tmp, na + nb, sizeof (GrB_Index), NULL) ;

    GrB_Index ia = 0, ib = 0, outn = 0 ;
    // Handle the first elements of both arrays to initialize tmp and avoid checking if tmp is empty in the loop
    if (a[0] < b[0]) {
        tmp[outn++] = a[ia++] ;
    } else if (b[0] < a[0]) {
        tmp[outn++] = b[ib++] ;
    } else {
        tmp[outn++] = a[ia++] ;
        ib++ ;
    }

    while (ia < na && ib < nb) {
        GrB_Index va = a[ia] ;
        GrB_Index vb = b[ib] ;
        if (va < vb) {
            tmp[outn++] = va ;
            ia++ ;
        } else if (vb < va) {
            tmp[outn++] = vb ;
            ib++ ;
        } else {
            tmp[outn++] = va ;
            ia++ ; ib++ ;
        }
    }

    if (ia < na) {
        if (tmp[outn-1] != a[ia]) {
            tmp[outn++] = a[ia] ;
        }
        ++ia ;
        GrB_Index rem = na - ia ;
        if (rem > 0) {
            memcpy (tmp + outn, a + ia, rem * sizeof (GrB_Index)) ;
            outn += rem ;
        }
    }
    if (ib < nb) {
        if (tmp[outn-1] != b[ib]) {
            tmp[outn++] = b[ib] ;
        }
        ++ib ;
        GrB_Index rem = nb - ib ;
        if (rem > 0) {
            memcpy (tmp + outn, b + ib, rem * sizeof (GrB_Index)) ;
            outn += rem ;
        }
    }
    LAGraph_Free ((void **) &a, NULL) ;
    LAGraph_Free ((void **) &b, NULL) ;

    LAGraph_Realloc ((void **) &tmp, outn, na + nb, sizeof (GrB_Index), NULL) ;
    *n = outn ;

    return tmp ;
}

// Inserts value into the ordered array arr, keeping it sorted.
// Ownership: grows arr in place via realloc, or returns it unchanged when
// value is already present. The caller transfers ownership of arr here.
// Handles len == 0 (produces a one-element array).
// The allocation is unchecked by design; see the OOM policy above.
GrB_Index *insert_all_paths (GrB_Index *n, GrB_Index *arr, const GrB_Index len,
                             const GrB_Index value)
{
    GrB_Index l = 0, r = len, m = 0 ;
    while (l < r) {
        m = l + (r - l) / 2 ;
        if (arr[m] < value) l = m + 1 ;
        else r = m ;
    }

    if (l < len && arr[l] == value) {
        *n = len ;
        return arr ;
    }

    LAGraph_Realloc ((void **) &arr, len + 1, len, sizeof (GrB_Index), NULL) ;
    memmove (arr + l + 1, arr + l, (len - l) * sizeof (GrB_Index)) ;
    arr[l] = value ;

    *n = len + 1 ;
    return arr ;
}

// The add operator of the AllPaths UDT type. The allocation in the
// n == 1 && n == 1 branch is unchecked by design; see the OOM policy above.
void add_all_paths (AllPathsElem *z, AllPathsElem *x, AllPathsElem *y)
{
    // temp is needed to avoid freeing the memory of z in case z == x or z == y
    AllPathsElem temp ;
    temp.n = 0 ;
    temp.data.middle = NULL ;

    // The bottom element (n == 0) is the additive identity: the result is the
    // other operand. Take ownership of its array (no copy) to match the
    // ownership-transfer model used by merge_all_paths/insert_all_paths.
    //
    // LCOV_EXCL on the two n == 0 branches: a stored AllPathsElem always has
    // n >= 1. Every producer of a stored value yields n >= 1 (the set ops
    // write n = 1; mult and add of n >= 1 operands yield n >= 1), and the set
    // op produces the n == 0 bottom only at positions where the accumulator
    // already holds a real value (GxB_eWiseUnion runs over the union of the
    // patterns), which add absorbs. The branches are kept for the algebraic
    // contract (bottom must be the additive identity).
    if (x->n == 0) {
        temp = *y ; // LCOV_EXCL_LINE
    } else if (y->n == 0) {
        temp = *x ; // LCOV_EXCL_LINE
    } else if (x->n == 1 && y->n == 1) {
        if (x->data.single_elem == y->data.single_elem) {
            temp.n = 1 ;
            temp.data.single_elem = x->data.single_elem ;
        } else {
            temp.n = 2 ;
            LAGraph_Malloc ((void **) &temp.data.middle, 2, sizeof (GrB_Index), NULL) ;
            if (x->data.single_elem < y->data.single_elem) {
                temp.data.middle[0] = x->data.single_elem ;
                temp.data.middle[1] = y->data.single_elem ;
            } else {
                temp.data.middle[0] = y->data.single_elem ;
                temp.data.middle[1] = x->data.single_elem ;
            }
        }
    } else if (x->n == 1) {
        temp.data.middle = insert_all_paths (&temp.n, y->data.middle, y->n,
                                             x->data.single_elem) ;
    } else if (y->n == 1) {
        temp.data.middle = insert_all_paths (&temp.n, x->data.middle, x->n,
                                             y->data.single_elem) ;
    } else {
        temp.data.middle = merge_all_paths (&temp.n, x->data.middle, x->n,
                                            y->data.middle, y->n) ;
    }

    *z = temp ;
}

void mult_all_paths (AllPathsElem *z, const AllPathsElem *x, GrB_Index ix,
                     GrB_Index jx, const AllPathsElem *y, GrB_Index iy,
                     GrB_Index jy, const void *theta)
{
    z->data.single_elem = jx ;
    z->n = 1 ;
}

void mult_all_paths_post (AllPathsElem *z, const void *x, GrB_Index ix,
                          GrB_Index jx, const void *y, GrB_Index iy,
                          GrB_Index jy, const void *theta)
{
    z->data.single_elem = jx ;
    z->n = 1 ;
}

void set_all_paths (AllPathsElem *z, const AllPathsElem *x,
                    const bool *edge_exist)
{
    z->data.single_elem = GrB_INDEX_MAX ; // A special value to indicate that this path corresponds to a terminal rule (A->t) or an epsilon rule (A->eps)
    z->n = 1 ;
}

void free_AllPaths_matrix (GrB_Matrix *ptr_output)
{
#if LAGRAPH_SUITESPARSE
    GxB_Iterator iterator = NULL ;
    GrB_Info info = GxB_Iterator_new (&iterator) ;
    if (info == GrB_SUCCESS) {
        info = GxB_Matrix_Iterator_attach (iterator, *ptr_output, NULL) ;
    }
    if (info == GrB_SUCCESS) {
        info = GxB_Matrix_Iterator_seek (iterator, 0) ;
    }
    if (info != GrB_SUCCESS && info != GxB_EXHAUSTED) {
        // The iterator is unusable: skip the element cleanup and free what we have.
        // LCOV_EXCL_START - a GxB_Iterator_new/attach/seek failure is
        // GraphBLAS-internal and cannot be injected through the LAGraph
        // allocator hooks.
        GrB_free (&iterator) ;
        GrB_free (ptr_output) ;
        return ;
        // LCOV_EXCL_STOP
    }
    AllPathsElem val ;

    while (info != GxB_EXHAUSTED)
    {
        GxB_Iterator_get_UDT (iterator, (void *) &val) ;
        if (val.n > 1 && val.data.middle != NULL) {
            LAGraph_Free ((void **) &val.data.middle, NULL) ;
        }
        info = GxB_Matrix_Iterator_next (iterator) ;
    }

    GrB_free (&iterator) ;
    GrB_free (ptr_output) ;
#else
    return ;
#endif
}

#if LAGRAPH_SUITESPARSE
// See the documentation in LAGraph_CFL_AllPaths_common.h for details.
GrB_Info build_AllPaths_algebra (bool core, GrB_Type *all_paths_ptr_t,
    GrB_BinaryOp *AllPaths_add, GrB_Monoid *AllPaths_monoid,
    GxB_IndexBinaryOp *IAllPaths_mult, GrB_BinaryOp *AllPaths_mult,
    GrB_Semiring *AllPaths_semiring, GrB_BinaryOp *AllPaths_set,
    GrB_Scalar *Theta, GrB_Scalar *bottom_scalar)
{
    // Initialize the out-parameters to NULL so the caller's cleanup is safe on
    // error (GrB_free is null-safe).
    *AllPaths_add = NULL;
    *AllPaths_monoid = NULL;
    *IAllPaths_mult = NULL;
    *AllPaths_mult = NULL;
    *AllPaths_semiring = NULL;
    *AllPaths_set = NULL;
    *Theta = NULL;
    *bottom_scalar = NULL;

    GrB_Type AllPaths_type = NULL;
    AllPathsElem bottom = { 0 };

    // Release the eight operators created so far. all_paths_ptr_t is owned by
    // the caller (released via its *_free_outputs), so it is intentionally not
    // released here.
    #undef FREE_INNER
    #define FREE_INNER()                                                             \
    {                                                                                \
        GrB_free (AllPaths_semiring);                                                \
        GrB_free (AllPaths_mult);                                                    \
        GrB_free (AllPaths_set);                                                     \
        GrB_free (IAllPaths_mult);                                                   \
        GrB_free (AllPaths_monoid);                                                  \
        GrB_free (AllPaths_add);                                                     \
        GrB_free (Theta);                                                            \
        GrB_free (bottom_scalar);                                                    \
        *AllPaths_add = NULL;                                                        \
        *AllPaths_monoid = NULL;                                                     \
        *IAllPaths_mult = NULL;                                                      \
        *AllPaths_mult = NULL;                                                       \
        *AllPaths_semiring = NULL;                                                   \
        *AllPaths_set = NULL;                                                        \
        *Theta = NULL;                                                               \
        *bottom_scalar = NULL;                                                       \
    }

    // Refresh the UDT type (the caller owns all_paths_ptr_t).
    GrB_free (all_paths_ptr_t);
    TRY_INNER_NOMSG (GxB_Type_new (all_paths_ptr_t, sizeof (AllPathsElem),
        "AllPathsElem", ALL_PATHS_ELEM_DEFN));
    AllPaths_type = *all_paths_ptr_t;

    TRY_INNER_NOMSG (GrB_Scalar_new (Theta, GrB_BOOL));
    TRY_INNER_NOMSG (GrB_Scalar_setElement_BOOL (*Theta, false));

    TRY_INNER_NOMSG (GrB_Scalar_new (bottom_scalar, AllPaths_type));
    TRY_INNER_NOMSG (GrB_Scalar_setElement_UDT (*bottom_scalar, (void*)(&bottom)));

    TRY_INNER_NOMSG (GrB_BinaryOp_new (AllPaths_add, (void*)add_all_paths,
        AllPaths_type, AllPaths_type, AllPaths_type));
    TRY_INNER_NOMSG (GrB_Monoid_new_UDT (AllPaths_monoid, *AllPaths_add,
        (void*)(&bottom)));

    if (core) {
        TRY_INNER_NOMSG (GxB_IndexBinaryOp_new (IAllPaths_mult,
            (void*)mult_all_paths, AllPaths_type, AllPaths_type, AllPaths_type,
            GrB_BOOL, "mult_all_paths", MULT_ALL_PATHS_DEFN));
    }
    else {
        TRY_INNER_NOMSG (GxB_IndexBinaryOp_new (IAllPaths_mult,
            (void*)mult_all_paths_post, AllPaths_type, GrB_BOOL, GrB_BOOL,
            GrB_BOOL, "mult_all_paths_post", MULT_ALL_PATHS_POST_DEFN));
    }

    TRY_INNER_NOMSG (GxB_BinaryOp_new_IndexOp (AllPaths_mult, *IAllPaths_mult, *Theta));
    TRY_INNER_NOMSG (GrB_Semiring_new (AllPaths_semiring, *AllPaths_monoid, *AllPaths_mult));
    TRY_INNER_NOMSG (GrB_BinaryOp_new (AllPaths_set, (void*)set_all_paths,
        AllPaths_type, AllPaths_type, GrB_BOOL));

    return GrB_SUCCESS;
}

// See the documentation in LAGraph_CFL_AllPaths_common.h for details.
void free_AllPaths_algebra (GrB_BinaryOp *AllPaths_add, GrB_Monoid *AllPaths_monoid,
    GxB_IndexBinaryOp *IAllPaths_mult, GrB_BinaryOp *AllPaths_mult,
    GrB_Semiring *AllPaths_semiring, GrB_BinaryOp *AllPaths_set,
    GrB_Scalar *Theta, GrB_Scalar *bottom_scalar)
{
    // Release the eight operators in reverse creation order (see
    // build_AllPaths_algebra). GrB_free is null-safe and nulls each handle,
    // so a partially built algebra is safe to pass. all_paths_ptr_t is owned
    // by the caller and is intentionally not released here.
    GrB_free (AllPaths_semiring);
    GrB_free (AllPaths_mult);
    GrB_free (AllPaths_set);
    GrB_free (IAllPaths_mult);
    GrB_free (AllPaths_monoid);
    GrB_free (AllPaths_add);
    GrB_free (Theta);
    GrB_free (bottom_scalar);
}
#endif
