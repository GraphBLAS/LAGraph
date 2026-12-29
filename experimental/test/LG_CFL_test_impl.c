//------------------------------------------------------------------------------
// LG_CFL_test_impl.c: shared test infrastructure for the CFL-r (CFPQ)
// algorithms. Implementation of LG_CFL_test.h.
//
// Named "_impl" (rather than LG_CFL_test.c) so that the test-source glob in
// CMakeLists.txt ("*_test.c") does not try to build it as a standalone test
// executable; it belongs to the lagraphxtest library (the "LG_*.c" glob).
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

#include "LG_CFL_test.h"
#include "LG_internal.h"

#include <string.h>

//------------------------------------------------------------------------------
// LG_CFL_build_adj_matrices / LG_CFL_build_adj_matrices_joint
//------------------------------------------------------------------------------

// Core builder: total_matrices matrices, edges of label t placed at
// adj_matrices[offset + t].
static GrB_Info LG_CFL_build_adj_matrices_impl(const LG_CFL_graph *graph, int32_t offset,
                                               int32_t total_matrices,
                                               GrB_Matrix **adj_matrices, char *msg)
{
    LG_ASSERT(graph != NULL, GrB_NULL_POINTER);
    LG_ASSERT(adj_matrices != NULL, GrB_NULL_POINTER);
    LG_ASSERT(graph->n_labels > 0, GrB_INVALID_VALUE);
    LG_ASSERT(offset >= 0 && total_matrices >= offset + graph->n_labels, GrB_INVALID_VALUE);

    LAGraph_Calloc((void **)adj_matrices, total_matrices, sizeof(GrB_Matrix), msg);
    if (*adj_matrices == NULL)
    {
        return GrB_OUT_OF_MEMORY;
    }

    for (int32_t t = 0; t < total_matrices; t++)
    {
        GRB_TRY(GrB_Matrix_new(&(*adj_matrices)[t], GrB_BOOL, graph->n, graph->n));
    }

    for (GrB_Index e = 0; e < graph->n_edges; e++)
    {
        const LG_CFL_edge edge = graph->edges[e];
        LG_ASSERT_MSG(edge.label >= 0 && edge.label < graph->n_labels, GrB_INVALID_VALUE,
                      "edge label out of range");
        LG_ASSERT_MSG(edge.from < graph->n && edge.to < graph->n, GrB_INVALID_VALUE,
                      "edge endpoint out of range");
        GRB_TRY(GrB_Matrix_setElement_BOOL((*adj_matrices)[offset + edge.label], true,
                                            edge.from, edge.to));
    }

    return GrB_SUCCESS;
}

GrB_Info LG_CFL_build_adj_matrices(const LG_CFL_graph *graph, GrB_Matrix **adj_matrices,
                                   char *msg)
{
    return LG_CFL_build_adj_matrices_impl(graph, 0, graph->n_labels, adj_matrices, msg);
}

GrB_Info LG_CFL_build_adj_matrices_joint(const LG_CFL_graph *graph, int32_t term_offset,
                                         int32_t total_matrices, GrB_Matrix **adj_matrices,
                                         char *msg)
{
    return LG_CFL_build_adj_matrices_impl(graph, term_offset, total_matrices, adj_matrices,
                                          msg);
}

void LG_CFL_free_adj_matrices(GrB_Matrix *adj_matrices, int32_t n_matrices)
{
    if (adj_matrices == NULL)
    {
        return;
    }
    for (int32_t t = 0; t < n_matrices; t++)
    {
        GrB_free(&adj_matrices[t]);
    }
    LAGraph_Free((void **)&adj_matrices, NULL);
}

//------------------------------------------------------------------------------
// LG_CFL_init_outputs / LG_CFL_free_outputs
//------------------------------------------------------------------------------

GrB_Info LG_CFL_init_outputs(GrB_Matrix **outputs, int32_t nonterms_count, char *msg)
{
    LG_ASSERT(outputs != NULL, GrB_NULL_POINTER);
    LG_ASSERT(nonterms_count > 0, GrB_INVALID_VALUE);

    LAGraph_Calloc((void **)outputs, nonterms_count, sizeof(GrB_Matrix), msg);
    if (*outputs == NULL)
    {
        return GrB_OUT_OF_MEMORY;
    }

    return GrB_SUCCESS;
}

void LG_CFL_free_outputs(GrB_Matrix *outputs, int32_t nonterms_count)
{
    if (outputs == NULL)
    {
        return;
    }
    for (int32_t i = 0; i < nonterms_count; i++)
    {
        GrB_free(&outputs[i]);
    }
    LAGraph_Free((void **)&outputs, NULL);
}

GrB_Info LG_CFL_build_invalid_rules(GrB_Index n_invalid, LAGraph_rule_WCNF **rules, char *msg)
{
    LG_ASSERT(rules != NULL, GrB_NULL_POINTER);
    LG_ASSERT(n_invalid > 0, GrB_INVALID_VALUE);

    *rules = NULL;
    LAGraph_Calloc((void **)rules, n_invalid, sizeof(LAGraph_rule_WCNF), msg);
    if (*rules == NULL)
    {
        return GrB_OUT_OF_MEMORY;
    }
    for (GrB_Index i = 0; i < n_invalid; i++)
    {
        // nonterm = -2 is out of range for any nonterms_count, so every rule
        // is flagged by the shared grammar check.
        (*rules)[i] = (LAGraph_rule_WCNF){.nonterm = -2, .prod_A = -1, .prod_B = -1};
    }

    return GrB_SUCCESS;
}

//------------------------------------------------------------------------------
// LG_CFL_build_rsm / LG_CFL_free_rsm
//------------------------------------------------------------------------------

GrB_Info LG_CFL_build_rsm(const LG_CFL_rsm *spec, RSM **rsm, char *msg)
{
    LG_ASSERT(spec != NULL, GrB_NULL_POINTER);
    LG_ASSERT(rsm != NULL, GrB_NULL_POINTER);
    LG_ASSERT(spec->state_count <= 64, GrB_INVALID_VALUE); // final_masks is a uint64_t

    LAGraph_Calloc((void **)rsm, 1, sizeof(RSM), msg);
    if (*rsm == NULL)
    {
        return GrB_OUT_OF_MEMORY;
    }

    RSM *r = *rsm;
    r->state_count = spec->state_count;
    r->terminal_count = (GrB_Index)spec->terminal_count;
    r->nonterminal_count = (GrB_Index)spec->nonterminal_count;
    r->start_nonterminal = spec->start_nonterminal;

    LAGraph_Calloc((void **)&r->terminal_matrices, spec->terminal_count, sizeof(GrB_Matrix),
                   msg);
    LAGraph_Calloc((void **)&r->nonterminal_matrices, spec->nonterminal_count,
                   sizeof(GrB_Matrix), msg);
    LAGraph_Calloc((void **)&r->start_states, spec->nonterminal_count, sizeof(GrB_Index), msg);
    LAGraph_Calloc((void **)&r->final_states, spec->nonterminal_count, sizeof(GrB_Vector), msg);
    if (r->terminal_matrices == NULL || r->nonterminal_matrices == NULL ||
        r->start_states == NULL || r->final_states == NULL)
    {
        LG_CFL_free_rsm(r);
        *rsm = NULL;
        return GrB_OUT_OF_MEMORY;
    }

    for (int32_t t = 0; t < spec->terminal_count; t++)
    {
        GRB_TRY(GrB_Matrix_new(&r->terminal_matrices[t], GrB_BOOL, spec->state_count,
                               spec->state_count));
    }
    for (int32_t nt = 0; nt < spec->nonterminal_count; nt++)
    {
        GRB_TRY(GrB_Matrix_new(&r->nonterminal_matrices[nt], GrB_BOOL, spec->state_count,
                               spec->state_count));
        GRB_TRY(GrB_Vector_new(&r->final_states[nt], GrB_BOOL, spec->state_count));
        r->start_states[nt] = spec->start_states[nt];
        for (GrB_Index s = 0; s < spec->state_count; s++)
        {
            if ((spec->final_masks[nt] >> s) & 1)
            {
                GRB_TRY(GrB_Vector_setElement_BOOL(r->final_states[nt], true, s));
            }
        }
    }

    for (GrB_Index i = 0; i < spec->n_transitions; i++)
    {
        const LG_CFL_rsm_transition tr = spec->transitions[i];
        if (tr.kind == 0)
        {
            GRB_TRY(GrB_Matrix_setElement_BOOL(r->terminal_matrices[tr.sym], true, tr.from,
                                               tr.to));
        }
        else
        {
            GRB_TRY(GrB_Matrix_setElement_BOOL(r->nonterminal_matrices[tr.sym], true, tr.from,
                                               tr.to));
        }
    }

    return GrB_SUCCESS;
}

void LG_CFL_free_rsm(RSM *rsm)
{
    if (rsm == NULL)
    {
        return;
    }
    if (rsm->terminal_matrices != NULL)
    {
        for (GrB_Index i = 0; i < rsm->terminal_count; i++)
        {
            GrB_free(&rsm->terminal_matrices[i]);
        }
        LAGraph_Free((void **)&rsm->terminal_matrices, NULL);
    }
    if (rsm->nonterminal_matrices != NULL)
    {
        for (GrB_Index i = 0; i < rsm->nonterminal_count; i++)
        {
            GrB_free(&rsm->nonterminal_matrices[i]);
        }
        LAGraph_Free((void **)&rsm->nonterminal_matrices, NULL);
    }
    if (rsm->final_states != NULL)
    {
        for (GrB_Index i = 0; i < rsm->nonterminal_count; i++)
        {
            GrB_free(&rsm->final_states[i]);
        }
        LAGraph_Free((void **)&rsm->final_states, NULL);
    }
    LAGraph_Free((void **)&rsm->start_states, NULL);
    LAGraph_Free((void **)&rsm, NULL);
}

//------------------------------------------------------------------------------
// result checkers
//------------------------------------------------------------------------------

bool LG_CFL_check_pairs(GrB_Matrix M, const GrB_Index *rows, const GrB_Index *cols,
                        GrB_Index n_expected, char *msg)
{
    GrB_Index nvals = 0;
    if (GrB_Matrix_nvals(&nvals, M) != GrB_SUCCESS)
    {
        return false;
    }
    if (nvals != (GrB_Index)n_expected)
    {
        LG_ERROR_MSG("expected %" PRIu64 " pairs, got %" PRIu64, (uint64_t)n_expected, nvals);
        return false;
    }

    GrB_Index *got_rows = NULL, *got_cols = NULL;
    bool *got_vals = NULL;
    LAGraph_Malloc((void **)&got_rows, nvals, sizeof(GrB_Index), msg);
    LAGraph_Malloc((void **)&got_cols, nvals, sizeof(GrB_Index), msg);
    LAGraph_Malloc((void **)&got_vals, nvals, sizeof(bool), msg);
    if (got_rows == NULL || got_cols == NULL || got_vals == NULL)
    {
        LAGraph_Free((void **)&got_rows, NULL);
        LAGraph_Free((void **)&got_cols, NULL);
        LAGraph_Free((void **)&got_vals, NULL);
        return false;
    }

    GrB_Index n = nvals;
    GrB_Info info = GrB_Matrix_extractTuples_BOOL(got_rows, got_cols, got_vals, &n, M);
    if (info != GrB_SUCCESS)
    {
        LAGraph_Free((void **)&got_rows, NULL);
        LAGraph_Free((void **)&got_cols, NULL);
        LAGraph_Free((void **)&got_vals, NULL);
        return false;
    }

    bool ok = true;
    for (GrB_Index e = 0; e < n_expected; e++)
    {
        bool found = false;
        for (GrB_Index k = 0; k < n; k++)
        {
            if (got_rows[k] == rows[e] && got_cols[k] == cols[e])
            {
                found = true;
                break;
            }
        }
        if (!found)
        {
            LG_ERROR_MSG("expected pair (%" PRIu64 ", %" PRIu64 ") is missing", rows[e],
                         cols[e]);
            ok = false;
            break;
        }
    }

    LAGraph_Free((void **)&got_rows, NULL);
    LAGraph_Free((void **)&got_cols, NULL);
    LAGraph_Free((void **)&got_vals, NULL);
    return ok;
}

bool LG_CFL_check_nnz(GrB_Matrix M, GrB_Index n_expected, char *msg)
{
    GrB_Index nvals = 0;
    if (GrB_Matrix_nvals(&nvals, M) != GrB_SUCCESS)
    {
        return false;
    }
    if (nvals != n_expected)
    {
        LG_ERROR_MSG("expected %" PRIu64 " entries, got %" PRIu64, n_expected, nvals);
        return false;
    }
    return true;
}

char *LG_CFL_bool_matrix_to_str(GrB_Matrix M, char *msg)
{
    GrB_Index nvals = 0;
    if (GrB_Matrix_nvals(&nvals, M) != GrB_SUCCESS)
    {
        return NULL;
    }

    GrB_Index *rows = NULL, *cols = NULL;
    bool *vals = NULL;
    LAGraph_Malloc((void **)&rows, nvals, sizeof(GrB_Index), msg);
    LAGraph_Malloc((void **)&cols, nvals, sizeof(GrB_Index), msg);
    LAGraph_Malloc((void **)&vals, nvals, sizeof(bool), msg);
    if (rows == NULL || cols == NULL || vals == NULL)
    {
        LAGraph_Free((void **)&rows, NULL);
        LAGraph_Free((void **)&cols, NULL);
        LAGraph_Free((void **)&vals, NULL);
        return NULL;
    }

    // Force row-major storage so extractTuples iterates in row-major order
    // regardless of the storage format the algorithm left the matrix in.
    GrB_set(M, GrB_ROWMAJOR, GrB_STORAGE_ORIENTATION_HINT);

    GrB_Index n = nvals;
    if (GrB_Matrix_extractTuples_BOOL(rows, cols, vals, &n, M) != GrB_SUCCESS)
    {
        LAGraph_Free((void **)&rows, NULL);
        LAGraph_Free((void **)&cols, NULL);
        LAGraph_Free((void **)&vals, NULL);
        return NULL;
    }

    // Each pair renders as at most "(18446744073709551615, 18446744073709551615)"
    // (43 chars) plus one separating space.
    char *str = NULL;
    LAGraph_Malloc((void **)&str, 1 + (size_t)n * 44, sizeof(char), msg);
    if (str == NULL)
    {
        LAGraph_Free((void **)&rows, NULL);
        LAGraph_Free((void **)&cols, NULL);
        LAGraph_Free((void **)&vals, NULL);
        return NULL;
    }

    str[0] = '\0';
    for (GrB_Index i = 0; i < n; i++)
    {
        sprintf(str + strlen(str), i == 0 ? "(%" PRIu64 ", %" PRIu64 ")"
                                          : " (%" PRIu64 ", %" PRIu64 ")",
                rows[i], cols[i]);
    }

    LAGraph_Free((void **)&rows, NULL);
    LAGraph_Free((void **)&cols, NULL);
    LAGraph_Free((void **)&vals, NULL);
    return str;
}

//------------------------------------------------------------------------------
// LG_CFL_check_kron_transitions_form
//------------------------------------------------------------------------------

bool LG_CFL_check_kron_transitions_form(GrB_Matrix M, const GrB_Matrix *adj,
                                        const RSM *rsm, char *msg)
{
#if LAGRAPH_SUITESPARSE
    GrB_Index V = 0, dim = 0, n_m = 0, n_union = 0;
    GrB_Matrix term_union = NULL, allowed = NULL, kron = NULL, all = NULL,
               temp = NULL;
    GrB_Scalar true_scalar = NULL;

    if (GrB_Matrix_nrows(&V, adj[0]) != GrB_SUCCESS)
    {
        LG_ERROR_MSG("cannot read the vertex count");
        return false;
    }
    dim = rsm->state_count * V;

    if (GrB_Matrix_new(&term_union, GrB_BOOL, dim, dim) != GrB_SUCCESS ||
        GrB_Matrix_new(&kron, GrB_BOOL, dim, dim) != GrB_SUCCESS ||
        GrB_Matrix_new(&temp, GrB_BOOL, dim, dim) != GrB_SUCCESS)
    {
        LG_ERROR_MSG("cannot allocate the Kronecker workspace");
        goto fail;
    }

    // term_union = union_t kron(T_t, A_t): the lifted terminal transitions.
    for (GrB_Index t = 0; t < rsm->terminal_count; t++)
    {
        if (GrB_kronecker(kron, NULL, NULL, GxB_PAIR_BOOL,
                          rsm->terminal_matrices[t], adj[t], NULL) != GrB_SUCCESS ||
            GrB_eWiseAdd(term_union, NULL, NULL, GxB_LOR_BOOL, term_union, kron, NULL) !=
            GrB_SUCCESS)
        {
            LG_ERROR_MSG("cannot build the lifted terminal transitions");
            goto fail;
        }
    }

    // allowed = term_union ∪ union_nt kron(N_nt, ALL): every block the
    // expanded RSM may use (terminal lifts plus nonterminal macro-transitions).
    if (GrB_Matrix_dup(&allowed, term_union) != GrB_SUCCESS ||
        GrB_Matrix_new(&all, GrB_BOOL, V, V) != GrB_SUCCESS ||
        GrB_Scalar_new(&true_scalar, GrB_BOOL) != GrB_SUCCESS ||
        GrB_Scalar_setElement_BOOL(true_scalar, true) != GrB_SUCCESS ||
        GrB_Matrix_assign_Scalar(all, NULL, NULL, true_scalar, GrB_ALL, 0,
                                 GrB_ALL, V, NULL) != GrB_SUCCESS)
    {
        LG_ERROR_MSG("cannot build the allowed transition blocks");
        goto fail;
    }
    for (GrB_Index nt = 0; nt < rsm->nonterminal_count; nt++)
    {
        if (GrB_kronecker(kron, NULL, NULL, GxB_PAIR_BOOL,
                          rsm->nonterminal_matrices[nt], all, NULL) != GrB_SUCCESS ||
            GrB_eWiseAdd(allowed, NULL, NULL, GxB_LOR_BOOL, allowed, kron, NULL) !=
            GrB_SUCCESS)
        {
            LG_ERROR_MSG("cannot build the allowed transition blocks");
            goto fail;
        }
    }

    // Check 1: term_union ⊆ M  ⟺  nvals(M ∪ term_union) == nvals(M).
    if (GrB_eWiseAdd(temp, NULL, NULL, GxB_LOR_BOOL, M, term_union, NULL) != GrB_SUCCESS ||
        GrB_Matrix_nvals(&n_union, temp) != GrB_SUCCESS ||
        GrB_Matrix_nvals(&n_m, M) != GrB_SUCCESS)
    {
        LG_ERROR_MSG("cannot check the lifted terminal transitions");
        goto fail;
    }
    if (n_union != n_m)
    {
        LG_ERROR_MSG("missing lifted terminal transitions: M has %" PRIu64
                     " entries, M ∪ kron(T, A) has %" PRIu64, (uint64_t)n_m,
                     (uint64_t)n_union);
        goto fail;
    }

    // Check 2: M ⊆ allowed  ⟺  nvals(M ∪ allowed) == nvals(allowed).
    if (GrB_eWiseAdd(temp, NULL, NULL, GxB_LOR_BOOL, M, allowed, NULL) != GrB_SUCCESS ||
        GrB_Matrix_nvals(&n_union, temp) != GrB_SUCCESS ||
        GrB_Matrix_nvals(&n_m, allowed) != GrB_SUCCESS)
    {
        LG_ERROR_MSG("cannot check the allowed transition blocks");
        goto fail;
    }
    if (n_union != n_m)
    {
        LG_ERROR_MSG("entries outside the allowed transition blocks: M has %" PRIu64
                     " entries, the allowed blocks have %" PRIu64, (uint64_t)n_m,
                     (uint64_t)n_union);
        goto fail;
    }

    GrB_free(&term_union);
    GrB_free(&allowed);
    GrB_free(&kron);
    GrB_free(&all);
    GrB_free(&temp);
    GrB_free(&true_scalar);
    return true;

fail:
    GrB_free(&term_union);
    GrB_free(&allowed);
    GrB_free(&kron);
    GrB_free(&all);
    GrB_free(&temp);
    GrB_free(&true_scalar);
    return false;
#else
    (void) M;
    (void) adj;
    (void) rsm;
    LG_ERROR_MSG("requires the SuiteSparse/GraphBLAS extensions");
    return false;
#endif
}

//------------------------------------------------------------------------------
// AllPaths (set-valued) result checkers
//------------------------------------------------------------------------------

char *LG_CFL_allpaths_to_str(GrB_Matrix M, char *msg)
{
    GrB_Index nvals = 0;
    if (GrB_Matrix_nvals(&nvals, M) != GrB_SUCCESS)
    {
        return NULL;
    }

    if (nvals == 0)
    {
        char *empty = NULL;
        LAGraph_Malloc((void **)&empty, 1, sizeof(char), msg);
        if (empty != NULL)
        {
            empty[0] = '\0';
        }
        return empty;
    }

    GrB_Index nrows = 0;
    if (GrB_Matrix_nrows(&nrows, M) != GrB_SUCCESS)
    {
        return NULL;
    }

    GrB_Index *rows = NULL, *cols = NULL;
    AllPathsElem *vals = NULL;
    LAGraph_Malloc((void **)&rows, nvals, sizeof(GrB_Index), msg);
    LAGraph_Malloc((void **)&cols, nvals, sizeof(GrB_Index), msg);
    LAGraph_Malloc((void **)&vals, nvals, sizeof(AllPathsElem), msg);
    if (rows == NULL || cols == NULL || vals == NULL)
    {
        LAGraph_Free((void **)&rows, NULL);
        LAGraph_Free((void **)&cols, NULL);
        LAGraph_Free((void **)&vals, NULL);
        return NULL;
    }

    // Force row-major storage so extractTuples iterates in row-major order
    // regardless of the storage format the algorithm left the matrix in.
    GrB_set(M, GrB_ROWMAJOR, GrB_STORAGE_ORIENTATION_HINT);

    GrB_Index n = nvals;
    if (GrB_Matrix_extractTuples_UDT(rows, cols, vals, &n, M) != GrB_SUCCESS)
    {
        LAGraph_Free((void **)&rows, NULL);
        LAGraph_Free((void **)&cols, NULL);
        LAGraph_Free((void **)&vals, NULL);
        return NULL;
    }

    // Each entry renders as "(r, c):[...]" (at most 44 chars for the pair and
    // brackets) holding at most nrows distinct elements, each at most
    // "18446744073709551615" (20 chars) or "INDEX_MAX" (9 chars) plus a comma.
    size_t cap = 1 + (size_t)nvals * (44 + 21 * (nrows + 1) + 1);
    char *str = NULL;
    LAGraph_Malloc((void **)&str, cap, sizeof(char), msg);
    if (str == NULL)
    {
        LAGraph_Free((void **)&rows, NULL);
        LAGraph_Free((void **)&cols, NULL);
        LAGraph_Free((void **)&vals, NULL);
        return NULL;
    }

    size_t len = 0;
    for (GrB_Index i = 0; i < n; i++)
    {
        int wrote = sprintf(str + len, i == 0 ? "(%" PRIu64 ", %" PRIu64 "):["
                                              : " (%" PRIu64 ", %" PRIu64 "):[",
                            rows[i], cols[i]);
        len += (size_t)wrote;

        if (vals[i].n == 1)
        {
            if (vals[i].data.single_elem == GrB_INDEX_MAX)
            {
                wrote = sprintf(str + len, "INDEX_MAX");
            }
            else
            {
                wrote = sprintf(str + len, "%" PRIu64, vals[i].data.single_elem);
            }
            len += (size_t)wrote;
        }
        else
        {
            for (GrB_Index k = 0; k < vals[i].n; k++)
            {
                if (vals[i].data.middle[k] == GrB_INDEX_MAX)
                {
                    wrote = sprintf(str + len, k == 0 ? "INDEX_MAX" : ",INDEX_MAX");
                }
                else
                {
                    wrote = sprintf(str + len, k == 0 ? "%" PRIu64 : ",%" PRIu64,
                                    vals[i].data.middle[k]);
                }
                len += (size_t)wrote;
            }
        }

        wrote = sprintf(str + len, "]");
        len += (size_t)wrote;
    }
    str[len] = '\0';

    LAGraph_Free((void **)&rows, NULL);
    LAGraph_Free((void **)&cols, NULL);
    LAGraph_Free((void **)&vals, NULL);
    return str;
}

bool LG_CFL_check_allpaths_expected(GrB_Matrix M, const char *expected, char *msg)
{
    char *actual = LG_CFL_allpaths_to_str(M, msg);
    if (actual == NULL)
    {
        LG_ERROR_MSG("failed to format the AllPaths matrix");
        return false;
    }

    bool ok = (strcmp(expected, actual) == 0);
    if (!ok)
    {
        LG_ERROR_MSG("expected: %s\nactual:   %s", expected, actual);
    }

    LAGraph_Free((void **)&actual, NULL);
    return ok;
}
