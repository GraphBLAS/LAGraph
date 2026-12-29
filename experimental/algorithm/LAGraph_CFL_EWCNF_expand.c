//------------------------------------------------------------------------------
// LAGraph_CFL_EWCNF_expand: shared helpers for expanding indexed (EWCNF)
// grammar rules and remapping symbols for the optimized CFL reachability
// algorithms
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

#include "LAGraph_CFL_EWCNF_expand.h"
#include "LG_internal.h"
#include <LAGraphX.h>
#include "LAGraph_CFL_inner_try.h"

GrB_Info LAGraph_CFL_EWCNF_find_mixed_symbol(const LAGraph_rule_EWCNF *rules,
                                             GrB_Index rules_count, GrB_Index symbols_amount,
                                             int64_t *mixed, char *msg) {
    const int bit[3] = {LAGraph_EWCNF_INDEX_NONTERM, LAGraph_EWCNF_INDEX_PROD_A,
                        LAGraph_EWCNF_INDEX_PROD_B};
    uint8_t *use = NULL; // 1: used alone, 2: in an indexed family
    *mixed = -1;
    GrB_Info info = LAGraph_Calloc ((void **)&use, symbols_amount, sizeof (uint8_t), msg);
    if (info != GrB_SUCCESS) return info;
    for (GrB_Index i = 0; i < rules_count; i++) {
        const int32_t s[3] = {rules[i].nonterm, rules[i].prod_A, rules[i].prod_B};
        for (int j = 0; j < 3; j++) {
            if (s[j] < 0) continue;
            bool fam = rules[i].indexed_count > 0 && (rules[i].indexed & bit[j]);
            GrB_Index end = (GrB_Index)s[j] + (fam ? rules[i].indexed_count : 1);
            for (GrB_Index k = s[j]; k < end && k < symbols_amount; k++) use[k] |= fam ? 2 : 1;
        }
    }
    for (GrB_Index k = 0; k < symbols_amount && *mixed < 0; k++) {
        if (use[k] == 3) *mixed = (int64_t)k;
    }
    return LAGraph_Free ((void **)&use, NULL);
}

GrB_Info LAGraph_CFL_EWCNF_get_new_symbols(const LAGraph_rule_EWCNF *rules,
                                           GrB_Index rules_count, GrB_Index symbols_amount,
                                           CFL_Symbol **symbols, GrB_Index *size,
                                           char *msg) {
    *symbols = NULL;
    bool *checked = NULL;

#undef FREE_INNER

#define FREE_INNER()                                                                     \
    {                                                                                    \
        LAGraph_Free ((void **)&checked, NULL);                                            \
        LAGraph_Free ((void **)symbols, NULL);                                             \
    }

    TRY_INNER (LAGraph_Calloc ((void **)&checked, symbols_amount, sizeof (bool), msg));
    for (GrB_Index i = 0; i < symbols_amount; i++) {
        checked[i] = false;
    }

    GrB_Index capacity = 1;
    *size = 0;
    TRY_INNER (LAGraph_Calloc ((void **)symbols, capacity, sizeof (CFL_Symbol), msg));

    for (GrB_Index i = 0; i < capacity; i++) {
        CFL_Symbol sym = {0};
        (*symbols)[i] = sym;
    }

    for (GrB_Index i = 0; i < rules_count; i++) {
        LAGraph_rule_EWCNF rule = rules[i];

        int32_t prods[3] = {rule.nonterm, rule.prod_A, rule.prod_B};
        int bitmasks[3] = {LAGraph_EWCNF_INDEX_NONTERM, LAGraph_EWCNF_INDEX_PROD_A,
                           LAGraph_EWCNF_INDEX_PROD_B};

        for (GrB_Index j = 0; j < 3; j++) {
            if (prods[j] == -1) {
                continue;
            }

            // Out-of-range symbols are rejected later by the rule validation;
            // skip them here to keep the checked[] accesses in bounds.
            if ((GrB_Index)prods[j] >= symbols_amount) {
                continue;
            }

            if (checked[prods[j]])
                continue;

            checked[prods[j]] = true;

            CFL_Symbol sym;
            sym.base_index = prods[j];
            sym.index = *size;
            sym.count = rule.indexed & bitmasks[j] ? rule.indexed_count : 0;

            for (GrB_Index k = sym.base_index; k < sym.base_index + sym.count &&
                                          k < symbols_amount; k++) {
                checked[k] = true;
            }

            if (*size == capacity) {
                capacity *= 2;
                TRY_INNER (LAGraph_Realloc ((void **)symbols, capacity, capacity / 2,
                                          sizeof (CFL_Symbol), msg));
            }

            (*symbols)[(*size)++] = sym;
        }
    }

    for (GrB_Index i = 0; i < symbols_amount; i++) {
        if (checked[i])
            continue;

        if (*size == capacity) {
            capacity *= 2;
            TRY_INNER (LAGraph_Realloc ((void **)symbols, capacity, capacity / 2,
                                      sizeof (CFL_Symbol), msg));
        }

        CFL_Symbol sym;
        sym.base_index = i;
        sym.index = *size;
        sym.count = 0;

        (*symbols)[(*size)++] = sym;
        checked[i] = true;
    }

    LAGraph_Free ((void **)&checked, NULL);

    return GrB_SUCCESS;
}

GrB_Info LAGraph_CFL_EWCNF_explode_rules(const LAGraph_rule_EWCNF *rules,
                                         GrB_Index rules_count,
                                         LAGraph_rule_EWCNF **new_rules,
                                         GrB_Index *new_rules_count, char *msg) {
    *new_rules = NULL;

#undef FREE_INNER

#define FREE_INNER()                                                                     \
    {                                                                                    \
        LAGraph_Free ((void **)new_rules, NULL);                                           \
    }

    // Pass 1: the exact number of concrete rules after exploding indexed ones.
    GrB_Index new_rules_total = 0;
    for (GrB_Index i_rule = 0; i_rule < rules_count; i_rule++) {
        new_rules_total += (rules[i_rule].indexed_count == 0) ? 1 : rules[i_rule].indexed_count;
    }

    TRY_INNER (LAGraph_Calloc ((void **)new_rules, new_rules_total,
                             sizeof (LAGraph_rule_EWCNF), msg));

    // Pass 2: explode the rules into the buffer.
    GrB_Index new_rules_size = 0;
    for (GrB_Index i_rule = 0; i_rule < rules_count; i_rule++) {
        LAGraph_rule_EWCNF rule = rules[i_rule];

        if (rule.indexed_count == 0) {
            (*new_rules)[new_rules_size++] = rule;
        } else {
            for (GrB_Index rule_index = 0; rule_index < rule.indexed_count; rule_index++) {
                LAGraph_rule_EWCNF new_rule = rule;
                new_rule.indexed_count = 0;
                new_rule.indexed = 0;
                if (rule.nonterm != -1 && rule.indexed & LAGraph_EWCNF_INDEX_NONTERM) {
                    new_rule.nonterm = rule.nonterm + rule_index;
                }
                if (rule.prod_A != -1 && rule.indexed & LAGraph_EWCNF_INDEX_PROD_A) {
                    new_rule.prod_A = rule.prod_A + rule_index;
                }
                if (rule.prod_B != -1 && rule.indexed & LAGraph_EWCNF_INDEX_PROD_B) {
                    new_rule.prod_B = rule.prod_B + rule_index;
                }

                (*new_rules)[new_rules_size++] = new_rule;
            }
        }
    }

    *new_rules_count = new_rules_size;

    return GrB_SUCCESS;
}

GrB_Info LAGraph_CFL_EWCNF_split_CFL_matrix(GrB_Matrix *outputs, CFL_Matrix *matrix,
                                            uint8_t optimizations) {
#if LAGRAPH_SUITESPARSE
    char msg[LAGRAPH_MSG_LEN] = {0};
    GrB_Matrix base = NULL;
    GrB_Index *nrows = NULL, *ncols = NULL;

#undef FREE_INNER

#define FREE_INNER()                                                                     \
    {                                                                                    \
        GrB_free (&base);                                                                 \
        LAGraph_Free ((void **)&nrows, NULL);                                              \
        LAGraph_Free ((void **)&ncols, NULL);                                              \
    }

    TRY_INNER (CFL_matrix_extract_base(&base, matrix, optimizations));

    GrB_Index base_nrows, base_ncols;
    TRY_INNER (GrB_Matrix_nrows (&base_nrows, base));
    TRY_INNER (GrB_Matrix_ncols (&base_ncols, base));

    if (base_nrows == base_ncols) {
        // Ownership of the base matrix is transferred to the caller
        *outputs = base;
        return GrB_SUCCESS;
    }

    // We can create the nrows and ncols arrays with the same size; it is much
    // easier than calculating the size of each array separately.
    GrB_Index matrices_count =
        base_nrows > base_ncols ? base_nrows / base_ncols : base_ncols / base_nrows;

    TRY_INNER (LAGraph_Calloc ((void **)&nrows, matrices_count, sizeof (GrB_Index), msg));
    TRY_INNER (LAGraph_Calloc ((void **)&ncols, matrices_count, sizeof (GrB_Index), msg));

    GrB_Index graph_size = base_nrows < base_ncols ? base_nrows : base_ncols;
    for (GrB_Index i = 0; i < matrices_count; i++) {
        nrows[i] = graph_size;
        ncols[i] = graph_size;
    }

    GrB_Index m = 0, n = 0;
    if (base_nrows > base_ncols) {
        m = matrices_count;
        n = 1;
    } else {
        m = 1;
        n = matrices_count;
    }

    TRY_INNER (GxB_Matrix_split (outputs, m, n, nrows, ncols, base, GrB_NULL));

    TRY_INNER (LAGraph_Free ((void **)&nrows, NULL));
    TRY_INNER (LAGraph_Free ((void **)&ncols, NULL));
    TRY_INNER (GrB_free (&base));

    return GrB_SUCCESS;
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}

GrB_Info LAGraph_CFL_EWCNF_get_new_symbols_map(const LAGraph_rule_EWCNF *rules,
                                               GrB_Index rules_count, GrB_Index symbols_amount,
                                               CFL_Symbol **map, GrB_Index *size,
                                               char *msg, uint8_t optimizations) {
#undef FREE_INNER

#define FREE_INNER()                                                                     \
    {                                                                                    \
        LAGraph_Free ((void **)map, NULL);                                                 \
    }

    if (optimizations & LAGRAPH_CFL_OPT_BLOCK) {
        TRY_INNER (LAGraph_CFL_EWCNF_get_new_symbols (rules, rules_count, symbols_amount,
                                                    map, size, msg));
    } else {
        *size = symbols_amount;
        TRY_INNER (LAGraph_Calloc ((void **)map, symbols_amount, sizeof (CFL_Symbol), msg));
        for (GrB_Index i = 0; i < symbols_amount; i++) {
            CFL_Symbol *sym = &(*map)[i];
            sym->index = i;
            sym->base_index = i;
            sym->count = 0;
        }
    }

    return GrB_SUCCESS;
}

GrB_Info LAGraph_CFL_EWCNF_get_new_adj_matrices(const GrB_Matrix *adj_matrices,
                                                CFL_Symbol *map, GrB_Index map_size,
                                                GrB_Matrix **new_adj_matrices_p,
                                                char *msg, uint8_t optimizations) {
#if LAGRAPH_SUITESPARSE
#undef FREE_INNER

// Frees the matrices created so far together with the array itself.
// *new_adj_matrices_p is NULL until the array is allocated; the aliased
// (non-LAGRAPH_CFL_OPT_BLOCK) case returns before any allocation.
#define FREE_INNER()                                                                     \
    {                                                                                    \
        if (*new_adj_matrices_p != NULL) {                                               \
            for (GrB_Index i = 0; i < map_size; i++) {                                      \
                GrB_free (&(*new_adj_matrices_p)[i]);                                     \
            }                                                                            \
            LAGraph_Free ((void **)new_adj_matrices_p, NULL);                              \
        }                                                                                \
    }

    GrB_Index n;
    TRY_INNER (GrB_Matrix_ncols (&n, adj_matrices[0]));

    if (!(optimizations & LAGRAPH_CFL_OPT_BLOCK)) {
        // Aliased case: nothing was allocated, so there is nothing to free
        *new_adj_matrices_p = (GrB_Matrix *)adj_matrices;
        return GrB_SUCCESS;
    }

    TRY_INNER (
        LAGraph_Calloc ((void **)new_adj_matrices_p, map_size, sizeof (GrB_Matrix), msg));

    for (GrB_Index i = 0; i < map_size; i++) {
        CFL_Symbol sym = map[i];

        if (sym.count == 0) {
            TRY_INNER (
                GrB_Matrix_dup (&(*new_adj_matrices_p)[i], adj_matrices[sym.base_index]));
            continue;
        }

        GrB_Matrix new_col_matrix = NULL;
        TRY_INNER (GrB_Matrix_new (&new_col_matrix, GrB_BOOL, n * sym.count, n));
        // Register the matrix in the array before the concat so that a
        // failure there is covered by FREE_INNER.
        (*new_adj_matrices_p)[i] = new_col_matrix;
        GrB_Matrix *Tiles = (GrB_Matrix *)adj_matrices + sym.base_index;
        TRY_INNER (GxB_Matrix_concat (new_col_matrix, Tiles, sym.count, 1, GrB_NULL));
    }

    return GrB_SUCCESS;
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}

GrB_Info LAGraph_CFL_EWCNF_get_new_rules(const LAGraph_rule_EWCNF *rules,
                                         GrB_Index rules_count, CFL_Symbol *map,
                                         GrB_Index map_size,
                                         LAGraph_rule_EWCNF **new_rules,
                                         GrB_Index *new_rules_count, char *msg,
                                         uint8_t optimizations) {
    *new_rules_count = 0;
#undef FREE_INNER

#define FREE_INNER()                                                                     \
    {                                                                                    \
        LAGraph_Free ((void **)new_rules, NULL);                                           \
    }

    if (!(optimizations & LAGRAPH_CFL_OPT_BLOCK)) {
        TRY_INNER (LAGraph_CFL_EWCNF_explode_rules (rules, rules_count, new_rules,
                                                  new_rules_count, msg));
        return GrB_SUCCESS;
    }

    TRY_INNER (
        LAGraph_Calloc ((void **)new_rules, rules_count, sizeof (LAGraph_rule_EWCNF), msg));
    for (GrB_Index i = 0; i < rules_count; i++) {
        LAGraph_rule_EWCNF rule = rules[i];
        LAGraph_rule_EWCNF new_rule = rule;

        for (GrB_Index i_sym = 0; i_sym < map_size; i_sym++) {
            CFL_Symbol sym = map[i_sym];

            if (rule.nonterm != -1 && (GrB_Index)rule.nonterm == sym.base_index) {
                new_rule.nonterm = (int32_t)sym.index;
            }
            if (rule.prod_A != -1 && (GrB_Index)rule.prod_A == sym.base_index) {
                new_rule.prod_A = (int32_t)sym.index;
            }
            if (rule.prod_B != -1 && (GrB_Index)rule.prod_B == sym.base_index) {
                new_rule.prod_B = (int32_t)sym.index;
            }
        }

        (*new_rules)[(*new_rules_count)++] = new_rule;
    }

    return GrB_SUCCESS;
}
