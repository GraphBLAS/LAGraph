//------------------------------------------------------------------------------
// LAGraph_CFL_reachability_RSM: Context-Free Path Querying via Recursive State Machines
//------------------------------------------------------------------------------
//
// LAGraph, (c) 2019-2026 by The LAGraph Contributors, All Rights Reserved.
// SPDX-License-Identifier: BSD-2-Clause

// Contributed by Viacheslav Davletshin, Ilhom Kombaev,
// Semyon Grigorev, St. Petersburg State University.

//------------------------------------------------------------------------------
// Algorithm overview
//
// The CFG is first converted to a recursive state machine (RSM): a finite
// state machine augmented with "boxes" (one per nonterminal) that can be
// entered and exited recursively. A configuration is a pair (state, vertex):
// the RSM state and the graph vertex currently being read.
//
// The query is a worklist over configurations. The frontier holds the
// configurations discovered in the previous sweep; each sweep
//   1. follows terminal transitions (follow_terminals),
//   2. follows box entries / calls (follow_calls),
//   3. follows box exits / returns (follow_returns),
// and advances the frontier to the newly reached configurations. Sweeps stop
// when the frontier is empty. A vertex is reachable if the start nonterminal's
// box summary relates a source vertex to it.
//
// All transitions are applied with the Boolean ANY/PAIR semiring: ANY (OR)
// combines alternative ways to reach a configuration, PAIR (AND) combines the
// two halves of a concatenation (see the per-site comments).
//
// Example:
//
// Graph:          0 --a--> 1 --b--> 2
// RSM for S -> aSb | ab:  q0 --a--> q1, q1 --S--> q1, q1 --b--> q2 (final).
// Query from source 0: the configurations (q0, 0) -> (q1, 1) -> (q2, 2)
// are reached, so 2 is reachable via the word "ab".
//
//------------------------------------------------------------------------------

// The entry point owns the Query workspace and the output vector: LG_FREE_WORK
// (and hence LG_FREE_ALL) sweeps both on error. On success the output vector is
// transferred to the caller (reachable_local nulled) so the sweep is a no-op
// for it; free_query and GrB_free are null-safe, so the sweep is idempotent.
#define LG_FREE_WORK \
{ \
    free_query (&q); \
    GrB_free (&reachable_local); \
}

#include "LAGraphX.h"
#include "LG_internal.h"
#include "LAGraph_CFL_maxdim.h"
#include "LAGraph_CFL_RSM_internal.h"

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#if LAGRAPH_SUITESPARSE
#define ALLOC(array, n) LAGraph_Malloc((void **)&(array), (n), sizeof *(array), msg)
#define CALLOC(array, n) LAGraph_Calloc((void **)&(array), (n), sizeof *(array), msg)
#define FREE(array) LAGraph_Free((void **)&(array), NULL)

// Initial capacity of the Tuples buffer and the Support hash table.
#define TUPLES_INIT_CAP 64
// Growth factor applied when either structure runs out of room.
#define TUPLES_GROW_FACTOR 2
// The Support hash table is resized once its load reaches 3/4 of capacity.
#define SUPPORT_MAX_LOAD_DENOM 4

// Error handling: every helper checks its calls with TRY_INNER and binds
// FREE_INNER() to a no-op, because all allocations land in struct fields
// (Query, Setup, TerminalPlan, Tuples, Support) and cleanup is centralized in
// free_query / free_setup, which the owner calls unconditionally on every
// path (the entry point sweeps free_query in its tail; init_query sweeps
// free_setup right after build_plan). Realloc-based growth keeps the old
// arrays intact on failure, so no partial state escapes the sweep.

// Dynamic array of (row, col, value) tuples: shuttles entries between
// GraphBLAS matrices and flat buffers (read_tuples / build_from_tuples).
typedef struct
{
    GrB_Index *row, *col;
    bool *value;
    GrB_Index count, capacity;
} Tuples;

static void free_tuples(Tuples *tup)
{
    FREE (tup->row);
    FREE (tup->col);
    FREE (tup->value);
}

// Reserve space for an entire batch. On error the owner releases all arrays,
// including any that have already grown.
static int reserve_more(Tuples *tup, GrB_Index extra, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    const size_t limit = SIZE_MAX / sizeof *tup->row;
    if (extra > limit - tup->count)
        return GrB_OUT_OF_MEMORY; // LCOV_EXCL_LINE - needs extra > SIZE_MAX/8 - count (~2^58 tuples); unreachable with real data
    GrB_Index needed = tup->count + extra;
    if (needed <= tup->capacity)
        return GrB_SUCCESS;

    GrB_Index capacity = tup->capacity == 0 ? TUPLES_INIT_CAP : tup->capacity;
    while (capacity < needed)
        capacity = capacity <= limit / TUPLES_GROW_FACTOR ? TUPLES_GROW_FACTOR * capacity : needed;

    TRY_INNER (LAGraph_Realloc ((void **)&tup->row, capacity, tup->capacity, sizeof *tup->row, msg));
    TRY_INNER (LAGraph_Realloc ((void **)&tup->col, capacity, tup->capacity, sizeof *tup->col, msg));
    TRY_INNER (LAGraph_Realloc ((void **)&tup->value, capacity, tup->capacity, sizeof *tup->value, msg));
    tup->capacity = capacity;
    return GrB_SUCCESS;
}

static void append_tuple(Tuples *tup, GrB_Index row, GrB_Index col)
{
    tup->row[tup->count] = row;
    tup->col[tup->count] = col;
    tup->value[tup->count] = true;
    ++tup->count;
}

static int read_tuples(Tuples *tup, GrB_Matrix matrix, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    GrB_Index count;
    TRY_INNER (GrB_Matrix_nvals (&count, matrix));
    tup->count = 0;
    TRY_INNER (reserve_more(tup, count, msg));
    TRY_INNER (GrB_Matrix_extractTuples_BOOL (tup->row, tup->col, tup->value, &count, matrix));
    tup->count = count;
    return GrB_SUCCESS;
}

static int build_from_tuples(GrB_Matrix matrix, const Tuples *tup, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    TRY_INNER (GrB_Matrix_build_BOOL (matrix, tup->row, tup->col, tup->value, tup->count, GrB_LOR));
    return GrB_SUCCESS;
}

// Each dual family tracks the columns member*V+v for which its graph label
// has an outgoing edge at v. All valid column indices fit below UINT64_MAX.
typedef struct
{
    GrB_Index *keys;
    GrB_Index count, capacity;
} Support;

static GrB_Index support_slot(const Support *s, GrB_Index key)
{
    uint64_t hash = key;
    hash = (hash ^ (hash >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    hash = (hash ^ (hash >> 27)) * UINT64_C(0x94d049bb133111eb);
    hash ^= hash >> 31;

    GrB_Index mask = s->capacity - 1;
    GrB_Index slot = hash & mask;
    while (s->keys[slot] != UINT64_MAX && s->keys[slot] != key)
        slot = (slot + 1) & mask;
    return slot;
}

static int add_support(Support *s, GrB_Index key, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    if (s->count >= s->capacity - s->capacity / SUPPORT_MAX_LOAD_DENOM)
    {
        if (s->capacity > UINT64_MAX / TUPLES_GROW_FACTOR)
            return GrB_OUT_OF_MEMORY; // LCOV_EXCL_LINE - needs capacity > UINT64_MAX/TUPLES_GROW_FACTOR; unreachable with real data
        Support grown = {.count = s->count,
                         .capacity = s->capacity ? TUPLES_GROW_FACTOR * s->capacity
                                                 : TUPLES_INIT_CAP};
        TRY_INNER (ALLOC (grown.keys, grown.capacity));
        memset (grown.keys, 0xff, grown.capacity * sizeof *grown.keys);
        for (GrB_Index i = 0; i < s->capacity; ++i)
        {
            if (s->keys[i] != UINT64_MAX)
                grown.keys[support_slot(&grown, s->keys[i])] = s->keys[i];
        }
        FREE (s->keys);
        *s = grown;
    }
    GrB_Index slot = support_slot(s, key);
    if (s->keys[slot] == UINT64_MAX)
    {
        s->keys[slot] = key;
        ++s->count;
    }
    return GrB_SUCCESS;
}

// Terminal families share a source state (forward) or a destination state
// (dual). Each transition belongs to one family or runs separately by label.
typedef struct
{
    bool dual;
    GrB_Index anchor;
    GrB_Matrix incidence, operand; // operand holds forward output or dual input
    Support support;
    Tuples input; // dual frontier entries gathered this sweep
} Family;

// One transition assigned to a family: the owning family and the transition's
// local index within that family.
typedef struct
{
    Family *family;
    GrB_Index local;
} Member;

// Transitions of one graph label that belong to no family; applied
// individually, grouped by label.
typedef struct
{
    GrB_Matrix transitions;
    GrB_Matrix graph; // borrowed adjacency matrix for this label
    GrB_Index *sources;
    GrB_Index count;
} OrdinaryLabel;

// Precomputed plan for applying all terminal transitions in one sweep: the
// batched families plus the ordinary (per-label) transitions.
typedef struct
{
    Family *families;
    GrB_Index count;
    GrB_Index *dual_offsets; // members with source q occupy [offset[q], offset[q+1])
    Member *dual_members;
    OrdinaryLabel *ordinary;
    GrB_Index ordinary_count;
} TerminalPlan;

static void free_plan(TerminalPlan *plan)
{
    for (GrB_Index i = 0; i < plan->count; ++i)
    {
        Family *f = &plan->families[i];
        GrB_free (&f->incidence);
        GrB_free (&f->operand);
        FREE (f->support.keys);
        free_tuples(&f->input);
    }
    for (GrB_Index i = 0; i < plan->ordinary_count; ++i)
    {
        GrB_free (&plan->ordinary[i].transitions);
        FREE (plan->ordinary[i].sources);
    }
    FREE (plan->families);
    FREE (plan->dual_offsets);
    FREE (plan->dual_members);
    FREE (plan->ordinary);
}

// One RSM terminal transition (label, from-state, to-state) and the family it
// was claimed into (member.family == NULL if it stays on the ordinary path).
typedef struct
{
    GrB_Index label, from, to;
    Member member;
    bool claimed; // oversized families stay together on the ordinary path
} Transition;

// CSR-style index of transitions grouped by a state (source or destination).
typedef struct
{
    GrB_Index *offsets, *ids;
    GrB_Index branching_states;
} StateIndex;

// A state eligible to anchor a family: dual (group by destination) or forward
// (group by source), with its branching degree (used to order the selection).
typedef struct
{
    bool dual;
    GrB_Index anchor, degree;
} Candidate;

// Family discovery scratch expires before the first sweep.
typedef struct
{
    Transition *transitions; // grouped by label
    GrB_Index *label_offsets;
    StateIndex by_source, by_destination;
    GrB_Index *cursor;
    Candidate *candidates;
    GrB_Index dual_count;
    Tuples entries, incidence;
    // Edge-list cache for build_family: members of a family often share a
    // graph label, so each distinct label is extracted once and reused. The
    // storage persists across family calls (arrays keep their capacity);
    // label_cache_count is reset per call.
    GrB_Index *label_cache;
    Tuples *tuple_cache;
    GrB_Index label_cache_count, label_cache_capacity;
} Setup;

static void free_setup(Setup *s)
{
    FREE (s->transitions);
    FREE (s->label_offsets);
    FREE (s->by_source.offsets);
    FREE (s->by_source.ids);
    FREE (s->by_destination.offsets);
    FREE (s->by_destination.ids);
    FREE (s->cursor);
    FREE (s->candidates);
    free_tuples(&s->entries);
    free_tuples(&s->incidence);
    for (GrB_Index c = 0; c < s->label_cache_capacity; ++c)
        free_tuples(&s->tuple_cache[c]);
    FREE (s->label_cache);
    FREE (s->tuple_cache);
}

static int collect_transitions(Setup *s, const RSM *rsm, const GrB_Matrix *graph, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    GrB_Index labels = rsm->terminal_count;
    TRY_INNER (CALLOC (s->label_offsets, labels + 1));
    GrB_Index total = 0;
    for (GrB_Index t = 0; t < labels; ++t)
    {
        GrB_Index edges;
        TRY_INNER (GrB_Matrix_nvals (&edges, graph[t]));
        if (edges > 0)
        {
            GrB_Index count;
            TRY_INNER (GrB_Matrix_nvals (&count, rsm->terminal_matrices[t]));
            if (count > SIZE_MAX / sizeof (Transition) - total)
                return GrB_OUT_OF_MEMORY; // LCOV_EXCL_LINE - needs a terminal matrix with nnz near SIZE_MAX/sizeof(Transition); unreachable with real data
            total += count;
        }
        s->label_offsets[t + 1] = total;
    }
    if (total == 0)
        return GrB_SUCCESS;

    TRY_INNER (CALLOC (s->transitions, total));
    for (GrB_Index t = 0; t < labels; ++t)
    {
        GrB_Index first = s->label_offsets[t];
        if (first == s->label_offsets[t + 1])
            continue;
        TRY_INNER (read_tuples(&s->entries, rsm->terminal_matrices[t], msg));
        for (GrB_Index k = 0; k < s->entries.count; ++k)
        {
            Transition *tr = &s->transitions[first + k];
            tr->label = t;
            tr->from = s->entries.row[k];
            tr->to = s->entries.col[k];
        }
    }
    return GrB_SUCCESS;
}

// Convert counts stored at offset[q+1] to ranges and initialize write positions.
static void finish_offsets(GrB_Index *offsets, GrB_Index *cursor, GrB_Index Q)
{
    for (GrB_Index q = 0; q < Q; ++q)
    {
        offsets[q + 1] += offsets[q];
        cursor[q] = offsets[q];
    }
}

// Indexes transitions into a StateIndex (CSR grouped by state).
static int index_transitions(StateIndex *index, const Transition *tr, GrB_Index count, GrB_Index Q,
                             bool dual, GrB_Index *cursor, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    TRY_INNER (CALLOC (index->offsets, Q + 1));
    TRY_INNER (ALLOC (index->ids, count));
    for (GrB_Index k = 0; k < count; ++k)
    {
        GrB_Index state = dual ? tr[k].to : tr[k].from;
        if (++index->offsets[state + 1] == 2)
            ++index->branching_states;
    }
    finish_offsets(index->offsets, cursor, Q);
    for (GrB_Index k = 0; k < count; ++k)
    {
        GrB_Index state = dual ? tr[k].to : tr[k].from;
        index->ids[cursor[state]++] = k;
    }
    return GrB_SUCCESS;
}

static int compare_candidates(const void *left, const void *right)
{
    const Candidate *a = left, *b = right;
    if (a->degree != b->degree)
        return a->degree > b->degree ? -1 : 1;
    if (a->dual != b->dual)
        return a->dual ? 1 : -1;
    return (a->anchor > b->anchor) - (a->anchor < b->anchor);
}

static int build_family(Family *f, Setup *s, const GrB_Index *ids, GrB_Index count,
                        const GrB_Matrix *graph, GrB_Index V, GrB_Index width, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    Tuples *inc = &s->incidence;
    inc->count = 0;
    if (s->label_cache_capacity < count)
    {
        // Realloc keeps the old arrays intact on failure, so free_setup can
        // still release them; the fresh tail is zeroed for the same reason.
        TRY_INNER (LAGraph_Realloc ((void **)&s->label_cache, count, s->label_cache_capacity,
            sizeof (GrB_Index), msg));
        TRY_INNER (LAGraph_Realloc ((void **)&s->tuple_cache, count, s->label_cache_capacity,
            sizeof (Tuples), msg));
        memset (s->tuple_cache + s->label_cache_capacity, 0,
            (count - s->label_cache_capacity) * sizeof (Tuples));
        s->label_cache_capacity = count;
    }
    s->label_cache_count = 0;
    for (GrB_Index m = 0; m < count; ++m)
    {
        Transition *tr = &s->transitions[ids[m]];
        tr->member = (Member){f, m};
        GrB_Index slot = s->label_cache_count;
        for (GrB_Index c = 0; c < s->label_cache_count; ++c)
        {
            if (s->label_cache[c] == tr->label)
            {
                slot = c;
                break;
            }
        }
        if (slot == s->label_cache_count)
        {
            s->label_cache[s->label_cache_count] = tr->label;
            // read_tuples resets count and reuses the slot's cached arrays
            // (their capacity persists across family calls); zeroing the
            // struct here would orphan the previously allocated arrays.
            TRY_INNER (read_tuples(&s->tuple_cache[s->label_cache_count], graph[tr->label], msg));
            ++s->label_cache_count;
        }
        const Tuples *edges = &s->tuple_cache[slot];
        TRY_INNER (reserve_more(inc, edges->count, msg));
        for (GrB_Index k = 0; k < edges->count; ++k)
        {
            GrB_Index v = edges->row[k], w = edges->col[k];
            if (f->dual)
            {
                GrB_Index column = m * V + v;
                TRY_INNER (add_support(&f->support, column, msg));
                append_tuple(inc, column, w);
            }
            else
                append_tuple(inc, v, tr->to * V + w);
        }
    }
    // Forward labels with the same continuation share a column. Dual labels
    // use distinct member blocks even when they share both endpoint states.
    TRY_INNER (GrB_Matrix_new (&f->incidence, GrB_BOOL, f->dual ? width : V, f->dual ? V : width));
    TRY_INNER (build_from_tuples(f->incidence, inc, msg));
    TRY_INNER (GrB_Matrix_new (&f->operand, GrB_BOOL, V, width));
    return GrB_SUCCESS;
}

// Selects which terminal transitions to batch into families: greedily claims
// branching states (highest degree first) as family anchors and builds each
// family's incidence matrix.
static int select_families(TerminalPlan *plan, Setup *s, GrB_Index total, GrB_Index Q, GrB_Index V,
                           const GrB_Matrix *graph, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    if (total < 2)
        return GrB_SUCCESS;
    TRY_INNER (ALLOC (s->cursor, Q));
    TRY_INNER (index_transitions(&s->by_source, s->transitions, total, Q, false, s->cursor, msg));
    TRY_INNER (index_transitions(&s->by_destination, s->transitions, total, Q, true, s->cursor, msg));

    GrB_Index capacity = s->by_source.branching_states + s->by_destination.branching_states;
    if (capacity == 0)
        return GrB_SUCCESS;
    TRY_INNER (ALLOC (s->candidates, capacity));
    GrB_Index n = 0;
    for (GrB_Index q = 0; q < Q; ++q)
    {
        GrB_Index outgoing = s->by_source.offsets[q + 1] - s->by_source.offsets[q];
        GrB_Index incoming = s->by_destination.offsets[q + 1] - s->by_destination.offsets[q];
        if (outgoing >= 2)
            s->candidates[n++] = (Candidate){false, q, outgoing};
        if (incoming >= 2)
            s->candidates[n++] = (Candidate){true, q, incoming};
    }
    // Greedily claim the largest family first. Ties favor a shared source,
    // then the lowest state index.
    qsort (s->candidates, n, sizeof *s->candidates, compare_candidates);
    // At most one family per candidate (n), and each family claims at least
    // two transitions that no other family may claim, so at most total/2
    // families can form. Allocate the tighter of the two bounds.
    TRY_INNER (CALLOC (plan->families, LAGRAPH_MIN(n, total / 2)));

    for (GrB_Index i = 0; i < n; ++i)
    {
        Candidate c = s->candidates[i];
        StateIndex *index = c.dual ? &s->by_destination : &s->by_source;
        GrB_Index *ids = index->ids + index->offsets[c.anchor];
        // Each endpoint range is visited once, so compact it in place.
        GrB_Index count = 0;
        for (GrB_Index k = 0; k < c.degree; ++k)
            if (!s->transitions[ids[k]].claimed)
                ids[count++] = ids[k];
        if (count < 2)
            continue;
        for (GrB_Index k = 0; k < count; ++k)
            s->transitions[ids[k]].claimed = true;

        GrB_Index blocks = c.dual ? count : Q;
        if (!product_fits(blocks, V) || !product_fits(blocks * V, V))
            continue;

        Family *f = &plan->families[plan->count++];
        f->anchor = c.anchor;
        f->dual = c.dual;
        if (f->dual)
            s->dual_count += count;
        TRY_INNER (build_family(f, s, ids, count, graph, V, blocks * V, msg));
    }
    return GrB_SUCCESS;
}

// Builds the per-source-state index of dual-family members (dual_offsets /
// dual_members), so apply_dual can route a frontier entry to the right families.
static int index_dual_members(TerminalPlan *plan, Setup *s, GrB_Index total, GrB_Index Q, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    if (s->dual_count == 0)
        return GrB_SUCCESS;

    TRY_INNER (CALLOC (plan->dual_offsets, Q + 1));
    TRY_INNER (ALLOC (plan->dual_members, s->dual_count));
    for (GrB_Index k = 0; k < total; ++k)
    {
        Transition *tr = &s->transitions[k];
        if (tr->member.family && tr->member.family->dual)
            ++plan->dual_offsets[tr->from + 1];
    }
    finish_offsets(plan->dual_offsets, s->cursor, Q);
    for (GrB_Index k = 0; k < total; ++k)
    {
        Transition *tr = &s->transitions[k];
        if (tr->member.family && tr->member.family->dual)
            plan->dual_members[s->cursor[tr->from]++] = tr->member;
    }
    return GrB_SUCCESS;
}

// Groups the transitions that belong to no family by graph label into
// OrdinaryLabel entries (applied individually during a sweep).
static int build_ordinary_labels(TerminalPlan *plan, Setup *s, const RSM *rsm,
                                 const GrB_Matrix *graph, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    Tuples *edges = &s->entries;
    for (GrB_Index t = 0; t < rsm->terminal_count; ++t)
    {
        edges->count = 0;
        GrB_Index first = s->label_offsets[t], end = s->label_offsets[t + 1];
        TRY_INNER (reserve_more(edges, end - first, msg));
        for (GrB_Index k = first; k < end; ++k)
        {
            Transition *tr = &s->transitions[k];
            if (tr->member.family == NULL)
                append_tuple(edges, tr->from, tr->to);
        }
        if (edges->count == 0)
            continue;
        if (plan->ordinary == NULL)
            TRY_INNER (CALLOC (plan->ordinary, rsm->terminal_count));
        OrdinaryLabel *label = &plan->ordinary[plan->ordinary_count++];
        label->graph = graph[t];
        label->count = edges->count;
        TRY_INNER (ALLOC (label->sources, label->count));
        memcpy (label->sources, edges->row, label->count * sizeof *label->sources);
        TRY_INNER (GrB_Matrix_new (&label->transitions, GrB_BOOL, rsm->state_count, rsm->state_count));
        TRY_INNER (build_from_tuples(label->transitions, edges, msg));
    }
    return GrB_SUCCESS;
}

// Builds the TerminalPlan: collects every terminal transition, optionally
// selects batched families (when batch_terminal_transitions is set), and groups
// the remaining transitions by graph label.
static int build_plan(TerminalPlan *plan, Setup *s, const RSM *rsm, const GrB_Matrix *graph,
                      GrB_Index V, bool batch_terminal_transitions, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    if (rsm->terminal_count == 0)
        return GrB_SUCCESS;
    TRY_INNER (collect_transitions(s, rsm, graph, msg));
    GrB_Index total = s->label_offsets[rsm->terminal_count];
    if (total == 0)
        return GrB_SUCCESS;

    if (batch_terminal_transitions)
    {
        TRY_INNER (select_families(plan, s, total, rsm->state_count, V, graph, msg));
        TRY_INNER (index_dual_members(plan, s, total, rsm->state_count, msg));
    }
    return build_ordinary_labels(plan, s, rsm, graph, msg);
}

// During a sweep, contributions use rows state*V+entry and columns current.
// The first nonempty product becomes the accumulator by exchanging handles.
typedef struct
{
    GrB_Matrix entries, product;
    bool empty;
} Accumulator;

// Merges a freshly computed product into the accumulator: the first nonempty
// product becomes the accumulator by exchanging handles; later ones are OR'd in.
static int merge_product(Accumulator *acc, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    GrB_Index count;
    TRY_INNER (GrB_Matrix_nvals (&count, acc->product));
    if (count == 0)
        return GrB_SUCCESS;

    if (acc->empty)
    {
        GrB_Matrix swap = acc->entries;
        acc->entries = acc->product;
        acc->product = swap;
        acc->empty = false;
    }
    else
        TRY_INNER (GrB_eWiseAdd (acc->entries, NULL, NULL, GrB_LOR, acc->entries, acc->product, NULL));
    return GrB_SUCCESS;
}

// Computes left*right under the Boolean ANY/PAIR semiring and merges the
// result into the accumulator. ANY/PAIR is the existential-reachability
// semiring: ANY (OR) combines the alternative intermediate vertices, PAIR (AND)
// requires both halves of the concatenation to hold.
static int add_product(Accumulator *acc, GrB_Matrix left, GrB_Matrix right, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    TRY_INNER (GrB_mxm (acc->product, NULL, NULL, GrB_LOR_LAND_SEMIRING_BOOL, left, right, NULL));
    return merge_product(acc, msg);
}

typedef struct
{
    GrB_Matrix summary; // completed (entry, exit) pairs for this box
    GrB_Matrix waiting; // (continuation state * V + caller entry, callee entry)
} Box;

typedef struct
{
    const RSM *rsm;
    GrB_Index V;
    const GrB_Index *sources; // source vertices (used for result extraction)
    GrB_Index num_sources;

    TerminalPlan terminals;
    Box *boxes;
    GrB_Matrix frontier, seen, calls; // row = state, column = entry*V+current
    GrB_Matrix shifted, returns, square;
    Accumulator acc;
    GrB_Vector active_rows, call_entries;
    GrB_Index *active_states;
    bool *active;
    Tuples scratch, call_tuples;
} Query;

static void free_query(Query *q)
{
    free_plan(&q->terminals);
    if (q->boxes != NULL)
    {
        for (GrB_Index i = 0; i < q->rsm->nonterminal_count; ++i)
        {
            GrB_free (&q->boxes[i].summary);
            GrB_free (&q->boxes[i].waiting);
        }
        FREE (q->boxes);
    }
    GrB_free (&q->frontier);
    GrB_free (&q->seen);
    GrB_free (&q->calls);
    GrB_free (&q->shifted);
    GrB_free (&q->returns);
    GrB_free (&q->square);
    GrB_free (&q->acc.entries);
    GrB_free (&q->acc.product);
    GrB_free (&q->active_rows);
    GrB_free (&q->call_entries);
    FREE (q->active_states);
    FREE (q->active);
    free_tuples(&q->scratch);
    free_tuples(&q->call_tuples);
}

static GrB_Info init_query(Query *q, const GrB_Matrix *graph, const GrB_Index *sources,
                           GrB_Index num_sources, bool batch_terminal_transitions, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    const RSM *rsm = q->rsm;
    GrB_Index Q = rsm->state_count, V = q->V;
    q->sources = sources;
    q->num_sources = num_sources;

    Setup setup = {0};
    GrB_Info status = build_plan(&q->terminals, &setup, rsm, graph, V, batch_terminal_transitions,
                                 msg);
    free_setup(&setup);
    TRY_INNER (status);

    TRY_INNER (CALLOC (q->boxes, rsm->nonterminal_count));
    for (GrB_Index i = 0; i < rsm->nonterminal_count; ++i)
    {
        TRY_INNER (GrB_Matrix_new (&q->boxes[i].summary, GrB_BOOL, V, V));
        TRY_INNER (GrB_Matrix_new (&q->boxes[i].waiting, GrB_BOOL, Q * V, V));
    }

    TRY_INNER (GrB_Matrix_new (&q->frontier, GrB_BOOL, Q, V * V));
    TRY_INNER (GrB_Matrix_new (&q->calls, GrB_BOOL, Q, V * V));
    TRY_INNER (GrB_Matrix_new (&q->shifted, GrB_BOOL, Q, V * V));
    TRY_INNER (GrB_Matrix_new (&q->returns, GrB_BOOL, 1, V * V));
    TRY_INNER (GrB_Matrix_new (&q->acc.entries, GrB_BOOL, Q * V, V));
    TRY_INNER (GrB_Matrix_new (&q->acc.product, GrB_BOOL, Q * V, V));
    q->acc.empty = true;
    if (q->terminals.count > 0)
        TRY_INNER (GrB_Matrix_new (&q->square, GrB_BOOL, V, V));
    TRY_INNER (GrB_Vector_new (&q->call_entries, GrB_BOOL, V));
    TRY_INNER (GrB_Vector_new (&q->active_rows, GrB_BOOL, Q));
    TRY_INNER (ALLOC (q->active, Q));
    TRY_INNER (ALLOC (q->active_states, Q));

    GrB_Index start = rsm->start_states[rsm->start_nonterminal];
    for (GrB_Index i = 0; i < num_sources; ++i)
    {
        GrB_Index s = sources[i];
        TRY_INNER (GrB_Matrix_setElement_BOOL (q->frontier, true, start, s * V + s));
    }
    TRY_INNER (GrB_Matrix_dup (&q->seen, q->frontier));
    return GrB_SUCCESS;
}

// Route a family product back to the shared (state*V+entry, current) layout.
static int scatter_family(Query *q, const Family *f, GrB_Matrix product, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    Tuples *t = &q->scratch;
    TRY_INNER (read_tuples(t, product, msg));
    if (t->count == 0)
        return GrB_SUCCESS;
    for (GrB_Index k = 0; k < t->count; ++k)
    {
        GrB_Index state = f->anchor;
        if (!f->dual)
        {
            state = t->col[k] / q->V;
            t->col[k] %= q->V;
        }
        t->row[k] += state * q->V;
    }
    // clear is intentional: build_from_tuples (GrB_Matrix_build) accumulates
    // into the existing contents, so the scratch must be emptied first to
    // rebuild it from the fresh tuple list (the descriptor idiom does not apply
    // to tuple build).
    TRY_INNER (GrB_Matrix_clear (q->acc.product));
    TRY_INNER (build_from_tuples(q->acc.product, t, msg));
    return merge_product(&q->acc, msg);
}

// Applies a forward family: routes the frontier row of the anchor state through
// the family's incidence matrix and scatters the result back.
static int apply_forward(Query *q, Family *f, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    GrB_Index V = q->V;
    TRY_INNER (GxB_Matrix_reshape (q->square, false, 1, V * V, NULL));
    TRY_INNER (GrB_Matrix_extract (q->square, NULL, NULL, q->frontier, &f->anchor, 1, GrB_ALL, V * V,
                               NULL));
    TRY_INNER (GxB_Matrix_reshape (q->square, false, V, V, NULL));
    TRY_INNER (GrB_mxm (f->operand, NULL, NULL, GrB_LOR_LAND_SEMIRING_BOOL, q->square, f->incidence, NULL));
    return scatter_family(q, f, f->operand, msg);
}

static int apply_dual(Query *q, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    TerminalPlan *plan = &q->terminals;
    Tuples *frontier = &q->scratch;
    TRY_INNER (read_tuples(frontier, q->frontier, msg));

    // Scan the frontier once for all dual families. Route only to members
    // whose label has an outgoing graph edge at the current vertex.
    for (GrB_Index k = 0; k < frontier->count; ++k)
    {
        GrB_Index state = frontier->row[k];
        GrB_Index entry = frontier->col[k] / q->V;
        GrB_Index current = frontier->col[k] % q->V;
        for (GrB_Index p = plan->dual_offsets[state]; p < plan->dual_offsets[state + 1]; ++p)
        {
            Member m = plan->dual_members[p];
            GrB_Index column = m.local * q->V + current;
            Support *support = &m.family->support;
            if (support->keys[support_slot(support, column)] != column)
                continue;
            Tuples *input = &m.family->input;
            TRY_INNER (reserve_more(input, 1, msg));
            append_tuple(input, entry, column);
        }
    }

    for (GrB_Index i = 0; i < plan->count; ++i)
    {
        Family *f = &plan->families[i];
        Tuples *input = &f->input;
        if (input->count == 0)
            continue;
        // clear is intentional: build_from_tuples accumulates, so the operand
        // scratch is emptied before rebuilding it from this sweep's input.
        TRY_INNER (GrB_Matrix_clear (f->operand));
        TRY_INNER (build_from_tuples(f->operand, input, msg));
        input->count = 0;
        TRY_INNER (GrB_mxm (q->square, NULL, NULL, GrB_LOR_LAND_SEMIRING_BOOL, f->operand, f->incidence, NULL));
        TRY_INNER (scatter_family(q, f, q->square, msg));
    }
    return GrB_SUCCESS;
}

static int shift_frontier(Query *q, GrB_Matrix transitions, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    TRY_INNER (
        GrB_mxm (q->shifted, NULL, NULL, GrB_LOR_LAND_SEMIRING_BOOL, transitions, q->frontier, GrB_DESC_T0));
    TRY_INNER (GxB_Matrix_reshape (q->shifted, false, q->rsm->state_count * q->V, q->V, NULL));
    return GrB_SUCCESS;
}

static int reset_shifted(Query *q, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    TRY_INNER (GrB_Matrix_clear (q->shifted));
    TRY_INNER (GxB_Matrix_reshape (q->shifted, false, q->rsm->state_count, q->V * q->V, NULL));
    return GrB_SUCCESS;
}

// Applies all terminal transitions (batched families plus ordinary per-label
// transitions) to the current frontier, accumulating the results.
static int follow_terminals(Query *q, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    TerminalPlan *plan = &q->terminals;
    if (plan->count == 0 && plan->ordinary_count == 0)
        return GrB_SUCCESS;
    GrB_Index count = q->rsm->state_count;
    TRY_INNER (GrB_reduce (q->active_rows, NULL, NULL, GrB_LOR_MONOID_BOOL, q->frontier, NULL));
    TRY_INNER (GrB_Vector_extractTuples_BOOL (q->active_states, NULL, &count, q->active_rows));
    memset (q->active, 0, q->rsm->state_count * sizeof *q->active);
    bool any_dual = false;
    for (GrB_Index k = 0; k < count; ++k)
    {
        GrB_Index state = q->active_states[k];
        q->active[state] = true;
        if (plan->dual_offsets && plan->dual_offsets[state] != plan->dual_offsets[state + 1])
            any_dual = true;
    }
    for (GrB_Index i = 0; i < plan->count; ++i)
    {
        Family *f = &plan->families[i];
        if (!f->dual && q->active[f->anchor])
            TRY_INNER (apply_forward(q, f, msg));
    }
    if (any_dual)
        TRY_INNER (apply_dual(q, msg));

    for (GrB_Index i = 0; i < plan->ordinary_count; ++i)
    {
        OrdinaryLabel *label = &plan->ordinary[i];
        for (GrB_Index k = 0; k < label->count; ++k)
        {
            if (q->active[label->sources[k]])
            {
                TRY_INNER (shift_frontier(q, label->transitions, msg));
                TRY_INNER (add_product(&q->acc, q->shifted, label->graph, msg));
                TRY_INNER (reset_shifted(q, msg));
                break;
            }
        }
    }
    return GrB_SUCCESS;
}

// Every nonempty column v in the shifted frontier starts the box at (v, v).
static int collect_calls(Query *q, GrB_Index start, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    TRY_INNER (GrB_reduce (q->call_entries, NULL, NULL, GrB_LOR_MONOID_BOOL, q->shifted, GrB_DESC_T0));
    GrB_Index count;
    TRY_INNER (GrB_Vector_nvals (&count, q->call_entries));
    Tuples *calls = &q->call_tuples;
    TRY_INNER (reserve_more(calls, count, msg));
    GrB_Index first = calls->count;
    TRY_INNER (GrB_Vector_extractTuples_BOOL (calls->col + first, NULL, &count, q->call_entries));
    for (GrB_Index k = first; k < first + count; ++k)
    {
        GrB_Index v = calls->col[k];
        calls->col[k] = v * q->V + v;
        calls->row[k] = start;
        calls->value[k] = true;
    }
    calls->count += count;
    return GrB_SUCCESS;
}

// Follows box entries (calls): for each nonterminal, shifts the frontier by its
// transition matrix, collects the call sites, applies already-known summaries,
// and records the waiting callers for future returns.
static int follow_calls(Query *q, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    Tuples *calls = &q->call_tuples;
    calls->count = 0;
    for (GrB_Index i = 0; i < q->rsm->nonterminal_count; ++i)
    {
        GrB_Matrix transitions = q->rsm->nonterminal_matrices[i];
        TRY_INNER (shift_frontier(q, transitions, msg));
        GrB_Index count;
        TRY_INNER (GrB_Matrix_nvals (&count, q->shifted));
        if (count > 0)
        {
            Box *box = &q->boxes[i];
            TRY_INNER (collect_calls(q, q->rsm->start_states[i], msg));
            // Follow known summaries now and save the callers for future returns.
            GrB_Index known;
            TRY_INNER (GrB_Matrix_nvals (&known, box->summary));
            if (known > 0)
                TRY_INNER (add_product(&q->acc, q->shifted, box->summary, msg));
            TRY_INNER (
                GrB_eWiseAdd (box->waiting, NULL, NULL, GrB_LOR, box->waiting, q->shifted, NULL));
        }
        TRY_INNER (reset_shifted(q, msg));
    }
    // clear is intentional: build_from_tuples accumulates, so the calls matrix
    // is emptied before rebuilding it from this sweep's collected calls.
    TRY_INNER (GrB_Matrix_clear (q->calls));
    if (calls->count > 0)
        TRY_INNER (build_from_tuples(q->calls, calls, msg));
    return GrB_SUCCESS;
}

static int resume_callers(Query *q, Box *box, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    // Remove pairs already in the box summary using its complemented structure.
    GrB_Index count;
    TRY_INNER (GrB_Matrix_nvals (&count, box->summary));
    if (count > 0)
    {
        TRY_INNER (
            GrB_apply (q->returns, box->summary, NULL, GrB_IDENTITY_BOOL, q->returns, GrB_DESC_RSC));
        TRY_INNER (GrB_Matrix_nvals (&count, q->returns));
        if (count == 0)
            return GrB_SUCCESS;
    }
    TRY_INNER (GrB_eWiseAdd (box->summary, NULL, NULL, GrB_LOR, box->summary, q->returns, NULL));
    TRY_INNER (GrB_Matrix_nvals (&count, box->waiting));
    if (count > 0)
        TRY_INNER (add_product(&q->acc, box->waiting, q->returns, msg));
    return GrB_SUCCESS;
}

static int follow_returns(Query *q, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    for (GrB_Index i = 0; i < q->rsm->nonterminal_count; ++i)
    {
        GrB_Vector finals = q->rsm->final_states[i];
        // SuiteSparse vectors can serve as single-column matrices.
        TRY_INNER (GrB_mxm (q->returns, NULL, NULL, GrB_LOR_LAND_SEMIRING_BOOL, (GrB_Matrix)finals, q->frontier,
                        GrB_DESC_T0));
        GrB_Index count;
        TRY_INNER (GrB_Matrix_nvals (&count, q->returns));
        if (count == 0)
            continue;
        TRY_INNER (GxB_Matrix_reshape (q->returns, false, q->V, q->V, NULL));
        TRY_INNER (resume_callers(q, &q->boxes[i], msg));
        TRY_INNER (GxB_Matrix_reshape (q->returns, false, 1, q->V * q->V, NULL));
    }
    return GrB_SUCCESS;
}

static int advance_frontier(Query *q, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    // New frontier = (accumulated moves union calls) minus previously seen
    // triples. reshapeDup deep-copies acc.entries into a fresh frontier (the
    // "Dup"), so the clear below resets the accumulator for the next sweep
    // without touching the new frontier.
    TRY_INNER (GrB_free (&q->frontier));
    TRY_INNER (GxB_Matrix_reshapeDup (&q->frontier, q->acc.entries, false, q->rsm->state_count,
                                  q->V * q->V, NULL));
    TRY_INNER (GrB_Matrix_clear (q->acc.entries));
    q->acc.empty = true;
    TRY_INNER (GrB_eWiseAdd (q->frontier, q->seen, NULL, GrB_LOR, q->frontier, q->calls, GrB_DESC_RSC));
    TRY_INNER (GrB_eWiseAdd (q->seen, NULL, NULL, GrB_LOR, q->seen, q->frontier, NULL));
    return GrB_SUCCESS;
}

// Main worklist loop: repeatedly sweeps terminals, calls, and returns until the
// frontier is empty, then extracts the reachable vertices from the start
// nonterminal's box summary.
static GrB_Info run_query(Query *q, GrB_Vector *reachable, char *msg)
{
    #undef FREE_INNER
    #define FREE_INNER()
    for (;;)
    {
        GrB_Index count;
        TRY_INNER (GrB_Matrix_nvals (&count, q->frontier));
        if (count == 0)
            break;
        TRY_INNER (follow_terminals(q, msg));
        TRY_INNER (follow_calls(q, msg));
        TRY_INNER (follow_returns(q, msg));
        TRY_INNER (advance_frontier(q, msg));
    }

    Box *start = &q->boxes[q->rsm->start_nonterminal];
    TRY_INNER (cfl_rsm_finalize_result(reachable, start->summary, q->sources, q->num_sources, msg));
    return GrB_SUCCESS;
}
#endif

// See the documentation in LAGraphX.h for details.
GrB_Info LAGraph_CFL_reachability_RSM(GrB_Vector *reachable, const GrB_Matrix *adj_matrices, const RSM *rsm,
                          const GrB_Index *sources, GrB_Index num_sources,
                          bool batch_terminal_transitions, char *msg)
{
#if LAGRAPH_SUITESPARSE
    LG_CLEAR_MSG;
    // Declared before the first check so LG_FREE_ALL can sweep them; both are
    // null-safe, so the sweep is a no-op for anything not yet allocated.
    Query q = {0};
    GrB_Vector reachable_local = NULL;
    LG_ASSERT (reachable != NULL, GrB_NULL_POINTER);
    *reachable = NULL;
    GrB_Index V;
    LG_TRY (cfl_rsm_check_inputs(rsm, adj_matrices, sources, num_sources, &V, msg));
    q.rsm = rsm;
    q.V = V;
    LG_TRY (init_query(&q, adj_matrices, sources, num_sources, batch_terminal_transitions, msg));
    LG_TRY (run_query(&q, &reachable_local, msg));
    *reachable = reachable_local;
    reachable_local = NULL;
    LG_FREE_ALL;
    return GrB_SUCCESS;
#else
    return (GrB_NOT_IMPLEMENTED);
#endif
}
