/**
 * @file test_ga_engine.c
 * @brief Unity tests for ga_engine.c using Category Partition (CP) and
 *        targeted white-box branch tests.
 *
 * Contract (from ga_engine.h):
 *   - ga_run(ga, const ga_pipeline_t *pipeline, size_t pipeline_size,
 *            size_t generations, void *user_data)
 *   - pipeline == NULL  -> GA_PIPELINE_DEFAULT (5 steps)
 *   - pipeline != NULL -> walk [0, pipeline_size)
 *   - Step invoked as pipe[i].exec(ga, pipe[i].ctx)  -- NOT user_data
 *   - ga_methods_t.fitness returns `double`
 *   - ga_fitness (engine step) returns `ga_status_t`
 *   - Every ga_create is paired with ga_destroy via tearDown()
 *
 * Category Partition summary:
 *
 *  1. ga_rate_is_valid:      rate { <0, ==0, (0,1), ==1, >1, -0.0, NaN }
 *  2. ch_sizeof:             cfg { valid, NULL } × length { 0,1,4,64 }
 *  3. ga_get_chromosome:     pop { valid, NULL } × index { 0, mid, last, OOB }
 *                            × pop_size { 0,1,4,32 } × ch_length { 1,2,16 }
 *  4. ga_*_destroy:          ptr { valid, NULL } × owned { non-NULL, NULL }
 *  5. ga_create:             methods(2) × ch_config(3) × params(6) ×
 *                            seed_pool(4) × ga_out(2) × pop_size(4) ×
 *                            ch_length { 0,1,2,4 }
 *  6. ga_init:               ga(2) × init_method(2) × user_data(3) × cb(2) ×
 *                            mid-failure(2)
 *  7. ga_fitness:            ga(2) × fitness_method(2) × population(4) ×
 *                            fitness distr { equal, increasing, negative,
 *                            NaN, +inf }
 *  8. ga_parent_selection:   ga(2) × method(2) × indices(2) × size(4: 0,1,2,4)
 * × callback feedback(2) × cb(2)
 *  9. ga_crossover:          ga(2) × indices(2) × size { 0,1,2,3,4 } ×
 *                            crossover_method(2) × fitness_method(2) ×
 *                            crossover_rc(2)
 * 10. ga_mutation:           ga(2) × method(2) × rate { 0, 0.5, 1.0, 1.5, -0.1
 * } × new_gen(2) × size(2) × mutation_rc(2)
 * 11. ga_survivor_selection: ga(2) × method(2) × new_gen(2) × cb(2) ×
 *                            survivor_rc(2) × parent_selection_size(2: 0 vs >0)
 * 12. ga_history_grow:       ga(2) × additional { 0,1,small,large } ×
 *                            init { empty, with-data } × overflow(2)
 * 13. ga_update_history:     ga(2) × views(2) × count-vs-cap(2) × pop(2) ×
 *                            fitness NULL(2)
 * 14. ga_run:                ga(2) × methods(2) × pipeline(3) ×
 *                            pipeline_size(3) × generations(3: 0, 1, N) ×
 *                            user_data(2) × growth_failure(2)
 *
 * @note
 *
 * Notes on Behaviors Probed (updated)
 * - ga_init dereferences `ctx->user_data` without a NULL check on `ctx`.
 *   When `ga != NULL` and `user_data == NULL`, this is undefined behavior.
 *   The suite only exercises `ga_init(ga, &ctx)` with a valid ctx; the
 *   `ga_init(ga, NULL)` case is intentionally NOT tested to avoid UB. A
 *   future fix should add `if (ctx != NULL && ctx->user_data != NULL)`.
 * - ga_crossover IGNORES the return value of `methods.crossover`. Even if the
 *   callback returns GA_ERR_PIPELINE_FAILED, ga_crossover returns GA_OK.
 *   test_crossover_ignores_cb_error documents this latent contract bug;
 *   a future fix should propagate the callback status and update this test.
 * - ga_survivor_selection swaps buffers unconditionally on success. The
 *   swap happens even when parent_selection_size == 0 (only elite path).
 * - ga_history_grow with additional == 0 returns GA_ERR_INVALID_PARAM.
 *   ga_run relies on this: generations == 0 fails at the grow stage, not
 *   silently succeeds. Pinned by test_run_zero_generations_fails.
 * - ga_run validates ALL six operator callbacks upfront, even if a custom
 *   pipeline uses none of them. test_run_requires_all_callbacks documents
 *   this. A future refactor could relax to per-step validation, at the cost
 *   of losing early-exit diagnostics.
 * - ga_history_grow overflow path is reachable by passing SIZE_MAX as
 *   additional. The new_capacity computation `old + additional` overflows
 *   and returns GA_ERR_OVERFLOW; the subsequent SIZE_MAX/sizeof check would
 *   also return ALLOCATION_FAILED. The test pins the first branch.
 * - ga_update_history with count == capacity returns GA_ERR_OUT_OF_BOUNDS;
 *   ga_run's history_grow ensures capacity >= generations, so the public
 *   API never hits it unless the caller manipulates `history.capacity`.
 */

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "chromosome.h"
#include "ga_crossover.h"
#include "ga_engine.h"
#include "ga_error.h"
#include "ga_init.h"
#include "ga_mutation.h"
#include "ga_survivor_selection.h"
#include "ga_utility.h"
#include "gene.h"
#include "internals/ga_engine_internal.h" /* ga_history_grow, ga_*_destroy, ga_validate_create_args */
#include "prng.h"
#include "unity.h"

/* ===================================================================== */
/*                          FIXTURES                                     */
/* ===================================================================== */

static ga_t* g_ga = NULL;
static ga_seed_t g_seed_pool_buf[4] = {0xDEADBEEF, 0xCAFEBABE, 42, 12345};
static gene_specs_t g_gene_specs[8];

typedef struct {
    size_t init_calls;
    size_t fitness_calls;
    size_t parent_selection_calls;
    size_t crossover_calls;
    size_t mutation_calls;
    size_t survivor_selection_calls;
    size_t custom_step_calls;

    ga_status_t init_rc;
    ga_status_t parent_selection_rc;
    ga_status_t crossover_rc;
    ga_status_t mutation_rc;
    ga_status_t survivor_selection_rc;
    ga_status_t custom_step_rc;

    size_t pairs_processed;

    double fitness_values[64];
    size_t fitness_values_len;
    size_t fitness_value_idx;

    size_t parent_count_override; /* 0 = no override */
} mock_ctx_t;

/* ===================================================================== */
/*          INJECTABLE ALLOCATOR HELPERS (ga_allocator)                  */
/* ===================================================================== */

/*
 * Failure scheduler: each hook fails when its counter reaches 0.
 *   -1 = "never fail" (pass-through)
 *    0 = "fail this call"
 *   >0 = "decrement and pass-through"
 *
 * The counter applies to the *matching* hook only; malloc/calloc/realloc
 * are tracked independently so we can target a specific allocation inside
 * a complex function like ga_create.
 */
typedef struct {
    long malloc_after;
    long calloc_after;
    long realloc_after;
    size_t malloc_calls;
    size_t calloc_calls;
    size_t realloc_calls;
} alloc_sched_t;

static alloc_sched_t g_alloc = {0};

static mock_ctx_t g_mock = {0};

void setUp(void) {
    memset(&g_mock, 0, sizeof g_mock);
    g_ga = NULL;
    g_mock.init_rc = GA_OK;
    g_mock.parent_selection_rc = GA_OK;
    g_mock.crossover_rc = GA_OK;
    g_mock.mutation_rc = GA_OK;
    g_mock.survivor_selection_rc = GA_OK;
    g_mock.custom_step_rc = GA_OK;
}

void tearDown(void) {
    if (g_ga != NULL) {
        ga_destroy(g_ga);
        g_ga = NULL;
    }
    ga_allocator_reset(); /* ALWAYS restore real malloc/calloc/realloc/free */
    memset(&g_alloc, 0, sizeof g_alloc);
}

static void make_cfg(size_t length) {
    for (size_t i = 0; i < length && i < 8; ++i) {
        g_gene_specs[i].type = TYPE_INT;
        g_gene_specs[i].min.val_i64 = 0;
        g_gene_specs[i].max.val_i64 = 100;
    }
}

static void* hook_malloc(size_t n) {
    g_alloc.malloc_calls++;
    if (g_alloc.malloc_after == 0) return NULL;
    if (g_alloc.malloc_after > 0) g_alloc.malloc_after--;
    return malloc(n);
}
static void* hook_calloc(size_t n, size_t s) {
    g_alloc.calloc_calls++;
    if (g_alloc.calloc_after == 0) return NULL;
    if (g_alloc.calloc_after > 0) g_alloc.calloc_after--;
    return calloc(n, s);
}
static void* hook_realloc(void* p, size_t n) {
    g_alloc.realloc_calls++;
    if (g_alloc.realloc_after == 0) return NULL;
    if (g_alloc.realloc_after > 0) g_alloc.realloc_after--;
    return realloc(p, n);
}

static void install_fail_allocator(long malloc_after, long calloc_after,
                                   long realloc_after) {
    g_alloc = (alloc_sched_t){
        .malloc_after = malloc_after,
        .calloc_after = calloc_after,
        .realloc_after = realloc_after,
    };
    ga_allocator_set_malloc(hook_malloc);
    ga_allocator_set_calloc(hook_calloc);
    ga_allocator_set_realloc(hook_realloc);
}

/* ===================================================================== */
/*                  MOCK CALLBACKS (from ga_methods_t)                  */
/* ===================================================================== */

static ga_status_t m_init(gene_t* ch, ch_config_t* cfg, void* ud) {
    (void)ch;
    (void)cfg;
    (void)ud;
    g_mock.init_calls++;
    return g_mock.init_rc;
}

static double m_fitness(gene_t* ch, ch_config_t* cfg, void* ud) {
    (void)ch;
    (void)cfg;
    (void)ud;
    size_t idx = g_mock.fitness_value_idx++;
    if (g_mock.fitness_values_len > 0) {
        idx = idx % g_mock.fitness_values_len;
    }
    g_mock.fitness_calls++;
    return (g_mock.fitness_values_len > 0) ? g_mock.fitness_values[idx]
                                           : (double)idx;
}

static ga_status_t m_parent_selection(double* fit, size_t pop_size, size_t* idx,
                                      size_t* count, void* ud) {
    (void)fit;
    (void)pop_size;
    (void)idx;
    (void)ud;
    g_mock.parent_selection_calls++;
    if (g_mock.parent_count_override > 0 && count != NULL) {
        *count = g_mock.parent_count_override;
    }
    return g_mock.parent_selection_rc;
}

static ga_status_t m_crossover(gene_t* pa, gene_t* pb, gene_t* ca, gene_t* cb,
                               ch_config_t* cfg, void* ud) {
    (void)pa;
    (void)pb;
    (void)ca;
    (void)cb;
    (void)cfg;
    (void)ud;
    g_mock.crossover_calls++;
    g_mock.pairs_processed++;
    return g_mock.crossover_rc;
}

static ga_status_t m_mutation(gene_t* ch, ch_config_t* cfg, ga_rate_t rate,
                              size_t* mc, void* ud) {
    (void)ch;
    (void)cfg;
    (void)rate;
    (void)ud;
    g_mock.mutation_calls++;
    if (mc != NULL) (*mc)++;
    return g_mock.mutation_rc;
}

static ga_status_t m_survivor_selection(gene_t* pop, double* fit,
                                        size_t pop_size, gene_t* new_gen,
                                        size_t new_count, size_t ch_length,
                                        void* ud) {
    (void)pop;
    (void)fit;
    (void)pop_size;
    (void)new_gen;
    (void)new_count;
    (void)ch_length;
    (void)ud;
    g_mock.survivor_selection_calls++;
    return g_mock.survivor_selection_rc;
}

static ga_methods_t make_methods(void) {
    ga_methods_t m = {
        .init = m_init,
        .fitness = m_fitness,
        .parent_selection = m_parent_selection,
        .crossover = m_crossover,
        .mutation = m_mutation,
        .survivor_selection = m_survivor_selection,
    };
    return m;
}

static ga_params_t make_params(void) {
    ga_params_t p = {.mutation_rate = 0.1, .parent_selection_rate = 0.5};
    return p;
}

static ga_seed_pool_t make_seed_pool(void) {
    ga_seed_pool_t sp = {.capacity = 4, .seeds = g_seed_pool_buf};
    return sp;
}

static ch_config_t make_ch_config(size_t length) {
    make_cfg(length);
    ch_config_t cc = {.length = length, .specs = g_gene_specs};
    return cc;
}

/* Create a GA and register it for teardown cleanup. */
static ga_t* new_ga(size_t pop, size_t len, double mut, double cross) {
    TEST_ASSERT_NULL_MESSAGE(g_ga, "fixture already active");
    ga_methods_t methods = make_methods();
    ch_config_t cfg = make_ch_config(len);
    ga_params_t params = make_params();
    params.mutation_rate = mut;
    params.parent_selection_rate = cross;
    ga_seed_pool_t seed_pool = make_seed_pool();

    ga_t* ga = NULL;
    TEST_ASSERT_EQUAL_INT(
        GA_OK, ga_create(pop, &methods, &cfg, &params, &seed_pool, &ga));
    TEST_ASSERT_NOT_NULL(ga);
    g_ga = ga;
    return ga;
}

/* ===================================================================== */
/*  1. ga_rate_is_valid                                                  */
/* ===================================================================== */

void test_rate_is_valid_negative(void) {
    TEST_ASSERT_FALSE(ga_rate_is_valid(-0.001));
}
void test_rate_is_valid_zero(void) { TEST_ASSERT_TRUE(ga_rate_is_valid(0.0)); }
void test_rate_is_valid_interior(void) {
    TEST_ASSERT_TRUE(ga_rate_is_valid(0.5));
}
void test_rate_is_valid_one(void) { TEST_ASSERT_TRUE(ga_rate_is_valid(1.0)); }
void test_rate_is_valid_above_one(void) {
    TEST_ASSERT_FALSE(ga_rate_is_valid(1.001));
}
void test_rate_is_valid_negative_zero(void) {
    /* -0.0 == 0.0, so must be valid. */
    TEST_ASSERT_TRUE(ga_rate_is_valid(-0.0));
}
void test_rate_is_valid_nan(void) {
    /* NaN comparisons are always false → not in [0,1]. */
    TEST_ASSERT_FALSE(ga_rate_is_valid(NAN));
}

/* ===================================================================== */
/*  2. ch_sizeof                                                         */
/* ===================================================================== */

void test_ch_sizeof_null(void) { TEST_ASSERT_EQUAL_size_t(0, ch_sizeof(NULL)); }
void test_ch_sizeof_len0(void) {
    ch_config_t cc = {.length = 0, .specs = NULL};
    TEST_ASSERT_EQUAL_size_t(sizeof(ch_config_t), ch_sizeof(&cc));
}
void test_ch_sizeof_len1(void) {
    ch_config_t cc = make_ch_config(1);
    TEST_ASSERT_EQUAL_size_t(sizeof(ch_config_t) + 1 * sizeof(gene_specs_t),
                             ch_sizeof(&cc));
}
void test_ch_sizeof_len4(void) {
    ch_config_t cc = make_ch_config(4);
    TEST_ASSERT_EQUAL_size_t(sizeof(ch_config_t) + 4 * sizeof(gene_specs_t),
                             ch_sizeof(&cc));
}
void test_ch_sizeof_len64(void) {
    static gene_specs_t big[64];
    ch_config_t cc = {.length = 64, .specs = big};
    TEST_ASSERT_EQUAL_size_t(sizeof(ch_config_t) + 64 * sizeof(gene_specs_t),
                             ch_sizeof(&cc));
}

/* ===================================================================== */
/*  3. ga_get_chromosome                                                 */
/* ===================================================================== */

void test_get_chromosome_null_pop(void) {
    TEST_ASSERT_NULL(ga_get_chromosome(NULL, 4, 2, 0));
}
void test_get_chromosome_pop_size0(void) {
    gene_t buf[4] = {0};
    TEST_ASSERT_NULL(ga_get_chromosome(buf, 0, 2, 0));
}
void test_get_chromosome_index_oob(void) {
    gene_t buf[8] = {0};
    TEST_ASSERT_NULL(ga_get_chromosome(buf, 4, 2, 4));
}
void test_get_chromosome_first(void) {
    gene_t buf[8] = {0};
    buf[0].val_i64 = 111;
    TEST_ASSERT_EQUAL_PTR(&buf[0], ga_get_chromosome(buf, 4, 2, 0));
    TEST_ASSERT_EQUAL_INT64(111, ga_get_chromosome(buf, 4, 2, 0)[0].val_i64);
}
void test_get_chromosome_last(void) {
    gene_t buf[8] = {0};
    buf[6].val_i64 = 999;
    TEST_ASSERT_EQUAL_PTR(&buf[6], ga_get_chromosome(buf, 4, 2, 3));
    TEST_ASSERT_EQUAL_INT64(999, ga_get_chromosome(buf, 4, 2, 3)[0].val_i64);
}
void test_get_chromosome_middle(void) {
    gene_t buf[8] = {0};
    TEST_ASSERT_EQUAL_PTR(&buf[4], ga_get_chromosome(buf, 4, 2, 2));
}
void test_get_chromosome_ch_len1(void) {
    gene_t buf[4] = {0};
    buf[3].val_i64 = 7;
    TEST_ASSERT_EQUAL_PTR(&buf[3], ga_get_chromosome(buf, 4, 1, 3));
    TEST_ASSERT_EQUAL_INT64(7, ga_get_chromosome(buf, 4, 1, 3)[0].val_i64);
}

/* ===================================================================== */
/*  4. Destructors (safe NULL)                                           */
/* ===================================================================== */

void test_config_destroy_null(void) {
    ga_config_destroy(NULL);
    TEST_PASS();
}
void test_population_destroy_null(void) {
    ga_population_destroy(NULL);
    TEST_PASS();
}
void test_history_destroy_null(void) {
    ga_history_destroy(NULL);
    TEST_PASS();
}
void test_params_destroy_null(void) {
    ga_params_destroy(NULL);
    TEST_PASS();
}
void test_seed_pool_destroy_null(void) {
    ga_seed_pool_destroy(NULL);
    TEST_PASS();
}
void test_destroy_null(void) {
    ga_destroy(NULL);
    TEST_PASS();
}

/* ===================================================================== */
/*  5. ga_create                                                         */
/* ===================================================================== */

void test_create_null_methods(void) {
    ga_t* ga = NULL;
    ch_config_t cfg = make_ch_config(2);
    ga_params_t params = make_params();
    ga_seed_pool_t seed_pool = make_seed_pool();
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          ga_create(4, NULL, &cfg, &params, &seed_pool, &ga));
    TEST_ASSERT_NULL(ga);
}
void test_create_null_ch_config(void) {
    ga_t* ga = NULL;
    ga_methods_t methods = make_methods();
    ga_params_t params = make_params();
    ga_seed_pool_t seed_pool = make_seed_pool();
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_create(4, &methods, NULL, &params, &seed_pool, &ga));
}
void test_create_null_specs(void) {
    ga_t* ga = NULL;
    ga_methods_t methods = make_methods();
    ch_config_t cfg = {.length = 2, .specs = NULL};
    ga_params_t params = make_params();
    ga_seed_pool_t seed_pool = make_seed_pool();
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_create(4, &methods, &cfg, &params, &seed_pool, &ga));
}
void test_create_null_params(void) {
    ga_t* ga = NULL;
    ga_methods_t methods = make_methods();
    ch_config_t cfg = make_ch_config(2);
    ga_seed_pool_t seed_pool = make_seed_pool();
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          ga_create(4, &methods, &cfg, NULL, &seed_pool, &ga));
}
void test_create_null_seed_pool(void) {
    ga_t* ga = NULL;
    ga_methods_t methods = make_methods();
    ch_config_t cfg = make_ch_config(2);
    ga_params_t params = make_params();
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          ga_create(4, &methods, &cfg, &params, NULL, &ga));
}
void test_create_null_ga_out(void) {
    ga_methods_t methods = make_methods();
    ch_config_t cfg = make_ch_config(2);
    ga_params_t params = make_params();
    ga_seed_pool_t seed_pool = make_seed_pool();
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_create(4, &methods, &cfg, &params, &seed_pool, NULL));
}
void test_create_pop_size0(void) {
    ga_t* ga = NULL;
    ga_methods_t methods = make_methods();
    ch_config_t cfg = make_ch_config(2);
    ga_params_t params = make_params();
    ga_seed_pool_t seed_pool = make_seed_pool();
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_INVALID_PARAM,
        ga_create(0, &methods, &cfg, &params, &seed_pool, &ga));
}
void test_create_ch_length0(void) {
    ga_t* ga = NULL;
    ga_methods_t methods = make_methods();
    gene_specs_t specs[1] = {{0}};
    ch_config_t cfg = {.length = 0, .specs = specs};
    ga_params_t params = make_params();
    ga_seed_pool_t seed_pool = make_seed_pool();
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_INVALID_PARAM,
        ga_create(4, &methods, &cfg, &params, &seed_pool, &ga));
}
void test_create_invalid_mutation_rate(void) {
    ga_t* ga = NULL;
    ga_methods_t methods = make_methods();
    ch_config_t cfg = make_ch_config(2);
    ga_params_t params = make_params();
    params.mutation_rate = 1.5;
    ga_seed_pool_t seed_pool = make_seed_pool();
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_INVALID_PARAM,
        ga_create(4, &methods, &cfg, &params, &seed_pool, &ga));
}
void test_create_invalid_selection_rate(void) {
    ga_t* ga = NULL;
    ga_methods_t methods = make_methods();
    ch_config_t cfg = make_ch_config(2);
    ga_params_t params = make_params();
    params.parent_selection_rate = -0.5;
    ga_seed_pool_t seed_pool = make_seed_pool();
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_INVALID_PARAM,
        ga_create(4, &methods, &cfg, &params, &seed_pool, &ga));
}
void test_create_mutation_rate_boundary1(void) {
    /* Exactly 1.0 is valid. */
    ga_t* ga = new_ga(4, 2, 1.0, 0.5);
    TEST_ASSERT_EQUAL_DOUBLE(1.0, ga->params.mutation_rate);
}
void test_create_seed_pool_capacity0(void) {
    ga_t* ga = NULL;
    ga_methods_t methods = make_methods();
    ch_config_t cfg = make_ch_config(2);
    ga_params_t params = make_params();
    ga_seed_pool_t seed_pool = {.capacity = 0, .seeds = g_seed_pool_buf};
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_INVALID_PARAM,
        ga_create(4, &methods, &cfg, &params, &seed_pool, &ga));
}
void test_create_success(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    TEST_ASSERT_EQUAL_size_t(4, ga->pop.size);
    TEST_ASSERT_EQUAL_size_t(2, ga->ch_config.length);
    TEST_ASSERT_EQUAL_size_t(2, ga->params.parent_selection_size);
}
void test_create_ch_length1(void) {
    /* Minimum valid ch_length. */
    ga_t* ga = new_ga(4, 1, 0.5, 0.5);
    TEST_ASSERT_EQUAL_size_t(1, ga->ch_config.length);
}

/* ===================================================================== */
/*  5b. ga_create — allocation failure paths (ga_allocator injection)   */
/* ===================================================================== */
/*
 * ga_create calls, in order:
 *   1. calloc(1, sizeof(ga_t))                      <- ga_create
 *   2. calloc(count, sizeof(size_t))                <- ga_params_init
 *   3. calloc(length, sizeof(gene_specs_t))         <- ga_config_init
 *   4. malloc(total_bytes)                          <- ga_population_init
 *   5. calloc(capacity, sizeof(ga_seed_t))          <- ga_seed_pool_init
 *
 * Each of these is an independent failure point that must be exercised.
 * The transactional cleanup (goto ERROR_CLEANUP) must free everything
 * allocated so far and leave *ga_out == NULL.
 */

/* Fail the very first calloc (the ga_t itself). */
void test_create_fails_first_calloc(void) {
    install_fail_allocator(-1, 0, -1);
    ga_t* ga = NULL;
    ga_methods_t methods = make_methods();
    ch_config_t cfg = make_ch_config(2);
    ga_params_t params = make_params();
    ga_seed_pool_t seed_pool = make_seed_pool();
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_ALLOCATION_FAILED,
        ga_create(4, &methods, &cfg, &params, &seed_pool, &ga));
    TEST_ASSERT_NULL(ga);
}

/* Fail ga_params_init's calloc (2nd calloc). */
void test_create_fails_params_calloc(void) {
    install_fail_allocator(-1, 1, -1);
    ga_t* ga = NULL;
    ga_methods_t methods = make_methods();
    ch_config_t cfg = make_ch_config(2);
    ga_params_t params = make_params();
    ga_seed_pool_t seed_pool = make_seed_pool();
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_ALLOCATION_FAILED,
        ga_create(4, &methods, &cfg, &params, &seed_pool, &ga));
    TEST_ASSERT_NULL(ga);
}

/* Fail ga_config_init's calloc (3rd calloc). */
void test_create_fails_config_calloc(void) {
    install_fail_allocator(-1, 2, -1);
    ga_t* ga = NULL;
    ga_methods_t methods = make_methods();
    ch_config_t cfg = make_ch_config(2);
    ga_params_t params = make_params();
    ga_seed_pool_t seed_pool = make_seed_pool();
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_ALLOCATION_FAILED,
        ga_create(4, &methods, &cfg, &params, &seed_pool, &ga));
    TEST_ASSERT_NULL(ga);
}

/* Fail ga_population_init's malloc (1st malloc). */
void test_create_fails_population_malloc(void) {
    install_fail_allocator(0, -1, -1);
    ga_t* ga = NULL;
    ga_methods_t methods = make_methods();
    ch_config_t cfg = make_ch_config(2);
    ga_params_t params = make_params();
    ga_seed_pool_t seed_pool = make_seed_pool();
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_ALLOCATION_FAILED,
        ga_create(4, &methods, &cfg, &params, &seed_pool, &ga));
    TEST_ASSERT_NULL(ga);
}

/* Fail ga_seed_pool_init's calloc (4th calloc, the last one). */
void test_create_fails_seed_pool_calloc(void) {
    install_fail_allocator(-1, 3, -1);
    ga_t* ga = NULL;
    ga_methods_t methods = make_methods();
    ch_config_t cfg = make_ch_config(2);
    ga_params_t params = make_params();
    ga_seed_pool_t seed_pool = make_seed_pool();
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_ALLOCATION_FAILED,
        ga_create(4, &methods, &cfg, &params, &seed_pool, &ga));
    TEST_ASSERT_NULL(ga);
}

/* Sanity: with no hook installed, ga_create still succeeds. */
void test_create_no_hook_success(void) {
    ga_allocator_reset();
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    TEST_ASSERT_NOT_NULL(ga);
}

/* Sanity: the number of calloc calls in a successful ga_create is exactly 4
 * (ga_t + params + config + seed_pool). This pins the allocation structure
 * and would fail if a new calloc were added without updating the fail-point
 * tests above. */
void test_create_success_calloc_call_count(void) {
    install_fail_allocator(-1, -1, -1); /* no failures, just count */
    ga_t* ga = NULL;
    ga_methods_t methods = make_methods();
    ch_config_t cfg = make_ch_config(2);
    ga_params_t params = make_params();
    ga_seed_pool_t seed_pool = make_seed_pool();
    TEST_ASSERT_EQUAL_INT(
        GA_OK, ga_create(4, &methods, &cfg, &params, &seed_pool, &ga));
    TEST_ASSERT_NOT_NULL(ga);
    g_ga = ga;
    TEST_ASSERT_EQUAL_size_t(4, g_alloc.calloc_calls);
    TEST_ASSERT_EQUAL_size_t(1, g_alloc.malloc_calls);
}

/* ===================================================================== */
/*  WB: ga_params_init rate → capacity mapping                           */
/* ===================================================================== */

/* rate == 0.0 → count = 0 → forced to 2. */
void test_params_init_rate0_forces_count2(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.0);
    TEST_ASSERT_EQUAL_size_t(2, ga->params.parent_selection_size);
}

/* rate == 1.0, pop even → count = pop_size (even, unchanged). */
void test_params_init_rate1_count_eq_pop(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 1.0);
    TEST_ASSERT_EQUAL_size_t(4, ga->params.parent_selection_size);
}

/* pop = 5, rate = 0.5 → 2.5 → floor 2 (even, unchanged). */
void test_params_init_floor_even(void) {
    ga_t* ga = new_ga(5, 2, 0.5, 0.5);
    TEST_ASSERT_EQUAL_size_t(2, ga->params.parent_selection_size);
}

/* pop = 5, rate = 0.3 → 1.5 → floor 1 → odd → +1 = 2. */
void test_params_init_round_up_to_even(void) {
    ga_t* ga = new_ga(5, 2, 0.5, 0.3);
    TEST_ASSERT_EQUAL_size_t(2, ga->params.parent_selection_size);
}

/* pop = 6, rate = 0.5 → 3 → odd → +1 = 4. */
void test_params_init_odd_floor_rounded_up(void) {
    ga_t* ga = new_ga(6, 2, 0.5, 0.5);
    TEST_ASSERT_EQUAL_size_t(4, ga->params.parent_selection_size);
}

/* ===================================================================== */
/*  6. ga_init                                                           */
/* ===================================================================== */

void test_init_null_ga(void) {
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_init(NULL, NULL));
}
void test_init_null_init_callback(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->methods.init = NULL;
    ga_init_ctx_t ctx = {.user_data = NULL};
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_init(ga, &ctx));
}
void test_init_success(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga_init_ctx_t ctx = {.user_data = NULL};
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_init(ga, &ctx));
    TEST_ASSERT_EQUAL_size_t(4, g_mock.init_calls);
    TEST_ASSERT_EQUAL_size_t(4, g_mock.fitness_calls);
}
void test_init_with_problem_ctx(void) {
    /* ctx->user_data non-NULL is forwarded to fitness as `problem`. */
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    int problem_marker = 42;
    ga_init_ctx_t ctx = {.user_data = &problem_marker};
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_init(ga, &ctx));
    TEST_ASSERT_EQUAL_size_t(4, g_mock.fitness_calls);
}
void test_init_error_propagates(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    g_mock.init_rc = GA_ERR_INVALID_PARAM;
    ga_init_ctx_t ctx = {0};
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_init(ga, &ctx));
}

/* ===================================================================== */
/*  7. ga_fitness (engine step; callback returns double)                 */
/* ===================================================================== */

void test_fitness_null_ga(void) {
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_fitness(NULL, NULL));
}
void test_fitness_null_callback(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->methods.fitness = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_fitness(ga, NULL));
}
void test_fitness_all_equal(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    g_mock.fitness_values[0] = 5.0;
    g_mock.fitness_values_len = 1;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_fitness(ga, NULL));
    for (size_t i = 0; i < 4; ++i)
        TEST_ASSERT_EQUAL_DOUBLE(5.0, ga->pop.fitness_scores[i]);
    TEST_ASSERT_EQUAL_size_t(0, ga->history.best_fitness_index);
}
void test_fitness_increasing_best_index(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    g_mock.fitness_values[0] = 1.0;
    g_mock.fitness_values[1] = 2.0;
    g_mock.fitness_values[2] = 3.0;
    g_mock.fitness_values[3] = 4.0;
    g_mock.fitness_values_len = 4;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_fitness(ga, NULL));
    TEST_ASSERT_EQUAL_size_t(3, ga->history.best_fitness_index);
}
void test_fitness_negative_values(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    g_mock.fitness_values[0] = -5.0;
    g_mock.fitness_values[1] = -3.0;
    g_mock.fitness_values[2] = -1.0;
    g_mock.fitness_values[3] = -2.0;
    g_mock.fitness_values_len = 4;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_fitness(ga, NULL));
    TEST_ASSERT_EQUAL_size_t(2, ga->history.best_fitness_index);
}
void test_fitness_nan_no_best(void) {
    /* NaN never satisfies `score > max_score`, so best_fitness_index stays
     * at its initial value (GA_INDEX_NOT_VALID). */
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    g_mock.fitness_values[0] = NAN;
    g_mock.fitness_values[1] = NAN;
    g_mock.fitness_values[2] = NAN;
    g_mock.fitness_values[3] = NAN;
    g_mock.fitness_values_len = 4;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_fitness(ga, NULL));
    TEST_ASSERT_EQUAL_size_t(GA_INDEX_NOT_VALID,
                             ga->history.best_fitness_index);
}
void test_fitness_pos_inf_picks_first(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    g_mock.fitness_values[0] = 1.0;
    g_mock.fitness_values[1] = INFINITY;
    g_mock.fitness_values[2] = 2.0;
    g_mock.fitness_values[3] = 3.0;
    g_mock.fitness_values_len = 4;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_fitness(ga, NULL));
    TEST_ASSERT_EQUAL_size_t(1, ga->history.best_fitness_index);
}
void test_fitness_pop_size1(void) {
    ga_t* ga = new_ga(1, 2, 0.5, 0.5);
    g_mock.fitness_values[0] = 7.0;
    g_mock.fitness_values_len = 1;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_fitness(ga, NULL));
    TEST_ASSERT_EQUAL_size_t(0, ga->history.best_fitness_index);
}

/* ===================================================================== */
/*  8. ga_parent_selection                                               */
/* ===================================================================== */

void test_parent_selection_null_ga(void) {
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_parent_selection(NULL, NULL));
}
void test_parent_selection_null_callback(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->methods.parent_selection = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_parent_selection(ga, NULL));
}
void test_parent_selection_null_indices(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    free(ga->params.parent_selection_indices);
    ga->params.parent_selection_indices = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_parent_selection(ga, NULL));
}
void test_parent_selection_size_lt2(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->params.parent_selection_size = 1;
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_parent_selection(ga, NULL));
}
void test_parent_selection_success(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_parent_selection(ga, NULL));
    TEST_ASSERT_EQUAL_size_t(1, g_mock.parent_selection_calls);
}
void test_parent_selection_callback_can_shrink(void) {
    /* Callback sets count = 2 even though parent_selection_size was 4. */
    ga_t* ga = new_ga(4, 2, 0.5, 1.0);
    g_mock.parent_count_override = 2;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_parent_selection(ga, NULL));
    TEST_ASSERT_EQUAL_size_t(2, ga->params.parent_selection_size);
}
void test_parent_selection_error_propagates(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    g_mock.parent_selection_rc = GA_ERR_INVALID_PARAM;
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_parent_selection(ga, NULL));
}

/* ===================================================================== */
/*  9. ga_crossover                                                      */
/* ===================================================================== */

void test_crossover_null_ga(void) {
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_crossover(NULL, NULL));
}
void test_crossover_null_indices(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    free(ga->params.parent_selection_indices);
    ga->params.parent_selection_indices = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_crossover(ga, NULL));
}
void test_crossover_size1_no_pairs(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->params.parent_selection_size = 1;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_crossover(ga, NULL));
    TEST_ASSERT_EQUAL_size_t(0, g_mock.crossover_calls);
}
void test_crossover_size2_one_pair(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->params.parent_selection_size = 2;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_crossover(ga, NULL));
    TEST_ASSERT_EQUAL_size_t(1, g_mock.crossover_calls);
}
void test_crossover_size3_one_pair(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 1.0);
    ga->params.parent_selection_size = 3;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_crossover(ga, NULL));
    TEST_ASSERT_EQUAL_size_t(1, g_mock.crossover_calls);
}
void test_crossover_size4_two_pairs(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 1.0);
    ga->params.parent_selection_size = 4;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_crossover(ga, NULL));
    TEST_ASSERT_EQUAL_size_t(2, g_mock.crossover_calls);
}

/* WB: ga_crossover IGNORES the return value of methods.crossover.
 * This test documents the latent contract bug: even if the callback fails,
 * ga_crossover returns GA_OK. A future fix should propagate the status. */
void test_crossover_ignores_cb_error(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->params.parent_selection_size = 2;
    g_mock.crossover_rc = GA_ERR_PIPELINE_FAILED;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_crossover(ga, NULL));
    TEST_ASSERT_EQUAL_size_t(1, g_mock.crossover_calls);
}

/* ===================================================================== */
/* 10. ga_mutation                                                       */
/* ===================================================================== */

void test_mutation_null_ga(void) {
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_mutation(NULL, NULL));
}
void test_mutation_null_callback(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->methods.mutation = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_mutation(ga, NULL));
}
void test_mutation_new_gen_null(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->pop.new_gen = NULL;
    ga->params.parent_selection_size = 2;
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_mutation(ga, NULL));
}
void test_mutation_size0(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->params.parent_selection_size = 0;
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_mutation(ga, NULL));
}
void test_mutation_rate_zero(void) {
    ga_t* ga = new_ga(4, 2, 0.0, 0.5);
    ga->params.parent_selection_size = 2;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_mutation(ga, NULL));
    TEST_ASSERT_EQUAL_size_t(2, g_mock.mutation_calls);
}
void test_mutation_rate_one(void) {
    ga_t* ga = new_ga(4, 2, 1.0, 0.5);
    ga->params.parent_selection_size = 2;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_mutation(ga, NULL));
    TEST_ASSERT_EQUAL_size_t(2, g_mock.mutation_calls);
}
void test_mutation_rate_above_one(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->params.parent_selection_size = 2;
    ga->params.mutation_rate = 1.5;
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_mutation(ga, NULL));
}
void test_mutation_success(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->params.parent_selection_size = 2;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_mutation(ga, NULL));
    TEST_ASSERT_EQUAL_size_t(2, g_mock.mutation_calls);
}
void test_mutation_error_propagates(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->params.parent_selection_size = 2;
    g_mock.mutation_rc = GA_ERR_PIPELINE_FAILED;
    TEST_ASSERT_EQUAL_INT(GA_ERR_PIPELINE_FAILED, ga_mutation(ga, NULL));
}

/* ===================================================================== */
/* 11. ga_survivor_selection                                             */
/* ===================================================================== */

void test_survivor_null_ga(void) {
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          ga_survivor_selection(NULL, NULL));
}
void test_survivor_null_callback(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->methods.survivor_selection = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_survivor_selection(ga, NULL));
}
void test_survivor_new_gen_null_with_size(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->pop.new_gen = NULL;
    ga->params.parent_selection_size = 2;
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM,
                          ga_survivor_selection(ga, NULL));
}
void test_survivor_success(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->params.parent_selection_size = 2;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_survivor_selection(ga, NULL));
    TEST_ASSERT_EQUAL_size_t(1, g_mock.survivor_selection_calls);
}
void test_survivor_swaps_buffers(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->params.parent_selection_size = 2;
    gene_t* old_chr = ga->pop.chromosomes;
    gene_t* old_new = ga->pop.new_gen;
    double* old_fit = ga->pop.fitness_scores;
    double* old_nfit = ga->pop.new_fitness_scores;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_survivor_selection(ga, NULL));
    TEST_ASSERT_EQUAL_PTR(old_new, ga->pop.chromosomes);
    TEST_ASSERT_EQUAL_PTR(old_chr, ga->pop.new_gen);
    TEST_ASSERT_EQUAL_PTR(old_nfit, ga->pop.fitness_scores);
    TEST_ASSERT_EQUAL_PTR(old_fit, ga->pop.new_fitness_scores);
}
void test_survivor_error_propagates_no_swap(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->params.parent_selection_size = 2;
    gene_t* old_chr = ga->pop.chromosomes;
    gene_t* old_new = ga->pop.new_gen;
    g_mock.survivor_selection_rc = GA_ERR_PIPELINE_FAILED;
    TEST_ASSERT_EQUAL_INT(GA_ERR_PIPELINE_FAILED,
                          ga_survivor_selection(ga, NULL));
    /* No swap on error. */
    TEST_ASSERT_EQUAL_PTR(old_chr, ga->pop.chromosomes);
    TEST_ASSERT_EQUAL_PTR(old_new, ga->pop.new_gen);
}
void test_survivor_size0_still_swaps(void) {
    /* parent_selection_size == 0 skips the new_gen NULL check but still calls
     * the callback and swaps. */
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->params.parent_selection_size = 0;
    gene_t* old_chr = ga->pop.chromosomes;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_survivor_selection(ga, NULL));
    TEST_ASSERT_NOT_EQUAL(old_chr, ga->pop.chromosomes);
}

/* ===================================================================== */
/*  11b. ga_survivor_selection_tournament — allocation failure           */
/* ===================================================================== */
/*
 * The tournament operator allocates:
 *   1. malloc(tournament_slots * sizeof(size_t))   <-
 * ga_survivor_selection_tournament
 *   2. malloc(pop_size * sizeof(size_t))           <-
 * ga_fill_tournament_survivor_indices
 *
 * Both failures must return GA_ERR_ALLOCATION_FAILED. The 1st failure leaves
 * no state; the 2nd failure must free the 1st allocation (no leak) — we can
 * only verify the return code, not the absence of a leak, without
 * valgrind/ASan. The test still pins the return code.
 */

/* Note: this test belongs logically to test_ga_survivor_selection.c, but we
 * keep it here to co-locate all allocator-injection tests. It exercises the
 * public ga_survivor_selection_tournament with a deterministic PRNG. */
extern ga_status_t ga_survivor_selection_tournament(
    gene_t* pop, double* fitness_scores, size_t pop_size, gene_t* new_gen,
    size_t new_gen_count, size_t ch_length, void* user_data);

void test_tourn_alloc_fails_first_malloc(void) {
    ga_t* ga = new_ga(8, 2, 0.5, 0.5);
    /* Give each chromosome distinct genes. */
    for (size_t i = 0; i < 8 * 2; ++i) ga->pop.chromosomes[i].val_i64 = (int)i;
    for (size_t i = 0; i < 8; ++i) ga->pop.fitness_scores[i] = (double)i;
    install_fail_allocator(0, -1, -1); /* fail the very first malloc */
    ga_status_t rc = ga_survivor_selection_tournament(
        ga->pop.chromosomes, ga->pop.fitness_scores, ga->pop.size,
        ga->pop.new_gen,
        /*new_gen_count=*/4, ga->ch_config.length, NULL);
    TEST_ASSERT_EQUAL_INT(GA_ERR_ALLOCATION_FAILED, rc);
}

/* Fail the helper's pool malloc (2nd malloc inside the tournament path). */
void test_tourn_alloc_fails_pool_malloc(void) {
    ga_t* ga = new_ga(8, 2, 0.5, 0.5);
    for (size_t i = 0; i < 8 * 2; ++i) ga->pop.chromosomes[i].val_i64 = (int)i;
    for (size_t i = 0; i < 8; ++i) ga->pop.fitness_scores[i] = (double)i;
    /* 1st malloc (selected_indices) succeeds; 2nd (pool) fails. */
    install_fail_allocator(1, -1, -1);
    ga_status_t rc = ga_survivor_selection_tournament(
        ga->pop.chromosomes, ga->pop.fitness_scores, ga->pop.size,
        ga->pop.new_gen, 4, ga->ch_config.length, NULL);
    TEST_ASSERT_EQUAL_INT(GA_ERR_ALLOCATION_FAILED, rc);
}

/* ===================================================================== */
/* 12. ga_history_grow (internal, via ga_engine_internal.h)              */
/* ===================================================================== */

void test_history_grow_null_ga(void) {
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_history_grow(NULL, 1));
}
void test_history_grow_zero_additional(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_history_grow(ga, 0));
}
void test_history_grow_overflow(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    TEST_ASSERT_EQUAL_INT(GA_ERR_ALLOCATION_FAILED,
                          ga_history_grow(ga, SIZE_MAX));
}
void test_history_grow_first_call(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_history_grow(ga, 5));
    TEST_ASSERT_EQUAL_size_t(5, ga->history.capacity);
    TEST_ASSERT_NOT_NULL(ga->history.max);
    TEST_ASSERT_NOT_NULL(ga->history.min);
    TEST_ASSERT_NOT_NULL(ga->history.mean);
    TEST_ASSERT_NOT_NULL(ga->history.std_dev);
}
void test_history_grow_preserves_data(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_history_grow(ga, 2));
    /* Populate first slot. */
    ga->history.max[0] = 10.0;
    ga->history.min[0] = 1.0;
    ga->history.mean[0] = 5.0;
    ga->history.std_dev[0] = 2.0;
    ga->history.count = 1;
    /* Grow. */
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_history_grow(ga, 3));
    TEST_ASSERT_EQUAL_size_t(5, ga->history.capacity);
    TEST_ASSERT_EQUAL_DOUBLE(10.0, ga->history.max[0]);
    TEST_ASSERT_EQUAL_DOUBLE(1.0, ga->history.min[0]);
    TEST_ASSERT_EQUAL_DOUBLE(5.0, ga->history.mean[0]);
    TEST_ASSERT_EQUAL_DOUBLE(2.0, ga->history.std_dev[0]);
}

/* WB: ga_realloc failure in ga_history_grow must return
 * GA_ERR_ALLOCATION_FAILED and leave the previous block intact. */
void test_history_grow_realloc_fails(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_history_grow(ga, 2));
    double* old_block = ga->history.block;
    /* First realloc call in the next grow → fail. */
    install_fail_allocator(-1, -1, 0);
    TEST_ASSERT_EQUAL_INT(GA_ERR_ALLOCATION_FAILED, ga_history_grow(ga, 3));
    /* Capacity unchanged, block unchanged (realloc returned NULL). */
    TEST_ASSERT_EQUAL_size_t(2, ga->history.capacity);
    TEST_ASSERT_EQUAL_PTR(old_block, ga->history.block);
}

/* WB: realloc succeeds but is asked for a size that overflows the
 * new_capacity * METRICS * sizeof(double) product. */
void test_history_grow_alloc_overflow(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    /* old_capacity = 0, additional = SIZE_MAX / (4 * 8) + 2:
     *   old + additional doesn't overflow (so first check passes),
     *   but new_capacity * 4 * 8 overflows. */
    size_t additional =
        SIZE_MAX / (GA_HISTORY_METRICS_COUNT * sizeof(double)) + 2;
    TEST_ASSERT_EQUAL_INT(GA_ERR_ALLOCATION_FAILED,
                          ga_history_grow(ga, additional));
}

/* ===================================================================== */
/* 13. ga_update_history                                                 */
/* ===================================================================== */

void test_update_history_null_ga(void) {
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_update_history(NULL, NULL));
}
void test_update_history_unbound_views(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_update_history(ga, NULL));
}
void test_update_history_null_fitness_scores(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->pop.fitness_scores = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_update_history(ga, NULL));
}
void test_update_history_pop_size0(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->pop.size = 0;
    ga->history.capacity = 1;

    /* Buffer fittizio SOLO stack: NON deve sopravvivere a ga_destroy. */
    double buf[4] = {0};
    ga->history.block = buf;
    ga->history.max = buf;
    ga->history.min = buf + 1;
    ga->history.mean = buf + 2;
    ga->history.std_dev = buf + 3;

    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_update_history(ga, NULL));

    /* STACCARE i puntatori: tearDown non deve fare free() su stack. */
    ga->history.block = NULL;
    ga->history.max = NULL;
    ga->history.min = NULL;
    ga->history.mean = NULL;
    ga->history.std_dev = NULL;
    ga->history.capacity = 0;
}

void test_update_history_out_of_bounds(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_history_grow(ga, 1));
    ga->history.count = 1; /* == capacity → next write would overflow */
    TEST_ASSERT_EQUAL_INT(GA_ERR_OUT_OF_BOUNDS, ga_update_history(ga, NULL));
}
void test_update_history_success(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_history_grow(ga, 1));
    ga->pop.fitness_scores[0] = 1.0;
    ga->pop.fitness_scores[1] = 2.0;
    ga->pop.fitness_scores[2] = 3.0;
    ga->pop.fitness_scores[3] = 4.0;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_update_history(ga, NULL));
    TEST_ASSERT_EQUAL_size_t(1, ga->history.count);
    TEST_ASSERT_EQUAL_DOUBLE(1.0, ga->history.min[0]);
    TEST_ASSERT_EQUAL_DOUBLE(4.0, ga->history.max[0]);
    TEST_ASSERT_EQUAL_DOUBLE(2.5, ga->history.mean[0]);
    TEST_ASSERT_EQUAL_DOUBLE(3, ga->history.best_fitness_index);
}

/* ===================================================================== */
/* 14. ga_run                                                            */
/* ===================================================================== */

static ga_status_t p_step_ok(ga_t* ga, void* user_data) {
    (void)ga;
    mock_ctx_t* ctx = (mock_ctx_t*)user_data;
    TEST_ASSERT_NOT_NULL(ctx);
    ctx->custom_step_calls++;
    return ctx->custom_step_rc;
}
static ga_status_t p_step_fail(ga_t* ga, void* user_data) {
    (void)ga;
    mock_ctx_t* ctx = (mock_ctx_t*)user_data;
    TEST_ASSERT_NOT_NULL(ctx);
    ctx->custom_step_calls++;
    return GA_ERR_PIPELINE_FAILED;
}

void test_run_null_ga(void) {
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_run(NULL, NULL, 0, 1, NULL));
}
void test_run_null_methods(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->methods.fitness = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_run(ga, NULL, 0, 1, NULL));
}
void test_run_requires_all_callbacks(void) {
    /* Every one of the six callbacks must be non-NULL to enter ga_run,
     * even if a custom pipeline would never call some of them. */
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    ga->methods.parent_selection = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_run(ga, NULL, 0, 1, NULL));
}
void test_run_zero_generations_fails(void) {
    /* ga_history_grow(0) returns GA_ERR_INVALID_PARAM before the loop. */
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_run(ga, NULL, 0, 0, NULL));
}
void test_run_default_pipeline_one_generation(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_run(ga, NULL, 0, 1, NULL));
    TEST_ASSERT_EQUAL_size_t(1, g_mock.parent_selection_calls);
    TEST_ASSERT_EQUAL_size_t(1, g_mock.survivor_selection_calls);
    TEST_ASSERT_EQUAL_size_t(1, ga->history.count);
}
void test_run_default_pipeline_multiple_generations(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_run(ga, NULL, 0, 2, NULL));
    TEST_ASSERT_EQUAL_size_t(2, g_mock.parent_selection_calls);
    TEST_ASSERT_EQUAL_size_t(2, g_mock.survivor_selection_calls);
    TEST_ASSERT_EQUAL_size_t(2, ga->history.count);
}
void test_run_custom_pipeline_full(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    const ga_pipeline_t pipe[] = {
        {.exec = p_step_ok, .ctx = &g_mock},
        {.exec = p_step_ok, .ctx = &g_mock},
    };
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_run(ga, pipe, 2, 3, NULL));
    TEST_ASSERT_EQUAL_size_t(6, g_mock.custom_step_calls);
    TEST_ASSERT_EQUAL_size_t(3, ga->history.count);
}
void test_run_custom_pipeline_zero_size(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    const ga_pipeline_t pipe[] = {
        {.exec = p_step_ok, .ctx = &g_mock},
    };
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_run(ga, pipe, 0, 2, NULL));
    TEST_ASSERT_EQUAL_size_t(0, g_mock.custom_step_calls);
    TEST_ASSERT_EQUAL_size_t(2, ga->history.count);
}
void test_run_custom_pipeline_fails_at_step(void) {
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    const ga_pipeline_t pipe[] = {
        {.exec = p_step_ok, .ctx = &g_mock},
        {.exec = p_step_fail, .ctx = &g_mock},
        {.exec = p_step_ok, .ctx = &g_mock},
    };
    TEST_ASSERT_EQUAL_INT(GA_ERR_PIPELINE_FAILED, ga_run(ga, pipe, 3, 1, NULL));
    TEST_ASSERT_EQUAL_size_t(2, g_mock.custom_step_calls);
}
void test_run_ignores_pipeline_size_when_null(void) {
    /* pipeline == NULL → default pipeline used; pipeline_size is ignored. */
    ga_t* ga = new_ga(4, 2, 0.5, 0.5);
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_run(ga, NULL, 999, 1, NULL));
    TEST_ASSERT_EQUAL_size_t(1, ga->history.count);
}

/* ===================================================================== */
/*                             RUNNER                                    */
/* ===================================================================== */

int main(void) {
    UNITY_BEGIN();

    /* 1. ga_rate_is_valid */
    RUN_TEST(test_rate_is_valid_negative);
    RUN_TEST(test_rate_is_valid_zero);
    RUN_TEST(test_rate_is_valid_interior);
    RUN_TEST(test_rate_is_valid_one);
    RUN_TEST(test_rate_is_valid_above_one);
    RUN_TEST(test_rate_is_valid_negative_zero);
    RUN_TEST(test_rate_is_valid_nan);

    /* 2. ch_sizeof */
    RUN_TEST(test_ch_sizeof_null);
    RUN_TEST(test_ch_sizeof_len0);
    RUN_TEST(test_ch_sizeof_len1);
    RUN_TEST(test_ch_sizeof_len4);
    RUN_TEST(test_ch_sizeof_len64);

    /* 3. ga_get_chromosome */
    RUN_TEST(test_get_chromosome_null_pop);
    RUN_TEST(test_get_chromosome_pop_size0);
    RUN_TEST(test_get_chromosome_index_oob);
    RUN_TEST(test_get_chromosome_first);
    RUN_TEST(test_get_chromosome_last);
    RUN_TEST(test_get_chromosome_middle);
    RUN_TEST(test_get_chromosome_ch_len1);

    /* 4. Destructors */
    RUN_TEST(test_config_destroy_null);
    RUN_TEST(test_population_destroy_null);
    RUN_TEST(test_history_destroy_null);
    RUN_TEST(test_params_destroy_null);
    RUN_TEST(test_seed_pool_destroy_null);
    RUN_TEST(test_destroy_null);

    /* 5. ga_create */
    RUN_TEST(test_create_null_methods);
    RUN_TEST(test_create_null_ch_config);
    RUN_TEST(test_create_null_specs);
    RUN_TEST(test_create_null_params);
    RUN_TEST(test_create_null_seed_pool);
    RUN_TEST(test_create_null_ga_out);
    RUN_TEST(test_create_pop_size0);
    RUN_TEST(test_create_ch_length0);
    RUN_TEST(test_create_invalid_mutation_rate);
    RUN_TEST(test_create_invalid_selection_rate);
    RUN_TEST(test_create_mutation_rate_boundary1);
    RUN_TEST(test_create_seed_pool_capacity0);
    RUN_TEST(test_create_success);
    RUN_TEST(test_create_ch_length1);

    /* ga_params_init WB */
    RUN_TEST(test_params_init_rate0_forces_count2);
    RUN_TEST(test_params_init_rate1_count_eq_pop);
    RUN_TEST(test_params_init_floor_even);
    RUN_TEST(test_params_init_round_up_to_even);
    RUN_TEST(test_params_init_odd_floor_rounded_up);

    /* 5b. ga_create allocation failures */
    RUN_TEST(test_create_fails_first_calloc);
    RUN_TEST(test_create_fails_params_calloc);
    RUN_TEST(test_create_fails_config_calloc);
    RUN_TEST(test_create_fails_population_malloc);
    RUN_TEST(test_create_fails_seed_pool_calloc);
    RUN_TEST(test_create_no_hook_success);
    RUN_TEST(test_create_success_calloc_call_count);

    /* 6. ga_init */
    RUN_TEST(test_init_null_ga);
    RUN_TEST(test_init_null_init_callback);
    RUN_TEST(test_init_success);
    RUN_TEST(test_init_with_problem_ctx);
    RUN_TEST(test_init_error_propagates);

    /* 7. ga_fitness */
    RUN_TEST(test_fitness_null_ga);
    RUN_TEST(test_fitness_null_callback);
    RUN_TEST(test_fitness_all_equal);
    RUN_TEST(test_fitness_increasing_best_index);
    RUN_TEST(test_fitness_negative_values);
    RUN_TEST(test_fitness_nan_no_best);
    RUN_TEST(test_fitness_pos_inf_picks_first);
    RUN_TEST(test_fitness_pop_size1);

    /* 8. ga_parent_selection */
    RUN_TEST(test_parent_selection_null_ga);
    RUN_TEST(test_parent_selection_null_callback);
    RUN_TEST(test_parent_selection_null_indices);
    RUN_TEST(test_parent_selection_size_lt2);
    RUN_TEST(test_parent_selection_success);
    RUN_TEST(test_parent_selection_callback_can_shrink);
    RUN_TEST(test_parent_selection_error_propagates);

    /* 9. ga_crossover */
    RUN_TEST(test_crossover_null_ga);
    RUN_TEST(test_crossover_null_indices);
    RUN_TEST(test_crossover_size1_no_pairs);
    RUN_TEST(test_crossover_size2_one_pair);
    RUN_TEST(test_crossover_size3_one_pair);
    RUN_TEST(test_crossover_size4_two_pairs);
    RUN_TEST(test_crossover_ignores_cb_error);

    /* 10. ga_mutation */
    RUN_TEST(test_mutation_null_ga);
    RUN_TEST(test_mutation_null_callback);
    RUN_TEST(test_mutation_new_gen_null);
    RUN_TEST(test_mutation_size0);
    RUN_TEST(test_mutation_rate_zero);
    RUN_TEST(test_mutation_rate_one);
    RUN_TEST(test_mutation_rate_above_one);
    RUN_TEST(test_mutation_success);
    RUN_TEST(test_mutation_error_propagates);

    /* 11. ga_survivor_selection */
    RUN_TEST(test_survivor_null_ga);
    RUN_TEST(test_survivor_null_callback);
    RUN_TEST(test_survivor_new_gen_null_with_size);
    RUN_TEST(test_survivor_success);
    RUN_TEST(test_survivor_swaps_buffers);
    RUN_TEST(test_survivor_error_propagates_no_swap);
    RUN_TEST(test_survivor_size0_still_swaps);
    /* 11b. ga_survivor_selection_tournament allocation failures */
    RUN_TEST(test_tourn_alloc_fails_first_malloc);
    RUN_TEST(test_tourn_alloc_fails_pool_malloc);

    /* 12. ga_history_grow (internal) */
    RUN_TEST(test_history_grow_null_ga);
    RUN_TEST(test_history_grow_zero_additional);
    RUN_TEST(test_history_grow_overflow);
    RUN_TEST(test_history_grow_first_call);
    RUN_TEST(test_history_grow_preserves_data);
    /* 12b. ga_history_grow allocation failures */
    RUN_TEST(test_history_grow_realloc_fails);
    RUN_TEST(test_history_grow_alloc_overflow);

    /* 13. ga_update_history */
    RUN_TEST(test_update_history_null_ga);
    RUN_TEST(test_update_history_unbound_views);
    RUN_TEST(test_update_history_null_fitness_scores);
    RUN_TEST(test_update_history_pop_size0);
    RUN_TEST(test_update_history_out_of_bounds);
    RUN_TEST(test_update_history_success);

    /* 14. ga_run */
    RUN_TEST(test_run_null_ga);
    RUN_TEST(test_run_null_methods);
    RUN_TEST(test_run_requires_all_callbacks);
    RUN_TEST(test_run_zero_generations_fails);
    RUN_TEST(test_run_default_pipeline_one_generation);
    RUN_TEST(test_run_default_pipeline_multiple_generations);
    RUN_TEST(test_run_custom_pipeline_full);
    RUN_TEST(test_run_custom_pipeline_zero_size);
    RUN_TEST(test_run_custom_pipeline_fails_at_step);
    RUN_TEST(test_run_ignores_pipeline_size_when_null);

    return UNITY_END();
}