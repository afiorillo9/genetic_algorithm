/**
 * @file test_ga_engine.c
 * @brief Unit tests for the Core GA Engine (`src/ga_engine.c`) using the Category-Partition Method.
 * @details Validates rate/size/index helpers, sub-component destructors, transactional engine creation
 *          and destruction, diagnostic output, individual evolutionary pipeline stages (`ga_init`,
 *          `ga_fitness`, `ga_parent_selection`, `ga_crossover`, `ga_mutation`, `ga_survivor_selection`),
 *          dynamic history growth and statistics (`ga_history_grow`, `ga_update_history`), and
 *          end-to-end execution via `ga_run`.
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.2.0
 * @date 2026-11-24
 * @last_modified 2026-11-25
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Category-partition and boundary-value test coverage for every function in `ga_engine.c`.
 * - Deterministic mock operator callbacks for isolated unit testing and error-path verification.
 * - Transactional allocation cleanup and pointer-swapping verification under ASan/UBSan.
 *
 * @note Designed for the ThrowTheSwitch/Unity testing framework with floating-point assertions enabled.
 */

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "unity.h"
#include "gene.h"
#include "chromosome.h"
#include "ga_error.h"
#include "ga_engine.h"

/* Non-static symbols defined in src/ga_engine.c not declared in ga_engine.h */
extern void ga_config_destroy(ch_config_t *ch_config);
extern void ga_population_destroy(ga_population_t *pop);
extern void ga_history_destroy(ga_history_t *history);
extern void ga_params_destroy(ga_params_t *params);
extern void ga_seed_pool_destroy(ga_seed_pool_t *seed_pool);
extern ga_status_t ga_history_grow(ga_t *ga, size_t additional_generations);

/* ============================================================================
 * Mock & Test Fixture Infrastructure
 * ============================================================================ */

typedef struct mock_ctx_t {
    size_t init_calls;
    size_t fitness_calls;
    size_t parent_selection_calls;
    size_t crossover_calls;
    size_t mutation_calls;
    size_t survivor_selection_calls;
    size_t custom_step_calls;

    ga_status_t init_status;
    size_t init_fail_on_call; /* 0 = never fail based on call count */

    ga_status_t parent_selection_status;
    size_t parent_selection_override_count; /* 0 = keep *count_ret */

    ga_status_t crossover_status;

    ga_status_t mutation_status;
    size_t mutation_fail_on_call; /* 0 = never fail based on call count */
    size_t mutations_per_call;

    ga_status_t survivor_selection_status;

    const double *preset_fitness;
    size_t preset_fitness_len;

    size_t step_trace[16];
    size_t step_trace_len;
} mock_ctx_t;

static mock_ctx_t g_mock;

static void reset_mock_ctx(void) {
    memset(&g_mock, 0, sizeof(g_mock));
    g_mock.init_status = GA_OK;
    g_mock.parent_selection_status = GA_OK;
    g_mock.crossover_status = GA_OK;
    g_mock.mutation_status = GA_OK;
    g_mock.survivor_selection_status = GA_OK;
    g_mock.mutations_per_call = 1;
}

static ga_status_t mock_init(gene_t *chromosome, ch_config_t *ch_config, void *user_data) {
    mock_ctx_t *ctx = (user_data != NULL) ? (mock_ctx_t *)user_data : &g_mock;
    ctx->init_calls++;
    if (ctx->init_fail_on_call != 0 && ctx->init_calls == ctx->init_fail_on_call) {
        return ctx->init_status;
    }
    if (ctx->init_status != GA_OK && ctx->init_fail_on_call == 0) {
        return ctx->init_status;
    }
    for (size_t i = 0; i < ch_config->length; i++) {
        chromosome[i].val_i = (int64_t)(ctx->init_calls * 10 + i);
    }
    return GA_OK;
}

static double mock_fitness(gene_t *chromosome, ch_config_t *ch_config, void *user_data) {
    mock_ctx_t *ctx = (user_data != NULL) ? (mock_ctx_t *)user_data : &g_mock;
    size_t idx = ctx->fitness_calls++;
    if (ctx->preset_fitness != NULL && idx < ctx->preset_fitness_len) {
        return ctx->preset_fitness[idx];
    }
    double sum = 0.0;
    for (size_t i = 0; i < ch_config->length; i++) {
        sum += gene_to_double(chromosome[i], ch_config->specs[i].type);
    }
    return sum;
}

static ga_status_t mock_parent_selection(double *fitness_scores, size_t size,
                                         size_t *index_list, size_t *count_ret,
                                         void *user_data) {
    (void)fitness_scores;
    mock_ctx_t *ctx = (user_data != NULL) ? (mock_ctx_t *)user_data : &g_mock;
    ctx->parent_selection_calls++;
    if (ctx->parent_selection_status != GA_OK) {
        return ctx->parent_selection_status;
    }
    size_t count = (ctx->parent_selection_override_count != 0)
                       ? ctx->parent_selection_override_count
                       : *count_ret;
    for (size_t i = 0; i < count; i++) {
        index_list[i] = i % size;
    }
    *count_ret = count;
    return GA_OK;
}

static ga_status_t mock_crossover(gene_t *parent_a, gene_t *parent_b,
                                  gene_t *child_a, gene_t *child_b,
                                  ch_config_t *ch_config, void *user_data) {
    mock_ctx_t *ctx = (user_data != NULL) ? (mock_ctx_t *)user_data : &g_mock;
    ctx->crossover_calls++;
    for (size_t i = 0; i < ch_config->length; i++) {
        child_a[i] = (i % 2 == 0) ? parent_a[i] : parent_b[i];
        child_b[i] = (i % 2 == 0) ? parent_b[i] : parent_a[i];
    }
    return ctx->crossover_status;
}

static ga_status_t mock_mutation(gene_t *ch, ch_config_t *config,
                                 ga_rate_t mutation_rate, size_t *mutation_count,
                                 void *user_data) {
    (void)mutation_rate;
    mock_ctx_t *ctx = (user_data != NULL) ? (mock_ctx_t *)user_data : &g_mock;
    ctx->mutation_calls++;
    if (ctx->mutation_fail_on_call != 0 && ctx->mutation_calls == ctx->mutation_fail_on_call) {
        return ctx->mutation_status;
    }
    if (ctx->mutation_status != GA_OK && ctx->mutation_fail_on_call == 0) {
        return ctx->mutation_status;
    }
    if (config->length > 0 && config->specs[0].type == TYPE_INT) {
        ch[0].val_i += 1;
    }
    *mutation_count += ctx->mutations_per_call;
    return GA_OK;
}

static ga_status_t mock_survivor_selection(gene_t *pop, double *fitness_scores,
                                           size_t pop_size, gene_t *new_gen,
                                           size_t new_gen_count, size_t ch_length,
                                           void *user_data) {
    (void)pop;
    (void)fitness_scores;
    (void)pop_size;
    (void)new_gen;
    (void)new_gen_count;
    (void)ch_length;
    mock_ctx_t *ctx = (user_data != NULL) ? (mock_ctx_t *)user_data : &g_mock;
    ctx->survivor_selection_calls++;
    return ctx->survivor_selection_status;
}

static ga_status_t custom_step_one(ga_t *ga, void *user_data) {
    (void)ga;
    mock_ctx_t *ctx = (user_data != NULL) ? (mock_ctx_t *)user_data : &g_mock;
    ctx->custom_step_calls++;
    if (ctx->step_trace_len < 16) {
        ctx->step_trace[ctx->step_trace_len++] = 1;
    }
    return GA_OK;
}

static ga_status_t custom_step_two(ga_t *ga, void *user_data) {
    (void)ga;
    mock_ctx_t *ctx = (user_data != NULL) ? (mock_ctx_t *)user_data : &g_mock;
    ctx->custom_step_calls++;
    if (ctx->step_trace_len < 16) {
        ctx->step_trace[ctx->step_trace_len++] = 2;
    }
    return GA_OK;
}

static ga_status_t custom_step_fail(ga_t *ga, void *user_data) {
    (void)ga;
    mock_ctx_t *ctx = (user_data != NULL) ? (mock_ctx_t *)user_data : &g_mock;
    ctx->custom_step_calls++;
    if (ctx->step_trace_len < 16) {
        ctx->step_trace[ctx->step_trace_len++] = 99;
    }
    return GA_ERR_PIPELINE_FAILED;
}

static ga_methods_t make_default_methods(void) {
    ga_methods_t m = {
        .init = mock_init,
        .fitness = mock_fitness,
        .crossover = mock_crossover,
        .mutation = mock_mutation,
        .parent_selection = mock_parent_selection,
        .survivor_selection = mock_survivor_selection
    };
    return m;
}

static ga_t *create_fixture_ga(size_t pop_size, size_t ch_length,
                               double mutation_rate, double selection_rate) {
    static gene_specs_t specs[8];
    for (size_t i = 0; i < 8; i++) {
        specs[i] = (gene_specs_t)GENE_INT(0, 100);
    }
    ch_config_t cfg = {
        .length = ch_length,
        .specs = specs
    };
    ga_params_t params = {
        .mutation_rate = mutation_rate,
        .parent_selection_rate = selection_rate,
        .parent_selection_size = 0,
        .parent_selection_indices = NULL
    };
    ga_seed_t seeds[GA_SEED_COUNT] = {11, 22, 33, 44, 55, 66};
    ga_seed_pool_t pool = {
        .capacity = GA_SEED_COUNT,
        .seeds = seeds
    };
    ga_methods_t methods = make_default_methods();
    ga_t *ga = NULL;
    ga_status_t status = ga_create(pop_size, &methods, &cfg, &params, &pool, &ga);
    TEST_ASSERT_EQUAL_INT(GA_OK, status);
    TEST_ASSERT_NOT_NULL(ga);
    return ga;
}

void setUp(void) {
    reset_mock_ctx();
}

void tearDown(void) {
}

/* ============================================================================
 * 1. RATE VALIDATION, CH_SIZEOF & CHROMOSOME ACCESS PARTITIONS
 * ============================================================================ */

void test_ga_rate_is_valid_boundaries_and_interior(void) {
    TEST_ASSERT_TRUE(ga_rate_is_valid(0.0));
    TEST_ASSERT_TRUE(ga_rate_is_valid(0.5));
    TEST_ASSERT_TRUE(ga_rate_is_valid(1.0));
}

void test_ga_rate_is_valid_out_of_domain_and_special(void) {
    TEST_ASSERT_FALSE(ga_rate_is_valid(-0.0001));
    TEST_ASSERT_FALSE(ga_rate_is_valid(1.0001));
    TEST_ASSERT_FALSE(ga_rate_is_valid(-INFINITY));
    TEST_ASSERT_FALSE(ga_rate_is_valid(INFINITY));
    TEST_ASSERT_FALSE(ga_rate_is_valid(NAN));
}

void test_ch_sizeof_null_and_valid_lengths(void) {
    TEST_ASSERT_EQUAL_UINT64(0, ch_sizeof(NULL));

    ch_config_t cfg_zero = {.length = 0, .specs = NULL};
    TEST_ASSERT_EQUAL_UINT64(sizeof(ch_config_t), ch_sizeof(&cfg_zero));

    gene_specs_t specs[5] = {GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL};
    ch_config_t cfg_five = {.length = 5, .specs = specs};
    TEST_ASSERT_EQUAL_UINT64(sizeof(ch_config_t) + 5 * sizeof(gene_specs_t), ch_sizeof(&cfg_five));
}

void test_ga_get_chromosome_null_and_zero_pop(void) {
    gene_t buf[4];
    TEST_ASSERT_NULL(ga_get_chromosome(NULL, 4, 1, 0));
    TEST_ASSERT_NULL(ga_get_chromosome(buf, 0, 2, 0));
}

void test_ga_get_chromosome_valid_boundaries_and_oob(void) {
    /* pop_size = 3, ch_length = 2 -> 6 genes */
    gene_t buf[6];
    for (size_t i = 0; i < 6; i++) {
        buf[i].val_i = (int64_t)(i + 1);
    }

    TEST_ASSERT_EQUAL_PTR(&buf[0], ga_get_chromosome(buf, 3, 2, 0));
    TEST_ASSERT_EQUAL_PTR(&buf[2], ga_get_chromosome(buf, 3, 2, 1));
    TEST_ASSERT_EQUAL_PTR(&buf[4], ga_get_chromosome(buf, 3, 2, 2));
    TEST_ASSERT_NULL(ga_get_chromosome(buf, 3, 2, 3));
    TEST_ASSERT_NULL(ga_get_chromosome(buf, 3, 2, 99));
}

/* ============================================================================
 * 2. DESTRUCTORS PARTITION
 * ============================================================================ */

void test_ga_subdestructors_null_safe(void) {
    ga_config_destroy(NULL);
    ga_population_destroy(NULL);
    ga_history_destroy(NULL);
    ga_params_destroy(NULL);
    ga_seed_pool_destroy(NULL);
    ga_destroy(NULL);
    TEST_PASS();
}

void test_ga_subdestructors_reset_fields(void) {
    ch_config_t cfg = {.length = 2, .specs = calloc(2, sizeof(gene_specs_t))};
    TEST_ASSERT_NOT_NULL(cfg.specs);
    ga_config_destroy(&cfg);
    TEST_ASSERT_NULL(cfg.specs);

    ga_population_t pop = {
        .size = 2,
        .block = malloc(16),
        .chromosomes = (gene_t *)0x1,
        .new_gen = (gene_t *)0x1,
        .fitness_scores = (double *)0x1,
        .new_fitness_scores = (double *)0x1
    };
    TEST_ASSERT_NOT_NULL(pop.block);
    ga_population_destroy(&pop);
    TEST_ASSERT_NULL(pop.chromosomes);
    TEST_ASSERT_NULL(pop.new_gen);
    TEST_ASSERT_NULL(pop.fitness_scores);
    TEST_ASSERT_NULL(pop.new_fitness_scores);

    ga_history_t history = {.block = malloc(32)};
    TEST_ASSERT_NOT_NULL(history.block);
    ga_history_destroy(&history);
    TEST_ASSERT_NULL(history.block);

    ga_params_t params = {
        .mutation_rate = 0.25,
        .parent_selection_rate = 0.5,
        .parent_selection_size = 4,
        .parent_selection_indices = calloc(4, sizeof(size_t))
    };
    TEST_ASSERT_NOT_NULL(params.parent_selection_indices);
    ga_params_destroy(&params);
    TEST_ASSERT_NULL(params.parent_selection_indices);
    TEST_ASSERT_EQUAL_UINT64(0, params.parent_selection_size);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, params.mutation_rate);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, params.parent_selection_rate);

    ga_seed_pool_t pool = {.capacity = 3, .seeds = calloc(3, sizeof(ga_seed_t))};
    TEST_ASSERT_NOT_NULL(pool.seeds);
    ga_seed_pool_destroy(&pool);
    TEST_ASSERT_NULL(pool.seeds);
    TEST_ASSERT_EQUAL_UINT64(0, pool.capacity);
}

/* ============================================================================
 * 3. GA_CREATE & GA_DESTROY PARTITIONS
 * ============================================================================ */

void test_ga_create_null_pointers(void) {
    gene_specs_t specs[2] = {GENE_BOOL, GENE_BOOL};
    ch_config_t cfg = {.length = 2, .specs = specs};
    ch_config_t cfg_null_specs = {.length = 2, .specs = NULL};
    ga_params_t params = {.mutation_rate = 0.1, .parent_selection_rate = 0.5};
    ga_seed_t seeds[2] = {1, 2};
    ga_seed_pool_t pool = {.capacity = 2, .seeds = seeds};
    ga_seed_pool_t pool_null_seeds = {.capacity = 2, .seeds = NULL};
    ga_methods_t methods = make_default_methods();
    ga_t *ga = (ga_t *)0xDEADBEEF;

    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          ga_create(10, NULL, &cfg, &params, &pool, &ga));
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          ga_create(10, &methods, NULL, &params, &pool, &ga));
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          ga_create(10, &methods, &cfg_null_specs, &params, &pool, &ga));
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          ga_create(10, &methods, &cfg, NULL, &pool, &ga));
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          ga_create(10, &methods, &cfg, &params, NULL, &ga));
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          ga_create(10, &methods, &cfg, &params, &pool_null_seeds, &ga));
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          ga_create(10, &methods, &cfg, &params, &pool, NULL));
}

void test_ga_create_invalid_sizes_and_rates(void) {
    gene_specs_t specs[2] = {GENE_BOOL, GENE_BOOL};
    ch_config_t cfg = {.length = 2, .specs = specs};
    ch_config_t cfg_zero_len = {.length = 0, .specs = specs};
    ga_params_t params = {.mutation_rate = 0.1, .parent_selection_rate = 0.5};
    ga_seed_t seeds[2] = {1, 2};
    ga_seed_pool_t pool = {.capacity = 2, .seeds = seeds};
    ga_seed_pool_t pool_zero_cap = {.capacity = 0, .seeds = seeds};
    ga_methods_t methods = make_default_methods();
    ga_t *ga = NULL;

    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM,
                          ga_create(0, &methods, &cfg, &params, &pool, &ga));
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM,
                          ga_create(10, &methods, &cfg_zero_len, &params, &pool, &ga));
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM,
                          ga_create(10, &methods, &cfg, &params, &pool_zero_cap, &ga));

    ga_params_t bad_mut_low = {.mutation_rate = -0.01, .parent_selection_rate = 0.5};
    ga_params_t bad_mut_high = {.mutation_rate = 1.01, .parent_selection_rate = 0.5};
    ga_params_t bad_mut_nan = {.mutation_rate = NAN, .parent_selection_rate = 0.5};
    ga_params_t bad_sel_low = {.mutation_rate = 0.1, .parent_selection_rate = -0.5};
    ga_params_t bad_sel_high = {.mutation_rate = 0.1, .parent_selection_rate = 1.5};
    ga_params_t bad_sel_nan = {.mutation_rate = 0.1, .parent_selection_rate = NAN};

    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM,
                          ga_create(10, &methods, &cfg, &bad_mut_low, &pool, &ga));
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM,
                          ga_create(10, &methods, &cfg, &bad_mut_high, &pool, &ga));
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM,
                          ga_create(10, &methods, &cfg, &bad_mut_nan, &pool, &ga));
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM,
                          ga_create(10, &methods, &cfg, &bad_sel_low, &pool, &ga));
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM,
                          ga_create(10, &methods, &cfg, &bad_sel_high, &pool, &ga));
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM,
                          ga_create(10, &methods, &cfg, &bad_sel_nan, &pool, &ga));
    TEST_ASSERT_NULL(ga);
}

void test_ga_create_overflow_transactional_cleanup(void) {
    gene_specs_t specs[2] = {GENE_BOOL, GENE_BOOL};
    ch_config_t cfg = {.length = 2, .specs = specs};
    /* parent_selection_rate = 0.0 ensures params alloc is tiny (2 size_t) before overflow check */
    ga_params_t params = {.mutation_rate = 0.0, .parent_selection_rate = 0.0};
    ga_seed_t seeds[1] = {42};
    ga_seed_pool_t pool = {.capacity = 1, .seeds = seeds};
    ga_methods_t methods = make_default_methods();
    ga_t *ga = (ga_t *)0x1234;

    ga_status_t status = ga_create(SIZE_MAX, &methods, &cfg, &params, &pool, &ga);
    TEST_ASSERT_EQUAL_INT(GA_ERR_OVERFLOW, status);
    TEST_ASSERT_NULL(ga);
}

void test_ga_create_minimal_boundaries_and_parent_count_rounding(void) {
    /* Minimal pop=1, len=1, cap=1, rate=0.0 -> parent_selection_size clamped to 2 */
    ga_t *ga_min = create_fixture_ga(1, 1, 0.0, 0.0);
    TEST_ASSERT_EQUAL_UINT64(1, ga_min->pop.size);
    TEST_ASSERT_EQUAL_UINT64(1, ga_min->ch_config.length);
    TEST_ASSERT_EQUAL_UINT64(2, ga_min->params.parent_selection_size);
    TEST_ASSERT_NOT_NULL(ga_min->params.parent_selection_indices);
    TEST_ASSERT_EQUAL_UINT64(GA_INDEX_NOT_VALID, ga_min->history.best_fitness_index);
    TEST_ASSERT_EQUAL_UINT64(0, ga_min->history.capacity);
    TEST_ASSERT_EQUAL_UINT64(0, ga_min->history.count);
    TEST_ASSERT_NULL(ga_min->history.block);
    ga_destroy(ga_min);

    /* Odd count (10 * 0.5 = 5) rounds up to 6 */
    ga_t *ga_odd = create_fixture_ga(10, 2, 1.0, 0.5);
    TEST_ASSERT_EQUAL_UINT64(6, ga_odd->params.parent_selection_size);
    ga_destroy(ga_odd);

    /* Even count (10 * 0.4 = 4) remains 4 */
    ga_t *ga_even = create_fixture_ga(10, 2, 0.5, 0.4);
    TEST_ASSERT_EQUAL_UINT64(4, ga_even->params.parent_selection_size);
    ga_destroy(ga_even);
}

void test_ga_create_deep_copy_isolation(void) {
    gene_specs_t specs[2] = {GENE_INT(1, 10), GENE_INT(2, 20)};
    ch_config_t cfg = {.length = 2, .specs = specs};
    ga_params_t params = {.mutation_rate = 0.2, .parent_selection_rate = 0.5};
    ga_seed_t seeds[2] = {100, 200};
    ga_seed_pool_t pool = {.capacity = 2, .seeds = seeds};
    ga_methods_t methods = make_default_methods();
    ga_t *ga = NULL;

    TEST_ASSERT_EQUAL_INT(GA_OK, ga_create(4, &methods, &cfg, &params, &pool, &ga));

    /* Mutate caller copies after creation */
    specs[0].min.val_i = 999;
    seeds[0] = 999999;
    params.mutation_rate = 0.99;
    methods.fitness = NULL;

    TEST_ASSERT_EQUAL_INT64(1, ga->ch_config.specs[0].min.val_i);
    TEST_ASSERT_EQUAL_UINT64(100, ga->seed_pool.seeds[0]);
    TEST_ASSERT_EQUAL_DOUBLE(0.2, ga->params.mutation_rate);
    TEST_ASSERT_NOT_NULL(ga->methods.fitness);
    TEST_ASSERT_EQUAL_PTR(ga->pop.chromosomes + (4 * 2), ga->pop.new_gen);
    TEST_ASSERT_EQUAL_PTR(ga->pop.fitness_scores + 4, ga->pop.new_fitness_scores);

    ga_destroy(ga);
}

/* ============================================================================
 * 4. GA_INFO PARTITION
 * ============================================================================ */

void test_ga_info_all_partitions(void) {
    /* Partition 1: NULL pointer */
    ga_info(NULL);

    /* Partition 2: history.count == 0 */
    ga_t *ga = create_fixture_ga(2, 2, 0.1, 1.0);
    ga_info(ga);

    /* Partition 3: history.count > 0 with GA_INDEX_NOT_VALID */
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_history_grow(ga, 2));
    ga->pop.fitness_scores[0] = 3.0;
    ga->pop.fitness_scores[1] = 7.0;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_update_history(ga, NULL));
    ga->history.best_fitness_index = GA_INDEX_NOT_VALID;
    ga_info(ga);

    /* Partition 4: history.count > 0 with valid best_fitness_index */
    ga->history.best_fitness_index = 1;
    ga_info(ga);

    ga_destroy(ga);
    TEST_PASS();
}

/* ============================================================================
 * 5. GA_INIT PARTITIONS
 * ============================================================================ */

void test_ga_init_null_guards(void) {
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_init(NULL, NULL));

    ga_t *ga = create_fixture_ga(3, 2, 0.1, 0.5);
    ga->methods.init = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_init(ga, NULL));
    ga_destroy(ga);
}

void test_ga_init_callback_error_propagation(void) {
    ga_t *ga = create_fixture_ga(4, 2, 0.1, 0.5);
    g_mock.init_status = GA_ERR_INVALID_PARAM;
    g_mock.init_fail_on_call = 2;

    ga_status_t status = ga_init(ga, &g_mock);
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, status);
    TEST_ASSERT_EQUAL_UINT64(2, g_mock.init_calls);
    ga_destroy(ga);
}

void test_ga_init_success_single_and_multiple(void) {
    ga_t *ga = create_fixture_ga(3, 2, 0.1, 0.5);
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_init(ga, &g_mock));
    TEST_ASSERT_EQUAL_UINT64(3, g_mock.init_calls);

    for (size_t i = 0; i < 3; i++) {
        gene_t *ch = ga_get_chromosome(ga->pop.chromosomes, 3, 2, i);
        TEST_ASSERT_EQUAL_INT64((int64_t)((i + 1) * 10 + 0), ch[0].val_i);
        TEST_ASSERT_EQUAL_INT64((int64_t)((i + 1) * 10 + 1), ch[1].val_i);
    }
    ga_destroy(ga);
}

/* ============================================================================
 * 6. GA_FITNESS PARTITIONS
 * ============================================================================ */

void test_ga_fitness_null_guards(void) {
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_fitness(NULL, NULL));

    ga_t *ga = create_fixture_ga(2, 2, 0.1, 1.0);
    ga->methods.fitness = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_fitness(ga, NULL));

    ga->methods.fitness = mock_fitness;
    gene_t *saved_chromosomes = ga->pop.chromosomes;
    ga->pop.chromosomes = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_fitness(ga, NULL));
    ga->pop.chromosomes = saved_chromosomes;

    ga_destroy(ga);
}

void test_ga_fitness_best_index_partitions(void) {
    /* All negative scores -> best is least negative (-5.0 at index 1) */
    const double neg_scores[] = {-100.0, -5.0, -42.0};
    ga_t *ga = create_fixture_ga(3, 1, 0.1, 0.5);
    g_mock.preset_fitness = neg_scores;
    g_mock.preset_fitness_len = 3;

    TEST_ASSERT_EQUAL_INT(GA_OK, ga_fitness(ga, &g_mock));
    TEST_ASSERT_EQUAL_UINT64(3, g_mock.fitness_calls);
    TEST_ASSERT_EQUAL_DOUBLE(-100.0, ga->pop.fitness_scores[0]);
    TEST_ASSERT_EQUAL_DOUBLE(-5.0, ga->pop.fitness_scores[1]);
    TEST_ASSERT_EQUAL_DOUBLE(-42.0, ga->pop.fitness_scores[2]);
    TEST_ASSERT_EQUAL_UINT64(1, ga->history.best_fitness_index);

    /* Tied max scores -> strictly '>' preserves first max index (index 1) */
    reset_mock_ctx();
    const double tied_scores[] = {10.0, 25.0, 25.0};
    g_mock.preset_fitness = tied_scores;
    g_mock.preset_fitness_len = 3;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_fitness(ga, &g_mock));
    TEST_ASSERT_EQUAL_UINT64(1, ga->history.best_fitness_index);

    ga_destroy(ga);
}

/* ============================================================================
 * 7. GA_PARENT_SELECTION PARTITIONS
 * ============================================================================ */

void test_ga_parent_selection_null_and_invalid_size(void) {
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_parent_selection(NULL, NULL));

    ga_t *ga = create_fixture_ga(4, 2, 0.1, 0.5);

    ga->methods.parent_selection = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_parent_selection(ga, NULL));
    ga->methods.parent_selection = mock_parent_selection;

    size_t *saved_indices = ga->params.parent_selection_indices;
    ga->params.parent_selection_indices = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_parent_selection(ga, NULL));
    ga->params.parent_selection_indices = saved_indices;

    ga->params.parent_selection_size = 1; /* < 2 */
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_parent_selection(ga, NULL));
    ga->params.parent_selection_size = 0; /* < 2 */
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_parent_selection(ga, NULL));

    ga_destroy(ga);
}

void test_ga_parent_selection_callback_error_and_success(void) {
    ga_t *ga = create_fixture_ga(4, 2, 0.1, 1.0);
    ga->params.parent_selection_size = 4;

    /* Callback failure must not overwrite parent_selection_size */
    g_mock.parent_selection_status = GA_ERR_PIPELINE_FAILED;
    g_mock.parent_selection_override_count = 2;
    TEST_ASSERT_EQUAL_INT(GA_ERR_PIPELINE_FAILED, ga_parent_selection(ga, &g_mock));
    TEST_ASSERT_EQUAL_UINT64(4, ga->params.parent_selection_size);

    /* Callback success updates parent_selection_size to returned count */
    reset_mock_ctx();
    g_mock.parent_selection_override_count = 2;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_parent_selection(ga, &g_mock));
    TEST_ASSERT_EQUAL_UINT64(1, g_mock.parent_selection_calls);
    TEST_ASSERT_EQUAL_UINT64(2, ga->params.parent_selection_size);
    TEST_ASSERT_EQUAL_UINT64(0, ga->params.parent_selection_indices[0]);
    TEST_ASSERT_EQUAL_UINT64(1, ga->params.parent_selection_indices[1]);

    ga_destroy(ga);
}

/* ============================================================================
 * 8. GA_CROSSOVER PARTITIONS
 * ============================================================================ */

void test_ga_crossover_null_and_zero_guards(void) {
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_crossover(NULL, NULL));

    ga_t *ga = create_fixture_ga(4, 2, 0.1, 0.5);

    size_t *saved_indices = ga->params.parent_selection_indices;
    ga->params.parent_selection_indices = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_crossover(ga, NULL));
    ga->params.parent_selection_indices = saved_indices;

    size_t saved_size = ga->params.parent_selection_size;
    ga->params.parent_selection_size = 0;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_crossover(ga, NULL));
    ga->params.parent_selection_size = saved_size;

    ga->methods.crossover = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_crossover(ga, NULL));
    ga->methods.crossover = mock_crossover;

    ga->methods.fitness = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_crossover(ga, NULL));
    ga->methods.fitness = mock_fitness;

    ga_destroy(ga);
}

void test_ga_crossover_even_odd_and_single_parent_counts(void) {
    ga_t *ga = create_fixture_ga(4, 2, 0.1, 1.0);
    for (size_t i = 0; i < 4; i++) {
        gene_t *p = ga_get_chromosome(ga->pop.chromosomes, 4, 2, i);
        p[0].val_i = (int64_t)(i + 1);
        p[1].val_i = (int64_t)((i + 1) * 10);
        ga->params.parent_selection_indices[i] = i;
    }

    /* Partition 1: size == 1 -> 0 pairs processed */
    ga->params.parent_selection_size = 1;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_crossover(ga, &g_mock));
    TEST_ASSERT_EQUAL_UINT64(0, g_mock.crossover_calls);
    TEST_ASSERT_EQUAL_UINT64(0, g_mock.fitness_calls);

    /* Partition 2: odd size == 3 -> 1 pair (2 children) */
    reset_mock_ctx();
    ga->params.parent_selection_size = 3;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_crossover(ga, &g_mock));
    TEST_ASSERT_EQUAL_UINT64(1, g_mock.crossover_calls);
    TEST_ASSERT_EQUAL_UINT64(2, g_mock.fitness_calls);
    TEST_ASSERT_EQUAL_INT64(1, ga->pop.new_gen[0].val_i);
    TEST_ASSERT_EQUAL_INT64(20, ga->pop.new_gen[1].val_i);
    TEST_ASSERT_EQUAL_DOUBLE(21.0, ga->pop.new_fitness_scores[0]);
    TEST_ASSERT_EQUAL_DOUBLE(12.0, ga->pop.new_fitness_scores[1]);

    /* Partition 3: even size == 4 -> 2 pairs (4 children) */
    reset_mock_ctx();
    ga->params.parent_selection_size = 4;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_crossover(ga, &g_mock));
    TEST_ASSERT_EQUAL_UINT64(2, g_mock.crossover_calls);
    TEST_ASSERT_EQUAL_UINT64(4, g_mock.fitness_calls);

    ga_destroy(ga);
}

/* ============================================================================
 * 9. GA_MUTATION PARTITIONS
 * ============================================================================ */

void test_ga_mutation_guards_and_invalid_params(void) {
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_mutation(NULL, NULL));

    ga_t *ga = create_fixture_ga(4, 2, 0.25, 0.5);
    ga->methods.mutation = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_mutation(ga, NULL));
    ga->methods.mutation = mock_mutation;

    size_t saved_sel = ga->params.parent_selection_size;
    ga->params.parent_selection_size = 0;
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_mutation(ga, NULL));
    ga->params.parent_selection_size = saved_sel;

    gene_t *saved_new_gen = ga->pop.new_gen;
    ga->pop.new_gen = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_mutation(ga, NULL));
    ga->pop.new_gen = saved_new_gen;

    ga->params.mutation_rate = -0.01;
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_mutation(ga, NULL));
    ga->params.mutation_rate = 1.01;
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_mutation(ga, NULL));
    ga->params.mutation_rate = 0.25;

    /* Out-of-bounds parent_selection_size > pop.size triggers ch == NULL guard */
    ga->params.parent_selection_size = 5;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_mutation(ga, NULL));

    ga_destroy(ga);
}

void test_ga_mutation_error_and_accumulation(void) {
    ga_t *ga = create_fixture_ga(4, 2, 0.0, 0.5); /* parent_selection_size = 2 */
    memset(ga->pop.new_gen, 0, 4 * 2 * sizeof(gene_t));

    /* Boundary rate 0.0 and accumulation */
    g_mock.mutations_per_call = 3;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_mutation(ga, &g_mock));
    TEST_ASSERT_EQUAL_UINT64(2, g_mock.mutation_calls);
    TEST_ASSERT_EQUAL_UINT64(6, ga->history.mutation_count);

    /* Boundary rate 1.0 accumulates on top of existing mutation_count */
    ga->params.mutation_rate = 1.0;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_mutation(ga, &g_mock));
    TEST_ASSERT_EQUAL_UINT64(4, g_mock.mutation_calls);
    TEST_ASSERT_EQUAL_UINT64(12, ga->history.mutation_count);

    /* Callback error on 2nd chromosome stops early */
    reset_mock_ctx();
    g_mock.mutation_status = GA_ERR_PIPELINE_FAILED;
    g_mock.mutation_fail_on_call = 2;
    TEST_ASSERT_EQUAL_INT(GA_ERR_PIPELINE_FAILED, ga_mutation(ga, &g_mock));
    TEST_ASSERT_EQUAL_UINT64(2, g_mock.mutation_calls);

    ga_destroy(ga);
}

/* ============================================================================
 * 10. GA_SURVIVOR_SELECTION PARTITIONS
 * ============================================================================ */

void test_ga_survivor_selection_guards(void) {
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_survivor_selection(NULL, NULL));

    ga_t *ga = create_fixture_ga(4, 2, 0.1, 0.5);
    ga->methods.survivor_selection = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_survivor_selection(ga, NULL));
    ga->methods.survivor_selection = mock_survivor_selection;

    gene_t *saved_new_gen = ga->pop.new_gen;
    ga->pop.new_gen = NULL; /* parent_selection_size == 2 > 0 */
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_survivor_selection(ga, NULL));
    ga->pop.new_gen = saved_new_gen;

    ga_destroy(ga);
}

void test_ga_survivor_selection_error_no_swap_and_success_swap(void) {
    ga_t *ga = create_fixture_ga(4, 2, 0.1, 0.5);
    gene_t *orig_chr = ga->pop.chromosomes;
    gene_t *orig_new = ga->pop.new_gen;
    double *orig_fit = ga->pop.fitness_scores;
    double *orig_new_fit = ga->pop.new_fitness_scores;

    /* Callback failure must NOT swap pointers */
    g_mock.survivor_selection_status = GA_ERR_PIPELINE_FAILED;
    TEST_ASSERT_EQUAL_INT(GA_ERR_PIPELINE_FAILED, ga_survivor_selection(ga, &g_mock));
    TEST_ASSERT_EQUAL_PTR(orig_chr, ga->pop.chromosomes);
    TEST_ASSERT_EQUAL_PTR(orig_new, ga->pop.new_gen);
    TEST_ASSERT_EQUAL_PTR(orig_fit, ga->pop.fitness_scores);
    TEST_ASSERT_EQUAL_PTR(orig_new_fit, ga->pop.new_fitness_scores);

    /* Callback success MUST swap both chromosome and fitness buffers */
    reset_mock_ctx();
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_survivor_selection(ga, &g_mock));
    TEST_ASSERT_EQUAL_UINT64(1, g_mock.survivor_selection_calls);
    TEST_ASSERT_EQUAL_PTR(orig_new, ga->pop.chromosomes);
    TEST_ASSERT_EQUAL_PTR(orig_chr, ga->pop.new_gen);
    TEST_ASSERT_EQUAL_PTR(orig_new_fit, ga->pop.fitness_scores);
    TEST_ASSERT_EQUAL_PTR(orig_fit, ga->pop.new_fitness_scores);

    ga_destroy(ga);
}

/* ============================================================================
 * 11. GA_HISTORY_GROW & GA_UPDATE_HISTORY PARTITIONS
 * ============================================================================ */

void test_ga_history_grow_errors_and_preserve_data(void) {
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_history_grow(NULL, 1));

    ga_t *ga = create_fixture_ga(2, 1, 0.1, 1.0);
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_history_grow(ga, 0));

    /* First grow: 0 -> 2 */
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_history_grow(ga, 2));
    TEST_ASSERT_EQUAL_UINT64(2, ga->history.capacity);
    TEST_ASSERT_NOT_NULL(ga->history.block);

    ga->pop.fitness_scores[0] = 10.0;
    ga->pop.fitness_scores[1] = 20.0;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_update_history(ga, NULL));

    /* Capacity overflow checks */
    ga->history.capacity = 10;
    TEST_ASSERT_EQUAL_INT(GA_ERR_OVERFLOW, ga_history_grow(ga, SIZE_MAX - 5));
    ga->history.capacity = 2;
    TEST_ASSERT_EQUAL_INT(GA_ERR_ALLOCATION_FAILED,
                          ga_history_grow(ga, SIZE_MAX / (GA_HISTORY_METRICS_COUNT * sizeof(double))));

    /* Second grow: 2 -> 5 preserves entry 0 across memmove */
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_history_grow(ga, 3));
    TEST_ASSERT_EQUAL_UINT64(5, ga->history.capacity);
    TEST_ASSERT_EQUAL_UINT64(1, ga->history.count);
    TEST_ASSERT_DOUBLE_WITHIN(1e-9, 20.0, ga->history.max[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-9, 10.0, ga->history.min[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-9, 15.0, ga->history.mean[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-9, 5.0, ga->history.std_dev[0]);

    ga_destroy(ga);
}

void test_ga_update_history_guards(void) {
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_update_history(NULL, NULL));

    ga_t *ga = create_fixture_ga(2, 1, 0.1, 1.0);

    double *saved_scores = ga->pop.fitness_scores;
    ga->pop.fitness_scores = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_update_history(ga, NULL));
    ga->pop.fitness_scores = saved_scores;

    ga->pop.size = 0;
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_update_history(ga, NULL));
    ga->pop.size = 2;

    /* Unallocated history views -> GA_ERR_NULL_POINTER */
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_update_history(ga, NULL));

    /* Allocated capacity 1 -> first update succeeds, second hits GA_ERR_OUT_OF_BOUNDS */
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_history_grow(ga, 1));
    ga->pop.fitness_scores[0] = 1.0;
    ga->pop.fitness_scores[1] = 3.0;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_update_history(ga, NULL));
    TEST_ASSERT_EQUAL_INT(GA_ERR_OUT_OF_BOUNDS, ga_update_history(ga, NULL));

    ga_destroy(ga);
}

void test_ga_update_history_statistics_partitions(void) {
    /* Partition 1: pop.size == 1 */
    ga_t *ga_one = create_fixture_ga(1, 1, 0.1, 0.0);
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_history_grow(ga_one, 1));
    ga_one->pop.fitness_scores[0] = -7.5;
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_update_history(ga_one, NULL));
    TEST_ASSERT_DOUBLE_WITHIN(1e-9, -7.5, ga_one->history.min[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-9, -7.5, ga_one->history.max[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-9, -7.5, ga_one->history.mean[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-9, 0.0, ga_one->history.std_dev[0]);
    TEST_ASSERT_EQUAL_UINT64(0, ga_one->history.best_fitness_index);
    ga_destroy(ga_one);

    /* Partition 2: known dataset [2, 4, 4, 4, 5, 5, 7, 9] -> mean=5, std_dev=2, min=2, max=9, best=7 */
    ga_t *ga_eight = create_fixture_ga(8, 1, 0.1, 0.5);
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_history_grow(ga_eight, 2));
    const double vals[8] = {2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0};
    memcpy(ga_eight->pop.fitness_scores, vals, sizeof(vals));

    TEST_ASSERT_EQUAL_INT(GA_OK, ga_update_history(ga_eight, NULL));
    TEST_ASSERT_EQUAL_UINT64(1, ga_eight->history.count);
    TEST_ASSERT_DOUBLE_WITHIN(1e-9, 2.0, ga_eight->history.min[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-9, 9.0, ga_eight->history.max[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-9, 5.0, ga_eight->history.mean[0]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-9, 2.0, ga_eight->history.std_dev[0]);
    TEST_ASSERT_EQUAL_UINT64(7, ga_eight->history.best_fitness_index);

    /* Partition 3: uniform scores on generation 2 -> std_dev == 0.0 */
    for (size_t i = 0; i < 8; i++) {
        ga_eight->pop.fitness_scores[i] = 4.25;
    }
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_update_history(ga_eight, NULL));
    TEST_ASSERT_EQUAL_UINT64(2, ga_eight->history.count);
    TEST_ASSERT_DOUBLE_WITHIN(1e-9, 4.25, ga_eight->history.min[1]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-9, 4.25, ga_eight->history.max[1]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-9, 4.25, ga_eight->history.mean[1]);
    TEST_ASSERT_DOUBLE_WITHIN(1e-9, 0.0, ga_eight->history.std_dev[1]);
    TEST_ASSERT_EQUAL_UINT64(0, ga_eight->history.best_fitness_index);

    ga_destroy(ga_eight);
}

/* ============================================================================
 * 12. GA_RUN PARTITIONS
 * ============================================================================ */

void test_ga_run_null_methods_and_zero_generations(void) {
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_run(NULL, NULL, 1, NULL));

    ga_t *ga = create_fixture_ga(4, 2, 0.1, 1.0);

    ga->methods.fitness = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_run(ga, NULL, 1, NULL));
    ga->methods.fitness = mock_fitness;

    ga->methods.crossover = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_run(ga, NULL, 1, NULL));
    ga->methods.crossover = mock_crossover;

    ga->methods.mutation = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_run(ga, NULL, 1, NULL));
    ga->methods.mutation = mock_mutation;

    ga->methods.parent_selection = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_run(ga, NULL, 1, NULL));
    ga->methods.parent_selection = mock_parent_selection;

    ga->methods.survivor_selection = NULL;
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_run(ga, NULL, 1, NULL));
    ga->methods.survivor_selection = mock_survivor_selection;

    /* generations == 0 fails in ga_history_grow */
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_run(ga, NULL, 0, NULL));

    ga_destroy(ga);
}

void test_ga_run_default_pipeline_multiple_generations_and_incremental(void) {
    ga_t *ga = create_fixture_ga(4, 2, 0.5, 1.0);
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_init(ga, &g_mock));

    /* Run 2 generations with default pipeline (pipeline == NULL) */
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_run(ga, NULL, 2, &g_mock));
    TEST_ASSERT_EQUAL_UINT64(2, ga->history.count);
    TEST_ASSERT_EQUAL_UINT64(2, ga->history.capacity);
    TEST_ASSERT_EQUAL_UINT64(2, g_mock.parent_selection_calls);
    TEST_ASSERT_EQUAL_UINT64(4, g_mock.crossover_calls);
    TEST_ASSERT_EQUAL_UINT64(8, g_mock.mutation_calls);
    TEST_ASSERT_EQUAL_UINT64(2, g_mock.survivor_selection_calls);
    TEST_ASSERT_EQUAL_UINT64(8, ga->history.mutation_count);

    double first_gen_mean = ga->history.mean[0];

    /* Run 3 additional generations on the same engine */
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_run(ga, NULL, 3, &g_mock));
    TEST_ASSERT_EQUAL_UINT64(5, ga->history.count);
    TEST_ASSERT_EQUAL_UINT64(5, ga->history.capacity);
    TEST_ASSERT_DOUBLE_WITHIN(1e-9, first_gen_mean, ga->history.mean[0]);

    ga_destroy(ga);
}

void test_ga_run_custom_pipeline_and_step_failure(void) {
    ga_t *ga = create_fixture_ga(4, 2, 0.1, 1.0);
    for (size_t i = 0; i < 4; i++) {
        ga->pop.fitness_scores[i] = (double)(i + 1);
    }

    const ga_step_f custom_pipe[] = {custom_step_one, custom_step_two, NULL};
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_run(ga, custom_pipe, 3, &g_mock));
    TEST_ASSERT_EQUAL_UINT64(6, g_mock.custom_step_calls);
    TEST_ASSERT_EQUAL_UINT64(6, g_mock.step_trace_len);
    TEST_ASSERT_EQUAL_UINT64(1, g_mock.step_trace[0]);
    TEST_ASSERT_EQUAL_UINT64(2, g_mock.step_trace[1]);
    TEST_ASSERT_EQUAL_UINT64(1, g_mock.step_trace[2]);
    TEST_ASSERT_EQUAL_UINT64(2, g_mock.step_trace[3]);
    TEST_ASSERT_EQUAL_UINT64(3, ga->history.count);

    /* Failing step aborts pipeline before subsequent steps */
    reset_mock_ctx();
    const ga_step_f failing_pipe[] = {custom_step_one, custom_step_fail, custom_step_two, NULL};
    TEST_ASSERT_EQUAL_INT(GA_ERR_PIPELINE_FAILED, ga_run(ga, failing_pipe, 2, &g_mock));
    TEST_ASSERT_EQUAL_UINT64(2, g_mock.custom_step_calls);
    TEST_ASSERT_EQUAL_UINT64(1, g_mock.step_trace[0]);
    TEST_ASSERT_EQUAL_UINT64(99, g_mock.step_trace[1]);
    TEST_ASSERT_EQUAL_UINT64(3, ga->history.count); /* unchanged after failure */

    ga_destroy(ga);
}

/* ============================================================================
 * Test Runner Helpers & Main
 * ============================================================================ */

static void print_title(const char *title) {
    printf("\n*****************************");
    printf("\n%s", title);
    printf("\n*****************************\n");
}

static void print_sub_title(const char *sub_title) {
    printf("\n === %s ===\n", sub_title);
}

int main(void) {
    UNITY_BEGIN();

    print_title("TEST SUITE: GA ENGINE (CATEGORY-PARTITION)");

    print_sub_title("HELPERS & ACCESSORS");
    RUN_TEST(test_ga_rate_is_valid_boundaries_and_interior);
    RUN_TEST(test_ga_rate_is_valid_out_of_domain_and_special);
    RUN_TEST(test_ch_sizeof_null_and_valid_lengths);
    RUN_TEST(test_ga_get_chromosome_null_and_zero_pop);
    RUN_TEST(test_ga_get_chromosome_valid_boundaries_and_oob);

    print_sub_title("DESTRUCTORS");
    RUN_TEST(test_ga_subdestructors_null_safe);
    RUN_TEST(test_ga_subdestructors_reset_fields);

    print_sub_title("GA_CREATE & GA_DESTROY");
    RUN_TEST(test_ga_create_null_pointers);
    RUN_TEST(test_ga_create_invalid_sizes_and_rates);
    RUN_TEST(test_ga_create_overflow_transactional_cleanup);
    RUN_TEST(test_ga_create_minimal_boundaries_and_parent_count_rounding);
    RUN_TEST(test_ga_create_deep_copy_isolation);

    print_sub_title("GA_INFO");
    RUN_TEST(test_ga_info_all_partitions);

    print_sub_title("GA_INIT");
    RUN_TEST(test_ga_init_null_guards);
    RUN_TEST(test_ga_init_callback_error_propagation);
    RUN_TEST(test_ga_init_success_single_and_multiple);

    print_sub_title("GA_FITNESS");
    RUN_TEST(test_ga_fitness_null_guards);
    RUN_TEST(test_ga_fitness_best_index_partitions);

    print_sub_title("GA_PARENT_SELECTION");
    RUN_TEST(test_ga_parent_selection_null_and_invalid_size);
    RUN_TEST(test_ga_parent_selection_callback_error_and_success);

    print_sub_title("GA_CROSSOVER");
    RUN_TEST(test_ga_crossover_null_and_zero_guards);
    RUN_TEST(test_ga_crossover_even_odd_and_single_parent_counts);

    print_sub_title("GA_MUTATION");
    RUN_TEST(test_ga_mutation_guards_and_invalid_params);
    RUN_TEST(test_ga_mutation_error_and_accumulation);

    print_sub_title("GA_SURVIVOR_SELECTION");
    RUN_TEST(test_ga_survivor_selection_guards);
    RUN_TEST(test_ga_survivor_selection_error_no_swap_and_success_swap);

    print_sub_title("GA_HISTORY_GROW & GA_UPDATE_HISTORY");
    RUN_TEST(test_ga_history_grow_errors_and_preserve_data);
    RUN_TEST(test_ga_update_history_guards);
    RUN_TEST(test_ga_update_history_statistics_partitions);

    print_sub_title("GA_RUN");
    RUN_TEST(test_ga_run_null_methods_and_zero_generations);
    RUN_TEST(test_ga_run_default_pipeline_multiple_generations_and_incremental);
    RUN_TEST(test_ga_run_custom_pipeline_and_step_failure);

    return UNITY_END();
}
