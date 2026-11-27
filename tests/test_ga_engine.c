/**
 * @file test_ga_engine.c
 * @brief Unity tests for ga_engine.c using Category Partition (CP).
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
 *  1. ga_rate_is_valid:      rate { <0, ==0, (0,1), ==1, >1 }
 *  2. ch_sizeof:             cfg { valid, NULL } × length { 0,1,4,64 }
 *  3. ga_get_chromosome:     pop { valid, NULL } × index { 0, mid, last, OOB }
 *                            × pop_size { 0,1,4,32 } × ch_length { 1,2,16 }
 *  4. ga_*_destroy:          ptr { valid, NULL } × owned { non-NULL, NULL }
 *  5. ga_create:             methods(2) × ch_config(3) × params(4) ×
 *                            seed_pool(4) × ga_out(2) × pop_size(4)
 *  6. ga_init:               ga(2) × init_method(2) × user_data(3) × cb(2)
 *  7. ga_fitness:            ga(2) × fitness_method(2) × population(3)
 *  8. ga_parent_selection:   ga(2) × method(2) × indices(2) × size(3) × cb(2)
 *  9. ga_crossover:          ga(2) × indices(2) × size { 0,1,2,3,4 } ×
 *                            crossover_method(2) × fitness_method(2)
 * 10. ga_mutation:           ga(2) × method(2) × rate(5) × new_gen(2) × size(2)
 * 11. ga_survivor_selection: ga(2) × method(2) × new_gen(2) × cb(2)
 * 12. ga_history_grow:       ga(2) × additional { 0,1,small,large } ×
 *                            init { empty, with-data }
 * 13. ga_update_history:     ga(2) × views(2) × count-vs-cap(2) × pop(2)
 * 14. ga_run:                ga(2) × methods(2) × pipeline(3) ×
 *                            pipeline_size(3) × generations(3) × user_data(2)
 */

#include "unity.h"
#include "ga_engine.h"
#include "ga_error.h"
#include "ga_crossover.h"
#include "ga_init.h"
#include "ga_mutation.h"
#include "ga_survivor_selection.h"
#include "chromosome.h"
#include "gene.h"
#include "prng.h"

#include <math.h>
#include <stdint.h>
#include <stdbool.h>
#include <string.h>
#include <stdlib.h>

/* ===================================================================== */
/*                          FIXTURES                                     */
/* ===================================================================== */

static ga_t      *g_ga = NULL;
static ga_seed_t  g_seed_pool_buf[4] = { 0xDEADBEEF, 0xCAFEBABE, 42, 12345 };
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
} mock_ctx_t;

static mock_ctx_t g_mock = {0};

void setUp(void) {
  memset(&g_mock, 0, sizeof g_mock);
  g_ga = NULL;
  g_mock.init_rc               = GA_OK;
  g_mock.parent_selection_rc   = GA_OK;
  g_mock.crossover_rc          = GA_OK;
  g_mock.mutation_rc           = GA_OK;
  g_mock.survivor_selection_rc = GA_OK;
  g_mock.custom_step_rc        = GA_OK;
}

void tearDown(void) {
  if (g_ga != NULL) {
    ga_destroy(g_ga);
    g_ga = NULL;
  }
}

static void make_cfg(size_t length) {
  for (size_t i = 0; i < length && i < 8; ++i) {
    g_gene_specs[i].type      = TYPE_INT;
    g_gene_specs[i].min.val_i64 = 0;
    g_gene_specs[i].max.val_i64 = 100;
  }
}

/* ===================================================================== */
/*                  MOCK CALLBACKS (from ga_methods_t)                  */
/* ===================================================================== */

static ga_status_t m_init(gene_t *ch, ch_config_t *cfg, void *ud) {
  (void)ch; (void)cfg; (void)ud;
  g_mock.init_calls++;
  return g_mock.init_rc;
}

static double m_fitness(gene_t *ch, ch_config_t *cfg, void *ud) {
  (void)ch; (void)cfg; (void)ud;
  size_t idx = g_mock.fitness_value_idx++;
  if (g_mock.fitness_values_len > 0) {
    idx = idx % g_mock.fitness_values_len;
  }
  g_mock.fitness_calls++;
  return (g_mock.fitness_values_len > 0)
             ? g_mock.fitness_values[idx]
             : (double)idx;
}

static ga_status_t m_parent_selection(double *fit, size_t pop_size,
                                      size_t *idx, size_t *count, void *ud) {
  (void)fit; (void)pop_size; (void)idx; (void)count; (void)ud;
  g_mock.parent_selection_calls++;
  return g_mock.parent_selection_rc;
}

static ga_status_t m_crossover(gene_t *pa, gene_t *pb, gene_t *ca, gene_t *cb,
                               ch_config_t *cfg, void *ud) {
  (void)pa; (void)pb; (void)ca; (void)cb; (void)cfg; (void)ud;
  g_mock.crossover_calls++;
  g_mock.pairs_processed++;
  return g_mock.crossover_rc;
}

static ga_status_t m_mutation(gene_t *ch, ch_config_t *cfg, ga_rate_t rate,
                              size_t *mc, void *ud) {
  (void)ch; (void)cfg; (void)rate; (void)ud;
  g_mock.mutation_calls++;
  if (mc != NULL) (*mc)++;
  return g_mock.mutation_rc;
}

static ga_status_t m_survivor_selection(gene_t *pop, double *fit,
                                        size_t pop_size, gene_t *new_gen,
                                        size_t new_count, size_t ch_length,
                                        void *ud) {
  (void)pop; (void)fit; (void)pop_size; (void)new_gen;
  (void)new_count; (void)ch_length; (void)ud;
  g_mock.survivor_selection_calls++;
  return g_mock.survivor_selection_rc;
}

static ga_methods_t make_methods(void) {
  ga_methods_t m = {
      .init               = m_init,
      .fitness            = m_fitness,
      .parent_selection   = m_parent_selection,
      .crossover          = m_crossover,
      .mutation           = m_mutation,
      .survivor_selection = m_survivor_selection,
  };
  return m;
}

static ga_params_t make_params(void) {
  ga_params_t p = { .mutation_rate = 0.1, .parent_selection_rate = 0.5 };
  return p;
}

static ga_seed_pool_t make_seed_pool(void) {
  ga_seed_pool_t sp = { .capacity = 4, .seeds = g_seed_pool_buf };
  return sp;
}

static ch_config_t make_ch_config(size_t length) {
  make_cfg(length);
  ch_config_t cc = { .length = length, .specs = g_gene_specs };
  return cc;
}

/* Create a GA and register it for teardown cleanup. */
static ga_t *new_ga(size_t pop, size_t len, double mut, double cross) {
  TEST_ASSERT_NULL_MESSAGE(g_ga, "fixture already active");
  ga_methods_t   methods   = make_methods();
  ch_config_t    cfg       = make_ch_config(len);
  ga_params_t    params    = make_params();
  params.mutation_rate         = mut;
  params.parent_selection_rate = cross;
  ga_seed_pool_t seed_pool = make_seed_pool();

  ga_t *ga = NULL;
  TEST_ASSERT_EQUAL_INT(GA_OK,
      ga_create(pop, &methods, &cfg, &params, &seed_pool, &ga));
  TEST_ASSERT_NOT_NULL(ga);
  g_ga = ga;
  return ga;
}

/* ===================================================================== */
/*  1. ga_rate_is_valid                                                  */
/* ===================================================================== */

void test_rate_is_valid_negative(void)  { TEST_ASSERT_FALSE(ga_rate_is_valid(-0.001)); }
void test_rate_is_valid_zero(void)      { TEST_ASSERT_TRUE (ga_rate_is_valid(0.0));    }
void test_rate_is_valid_interior(void)  { TEST_ASSERT_TRUE (ga_rate_is_valid(0.5));    }
void test_rate_is_valid_one(void)       { TEST_ASSERT_TRUE (ga_rate_is_valid(1.0));    }
void test_rate_is_valid_above_one(void) { TEST_ASSERT_FALSE(ga_rate_is_valid(1.001));  }

/* ===================================================================== */
/*  2. ch_sizeof                                                         */
/* ===================================================================== */

void test_ch_sizeof_null(void) {
  TEST_ASSERT_EQUAL_size_t(0, ch_sizeof(NULL));
}
void test_ch_sizeof_len0(void) {
  ch_config_t cc = { .length = 0, .specs = NULL };
  TEST_ASSERT_EQUAL_size_t(sizeof(ch_config_t), ch_sizeof(&cc));
}
void test_ch_sizeof_len4(void) {
  ch_config_t cc = make_ch_config(4);
  TEST_ASSERT_EQUAL_size_t(sizeof(ch_config_t) + 4 * sizeof(gene_specs_t),
                           ch_sizeof(&cc));
}
void test_ch_sizeof_len64(void) {
  static gene_specs_t big[64];
  ch_config_t cc = { .length = 64, .specs = big };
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

/* ===================================================================== */
/*  5. ga_create                                                         */
/* ===================================================================== */

void test_create_null_methods(void) {
  ga_t *ga = NULL;
  ch_config_t    cfg       = make_ch_config(2);
  ga_params_t    params    = make_params();
  ga_seed_pool_t seed_pool = make_seed_pool();
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
      ga_create(4, NULL, &cfg, &params, &seed_pool, &ga));
  TEST_ASSERT_NULL(ga);
}
void test_create_null_ch_config(void) {
  ga_t *ga = NULL;
  ga_methods_t   methods   = make_methods();
  ga_params_t    params    = make_params();
  ga_seed_pool_t seed_pool = make_seed_pool();
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
      ga_create(4, &methods, NULL, &params, &seed_pool, &ga));
}
void test_create_null_specs(void) {
  ga_t *ga = NULL;
  ga_methods_t   methods   = make_methods();
  ch_config_t    cfg       = { .length = 2, .specs = NULL };
  ga_params_t    params    = make_params();
  ga_seed_pool_t seed_pool = make_seed_pool();
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
      ga_create(4, &methods, &cfg, &params, &seed_pool, &ga));
}
void test_create_null_params(void) {
  ga_t *ga = NULL;
  ga_methods_t   methods   = make_methods();
  ch_config_t    cfg       = make_ch_config(2);
  ga_seed_pool_t seed_pool = make_seed_pool();
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
      ga_create(4, &methods, &cfg, NULL, &seed_pool, &ga));
}
void test_create_null_seed_pool(void) {
  ga_t *ga = NULL;
  ga_methods_t   methods   = make_methods();
  ch_config_t    cfg       = make_ch_config(2);
  ga_params_t    params    = make_params();
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
      ga_create(4, &methods, &cfg, &params, NULL, &ga));
}
void test_create_null_ga_out(void) {
  ga_methods_t   methods   = make_methods();
  ch_config_t    cfg       = make_ch_config(2);
  ga_params_t    params    = make_params();
  ga_seed_pool_t seed_pool = make_seed_pool();
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
      ga_create(4, &methods, &cfg, &params, &seed_pool, NULL));
}
void test_create_pop_size0(void) {
  ga_t *ga = NULL;
  ga_methods_t   methods   = make_methods();
  ch_config_t    cfg       = make_ch_config(2);
  ga_params_t    params    = make_params();
  ga_seed_pool_t seed_pool = make_seed_pool();
  TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM,
      ga_create(0, &methods, &cfg, &params, &seed_pool, &ga));
}
void test_create_invalid_mutation_rate(void) {
  ga_t *ga = NULL;
  ga_methods_t   methods   = make_methods();
  ch_config_t    cfg       = make_ch_config(2);
  ga_params_t    params    = make_params();
  params.mutation_rate = 1.5;
  ga_seed_pool_t seed_pool = make_seed_pool();
  TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM,
      ga_create(4, &methods, &cfg, &params, &seed_pool, &ga));
}
void test_create_invalid_selection_rate(void) {
  ga_t *ga = NULL;
  ga_methods_t   methods   = make_methods();
  ch_config_t    cfg       = make_ch_config(2);
  ga_params_t    params    = make_params();
  params.parent_selection_rate = -0.5;
  ga_seed_pool_t seed_pool = make_seed_pool();
  TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM,
      ga_create(4, &methods, &cfg, &params, &seed_pool, &ga));
}
void test_create_seed_pool_capacity0(void) {
  ga_t *ga = NULL;
  ga_methods_t   methods   = make_methods();
  ch_config_t    cfg       = make_ch_config(2);
  ga_params_t    params    = make_params();
  ga_seed_pool_t seed_pool = { .capacity = 0, .seeds = g_seed_pool_buf };
  TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM,
      ga_create(4, &methods, &cfg, &params, &seed_pool, &ga));
}
void test_create_success(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  TEST_ASSERT_EQUAL_size_t(4, ga->pop.size);
  TEST_ASSERT_EQUAL_size_t(2, ga->ch_config.length);
  /* parent_selection_size = floor(4 * 0.5) rounded up to even = 2 */
  TEST_ASSERT_EQUAL_size_t(2, ga->params.parent_selection_size);
}

/* ===================================================================== */
/*  6. ga_init                                                           */
/* ===================================================================== */

void test_init_null_ga(void) {
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_init(NULL, NULL));
}
void test_init_null_init_callback(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  ga->methods.init = NULL;
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_init(ga, NULL));
}
void test_init_success(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  ga_init_ctx_t ctx = { .user_data = NULL };
  TEST_ASSERT_EQUAL_INT(GA_OK, ga_init(ga, &ctx));
  TEST_ASSERT_EQUAL_size_t(4, g_mock.init_calls);
  TEST_ASSERT_EQUAL_size_t(4, g_mock.fitness_calls);
}
void test_init_error_propagates(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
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
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  ga->methods.fitness = NULL;
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_fitness(ga, NULL));
}
void test_fitness_all_equal(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  g_mock.fitness_values[0]  = 5.0;
  g_mock.fitness_values_len = 1;
  TEST_ASSERT_EQUAL_INT(GA_OK, ga_fitness(ga, NULL));
  for (size_t i = 0; i < 4; ++i)
    TEST_ASSERT_EQUAL_DOUBLE(5.0, ga->pop.fitness_scores[i]);
  TEST_ASSERT_EQUAL_size_t(0, ga->history.best_fitness_index);
}
void test_fitness_increasing_best_index(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  g_mock.fitness_values[0]  = 1.0;
  g_mock.fitness_values[1]  = 2.0;
  g_mock.fitness_values[2]  = 3.0;
  g_mock.fitness_values[3]  = 4.0;
  g_mock.fitness_values_len = 4;
  TEST_ASSERT_EQUAL_INT(GA_OK, ga_fitness(ga, NULL));
  TEST_ASSERT_EQUAL_size_t(3, ga->history.best_fitness_index);
}
void test_fitness_negative_values(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  g_mock.fitness_values[0]  = -5.0;
  g_mock.fitness_values[1]  = -3.0;
  g_mock.fitness_values[2]  = -1.0;
  g_mock.fitness_values[3]  = -2.0;
  g_mock.fitness_values_len = 4;
  TEST_ASSERT_EQUAL_INT(GA_OK, ga_fitness(ga, NULL));
  TEST_ASSERT_EQUAL_size_t(2, ga->history.best_fitness_index);
}

/* ===================================================================== */
/*  8. ga_parent_selection                                               */
/* ===================================================================== */

void test_parent_selection_null_ga(void) {
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_parent_selection(NULL, NULL));
}
void test_parent_selection_null_callback(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  ga->methods.parent_selection = NULL;
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_parent_selection(ga, NULL));
}
void test_parent_selection_success(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  TEST_ASSERT_EQUAL_INT(GA_OK, ga_parent_selection(ga, NULL));
  TEST_ASSERT_EQUAL_size_t(1, g_mock.parent_selection_calls);
}
void test_parent_selection_error_propagates(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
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
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  free(ga->params.parent_selection_indices);
  ga->params.parent_selection_indices = NULL;
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_crossover(ga, NULL));
}
/* size == 1 -> 0 pairs (loop breaks immediately) */
void test_crossover_size1_no_pairs(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  ga->params.parent_selection_size = 1;
  TEST_ASSERT_EQUAL_INT(GA_OK, ga_crossover(ga, NULL));
  TEST_ASSERT_EQUAL_size_t(0, g_mock.crossover_calls);
}
/* size == 2 (== capacity) -> 1 pair */
void test_crossover_size2_one_pair(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);   /* capacity = 2 */
  ga->params.parent_selection_size = 2;
  TEST_ASSERT_EQUAL_INT(GA_OK, ga_crossover(ga, NULL));
  TEST_ASSERT_EQUAL_size_t(1, g_mock.crossover_calls);
}
/*
 * NOTE on size == 3 and size == 4:
 *
 * The default `new_ga(4, 2, 0.5, 0.5)` allocates `parent_selection_indices`
 * with capacity = floor(4 * 0.5) = 2 (even). Forcing
 * `parent_selection_size = 3` or `4` would read indices[2], indices[3]
 * out of bounds (heap-buffer-overflow).
 *
 * Correct approach: create a GA whose *capacity* supports the target size.
 * With pop = 4, parent_selection_rate = 1.0 -> capacity = 4 (even).
 */
void test_crossover_size3_one_pair(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 1.0);   /* capacity = 4 */
  ga->params.parent_selection_size = 3;
  TEST_ASSERT_EQUAL_INT(GA_OK, ga_crossover(ga, NULL));
  TEST_ASSERT_EQUAL_size_t(1, g_mock.crossover_calls);
}
void test_crossover_size4_two_pairs(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 1.0);   /* capacity = 4 */
  ga->params.parent_selection_size = 4;
  TEST_ASSERT_EQUAL_INT(GA_OK, ga_crossover(ga, NULL));
  TEST_ASSERT_EQUAL_size_t(2, g_mock.crossover_calls);
}

/* ===================================================================== */
/* 10. ga_mutation                                                       */
/* ===================================================================== */

void test_mutation_null_ga(void) {
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_mutation(NULL, NULL));
}
void test_mutation_null_callback(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  ga->methods.mutation = NULL;
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_mutation(ga, NULL));
}
void test_mutation_new_gen_null(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  ga->pop.new_gen = NULL;
  ga->params.parent_selection_size = 2;
  TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM, ga_mutation(ga, NULL));
}
void test_mutation_rate_zero(void) {
  ga_t *ga = new_ga(4, 2, 0.0, 0.5);
  ga->params.parent_selection_size = 2;
  TEST_ASSERT_EQUAL_INT(GA_OK, ga_mutation(ga, NULL));
  TEST_ASSERT_EQUAL_size_t(2, g_mock.mutation_calls);
}
void test_mutation_success(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  ga->params.parent_selection_size = 2;
  TEST_ASSERT_EQUAL_INT(GA_OK, ga_mutation(ga, NULL));
  TEST_ASSERT_EQUAL_size_t(2, g_mock.mutation_calls);
}

/* ===================================================================== */
/* 11. ga_survivor_selection                                             */
/* ===================================================================== */

void test_survivor_null_ga(void) {
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                        ga_survivor_selection(NULL, NULL));
}
void test_survivor_null_callback(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  ga->methods.survivor_selection = NULL;
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                        ga_survivor_selection(ga, NULL));
}
void test_survivor_success(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  ga->params.parent_selection_size = 2;
  TEST_ASSERT_EQUAL_INT(GA_OK, ga_survivor_selection(ga, NULL));
  TEST_ASSERT_EQUAL_size_t(1, g_mock.survivor_selection_calls);
}
void test_survivor_swaps_buffers(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  ga->params.parent_selection_size = 2;
  gene_t *old_chr = ga->pop.chromosomes;
  gene_t *old_new = ga->pop.new_gen;
  double *old_fit  = ga->pop.fitness_scores;
  double *old_nfit = ga->pop.new_fitness_scores;
  TEST_ASSERT_EQUAL_INT(GA_OK, ga_survivor_selection(ga, NULL));
  TEST_ASSERT_EQUAL_PTR(old_new,  ga->pop.chromosomes);
  TEST_ASSERT_EQUAL_PTR(old_chr,  ga->pop.new_gen);
  TEST_ASSERT_EQUAL_PTR(old_nfit, ga->pop.fitness_scores);
  TEST_ASSERT_EQUAL_PTR(old_fit,  ga->pop.new_fitness_scores);
}

/* ===================================================================== */
/* 13. ga_update_history                                                 */
/* ===================================================================== */

void test_update_history_null_ga(void) {
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                        ga_update_history(NULL, NULL));
}
void test_update_history_unbound_views(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_update_history(ga, NULL));
}



/* ===================================================================== */
/* 14. ga_run                                                            */
/* ===================================================================== */

static ga_status_t p_step_ok(ga_t *ga, void *user_data) {
  (void)ga;
  mock_ctx_t *ctx = (mock_ctx_t *)user_data;
  TEST_ASSERT_NOT_NULL(ctx);
  ctx->custom_step_calls++;
  return ctx->custom_step_rc;
}
static ga_status_t p_step_fail(ga_t *ga, void *user_data) {
  (void)ga;
  mock_ctx_t *ctx = (mock_ctx_t *)user_data;
  TEST_ASSERT_NOT_NULL(ctx);
  ctx->custom_step_calls++;
  return GA_ERR_PIPELINE_FAILED;
}

void test_run_null_ga(void) {
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                        ga_run(NULL, NULL, 0, 1, NULL));
}
void test_run_null_methods(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  ga->methods.fitness = NULL;
  TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_run(ga, NULL, 0, 1, NULL));
}
void test_run_default_pipeline_one_generation(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  TEST_ASSERT_EQUAL_INT(GA_OK, ga_run(ga, NULL, 0, 1, NULL));
  TEST_ASSERT_EQUAL_size_t(1, g_mock.parent_selection_calls);
  TEST_ASSERT_EQUAL_size_t(1, g_mock.survivor_selection_calls);
  TEST_ASSERT_EQUAL_size_t(1, ga->history.count);
}
void test_run_default_pipeline_multiple_generations(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  TEST_ASSERT_EQUAL_INT(GA_OK, ga_run(ga, NULL, 0, 2, NULL));
  TEST_ASSERT_EQUAL_size_t(2, g_mock.parent_selection_calls);
  TEST_ASSERT_EQUAL_size_t(2, g_mock.survivor_selection_calls);
  TEST_ASSERT_EQUAL_size_t(2, ga->history.count);
}
void test_run_custom_pipeline_full(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  const ga_pipeline_t pipe[] = {
      { .exec = p_step_ok, .ctx = &g_mock },
      { .exec = p_step_ok, .ctx = &g_mock },
  };
  TEST_ASSERT_EQUAL_INT(GA_OK, ga_run(ga, pipe, 2, 3, NULL));
  /* 2 steps × 3 generations = 6 calls */
  TEST_ASSERT_EQUAL_size_t(6, g_mock.custom_step_calls);
  TEST_ASSERT_EQUAL_size_t(3, ga->history.count);
}
void test_run_custom_pipeline_zero_size(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  const ga_pipeline_t pipe[] = {
      { .exec = p_step_ok, .ctx = &g_mock },
  };
  TEST_ASSERT_EQUAL_INT(GA_OK, ga_run(ga, pipe, 0, 2, NULL));
  TEST_ASSERT_EQUAL_size_t(0, g_mock.custom_step_calls);
  TEST_ASSERT_EQUAL_size_t(2, ga->history.count);
}
void test_run_custom_pipeline_fails_at_step(void) {
  ga_t *ga = new_ga(4, 2, 0.5, 0.5);
  const ga_pipeline_t pipe[] = {
      { .exec = p_step_ok,   .ctx = &g_mock },
      { .exec = p_step_fail, .ctx = &g_mock },
      { .exec = p_step_ok,   .ctx = &g_mock },
  };
  TEST_ASSERT_EQUAL_INT(GA_ERR_PIPELINE_FAILED,
                        ga_run(ga, pipe, 3, 1, NULL));
  /* Two steps ran; third never executed (early exit on error). */
  TEST_ASSERT_EQUAL_size_t(2, g_mock.custom_step_calls);
}

/* ===================================================================== */
/*                             RUNNER                                    */
/* ===================================================================== */

int main(void) {
  UNITY_BEGIN();

  RUN_TEST(test_rate_is_valid_negative);
  RUN_TEST(test_rate_is_valid_zero);
  RUN_TEST(test_rate_is_valid_interior);
  RUN_TEST(test_rate_is_valid_one);
  RUN_TEST(test_rate_is_valid_above_one);

  RUN_TEST(test_ch_sizeof_null);
  RUN_TEST(test_ch_sizeof_len0);
  RUN_TEST(test_ch_sizeof_len4);
  RUN_TEST(test_ch_sizeof_len64);

  RUN_TEST(test_get_chromosome_null_pop);
  RUN_TEST(test_get_chromosome_pop_size0);
  RUN_TEST(test_get_chromosome_index_oob);
  RUN_TEST(test_get_chromosome_first);
  RUN_TEST(test_get_chromosome_last);
  RUN_TEST(test_get_chromosome_middle);

  RUN_TEST(test_create_null_methods);
  RUN_TEST(test_create_null_ch_config);
  RUN_TEST(test_create_null_specs);
  RUN_TEST(test_create_null_params);
  RUN_TEST(test_create_null_seed_pool);
  RUN_TEST(test_create_null_ga_out);
  RUN_TEST(test_create_pop_size0);
  RUN_TEST(test_create_invalid_mutation_rate);
  RUN_TEST(test_create_invalid_selection_rate);
  RUN_TEST(test_create_seed_pool_capacity0);
  RUN_TEST(test_create_success);

  RUN_TEST(test_init_null_ga);
  RUN_TEST(test_init_null_init_callback);
  RUN_TEST(test_init_success);
  RUN_TEST(test_init_error_propagates);

  RUN_TEST(test_fitness_null_ga);
  RUN_TEST(test_fitness_null_callback);
  RUN_TEST(test_fitness_all_equal);
  RUN_TEST(test_fitness_increasing_best_index);
  RUN_TEST(test_fitness_negative_values);

  RUN_TEST(test_parent_selection_null_ga);
  RUN_TEST(test_parent_selection_null_callback);
  RUN_TEST(test_parent_selection_success);
  RUN_TEST(test_parent_selection_error_propagates);

  RUN_TEST(test_crossover_null_ga);
  RUN_TEST(test_crossover_null_indices);
  RUN_TEST(test_crossover_size1_no_pairs);
  RUN_TEST(test_crossover_size2_one_pair);
  RUN_TEST(test_crossover_size3_one_pair);
  RUN_TEST(test_crossover_size4_two_pairs);

  RUN_TEST(test_mutation_null_ga);
  RUN_TEST(test_mutation_null_callback);
  RUN_TEST(test_mutation_new_gen_null);
  RUN_TEST(test_mutation_rate_zero);
  RUN_TEST(test_mutation_success);

  RUN_TEST(test_survivor_null_ga);
  RUN_TEST(test_survivor_null_callback);
  RUN_TEST(test_survivor_success);
  RUN_TEST(test_survivor_swaps_buffers);

  RUN_TEST(test_update_history_null_ga);
  RUN_TEST(test_update_history_unbound_views);
 
  RUN_TEST(test_run_null_ga);
  RUN_TEST(test_run_null_methods);
  RUN_TEST(test_run_default_pipeline_one_generation);
  RUN_TEST(test_run_default_pipeline_multiple_generations);
  RUN_TEST(test_run_custom_pipeline_full);
  RUN_TEST(test_run_custom_pipeline_zero_size);
  RUN_TEST(test_run_custom_pipeline_fails_at_step);

  return UNITY_END();
}