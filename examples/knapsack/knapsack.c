/**
 * @file knapsack.c
 * @brief 0/1 Knapsack problem solved with a Genetic Algorithm and compared against Brute Force.
 * @details Models a 24-item capacity-constrained knapsack problem using a 24-bit boolean
 *          chromosome with linear excess-weight penalty, running a 10-generation GA pipeline
 *          and benchmarking execution time against an exhaustive bitmask search.
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.1.0
 * @date 26-11-20
 * @last_modified 26-11-26
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - 24-gene GENE_BOOL chromosome encoding item selection with capacity penalty fitness
 * - Configurable GA pipeline (tournament-3 selection, single-point crossover, URR mutation, tournament survivor selection)
 * - Exhaustive brute-force solver and monotonic clock timing comparison between GA and brute force
 *
 * @note Uses a fixed 24-item weight/value dataset with capacity 15.0 and penalty_per_unit 10.0.
 */

#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include "ga_crossover.h"
#include "ga_engine.h"
#include "ga_init.h"
#include "ga_mutation.h"
#include "ga_parent_selection.h"
#include "ga_survivor_selection.h"

#define KNAPSACK_ITEMS 24

typedef struct {
  const double *weights;
  const double *values;
  size_t count;
  double capacity;
  double penalty_per_unit;
} knapsack_problem_t;

static const double weights[KNAPSACK_ITEMS] = {
    2.0, 3.0, 4.0, 5.0, 1.0, 6.0, 2.5, 3.5, 2.0, 3.0, 4.0, 5.0,
    1.0, 6.0, 2.5, 3.5, 2.0, 3.0, 4.0, 5.0, 1.0, 6.0, 2.5, 3.5};
static const double values[KNAPSACK_ITEMS] = {
    6.0, 10.0, 12.0, 15.0, 4.0, 14.0, 7.0,  9.0,  6.0, 10.0, 12.0, 15.0,
    4.0, 14.0, 7.0,  9.0,  6.0, 10.0, 12.0, 15.0, 4.0, 14.0, 7.0,  9.0};

knapsack_problem_t knapsack_problem = {.weights = weights,
                                       .values = values,
                                       .count = KNAPSACK_ITEMS,
                                       .capacity = 15.0,
                                       .penalty_per_unit = 10.0};

double knapsack_fitness(gene_t *chromosome, ch_config_t *ch_config,
                        void *user_data) {
  const knapsack_problem_t *prob = (user_data != NULL)
                                       ? (const knapsack_problem_t *)user_data
                                       : &knapsack_problem;
  if (chromosome == NULL || ch_config == NULL || prob == NULL) {
    return -1e9;
  }

  double total_weight = 0.0;
  double total_value = 0.0;

  for (size_t i = 0; i < prob->count && i < ch_config->length; i++) {
    double selected = gene_to_double(chromosome[i], ch_config->specs[i].type);
    if (selected != 0.0) {
      total_weight += prob->weights[i];
      total_value += prob->values[i];
    }
  }

  if (total_weight <= prob->capacity) {
    return total_value;
  }

  double excess = total_weight - prob->capacity;
  return total_value - prob->penalty_per_unit * excess;
}

//=======================================================================================

ga_methods_t methods = {.init = init_random,
                        .fitness = knapsack_fitness,
                        .parent_selection = ga_parent_selection_tournament_3,
                        .crossover = ga_crossover_single_point,
                        .mutation = ga_mutation_urr,
                        .survivor_selection = ga_survivor_selection_tournament};

gene_specs_t ch_specs[KNAPSACK_ITEMS] = {
    GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL,
    GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL,
    GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL,
    GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL};

ch_config_t config = {.length = KNAPSACK_ITEMS, .specs = ch_specs};

ga_params_t params = {
    .mutation_rate = 0.01,
    .parent_selection_rate = 0.5,
    .parent_selection_size = 0,
    .parent_selection_indices = NULL,
};

ga_seed_t seeds[GA_SEED_COUNT] = {12345, 34567, 45678, 56789, 23456};
ga_seed_pool_t seed_pool = {.capacity = GA_SEED_COUNT, .seeds = seeds};

ga_pipeline_t pipeline[] = {{ga_parent_selection, NULL},
                            {ga_crossover, NULL},
                            {ga_mutation, NULL},
                            {ga_survivor_selection, NULL},
                            {ga_fitness, &knapsack_problem}};
//========================================================================================

// brute force ga_operator_context_t
typedef struct knapsack_bf_result_t {
  double best_value;
  double best_weight;
  uint64_t best_mask;
  uint64_t evaluated_states;
} knapsack_bf_result_t;

static double elapsed_ms(const struct timespec *start,
                         const struct timespec *end) {
  double sec = (double)(end->tv_sec - start->tv_sec);
  double nsec = (double)(end->tv_nsec - start->tv_nsec);
  return sec * 1000.0 + nsec / 1e6;
}

static knapsack_bf_result_t knapsack_bruteforce(
    const knapsack_problem_t *prob) {
  knapsack_bf_result_t res = {.best_value = 0.0,
                              .best_weight = 0.0,
                              .best_mask = 0ULL,
                              .evaluated_states = 0ULL};

  if (prob == NULL || prob->weights == NULL || prob->values == NULL ||
      prob->count == 0 || prob->count >= 64) {
    return res;
  }

  uint64_t total_states = 1ULL << prob->count;
  res.evaluated_states = total_states;

  for (uint64_t mask = 0ULL; mask < total_states; mask++) {
    double total_weight = 0.0;
    double total_value = 0.0;

    for (size_t i = 0; i < prob->count; i++) {
      if ((mask >> i) & 1ULL) {
        total_weight += prob->weights[i];
        total_value += prob->values[i];
      }
    }

    if (total_weight <= prob->capacity && total_value > res.best_value) {
      res.best_value = total_value;
      res.best_weight = total_weight;
      res.best_mask = mask;
    }
  }

  return res;
}

//============================================================================

int main(void) {
  struct timespec ga_start, ga_end;
  struct timespec run_start, run_end;
  struct timespec bf_start, bf_end;
  ga_t *ga = NULL;
  ga_status_t status = GA_OK;
  srand((unsigned int)time(NULL));
  clock_gettime(CLOCK_MONOTONIC, &ga_start);
  if ((status = ga_create(500, &methods, &config, &params, &seed_pool, &ga)) !=
      GA_OK) {
    fprintf(stderr, "\n %s", ga_strerror(status));
    return 1;
  }

  ga_init_ctx_t init_ctx = {.dispatcher = NULL,
                            .prng_range = NULL,
                            .seed_ptr = &seeds[GA_SEED_INIT],
                            .user_data = &knapsack_problem};

  ga_init(ga, &init_ctx);

  size_t pipeline_size = sizeof(pipeline) / sizeof(pipeline[0]);
  clock_gettime(CLOCK_MONOTONIC, &run_start);
  if ((status = ga_run(ga, pipeline, pipeline_size, 10, NULL)) != GA_OK) {
    fprintf(stderr, "\n %s", ga_strerror(status));
    ga_destroy(ga);
    return 1;
  }
  clock_gettime(CLOCK_MONOTONIC, &run_end);

  ga_info(ga);
  ga_destroy(ga);
  clock_gettime(CLOCK_MONOTONIC, &ga_end);

  clock_gettime(CLOCK_MONOTONIC, &bf_start);
  knapsack_bf_result_t bf = knapsack_bruteforce(&knapsack_problem);
  clock_gettime(CLOCK_MONOTONIC, &bf_end);

  double ga_total_ms = elapsed_ms(&ga_start, &ga_end);
  double ga_run_ms = elapsed_ms(&run_start, &run_end);
  double bf_ms = elapsed_ms(&bf_start, &bf_end);

  printf("=== Knapsack results (objects: %zu, capacity: %.1f) ===\n",
         knapsack_problem.count, knapsack_problem.capacity);
  printf("GA total time   : %.4f ms (create + init + run + destroy)\n",
         ga_total_ms);
  printf("GA run time     : %.4f ms\n", ga_run_ms);
  printf("Brute Force     : %.4f ms\n", bf_ms);
  printf("\n");
  printf("Brute force val : %.4f (weight: %.2f / %.2f)\n", bf.best_value,
         bf.best_weight, knapsack_problem.capacity);

  return EXIT_SUCCESS;
}