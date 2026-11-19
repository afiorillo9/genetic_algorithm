/**
 * @file ga_engine.h
 * @brief High-performance, modular, and agnostic Genetic Algorithm (GA) engine core.
 * @details Defines the core structures, polymorphic chromosome configurations, decoupled 
 *          evolutionary operator callbacks, and dynamic execution pipelines. It supports 
 *          O(1) generational transitions via pointer-swapping and tracks evolutionary 
 *          performance metrics over time.
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.2.0
 * @date 2026-11-08
 * @last_modified 2026-11-11
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Agnostic orchestration engine with customizable function-pointer pipelines.
 * - Support for heterogeneous chromosomes stored in contiguous gene buffers.
 * - O(1) memory-efficient pointer-swapping strategy for survivor selection.
 * - Comprehensive generational statistics tracking (min, max, mean, std dev).
 * - Decoupled, stateless callback architecture for all evolutionary operators.
 *
 * @note Ensure proper resource cleanup using ga_destroy to avoid leaks in temporal generation buffers.
 */

#ifndef GA_ENGINE_H
#define GA_ENGINE_H

#include <stdlib.h>
#include <stdbool.h>
#include "gene.h"
#include "chromosome.h"
#include "ga_error.h"
#include "prng.h"

#define GA_INDEX_NOT_VALID SIZE_MAX

typedef double ga_rate_t;
bool ga_rate_is_valid(ga_rate_t rate);

gene_t *ga_get_chromosome(gene_t *pop, size_t pop_size, size_t ch_length, size_t index);

typedef double (*ga_fitness_f)(gene_t *chromosome, ch_config_t *ch_config, void *user_data);
typedef ga_status_t (*ga_crossover_f)(gene_t *parent_a, gene_t *parent_b, gene_t *child_a, gene_t *child_b, ch_config_t *ch_config, void *user_data);
typedef size_t (*ga_mutation_f)(gene_t *ch, ch_config_t *config, ga_rate_t mutation_rate, void *user_data);
typedef ga_status_t (*ga_parent_selection_f)(double *fitness_scores, size_t size, size_t *index_list, size_t *count_ret, void *user_data);
typedef ga_status_t (*ga_survivor_selection_f)(gene_t *pop, double *fitness_scores, size_t pop_size, gene_t *new_gen, size_t new_gen_count, size_t ch_length, void *user_data);

typedef struct ga_methods_t {
    ga_fitness_f fitness;
    ga_crossover_f crossover;
    ga_mutation_f mutation;
    ga_parent_selection_f parent_selection;
    ga_survivor_selection_f survivor_selection;
} ga_methods_t;

typedef struct ga_params_t {
    ga_rate_t mutation_rate;
    ga_rate_t parent_selection_rate;
    size_t parent_selection_size;
    size_t *parent_selection_indices;
} ga_params_t;

typedef struct ga_population_t {
    size_t size;
    gene_t *chromosomes;
    gene_t *new_gen;
    double *fitness_scores;
    double *new_fitness_scores;
} ga_population_t;

typedef struct ga_history_t {
    size_t capacity;
    size_t count;
    size_t mutation_count;
    size_t best_fitness_index;
    double *max;
    double *min;
    double *mean;
    double *std_dev;
} ga_history_t;

typedef size_t ga_seed_t;

typedef struct ga_seed_pool_t {
    size_t capacity;
    ga_seed_t *seeds;
} ga_seed_pool_t;

typedef struct ga_parent_selection_ctx_t {
    prng_range_u_f prng;
    size_t *seed;
    void *user_data;
} ga_parent_selection_ctx_t;

typedef struct ga_crossover_ctx_t {
    prng_env_t *prng_env;
    void *user_data;
} ga_crossover_ctx_t;

typedef struct ga_mutation_ctx_t {
    prng_range_d_f prng_double;
    prng_env_t *prng_env;
    void *user_data;
} ga_mutation_ctx_t;

typedef struct ga_run_ctx_t {
    prng_env_t *prng_env;
    void *user_data;
} ga_run_ctx_t;

typedef enum ga_seed_type_t {
    GA_SEED_INIT = 0,
    GA_SEED_PARENT_SELECTION,
    GA_SEED_CROSSOVER,
    GA_SEED_MUTATION,
    GA_SEED_RUN,
    GA_SEED_COUNT
} ga_seed_type_t;

/**
 * @struct ga_t
 * @brief Main opaque-style structure representing the Genetic Algorithm engine instance.
 */
typedef struct ga_t {
    ga_methods_t methods;
    ga_params_t params;
    ch_config_t ch_config;
    ga_population_t pop;
    ga_history_t history;
    ga_seed_pool_t seed_pool; // TODO
} ga_t;

typedef ga_status_t (*ga_step_f)(ga_t *ga, void *user_data);

ga_status_t ga_create(size_t population_size, const ga_methods_t *methods, 
                      const ch_config_t *ch_config, const ga_params_t *params,
                      const ga_seed_pool_t *seed_pool, ga_t **ga_out);

void ga_destroy(ga_t *ga);
void ga_info(const ga_t *ga);

ga_status_t ga_init(ga_t *ga, size_t *seed, prng_dispatcher_f prng_dispatcher);
ga_status_t ga_fitness(ga_t *ga, void *user_data);
ga_status_t ga_parent_selection(ga_t *ga, void *user_data);
ga_status_t ga_crossover(ga_t *ga, void *user_data);
ga_status_t ga_mutation(ga_t *ga, void *user_data);
ga_status_t ga_survivor_selection(ga_t *ga, void *user_data);
ga_status_t ga_update_history(ga_t *ga, void *user_data);
ga_status_t ga_run(ga_t *ga, const ga_step_f *pipeline, size_t generations, void *user_data);

extern const ga_step_f GA_PIPELINE_DEFAULT[];

#endif // GA_ENGINE_H