/**
 * @file ga_engine.h
 * @brief High-performance, modular, and agnostic Genetic Algorithm (GA) engine core.
 * @details Defines the core structures, polymorphic chromosome configurations, decoupled
 *          evolutionary operator callbacks, and dynamic execution pipelines. It supports
 *          generational transitions via pointer-swapping and tracks evolutionary
 *          performance metrics over time.
 *
 * @defgroup ga_engine Core GA Engine
 * @brief Lifecycle, memory management, evolution pipeline, and history tracking for the GA engine.
 * @{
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
 * - Memory-efficient pointer-swapping strategy during survivor selection.
 * - Comprehensive generational statistics tracking (`min`, `max`, `mean`, `std_dev`).
 * - Decoupled callback architecture for all evolutionary operators and stage contexts.
 *
 * @note Ensure proper resource cleanup using `ga_destroy` to avoid leaks in temporary generation buffers.
 */

#ifndef GA_ENGINE_H
#define GA_ENGINE_H

#include <stdlib.h>
#include <stdbool.h>
#include "gene.h"
#include "chromosome.h"
#include "ga_error.h"
#include "prng.h"

/**
 * @brief Sentinel index indicating that no valid individual index is currently set.
 */
#define GA_INDEX_NOT_VALID SIZE_MAX

/**
 * @typedef ga_rate_t
 * @brief Probability or proportion type typically expressed in `[0.0, 1.0]`.
 */
typedef double ga_rate_t;

/**
 * @brief Checks whether a rate lies within `[0.0, 1.0]`.
 * @param[in] rate Rate value to check.
 * @return `true` if `0.0 <= rate <= 1.0`, `false` otherwise.
 */
bool ga_rate_is_valid(ga_rate_t rate);

/**
 * @brief Computes a pointer to the `index`-th chromosome inside a contiguous population buffer.
 * @param[in] pop       Contiguous array of `pop_size * ch_length` genes.
 * @param[in] pop_size  Number of individuals in `pop`.
 * @param[in] ch_length Number of genes per chromosome.
 * @param[in] index     Zero-based individual index.
 * @return Pointer to the start of chromosome `index`, or `NULL` if `pop` is `NULL` or `index >= pop_size`.
 */
gene_t *ga_get_chromosome(gene_t *pop, size_t pop_size, size_t ch_length, size_t index);

/**
 * @typedef ga_fitness_f
 * @brief Callback evaluating the fitness score of a single chromosome.
 */
typedef double (*ga_fitness_f)(gene_t *chromosome, ch_config_t *ch_config, void *user_data);

/**
 * @typedef ga_crossover_f
 * @brief Callback recombining two parent chromosomes into two offspring chromosomes.
 */
typedef ga_status_t (*ga_crossover_f)(gene_t *parent_a, gene_t *parent_b, gene_t *child_a, gene_t *child_b, ch_config_t *ch_config, void *user_data);

/**
 * @typedef ga_mutation_f
 * @brief Callback mutating an offspring chromosome in place and returning the number of mutated genes.
 */
typedef size_t (*ga_mutation_f)(gene_t *ch, ch_config_t *config, ga_rate_t mutation_rate, void *user_data);

/**
 * @typedef ga_parent_selection_f
 * @brief Callback selecting parent indices from population fitness scores.
 */
typedef ga_status_t (*ga_parent_selection_f)(double *fitness_scores, size_t size, size_t *index_list, size_t *count_ret, void *user_data);

/**
 * @typedef ga_survivor_selection_f
 * @brief Callback constructing the next generation from current population and offspring.
 */
typedef ga_status_t (*ga_survivor_selection_f)(gene_t *pop, double *fitness_scores, size_t pop_size, gene_t *new_gen, size_t new_gen_count, size_t ch_length, void *user_data);

/**
 * @struct ga_methods_t
 * @brief Table of user- or library-supplied operator callbacks used by the GA engine.
 */
typedef struct ga_methods_t {
    ga_fitness_f fitness;                       /**< Fitness evaluation callback. */
    ga_crossover_f crossover;                   /**< Crossover recombination callback. */
    ga_mutation_f mutation;                     /**< Mutation operator callback. */
    ga_parent_selection_f parent_selection;     /**< Parent selection callback. */
    ga_survivor_selection_f survivor_selection; /**< Survivor selection callback. */
} ga_methods_t;

/**
 * @struct ga_params_t
 * @brief Runtime parameters and parent-selection buffer state for the GA run.
 */
typedef struct ga_params_t {
    ga_rate_t mutation_rate;            /**< Per-gene or per-individual mutation rate (depending on operator). */
    ga_rate_t parent_selection_rate;    /**< Fraction of population used to determine parent selection count. */
    size_t parent_selection_size;       /**< Number of selected parent indices currently stored. */
    size_t *parent_selection_indices;   /**< Heap-allocated array of selected parent indices. */
} ga_params_t;

/**
 * @struct ga_population_t
 * @brief Active and next-generation chromosome and fitness buffers.
 */
typedef struct ga_population_t {
    size_t size;                /**< Number of individuals in the population. */
    void* block;
    gene_t *chromosomes;        /**< Contiguous buffer of current generation chromosomes (`size * length` genes). */
    gene_t *new_gen;            /**< Temporary buffer holding generated offspring (`size * length` genes). */
    double *fitness_scores;     /**< Fitness array aligned with `chromosomes` (`size` elements). */
    double *new_fitness_scores; /**< Fitness array aligned with `new_gen` (`size` elements). */
} ga_population_t;

/**
 * @struct ga_history_t
 * @brief Per-generation evolutionary statistics and cumulative counters.
 */
typedef struct ga_history_t {
    size_t capacity;           /**< Allocated capacity across history metric arrays. */
    size_t count;              /**< Number of generations recorded so far. */
    size_t mutation_count;     /**< Cumulative number of mutations applied across generations. */
    size_t best_fitness_index; /**< Index of best individual in the current/last evaluated generation. */
    double *max;               /**< Per-generation maximum fitness values. */
    double *min;               /**< Per-generation minimum fitness values. */
    double *mean;              /**< Per-generation mean fitness values. */
    double *std_dev;           /**< Per-generation population standard deviation values. */
} ga_history_t;

/**
 * @typedef ga_seed_t
 * @brief Seed type used by the engine seed pool and PRNG helpers.
 */
typedef size_t ga_seed_t;

/**
 * @struct ga_seed_pool_t
 * @brief Owned collection of PRNG seeds indexed by `ga_seed_type_t`.
 */
typedef struct ga_seed_pool_t {
    size_t capacity; /**< Number of seeds in `seeds`. */
    ga_seed_t *seeds;  /**< Heap-allocated array of PRNG seeds. */
} ga_seed_pool_t;

/**
 * @struct ga_parent_selection_ctx_t
 * @brief Execution context passed to parent selection callbacks.
 */
typedef struct ga_parent_selection_ctx_t {
    prng_range_u_f prng; /**< Bounded unsigned PRNG function pointer. */
    size_t *seed;        /**< Pointer to the parent selection PRNG seed state. */
    void *user_data;     /**< Optional caller-supplied context pointer. */
} ga_parent_selection_ctx_t;

/**
 * @struct ga_crossover_ctx_t
 * @brief Execution context passed to crossover callbacks.
 */
typedef struct ga_crossover_ctx_t {
    prng_env_t *prng_env; /**< PRNG seed and dispatcher environment for crossover. */
    void *user_data;      /**< Optional caller-supplied context pointer. */
} ga_crossover_ctx_t;

/**
 * @struct ga_mutation_ctx_t
 * @brief Execution context passed to mutation callbacks.
 */
typedef struct ga_mutation_ctx_t {
    prng_range_d_f prng_double; /**< Bounded double PRNG function pointer. */
    prng_env_t *prng_env;       /**< PRNG seed and dispatcher environment for mutation. */
    void *user_data;            /**< Optional caller-supplied context pointer. */
} ga_mutation_ctx_t;

/**
 * @struct ga_run_ctx_t
 * @brief Execution context wrapper for `ga_run` callers.
 */
typedef struct ga_run_ctx_t {
    prng_env_t *prng_env; /**< PRNG seed and dispatcher environment for run-level steps. */
    void *user_data;      /**< Optional caller-supplied context pointer. */
} ga_run_ctx_t;

/**
 * @brief Well-known seed slots within `ga_seed_pool_t`.
 */
typedef enum ga_seed_type_t {
    GA_SEED_INIT = 0,          /**< Seed index for population initialization. */
    GA_SEED_PARENT_SELECTION,  /**< Seed index for parent selection. */
    GA_SEED_CROSSOVER,         /**< Seed index for crossover operators. */
    GA_SEED_MUTATION,          /**< Seed index for mutation operators. */
    GA_SEED_RUN,               /**< Seed index for run-level orchestration. */
    GA_SEED_COUNT              /**< Total number of predefined seed slots. */
} ga_seed_type_t;

/**
 * @struct ga_t
 * @brief Main structure representing a Genetic Algorithm engine instance.
 */
typedef struct ga_t {
    ga_methods_t methods;     /**< Evolutionary operator callback table. */
    ga_params_t params;       /**< Algorithm rates and parent selection state. */
    ch_config_t ch_config;    /**< Chromosome length and per-gene specifications. */
    ga_population_t pop;      /**< Active population and offspring buffers. */
    ga_history_t history;     /**< Recorded generation statistics and counters. */
    ga_seed_pool_t seed_pool; /**< Seed pool for reproducible stage PRNGs. */
} ga_t;

/**
 * @typedef ga_step_f
 * @brief Pipeline stage callback executed on a `ga_t` instance per generation.
 */
typedef ga_status_t (*ga_step_f)(ga_t *ga, void *user_data);

/**
 * @brief Allocates and initializes a new GA engine instance.
 */
ga_status_t ga_create(size_t population_size, const ga_methods_t *methods, 
                      const ch_config_t *ch_config, const ga_params_t *params,
                      const ga_seed_pool_t *seed_pool, ga_t **ga_out);

/**
 * @brief Releases all memory owned by a `ga_t` instance.
 */
void ga_destroy(ga_t *ga);

/**
 * @brief Prints formatted engine configuration and latest generation fitness statistics to `stdout`.
 */
void ga_info(const ga_t *ga);

/**
 * @brief Initializes all chromosomes in the population using `prng_dispatcher` and `seed`.
 */
ga_status_t ga_init(ga_t *ga, size_t *seed, prng_dispatcher_f prng_dispatcher);

/**
 * @brief Evaluates fitness across all individuals in the current population.
 */
ga_status_t ga_fitness(ga_t *ga, void *user_data);

/**
 * @brief Selects parent indices into `params.parent_selection_indices`.
 */
ga_status_t ga_parent_selection(ga_t *ga, void *user_data);

/**
 * @brief Generates offspring into `pop.new_gen` and evaluates `pop.new_fitness_scores`.
 */
ga_status_t ga_crossover(ga_t *ga, void *user_data);

/**
 * @brief Applies mutation to offspring in `pop.new_gen` and updates `history.mutation_count`.
 */
ga_status_t ga_mutation(ga_t *ga, void *user_data);

/**
 * @brief Runs survivor selection and swaps `new_gen` / `new_fitness_scores` into the active population.
 */
ga_status_t ga_survivor_selection(ga_t *ga, void *user_data);

/**
 * @brief Computes and appends summary fitness statistics for the current generation to `history`.
 */
ga_status_t ga_update_history(ga_t *ga, void *user_data);

/**
 * @brief Executes `pipeline` (or `GA_PIPELINE_DEFAULT` if `NULL`) for `generations` iterations.
 */
ga_status_t ga_run(ga_t *ga, const ga_step_f *pipeline, size_t generations, void *user_data);

/**
 * @brief Default `NULL`-terminated sequence of pipeline steps run each generation.
 */
extern const ga_step_f GA_PIPELINE_DEFAULT[];

/** @} */

#endif // GA_ENGINE_H