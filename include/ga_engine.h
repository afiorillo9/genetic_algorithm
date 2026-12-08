/**
 * @file ga_engine.h
 * @brief High-performance, modular, and agnostic Genetic Algorithm (GA) engine
 * core.
 * @details Defines the core structures, polymorphic chromosome configurations,
 * decoupled evolutionary operator callbacks, and dynamic execution pipelines.
 * It supports generational transitions via pointer-swapping and tracks
 * evolutionary performance metrics over time.
 *
 * @defgroup ga_engine Core GA Engine
 * @brief Lifecycle, memory management, evolution pipeline, and history tracking
 * for the GA engine.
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
 * - Comprehensive generational statistics tracking (`min`, `max`, `mean`,
 * `std_dev`).
 * - Decoupled callback architecture for all evolutionary operators and stage
 * contexts.
 *
 * @note Ensure proper resource cleanup using `ga_destroy` to avoid leaks in
 * temporary generation buffers.
 */

#ifndef GA_ENGINE_H
#define GA_ENGINE_H

#include <stdbool.h>
#include <stdlib.h>

#include "chromosome.h"
#include "ga_error.h"
#include "gene.h"
#include "prng.h"

/**
 * @brief Sentinel index indicating that no valid individual index is currently
 * set.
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
 * @brief Computes a pointer to the `index`-th chromosome inside a contiguous
 * population buffer.
 * @param[in] pop       Contiguous array of `pop_size * ch_length` genes.
 * @param[in] pop_size  Number of individuals in `pop`.
 * @param[in] ch_length Number of genes per chromosome.
 * @param[in] index     Zero-based individual index.
 * @return Pointer to the start of chromosome `index`, or `NULL` if `pop` is
 * `NULL` or `index >= pop_size`.
 */
gene_t* ga_get_chromosome(gene_t* pop, size_t pop_size, size_t ch_length,
                          size_t index);

/**
 * @typedef ga_init_f
 * @brief Callback initializing a single chromosome's genes.
 */
typedef ga_status_t (*ga_init_f)(gene_t* chromosome, ch_config_t* ch_config,
                                 void* user_data);

/**
 * @typedef ga_fitness_f
 * @brief Callback evaluating the fitness score of a single chromosome.
 */
typedef double (*ga_fitness_f)(gene_t* chromosome, ch_config_t* ch_config,
                               void* user_data);

/**
 * @typedef ga_crossover_f
 * @brief Callback recombining two parent chromosomes into two offspring
 * chromosomes.
 */
typedef ga_status_t (*ga_crossover_f)(gene_t* parent_a, gene_t* parent_b,
                                      gene_t* child_a, gene_t* child_b,
                                      ch_config_t* ch_config, void* user_data);

/**
 * @typedef ga_mutation_f
 * @brief Callback mutating an offspring chromosome in place and returning the
 * number of mutated genes.
 */
typedef ga_status_t (*ga_mutation_f)(gene_t* ch, ch_config_t* config,
                                     ga_rate_t mutation_rate,
                                     size_t* mutation_count, void* user_data);

/**
 * @typedef ga_parent_selection_f
 * @brief Callback selecting parent indices from population fitness scores.
 */
typedef ga_status_t (*ga_parent_selection_f)(double* fitness_scores,
                                             size_t size, size_t* index_list,
                                             size_t* count_ret,
                                             void* user_data);

/**
 * @typedef ga_survivor_selection_f
 * @brief Callback constructing the next generation from current population and
 * offspring.
 */
typedef ga_status_t (*ga_survivor_selection_f)(
    gene_t* pop, double* fitness_scores, size_t pop_size, gene_t* new_gen,
    size_t new_gen_count, size_t ch_length, void* user_data);

/**
 * @struct ga_methods_t
 * @brief Table of user- or library-supplied operator callbacks used by the GA
 * engine.
 */
typedef struct ga_methods_t {
    ga_init_f init;           /**< Chromosome initialization callback. */
    ga_fitness_f fitness;     /**< Fitness evaluation callback. */
    ga_crossover_f crossover; /**< Crossover recombination callback. */
    ga_mutation_f mutation;   /**< Mutation operator callback. */
    ga_parent_selection_f parent_selection; /**< Parent selection callback. */
    ga_survivor_selection_f
        survivor_selection; /**< Survivor selection callback. */
} ga_methods_t;

/**
 * @struct ga_params_t
 * @brief Runtime parameters and parent-selection buffer state for the GA run.
 */
typedef struct ga_params_t {
    ga_rate_t mutation_rate; /**< Per-gene or per-individual mutation rate
                                (depending on operator). */
    ga_rate_t parent_selection_rate;  /**< Fraction of population used to
                                         determine  parent selection count. */
    size_t parent_selection_size;     /**< Number of selected parent indices
                                         currently     stored. */
    size_t* parent_selection_indices; /**< Heap-allocated array of selected
                                         parent indices. */
} ga_params_t;

/**
 * @struct ga_population_t
 * @brief Active and next-generation chromosome and fitness buffers.
 */
typedef struct ga_population_t {
    size_t size; /**< Number of individuals in the population. */
    void* block; /**< Single contiguous heap arena backing chromosomes,
                    `new_gen`, and fitness arrays. */
    gene_t*
        chromosomes; /**< Contiguous buffer of current generation chromosomes
                        (`size * length` genes). */
    gene_t* new_gen; /**< Temporary buffer holding generated offspring (`size *
                        length` genes). */
    double* fitness_scores;     /**< Fitness array aligned with `chromosomes`
                                   (`size`     elements). */
    double* new_fitness_scores; /**< Fitness array aligned with `new_gen`
                                   (`size` elements). */
} ga_population_t;

/** @brief Number of parallel metric series stored in ::ga_history_t (`max`,
 * `min`, `mean`, `std_dev`). */
#define GA_HISTORY_METRICS_COUNT 4U

/**
 * @struct ga_history_t
 * @brief Per-generation evolutionary statistics and cumulative counters.
 */
typedef struct ga_history_t {
    size_t capacity; /**< Allocated capacity across history metric arrays. */
    size_t count;    /**< Number of generations recorded so far. */
    size_t mutation_count; /**< Cumulative number of mutations applied across
                              generations. */
    size_t best_fitness_index; /**< Index of best individual in the current/last
                                  evaluated generation. */
    double* block; /**< Contiguous heap buffer partitioned into the four metric
                      series. */
    double* max;   /**< Per-generation maximum fitness values. */
    double* min;   /**< Per-generation minimum fitness values. */
    double* mean;  /**< Per-generation mean fitness values. */
    double*
        std_dev; /**< Per-generation population standard deviation values. */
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
    size_t capacity;  /**< Number of seeds in `seeds`. */
    ga_seed_t* seeds; /**< Heap-allocated array of PRNG seeds. */
} ga_seed_pool_t;

/**
 * @struct ga_operator_ctx_t
 * @brief Aggregate table of per-operator context pointers for a GA run.
 */
typedef struct ga_operator_ctx_t {
    void* fitnss_ctx;           /**< Optional context for fitness evaluation. */
    void* parent_selection_ctx; /**< Optional context for parent selection. */
    void* crossover_ctx;        /**< Optional context for crossover. */
    void* mutation_ctx;         /**< Optional context for mutation. */
    void*
        survivor_selection_ctx; /**< Optional context for survivor selection. */
} ga_operator_ctx_t;

/**
 * @struct ga_run_ctx_t
 * @brief Execution context wrapper for `ga_run` callers.
 */
typedef struct ga_run_ctx_t {
    ga_operator_ctx_t*
        operator_ctx; /**< Optional table of per-operator execution contexts. */
    void* user_data;  /**< Optional caller-supplied context pointer. */
} ga_run_ctx_t;

/**
 * @brief Well-known seed slots within `ga_seed_pool_t`.
 */
typedef enum ga_seed_type_t {
    GA_SEED_INIT = 0,         /**< Seed index for population initialization. */
    GA_SEED_PARENT_SELECTION, /**< Seed index for parent selection. */
    GA_SEED_CROSSOVER,        /**< Seed index for crossover operators. */
    GA_SEED_MUTATION,         /**< Seed index for mutation operators. */
    GA_SEED_SURVIVOR_SELECTION, /**< Seed index for survivor selection
                                 * operators.
                                 */
    GA_SEED_RUN,                /**< Seed index for run-level orchestration. */
    GA_SEED_COUNT               /**< Total number of predefined seed slots. */
} ga_seed_type_t;

/**
 * @struct ga_t
 * @brief Main structure representing a Genetic Algorithm engine instance.
 */
typedef struct ga_t {
    ga_methods_t methods; /**< Evolutionary operator callback table. */
    ga_params_t params;   /**< Algorithm rates and parent selection state. */
    ch_config_t
        ch_config;        /**< Chromosome length and per-gene specifications. */
    ga_population_t pop;  /**< Active population and offspring buffers. */
    ga_history_t history; /**< Recorded generation statistics and counters. */
    ga_seed_pool_t seed_pool; /**< Seed pool for reproducible stage PRNGs. */
} ga_t;

/**
 * @typedef ga_step_f
 * @brief Pipeline stage callback executed on a `ga_t` instance per generation.
 */
typedef ga_status_t (*ga_step_f)(ga_t* ga, void* user_data);

/**
 * @struct ga_pipeline_t
 * @brief A single pipeline stage pairing a step callback with its stage
 * context.
 */
typedef struct ga_pipeline_t {
    ga_step_f exec; /**< Pipeline stage callback to execute. */
    void* ctx;      /**< Context pointer passed as `user_data` to `exec`. */
} ga_pipeline_t;

/**
 * @brief Allocates and initializes a new GA engine instance.
 * @details Validates arguments, allocates a `ga_t` handle, deep-copies
 * operator callbacks (`methods`), parameters (`params`), chromosome layout
 * (`ch_config`), and seed pool (`seed_pool`), and allocates the contiguous
 * double-buffered population arena. Rolls back all partial allocations via
 * ::ga_destroy and sets `*ga_out = NULL` on failure.
 *
 * @param[in]  population_size Number of individuals in the population (`> 0`).
 * @param[in]  methods         Pointer to operator callback table.
 * @param[in]  ch_config       Pointer to chromosome layout and gene specs.
 * @param[in]  params          Pointer to algorithm rates (`[0.0, 1.0]`).
 * @param[in]  seed_pool       Pointer to PRNG seed pool (`capacity > 0`).
 * @param[out] ga_out          Receives the newly allocated ::ga_t handle.
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if any required pointer argument is `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if sizes/capacities are `0` or rates are out
 * of `[0.0, 1.0]`.
 * @retval ::GA_ERR_ALLOCATION_FAILED if heap allocation fails.
 * @retval ::GA_ERR_OVERFLOW if population buffer size computation overflows
 * `SIZE_MAX`.
 * @see ga_destroy, ga_init, ga_run
 */
ga_status_t ga_create(size_t population_size, const ga_methods_t* methods,
                      const ch_config_t* ch_config, const ga_params_t* params,
                      const ga_seed_pool_t* seed_pool, ga_t** ga_out);

/**
 * @brief Releases all memory owned by a `ga_t` instance.
 * @param[in,out] ga Engine handle to destroy (safe if `NULL`).
 */
void ga_destroy(ga_t* ga);

/**
 * @brief Prints formatted engine configuration and latest generation fitness
 * statistics to `stdout`.
 * @param[in] ga Read-only pointer to the GA engine instance.
 */
void ga_info(const ga_t* ga);

/**
 * @brief Initializes all chromosomes in the population and evaluates initial
 * fitness.
 * @details Invokes `methods.init` on each individual with `user_data` (a
 * ::ga_init_ctx_t pointer) and then calls ::ga_fitness with
 * `((ga_init_ctx_t *)user_data)->user_data`.
 * @param[in,out] ga        GA engine instance.
 * @param[in]     user_data Pointer to ::ga_init_ctx_t (must be non-`NULL`).
 * @return ::GA_OK on success, ::GA_ERR_NULL_POINTER if `ga` or `methods.init`
 *         is `NULL`, or any error returned by `methods.init` or ::ga_fitness.
 */
ga_status_t ga_init(ga_t* ga, void* user_data);

/**
 * @brief Evaluates fitness across all individuals in the current population and
 * updates `history.best_fitness_index`.
 * @param[in,out] ga        GA engine instance.
 * @param[in]     user_data Optional problem-specific context forwarded to
 * `methods.fitness`.
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if `ga`, `methods.fitness`, or a chromosome
 * pointer is `NULL`.
 */
ga_status_t ga_fitness(ga_t* ga, void* user_data);

/**
 * @brief Selects parent indices into `params.parent_selection_indices`.
 * @details Invokes `methods.parent_selection` and updates
 * `ga->params.parent_selection_size` with the selected count.
 * @param[in,out] ga        GA engine instance.
 * @param[in]     user_data Optional context forwarded to
 * `methods.parent_selection`.
 * @return ::GA_OK on success, ::GA_ERR_NULL_POINTER if required pointers are
 * `NULL`,
 *         ::GA_ERR_INVALID_PARAM if `parent_selection_size < 2`, or the status
 *         returned by `methods.parent_selection`.
 */
ga_status_t ga_parent_selection(ga_t* ga, void* user_data);

/**
 * @brief Generates offspring pairs into `pop.new_gen` via `methods.crossover`.
 * @details Pairs consecutive selected parent indices `(i, i + 1)` from
 * `params.parent_selection_indices` and writes offspring into the pre-allocated
 * `pop.new_gen` buffer.
 * @param[in,out] ga        GA engine instance.
 * @param[in]     user_data Optional context forwarded to `methods.crossover`.
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if `ga`, `parent_selection_indices`,
 *         `methods.crossover`, or `methods.fitness` is `NULL`, or if
 *         `parent_selection_size == 0`.
 */
ga_status_t ga_crossover(ga_t* ga, void* user_data);

/**
 * @brief Applies mutation to offspring in `pop.new_gen` and accumulates
 * `history.mutation_count`.
 * @param[in,out] ga        GA engine instance.
 * @param[in]     user_data Optional context forwarded to `methods.mutation`.
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if `ga` or `methods.mutation` is `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if `parent_selection_size == 0`, `new_gen` is
 *         `NULL`, or `mutation_rate` is outside `[0.0, 1.0]`.
 */
ga_status_t ga_mutation(ga_t* ga, void* user_data);

/**
 * @brief Runs survivor selection and swaps `new_gen` / `new_fitness_scores`
 * into the active population in O(1).
 * @param[in,out] ga        GA engine instance.
 * @param[in]     user_data Optional context forwarded to
 * `methods.survivor_selection`.
 * @return ::GA_OK on success, ::GA_ERR_NULL_POINTER, ::GA_ERR_INVALID_PARAM,
 *         or the status returned by `methods.survivor_selection`.
 */
ga_status_t ga_survivor_selection(ga_t* ga, void* user_data);

/**
 * @brief Computes and appends summary fitness statistics (`mean`, `std_dev`,
 * `min`, `max`, and `best_fitness_index`) for the current generation to
 * `history`.
 * @param[in,out] ga        GA engine instance with pre-allocated history
 * capacity.
 * @param[in]     user_data Unused.
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if `ga`, `fitness_scores`, or history metric
 *         arrays are `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if `pop.size == 0`.
 * @retval ::GA_ERR_OUT_OF_BOUNDS if `history.count >= history.capacity`.
 */
ga_status_t ga_update_history(ga_t* ga, void* user_data);

/**
 * @brief Executes `pipeline` (or `GA_PIPELINE_DEFAULT` if `NULL`) for
 * `generations` iterations.
 * @details Grows history storage by `generations`, executes each stage in
 * `pipeline` (or the 5-step `GA_PIPELINE_DEFAULT`), and appends generation
 * statistics via ::ga_update_history.
 * @param[in,out] ga            Initialized GA engine instance.
 * @param[in]     pipeline      Array of `pipeline_size` ::ga_pipeline_t steps,
 *                              or `NULL` to use `GA_PIPELINE_DEFAULT`.
 * @param[in]     pipeline_size Number of steps in `pipeline` (ignored when
 *                              `pipeline` is `NULL`).
 * @param[in]     generations   Number of generations to execute.
 * @param[in]     user_data     Context pointer forwarded to
 * ::ga_update_history.
 * @return ::GA_OK on success, or the first non-`GA_OK` status encountered.
 * @see ga_create, GA_PIPELINE_DEFAULT, ga_update_history
 */
ga_status_t ga_run(ga_t* ga, const ga_pipeline_t* pipeline,
                   size_t pipeline_size, size_t generations, void* user_data);

/**
 * @brief Default 5-stage pipeline executed per generation by ::ga_run when
 * `pipeline` is `NULL` (`parent_selection` → `crossover` → `mutation` →
 * `survivor_selection` → `fitness`).
 */
extern const ga_pipeline_t GA_PIPELINE_DEFAULT[];

/** @} */

#endif  // GA_ENGINE_H