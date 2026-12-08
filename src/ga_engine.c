/**
 * @file ga_engine.c
 * @brief Implementation of Genetic Algorithm (GA) lifecycle, memory management,
 * pipeline steps, and diagnostics.
 * @details Provides concrete implementations for genetic algorithm engine
 * management, including safe dynamic allocation and transactional cleanup
 * (`ga_create`, `ga_destroy`), sub-component destructors for configurations,
 * populations, parameters, seed pools, and history, core pipeline step runners
 * (`ga_init`, `ga_fitness`, `ga_parent_selection`, `ga_crossover`,
 *          `ga_mutation`, `ga_survivor_selection`), history tracking
 * (`ga_history_grow`, `ga_update_history`), main execution loop (`ga_run`), and
 * formatted diagnostic output (`ga_info`).
 *
 * @ingroup ga_engine
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.2.0
 * @date 2026-11-08
 * @last_modified 2026-12-01
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Robust GA Engine Instantiation (`ga_create`): Safe allocation with
 * transactional cleanup.
 * - Modular Memory Deallocation: Dedicated destructors for configs,
 * populations, parameters, seeds, and history.
 * - Composable Step Pipeline (`GA_PIPELINE_DEFAULT` / `ga_run`): Modular
 * execution of fitness, selection, crossover, mutation, and survival.
 * - Diagnostic Overview (`ga_info`): Formatted stdout reporting of population
 * status and generation fitness statistics.
 *
 * @note Relies on core module components (`gene.h`, `ga_engine.h`, `prng.h`)
 * for genomic and PRNG structures.
 */

#include "ga_engine.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "ga_crossover.h"
#include "ga_init.h"
#include "ga_utility.h"
#include "prng.h"

/* Checks whether a rate is within [0.0, 1.0]. */
bool ga_rate_is_valid(ga_rate_t rate) { return (0.0 <= rate && rate <= 1.0); }

/* Computes the total byte size of a chromosome configuration including specs.
 */
size_t ch_sizeof(const ch_config_t* ch_config) {
    if (ch_config == NULL) return 0;
    return sizeof(ch_config_t) + (ch_config->length * sizeof(gene_specs_t));
}

/* Returns a pointer to a specific chromosome inside a flat population buffer.
 */
gene_t* ga_get_chromosome(gene_t* pop, size_t pop_size, size_t ch_length,
                          size_t index) {
    if (pop == NULL || index >= pop_size) return NULL;
    size_t pos = index * ch_length;
    return &pop[pos];
}

/* Releases resources owned by a chromosome configuration and resets specs to
 * NULL. */
void ga_config_destroy(ch_config_t* ch_config) {
    if (ch_config != NULL) {
        ga_free(ch_config->specs);
        ch_config->specs = NULL;
    }
}

/* Releases all dynamic buffers owned by a population structure. */
void ga_population_destroy(ga_population_t* pop) {
    if (pop != NULL) {
        ga_free(pop->block);
        pop->fitness_scores = NULL;
        pop->chromosomes = NULL;
        pop->new_gen = NULL;
        pop->new_fitness_scores = NULL;
        pop->block = NULL;
    }
}

/* Releases the statistical history block and resets block to NULL. */
void ga_history_destroy(ga_history_t* history) {
    if (history != NULL) {
        ga_free(history->block);
        history->block = NULL;
    }
}

/* Releases parent selection index buffers and resets GA parameter fields. */
void ga_params_destroy(ga_params_t* params) {
    if (params != NULL) {
        ga_free(params->parent_selection_indices);
        params->mutation_rate = 0.0;
        params->parent_selection_rate = 0.0;
        params->parent_selection_size = 0;
        params->parent_selection_indices = NULL;
    }
}

/* Releases the seed array inside a seed pool and resets capacity and pointer.
 */
void ga_seed_pool_destroy(ga_seed_pool_t* seed_pool) {
    if (seed_pool != NULL) {
        ga_free(seed_pool->seeds);
        seed_pool->capacity = 0;
        seed_pool->seeds = NULL;
    }
}

ga_status_t ga_validate_create_args(size_t population_size,
                                    const ga_methods_t* methods,
                                    const ch_config_t* ch_config,
                                    const ga_params_t* params,
                                    const ga_seed_pool_t* seed_pool,
                                    ga_t** ga_out) {
    if (methods == NULL || ch_config == NULL || ch_config->specs == NULL ||
        params == NULL || seed_pool == NULL || seed_pool->seeds == NULL ||
        ga_out == NULL) {
        return GA_ERR_NULL_POINTER;
    }

    if (population_size == 0 || ch_config->length == 0 ||
        seed_pool->capacity == 0)
        return GA_ERR_INVALID_PARAM;
    if (!(params->mutation_rate >= 0.0 && params->mutation_rate <= 1.0) ||
        !(params->parent_selection_rate >= 0.0 &&
          params->parent_selection_rate <= 1.0)) {
        return GA_ERR_INVALID_PARAM;
    }
    return GA_OK;
}

ga_status_t ga_methods_init(ga_t* ga, const ga_methods_t* methods) {
    memcpy(&ga->methods, methods, sizeof(ga_methods_t));
    return GA_OK;
}

ga_status_t ga_params_init(ga_t* ga, const ga_params_t* params,
                           size_t population_size) {
    memcpy(&ga->params, params, sizeof(ga_params_t));

    size_t count =
        (size_t)((double)population_size * ga->params.parent_selection_rate);
    count += (count & 1U) ? 1U : 0U;
    if (count == 0) {
        count = 2U;
    }
    ga->params.parent_selection_size = count;
    ga->params.parent_selection_indices = ga_calloc(count, sizeof(size_t));
    if (ga->params.parent_selection_indices == NULL)
        return GA_ERR_ALLOCATION_FAILED;

    return GA_OK;
}

ga_status_t ga_config_init(ga_t* ga, const ch_config_t* ch_config) {
    ga->ch_config.length = ch_config->length;
    ga->ch_config.specs = ga_calloc(ch_config->length, sizeof(gene_specs_t));
    if (ga->ch_config.specs == NULL) {
        return GA_ERR_ALLOCATION_FAILED;
    }
    memcpy(ga->ch_config.specs, ch_config->specs,
           sizeof(gene_specs_t) * ch_config->length);
    return GA_OK;
}

ga_status_t ga_population_init(ga_t* ga, size_t ch_length,
                               size_t population_size) {
    size_t pop_genes = population_size * ch_length;

    if (pop_genes > SIZE_MAX / (2U * sizeof(gene_t)) ||
        population_size > SIZE_MAX / (2U * sizeof(double))) {
        return GA_ERR_OVERFLOW;
    }
    size_t gene_bytes = 2U * pop_genes * sizeof(gene_t);
    size_t fit_bytes = 2U * population_size * sizeof(double);
    if (gene_bytes > SIZE_MAX - fit_bytes) {
        return GA_ERR_OVERFLOW;
    }
    size_t total_bytes = gene_bytes + fit_bytes;

    ga->pop.size = population_size;
    ga->pop.block = ga_malloc(total_bytes);
    if (ga->pop.block == NULL) {
        return GA_ERR_ALLOCATION_FAILED;
    }

    ga->pop.chromosomes = (gene_t*)ga->pop.block;
    ga->pop.new_gen = ga->pop.chromosomes + pop_genes;
    ga->pop.fitness_scores = (double*)(ga->pop.new_gen + pop_genes);
    ga->pop.new_fitness_scores = ga->pop.fitness_scores + population_size;
    return GA_OK;
}

ga_status_t ga_history_init(ga_t* ga) {
    ga->history.capacity = 0;
    ga->history.count = 0;
    ga->history.mutation_count = 0;
    ga->history.best_fitness_index = GA_INDEX_NOT_VALID;
    ga->history.block = NULL;
    ga->history.max = NULL;
    ga->history.min = NULL;
    ga->history.mean = NULL;
    ga->history.std_dev = NULL;
    return GA_OK;
}

ga_status_t ga_seed_pool_init(ga_t* ga, const ga_seed_pool_t* seed_pool) {
    ga->seed_pool.capacity = seed_pool->capacity;
    ga->seed_pool.seeds = ga_calloc(seed_pool->capacity, sizeof(ga_seed_t));
    if (ga->seed_pool.seeds == NULL) {
        return GA_ERR_ALLOCATION_FAILED;
    }
    memcpy(ga->seed_pool.seeds, seed_pool->seeds,
           sizeof(ga_seed_t) * seed_pool->capacity);
    return GA_OK;
}

/**********************************************************************************************/
/**********************************************************************************************/
/**********************************************************************************************/

/* Allocates and initializes a new genetic algorithm engine instance. */
ga_status_t ga_create(size_t population_size, const ga_methods_t* methods,
                      const ch_config_t* ch_config, const ga_params_t* params,
                      const ga_seed_pool_t* seed_pool, ga_t** ga_out) {
    ga_status_t status = ga_validate_create_args(
        population_size, methods, ch_config, params, seed_pool, ga_out);
    if (status != GA_OK) return status;

    ga_t* ga = ga_calloc(1, sizeof(ga_t));
    if (ga == NULL) return GA_ERR_ALLOCATION_FAILED;

    status = ga_methods_init(ga, methods);
    if (status != GA_OK) goto ERROR_CLEANUP;
    status = ga_params_init(ga, params, population_size);
    if (status != GA_OK) goto ERROR_CLEANUP;
    status = ga_config_init(ga, ch_config);
    if (status != GA_OK) goto ERROR_CLEANUP;
    status = ga_population_init(ga, ch_config->length, population_size);
    if (status != GA_OK) goto ERROR_CLEANUP;
    status = ga_history_init(ga);
    if (status != GA_OK) goto ERROR_CLEANUP;
    status = ga_seed_pool_init(ga, seed_pool);
    if (status != GA_OK) goto ERROR_CLEANUP;

    *ga_out = ga;
    return GA_OK;

ERROR_CLEANUP:
    ga_destroy(ga);
    *ga_out = NULL;
    return status;
}

/* Destroys a ga_t instance and frees all associated sub-structures and memory.
 */
void ga_destroy(ga_t* ga) {
    if (ga != NULL) {
        ga_population_destroy(&ga->pop);
        ga_config_destroy(&ga->ch_config);
        ga_history_destroy(&ga->history);
        ga_params_destroy(&ga->params);
        ga_seed_pool_destroy(&ga->seed_pool);
        ga_free(ga);
    }
}

/* Prints formatted engine metadata and latest generation fitness statistics to
 * stdout. */
void ga_info(const ga_t* ga) {
    /* LCOV_EXCL_START */

    if (ga == NULL) {
        printf("GA structure is NULL.\n");
        return;
    }

    printf("\n========================================\n");
    printf("         GENETIC ALGORITHM INFO         \n");
    printf("========================================\n");
    printf("Current Generation   \t: %zu\n", ga->history.count);
    printf("History Capacity     \t: %zu\n", ga->history.capacity);
    printf("Population Size      \t: %zu\n", ga->pop.size);
    printf("Chromosome Length    \t: %zu\n", ga->ch_config.length);
    printf("Mutation Rate        \t: %.4f\n", ga->params.mutation_rate);
    printf("Parent Selection Size\t: %zu\n", ga->params.parent_selection_size);
    printf("Total Mutations      \t: %zu\n", ga->history.mutation_count);

    if (ga->history.count > 0) {
        size_t last = ga->history.count - 1;
        printf("----------------------------------------\n");
        printf("FITNESS STATISTICS (Generation %zu):\n", last + 1);
        printf("  Mean Fitness       \t: %.4f\n", ga->history.mean[last]);
        printf("  Std. Deviation     \t: %.4f\n", ga->history.std_dev[last]);
        printf("  Min Fitness        \t: %.4f\n", ga->history.min[last]);
        printf("  Max Fitness        \t: %.4f\n", ga->history.max[last]);

        if (ga->history.best_fitness_index != GA_INDEX_NOT_VALID) {
            printf("  Best Fitness Val   : %.4f (at individual index %zu)\n",
                   ga->pop.fitness_scores[ga->history.best_fitness_index],
                   ga->history.best_fitness_index);
        }
    }
    printf("========================================\n\n");
    /* LCOV_EXCL_STOP */
}

/* Initializes all chromosomes in the population and evaluates initial fitness.
 */
ga_status_t ga_init(ga_t* ga, void* user_data) {
    if (ga == NULL || ga->methods.init == NULL) return GA_ERR_NULL_POINTER;

    ga_init_ctx_t* ctx = (ga_init_ctx_t*)user_data;
    void* problem = NULL;
    if (ctx->user_data != NULL) problem = ctx->user_data;

    ga_status_t status = GA_OK;
    for (size_t i = 0; i < ga->pop.size; i++) {
        gene_t* ch = ga_get_chromosome(ga->pop.chromosomes, ga->pop.size,
                                       ga->ch_config.length, i);
        status = ga->methods.init(ch, &ga->ch_config, user_data);
        if (status != GA_OK) return status;
    }

    status = ga_fitness(ga, problem);
    if (status != GA_OK) return status;

    return GA_OK;
}

/* Evaluates fitness for all individuals in the current population and tracks
 * best_fitness_index. */
ga_status_t ga_fitness(ga_t* ga, void* user_data) {
    if (ga == NULL || ga->methods.fitness == NULL) {
        return GA_ERR_NULL_POINTER;
    }

    double max_score = -DBL_MAX;
    ga->history.best_fitness_index = GA_INDEX_NOT_VALID;

    for (size_t i = 0; i < ga->pop.size; i++) {
        gene_t* individual = ga_get_chromosome(
            ga->pop.chromosomes, ga->pop.size, ga->ch_config.length, i);
        if (individual == NULL) {
            return GA_ERR_NULL_POINTER;
        }

        double score =
            ga->methods.fitness(individual, &ga->ch_config, user_data);
        ga->pop.fitness_scores[i] = score;

        if (score > max_score) {
            max_score = score;
            ga->history.best_fitness_index = i;
        }
    }
    return GA_OK;
}

/* Selects parent indices from the current population using
 * methods.parent_selection. */
ga_status_t ga_parent_selection(ga_t* ga, void* user_data) {
    if (ga == NULL || ga->methods.parent_selection == NULL ||
        ga->params.parent_selection_indices == NULL) {
        return GA_ERR_NULL_POINTER;
    }
    if (ga->params.parent_selection_size < 2) {
        return GA_ERR_INVALID_PARAM;
    }

    size_t count = ga->params.parent_selection_size;
    ga_status_t status = ga->methods.parent_selection(
        ga->pop.fitness_scores, ga->pop.size,
        ga->params.parent_selection_indices, &count, user_data);
    if (status != GA_OK) return status;

    ga->params.parent_selection_size = count;
    return GA_OK;
}

/* Produces offspring pairs from selected parents into pop.new_gen via
 * methods.crossover. */
ga_status_t ga_crossover(ga_t* ga, void* user_data) {
    if (ga == NULL || ga->params.parent_selection_indices == NULL ||
        ga->params.parent_selection_size == 0 ||
        ga->methods.crossover == NULL || ga->methods.fitness == NULL) {
        return GA_ERR_NULL_POINTER;
    }

    size_t childs_count = 0;
    for (size_t i = 0; i < ga->params.parent_selection_size; i += 2) {
        if (i + 1 >= ga->params.parent_selection_size) {
            break;
        }

        gene_t* parent_a = ga_get_chromosome(
            ga->pop.chromosomes, ga->pop.size, ga->ch_config.length,
            ga->params.parent_selection_indices[i]);
        gene_t* parent_b = ga_get_chromosome(
            ga->pop.chromosomes, ga->pop.size, ga->ch_config.length,
            ga->params.parent_selection_indices[i + 1]);

        gene_t* child_a =
            ga_get_chromosome(ga->pop.new_gen, ga->pop.size,
                              ga->ch_config.length, childs_count++);
        gene_t* child_b =
            ga_get_chromosome(ga->pop.new_gen, ga->pop.size,
                              ga->ch_config.length, childs_count++);

        ga->methods.crossover(parent_a, parent_b, child_a, child_b,
                              &ga->ch_config, user_data);
    }
    return GA_OK;
}

/* Applies methods.mutation to each offspring in pop.new_gen and accumulates
 * total mutations. */
ga_status_t ga_mutation(ga_t* ga, void* user_data) {
    if (ga == NULL || ga->methods.mutation == NULL) return GA_ERR_NULL_POINTER;
    if (ga->params.parent_selection_size == 0 || ga->pop.new_gen == NULL ||
        0.0 > ga->params.mutation_rate || ga->params.mutation_rate > 1.0)
        return GA_ERR_INVALID_PARAM;

    for (size_t i = 0; i < ga->params.parent_selection_size; i++) {
        gene_t* ch = ga_get_chromosome(ga->pop.new_gen, ga->pop.size,
                                       ga->ch_config.length, i);
        if (ch == NULL) {
            return GA_ERR_NULL_POINTER;
        }
        ga_status_t status =
            ga->methods.mutation(ch, &ga->ch_config, ga->params.mutation_rate,
                                 &ga->history.mutation_count, user_data);
        if (status != GA_OK) {
            return status;
        }
    }
    return GA_OK;
}

/* Builds the next population via methods.survivor_selection and swaps buffers
 * in O(1). */
ga_status_t ga_survivor_selection(ga_t* ga, void* user_data) {
    if (ga == NULL || ga->methods.survivor_selection == NULL) {
        return GA_ERR_NULL_POINTER;
    }
    if (ga->params.parent_selection_size > 0 && ga->pop.new_gen == NULL) {
        return GA_ERR_INVALID_PARAM;
    }

    int status = ga->methods.survivor_selection(
        ga->pop.chromosomes, ga->pop.fitness_scores, ga->pop.size,
        ga->pop.new_gen, ga->params.parent_selection_size, ga->ch_config.length,
        user_data);

    if (status != 0) {
        return status;
    }

    void* tmp;
    tmp = ga->pop.chromosomes;
    ga->pop.chromosomes = ga->pop.new_gen;
    ga->pop.new_gen = tmp;

    tmp = ga->pop.fitness_scores;
    ga->pop.fitness_scores = ga->pop.new_fitness_scores;
    ga->pop.new_fitness_scores = tmp;
    return GA_OK;
}

void ga_history_bind_views(ga_history_t* history, size_t capacity) {
    if (history->block == NULL || capacity == 0) {
        history->max = NULL;
        history->min = NULL;
        history->mean = NULL;
        history->std_dev = NULL;
        return;
    }

    history->max = history->block;
    history->min = history->block + capacity;
    history->mean = history->block + (2U * capacity);
    history->std_dev = history->block + (3U * capacity);
}

ga_status_t ga_history_grow(ga_t* ga, size_t additional_generations) {
    if (ga == NULL) {
        return GA_ERR_NULL_POINTER;
    }
    if (additional_generations == 0) {
        return GA_ERR_INVALID_PARAM;
    }

    size_t old_capacity = ga->history.capacity;
    if (additional_generations > SIZE_MAX - old_capacity) {
        return GA_ERR_OVERFLOW;
    }

    size_t new_capacity = old_capacity + additional_generations;
    if (new_capacity > SIZE_MAX / (GA_HISTORY_METRICS_COUNT * sizeof(double))) {
        return GA_ERR_ALLOCATION_FAILED;
    }

    size_t total_bytes =
        new_capacity * GA_HISTORY_METRICS_COUNT * sizeof(double);
    double* new_block = ga_realloc(ga->history.block, total_bytes);
    if (new_block == NULL) {
        return GA_ERR_ALLOCATION_FAILED;
    }

    size_t valid_count =
        ga->history.count < old_capacity ? ga->history.count : old_capacity;
    if (valid_count > 0 && old_capacity > 0) {
        double* old_max = new_block;
        double* old_min = new_block + old_capacity;
        double* old_mean = new_block + (2U * old_capacity);
        double* old_std_dev = new_block + (3U * old_capacity);

        double* dst_max = new_block;
        double* dst_min = new_block + new_capacity;
        double* dst_mean = new_block + (2U * new_capacity);
        double* dst_std_dev = new_block + (3U * new_capacity);

        memmove(dst_std_dev, old_std_dev, valid_count * sizeof(double));
        memmove(dst_mean, old_mean, valid_count * sizeof(double));
        memmove(dst_min, old_min, valid_count * sizeof(double));
        if (dst_max != old_max) {
            memmove(dst_max, old_max, valid_count * sizeof(double));
        }
    }

    ga->history.block = new_block;
    ga->history.capacity = new_capacity;
    ga_history_bind_views(&ga->history, new_capacity);

    return GA_OK;
}

/* Computes mean, std_dev, min, max, and best_fitness_index for the current
 * generation. */
ga_status_t ga_update_history(ga_t* ga, void* user_data) {
    (void)user_data;
    if (ga == NULL || ga->pop.fitness_scores == NULL) {
        return GA_ERR_NULL_POINTER;
    }
    if (ga->pop.size == 0) {
        return GA_ERR_INVALID_PARAM;
    }
    if (ga->history.mean == NULL || ga->history.std_dev == NULL ||
        ga->history.min == NULL || ga->history.max == NULL) {
        return GA_ERR_NULL_POINTER;
    }

    size_t idx = ga->history.count;
    if (idx >= ga->history.capacity) {
        return GA_ERR_OUT_OF_BOUNDS;
    }

    size_t n = ga->pop.size;
    size_t best_idx = 0;
    double sum = 0.0;
    double min = ga->pop.fitness_scores[0];
    double max = ga->pop.fitness_scores[0];

    for (size_t i = 0; i < n; i++) {
        double f = ga->pop.fitness_scores[i];
        sum += f;
        if (f < min) {
            min = f;
        }
        if (f > max) {
            max = f;
            best_idx = i;
        }
    }

    double mean = sum / (double)n;
    double sq_diff_sum = 0.0;
    for (size_t i = 0; i < n; i++) {
        double diff = ga->pop.fitness_scores[i] - mean;
        sq_diff_sum += diff * diff;
    }

    double std_dev = sqrt(sq_diff_sum / (double)n);

    ga->history.mean[idx] = mean;
    ga->history.std_dev[idx] = std_dev;
    ga->history.min[idx] = min;
    ga->history.max[idx] = max;
    ga->history.best_fitness_index = best_idx;
    ga->history.count++;

    return GA_OK;
}

/* Default 5-stage evolution step pipeline executed per generation by ga_run. */
const ga_pipeline_t GA_PIPELINE_DEFAULT[] = {
    {ga_parent_selection, NULL},   {ga_crossover, NULL}, {ga_mutation, NULL},
    {ga_survivor_selection, NULL}, {ga_fitness, NULL},
};

/* Executes the genetic algorithm pipeline for a given number of generations. */
ga_status_t ga_run(ga_t* ga, const ga_pipeline_t* pipeline,
                   size_t pipeline_size, size_t generations, void* user_data) {
    if (ga == NULL || ga->methods.fitness == NULL ||
        ga->methods.crossover == NULL || ga->methods.mutation == NULL ||
        ga->methods.parent_selection == NULL ||
        ga->methods.survivor_selection == NULL) {
        return GA_ERR_NULL_POINTER;
    }

    ga_status_t status = GA_OK;
    const ga_pipeline_t* pipe = GA_PIPELINE_DEFAULT;
    size_t pipe_size =
        sizeof(GA_PIPELINE_DEFAULT) / sizeof(GA_PIPELINE_DEFAULT[0]);
    if (pipeline != NULL) {
        pipe = pipeline;
        pipe_size = pipeline_size;
    }

    status = ga_history_grow(ga, generations);
    if (status != GA_OK) return status;

    for (size_t i = 0; i < generations; i++) {
        size_t step = 0;
        while (step < pipe_size) {
            status = (pipe[step].exec)(ga, pipe[step].ctx);
            if (status != GA_OK) return status;
            step++;
        }
        ga_update_history(ga, user_data);
    }
    return GA_OK;
}