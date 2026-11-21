/**
 * @file ga_engine.c
 * @brief Implementation of Genetic Algorithm (GA) lifecycle, memory management, pipeline steps, and diagnostics.
 * @details Provides concrete implementations for genetic algorithm engine management,
 *          including safe dynamic allocation and transactional cleanup (`ga_create`, `ga_destroy`),
 *          sub-component destructors for configurations, populations, parameters, seed pools, and history,
 *          core pipeline step runners (`ga_init`, `ga_fitness`, `ga_parent_selection`, `ga_crossover`,
 *          `ga_mutation`, `ga_survivor_selection`), history tracking (`ga_history_grow`, `ga_update_history`),
 *          main execution loop (`ga_run`), and formatted diagnostic output (`ga_info`).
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
 * @last_modified 2026-11-19
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Robust GA Engine Instantiation (`ga_create`): Safe allocation with transactional cleanup.
 * - Modular Memory Deallocation: Dedicated destructors for configs, populations, parameters, seeds, and history.
 * - Composable Step Pipeline (`GA_PIPELINE_DEFAULT` / `ga_run`): Modular execution of fitness, selection, crossover, mutation, and survival.
 * - Diagnostic Overview (`ga_info`): Formatted stdout reporting of population status and generation fitness statistics.
 *
 * @note Relies on core module components (`gene.h`, `ga_engine.h`, `prng.h`) for genomic and PRNG structures.
 */

#include <stdio.h>
#include <string.h>
#include <float.h>
#include <math.h>
#include "ga_engine.h"
#include "prng.h"

/**
 * @brief Checks whether a genetic algorithm rate (e.g., mutation or selection rate) is within `[0.0, 1.0]`.
 * @param[in] rate Rate value to validate.
 * @return `true` if `0.0 <= rate <= 1.0`, `false` otherwise.
 */
bool ga_rate_is_valid(ga_rate_t rate) {
    return (0.0 <= rate && rate <= 1.0);
}

/**
 * @brief Computes the total byte size of a chromosome configuration including its gene specifications array.
 * @param[in] ch_config Pointer to the chromosome configuration structure.
 * @return Total size in bytes, or `0` if `ch_config` is `NULL`.
 */
size_t ch_sizeof(const ch_config_t *ch_config) {
    if (ch_config == NULL) return 0;
    return sizeof(ch_config_t) + (ch_config->length * sizeof(gene_specs_t));
}

/**
 * @brief Returns a pointer to a specific chromosome inside a flat population gene buffer.
 * @param[in] pop Pointer to the flat array storing all chromosomes in the population.
 * @param[in] pop_size Total number of individuals in `pop`.
 * @param[in] ch_length Number of genes per chromosome.
 * @param[in] index Zero-based index of the requested individual.
 * @return Pointer to the first gene of chromosome `index`, or `NULL` if `pop` is `NULL` or `index >= pop_size`.
 */
gene_t *ga_get_chromosome(gene_t *pop, size_t pop_size, size_t ch_length, size_t index) {
    if (pop == NULL || index >= pop_size) return NULL;
    size_t pos = index * ch_length; 
    return &pop[pos];
}

/**
 * @brief Releases resources owned by a chromosome configuration and resets `specs` to `NULL`.
 * @param[in,out] ch_config Chromosome configuration to destroy (safe if `NULL`).
 */
void ga_config_destroy(ch_config_t *ch_config) {
    if (ch_config != NULL) {
        free(ch_config->specs);
        ch_config->specs = NULL;
    }
}

/**
 * @brief Releases all dynamic buffers owned by a population structure and resets pointers to `NULL`.
 * @param[in,out] pop Population structure to destroy (safe if `NULL`).
 */
void ga_population_destroy(ga_population_t *pop) {
    if (pop != NULL) {
        free(pop->block);
        pop->fitness_scores = NULL;
        pop->chromosomes = NULL;
        pop->new_gen = NULL;
        pop->new_fitness_scores = NULL;
    }
}

/**
 * @brief Releases all statistical history arrays and resets pointers to `NULL`.
 * @param[in,out] history History structure to destroy (safe if `NULL`).
 */
void ga_history_destroy(ga_history_t *history) {
    if (history != NULL) {
        free(history->min);
        free(history->max);
        free(history->mean);
        free(history->std_dev);
        history->min = NULL;
        history->max = NULL;
        history->mean = NULL;
        history->std_dev = NULL;
    }
}

/**
 * @brief Releases parent selection index buffers and resets GA parameter fields.
 * @param[in,out] params GA parameters structure to destroy (safe if `NULL`).
 */
void ga_params_destroy(ga_params_t * params){
    if(params != NULL){
        free(params->parent_selection_indices);
        params->mutation_rate = 0.0;
        params->parent_selection_rate = 0.0;
        params->parent_selection_size = 0;
        params->parent_selection_indices = NULL;
    }
}

/**
 * @brief Releases the seed array inside a seed pool and resets capacity and pointer.
 * @param[in,out] seed_pool Seed pool structure to destroy (safe if `NULL`).
 */
void ga_seed_pool_destroy(ga_seed_pool_t * seed_pool){
    if(seed_pool != NULL){
        free(seed_pool->seeds);
        seed_pool->capacity = 0;
        seed_pool->seeds = NULL;
    }
}

/**********************************************************************************************/
/**********************************************************************************************/
/**********************************************************************************************/

/**
 * @brief Allocates and initializes a new genetic algorithm engine instance.
 * @details Copies operator callbacks (`methods`), parameters (`params`), chromosome specs (`ch_config`),
 *          and seed pool (`seed_pool`) into deep-owned buffers inside `ga_t`. If any allocation fails
 *          after partial setup, all allocated memory is cleaned up via `ga_destroy` and `*ga_out` is set to `NULL`.
 *
 * @param[in]  population_size Number of individuals in the main population (must be greater than 0).
 * @param[in]  methods         Pointer to operator callback table (`ga_methods_t`).
 * @param[in]  ch_config       Pointer to chromosome layout and gene specifications.
 * @param[in]  params          Pointer to algorithm parameters (mutation rate, selection rate, etc.).
 * @param[in]  seed_pool       Pointer to PRNG seed pool used across initialization and pipeline stages.
 * @param[out] ga_out          Output pointer receiving the newly created `ga_t` handle on success.
 * @return `GA_OK` on success, `GA_ERR_NULL_POINTER` for invalid/null inputs or zero population size,
 *         or `GA_ERR_ALLOCATION_FAILED` if heap allocation fails.
 * @see ga_destroy, ga_init, ga_run
 */
ga_status_t ga_create(size_t population_size, const ga_methods_t *methods, 
                      const ch_config_t *ch_config, const ga_params_t *params,
                      const ga_seed_pool_t *seed_pool, ga_t **ga_out) 
{    
    int error_code = GA_OK;   
    if (methods == NULL || ch_config == NULL || ch_config->specs == NULL ||
        params == NULL || population_size == 0 || seed_pool == NULL ||
        ga_out == NULL) 
    {
        return GA_ERR_NULL_POINTER;
    }
    
    ga_t *ga = (ga_t *)calloc(1, sizeof(ga_t));
    if (ga == NULL) {
        return GA_ERR_ALLOCATION_FAILED;
    }

    memcpy(&ga->methods, methods, sizeof(ga_methods_t));
    memcpy(&ga->params, params, sizeof(ga_params_t));
    ga->params.parent_selection_size = (size_t)((double)population_size * ga->params.parent_selection_rate);
    
    ga->ch_config.length = ch_config->length;
    ga->ch_config.specs = (gene_specs_t *)calloc(ch_config->length,  sizeof(gene_specs_t));
    if (ga->ch_config.specs == NULL) {
        error_code = GA_ERR_ALLOCATION_FAILED;
        goto ERROR_CLEANUP;
    }
    memcpy(ga->ch_config.specs, ch_config->specs, sizeof(gene_specs_t) * ch_config->length);

    ga->pop.size = population_size;

    size_t pop_genes = population_size * ch_config->length;
    size_t total_bytes = (2 * pop_genes * sizeof(gene_t)) + (2 * population_size * sizeof(double));
////////////////////////
    ga->pop.block = malloc(total_bytes);
    if(ga->pop.block == NULL){
        error_code = GA_ERR_ALLOCATION_FAILED;
        goto ERROR_CLEANUP;
    }

    ga->pop.chromosomes = (gene_t *)ga->pop.block;
    ga->pop.new_gen = ga->pop.chromosomes + pop_genes;
    ga->pop.fitness_scores = (double *)(ga->pop.new_gen + pop_genes);
    ga->pop.new_fitness_scores = ga->pop.fitness_scores + population_size;

///////////////////////////

    ga->history.best_fitness_index = GA_INDEX_NOT_VALID;

    ga->seed_pool.capacity = seed_pool->capacity;
    ga->seed_pool.seeds = calloc(seed_pool->capacity, sizeof(ga_seed_t));
    if (ga->seed_pool.seeds == NULL) {
        error_code = GA_ERR_ALLOCATION_FAILED;
        goto ERROR_CLEANUP;
    }
    memcpy(ga->seed_pool.seeds, seed_pool->seeds, sizeof(ga_seed_t) * seed_pool->capacity);

    *ga_out = ga;
    return GA_OK;

ERROR_CLEANUP:
    ga_destroy(ga);
    *ga_out = NULL;
    return error_code;
}

/**
 * @brief Destroys a `ga_t` instance and frees all associated sub-structures and memory.
 * @param[in,out] ga Engine handle to destroy (safe if `NULL`).
 */
void ga_destroy(ga_t *ga) {
    if (ga != NULL) {
        ga_population_destroy(&ga->pop);
        ga_config_destroy(&ga->ch_config);
        ga_history_destroy(&ga->history);
        ga_params_destroy(&ga->params);
        ga_seed_pool_destroy(&ga->seed_pool);
        free(ga);
    }
}

/**
 * @brief Prints formatted engine metadata and latest generation fitness statistics to `stdout`.
 * @param[in] ga Read-only pointer to the GA engine instance.
 */
void ga_info(const ga_t *ga) {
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
}

/**
 * @brief Initializes every gene of every individual in the population using the provided PRNG dispatcher.
 * @param[in,out] ga              GA engine instance whose population will be initialized.
 * @param[in,out] seed            Pointer to the PRNG seed state updated during initialization.
 * @param[in]     prng_dispatcher PRNG dispatcher callback used by `gene_init`.
 * @return `GA_OK` on success, or `GA_ERR_NULL_POINTER` if any argument is `NULL`.
 */
ga_status_t ga_init(ga_t *ga, size_t *seed, prng_dispatcher_f prng_dispatcher) {
    if (ga == NULL || seed == NULL || prng_dispatcher == NULL)
        return GA_ERR_NULL_POINTER;
        
    size_t size = ga->pop.size * ga->ch_config.length;
    for (size_t i = 0; i < size; i++) {
        size_t pos = i % ga->ch_config.length;
        gene_init(seed, &ga->ch_config.specs[pos], prng_dispatcher, &ga->pop.chromosomes[i]);
    }
    return GA_OK;
}

/**
 * @brief Evaluates fitness for all individuals in the current population and tracks the best individual.
 * @param[in,out] ga        GA engine instance.
 * @param[in]     user_data Optional problem-specific context forwarded to `methods.fitness`.
 * @return `GA_OK` on success, or `GA_ERR_NULL_POINTER` if `ga`, `methods.fitness`, or a chromosome is `NULL`.
 */
ga_status_t ga_fitness(ga_t *ga, void *user_data) {
    if (ga == NULL || ga->methods.fitness == NULL) {
        return GA_ERR_NULL_POINTER;
    }

    double max_score = -DBL_MAX; 
    ga->history.best_fitness_index = GA_INDEX_NOT_VALID;

    for (size_t i = 0; i < ga->pop.size; i++) {
        gene_t *individual = ga_get_chromosome(ga->pop.chromosomes, ga->pop.size, ga->ch_config.length, i);
        if (individual == NULL) {
            return GA_ERR_NULL_POINTER;
        }

        double score = ga->methods.fitness(individual, &ga->ch_config, user_data);
        ga->pop.fitness_scores[i] = score;

        if (score > max_score) {
            max_score = score;
            ga->history.best_fitness_index = i;
        }
    }
    return GA_OK;
}

/**
 * @brief Selects parent indices from the current population using `methods.parent_selection`.
 * @details Computes the even parent count from `parent_selection_rate` (minimum 2 if population is non-empty),
 *          allocates `parent_selection_indices`, builds `ga_parent_selection_ctx_t` (or copies a caller-supplied
 *          context from `user_data`), and invokes the configured selection callback.
 *
 * @param[in,out] ga        GA engine instance.
 * @param[in]     user_data Optional `ga_parent_selection_ctx_t` override or custom context.
 * @return `GA_OK` on success, `GA_ERR_NULL_POINTER`, `GA_ERR_ALLOCATION_FAILED`, `GA_ERR_INVALID_PARAM`,
 *         or the status returned by `methods.parent_selection`.
 */
ga_status_t ga_parent_selection(ga_t *ga, void *user_data) {
    if (ga == NULL || ga->methods.parent_selection == NULL) 
        return GA_ERR_NULL_POINTER;
        
    size_t count = (size_t)((double)ga->pop.size * ga->params.parent_selection_rate);
    count += (count & 1) ? 1 : 0;
    if (count == 0 && ga->pop.size > 0) {
        count = 2;
    }
    
    if (ga->params.parent_selection_indices != NULL) {
        free(ga->params.parent_selection_indices);
        ga->params.parent_selection_indices = NULL;
    }
    
    ga->params.parent_selection_indices = calloc(count, sizeof(size_t));
    if (ga->params.parent_selection_indices == NULL) {
        return GA_ERR_ALLOCATION_FAILED;
    }
    
    ga_parent_selection_ctx_t ctx = {.prng = prng_range_uint64, .seed = &ga->seed_pool.seeds[GA_SEED_PARENT_SELECTION], .user_data = user_data};
    if(user_data != NULL){
        memcpy(&ctx, (ga_parent_selection_ctx_t*)user_data, sizeof(ga_parent_selection_ctx_t));
        if(ctx.prng == NULL || ctx.seed == NULL){
            return GA_ERR_INVALID_PARAM;
        }
    }

    ga_status_t status = ga->methods.parent_selection(ga->pop.fitness_scores, ga->pop.size, 
        ga->params.parent_selection_indices, &count, &ctx);
    if (status != GA_OK) {
        free(ga->params.parent_selection_indices);
        ga->params.parent_selection_indices = NULL;
        ga->params.parent_selection_size = 0;
        ga_strerror(status);
        return status;
    }
    
    ga->params.parent_selection_size = count;
    return GA_OK;
}

/**
 * @brief Produces offspring pairs from selected parents via `methods.crossover` and evaluates their fitness.
 * @details Allocates `pop.new_gen` and `pop.new_fitness_scores`, pairs consecutive selected parent indices,
 *          runs `methods.crossover` on each pair, and stores offspring fitness values in `new_fitness_scores`.
 *
 * @param[in,out] ga        GA engine instance.
 * @param[in]     user_data Optional `ga_crossover_ctx_t` override or problem data forwarded to `methods.fitness`.
 * @return `GA_OK` on success, `GA_ERR_NULL_POINTER`, `GA_ERR_ALLOCATION_FAILED`, or `GA_ERR_INVALID_PARAM`.
 */
ga_status_t ga_crossover(ga_t *ga, void *user_data) {
    if (ga == NULL || ga->params.parent_selection_indices == NULL || 
        ga->params.parent_selection_size == 0 || ga->methods.crossover == NULL || 
        ga->methods.fitness == NULL) 
    {
        return GA_ERR_NULL_POINTER;
    }

    #if 0
////////////////////////////////////////////////////////////////////////////
    size_t size_gen = sizeof(gene_t) * ga->pop.size * ga->ch_config.length; 
    size_t size_fit = sizeof(double) * ga->pop.size;

    if (ga->pop.new_gen != NULL) {
        free(ga->pop.new_gen);
        ga->pop.new_gen = NULL;
    }
    if (ga->pop.new_fitness_scores != NULL) {
        free(ga->pop.new_fitness_scores);
        ga->pop.new_fitness_scores = NULL;
    }
    
    gene_t *temp_gen = malloc(size_gen);
    if (temp_gen == NULL) {
        return GA_ERR_ALLOCATION_FAILED;
    }
    double *temp_fit = malloc(size_fit);
    if (temp_fit == NULL) {
        free(temp_gen);
        return GA_ERR_ALLOCATION_FAILED;
    }
    
    ga->pop.new_gen = temp_gen;
    ga->pop.new_fitness_scores = temp_fit;
#endif
/////////////////////////////////////////////////////////////

    prng_env_t prng_env = {.seed = &ga->seed_pool.seeds[GA_SEED_CROSSOVER], .prng_dispatcher = prng_dispatch_default};
    ga_crossover_ctx_t ctx = {.prng_env = &prng_env, .user_data = user_data};
    if(user_data != NULL) {
        memcpy(&ctx, (ga_crossover_ctx_t*)user_data, sizeof(ga_crossover_ctx_t));
        memcpy(&prng_env, ctx.prng_env, sizeof(prng_env_t));
        if(ctx.prng_env == NULL || ctx.prng_env->prng_dispatcher == NULL || ctx.prng_env->seed == NULL){
            return GA_ERR_INVALID_PARAM;
        }
    }

    size_t childs_count = 0;
    for (size_t i = 0; i < ga->params.parent_selection_size; i += 2) {
        if (i + 1 >= ga->params.parent_selection_size) {
            break; 
        }
        
        gene_t *parent_a = ga_get_chromosome(ga->pop.chromosomes, ga->pop.size, ga->ch_config.length, ga->params.parent_selection_indices[i]);
        gene_t *parent_b = ga_get_chromosome(ga->pop.chromosomes, ga->pop.size, ga->ch_config.length, ga->params.parent_selection_indices[i + 1]);
        
        gene_t *child_a = ga_get_chromosome(ga->pop.new_gen, ga->pop.size, ga->ch_config.length, childs_count++);
        gene_t *child_b = ga_get_chromosome(ga->pop.new_gen, ga->pop.size, ga->ch_config.length, childs_count++);
           
        ga->methods.crossover(parent_a, parent_b, child_a, child_b, &ga->ch_config, (void *)&ctx);
        
        ga->pop.new_fitness_scores[childs_count - 2] = ga->methods.fitness(child_a, &ga->ch_config, user_data);
        ga->pop.new_fitness_scores[childs_count - 1] = ga->methods.fitness(child_b, &ga->ch_config, user_data);
    }
    return GA_OK;
}

/**
 * @brief Applies `methods.mutation` to each offspring in `pop.new_gen` and accumulates total mutations.
 * @param[in,out] ga        GA engine instance.
 * @param[in]     user_data Optional `ga_mutation_ctx_t` override.
 * @return `GA_OK` on success, `GA_ERR_NULL_POINTER` if `ga` or `methods.mutation` is `NULL` or `mutation_rate < 0.0`,
 *         or `GA_ERR_INVALID_PARAM` if `new_gen` is missing when offspring exist.
 */
ga_status_t ga_mutation(ga_t *ga, void *user_data) {
    if (ga == NULL || ga->methods.mutation == NULL || ga->params.mutation_rate < 0.0) 
        return GA_ERR_NULL_POINTER;
    if (ga->params.parent_selection_size > 0 && ga->pop.new_gen == NULL) 
        return GA_ERR_INVALID_PARAM;
    
    prng_env_t prng_env = {.seed = &ga->seed_pool.seeds[GA_SEED_MUTATION], .prng_dispatcher = prng_dispatch_default};
    ga_mutation_ctx_t ctx = {.prng_double = prng_range_double, .prng_env = &prng_env, .user_data = user_data};    
    if(user_data != NULL) {
        memcpy(&ctx, (ga_mutation_ctx_t*)user_data, sizeof(ga_mutation_ctx_t));
        memcpy(&prng_env, ctx.prng_env, sizeof(prng_env_t));
    }
    
    for (size_t i = 0; i < ga->params.parent_selection_size; i++) {
        gene_t *ch = ga_get_chromosome(ga->pop.new_gen, ga->pop.size, ga->ch_config.length, i);
        if (ch != NULL) {
            ga->history.mutation_count += ga->methods.mutation(ch, &ga->ch_config, ga->params.mutation_rate, &ctx);    
        }
    }
    return GA_OK;
}

/**
 * @brief Builds the next population via `methods.survivor_selection` and swaps `new_gen` into `pop.chromosomes`.
 * @param[in,out] ga        GA engine instance.
 * @param[in]     user_data Optional context forwarded to `methods.survivor_selection`.
 * @return `GA_OK` on success, `GA_ERR_NULL_POINTER`, `GA_ERR_INVALID_PARAM`, or the error code from `methods.survivor_selection`.
 */
ga_status_t ga_survivor_selection(ga_t *ga, void *user_data) {
    if (ga == NULL || ga->methods.survivor_selection == NULL) {
        return GA_ERR_NULL_POINTER;
    }
    if (ga->params.parent_selection_size > 0 && ga->pop.new_gen == NULL) {
        return GA_ERR_INVALID_PARAM;
    }
    
    //TODO: create context for user_data

    int status = ga->methods.survivor_selection(
        ga->pop.chromosomes,              
        ga->pop.fitness_scores,           
        ga->pop.size,                     
        ga->pop.new_gen,                  
        ga->params.parent_selection_size, 
        ga->ch_config.length, 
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

/**
 * @brief Expands history arrays (`min`, `max`, `mean`, `std_dev`) by `additional_generations` entries.
 * @param[in,out] ga                   GA engine instance.
 * @param[in]     additional_generations Number of generation slots to append to current capacity.
 * @return `GA_OK` on success, `GA_ERR_NULL_POINTER` if `ga` is `NULL`, or `GA_ERR_ALLOCATION_FAILED` if `realloc` fails.
 */
ga_status_t ga_history_grow(ga_t *ga, size_t additional_generations) {
    if (ga == NULL) return GA_ERR_NULL_POINTER;

    size_t new_capacity = ga->history.capacity + additional_generations;

    double *new_mean = realloc(ga->history.mean, new_capacity * sizeof(double));
    double *new_std = realloc(ga->history.std_dev, new_capacity * sizeof(double));
    double *new_min = realloc(ga->history.min, new_capacity * sizeof(double));
    double *new_max = realloc(ga->history.max, new_capacity * sizeof(double));

    if (!new_mean || !new_std || !new_min || !new_max) {
        return GA_ERR_ALLOCATION_FAILED;
    }

    ga->history.mean = new_mean;
    ga->history.std_dev = new_std;
    ga->history.min = new_min;
    ga->history.max = new_max;
    ga->history.capacity = new_capacity;
    return GA_OK;
}

/**
 * @brief Computes mean, population standard deviation, min, max, and best index for the current generation.
 * @param[in,out] ga        GA engine instance with pre-allocated history capacity.
 * @param[in]     user_data Unused.
 * @return `GA_OK` on success, `GA_ERR_NULL_POINTER`, `GA_ERR_INVALID_PARAM`, or `GA_ERR_OUT_OF_BOUNDS`.
 */
ga_status_t ga_update_history(ga_t *ga, void *user_data) {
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

/**
 * @brief Default `NULL`-terminated evolution step pipeline executed per generation by `ga_run`.
 */
const ga_step_f GA_PIPELINE_DEFAULT[] = {
    ga_fitness,
    ga_parent_selection,
    ga_crossover,
    ga_mutation,
    ga_survivor_selection,
    NULL
};

/**
 * @brief Executes the genetic algorithm pipeline for a given number of generations.
 * @details Grows history storage for `generations`, runs each step in `pipeline` (or `GA_PIPELINE_DEFAULT`
 *          when `pipeline` is `NULL`) for every generation, and records statistics via `ga_update_history`.
 *
 * @param[in,out] ga          Initialized GA engine instance.
 * @param[in]     pipeline    `NULL`-terminated array of `ga_step_f` callbacks, or `NULL` for `GA_PIPELINE_DEFAULT`.
 * @param[in]     generations Number of generations to simulate.
 * @param[in]     user_data   Opaque context pointer passed through to pipeline steps and history update.
 * @return `GA_OK` on success, or the first non-zero `ga_status_t` encountered during setup or step execution.
 * @see ga_create, GA_PIPELINE_DEFAULT, ga_update_history
 */
ga_status_t ga_run(ga_t *ga, const ga_step_f *pipeline, size_t generations, void *user_data) {
    if (ga == NULL || 
        ga->methods.fitness == NULL ||
        ga->methods.crossover == NULL ||
        ga->methods.mutation == NULL ||
        ga->methods.parent_selection == NULL ||
        ga->methods.survivor_selection == NULL) {
        return GA_ERR_NULL_POINTER;
    }
    
    int status = 0;
    const ga_step_f *pipe = GA_PIPELINE_DEFAULT;
    if (pipeline != NULL) {
        pipe = pipeline;
    }
    
    status = ga_history_grow(ga, generations);
    if (status != 0) {
        return status;
    }
    for (size_t i = 0; i < generations; i++) {
        const ga_step_f *exec_function = pipe;
        while (*exec_function != NULL) {
            status = (*exec_function)(ga, user_data);
            if (status != 0) {
                return status;
            }
            exec_function++;
        }
        if (status != 0) {
            return status;
        }
        ga_update_history(ga, user_data);
    }
    return GA_OK;
}

/** @} */