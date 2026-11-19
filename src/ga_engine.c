/**
 * @file ga_engine.c
 * @brief Implementation of Genetic Algorithm (GA) lifecycle, memory management, and diagnostics.
 * @details Provides concrete implementations for the genetic algorithm engine management, 
 *          including robust dynamic allocation and error cleanup routines (`ga_create`, `ga_destroy`), 
 *          sub-component destructors for configurations, populations, and history metrics, 
 *          size calculation utilities (`ch_sizeof`), and structured diagnostic reporting (`ga_info`).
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
 * - Robust GA Engine Instantiation (`ga_create`): Safe allocation with transactional cleanup.
 * - Modular Memory Deallocation: Dedicated destructors for configs, populations, and history records.
 * - Diagnostic Overview (`ga_info`): Formatted stdout reporting of population status and fitness metrics.
 * 
 * @note Relies on core module components (`gene.h` and `chromosome.h`) for genomic structures.
 */

#include <stdio.h>
#include <string.h>
#include <float.h>
#include <math.h>
#include "ga_engine.h"
#include "prng.h"



bool ga_rate_is_valid(ga_rate_t rate) {
    return (0.0 <= rate && rate <= 1.0);
}

size_t ch_sizeof(const ch_config_t *ch_config) {
    if (ch_config == NULL) return 0;
    return sizeof(ch_config_t) + (ch_config->length * sizeof(gene_specs_t));
}

gene_t *ga_get_chromosome(gene_t *pop, size_t pop_size, size_t ch_length, size_t index) {
    if (pop == NULL || index >= pop_size) return NULL;
    size_t pos = index * ch_length; 
    return &pop[pos];
}

void ga_config_destroy(ch_config_t *ch_config) {
    if (ch_config != NULL) {
        free(ch_config->specs);
        ch_config->specs = NULL;
    }
}

void ga_population_destroy(ga_population_t *pop) {
    if (pop != NULL) {
        free(pop->fitness_scores);
        free(pop->chromosomes);
        free(pop->new_gen);
        free(pop->new_fitness_scores);
        pop->fitness_scores = NULL;
        pop->chromosomes = NULL;
        pop->new_gen = NULL;
        pop->new_fitness_scores = NULL;
    }
}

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

void ga_params_destroy(ga_params_t * params){
    if(params != NULL){
        free(params->parent_selection_indices);
        params->mutation_rate = 0.0;
        params->parent_selection_rate = 0.0;
        params->parent_selection_size = 0;
        params->parent_selection_indices = NULL;
    }
}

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
    ga->pop.fitness_scores = (double *)calloc(population_size, sizeof(double));
    if (ga->pop.fitness_scores == NULL) {
        error_code = GA_ERR_ALLOCATION_FAILED;
        goto ERROR_CLEANUP;
    }

    ga->pop.chromosomes = (gene_t *)calloc(population_size * ch_config->length, sizeof(gene_t));
    if (ga->pop.chromosomes == NULL) {
        error_code = GA_ERR_ALLOCATION_FAILED;
        goto ERROR_CLEANUP;
    }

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

ga_status_t ga_crossover(ga_t *ga, void *user_data) {
    if (ga == NULL || ga->params.parent_selection_indices == NULL || 
        ga->params.parent_selection_size == 0 || ga->methods.crossover == NULL || 
        ga->methods.fitness == NULL) 
    {
        return GA_ERR_NULL_POINTER;
    }
    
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
    
    free(ga->pop.chromosomes);
    free(ga->pop.fitness_scores);
    ga->pop.chromosomes = ga->pop.new_gen;
    ga->pop.fitness_scores = ga->pop.new_fitness_scores;
    ga->pop.new_gen = NULL;
    ga->pop.new_fitness_scores = NULL;
    return GA_OK;
}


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

const ga_step_f GA_PIPELINE_DEFAULT[] = {
    ga_fitness,
    ga_parent_selection,
    ga_crossover,
    ga_mutation,
    ga_survivor_selection,
    NULL
};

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