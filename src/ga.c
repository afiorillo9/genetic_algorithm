/**
 * @file ga.c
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
 * @version 0.1.0
 * @date 2026-11-08
 * @last_modified 2026-11-09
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
#include<float.h>
#include "ga.h"

bool rate_is_valid(rate_t rate){
    return (0.0 <= rate && rate <= 1.0);
}

size_t ch_sizeof(const ch_config_t* ch_config) {
    if (ch_config == NULL) return 0;
    return sizeof(ch_config_t) + (ch_config->length * sizeof(gene_specs_t));
}

int ga_create(size_t population_size, 
              const ga_methods_t *methods, 
              const ch_config_t *ch_config,
              const ga_params_t *params,
              ga_t **ga_out) {
    
    int error_code = 0;
    
    if (methods == NULL || 
        ch_config == NULL || 
        ch_config->specs == NULL || 
        params == NULL || 
        population_size == 0 || 
        ga_out == NULL) 
    {
        return __LINE__;
    }
    ga_t *ga = (ga_t*) malloc(sizeof(ga_t));
    if (ga == NULL) {
        return __LINE__;
    }

    ga->ch_config.specs = NULL;
    ga->pop.fitness_scores = NULL;
    ga->pop.chromosomes = NULL;
    ga->history.min = NULL;
    ga->history.max = NULL;
    ga->history.mean = NULL;
    ga->history.std_dev = NULL;

    memcpy(&ga->methods, methods, sizeof(ga_methods_t));
    memcpy(&ga->params, params, sizeof(ga_params_t));
    ga->params.parent_selection_size = population_size * ga->params.parent_selection_rate;
    ga->ch_config.length = ch_config->length;
    ga->ch_config.specs = (gene_specs_t*) malloc(sizeof(gene_specs_t) * ch_config->length);
    if (ga->ch_config.specs == NULL) {
        error_code = __LINE__;
        goto ERROR_CLEANUP;
    }
    memcpy(ga->ch_config.specs, ch_config->specs, sizeof(gene_specs_t) * ch_config->length);

    ga->pop.size = population_size;
    ga->pop.fitness_scores = (double*) calloc(population_size, sizeof(double));
    if (ga->pop.fitness_scores == NULL) {
        error_code = __LINE__;
        goto ERROR_CLEANUP;
    }

    ga->pop.chromosomes= (gene_t*) calloc(population_size * ch_config->length, sizeof(gene_t));
    if (ga->pop.chromosomes == NULL) {
        error_code = __LINE__;
        goto ERROR_CLEANUP;
    }

    ga->history.best_fitness_index = GA_INDEX_NOT_VALID;
    ga->history.capacity = 0;
    ga->history.mutation_count = 0;

    *ga_out = ga;
    return 0;

ERROR_CLEANUP:
    ga_destroy(ga);
    *ga_out = NULL;
    return error_code;
}

void ga_config_destroy(ch_config_t* ch_config) {
    if (ch_config != NULL) {
        free(ch_config->specs);
        ch_config->specs = NULL;
    }
}

void ga_population_destroy(ga_population_t* pop) {
    if (pop != NULL) {
        free(pop->fitness_scores);
        free(pop->chromosomes);
        pop->fitness_scores = NULL;
        pop->chromosomes = NULL;
    }
}

void ga_history_destroy(ga_history_t* history) {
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

void ga_destroy(ga_t *ga) {
    if (ga != NULL) {
        ga_population_destroy(&ga->pop);
        ga_config_destroy(&ga->ch_config);
        ga_history_destroy(&ga->history);
        free(ga);
    }
}


void ga_info(const ga_t* ga) {
  if (ga == NULL) {
    printf("GA structure is NULL.\n");
    return;
  }

  printf("\n========================================\n");
  printf("         GENETIC ALGORITHM INFO         \n");
  printf("========================================\n");
  printf("Generation           : %zu\n", ga->history.capacity);
  printf("Population Size      : %zu\n", ga->pop.size);
  printf("Chromosome Length    : %zu\n", ga->ch_config.length);
  printf("Mutation Rate        : %.4f\n", ga->params.mutation_rate);
  printf("Parent Selection Rate: %.4f\n", ga->params.parent_selection_rate);
  printf("Total Mutations      : %zu\n", ga->history.mutation_count);

  // if (ga->generation > 0 && ga->history.count > 0) {
  if (ga->history.capacity > 0) {
    size_t last = ga->history.capacity - 1;
    printf("----------------------------------------\n");
    printf("FITNESS STATISTICS (Current Gen - %zu):\n", last);
    printf("  Mean Fitness       : %.4f\n", ga->history.mean[last]);
    printf("  Std. Deviation     : %.4f\n", ga->history.std_dev[last]);
    printf("  Min Fitness        : %.4f\n", ga->history.min[last]);
    printf("  Max Fitness        : %.4f\n", ga->history.max[last]);

    if (ga->history.best_fitness_index != GA_INDEX_NOT_VALID) {
      printf("  Best Fitness Val   : %.4f (at individual index %zu)\n",
             ga->pop.fitness_scores[ga->history.best_fitness_index],
             ga->history.best_fitness_index);
    }
  } else {
    printf("----------------------------------------\n");
    printf("STATUS               : Initialized (Not yet executed)\n");
  }

  printf("----------------------------------------\n");
  if (ga->history.best_fitness_index != GA_INDEX_NOT_VALID && ga->history.capacity > 0) {
    printf("BEST INDIVIDUAL CHROMOSOME:\n  [ ");
    printf("%.2f ", ga->pop.fitness_scores[ga->history.best_fitness_index]);
    printf("]\n");
  }
  printf("========================================\n\n");
}

gene_t *ga_get_chromosome(ga_t* ga, size_t index){
    if(ga == NULL || index >= ga->pop.size) return NULL;
    size_t pos = index * ga->ch_config.length; // check overflow
    return &ga->pop.chromosomes[pos];
}

int ga_fitness(ga_t* ga, void* user_data) {
    if (ga == NULL || ga->methods.fitness == NULL) {
        return __LINE__;
    }

    double max_score = -DBL_MAX; 
    ga->history.best_fitness_index = GA_INDEX_NOT_VALID;

    for (size_t i = 0; i < ga->pop.size; i++) {
        gene_t* individual = ga_get_chromosome(ga, i);
        if (individual == NULL) {
            return __LINE__;
        }

        double score = ga->methods.fitness(individual, &ga->ch_config, user_data);
        ga->pop.fitness_scores[i] = score;

        if (score > max_score) {
            max_score = score;
            ga->history.best_fitness_index = i;
        }
    }
    return 0;
}

int ga_init(ga_t* ga, size_t *seed, prng_family_f prng_family){
    if(ga ==  NULL || seed == NULL || prng_family == NULL)
        return __LINE__;
    size_t size = ga->pop.size * ga->ch_config.length;
    size_t pos = 0;
    for(size_t i = 0; i < size; i++){
        pos = i % ga->ch_config.length;
        gene_init(seed, &ga->ch_config.specs[pos], prng_family, &ga->pop.chromosomes[i]);
    }
    return 0;
}