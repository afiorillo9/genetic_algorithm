/**
 * @file ga.h
 * @brief 
 * @details 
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
 
 * 
 * @note 
 */

 #ifndef __GA_H__
 #define __GA_H__

#include<stdlib.h>
#include"gene.h"
#include"chromosome.h"

typedef double rate_t;
bool rate_is_valid(rate_t rate);


typedef double (*fitness_f)(gene_t* chromosome, ch_config_t* ch_config, void* user_data);
typedef int (*crossover_f)(gene_t* parent_a, gene_t parent_b, gene_t* child_a, gene_t* child_b, void* user_data);
typedef int (*mutation_f)(gene_t *gene, gene_specs_t* specs, rate_t mutation_rate, void* user_data);
typedef int (*parent_selection_f)(void* user_data);
typedef int (*survivor_selection_f)(void* user_data);

typedef struct ga_methods_t{
    fitness_f fitness;
    crossover_f crossover;
    mutation_f mutation;
    parent_selection_f parent_selection;
    survivor_selection_f survivor_selection;
}ga_methods_t;

typedef struct ga_params_t {
    rate_t mutation_rate;
    rate_t parent_selection_rate;
    size_t parent_selection_size;
    size_t *parent_selection_indices;
}ga_params_t;

typedef struct ga_population_t{
    size_t size;
    gene_t *chromosomes;
    double *fitness_scores;
}ga_population_t;

#define GA_INDEX_NOT_VALID SIZE_MAX

typedef struct ga_history_t{
    size_t capacity;
    size_t mutation_count;
    size_t best_fitness_index;
    double *max;
    double *min;
    double *mean;
    double *std_dev;
}ga_history_t;

typedef struct ga_t{
    ga_methods_t methods;
    ga_params_t params;
    ch_config_t ch_config;
    ga_population_t pop;
    ga_history_t history;
}ga_t;

int ga_create(size_t population_size,
    const ga_methods_t *methods, 
    const ch_config_t *ch_config,
    const ga_params_t *params, 
    ga_t **ga_out);
void ga_destroy(ga_t *ga);
void ga_info(const ga_t* ga);
int ga_init(ga_t* ga, size_t *seed, prng_family_f prng_family);
int ga_fitness(ga_t*ga, void* user_data);

 #endif // __GA_H__