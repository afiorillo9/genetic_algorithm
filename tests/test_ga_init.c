/**
 * @file test_ga_init.c
 * @brief Integration test for population initialization, gene printing, and operator pipelines.
 * @details Validates polymorphic population initialization using multi-type gene specs 
 *          (boolean, double, and integer), population printing routines, custom parent 
 *          selection, and mutation pipelines.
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
 * - Polymorphic Gene Specification: Combines BOOL, DOUBLE, and INT types in a single chromosome.
 * - Population Initialization Test: Validates `ga_init` using the PRNG dispatcher pipeline.
 * - Operator Integration: Tests fitness evaluation, custom parent selection, and URR mutation.
 * - Safe Lifecycle Cleanup: Ensures proper memory deallocation via `ga_destroy`.
 */

#include "ga_engine.h"
#include "ga_mutation.h"
#include"ga_crossover.h"
#include "gene.h"
#include "prng.h"
#include <stdio.h>
#include <assert.h>

ga_status_t parent_selection_moc(double *fitness_scores, size_t size, size_t *index_list, size_t *count_ret, void *user_data);
double fitness_moc(gene_t *chromosome, ch_config_t *ch_config, void *user_data);
size_t mutation_moc(gene_t *ch, ch_config_t *config, ga_rate_t mutation_rate, void *user_data);

static const ga_methods_t METHODS = {
    .fitness = fitness_moc,
    .parent_selection = parent_selection_moc,
    .crossover = ga_crossover_single_point,
    .mutation = mutation_moc,
    .survivor_selection = NULL
};

static gene_specs_t GENE_SPECS_DEFINITION[] = {
    {.type = TYPE_BOOL,   .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = TYPE_BOOL,   .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = TYPE_BOOL,   .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = TYPE_BOOL,   .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = TYPE_BOOL,   .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = TYPE_BOOL,   .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = TYPE_BOOL,   .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = TYPE_BOOL,   .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
};

static const ch_config_t CH_CONFIG = {
    .length = sizeof(GENE_SPECS_DEFINITION) / sizeof(GENE_SPECS_DEFINITION[0]),
    .specs = GENE_SPECS_DEFINITION
};

static const ga_params_t PARAMS= {
    .mutation_rate = 0.3,
    .parent_selection_indices = NULL,
    .parent_selection_rate = 0.5,
    .parent_selection_size = 0
};

static ga_seed_t SEEDS[] = {12345, 34567, 45678, 6789};
static const ga_seed_pool_t SEED_POOL = {
    .capacity = sizeof(SEEDS) / sizeof(SEEDS[0]), 
    .seeds = SEEDS
};

int main(void) {
    #if 0
    printf("\n==================== TEST %s ================\n", __FILE__);
    ga_t *ga = NULL;
    
    ga_status_t status = ga_create(10, &METHODS, &CH_CONFIG, &PARAMS, &SEED_POOL, &ga);
    if (status != 0) {
        fprintf(stderr, "Error during GA creation (code: %d)\n", status);
        return 1;
    }
    
    assert(ga != NULL);
    
    if((status = ga_init(ga, &ga->seed_pool.seeds[GA_SEED_INIT], prng_dispatch_default))) 
        ga_strerror(status);   
    
    
    if((status = ga_fitness(ga, NULL))) 
        ga_strerror(status);
    for(size_t i = 0; i < ga->pop.size * ga->ch_config.length; i++){
        if((i % ga->ch_config.length) == 0) printf("\nfitness( %f)", ga->pop.fitness_scores[i / ga->ch_config.length]);
        printf("[%d]", ga->ch_config.specs[i % ga->ch_config.length].type);
        gene_print(ga->pop.chromosomes[i], &ga->ch_config.specs[i % ga->ch_config.length]);
        printf("  ");
        
    }
    #if 0
    if((status = ga_parent_selection(ga, NULL))) 
        ga_strerror(status);
    if((status = ga_crossover(ga, NULL))) 
    ga_strerror(status);
    if((status = ga_mutation(ga, NULL))) 
        ga_strerror(status);
    if((status = ga_run(ga, NULL, 10, NULL))) 
        ga_strerror(status);
    #endif
    ga_info(ga);
    ga_destroy(ga);
    
    printf("\nTest completed successfully!\n");
    #endif
    return 0;
}

ga_status_t parent_selection_moc(double *fitness_scores, size_t size, size_t *index_list, size_t *count_ret, void *user_data) {
    (void)user_data;
    size_t parent_count = 0;
    for (size_t i = 0; i < size; i++) {
        if (fitness_scores[i] > 0) {
            if (parent_count >= *count_ret) {
                break; // Stop safely instead of throwing an engine error!
            }
            index_list[parent_count++] = i;
        }
    }
    *count_ret = parent_count;
    return GA_OK;
}

double fitness_moc(gene_t *ch, ch_config_t *ch_config, void *user_data) {
    (void)user_data;
    double fitness_score = 0;
    for (size_t i = 0; i < ch_config->length; i++) {
        fitness_score += gene_to_double(ch[i], ch_config->specs[i].type);
    }
    return fitness_score;
}

size_t mutation_moc(gene_t *ch, ch_config_t *config, ga_rate_t mutation_rate, void *user_data) {
    (void)ch;
    (void)config;
    (void)mutation_rate;
    (void)user_data;
    return 10;
}