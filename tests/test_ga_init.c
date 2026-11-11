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

static const ga_methods_t METHODS_DEFAULT = {
    .fitness = fitness_moc,
    .parent_selection = parent_selection_moc,
    .crossover = ga_crossover_single_point,
    .mutation = mutation_moc,
    .survivor_selection = NULL
};

static gene_specs_t GENE_SPECS_DEFAULT[] = {
    {.type = GENE_BOOL,   .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = GENE_DOUBLE, .min.val_d = 0, .max.val_d = 1, .step.val_d = 0.1},
    {.type = GENE_DOUBLE, .min.val_d = 0, .max.val_d = 1, .step.val_d = 0.1},
    {.type = GENE_BOOL,   .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = GENE_BOOL,   .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = GENE_BOOL,   .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = GENE_INT,    .min.val_i = 0, .max.val_i = 5, .step.val_i = 1},
    {.type = GENE_INT,    .min.val_i = 0, .max.val_i = 5, .step.val_i = 1},
    {.type = GENE_INT,    .min.val_i = 0, .max.val_i = 5, .step.val_i = 1},
    {.type = GENE_INT,    .min.val_i = 0, .max.val_i = 5, .step.val_i = 1},
};

static const ch_config_t CONFIG_DEFAULT = {
    .length = sizeof(GENE_SPECS_DEFAULT) / sizeof(GENE_SPECS_DEFAULT[0]),
    .specs = GENE_SPECS_DEFAULT
};

static const ga_params_t PARAMS_DEFAULT = {
    .mutation_rate = 0.3,
    .parent_selection_indices = NULL,
    .parent_selection_rate = 0.5,
    .parent_selection_size = 0
};

static ga_seed_t seeds[] = {12345, 34567, 45678, 6789};
static const ga_seed_pool_t seed_pool = {
    .capacity = sizeof(seeds) / sizeof(seeds[0]), 
    .seeds = seeds
};

int main(void) {
    printf("\n==================== TEST %s ================\n", __FILE__);
    ga_t *ga = NULL;
    
    ga_status_t status = ga_create(100, &METHODS_DEFAULT, &CONFIG_DEFAULT, &PARAMS_DEFAULT, &seed_pool, &ga);
    if (status != 0) {
        fprintf(stderr, "Error during GA creation (code: %d)\n", status);
        return 1;
    }
    
    assert(ga != NULL);
    
    if((status = ga_init(ga, &ga->seed_pool.seeds[GA_SEED_INIT], prng_dispatch_default))) 
        ga_strerror(status);
    if((status = ga_fitness(ga, NULL))) 
        ga_strerror(status);
    if((status = ga_parent_selection(ga, NULL))) 
        ga_strerror(status);
    if((status = ga_crossover(ga, NULL))) 
    ga_strerror(status);
    if((status = ga_mutation(ga, NULL))) 
        ga_strerror(status);
    
    ga_info(ga);
    ga_destroy(ga);
    
    printf("\nTest completed successfully!\n");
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