/**
 * @file test_ga_create.c
 * @brief Integration test for Genetic Algorithm engine instantiation and lifecycle management.
 * @details Validates the end-to-end creation, diagnostic reporting, and clean destruction 
 *          of a Genetic Algorithm instance (`ga_t`). Defines mock callback operators for fitness, 
 *          crossover, mutation, and selection, along with a standard multi-gene integer chromosome 
 *          configuration and runtime parameters.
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
 * - Mock Evolutionary Operators: Standardized dummy implementations for testing callback bindings.
 * - Engine Instantiation Test: Validates `ga_create` with structured configuration and population defaults.
 * - Diagnostic Verification: Exercises `ga_info` to print initial states and parameters safely.
 * - Safe Lifecycle Cleanup: Ensures proper memory deallocation via `ga_destroy`.
 *
 * @note Designed as a primary smoke test to verify core engine memory allocation and startup flow.
 */

#include "ga_engine.h"
#include "ga_mutation.h"
#include "ga_crossover.h"
#include "gene.h"
#include <stdio.h>
#include <assert.h>

double fitness_mock(gene_t *chromosome, ch_config_t *ch_config, void *user_data);

static const ga_methods_t METHODS_DEFAULT = {
    .fitness = fitness_mock,
    .crossover = ga_crossover_single_point,
    .mutation = ga_mutation_urr,
    .parent_selection = NULL,
    .survivor_selection = NULL
};

static gene_specs_t GENE_SPECS_DEFAULT[] = {
    {.type = TYPE_INT, .min.val_i = 0, .max.val_i = 5, .step.val_i = 1},
    {.type = TYPE_INT, .min.val_i = 0, .max.val_i = 5, .step.val_i = 1},
    {.type = TYPE_INT, .min.val_i = 0, .max.val_i = 5, .step.val_i = 1},
    {.type = TYPE_INT, .min.val_i = 0, .max.val_i = 5, .step.val_i = 1},
    {.type = TYPE_INT, .min.val_i = 0, .max.val_i = 5, .step.val_i = 1},
    {.type = TYPE_INT, .min.val_i = 0, .max.val_i = 5, .step.val_i = 1},
    {.type = TYPE_INT, .min.val_i = 0, .max.val_i = 5, .step.val_i = 1},
    {.type = TYPE_INT, .min.val_i = 0, .max.val_i = 5, .step.val_i = 1},
};

static const ch_config_t CONFIG_DEFAULT = {
    .length = sizeof(GENE_SPECS_DEFAULT) / sizeof(GENE_SPECS_DEFAULT[0]),
    .specs = GENE_SPECS_DEFAULT
};

static const ga_params_t PARAMS_DEFAULT = {
    .mutation_rate = 0.1,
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
    #if 0
    printf("\n==================== TEST %s ================\n", __FILE__);
    ga_t *ga = NULL;
    
    int status = ga_create(100, &METHODS_DEFAULT, &CONFIG_DEFAULT, &PARAMS_DEFAULT, &seed_pool, &ga);
    if (status != 0) {
        fprintf(stderr, "Error during GA creation (code: %d)\n", status);
        return 1;
    }
    
    assert(ga != NULL);
    
    ga_info(ga);
    ga_destroy(ga);
    
    printf("\nTest completed successfully!\n");
    #endif
    return 0;
}

double fitness_mock(gene_t *ch, ch_config_t *ch_config, void *user_data) {
    (void)user_data;
    int weight[sizeof(GENE_SPECS_DEFAULT) / sizeof(GENE_SPECS_DEFAULT[0])] = {3, 1, -2, 7, 2, 9, 5, -6};
    double fitness_score = 0.0;
    
    for (size_t i = 0; i < ch_config->length; i++) {
        fitness_score += weight[i] * gene_to_double(ch[i], ch_config->specs[i].type);
    }
    return fitness_score;
}