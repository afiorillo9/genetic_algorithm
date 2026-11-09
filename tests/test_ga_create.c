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
 * @version 0.1.0
 * @date 2026-11-08
 * @last_modified 2026-11-09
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

#include"ga.h"
#include<stdio.h>


int fitness_default(void* user_data);
int crossover_default(void* user_data);
int mutation_default(void* user_data);
int parent_selection_default(void* user_data);
int survivor_selection_default(void* user_data);


static const ga_methods_t METHODS_DEFAULT = {
    .fitness = fitness_default,
    .crossover = crossover_default,
    .mutation = mutation_default,
    .parent_selection = parent_selection_default,
    .survivor_selection = survivor_selection_default
};

static gene_specs_t GENE_SPECS_DEFAULT[] = {
    {.type = GENE_INT, .min.next_i = 0, .max.next_i = 5, .step.next_i = 1},
    {.type = GENE_INT, .min.next_i = 0, .max.next_i = 5, .step.next_i = 1},
    {.type = GENE_INT, .min.next_i = 0, .max.next_i = 5, .step.next_i = 1},
    {.type = GENE_INT, .min.next_i = 0, .max.next_i = 5, .step.next_i = 1},
    {.type = GENE_INT, .min.next_i = 0, .max.next_i = 5, .step.next_i = 1},
    {.type = GENE_INT, .min.next_i = 0, .max.next_i = 5, .step.next_i = 1},
    {.type = GENE_INT, .min.next_i = 0, .max.next_i = 5, .step.next_i = 1},
    {.type = GENE_INT, .min.next_i = 0, .max.next_i = 5, .step.next_i = 1},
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

int main(void){
    ga_t *ga = NULL;
    
    int status = ga_create(100, &METHODS_DEFAULT, &CONFIG_DEFAULT, &PARAMS_DEFAULT, &ga);
    if (status != 0) {
        fprintf(stderr, "Errore durante la creazione del GA (codice: %d)\n", status);
        return 1;
    }
    
    assert(ga != NULL);
    
    ga_info(ga);
    ga_destroy(ga);
    
    printf("\nTest completato con successo!\n");
    return 0;
}

int fitness_default(void* user_data){
    (void)user_data;
    printf("\nuse fitness function");
    return 0;
}

int crossover_default(void* user_data){
    (void)user_data;
    printf("\nuse crossover function");
    return 0;
}

int mutation_default(void* user_data){
    (void)user_data;
    printf("\nuse mutation function");
    return 0;
}

int parent_selection_default(void* user_data){
    (void)user_data;
    printf("\nuse parent selection function");
    return 0;
}

int survivor_selection_default(void* user_data){
    (void)user_data;
    printf("\nuse survivor selection function");
    return 0;
}