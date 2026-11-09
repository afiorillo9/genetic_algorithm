/**
 * @file test_ga_init.c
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

 #include"ga.h"
 #include<stdio.h>
 #include<assert.h>


static const ga_methods_t METHODS_DEFAULT = {
    .fitness = NULL,
    .crossover = NULL,
    .mutation = NULL,
    .parent_selection = NULL,
    .survivor_selection = NULL
};
#if 0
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
#endif

static gene_specs_t GENE_SPECS_DEFAULT[] = {
    {.type = GENE_BOOL, .min.next_b = 0, .max.next_b = 1, .step.next_b = 1},
    {.type = GENE_DOUBLE, .min.next_d = 0, .max.next_d = 1, .step.next_d = 0.1},
    {.type = GENE_DOUBLE, .min.next_d = 0, .max.next_d = 1, .step.next_d = 0.1},
    {.type = GENE_BOOL, .min.next_b = 0, .max.next_b = 1, .step.next_b = 1},
    {.type = GENE_BOOL, .min.next_b = 0, .max.next_b = 1, .step.next_b = 1},
    {.type = GENE_BOOL, .min.next_b = 0, .max.next_b = 1, .step.next_b = 1},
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
    size_t seed = 12345;
    ga_init(ga, &seed, prng_family_default);
    printf("\n ==================== TEST %s ================\n", __FILE__);
    for(size_t i = 0; i < 50; i++){
        print_gene(ga->pop.chromosomes[i], &ga->ch_config.specs[i % ga->ch_config.length]);
        printf(", ");
    }
    ga_destroy(ga);
    
    printf("\nTest completato con successo!\n");
    return 0;
}