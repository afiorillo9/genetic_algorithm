/**
 * @file test_ga_run.c
 * @brief 
 * @details 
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
 
 *
 * @note 
 */

#include "ga_engine.h"
#include "ga_mutation.h"
#include "ga_crossover.h"
#include "ga_parent_selection.h"
#include "gene.h"
#include <stdio.h>
#include <assert.h>

double fitness_mock(gene_t *chromosome, ch_config_t *ch_config, void *user_data);
ga_status_t survivor_selection_mock(gene_t *pop, double *fitness_scores, size_t size, gene_t *new_gen, size_t new_gen_size, void *user_data);
ga_status_t parent_selection_mock(double *fitness_scores, size_t size, size_t *index_list, size_t *count_ret, void *user_data);

static const ga_methods_t METHODS_DEFAULT = {
    .fitness = fitness_mock,
    .parent_selection = parent_selection_mock,
    .crossover = ga_crossover_single_point,
    .mutation = ga_mutation_urr,
    .survivor_selection = survivor_selection_mock
};

static gene_specs_t GENE_SPECS_DEFAULT[] = {
    {.type = TYPE_BOOL, .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = TYPE_BOOL, .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = TYPE_BOOL, .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = TYPE_BOOL, .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = TYPE_INT, .min.val_i = 0, .max.val_i = 10, .step.val_i = 1},
    {.type = TYPE_UINT, .min.val_u = 0, .max.val_u = 7, .step.val_u = 1},
    {.type = TYPE_DOUBLE, .min.val_d = 0.0, .max.val_d = 1.0, .step.val_d = 1.0},
    {.type = TYPE_BOOL, .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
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

static ga_seed_t seeds[] = {76476, 34567, 45678, 6789};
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
    
    if((status = ga_init(ga, &ga->seed_pool.seeds[GA_SEED_INIT], prng_dispatch_default))) 
        ga_strerror(status);
    if((status = ga_run(ga, NULL, 100, NULL))) 
        ga_strerror(status);

    ga_info(ga);
    ga_destroy(ga);
    
    printf("\nTest completed successfully!\n");
    #endif
    return 0;
}

double fitness_mock(gene_t *ch, ch_config_t *ch_config, void *user_data) {
    (void)user_data;
    int weight[] = {3, 1, -2, 7, 2, 9, 5, -6};
    if(sizeof(weight) / sizeof(weight[0]) != ch_config->length) {
        printf("\n error pesi non consoni al problema");
        return 0;
    }
    double fitness_score = 0.0;
    
    for (size_t i = 0; i < ch_config->length; i++) {
        fitness_score += (double)weight[i] * gene_to_double(ch[i], ch_config->specs[i].type);
    }
    return fitness_score;
}

ga_status_t survivor_selection_mock(gene_t *pop, double *fitness_scores, 
    size_t size, gene_t *new_gen, size_t new_gen_size, void *user_data){
    (void)pop;
    (void)fitness_scores;
    (void)size;
    (void)new_gen;
    (void)new_gen_size;
    (void)user_data;
    return GA_OK;
}
ga_status_t parent_selection_mock(double *fitness_scores, size_t size, size_t *index_list, size_t *count_ret, void *user_data){
    (void)fitness_scores;
    (void)size;
    (void)user_data;
    if(index_list == NULL || count_ret == NULL) return GA_ERR_NULL_POINTER;
    for(size_t i = 0; i < *count_ret; i++){
        index_list[i] = rand() % size;
    }
    return  GA_OK;
}