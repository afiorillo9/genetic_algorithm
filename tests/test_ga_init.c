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

 #include"ga_engine.h"
 #include"ga_mutation.h"
 #include<stdio.h>
 #include<assert.h>



ga_status_t parent_selection_test(double *fitness_scores, size_t size,size_t* index_list, size_t *count_ret, void* user_data);
double fitness_test(gene_t* chromosome, ch_config_t* ch_config, void* user_data);
size_t mutation_test(gene_t *ch, ch_config_t* config, rate_t mutation_rate, void* user_data);

static const ga_methods_t METHODS_DEFAULT = {
    .fitness = fitness_test,
    .crossover = NULL,
    .mutation = mutation_URR,
    .parent_selection = parent_selection_test,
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
    .mutation_rate = 0.3,
    .parent_selection_indices = NULL,
    .parent_selection_rate = 0.5,
    .parent_selection_size = 0
};


static seed_t seeds[] = {12345, 34567,45678, 6789, };
static const seed_pool_t seed_pool = {.capacity = sizeof(seeds) / sizeof(seeds[0]), .seeds = seeds};

int main(void){
    printf("\n ==================== TEST %s ================\n", __FILE__);
    ga_t *ga = NULL;
    int status = ga_create(100, &METHODS_DEFAULT, &CONFIG_DEFAULT, &PARAMS_DEFAULT, &seed_pool, &ga);
    if (status != 0) {
        fprintf(stderr, "Errore durante la creazione del GA (codice: %d)\n", status);
        return 1;
    }
    
    assert(ga != NULL);
    ga_init(ga, &ga->seed_pool.seeds[GA_SEED_INIT], prng_family_default);
    printf("\n chromosome[");
    for(size_t i = 0; i < ga->ch_config.length; i++){
        print_gene(ga->pop.chromosomes[i], &ga->ch_config.specs[i % ga->ch_config.length]);
        printf(", ");
    }
    printf("]");
    printf("\nmutation chromosome count %zu", mutation_URR(ga->pop.chromosomes, &ga->ch_config, ga->params.mutation_rate, NULL));

    ga_fitness(ga, NULL);
    ga_parent_selection(ga, NULL);
    ga_mutation(ga, NULL);
    ga_info(ga);
    ga_destroy(ga);
    
    printf("\nTest completato con successo!\n");
    return 0;
}

ga_status_t parent_selection_test(double *fitness_scores, size_t size,size_t* index_list, size_t *count_ret, void* user_data){
    (void)user_data;
    size_t parenrt_count = 0;
    for(size_t i = 0; i < size; i++){
        if(fitness_scores[i] > 0){
            index_list[parenrt_count++] = i;
        }
        if(parenrt_count >= *count_ret) return GA_ERR_OUT_OF_BOUNDS;
    }
    return GA_OK;
}

double fitness_test(gene_t* ch, ch_config_t* ch_config, void* user_data){
    (void)user_data;
    double fitness_score = 0;
    for(size_t i = 0; i < ch_config->length; i++){
        fitness_score += gene_to_double(ch[i], ch_config->specs[i].type);
    }
    return fitness_score;
}

size_t mutation_test(gene_t *ch, ch_config_t* config, rate_t mutation_rate, void* user_data){
    (void)ch;
    (void)config;
    (void)user_data;
    return 10;
}