#include"ga_engine.h"
#include"ga_parent_selection.h"
#include"ga_crossover.h"
#include"ga_mutation.h"
#include"ga_survivor_selection.h"
#include"gene.h"

#include<stdio.h>

#define KNAPSACK_ITEMS 8

#define KNAPSACK_ITEMS 8

typedef struct {
    const double *weights;
    const double *values;
    size_t count;
    double capacity;
    double penalty_per_unit;
} knapsack_problem_t;

static const double weights[KNAPSACK_ITEMS] = { 2.0,  3.0,  4.0,  5.0,  1.0,  6.0,  2.5,  3.5 };
static const double values[KNAPSACK_ITEMS]  = { 6.0, 10.0, 12.0, 15.0,  4.0, 14.0,  7.0,  9.0 };

knapsack_problem_t knapsack_problem = {
    .weights = weights,
    .values = values,
    .count = KNAPSACK_ITEMS,
    .capacity = 15.0,
    .penalty_per_unit = 10.0
};

double knapsack_fitness(gene_t *chromosome, ch_config_t *ch_config, void *user_data) {
    const knapsack_problem_t *prob = (user_data != NULL) ? 
        (const knapsack_problem_t *)user_data : &knapsack_problem;
    if (chromosome == NULL || ch_config == NULL || prob == NULL) {
        return -1e9;
    }

    double total_weight = 0.0;
    double total_value = 0.0;

    for (size_t i = 0; i < prob->count && i < ch_config->length; i++) {
        double selected = gene_to_double(chromosome[i], ch_config->specs[i].type);
        if (selected != 0.0) {
            total_weight += prob->weights[i];
            total_value += prob->values[i];
        }
    }

    if (total_weight <= prob->capacity) {
        return total_value;
    }

    double excess = total_weight - prob->capacity;
    return total_value - prob->penalty_per_unit * excess;
}

ga_methods_t methods = {
    .fitness = knapsack_fitness,
    .parent_selection = ga_parent_selection_tournament_3,
    .crossover = ga_crossover_single_point,
    .mutation = ga_mutation_urr,
    .survivor_selection = ga_survivor_selection_tournament
};

gene_specs_t ch_specs[KNAPSACK_ITEMS] = {
    {.type = TYPE_BOOL, .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = TYPE_BOOL, .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = TYPE_BOOL, .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = TYPE_BOOL, .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = TYPE_BOOL, .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = TYPE_BOOL, .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = TYPE_BOOL, .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
    {.type = TYPE_BOOL, .min.val_b = 0, .max.val_b = 1, .step.val_b = 1},
};

ch_config_t config = {
    .length = KNAPSACK_ITEMS,
    .specs = ch_specs
};

ga_params_t params = {
    .mutation_rate = 0.01,
    .parent_selection_rate = 0.5,
    .parent_selection_size = 0,
    .parent_selection_indices = NULL,
};

ga_seed_t seeds[GA_SEED_COUNT] = {12345, 34567, 45678, 56789, 23456};
ga_seed_pool_t seed_pool = {
    .capacity = GA_SEED_COUNT,
    .seeds = seeds
};

ga_step_f steps[] = {
    ga_fitness,
    ga_parent_selection,
    ga_crossover,
    ga_mutation,
    ga_survivor_selection,
    NULL
};

void chromosome_print(gene_t *gene, ch_config_t config){
    printf("\n[");
    for(size_t i = 0; i < config.length; i++){
        gene_print(gene[i], &config.specs[i]);
        printf(" ");
    }
    printf("]");
}



int main(void){
    printf("\n main program");
    ga_t* ga = NULL;
    ga_status_t status = GA_OK;
    if((status = ga_create(1000, &methods, &config, &params, &seed_pool, &ga)) != GA_OK){
        fprintf(stderr, "\n %s", ga_strerror(status));
        return 1;
    }

    ga_init(ga, &ga->seed_pool.seeds[GA_SEED_INIT], prng_dispatch_default);
    ga_info(ga);

    if((status = ga_run(ga, steps, 1000, NULL)) != GA_OK){
        fprintf(stderr, "\n %s", ga_strerror(status));
        return 1;
    }

    ga_info(ga);
    ga_destroy(ga);

    #if 0
    //print first 10 chromosome
    for(int i = 0; i < 10; i++){
        gene_t* ch = ga_get_chromosome(ga->pop.chromosomes, ga->pop.size, ga->ch_config.length, i);
        chromosome_print(ch, ga->ch_config);
    }

    if((status = ga_fitness(ga, NULL)) != GA_OK) goto CLEAN_UP;

    //print 10 first fitness scores
    for(int i = 0; i < 10; i++){
        printf("\n %3.2f ", ga->pop.fitness_scores[i]);
    }

    if((status = ga_parent_selection(ga, NULL)) != GA_OK)
        goto CLEAN_UP;
    
    ga_info(ga);

    //print parent selection index
    for(size_t i = 0; i < ga->params.parent_selection_size; i++){
        printf("[%zu]%zu ",i, ga->params.parent_selection_indices[i]);
    }


    if((status = ga_crossover(ga, NULL)) != GA_OK)
        goto CLEAN_UP;

    if((status = ga_mutation(ga, NULL)) != GA_OK) goto CLEAN_UP;

    //print first 10 child cromosomes
    for(int i = 0; i < 10; i++){
        gene_t* ch = ga_get_chromosome(ga->pop.new_gen, ga->params.parent_selection_size, ga->ch_config.length, i);
        chromosome_print(ch, ga->ch_config);
    }
    
    if((status = ga_survivor_selection(ga, NULL)) != GA_OK)
        goto CLEAN_UP;

    ga_info(ga);
    ga_destroy(ga);
    printf("\n SUCCESS");
    return 0;

CLEAN_UP:
    fprintf(stderr,"\n%s",ga_strerror(status));
    ga_destroy(ga);
    return 1;
#endif
}