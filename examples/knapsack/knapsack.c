/**
 * @file knapsack.c
 * @brief 0/1 Knapsack problem solved with a Genetic Algorithm and compared
 *        against Brute Force.
 * @details Models a 24-item capacity-constrained knapsack problem using a
 *          24-bit boolean chromosome with linear excess-weight penalty,
 *          running a 10-generation GA pipeline and benchmarking execution
 *          time against an exhaustive bitmask search.
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.2.0
 * @date 26-11-20
 * @last_modified 26-12-02
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - 24-gene GENE_BOOL chromosome encoding item selection with capacity penalty
 *   fitness.
 * - Configurable GA pipeline (tournament-3 selection, single-point crossover,
 *   URR mutation, tournament survivor selection).
 * - Exhaustive brute-force solver and monotonic clock timing comparison
 *   between GA and brute force.
 * - Post-run decoding of the best GA individual: bitmask, selected item list,
 *   total value, total weight, excess, raw fitness.
 * - Side-by-side comparison (GA vs BF): value ratio, solution identity,
 *   timing speedup.
 *
 * @note Uses a fixed 24-item weight/value dataset with capacity 15.0 and
 *       penalty_per_unit 10.0.
 */

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include "ga_crossover.h"
#include "ga_engine.h"
#include "ga_init.h"
#include "ga_mutation.h"
#include "ga_parent_selection.h"
#include "ga_survivor_selection.h"

#define KNAPSACK_ITEMS 24

// ======================== PROBLEM DEFINITION =========================

typedef struct {
    const double* weights;
    const double* values;
    size_t count;
    double capacity;
    double penalty_per_unit;
} knapsack_problem_t;

static const double weights[KNAPSACK_ITEMS] = {
    2.0, 3.0, 4.0, 5.0, 1.0, 6.0, 2.5, 3.5, 2.0, 3.0, 4.0, 5.0,
    1.0, 6.0, 2.5, 3.5, 2.0, 3.0, 4.0, 5.0, 1.0, 6.0, 2.5, 3.5};
static const double values[KNAPSACK_ITEMS] = {
    6.0, 10.0, 12.0, 15.0, 4.0, 14.0, 7.0,  9.0,  6.0, 10.0, 12.0, 15.0,
    4.0, 14.0, 7.0,  9.0,  6.0, 10.0, 12.0, 15.0, 4.0, 14.0, 7.0,  9.0};

static knapsack_problem_t knapsack_problem = {.weights = weights,
                                              .values = values,
                                              .count = KNAPSACK_ITEMS,
                                              .capacity = 15.0,
                                              .penalty_per_unit = 10.0};

// ======================== FITNESS ====================================

double knapsack_fitness(gene_t* chromosome, ch_config_t* ch_config,
                        void* user_data) {
    const knapsack_problem_t* prob = (user_data != NULL)
                                         ? (const knapsack_problem_t*)user_data
                                         : &knapsack_problem;
    if (chromosome == NULL || ch_config == NULL || prob == NULL) {
        return -1e9;
    }

    double total_weight = 0.0;
    double total_value = 0.0;

    for (size_t i = 0; i < prob->count && i < ch_config->length; i++) {
        double selected =
            gene_to_double(chromosome[i], ch_config->specs[i].type);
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

//================== GA METHODS / CONFIG / SEEDS / PIPELINE ============

static ga_methods_t methods = {
    .init = init_random,
    .fitness = knapsack_fitness,
    .parent_selection = ga_parent_selection_tournament_3,
    .crossover = ga_crossover_single_point,
    .mutation = ga_mutation_urr,
    .survivor_selection = ga_survivor_selection_tournament,
};

static gene_specs_t ch_specs[KNAPSACK_ITEMS] = {
    GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL,
    GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL,
    GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL,
    GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL};

static ch_config_t config = {.length = KNAPSACK_ITEMS, .specs = ch_specs};

static ga_params_t params = {
    .mutation_rate = 0.01,
    .parent_selection_rate = 0.5,
    .parent_selection_size = 0,
    .parent_selection_indices = NULL,
};

static ga_seed_t seeds[GA_SEED_COUNT] = {12345, 34567, 45678, 56789, 23456};
static ga_seed_pool_t seed_pool = {.capacity = GA_SEED_COUNT, .seeds = seeds};

static ga_pipeline_t pipeline[] = {{ga_parent_selection, NULL},
                                   {ga_crossover, NULL},
                                   {ga_mutation, NULL},
                                   {ga_survivor_selection, NULL},
                                   {ga_fitness, &knapsack_problem}};

//===================== TIMING HELPERS =================================

static double elapsed_ms(const struct timespec* start,
                         const struct timespec* end) {
    double sec = (double)(end->tv_sec - start->tv_sec);
    double nsec = (double)(end->tv_nsec - start->tv_nsec);
    return sec * 1000.0 + nsec / 1e6;
}

//======================== BRUTE FORCE =================================

typedef struct knapsack_bf_result_t {
    double best_value;
    double best_weight;
    uint64_t best_mask;
    uint64_t evaluated_states;
} knapsack_bf_result_t;

static knapsack_bf_result_t knapsack_bruteforce(
    const knapsack_problem_t* prob) {
    knapsack_bf_result_t res = {.best_value = 0.0,
                                .best_weight = 0.0,
                                .best_mask = 0ULL,
                                .evaluated_states = 0ULL};

    if (prob == NULL || prob->weights == NULL || prob->values == NULL ||
        prob->count == 0 || prob->count >= 64) {
        return res;
    }

    uint64_t total_states = 1ULL << prob->count;
    res.evaluated_states = total_states;

    for (uint64_t mask = 0ULL; mask < total_states; mask++) {
        double total_weight = 0.0;
        double total_value = 0.0;

        for (size_t i = 0; i < prob->count; i++) {
            if ((mask >> i) & 1ULL) {
                total_weight += prob->weights[i];
                total_value += prob->values[i];
            }
        }

        if (total_weight <= prob->capacity && total_value > res.best_value) {
            res.best_value = total_value;
            res.best_weight = total_weight;
            res.best_mask = mask;
        }
    }

    return res;
}

//=============== BEST-CHROMOSOME EXTRACTION & DECODING =================
typedef struct {
    size_t index;
    double fitness;
    double total_value;
    double total_weight;
    uint64_t mask;
} knapsack_solution_t;

static knapsack_solution_t knapsack_decode(const gene_t* chromosome,
                                           const knapsack_problem_t* prob) {
    knapsack_solution_t sol = {0};
    sol.mask = 0ULL;

    for (size_t i = 0; i < prob->count; ++i) {
        double selected = gene_to_double(chromosome[i], TYPE_BOOL);
        if (selected != 0.0) {
            sol.mask |= (1ULL << i);
            sol.total_weight += prob->weights[i];
            sol.total_value += prob->values[i];
        }
    }

    double excess = (sol.total_weight > prob->capacity)
                        ? (sol.total_weight - prob->capacity)
                        : 0.0;
    sol.fitness = sol.total_value - prob->penalty_per_unit * excess;

    return sol;
}

static knapsack_solution_t knapsack_best_of(const ga_t* ga,
                                            const knapsack_problem_t* prob) {
    knapsack_solution_t best = {0};
    best.index = SIZE_MAX;
    best.fitness = -1e18;

    for (size_t i = 0; i < ga->pop.size; ++i) {
        if (ga->pop.fitness_scores[i] > best.fitness) {
            best.fitness = ga->pop.fitness_scores[i];
            best.index = i;
        }
    }

    if (best.index == SIZE_MAX) {
        return best;
    }

    const gene_t* chrom = ga_get_chromosome(ga->pop.chromosomes, ga->pop.size,
                                            ga->ch_config.length, best.index);
    knapsack_solution_t decoded = knapsack_decode(chrom, prob);
    decoded.index = best.index;
    decoded.fitness = best.fitness;

    return decoded;
}

static void print_mask_binary(uint64_t mask, size_t nbits) {
    for (size_t i = nbits; i-- > 0;) {
        putchar(((mask >> i) & 1ULL) ? '1' : '0');
        if (i > 0 && (i % 4) == 0) putchar(' ');
    }
}

static void print_selected_items(uint64_t mask, size_t nbits) {
    int first = 1;
    for (size_t i = 0; i < nbits; ++i) {
        if ((mask >> i) & 1ULL) {
            if (!first) putchar(' ');
            printf("%zu", i);
            first = 0;
        }
    }
    if (first) printf("(none)");
}

//============================ MAIN ===============================

int main(void) {
    struct timespec ga_start, ga_end;
    struct timespec run_start, run_end;
    struct timespec bf_start, bf_end;
    ga_t* ga = NULL;
    ga_status_t status = GA_OK;

    // create
    clock_gettime(CLOCK_MONOTONIC, &ga_start);
    status = ga_create(500, &methods, &config, &params, &seed_pool, &ga);
    if (status != GA_OK) {
        fprintf(stderr, "\n ga_create failed: %s", ga_strerror(status));
        return 1;
    }

    // init
    ga_init_ctx_t init_ctx = {.dispatcher = NULL,
                              .prng_range = NULL,
                              .seed_ptr = &seeds[GA_SEED_INIT],
                              .user_data = &knapsack_problem};

    status = ga_init(ga, &init_ctx);
    if (status != GA_OK) {
        fprintf(stderr, "\n ga_init failed: %s", ga_strerror(status));
        ga_destroy(ga);
        return 1;
    }

    // run
    size_t pipeline_size = sizeof(pipeline) / sizeof(pipeline[0]);
    clock_gettime(CLOCK_MONOTONIC, &run_start);
    status = ga_run(ga, pipeline, pipeline_size, 10, NULL);
    if (status != GA_OK) {
        fprintf(stderr, "\n ga_run failed: %s", ga_strerror(status));
        ga_destroy(ga);
        return 1;
    }
    clock_gettime(CLOCK_MONOTONIC, &run_end);

    knapsack_solution_t ga_best = knapsack_best_of(ga, &knapsack_problem);

#ifndef QUIET
    ga_info(ga);
#endif

    ga_destroy(ga);
    clock_gettime(CLOCK_MONOTONIC, &ga_end);

    // brute force
    clock_gettime(CLOCK_MONOTONIC, &bf_start);
    knapsack_bf_result_t bf = knapsack_bruteforce(&knapsack_problem);
    clock_gettime(CLOCK_MONOTONIC, &bf_end);

    double ga_total_ms = elapsed_ms(&ga_start, &ga_end);
    double ga_run_ms = elapsed_ms(&run_start, &run_end);
    double bf_ms = elapsed_ms(&bf_start, &bf_end);

    // report
    printf(
        "\n"
        "====================================================================="
        "\n"
        "           0/1 KNAPSACK  (GA vs BRUTE FORCE)\n"
        "====================================================================="
        "\n");
    printf("  Items          : %zu\n", knapsack_problem.count);
    printf("  Capacity       : %.2f\n", knapsack_problem.capacity);
    printf("  Penalty / unit : %.2f\n", knapsack_problem.penalty_per_unit);
    printf("  Population     : 500 individuals\n");
    printf("  Generations    : 10\n");

    printf(
        "\n--------------------------------------------------------------------"
        "-"
        "\n");
    printf("  Item  Weight  Value\n");
    printf(
        "---------------------------------------------------------------------"
        "\n");
    for (size_t i = 0; i < knapsack_problem.count; ++i) {
        printf("  %4zu   %5.2f  %5.2f\n", i, knapsack_problem.weights[i],
               knapsack_problem.values[i]);
    }

    printf(
        "\n--------------------------------------------------------------------"
        "-"
        "\n");
    printf("  GA BEST INDIVIDUAL\n");
    printf(
        "---------------------------------------------------------------------"
        "\n");
    if (ga_best.index == SIZE_MAX) {
        printf("  (no individual in population)\n");
    } else {
        double excess = (ga_best.total_weight > knapsack_problem.capacity)
                            ? (ga_best.total_weight - knapsack_problem.capacity)
                            : 0.0;
        printf("  Population index : %zu\n", ga_best.index);
        printf("  Chromosome       : ");
        print_mask_binary(ga_best.mask, knapsack_problem.count);
        printf("  (0x%06llX)\n", (unsigned long long)ga_best.mask);
        printf("  Selected items   : ");
        print_selected_items(ga_best.mask, knapsack_problem.count);
        printf("\n");
        printf("  Total value      : %.4f\n", ga_best.total_value);
        printf("  Total weight     : %.4f / %.2f%s\n", ga_best.total_weight,
               knapsack_problem.capacity,
               (excess > 0.0) ? "   [OVER CAPACITY]" : "");
        if (excess > 0.0) {
            printf("  Excess weight    : %.4f\n", excess);
            printf("  Penalty          : %.4f\n",
                   knapsack_problem.penalty_per_unit * excess);
        }
        printf("  Fitness (raw)    : %.4f\n", ga_best.fitness);
    }

    printf(
        "\n--------------------------------------------------------------------"
        "-"
        "\n");
    printf("  BRUTE FORCE BEST (exhaustive, 2^%zu states)\n",
           knapsack_problem.count);
    printf(
        "---------------------------------------------------------------------"
        "\n");
    printf("  Chromosome       : ");
    print_mask_binary(bf.best_mask, knapsack_problem.count);
    printf("  (0x%06llX)\n", (unsigned long long)bf.best_mask);
    printf("  Selected items   : ");
    print_selected_items(bf.best_mask, knapsack_problem.count);
    printf("\n");
    printf("  Total value      : %.4f\n", bf.best_value);
    printf("  Total weight     : %.4f / %.2f\n", bf.best_weight,
           knapsack_problem.capacity);
    printf("  States evaluated : %llu\n",
           (unsigned long long)bf.evaluated_states);

    printf(
        "\n--------------------------------------------------------------------"
        "-"
        "\n");
    printf("  COMPARISON\n");
    printf(
        "---------------------------------------------------------------------"
        "\n");
    printf("  GA value         : %.4f\n", ga_best.total_value);
    printf("  BF value         : %.4f\n", bf.best_value);
    if (bf.best_value > 0.0) {
        double ratio = ga_best.total_value / bf.best_value * 100.0;
        printf("  GA / BF          : %.2f %%\n", ratio);
    }
    printf("  Same solution    : %s\n",
           (ga_best.mask == bf.best_mask) ? "yes" : "no");

    printf(
        "\n--------------------------------------------------------------------"
        "-"
        "\n");
    printf("  TIMING\n");
    printf(
        "---------------------------------------------------------------------"
        "\n");
    printf("  GA total         : %10.4f ms   (create + init + run + destroy)\n",
           ga_total_ms);
    printf("  GA run           : %10.4f ms   (10 generations)\n", ga_run_ms);
    printf("  Brute force      : %10.4f ms   (%llu states)\n", bf_ms,
           (unsigned long long)bf.evaluated_states);
    if (ga_run_ms > 0.0) {
        printf("  Speedup (BF / GA): %10.1fx\n", bf_ms / ga_run_ms);
    }
    printf(
        "====================================================================="
        "\n");

    return EXIT_SUCCESS;
}