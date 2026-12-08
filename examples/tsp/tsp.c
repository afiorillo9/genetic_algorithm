/**
 * @file tsp.c
 * @brief Travelling Salesman Problem (TSP) solved with a Genetic Algorithm and
 *        pruned Brute Force.
 * @details Solves a 12-city symmetric TSP instance using an 11-gene
 *          permutation chromosome with fixed start/end city 0, OX1 crossover,
 *          inversion mutation, and 100 generations, comparing runtime and tour
 *          length against a branch-and-bound brute-force search. The best tour
 *          found by the GA is exported to a Graphviz `.dot` file for visual
 *          inspection (GA tour in red, BF tour in green, all other edges in
 *          light grey).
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
 * - Permutation-based GA pipeline (init_permutation, tournament-3 selection,
 *   OX1 crossover, inversion mutation).
 * - Closed-tour fitness evaluation with fixed origin city 0 and negative total
 *   distance objective.
 * - Exact branch-and-bound brute-force solver with execution timing comparison.
 * - Graphviz `.dot` export: GA tour (red), BF tour (green), background graph
 *   (light grey).
 *
 * @note Brute force is guarded by TSP_BF_MAX_CITIES (13) to avoid combinatorial
 *       blow-up. The `.dot` file is always written (also when BF is skipped);
 *       render it with `dot -Tpng tsp_solution.dot -o tsp_solution.png`.
 */

#include <float.h>
#include <stdbool.h>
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
#include "gene.h"

// ============================= DEFINITION PROBLEM
// =============================

#define TSP_CITIES 12
#define TSP_PERM_LEN (TSP_CITIES - 1)
#define TSP_BF_MAX_CITIES 13
#define TSP_DOT_PATH "examples/tsp/output/tsp_solution.dot"

typedef struct {
    const double* dist;
    size_t num_cities;
} tsp_problem_t;

static const double tsp_dist[TSP_CITIES * TSP_CITIES] = {
    /*  0    1     2     3     4     5     6     7     8     9    10    11  */
    0.0,  12.0, 18.0, 25.0, 30.0, 22.0, 14.0, 19.0,
    27.0, 16.0, 21.0, 24.0, 12.0, 0.0,  10.0, 20.0,
    28.0, 24.0, 16.0, 21.0, 23.0, 14.0, 19.0, 22.0, /*  1 */
    18.0, 10.0, 0.0,  15.0, 22.0, 19.0, 13.0, 17.0,
    20.0, 11.0, 16.0, 18.0, /*  2 */
    25.0, 20.0, 15.0, 0.0,  11.0, 14.0, 18.0, 12.0,
    16.0, 17.0, 13.0, 15.0, /*  3 */
    30.0, 28.0, 22.0, 11.0, 0.0,  9.0,  21.0, 15.0,
    13.0, 20.0, 14.0, 12.0, /*  4 */
    22.0, 24.0, 19.0, 14.0, 9.0,  0.0,  17.0, 11.0,
    10.0, 15.0, 12.0, 9.0, /*  5 */
    14.0, 16.0, 13.0, 18.0, 21.0, 17.0, 0.0,  12.0,
    18.0, 8.0,  14.0, 19.0, /*  6 */
    19.0, 21.0, 17.0, 12.0, 15.0, 11.0, 12.0, 0.0,
    8.0,  13.0, 9.0,  11.0, /*  7 */
    27.0, 23.0, 20.0, 16.0, 13.0, 10.0, 18.0, 8.0,
    0.0,  16.0, 11.0, 8.0, /*  8 */
    16.0, 14.0, 11.0, 17.0, 20.0, 15.0, 8.0,  13.0,
    16.0, 0.0,  10.0, 15.0, /*  9 */
    21.0, 19.0, 16.0, 13.0, 14.0, 12.0, 14.0, 9.0,
    11.0, 10.0, 0.0,  7.0, /* 10 */
    24.0, 22.0, 18.0, 15.0, 12.0, 9.0,  19.0, 11.0,
    8.0,  15.0, 7.0,  0.0, /* 11 */
};

static tsp_problem_t tsp_problem = {.dist = tsp_dist, .num_cities = TSP_CITIES};

static inline double tsp_edge_cost(const tsp_problem_t* prob, size_t u,
                                   size_t v) {
    return prob->dist[u * prob->num_cities + v];
}

/* ========================= FITNESS =================================== */

double tsp_fitness(gene_t* chromosome, ch_config_t* ch_config,
                   void* user_data) {
    const tsp_problem_t* prob =
        (user_data != NULL) ? (const tsp_problem_t*)user_data : &tsp_problem;
    if (chromosome == NULL || ch_config == NULL || prob == NULL ||
        prob->dist == NULL) {
        return -DBL_MAX;
    }
    if (ch_config->length + 1 != prob->num_cities || prob->num_cities < 2) {
        return -DBL_MAX;
    }

    size_t prev_city = 0;
    double total_dist = 0.0;

    for (size_t i = 0; i < ch_config->length; i++) {
        size_t next_city = (size_t)chromosome[i].val_u64 + 1;
        if (next_city == 0 || next_city >= prob->num_cities) {
            return -DBL_MAX;
        }
        total_dist += tsp_edge_cost(prob, prev_city, next_city);
        prev_city = next_city;
    }

    total_dist += tsp_edge_cost(prob, prev_city, 0);
    return -total_dist;
}

// ========================== SETTING GA =============================

static ga_methods_t methods = {
    .init = init_permutation,
    .fitness = tsp_fitness,
    .parent_selection = ga_parent_selection_tournament_3,
    .crossover = ga_crossover_permutation,
    .mutation = ga_mutation_inversion,
    .survivor_selection = ga_survivor_selection_tournament,
};

static gene_specs_t ch_specs[TSP_PERM_LEN] = {
    GENE_UINT(0, TSP_PERM_LEN - 1), GENE_UINT(0, TSP_PERM_LEN - 1),
    GENE_UINT(0, TSP_PERM_LEN - 1), GENE_UINT(0, TSP_PERM_LEN - 1),
    GENE_UINT(0, TSP_PERM_LEN - 1), GENE_UINT(0, TSP_PERM_LEN - 1),
    GENE_UINT(0, TSP_PERM_LEN - 1), GENE_UINT(0, TSP_PERM_LEN - 1),
    GENE_UINT(0, TSP_PERM_LEN - 1), GENE_UINT(0, TSP_PERM_LEN - 1),
    GENE_UINT(0, TSP_PERM_LEN - 1),
};

static ch_config_t config = {.length = TSP_PERM_LEN, .specs = ch_specs};

static ga_params_t params = {
    .mutation_rate = 0.2,
    .parent_selection_rate = 0.5,
    .parent_selection_size = 0,
    .parent_selection_indices = NULL,
};

static ga_seed_t seeds[GA_SEED_COUNT] = {12345, 34567, 45678, 56789, 23456};
static ga_seed_pool_t seed_pool = {.capacity = GA_SEED_COUNT, .seeds = seeds};

static ga_pipeline_t pipeline[] = {
    {ga_parent_selection, NULL}, {ga_crossover, NULL},
    {ga_mutation, NULL},         {ga_survivor_selection, NULL},
    {ga_fitness, &tsp_problem},
};

// ========================== TIMING ================================

static double elapsed_ms(const struct timespec* start,
                         const struct timespec* end) {
    double sec = (double)(end->tv_sec - start->tv_sec);
    double nsec = (double)(end->tv_nsec - start->tv_nsec);
    return sec * 1000.0 + nsec / 1e6;
}

// ========================== BRUTE FORCE ===========================

typedef struct {
    double best_distance;
    uint64_t evaluated_tours;
    size_t best_tour[TSP_CITIES];
    bool ran;
} tsp_bf_result_t;

static void tsp_bf_permute(const tsp_problem_t* prob, size_t* perm,
                           size_t perm_len, size_t depth, double current_dist,
                           size_t* best_perm, tsp_bf_result_t* res) {
    if (depth == perm_len) {
        size_t last_city = (perm_len > 0) ? perm[perm_len - 1] : 0;
        double full_dist = current_dist + tsp_edge_cost(prob, last_city, 0);
        res->evaluated_tours++;
        if (full_dist < res->best_distance) {
            res->best_distance = full_dist;
            /* Save the best tour: 0, perm[0], perm[1], ..., perm[perm_len-1] */
            best_perm[0] = 0;
            for (size_t i = 0; i < perm_len; i++) best_perm[i + 1] = perm[i];
        }
        return;
    }

    size_t prev_city = (depth == 0) ? 0 : perm[depth - 1];
    for (size_t i = depth; i < perm_len; i++) {
        size_t tmp = perm[depth];
        perm[depth] = perm[i];
        perm[i] = tmp;

        double next_dist =
            current_dist + tsp_edge_cost(prob, prev_city, perm[depth]);
        if (next_dist < res->best_distance) {
            tsp_bf_permute(prob, perm, perm_len, depth + 1, next_dist,
                           best_perm, res);
        }

        tmp = perm[depth];
        perm[depth] = perm[i];
        perm[i] = tmp;
    }
}

static tsp_bf_result_t tsp_bruteforce(const tsp_problem_t* prob) {
    tsp_bf_result_t res = {
        .best_distance = DBL_MAX,
        .evaluated_tours = 0ULL,
        .ran = false,
    };
    for (size_t i = 0; i < TSP_CITIES; i++) res.best_tour[i] = 0;

    if (prob == NULL || prob->dist == NULL || prob->num_cities < 2 ||
        prob->num_cities > TSP_BF_MAX_CITIES) {
        return res;
    }

    size_t perm_len = prob->num_cities - 1;
    size_t* perm = malloc(perm_len * sizeof(size_t));
    size_t* best_perm = malloc(prob->num_cities * sizeof(size_t));
    if (perm == NULL || best_perm == NULL) {
        free(perm);
        free(best_perm);
        return res;
    }

    for (size_t i = 0; i < perm_len; i++) perm[i] = i + 1;
    best_perm[0] = 0;

    res.ran = true;
    tsp_bf_permute(prob, perm, perm_len, 0, 0.0, best_perm, &res);

    for (size_t i = 0; i < prob->num_cities; i++)
        res.best_tour[i] = best_perm[i];

    free(perm);
    free(best_perm);
    return res;
}

// ===================== GA BEST EXTRACTION & DECODING ==============

typedef struct {
    size_t index;
    double fitness;  // fitness score = -distance
    double total_distance;
    size_t tour[TSP_CITIES];
} tsp_solution_t;

static tsp_solution_t tsp_decode(const gene_t* chromosome,
                                 const tsp_problem_t* prob) {
    tsp_solution_t sol = {0};
    sol.tour[0] = 0;
    for (size_t i = 0; i < prob->num_cities - 1; i++) {
        sol.tour[i + 1] = (size_t)chromosome[i].val_u64 + 1;
    }

    double total = 0.0;
    for (size_t i = 0; i < prob->num_cities; i++) {
        size_t u = sol.tour[i];
        size_t v = sol.tour[(i + 1) % prob->num_cities];
        total += tsp_edge_cost(prob, u, v);
    }
    sol.total_distance = total;
    sol.fitness = -total;
    return sol;
}

static tsp_solution_t tsp_best_of(const ga_t* ga, const tsp_problem_t* prob) {
    tsp_solution_t best = {0};
    best.index = SIZE_MAX;
    best.fitness = -DBL_MAX;

    for (size_t i = 0; i < ga->pop.size; ++i) {
        if (ga->pop.fitness_scores[i] > best.fitness) {
            best.fitness = ga->pop.fitness_scores[i];
            best.index = i;
        }
    }

    if (best.index == SIZE_MAX) return best;

    const gene_t* chrom = ga_get_chromosome(ga->pop.chromosomes, ga->pop.size,
                                            ga->ch_config.length, best.index);
    tsp_solution_t decoded = tsp_decode(chrom, prob);
    decoded.index = best.index;
    decoded.fitness = best.fitness; /* engine's value, should match */
    return decoded;
}

// ===================== GRAPHVIZ EXPORT ===============================

#define TSP_COLOR_GA_TOUR "#d62727"
#define TSP_COLOR_BF_TOUR "#2ca02c"
#define TSP_COLOR_BG_EDGE "#d0d0d0"
#define TSP_COLOR_NODE "#1f77b4"
#define TSP_COLOR_NODE_FONT "#ffffff"

static bool tsp_tour_equal(const size_t* a, const size_t* b, size_t n) {
    bool forward = true;
    bool backward = true;
    for (size_t i = 0; i < n; i++) {
        if (a[i] != b[i]) {
            forward = false;
            break;
        }
    }
    for (size_t i = 0; i < n; i++) {
        if (a[i] != b[n - 1 - i]) {
            backward = false;
            break;
        }
    }
    return forward || backward;
}

typedef enum {
    TSP_DOT_MODE_GA_ONLY,
    TSP_DOT_MODE_BF_ONLY,
    TSP_DOT_MODE_BOTH, /* GA on top, BF underneath, faded */
} tsp_dot_mode_t;

static void tsp_write_dot_mode(const char* path, const tsp_problem_t* prob,
                               const tsp_solution_t* ga_sol,
                               const tsp_bf_result_t* bf_res,
                               tsp_dot_mode_t mode) {
    FILE* f = fopen(path, "w");
    if (f == NULL) {
        fprintf(stderr, "warning: could not open '%s'\n", path);
        return;
    }

    bool show_ga =
        (mode == TSP_DOT_MODE_GA_ONLY) || (mode == TSP_DOT_MODE_BOTH);
    bool show_bf =
        (mode == TSP_DOT_MODE_BF_ONLY) || (mode == TSP_DOT_MODE_BOTH);

    /* Colors depend on mode. */
    const char* ga_color = TSP_COLOR_GA_TOUR; /* red */
    const char* bf_color = (mode == TSP_DOT_MODE_BOTH)
                               ? "#98df8a"          /* faded green for BOTH */
                               : TSP_COLOR_BF_TOUR; /* vivid green otherwise */

    fprintf(f,
            "digraph tsp {\n"
            "    layout=fdp;\n"
            "    overlap=false;\n"
            "    sep=0.6;\n"
            "    esep=0.4;\n"
            "    splines=true;\n"
            "    outputorder=edgesfirst;\n"
            "    rankdir=LR;\n"
            "    node [shape=circle, style=filled, fillcolor=\"%s\",\n"
            "          fontcolor=\"%s\", fontname=\"Helvetica\", width=0.6,\n"
            "          fixedsize=true];\n"
            "    edge [fontname=\"Helvetica\", fontsize=9];\n"
            "    label=\"TSP %zu cities — %s\";\n"
            "    labelloc=t;\n\n",
            TSP_COLOR_NODE, TSP_COLOR_NODE_FONT, prob->num_cities,
            (mode == TSP_DOT_MODE_GA_ONLY)   ? "GA tour (red)"
            : (mode == TSP_DOT_MODE_BF_ONLY) ? "BF tour (green)"
                                             : "GA (red) vs BF (faded green)");

    for (size_t i = 0; i < prob->num_cities; i++) {
        fprintf(f, "    C%zu [label=\"%zu\"];\n", i, i);
    }
    fprintf(f, "\n");

    /* --- BF first, so it renders UNDER the GA in BOTH mode --- */
    if (show_bf) {
        for (size_t i = 0; i < prob->num_cities; i++) {
            size_t u = bf_res->best_tour[i];
            size_t v = bf_res->best_tour[(i + 1) % prob->num_cities];
            double d = tsp_edge_cost(prob, u, v);
            if (mode == TSP_DOT_MODE_BOTH) {
                fprintf(f,
                        "    C%zu -> C%zu [color=\"%s\", penwidth=1.5, "
                        "label=\"%.1f (BF)\"];\n",
                        u, v, bf_color, d);
            } else {
                fprintf(f,
                        "    C%zu -> C%zu [color=\"%s\", penwidth=2.5, "
                        "style=dashed, label=\"%.1f\"];\n",
                        u, v, bf_color, d);
            }
        }
    }

    /* --- GA on top, always solid and thick --- */
    if (show_ga) {
        for (size_t i = 0; i < prob->num_cities; i++) {
            size_t u = ga_sol->tour[i];
            size_t v = ga_sol->tour[(i + 1) % prob->num_cities];
            double d = tsp_edge_cost(prob, u, v);
            fprintf(f,
                    "    C%zu -> C%zu [color=\"%s\", penwidth=3.0, "
                    "label=\"%.1f (GA)\"];\n",
                    u, v, ga_color, d);
        }
    }

    fprintf(f, "}\n");
    fclose(f);
}

// ==================== CONSOLE REPORT HELPERS =========================

static void print_tour_line(const char* label, const size_t* tour, size_t n,
                            const tsp_problem_t* prob) {
    printf("  %-8s : ", label);
    for (size_t i = 0; i < n; i++) {
        if (i > 0) printf(" -> ");
        printf("%zu", tour[i]);
    }
    printf(" -> 0");
    (void)prob;
    printf("\n");
}

// ============================ MAIN ===================================
#define TSP_PATH "examples/tsp/output/"

int main(void) {
    struct timespec ga_start, ga_end;
    struct timespec run_start, run_end;
    struct timespec bf_start, bf_end;
    ga_t* ga = NULL;
    ga_status_t status = GA_OK;

    // create
    clock_gettime(CLOCK_MONOTONIC, &ga_start);
    status = ga_create(200, &methods, &config, &params, &seed_pool, &ga);
    if (status != GA_OK) {
        fprintf(stderr, "ga_create failed: %s\n", ga_strerror(status));
        return EXIT_FAILURE;
    }

    // init
    ga_init_ctx_t init_ctx = {.dispatcher = NULL,
                              .prng_range = NULL,
                              .seed_ptr = &seeds[GA_SEED_INIT],
                              .user_data = &tsp_problem};

    status = ga_init(ga, &init_ctx);
    if (status != GA_OK) {
        fprintf(stderr, "ga_init failed: %s\n", ga_strerror(status));
        ga_destroy(ga);
        return EXIT_FAILURE;
    }

    // run
    size_t pipeline_size = sizeof(pipeline) / sizeof(pipeline[0]);
    clock_gettime(CLOCK_MONOTONIC, &run_start);
    status = ga_run(ga, pipeline, pipeline_size, 100, NULL);
    if (status != GA_OK) {
        fprintf(stderr, "ga_run failed: %s\n", ga_strerror(status));
        ga_destroy(ga);
        return EXIT_FAILURE;
    }
    clock_gettime(CLOCK_MONOTONIC, &run_end);

    tsp_solution_t ga_best = tsp_best_of(ga, &tsp_problem);

#ifndef QUIET
    ga_info(ga);
#endif

    ga_destroy(ga);
    clock_gettime(CLOCK_MONOTONIC, &ga_end);

    // brute force
    clock_gettime(CLOCK_MONOTONIC, &bf_start);
    tsp_bf_result_t bf = tsp_bruteforce(&tsp_problem);
    clock_gettime(CLOCK_MONOTONIC, &bf_end);

    /* Emit three files. */
    if (ga_best.index != SIZE_MAX) {
        tsp_write_dot_mode(TSP_PATH "tsp_solution_ga.dot", &tsp_problem,
                           &ga_best, &bf, TSP_DOT_MODE_GA_ONLY);
    }
    if (bf.ran) {
        tsp_write_dot_mode(TSP_PATH "tsp_solution_bf.dot", &tsp_problem,
                           &ga_best, &bf, TSP_DOT_MODE_BF_ONLY);
    }
    if (ga_best.index != SIZE_MAX && bf.ran) {
        tsp_write_dot_mode(TSP_PATH "tsp_solution.dot", &tsp_problem, &ga_best,
                           &bf, TSP_DOT_MODE_BOTH);
    }

    printf(
        "\nRendered exports:\n"
        "  dot -Tpng tsp_solution_ga.dot -o tsp_solution_ga.png\n"
        "  dot -Tpng tsp_solution_bf.dot -o tsp_solution_bf.png\n"
        "  dot -Tpng tsp_solution.dot    -o tsp_solution.png\n");

    double ga_total_ms = elapsed_ms(&ga_start, &ga_end);
    double ga_run_ms = elapsed_ms(&run_start, &run_end);
    double bf_ms = elapsed_ms(&bf_start, &bf_end);

    // dot file
    tsp_write_dot_mode(TSP_DOT_PATH, &tsp_problem, &ga_best, &bf,
                       TSP_DOT_MODE_BOTH);

    // report
    printf(
        "\n"
        "====================================================================="
        "\n"
        "           TSP  (GA vs BRUTE FORCE)\n"
        "====================================================================="
        "\n");
    printf("  Cities         : %zu\n", tsp_problem.num_cities);
    printf("  Chromosome len : %zu (permutation of cities 1..%zu, fixed 0)\n",
           config.length, tsp_problem.num_cities - 1);
    printf("  Population     : 200 individuals\n");
    printf("  Generations    : 100\n");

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
        printf("  Population index : %zu\n", ga_best.index);
        print_tour_line("Tour", ga_best.tour, tsp_problem.num_cities,
                        &tsp_problem);
        printf("  Total distance   : %.4f\n", ga_best.total_distance);
        printf("  Fitness (raw)    : %.4f  (= -distance)\n", ga_best.fitness);
    }

    printf(
        "\n--------------------------------------------------------------------"
        "-"
        "\n");
    printf("  BRUTE FORCE BEST (branch-and-bound, exhaustive)\n");
    printf(
        "---------------------------------------------------------------------"
        "\n");
    if (!bf.ran) {
        printf("  skipped (num_cities > %d)\n", TSP_BF_MAX_CITIES);
    } else {
        print_tour_line("Tour", bf.best_tour, tsp_problem.num_cities,
                        &tsp_problem);
        printf("  Total distance   : %.4f\n", bf.best_distance);
        printf("  Tours evaluated  : %llu\n",
               (unsigned long long)bf.evaluated_tours);
    }

    if (bf.ran && ga_best.index != SIZE_MAX) {
        printf(
            "\n----------------------------------------------------------------"
            "----"
            "-\n");
        printf("  COMPARISON\n");
        printf(
            "------------------------------------------------------------------"
            "---"
            "\n");
        printf("  GA distance      : %.4f\n", ga_best.total_distance);
        printf("  BF distance      : %.4f\n", bf.best_distance);
        if (bf.best_distance > 0.0) {
            double gap = (ga_best.total_distance - bf.best_distance) /
                         bf.best_distance * 100.0;
            printf("  GA gap vs BF     : %+.2f %%\n", gap);
        }
        printf(
            "  Same tour        : %s\n",
            tsp_tour_equal(ga_best.tour, bf.best_tour, tsp_problem.num_cities)
                ? "yes"
                : "no");
    }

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
    printf("  GA run           : %10.4f ms   (100 generations)\n", ga_run_ms);
    if (bf.ran) {
        printf("  Brute force      : %10.4f ms   (%llu tours)\n", bf_ms,
               (unsigned long long)bf.evaluated_tours);
        if (ga_run_ms > 0.0) {
            printf("  Speedup (BF/GA)  : %10.1fx\n", bf_ms / ga_run_ms);
        }
    } else {
        printf("  Brute force      : (skipped)\n");
    }
    printf(
        "====================================================================="
        "\n");

    return EXIT_SUCCESS;
}