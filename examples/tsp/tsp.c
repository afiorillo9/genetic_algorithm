/**
 * @file tsp.c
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
 * @date 26-11-20
 * @last_modified 26-11-20 
 * @last_modifier Angelo Fiorillo
 * 
 * --- MAIN FEATURES ---
 * - [1...]
 * - [2...]
 * - [3...]
 * 
 * @note []
 */



#include"gene.h"
#include"ga_init.h"
#include"ga_parent_selection.h"
#include"ga_crossover.h"
#include"ga_mutation.h"
#include"ga_survivor_selection.h"
#include"ga_engine.h"
#include<stdio.h>
#include <time.h>
#include <float.h>

// ============================= DEFINITION PROBLEM =================================



#define TSP_CITIES 12         
#define TSP_PERM_LEN (TSP_CITIES - 1)
#define TSP_BF_MAX_CITIES 13 

typedef struct {
    const double *dist; 
    size_t num_cities;
} tsp_problem_t;

#if 0
static const double tsp_dist[17 * 17] = {
    /*  0    1     2     3     4     5     6     7     8     9    10    11    12    13    14    15    16 */
     0.0, 12.0, 18.0, 25.0, 30.0, 22.0, 14.0, 19.0, 27.0, 16.0, 21.0, 24.0, 15.0, 29.0, 17.0, 23.0, 20.0, /*  0 */
    12.0,  0.0, 10.0, 20.0, 28.0, 24.0, 16.0, 21.0, 23.0, 14.0, 19.0, 22.0, 13.0, 26.0, 15.0, 18.0, 17.0, /*  1 */
    18.0, 10.0,  0.0, 15.0, 22.0, 19.0, 13.0, 17.0, 20.0, 11.0, 16.0, 18.0, 12.0, 24.0, 14.0, 16.0, 15.0, /*  2 */
    25.0, 20.0, 15.0,  0.0, 11.0, 14.0, 18.0, 12.0, 16.0, 17.0, 13.0, 15.0, 19.0, 14.0, 21.0, 12.0, 18.0, /*  3 */
    30.0, 28.0, 22.0, 11.0,  0.0,  9.0, 21.0, 15.0, 13.0, 20.0, 14.0, 12.0, 23.0, 10.0, 25.0, 14.0, 16.0, /*  4 */
    22.0, 24.0, 19.0, 14.0,  9.0,  0.0, 17.0, 11.0, 10.0, 15.0, 12.0,  9.0, 18.0, 13.0, 19.0, 11.0, 14.0, /*  5 */
    14.0, 16.0, 13.0, 18.0, 21.0, 17.0,  0.0, 12.0, 18.0,  8.0, 14.0, 19.0, 10.0, 22.0,  9.0, 15.0, 13.0, /*  6 */
    19.0, 21.0, 17.0, 12.0, 15.0, 11.0, 12.0,  0.0,  8.0, 13.0,  9.0, 11.0, 14.0, 16.0, 15.0,  7.0, 12.0, /*  7 */
    27.0, 23.0, 20.0, 16.0, 13.0, 10.0, 18.0,  8.0,  0.0, 16.0, 11.0,  8.0, 17.0, 12.0, 18.0,  9.0, 10.0, /*  8 */
    16.0, 14.0, 11.0, 17.0, 20.0, 15.0,  8.0, 13.0, 16.0,  0.0, 10.0, 15.0,  7.0, 19.0,  8.0, 12.0, 11.0, /*  9 */
    21.0, 19.0, 16.0, 13.0, 14.0, 12.0, 14.0,  9.0, 11.0, 10.0,  0.0,  7.0, 12.0, 15.0, 13.0,  8.0,  9.0, /* 10 */
    24.0, 22.0, 18.0, 15.0, 12.0,  9.0, 19.0, 11.0,  8.0, 15.0,  7.0,  0.0, 16.0, 11.0, 17.0, 10.0,  8.0, /* 11 */
    15.0, 13.0, 12.0, 19.0, 23.0, 18.0, 10.0, 14.0, 17.0,  7.0, 12.0, 16.0,  0.0, 21.0,  6.0, 14.0, 12.0, /* 12 */
    29.0, 26.0, 24.0, 14.0, 10.0, 13.0, 22.0, 16.0, 12.0, 19.0, 15.0, 11.0, 21.0,  0.0, 23.0, 13.0, 15.0, /* 13 */
    17.0, 15.0, 14.0, 21.0, 25.0, 19.0,  9.0, 15.0, 18.0,  8.0, 13.0, 17.0,  6.0, 23.0,  0.0, 16.0, 13.0, /* 14 */
    23.0, 18.0, 16.0, 12.0, 14.0, 11.0, 15.0,  7.0,  9.0, 12.0,  8.0, 10.0, 14.0, 13.0, 16.0,  0.0,  7.0, /* 15 */
    20.0, 17.0, 15.0, 18.0, 16.0, 14.0, 13.0, 12.0, 10.0, 11.0,  9.0,  8.0, 12.0, 15.0, 13.0,  7.0,  0.0  /* 16 */
};
#endif

static const double tsp_dist[TSP_CITIES * TSP_CITIES] = {
    /*  0    1     2     3     4     5     6     7     8     9    10    11  */
     0.0, 12.0, 18.0, 25.0, 30.0, 22.0, 14.0, 19.0, 27.0, 16.0, 21.0, 24.0, 
    12.0,  0.0, 10.0, 20.0, 28.0, 24.0, 16.0, 21.0, 23.0, 14.0, 19.0, 22.0,  /*  1 */
    18.0, 10.0,  0.0, 15.0, 22.0, 19.0, 13.0, 17.0, 20.0, 11.0, 16.0, 18.0,  /*  2 */
    25.0, 20.0, 15.0,  0.0, 11.0, 14.0, 18.0, 12.0, 16.0, 17.0, 13.0, 15.0,  /*  3 */
    30.0, 28.0, 22.0, 11.0,  0.0,  9.0, 21.0, 15.0, 13.0, 20.0, 14.0, 12.0,  /*  4 */
    22.0, 24.0, 19.0, 14.0,  9.0,  0.0, 17.0, 11.0, 10.0, 15.0, 12.0,  9.0,  /*  5 */
    14.0, 16.0, 13.0, 18.0, 21.0, 17.0,  0.0, 12.0, 18.0,  8.0, 14.0, 19.0,  /*  6 */
    19.0, 21.0, 17.0, 12.0, 15.0, 11.0, 12.0,  0.0,  8.0, 13.0,  9.0, 11.0,  /*  7 */
    27.0, 23.0, 20.0, 16.0, 13.0, 10.0, 18.0,  8.0,  0.0, 16.0, 11.0,  8.0,  /*  8 */
    16.0, 14.0, 11.0, 17.0, 20.0, 15.0,  8.0, 13.0, 16.0,  0.0, 10.0, 15.0,  /*  9 */
    21.0, 19.0, 16.0, 13.0, 14.0, 12.0, 14.0,  9.0, 11.0, 10.0,  0.0,  7.0,  /* 10 */
    24.0, 22.0, 18.0, 15.0, 12.0,  9.0, 19.0, 11.0,  8.0, 15.0,  7.0,  0.0,  /* 11 */
};

static tsp_problem_t tsp_problem = {
    .dist = tsp_dist,
    .num_cities = TSP_CITIES
};

static inline double tsp_edge_cost(const tsp_problem_t *prob, size_t u, size_t v) {
    return prob->dist[u * prob->num_cities + v];
}

/*
 * Assumendo che il cromosoma contenga una permutazione di [0 .. num_cities - 2],
 * la citta' reale associata al gene e' (gene.val_u + 1), lasciando '0' come base fissa.
 */
double tsp_fitness(gene_t *chromosome, ch_config_t *ch_config, void *user_data) {
    const tsp_problem_t *prob = (user_data != NULL) ? (const tsp_problem_t *)user_data : &tsp_problem;
    if (chromosome == NULL || ch_config == NULL || prob == NULL || prob->dist == NULL) {
        return -DBL_MAX;
    }
    if (ch_config->length + 1 != prob->num_cities || prob->num_cities < 2) {
        return -DBL_MAX;
    }

    size_t prev_city = 0;
    double total_dist = 0.0;

    for (size_t i = 0; i < ch_config->length; i++) {
        size_t next_city = (size_t)chromosome[i].val_u + 1;
        if (next_city == 0 || next_city >= prob->num_cities) {
            return -DBL_MAX;
        }
        total_dist += tsp_edge_cost(prob, prev_city, next_city);
        prev_city = next_city;
    }

    /* Ritorno alla citta' iniziale 0 */
    total_dist += tsp_edge_cost(prob, prev_city, 0);

    /* Segno negativo perche' il GA massimizza la fitness mentre il TSP minimizza la distanza */
    return -total_dist;
}

/* Se il tuo engine accetta un user_data per ga_fitness / ga_run, passagli &tsp_problem */

// ===================================== SETTING GA =====================================
ga_methods_t methods = {
    .init = init_permutation,
    .fitness = tsp_fitness,
    .parent_selection = ga_parent_selection_tournament_3,
    .crossover = ga_crossover_permutation,
    .mutation = ga_mutation_inversion,
    .survivor_selection = ga_survivor_selection_tournament
};

gene_specs_t ch_specs[TSP_PERM_LEN] = {
    GENE_UINT(0, TSP_PERM_LEN - 1),
    GENE_UINT(0, TSP_PERM_LEN - 1),
    GENE_UINT(0, TSP_PERM_LEN - 1),
    GENE_UINT(0, TSP_PERM_LEN - 1),
    GENE_UINT(0, TSP_PERM_LEN - 1),
    GENE_UINT(0, TSP_PERM_LEN - 1),
    GENE_UINT(0, TSP_PERM_LEN - 1),
    GENE_UINT(0, TSP_PERM_LEN - 1),
    GENE_UINT(0, TSP_PERM_LEN - 1),
    GENE_UINT(0, TSP_PERM_LEN - 1),
    GENE_UINT(0, TSP_PERM_LEN - 1)
};

ch_config_t config = {
    .length = TSP_PERM_LEN,
    .specs = ch_specs
};

ga_params_t params = {
    .mutation_rate = 0.15,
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
// ========================================================================================

// brute force (permutazioni delle citta' 1 .. num_cities - 1 con base 0 fissa)

typedef struct {
    double best_distance;
    uint64_t evaluated_tours;
    bool ran;
} tsp_bf_result_t;

static double elapsed_ms(const struct timespec *start, const struct timespec *end) {
    double sec = (double)(end->tv_sec - start->tv_sec);
    double nsec = (double)(end->tv_nsec - start->tv_nsec);
    return sec * 1000.0 + nsec / 1e6;
}

static void tsp_bf_permute(
    const tsp_problem_t *prob,
    size_t *perm,
    size_t perm_len,
    size_t depth,
    double current_dist,
    tsp_bf_result_t *res
) {
    if (depth == perm_len) {
        size_t last_city = (perm_len > 0) ? perm[perm_len - 1] : 0;
        double full_dist = current_dist + tsp_edge_cost(prob, last_city, 0);
        res->evaluated_tours++;
        if (full_dist < res->best_distance) {
            res->best_distance = full_dist;
        }
        return;
    }

    size_t prev_city = (depth == 0) ? 0 : perm[depth - 1];
    for (size_t i = depth; i < perm_len; i++) {
        size_t tmp = perm[depth];
        perm[depth] = perm[i];
        perm[i] = tmp;

        double next_dist = current_dist + tsp_edge_cost(prob, prev_city, perm[depth]);
        if (next_dist < res->best_distance) {
            tsp_bf_permute(prob, perm, perm_len, depth + 1, next_dist, res);
        }

        tmp = perm[depth];
        perm[depth] = perm[i];
        perm[i] = tmp;
    }
}

static tsp_bf_result_t tsp_bruteforce(const tsp_problem_t *prob) {
    tsp_bf_result_t res = {
        .best_distance = DBL_MAX,
        .evaluated_tours = 0ULL,
        .ran = false
    };

    if (prob == NULL || prob->dist == NULL || prob->num_cities < 2 ||
        prob->num_cities > TSP_BF_MAX_CITIES) {
        return res;
    }

    size_t perm_len = prob->num_cities - 1;
    size_t *perm = malloc(perm_len * sizeof(size_t));
    if (perm == NULL) {
        return res;
    }

    for (size_t i = 0; i < perm_len; i++) {
        perm[i] = i + 1;
    }

    res.ran = true;
    tsp_bf_permute(prob, perm, perm_len, 0, 0.0, &res);
    free(perm);
    return res;
}
// ========================================================================================

#if 0

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

#define TSP_CITIES 24
#define TSP_PERM_LEN (TSP_CITIES - 1)

typedef struct {
    double x;
    double y;
} tsp_point2d_t;

typedef struct {
    double *dist;       /* Buffer allocato [num_cities * num_cities] */
    size_t num_cities;
} tsp_problem_t;

static bool tsp_init_euclidean_2d(tsp_problem_t *prob, size_t num_cities, ga_seed_t *seed) {
    if (prob == NULL || num_cities < 2) {
        return false;
    }

    double *matrix = calloc(num_cities * num_cities, sizeof(double));
    tsp_point2d_t *pts = malloc(num_cities * sizeof(tsp_point2d_t));
    if (matrix == NULL || pts == NULL) {
        free(matrix);
        free(pts);
        return false;
    }

    //srand(seed);
    for (size_t i = 0; i < num_cities; i++) {
        pts[i].x = prng_range_double(&seed, 0 , 100);//(double)(rand() % 1000) / 10.0; /* Coordinate in [0.0, 99.9] */
        pts[i].y = prng_range_double(&seed, 0 , 100);//(double)(rand() % 1000) / 10.0;
    }

    for (size_t i = 0; i < num_cities; i++) {
        for (size_t j = i + 1; j < num_cities; j++) {
            double dx = pts[i].x - pts[j].x;
            double dy = pts[i].y - pts[j].y;
            double d = sqrt(dx * dx + dy * dy);
            matrix[i * num_cities + j] = d;
            matrix[j * num_cities + i] = d; /* Matrice simmetrica */
        }
    }

    free(pts);
    prob->dist = matrix;
    prob->num_cities = num_cities;
    return true;
}

static void tsp_free_problem(tsp_problem_t *prob) {
    if (prob != NULL) {
        free(prob->dist);
        prob->dist = NULL;
        prob->num_cities = 0;
    }
}

#endif

// ========================================================================================

int main(void) {
    struct timespec ga_start, ga_end;
    struct timespec run_start, run_end;
    struct timespec bf_start, bf_end;
    ga_t *ga = NULL;
    ga_status_t status = GA_OK;

    srand((unsigned int)time(NULL));
    clock_gettime(CLOCK_MONOTONIC, &ga_start);

    if ((status = ga_create(200, &methods, &config, &params, &seed_pool, &ga)) != GA_OK) {
        fprintf(stderr, "\n%s", ga_strerror(status));
        return EXIT_FAILURE;
    }

    ga_init(ga, NULL);

    clock_gettime(CLOCK_MONOTONIC, &run_start);
    /* Se ga_run accetta user_data per la fitness, passa &tsp_problem al posto di NULL */
    if ((status = ga_run(ga, steps, 50, NULL)) != GA_OK) {
        fprintf(stderr, "\n%s", ga_strerror(status));
        ga_destroy(ga);
        return EXIT_FAILURE;
    }
    clock_gettime(CLOCK_MONOTONIC, &run_end);

    ga_info(ga);
    ga_destroy(ga);
    clock_gettime(CLOCK_MONOTONIC, &ga_end);

    clock_gettime(CLOCK_MONOTONIC, &bf_start);
    tsp_bf_result_t bf = tsp_bruteforce(&tsp_problem);
    clock_gettime(CLOCK_MONOTONIC, &bf_end);

    double ga_total_ms = elapsed_ms(&ga_start, &ga_end);
    double ga_run_ms = elapsed_ms(&run_start, &run_end);
    double bf_ms = elapsed_ms(&bf_start, &bf_end);

    printf("=== Risultati TSP (citta': %zu, lunghezza cromosoma: %zu) ===\n",
           tsp_problem.num_cities, config.length);
    printf("GA tempo totale : %.4f ms (create + init + run + destroy)\n", ga_total_ms);
    printf("GA solo run     : %.4f ms\n", ga_run_ms);
    if (bf.ran) {
        printf("Brute Force     : %.4f ms (tour valutati: %llu)\n",
               bf_ms, (unsigned long long)bf.evaluated_tours);
        printf("Distanza ottima : %.4f\n", bf.best_distance);
    } else {
        printf("Brute Force     : saltato (num_cities > %d)\n", TSP_BF_MAX_CITIES);
    }

    return EXIT_SUCCESS;
}