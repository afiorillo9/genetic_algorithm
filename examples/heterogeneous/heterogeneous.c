/**
 * @file heterogeneous.c
 * @brief Hyperparameter Optimization (HPO) example using standard GA operators
 *        and a custom fitness callback on a heterogeneous chromosome.
 */

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "gene.h"
#include "chromosome.h"
#include "prng.h"
#include "ga_error.h"
#include "ga_engine.h"
#include "ga_init.h"
#include "ga_parent_selection.h"
#include "ga_crossover.h"
#include "ga_mutation.h"
#include "ga_survivor_selection.h"


//===========================================================================
#define HPO_TRAIN_SAMPLES 48
#define HPO_VAL_SAMPLES   24
#define HPO_MAX_DEGREE    5
#define HPO_MAX_FEATURES  (HPO_MAX_DEGREE + 1)

typedef enum hetero_locus_t{
    GENE_IDX_USE_STD = 0,       /* TYPE_BOOL:   z-score feature standardization */
    GENE_IDX_USE_MOMENTUM,      /* TYPE_BOOL:   enable Polyak momentum */
    GENE_IDX_LR_EXPONENT,       /* TYPE_INT:    signed base-10 exponent [-4, 0] */
    GENE_IDX_POLY_DEGREE,       /* TYPE_UINT:   polynomial degree [1, 5] */
    GENE_IDX_BATCH_SIZE,        /* TYPE_UINT:   mini-batch size [4, 32] */
    GENE_IDX_EPOCHS,            /* TYPE_UINT:   SGD training epochs [20, 140] */
    GENE_IDX_LR_MANTISSA,       /* TYPE_DOUBLE: learning rate mantissa [0.1, 0.99] */
    GENE_IDX_L2_LAMBDA,         /* TYPE_DOUBLE: L2 ridge regularization [0.0, 1.0] */
    GENE_IDX_MOMENTUM_BETA,     /* TYPE_DOUBLE: momentum coefficient [0.1, 0.95] */
    HETERO_CH_LEN,
} hetero_locus_t;

typedef struct {
    double x_train[HPO_TRAIN_SAMPLES];
    double y_train[HPO_TRAIN_SAMPLES];
    double x_val[HPO_VAL_SAMPLES];
    double y_val[HPO_VAL_SAMPLES];
    double degree_penalty;
    double epoch_penalty;
    size_t evaluations;
} hpo_problem_t;

typedef struct {
    bool use_standardization;
    bool use_momentum;
    int64_t lr_exponent;
    uint64_t poly_degree;
    uint64_t batch_size;
    uint64_t epochs;
    double lr_mantissa;
    double l2_lambda;
    double momentum_beta;
    double learning_rate;
} hpo_hyperparams_t;

typedef struct {
    double train_mse;
    double val_mse;
    bool diverged;
} hpo_eval_result_t;
//===========================================================================

double ground_truth(double x) {
    return 1.4 * x * x * x - 1.8 * x * x + 0.6 * x + 0.5;
}

void hpo_problem_init(hpo_problem_t *prob, ga_seed_t seed) {
    memset(prob, 0, sizeof(*prob));
    prob->degree_penalty = 1e-3;
    prob->epoch_penalty = 5e-5;

    for (size_t i = 0; i < HPO_TRAIN_SAMPLES; i++) {
        double t = (double)i / (double)(HPO_TRAIN_SAMPLES - 1);
        double x = -2.0 + 4.2 * t;
        double noise = prng_range_double(&seed, -0.35, 0.35);
        prob->x_train[i] = x;
        prob->y_train[i] = ground_truth(x) + noise;
    }

    for (size_t i = 0; i < HPO_VAL_SAMPLES; i++) {
        double t = (double)i / (double)(HPO_VAL_SAMPLES - 1);
        double x = -1.9 + 4.0 * t;
        double noise = prng_range_double(&seed, -0.25, 0.25);
        prob->x_val[i] = x;
        prob->y_val[i] = ground_truth(x) + noise;
    }
}

hpo_hyperparams_t decode_hyperparams(const gene_t *ch) {
    hpo_hyperparams_t hp;
    hp.use_standardization = ch[GENE_IDX_USE_STD].val_b;
    hp.use_momentum = ch[GENE_IDX_USE_MOMENTUM].val_b;
    hp.lr_exponent = ch[GENE_IDX_LR_EXPONENT].val_i;
    hp.poly_degree = ch[GENE_IDX_POLY_DEGREE].val_u;
    hp.batch_size = ch[GENE_IDX_BATCH_SIZE].val_u;
    hp.epochs = ch[GENE_IDX_EPOCHS].val_u;
    hp.lr_mantissa = ch[GENE_IDX_LR_MANTISSA].val_d;
    hp.l2_lambda = ch[GENE_IDX_L2_LAMBDA].val_d;
    hp.momentum_beta = ch[GENE_IDX_MOMENTUM_BETA].val_d;
    hp.learning_rate = hp.lr_mantissa * pow(10.0, (double)hp.lr_exponent);
    return hp;
}

void build_poly_features(double x, size_t degree, double *out_feat) {
    out_feat[0] = 1.0;
    for (size_t d = 1; d <= degree; d++) {
        out_feat[d] = out_feat[d - 1] * x;
    }
}

hpo_eval_result_t train_and_evaluate(const hpo_problem_t *prob, const hpo_hyperparams_t *hp) {
    hpo_eval_result_t res = {.train_mse = 1e6, .val_mse = 1e6, .diverged = false};

    size_t degree = (size_t)hp->poly_degree;
    if (degree < 1 || degree > HPO_MAX_DEGREE) {
        res.diverged = true;
        return res;
    }
    size_t n_feat = degree + 1;

    double feat_mean[HPO_MAX_FEATURES] = {0.0};
    double feat_std[HPO_MAX_FEATURES];
    for (size_t j = 0; j < n_feat; j++) {
        feat_std[j] = 1.0;
    }

    if (hp->use_standardization) {
        double tmp[HPO_MAX_FEATURES];
        for (size_t i = 0; i < HPO_TRAIN_SAMPLES; i++) {
            build_poly_features(prob->x_train[i], degree, tmp);
            for (size_t j = 1; j < n_feat; j++) {
                feat_mean[j] += tmp[j];
            }
        }
        for (size_t j = 1; j < n_feat; j++) {
            feat_mean[j] /= (double)HPO_TRAIN_SAMPLES;
        }
        double var[HPO_MAX_FEATURES] = {0.0};
        for (size_t i = 0; i < HPO_TRAIN_SAMPLES; i++) {
            build_poly_features(prob->x_train[i], degree, tmp);
            for (size_t j = 1; j < n_feat; j++) {
                double diff = tmp[j] - feat_mean[j];
                var[j] += diff * diff;
            }
        }
        for (size_t j = 1; j < n_feat; j++) {
            double s = sqrt(var[j] / (double)HPO_TRAIN_SAMPLES);
            feat_std[j] = (s > 1e-8) ? s : 1.0;
        }
    }

    double w[HPO_MAX_FEATURES] = {0.0};
    double v[HPO_MAX_FEATURES] = {0.0};
    size_t batch_size = (size_t)hp->batch_size;
    if (batch_size < 1) {
        batch_size = 1;
    }
    if (batch_size > HPO_TRAIN_SAMPLES) {
        batch_size = HPO_TRAIN_SAMPLES;
    }

    for (uint64_t ep = 0; ep < hp->epochs; ep++) {
        for (size_t start = 0; start < HPO_TRAIN_SAMPLES; start += batch_size) {
            size_t end = start + batch_size;
            if (end > HPO_TRAIN_SAMPLES) {
                end = HPO_TRAIN_SAMPLES;
            }
            size_t b_len = end - start;
            double grad[HPO_MAX_FEATURES] = {0.0};

            for (size_t i = start; i < end; i++) {
                double phi[HPO_MAX_FEATURES];
                build_poly_features(prob->x_train[i], degree, phi);
                if (hp->use_standardization) {
                    for (size_t j = 1; j < n_feat; j++) {
                        phi[j] = (phi[j] - feat_mean[j]) / feat_std[j];
                    }
                }

                double pred = 0.0;
                for (size_t j = 0; j < n_feat; j++) {
                    pred += w[j] * phi[j];
                }
                double err = pred - prob->y_train[i];
                for (size_t j = 0; j < n_feat; j++) {
                    grad[j] += err * phi[j];
                }
            }

            for (size_t j = 0; j < n_feat; j++) {
                double reg = (j == 0) ? 0.0 : (hp->l2_lambda * w[j]);
                double g = (grad[j] / (double)b_len) + reg;
                if (hp->use_momentum) {
                    v[j] = hp->momentum_beta * v[j] - hp->learning_rate * g;
                    w[j] += v[j];
                } else {
                    w[j] -= hp->learning_rate * g;
                }
                if (!isfinite(w[j]) || fabs(w[j]) > 1e5) {
                    res.diverged = true;
                    return res;
                }
            }
        }
    }

    double train_sq_err = 0.0;
    for (size_t i = 0; i < HPO_TRAIN_SAMPLES; i++) {
        double phi[HPO_MAX_FEATURES];
        build_poly_features(prob->x_train[i], degree, phi);
        if (hp->use_standardization) {
            for (size_t j = 1; j < n_feat; j++) {
                phi[j] = (phi[j] - feat_mean[j]) / feat_std[j];
            }
        }
        double pred = 0.0;
        for (size_t j = 0; j < n_feat; j++) {
            pred += w[j] * phi[j];
        }
        double err = pred - prob->y_train[i];
        train_sq_err += err * err;
    }

    double val_sq_err = 0.0;
    for (size_t i = 0; i < HPO_VAL_SAMPLES; i++) {
        double phi[HPO_MAX_FEATURES];
        build_poly_features(prob->x_val[i], degree, phi);
        if (hp->use_standardization) {
            for (size_t j = 1; j < n_feat; j++) {
                phi[j] = (phi[j] - feat_mean[j]) / feat_std[j];
            }
        }
        double pred = 0.0;
        for (size_t j = 0; j < n_feat; j++) {
            pred += w[j] * phi[j];
        }
        double err = pred - prob->y_val[i];
        val_sq_err += err * err;
    }

    res.train_mse = train_sq_err / (double)HPO_TRAIN_SAMPLES;
    res.val_mse = val_sq_err / (double)HPO_VAL_SAMPLES;
    if (!isfinite(res.train_mse) || !isfinite(res.val_mse) || res.val_mse > 1e6) {
        res.diverged = true;
        res.train_mse = 1e6;
        res.val_mse = 1e6;
    }
    return res;
}

//===========================================================================

static double divergence_penalty(const hpo_hyperparams_t *hp) {
    const double base_penalty = 1e4;
    double lr_term = hp->learning_rate * 1e3;
    double poly_term = (double)hp->poly_degree * 5e2;
    double epoch_term = (double)hp->epochs * 10.0;
    double mom_term = hp->use_momentum ? (hp->momentum_beta * 2e2) : 0.0;
    double std_term = hp->use_standardization ? 0.0 : 5e2;
    return -(base_penalty + lr_term + poly_term + epoch_term + mom_term + std_term);
}

static double hetero_fitness(gene_t *chromosome, ch_config_t *ch_config, void *user_data) {
    if (chromosome == NULL || ch_config == NULL || ch_config->length < HETERO_CH_LEN) {
        return -1e9;
    }

    hpo_problem_t *prob = NULL;
    if (user_data != NULL) {
        prob = (hpo_problem_t *)user_data;
    }
    if (prob == NULL) {
        return -1e9;
    }

    prob->evaluations++;
    hpo_hyperparams_t hp = decode_hyperparams(chromosome);
    hpo_eval_result_t eval = train_and_evaluate(prob, &hp);
    if (eval.diverged) {
        return divergence_penalty(&hp);
    }

    double penalty = prob->degree_penalty * (double)hp.poly_degree +
                     prob->epoch_penalty * (double)hp.epochs;
    return -(eval.val_mse + penalty);
}

// ============================================================================


static ga_methods_t methods = {
    .init = init_random,
    .fitness = hetero_fitness,
    .parent_selection = ga_parent_selection_tournament_3,
    .crossover = ga_crossover_single_point_uniform_random,
    .mutation = ga_mutation_urr,
    .survivor_selection = ga_survivor_selection_tournament
};

static gene_specs_t ch_specs[HETERO_CH_LEN] = {
    GENE_BOOL,              /* [0] use_standardization */
    GENE_BOOL,              /* [1] use_momentum */
    GENE_INT(-4, 0),        /* [2] lr_exponent */
    GENE_UINT(1, 5),        /* [3] poly_degree */
    GENE_UINT(4, 32),       /* [4] batch_size */
    GENE_UINT(20, 140),     /* [5] epochs */
    GENE_DOUBLE(0.1, 0.99), /* [6] lr_mantissa */
    GENE_DOUBLE(0.0, 1.0),  /* [7] l2_lambda */
    GENE_DOUBLE(0.1, 0.95)  /* [8] momentum_beta */
};

static ch_config_t config = {
    .length = HETERO_CH_LEN,
    .specs = ch_specs
};

static ga_params_t params = {
    .mutation_rate = 0.22,
    .parent_selection_rate = 0.65,
    .parent_selection_size = 0,
    .parent_selection_indices = NULL
};

static ga_seed_t seeds[GA_SEED_COUNT] = {
    [GA_SEED_INIT]               = 101101ULL,
    [GA_SEED_PARENT_SELECTION]   = 202202ULL,
    [GA_SEED_CROSSOVER]          = 303303ULL,
    [GA_SEED_MUTATION]           = 404404ULL,
    [GA_SEED_SURVIVOR_SELECTION] = 505505ULL,
    [GA_SEED_RUN]                = 606606ULL
};

static ga_seed_pool_t seed_pool = {
    .capacity = GA_SEED_COUNT,
    .seeds = seeds
};


// ============================================================================

static double elapsed_ms(const struct timespec *start, const struct timespec *end) {
    double sec = (double)(end->tv_sec - start->tv_sec);
    double nsec = (double)(end->tv_nsec - start->tv_nsec);
    return sec * 1000.0 + nsec / 1e6;
}

static void print_hyperparams(const char *label, const hpo_hyperparams_t *hp, const hpo_eval_result_t *eval) {
    printf("--- %s ---\n", label);
    printf("  [BOOL]   use_standardization : %s\n", hp->use_standardization ? "true" : "false");
    printf("  [BOOL]   use_momentum        : %s\n", hp->use_momentum ? "true" : "false");
    printf("  [INT]    lr_exponent         : %ld\n", (long)hp->lr_exponent);
    printf("  [UINT]   poly_degree         : %lu\n", (unsigned long)hp->poly_degree);
    printf("  [UINT]   batch_size          : %lu\n", (unsigned long)hp->batch_size);
    printf("  [UINT]   epochs              : %lu\n", (unsigned long)hp->epochs);
    printf("  [DOUBLE] lr_mantissa         : %.4f (eff. lr = %.6g)\n", hp->lr_mantissa, hp->learning_rate);
    printf("  [DOUBLE] l2_lambda           : %.4f\n", hp->l2_lambda);
    printf("  [DOUBLE] momentum_beta       : %.4f\n", hp->momentum_beta);
    printf("  -> Train MSE                 : %.6f\n", eval->train_mse);
    printf("  -> Validation MSE            : %.6f\n", eval->val_mse);
}

int main(void) {
    struct timespec total_start, total_end;
    struct timespec run_start, run_end;
    ga_t *ga = NULL;
    ga_status_t status = GA_OK;

    srand((unsigned int)time(NULL));

    hpo_problem_t problem;

    ga_init_ctx_t init_ctx = {
        .seed_ptr = &seeds[GA_SEED_INIT],
        .prng_range = prng_range_uint64,
        .dispatcher = prng_dispatch_default,
        .user_data = &problem
    };

    ga_parent_selection_ctx_t parent_ctx = {
        .prng = prng_range_uint64,
        .seed = &seeds[GA_SEED_PARENT_SELECTION],
        .user_data = NULL
    };
    ga_crossover_ctx_t crossover_ctx = {
        .user_data = &problem,
        .prng = prng_range_uint64,
        .seed = &seeds[GA_SEED_CROSSOVER]
    };
    ga_mutation_ctx_t mutation_ctx = {
        .prng_double = prng_range_double,
        .dispatcher = prng_dispatch_default,
        .seed = &seeds[GA_SEED_MUTATION],
        .user_data = NULL
    };
    ga_survivor_selection_ctx_t survivor_ctx = {
        .prng = prng_range_uint64,
        .seed = &seeds[GA_SEED_SURVIVOR_SELECTION],
        .user_data = NULL
    };

    /*
    ga_operator_ctx_t op_ctx = {
        .parent_selection_ctx = &parent_ctx,
        .crossover_ctx = &crossover_ctx,
        .mutation_ctx = &mutation_ctx,
        .survivor_selection_ctx = &survivor_ctx
    };

    ga_run_ctx_t run_ctx = {
        .operator_ctx = &op_ctx,
        .user_data = &problem
    };
    */
    
    ga_pipeline_t pipeline[] = {
        {ga_parent_selection, &parent_ctx},
        {ga_crossover, &crossover_ctx},
        {ga_mutation, &mutation_ctx},
        {ga_survivor_selection, &survivor_ctx},
        {ga_fitness, &problem}
    };

    clock_gettime(CLOCK_MONOTONIC, &total_start);

    hpo_problem_init(&problem, 777777ULL);

    if ((status = ga_create(500, &methods, &config, &params, &seed_pool, &ga)) != GA_OK) {
        fprintf(stderr, "ga_create error: %s\n", ga_strerror(status));
        return EXIT_FAILURE;
    }

    if ((status = ga_init(ga, &init_ctx)) != GA_OK) {
        fprintf(stderr, "ga_init error: %s\n", ga_strerror(status));
        ga_destroy(ga);
        return EXIT_FAILURE;
    }

    size_t pipeline_count = sizeof(pipeline) /sizeof(pipeline[0]);
    clock_gettime(CLOCK_MONOTONIC, &run_start);
    if ((status = ga_run(ga, pipeline, pipeline_count, 100, NULL)) != GA_OK) {
        fprintf(stderr, "ga_run error: %s\n", ga_strerror(status));
        ga_destroy(ga);
        return EXIT_FAILURE;
    }
    clock_gettime(CLOCK_MONOTONIC, &run_end);

    ga_info(ga);

    size_t best_idx = ga->history.best_fitness_index;
    const gene_t *best_ch = ga_get_chromosome(
        ga->pop.chromosomes, ga->pop.size, ga->ch_config.length, best_idx);

    //printf("\n history max : %f  fitness[best_idx] %f    hetero_fitness %f",ga->history.max[ga->history.count - 1], ga->pop.fitness_scores[best_idx] , hetero_fitness((gene_t *)best_ch, &config, &problem));

    if (best_ch == NULL) {
        fprintf(stderr, "Unable to locate best chromosome.\n");
        ga_destroy(ga);
        return EXIT_FAILURE;
    }

    hpo_hyperparams_t best_hp = decode_hyperparams(best_ch);
    hpo_eval_result_t best_eval = train_and_evaluate(&problem, &best_hp);

    hpo_hyperparams_t baseline_hp = {
        .use_standardization = false,
        .use_momentum = false,
        .lr_exponent = -2,
        .poly_degree = 1,
        .batch_size = 16,
        .epochs = 40,
        .lr_mantissa = 0.5,
        .l2_lambda = 0.0,
        .momentum_beta = 0.0,
        .learning_rate = 0.005
    };
    hpo_eval_result_t baseline_eval = train_and_evaluate(&problem, &baseline_hp);

    ga_destroy(ga);
    clock_gettime(CLOCK_MONOTONIC, &total_end);

    printf("=== Risultati HPO Eterogeneo (geni: %zu [BOOL/INT/UINT/DOUBLE]) ===\n",
           config.length);
    printf("GA tempo totale : %.4f ms (create + init + run + destroy)\n",
           elapsed_ms(&total_start, &total_end));
    printf("GA solo run     : %.4f ms (valutazioni fitness: %zu)\n\n",
           elapsed_ms(&run_start, &run_end), problem.evaluations);

    print_hyperparams("Baseline non ottimizzata", &baseline_hp, &baseline_eval);
    printf("\n");
    print_hyperparams("Miglior configurazione GA", &best_hp, &best_eval);

    return EXIT_SUCCESS;
}