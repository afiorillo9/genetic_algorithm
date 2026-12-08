/**
 * @file heterogeneous.c
 * @brief Heterogeneous Chromosome Hyperparameter Optimization (HPO) for
 * Polynomial Regression via SGD.
 * @details Demonstrates the evolution of a mixed-type chromosome (BOOL, INT,
 * UINT, DOUBLE) used to tune both model capacity (polynomial degree, L2 ridge
 * regularization) and Stochastic Gradient Descent (SGD) dynamics (learning rate
 * mantissa/exponent, batch size, epochs, z-score feature standardization, and
 * Polyak momentum). Exports curve snapshots across evolutionary phases and a
 * summary CSV for visual storytelling.
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.2.0
 * @date 26-11-25
 * @last_modified 26-11-26
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - [1] Heterogeneous 9-gene chromosome encoding boolean, signed/unsigned
 * integer, and double hyperparameters.
 * - [2] Mini-batch SGD polynomial regression trainer with optional z-score
 * standardization, L2 regularization, and Polyak momentum.
 * - [3] Multi-phase CSV export of ground truth, noisy samples, baseline curve,
 * and evolved GA models for storytelling plots.
 *
 * @note Requires the GA core library headers (gene.h, chromosome.h,
 * ga_engine.h, prng.h, etc.) and math library (-lm).
 */

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "chromosome.h"
#include "ga_crossover.h"
#include "ga_engine.h"
#include "ga_error.h"
#include "ga_init.h"
#include "ga_mutation.h"
#include "ga_parent_selection.h"
#include "ga_survivor_selection.h"
#include "gene.h"
#include "prng.h"

//========================= DEFINITION PROBLEM =================================
#define HPO_TRAIN_SAMPLES 48
#define HPO_VAL_SAMPLES 24
#define HPO_MAX_DEGREE 6
#define HPO_MAX_FEATURES (HPO_MAX_DEGREE + 1)
#define HPO_X_TRAIN_MIN (-3.2)
#define HPO_X_TRAIN_SPAN 6.4
#define HPO_X_VAL_MIN (-3.05)
#define HPO_X_VAL_SPAN 6.1
#define HPO_TRAIN_NOISE_STD 1.5
#define HPO_VAL_NOISE_STD 0.5

#define HPO_NUM_PHASES 4
#define HPO_GRID_SAMPLES 120

typedef enum hetero_locus_t {
    GENE_IDX_USE_STD = 0,  /* TYPE_BOOL:   z-score feature standardization */
    GENE_IDX_USE_MOMENTUM, /* TYPE_BOOL:   enable Polyak momentum */
    GENE_IDX_LR_EXPONENT,  /* TYPE_INT:    signed base-10 exponent [-6, 0] */
    GENE_IDX_POLY_DEGREE,  /* TYPE_UINT:   polynomial degree [1, 6] */
    GENE_IDX_BATCH_SIZE,   /* TYPE_UINT:   mini-batch size [4, 32] */
    GENE_IDX_EPOCHS,       /* TYPE_UINT:   SGD training epochs [5, 180] */
    GENE_IDX_LR_MANTISSA,  /* TYPE_DOUBLE: learning rate mantissa [0.1, 0.99] */
    GENE_IDX_L2_LAMBDA,    /* TYPE_DOUBLE: L2 ridge regularization [0.0, 2.0] */
    GENE_IDX_MOMENTUM_BETA, /* TYPE_DOUBLE: momentum coefficient [0.1, 0.95] */
    HETERO_CH_LEN,
} hetero_locus_t;

typedef struct hpo_problem_t {
    double x_train[HPO_TRAIN_SAMPLES];
    double y_train[HPO_TRAIN_SAMPLES];
    double x_val[HPO_VAL_SAMPLES];
    double y_val[HPO_VAL_SAMPLES];
    double degree_penalty;
    double epoch_penalty;
    size_t evaluations;
} hpo_problem_t;

typedef struct hpo_hyperparams_t {
    int64_t lr_exponent;
    uint64_t poly_degree;
    uint64_t batch_size;
    uint64_t epochs;
    double lr_mantissa;
    double l2_lambda;
    double momentum_beta;
    double learning_rate;
    bool use_standardization;  // change order in struct for reduce padding
    bool use_momentum;         // change order in struct for reduce padding
} hpo_hyperparams_t;

typedef struct hpo_eval_result_t {
    double train_mse;
    double val_mse;
    size_t degree;
    double weights[HPO_MAX_FEATURES];
    double feat_mean[HPO_MAX_FEATURES];
    double feat_std[HPO_MAX_FEATURES];
    bool diverged;             // change order in struct for reduce padding
    bool use_standardization;  // change order in struct for reduce padding
} hpo_eval_result_t;

//===================================================================================
static double ground_truth(double x);
static void hpo_problem_init(hpo_problem_t* prob, ga_seed_t seed);
static hpo_hyperparams_t decode_hyperparams(const gene_t* ch);
static void build_poly_features(double x, size_t degree, double* out_feat);
static double eval_poly_model(const hpo_eval_result_t* model, double x);
static hpo_eval_result_t train_and_evaluate(const hpo_problem_t* prob,
                                            const hpo_hyperparams_t* hp);
static double divergence_penalty(const hpo_hyperparams_t* hp);
static void print_hyperparams(const char* label, const hpo_hyperparams_t* hp,
                              const hpo_eval_result_t* eval);

static int export_hpo_curves_csv(const char* path, size_t gen,
                                 const hpo_problem_t* prob,
                                 const hpo_eval_result_t* base_model,
                                 const hpo_eval_result_t* ga_model);

static int export_hpo_phases_summary_csv(const char* path, size_t count,
                                         const size_t* generations,
                                         const double* fitness_vals,
                                         const hpo_hyperparams_t* hps,
                                         const hpo_eval_result_t* evals);
//======================== FITNESS ========================================

double hetero_fitness(gene_t* chromosome, ch_config_t* ch_config,
                      void* user_data) {
    if (chromosome == NULL || ch_config == NULL ||
        ch_config->length < HETERO_CH_LEN) {
        return -1e9;
    }

    hpo_problem_t* prob = NULL;
    if (user_data != NULL) {
        prob = (hpo_problem_t*)user_data;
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

//=========================== CONFIG GA ================================

static ga_methods_t methods = {
    .init = init_random,
    .fitness = hetero_fitness,
    .parent_selection = ga_parent_selection_tournament_2,
    .crossover = ga_crossover_single_point_uniform_random,
    .mutation = ga_mutation_urr,
    .survivor_selection = ga_survivor_selection_tournament};

static gene_specs_t ch_specs[HETERO_CH_LEN] = {
    GENE_BOOL,              /* [0] use_standardization */
    GENE_BOOL,              /* [1] use_momentum */
    GENE_INT(-6, 0),        /* [2] lr_exponent */
    GENE_UINT(1, 6),        /* [3] poly_degree */
    GENE_UINT(4, 32),       /* [4] batch_size */
    GENE_UINT(5, 180),      /* [5] epochs */
    GENE_DOUBLE(0.1, 0.99), /* [6] lr_mantissa */
    GENE_DOUBLE(0.0, 2.0),  /* [7] l2_lambda */
    GENE_DOUBLE(0.1, 0.95)  /* [8] momentum_beta */
};

static ch_config_t config = {.length = HETERO_CH_LEN, .specs = ch_specs};

static ga_params_t params = {.mutation_rate = 0.10,
                             .parent_selection_rate = 0.40,
                             .parent_selection_size = 0,
                             .parent_selection_indices = NULL};

static ga_seed_t seeds[GA_SEED_COUNT] = {
    [GA_SEED_INIT] = 101101ULL,
    [GA_SEED_PARENT_SELECTION] = 202202ULL,
    [GA_SEED_CROSSOVER] = 303303ULL,
    [GA_SEED_MUTATION] = 404404ULL,
    [GA_SEED_SURVIVOR_SELECTION] = 505505ULL,
    [GA_SEED_RUN] = 606606ULL};

static ga_seed_pool_t seed_pool = {.capacity = GA_SEED_COUNT, .seeds = seeds};

//==========================  MAIN =============================

int main(void) {
    ga_t* ga = NULL;
    ga_status_t status = GA_OK;

    hpo_problem_t problem;

    ga_init_ctx_t init_ctx = {.seed_ptr = &seeds[GA_SEED_INIT],
                              .prng_range = prng_range_u64,
                              .dispatcher = prng_dispatch_default,
                              .user_data = &problem};

    ga_parent_selection_ctx_t parent_ctx = {
        .prng = prng_range_u64,
        .seed = &seeds[GA_SEED_PARENT_SELECTION],
        .user_data = NULL};
    ga_crossover_ctx_t crossover_ctx = {.user_data = &problem,
                                        .prng = prng_range_u64,
                                        .seed = &seeds[GA_SEED_CROSSOVER]};
    ga_mutation_ctx_t mutation_ctx = {.prng_double = prng_range_d,
                                      .dispatcher = prng_dispatch_default,
                                      .seed = &seeds[GA_SEED_MUTATION],
                                      .user_data = NULL};
    ga_survivor_selection_ctx_t survivor_ctx = {
        .prng = prng_range_u64,
        .seed = &seeds[GA_SEED_SURVIVOR_SELECTION],
        .user_data = NULL};

    ga_pipeline_t pipeline[] = {{ga_parent_selection, &parent_ctx},
                                {ga_crossover, &crossover_ctx},
                                {ga_mutation, &mutation_ctx},
                                {ga_survivor_selection, &survivor_ctx},
                                {ga_fitness, &problem}};

    hpo_problem_init(&problem, 777777ULL);

    // create
    status = ga_create(100, &methods, &config, &params, &seed_pool, &ga);
    if (status != GA_OK) {
        fprintf(stderr, "ga_create error: %s\n", ga_strerror(status));
        return EXIT_FAILURE;
    }

    // init
    status = ga_init(ga, &init_ctx);
    if (status != GA_OK) {
        fprintf(stderr, "ga_init error: %s\n", ga_strerror(status));
        ga_destroy(ga);
        return EXIT_FAILURE;
    }

    hpo_hyperparams_t baseline_hp = {.use_standardization = false,
                                     .use_momentum = false,
                                     .lr_exponent = -2,
                                     .poly_degree = 1,
                                     .batch_size = 16,
                                     .epochs = 40,
                                     .lr_mantissa = 0.5,
                                     .l2_lambda = 0.0,
                                     .momentum_beta = 0.0,
                                     .learning_rate = 0.005};
    hpo_eval_result_t baseline_eval =
        train_and_evaluate(&problem, &baseline_hp);

    if (export_hpo_curves_csv("examples/heterogeneous/output/hpo_baseline.csv",
                              0, &problem, &baseline_eval,
                              &baseline_eval) != 0) {
        fprintf(stderr, "Warning: unable to write hpo_baseline.csv\n");
    }

    // run
    size_t pipeline_count = sizeof(pipeline) / sizeof(pipeline[0]);
    const size_t target_gens[HPO_NUM_PHASES] = {1, 20, 60, 180};
    const char* snap_files[HPO_NUM_PHASES] = {
        "examples/heterogeneous/output/hpo_phase_1.csv",
        "examples/heterogeneous/output/hpo_phase_2.csv",
        "examples/heterogeneous/output/hpo_phase_3.csv",
        "examples/heterogeneous/output/hpo_phase_4.csv"};
    hpo_hyperparams_t phase_hps[HPO_NUM_PHASES];
    hpo_eval_result_t phase_evals[HPO_NUM_PHASES];
    double phase_fitness[HPO_NUM_PHASES];
    memset(phase_hps, 0, sizeof(phase_hps));
    memset(phase_evals, 0, sizeof(phase_evals));
    memset(phase_fitness, 0, sizeof(phase_fitness));

    size_t current_gen = 0;
    size_t seed = prng_random_seed();
    size_t best_idx = prng_range_u64(&seed, 0, ga->pop.size);
    for (size_t s = 0; s < HPO_NUM_PHASES; s++) {
        const gene_t* best_ch = ga_get_chromosome(
            ga->pop.chromosomes, ga->pop.size, ga->ch_config.length, best_idx);
        if (best_ch == NULL) {
            fprintf(stderr, "Unable to locate best chromosome at gen %zu.\n",
                    target_gens[s]);
            ga_destroy(ga);
            return EXIT_FAILURE;
        }

        phase_fitness[s] = ga->pop.fitness_scores[best_idx];
        phase_hps[s] = decode_hyperparams(best_ch);
        phase_evals[s] = train_and_evaluate(&problem, &phase_hps[s]);

        if (export_hpo_curves_csv(snap_files[s], current_gen, &problem,
                                  &baseline_eval, &phase_evals[s]) != 0) {
            fprintf(stderr, "Warning: unable to write %s\n", snap_files[s]);
        }

        size_t delta_gens = target_gens[s] - current_gen;
        status = ga_run(ga, pipeline, pipeline_count, delta_gens, NULL);
        if (status != GA_OK) {
            fprintf(stderr, "ga_run error at gen %zu: %s\n", target_gens[s],
                    ga_strerror(status));
            ga_destroy(ga);
            return EXIT_FAILURE;
        }
        current_gen = target_gens[s];
        best_idx = ga->history.best_fitness_index;
    }

    if (export_hpo_phases_summary_csv(
            "examples/heterogeneous/output/hpo_phases_summary.csv",
            HPO_NUM_PHASES, target_gens, phase_fitness, phase_hps,
            phase_evals) != 0) {
        fprintf(stderr, "Warning: unable to write hpo_phases_summary.csv\n");
    }

    ga_info(ga);

    ga_destroy(ga);
    // report
    printf("=== HPO Heterogeneous (genes: %zu [BOOL/INT/UINT/DOUBLE]) ===\n",
           config.length);
    print_hyperparams("Baseline no opt", &baseline_hp, &baseline_eval);
    for (size_t s = 0; s < HPO_NUM_PHASES; s++) {
        char label[64];
        snprintf(label, sizeof(label), "Phase %zu (Generations %zu)", s + 1,
                 target_gens[s]);
        printf("\n");
        print_hyperparams(label, &phase_hps[s], &phase_evals[s]);
    }

    return EXIT_SUCCESS;
}

static double ground_truth(double x) {
    double x2 = x * x;
    double x3 = x2 * x;
    double x4 = x3 * x;
    double x5 = x4 * x;
    return 0.12 * x5 - 0.35 * x4 - 1.1 * x3 + 2.2 * x2 + 1.5 * x - 1.0;
}

static void hpo_problem_init(hpo_problem_t* prob, ga_seed_t seed) {
    memset(prob, 0, sizeof(*prob));
    prob->degree_penalty = 0.15;
    prob->epoch_penalty = 5e-4;

    for (size_t i = 0; i < HPO_TRAIN_SAMPLES; i++) {
        double t = (double)i / (double)(HPO_TRAIN_SAMPLES - 1);
        double x = HPO_X_TRAIN_MIN + HPO_X_TRAIN_SPAN * t;
        double noise = prng_next_gaussian_std(&seed) * HPO_TRAIN_NOISE_STD;
        prob->x_train[i] = x;
        prob->y_train[i] = ground_truth(x) + noise;
    }

    for (size_t i = 0; i < HPO_VAL_SAMPLES; i++) {
        double t = (double)i / (double)(HPO_VAL_SAMPLES - 1);
        double x = HPO_X_VAL_MIN + HPO_X_VAL_SPAN * t;
        double noise = prng_next_gaussian_std(&seed) * HPO_VAL_NOISE_STD;
        prob->x_val[i] = x;
        prob->y_val[i] = ground_truth(x) + noise;
    }
}

static hpo_hyperparams_t decode_hyperparams(const gene_t* ch) {
    hpo_hyperparams_t hp;
    hp.use_standardization = ch[GENE_IDX_USE_STD].val_b;
    hp.use_momentum = ch[GENE_IDX_USE_MOMENTUM].val_b;
    hp.lr_exponent = ch[GENE_IDX_LR_EXPONENT].val_i64;
    hp.poly_degree = ch[GENE_IDX_POLY_DEGREE].val_u64;
    hp.batch_size = ch[GENE_IDX_BATCH_SIZE].val_u64;
    hp.epochs = ch[GENE_IDX_EPOCHS].val_u64;
    hp.lr_mantissa = ch[GENE_IDX_LR_MANTISSA].val_d;
    hp.l2_lambda = ch[GENE_IDX_L2_LAMBDA].val_d;
    hp.momentum_beta = ch[GENE_IDX_MOMENTUM_BETA].val_d;
    hp.learning_rate = hp.lr_mantissa * pow(10.0, (double)hp.lr_exponent);
    return hp;
}

static void build_poly_features(double x, size_t degree, double* out_feat) {
    out_feat[0] = 1.0;
    for (size_t d = 1; d <= degree; d++) {
        out_feat[d] = out_feat[d - 1] * x;
    }
}

static double eval_poly_model(const hpo_eval_result_t* model, double x) {
    size_t degree = model->degree;
    if (degree < 1 || degree > HPO_MAX_DEGREE) {
        return 0.0;
    }
    size_t n_feat = degree + 1;
    double phi[HPO_MAX_FEATURES];
    build_poly_features(x, degree, phi);

    if (model->use_standardization) {
        for (size_t j = 1; j < n_feat; j++) {
            phi[j] = (phi[j] - model->feat_mean[j]) / model->feat_std[j];
        }
    }

    double pred = 0.0;
    for (size_t j = 0; j < n_feat; j++) {
        pred += model->weights[j] * phi[j];
    }
    return pred;
}

static hpo_eval_result_t train_and_evaluate(const hpo_problem_t* prob,
                                            const hpo_hyperparams_t* hp) {
    hpo_eval_result_t res;
    memset(&res, 0, sizeof(res));
    res.train_mse = 1e6;
    res.val_mse = 1e6;
    res.diverged = false;

    size_t degree = (size_t)hp->poly_degree;
    if (degree < 1 || degree > HPO_MAX_DEGREE) {
        res.diverged = true;
        return res;
    }
    res.degree = degree;
    res.use_standardization = hp->use_standardization;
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

    for (size_t j = 0; j < n_feat; j++) {
        res.feat_mean[j] = feat_mean[j];
        res.feat_std[j] = feat_std[j];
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

    for (size_t j = 0; j < n_feat; j++) {
        res.weights[j] = w[j];
    }

    double train_sq_err = 0.0;
    for (size_t i = 0; i < HPO_TRAIN_SAMPLES; i++) {
        double pred = eval_poly_model(&res, prob->x_train[i]);
        double err = pred - prob->y_train[i];
        train_sq_err += err * err;
    }

    double val_sq_err = 0.0;
    for (size_t i = 0; i < HPO_VAL_SAMPLES; i++) {
        double pred = eval_poly_model(&res, prob->x_val[i]);
        double err = pred - prob->y_val[i];
        val_sq_err += err * err;
    }

    res.train_mse = train_sq_err / (double)HPO_TRAIN_SAMPLES;
    res.val_mse = val_sq_err / (double)HPO_VAL_SAMPLES;
    if (!isfinite(res.train_mse) || !isfinite(res.val_mse) ||
        res.val_mse > 1e6) {
        res.diverged = true;
        res.train_mse = 1e6;
        res.val_mse = 1e6;
    }
    return res;
}

static double divergence_penalty(const hpo_hyperparams_t* hp) {
    const double base_penalty = 1e4;
    double lr_term = hp->learning_rate * 1e3;
    double poly_term = (double)hp->poly_degree * 5e2;
    double epoch_term = (double)hp->epochs * 10.0;
    double mom_term = hp->use_momentum ? (hp->momentum_beta * 2e2) : 0.0;
    double std_term = hp->use_standardization ? 0.0 : 5e2;
    return -(base_penalty + lr_term + poly_term + epoch_term + mom_term +
             std_term);
}

static void print_hyperparams(const char* label, const hpo_hyperparams_t* hp,
                              const hpo_eval_result_t* eval) {
    printf("--- %s ---\n", label);
    printf("  [BOOL]   use_standardization : %s\n",
           hp->use_standardization ? "true" : "false");
    printf("  [BOOL]   use_momentum        : %s\n",
           hp->use_momentum ? "true" : "false");
    printf("  [INT]    lr_exponent         : %ld\n", (long)hp->lr_exponent);
    printf("  [UINT]   poly_degree         : %lu\n",
           (unsigned long)hp->poly_degree);
    printf("  [UINT]   batch_size          : %lu\n",
           (unsigned long)hp->batch_size);
    printf("  [UINT]   epochs              : %lu\n", (unsigned long)hp->epochs);
    printf("  [DOUBLE] lr_mantissa         : %.4f (eff. lr = %.6g)\n",
           hp->lr_mantissa, hp->learning_rate);
    printf("  [DOUBLE] l2_lambda           : %.4f\n", hp->l2_lambda);
    printf("  [DOUBLE] momentum_beta       : %.4f\n", hp->momentum_beta);
    printf("  -> Train MSE                 : %.6f\n", eval->train_mse);
    printf("  -> Validation MSE            : %.6f\n", eval->val_mse);
}

// =================================================================================

static int export_hpo_curves_csv(const char* path, size_t gen,
                                 const hpo_problem_t* prob,
                                 const hpo_eval_result_t* base_model,
                                 const hpo_eval_result_t* ga_model) {
    FILE* fp = fopen(path, "w");
    if (!fp) return -1;

    fprintf(fp, "gen,kind,x,y_true,y_noisy,y_base,y_ga\n");

    for (size_t i = 0; i < HPO_TRAIN_SAMPLES; i++) {
        double x = prob->x_train[i];
        double yt = ground_truth(x);
        double yn = prob->y_train[i];
        double yb = eval_poly_model(base_model, x);
        double yg = eval_poly_model(ga_model, x);
        fprintf(fp, "%zu,train,%.6f,%.6f,%.6f,%.6f,%.6f\n", gen, x, yt, yn, yb,
                yg);
    }

    for (size_t i = 0; i < HPO_VAL_SAMPLES; i++) {
        double x = prob->x_val[i];
        double yt = ground_truth(x);
        double yn = prob->y_val[i];
        double yb = eval_poly_model(base_model, x);
        double yg = eval_poly_model(ga_model, x);
        fprintf(fp, "%zu,val,%.6f,%.6f,%.6f,%.6f,%.6f\n", gen, x, yt, yn, yb,
                yg);
    }

    for (size_t i = 0; i < HPO_GRID_SAMPLES; i++) {
        double t = (double)i / (double)(HPO_GRID_SAMPLES - 1);
        double x = HPO_X_TRAIN_MIN + HPO_X_TRAIN_SPAN * t;
        double yt = ground_truth(x);
        double yb = eval_poly_model(base_model, x);
        double yg = eval_poly_model(ga_model, x);
        fprintf(fp, "%zu,curve,%.6f,%.6f,,%.6f,%.6f\n", gen, x, yt, yb, yg);
    }

    fclose(fp);
    return 0;
}

static int export_hpo_phases_summary_csv(const char* path, size_t count,
                                         const size_t* generations,
                                         const double* fitness_vals,
                                         const hpo_hyperparams_t* hps,
                                         const hpo_eval_result_t* evals) {
    FILE* fp = fopen(path, "w");
    if (!fp) return -1;

    fprintf(fp,
            "phase,generation,fitness,train_mse,val_mse,"
            "use_standardization,use_momentum,lr_exponent,poly_degree,"
            "batch_size,epochs,lr_mantissa,l2_lambda,momentum_beta,learning_"
            "rate\n");

    for (size_t i = 0; i < count; i++) {
        fprintf(fp,
                "%zu,%zu,%.6f,%.6f,%.6f,%s,%s,%ld,%lu,%lu,%lu,%.6f,%.6f,%.6f,%."
                "8g\n",
                i + 1, generations[i], fitness_vals[i], evals[i].train_mse,
                evals[i].val_mse, hps[i].use_standardization ? "true" : "false",
                hps[i].use_momentum ? "true" : "false",
                (long)hps[i].lr_exponent, (unsigned long)hps[i].poly_degree,
                (unsigned long)hps[i].batch_size, (unsigned long)hps[i].epochs,
                hps[i].lr_mantissa, hps[i].l2_lambda, hps[i].momentum_beta,
                hps[i].learning_rate);
    }

    fclose(fp);
    return 0;
}