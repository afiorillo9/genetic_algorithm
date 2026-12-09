/**
 * @file genetic_programming.c
 * @brief Linear Genetic Programming (LGP) symbolic regression example.
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 * 
 *  * --- HISTORY ---
 * @version 0.2.0
 * @date 26-12-05
 * @last_modified 26-12-08
 * @last_modifier Angelo Fiorillo
 */

#include <float.h>
#include <math.h>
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

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define GP_INDEPENDENT_VARIABLES 1
#define GP_CONSTANTS 6
#define GP_TMP_REGISTER 4
#define GP_REG_COUNT (GP_INDEPENDENT_VARIABLES + GP_CONSTANTS + GP_TMP_REGISTER)
//#define GP_INSTRUCTIONS 15

#define GP_IV_START (0)
#define GP_IV_END (GP_IV_START)
#define GP_CONSTANTS_START (GP_IV_END + 1)
#define GP_CONSTANTS_END (GP_CONSTANTS_START + GP_CONSTANTS - 1)
#define GP_TMP_START (GP_CONSTANTS_END + 1)
#define GP_TMP_END (GP_REG_COUNT - 1)

#define GP_INSTR_SPEC                                                        \
    GENE_UINT(GP_OP_ADD, GP_OP_COUNT - 1),                                   \
        GENE_UINT(GP_TMP_START, GP_TMP_END), GENE_UINT(0, GP_REG_COUNT - 1), \
        GENE_UINT(0, GP_REG_COUNT - 1)

#define GP_OPCODE_LIST                               \
    X(ADD, add, ((a) + (b)))                         \
    X(SUB, sub, ((a) - (b)))                         \
    X(MUL, mul, ((a) * (b)))                         \
    X(DIV, div, (((b) != 0.0) ? ((a) / (b)) : 0.0))  \
    X(SIN, sin, (sin(a)))                            \
    X(COS, cos, (cos(a)))                            \
    X(EXP, exp, (((a) < 50.0) ? exp(a) : exp(50.0))) \
    X(LOG, log, (((a) > 0.0) ? log(a) : 0.0))        \
    X(POW, pow, (((a) > 0.0) ? pow(a, b) : 0.0))     \
    X(SQRT, sqrt, (((a) >= 0.0) ? sqrt(a) : 0.0))

typedef enum gp_opcode_t {
#define X(id, sufix, expr) GP_OP_##id,
    GP_OPCODE_LIST
#undef X
        GP_OP_COUNT
} gp_opcode_t;

#define X(id, sufix, expr)                     \
    double gp_op_##sufix(double a, double b) { \
        (void)b;                               \
        double res = (expr);                   \
        return isfinite(res) ? res : 0.0;      \
    }
GP_OPCODE_LIST
#undef X

typedef double (*gp_opcode_f)(double a, double b);

static gp_opcode_f gp_op_table[GP_OP_COUNT] = {
#define X(id, sufix, expr) gp_op_##sufix,
    GP_OPCODE_LIST
#undef X
};

typedef struct gp_register_t {
    size_t independent_variables;
    size_t constants;
    size_t tmp_registers;
    double value[GP_REG_COUNT];
} gp_register_t;

void gp_print_register(const gp_register_t* reg) {
    printf("\n** REGISTER **\n");
    printf("-- independent variables [");
    for (size_t i = 0; i < reg->independent_variables; i++)
        printf("%f ", reg->value[i]);
    printf("]\n-- constants [");
    for (size_t i = reg->independent_variables;
         i < reg->constants + reg->independent_variables; i++)
        printf("%f ", reg->value[i]);
    printf("]\n-- temporary registers [");
    for (size_t i = reg->constants + reg->independent_variables;
         i < GP_REG_COUNT; i++)
        printf("%f ", reg->value[i]);
    printf("]\n");
}

double gp_noise_fn(double min, double max, size_t* seed) {
    return prng_range_d(seed, min, max);
}

double gp_target_fn(double x) { return (10 * sin(x)) * exp(-0.5 * x); }

typedef struct gp_problem_t {
    double (*target_fn)(double x);
    double (*noise_fn)(double min, double max, size_t* seed);
    double x_min;
    double x_max;
    gp_register_t* reg;
    size_t num_samples;
    size_t* seed;
} gp_problem_t;

ga_status_t gp_chromosome_init(gene_t* chromosome, gene_specs_t* specs,
                               size_t specs_length, size_t* seed,
                               prng_dispatcher_f prng_dispatcher) {
    if (chromosome == NULL || specs == NULL || seed == NULL ||
        prng_dispatcher == NULL)
        return GA_ERR_NULL_POINTER;
    if (specs_length == 0) return GA_ERR_INVALID_PARAM;
    for (size_t i = 0; i < specs_length; i++) {
        gene_init(seed, &specs[i], prng_dispatcher, &chromosome[i]);
    }
    return GA_OK;
}

ga_status_t gp_evaluate_chromosome(const gene_t* chromosome,
                                   const gene_specs_t* specs,
                                   size_t specs_length, double x,
                                   gp_register_t* reg) {
    if (chromosome == NULL || specs == NULL || reg == NULL)
        return GA_ERR_NULL_POINTER;

    reg->value[GP_IV_START] = x;

    for (size_t c = 0; c < GP_CONSTANTS; c++) {
        reg->value[GP_CONSTANTS_START + c] = chromosome[c].val_d;
    }

    memset(&reg->value[GP_TMP_START], 0, sizeof(double) * GP_TMP_REGISTER);

    for (size_t i = GP_CONSTANTS; i + 3 < specs_length; i += 4) {
        if (specs[i].type != TYPE_UINT) return GA_ERR_INVALID_PARAM;

        uint64_t op = chromosome[i].val_u64;
        if (op >= GP_OP_COUNT) return GA_ERR_INVALID_PARAM;

        uint64_t dest = chromosome[i + 1].val_u64;
        if (dest < GP_TMP_START || dest > GP_TMP_END)
            return GA_ERR_INVALID_PARAM;

        uint64_t src_1 = chromosome[i + 2].val_u64;
        if (src_1 > GP_TMP_END) return GA_ERR_INVALID_PARAM;

        uint64_t src_2 = chromosome[i + 3].val_u64;
        if (src_2 > GP_TMP_END) return GA_ERR_INVALID_PARAM;

        reg->value[dest] =
            gp_op_table[op](reg->value[src_1], reg->value[src_2]);
    }
    return GA_OK;
}

static const char* gp_op_names[GP_OP_COUNT] = {
#define X(id, sufix, expr) #sufix,
    GP_OPCODE_LIST
#undef X
};


void gp_print_best_chromosome(const gene_t* chromosome,
                              const ch_config_t* ch_config) {
    if (chromosome == NULL || ch_config == NULL) return;

    printf("\n==================== BEST CHROMOSOME ====================\n");

    printf("Constants:\n");
    for (size_t c = 0; c < GP_CONSTANTS; c++) {
        printf("  r[%zu] = %.6f\n", GP_CONSTANTS_START + c,
               chromosome[c].val_d);
    }

    printf("\nLinear Program (%zu instructions):\n",
           (ch_config->length - GP_CONSTANTS) / 4);
    for (size_t i = GP_CONSTANTS, step = 0; i + 3 < ch_config->length;
         i += 4, step++) {
        uint64_t op = chromosome[i].val_u64;
        uint64_t dest = chromosome[i + 1].val_u64;
        uint64_t src_1 = chromosome[i + 2].val_u64;
        uint64_t src_2 = chromosome[i + 3].val_u64;

        const char* op_str = (op < GP_OP_COUNT) ? gp_op_names[op] : "???";
        printf("  [%02zu] r[%llu] = %-4s(r[%llu], r[%llu])\n", step,
               (unsigned long long)dest, op_str, (unsigned long long)src_1,
               (unsigned long long)src_2);
    }

    char* expr[GP_REG_COUNT] = {0};

    expr[GP_IV_START] = strdup("x");

    for (size_t c = 0; c < GP_CONSTANTS; c++) {
        char buf[64];
        snprintf(buf, sizeof(buf), "%.4f", chromosome[c].val_d);
        expr[GP_CONSTANTS_START + c] = strdup(buf);
    }

    for (size_t t = GP_TMP_START; t <= GP_TMP_END; t++) {
        expr[t] = strdup("0");
    }

    for (size_t i = GP_CONSTANTS; i + 3 < ch_config->length; i += 4) {
        uint64_t op = chromosome[i].val_u64;
        uint64_t dest = chromosome[i + 1].val_u64;
        uint64_t src_1 = chromosome[i + 2].val_u64;
        uint64_t src_2 = chromosome[i + 3].val_u64;

        if (op >= GP_OP_COUNT || dest < GP_TMP_START || dest > GP_TMP_END ||
            src_1 > GP_TMP_END || src_2 > GP_TMP_END) {
            continue;
        }

        const char* s1 = expr[src_1];
        const char* s2 = expr[src_2];
        size_t len = strlen(s1) + strlen(s2) + 32;
        char* next_expr = malloc(len);
        if (next_expr == NULL) break;

        switch (op) {
            case GP_OP_ADD:
                snprintf(next_expr, len, "(%s + %s)", s1, s2);
                break;
            case GP_OP_SUB:
                snprintf(next_expr, len, "(%s - %s)", s1, s2);
                break;
            case GP_OP_MUL:
                snprintf(next_expr, len, "(%s * %s)", s1, s2);
                break;
            case GP_OP_DIV:
                snprintf(next_expr, len, "(%s / %s)", s1, s2);
                break;
            case GP_OP_SIN:
                snprintf(next_expr, len, "sin(%s)", s1);
                break;
            case GP_OP_COS:
                snprintf(next_expr, len, "cos(%s)", s1);
                break;
            case GP_OP_EXP:
                snprintf(next_expr, len, "exp(%s)", s1);
                break;
            case GP_OP_LOG:
                snprintf(next_expr, len, "log(%s)", s1);
                break;
            case GP_OP_POW:
                snprintf(next_expr, len, "pow(%s, %s)", s1, s2);
                break;
            case GP_OP_SQRT:
                snprintf(next_expr, len, "sqrt(%s)", s1);
                break;
            default:
                snprintf(next_expr, len, "?");
                break;
        }

        free(expr[dest]);
        expr[dest] = next_expr;
    }

    printf("\nReconstructed Function:\n  f(x) = %s\n", expr[GP_TMP_START]);
    printf("=========================================================\n\n");

    for (size_t r = 0; r < GP_REG_COUNT; r++) {
        free(expr[r]);
    }
}


ga_status_t gp_export_comparison(const char* filename, const ga_t* ga,
                                 size_t generations, const gene_t* chromosome,
                                 const ch_config_t* ch_config,
                                 gp_problem_t* problem) {
    if (filename == NULL || ga == NULL || chromosome == NULL ||
        ch_config == NULL || problem == NULL || problem->reg == NULL) {
        return GA_ERR_NULL_POINTER;
    }

    FILE* fp = fopen(filename, "w");
    if (fp == NULL) {
        perror("fopen");
        return GA_ERR_INVALID_PARAM;
    }

    double sse = 0.0;
    double sae = 0.0;
    size_t n = (problem->num_samples > 1) ? problem->num_samples : 2;
    double step = (problem->x_max - problem->x_min) / (double)(n - 1);

    for (size_t i = 0; i < n; i++) {
        double x = problem->x_min + step * (double)i;
        double y_target = problem->target_fn(x);
        ga_status_t st = gp_evaluate_chromosome(
            chromosome, ch_config->specs, ch_config->length, x, problem->reg);
        if (st != GA_OK) {
            fclose(fp);
            return st;
        }
        double err = fabs(y_target - problem->reg->value[GP_TMP_START]);
        sse += err * err;
        sae += err;
    }
    double rmse = sqrt(sse / (double)n);
    double mae = sae / (double)n;

    char* expr[GP_REG_COUNT] = {0};
    expr[GP_IV_START] = malloc(2);
    if (expr[GP_IV_START]) strcpy(expr[GP_IV_START], "x");

    for (size_t c = 0; c < GP_CONSTANTS; c++) {
        char buf[64];
        int len = snprintf(buf, sizeof(buf), "%.4f", chromosome[c].val_d);
        expr[GP_CONSTANTS_START + c] = malloc((size_t)len + 1);
        if (expr[GP_CONSTANTS_START + c])
            memcpy(expr[GP_CONSTANTS_START + c], buf, (size_t)len + 1);
    }
    for (size_t t = GP_TMP_START; t <= GP_TMP_END; t++) {
        expr[t] = malloc(2);
        if (expr[t]) strcpy(expr[t], "0");
    }

    for (size_t i = GP_CONSTANTS; i + 3 < ch_config->length; i += 4) {
        uint64_t op = chromosome[i].val_u64;
        uint64_t dest = chromosome[i + 1].val_u64;
        uint64_t src_1 = chromosome[i + 2].val_u64;
        uint64_t src_2 = chromosome[i + 3].val_u64;

        if (op >= GP_OP_COUNT || dest < GP_TMP_START || dest > GP_TMP_END ||
            src_1 > GP_TMP_END || src_2 > GP_TMP_END) {
            continue;
        }

        const char* s1 = expr[src_1] ? expr[src_1] : "0";
        const char* s2 = expr[src_2] ? expr[src_2] : "0";
        size_t len = strlen(s1) + strlen(s2) + 32;
        char* next_expr = malloc(len);
        if (next_expr == NULL) break;

        switch (op) {
            case GP_OP_ADD:
                snprintf(next_expr, len, "(%s + %s)", s1, s2);
                break;
            case GP_OP_SUB:
                snprintf(next_expr, len, "(%s - %s)", s1, s2);
                break;
            case GP_OP_MUL:
                snprintf(next_expr, len, "(%s * %s)", s1, s2);
                break;
            case GP_OP_DIV:
                snprintf(next_expr, len, "(%s / %s)", s1, s2);
                break;
            case GP_OP_SIN:
                snprintf(next_expr, len, "sin(%s)", s1);
                break;
            case GP_OP_COS:
                snprintf(next_expr, len, "cos(%s)", s1);
                break;
            case GP_OP_EXP:
                snprintf(next_expr, len, "exp(%s)", s1);
                break;
            case GP_OP_LOG:
                snprintf(next_expr, len, "log(%s)", s1);
                break;
            case GP_OP_POW:
                snprintf(next_expr, len, "pow(%s, %s)", s1, s2);
                break;
            case GP_OP_SQRT:
                snprintf(next_expr, len, "sqrt(%s)", s1);
                break;
            default:
                snprintf(next_expr, len, "?");
                break;
        }

        free(expr[dest]);
        expr[dest] = next_expr;
    }

    size_t best_idx = ga->history.best_fitness_index;
    double best_fit = (best_idx != GA_INDEX_NOT_VALID)
                          ? ga->pop.fitness_scores[best_idx]
                          : 0.0;

    fprintf(
        fp,
        "# "
        "===================================================================="
        "=====\n");
    fprintf(fp, "# LINEAR GENETIC PROGRAMMING (LGP) - EXPERIMENT METADATA\n");
    fprintf(
        fp,
        "# "
        "===================================================================="
        "=====\n");
    fprintf(fp, "# [GA ENGINE PARAMETERS]\n");
    fprintf(fp, "#   Generations             : %zu\n", generations);
    fprintf(fp, "#   Population Size         : %zu\n", ga->pop.size);
    fprintf(fp, "#   Chromosome Length       : %zu\n", ch_config->length);
    fprintf(fp, "#   Mutation Rate           : %.6f\n",
            ga->params.mutation_rate);
    fprintf(fp, "#   Parent Selection Rate   : %.6f (size: %zu)\n",
            ga->params.parent_selection_rate, ga->params.parent_selection_size);
    fprintf(fp, "#   Total Mutations         : %zu\n",
            ga->history.mutation_count);
    fprintf(fp, "#\n");
    fprintf(fp, "# [PRNG SEEDS]\n");
    fprintf(fp, "#   Engine Seed Pool (%zu)    :", ga->seed_pool.capacity);
    for (size_t s = 0; s < ga->seed_pool.capacity; s++) {
        fprintf(fp, " %llu", (unsigned long long)ga->seed_pool.seeds[s]);
    }
    fprintf(fp, "\n");
    fprintf(fp, "#   Problem / Noise Seed    : %zu\n",
            problem->seed != NULL ? *problem->seed : 0);
    fprintf(fp, "#\n");
    fprintf(fp, "# [LGP VIRTUAL MACHINE LAYOUT]\n");
    fprintf(fp, "#   Independent Variables   : %d (r[%d..%d])\n",
            GP_INDEPENDENT_VARIABLES, GP_IV_START, GP_IV_END);
    fprintf(fp, "#   Evolvable Constants     : %d (r[%d..%d])\n", GP_CONSTANTS,
            GP_CONSTANTS_START, GP_CONSTANTS_END);
    fprintf(fp, "#   Temporary Registers     : %d (r[%d..%d], output: r[%d])\n",
            GP_TMP_REGISTER, GP_TMP_START, GP_TMP_END, GP_TMP_START);
    fprintf(fp, "#   Instructions Count      : %zu (4 genes/instr)\n",
            (ch_config->length - GP_CONSTANTS) / 4);
    fprintf(fp, "#   Active Opcodes Count    : %d\n", GP_OP_COUNT);
    fprintf(fp, "#\n");
    fprintf(fp, "# [PROBLEM & SAMPLING]\n");
    fprintf(fp, "#   Domain [x_min, x_max]   : [%.8f, %.8f]\n", problem->x_min,
            problem->x_max);
    fprintf(fp, "#   Num Samples             : %zu\n", problem->num_samples);
    fprintf(fp, "#\n");
    fprintf(fp, "# [BEST INDIVIDUAL SUMMARY]\n");
    fprintf(fp, "#   Best Fitness            : %.8f (index: %zu)\n", best_fit,
            best_idx);
    fprintf(fp, "#   Final RMSE              : %.8f\n", rmse);
    fprintf(fp, "#   Final MAE               : %.8f\n", mae);
    fprintf(fp, "#   Evolved Constants       :");
    for (size_t c = 0; c < GP_CONSTANTS; c++) {
        fprintf(fp, " r[%zu]=%.8f", GP_CONSTANTS_START + c,
                chromosome[c].val_d);
    }
    fprintf(fp, "\n");
    fprintf(fp, "#   Reconstructed f(x)      : %s\n",
            expr[GP_TMP_START] ? expr[GP_TMP_START] : "N/A");
    fprintf(
        fp,
        "# "
        "===================================================================="
        "=====\n");
    fprintf(fp, "# x\t\ty_target\ty_evolved\tabs_error\n");

    for (size_t r = 0; r < GP_REG_COUNT; r++) {
        free(expr[r]);
    }

    for (size_t i = 0; i < n; i++) {
        double x = problem->x_min + step * (double)i;
        double y_target = problem->target_fn(x);
        gp_evaluate_chromosome(chromosome, ch_config->specs, ch_config->length,
                               x, problem->reg);
        double y_evolved = problem->reg->value[GP_TMP_START];
        double err = fabs(y_target - y_evolved);
        fprintf(fp, "%.8f\t%.8f\t%.8f\t%.8f\n", x, y_target, y_evolved, err);
    }

    fclose(fp);
    printf("Comparison exported to '%s' (%zu samples)\n", filename, n);
    printf("  -> Final RMSE: %.6f\n", rmse);
    printf("  -> Final MAE : %.6f\n\n", mae);

    return GA_OK;
}

double gp_fitness(gene_t* chromosome, ch_config_t* ch_config, void* user_data) {
    gp_problem_t* problem = (gp_problem_t*)user_data;
    if (problem == NULL || problem->reg == NULL || problem->num_samples == 0)
        return 0.0;

    double sse = 0.0;
    double step =
        (problem->x_max - problem->x_min) /
        (double)(problem->num_samples > 1 ? problem->num_samples - 1 : 1);

    for (size_t i = 0; i < problem->num_samples; i++) {
        double x = problem->x_min + step * (double)i;
        double noise = (problem->noise_fn == NULL)
                           ? 0.0
                           : problem->noise_fn(-0.3, 0.3, problem->seed);
        double expect = problem->target_fn(x) + noise;

        if (gp_evaluate_chromosome(chromosome, ch_config->specs,
                                   ch_config->length, x, problem->reg) != GA_OK)
            return 0.0;

        double evaluate = problem->reg->value[GP_TMP_START];
        double diff = expect - evaluate;
        sse += diff * diff;
    }

    double rmse = sqrt(sse / (double)problem->num_samples);
    if (!isfinite(rmse)) return 0.0;

    return 1.0 / (1.0 + rmse);
}

//================== GA METHODS / CONFIG / SEEDS / PIPELINE ============

static ga_methods_t methods = {
    .init = init_random,
    .fitness = gp_fitness,
    .parent_selection = ga_parent_selection_tournament_3,
    .crossover = ga_crossover_single_point,
    .mutation = ga_mutation_urr,
    .survivor_selection = ga_survivor_selection_tournament,
};

static ga_params_t params = {
    .mutation_rate = 0.015,
    .parent_selection_rate = 0.5,
    .parent_selection_size = 0,
    .parent_selection_indices = NULL,
};

static gene_specs_t ch_specs[] = {
    /* costants*/
    GENE_DOUBLE(-20.0, 20.0), GENE_DOUBLE(-20.0, 20.0),
    GENE_DOUBLE(-20.0, 20.0), GENE_DOUBLE(-20.0, 20.0),
    GENE_DOUBLE(-20.0, 20.0), GENE_DOUBLE(-20.0, 20.0),
    /* instructions (4 genes) */
    GP_INSTR_SPEC, GP_INSTR_SPEC, GP_INSTR_SPEC, GP_INSTR_SPEC, GP_INSTR_SPEC,
    GP_INSTR_SPEC, GP_INSTR_SPEC, GP_INSTR_SPEC, GP_INSTR_SPEC, GP_INSTR_SPEC,
    GP_INSTR_SPEC, GP_INSTR_SPEC, GP_INSTR_SPEC, GP_INSTR_SPEC, GP_INSTR_SPEC,
    GP_INSTR_SPEC, GP_INSTR_SPEC, GP_INSTR_SPEC, GP_INSTR_SPEC, GP_INSTR_SPEC};

static ch_config_t config = {.length = sizeof(ch_specs) / sizeof(ch_specs[0]),
                             .specs = ch_specs};

static ga_seed_t seeds[GA_SEED_COUNT] = {97531, 34567, 45678, 56789, 23456};
static ga_seed_pool_t seed_pool = {.capacity = GA_SEED_COUNT, .seeds = seeds};

static gp_register_t gp_global_reg = {
    .independent_variables = GP_INDEPENDENT_VARIABLES,
    .constants = GP_CONSTANTS,
    .tmp_registers = GP_TMP_REGISTER,
    .value = {0.0}};

static size_t gp_global_seed = 97531;
#define GP_POPULATION_SIZE 5000
#define GP_GENERATION 5000
#define GP_SAMPLES 150

static gp_problem_t gp_problem = {.target_fn = gp_target_fn,
                                  .noise_fn = NULL,
                                  .x_min = 0.0,
                                  .x_max = 4.0 * M_PI,
                                  .reg = &gp_global_reg,
                                  .num_samples = GP_SAMPLES,
                                  .seed = &gp_global_seed};

static ga_pipeline_t pipeline[] = {{ga_parent_selection, NULL},
                                   {ga_crossover, NULL},
                                   {ga_mutation, NULL},
                                   {ga_survivor_selection, NULL},
                                   {ga_fitness, &gp_problem}};

//////////////////////////////////////////////////////////////////////////////////
static int gp_export_history(const ga_t *ga, const char *path)
{
    FILE *f = fopen(path, "w");
    if (f == NULL) return -1;

    fprintf(f, "generation,max,min,mean,std_dev\n");
    for (size_t g = 0; g < ga->history.count; ++g) {
        fprintf(f, "%zu,%.8f,%.8f,%.8f,%.8f\n", g + 1,
                ga->history.max[g], ga->history.min[g],
                ga->history.mean[g], ga->history.std_dev[g]);
    }
    return fclose(f);
}
//////////////////////////////////////////////////////////////////////////////////

int main(void) {
    ga_t* ga = NULL;
    ga_status_t status = GA_OK;

    // create
    status = ga_create(GP_POPULATION_SIZE, &methods, &config, &params,
                       &seed_pool, &ga);
    if (status != GA_OK) {
        fprintf(stderr, "\n ga_create failed: %s", ga_strerror(status));
        return 1;
    }

    // init
    ga_init_ctx_t init_ctx = {.dispatcher = NULL,
                              .prng_range = NULL,
                              .seed_ptr = &seeds[GA_SEED_INIT],
                              .user_data = &gp_problem};

    status = ga_init(ga, &init_ctx);
    if (status != GA_OK) {
        fprintf(stderr, "\n ga_init failed: %s", ga_strerror(status));
        ga_destroy(ga);
        return 1;
    }

    // run
    size_t pipeline_size = sizeof(pipeline) / sizeof(pipeline[0]);
    status = ga_run(ga, pipeline, pipeline_size, GP_GENERATION, NULL);
    if (status != GA_OK) {
        fprintf(stderr, "\n ga_run failed: %s", ga_strerror(status));
        ga_destroy(ga);
        return 1;
    }

    ga_info(ga);
    gene_t* best_chromosome =
        ga_get_chromosome(ga->pop.chromosomes, ga->pop.size,
                          ga->ch_config.length, ga->history.best_fitness_index);
    gp_print_best_chromosome(best_chromosome, &config);

    char path[256] = "examples/genetic_programming/output";

    time_t now = time(NULL);
    struct tm* t = localtime(&now);
    char timestamp[32];
    strftime(timestamp, sizeof(timestamp), "%Y%m%d_%H%M%S", t);
    snprintf(path, sizeof(path),
             "examples/genetic_programming/output/gp_results_%s.dat",
             timestamp);

    gp_export_comparison(path, ga, GP_GENERATION, best_chromosome, &config,
                         &gp_problem);

    gp_export_history(ga, "examples/genetic_programming/output/gp_history.dat");
    ga_destroy(ga);

    return EXIT_SUCCESS;
}
