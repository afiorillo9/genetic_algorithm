/**
 * @file ga_mutation.c
 * @brief Implementation of mutation operators for the Genetic Algorithm (GA) engine.
 * @details Provides concrete implementations for mutation strategies such as 
 *          Uniform Random Resetting (URR), utilizing the PRNG subsystem and 
 *          gene-level dispatchers to perturb alleles within bounds.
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
 * - Uniform Random Resetting (URR) mutation supporting polymorphic gene types.
 * - Bounds-checked stochastic allele re-initialization using engine PRNG environments.
 */

#include "ga_mutation.h"
#include "ga_engine.h"
#include "ga_error.h"
#include "gene.h"
#include "prng.h"
#include <stdio.h>

/**
 * @brief Performs Uniform Random Resetting (URR) mutation on a chromosome.
 */
size_t ga_mutation_urr(gene_t *ch, ch_config_t *config, ga_rate_t mutation_rate, void *user_data) {
    if (ch == NULL || config == NULL || user_data == NULL) {
        fprintf(stderr, "[%s - %d] ERROR on ga_mutation_urr, input null", __FILE__, __LINE__);
        ga_strerror(GA_ERR_NULL_POINTER);
        return 0;
    }

    ga_mutation_ctx_t *ctx = (ga_mutation_ctx_t *)user_data;
    if (ctx == NULL || ctx->prng_env == NULL || ctx->prng_env->seed == NULL) {
        fprintf(stderr, "[%s - %d] ERROR on ga_mutation_urr, user data null", __FILE__, __LINE__);
        ga_strerror(GA_ERR_NULL_POINTER);
        return 0;
    }

    prng_env_t *prng_env = ctx->prng_env;
    prng_range_d_f prng_double = ctx->prng_double;
    if (prng_double == NULL) {
        fprintf(stderr, "[%s - %d] ERROR on ga_mutation_urr, prng double null", __FILE__, __LINE__);
        ga_strerror(GA_ERR_NULL_POINTER);
        return 0;
    }
    if (prng_env->prng_dispatcher == NULL) {
        fprintf(stderr, "[%s - %d] ERROR on ga_mutation_urr, prng dispatcher null", __FILE__, __LINE__);
        ga_strerror(GA_ERR_NULL_POINTER);
        return 0;
    }
    size_t mutation_count = 0;

    for (size_t i = 0; i < config->length; i++) {
        ga_rate_t rate = prng_double(prng_env->seed, 0.0, 1.0);
        
        if (rate <= mutation_rate) {
            prng_gene_f prng_func = prng_env->prng_dispatcher(config->specs[i].type);
            if (prng_func == NULL) {
                fprintf(stderr, "ERROR: Failed to resolve PRNG function for gene type at [%s:%d]\n", __FILE__, __LINE__);
                return 0;
            }
            prng_func(prng_env->seed, &ch[i], config->specs[i].min, config->specs[i].max);
            mutation_count++;
        }
    }
    
    return mutation_count;
}