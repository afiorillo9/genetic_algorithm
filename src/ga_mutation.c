/**
 * @file ga_mutation.c
 * @brief Implementation of mutation operators for the Genetic Algorithm (GA)
 * engine.
 * @details Provides concrete implementations for mutation strategies such as
 *          Uniform Random Resetting (URR), utilizing the PRNG subsystem and
 *          gene-level dispatchers to perturb alleles within bounds.
 *
 * @ingroup ga_mutation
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
 * - Bounds-checked stochastic allele re-initialization using engine PRNG
 * environments.
 */

#include "ga_mutation.h"

#include <stdio.h>

#include "ga_engine.h"

/* Performs Uniform Random Resetting (URR) mutation on a chromosome. */
ga_status_t ga_mutation_urr(gene_t* ch, ch_config_t* config,
                            ga_rate_t mutation_rate, size_t* mutation_count,
                            void* user_data) {
    if (ch == NULL || config == NULL) {
        return GA_ERR_NULL_POINTER;
    }

    prng_dispatcher_f prng_dispatcher = prng_dispatch_default;
    prng_range_d_f prng_double = prng_range_d;
    size_t seed = prng_random_seed();
    size_t* seed_ptr = &seed;

    ga_mutation_ctx_t* ctx = (ga_mutation_ctx_t*)user_data;
    if (ctx != NULL) {
        if (ctx->prng_double != NULL) prng_double = ctx->prng_double;
        ;
        if (ctx->seed != NULL) seed_ptr = ctx->seed;
        if (ctx->dispatcher != NULL) prng_dispatcher = ctx->dispatcher;
    }

    size_t mc = 0;

    for (size_t i = 0; i < config->length; i++) {
        ga_rate_t rate = prng_double(seed_ptr, 0.0, 1.0);

        if (rate <= mutation_rate) {
            prng_gene_f prng_func = prng_dispatcher(config->specs[i].type);
            if (prng_func == NULL) {
                return GA_ERR_INVALID_PARAM;
            }
            prng_func(seed_ptr, &ch[i], config->specs[i].min,
                      config->specs[i].max);
            mc++;
        }
    }
    *mutation_count += mc;
    return GA_OK;
}

/**
 * @brief Draws an unsigned 64-bit integer in `[min, max]` via a `TYPE_UINT`
 * generator resolved from `dispantcher`.
 * @param[in]     dispantcher PRNG dispatcher callback.
 * @param[in,out] seed        Mutable PRNG seed state.
 * @param[in]     min         Lower bound (inclusive).
 * @param[in]     max         Upper bound (inclusive).
 * @return Generated `uint64_t` value in `[min, max]`.
 */
static inline uint64_t wrap_prng_u64(prng_dispatcher_f dispantcher,
                                     ga_seed_t* seed, uint64_t min,
                                     uint64_t max) {
    prng_gene_f prng = dispantcher(TYPE_UINT);
    gene_specs_t specs = {.min.val_u64 = min, .max.val_u64 = max};
    gene_t ret = {0};
    prng(seed, &ret, specs.min, specs.max);
    return ret.val_u64;
}

ga_status_t ga_mutation_permutation(gene_t* ch, ch_config_t* config,
                                    ga_rate_t mutation_rate,
                                    size_t* mutation_count, void* user_data) {
    if (ch == NULL || config == NULL) {
        return GA_ERR_NULL_POINTER;
    }

    prng_dispatcher_f dispatcher = prng_dispatch_default;
    prng_range_d_f prng_double = prng_range_d;
    size_t seed = prng_random_seed();
    size_t* seed_ptr = &seed;

    ga_mutation_ctx_t* ctx = (ga_mutation_ctx_t*)user_data;
    if (ctx != NULL) {
        if (ctx->dispatcher != NULL) dispatcher = ctx->dispatcher;
        if (ctx->seed != NULL) seed_ptr = ctx->seed;
        if (ctx->prng_double != NULL) prng_double = ctx->prng_double;
    }

    size_t mc = 0;

    for (size_t i = 0; i < config->length; i++) {
        ga_rate_t rate = prng_double(seed_ptr, 0.0, 1.0);
        if (rate <= mutation_rate) {
            size_t pos =
                wrap_prng_u64(dispatcher, seed_ptr, i, config->length - 1);
            if (pos != i) {
                gene_swap(&ch[i], &ch[pos]);
                mc++;
            }
        }
    }
    *mutation_count += mc;
    return GA_OK;
}

ga_status_t ga_mutation_inversion(gene_t* ch, ch_config_t* config,
                                  ga_rate_t mutation_rate,
                                  size_t* mutation_count, void* user_data) {
    if (ch == NULL || config == NULL) {
        return GA_ERR_NULL_POINTER;
    }

    if (config->length <= 1 || mutation_rate < 0.0 || mutation_rate > 1.0) {
        return GA_ERR_INVALID_PARAM;
    }

    prng_dispatcher_f dispatcher = prng_dispatch_default;
    prng_range_d_f prng_double = prng_range_d;
    ga_seed_t seed = (ga_seed_t)prng_random_seed();
    ga_seed_t* seed_ptr = &seed;

    ga_mutation_ctx_t* ctx = (ga_mutation_ctx_t*)user_data;
    if (ctx != NULL) {
        if (ctx->dispatcher != NULL) dispatcher = ctx->dispatcher;
        if (ctx->seed != NULL) seed_ptr = ctx->seed;
        if (ctx->prng_double != NULL) prng_double = ctx->prng_double;
    }

    size_t mc = 0;

    ga_rate_t r = prng_double(seed_ptr, 0.0, 1.0);
    if (r <= mutation_rate) {
        size_t i =
            (size_t)wrap_prng_u64(dispatcher, seed_ptr, 0, config->length - 1);
        size_t j =
            (size_t)wrap_prng_u64(dispatcher, seed_ptr, 0, config->length - 1);

        if (i != j) {
            if (i > j) {
                size_t tmp = i;
                i = j;
                j = tmp;
            }

            size_t left = i;
            size_t right = j;
            while (left < right) {
                gene_swap(&ch[left], &ch[right]);
                left++;
                right--;
            }

            mc++;
        }
    }
    *mutation_count += mc;
    return GA_OK;
}