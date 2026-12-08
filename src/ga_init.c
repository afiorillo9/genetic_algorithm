/**
 * @file ga_init.c
 * @brief Implementation of chromosome initialization operators for the GA
 * engine.
 * @details Provides random and permutation-based chromosome initialization
 * routines (`init_random`, `init_permutation`) along with integer-to-gene
 * conversion (`i_to_gene`), supporting custom PRNG dispatchers, bounded range
 * generators, and caller-supplied ::ga_init_ctx_t execution contexts.
 *
 * @ingroup ga_init
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.1.0
 * @date 2026-11-22
 * @last_modified 2026-11-24
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Random gene initialization across configured chromosome specs
 *   (`init_random`)
 * - Permutation chromosome initialization with Fisher–Yates shuffling
 *   (`init_permutation`)
 * - Polymorphic conversion from integer values to `gene_t` alleles
 *   (`i_to_gene`)
 *
 * @note In `init_random`, verify the `ctx->seed_ptr == NULL` check before
 * reading `ctx->seed_ptr` when overriding `seed_ptr`.
 */

#include "ga_init.h"

#include "chromosome.h"
#include "ga_error.h"
#include "gene.h"
#include "prng.h"

/* Initializes a chromosome with uniformly random alleles. */
ga_status_t init_random(gene_t* chromosome, ch_config_t* ch_config,
                        void* user_data) {
    if (chromosome == NULL || ch_config == NULL) {
        return GA_ERR_NULL_POINTER;
    }
    size_t seed = prng_random_seed();
    size_t* seed_ptr = &seed;
    prng_dispatcher_f dispatcher = prng_dispatch_default;
    ga_init_ctx_t* ctx = (ga_init_ctx_t*)user_data;
    if (ctx != NULL) {
        if (ctx->dispatcher != NULL) dispatcher = ctx->dispatcher;
        if (ctx->seed_ptr != NULL) seed_ptr = ctx->seed_ptr;
    }
    for (size_t i = 0; i < ch_config->length; i++) {
        gene_init(seed_ptr, &ch_config->specs[i], dispatcher, &chromosome[i]);
    }
    return GA_OK;
}

/* Converts an integer value to a gene_t using a runtime type tag. */
gene_t i_to_gene(gene_type_t type, int64_t val) {
    gene_t ret = {0};
    switch (type) {
        case TYPE_BOOL: {
            ret.val_b = (val & 1);
        } break;
        case TYPE_INT: {
            ret.val_i64 = val;
        } break;
        case TYPE_UINT: {
            ret.val_u64 = (uint64_t)val;
        } break;
        case TYPE_DOUBLE: {
            ret.val_d = (double)val;
        } break;
        default:
            ret.val_u64 = 0;
    }
    return ret;
}

/* Initializes a chromosome as a random permutation of [0, length). */
ga_status_t init_permutation(gene_t* chromosome, ch_config_t* ch_config,
                             void* user_data) {
    if (chromosome == NULL || ch_config == NULL || ch_config->specs == NULL) {
        return GA_ERR_NULL_POINTER;
    }
    if (ch_config->length < 1) return GA_ERR_INVALID_PARAM;

    size_t seed = prng_random_seed();
    prng_range_u64_f prng_range = prng_range_u64;
    size_t* seed_ptr = &seed;

    ga_init_ctx_t* ctx = (ga_init_ctx_t*)user_data;
    if (ctx != NULL) {
        if (ctx->seed_ptr != NULL) seed_ptr = ctx->seed_ptr;
        if (ctx->prng_range != NULL) prng_range = ctx->prng_range;
    }

    for (size_t i = 0; i < ch_config->length; i++) {
        chromosome[i] = i_to_gene(ch_config->specs[i].type, (int)i);
    }

    /* Fisher–Yates shuffle (in-place). */
    for (size_t i = 0; i < ch_config->length - 1; i++) {
        size_t index = prng_range(seed_ptr, i, ch_config->length - 1);
        if (index != i) gene_swap(&chromosome[i], &chromosome[index]);
    }
    return GA_OK;
}