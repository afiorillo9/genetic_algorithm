/**
 * @file ga_crossover.c
 * @brief Implementation of crossover operators for the Genetic Algorithm (GA)
 * engine.
 * @details Provides concrete implementations of single-point, multi-point, and
 * uniform-random crossover strategies for recombining parental chromosomes,
 * plus an Order Crossover (OX1) operator for permutation-encoded genomes.
 * Features internal helper functions to minimize code duplication and ensure
 * linear-time chromosome slicing.
 *
 * @ingroup ga_crossover
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.2.0
 * @date 2026-11-08
 * @last_modified 2026-11-26
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Generic K-point crossover engine supporting arbitrary slice boundaries.
 * - Single-point crossover variants (mid-point split and uniform-random cut
 *   position).
 * - Fixed multi-point presets (double-point and triple-point crossover).
 * - Permutation-preserving OX1 crossover for tour/ordering problems.
 * - Bounds-checked segment-based recombination logic using engine PRNG state.
 */

#include "ga_crossover.h"

#include "ga_utility.h"

/* ===================================================================== */
/*                        Internal Helper Functions                      */
/* ===================================================================== */

/* Internal helper performing single-point crossover at an explicit cut index.
 */
ga_status_t crossover_single_point(gene_t* parent_a, gene_t* parent_b,
                                   gene_t* child_a, gene_t* child_b,
                                   ch_config_t* ch_config, size_t point) {
    if (parent_a == NULL || parent_b == NULL || child_a == NULL ||
        child_b == NULL || ch_config == NULL)
        return GA_ERR_NULL_POINTER;

    for (size_t i = 0; i < ch_config->length; i++) {
        if (i < point) {
            child_a[i] = parent_a[i];
            child_b[i] = parent_b[i];
        } else {
            child_a[i] = parent_b[i];
            child_b[i] = parent_a[i];
        }
    }
    return GA_OK;
}

/* Internal helper performing K-point crossover across sorted split indices. */
ga_status_t crossover_k_point(gene_t* parent_a, gene_t* parent_b,
                              gene_t* child_a, gene_t* child_b,
                              ch_config_t* ch_config, const size_t* points,
                              size_t points_size) {
    if (parent_a == NULL || parent_b == NULL || child_a == NULL ||
        child_b == NULL || ch_config == NULL ||
        (points_size > 0 && points == NULL))
        return GA_ERR_NULL_POINTER;

    if (points_size > ch_config->length ||
        (points_size > 0 && points[points_size - 1] >= ch_config->length))
        return GA_ERR_INVALID_PARAM;

    size_t head = 0;
    for (size_t i = 0; i <= points_size; i++) {
        size_t tail = (i < points_size) ? points[i] : ch_config->length;
        while (head < tail) {
            if (i & 1) {
                child_a[head] = parent_a[head];
                child_b[head] = parent_b[head];
            } else {
                child_a[head] = parent_b[head];
                child_b[head] = parent_a[head];
            }
            head++;
        }
    }
    return GA_OK;
}

/* Single-point crossover splitting chromosomes at ch_config->length / 2. */
ga_status_t ga_crossover_single_point(gene_t* parent_a, gene_t* parent_b,
                                      gene_t* child_a, gene_t* child_b,
                                      ch_config_t* ch_config, void* user_data) {
    (void)user_data;
    if (parent_a == NULL || parent_b == NULL || child_a == NULL ||
        child_b == NULL || ch_config == NULL)
        return GA_ERR_NULL_POINTER;

    size_t point = ch_config->length / 2;
    return crossover_single_point(parent_a, parent_b, child_a, child_b,
                                  ch_config, point);
}

/* Single-point crossover with a uniformly sampled cut position in [1, length -
 * 1]. */
ga_status_t ga_crossover_single_point_uniform_random(
    gene_t* parent_a, gene_t* parent_b, gene_t* child_a, gene_t* child_b,
    ch_config_t* ch_config, void* user_data) {
    if (parent_a == NULL || parent_b == NULL || child_a == NULL ||
        child_b == NULL || ch_config == NULL)
        return GA_ERR_NULL_POINTER;

    if (ch_config->length <= 1) {
        return GA_ERR_INVALID_PARAM;
    }
    prng_range_u64_f prng = prng_range_u64;
    size_t seed = prng_random_seed();
    size_t* seed_ptr = &seed;

    ga_crossover_ctx_t* ctx = (ga_crossover_ctx_t*)user_data;

    if (ctx != NULL) {
        if (ctx->prng != NULL) prng = ctx->prng;
        if (ctx->seed != NULL) seed_ptr = ctx->seed;
    }

    size_t point = 1 + (size_t)prng(seed_ptr, 0, ch_config->length - 2);
    return crossover_single_point(parent_a, parent_b, child_a, child_b,
                                  ch_config, point);
}

/* Two-point crossover splitting chromosomes at 1/3 and 2/3 of length. */
ga_status_t ga_crossover_double_point(gene_t* parent_a, gene_t* parent_b,
                                      gene_t* child_a, gene_t* child_b,
                                      ch_config_t* ch_config, void* user_data) {
    (void)user_data;
    if (parent_a == NULL || parent_b == NULL || child_a == NULL ||
        child_b == NULL || ch_config == NULL)
        return GA_ERR_NULL_POINTER;

    if (ch_config->length < 3) {
        return GA_ERR_INVALID_PARAM;
    }

    size_t points[2] = {0};
    points[0] = ch_config->length / 3;
    points[1] = points[0] * 2;
    return crossover_k_point(parent_a, parent_b, child_a, child_b, ch_config,
                             points, 2);
}

/* Three-point crossover splitting chromosomes at 1/4, 2/4, and 3/4 of length.
 */
ga_status_t ga_crossover_triple_point(gene_t* parent_a, gene_t* parent_b,
                                      gene_t* child_a, gene_t* child_b,
                                      ch_config_t* ch_config, void* user_data) {
    (void)user_data;
    if (parent_a == NULL || parent_b == NULL || child_a == NULL ||
        child_b == NULL || ch_config == NULL)
        return GA_ERR_NULL_POINTER;

    if (ch_config->length < 4) {
        return GA_ERR_INVALID_PARAM;
    }

    size_t points[3] = {0};
    points[0] = ch_config->length / 4;
    points[1] = points[0] * 2;
    points[2] = points[0] * 3;
    return crossover_k_point(parent_a, parent_b, child_a, child_b, ch_config,
                             points, 3);
}

/* Internal OX1 Order Crossover implementation for permutation genomes. */
ga_status_t order_crossover_ox1(const gene_t* parent_a, const gene_t* parent_b,
                                gene_t* child_a, gene_t* child_b, size_t length,
                                size_t cut1, size_t cut2) {
    bool* seen_a = ga_calloc(length, sizeof(*seen_a));
    bool* seen_b = ga_calloc(length, sizeof(*seen_b));

    if (seen_a == NULL || seen_b == NULL) {
        ga_free(seen_a);
        ga_free(seen_b);
        return GA_ERR_ALLOCATION_FAILED;
    }

    for (size_t i = cut1; i < cut2; ++i) {
        child_a[i] = parent_a[i];
        child_b[i] = parent_b[i];

        seen_a[parent_a[i].val_u64] = true;
        seen_b[parent_b[i].val_u64] = true;
    }

    size_t pos_a = cut2 % length;
    size_t pos_b = cut2 % length;

    size_t src_a = cut2 % length;
    size_t src_b = cut2 % length;

    for (size_t filled = 0; filled < length - (cut2 - cut1);) {
        /* fill child_a from parent_b */
        while (seen_a[parent_b[src_a].val_u64]) {
            src_a = (src_a + 1) % length;
        }

        child_a[pos_a] = parent_b[src_a];
        seen_a[parent_b[src_a].val_u64] = true;

        src_a = (src_a + 1) % length;
        pos_a = (pos_a + 1) % length;

        /* fill child_b from parent_a */
        while (seen_b[parent_a[src_b].val_u64]) {
            src_b = (src_b + 1) % length;
        }

        child_b[pos_b] = parent_a[src_b];
        seen_b[parent_a[src_b].val_u64] = true;

        src_b = (src_b + 1) % length;
        pos_b = (pos_b + 1) % length;

        ++filled;
    }

    ga_free(seen_a);
    ga_free(seen_b);

    return GA_OK;
}

/* Permutation-preserving crossover (OX1) with random cut points. */
ga_status_t ga_crossover_permutation(gene_t* parent_a, gene_t* parent_b,
                                     gene_t* child_a, gene_t* child_b,
                                     ch_config_t* ch_config, void* user_data) {
    if (parent_a == NULL || parent_b == NULL || child_a == NULL ||
        child_b == NULL || ch_config == NULL)
        return GA_ERR_NULL_POINTER;

    size_t length = ch_config->length;

    if (length < 2) return GA_ERR_INVALID_PARAM;

    prng_range_u64_f prng = prng_range_u64;
    ga_seed_t seed = prng_random_seed();
    ga_seed_t* seed_ptr = &seed;

    ga_crossover_ctx_t* ctx = (ga_crossover_ctx_t*)user_data;
    if (ctx != NULL) {
        if (ctx->prng != NULL) prng = ctx->prng;
        if (ctx->seed != NULL) seed_ptr = ctx->seed;
    }

    size_t cut1 = (size_t)prng(seed_ptr, 0, length - 1);
    size_t cut2 = (size_t)prng(seed_ptr, 0, length - 2);

    if (cut2 >= cut1) ++cut2;

    if (cut1 > cut2) {
        size_t tmp = cut1;
        cut1 = cut2;
        cut2 = tmp;
    }

    return order_crossover_ox1(parent_a, parent_b, child_a, child_b, length,
                               cut1, cut2);
}