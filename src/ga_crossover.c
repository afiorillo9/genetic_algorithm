/**
 * @file ga_crossover.c
 * @brief Implementation of crossover operators for the Genetic Algorithm (GA) engine.
 * @details Provides concrete implementations of single-point, multi-point, and uniform-random
 *          crossover strategies for recombining parental chromosomes. Features internal
 *          helper functions to minimize code duplication and ensure linear-time chromosome slicing.
 *
 * @defgroup ga_crossover Crossover Operators
 * @brief Chromosome recombination strategies (single-point, uniform-random, double-point, and triple-point).
 * @{
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.2.0
 * @date 2026-11-08
 * @last_modified 2026-11-19
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Generic K-point crossover engine supporting arbitrary slice boundaries.
 * - Single-point crossover variants (mid-point split and uniform-random cut position).
 * - Fixed multi-point presets (double-point and triple-point crossover).
 * - Bounds-checked segment-based recombination logic using engine PRNG state.
 */

#include "ga_engine.h"
#include "ga_crossover.h"
#include "prng.h"




/* --- Internal Helper Functions --- */

/**
 * @brief Internal helper performing single-point crossover at an explicit cut index `point`.
 * @details Genes at indices `< point` come from `parent_a` into `child_a` and `parent_b` into `child_b`;
 *          genes at indices `>= point` are swapped between parents.
 *
 * @param[in]  parent_a  First parent chromosome.
 * @param[in]  parent_b  Second parent chromosome.
 * @param[out] child_a   First offspring chromosome buffer.
 * @param[out] child_b   Second offspring chromosome buffer.
 * @param[in]  ch_config Chromosome layout specification (`length`).
 * @param[in]  point     Crossover split index in `[0, ch_config->length]`.
 * @return `GA_OK` on success, or `GA_ERR_NULL_POINTER` if any pointer argument is `NULL`.
 */
static ga_status_t _ga_crossover_single_point(gene_t *parent_a, 
                                             gene_t *parent_b, 
                                             gene_t *child_a, 
                                             gene_t *child_b, 
                                             ch_config_t *ch_config,
                                             size_t point)
{
    if (parent_a == NULL || parent_b == NULL || child_a == NULL || child_b == NULL || ch_config == NULL) 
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

/**
 * @brief Internal helper performing K-point crossover across sorted split indices `points`.
 * @details Iterates through segments bounded by `points[0 .. points_size - 1]` up to `ch_config->length`,
 *          alternating which parent supplies genes to `child_a` and `child_b` on each segment.
 *
 * @param[in]  parent_a    First parent chromosome.
 * @param[in]  parent_b    Second parent chromosome.
 * @param[out] child_a     First offspring chromosome buffer.
 * @param[out] child_b     Second offspring chromosome buffer.
 * @param[in]  ch_config   Chromosome layout specification (`length`).
 * @param[in]  points      Array of ascending crossover cut positions (required when `points_size > 0`).
 * @param[in]  points_size Number of cut points in `points`.
 * @return `GA_OK` on success, `GA_ERR_NULL_POINTER` for missing pointers, or `GA_ERR_INVALID_PARAM`
 *         if `points_size > ch_config->length` or the last cut index is out of bounds.
 */
static ga_status_t _ga_crossover_k_point(gene_t *parent_a, gene_t *parent_b, 
                                        gene_t *child_a, gene_t *child_b, 
                                        ch_config_t *ch_config, const size_t *points, 
                                        size_t points_size)
{
    if (parent_a == NULL || parent_b == NULL || child_a == NULL || child_b == NULL || ch_config == NULL || (points_size > 0 && points == NULL)) 
        return GA_ERR_NULL_POINTER;
        
    if (points_size > ch_config->length || (points_size > 0 && points[points_size - 1] >= ch_config->length))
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

/**
 * @brief Single-point crossover splitting chromosomes at `ch_config->length / 2`.
 * @param[in]  parent_a  First parent chromosome.
 * @param[in]  parent_b  Second parent chromosome.
 * @param[out] child_a   First offspring chromosome buffer.
 * @param[out] child_b   Second offspring chromosome buffer.
 * @param[in]  ch_config Chromosome layout specification.
 * @param[in]  user_data Unused.
 * @return `GA_OK` on success, or `GA_ERR_NULL_POINTER` if any required pointer is `NULL`.
 */
ga_status_t ga_crossover_single_point(gene_t *parent_a, 
                                      gene_t *parent_b, 
                                      gene_t *child_a, 
                                      gene_t *child_b, 
                                      ch_config_t *ch_config,
                                      void *user_data)
{
    (void)user_data;
    if (parent_a == NULL || parent_b == NULL || child_a == NULL || child_b == NULL || ch_config == NULL) 
        return GA_ERR_NULL_POINTER;
        
    size_t point = ch_config->length / 2;
    return _ga_crossover_single_point(parent_a, parent_b, child_a, child_b, ch_config, point);
}

/**
 * @brief Single-point crossover with a uniformly sampled cut position in `[1, ch_config->length - 1]`.
 * @param[in]  parent_a  First parent chromosome.
 * @param[in]  parent_b  Second parent chromosome.
 * @param[out] child_a   First offspring chromosome buffer.
 * @param[out] child_b   Second offspring chromosome buffer.
 * @param[in]  ch_config Chromosome layout specification (`length` must be greater than 1).
 * @param[in]  user_data Pointer to a `ga_crossover_ctx_t` containing a valid `prng_env` and `seed`.
 * @return `GA_OK` on success, `GA_ERR_NULL_POINTER` for missing pointers/context, or `GA_ERR_INVALID_PARAM`
 *         if `ch_config->length <= 1`.
 */
ga_status_t ga_crossover_single_point_uniform_random(gene_t *parent_a, 
                                                     gene_t *parent_b, 
                                                     gene_t *child_a, 
                                                     gene_t *child_b, 
                                                     ch_config_t *ch_config,
                                                     void *user_data)
{
    if (parent_a == NULL || parent_b == NULL || child_a == NULL || child_b == NULL || ch_config == NULL) 
        return GA_ERR_NULL_POINTER;
        
    if (ch_config->length <= 1) {
        return GA_ERR_INVALID_PARAM;
    }
    prng_range_u_f prng = prng_range_uint64;
    size_t seed = rand();
    size_t *seed_ptr = &seed;

    ga_crossover_ctx_t *ctx = (ga_crossover_ctx_t *)user_data;
    if (ctx != NULL && ctx->prng != NULL && ctx->seed != NULL) {
        prng = ctx->prng;
        seed_ptr = ctx->seed;
    }
    size_t point = 1 + (size_t)prng(seed_ptr, 0, ch_config->length - 2); 
    return _ga_crossover_single_point(parent_a, parent_b, child_a, child_b, ch_config, point);
}

/**
 * @brief Two-point crossover splitting chromosomes at `1/3` and `2/3` of `ch_config->length`.
 * @param[in]  parent_a  First parent chromosome.
 * @param[in]  parent_b  Second parent chromosome.
 * @param[out] child_a   First offspring chromosome buffer.
 * @param[out] child_b   Second offspring chromosome buffer.
 * @param[in]  ch_config Chromosome layout specification (`length` must be at least 3).
 * @param[in]  user_data Unused.
 * @return `GA_OK` on success, `GA_ERR_NULL_POINTER` for null pointers, or `GA_ERR_INVALID_PARAM`
 *         if `ch_config->length < 3`.
 */
ga_status_t ga_crossover_double_point(gene_t *parent_a, gene_t *parent_b, 
                                      gene_t *child_a, gene_t *child_b, 
                                      ch_config_t *ch_config, void *user_data)
{
    (void)user_data;
    if (parent_a == NULL || parent_b == NULL || child_a == NULL || child_b == NULL || ch_config == NULL) 
        return GA_ERR_NULL_POINTER;
        
    if (ch_config->length < 3) {
        return GA_ERR_INVALID_PARAM;
    }
    
    size_t points[2] = {0};
    points[0] = ch_config->length / 3;
    points[1] = points[0] * 2;
    return _ga_crossover_k_point(parent_a, parent_b, child_a, child_b, ch_config, points, 2);
}

/**
 * @brief Three-point crossover splitting chromosomes at `1/4`, `2/4`, and `3/4` of `ch_config->length`.
 * @param[in]  parent_a  First parent chromosome.
 * @param[in]  parent_b  Second parent chromosome.
 * @param[out] child_a   First offspring chromosome buffer.
 * @param[out] child_b   Second offspring chromosome buffer.
 * @param[in]  ch_config Chromosome layout specification (`length` must be at least 4).
 * @param[in]  user_data Unused.
 * @return `GA_OK` on success, `GA_ERR_NULL_POINTER` for null pointers, or `GA_ERR_INVALID_PARAM`
 *         if `ch_config->length < 4`.
 */
ga_status_t ga_crossover_triple_point(gene_t *parent_a, gene_t *parent_b, 
                                      gene_t *child_a, gene_t *child_b, 
                                      ch_config_t *ch_config, void *user_data)
{
    (void)user_data;
    if (parent_a == NULL || parent_b == NULL || child_a == NULL || child_b == NULL || ch_config == NULL) 
        return GA_ERR_NULL_POINTER;

    if (ch_config->length < 4) {
        return GA_ERR_INVALID_PARAM;
    }

    size_t points[3] = {0};
    points[0] = ch_config->length / 4;
    points[1] = points[0] * 2;
    points[2] = points[0] * 3;
    return _ga_crossover_k_point(parent_a, parent_b, child_a, child_b, ch_config, points, 3);
}


ga_status_t order_crossover_ox1(gene_t *parent_a, gene_t *parent_b, gene_t *child_a, gene_t *child_b, size_t length, size_t point_cut) {
    size_t *map = calloc(length, sizeof(size_t));
    if (map == NULL) {
        return GA_ERR_ALLOCATION_FAILED;
    }

    gene_t *pa = parent_a;
    gene_t *pb = parent_b;
    if ((rand() % 100) < 50) {
        pa = parent_b;
        pb = parent_a;
    }

    for (size_t i = 0; i < length; i++) {
        size_t index = (size_t)pa[i].val_u;
        if (index >= length) {
            free(map);
            return GA_ERR_INVALID_PARAM;
        }
        if (i < point_cut) {
            child_a[i] = pa[i];
            map[index] = 1;
        } else {
            child_b[i] = pa[i];
            map[index] = 2;
        }
    }

    // Fill child_a
    size_t j = 0;
    for (size_t i = point_cut; i < length; i++) {
        while (j < length) {
            bool is_present = (map[(size_t)pb[j].val_u] == 1);
            if (is_present) {
                j++;
            } else {
                break;
            }
        }
        if (j >= length) {
            free(map);
            return GA_ERR_INVALID_PARAM;
        }
        child_a[i] = pb[j++];
    }

    // Fill child_b
    j = 0;
    for (size_t i = 0; i < point_cut; i++) {
        while (j < length) {
            bool is_present = (map[(size_t)pb[j].val_u] == 2);
            if (is_present) {
                j++;
            } else {
                break;
            }
        }
        if (j >= length) {
            free(map);
            return GA_ERR_INVALID_PARAM;
        }
        child_b[i] = pb[j++];
    }
    free(map);
    return GA_OK;
}

ga_status_t ga_crossover_permutation(gene_t *parent_a, gene_t *parent_b, 
                                      gene_t *child_a, gene_t *child_b, 
                                      ch_config_t *ch_config, void *user_data)
{
    if(parent_a == NULL || parent_b == NULL || child_a == NULL || child_b == NULL || ch_config == NULL)
        return GA_ERR_NULL_POINTER;
    if(ch_config->length < 1) return GA_ERR_INVALID_PARAM;

    prng_range_u_f prng = prng_next_uint64;
    ga_seed_t seed = rand();
    ga_seed_t *seed_ptr = &seed;

    if(user_data != NULL){
        ga_crossover_ctx_t *ctx = (ga_crossover_ctx_t*)user_data;
        if(ctx->prng == NULL || ctx->seed == NULL) return GA_ERR_INVALID_PARAM;
        seed_ptr = ctx->seed;
        prng = ctx->prng;
    }

    size_t point_cut = prng(seed_ptr, 0, ch_config->length - 1);
    ga_status_t status = GA_OK;
    status = order_crossover_ox1(parent_a, parent_b, child_a, child_b, ch_config->length, point_cut);
    if(status != GA_OK){
        return status;
    }
    return GA_OK;
}

/** @} */