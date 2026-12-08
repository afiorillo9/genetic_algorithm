/**
 * @file ga_crossover.h
 * @brief Public interface declarations for Genetic Algorithm (GA) crossover
 * operators.
 * @details Declares the function prototypes and configuration constants for
 * standard recombination strategies, including single-point (midpoint and
 * uniform-random), double-point, triple-point, and permutation-preserving
 * (OX1) crossover methods. These operators manipulate contiguous genomic
 * buffers safely within the evolution pipeline.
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
 * - Standardized polymorphic signatures for all genetic crossover routines.
 * - Preset structural operators (single, double, and triple-point crossover).
 * - Stochastic variant support (uniform random single-point crossover).
 * - Order Crossover (OX1) for permutation-encoded chromosomes.
 * - Safe, decoupled headers designed for modular engine orchestration.
 *
 * @note Ensure the parent and child gene buffers are properly allocated before
 * invoking these operators.
 */

#ifndef GA_CROSSOVER_H
#define GA_CROSSOVER_H

#include "chromosome.h"
#include "ga_engine.h"
#include "ga_error.h"
#include "gene.h"
#include "prng.h"

/**
 * @defgroup ga_crossover Crossover Operators
 * @brief Chromosome recombination strategies (single-point, uniform-random,
 * double-point, triple-point, and permutation-preserving OX1).
 *
 * @details This module provides a family of crossover callbacks that share a
 * uniform polymorphic signature:
 * @code
 * ga_status_t (*)(gene_t *parent_a, gene_t *parent_b,
 *                 gene_t *child_a,  gene_t *child_b,
 *                 ch_config_t *ch_config, void *user_data);
 * @endcode
 * This signature allows the GA engine to select and invoke any strategy
 * uniformly during the evolution loop.
 *
 * ### Provided strategies
 * | Function | Type | Cut points |
 * |----------|------|------------|
 * | ::ga_crossover_single_point | Deterministic | `length / 2` |
 * | ::ga_crossover_single_point_uniform_random | Stochastic | `U[1, length-1]`
 * | | ::ga_crossover_double_point | Deterministic | `length/3`, `2·length/3` |
 * | ::ga_crossover_triple_point | Deterministic | `length/4`, `2·length/4`,
 * `3·length/4` | | ::ga_crossover_permutation | Stochastic (OX1) | Two random
 * cuts |
 *
 * ### Usage example
 * @code
 * ga_crossover_ctx_t ctx = {
 *     .user_data = NULL,
 *     .prng      = prng_range_u64,
 *     .seed      = &seed
 * };
 * ga_status_t rc = ga_crossover_single_point_uniform_random(
 *     parent_a, parent_b, child_a, child_b, &ch_config, &ctx);
 * if (rc != GA_OK) { ... }
 * @endcode
 *
 * @{
 */

/**
 * @struct ga_crossover_ctx_t
 * @brief Execution context passed to crossover callbacks.
 *
 * @details Encapsulates the PRNG function pointer and seed pointer used by
 * stochastic crossover strategies (e.g.
 * ::ga_crossover_single_point_uniform_random and ::ga_crossover_permutation).
 * Deterministic operators ignore this context.
 *
 * If a field is `NULL`, the operator falls back to its built-in defaults
 * (::prng_range_u64 and a ::prng_random_seed()-derived local seed).
 */
typedef struct ga_crossover_ctx_t {
    /** @brief Optional caller-supplied context pointer (opaque to operators).
     */
    void* user_data;

    /** @brief PRNG range function used to sample cut positions.
     *  @details If `NULL`, ::prng_range_u64 is used. */
    prng_range_u64_f prng;

    /** @brief Pointer to the PRNG state/seed.
     *  @details If `NULL`, a temporary seed derived from ::prng_random_seed()
     * is used. */
    ga_seed_t* seed;
} ga_crossover_ctx_t;

/**
 * @brief Performs a deterministic single-point crossover at the chromosome
 * midpoint.
 *
 * @details Splits both parents at `ch_config->length / 2`. Genes at indices
 * `< point` are copied from each parent into the corresponding child; genes at
 * indices `>= point` are swapped between parents. This is the canonical
 * one-cut recombination operator.
 *
 * @param[in]  parent_a  Pointer to the first parent's chromosome buffer.
 * @param[in]  parent_b  Pointer to the second parent's chromosome buffer.
 * @param[out] child_a   Pointer to the first offspring's destination buffer.
 * @param[out] child_b   Pointer to the second offspring's destination buffer.
 * @param[in]  ch_config Pointer to chromosome configuration metadata
 *                       (`length` must be `>= 1`).
 * @param[in]  user_data Unused; may be `NULL`.
 *
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if any buffer or config pointer is `NULL`.
 *
 * @pre `parent_a`, `parent_b`, `child_a`, `child_b` each reference at least
 *      `ch_config->length` gene_t elements.
 * @note Child buffers may safely alias the parent buffers.
 * @see ga_crossover_single_point_uniform_random
 */
ga_status_t ga_crossover_single_point(gene_t* parent_a, gene_t* parent_b,
                                      gene_t* child_a, gene_t* child_b,
                                      ch_config_t* ch_config, void* user_data);

/**
 * @brief Performs a single-point crossover at a uniformly random split index.
 *
 * @details Samples a cut position `point` uniformly from `[1, length - 1]`
 * using the PRNG described by the supplied ::ga_crossover_ctx_t, then delegates
 * to the internal single-point helper. If `user_data` is `NULL` (or its `prng`
 * / `seed` fields are `NULL`), the default ::prng_range_u64 and a
 * ::prng_random_seed()-derived seed are used.
 *
 * @param[in]  parent_a  Pointer to the first parent's chromosome buffer.
 * @param[in]  parent_b  Pointer to the second parent's chromosome buffer.
 * @param[out] child_a   Pointer to the first offspring's destination buffer.
 * @param[out] child_b   Pointer to the second offspring's destination buffer.
 * @param[in]  ch_config Pointer to chromosome configuration metadata
 *                       (`length` must be `> 1`).
 * @param[in]  user_data Pointer to a ::ga_crossover_ctx_t (may be `NULL`).
 *
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if any buffer or config pointer is `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if `ch_config->length <= 1` (no interior
 *         cut position exists).
 *
 * @pre `parent_*` and `child_*` reference at least `ch_config->length` genes.
 * @see ga_crossover_single_point, ga_crossover_ctx_t
 */
ga_status_t ga_crossover_single_point_uniform_random(
    gene_t* parent_a, gene_t* parent_b, gene_t* child_a, gene_t* child_b,
    ch_config_t* ch_config, void* user_data);

/**
 * @brief Performs a deterministic double-point crossover.
 *
 * @details Uses two fixed cut points at `length / 3` and `2 * (length / 3)`,
 * alternating parental segments across the chromosome. This operator is a
 * preset specialization of the internal K-point engine.
 *
 * @param[in]  parent_a  Pointer to the first parent's chromosome buffer.
 * @param[in]  parent_b  Pointer to the second parent's chromosome buffer.
 * @param[out] child_a   Pointer to the first offspring's destination buffer.
 * @param[out] child_b   Pointer to the second offspring's destination buffer.
 * @param[in]  ch_config Pointer to chromosome configuration metadata
 *                       (`length` must be `>= 3`).
 * @param[in]  user_data Unused; may be `NULL`.
 *
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if any buffer or config pointer is `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if `ch_config->length < 3`.
 *
 * @see ga_crossover_triple_point
 */
ga_status_t ga_crossover_double_point(gene_t* parent_a, gene_t* parent_b,
                                      gene_t* child_a, gene_t* child_b,
                                      ch_config_t* ch_config, void* user_data);

/**
 * @brief Performs a deterministic triple-point crossover.
 *
 * @details Uses three fixed cut points at `length / 4`, `2 * (length / 4)`, and
 * `3 * (length / 4)`, alternating parental segments across the chromosome. This
 * operator is a preset specialization of the internal K-point engine.
 *
 * @param[in]  parent_a  Pointer to the first parent's chromosome buffer.
 * @param[in]  parent_b  Pointer to the second parent's chromosome buffer.
 * @param[out] child_a   Pointer to the first offspring's destination buffer.
 * @param[out] child_b   Pointer to the second offspring's destination buffer.
 * @param[in]  ch_config Pointer to chromosome configuration metadata
 *                       (`length` must be `>= 4`).
 * @param[in]  user_data Unused; may be `NULL`.
 *
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if any buffer or config pointer is `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if `ch_config->length < 4`.
 *
 * @see ga_crossover_double_point
 */
ga_status_t ga_crossover_triple_point(gene_t* parent_a, gene_t* parent_b,
                                      gene_t* child_a, gene_t* child_b,
                                      ch_config_t* ch_config, void* user_data);

/**
 * @brief Performs permutation-preserving Order Crossover (OX1).
 *
 * @details Suitable for permutation-encoded chromosomes (e.g. TSP tours).
 * Two cut points `cut1 < cut2` are sampled uniformly at random from the
 * chromosome, and the slice `[cut1, cut2)` is copied verbatim from each parent
 * into its child. The remaining genes are filled by walking the *other* parent
 * circularly starting at `cut2` and skipping genes already present in the
 * child, preserving the permutation invariant.
 *
 * ### Algorithm sketch
 * 1. Copy `parent_a[cut1..cut2)` → `child_a`, mark those genes as seen.
 * 2. Copy `parent_b[cut1..cut2)` → `child_b`, mark those genes as seen.
 * 3. Walk `parent_b` (resp. `parent_a`) circularly from `cut2`, filling
 *    `child_a` (resp. `child_b`) from position `cut2` onward with the first
 *    unseen genes encountered.
 *
 * ### Complexity
 * - Time:  `O(length)`
 * - Space: `O(length)` (two `bool` "seen" arrays).
 *
 * @param[in]  parent_a  Pointer to the first parent's permutation buffer.
 * @param[in]  parent_b  Pointer to the second parent's permutation buffer.
 * @param[out] child_a   Pointer to the first offspring's destination buffer.
 * @param[out] child_b   Pointer to the second offspring's destination buffer.
 * @param[in]  ch_config Pointer to chromosome configuration metadata
 *                       (`length` must be `>= 2`).
 * @param[in]  user_data Pointer to a ::ga_crossover_ctx_t (may be `NULL`).
 *
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if any buffer or config pointer is `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if `ch_config->length < 2`.
 * @retval ::GA_ERR_ALLOCATION_FAILED if the internal "seen" arrays cannot be
 *         allocated.
 *
 * @warning The gene values in each parent **must form a valid permutation**
 *          of `[0, length)`; otherwise the "seen" bookkeeping produces
 *          undefined behaviour (out-of-bounds indexing on the `seen` arrays).
 *
 * @see order_crossover_ox1 (internal helper)
 */
ga_status_t ga_crossover_permutation(gene_t* parent_a, gene_t* parent_b,
                                     gene_t* child_a, gene_t* child_b,
                                     ch_config_t* ch_config, void* user_data);

/** @} */  // end of ga_crossover group

#endif  // GA_CROSSOVER_H