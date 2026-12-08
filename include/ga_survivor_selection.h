
/**
 * @file ga_survivor_selection.h
 * @brief Public interface declarations for Genetic Algorithm (GA) survivor
 * selection operators.
 * @details Declares random and tournament-based survivor selection callbacks
 *          with guaranteed elitism, preserving caller-generated offspring in
 *          `[0, new_gen_count)` while filling the remaining slots of
 *          `new_gen` from the previous generation.
 *
 * @defgroup ga_survivor_selection Survivor Selection Operators
 * @brief Generational replacement strategies with elitism.
 * @{
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.2.0
 * @date 2026-11-18
 * @last_modified 2026-12-01
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Uniform random survivor selection with elitism
 * (`ga_survivor_selection_random`).
 * - k-way tournament survivor selection with elitism
 * (`ga_survivor_selection_tournament`).
 * - Optional PRNG context injection via ::ga_survivor_selection_ctx_t.
 *
 * @note Both operators preserve slots `[0, new_gen_count)` untouched and copy
 *       the highest-fitness individual from `pop` into `new_gen[pop_size - 1]`.
 */

#ifndef GA_SURVIVOR_SELECTION_H
#define GA_SURVIVOR_SELECTION_H

#include "chromosome.h"
#include "ga_error.h"
#include "gene.h"
#include "prng.h"

/**
 * @struct ga_survivor_selection_ctx_t
 * @brief Execution context passed to survivor selection callbacks.
 */
typedef struct ga_survivor_selection_ctx_t {
    prng_range_u64_f prng; /**< Bounded unsigned PRNG function pointer (defaults
                              to ::prng_range_u64). */
    size_t* seed;    /**< Pointer to the survivor selection PRNG seed state. */
    void* user_data; /**< Optional caller-supplied context pointer. */
} ga_survivor_selection_ctx_t;

/**
 * @brief Populates remaining survivor slots uniformly at random with elitism.
 * @details Leaves offspring in `new_gen[0 .. new_gen_count - 1]` untouched,
 * fills `new_gen[new_gen_count .. pop_size - 1]` with uniformly sampled
 * individuals from `pop`, and overwrites `new_gen[pop_size - 1]` with the
 * highest-fitness individual from `pop`.
 *
 * @param[in]  pop            Flat buffer of current generation chromosomes.
 * @param[in]  fitness_scores Fitness array aligned with `pop` (`pop_size`
 * elements).
 * @param[in]  pop_size       Total population size (`> new_gen_count`).
 * @param[out] new_gen        Offspring/next-generation buffer (`pop_size`
 * slots).
 * @param[in]  new_gen_count  Number of caller-populated offspring slots (`>
 * 0`).
 * @param[in]  ch_length      Number of genes per chromosome (`> 0`).
 * @param[in]  user_data      Optional pointer to ::ga_survivor_selection_ctx_t.
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if `pop`, `new_gen`, or `fitness_scores` is
 *         `NULL`, or `ch_length == 0`.
 * @retval ::GA_ERR_INVALID_PARAM if `pop_size == 0`, `new_gen_count == 0`, or
 *         `new_gen_count >= pop_size`.
 */
ga_status_t ga_survivor_selection_random(gene_t* pop, double* fitness_scores,
                                         size_t pop_size, gene_t* new_gen,
                                         size_t new_gen_count, size_t ch_length,
                                         void* user_data);

/**
 * @brief Populates remaining survivor slots via k-tournament selection with
 * elitism.
 * @details Leaves offspring in `new_gen[0 .. new_gen_count - 1]` untouched,
 * fills `new_gen[new_gen_count .. pop_size - 2]` via 3-way tournaments (clamped
 * to `pop_size`) without replacement per shuffled pass, and copies the best
 * individual from `pop` into `new_gen[pop_size - 1]`. When `pop_size == 1`,
 * copies the single individual directly into `new_gen[0]`.
 *
 * @param[in]  pop            Flat buffer of current generation chromosomes.
 * @param[in]  fitness_scores Fitness array aligned with `pop` (`pop_size`
 * elements).
 * @param[in]  pop_size       Total population size (`> 0`).
 * @param[out] new_gen        Offspring/next-generation buffer (`pop_size`
 * slots).
 * @param[in]  new_gen_count  Number of caller-populated offspring slots (`<=
 * pop_size`).
 * @param[in]  ch_length      Number of genes per chromosome (`> 0`).
 * @param[in]  user_data      Optional pointer to ::ga_survivor_selection_ctx_t.
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if `pop`, `new_gen`, or `fitness_scores` is
 *         `NULL`, or `ch_length == 0`.
 * @retval ::GA_ERR_INVALID_PARAM if `pop_size == 0` or `new_gen_count >
 * pop_size`.
 * @retval ::GA_ERR_ALLOCATION_FAILED if temporary index buffers cannot be
 * allocated.
 */
ga_status_t ga_survivor_selection_tournament(gene_t* pop,
                                             double* fitness_scores,
                                             size_t pop_size, gene_t* new_gen,
                                             size_t new_gen_count,
                                             size_t ch_length, void* user_data);

/** @} */

#endif  // GA_SURVIVOR_SELECTION_H