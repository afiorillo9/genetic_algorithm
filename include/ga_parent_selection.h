/**
 * @file ga_parent_selection.h
 * @brief Public interface for parent selection strategies in the GA engine.
 * @details Declares specialized tournament selection functions (k=2, 3, 4)
 *          operating without replacement via Fisher-Yates shuffling for optimal
 *          performance and genetic diversity.
 *
 * @defgroup ga_parent_selection Parent Selection Operators
 * @brief Tournament-based parent selection strategies without replacement.
 * @{
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.1.0
 * @date 2026-11-08
 * @last_modified 2026-11-09
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Exhaustive k-tournament selection API without replacement.
 * - Specialized wrappers for k=2, 3, and 4 to maximize loop unrolling and
 * execution speed.
 * - Encapsulated PRNG context binding via user_data.
 *
 * @note All functions comply with the standard ga_parent_selection_f function
 * signature.
 */

#ifndef GA_PARENT_SELECTION__
#define GA_PARENT_SELECTION__

#include "chromosome.h"
#include "ga_error.h"
#include "gene.h"
#include "prng.h"

/**
 * @struct ga_parent_selection_ctx_t
 * @brief Execution context passed to parent selection callbacks.
 */
typedef struct ga_parent_selection_ctx_t {
  prng_range_u64_f prng; /**< Bounded unsigned PRNG function pointer. */
  size_t *seed;        /**< Pointer to the parent selection PRNG seed state. */
  void *user_data;     /**< Optional caller-supplied context pointer. */
} ga_parent_selection_ctx_t;


/**
 * @brief Performs 2-tournament selection without replacement.
 *
 * @param[in]     fitness_scores Array of fitness values for the current population.
 * @param[in]     size           Total population size.
 * @param[out]    index_list     Output array where selected parent indices are stored.
 * @param[in,out] count          Pointer to the number of parents to select (must be `> 0`).
 * @param[in]     user_data      Optional pointer to a ::ga_parent_selection_ctx_t
 *                               (falls back to ::prng_range_u64 and ::prng_random_seed() if `NULL`).
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if `fitness_scores`, `index_list`, or `count` is `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if `*count == 0` or `size < 2`.
 */
ga_status_t ga_parent_selection_tournament_2(double *fitness_scores,
                                             size_t size, size_t *index_list,
                                             size_t *count, void *user_data);

/**
 * @brief Performs 3-tournament selection without replacement.
 *
 * @param[in]     fitness_scores Array of fitness values for the current population.
 * @param[in]     size           Total population size.
 * @param[out]    index_list     Output array where selected parent indices are stored.
 * @param[in,out] count          Pointer to the number of parents to select (must be `> 0`).
 * @param[in]     user_data      Optional pointer to a ::ga_parent_selection_ctx_t
 *                               (falls back to ::prng_range_u64 and ::prng_random_seed() if `NULL`).
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if `fitness_scores`, `index_list`, or `count` is `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if `*count == 0` or `size < 3`.
 */
ga_status_t ga_parent_selection_tournament_3(double *fitness_scores,
                                             size_t size, size_t *index_list,
                                             size_t *count, void *user_data);

/**
 * @brief Performs 4-tournament selection without replacement.
 *
 * @param[in]     fitness_scores Array of fitness values for the current population.
 * @param[in]     size           Total population size.
 * @param[out]    index_list     Output array where selected parent indices are stored.
 * @param[in,out] count          Pointer to the number of parents to select (must be `> 0`).
 * @param[in]     user_data      Optional pointer to a ::ga_parent_selection_ctx_t
 *                               (falls back to ::prng_range_u64 and ::prng_random_seed() if `NULL`).
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if `fitness_scores`, `index_list`, or `count` is `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if `*count == 0` or `size < 4`.
 */
ga_status_t ga_parent_selection_tournament_4(double *fitness_scores,
                                             size_t size, size_t *index_list,
                                             size_t *count, void *user_data);

/** @} */

#endif  // GA_PARENT_SELECTION__