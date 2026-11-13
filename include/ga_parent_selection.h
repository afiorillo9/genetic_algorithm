/**
 * @file ga_parent_selection.h
 * @brief Public interface for parent selection strategies in the GA engine.
 * @details Declares specialized tournament selection functions (k=2, 3, 4) 
 *          operating without replacement via Fisher-Yates shuffling for optimal 
 *          performance and genetic diversity.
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
 * - Specialized wrappers for k=2, 3, and 4 to maximize loop unrolling and execution speed.
 * - Encapsulated PRNG context binding via user_data.
 * 
 * @note All functions comply with the standard ga_parent_selection_f function signature.
 */

#ifndef __GA_PARENT_SELECTION__
#define __GA_PARENT_SELECTION__

#include "ga_engine.h"

/**
 * @brief Context structure required for parent selection strategies utilizing a PRNG.
 */
typedef struct {
    prng_range_u_f prng; /**< Pointer to the range-bounded PRNG function */
    size_t *seed;        /**< Pointer to the PRNG seed state */
} ga_parent_selection_ctx_t;

/**
 * @brief Performs 2-tournament selection without replacement.
 * 
 * @param fitness_scores Array of fitness values for the current population.
 * @param size Total population size.
 * @param index_list Output array where selected parent indices will be stored.
 * @param count Number of parents to select.
 * @param user_data Pointer to a `ga_parent_selection_ctx_t` containing the PRNG configuration.
 * @return ga_status_t GA_OK on success, or an appropriate error code on failure.
 */
ga_status_t ga_parent_selection_tournament_2(double *fitness_scores, size_t size, size_t *index_list, size_t *count, void *user_data);

/**
 * @brief Performs 3-tournament selection without replacement.
 * 
 * @param fitness_scores Array of fitness values for the current population.
 * @param size Total population size.
 * @param index_list Output array where selected parent indices will be stored.
 * @param count Number of parents to select.
 * @param user_data Pointer to a `ga_parent_selection_ctx_t` containing the PRNG configuration.
 * @return ga_status_t GA_OK on success, or an appropriate error code on failure.
 */
ga_status_t ga_parent_selection_tournament_3(double *fitness_scores, size_t size, size_t *index_list, size_t *count, void *user_data);

/**
 * @brief Performs 4-tournament selection without replacement.
 * 
 * @param fitness_scores Array of fitness values for the current population.
 * @param size Total population size.
 * @param index_list Output array where selected parent indices will be stored.
 * @param count Number of parents to select.
 * @param user_data Pointer to a `ga_parent_selection_ctx_t` containing the PRNG configuration.
 * @return ga_status_t GA_OK on success, or an appropriate error code on failure.
 */
ga_status_t ga_parent_selection_tournament_4(double *fitness_scores, size_t size, size_t *index_list, size_t *count, void *user_data);

#endif // __GA_PARENT_SELECTION__