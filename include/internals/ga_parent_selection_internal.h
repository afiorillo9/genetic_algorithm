/**
 * @file ga_parent_selection_internal.h
 * @brief Internal parameterized k-tournament parent selection declaration.
 * @ingroup ga_parent_selection
 */

#ifndef GA_PARENT_SELECTION_INTERNAL_H
#define GA_PARENT_SELECTION_INTERNAL_H

#include "ga_error.h"
#include <stdlib.h>

/**
 * @brief Core parameterized implementation of k-tournament selection without
 * replacement.
 *
 * @details Exhaustively traverses a Fisher-Yates shuffled pool of population
 * indices in disjoint slices of size `k`, reshuffling whenever fewer than `k`
 * candidates remain.
 *
 * @param[in]     fitness_scores Array of fitness values for the population.
 * @param[in]     pop_size       Total number of individuals in the population.
 * @param[out]    index_list     Output buffer receiving `*count_ret` selected indices.
 * @param[in,out] count_ret      Pointer to the number of parents to select (must be `> 0`).
 * @param[in]     k              Tournament arity (`1 <= k <= pop_size`).
 * @param[in]     user_data      Optional pointer to a ::ga_parent_selection_ctx_t.
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if `fitness_scores`, `index_list`, or `count_ret` is `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if `k == 0`, `*count_ret == 0`, or `k > pop_size`.
 */
ga_status_t parent_selection_tournament_k(double *fitness_scores,
                                              size_t pop_size,
                                              size_t *index_list,
                                              size_t *count_ret, size_t k,
                                              void *user_data);

#endif //GA_PARENT_SELECTION_INTERNAL_H