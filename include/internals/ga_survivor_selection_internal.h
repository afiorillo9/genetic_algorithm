/**
 * @file ga_survivor_selection_internal.h
 * @brief Internal tournament survivor selection helper declaration.
 * @ingroup ga_survivor_selection
 */

#ifndef GA_SURVIVOR_SELECTION_INTERNAL_H
#define GA_SURVIVOR_SELECTION_INTERNAL_H

#include"ga_error.h"
#include"prng.h"

/**
 * @brief Selects `needed` survivor indices from `pop_size` individuals using
 * k-way tournaments without replacement per shuffled pass.
 *
 * @param[in]     fitness_scores Array of population fitness scores (`pop_size` elements).
 * @param[in]     pop_size       Total population size (`>= k`).
 * @param[out]    out_indices    Output buffer receiving `needed` selected indices.
 * @param[in]     needed         Number of survivor indices to select (`0` is a no-op).
 * @param[in]     k              Tournament arity (`1 <= k <= pop_size`).
 * @param[in]     prng           Bounded unsigned PRNG function.
 * @param[in,out] seed           Mutable PRNG seed state.
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if `fitness_scores`, `out_indices`, `prng`, or
 *         `seed` is `NULL` (when `needed > 0`).
 * @retval ::GA_ERR_INVALID_PARAM if `pop_size == 0`, `k == 0`, or `k > pop_size`.
 * @retval ::GA_ERR_ALLOCATION_FAILED if the temporary index pool cannot be allocated.
 */
ga_status_t ga_fill_tournament_survivor_indices(
    const double *fitness_scores, size_t pop_size, size_t *out_indices,
    size_t needed, size_t k, prng_range_u64_f prng, size_t *seed);


#endif // GA_SURVIVOR_SELECTION_INTERNAL_H