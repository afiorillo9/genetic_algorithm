/**
 * @file ga_parent_selection.c
 * @brief Implementation of robust tournament selection without replacement for
 * the GA engine.
 * @details Implements k-tournament parent selection using a Fisher-Yates
 * shuffle to ensure fair, exhaustive traversal of the population without
 * replacement.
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
 * - Exhaustive k-tournament selection without replacement using Fisher-Yates
 * shuffle.
 * - Defensive boundary checks for population size and tournament size k.
 */

#include "ga_parent_selection.h"

#include <stdio.h>
#include <stdlib.h>

#include "ga_error.h"

// --- helper functions ---

/**
 * @brief Fisher-Yates shuffle algorithm for population indices.
 */
void ga_shuffle_indices(size_t *indices, size_t size, prng_range_u64_f prng,
                        size_t *seed) {
  if(indices == NULL || size < 1 || prng == NULL || seed == NULL) return;
  for (size_t i = size - 1; i > 0; i--) {
    size_t j = prng(seed, 0, i);
    size_t temp = indices[i];
    indices[i] = indices[j];
    indices[j] = temp;
  }
}

/**
 * @brief Finds the index of the individual with the highest fitness in a
 * tournament group.
 */
size_t ga_find_tournament_winner_k(const double *fitness, const size_t *pool,
                                   size_t start_idx, size_t k) {
  size_t best_idx = pool[start_idx];
  double best_fitness = fitness[best_idx];

  for (size_t j = 1; j < k; j++) {
    size_t candidate_idx = pool[start_idx + j];
    if (fitness[candidate_idx] > best_fitness) {
      best_fitness = fitness[candidate_idx];
      best_idx = candidate_idx;
    }
  }
  return best_idx;
}

/**
 * @brief Core parameterized implementation of k-tournament selection without
 * replacement.
 */
static inline ga_status_t parent_selection_tournament_k(double *fitness_scores,
                                              size_t pop_size,
                                              size_t *index_list,
                                              size_t *count_ret, size_t k,
                                              void *user_data) {
  if (fitness_scores == NULL || index_list == NULL || count_ret == NULL) {
    return GA_ERR_NULL_POINTER;
  }
  if (k == 0 || *count_ret == 0 || k > pop_size) {
    return GA_ERR_INVALID_PARAM;
  }

  prng_range_u64_f prng = prng_range_u64;
  size_t seed = (size_t)prng_random_seed();
  size_t *seed_ptr = &seed;

  ga_parent_selection_ctx_t *ctx = (ga_parent_selection_ctx_t *)user_data;
  if (ctx != NULL) {
    if (ctx->prng != NULL) prng = ctx->prng;
    if (ctx->seed != NULL) seed_ptr = ctx->seed;
  }

  size_t pool[pop_size];

  for (size_t i = 0; i < pop_size; i++) pool[i] = i;

  size_t selected = 0;
  size_t pool_idx = pop_size;

  while (selected < *count_ret) {
    if (pool_idx > pop_size - k) {
      ga_shuffle_indices(pool, pop_size, prng, seed_ptr);
      pool_idx = 0;
    }
    index_list[selected++] =
        ga_find_tournament_winner_k(fitness_scores, pool, pool_idx, k);
    pool_idx += k;
  }

  return GA_OK;
}

ga_status_t ga_parent_selection_tournament_2(double *fitness, size_t size,
                                             size_t *indices, size_t *count,
                                             void *user_data) {
  return parent_selection_tournament_k(fitness, size, indices, count, 2,
                                           user_data);
}

ga_status_t ga_parent_selection_tournament_3(double *fitness, size_t size,
                                             size_t *indices, size_t *count,
                                             void *user_data) {
  return parent_selection_tournament_k(fitness, size, indices, count, 3,
                                           user_data);
}

ga_status_t ga_parent_selection_tournament_4(double *fitness, size_t size,
                                             size_t *indices, size_t *count,
                                             void *user_data) {
  return parent_selection_tournament_k(fitness, size, indices, count, 4,
                                           user_data);
}