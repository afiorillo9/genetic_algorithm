/**
 * @file ga_engine_internal.h
 * @brief Internal lifecycle, memory arena, and history helpers for `ga_engine`.
 * @ingroup ga_engine
 */

#ifndef GA_ENGINE_INTERNAL_H
#define GA_ENGINE_INTERNAL_H

#include"ga_engine.h"

/**
 * @brief Releases `ch_config->specs` and resets it to `NULL` (safe if `NULL`).
 * @param[in,out] ch_config Chromosome configuration to destroy.
 */
void ga_config_destroy(ch_config_t *ch_config);

/**
 * @brief Releases `pop->block` and resets all population view pointers to `NULL`.
 * @param[in,out] pop Population structure to destroy (safe if `NULL`).
 */
void ga_population_destroy(ga_population_t *pop);

/**
 * @brief Releases `history->block` and resets it to `NULL` (safe if `NULL`).
 * @param[in,out] history History structure to destroy.
 */
void ga_history_destroy(ga_history_t *history);

/**
 * @brief Releases `parent_selection_indices` and resets rate/count fields to zero.
 * @param[in,out] params GA parameters structure to destroy (safe if `NULL`).
 */
void ga_params_destroy(ga_params_t *params);

/**
 * @brief Releases `seed_pool->seeds` and resets `capacity` to `0`.
 * @param[in,out] seed_pool Seed pool structure to destroy (safe if `NULL`).
 */
void ga_seed_pool_destroy(ga_seed_pool_t *seed_pool);

/**
 * @brief Validates arguments passed to ::ga_create.
 * @param[in]  population_size Number of individuals (`> 0`).
 * @param[in]  methods         Operator callback table.
 * @param[in]  ch_config       Chromosome configuration (`length > 0`, `specs != NULL`).
 * @param[in]  params          Algorithm rates (each in `[0.0, 1.0]`).
 * @param[in]  seed_pool       PRNG seed pool (`capacity > 0`, `seeds != NULL`).
 * @param[out] ga_out          Output handle pointer.
 * @return ::GA_OK on success, ::GA_ERR_NULL_POINTER, or ::GA_ERR_INVALID_PARAM.
 */
ga_status_t ga_validate_create_args(size_t population_size,
                                         const ga_methods_t *methods,
                                         const ch_config_t *ch_config,
                                         const ga_params_t *params,
                                         const ga_seed_pool_t *seed_pool,
                                         ga_t **ga_out);

/**
 * @brief Copies the operator callback table into `ga->methods`.
 * @param[out] ga      Target GA engine instance.
 * @param[in]  methods Source callback table.
 * @return ::GA_OK.
 */
ga_status_t ga_methods_init(ga_t *ga, const ga_methods_t *methods);

/**
 * @brief Initializes `ga->params` and allocates `parent_selection_indices`.
 * @details Computes an even parent count `>= 2` from `population_size * parent_selection_rate`.
 * @param[out] ga              Target GA engine instance.
 * @param[in]  params          Source parameters.
 * @param[in]  population_size Population size.
 * @return ::GA_OK on success, or ::GA_ERR_ALLOCATION_FAILED.
 */
ga_status_t ga_params_init(ga_t *ga, const ga_params_t *params, size_t population_size);

/**
 * @brief Deep-copies `ch_config` and its `specs` array into `ga->ch_config`.
 * @param[out] ga        Target GA engine instance.
 * @param[in]  ch_config Source chromosome configuration.
 * @return ::GA_OK on success, or ::GA_ERR_ALLOCATION_FAILED.
 */
ga_status_t ga_config_init(ga_t *ga, const ch_config_t *ch_config);

/**
 * @brief Allocates the single contiguous double-buffered population arena `pop.block`.
 * @param[out] ga              Target GA engine instance.
 * @param[in]  ch_length       Number of genes per chromosome.
 * @param[in]  population_size Number of individuals.
 * @return ::GA_OK on success, ::GA_ERR_OVERFLOW, or ::GA_ERR_ALLOCATION_FAILED.
 */
ga_status_t ga_population_init(ga_t *ga, size_t ch_length, size_t population_size);

/**
 * @brief Zero-initializes `ga->history` with `best_fitness_index = GA_INDEX_NOT_VALID`.
 * @param[out] ga Target GA engine instance.
 * @return ::GA_OK.
 */
ga_status_t ga_history_init(ga_t *ga);

/**
 * @brief Deep-copies `seed_pool` into `ga->seed_pool`.
 * @param[out] ga        Target GA engine instance.
 * @param[in]  seed_pool Source seed pool.
 * @return ::GA_OK on success, or ::GA_ERR_ALLOCATION_FAILED.
 */
ga_status_t ga_seed_pool_init(ga_t *ga, const ga_seed_pool_t *seed_pool);

/**
 * @brief Binds `max`, `min`, `mean`, and `std_dev` view pointers into `history->block`.
 * @param[in,out] history  History structure whose `block` is already allocated.
 * @param[in]     capacity Allocated capacity per metric series.
 */
void ga_history_bind_views(ga_history_t *history, size_t capacity);

/**
 * @brief Grows the contiguous history arena by `additional_generations` slots.
 * @details Reallocates `history.block` and shifts existing metric slices in reverse
 * order via `memmove` before rebinding view pointers.
 * @param[in,out] ga                     GA engine instance.
 * @param[in]     additional_generations Number of generation slots to add (`> 0`).
 * @return ::GA_OK on success, ::GA_ERR_NULL_POINTER, ::GA_ERR_INVALID_PARAM,
 *         ::GA_ERR_OVERFLOW, or ::GA_ERR_ALLOCATION_FAILED.
 */
ga_status_t ga_history_grow(ga_t *ga, size_t additional_generations);


#endif //GA_ENGINE_INTERNAL_H