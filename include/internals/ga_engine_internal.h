#ifndef GA_ENGINE_INTERNAL_H
#define GA_ENGINE_INTERNAL_H

#include"ga_engine.h"

inline void ga_config_destroy(ch_config_t *ch_config);
inline void ga_population_destroy(ga_population_t *pop);
inline void ga_history_destroy(ga_history_t *history);
inline void ga_params_destroy(ga_params_t *params);
inline void ga_seed_pool_destroy(ga_seed_pool_t *seed_pool);
inline ga_status_t ga_validate_create_args(size_t population_size,
                                           const ga_methods_t *methods,
                                           const ch_config_t *ch_config,
                                           const ga_params_t *params,
                                           const ga_seed_pool_t *seed_pool,
                                           ga_t **ga_out);
inline ga_status_t ga_methods_init(ga_t *ga, const ga_methods_t *methods);
inline ga_status_t ga_params_init(ga_t *ga, const ga_params_t *params, size_t population_size);
inline ga_status_t ga_config_init(ga_t *ga, const ch_config_t *ch_config);
inline ga_status_t ga_population_init(ga_t *ga, size_t ch_length, size_t population_size);
inline ga_status_t ga_history_init(ga_t *ga) {
  ga->history.capacity = 0;
  ga->history.count = 0;
  ga->history.mutation_count = 0;
  ga->history.best_fitness_index = GA_INDEX_NOT_VALID;
  ga->history.block = NULL;
  ga->history.max = NULL;
  ga->history.min = NULL;
  ga->history.mean = NULL;
  ga->history.std_dev = NULL;
  return GA_OK;
}
inline ga_status_t ga_seed_pool_init(ga_t *ga, const ga_seed_pool_t *seed_pool);
inline void ga_history_bind_views(ga_history_t *history, size_t capacity);
inline ga_status_t ga_history_grow(ga_t *ga, size_t additional_generations);


#endif //GA_ENGINE_INTERNAL_H