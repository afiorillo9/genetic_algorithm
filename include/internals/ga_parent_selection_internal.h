#ifndef GA_PARENT_SELECTION_INTERNAL_H
#define GA_PARENT_SELECTION_INTERNAL_H

#include "ga_error.h"
#include <stdlib.h>

inline ga_status_t parent_selection_tournament_k(double *fitness_scores,
                                              size_t pop_size,
                                              size_t *index_list,
                                              size_t *count_ret, size_t k,
                                              void *user_data);

#endif //GA_PARENT_SELECTION_INTERNAL_H