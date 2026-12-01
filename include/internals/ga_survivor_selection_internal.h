#ifndef GA_SURVIVOR_SELECTION_INTERNAL_H
#define GA_SURVIVOR_SELECTION_INTERNAL_H

#include"ga_error.h"
#include"prng.h"

ga_status_t ga_fill_tournament_survivor_indices(
    const double *fitness_scores, size_t pop_size, size_t *out_indices,
    size_t needed, size_t k, prng_range_u64_f prng, size_t *seed);


#endif // GA_SURVIVOR_SELECTION_INTERNAL_H