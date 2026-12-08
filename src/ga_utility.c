/**
 * @file ga_utility.c
 * @brief Implementation of the injectable allocator and shared GA utilities.
 * @ingroup ga_utility
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 */

#include "ga_utility.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

_Thread_local ga_allocator_t ga_allocator = {
    .malloc = malloc, .calloc = calloc, .realloc = realloc, .free = free};

void ga_allocator_reset(void) {
    ga_allocator.malloc = malloc;
    ga_allocator.calloc = calloc;
    ga_allocator.realloc = realloc;
    ga_allocator.free = free;
};

void ga_allocator_set_malloc(ga_malloc_f new_malloc) {
    ga_allocator.malloc = (new_malloc ? new_malloc : malloc);
}
void ga_allocator_set_calloc(ga_calloc_f new_calloc) {
    ga_allocator.calloc = (new_calloc ? new_calloc : calloc);
}
void ga_allocator_set_realloc(ga_realloc_f new_realloc) {
    ga_allocator.realloc = (new_realloc ? new_realloc : realloc);
}
void ga_allocator_set_free(ga_free_f new_free) {
    ga_allocator.free = (new_free ? new_free : free);
}

void* ga_malloc(size_t size) { return ga_allocator.malloc(size); }

void* ga_calloc(size_t nmemb, size_t size) {
    return ga_allocator.calloc(nmemb, size);
}

void* ga_realloc(void* ptr, size_t size) {
    return ga_allocator.realloc(ptr, size);
}

void ga_free(void* ptr) { ga_allocator.free(ptr); }

/* Fisher-Yates shuffle algorithm for population indices. */
void ga_shuffle_indices(size_t* indices, size_t size, prng_range_u64_f prng,
                        size_t* seed) {
    if (indices == NULL || size < 1 || prng == NULL || seed == NULL) return;
    for (size_t i = size - 1; i > 0; i--) {
        size_t j = prng(seed, 0, i);
        size_t temp = indices[i];
        indices[i] = indices[j];
        indices[j] = temp;
    }
}

/* Finds the index of the individual with the highest fitness in a tournament
 * group. */
size_t ga_find_tournament_winner_k(const double* fitness, const size_t* pool,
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

ga_status_t ga_copy_chromosome(gene_t* dst, const gene_t* src,
                               size_t ch_length) {
    if (dst == NULL || src == NULL) {
        return GA_ERR_NULL_POINTER;
    }
    if (ch_length == 0) {
        return GA_ERR_INVALID_PARAM;
    }

    memcpy(dst, src, sizeof(gene_t) * ch_length);
    return GA_OK;
}