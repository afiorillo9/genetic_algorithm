/**
 * @file ga_utility.h
 * @brief Injectable allocator interface.
 * @details Provides wrappers for malloc/calloc/realloc/free that can be
 *          replaced at runtime for testing allocation failures.
 * ...
 */

#ifndef GA_UTILITY_H
#define GA_UTILITY_H

#include"prng.h"
#include"gene.h"
#include"ga_error.h"
#include <stdio.h>

typedef void *(*ga_malloc_f)(size_t size);
typedef void *(*ga_calloc_f)(size_t nmemb, size_t size);
typedef void *(*ga_realloc_f)(void *ptr, size_t size);
typedef void (*ga_free_f)(void* ptr);

typedef struct ga_allocator_t{
    ga_malloc_f malloc;
    ga_calloc_f calloc;
    ga_realloc_f realloc;
    ga_free_f free;
}ga_allocator_t;

extern _Thread_local ga_allocator_t ga_allocator;

void ga_allocator_reset(void);
void *ga_malloc(size_t size);
void *ga_calloc(size_t nmemb, size_t size);
void *ga_realloc(void *ptr, size_t size);
void ga_free(void *ptr);

void ga_allocator_set_malloc(ga_malloc_f new_malloc);
void ga_allocator_set_calloc(ga_calloc_f new_calloc);
void ga_allocator_set_realloc(ga_realloc_f new_realloc);
void ga_allocator_set_free(ga_free_f new_free);

void ga_shuffle_indices(size_t *indices, size_t size, prng_range_u64_f prng, size_t *seed);
size_t ga_find_tournament_winner_k(const double *fitness, const size_t *pool, size_t start_idx, size_t k);

ga_status_t ga_copy_chromosome(gene_t *dst, const gene_t *src, size_t ch_length);


#ifndef DEBUG
    #define ga_print(stream,fmt, ...) fprintf(stream, fmt, ##__VA_ARGS__)
#else
    #define ga_print(stream,fmt, ...) (void)(0)
#endif //DEBUG

#endif //GA_UNITY_H