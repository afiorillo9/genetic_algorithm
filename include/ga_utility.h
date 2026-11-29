/**
 * @file ga_utility.h
 * @brief Injectable allocator interface.
 * @details Provides wrappers for malloc/calloc/realloc/free that can be
 *          replaced at runtime for testing allocation failures.
 * ...
 */

#ifndef GA_UTILITY_H
#define GA_UTILITY_H

#include <stdlib.h>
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

#define ga_print(stream,fmt, ...) fprintf(stream, fmt, ##__VA_ARGS__)

#endif //GA_UNITY_H