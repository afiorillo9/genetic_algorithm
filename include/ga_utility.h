/**
 * @file ga_utility.h
 * @brief Injectable allocator interface and shared GA utility helpers.
 * @details Provides thread-local wrappers for `malloc`, `calloc`, `realloc`,
 *          and `free` that can be overridden at runtime for fault-injection
 *          testing, along with Fisher-Yates index shuffling, tournament winner
 *          lookup, chromosome copying, and diagnostic printing.
 *
 * @defgroup ga_utility Utilities & Allocator
 * @brief Thread-local injectable allocator and shared helper routines.
 * @{
 */

#ifndef GA_UTILITY_H
#define GA_UTILITY_H

#include <stdio.h>

#include "ga_error.h"
#include "gene.h"
#include "prng.h"

/** @brief Function pointer type matching standard `malloc`. */
typedef void* (*ga_malloc_f)(size_t size);
/** @brief Function pointer type matching standard `calloc`. */
typedef void* (*ga_calloc_f)(size_t nmemb, size_t size);
/** @brief Function pointer type matching standard `realloc`. */
typedef void* (*ga_realloc_f)(void* ptr, size_t size);
/** @brief Function pointer type matching standard `free`. */
typedef void (*ga_free_f)(void* ptr);

/**
 * @struct ga_allocator_t
 * @brief Table of heap allocation hooks used throughout the GA engine.
 */
typedef struct ga_allocator_t {
    ga_malloc_f malloc; /**< Allocation hook (defaults to `malloc`). */
    ga_calloc_f
        calloc; /**< Zero-initialized allocation hook (defaults to `calloc`). */
    ga_realloc_f realloc; /**< Reallocation hook (defaults to `realloc`). */
    ga_free_f free;       /**< Deallocation hook (defaults to `free`). */
} ga_allocator_t;

/** @brief Thread-local active allocator hook table. */
extern _Thread_local ga_allocator_t ga_allocator;

/** @brief Resets all `ga_allocator` hooks to the standard library functions. */
void ga_allocator_reset(void);

/**
 * @brief Allocates `size` bytes via `ga_allocator.malloc`.
 * @param[in] size Number of bytes to allocate.
 * @return Pointer to allocated memory, or `NULL` on failure.
 */
void* ga_malloc(size_t size);

/**
 * @brief Allocates zero-initialized memory via `ga_allocator.calloc`.
 * @param[in] nmemb Number of elements.
 * @param[in] size  Size of each element in bytes.
 * @return Pointer to allocated memory, or `NULL` on failure.
 */
void* ga_calloc(size_t nmemb, size_t size);

/**
 * @brief Resizes an allocation via `ga_allocator.realloc`.
 * @param[in] ptr  Previously allocated pointer (or `NULL`).
 * @param[in] size New size in bytes.
 * @return Pointer to reallocated memory, or `NULL` on failure.
 */
void* ga_realloc(void* ptr, size_t size);

/**
 * @brief Frees an allocation via `ga_allocator.free`.
 * @param[in] ptr Pointer to free (safe if `NULL`).
 */
void ga_free(void* ptr);

/**
 * @brief Overrides the `malloc` hook (falls back to `malloc` if `NULL`).
 * @param[in] new_malloc Replacement function pointer, or `NULL` for default.
 */
void ga_allocator_set_malloc(ga_malloc_f new_malloc);

/**
 * @brief Overrides the `calloc` hook (falls back to `calloc` if `NULL`).
 * @param[in] new_calloc Replacement function pointer, or `NULL` for default.
 */
void ga_allocator_set_calloc(ga_calloc_f new_calloc);

/**
 * @brief Overrides the `realloc` hook (falls back to `realloc` if `NULL`).
 * @param[in] new_realloc Replacement function pointer, or `NULL` for default.
 */
void ga_allocator_set_realloc(ga_realloc_f new_realloc);

/**
 * @brief Overrides the `free` hook (falls back to `free` if `NULL`).
 * @param[in] new_free Replacement function pointer, or `NULL` for default.
 */
void ga_allocator_set_free(ga_free_f new_free);

/**
 * @brief Shuffles an array of indices in place using Fisher-Yates.
 * @details No-op if `indices`, `prng`, or `seed` is `NULL`, or if `size < 1`.
 * @param[in,out] indices Array of `size` indices to shuffle.
 * @param[in]     size    Number of elements in `indices`.
 * @param[in]     prng    Bounded unsigned PRNG function.
 * @param[in,out] seed    Mutable PRNG seed state.
 */
void ga_shuffle_indices(size_t* indices, size_t size, prng_range_u64_f prng,
                        size_t* seed);

/**
 * @brief Finds the index of the individual with the highest fitness in a
 * tournament slice of `pool`.
 * @details Ties preserve the earliest candidate encountered in
 * `pool[start_idx .. start_idx + k - 1]`.
 * @param[in] fitness   Array of population fitness scores.
 * @param[in] pool      Array of candidate population indices.
 * @param[in] start_idx Starting offset in `pool` for this tournament.
 * @param[in] k         Number of candidates in the tournament (must be `>= 1`).
 * @return Population index of the winning candidate.
 */
size_t ga_find_tournament_winner_k(const double* fitness, const size_t* pool,
                                   size_t start_idx, size_t k);

/**
 * @brief Copies `ch_length` genes from `src` to `dst`.
 * @param[out] dst       Destination chromosome buffer.
 * @param[in]  src       Source chromosome buffer.
 * @param[in]  ch_length Number of genes to copy (must be `> 0`).
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if `dst` or `src` is `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if `ch_length == 0`.
 */
ga_status_t ga_copy_chromosome(gene_t* dst, const gene_t* src,
                               size_t ch_length);

/**
 * @def ga_print(stream, fmt, ...)
 * @brief Formatted diagnostic print macro targeting `stream` (no-op when
 * `DEBUG` is defined).
 */
#ifndef DEBUG
#define ga_print(stream, fmt, ...) fprintf(stream, fmt, ##__VA_ARGS__)
#else
#define ga_print(stream, fmt, ...) (void)(0)
#endif  // DEBUG

/** @} */

#endif  // GA_UTILITY_H