
/**
 * @file ga_survivor_selection.c
 * @brief Implementation of survivor selection operators for the GA engine.
 * @details Implements uniform random and k-way tournament survivor selection
 *          with guaranteed elitism, preserving caller-owned offspring slots.
 *
 * @ingroup ga_survivor_selection
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.2.0
 * @date 2026-11-18
 * @last_modified 2026-12-01
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Random survivor selection with elitism (`ga_survivor_selection_random`).
 * - Tournament survivor selection with elitism
 * (`ga_survivor_selection_tournament`).
 * - Heap-backed tournament index pool helper
 * (`ga_fill_tournament_survivor_indices`).
 */

#include "ga_survivor_selection.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ga_engine.h"
#include "ga_utility.h"

ga_status_t ga_survivor_selection_random(gene_t* pop, double* fitness_scores,
                                         size_t pop_size, gene_t* new_gen,
                                         size_t new_gen_count, size_t ch_length,
                                         void* user_data) {
    (void)user_data;

    if (pop == NULL || new_gen == NULL || fitness_scores == NULL ||
        ch_length == 0) {
        return GA_ERR_NULL_POINTER;
    }
    if (pop_size == 0 || new_gen_count == 0 || new_gen_count >= pop_size) {
        return GA_ERR_INVALID_PARAM;
    }

    ga_seed_t seed = prng_random_seed();
    ga_seed_t* seed_ptr = &seed;
    prng_range_u64_f prng = prng_range_u64;

    ga_survivor_selection_ctx_t* ctx = (ga_survivor_selection_ctx_t*)user_data;
    if (ctx != NULL) {
        if (ctx->prng != NULL) prng = ctx->prng;
        if (ctx->seed != NULL) seed_ptr = ctx->seed;
    }

    ga_status_t status = GA_OK;

    for (size_t i = new_gen_count; i < pop_size; i++) {
        size_t random_index = prng(seed_ptr, 0, pop_size - 1);
        const gene_t* old_ch =
            ga_get_chromosome(pop, pop_size, ch_length, random_index);
        gene_t* new_ch = ga_get_chromosome(new_gen, pop_size, ch_length, i);
        if (old_ch == NULL || new_ch == NULL) {
            return GA_ERR_NULL_POINTER;
        }

        status = ga_copy_chromosome(new_ch, old_ch, ch_length);
        if (status != GA_OK) {
            ga_print(stderr, "\n%s", ga_strerror(status));
            return status;
        }
    }

    size_t index_max = 0;
    double max_fitness = fitness_scores[0];
    for (size_t i = 1; i < pop_size; i++) {
        if (fitness_scores[i] > max_fitness) {
            max_fitness = fitness_scores[i];
            index_max = i;
        }
    }

    const gene_t* best_ch =
        ga_get_chromosome(pop, pop_size, ch_length, index_max);
    gene_t* dest =
        ga_get_chromosome(new_gen, pop_size, ch_length, pop_size - 1);
    if (best_ch == NULL || dest == NULL) {
        return GA_ERR_NULL_POINTER;
    }

    status = ga_copy_chromosome(dest, best_ch, ch_length);
    if (status != GA_OK) {
        ga_print(stderr, "\n%s", ga_strerror(status));
        return status;
    }

    return GA_OK;
}

/** @brief Default tournament arity used by ::ga_survivor_selection_tournament.
 */
#define GA_SURVIVOR_TOURNAMENT_K 3

ga_status_t ga_fill_tournament_survivor_indices(
    const double* fitness_scores, size_t pop_size, size_t* out_indices,
    size_t needed, size_t k, prng_range_u64_f prng, size_t* seed) {
    if (needed == 0) {
        return GA_OK;
    }
    if (fitness_scores == NULL || out_indices == NULL || prng == NULL ||
        seed == NULL) {
        return GA_ERR_NULL_POINTER;
    }
    if (pop_size == 0 || k == 0 || k > pop_size) {
        return GA_ERR_INVALID_PARAM;
    }

    size_t* pool = ga_malloc(pop_size * sizeof(size_t));
    if (pool == NULL) {
        return GA_ERR_ALLOCATION_FAILED;
    }

    for (size_t i = 0; i < pop_size; i++) {
        pool[i] = i;
    }

    size_t selected = 0;
    size_t pool_idx = pop_size;

    while (selected < needed) {
        if (pool_idx + k > pop_size) {
            ga_shuffle_indices(pool, pop_size, prng, seed);
            pool_idx = 0;
        }
        out_indices[selected++] =
            ga_find_tournament_winner_k(fitness_scores, pool, pool_idx, k);
        pool_idx += k;
    }

    ga_free(pool);
    return GA_OK;
}

ga_status_t ga_survivor_selection_tournament(
    gene_t* pop, double* fitness_scores, size_t pop_size, gene_t* new_gen,
    size_t new_gen_count, size_t ch_length, void* user_data) {
    if (pop == NULL || new_gen == NULL || fitness_scores == NULL ||
        ch_length == 0) {
        return GA_ERR_NULL_POINTER;
    }
    if (pop_size == 0 || new_gen_count > pop_size) {
        return GA_ERR_INVALID_PARAM;
    }

    prng_range_u64_f prng = prng_range_u64;
    ga_seed_t seed = prng_random_seed();
    size_t* seed_ptr = &seed;

    ga_survivor_selection_ctx_t* ctx = (ga_survivor_selection_ctx_t*)user_data;
    if (ctx != NULL) {
        if (ctx->prng != NULL) prng = ctx->prng;
        if (ctx->seed != NULL) seed_ptr = ctx->seed;
    }

    ga_status_t status = GA_OK;

    if (pop_size == 1) {
        const gene_t* best_ch = ga_get_chromosome(pop, pop_size, ch_length, 0);
        gene_t* dest = ga_get_chromosome(new_gen, pop_size, ch_length, 0);
        if (best_ch == NULL || dest == NULL) {
            return GA_ERR_NULL_POINTER;
        }
        return ga_copy_chromosome(dest, best_ch, ch_length);
    }

    size_t tournament_slots =
        (new_gen_count < pop_size - 1) ? (pop_size - 1 - new_gen_count) : 0;

    if (tournament_slots > 0) {
        size_t* selected_indices = ga_malloc(tournament_slots * sizeof(size_t));
        if (selected_indices == NULL) {
            return GA_ERR_ALLOCATION_FAILED;
        }

        size_t k = (GA_SURVIVOR_TOURNAMENT_K <= pop_size)
                       ? GA_SURVIVOR_TOURNAMENT_K
                       : pop_size;

        status = ga_fill_tournament_survivor_indices(
            fitness_scores, pop_size, selected_indices, tournament_slots, k,
            prng, seed_ptr);
        if (status != GA_OK) {
            ga_free(selected_indices);
            return status;
        }

        for (size_t i = 0; i < tournament_slots; i++) {
            size_t dst_idx = new_gen_count + i;
            const gene_t* src = ga_get_chromosome(pop, pop_size, ch_length,
                                                  selected_indices[i]);
            gene_t* dst =
                ga_get_chromosome(new_gen, pop_size, ch_length, dst_idx);
            if (src == NULL || dst == NULL) {
                ga_free(selected_indices);
                return GA_ERR_NULL_POINTER;
            }

            status = ga_copy_chromosome(dst, src, ch_length);
            if (status != GA_OK) {
                ga_free(selected_indices);
                ga_print(stderr, "\nERROR: %s", ga_strerror(status));
                return status;
            }
        }

        ga_free(selected_indices);
    }

    // elitism
    size_t best_pop_idx = 0;
    double max_pop_fitness = fitness_scores[0];
    for (size_t i = 1; i < pop_size; i++) {
        if (fitness_scores[i] > max_pop_fitness) {
            max_pop_fitness = fitness_scores[i];
            best_pop_idx = i;
        }
    }

    const gene_t* elite_src =
        ga_get_chromosome(pop, pop_size, ch_length, best_pop_idx);
    gene_t* elite_dst =
        ga_get_chromosome(new_gen, pop_size, ch_length, pop_size - 1);
    if (elite_src == NULL || elite_dst == NULL) {
        return GA_ERR_NULL_POINTER;
    }

    status = ga_copy_chromosome(elite_dst, elite_src, ch_length);
    if (status != GA_OK) {
        ga_print(stderr, "\n%s", ga_strerror(status));
        return status;
    }

    return GA_OK;
}