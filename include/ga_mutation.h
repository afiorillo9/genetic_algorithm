/**
 * @file ga_mutation.h
 * @brief Public interface declarations for Genetic Algorithm (GA) mutation
 * operators.
 * @details Declares mutation operators such as Uniform Random Resetting (URR),
 *          which stochastically alters chromosome alleles within their defined
 *          boundary constraints based on a given mutation probability rate.
 *
 * @defgroup ga_mutation Mutation Operators
 * @brief Stochastic chromosome perturbation strategies (URR, swap, inversion).
 * @{
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.2.0
 * @date 2026-11-08
 * @last_modified 2026-11-11
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Standardized polymorphic signatures matching engine mutation requirements
 * (`ga_mutation_f`).
 * - Uniform Random Resetting (URR) strategy for stochastic allele perturbation.
 * - Decoupled operator design leveraging the engine's internal PRNG
 * environment.
 *
 * @note Ensure the chromosome gene buffer and configuration specs are fully
 * initialized before invoking mutation routines.
 */

#ifndef GA_MUTATION_H
#define GA_MUTATION_H

#include "chromosome.h"
#include "ga_engine.h"
#include "ga_error.h"
#include "gene.h"
#include "prng.h"

/**
 * @struct ga_mutation_ctx_t
 * @brief Execution context passed to mutation callbacks.
 */
typedef struct ga_mutation_ctx_t {
    prng_range_d_f prng_double;   /**< Bounded double PRNG function pointer
                                     (defaults to ::prng_range_d). */
    prng_dispatcher_f dispatcher; /**< Gene PRNG dispatcher (defaults to
                                     ::prng_dispatch_default). */
    size_t* seed;    /**< Pointer to the mutation PRNG seed state. */
    void* user_data; /**< Optional caller-supplied context pointer. */
} ga_mutation_ctx_t;

/**
 * @brief Performs Uniform Random Resetting (URR) mutation on a chromosome.
 * @details Iterates through each gene in the chromosome, evaluating
 * `mutation_rate` against a uniform `[0.0, 1.0]` draw. If triggered, the gene
 * is re-initialized within its configured `[min, max]` boundaries using the
 * resolved PRNG dispatcher.
 * @param[in,out] ch             Pointer to the chromosome gene buffer to
 * mutate.
 * @param[in]     config         Pointer to the chromosome configuration
 * metadata and boundaries.
 * @param[in]     mutation_rate  Probability rate of mutation per locus
 * (`[0.0, 1.0]`).
 * @param[in,out] mutation_count Accumulator incremented by the number of genes
 *                               mutated in this call.
 * @param[in]     user_data      Optional pointer to a ::ga_mutation_ctx_t
 *                               (falls back to defaults if `NULL`).
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if `ch` or `config` is `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if no generator is resolved for a locus type.
 */
ga_status_t ga_mutation_urr(gene_t* ch, ch_config_t* config,
                            ga_rate_t mutation_rate, size_t* mutation_count,
                            void* user_data);

/**
 * @brief Performs swap-based permutation mutation on a chromosome.
 * @details Iterates through each locus `i` in `[0, config->length)`. When a
 * uniform `[0.0, 1.0]` draw is `<= mutation_rate`, draws an index `pos` in
 * `[i, config->length - 1]` and swaps `ch[i]` with `ch[pos]` via ::gene_swap
 * (self-swaps `pos == i` are not counted in `mutation_count`).
 * @param[in,out] ch             Pointer to the permutation chromosome buffer.
 * @param[in]     config         Pointer to the chromosome configuration
 * metadata.
 * @param[in]     mutation_rate  Per-locus swap probability (`[0.0, 1.0]`).
 * @param[in,out] mutation_count Accumulator incremented by the number of
 *                               non-trivial swaps performed.
 * @param[in]     user_data      Optional pointer to a ::ga_mutation_ctx_t.
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if `ch` or `config` is `NULL`.
 */
ga_status_t ga_mutation_permutation(gene_t* ch, ch_config_t* config,
                                    ga_rate_t mutation_rate,
                                    size_t* mutation_count, void* user_data);

/**
 * @brief Performs chromosome-level inversion mutation on a permutation.
 * @details Draws a single uniform `[0.0, 1.0]` value; if `<= mutation_rate`,
 * samples two indices `i` and `j` in `[0, config->length - 1]` and reverses the
 * sub-segment `[min(i, j), max(i, j)]` in place using ::gene_swap (degenerate
 * draws `i == j` are not counted in `mutation_count`).
 * @param[in,out] ch             Pointer to the chromosome gene buffer to
 * mutate.
 * @param[in]     config         Pointer to the chromosome configuration
 * metadata
 *                               (`length` must be `> 1`).
 * @param[in]     mutation_rate  Probability of applying inversion
 * (`[0.0, 1.0]`).
 * @param[in,out] mutation_count Accumulator incremented by `1` if a non-trivial
 *                               inversion is applied.
 * @param[in]     user_data      Optional pointer to a ::ga_mutation_ctx_t.
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if `ch` or `config` is `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if `config->length <= 1` or `mutation_rate`
 *         is outside `[0.0, 1.0]`.
 */
ga_status_t ga_mutation_inversion(gene_t* ch, ch_config_t* config,
                                  ga_rate_t mutation_rate,
                                  size_t* mutation_count, void* user_data);

/** @} */

#endif  // GA_MUTATION_H