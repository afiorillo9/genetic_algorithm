/**
 * @file ga_mutation.h
 * @brief Public interface declarations for Genetic Algorithm (GA) mutation
 * operators.
 * @details Declares mutation operators such as Uniform Random Resetting (URR),
 *          which stochastically alters chromosome alleles within their defined
 *          boundary constraints based on a given mutation probability rate.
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
  prng_range_d_f prng_double; /**< Bounded double PRNG function pointer. */
  // prng_env_t *prng_env;       /**< PRNG seed and dispatcher environment for
  // mutation. */
  prng_dispatcher_f dispatcher;
  size_t *seed;
  void *user_data; /**< Optional caller-supplied context pointer. */
} ga_mutation_ctx_t;

/**
 * @brief Performs Uniform Random Resetting (URR) mutation on a chromosome.
 * @details Iterates through each gene in the chromosome, evaluating the
 * mutation rate against a pseudo-random probability draw. If triggered, the
 * gene is re-initialized within its configured boundaries using the PRNG
 * environment from the user context.
 * @param ch Pointer to the chromosome gene buffer to mutate.
 * @param config Pointer to the chromosome configuration metadata and
 * boundaries.
 * @param mutation_rate Probability rate of mutation per locus (range
 * [0.0, 1.0]).
 * @param user_data Pointer to user-defined context (typically contains the
 * mutation PRNG environment).
 * @return The total number of gene mutations performed.
 */
ga_status_t ga_mutation_urr(gene_t *ch, ch_config_t *config,
                            ga_rate_t mutation_rate, size_t *mutation_count,
                            void *user_data);

ga_status_t ga_mutation_permutation(gene_t *ch, ch_config_t *config,
                                    ga_rate_t mutation_rate,
                                    size_t *mutation_count, void *user_data);

ga_status_t ga_mutation_inversion(gene_t *ch, ch_config_t *config,
                                  ga_rate_t mutation_rate,
                                  size_t *mutation_count, void *user_data);

#endif  // GA_MUTATION_H