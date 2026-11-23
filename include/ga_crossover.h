/**
 * @file ga_crossover.h
 * @brief Public interface declarations for Genetic Algorithm (GA) crossover operators.
 * @details Declares the function prototypes and configuration constants for standard 
 *          recombination strategies, including single-point (midpoint and uniform-random),
 *          double-point, and triple-point crossover methods. These operators manipulate 
 *          contiguous genomic buffers safely within the evolution pipeline.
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
 * - Standardized polymorphic signatures for all genetic crossover routines.
 * - Preset structural operators (single, double, and triple-point crossover).
 * - Stochastic variant support (uniform random single-point crossover).
 * - Safe, decoupled headers designed for modular engine orchestration.
 *
 * @note Ensure the parent and child gene buffers are properly allocated before invoking these operators.
 */

#ifndef GA_CROSSOVER_H
#define GA_CROSSOVER_H

#include "gene.h"
#include "chromosome.h"
#include "ga_error.h"


/**
 * @struct ga_crossover_ctx_t
 * @brief Execution context passed to crossover callbacks.
 */
typedef struct ga_crossover_ctx_t {
    prng_range_u_f prng;
    ga_seed_t *seed;
    void *user_data;      /**< Optional caller-supplied context pointer. */
} ga_crossover_ctx_t;

/**
 * @brief Performs a standard single-point crossover at the midpoint of the chromosome.
 * @param parent_a Pointer to the first parent's chromosome buffer.
 * @param parent_b Pointer to the second parent's chromosome buffer.
 * @param child_a Pointer to the first offspring's destination buffer.
 * @param child_b Pointer to the second offspring's destination buffer.
 * @param ch_config Pointer to the chromosome configuration metadata.
 * @param user_data Pointer to user-defined context (typically contains the PRNG environment).
 * @return GA_OK on success, or an appropriate error code.
 */
ga_status_t ga_crossover_single_point(gene_t *parent_a, gene_t *parent_b, 
                                      gene_t *child_a, gene_t *child_b, 
                                      ch_config_t *ch_config, void *user_data);

/**
 * @brief Performs a single-point crossover at a uniformly random split index.
 * @param parent_a Pointer to the first parent's chromosome buffer.
 * @param parent_b Pointer to the second parent's chromosome buffer.
 * @param child_a Pointer to the first offspring's destination buffer.
 * @param child_b Pointer to the second offspring's destination buffer.
 * @param ch_config Pointer to the chromosome configuration metadata.
 * @param user_data Pointer to user-defined context (typically contains the PRNG environment).
 * @return GA_OK on success, or an appropriate error code.
 */
ga_status_t ga_crossover_single_point_uniform_random(gene_t *parent_a, gene_t *parent_b, 
                                                     gene_t *child_a, gene_t *child_b, 
                                                     ch_config_t *ch_config, void *user_data);

/**
 * @brief Performs a double-point crossover between two random split points.
 * @param parent_a Pointer to the first parent's chromosome buffer.
 * @param parent_b Pointer to the second parent's chromosome buffer.
 * @param child_a Pointer to the first offspring's destination buffer.
 * @param child_b Pointer to the second offspring's destination buffer.
 * @param ch_config Pointer to the chromosome configuration metadata.
 * @param user_data Pointer to user-defined context (typically contains the PRNG environment).
 * @return GA_OK on success, or an appropriate error code.
 */
ga_status_t ga_crossover_double_point(gene_t *parent_a, gene_t *parent_b, 
                                      gene_t *child_a, gene_t *child_b, 
                                      ch_config_t *ch_config, void *user_data);

/**
 * @brief Performs a triple-point crossover across three split points.
 * @param parent_a Pointer to the first parent's chromosome buffer.
 * @param parent_b Pointer to the second parent's chromosome buffer.
 * @param child_a Pointer to the first offspring's destination buffer.
 * @param child_b Pointer to the second offspring's destination buffer.
 * @param ch_config Pointer to the chromosome configuration metadata.
 * @param user_data Pointer to user-defined context (typically contains the PRNG environment).
 * @return GA_OK on success, or an appropriate error code.
 */
ga_status_t ga_crossover_triple_point(gene_t *parent_a, gene_t *parent_b, 
                                      gene_t *child_a, gene_t *child_b, 
                                      ch_config_t *ch_config, void *user_data);

ga_status_t ga_crossover_permutation(gene_t *parent_a, gene_t *parent_b, 
                                     gene_t *child_a, gene_t *child_b,ch_config_t *ch_config,
                                     void *user_data);


#endif // GA_CROSSOVER_H