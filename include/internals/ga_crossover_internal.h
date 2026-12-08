/**
 * @file ga_crossover_internal.h
 * @brief Internal crossover helper declarations for white-box testing and reuse.
 * @ingroup ga_crossover
 */

#ifndef GA_CROSSOVER_INTERNAL_H
#define GA_CROSSOVER_INTERNAL_H

#include"ga_error.h"
#include"gene.h"
#include"chromosome.h"

/**
 * @brief Internal OX1 Order Crossover implementation for permutation genomes.
 *
 * @details Implements the classical **Order Crossover (OX1)** operator. The
 * slice `[cut1, cut2)` is copied verbatim from each parent into its child, and
 * the remaining positions are filled by traversing the *other* parent
 * circularly starting at `cut2` and skipping genes already present in the
 * child.
 *
 * @param[in]  parent_a First parent permutation.
 * @param[in]  parent_b Second parent permutation.
 * @param[out] child_a  First offspring permutation buffer.
 * @param[out] child_b  Second offspring permutation buffer.
 * @param[in]  length   Chromosome length (number of genes).
 * @param[in]  cut1     First cut index (inclusive), `0 <= cut1 < length`.
 * @param[in]  cut2     Second cut index (exclusive), `cut1 < cut2 <= length`.
 *
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_ALLOCATION_FAILED if either internal `seen` bitmap cannot
 *         be allocated.
 *
 * @warning Both parents **must** be valid permutations of `[0, length)`;
 *          otherwise `seen[parent_x[i].val_u64]` indexing produces
 *          out-of-bounds access.
 * @see ga_crossover_permutation
 */
ga_status_t order_crossover_ox1(const gene_t *parent_a, const gene_t *parent_b,
                                gene_t *child_a, gene_t *child_b, size_t length,
                                size_t cut1, size_t cut2);

/**
 * @brief Internal helper performing single-point crossover at an explicit cut
 * index `point`.
 *
 * @details Genes at indices `< point` come from `parent_a` into `child_a` and
 * from `parent_b` into `child_b`; genes at indices `>= point` are swapped
 * between parents. Runs in `O(length)` time.
 *
 * @param[in]  parent_a  First parent chromosome.
 * @param[in]  parent_b  Second parent chromosome.
 * @param[out] child_a   First offspring chromosome buffer.
 * @param[out] child_b   Second offspring chromosome buffer.
 * @param[in]  ch_config Chromosome layout specification (`length`).
 * @param[in]  point     Crossover split index in `[0, ch_config->length]`.
 *
 * @return ::GA_OK on success, or ::GA_ERR_NULL_POINTER if any pointer argument
 *         is `NULL`.
 *
 * @pre `point <= ch_config->length`.
 */
ga_status_t crossover_single_point(gene_t *parent_a,
                                          gene_t *parent_b, gene_t *child_a,
                                          gene_t *child_b,
                                          ch_config_t *ch_config,
                                            size_t point);

/**
 * @brief Internal helper performing K-point crossover across sorted split
 * indices `points`.
 *
 * @details Iterates through segments bounded by `points[0 .. points_size - 1]`
 * up to `ch_config->length`, alternating which parent supplies genes to
 * `child_a` and `child_b` on each segment. Runs in `O(length)` time.
 *
 * @param[in]  parent_a    First parent chromosome.
 * @param[in]  parent_b    Second parent chromosome.
 * @param[out] child_a     First offspring chromosome buffer.
 * @param[out] child_b     Second offspring chromosome buffer.
 * @param[in]  ch_config   Chromosome layout specification (`length`).
 * @param[in]  points      Array of ascending crossover cut positions (required
 *                         when `points_size > 0`).
 * @param[in]  points_size Number of cut points in `points`.
 *
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if a buffer/config pointer is `NULL`, or if
 *         `points_size > 0` and `points == NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if `points_size > ch_config->length` or the
 *         last cut index is `>= ch_config->length`.
 *
 * @pre `points` must be strictly ascending (no validation is performed).
 */
ga_status_t crossover_k_point(gene_t *parent_a, gene_t *parent_b,
                                     gene_t *child_a, gene_t *child_b,
                                     ch_config_t *ch_config,
                                     const size_t *points,
                                     size_t points_size);


#endif // GA_CROSSOVER_INTERNAL_H