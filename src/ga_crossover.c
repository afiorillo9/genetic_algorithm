/**
 * @file ga_crossover.c
 * @brief Implementation of crossover operators for the Genetic Algorithm (GA)
 * engine.
 * @details Provides concrete implementations of single-point, multi-point, and
 * uniform-random crossover strategies for recombining parental chromosomes,
 * plus an Order Crossover (OX1) operator for permutation-encoded genomes.
 * Features internal helper functions to minimize code duplication and ensure
 * linear-time chromosome slicing.
 *
 * @ingroup ga_crossover
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.2.0
 * @date 2026-11-08
 * @last_modified 2026-11-26
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Generic K-point crossover engine supporting arbitrary slice boundaries.
 * - Single-point crossover variants (mid-point split and uniform-random cut
 *   position).
 * - Fixed multi-point presets (double-point and triple-point crossover).
 * - Permutation-preserving OX1 crossover for tour/ordering problems.
 * - Bounds-checked segment-based recombination logic using engine PRNG state.
 */

#include "ga_crossover.h"

/* ===================================================================== */
/*                        Internal Helper Functions                      */
/* ===================================================================== */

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
 * @note This function does **not** validate `point`; callers must guarantee
 *       it lies within `[0, length]`.
 */
static ga_status_t crossover_single_point(gene_t *parent_a,
                                          gene_t *parent_b, gene_t *child_a,
                                          gene_t *child_b,
                                          ch_config_t *ch_config,
                                          size_t point) {
  if (parent_a == NULL || parent_b == NULL || child_a == NULL ||
      child_b == NULL || ch_config == NULL)
    return GA_ERR_NULL_POINTER;

  for (size_t i = 0; i < ch_config->length; i++) {
    if (i < point) {
      child_a[i] = parent_a[i];
      child_b[i] = parent_b[i];
    } else {
      child_a[i] = parent_b[i];
      child_b[i] = parent_a[i];
    }
  }
  return GA_OK;
}

/**
 * @brief Internal helper performing K-point crossover across sorted split
 * indices `points`.
 *
 * @details Iterates through segments bounded by `points[0 .. points_size - 1]`
 * up to `ch_config->length`, alternating which parent supplies genes to
 * `child_a` and `child_b` on each segment. Runs in `O(length)` time.
 *
 * Segment assignment:
 * - Segment 0 (`[0, points[0])`)        → child_a ← parent_b, child_b ← parent_a
 * - Segment 1 (`[points[0], points[1])`) → child_a ← parent_a, child_b ← parent_b
 * - Segment 2 (`[points[1], points[2])`) → child_a ← parent_b, child_b ← parent_a
 * - …and so on, alternating per segment index.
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
static ga_status_t crossover_k_point(gene_t *parent_a, gene_t *parent_b,
                                     gene_t *child_a, gene_t *child_b,
                                     ch_config_t *ch_config,
                                     const size_t *points,
                                     size_t points_size) {
  if (parent_a == NULL || parent_b == NULL || child_a == NULL ||
      child_b == NULL || ch_config == NULL ||
      (points_size > 0 && points == NULL))
    return GA_ERR_NULL_POINTER;

  if (points_size > ch_config->length ||
      (points_size > 0 && points[points_size - 1] >= ch_config->length))
    return GA_ERR_INVALID_PARAM;

  size_t head = 0;
  for (size_t i = 0; i <= points_size; i++) {
    size_t tail = (i < points_size) ? points[i] : ch_config->length;
    while (head < tail) {
      if (i & 1) {
        child_a[head] = parent_a[head];
        child_b[head] = parent_b[head];
      } else {
        child_a[head] = parent_b[head];
        child_b[head] = parent_a[head];
      }
      head++;
    }
  }
  return GA_OK;
}

/**
 * @brief Single-point crossover splitting chromosomes at `ch_config->length / 2`.
 *
 * @details Public entry point; delegates to the internal single-point helper
 * with `point = ch_config->length / 2`.
 *
 * @param[in]  parent_a  First parent chromosome.
 * @param[in]  parent_b  Second parent chromosome.
 * @param[out] child_a   First offspring chromosome buffer.
 * @param[out] child_b   Second offspring chromosome buffer.
 * @param[in]  ch_config Chromosome layout specification.
 * @param[in]  user_data Unused.
 *
 * @return ::GA_OK on success, or ::GA_ERR_NULL_POINTER if any required pointer
 *         is `NULL`.
 *
 * @see ga_crossover_single_point_uniform_random
 */
ga_status_t ga_crossover_single_point(gene_t *parent_a, gene_t *parent_b,
                                      gene_t *child_a, gene_t *child_b,
                                      ch_config_t *ch_config, void *user_data) {
  (void)user_data;
  if (parent_a == NULL || parent_b == NULL || child_a == NULL ||
      child_b == NULL || ch_config == NULL)
    return GA_ERR_NULL_POINTER;

  size_t point = ch_config->length / 2;
  return crossover_single_point(parent_a, parent_b, child_a, child_b,
                                ch_config, point);
}

/**
 * @brief Single-point crossover with a uniformly sampled cut position in
 * `[1, ch_config->length - 1]`.
 *
 * @details Uses the PRNG described by the supplied ::ga_crossover_ctx_t to
 * sample the cut position. If `user_data` is `NULL` (or its `prng`/`seed`
 * fields are `NULL`), the function falls back to ::prng_range_uint64 and a
 * `rand()`-derived local seed — note that this fallback is **not**
 * reproducible and should be avoided in production runs.
 *
 * @param[in]  parent_a  First parent chromosome.
 * @param[in]  parent_b  Second parent chromosome.
 * @param[out] child_a   First offspring chromosome buffer.
 * @param[out] child_b   Second offspring chromosome buffer.
 * @param[in]  ch_config Chromosome layout specification (`length` must be
 *                       greater than 1).
 * @param[in]  user_data Pointer to a ::ga_crossover_ctx_t containing a valid
 *                       `prng_env` and `seed` (may be `NULL`).
 *
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if a buffer/config pointer is `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if `ch_config->length <= 1`.
 *
 * @note A single random draw is consumed per call: `U[0, length - 2] + 1`.
 * @see ga_crossover_ctx_t, ga_crossover_single_point
 */
ga_status_t ga_crossover_single_point_uniform_random(
    gene_t *parent_a, gene_t *parent_b, gene_t *child_a, gene_t *child_b,
    ch_config_t *ch_config, void *user_data) {
  if (parent_a == NULL || parent_b == NULL || child_a == NULL ||
      child_b == NULL || ch_config == NULL)
    return GA_ERR_NULL_POINTER;

  if (ch_config->length <= 1) {
    return GA_ERR_INVALID_PARAM;
  }
  prng_range_u64_f prng = prng_range_u64;
  size_t seed = rand();
  size_t *seed_ptr = &seed;

  ga_crossover_ctx_t *ctx = (ga_crossover_ctx_t *)user_data;

  if (ctx != NULL) {
    if (ctx->prng != NULL) prng = ctx->prng;
    if (ctx->seed != NULL) seed_ptr = ctx->seed;
  }

  size_t point = 1 + (size_t)prng(seed_ptr, 0, ch_config->length - 2);
  return crossover_single_point(parent_a, parent_b, child_a, child_b,
                                ch_config, point);
}

/**
 * @brief Two-point crossover splitting chromosomes at `1/3` and `2/3` of
 * `ch_config->length`.
 *
 * @details Preset specialization of the internal K-point engine with
 * `points = { length/3, 2·(length/3) }`.
 *
 * @param[in]  parent_a  First parent chromosome.
 * @param[in]  parent_b  Second parent chromosome.
 * @param[out] child_a   First offspring chromosome buffer.
 * @param[out] child_b   Second offspring chromosome buffer.
 * @param[in]  ch_config Chromosome layout specification (`length` must be at
 *                       least 3).
 * @param[in]  user_data Unused.
 *
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if any pointer is `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if `ch_config->length < 3`.
 *
 * @see ga_crossover_triple_point
 */
ga_status_t ga_crossover_double_point(gene_t *parent_a, gene_t *parent_b,
                                      gene_t *child_a, gene_t *child_b,
                                      ch_config_t *ch_config, void *user_data) {
  (void)user_data;
  if (parent_a == NULL || parent_b == NULL || child_a == NULL ||
      child_b == NULL || ch_config == NULL)
    return GA_ERR_NULL_POINTER;

  if (ch_config->length < 3) {
    return GA_ERR_INVALID_PARAM;
  }

  size_t points[2] = {0};
  points[0] = ch_config->length / 3;
  points[1] = points[0] * 2;
  return crossover_k_point(parent_a, parent_b, child_a, child_b, ch_config,
                           points, 2);
}

/**
 * @brief Three-point crossover splitting chromosomes at `1/4`, `2/4`, and `3/4`
 * of `ch_config->length`.
 *
 * @details Preset specialization of the internal K-point engine with
 * `points = { length/4, 2·(length/4), 3·(length/4) }`.
 *
 * @param[in]  parent_a  First parent chromosome.
 * @param[in]  parent_b  Second parent chromosome.
 * @param[out] child_a   First offspring chromosome buffer.
 * @param[out] child_b   Second offspring chromosome buffer.
 * @param[in]  ch_config Chromosome layout specification (`length` must be at
 *                       least 4).
 * @param[in]  user_data Unused.
 *
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if any pointer is `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if `ch_config->length < 4`.
 *
 * @see ga_crossover_double_point
 */
ga_status_t ga_crossover_triple_point(gene_t *parent_a, gene_t *parent_b,
                                      gene_t *child_a, gene_t *child_b,
                                      ch_config_t *ch_config, void *user_data) {
  (void)user_data;
  if (parent_a == NULL || parent_b == NULL || child_a == NULL ||
      child_b == NULL || ch_config == NULL)
    return GA_ERR_NULL_POINTER;

  if (ch_config->length < 4) {
    return GA_ERR_INVALID_PARAM;
  }

  size_t points[3] = {0};
  points[0] = ch_config->length / 4;
  points[1] = points[0] * 2;
  points[2] = points[0] * 3;
  return crossover_k_point(parent_a, parent_b, child_a, child_b, ch_config,
                           points, 3);
}

/**
 * @brief Internal OX1 Order Crossover implementation for permutation genomes.
 *
 * @details Implements the classical **Order Crossover (OX1)** operator. The
 * slice `[cut1, cut2)` is copied verbatim from each parent into its child, and
 * the remaining positions are filled by traversing the *other* parent
 * circularly starting at `cut2` and skipping genes already present in the
 * child.
 *
 * ### Algorithm
 * 1. Allocate two `bool[length]` "seen" bitmaps for `child_a` and `child_b`.
 * 2. Copy `parent_a[cut1..cut2)` → `child_a[cut1..cut2)` and mark seen.
 * 3. Copy `parent_b[cut1..cut2)` → `child_b[cut1..cut2)` and mark seen.
 * 4. For each child, walk the *other* parent circularly from `cut2`, copying
 *    the first unseen gene into the next free position (also circularly from
 *    `cut2`) until all `length - (cut2 - cut1)` remaining slots are filled.
 *
 * ### Complexity
 * - Time:  `O(length)`
 * - Space: `O(length)` (two `bool` arrays).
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
 *          otherwise the `seen[parent_x[i].val_u]` indexing produces
 *          out-of-bounds access.
 * @note `cut1 == cut2` is legal and degenerates to a full "fill from other
 *       parent" pass (useful for randomization, though not typical OX1).
 * @see ga_crossover_permutation
 */
static inline ga_status_t order_crossover_ox1(const gene_t *parent_a, const gene_t *parent_b,
                                gene_t *child_a, gene_t *child_b, size_t length,
                                size_t cut1, size_t cut2) {
  bool *seen_a = calloc(length, sizeof(*seen_a));
  bool *seen_b = calloc(length, sizeof(*seen_b));

  if (seen_a == NULL || seen_b == NULL) {
    free(seen_a);
    free(seen_b);
    return GA_ERR_ALLOCATION_FAILED;
  }

  for (size_t i = cut1; i < cut2; ++i) {
    child_a[i] = parent_a[i];
    child_b[i] = parent_b[i];

    seen_a[parent_a[i].val_u64] = true;
    seen_b[parent_b[i].val_u64] = true;
  }

  size_t pos_a = cut2 % length;
  size_t pos_b = cut2 % length;

  size_t src_a = cut2 % length;
  size_t src_b = cut2 % length;

  for (size_t filled = 0; filled < length - (cut2 - cut1);) {
    /* fill child_a from parent_b */
    while (seen_a[parent_b[src_a].val_u64]) {
      src_a = (src_a + 1) % length;
    }

    child_a[pos_a] = parent_b[src_a];
    seen_a[parent_b[src_a].val_u64] = true;

    src_a = (src_a + 1) % length;
    pos_a = (pos_a + 1) % length;

    /* fill child_b from parent_a */
    while (seen_b[parent_a[src_b].val_u64]) {
      src_b = (src_b + 1) % length;
    }

    child_b[pos_b] = parent_a[src_b];
    seen_b[parent_a[src_b].val_u64] = true;

    src_b = (src_b + 1) % length;
    pos_b = (pos_b + 1) % length;

    ++filled;
  }

  free(seen_a);
  free(seen_b);

  return GA_OK;
}

/**
 * @brief Permutation-preserving crossover (OX1) with random cut points.
 *
 * @details Samples two distinct cut points `cut1 < cut2` uniformly at random
 * from `[0, length - 1]` using the PRNG described by the supplied
 * ::ga_crossover_ctx_t, then delegates to ::order_crossover_ox1. If `user_data`
 * is `NULL` (or its `prng`/`seed` fields are `NULL`), the default
 * ::prng_range_uint64 and a `rand()`-derived local seed are used.
 *
 * The two cut points are drawn as:
 * 1. `cut1 = U[0, length - 1]`
 * 2. `cut2 = U[0, length - 2]`, then incremented if `cut2 >= cut1` to
 *    guarantee `cut1 != cut2`; finally swapped if `cut1 > cut2`.
 *
 * @param[in]  parent_a  Pointer to the first parent's permutation buffer.
 * @param[in]  parent_b  Pointer to the second parent's permutation buffer.
 * @param[out] child_a   Pointer to the first offspring's destination buffer.
 * @param[out] child_b   Pointer to the second offspring's destination buffer.
 * @param[in]  ch_config Pointer to chromosome configuration metadata
 *                       (`length` must be `>= 2`).
 * @param[in]  user_data Pointer to a ::ga_crossover_ctx_t (may be `NULL`).
 *
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if any buffer or config pointer is `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if `ch_config->length < 2`.
 * @retval ::GA_ERR_ALLOCATION_FAILED if the internal "seen" bitmaps cannot be
 *         allocated (propagated from ::order_crossover_ox1).
 *
 * @warning Parent chromosomes **must** encode valid permutations of
 *          `[0, length)`.
 * @see order_crossover_ox1, ga_crossover_ctx_t
 */
ga_status_t ga_crossover_permutation(gene_t *parent_a, gene_t *parent_b,
                                     gene_t *child_a, gene_t *child_b,
                                     ch_config_t *ch_config, void *user_data) {
  if (parent_a == NULL || parent_b == NULL || child_a == NULL ||
      child_b == NULL || ch_config == NULL)
    return GA_ERR_NULL_POINTER;

  size_t length = ch_config->length;

  if (length < 2) return GA_ERR_INVALID_PARAM;

  prng_range_u64_f prng = prng_range_u64;
  ga_seed_t seed = rand();
  ga_seed_t *seed_ptr = &seed;

  ga_crossover_ctx_t *ctx = (ga_crossover_ctx_t *)user_data;
  if (ctx != NULL) {
    if (ctx->prng != NULL) prng = ctx->prng;
    if (ctx->seed != NULL) seed_ptr = ctx->seed;
  }

  size_t cut1 = (size_t)prng(seed_ptr, 0, length - 1);
  size_t cut2 = (size_t)prng(seed_ptr, 0, length - 2);

  if (cut2 >= cut1) ++cut2;

  if (cut1 > cut2) {
    size_t tmp = cut1;
    cut1 = cut2;
    cut2 = tmp;
  }

  return order_crossover_ox1(parent_a, parent_b, child_a, child_b, length,
                             cut1, cut2);
}

/** @} */  // end of ga_crossover group