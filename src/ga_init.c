/**
 * @file ga_init.c
 * @brief Implementation of chromosome initialization operators for the GA
 * engine.
 * @details Provides random and permutation-based chromosome initialization
 * routines (`init_random`, `init_permutation`) along with integer-to-gene
 * conversion (`i_to_gene`), supporting custom PRNG dispatchers, bounded range
 * generators, and caller-supplied ::ga_init_ctx_t execution contexts.
 *
 * @ingroup ga_init
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.1.0
 * @date 2026-11-22
 * @last_modified 2026-11-24
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Random gene initialization across configured chromosome specs
 *   (`init_random`)
 * - Permutation chromosome initialization with Fisher–Yates shuffling
 *   (`init_permutation`)
 * - Polymorphic conversion from integer values to `gene_t` alleles
 *   (`i_to_gene`)
 *
 * @note In `init_random`, verify the `ctx->seed_ptr == NULL` check before
 * reading `ctx->seed_ptr` when overriding `seed_ptr`.
 */

#include "ga_init.h"

#include "chromosome.h"
#include "ga_error.h"
#include "gene.h"
#include "prng.h"

/**
 * @brief Initializes a chromosome with uniformly random alleles.
 *
 * @details Implementation of ::init_random. Resolves the PRNG configuration
 * from the optional ::ga_init_ctx_t (preferring caller-supplied `dispatcher`
 * and `seed_ptr` over the defaults), then iterates over each locus and calls
 * ::gene_init to draw a value from the per-locus specification.
 *
 * ### PRNG resolution
 * - `dispatcher` ← `ctx->dispatcher` if non-`NULL`, else
 *   ::prng_dispatch_default.
 * - `seed_ptr`   ← `ctx->seed_ptr`   if non-`NULL`, else address of a local
 *   seed derived from `prng_random_seed()`.
 *
 * ### Complexity
 * - Time:  `O(length · cost_of_gene_init)`
 * - Space: `O(1)`.
 *
 * @param[out] chromosome Pointer to the chromosome buffer to populate.
 * @param[in]  ch_config  Pointer to the chromosome configuration metadata.
 * @param[in]  user_data  Pointer to a ::ga_init_ctx_t (may be `NULL`).
 *
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if `chromosome` or `ch_config` is `NULL`.
 *
 * @warning No validation is performed on `ch_config->specs`; the caller must
 *          ensure it references at least `length` valid specification entries.
 * @see init_permutation
 */
ga_status_t init_random(gene_t *chromosome, ch_config_t *ch_config,
                        void *user_data) {
  if (chromosome == NULL || ch_config == NULL) {
    return GA_ERR_NULL_POINTER;
  }
  size_t seed = prng_random_seed();
  size_t *seed_ptr = &seed;
  prng_dispatcher_f dispatcher = prng_dispatch_default;
  ga_init_ctx_t *ctx = (ga_init_ctx_t *)user_data;
  if (ctx != NULL) {
    if (ctx->dispatcher != NULL) dispatcher = ctx->dispatcher;
    if (ctx->seed_ptr != NULL) seed_ptr = ctx->seed_ptr;
  }
  for (size_t i = 0; i < ch_config->length; i++) {
    gene_init(seed_ptr, &ch_config->specs[i], dispatcher, &chromosome[i]);
  }
  return GA_OK;
}

/**
 * @brief Converts an integer value to a ::gene_t using a runtime type tag.
 *
 * @details Implementation of ::i_to_gene. Uses a `switch` over the ::type_t
 * enum to select the correct union member. The returned ::gene_t is
 * zero-initialized first, guaranteeing no partially-assigned fields escape.
 *
 * @param[in] type Runtime type tag.
 * @param[in] val  Integer value to convert.
 *
 * @return A fully-initialized ::gene_t populated according to `type`. For
 *         unknown type tags, `val_u` is left at `0` and a zero gene is
 *         returned.
 *
 * @note Lossy for `TYPE_BOOL` (`val & 1`).
 */
gene_t i_to_gene(gene_type_t type, int64_t val) {
  gene_t ret = {0};
  switch (type) {
    case TYPE_BOOL: {
      ret.val_b = (val & 1);
    } break;
    case TYPE_INT: {
      ret.val_i64 = val;
    } break;
    case TYPE_UINT: {
      ret.val_u64 = (uint64_t)val;
    } break;
    case TYPE_DOUBLE: {
      ret.val_d = (double)val;
    } break;
    default:
      ret.val_u64 = 0;
  }
  return ret;
}

/**
 * @brief Initializes a chromosome as a random permutation of `[0, length)`.
 *
 * @details Implementation of ::init_permutation using an in-place
 * Fisher–Yates shuffle:
 *
 * 1. **Fill phase.** For each locus `i`, writes the allele encoding integer
 *    `i` using ::i_to_gene with the per-locus type
 *    `ch_config->specs[i].type`.
 * 2. **Shuffle phase.** Iterates `i` from `0` to `length - 2`, drawing
 *    `index = U[i, length - 1]` from the range PRNG and swapping
 *    `chromosome[i]` with `chromosome[index]` via ::gene_swap when
 *    `index != i`.
 *
 * ### PRNG resolution
 * - `prng_range` ← `ctx->prng_range` if non-`NULL`, else
 *   ::prng_range_uint64.
 * - `seed_ptr`  ← `ctx->seed_ptr`   if non-`NULL`, else address of a local
 *   seed derived from `prng_random_seed()`.
 *
 * ### Complexity
 * - Time:  `O(length)` expected.
 * - Space: `O(1)`.
 *
 * @param[out] chromosome Pointer to the chromosome buffer to populate.
 * @param[in]  ch_config  Pointer to the chromosome configuration metadata.
 * @param[in]  user_data  Pointer to a ::ga_init_ctx_t (may be `NULL`).
 *
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if `chromosome`, `ch_config`, or
 *         `ch_config->specs` is `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if `ch_config->length < 1`.
 *
 * @warning All loci must encode distinct integer values for the result to be
 *          a true permutation; mixing `TYPE_BOOL` with other types collapses
 *          indices and breaks permutation semantics.
 * @see init_random, i_to_gene
 */
ga_status_t init_permutation(gene_t *chromosome, ch_config_t *ch_config,
                             void *user_data) {
  if (chromosome == NULL || ch_config == NULL || ch_config->specs == NULL) {
    return GA_ERR_NULL_POINTER;
  }
  if (ch_config->length < 1) return GA_ERR_INVALID_PARAM;

  size_t seed = prng_random_seed();
  prng_range_u64_f prng_range = prng_range_u64;
  size_t *seed_ptr = &seed;

  ga_init_ctx_t *ctx = (ga_init_ctx_t *)user_data;
  if (ctx != NULL) {
    if (ctx->seed_ptr != NULL) seed_ptr = ctx->seed_ptr;
    if (ctx->prng_range != NULL) prng_range = ctx->prng_range;
  }

  for (size_t i = 0; i < ch_config->length; i++) {
    chromosome[i] = i_to_gene(ch_config->specs[i].type, (int)i);
  }

  /* Fisher–Yates shuffle (in-place). */
  for (size_t i = 0; i < ch_config->length - 1; i++) {
    size_t index = prng_range(seed_ptr, i, ch_config->length - 1);
    if (index != i) gene_swap(&chromosome[i], &chromosome[index]);
  }
  return GA_OK;
}