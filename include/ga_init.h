/**
 * @file ga_init.h
 * @brief Public interface declarations for Genetic Algorithm (GA) chromosome
 * initialization operators.
 * @details Declares the function prototypes, context structure, and helper
 * symbols for the initial population seeding strategies, including uniform
 * random allele initialization and permutation-preserving initialization via
 * Fisher–Yates shuffling. These operators are invoked once per chromosome at
 * the start of each evolutionary run to produce a valid starting population.
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.1.0
 * @date 2026-11-22
 * @last_modified 2026-11-26
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Context-driven configuration for PRNG dispatcher, range generator, and
 *   seed pointer (::ga_init_ctx_t).
 * - Uniform random allele initialization honoring per-locus
 *   ::ch_config_t::specs bounds (::init_random).
 * - Permutation initialization via Fisher–Yates shuffle for ordering/tour
 *   problems (::init_permutation).
 * - Polymorphic integer-to-allele conversion helper (::i_to_gene).
 * - Uniform polymorphic signature compatible with the GA engine's init
 *   callback slot.
 *
 * @note Ensure parent and child buffers are properly allocated and that
 *       `ch_config->specs` is populated before invoking any initializer.
 */

#ifndef GA_INIT_H__
#define GA_INIT_H__

#include "ga_engine.h"
#include "ga_error.h"
#include "gene.h"
#include "prng.h"

/**
 * @defgroup ga_init Chromosome Initializers
 * @brief Population seeding strategies (uniform random and permutation).
 *
 * @details This module provides a family of initialization callbacks sharing
 * a uniform polymorphic signature:
 * @code
 * ga_status_t (*)(gene_t *chromosome, ch_config_t *ch_config, void *user_data);
 * @endcode
 * This signature lets the GA engine invoke any initializer uniformly while
 * constructing the initial population.
 *
 * ### Provided strategies
 * | Function | Strategy | Encoding |
 * |----------|----------|----------|
 * | ::init_random | Per-locus uniform sampling | Real/integer/mixed |
 * | ::init_permutation | Fisher–Yates shuffle of `0..length-1` | Permutation |
 *
 * ### Usage example
 * @code
 * ga_seed_t seed = 0xC0FFEE;
 * ga_init_ctx_t ctx = {
 *     .user_data    = NULL,
 *     .seed_ptr     = &seed,
 *     .prng_range   = prng_range_u64,
 *     .dispatcher   = prng_dispatch_default
 * };
 * ga_status_t rc = init_random(chromosome, &ch_config, &ctx);
 * if (rc != GA_OK) { ... }
 * @endcode
 *
 * @{
 */

/**
 * @struct ga_init_ctx_t
 * @brief Execution context passed to initializer callbacks.
 *
 * @details Encapsulates the PRNG configuration used by ::init_random and
 * ::init_permutation. Each field is optional; when a field is `NULL`, the
 * initializer falls back to its built-in default (see individual field
 * documentation).
 *
 * @note The struct is intentionally small and copyable so that the engine can
 *       build it on the stack for each population seed.
 */
typedef struct ga_init_ctx_t {
    /** @brief Optional caller-supplied context pointer (opaque to
     * initializers).
     *  @details Reserved for future extensions; currently unused by the
     *           built-in initializers. */
    void* user_data;

    /** @brief Pointer to the PRNG state/seed.
     *  @details If `NULL`, a temporary seed derived from ::prng_random_seed()
     *           is used (non-reproducible). Share this pointer across
     * initializers to obtain reproducible population seeding. */
    ga_seed_t* seed_ptr;

    /** @brief Bounded range PRNG function used to sample permutation indices.
     *  @details Signature matches ::prng_range_u64_f. If `NULL`,
     *           ::prng_range_u64 is used.
     *  @note Only consulted by ::init_permutation; ::init_random uses the
     *        ::prng_dispatcher_f field via ::gene_init. */
    prng_range_u64_f prng_range;

    /** @brief PRNG dispatcher used to sample per-locus allele values.
     *  @details Signature matches ::prng_dispatcher_f. If `NULL`,
     *           ::prng_dispatch_default is used.
     *  @note Only consulted by ::init_random. */
    prng_dispatcher_f dispatcher;
} ga_init_ctx_t;

/**
 * @brief Initializes a chromosome with uniformly random alleles.
 *
 * @details Iterates over each locus `i` in `[0, ch_config->length)` and calls
 * ::gene_init to draw a value from the uniform distribution induced by the
 * per-locus specification `ch_config->specs[i]` (type and bounds).
 *
 * ### PRNG selection
 * The function chooses the PRNG configuration in the following precedence
 * order (highest first):
 * 1. Fields of the supplied ::ga_init_ctx_t (`dispatcher`, `seed_ptr`).
 * 2. Built-in defaults (::prng_dispatch_default and a
 * ::prng_random_seed()-derived local seed).
 *
 * ### Complexity
 * - Time:  `O(length)`
 * - Space: `O(1)` (no heap allocation).
 *
 * @param[out] chromosome Pointer to the chromosome buffer to populate. Must
 *                        reference at least `ch_config->length` gene_t
 *                        elements.
 * @param[in]  ch_config  Pointer to the chromosome configuration metadata.
 *                        `ch_config->specs` must be non-`NULL` and contain at
 *                        least `length` entries.
 * @param[in]  user_data  Pointer to a ::ga_init_ctx_t (may be `NULL`).
 *
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if `chromosome` or `ch_config` is `NULL`.
 *
 * @warning When `user_data` is `NULL` or its `seed_ptr` is `NULL`, a
 *          non-reproducible ::prng_random_seed()-derived seed is used. Supply
 * an explicit `seed_ptr` in production runs for determinism.
 * @see init_permutation, ga_init_ctx_t
 */
ga_status_t init_random(gene_t* chromosome, ch_config_t* ch_config,
                        void* user_data);

/**
 * @brief Initializes a chromosome as a random permutation of `[0, length)`.
 *
 * @details Suitable for permutation-encoded genomes (e.g. TSP tours,
 * scheduling). The function performs two phases:
 *
 * 1. **Fill phase.** For each locus `i`, writes the allele encoding the
 *    integer value `i` into `chromosome[i]` using ::i_to_gene with the
 *    per-locus type `ch_config->specs[i].type`.
 * 2. **Shuffle phase.** Applies the Fisher–Yates shuffle in-place using the
 *    range PRNG (::prng_range_u64_f) and ::gene_swap. The shuffle iterates
 *    `i` from `0` to `length - 2` and swaps `chromosome[i]` with
 *    `chromosome[j]` where `j = U[i, length - 1]`.
 *
 * The resulting chromosome is a uniform random permutation of the multiset of
 * gene values `{ i_to_gene(specs[i].type, i) : i ∈ [0, length) }`.
 *
 * ### Complexity
 * - Time:  `O(length)` expected (Fisher–Yates draws `length - 1` randoms).
 * - Space: `O(1)` (in-place shuffle, no heap allocation).
 *
 * @param[out] chromosome Pointer to the chromosome buffer to populate. Must
 *                        reference at least `ch_config->length` gene_t
 *                        elements.
 * @param[in]  ch_config  Pointer to the chromosome configuration metadata.
 *                        `ch_config->specs` must be non-`NULL` and contain at
 *                        least `length` entries, each with a well-defined
 *                        `type` field.
 * @param[in]  user_data  Pointer to a ::ga_init_ctx_t (may be `NULL`).
 *
 * @return ::GA_OK on success.
 * @retval ::GA_ERR_NULL_POINTER if `chromosome`, `ch_config`, or
 *         `ch_config->specs` is `NULL`.
 * @retval ::GA_ERR_INVALID_PARAM if `ch_config->length < 1`.
 *
 * @note For mixed-type permutation loci, ensure each `specs[i].type` is
 *       compatible with the integer index `i` (e.g. `TYPE_INT` and
 *       `TYPE_UINT` are safe; `TYPE_BOOL` collapses to parity of `i`).
 * @warning The produced chromosome is a permutation of *generated* values,
 *          not necessarily of `[0, length)` in storage type; downstream
 *          permutation operators (e.g. `ga_crossover_permutation`) assume
 *          `.val_u64` uniqueness and require all loci to encode distinct
 *          integers.
 * @see init_random, i_to_gene, ga_init_ctx_t
 */
ga_status_t init_permutation(gene_t* chromosome, ch_config_t* ch_config,
                             void* user_data);

/**
 * @brief Converts an integer value to a ::gene_t using a runtime type tag.
 *
 * @details Polymorphic constructor that packs an `int64_t` into a ::gene_t by
 * writing the corresponding union member. For `TYPE_BOOL`, only the lowest
 * bit of `val` is retained (`val & 1`). For unknown type tags, the union's
 * `val_u64` field is zeroed and a zero-valued gene is returned.
 *
 * This helper is exported (non-`static`) so that user code and external
 * modules can construct genes consistently with the GA engine's type rules.
 *
 * ### Type mapping
 * | `type`        | Union member written | Cast / Truncation |
 * |---------------|----------------------|-------------------|
 * | `TYPE_BOOL`   | `val_b`              | `val & 1`         |
 * | `TYPE_INT`    | `val_i64`            | `int64_t`         |
 * | `TYPE_UINT`   | `val_u64`            | `(uint64_t)`      |
 * | `TYPE_DOUBLE` | `val_d`              | `(double)`        |
 * | *(default)*   | `val_u64 = 0`        | n/a               |
 *
 * @param[in] type Runtime type tag identifying the target union member.
 * @param[in] val  Integer value to convert.
 *
 * @return A ::gene_t populated according to `type`. The value is always
 *         fully initialized (never partially assigned).
 *
 * @note Lossy by design for `TYPE_BOOL` (`val & 1`); no error is raised for
 *       overflow of narrower targets.
 */
gene_t i_to_gene(gene_type_t type, int64_t val);

/** @} */  // end of ga_init group

#endif  // GA_INIT_H__