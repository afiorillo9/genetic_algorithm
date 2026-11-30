/**
 * @file gene.c
 * @brief Implementation of polymorphic gene generation, conversion, comparison,
 * swapping, and formatting functions.
 * @details Provides implementations for type-specific PRNG wrapper functions
 *          (`gene_prng_b`, `gene_prng_i64`, `gene_prng_u64`, `gene_prng_d`),
 *          default generator dispatch (`prng_dispatch_default`), gene
 *          initialization (`gene_init`), numeric conversion (`gene_to_double`),
 *          type-aware equality comparison (`gene_is_equal`), swapping
 *          (`gene_swap`), and formatted output (`gene_print`).
 *
 * @defgroup gene Polymorphic Genes
 * @brief Gene generation, dispatch resolution, conversion, equality comparison,
 * swapping, and formatting.
 * @{
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.2.1
 * @date 2026-11-08
 * @last_modified 2026-11-30
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Type-specific PRNG wrappers delegating to the PRNG subsystem.
 * - Default generator dispatch via `PRNG_TYPE_DEFINITION_PARAM`.
 * - Gene initialization (`gene_init`) with null-pointer and dispatch checks.
 * - Type-generic conversion (`gene_to_double`), equality (`gene_is_equal`),
 *   swapping (`gene_swap`), and formatting (`gene_print`) via X-macros.
 *
 * @note PRNG state advancement is handled by the underlying PRNG functions
 *       called by each wrapper.
 */

#include "gene.h"

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>

#include "prng.h"

/**
 * @brief Generates a boolean gene value within `[min.val_b, max.val_b]`.
 * @details Uses `prng_next_b` when `min.val_b != max.val_b`; otherwise
 *          assigns `min.val_b` directly.
 *
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @param[out]    out  Output gene receiving the generated boolean value.
 * @param[in]     min  Lower bound gene specification.
 * @param[in]     max  Upper bound gene specification.
 */
void gene_prng_b(size_t *seed, gene_t *out, gene_t min, gene_t max) {
  if (min.val_b == max.val_b) {
    out->val_b = min.val_b;
    return;
  }
  out->val_b = prng_next_b(seed);
}

/**
 * @brief Generates a signed 64-bit integer gene value within `[min.val_i64,
 * max.val_i64]`.
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @param[out]    out  Output gene receiving the generated integer value.
 * @param[in]     min  Lower bound gene specification.
 * @param[in]     max  Upper bound gene specification.
 */
void gene_prng_i64(size_t *seed, gene_t *out, gene_t min, gene_t max) {
  out->val_i64 = prng_range_i64(seed, min.val_i64, max.val_i64);
}

/**
 * @brief Generates an unsigned 64-bit integer gene value within `[min.val_u64,
 * max.val_u64]`.
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @param[out]    out  Output gene receiving the generated unsigned integer
 *                     value.
 * @param[in]     min  Lower bound gene specification.
 * @param[in]     max  Upper bound gene specification.
 */
void gene_prng_u64(size_t *seed, gene_t *out, gene_t min, gene_t max) {
  out->val_u64 = prng_range_u64(seed, min.val_u64, max.val_u64);
}

/**
 * @brief Generates a floating-point (`double`) gene value within `[min.val_d,
 * max.val_d]`.
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @param[out]    out  Output gene receiving the generated `double` value.
 * @param[in]     min  Lower bound gene specification.
 * @param[in]     max  Upper bound gene specification.
 */
void gene_prng_d(size_t *seed, gene_t *out, gene_t min, gene_t max) {
  out->val_d = prng_range_d(seed, min.val_d, max.val_d);
}

/**
 * @brief Resolves the default PRNG gene generator function for a given gene
 * type.
 * @param[in] type Gene type identifier (`gene_type_t`).
 * @return Generator callback pointer if `type` matches an entry in
 *         `PRNG_TYPE_DEFINITION_PARAM`, or `NULL` otherwise.
 */
prng_gene_f prng_dispatch_default(gene_type_t type) {
  switch (type) {
#define X(id, t, prefix, fmt) \
  case id:                    \
    return gene_prng_##prefix;
    PRNG_TYPE_DEFINITION_PARAM
#undef X
    default:
      return NULL;
  }
}

/**
 * @brief Initializes a single gene according to its specification and
 * dispatcher callback.
 * @param[in,out] seed            Pointer to the mutable PRNG state.
 * @param[in]     specs           Pointer to gene specification (`type`, `min`,
 *                                `max`, `step`).
 * @param[in]     prng_dispatcher Dispatcher function resolving a generator for
 *                                `specs->type`.
 * @param[out]    out             Pointer to the gene to initialize.
 * @return `0` on success, or `1` if any pointer argument is `NULL` or no
 *         generator is resolved for `specs->type`.
 */
int gene_init(size_t *seed, gene_specs_t *specs,
              prng_dispatcher_f prng_dispatcher, gene_t *out) {
  if (seed == NULL || specs == NULL || prng_dispatcher == NULL || out == NULL) {
    return 1;
  }
  prng_gene_f prng_gene_func = prng_dispatcher(specs->type);
  if (prng_gene_func == NULL) {
    return 1;
  }
  prng_gene_func(seed, out, specs->min, specs->max);
  return 0;
}

/**
 * @brief Prints a single gene value to `stdout` using its type-specific format
 * specifier.
 * @details Prints `?` if `specs` is `NULL` or `specs->type` does not match a
 *          known type.
 *
 * @param[in] gene  Gene value union to print.
 * @param[in] specs Pointer to gene specification providing the active union
 *                  member type.
 */
void gene_print(const gene_t gene, const gene_specs_t *specs) {
  if (specs == NULL) {
    printf("?");
    return;
  }

  switch (specs->type) {
#define X(id, type, prefix, format)    \
  case id:                             \
    printf(format, gene.val_##prefix); \
    break;
    PRNG_TYPE_DEFINITION_PARAM
#undef X
    default:
      printf("?");
      break;
  }
}

/**
 * @brief Converts a gene value of the given type to `double`.
 * @param[in] gene Gene value union to convert.
 * @param[in] type Active type tag of `gene`.
 * @return Converted `double` value, or `0.0` if `type` is unrecognized.
 */
double gene_to_double(gene_t gene, gene_type_t type) {
  switch (type) {
#define X(id, type, prefix, format) \
  case id:                          \
    return (double)gene.val_##prefix;
    PRNG_TYPE_DEFINITION_PARAM
#undef X
    default:
      return 0.0;
  }
}

/**
 * @brief Helper macro comparing value and `min`/`max`/`step` fields for
 * exact-equality gene types.
 */
#define GENE_X_IS_EQUAL(prefix, aa, specs_a, bb, specs_b)           \
  ((aa).val_##prefix == (bb).val_##prefix &&                         \
   ((specs_a)->min.val_##prefix == (specs_b)->min.val_##prefix) && \
   ((specs_a)->max.val_##prefix == (specs_b)->max.val_##prefix) && \
   ((specs_a)->step.val_##prefix == (specs_b)->step.val_##prefix))

/**
 * @brief Checks equality of two boolean genes and their `min`/`max`/`step`
 * specifications.
 * @param[in] aa      First boolean gene.
 * @param[in] specs_a Specification of the first gene (must be non-`NULL`).
 * @param[in] bb      Second boolean gene.
 * @param[in] specs_b Specification of the second gene (must be non-`NULL`).
 * @return `true` if value and specification fields match, `false` otherwise.
 */
bool gene_b_is_equal(gene_t aa, gene_specs_t *specs_a, gene_t bb,
                     gene_specs_t *specs_b) {
  return GENE_X_IS_EQUAL(b, aa, specs_a, bb, specs_b);
}

/**
 * @brief Checks equality of two unsigned 64-bit integer genes and their
 * specifications.
 * @param[in] a       First unsigned gene.
 * @param[in] specs_a Specification of the first gene (must be non-`NULL`).
 * @param[in] b       Second unsigned gene.
 * @param[in] specs_b Specification of the second gene (must be non-`NULL`).
 * @return `true` if value and specification fields match, `false` otherwise.
 */
static inline bool gene_u64_is_equal(gene_t a, gene_specs_t *specs_a, gene_t b,
                                     gene_specs_t *specs_b) {
  return GENE_X_IS_EQUAL(u64, a, specs_a, b, specs_b);
}

/**
 * @brief Checks equality of two signed 64-bit integer genes and their
 * specifications.
 * @param[in] a       First signed integer gene.
 * @param[in] specs_a Specification of the first gene (must be non-`NULL`).
 * @param[in] b       Second signed integer gene.
 * @param[in] specs_b Specification of the second gene (must be non-`NULL`).
 * @return `true` if value and specification fields match, `false` otherwise.
 */
static inline bool gene_i64_is_equal(gene_t a, gene_specs_t *specs_a, gene_t b,
                                     gene_specs_t *specs_b) {
  return GENE_X_IS_EQUAL(i64, a, specs_a, b, specs_b);
}

/**
 * @brief Checks equality of two `double` genes and their specifications within
 * `GENE_EPSILON`.
 * @param[in] a       First double gene.
 * @param[in] specs_a Specification of the first gene (must be non-`NULL`).
 * @param[in] b       Second double gene.
 * @param[in] specs_b Specification of the second gene (must be non-`NULL`).
 * @return `true` if value and `min`/`max`/`step` differences are at most
 *         `GENE_EPSILON`, `false` otherwise.
 */
static inline bool gene_d_is_equal(gene_t a, gene_specs_t *specs_a, gene_t b,
                                   gene_specs_t *specs_b) {
  bool values_equal = (fabs(a.val_d - b.val_d) <= GENE_EPSILON);
  bool specs_equal =
      ((fabs(specs_a->min.val_d - specs_b->min.val_d) <= GENE_EPSILON) &&
       (fabs(specs_a->max.val_d - specs_b->max.val_d) <= GENE_EPSILON) &&
       (fabs(specs_a->step.val_d - specs_b->step.val_d) <= GENE_EPSILON));

  return values_equal && specs_equal;
}

/**
 * @brief Compares two genes and their specifications for equality according to
 * their type.
 * @param[in] a       First gene value.
 * @param[in] specs_a Specification of the first gene.
 * @param[in] b       Second gene value.
 * @param[in] specs_b Specification of the second gene.
 * @return `true` if both specifications are non-`NULL`, share the same `type`,
 *         and match in value and specification fields; `false` otherwise.
 */
bool gene_is_equal(gene_t a, gene_specs_t *specs_a, gene_t b,
                   gene_specs_t *specs_b) {
  if (specs_a == NULL || specs_b == NULL || specs_a->type != specs_b->type) {
    return false;
  }
  switch (specs_a->type) {
#define X(id, type, prefix, format) \
  case id:                          \
    return gene_##prefix##_is_equal(a, specs_a, b, specs_b);
    PRNG_TYPE_DEFINITION_PARAM
#undef X
    default:
      return false;
  }
}

/**
 * @brief Swaps two `gene_t` values in place.
 * @param[in,out] a Pointer to the first gene value (must be non-`NULL`).
 * @param[in,out] b Pointer to the second gene value (must be non-`NULL`).
 */
void gene_swap(gene_t *a, gene_t *b) {
  gene_t tmp = *a;
  *a = *b;
  *b = tmp;
}
/** @} */