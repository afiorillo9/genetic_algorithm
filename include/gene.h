/**
 * @file gene.h
 * @brief Definition of polymorphic gene types, specifications, and PRNG
 * interfaces.
 * @details Provides a flexible mechanism to handle polymorphic genes (boolean,
 *          signed integers, unsigned integers, and double-precision
 * floating-point) using X-Macros to ensure type safety, eliminate boilerplate
 * code, and maintain strict naming consistency.
 *
 * @defgroup gene Polymorphic Genes
 * @brief Gene generation, dispatch resolution, conversion, equality comparison,
 * and formatting.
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
 * @last_modified 2026-11-19
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Polymorphic Gene Representation: Unified container (`union`) for multiple
 * primitive types.
 * - X-Macro Architecture: Centralized definition table for type expansion and
 * safe formatting.
 * - Type-Safe PRNG Pipeline: Targeted pseudo-random distribution strategies per
 * primitive type.
 * - Boundary Enforcement: Specifications holding range constraints (`min`,
 * `max`, `step`) for genes.
 */

#ifndef GENE_H
#define GENE_H

#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>

#include "prng.h"

/**
 * @brief Numerical tolerance used when comparing `double` genes and
 * specifications for equality.
 */
#define GENE_EPSILON 1e-6

/**
 * @union gene_t
 * @brief Polymorphic container union holding a single gene allele value.
 *
 * Expands via `TYPE_DEFINITION_PARAM` into members `val_b`, `val_i`, `val_u`,
 * and `val_d`.
 */
typedef union gene_t {
#define X(id, type, prefix, format) type val_##prefix;
  TYPE_DEFINITION_PARAM
#undef X
} gene_t;

/**
 * @struct gene_specs_t
 * @brief Configuration specifications and boundaries for a gene position.
 */
typedef struct gene_specs_t {
  type_t type; /**< Primitive type tag (`TYPE_BOOL`, `TYPE_INT`, `TYPE_UINT`,
                  `TYPE_DOUBLE`). */
  gene_t min;  /**< Lower bound allele value (inclusive). */
  gene_t max;  /**< Upper bound allele value (inclusive). */
  gene_t step; /**< Step or granularity value associated with the gene
                  specification. */
} gene_specs_t;

#define GENE_BOOL \
  { .type = TYPE_BOOL, .min.val_b = 0, .max.val_b = 1, .step.val_b = 1 }
#define GENE_INT(_min, _max)                                    \
  {                                                             \
    .type = TYPE_INT, .min.val_i = (_min), .max.val_i = (_max), \
    .step.val_i = 1                                             \
  }
#define GENE_UINT(_min, _max)                                    \
  {                                                              \
    .type = TYPE_UINT, .min.val_u = (_min), .max.val_u = (_max), \
    .step.val_u = 1                                              \
  }
#define GENE_DOUBLE(_min, _max)                                    \
  {                                                                \
    .type = TYPE_DOUBLE, .min.val_d = (_min), .max.val_d = (_max), \
    .step.val_d = GENE_EPSILON                                     \
  }

/**
 * @typedef prng_gene_f
 * @brief Function pointer type for generating a gene allele within `[min, max]`
 * from a mutable seed.
 */
typedef void (*prng_gene_f)(size_t *seed, gene_t *out, gene_t min, gene_t max);

/**
 * @typedef prng_dispatcher_f
 * @brief Function pointer type resolving a gene generator callback
 * (`prng_gene_f`) for a given `type_t`.
 */
typedef prng_gene_f (*prng_dispatcher_f)(type_t type);

/* --- Specialized PRNG Generator Functions --- */

/**
 * @brief Generates a boolean gene value within `[min.val_b, max.val_b]`.
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @param[out]    out  Output gene receiving the generated boolean value.
 * @param[in]     min  Lower bound specification.
 * @param[in]     max  Upper bound specification.
 */
void gene_prng_bool(size_t *seed, gene_t *out, gene_t min, gene_t max);

/**
 * @brief Generates a signed 64-bit integer gene value within `[min.val_i,
 * max.val_i]`.
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @param[out]    out  Output gene receiving the generated signed integer value.
 * @param[in]     min  Lower bound specification.
 * @param[in]     max  Upper bound specification.
 */
void gene_prng_int64(size_t *seed, gene_t *out, gene_t min, gene_t max);

/**
 * @brief Generates an unsigned 64-bit integer gene value within `[min.val_u,
 * max.val_u]`.
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @param[out]    out  Output gene receiving the generated unsigned integer
 * value.
 * @param[in]     min  Lower bound specification.
 * @param[in]     max  Upper bound specification.
 */
void gene_prng_uint64(size_t *seed, gene_t *out, gene_t min, gene_t max);

/**
 * @brief Generates a floating-point (`double`) gene value within `[min.val_d,
 * max.val_d]`.
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @param[out]    out  Output gene receiving the generated double value.
 * @param[in]     min  Lower bound specification.
 * @param[in]     max  Upper bound specification.
 */
void gene_prng_double(size_t *seed, gene_t *out, gene_t min, gene_t max);

/**
 * @brief Resolves the default PRNG gene generator for a given gene type.
 * @param[in] type Gene type identifier (`type_t`).
 * @return Generator callback pointer, or `NULL` if `type` is out of range.
 */
prng_gene_f prng_dispatch_default(type_t type);

/* --- Utility Functions --- */

/**
 * @brief Initializes a gene allele within its boundaries using
 * `prng_dispatcher`.
 * @param[in,out] seed            Pointer to the mutable PRNG state.
 * @param[in]     specs           Pointer to gene specification (`type`, `min`,
 * `max`, `step`).
 * @param[in]     prng_dispatcher Dispatcher resolving the generator function
 * for `specs->type`.
 * @param[out]    out             Pointer to the gene allele to initialize.
 * @return `0` on success, or `1` if any input is invalid or no generator is
 * found.
 */
int gene_init(size_t *seed, gene_specs_t *specs,
              prng_dispatcher_f prng_dispatcher, gene_t *out);

/**
 * @brief Prints a gene value to `stdout` using the format specifier for
 * `specs->type`.
 * @param[in] gene  Gene allele value to print.
 * @param[in] specs Pointer to gene specification defining the active type.
 */
void gene_print(const gene_t gene, const gene_specs_t *specs);

/**
 * @brief Converts a gene allele value of the specified `type` to `double`.
 * @param[in] gene Gene allele value to convert.
 * @param[in] type Type tag identifying the active member of `gene`.
 * @return Converted `double` value, or `0.0` if `type` is unrecognized.
 */
double gene_to_double(gene_t gene, type_t type);

/**
 * @brief Compares two gene alleles and their specifications for equality.
 * @param[in] a       First gene allele.
 * @param[in] specs_a Specification of the first gene.
 * @param[in] b       Second gene allele.
 * @param[in] specs_b Specification of the second gene.
 * @return `true` if both specifications are non-`NULL`, have identical `type`,
 * and match in value and bounds; `false` otherwise.
 */
bool gene_is_equal(gene_t a, gene_specs_t *specs_a, gene_t b,
                   gene_specs_t *specs_b);

/** @} */

void gene_swap(gene_t *a, gene_t *b);

#endif  // GENE_H