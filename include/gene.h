/**
 * @file gene.h
 * @brief Definition of polymorphic gene types and PRNG interfaces.
 * @details Provides a flexible mechanism to handle polymorphic genes (boolean, 
 *          signed integers, unsigned integers, and double-precision floating-point) 
 *          using X-Macros to ensure type safety, eliminate boilerplate code, 
 *          and maintain strict naming consistency.
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.2.1
 * @date 2026-11-08
 * @last_modified 2026-11-17
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Polymorphic Gene Representation: Unified container (union) for multiple primitive types.
 * - X-Macro Architecture: Centralized definition table for type expansion and safe formatting.
 * - Type-Safe PRNG Pipeline: Targeted pseudo-random distribution strategies per primitive type.
 * - Boundary Enforcement: Specifications to hold range constraints (min, max, step) for chromosomes.
 */

#ifndef GENE_H
#define GENE_H

#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include "prng.h"


#define GENE_EPSILON 1e-6

/**
 * @union gene_t
 * @brief Polymorphic container union for gene allele values.
 */
typedef union gene_t {
    #define X(id, type, prefix, format) type val_##prefix;
    TYPE_DEFINITION_PARAM
    #undef X
} gene_t;

/**
 * @struct gene_specs_t
 * @brief Configuration specifications and boundaries for a gene type.
 */
typedef struct gene_specs_t {
    type_t type;
    gene_t min;
    gene_t max; 
    gene_t step;
} gene_specs_t;


typedef void (*prng_gene_f)(size_t *seed, gene_t *out, gene_t min, gene_t max);
typedef prng_gene_f (*prng_dispatcher_f)(type_t type);

/**
 * @struct prng_env_t
 * @brief Encapsulation environment for gene-level random generation.
 */
typedef struct prng_env_t {
    size_t *seed;
    prng_dispatcher_f prng_dispatcher;
} prng_env_t;

// Specialized PRNG generator functions per primitive type
void gene_prng_bool(size_t *seed, gene_t *out, gene_t min, gene_t max);
void gene_prng_int64(size_t *seed, gene_t *out, gene_t min, gene_t max);
void gene_prng_uint64(size_t *seed, gene_t *out, gene_t min, gene_t max);
void gene_prng_double(size_t *seed, gene_t *out, gene_t min, gene_t max);

/**
 * @brief Default dispatcher resolving gene types to their respective PRNG functions.
 */
prng_gene_f prng_dispatch_default(type_t type);

/* --- Utility functions --- */

/**
 * @brief Initializes a gene allele within its defined boundaries using the PRNG environment.
 */
int gene_init(size_t *seed, gene_specs_t *specs, prng_dispatcher_f prng_dispatcher, gene_t *out);

/**
 * @brief Prints a gene value formatted according to its specification type.
 */
void gene_print(const gene_t gene, const gene_specs_t *specs);

/**
 * @brief Converts any gene value to a normalized double-precision floating-point number.
 */
double gene_to_double(gene_t gene, type_t type);

bool gene_is_equal(gene_t a, gene_specs_t *specs_a, gene_t b, gene_specs_t *specs_b);

#endif // GENE_H