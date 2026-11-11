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
 * @last_modified 2026-11-11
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

/**
 * @brief X-Macro definition table for polymorphic gene types.
 * @details Parameters: (ID, C Type, Union Field Suffix, Format Specifier)
 */
#define GENE_DEFINITION_PARAM               \
    X(GENE_BOOL,   bool,     b, "%d")       \
    X(GENE_INT,    int64_t,  i, "%ld")      \
    X(GENE_UINT,   uint64_t, u, "%zu")     \
    X(GENE_DOUBLE, double,   d, "%f")

/**
 * @enum gene_type_t
 * @brief Enumeration of supported gene data types generated via X-Macros.
 */
typedef enum gene_type_t {
    #define X(id, type, prefix, format) id,
    GENE_DEFINITION_PARAM
    #undef X
    GENE_TYPE_COUNT
} gene_type_t;

/**
 * @union gene_t
 * @brief Polymorphic container union for gene allele values.
 */
typedef union gene_t {
    #define X(id, type, prefix, format) type val_##prefix;
    GENE_DEFINITION_PARAM
    #undef X
} gene_t;

/**
 * @struct gene_specs_t
 * @brief Configuration specifications and boundaries for a gene type.
 */
typedef struct gene_specs_t {
    gene_type_t type;
    gene_t min;
    gene_t max; 
    gene_t step;
} gene_specs_t;

/* --- PRNG Pipeline Interfaces --- */

typedef void (*prng_gene_f)(size_t *seed, gene_t *out, gene_t min, gene_t max);
typedef prng_gene_f (*prng_dispatcher_f)(gene_type_t type);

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
prng_gene_f prng_dispatch_default(gene_type_t type);

/* --- Utility Functions --- */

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
double gene_to_double(gene_t gene, gene_type_t type);

#endif // GENE_H