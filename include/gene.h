/**
 * @file gene.h
 * @brief Definition of polymorphic gene types and pseudo-random number generator (PRNG) interfaces.
 *
 * @details This header file provides a flexible mechanism to handle polymorphic "genes"
 * (boolean, signed integers, unsigned integers, and floating-point doubles) used typically 
 * in genetic algorithms or evolutionary simulations. It leverages X-Macros to automatically 
 * generate synchronized enums, data structures, and formatting definitions, ensuring type safety 
 * and minimizing boilerplate code.
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 * 
 * --- HISTORY ---
 * @version 0.1.0
 * @date 2026-11-08
 *
 * @last_modified 2026-11-09
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Polymorphic Gene Representation: Unified container (union) for multiple primitive types.
 * - X-Macro Architecture: Centralized definition table for easy type expansion and formatting.
 * - PRNG Function Pipeline: Targeted pseudo-random distribution strategies per primitive type.
 * - Boundary Enforcements: Specifications to hold range constraints (min, max, step) for simulation parameters.
 */

#ifndef __GENE_H__ 
#define __GENE_H__ 

#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>

#define GENE_DEFINITION_PARAM           \
    X(GENE_BOOL, bool, b, "%d")         \
    X(GENE_INT, int64_t , i, "%ld")     \
    X(GENE_UINT, uint64_t, u, "%zu")    \
    X(GENE_DOUBLE, double, d, "%f")  

typedef enum GENE_TYPE  {
    #define X(id, type, prefix, format) id,
    GENE_DEFINITION_PARAM
    #undef X
    GENE_TYPE_COUNT
} GENE_TYPE;

typedef union gene_t{
    #define X(id, type, prefix, format) type next_##prefix;
    GENE_DEFINITION_PARAM
    #undef X
} gene_t;

typedef struct gene_specs_t {
    GENE_TYPE type;
    gene_t min;
    gene_t max; 
    gene_t step;
    // add pointer to prng function
} gene_specs_t;

typedef void (*prng_f)(size_t *seed, gene_t *out, gene_t min, gene_t max);
typedef prng_f prng_family_f(GENE_TYPE type);

typedef struct prng_env_t{
    size_t seed;
    prng_f prng;
} prng_env_t;

void prng_b(size_t *seed, gene_t *out, gene_t min, gene_t max);
void prng_i(size_t *seed, gene_t *out, gene_t min, gene_t max);
void prng_u(size_t *seed, gene_t *out, gene_t min, gene_t max);
void prng_d(size_t *seed, gene_t *out, gene_t min, gene_t max);
prng_f prng_family_default(GENE_TYPE type);

int gene_init(size_t *seed, gene_specs_t *specs, prng_family_f prng_family, gene_t *out);
void print_gene(const gene_t gene, gene_specs_t* spec);
double gene_to_double(gene_t gene, GENE_TYPE type);

#endif // __GENE_H__
