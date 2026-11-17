/**
 * @file prng.h
 * @brief Pseudo-Random Number Generator (PRNG) Subsystem.
 * @details Provides the SplitMix64 algorithm implementation and primitives
 *          for generating boolean, signed/unsigned 64-bit integer, and 
 *          double-precision floating-point values, both raw and range-bounded.
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.1.0
 * @date 2026-11-08
 * @last_modified 2026-11-11
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - SplitMix64 for state advancement of pseudo-random number generation.
 * - Primitive generators: prng_next_bool, prng_next_int64, prng_next_uint64, prng_next_double.
 * - Bounded range generators: prng_range_int64, prng_range_uint64, prng_range_double.
 *
 * @note All extraction functions advance the seed state via pointer passing,
 *       ensuring no undesired deterministic cycles occur during mutations or initializations.
 */

#ifndef __PRNG_H__
#define __PRNG_H__

#include <stdint.h>
#include <stdlib.h>
#include <stdbool.h>


/**
 * @brief Universal X-Macro defining all primitive types supported 
 *        by the PRNG dispatchers, type variants, and formatters.
 * 
 * Format: X(enum_filed, c_type, prefix, format_string)
 */
#define TYPE_DEFINITION_PARAM \
    X(TYPE_BOOL,   bool,     b, "%d")  \
    X(TYPE_INT,    int64_t,  i, "%ld") \
    X(TYPE_UINT,   uint64_t, u, "%zu") \
    X(TYPE_DOUBLE, double,   d, "%f")

typedef enum type_t {
#define X(id, type, prefix, format) id,
    TYPE_DEFINITION_PARAM
#undef X
    TYPE_COUNT,
} type_t;


#define X(id, type, prefix, format) \
typedef type (*prng_##prefix##_f)(size_t *seed);
    TYPE_DEFINITION_PARAM
#undef X

#define X(id, type, prefix, format) \
typedef type (*prng_range_##prefix##_f)(size_t *seed, type min, type max);
    TYPE_DEFINITION_PARAM
#undef X


/**
 * @brief Advances the seed state and extracts a 64-bit raw value using SplitMix64.
 * @param seed Pointer to the PRNG generator state.
 * @return 64-bit pseudo-random value.
 */
uint64_t prng_split_mix_64(size_t *seed);

/* --- Primitive Generators --- */

/**
 * @brief Generates a pseudo-random boolean value (true/false).
 * @param seed Pointer to the PRNG state.
 */
bool prng_next_bool(size_t *seed);

/**
 * @brief Generates a pseudo-random signed 64-bit integer.
 * @param seed Pointer to the PRNG state.
 */
int64_t prng_next_int64(size_t *seed);

/**
 * @brief Generates a pseudo-random unsigned 64-bit integer.
 * @param seed Pointer to the PRNG state.
 */
uint64_t prng_next_uint64(size_t *seed);

/**
 * @brief Generates a pseudo-random double within the range [0.0, 1.0).
 * @param seed Pointer to the PRNG state.
 */
double prng_next_double(size_t *seed);

/* --- Bounded Range Generators --- */

/**
 * @brief Generates a signed 64-bit integer bounded between min and max (inclusive).
 * @param seed Pointer to the PRNG state.
 * @param min Lower bound (inclusive).
 * @param max Upper bound (inclusive).
 */
int64_t prng_range_int64(size_t *seed, int64_t min, int64_t max);

/**
 * @brief Generates an unsigned 64-bit integer bounded between min and max (inclusive).
 * @param seed Pointer to the PRNG state.
 * @param min Lower bound (inclusive).
 * @param max Upper bound (inclusive).
 */
uint64_t prng_range_uint64(size_t *seed, uint64_t min, uint64_t max);

/**
 * @brief Generates a double bounded between min and max.
 * @param seed Pointer to the PRNG state.
 * @param min Lower bound.
 * @param max Upper bound.
 */
double prng_range_double(size_t *seed, double min, double max);

#endif // __PRNG_H__