/**
 * @file prng.h
 * @brief Pseudo-Random Number Generator (PRNG) Subsystem Interface.
 * @details Provides the SplitMix64 algorithm interface, universal primitive
 * type definitions via X-macros, function pointer types for raw and
 * range-bounded generators, and declarations for boolean, signed/unsigned
 * 64-bit integer, and double-precision floating-point random generation.
 *
 * @defgroup prng PRNG Subsystem
 * @brief SplitMix64-based pseudo-random number generation primitives and
 * bounded range helpers.
 * @{
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.1.0
 * @date 2026-11-08
 * @last_modified 2026-11-19
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - SplitMix64 state advancement for pseudo-random number generation.
 * - Primitive generators: `prng_next_bool`, `prng_next_int64`,
 * `prng_next_uint64`, `prng_next_double`.
 * - Bounded range generators: `prng_range_int64`, `prng_range_uint64`,
 * `prng_range_double`.
 * - X-macro driven `type_t` enumeration and generator function pointer
 * typedefs.
 *
 * @note All extraction functions advance the seed state via pointer passing,
 *       ensuring no undesired deterministic cycles occur during mutations or
 * initializations.
 */

#ifndef PRNG_H__
#define PRNG_H__

#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>

/**
 * @brief Universal X-Macro defining all primitive types supported
 *        by PRNG dispatchers, type variants, and formatters.
 *
 * Format: `X(enum_id, c_type, prefix, format_string)`
 */
#define PRNG_TYPE_DEFINITION_PARAM      \
  X(TYPE_BOOL, bool, b, "%d")      \
  X(TYPE_INT, int64_t, i64, "%ld")   \
  X(TYPE_UINT, uint64_t, u64, "%lu") \
  X(TYPE_DOUBLE, double, d, "%f")

/**
 * @brief Supported primitive value types across genes and PRNG helpers.
 */
typedef enum prng_type_t {
#define X(id, type, prefix, format) id,
  PRNG_TYPE_DEFINITION_PARAM
#undef X
      TYPE_COUNT, /**< Total number of supported primitive types. */
} prng_type_t;

typedef size_t prng_seed_t;

/**
 * @typedef prng_b_f
 * @brief Function pointer type for generating a raw `bool` value from a mutable
 * seed.
 */
/**
 * @typedef prng_i64_f
 * @brief Function pointer type for generating a raw `int64_t` value from a
 * mutable seed.
 */
/**
 * @typedef prng_u64_f
 * @brief Function pointer type for generating a raw `uint64_t` value from a
 * mutable seed.
 */
/**
 * @typedef prng_d_f
 * @brief Function pointer type for generating a raw `double` value from a
 * mutable seed.
 */
#define X(id, type, prefix, format) \
  typedef type (*prng_##prefix##_f)(size_t * seed);
PRNG_TYPE_DEFINITION_PARAM
#undef X

/**
 * @typedef prng_range_b_f
 * @brief Function pointer type for generating a `bool` value within `[min,
 * max]`.
 */
/**
 * @typedef prng_range_i_f
 * @brief Function pointer type for generating an `int64_t` value within `[min,
 * max]`.
 */
/**
 * @typedef prng_range_u_f
 * @brief Function pointer type for generating a `uint64_t` value within `[min,
 * max]`.
 */
/**
 * @typedef prng_range_d_f
 * @brief Function pointer type for generating a `double` value within `[min,
 * max]`.
 */
#define X(id, type, prefix, format) \
  typedef type (*prng_range_##prefix##_f)(size_t * seed, type min, type max);
PRNG_TYPE_DEFINITION_PARAM
#undef X

/**
 * @brief Advances the seed state and extracts a raw 64-bit value using
 * SplitMix64.
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @return 64-bit pseudo-random value, or `UINT64_MAX` if `seed` is `NULL`.
 */
uint64_t prng_split_mix_64(prng_seed_t* seed);

/* --- Primitive Generators --- */

/**
 * @brief Generates a pseudo-random boolean value (`false` or `true`).
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @return Generated boolean value.
 */
bool prng_next_b(prng_seed_t* seed);

/**
 * @brief Generates a pseudo-random signed 64-bit integer.
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @return Generated `int64_t` value.
 */
int64_t prng_next_i64(prng_seed_t* seed);

/**
 * @brief Generates a pseudo-random unsigned 64-bit integer.
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @return Generated `uint64_t` value.
 */
uint64_t prng_next_u64(prng_seed_t* seed);

/**
 * @brief Generates a normalized pseudo-random `double` in `[0.0, 1.0]`.
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @return Generated `double` value.
 */
double prng_next_d(prng_seed_t* seed);

double prng_next_gaussian_std(prng_seed_t* seed_ptr);

/* --- Bounded Range Generators --- */

/**
 * @brief Generates a signed 64-bit integer bounded between `min` and `max`
 * (inclusive).
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @param[in]     min  Lower bound (inclusive).
 * @param[in]     max  Upper bound (inclusive).
 * @return Bounded `int64_t` value.
 */
int64_t prng_range_i64(prng_seed_t* seed, int64_t min, int64_t max);

/**
 * @brief Generates an unsigned 64-bit integer bounded between `min` and `max`
 * (inclusive).
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @param[in]     min  Lower bound (inclusive).
 * @param[in]     max  Upper bound (inclusive).
 * @return Bounded `uint64_t` value.
 */
uint64_t prng_range_u64(prng_seed_t* seed, uint64_t min, uint64_t max);

/**
 * @brief Generates a `double` bounded between `min` and `max`.
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @param[in]     min  Lower bound.
 * @param[in]     max  Upper bound.
 * @return Bounded `double` value.
 */
double prng_range_d(prng_seed_t* seed, double min, double max);

double prng_next_gaussian_std(prng_seed_t* seed);
double prng_gaussian_range(prng_seed_t* seed, double min, double max);

prng_seed_t prng_random_seed(void);
/** @} */

#endif  // PRNG_H__