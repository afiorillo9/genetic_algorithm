/**
 * @file prng.h
 * @brief Interface for the SplitMix64 pseudo‑random number generator (PRNG) subsystem.
 *
 * This header declares the public API used throughout the Genetic Algorithm
 * engine. It provides:
 *   - An X‑macro defining the primitive types supported by the PRNG.
 *   - An enumeration (`prng_type_t`) for those types.
 *   - A `prng_seed_t` opaque seed type.
 *   - Function pointer typedefs for raw and ranged generators.
 *   - Concrete functions for raw value generation, bounded range generation,
 *     Gaussian helpers, and seed creation.
 *
 * The implementation resides in `src/prng.c` and follows the SplitMix64
 * algorithm, which offers a fast, high‑quality 64‑bit PRNG.
 *
 * @defgroup prng PRNG Subsystem
 * @brief SplitMix64 based PRNG and utility helpers.
 * @{
 */

#ifndef PRNG_H__
#define PRNG_H__

#include <stdbool.h>
#include <stdint.h>
#include <stddef.h>
#include <math.h>

/**
 * @brief X‑macro enumerating all primitive types supported by the PRNG.
 *
 * The macro expands to a list of `X(id, c_type, prefix, format)` entries used
 * to generate the `prng_type_t` enum, the function‑pointer typedefs, and any
 * formatting utilities.
 */
#define PRNG_TYPE_DEFINITION_PARAM \
  X(TYPE_BOOL,   bool,    b,   "%d") \
  X(TYPE_INT,    int64_t, i64, "%ld") \
  X(TYPE_UINT,   uint64_t,u64, "%lu") \
  X(TYPE_DOUBLE, double,  d,   "%f")

/**
 * @brief Enumeration of supported primitive value types.
 */
typedef enum prng_type_t {
#define X(id, type, prefix, format) id,
    PRNG_TYPE_DEFINITION_PARAM
#undef X
    TYPE_COUNT /**< Total number of supported primitive types. */
} prng_type_t;

/**
 * @brief Opaque seed type for the PRNG.
 *
 * The seed is a `size_t` value that is mutated by each PRNG call.
 */
typedef size_t prng_seed_t;

/* -------------------------------------------------------------------------- */
/* Function pointer typedefs for raw primitive generators. */
/* -------------------------------------------------------------------------- */
#define X(id, type, prefix, format) typedef type (*prng_##prefix##_f)(prng_seed_t* seed);
PRNG_TYPE_DEFINITION_PARAM
#undef X

/* -------------------------------------------------------------------------- */
/* Function pointer typedefs for bounded range generators. */
/* -------------------------------------------------------------------------- */
#define X(id, type, prefix, format) typedef type (*prng_range_##prefix##_f)(prng_seed_t* seed, type min, type max);
PRNG_TYPE_DEFINITION_PARAM
#undef X

/**
 * @brief Advances the PRNG state using SplitMix64 and returns a raw 64‑bit value.
 *
 * @param[in,out] seed Pointer to the mutable PRNG seed. If `NULL`, the function
 *                     returns `UINT64_MAX`.
 * @return A 64‑bit pseudo‑random number.
 */
uint64_t prng_split_mix_64(prng_seed_t* seed);

/** @name Primitive generators */
/** @{ */
/**
 * @brief Generate a pseudo‑random boolean value.
 *
 * @param[in,out] seed PRNG seed.
 * @return `true` or `false` derived from the least‑significant bit.
 */
bool prng_next_b(prng_seed_t* seed);

/**
 * @brief Generate a pseudo‑random signed 64‑bit integer.
 *
 * @param[in,out] seed PRNG seed.
 * @return Random `int64_t` value.
 */
int64_t prng_next_i64(prng_seed_t* seed);

/**
 * @brief Generate a pseudo‑random unsigned 64‑bit integer.
 *
 * @param[in,out] seed PRNG seed.
 * @return Random `uint64_t` value.
 */
uint64_t prng_next_u64(prng_seed_t* seed);

/**
 * @brief Generate a pseudo‑random double in the closed interval `[0.0, 1.0]`.
 *
 * @param[in,out] seed PRNG seed.
 * @return Normalised `double` value.
 */
double prng_next_d(prng_seed_t* seed);
/** @} */

/**
 * @brief Generate a standard normal (`N(0,1)`) random variable using the
 *        Box‑Muller transform.
 *
 * @param[in,out] seed PRNG seed.
 * @return Normally distributed `double` with mean 0 and variance 1.
 */
double prng_next_gaussian_std(prng_seed_t* seed);

/** @name Bounded range generators */
/** @{ */
/**
 * @brief Generate a signed 64‑bit integer bounded to `[min, max]` (inclusive).
 *
 * The function automatically swaps `min` and `max` if they are provided in the
 * wrong order. If the computed span overflows, the raw 64‑bit value is returned.
 *
 * @param[in,out] seed PRNG seed.
 * @param[in] min   Lower bound (inclusive).
 * @param[in] max   Upper bound (inclusive).
 * @return Random `int64_t` within the requested range.
 */
int64_t prng_range_i64(prng_seed_t* seed, int64_t min, int64_t max);

/**
 * @brief Generate an unsigned 64‑bit integer bounded to `[min, max]` (inclusive).
 *
 * @param[in,out] seed PRNG seed.
 * @param[in] min   Lower bound (inclusive).
 * @param[in] max   Upper bound (inclusive).
 * @return Random `uint64_t` within the requested range.
 */
uint64_t prng_range_u64(prng_seed_t* seed, uint64_t min, uint64_t max);

/**
 * @brief Generate a double bounded to `[min, max]`.
 *
 * @param[in,out] seed PRNG seed.
 * @param[in] min   Lower bound.
 * @param[in] max   Upper bound.
 * @return Random `double` within the inclusive interval.
 */
double prng_range_d(prng_seed_t* seed, double min, double max);
/** @} */

/**
 * @brief Produce a Gaussian random number clipped to a two‑sigma interval.
 *
 * This internal helper is used by @ref prng_gaussian_range. When `strict_bell`
 * is true the function retries until the value falls inside `[mean‑2σ, mean+2σ]`.
 * Otherwise the result is clamped.
 *
 * @param[in,out] seed   PRNG seed.
 * @param[in] mean       Desired mean of the distribution.
 * @param[in] sigma      Standard deviation (must be non‑negative).
 * @param[in] strict_bell If true the function loops until a value lies within
 *                         the two‑sigma band.
 * @return A Gaussian‑distributed value satisfying the chosen policy.
 */
/* Note: Defined in prng.c as a static helper; prototype not exposed here. */

/**
 * @brief Generate a Gaussian random number constrained to `[min, max]`.
 *
 * The function computes a mean at the centre of the interval and a standard
 * deviation equal to a quarter of the interval width, then draws from a normal
 * distribution clipped to two sigma.
 *
 * @param[in,out] seed PRNG seed.
 * @param[in] min   Lower bound of the target range.
 * @param[in] max   Upper bound of the target range.
 * @return Random `double` inside the specified interval.
 */
double prng_gaussian_range(prng_seed_t* seed, double min, double max);

/**
 * @brief Create a reasonably unpredictable seed based on time, PID and stack
 * address.
 *
 * @return A `prng_seed_t` suitable for initialising the PRNG.
 */
prng_seed_t prng_random_seed(void);

/** @} */ // end of prng group

#endif // PRNG_H__
