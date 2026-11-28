/**
 * @file prng.c
 * @brief Pseudo-Random Number Generator (PRNG) Subsystem Implementation.
 * @details Implements the SplitMix64 algorithm and state-advancing primitive
 *          and range-bounded generation functions for booleans, integers, and
 * doubles.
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
 * - SplitMix64 fast PRNG core with automatic state advancement.
 * - Safe primitive and bounded range extraction wrappers.
 *
 * @note The seed state is modified in place via pointer passing on every call,
 *       ensuring unique sequences across parallel or successive operations.
 */

#include "prng.h"

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <time.h>
#include <unistd.h>

/**
 * @brief Advances the seed state using the SplitMix64 algorithm and returns a
 * 64-bit pseudo-random value.
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @return A scrambled 64-bit unsigned integer, or `UINT64_MAX` if `seed` is
 * `NULL`.
 */
uint64_t prng_split_mix_64(prng_seed_t* seed) {
  if (seed == NULL) return UINT64_MAX;
  // Textbook SplitMix64 state advancement using the golden ratio constant
  uint64_t z = (*seed += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

/**
 * @brief Generates a pseudo-random boolean value (`false` or `true`).
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @return Least significant bit of `prng_split_mix_64(seed)` cast to `bool`.
 */
bool prng_next_b(prng_seed_t* seed) {
  return (bool)(prng_split_mix_64(seed) & 1ULL);
}

/**
 * @brief Generates a pseudo-random 64-bit signed integer across the full
 * `int64_t` range.
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @return Pseudo-random `int64_t` value derived from `prng_split_mix_64(seed)`.
 */
int64_t prng_next_i64(prng_seed_t* seed) {
  return (int64_t)prng_split_mix_64(seed);
}

/**
 * @brief Generates a pseudo-random 64-bit unsigned integer across the full
 * `uint64_t` range.
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @return Pseudo-random `uint64_t` value from `prng_split_mix_64(seed)`.
 */
uint64_t prng_next_u64(prng_seed_t* seed) { return prng_split_mix_64(seed); }

/**
 * @brief Generates a pseudo-random floating-point number normalized in
 * `[0.0, 1.0]`.
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @return Normalized `double` value obtained by dividing SplitMix64 output by
 * `UINT64_MAX`.
 */
double prng_next_d(prng_seed_t* seed) {
  return (double)prng_split_mix_64(seed) / (double)UINT64_MAX;
}

/**
 * @brief Generates a bounded pseudo-random 64-bit signed integer in `[min,
 * max]`.
 * @details Swaps `min` and `max` automatically if `min > max`. Returns `min` if
 * the computed span overflows or is non-positive.
 *
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @param[in]     min  Lower bound of the target range.
 * @param[in]     max  Upper bound of the target range.
 * @return Pseudo-random `int64_t` value within `[min, max]`.
 */
int64_t prng_range_i64(prng_seed_t* seed, int64_t min, int64_t max) {
  int64_t val = (int64_t)prng_split_mix_64(seed);
  if (min > max) {
    int64_t tmp = min; min = max; max = tmp;
  }
  /* Calcola range in uint64_t per evitare overflow. */
  uint64_t range_u = (uint64_t)max - (uint64_t)min + 1U;
  if (range_u == 0) {
    /* Full 64-bit span: ritorna il valore raw. */
    return val;
  }
  uint64_t res = (uint64_t)val % range_u;
  return (int64_t)(res + (uint64_t)min);
}


/**
 * @brief Generates a bounded pseudo-random 64-bit unsigned integer in `[min,
 * max]`.
 * @details Swaps `min` and `max` automatically if `min > max`. When `max - min
 * + 1` wraps to `0` (full 64-bit span), returns the raw 64-bit value directly.
 *
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @param[in]     min  Lower bound of the target range.
 * @param[in]     max  Upper bound of the target range.
 * @return Pseudo-random `uint64_t` value within `[min, max]`.
 */
uint64_t prng_range_u64(prng_seed_t* seed, uint64_t min, uint64_t max) {
  uint64_t val = prng_split_mix_64(seed);
  if (min > max) {
    uint64_t tmp = min;
    min = max;
    max = tmp;
  }
  uint64_t range = max - min + 1;
  return (range == 0) ? val : (val % range) + min;
}

/**
 * @brief Generates a bounded pseudo-random `double` value in `[min, max]`.
 * @details Swaps `min` and `max` automatically if `min > max`, then scales a
 * normalized `[0.0, 1.0]` sample into `[min, max]`.
 *
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @param[in]     min  Lower bound of the target range.
 * @param[in]     max  Upper bound of the target range.
 * @return Pseudo-random `double` value within `[min, max]`.
 */
double prng_range_d(prng_seed_t* seed, double min, double max) {
  if (min > max) {
    double tmp = min;
    min = max;
    max = tmp;
  }
  double range = max - min;
  double norm = (double)prng_split_mix_64(seed) / (double)UINT64_MAX;
  return range * norm + min;
}

#ifndef GA_PI
#define GA_PI 3.14159265358979323846
#endif

double prng_next_gaussian_std(prng_seed_t* seed) {
  double u1 = prng_range_d(seed, 0.0, 1.0);
  double u2 = prng_range_d(seed, 0.0, 1.0);

  double mag = sqrt(-2.0 * log(u1));
  double z0 = mag * cos(2.0 * GA_PI * u2);
  return z0;
}

static double prng_gaussian_2sigma(prng_seed_t* seed, double mean, double sigma,
                            bool strict_bell) {
  if (sigma <= 0.0) {
    return mean;
  }

  double low = mean - 2.0 * sigma;
  double high = mean + 2.0 * sigma;

  if (strict_bell) {
    for (;;) {
      double z = prng_next_gaussian_std(seed);
      double x = mean + sigma * z;
      if (x >= low && x <= high) {
        return x;
      }
    }
  } else {
    double z = prng_next_gaussian_std(seed);
    double x = mean + sigma * z;
    if (x < low) return low;
    if (x > high) return high;
    return x;
  }
}

double prng_gaussian_range(prng_seed_t* seed, double min, double max) {
  if (seed == NULL) {
    return min;
  }
  if (max <= min) {
    return min;
  }

  double mean = 0.5 * (min + max);
  double sigma = (max - min) / 4.0;

  return prng_gaussian_2sigma(seed, mean, sigma, true);
}

prng_seed_t prng_random_seed(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  size_t seed = (size_t)ts.tv_nsec;
  seed ^= (size_t)ts.tv_sec << 32;
  seed ^= (size_t)getpid();
  seed ^= (size_t)(uintptr_t)&ts;
  return seed;
}
/** @} */