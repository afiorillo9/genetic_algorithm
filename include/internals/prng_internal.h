/**
 * @file prng_internal.h
 * @brief Internal helper declarations for the PRNG subsystem.
 * @ingroup prng
 */

#ifndef PRNG_INTERNAL_H
#define PRNG_INTERNAL_H

#include "prng.h"

/**
 * @brief Produce a Gaussian random number clipped to a two-sigma interval.
 *
 * This internal helper is used by @ref prng_gaussian_range and exposed here for
 * white-box unit testing. When `strict_bell` is `true`, the function retries
 * until the value falls inside `[mean - 2*sigma, mean + 2*sigma]`; otherwise
 * the result is clamped.
 *
 * @param[in,out] seed        Pointer to the mutable PRNG seed.
 * @param[in]     mean        Desired mean of the distribution.
 * @param[in]     sigma       Standard deviation (must be non-negative; if
 *                            `<= 0.0`, returns `mean`).
 * @param[in]     strict_bell If `true`, loops until a sample lies within the
 *                            two-sigma band; if `false`, clamps to the band.
 * @return A Gaussian-distributed value satisfying the chosen policy.
 */
double prng_gaussian_2sigma(prng_seed_t* seed, double mean, double sigma, bool strict_bell);

#endif // PRNG_INTERNAL_H
