/**
 * @file prng.c
 * @brief Implementation of the SplitMix64 based pseudo-random number generator.
 * @ingroup prng
 */

#include "prng.h"

#include <stdbool.h>
#include <stdint.h>
#include <time.h>
#include <unistd.h>

/* Advance the PRNG state using the SplitMix64 algorithm. */
uint64_t prng_split_mix_64(prng_seed_t* seed) {
    if (seed == NULL) return UINT64_MAX;
    // SplitMix64 state advancement using the golden‑ratio constant.
    uint64_t z = (*seed += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

/* Generate a pseudo-random boolean. */
bool prng_next_b(prng_seed_t* seed) {
    return (bool)(prng_split_mix_64(seed) & 1ULL);
}

/* Generate a pseudo-random signed 64-bit integer covering the full int64_t
 * range. */
int64_t prng_next_i64(prng_seed_t* seed) {
    return (int64_t)prng_split_mix_64(seed);
}

/* Generate a pseudo-random unsigned 64-bit integer covering the full uint64_t
 * range. */
uint64_t prng_next_u64(prng_seed_t* seed) { return prng_split_mix_64(seed); }

/* Generate a pseudo-random double in the closed interval [0.0, 1.0]. */
double prng_next_d(prng_seed_t* seed) {
    return (double)prng_split_mix_64(seed) / (double)UINT64_MAX;
}

/* Generate a bounded pseudo-random signed integer in [min, max]. */
int64_t prng_range_i64(prng_seed_t* seed, int64_t min, int64_t max) {
    int64_t val = (int64_t)prng_split_mix_64(seed);
    if (min > max) {
        int64_t tmp = min;
        min = max;
        max = tmp;
    }
    /* Compute range in uint64_t to avoid overflow. */
    uint64_t range_u = (uint64_t)max - (uint64_t)min + 1U;
    if (range_u == 0) {
        /* Full 64‑bit span – return the raw value. */
        return val;
    }
    uint64_t res = (uint64_t)val % range_u;
    return (int64_t)(res + (uint64_t)min);
}

/* Generate a bounded pseudo-random unsigned integer in [min, max]. */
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

/* Generate a bounded pseudo-random double in [min, max]. */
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

/* Generate a standard normal N(0,1) random variable using the Box-Muller
 * transform. */
double prng_next_gaussian_std(prng_seed_t* seed) {
    double u1 = prng_range_d(seed, 0.0, 1.0);
    double u2 = prng_range_d(seed, 0.0, 1.0);

    double mag = sqrt(-2.0 * log(u1));
    double z0 = mag * cos(2.0 * GA_PI * u2);
    return z0;
}

/* Generate a Gaussian random number clipped to a two-sigma interval. */
double prng_gaussian_2sigma(prng_seed_t* seed, double mean, double sigma,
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

/* Generate a Gaussian random number constrained to [min, max]. */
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

/* Produce a reasonably unpredictable seed based on time, PID, and stack
 * address. */
prng_seed_t prng_random_seed(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    size_t seed = (size_t)ts.tv_nsec;
    seed ^= (size_t)ts.tv_sec << 32;
    seed ^= (size_t)getpid();
    seed ^= (size_t)(uintptr_t)&ts;
    return seed;
}
