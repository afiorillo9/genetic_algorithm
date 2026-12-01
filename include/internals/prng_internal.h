/**
 * @file prng_internal.h
 * @brief 
 *
 *
 
 * @{
 */

#ifndef PRNG_INTERNAL_H
#define PRNG_INTERNAL_H

#include "prng.h"

double prng_gaussian_2sigma(prng_seed_t* seed, double mean, double sigma, bool strict_bell);

#endif // PRNG_INTERNAL_H
