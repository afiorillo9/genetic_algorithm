/**
 * @file gene.h
 * @brief 
 *
 * @details 
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 * 
 *
 * --- HISTORY ---
 * @version 0.0.0
 * @date 2026-11-08
 *
 * @last_modified 2026-11-08
 * @last_modifier Angelo Fiorillo
 *
 * --- FUNZIONALITÀ PRINCIPALI ---
 * [Elenco di classi, funzioni o concetti chiave forniti da questo file.]
 *
 * @note Questa implementazione utilizza metadati interni per accelerare le
 * operazioni di [SPECIFICA OPERAZIONE, es: lunghezza, hashing, ricerca prefissi].
 */

#ifndef __PRNG_H__ 
#define __PRNG_H__ 

#include<stdint.h>
#include<stdlib.h>
#include<stdbool.h>


uint64_t split_mix_64(size_t seed);

bool prng_default_b(size_t seed);
int64_t prng_default_i(size_t seed);
uint64_t prng_default_u(size_t seed);
double prng_default_d(size_t seed);

int64_t prng_default_range_i(size_t *seed, int64_t min, int64_t max);
uint64_t prng_default_range_u(size_t *seed, uint64_t min, uint64_t max);
double prng_default_range_d(size_t *seed, double min, double max);
 

#endif // __PRNG_H__ 