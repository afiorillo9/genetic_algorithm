/**
 * @file prng.c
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

#include"prng.h"
#include<stdbool.h>


uint64_t split_mix_64(size_t seed) {
    uint64_t z = (uint64_t)seed + 0x9e3779b97f4a7c15ULL;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

bool prng_default_b(size_t seed){
    return (split_mix_64(seed) & 1);
}

int64_t prng_default_i(size_t seed){
    return split_mix_64(seed);

}

uint64_t prng_default_u(size_t seed){
    return split_mix_64(seed);
    
}

double prng_default_d(size_t seed){
    return (((double)split_mix_64(seed) / UINT64_MAX));
}
