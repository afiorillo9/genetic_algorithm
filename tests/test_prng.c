/**
 * @file test_prng.c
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
#include"gene.h"
#include<stdio.h>

int main(void){
    printf("\n ==================== TEST %s ================\n", __FILE__);
    size_t seed = 13579;
    printf("\n - BOOL PRNG : [");
    for(int i = 0; i < 10; i++){
        printf("%d ", prng_default_b(seed + i));
    }
    printf("]");

    printf("\n - INT PRNG : [ ");
    for(int i = 0; i < 10; i++){
        printf("%ld ", prng_default_i(seed + i) % 100);
    }
    printf("]");

    printf("\n - UINT PRNG : [");
    for(int i = 0; i < 10; i++){
        printf("%zu ", prng_default_u(seed + i) % 1000);
    }
    printf("]");

    printf("\n - DOUBLE PRNG : [");
    for(int i = 0; i < 10; i++){
        printf("%2.3f ", prng_default_d(seed + i));
    }
    printf("]");
}