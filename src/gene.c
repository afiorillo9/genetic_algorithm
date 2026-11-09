/**
 * @file gene.c
 * @brief Implementation of polymorphic gene generation and formatting functions.
 * @details Provides concrete implementations for type-specific PRNG wrapper functions 
 *          (boolean, signed integer, unsigned integer, and double), bounded value generation 
 *          with modulo arithmetic, default PRNG family dispatching, gene initialization, 
 *          and stdout printing routines.
 * 
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 * 
 * --- HISTORY ---
 * @version 0.1.0
 * @date 2026-11-08
 * @last_modified 2026-11-09
 * @last_modifier Angelo Fiorillo
 * 
 * --- MAIN FEATURES ---
 * - Type-specific PRNG pipelines (prng_b, prng_i, prng_u, prng_d) with bounds mapping.
 * - PRNG dispatch table mapping GENE_TYPE enums to corresponding generators.
 * - Safe gene initialization routine (gene_init) with runtime validation.
 * - Formatted gene printing (print_gene) supporting all primitive polymorphic types.
 * 
 * @note Corrected seed increment logic using (*seed)++ to avoid unused-value compiler warnings.
 */

#include<stdio.h>
#include"gene.h"
#include"prng.h"


void prng_b(size_t *seed, gene_t *out, gene_t min, gene_t max){
    (void)min; (void)max;
    out->next_b  = prng_default_b(*seed);
    (*seed)++;
}

void prng_i(size_t *seed, gene_t *out, gene_t min, gene_t max){
    int64_t val = prng_default_i(*seed);
    int64_t range = max.next_i - min.next_i + 1; 
    
    if (range <= 0) {
        out->next_i = min.next_i;
    } else {
        int64_t res = val % range;
        out->next_i = (res < 0 ? res + range : res) + min.next_i;
    }
    (*seed)++;
}

void prng_u(size_t *seed, gene_t *out, gene_t min, gene_t max){
    uint64_t val = prng_default_u(*seed);
    uint64_t range = max.next_u - min.next_u + 1; 
    
    if (range == 0) {
        out->next_u = val;
    } else {
        out->next_u = (val % range) + min.next_u;
    }
    (*seed)++;
}

void prng_d(size_t *seed, gene_t *out, gene_t min, gene_t max){
    double range = max.next_d - min.next_d;
    out->next_d = range * ((double)split_mix_64(*seed) / (double)UINT64_MAX) + min.next_d;
    (*seed)++;
}

static const prng_f PRNG_FAMILY_DEFAULT[] = {
    #define X(id, type, prefix, format) \
    prng_##prefix,
    GENE_DEFINITION_PARAM
    #undef X
};

prng_f prng_family_default(GENE_TYPE type){
    if(0 <= type && type < GENE_TYPE_COUNT){
        return PRNG_FAMILY_DEFAULT[type];
    }
    return NULL;
}

int gene_init(size_t *seed, gene_specs_t *specs, prng_family_f prng_family, gene_t *out){
    prng_f prng_gene = prng_family(specs->type);
    if(prng_gene == NULL) return 1;
    prng_gene(seed, out, specs->min, specs->max);
    return 0;
}
void print_gene(const gene_t gene, gene_specs_t *spec) {
    if (spec == NULL) {
        printf("?");
        return;
    }
  
  switch (spec->type) {
#define X(id, type, prefix, format) \
  case id:                          \
    printf(format, gene.next_##prefix); \
    break;
    GENE_DEFINITION_PARAM
#undef X
    default:
      printf("?");
      break;
  }
}

double gene_to_double(gene_t gene, GENE_TYPE type) {
  switch (type) {
#define X(id, type, prefix, format) \
  case id:                          \
    return (double)gene.next_##prefix;
    GENE_DEFINITION_PARAM
#undef X
    default:
      return 0.0;
  }
}