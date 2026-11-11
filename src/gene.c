/**
 * @file gene.c
 * @brief Implementation of polymorphic gene generation and formatting functions.
 * @details Provides concrete implementations for type-specific PRNG wrapper functions 
 *          (boolean, signed integer, unsigned integer, and double) utilizing the 
 *          updated PRNG subsystem primitives, default dispatcher resolution, gene 
 *          initialization, and stdout printing routines.
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.2.1
 * @date 2026-11-08
 * @last_modified 2026-11-11
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Type-specific PRNG pipelines delegating directly to bounded PRNG primitives.
 * - Dispatch table mapping gene_type_t enums to corresponding generators.
 * - Safe gene initialization routine (gene_init) with runtime validation.
 * - Formatted gene printing (gene_print) supporting all primitive polymorphic types.
 *
 * @note State advancement is managed natively by the underlying PRNG subsystem via pointer passing.
 */

#include <stdio.h>
#include <stdbool.h>
#include <stdint.h>
#include "gene.h"
#include "prng.h"

void gene_prng_bool(size_t *seed, gene_t *out, gene_t min, gene_t max) {
    (void)min;
    (void)max;
    out->val_b = prng_next_bool(seed);
}

void gene_prng_int64(size_t *seed, gene_t *out, gene_t min, gene_t max) {
    out->val_i = prng_range_int64(seed, min.val_i, max.val_i);
}

void gene_prng_uint64(size_t *seed, gene_t *out, gene_t min, gene_t max) {
    out->val_u = prng_range_uint64(seed, min.val_u, max.val_u);
}

void gene_prng_double(size_t *seed, gene_t *out, gene_t min, gene_t max) {
    out->val_d = prng_range_double(seed, min.val_d, max.val_d);
}

/* --- Dispatcher Table --- */

static const prng_gene_f PRNG_DISPATCH_TABLE[GENE_TYPE_COUNT] = {
    [GENE_BOOL]   = gene_prng_bool,
    [GENE_INT]    = gene_prng_int64,
    [GENE_UINT]   = gene_prng_uint64,
    [GENE_DOUBLE] = gene_prng_double
};

prng_gene_f prng_dispatch_default(gene_type_t type) {
    if (0 <= type && type < GENE_TYPE_COUNT) {
        return PRNG_DISPATCH_TABLE[type];
    }
    return NULL;
}

int gene_init(size_t *seed, gene_specs_t *specs, prng_dispatcher_f prng_dispatcher, gene_t *out) {
    if (specs == NULL || prng_dispatcher == NULL || out == NULL) {
        return 1;
    }
    prng_gene_f prng_gene_func = prng_dispatcher(specs->type);
    if (prng_gene_func == NULL) {
        return 1;
    }
    prng_gene_func(seed, out, specs->min, specs->max);
    return 0;
}

void gene_print(const gene_t gene, const gene_specs_t *specs) {
    if (specs == NULL) {
        printf("?");
        return;
    }
  
    switch (specs->type) {
        #define X(id, type, prefix, format) \
        case id:                            \
            printf(format, gene.val_##prefix); \
            break;
        GENE_DEFINITION_PARAM
        #undef X
        default:
            printf("?");
            break;
    }
}

double gene_to_double(gene_t gene, gene_type_t type) {
    switch (type) {
        #define X(id, type, prefix, format) \
        case id:                            \
            return (double)gene.val_##prefix;
        GENE_DEFINITION_PARAM
        #undef X
        default:
            return 0.0;
    }
}