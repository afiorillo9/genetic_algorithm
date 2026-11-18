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
 * @last_modified 2026-11-17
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
#include <math.h>
#include "gene.h"
#include "prng.h"

void gene_prng_bool(size_t *seed, gene_t *out, gene_t min, gene_t max) {
    if(min.val_b != max.val_b)
        out->val_b = prng_next_bool(seed);
    else{
        out->val_b = min.val_b;
    }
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

static const prng_gene_f PRNG_DISPATCH_TABLE[TYPE_COUNT] = {
    [TYPE_BOOL]   = gene_prng_bool,
    [TYPE_INT]    = gene_prng_int64,
    [TYPE_UINT]   = gene_prng_uint64,
    [TYPE_DOUBLE] = gene_prng_double
};

prng_gene_f prng_dispatch_default(type_t type) {
    if (0 <= type && type < TYPE_COUNT) {
        return PRNG_DISPATCH_TABLE[type];
    }
    return NULL;
}

int gene_init(size_t *seed, gene_specs_t *specs, prng_dispatcher_f prng_dispatcher, gene_t *out) {
    if (seed == NULL || specs == NULL || prng_dispatcher == NULL || out == NULL) {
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
        TYPE_DEFINITION_PARAM
        #undef X
        default:
            printf("?");
            break;
    }
}

double gene_to_double(gene_t gene, type_t type) {
    switch (type) {
        #define X(id, type, prefix, format) \
        case id:                            \
            return (double)gene.val_##prefix;
        TYPE_DEFINITION_PARAM
        #undef X
        default:
            return 0.0;
    }
}

#define _gene_x_is_equal(prefix ,a, specs_a, b, specs_b)\
    ((a).val_##prefix == (b).val_##prefix && \
    ((specs_a)->min.val_##prefix == (specs_b)->min.val_##prefix) &&\
    ((specs_a)->max.val_##prefix == (specs_b)->max.val_##prefix) &&\
    ((specs_a)->step.val_##prefix ==  (specs_b)->step.val_##prefix)\
)


bool gene_b_is_equal(gene_t _a, gene_specs_t *specs_a, gene_t _b, gene_specs_t *specs_b){
    return _gene_x_is_equal(b, _a, specs_a, _b, specs_b);
}

bool gene_u_is_equal(gene_t a, gene_specs_t *specs_a, gene_t b, gene_specs_t *specs_b){
    return _gene_x_is_equal(u, a, specs_a, b, specs_b);
}

bool gene_i_is_equal(gene_t a, gene_specs_t *specs_a, gene_t b, gene_specs_t *specs_b){
    return _gene_x_is_equal(i, a, specs_a, b, specs_b);
}

bool gene_d_is_equal(gene_t a, gene_specs_t *specs_a, gene_t b, gene_specs_t *specs_b){
    bool values_equal = (fabs(a.val_d - b.val_d) <= GENE_EPSILON);
    bool specs_equal = (
        (fabs(specs_a->min.val_d - specs_b->min.val_d) <= GENE_EPSILON) &&
        (fabs(specs_a->max.val_d - specs_b->max.val_d) <= GENE_EPSILON) &&
        (fabs(specs_a->step.val_d - specs_b->step.val_d) <= GENE_EPSILON)
    );

    return values_equal && specs_equal;
}

bool gene_is_equal(gene_t a, gene_specs_t *specs_a, gene_t b, gene_specs_t *specs_b){
    if(specs_a == NULL || specs_b == NULL || specs_a->type != specs_b->type) return false;
    switch(specs_a->type){
        #define X(id, type, prefix, format) case id: return gene_##prefix##_is_equal(a, specs_a, b, specs_b);
        TYPE_DEFINITION_PARAM
        #undef X
        default: return false;
    }
}