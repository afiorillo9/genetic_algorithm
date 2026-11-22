/**
 * @file gene.c
 * @brief Implementation of polymorphic gene generation, conversion, comparison, and formatting functions.
 * @details Provides concrete implementations for type-specific PRNG wrapper functions
 *          (boolean, signed integer, unsigned integer, and double) utilizing the
 *          PRNG subsystem primitives, default dispatcher resolution, safe gene initialization,
 *          numeric conversion, type-aware equality checks with epsilon tolerance for doubles,
 *          and formatted output routines.
 *
 * @defgroup gene Polymorphic Genes
 * @brief Gene generation, dispatch resolution, conversion, equality comparison, and formatting.
 * @{
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.2.1
 * @date 2026-11-08
 * @last_modified 2026-11-19
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Type-specific PRNG pipelines delegating directly to bounded PRNG primitives.
 * - Dispatch table mapping gene types to corresponding generator callbacks.
 * - Safe gene initialization routine (`gene_init`) with runtime validation.
 * - Type-generic conversion (`gene_to_double`), equality (`gene_is_equal`), and formatting (`gene_print`) via X-macros.
 *
 * @note State advancement is managed natively by the underlying PRNG subsystem via pointer passing.
 */

#include <stdio.h>
#include <stdbool.h>
#include <stdint.h>
#include <math.h>
#include "gene.h"
#include "prng.h"

/**
 * @brief Generates a boolean gene value within `[min.val_b, max.val_b]`.
 * @details Uses `prng_next_bool` when `min.val_b != max.val_b`; otherwise assigns the fixed bound `min.val_b`.
 *
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @param[out]    out  Output gene receiving the generated boolean value.
 * @param[in]     min  Lower bound gene specification.
 * @param[in]     max  Upper bound gene specification.
 */
void gene_prng_bool(size_t *seed, gene_t *out, gene_t min, gene_t max) {
    if(min.val_b != max.val_b)
        out->val_b = prng_next_bool(seed);
    else{
        out->val_b = min.val_b;
    }
}

/**
 * @brief Generates a signed 64-bit integer gene value within `[min.val_i, max.val_i]`.
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @param[out]    out  Output gene receiving the generated integer value.
 * @param[in]     min  Lower bound gene specification.
 * @param[in]     max  Upper bound gene specification.
 */
void gene_prng_int64(size_t *seed, gene_t *out, gene_t min, gene_t max) {
    out->val_i = prng_range_int64(seed, min.val_i, max.val_i);
}

/**
 * @brief Generates an unsigned 64-bit integer gene value within `[min.val_u, max.val_u]`.
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @param[out]    out  Output gene receiving the generated unsigned integer value.
 * @param[in]     min  Lower bound gene specification.
 * @param[in]     max  Upper bound gene specification.
 */
void gene_prng_uint64(size_t *seed, gene_t *out, gene_t min, gene_t max) {
    out->val_u = prng_range_uint64(seed, min.val_u, max.val_u);
}

/**
 * @brief Generates a floating-point (`double`) gene value within `[min.val_d, max.val_d]`.
 * @param[in,out] seed Pointer to the mutable PRNG state.
 * @param[out]    out  Output gene receiving the generated double value.
 * @param[in]     min  Lower bound gene specification.
 * @param[in]     max  Upper bound gene specification.
 */
void gene_prng_double(size_t *seed, gene_t *out, gene_t min, gene_t max) {
    out->val_d = prng_range_double(seed, min.val_d, max.val_d);
}

/**
 * @brief Default lookup table mapping each `type_t` enum value to its gene generator callback.
 */
static const prng_gene_f PRNG_DISPATCH_TABLE[TYPE_COUNT] = {
    [TYPE_BOOL]   = gene_prng_bool,
    [TYPE_INT]    = gene_prng_int64,
    [TYPE_UINT]   = gene_prng_uint64,
    [TYPE_DOUBLE] = gene_prng_double
};

/**
 * @brief Resolves the default PRNG gene generator function for a given gene type.
 * @param[in] type Gene type identifier (`type_t`).
 * @return Generator callback pointer if `type` is valid, or `NULL` if out of range.
 */
prng_gene_f prng_dispatch_default(type_t type) {
    if (0 <= type && type < TYPE_COUNT) {
        return PRNG_DISPATCH_TABLE[type];
    }
    return NULL;
}

/**
 * @brief Initializes a single gene according to its specification and dispatcher callback.
 * @param[in,out] seed            Pointer to the mutable PRNG state.
 * @param[in]     specs           Pointer to gene specification (`type`, `min`, `max`, `step`).
 * @param[in]     prng_dispatcher Dispatcher function resolving a generator for `specs->type`.
 * @param[out]    out             Pointer to the gene to initialize.
 * @return `0` on success, or `1` if any pointer is `NULL` or no generator is found for `specs->type`.
 */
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

/**
 * @brief Prints a single gene value to `stdout` using its type-specific format specifier.
 * @details Prints `?` if `specs` is `NULL` or `specs->type` is unrecognized.
 *
 * @param[in] gene  Gene value union to print.
 * @param[in] specs Pointer to gene specification providing the active union member type.
 */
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

/**
 * @brief Converts a gene value of the given type to `double`.
 * @param[in] gene Gene value union to convert.
 * @param[in] type Active type tag of `gene`.
 * @return Converted `double` value, or `0.0` if `type` is unrecognized.
 */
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

/**
 * @brief Helper macro comparing value and `min`/`max`/`step` bounds for exact-equality gene types.
 */
#define _gene_x_is_equal(prefix ,a, specs_a, b, specs_b)\
    ((a).val_##prefix == (b).val_##prefix && \
    ((specs_a)->min.val_##prefix == (specs_b)->min.val_##prefix) &&\
    ((specs_a)->max.val_##prefix == (specs_b)->max.val_##prefix) &&\
    ((specs_a)->step.val_##prefix ==  (specs_b)->step.val_##prefix)\
)

/**
 * @brief Checks equality of two boolean genes and their `min`/`max`/`step` specifications.
 * @param[in] _a      First boolean gene.
 * @param[in] specs_a Specification of the first gene (must be non-`NULL`).
 * @param[in] _b      Second boolean gene.
 * @param[in] specs_b Specification of the second gene (must be non-`NULL`).
 * @return `true` if value and bounds match, `false` otherwise.
 */
bool gene_b_is_equal(gene_t _a, gene_specs_t *specs_a, gene_t _b, gene_specs_t *specs_b){
    return _gene_x_is_equal(b, _a, specs_a, _b, specs_b);
}

/**
 * @brief Checks equality of two unsigned 64-bit integer genes and their specifications.
 * @param[in] a       First unsigned gene.
 * @param[in] specs_a Specification of the first gene (must be non-`NULL`).
 * @param[in] b       Second unsigned gene.
 * @param[in] specs_b Specification of the second gene (must be non-`NULL`).
 * @return `true` if value and bounds match, `false` otherwise.
 */
bool gene_u_is_equal(gene_t a, gene_specs_t *specs_a, gene_t b, gene_specs_t *specs_b){
    return _gene_x_is_equal(u, a, specs_a, b, specs_b);
}

/**
 * @brief Checks equality of two signed 64-bit integer genes and their specifications.
 * @param[in] a       First signed integer gene.
 * @param[in] specs_a Specification of the first gene (must be non-`NULL`).
 * @param[in] b       Second signed integer gene.
 * @param[in] specs_b Specification of the second gene (must be non-`NULL`).
 * @return `true` if value and bounds match, `false` otherwise.
 */
bool gene_i_is_equal(gene_t a, gene_specs_t *specs_a, gene_t b, gene_specs_t *specs_b){
    return _gene_x_is_equal(i, a, specs_a, b, specs_b);
}

/**
 * @brief Checks equality of two `double` genes and their specifications within `GENE_EPSILON`.
 * @param[in] a       First double gene.
 * @param[in] specs_a Specification of the first gene (must be non-`NULL`).
 * @param[in] b       Second double gene.
 * @param[in] specs_b Specification of the second gene (must be non-`NULL`).
 * @return `true` if value and `min`/`max`/`step` lie within `GENE_EPSILON`, `false` otherwise.
 */
bool gene_d_is_equal(gene_t a, gene_specs_t *specs_a, gene_t b, gene_specs_t *specs_b){
    bool values_equal = (fabs(a.val_d - b.val_d) <= GENE_EPSILON);
    bool specs_equal = (
        (fabs(specs_a->min.val_d - specs_b->min.val_d) <= GENE_EPSILON) &&
        (fabs(specs_a->max.val_d - specs_b->max.val_d) <= GENE_EPSILON) &&
        (fabs(specs_a->step.val_d - specs_b->step.val_d) <= GENE_EPSILON)
    );

    return values_equal && specs_equal;
}

/**
 * @brief Compares two genes and their specifications for equality according to their type.
 * @param[in] a       First gene value.
 * @param[in] specs_a Specification of the first gene.
 * @param[in] b       Second gene value.
 * @param[in] specs_b Specification of the second gene.
 * @return `true` if both specifications are non-`NULL`, share the same `type`, and match in value/bounds;
 *         `false` otherwise.
 */
bool gene_is_equal(gene_t a, gene_specs_t *specs_a, gene_t b, gene_specs_t *specs_b){
    if(specs_a == NULL || specs_b == NULL || specs_a->type != specs_b->type) return false;
    switch(specs_a->type){
        #define X(id, type, prefix, format) case id: return gene_##prefix##_is_equal(a, specs_a, b, specs_b);
        TYPE_DEFINITION_PARAM
        #undef X
        default: return false;
    }
}


void gene_swap(gene_t *a, gene_t *b){
    gene_t tmp = *a;
    *a = *b;
    *b = tmp;
}
/** @} */