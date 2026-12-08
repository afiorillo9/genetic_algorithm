/**
 * @file test_ga_crossover.c
 * @brief Unity unit tests for ga_crossover.c using Category Partition (CP)
 *        and white-box branch testing via ga_crossover_internal.h.
 *
 * Category Partition & White-Box Branch Summary:
 *
 * 1. crossover_single_point (internal helper)
 *    - C1..C5: parent_a, parent_b, child_a, child_b, ch_config { valid, NULL }
 *    - C6: point { 0 (all swapped), interior, length (all preserved) }
 *
 * 2. crossover_k_point (internal helper)
 *    - C1..C5: buffers & ch_config { valid, NULL }
 *    - C6: points / points_size { (NULL, 0) [valid], (NULL, >0) [NULL_PTR],
 *                                 points_size > length [INVALID],
 *                                 last_cut >= length [INVALID], valid }
 *
 * 3. ga_crossover_single_point & ga_crossover_single_point_uniform_random
 *    - C1..C5: isolated NULL guards
 *    - C6: length { 0, 1, 2, odd>2, even>2 }
 *    - C7: user_data { NULL, ctx{NULL,NULL}, ctx{prng,NULL}, ctx{NULL,seed},
 * ctx{prng,seed} }
 *
 * 4. ga_crossover_double_point & ga_crossover_triple_point
 *    - C1..C5: isolated NULL guards
 *    - C6: length { < min_len [INVALID], == min_len, > min_len }
 *
 * 5. order_crossover_ox1 (internal helper)
 *    - C1: ga_calloc { both succeed, seen_a fails, seen_b fails }
 *    - C2: cuts { cut1 == cut2, interior slice, full range [0, length) }
 *    - C3: circular wrap & multi-skip while loops
 *
 * 6. ga_crossover_permutation
 *    - C1..C5: isolated NULL guards
 *    - C6: length { 0, 1, 2, 5, 8 }
 *    - C7: user_data & cut ordering branches (cut2 >= cut1, cut1 > cut2)
 */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "ga_crossover.h"
#include "ga_error.h"
#include "ga_utility.h"
#include "gene.h"
#include "internals/ga_crossover_internal.h"
#include "unity.h"

/* ===================================================================== */
/*                          Test Fixtures & Mocks                        */
/* ===================================================================== */

#define MAX_LEN 16

static ch_config_t cfg;
static gene_specs_t specs[MAX_LEN];
static gene_t pa[MAX_LEN], pb[MAX_LEN];
static gene_t ca[MAX_LEN], cb[MAX_LEN];
static ga_seed_t seed;

/* Deterministic LCG PRNG for reproducible tests. */
static uint64_t test_prng_state;
static uint64_t test_prng(ga_seed_t* s, uint64_t lo, uint64_t hi) {
    if (s != NULL) {
        *s += 1;
    }
    test_prng_state =
        test_prng_state * 6364136223846793005ULL + 1442695040888963407ULL;
    if (hi <= lo) return lo;
    return lo + (test_prng_state % (hi - lo + 1));
}

/* Scripted PRNG returning fixed sequence of values clamped to [lo, hi]. */
static uint64_t scripted_vals[8];
static size_t scripted_idx;
static size_t scripted_len;

static uint64_t scripted_prng(ga_seed_t* s, uint64_t lo, uint64_t hi) {
    (void)s;
    uint64_t raw =
        (scripted_idx < scripted_len) ? scripted_vals[scripted_idx++] : lo;
    if (raw < lo) return lo;
    if (raw > hi) return hi;
    return raw;
}

/* Mock calloc to inject allocation failures on the N-th call. */
static int calloc_call_count;
static int calloc_fail_on_call;

static void* failing_calloc(size_t nmemb, size_t size) {
    calloc_call_count++;
    if (calloc_call_count == calloc_fail_on_call) {
        return NULL;
    }
    return calloc(nmemb, size);
}

void setUp(void) {
    memset(&cfg, 0, sizeof cfg);
    memset(specs, 0, sizeof specs);
    memset(pa, 0, sizeof pa);
    memset(pb, 0, sizeof pb);
    memset(ca, 0, sizeof ca);
    memset(cb, 0, sizeof cb);
    cfg.specs = specs;
    cfg.length = 0;
    test_prng_state = 0xDEADBEEFCAFEBABEULL;
    seed = 42;
    scripted_idx = 0;
    scripted_len = 0;
    calloc_call_count = 0;
    calloc_fail_on_call = 0;
    ga_allocator_reset();
}

void tearDown(void) { ga_allocator_reset(); }

static void make_cfg(size_t len) {
    cfg.length = len;
    for (size_t i = 0; i < len; ++i) {
        specs[i].type = TYPE_INT;
        specs[i].min.val_i64 = 0;
        specs[i].max.val_i64 = 1000;
    }
}

static void fill_parents(size_t len) {
    for (size_t i = 0; i < len; ++i) {
        pa[i].val_i64 = (int64_t)(100 + i);
        pb[i].val_i64 = (int64_t)(200 + i);
    }
}

static void fill_perm_parents(size_t len) {
    for (size_t i = 0; i < len; ++i) {
        pa[i].val_u64 = i;
        pb[i].val_u64 = (i + 1) % len;
    }
}

static void assert_permutation(const gene_t* c, size_t len) {
    bool seen[MAX_LEN] = {false};
    for (size_t i = 0; i < len; ++i) {
        TEST_ASSERT_TRUE_MESSAGE(c[i].val_u64 < len, "gene index out of range");
        TEST_ASSERT_FALSE_MESSAGE(seen[c[i].val_u64],
                                  "duplicate gene in child");
        seen[c[i].val_u64] = true;
    }
}

/* ===================================================================== */
/*          1. Internal: crossover_single_point (White-Box)              */
/* ===================================================================== */

void test_internal_single_point_null_guards(void) {
    make_cfg(4);
    fill_parents(4);
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          crossover_single_point(NULL, pb, ca, cb, &cfg, 2));
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          crossover_single_point(pa, NULL, ca, cb, &cfg, 2));
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          crossover_single_point(pa, pb, NULL, cb, &cfg, 2));
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          crossover_single_point(pa, pb, ca, NULL, &cfg, 2));
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          crossover_single_point(pa, pb, ca, cb, NULL, 2));
}

void test_internal_single_point_boundary_cuts(void) {
    make_cfg(4);
    fill_parents(4);

    /* point == 0: entire chromosome swapped */
    TEST_ASSERT_EQUAL_INT(GA_OK,
                          crossover_single_point(pa, pb, ca, cb, &cfg, 0));
    for (size_t i = 0; i < 4; ++i) {
        TEST_ASSERT_EQUAL_INT64(200 + (int64_t)i, ca[i].val_i64);
        TEST_ASSERT_EQUAL_INT64(100 + (int64_t)i, cb[i].val_i64);
    }

    /* point == length: entire chromosome preserved */
    TEST_ASSERT_EQUAL_INT(GA_OK,
                          crossover_single_point(pa, pb, ca, cb, &cfg, 4));
    for (size_t i = 0; i < 4; ++i) {
        TEST_ASSERT_EQUAL_INT64(100 + (int64_t)i, ca[i].val_i64);
        TEST_ASSERT_EQUAL_INT64(200 + (int64_t)i, cb[i].val_i64);
    }
}

/* ===================================================================== */
/*          2. Internal: crossover_k_point (White-Box)                   */
/* ===================================================================== */

void test_internal_k_point_null_guards(void) {
    make_cfg(4);
    fill_parents(4);
    size_t pts[1] = {2};

    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          crossover_k_point(NULL, pb, ca, cb, &cfg, pts, 1));
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          crossover_k_point(pa, NULL, ca, cb, &cfg, pts, 1));
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          crossover_k_point(pa, pb, NULL, cb, &cfg, pts, 1));
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          crossover_k_point(pa, pb, ca, NULL, &cfg, pts, 1));
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          crossover_k_point(pa, pb, ca, cb, NULL, pts, 1));
    /* Branch: points_size > 0 && points == NULL */
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          crossover_k_point(pa, pb, ca, cb, &cfg, NULL, 1));
}

void test_internal_k_point_invalid_params(void) {
    make_cfg(4);
    fill_parents(4);

    /* Branch: points_size > ch_config->length */
    size_t too_many[5] = {0, 1, 2, 3, 4};
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM,
                          crossover_k_point(pa, pb, ca, cb, &cfg, too_many, 5));

    /* Branch: points_size > 0 && points[points_size - 1] >= ch_config->length
     */
    size_t out_of_bounds[2] = {1, 4};
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_INVALID_PARAM,
        crossover_k_point(pa, pb, ca, cb, &cfg, out_of_bounds, 2));
}

void test_internal_k_point_zero_cuts_with_null_points(void) {
    make_cfg(3);
    fill_parents(3);
    /* Branch: points_size == 0 && points == NULL is valid; i = 0 -> child_a <-
     * parent_b */
    TEST_ASSERT_EQUAL_INT(GA_OK,
                          crossover_k_point(pa, pb, ca, cb, &cfg, NULL, 0));
    for (size_t i = 0; i < 3; ++i) {
        TEST_ASSERT_EQUAL_INT64(200 + (int64_t)i, ca[i].val_i64);
        TEST_ASSERT_EQUAL_INT64(100 + (int64_t)i, cb[i].val_i64);
    }
}

/* ===================================================================== */
/*                   3. ga_crossover_single_point                        */
/* ===================================================================== */

void test_single_point_null_guards(void) {
    make_cfg(4);
    fill_parents(4);
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_single_point(NULL, pb, ca, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_single_point(pa, NULL, ca, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_single_point(pa, pb, NULL, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_single_point(pa, pb, ca, NULL, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_crossover_single_point(
                                                   pa, pb, ca, cb, NULL, NULL));
}

void test_single_point_len1(void) {
    make_cfg(1);
    fill_parents(1);
    TEST_ASSERT_EQUAL_INT(
        GA_OK, ga_crossover_single_point(pa, pb, ca, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT64(200, ca[0].val_i64);
    TEST_ASSERT_EQUAL_INT64(100, cb[0].val_i64);
}

void test_single_point_len2(void) {
    make_cfg(2);
    fill_parents(2);
    TEST_ASSERT_EQUAL_INT(
        GA_OK, ga_crossover_single_point(pa, pb, ca, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT64(100, ca[0].val_i64);
    TEST_ASSERT_EQUAL_INT64(201, ca[1].val_i64);
    TEST_ASSERT_EQUAL_INT64(200, cb[0].val_i64);
    TEST_ASSERT_EQUAL_INT64(101, cb[1].val_i64);
}

void test_single_point_len_odd(void) {
    make_cfg(5);
    fill_parents(5);
    TEST_ASSERT_EQUAL_INT(
        GA_OK, ga_crossover_single_point(pa, pb, ca, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT64(100, ca[0].val_i64);
    TEST_ASSERT_EQUAL_INT64(101, ca[1].val_i64);
    TEST_ASSERT_EQUAL_INT64(202, ca[2].val_i64);
    TEST_ASSERT_EQUAL_INT64(203, ca[3].val_i64);
    TEST_ASSERT_EQUAL_INT64(204, ca[4].val_i64);
}

void test_single_point_len_even(void) {
    make_cfg(6);
    fill_parents(6);
    TEST_ASSERT_EQUAL_INT(
        GA_OK, ga_crossover_single_point(pa, pb, ca, cb, &cfg, NULL));
    for (int i = 0; i < 3; ++i) {
        TEST_ASSERT_EQUAL_INT64(100 + i, ca[i].val_i64);
        TEST_ASSERT_EQUAL_INT64(200 + i, cb[i].val_i64);
    }
    for (int i = 3; i < 6; ++i) {
        TEST_ASSERT_EQUAL_INT64(200 + i, ca[i].val_i64);
        TEST_ASSERT_EQUAL_INT64(100 + i, cb[i].val_i64);
    }
}

/* ===================================================================== */
/*          4. ga_crossover_single_point_uniform_random                  */
/* ===================================================================== */

void test_uniform_random_null_guards(void) {
    make_cfg(4);
    fill_parents(4);
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_single_point_uniform_random(NULL, pb, ca, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_single_point_uniform_random(pa, NULL, ca, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_single_point_uniform_random(pa, pb, NULL, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_single_point_uniform_random(pa, pb, ca, NULL, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_single_point_uniform_random(pa, pb, ca, cb, NULL, NULL));
}

void test_uniform_random_invalid_lengths(void) {
    make_cfg(0);
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_INVALID_PARAM,
        ga_crossover_single_point_uniform_random(pa, pb, ca, cb, &cfg, NULL));

    make_cfg(1);
    fill_parents(1);
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_INVALID_PARAM,
        ga_crossover_single_point_uniform_random(pa, pb, ca, cb, &cfg, NULL));
}

void test_uniform_random_ctx_variants(void) {
    make_cfg(4);
    fill_parents(4);

    /* user_data == NULL */
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_crossover_single_point_uniform_random(
                                     pa, pb, ca, cb, &cfg, NULL));

    /* ctx != NULL, prng == NULL, seed == NULL */
    ga_crossover_ctx_t ctx_empty = {0};
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_crossover_single_point_uniform_random(
                                     pa, pb, ca, cb, &cfg, &ctx_empty));

    /* ctx != NULL, prng != NULL, seed == NULL */
    ga_crossover_ctx_t ctx_prng_only = {
        .user_data = NULL, .prng = test_prng, .seed = NULL};
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_crossover_single_point_uniform_random(
                                     pa, pb, ca, cb, &cfg, &ctx_prng_only));

    /* ctx != NULL, prng == NULL, seed != NULL */
    ga_seed_t local_seed = 12345;
    ga_crossover_ctx_t ctx_seed_only = {
        .user_data = NULL, .prng = NULL, .seed = &local_seed};
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_crossover_single_point_uniform_random(
                                     pa, pb, ca, cb, &cfg, &ctx_seed_only));
    TEST_ASSERT_NOT_EQUAL_UINT64(12345ULL, (uint64_t)local_seed);

    /* ctx != NULL, prng != NULL, seed != NULL */
    ga_crossover_ctx_t ctx_full = {
        .user_data = NULL, .prng = test_prng, .seed = &seed};
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_crossover_single_point_uniform_random(
                                     pa, pb, ca, cb, &cfg, &ctx_full));
}

/* ===================================================================== */
/*                  5. ga_crossover_double_point                         */
/* ===================================================================== */

void test_double_point_null_guards(void) {
    make_cfg(6);
    fill_parents(6);
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_double_point(NULL, pb, ca, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_double_point(pa, NULL, ca, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_double_point(pa, pb, NULL, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_double_point(pa, pb, ca, NULL, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_crossover_double_point(
                                                   pa, pb, ca, cb, NULL, NULL));
}

void test_double_point_len2_invalid(void) {
    make_cfg(2);
    fill_parents(2);
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_INVALID_PARAM,
        ga_crossover_double_point(pa, pb, ca, cb, &cfg, NULL));
}

void test_double_point_len3_and_len6(void) {
    make_cfg(3);
    fill_parents(3);
    TEST_ASSERT_EQUAL_INT(
        GA_OK, ga_crossover_double_point(pa, pb, ca, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT64(200, ca[0].val_i64);
    TEST_ASSERT_EQUAL_INT64(101, ca[1].val_i64);
    TEST_ASSERT_EQUAL_INT64(202, ca[2].val_i64);

    make_cfg(6);
    fill_parents(6);
    TEST_ASSERT_EQUAL_INT(
        GA_OK, ga_crossover_double_point(pa, pb, ca, cb, &cfg, NULL));
    for (int i = 0; i < 2; ++i) TEST_ASSERT_EQUAL_INT64(200 + i, ca[i].val_i64);
    for (int i = 2; i < 4; ++i) TEST_ASSERT_EQUAL_INT64(100 + i, ca[i].val_i64);
    for (int i = 4; i < 6; ++i) TEST_ASSERT_EQUAL_INT64(200 + i, ca[i].val_i64);
}

/* ===================================================================== */
/*                  6. ga_crossover_triple_point                         */
/* ===================================================================== */

void test_triple_point_null_guards(void) {
    make_cfg(8);
    fill_parents(8);
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_triple_point(NULL, pb, ca, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_triple_point(pa, NULL, ca, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_triple_point(pa, pb, NULL, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_triple_point(pa, pb, ca, NULL, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER, ga_crossover_triple_point(
                                                   pa, pb, ca, cb, NULL, NULL));
}

void test_triple_point_len3_invalid(void) {
    make_cfg(3);
    fill_parents(3);
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_INVALID_PARAM,
        ga_crossover_triple_point(pa, pb, ca, cb, &cfg, NULL));
}

void test_triple_point_len4_and_len8(void) {
    make_cfg(4);
    fill_parents(4);
    TEST_ASSERT_EQUAL_INT(
        GA_OK, ga_crossover_triple_point(pa, pb, ca, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT64(200, ca[0].val_i64);
    TEST_ASSERT_EQUAL_INT64(101, ca[1].val_i64);
    TEST_ASSERT_EQUAL_INT64(202, ca[2].val_i64);
    TEST_ASSERT_EQUAL_INT64(103, ca[3].val_i64);

    make_cfg(8);
    fill_parents(8);
    TEST_ASSERT_EQUAL_INT(
        GA_OK, ga_crossover_triple_point(pa, pb, ca, cb, &cfg, NULL));
    for (int i = 0; i < 2; ++i) TEST_ASSERT_EQUAL_INT64(200 + i, ca[i].val_i64);
    for (int i = 2; i < 4; ++i) TEST_ASSERT_EQUAL_INT64(100 + i, ca[i].val_i64);
    for (int i = 4; i < 6; ++i) TEST_ASSERT_EQUAL_INT64(200 + i, ca[i].val_i64);
    for (int i = 6; i < 8; ++i) TEST_ASSERT_EQUAL_INT64(100 + i, ca[i].val_i64);
}

/* ===================================================================== */
/*          7. Internal: order_crossover_ox1 (White-Box)                 */
/* ===================================================================== */

/* White-box: copre entrambi i rami di seen_a == NULL || seen_b == NULL */
void test_internal_ox1_allocation_failures(void) {
    fill_perm_parents(5);
    ga_allocator_set_calloc(failing_calloc);

    /* Fallisce la 1a calloc (seen_a == NULL) */
    calloc_call_count = 0;
    calloc_fail_on_call = 1;
    TEST_ASSERT_EQUAL_INT(GA_ERR_ALLOCATION_FAILED,
                          order_crossover_ox1(pa, pb, ca, cb, 5, 1, 3));

    /* Fallisce la 2a calloc (seen_a != NULL, seen_b == NULL -> libera seen_a)
     */
    calloc_call_count = 0;
    calloc_fail_on_call = 2;
    TEST_ASSERT_EQUAL_INT(GA_ERR_ALLOCATION_FAILED,
                          order_crossover_ox1(pa, pb, ca, cb, 5, 1, 3));
}

/* White-box: cut1 == cut2 (copia 0 geni nel primo ciclo, riempie tutto nel
 * secondo) */
void test_internal_ox1_empty_cut_slice(void) {
    fill_perm_parents(5);
    TEST_ASSERT_EQUAL_INT(GA_OK, order_crossover_ox1(pa, pb, ca, cb, 5, 2, 2));
    assert_permutation(ca, 5);
    assert_permutation(cb, 5);
    for (size_t i = 0; i < 5; ++i) {
        TEST_ASSERT_EQUAL_UINT64(pb[i].val_u64, ca[i].val_u64);
        TEST_ASSERT_EQUAL_UINT64(pa[i].val_u64, cb[i].val_u64);
    }
}

/* White-box: cut1 == 0 && cut2 == length (copia tutto nel primo ciclo, 0 nel
 * secondo) */
void test_internal_ox1_full_cut_slice(void) {
    fill_perm_parents(5);
    TEST_ASSERT_EQUAL_INT(GA_OK, order_crossover_ox1(pa, pb, ca, cb, 5, 0, 5));
    for (size_t i = 0; i < 5; ++i) {
        TEST_ASSERT_EQUAL_UINT64(pa[i].val_u64, ca[i].val_u64);
        TEST_ASSERT_EQUAL_UINT64(pb[i].val_u64, cb[i].val_u64);
    }
}

/* White-box: genitori identici con taglio centrale [1, 4) su len=5 forza
 * i cicli while(seen_x[...]) a saltare tutti i geni gia' presenti. */
void test_internal_ox1_identical_parents_exercises_while_skips(void) {
    for (size_t i = 0; i < 5; ++i) {
        pa[i].val_u64 = i;
        pb[i].val_u64 = i;
    }
    TEST_ASSERT_EQUAL_INT(GA_OK, order_crossover_ox1(pa, pb, ca, cb, 5, 1, 4));
    for (size_t i = 0; i < 5; ++i) {
        TEST_ASSERT_EQUAL_UINT64(i, ca[i].val_u64);
        TEST_ASSERT_EQUAL_UINT64(i, cb[i].val_u64);
    }
}

/* ===================================================================== */
/*                  8. ga_crossover_permutation                          */
/* ===================================================================== */

void test_permutation_null_guards(void) {
    make_cfg(5);
    fill_perm_parents(5);
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_permutation(NULL, pb, ca, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_permutation(pa, NULL, ca, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_permutation(pa, pb, NULL, cb, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_crossover_permutation(pa, pb, ca, NULL, &cfg, NULL));
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          ga_crossover_permutation(pa, pb, ca, cb, NULL, NULL));
}

void test_permutation_invalid_lengths(void) {
    make_cfg(0);
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM,
                          ga_crossover_permutation(pa, pb, ca, cb, &cfg, NULL));

    make_cfg(1);
    fill_perm_parents(1);
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM,
                          ga_crossover_permutation(pa, pb, ca, cb, &cfg, NULL));
}

/* White-box: forza sia (cut2 >= cut1) sia (cut1 > cut2) con PRNG controllato */
void test_permutation_cut_ordering_branches(void) {
    make_cfg(6);
    fill_perm_parents(6);

    ga_crossover_ctx_t ctx = {
        .user_data = NULL, .prng = scripted_prng, .seed = &seed};

    /* Caso A: cut1 = 1, raw cut2 = 2 -> cut2 >= cut1 (true -> cut2=3), cut1 >
     * cut2 (false) */
    scripted_vals[0] = 1;
    scripted_vals[1] = 2;
    scripted_idx = 0;
    scripted_len = 2;
    TEST_ASSERT_EQUAL_INT(GA_OK,
                          ga_crossover_permutation(pa, pb, ca, cb, &cfg, &ctx));
    assert_permutation(ca, 6);
    assert_permutation(cb, 6);

    /* Caso B: cut1 = 4, raw cut2 = 1 -> cut2 >= cut1 (false), cut1 > cut2 (true
     * -> swap) */
    scripted_vals[0] = 4;
    scripted_vals[1] = 1;
    scripted_idx = 0;
    scripted_len = 2;
    TEST_ASSERT_EQUAL_INT(GA_OK,
                          ga_crossover_permutation(pa, pb, ca, cb, &cfg, &ctx));
    assert_permutation(ca, 6);
    assert_permutation(cb, 6);
}

void test_permutation_ctx_variants_and_determinism(void) {
    make_cfg(5);
    fill_perm_parents(5);

    /* user_data == NULL */
    TEST_ASSERT_EQUAL_INT(GA_OK,
                          ga_crossover_permutation(pa, pb, ca, cb, &cfg, NULL));
    assert_permutation(ca, 5);
    assert_permutation(cb, 5);

    /* ctx with prng == NULL && seed == NULL */
    ga_crossover_ctx_t ctx_empty = {0};
    TEST_ASSERT_EQUAL_INT(
        GA_OK, ga_crossover_permutation(pa, pb, ca, cb, &cfg, &ctx_empty));
    assert_permutation(ca, 5);
    assert_permutation(cb, 5);

    /* Deterministic replay with custom PRNG and seed */
    make_cfg(8);
    fill_perm_parents(8);
    ga_crossover_ctx_t ctx = {
        .user_data = NULL, .prng = test_prng, .seed = &seed};
    TEST_ASSERT_EQUAL_INT(GA_OK,
                          ga_crossover_permutation(pa, pb, ca, cb, &cfg, &ctx));
    assert_permutation(ca, 8);
    assert_permutation(cb, 8);

    gene_t ca2[MAX_LEN], cb2[MAX_LEN];
    test_prng_state = 0xDEADBEEFCAFEBABEULL;
    seed = 42;
    TEST_ASSERT_EQUAL_INT(
        GA_OK, ga_crossover_permutation(pa, pb, ca2, cb2, &cfg, &ctx));
    TEST_ASSERT_EQUAL_MEMORY(ca, ca2, sizeof(gene_t) * 8);
    TEST_ASSERT_EQUAL_MEMORY(cb, cb2, sizeof(gene_t) * 8);
}

/* ===================================================================== */
/*                             Runner                                    */
/* ===================================================================== */

int main(void) {
    UNITY_BEGIN();

    /* 1. Internal: crossover_single_point */
    RUN_TEST(test_internal_single_point_null_guards);
    RUN_TEST(test_internal_single_point_boundary_cuts);

    /* 2. Internal: crossover_k_point */
    RUN_TEST(test_internal_k_point_null_guards);
    RUN_TEST(test_internal_k_point_invalid_params);
    RUN_TEST(test_internal_k_point_zero_cuts_with_null_points);

    /* 3. ga_crossover_single_point */
    RUN_TEST(test_single_point_null_guards);
    RUN_TEST(test_single_point_len1);
    RUN_TEST(test_single_point_len2);
    RUN_TEST(test_single_point_len_odd);
    RUN_TEST(test_single_point_len_even);

    /* 4. ga_crossover_single_point_uniform_random */
    RUN_TEST(test_uniform_random_null_guards);
    RUN_TEST(test_uniform_random_invalid_lengths);
    RUN_TEST(test_uniform_random_ctx_variants);

    /* 5. ga_crossover_double_point */
    RUN_TEST(test_double_point_null_guards);
    RUN_TEST(test_double_point_len2_invalid);
    RUN_TEST(test_double_point_len3_and_len6);

    /* 6. ga_crossover_triple_point */
    RUN_TEST(test_triple_point_null_guards);
    RUN_TEST(test_triple_point_len3_invalid);
    RUN_TEST(test_triple_point_len4_and_len8);

    /* 7. Internal: order_crossover_ox1 */
    RUN_TEST(test_internal_ox1_allocation_failures);
    RUN_TEST(test_internal_ox1_empty_cut_slice);
    RUN_TEST(test_internal_ox1_full_cut_slice);
    RUN_TEST(test_internal_ox1_identical_parents_exercises_while_skips);

    /* 8. ga_crossover_permutation */
    RUN_TEST(test_permutation_null_guards);
    RUN_TEST(test_permutation_invalid_lengths);
    RUN_TEST(test_permutation_cut_ordering_branches);
    RUN_TEST(test_permutation_ctx_variants_and_determinism);

    return UNITY_END();
}