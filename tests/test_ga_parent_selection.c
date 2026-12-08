/**
 * @file test_ga_parent_selection.c
 * @brief Unity unit tests for ga_parent_selection.c using Category Partition
 *        (CP) and white-box branch testing via ga_parent_selection_internal.h.
 *
 * Category Partition & White-Box Branch Summary:
 *
 * 1. parent_selection_tournament_k (internal core)
 *    - C1: fitness_scores { valid, NULL [GA_ERR_NULL_POINTER] }
 *    - C2: index_list     { valid, NULL [GA_ERR_NULL_POINTER] }
 *    - C3: count_ret      { valid, NULL [GA_ERR_NULL_POINTER], *count_ret == 0
 * [GA_ERR_INVALID_PARAM] }
 *    - C4: k              { 0 [GA_ERR_INVALID_PARAM], 1, 2, 3, 4, k ==
 * pop_size, k > pop_size [GA_ERR_INVALID_PARAM] }
 *    - C5: pop_size       { 0, 1, divisible by k (6), non-divisible by k (5) }
 *    - C6: user_data      { NULL, ctx{NULL, NULL}, ctx{prng, NULL}, ctx{NULL,
 * seed}, ctx{prng, seed} }
 *    - C7: *count_ret     { < pop_size (no mid-pass reshuffle), == pop_size, >
 * pop_size (multi-pass reshuffle) }
 *
 * 2. ga_parent_selection_tournament_{2,3,4} (public wrappers)
 *    - Delegation, parameter forwarding, and error propagation.
 */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

#include "ga_error.h"
#include "ga_parent_selection.h"
#include "ga_utility.h"
#include "internals/ga_parent_selection_internal.h"
#include "unity.h"

/* ===================================================================== */
/*                          Fixtures & Mocks                             */
/* ===================================================================== */

#define MAX_POP 64

static double fitness[MAX_POP];
static size_t indices[MAX_POP];
static size_t count;
static size_t seed;

/* Deterministic PRNG for reproducible tests. */
static uint64_t det_state;
static size_t det_calls;

static uint64_t det_prng_u64(size_t* s, uint64_t lo, uint64_t hi) {
    det_calls++;
    if (s != NULL) {
        *s += 1;
    }
    det_state = det_state * 6364136223846793005ULL + 1442695040888963407ULL;
    if (hi <= lo) return lo;
    return lo + (det_state % (hi - lo + 1));
}

/* Identity PRNG: always returns `hi` so Fisher-Yates leaves array in [0..n-1].
 */
static uint64_t identity_prng_u64(size_t* s, uint64_t lo, uint64_t hi) {
    (void)s;
    (void)lo;
    det_calls++;
    return hi;
}

void setUp(void) {
    memset(fitness, 0, sizeof fitness);
    memset(indices, 0, sizeof indices);
    count = 0;
    seed = 42;
    det_state = 0xDEADBEEFCAFEBABEULL;
    det_calls = 0;
}

void tearDown(void) {}

static void make_fitness(size_t n, double base, double step) {
    for (size_t i = 0; i < n; ++i) {
        fitness[i] = base + step * (double)i;
    }
}

static void assert_indices_in_range(const size_t* idx, size_t n_sel,
                                    size_t pop_n) {
    for (size_t i = 0; i < n_sel; ++i) {
        TEST_ASSERT_TRUE_MESSAGE(idx[i] < pop_n,
                                 "selected index out of [0, pop_size)");
    }
}

/* ===================================================================== */
/*  1. parent_selection_tournament_k — Null & Parameter Guard Branches   */
/* ===================================================================== */

/* Branch: fitness_scores == NULL */
void test_core_null_fitness_returns_null_pointer(void) {
    count = 2;
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        parent_selection_tournament_k(NULL, 4, indices, &count, 2, NULL));
}

/* Branch: fitness_scores != NULL && index_list == NULL */
void test_core_null_index_list_returns_null_pointer(void) {
    make_fitness(4, 0.0, 1.0);
    count = 2;
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        parent_selection_tournament_k(fitness, 4, NULL, &count, 2, NULL));
}

/* Branch: fitness_scores != NULL && index_list != NULL && count_ret == NULL */
void test_core_null_count_ret_returns_null_pointer(void) {
    make_fitness(4, 0.0, 1.0);
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        parent_selection_tournament_k(fitness, 4, indices, NULL, 2, NULL));
}

/* Branch: k == 0 */
void test_core_k_zero_returns_invalid_param(void) {
    make_fitness(4, 0.0, 1.0);
    count = 2;
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_INVALID_PARAM,
        parent_selection_tournament_k(fitness, 4, indices, &count, 0, NULL));
}

/* Branch: k != 0 && *count_ret == 0 */
void test_core_count_zero_returns_invalid_param(void) {
    make_fitness(4, 0.0, 1.0);
    count = 0;
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_INVALID_PARAM,
        parent_selection_tournament_k(fitness, 4, indices, &count, 2, NULL));
}

/* Branch: k != 0 && *count_ret != 0 && k > pop_size */
void test_core_k_gt_pop_size_returns_invalid_param(void) {
    make_fitness(4, 0.0, 1.0);
    count = 2;
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_INVALID_PARAM,
        parent_selection_tournament_k(fitness, 4, indices, &count, 5, NULL));
}

/* Branch: pop_size == 0 with k == 1 -> k > pop_size triggers
 * GA_ERR_INVALID_PARAM */
void test_core_pop_size_zero_returns_invalid_param(void) {
    count = 1;
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_INVALID_PARAM,
        parent_selection_tournament_k(fitness, 0, indices, &count, 1, NULL));
}

/* ===================================================================== */
/*  2. parent_selection_tournament_k — Context (user_data) Branches      */
/* ===================================================================== */

/* Branch: ctx == NULL -> uses default prng_range_u64 and local random seed */
void test_core_ctx_null_uses_defaults(void) {
    make_fitness(8, 1.0, 1.0);
    count = 4;
    TEST_ASSERT_EQUAL_INT(GA_OK, parent_selection_tournament_k(
                                     fitness, 8, indices, &count, 2, NULL));
    assert_indices_in_range(indices, 4, 8);
}

/* Branch: ctx != NULL, ctx->prng == NULL, ctx->seed == NULL */
void test_core_ctx_both_fields_null(void) {
    make_fitness(8, 1.0, 1.0);
    count = 4;
    ga_parent_selection_ctx_t ctx = {
        .prng = NULL, .seed = NULL, .user_data = NULL};
    TEST_ASSERT_EQUAL_INT(GA_OK, parent_selection_tournament_k(
                                     fitness, 8, indices, &count, 2, &ctx));
    assert_indices_in_range(indices, 4, 8);
}

/* Branch: ctx != NULL, ctx->prng != NULL, ctx->seed == NULL */
void test_core_ctx_custom_prng_null_seed(void) {
    make_fitness(6, 0.0, 1.0);
    count = 3;
    ga_parent_selection_ctx_t ctx = {
        .prng = det_prng_u64, .seed = NULL, .user_data = NULL};
    TEST_ASSERT_EQUAL_INT(GA_OK, parent_selection_tournament_k(
                                     fitness, 6, indices, &count, 2, &ctx));
    TEST_ASSERT_TRUE(det_calls > 0);
    assert_indices_in_range(indices, 3, 6);
}

/* Branch: ctx != NULL, ctx->prng == NULL, ctx->seed != NULL (mutates caller
 * seed) */
void test_core_ctx_default_prng_custom_seed(void) {
    make_fitness(6, 0.0, 1.0);
    count = 3;
    size_t custom_seed = 0x12345678ULL;
    ga_parent_selection_ctx_t ctx = {
        .prng = NULL, .seed = &custom_seed, .user_data = NULL};
    TEST_ASSERT_EQUAL_INT(GA_OK, parent_selection_tournament_k(
                                     fitness, 6, indices, &count, 2, &ctx));
    TEST_ASSERT_NOT_EQUAL_UINT64(0x12345678ULL, (uint64_t)custom_seed);
    assert_indices_in_range(indices, 3, 6);
}

/* Branch: ctx != NULL, ctx->prng != NULL, ctx->seed != NULL (full determinism)
 */
void test_core_ctx_custom_prng_and_seed_deterministic(void) {
    make_fitness(10, 0.0, 1.0);
    size_t out_a[6] = {0};
    size_t out_b[6] = {0};

    size_t seed_a = 999;
    det_state = 0xCAFEBABEULL;
    ga_parent_selection_ctx_t ctx_a = {
        .prng = det_prng_u64, .seed = &seed_a, .user_data = NULL};
    count = 6;
    TEST_ASSERT_EQUAL_INT(GA_OK, parent_selection_tournament_k(
                                     fitness, 10, out_a, &count, 2, &ctx_a));

    size_t seed_b = 999;
    det_state = 0xCAFEBABEULL;
    ga_parent_selection_ctx_t ctx_b = {
        .prng = det_prng_u64, .seed = &seed_b, .user_data = NULL};
    count = 6;
    TEST_ASSERT_EQUAL_INT(GA_OK, parent_selection_tournament_k(
                                     fitness, 10, out_b, &count, 2, &ctx_b));

    TEST_ASSERT_EQUAL_UINT64(seed_a, seed_b);
    TEST_ASSERT_EQUAL_UINT64_ARRAY(out_a, out_b, 6);
}

/* ===================================================================== */
/*  3. parent_selection_tournament_k — Reshuffle & Tournament Boundaries */
/* ===================================================================== */

/* White-box: *count_ret < pop_size (pop=6, k=2, count=2).
 * Iteration 0: pool_idx (6) > pop_size - k (4) -> TRUE (reshuffle 1), pool_idx
 * -> 2. Iteration 1: pool_idx (2) > pop_size - k (4) -> FALSE (no reshuffle),
 * pool_idx -> 4. */
void test_core_single_pass_no_mid_reshuffle(void) {
    make_fitness(6, 10.0, 10.0); /* 10, 20, 30, 40, 50, 60 */
    count = 2;
    ga_parent_selection_ctx_t ctx = {
        .prng = identity_prng_u64, .seed = &seed, .user_data = NULL};

    TEST_ASSERT_EQUAL_INT(GA_OK, parent_selection_tournament_k(
                                     fitness, 6, indices, &count, 2, &ctx));

    /* Identity shuffle keeps pool = {0,1,2,3,4,5}:
     * Match 1: {0,1} -> winner 1
     * Match 2: {2,3} -> winner 3
     * Only 1 shuffle (5 swaps for pop=6) must occur. */
    TEST_ASSERT_EQUAL_UINT64(5, det_calls);
    TEST_ASSERT_EQUAL_UINT64(1, indices[0]);
    TEST_ASSERT_EQUAL_UINT64(3, indices[1]);
}

/* White-box: non-divisible pop_size=5, k=2, count=3.
 * Match 1 (pool_idx=0..1): pool_idx becomes 2 <= 3 (no reshuffle).
 * Match 2 (pool_idx=2..3): pool_idx becomes 4 > 3 (triggers reshuffle before
 * Match 3). */
void test_core_non_divisible_pop_triggers_early_reshuffle(void) {
    make_fitness(5, 1.0, 1.0); /* 1, 2, 3, 4, 5 */
    count = 3;
    ga_parent_selection_ctx_t ctx = {
        .prng = identity_prng_u64, .seed = &seed, .user_data = NULL};

    TEST_ASSERT_EQUAL_INT(GA_OK, parent_selection_tournament_k(
                                     fitness, 5, indices, &count, 2, &ctx));

    /* 2 shuffles of size 5 = 2 * 4 = 8 PRNG calls.
     * Match 1: {0,1} -> 1; Match 2: {2,3} -> 3; Reshuffle; Match 3: {0,1} -> 1.
     */
    TEST_ASSERT_EQUAL_UINT64(8, det_calls);
    TEST_ASSERT_EQUAL_UINT64(1, indices[0]);
    TEST_ASSERT_EQUAL_UINT64(3, indices[1]);
    TEST_ASSERT_EQUAL_UINT64(1, indices[2]);
}

/* White-box: *count_ret > pop_size (pop=4, k=2, count=5 -> 3 passes). */
void test_core_count_gt_pop_size_multiple_reshuffles(void) {
    make_fitness(4, 1.0, 1.0);
    count = 5;
    ga_parent_selection_ctx_t ctx = {
        .prng = det_prng_u64, .seed = &seed, .user_data = NULL};

    TEST_ASSERT_EQUAL_INT(GA_OK, parent_selection_tournament_k(
                                     fitness, 4, indices, &count, 2, &ctx));

    TEST_ASSERT_EQUAL_UINT64(5, count);
    assert_indices_in_range(indices, 5, 4);
}

/* White-box: k == pop_size (elitism degenerate case).
 * pop_size - k == 0 -> every iteration has pool_idx == pop_size > 0 ->
 * reshuffle every time. */
void test_core_k_eq_pop_size_selects_global_best(void) {
    make_fitness(5, -10.0, 2.5); /* index 4 is strictly highest */
    count = 4;
    ga_parent_selection_ctx_t ctx = {
        .prng = det_prng_u64, .seed = &seed, .user_data = NULL};

    TEST_ASSERT_EQUAL_INT(GA_OK, parent_selection_tournament_k(
                                     fitness, 5, indices, &count, 5, &ctx));

    for (size_t i = 0; i < 4; ++i) {
        TEST_ASSERT_EQUAL_UINT64(4, indices[i]);
    }
}

/* White-box: k == 1, pop_size == 1 boundary. */
void test_core_k1_pop1_boundary(void) {
    fitness[0] = 77.0;
    count = 3;
    ga_parent_selection_ctx_t ctx = {
        .prng = det_prng_u64, .seed = &seed, .user_data = NULL};

    TEST_ASSERT_EQUAL_INT(GA_OK, parent_selection_tournament_k(
                                     fitness, 1, indices, &count, 1, &ctx));

    for (size_t i = 0; i < 3; ++i) {
        TEST_ASSERT_EQUAL_UINT64(0, indices[i]);
    }
}

/* ===================================================================== */
/*  4. Public Preset Wrappers — k = 2, 3, 4                              */
/* ===================================================================== */

void test_tournament_2_delegates(void) {
    make_fitness(8, 0.0, 1.0);
    count = 4;
    ga_parent_selection_ctx_t ctx = {
        .prng = det_prng_u64, .seed = &seed, .user_data = NULL};
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_parent_selection_tournament_2(
                                     fitness, 8, indices, &count, &ctx));
    assert_indices_in_range(indices, 4, 8);
}

void test_tournament_3_delegates(void) {
    make_fitness(9, 0.0, 1.0);
    count = 6;
    ga_parent_selection_ctx_t ctx = {
        .prng = det_prng_u64, .seed = &seed, .user_data = NULL};
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_parent_selection_tournament_3(
                                     fitness, 9, indices, &count, &ctx));
    assert_indices_in_range(indices, 6, 9);
}

void test_tournament_4_delegates(void) {
    make_fitness(8, 0.0, 1.0);
    count = 4;
    ga_parent_selection_ctx_t ctx = {
        .prng = det_prng_u64, .seed = &seed, .user_data = NULL};
    TEST_ASSERT_EQUAL_INT(GA_OK, ga_parent_selection_tournament_4(
                                     fitness, 8, indices, &count, &ctx));
    assert_indices_in_range(indices, 4, 8);
}

void test_tournament_2_null_fitness_propagates(void) {
    count = 4;
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_NULL_POINTER,
        ga_parent_selection_tournament_2(NULL, 8, indices, &count, NULL));
}

void test_tournament_3_k_gt_pop_propagates(void) {
    make_fitness(2, 0.0, 1.0);
    count = 1;
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_INVALID_PARAM,
        ga_parent_selection_tournament_3(fitness, 2, indices, &count, NULL));
}

void test_tournament_4_k_gt_pop_propagates(void) {
    make_fitness(3, 0.0, 1.0);
    count = 1;
    TEST_ASSERT_EQUAL_INT(
        GA_ERR_INVALID_PARAM,
        ga_parent_selection_tournament_4(fitness, 3, indices, &count, NULL));
}

/* ===================================================================== */
/*                             Runner                                    */
/* ===================================================================== */

int main(void) {
    UNITY_BEGIN();

    /* 1. Null & parameter guards */
    RUN_TEST(test_core_null_fitness_returns_null_pointer);
    RUN_TEST(test_core_null_index_list_returns_null_pointer);
    RUN_TEST(test_core_null_count_ret_returns_null_pointer);
    RUN_TEST(test_core_k_zero_returns_invalid_param);
    RUN_TEST(test_core_count_zero_returns_invalid_param);
    RUN_TEST(test_core_k_gt_pop_size_returns_invalid_param);
    RUN_TEST(test_core_pop_size_zero_returns_invalid_param);

    /* 2. Context branches */
    RUN_TEST(test_core_ctx_null_uses_defaults);
    RUN_TEST(test_core_ctx_both_fields_null);
    RUN_TEST(test_core_ctx_custom_prng_null_seed);
    RUN_TEST(test_core_ctx_default_prng_custom_seed);
    RUN_TEST(test_core_ctx_custom_prng_and_seed_deterministic);

    /* 3. Reshuffle & tournament boundaries */
    RUN_TEST(test_core_single_pass_no_mid_reshuffle);
    RUN_TEST(test_core_non_divisible_pop_triggers_early_reshuffle);
    RUN_TEST(test_core_count_gt_pop_size_multiple_reshuffles);
    RUN_TEST(test_core_k_eq_pop_size_selects_global_best);
    RUN_TEST(test_core_k1_pop1_boundary);

    /* 4. Public wrappers */
    RUN_TEST(test_tournament_2_delegates);
    RUN_TEST(test_tournament_3_delegates);
    RUN_TEST(test_tournament_4_delegates);
    RUN_TEST(test_tournament_2_null_fitness_propagates);
    RUN_TEST(test_tournament_3_k_gt_pop_propagates);
    RUN_TEST(test_tournament_4_k_gt_pop_propagates);

    return UNITY_END();
}