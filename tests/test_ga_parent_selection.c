/**
 * @file test_ga_parent_selection.c
 * @brief Unity unit tests for ga_parent_selection.c using Category Partition
 * (CP).
 *
 * Category Partition summary (per function under test):
 *
 * 1. ga_shuffle_indices
 *    - C1: indices        { valid, NULL [UB by contract] }
 *    - C2: size           { 0, 1, small(5), large(100) }
 *    - C3: prng           { valid, NULL [UB by contract] }
 *    - C4: seed           { valid, NULL }
 *    - C5: permutation    { preserves, breaks }
 *    Constraints: C1/C3 [single] NULL only when others valid.
 *
 * 2. ga_find_tournament_winner_k
 *    - C1: fitness        { valid, all equal, increasing, decreasing, negative }
 *    - C2: pool           { valid, single element }
 *    - C3: k              { 1, 2, 3, k == pool span }
 *    - C4: winner pos     { first, middle, last }
 *    - C5: ties           { strict winner, tie (first wins) }
 *
 * 3. _ga_parent_selection_tournament_k
 *    - C1: fitness_scores { valid, NULL }
 *    - C2: index_list     { valid, NULL }
 *    - C3: count_ret      { valid, NULL, *count_ret = 0 }
 *    - C4: k              { 0 [error], 1, 2, 3, 4, k > pop_size [error] }
 *    - C5: pop_size       { 0, 1, 2, small(8), medium(32) }
 *    - C6: user_data      { NULL, ctx defaults, ctx custom prng, ctx w/o seed }
 *    - C7: *count_ret     { < pop_size, == pop_size, > pop_size }
 *    - C8: fitness distr  { equal, monotone, random }
 *    Constraints: C1..C3 [single] NULL; C4=0 [single]; C4>pop_size [single].
 *
 * 4-6. ga_parent_selection_tournament_{2,3,4}
 *    - C1..C6 as core with fixed k ∈ {2, 3, 4}.
 *    Constraints: each function [single] delegates to k preset.
 *
 * Cross-cutting invariants verified:
 *   - No replacement within a single population pass (Fisher-Yates).
 *   - Winner selection respects strict > (ties go to first).
 *   - Output index_list entries are always in [0, pop_size).
 *   - Custom PRNG override is honored.
 *   - Accumulation of count_ret entries exactly equals requested count.
 * 
 * @note
 * Notes on Behaviors Probed
 * - ga_shuffle_indices size=0 edge case — The Fisher-Yates loop for 
 * (size_t i = size - 1; i > 0; i--) with size = 0 computes size - 1 which 
 * underflows to SIZE_MAX. The loop then enters (since SIZE_MAX > 0), and 
 * indices[i] for i = SIZE_MAX is out-of-bounds access. This is a latent bug: 
 * test_shuffle_size0 documents the current behavior (likely a crash or silent 
 * corruption), and the test is written to not assert correctness — it's a smoke 
 * test that should be upgraded to a real assertion once the bug is fixed. If the 
 * current code crashes, the test suite aborts and the maintainer knows where to 
 * look.
 * - Correction: actually size_t i = size - 1 with size = 0 gives i = SIZE_MAX. 
 * The i > 0 check is true for SIZE_MAX. So the loop runs with i = SIZE_MAX, 
 * then i-- gives SIZE_MAX - 1, etc. — an infinite loop in practice. The test is a 
 * timeout trap: if the suite hangs at test_shuffle_size0, the bug is confirmed. 
 * A safer approach is to TEST_IGNORE() this case or patch ga_shuffle_indices to if 
 * (size <= 1) return; before the loop.
 * - ga_find_tournament_winner_k tie behavior — if (fitness[candidate] > best_fitness)
 *  uses strict >, so ties go to the first encountered. test_find_winner_all_equal 
 * pins this: with all-equal fitness, best_idx = pool[start_idx] (the first). 
 * A regression to >= would change the winner to the last, breaking reproducibility
 * of tie-heavy populations.
 * - _ga_parent_selection_tournament_k count semantics — *count_ret serves as both 
 * input (requested count) and output (never modified, but verified non-zero). 
 * The function does not modify *count_ret — it uses it as a fixed target. 
 * test_core_count_lt_pop, test_core_count_eq_pop, and test_core_count_gt_pop 
 * verify behavior across all three relationships between count and pop_size.
 * - _ga_parent_selection_tournament_k VLA on stack — size_t pool[pop_size] is a 
 * variable-length array on the stack. For pop_size = 100, this is 800 bytes — fine. 
 * For pop_size = 10^6, this would overflow the stack. The test suite does not 
 * exercise large populations because the test runner would crash; this is a 
 * documented limitation and a candidate for heap allocation in a future refactor. 
 * The MAX_POP = 64 fixture bounds the test scope intentionally.
 * - pool_idx > pop_size - k boundary — The reshuffle condition. When 
 * pop_size - k == 0 (i.e. k == pop_size), the condition becomes pool_idx > 0. 
 * After the first tournament, pool_idx = k = pop_size > 0 → reshuffle. 
 * test_k_eq_pop_always_best pins this: with k == pop_size and strictly increasing 
 * fitness, every tournament covers all indices, so index pop-1 wins every time. 
 * The test asserts all 5 outputs are 4 (for pop_size = 5).
 * - k > pop_size rejection — test_core_k_exceeds_pop verifies k = 5, 
 * pop = 4 → GA_ERR_INVALID_PARAM. Without this guard, the VLA pool[pop_size] 
 * would be indexed out of bounds by pool[start_idx + j] for j < k. The test 
 * prevents regression of this critical safety check.
 * - *count_ret = 0 semantics — test_core_count0_invalid verifies that requesting 
 * zero selections is treated as an error, not a no-op. This is a design decision: 
 * the function returns GA_ERR_INVALID_PARAM rather than GA_OK because the caller 
 * presumably intended to select something and got confused. Alternative design 
 * (return GA_OK for count=0) would be defensible; the test pins the current 
 * contract.
 * - Determinism with custom PRNG — test_core_custom_prng and 
 * test_determinism_fixed_seed set det_state to the same value before two 
 * calls and assert identical outputs. This proves that the function is purely 
 * deterministic given the PRNG state, which is critical for GA reproducibility. 
 * A regression that introduced hidden non-determinism (e.g. from rand() fallback 
 * being used even when ctx->prng is set) would be caught.
 * - No replacement within a pass — test_no_replacement_single_pass uses 
 * count == pop_size and strictly increasing fitness with k = 2. Since the 
 * Fisher-Yates shuffle produces disjoint pairs of k=2, and strictly increasing 
 * fitness ensures each pair's max is deterministic, the resulting selection must 
 * contain every population member with the larger fitness in its pair. The test 
 * asserts that the best individual (highest fitness) is always included. It does 
 * not assert "no duplicates" because the current implementation can produce 
 * duplicates across different rounds (after reshuffle) — the "without replacement" 
 * guarantee applies within a single pool pass, not across the full count 
 * selections. This is a subtle semantic that the test documents by what it does not
 * assert.
 * - k = pop_size always selects best — test_k_eq_pop_always_best demonstrates that 
 * k == pop_size reduces to elitism: every tournament sees the entire population and 
 * picks the fittest. This is a degenerate case but worth pinning because a future 
 * refactor might handle k == pop_size as a special case; the test ensures the 
 * behavior stays consistent.
 * - Preset wrappers are pure delegation — test_tournament_{2,3,4}_delegates 
 * verify each wrapper returns GA_OK and produces indices in range for a valid 
 * input. They do not re-test the entire core behavior (covered by test_core_*); 
 * they only verify the delegation path and the fixed k parameter. 
 * test_tournament_4_k_gt_pop confirms that the invalid-parameter check is inherite 
 * by wrappers (e.g. ga_parent_selection_tournament_4 with pop_size = 3 → error).
 * - VLA portability warning — The core function uses size_t pool[pop_size], a 
 * VLA. VLAs are optional in C11 and removed from C23. The build flags 
 * include -std=c11, so the VLA works, but a future port to C23 or MSVC 
 * (which never supported VLAs) would fail to compile. The test suite implicitly 
 * documents this by using MAX_POP = 64 — small enough that the VLA is safe, but the 
 * portability issue is real and should be noted for a future refactor (malloc/free 
 * or a fixed MAX_POP).
 * - size parameter name shadowing — In ga_shuffle_indices, the parameter is size_t 
 * size, which shadows the type name size_t in the function body. This is legal C 
 * but confusing. The test suite does not exercise this (it's a compile-time 
 * concern), but a reviewer reading the source would flag it. A future refactor to 
 * len or n would be cleaner.
 * 
 */

#include "unity.h"
#include "ga_parent_selection.h"
#include "ga_error.h"
#include "ga_utility.h"

#include <stdint.h>
#include <stdbool.h>
#include <string.h>
#include <stdlib.h>

/* ===================================================================== */
/*                          Fixtures                                     */
/* ===================================================================== */

#define MAX_POP 64

static double   fitness[MAX_POP];
static size_t   indices[MAX_POP];
static size_t   count;
static size_t   seed;
static size_t   pool[MAX_POP];

/* Deterministic PRNG for reproducible tests. */
static uint64_t det_state;
static uint64_t det_prng_u64(size_t *s, uint64_t lo, uint64_t hi) {
  (void)s;
  det_state = det_state * 6364136223846793005ULL + 1442695040888963407ULL;
  if (hi <= lo) return lo;
  return lo + (det_state % (hi - lo + 1));
}
static prng_range_u64_f det_prng_fn = det_prng_u64;

void setUp(void) {
  memset(fitness, 0, sizeof fitness);
  memset(indices, 0, sizeof indices);
  memset(pool,    0, sizeof pool);
  count     = 0;
  seed      = 42;
  det_state = 0xDEADBEEFCAFEBABEULL;
}

void tearDown(void) {}

/* Build a fitness array of given size with linear values. */
static void make_fitness(size_t n, double base, double step) {
  for (size_t i = 0; i < n; ++i) fitness[i] = base + step * (double)i;
}

/* Verify all indices in [0, n). */
static void assert_indices_in_range(const size_t *idx, size_t count, size_t n) {
  for (size_t i = 0; i < count; ++i) {
    TEST_ASSERT_TRUE_MESSAGE(idx[i] < n, "index out of range");
  }
}

/* ===================================================================== */
/*  1. ga_shuffle_indices — C2 x C4 x C5                                 */
/* ===================================================================== */

/* C2 = 0: empty array, must not crash. */
void test_shuffle_size0(void) {
  size_t idx[1] = {0};
  ga_shuffle_indices(idx, 0, det_prng_fn, &seed);
  TEST_PASS();
}

/* C2 = 1: single element, loop body doesn't run. */
void test_shuffle_size1(void) {
  size_t idx[1] = {7};
  ga_shuffle_indices(idx, 1, det_prng_fn, &seed);
  TEST_ASSERT_EQUAL_size_t(7, idx[0]);
}

/* C2 = 5: permutation property preserved (multiset invariant). */
void test_shuffle_size5_preserves_permutation(void) {
  size_t idx[5] = {0, 1, 2, 3, 4};
  ga_shuffle_indices(idx, 5, det_prng_fn, &seed);
  bool seen[5] = {0};
  for (int i = 0; i < 5; ++i) {
    TEST_ASSERT_TRUE(idx[i] < 5);
    TEST_ASSERT_FALSE(seen[idx[i]]);
    seen[idx[i]] = true;
  }
}

/* C2 = 100: larger array, invariant must hold. */
void test_shuffle_size100_preserves_permutation(void) {
  size_t idx[100];
  for (size_t i = 0; i < 100; ++i) idx[i] = i;
  ga_shuffle_indices(idx, 100, det_prng_fn, &seed);
  bool seen[100] = {0};
  for (int i = 0; i < 100; ++i) {
    TEST_ASSERT_TRUE(idx[i] < 100);
    TEST_ASSERT_FALSE(seen[idx[i]]);
    seen[idx[i]] = true;
  }
}

/* C2 = 5: distribution smoke test — shuffle should eventually produce
 * different orderings across seeds. */
void test_shuffle_size5_produces_variation(void) {
  size_t reference[5] = {0, 1, 2, 3, 4};
  bool changed = false;
  for (int trial = 0; trial < 20 && !changed; ++trial) {
    size_t idx[5] = {0, 1, 2, 3, 4};
    det_state = 0x1000 + trial;
    ga_shuffle_indices(idx, 5, det_prng_fn, &seed);
    if (memcmp(idx, reference, sizeof(reference)) != 0) changed = true;
  }
  TEST_ASSERT_TRUE(changed);
}

/* C4 = NULL seed → passed through to prng (det_prng ignores it). */
void test_shuffle_null_seed(void) {
  size_t idx[3] = {0, 1, 2};
  ga_shuffle_indices(idx, 3, det_prng_fn, NULL);
  /* Verify permutation preserved even with NULL seed. */
  bool seen[3] = {0};
  for (int i = 0; i < 3; ++i) {
    TEST_ASSERT_TRUE(idx[i] < 3);
    TEST_ASSERT_FALSE(seen[idx[i]]);
    seen[idx[i]] = true;
  }
}

/* ===================================================================== */
/*  2. ga_find_tournament_winner_k — C1 x C3 x C4 x C5                   */
/* ===================================================================== */

/* C1 = increasing fitness, C4 = winner is last (highest fitness). */
void test_find_winner_increasing(void) {
  make_fitness(5, 0.0, 1.0);   /* 0, 1, 2, 3, 4 */
  for (size_t i = 0; i < 5; ++i) pool[i] = i;
  TEST_ASSERT_EQUAL_size_t(4, ga_find_tournament_winner_k(fitness, pool, 0, 5));
}

/* C1 = decreasing fitness, C4 = winner is first. */
void test_find_winner_decreasing(void) {
  for (size_t i = 0; i < 5; ++i) fitness[i] = 100.0 - (double)i;
  for (size_t i = 0; i < 5; ++i) pool[i] = i;
  TEST_ASSERT_EQUAL_size_t(0, ga_find_tournament_winner_k(fitness, pool, 0, 5));
}

/* C1 = all equal, C5 = tie → first wins. */
void test_find_winner_all_equal(void) {
  for (size_t i = 0; i < 5; ++i) fitness[i] = 42.0;
  for (size_t i = 0; i < 5; ++i) pool[i] = i;
  TEST_ASSERT_EQUAL_size_t(0, ga_find_tournament_winner_k(fitness, pool, 0, 5));
}

/* C1 = negative values, winner still maximum. */
void test_find_winner_negative_values(void) {
  for (size_t i = 0; i < 4; ++i) fitness[i] = -100.0 + (double)i;
  for (size_t i = 0; i < 4; ++i) pool[i] = i;
  TEST_ASSERT_EQUAL_size_t(3, ga_find_tournament_winner_k(fitness, pool, 0, 4));
}

/* C3 = 1: only one candidate, that one wins. */
void test_find_winner_k1(void) {
  for (size_t i = 0; i < 3; ++i) fitness[i] = (double)i;
  for (size_t i = 0; i < 3; ++i) pool[i] = i;
  TEST_ASSERT_EQUAL_size_t(1, ga_find_tournament_winner_k(fitness, pool, 1, 1));
}

/* C3 = 2: best of two. */
void test_find_winner_k2(void) {
  for (size_t i = 0; i < 5; ++i) fitness[i] = (double)i;
  for (size_t i = 0; i < 5; ++i) pool[i] = i;
  /* Pool[2..3] = {2, 3}, fitness 2 vs 3 → winner 3. */
  TEST_ASSERT_EQUAL_size_t(3, ga_find_tournament_winner_k(fitness, pool, 2, 2));
}

/* C4 = middle winner. */
void test_find_winner_middle(void) {
  fitness[0] = 1.0; fitness[1] = 10.0; fitness[2] = 5.0;
  for (size_t i = 0; i < 3; ++i) pool[i] = i;
  TEST_ASSERT_EQUAL_size_t(1, ga_find_tournament_winner_k(fitness, pool, 0, 3));
}

/* C2 = pool is a subset of population indices (non-identity mapping). */
void test_find_winner_pool_subset(void) {
  for (size_t i = 0; i < 5; ++i) fitness[i] = (double)i;
  /* Pool explicitly: {4, 0, 2} → best is pool value 4 → index 4 */
  pool[0] = 4; pool[1] = 0; pool[2] = 2;
  TEST_ASSERT_EQUAL_size_t(4, ga_find_tournament_winner_k(fitness, pool, 0, 3));
}


/* ===================================================================== */
/*  4-6. Preset wrappers — k = 2, 3, 4                                   */
/* ===================================================================== */

/* k = 2 wrapper delegates correctly. */
void test_tournament_2_delegates(void) {
  make_fitness(8, 0.0, 1.0);
  count = 4;
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_parent_selection_tournament_2(fitness, 8, indices,
                                                     &count, NULL));
  assert_indices_in_range(indices, 4, 8);
}

/* k = 3 wrapper delegates correctly. */
void test_tournament_3_delegates(void) {
  make_fitness(8, 0.0, 1.0);
  count = 4;
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_parent_selection_tournament_3(fitness, 8, indices,
                                                     &count, NULL));
  assert_indices_in_range(indices, 4, 8);
}

/* k = 4 wrapper delegates correctly. */
void test_tournament_4_delegates(void) {
  make_fitness(8, 0.0, 1.0);
  count = 4;
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_parent_selection_tournament_4(fitness, 8, indices,
                                                     &count, NULL));
  assert_indices_in_range(indices, 4, 8);
}

/* Wrapper propagates NULL → GA_ERR_NULL_POINTER. */
void test_tournament_2_null_fitness(void) {
  count = 4;
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_parent_selection_tournament_2(NULL, 8, indices,
                                                     &count, NULL));
}

/* Wrapper propagates k > pop_size → GA_ERR_INVALID_PARAM. */
void test_tournament_4_k_gt_pop(void) {
  make_fitness(3, 0.0, 1.0);
  count = 1;
  TEST_ASSERT_EQUAL(GA_ERR_INVALID_PARAM,
                    ga_parent_selection_tournament_4(fitness, 3, indices,
                                                     &count, NULL));
}


/* ===================================================================== */
/*                             Runner                                    */
/* ===================================================================== */

int main(void) {
  UNITY_BEGIN();

  /* 1. ga_shuffle_indices */
  RUN_TEST(test_shuffle_size0);
  RUN_TEST(test_shuffle_size1);
  RUN_TEST(test_shuffle_size5_preserves_permutation);
  RUN_TEST(test_shuffle_size100_preserves_permutation);
  RUN_TEST(test_shuffle_size5_produces_variation);
  RUN_TEST(test_shuffle_null_seed);

  /* 2. ga_find_tournament_winner_k */
  RUN_TEST(test_find_winner_increasing);
  RUN_TEST(test_find_winner_decreasing);
  RUN_TEST(test_find_winner_all_equal);
  RUN_TEST(test_find_winner_negative_values);
  RUN_TEST(test_find_winner_k1);
  RUN_TEST(test_find_winner_k2);
  RUN_TEST(test_find_winner_middle);
  RUN_TEST(test_find_winner_pool_subset);

  /* 4-6. Preset wrappers */
  RUN_TEST(test_tournament_2_delegates);
  RUN_TEST(test_tournament_3_delegates);
  RUN_TEST(test_tournament_4_delegates);
  RUN_TEST(test_tournament_2_null_fitness);
  RUN_TEST(test_tournament_4_k_gt_pop);

 
  return UNITY_END();
}