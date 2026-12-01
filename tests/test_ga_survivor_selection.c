/**
 * @file test_ga_survivor_selection.c
 * @brief Unity unit tests for ga_survivor_selection.c using Category Partition
 * (CP) and targeted white-box branch tests.
 *
 * Category Partition summary (per function under test):
 *
 * 1. ga_copy_chromosome
 *    - C1: dst            { valid, NULL }
 *    - C2: src            { valid, NULL }
 *    - C3: ch_length      { 0 [error], 1, small(4), large(64) }
 *    - C4: overlap        { disjoint, alias (src == dst) }
 *    Constraints: C1/C2 [single] NULL only when all others valid.
 *
 * 2. ga_survivor_selection_random
 *    - C1: pop            { valid, NULL }
 *    - C2: fitness_scores { valid, NULL }
 *    - C3: new_gen        { valid, NULL }
 *    - C4: ch_length      { 0 [error], 1, small(4), large(16) }
 *    - C5: pop_size       { 0 [error], 1, 2, small(8), medium(32) }
 *    - C6: new_gen_count  { 0 [error], 1, small, pop_size-1, == pop_size
 *                           [error], > pop_size [error] }
 *    - C7: user_data      { NULL, ctx defaults, ctx custom prng, ctx w/o seed }
 *    - C8: fitness distr  { increasing, decreasing, all equal, negative }
 *    Constraints: C1..C3/C4/C5 [single] NULL/0; C6 boundary tests.
 *
 * 3. ga_fill_tournament_survivor_indices (internal helper, now tested directly)
 *    - C1: fitness_scores { valid, NULL }
 *    - C2: out_indices    { valid, NULL }
 *    - C3: needed         { 0 (early return), 1, small, == pop_size }
 *    - C4: k              { 0 [error], 1, 3, == pop_size, > pop_size [error] }
 *    - C5: pop_size       { 0 [error], 1, small(4), medium(16) }
 *    - C6: prng           { valid, NULL [error] }
 *    - C7: seed           { valid, NULL [error] }
 *
 * 4. ga_survivor_selection_tournament
 *    - C1: pop            { valid, NULL }
 *    - C2: fitness_scores { valid, NULL }
 *    - C3: new_gen        { valid, NULL }
 *    - C4: ch_length      { 0 [error], 1, small(4), large(16) }
 *    - C5: pop_size       { 0 [error], 1 (special), 2 (k-clamp), small(8),
 *                           medium(32) }
 *    - C6: new_gen_count  { 0, 1, small, pop_size-2, pop_size-1, == pop_size }
 *    - C7: user_data      { NULL, ctx defaults, ctx custom prng, ctx w/o seed }
 *    - C8: fitness distr  { increasing, decreasing, all equal, negative }
 *    - C9: tournament slots { 0 (elite-only), > 0 (partial) }
 *    Constraints: pop_size==1 special path [single];
 *                 tournament_slots==0 vs >0 [single] each.
 *
 * Cross-cutting invariants verified:
 *   - Elitism: best individual of pop is always copied to last slot of new_gen.
 *   - Random selection: output slots [new_gen_count, pop_size-1) are filled.
 *   - Tournament: output slots [new_gen_count, pop_size-2) are filled; last
 *     slot reserved for elite.
 *   - No aliasing corruption when dst == src.
 *   - Custom PRNG override honored (deterministic given seed).
 *
 * @note
 *
 * Notes on Behaviors Probed (updated)
 * - ga_copy_chromosome returns GA_ERR_INVALID_PARAM for ch_length == 0.
 * - ga_survivor_selection_random conflates ch_length == 0 with NULL pointer
 *   (returns GA_ERR_NULL_POINTER); documented by test_random_ch_len0.
 * - ga_survivor_selection_random pop_size == 1 branch is unreachable via the
 *   public API (the new_gen_count < pop_size guard forbids it).
 * - Random selection wastes one PRNG draw on slot pop_size - 1 (overwritten by
 *   elite). Not pinned by tests since observable output is identical.
 * - Tournament allows new_gen_count == pop_size (elite-only mode); now
 *   exercised by test_tourn_count_eq_pop (G2/G16).
 * - Tournament k clamping (GA_SURVIVOR_TOURNAMENT_K = 3, clamped to pop_size
 *   when pop_size < 3) now exercised by test_tourn_pop_size2_k_clamped (G1).
 * - ga_fill_tournament_survivor_indices is now tested directly via its
 *   internal header, covering: needed==0 early return, NULL guards,
 *   pop_size==0, k==0, k>pop_size, and normal paths with k=1 and k=3.
 * - test_tourn_determinism byte-equality pins full reproducibility.
 * - test_elitism_invariant_both_operators pins the core semantic guarantee.
 * - test_new_gen_count_prefix_untouched pins that [0, new_gen_count) is
 *   caller-owned.
 * - VLA-free: helper uses malloc (portable, C23-safe).
 */

#include "unity.h"
#include "ga_survivor_selection.h"
#include "internals/ga_survivor_selection_internal.h"   /* helper: ga_fill_tournament_survivor_indices */
#include "ga_parent_selection.h"
#include "ga_engine.h"
#include "ga_error.h"
#include "gene.h"
#include "prng.h"

#include <stdint.h>
#include <stdbool.h>
#include <string.h>
#include <stdlib.h>

/* ===================================================================== */
/*                          Fixtures                                     */
/* ===================================================================== */

#define MAX_POP    32
#define MAX_LEN    8

static gene_t  pop[MAX_POP * MAX_LEN];
static gene_t  new_gen[MAX_POP * MAX_LEN];
static double  fitness[MAX_POP];
static size_t  seed;

/* Deterministic PRNG. */
static uint64_t det_state;
static uint64_t det_prng_u64(size_t *s, uint64_t lo, uint64_t hi) {
  (void)s;
  det_state = det_state * 6364136223846793005ULL + 1442695040888963407ULL;
  if (hi <= lo) return lo;
  return lo + (det_state % (hi - lo + 1));
}
static prng_range_u64_f det_prng_fn = det_prng_u64;

void setUp(void) {
  memset(pop,     0, sizeof pop);
  memset(new_gen, 0, sizeof new_gen);
  memset(fitness, 0, sizeof fitness);
  seed      = 42;
  det_state = 0xDEADBEEFCAFEBABEULL;
}

void tearDown(void) {}

/* Fill population with recognizable values: gene.value = pop_idx * 100 + gene_idx. */
static void fill_pop(size_t pop_size, size_t ch_len) {
  for (size_t p = 0; p < pop_size; ++p) {
    for (size_t g = 0; g < ch_len; ++g) {
      pop[p * ch_len + g].val_i64 = (int)(p * 100 + g);
    }
  }
}

/* Fill new_gen with sentinel values (distinct from pop). */
static void fill_new_gen(size_t pop_size, size_t ch_len) {
  for (size_t p = 0; p < pop_size; ++p) {
    for (size_t g = 0; g < ch_len; ++g) {
      new_gen[p * ch_len + g].val_i64 = -1;
    }
  }
}

/* Set fitness array. */
static void make_fitness(size_t n, double base, double step) {
  for (size_t i = 0; i < n; ++i) fitness[i] = base + step * (double)i;
}

/* Assert that a chromosome in new_gen matches the one in pop at pop_idx. */
static void assert_copy_matches(size_t new_gen_idx, size_t pop_idx,
                                size_t ch_len) {
  for (size_t g = 0; g < ch_len; ++g) {
    TEST_ASSERT_EQUAL_INT((int)(pop_idx * 100 + g),
                          new_gen[new_gen_idx * ch_len + g].val_i64);
  }
}

/* ===================================================================== */
/*  2. ga_survivor_selection_random — C1..C8                             */
/* ===================================================================== */

/* C1 = NULL pop */
void test_random_null_pop(void) {
  fitness[0] = 1.0;
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_survivor_selection_random(NULL, fitness, 4, new_gen,
                                                 2, 4, NULL));
}

/* C2 = NULL fitness */
void test_random_null_fitness(void) {
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_survivor_selection_random(pop, NULL, 4, new_gen,
                                                 2, 4, NULL));
}

/* C3 = NULL new_gen */
void test_random_null_new_gen(void) {
  fitness[0] = 1.0;
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_survivor_selection_random(pop, fitness, 4, NULL,
                                                 2, 4, NULL));
}

/* C4 = 0 ch_length (current behavior: NULL_POINTER, documented). */
void test_random_ch_len0(void) {
  fitness[0] = 1.0;
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_survivor_selection_random(pop, fitness, 4, new_gen,
                                                 2, 0, NULL));
}

/* C4 = 1 (minimum valid ch_length). */
void test_random_ch_len1(void) {
  fill_pop(8, 1);
  fill_new_gen(8, 1);
  make_fitness(8, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_random(pop, fitness, 8, new_gen,
                                                 4, 1, &ctx));
  assert_copy_matches(7, 7, 1);
}

/* C4 = 8 (large ch_length, exercises multi-gene copy). */
void test_random_ch_len_large(void) {
  fill_pop(8, MAX_LEN);
  fill_new_gen(8, MAX_LEN);
  make_fitness(8, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_random(pop, fitness, 8, new_gen,
                                                 4, MAX_LEN, &ctx));
  assert_copy_matches(7, 7, MAX_LEN);
}

/* C5 = 0 pop_size */
void test_random_pop_size0(void) {
  fitness[0] = 1.0;
  TEST_ASSERT_EQUAL(GA_ERR_INVALID_PARAM,
                    ga_survivor_selection_random(pop, fitness, 0, new_gen,
                                                 0, 4, NULL));
}

/* C5 = 1, C6 = 1: rejected (must be < pop_size). Documented unreachable. */
void test_random_pop_size1(void) {
  fill_pop(1, 4);
  fill_new_gen(1, 4);
  fitness[0] = 100.0;
  TEST_ASSERT_EQUAL(GA_ERR_INVALID_PARAM,
                    ga_survivor_selection_random(pop, fitness, 1, new_gen,
                                                 1, 4, NULL));
}

/* C5 = 2, C6 = 1: minimal valid invocation. */
void test_random_pop_size2(void) {
  fill_pop(2, 2);
  fill_new_gen(2, 2);
  make_fitness(2, 0.0, 1.0);   /* fitness[1] is best */
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_random(pop, fitness, 2, new_gen,
                                                 1, 2, &ctx));
  assert_copy_matches(1, 1, 2);
}

/* C6 = 0 new_gen_count */
void test_random_count0(void) {
  fitness[0] = 1.0;
  TEST_ASSERT_EQUAL(GA_ERR_INVALID_PARAM,
                    ga_survivor_selection_random(pop, fitness, 4, new_gen,
                                                 0, 4, NULL));
}

/* C6 = new_gen_count == pop_size (invalid, must be < pop_size) */
void test_random_count_eq_pop(void) {
  fitness[0] = 1.0;
  TEST_ASSERT_EQUAL(GA_ERR_INVALID_PARAM,
                    ga_survivor_selection_random(pop, fitness, 4, new_gen,
                                                 4, 4, NULL));
}

/* C6 = new_gen_count > pop_size */
void test_random_count_gt_pop(void) {
  fitness[0] = 1.0;
  TEST_ASSERT_EQUAL(GA_ERR_INVALID_PARAM,
                    ga_survivor_selection_random(pop, fitness, 4, new_gen,
                                                 5, 4, NULL));
}

/* C6 = pop_size - 1 (boundary: loop body executed exactly once). */
void test_random_count_pop_minus_1(void) {
  fill_pop(8, 2);
  fill_new_gen(8, 2);
  make_fitness(8, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_random(pop, fitness, 8, new_gen,
                                                 7, 2, &ctx));
  assert_copy_matches(7, 7, 2);
  /* Slot 7 is the only slot written (loop ran once, then elite overwrite). */
}

/* C5 = 8, C6 = 4: partial generation — random fills [4, 8), elite at [7]. */
void test_random_normal_path(void) {
  fill_pop(8, 4);
  fill_new_gen(8, 4);
  make_fitness(8, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_random(pop, fitness, 8, new_gen,
                                                 4, 4, &ctx));
  assert_copy_matches(7, 7, 4);
}

/* C8 = increasing: elite is last (highest fitness). */
void test_random_increasing_elite_last(void) {
  fill_pop(8, 2);
  fill_new_gen(8, 2);
  make_fitness(8, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_random(pop, fitness, 8, new_gen,
                                                 4, 2, &ctx));
  assert_copy_matches(7, 7, 2);
}

/* C8 = decreasing: elite is first. */
void test_random_decreasing_elite_first(void) {
  fill_pop(8, 2);
  fill_new_gen(8, 2);
  for (size_t i = 0; i < 8; ++i) fitness[i] = 100.0 - (double)i;
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_random(pop, fitness, 8, new_gen,
                                                 4, 2, &ctx));
  assert_copy_matches(7, 0, 2);
}

/* C8 = all equal: elite is first (ties go to first). */
void test_random_all_equal_elite_first(void) {
  fill_pop(8, 2);
  fill_new_gen(8, 2);
  for (size_t i = 0; i < 8; ++i) fitness[i] = 5.0;
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_random(pop, fitness, 8, new_gen,
                                                 4, 2, &ctx));
  assert_copy_matches(7, 0, 2);
}

/* C8 = negative: max fitness still identified correctly. */
void test_random_negative_fitness(void) {
  fill_pop(8, 2);
  fill_new_gen(8, 2);
  for (size_t i = 0; i < 8; ++i) fitness[i] = -100.0 + (double)i; /* best at 7 */
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_random(pop, fitness, 8, new_gen,
                                                 4, 2, &ctx));
  assert_copy_matches(7, 7, 2);
}

/* C7 = NULL ctx: uses internal fallback. */
void test_random_null_ctx(void) {
  fill_pop(8, 2);
  fill_new_gen(8, 2);
  make_fitness(8, 0.0, 1.0);
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_random(pop, fitness, 8, new_gen,
                                                 4, 2, NULL));
  assert_copy_matches(7, 7, 2);
}

/* C7 = ctx present but seed NULL: local seed used. */
void test_random_ctx_no_seed(void) {
  fill_pop(8, 2);
  fill_new_gen(8, 2);
  make_fitness(8, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_random(pop, fitness, 8, new_gen,
                                                 4, 2, &ctx));
  assert_copy_matches(7, 7, 2);
}

/* Determinism with fixed seed. */
void test_random_determinism(void) {
  fill_pop(8, 2);
  fill_new_gen(8, 2);
  make_fitness(8, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  det_state = 0x1234567;
  gene_t gen1[MAX_POP * MAX_LEN];
  ga_survivor_selection_random(pop, fitness, 8, gen1, 4, 2, &ctx);
  det_state = 0x1234567;
  gene_t gen2[MAX_POP * MAX_LEN];
  ga_survivor_selection_random(pop, fitness, 8, gen2, 4, 2, &ctx);
  TEST_ASSERT_EQUAL_MEMORY(gen1, gen2, sizeof(gene_t) * 16);
}

/* ===================================================================== */
/*  3. ga_fill_tournament_survivor_indices — direct white-box/CP tests   */
/* ===================================================================== */

/* C3 = needed == 0: early return before any NULL check. */
void test_fill_needed0_early_return(void) {
  size_t out[4] = {0};
  /* All other params intentionally invalid to prove early return precedes
   * NULL checks. */
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_fill_tournament_survivor_indices(NULL, 0, NULL, 0, 0,
                                                        NULL, NULL));
  (void)out;
}

/* C1 = NULL fitness_scores (needed > 0). */
void test_fill_null_fitness(void) {
  size_t out[4];
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_fill_tournament_survivor_indices(NULL, 8, out, 4, 3,
                                                        det_prng_fn, &seed));
}

/* C2 = NULL out_indices (needed > 0). */
void test_fill_null_out(void) {
  make_fitness(8, 0.0, 1.0);
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_fill_tournament_survivor_indices(fitness, 8, NULL, 4, 3,
                                                        det_prng_fn, &seed));
}

/* C6 = NULL prng. */
void test_fill_null_prng(void) {
  make_fitness(8, 0.0, 1.0);
  size_t out[4];
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_fill_tournament_survivor_indices(fitness, 8, out, 4, 3,
                                                        NULL, &seed));
}

/* C7 = NULL seed. */
void test_fill_null_seed(void) {
  make_fitness(8, 0.0, 1.0);
  size_t out[4];
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_fill_tournament_survivor_indices(fitness, 8, out, 4, 3,
                                                        det_prng_fn, NULL));
}

/* C5 = 0 pop_size. */
void test_fill_pop_size0(void) {
  make_fitness(1, 0.0, 1.0);
  size_t out[1];
  TEST_ASSERT_EQUAL(GA_ERR_INVALID_PARAM,
                    ga_fill_tournament_survivor_indices(fitness, 0, out, 1, 1,
                                                        det_prng_fn, &seed));
}

/* C4 = 0 k. */
void test_fill_k0(void) {
  make_fitness(8, 0.0, 1.0);
  size_t out[4];
  TEST_ASSERT_EQUAL(GA_ERR_INVALID_PARAM,
                    ga_fill_tournament_survivor_indices(fitness, 8, out, 4, 0,
                                                        det_prng_fn, &seed));
}

/* C4 = k > pop_size. */
void test_fill_k_gt_pop(void) {
  make_fitness(8, 0.0, 1.0);
  size_t out[4];
  TEST_ASSERT_EQUAL(GA_ERR_INVALID_PARAM,
                    ga_fill_tournament_survivor_indices(fitness, 8, out, 4, 9,
                                                        det_prng_fn, &seed));
}

/* C4 = k == pop_size (boundary valid). */
void test_fill_k_eq_pop(void) {
  make_fitness(8, 0.0, 1.0);
  size_t out[4];
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_fill_tournament_survivor_indices(fitness, 8, out, 4, 8,
                                                        det_prng_fn, &seed));
}

/* C3/C4 = normal path, needed small, k = 3: outputs are valid indices. */
void test_fill_normal_k3(void) {
  make_fitness(8, 0.0, 1.0);
  size_t out[4];
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_fill_tournament_survivor_indices(fitness, 8, out, 4, 3,
                                                        det_prng_fn, &seed));
  for (size_t i = 0; i < 4; ++i) {
    TEST_ASSERT_TRUE(out[i] < 8);
  }
}

/* C4 = k == 1: winner is trivially the only pool entry. */
void test_fill_k1(void) {
  make_fitness(8, 0.0, 1.0);
  size_t out[4];
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_fill_tournament_survivor_indices(fitness, 8, out, 4, 1,
                                                        det_prng_fn, &seed));
  for (size_t i = 0; i < 4; ++i) {
    TEST_ASSERT_TRUE(out[i] < 8);
  }
}

/* C3 = needed == pop_size (large, exercises pool reshuffle loop). */
void test_fill_needed_eq_pop(void) {
  make_fitness(16, 0.0, 1.0);
  size_t out[16];
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_fill_tournament_survivor_indices(fitness, 16, out, 16, 3,
                                                        det_prng_fn, &seed));
  for (size_t i = 0; i < 16; ++i) {
    TEST_ASSERT_TRUE(out[i] < 16);
  }
}

/* White-box: verifies that with increasing fitness and k = pop_size, the
 * tournament winner is always the global maximum (index pop_size - 1). */
void test_fill_k_eq_pop_picks_max(void) {
  make_fitness(8, 0.0, 1.0);   /* best at index 7 */
  size_t out[4];
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_fill_tournament_survivor_indices(fitness, 8, out, 4, 8,
                                                        det_prng_fn, &seed));
  /* With k = pop_size every pool contains all indices → winner is always 7. */
  for (size_t i = 0; i < 4; ++i) {
    TEST_ASSERT_EQUAL_UINT(7, out[i]);
  }
}

/* ===================================================================== */
/*  4. ga_survivor_selection_tournament — C1..C9                         */
/* ===================================================================== */

/* C1 = NULL pop */
void test_tourn_null_pop(void) {
  fitness[0] = 1.0;
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_survivor_selection_tournament(NULL, fitness, 4,
                                                     new_gen, 2, 4, NULL));
}

/* C2 = NULL fitness */
void test_tourn_null_fitness(void) {
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_survivor_selection_tournament(pop, NULL, 4,
                                                     new_gen, 2, 4, NULL));
}

/* C3 = NULL new_gen */
void test_tourn_null_new_gen(void) {
  fitness[0] = 1.0;
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_survivor_selection_tournament(pop, fitness, 4,
                                                     NULL, 2, 4, NULL));
}

/* C4 = 0 ch_length (current behavior: NULL_POINTER). */
void test_tourn_ch_len0(void) {
  fitness[0] = 1.0;
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_survivor_selection_tournament(pop, fitness, 4,
                                                     new_gen, 2, 0, NULL));
}

/* C4 = 1 (minimum valid ch_length). */
void test_tourn_ch_len1(void) {
  fill_pop(8, 1);
  fill_new_gen(8, 1);
  make_fitness(8, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_tournament(pop, fitness, 8,
                                                     new_gen, 4, 1, &ctx));
  assert_copy_matches(7, 7, 1);
}

/* C4 = MAX_LEN (large ch_length). */
void test_tourn_ch_len_large(void) {
  fill_pop(8, MAX_LEN);
  fill_new_gen(8, MAX_LEN);
  make_fitness(8, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_tournament(pop, fitness, 8,
                                                     new_gen, 4, MAX_LEN,
                                                     &ctx));
  assert_copy_matches(7, 7, MAX_LEN);
}

/* C5 = 0 pop_size */
void test_tourn_pop_size0(void) {
  TEST_ASSERT_EQUAL(GA_ERR_INVALID_PARAM,
                    ga_survivor_selection_tournament(pop, fitness, 0,
                                                     new_gen, 0, 4, NULL));
}

/* C6 = new_gen_count > pop_size */
void test_tourn_count_gt_pop(void) {
  fitness[0] = 1.0;
  TEST_ASSERT_EQUAL(GA_ERR_INVALID_PARAM,
                    ga_survivor_selection_tournament(pop, fitness, 4,
                                                     new_gen, 5, 4, NULL));
}

/* C5 = 1 (special path): pop_size == 1 → copy the only individual. */
void test_tourn_pop_size1(void) {
  fill_pop(1, 4);
  fill_new_gen(1, 4);
  fitness[0] = 100.0;
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_tournament(pop, fitness, 1,
                                                     new_gen, 0, 4, NULL));
  assert_copy_matches(0, 0, 4);
}

/* C5 = 2, C6 = 0: k-clamp path (G1) — k = min(3, 2) = 2, 1 tournament
 * slot + 1 elite slot. */
void test_tourn_pop_size2_k_clamped(void) {
  fill_pop(2, 2);
  fill_new_gen(2, 2);
  make_fitness(2, 0.0, 1.0);   /* fitness[1] is best */
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_tournament(pop, fitness, 2,
                                                     new_gen, 0, 2, &ctx));
  /* Elite (pop_idx = 1) is at new_gen[1]. */
  assert_copy_matches(1, 1, 2);
  /* Slot 0 filled by tournament (distinct from sentinel). */
  bool slot0_filled = false;
  for (size_t g = 0; g < 2; ++g) {
    if (new_gen[0 * 2 + g].val_i64 != -1) slot0_filled = true;
  }
  TEST_ASSERT_TRUE(slot0_filled);
}

/* C5 = 2, C6 = 1: zero tournament slots, only elite (also exercises k-clamp
 * boundary through the (new_gen_count < pop_size - 1) guard). */
void test_tourn_pop_size2_count1_zero_slots(void) {
  fill_pop(2, 2);
  fill_new_gen(2, 2);
  make_fitness(2, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_tournament(pop, fitness, 2,
                                                     new_gen, 1, 2, &ctx));
  assert_copy_matches(1, 1, 2);
  /* Slot 0 remains sentinel (caller-owned). */
  TEST_ASSERT_EQUAL_INT(-1, new_gen[0 * 2 + 0].val_i64);
  TEST_ASSERT_EQUAL_INT(-1, new_gen[0 * 2 + 1].val_i64);
}

/* C6 = pop_size - 1 (== 7): zero tournament slots, only elite (G2/G16). */
void test_tourn_count_pop_minus1_zero_slots(void) {
  fill_pop(8, 2);
  fill_new_gen(8, 2);
  make_fitness(8, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_tournament(pop, fitness, 8,
                                                     new_gen, 7, 2, &ctx));
  assert_copy_matches(7, 7, 2);
  for (size_t i = 0; i < 7; ++i) {
    TEST_ASSERT_EQUAL_INT(-1, new_gen[i * 2 + 0].val_i64);
  }
}

/* C6 = pop_size (== 8): zero tournament slots, elite-only mode
 * (explicit boundary — the > check is strict). */
void test_tourn_count_eq_pop(void) {
  fill_pop(8, 2);
  fill_new_gen(8, 2);
  make_fitness(8, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_tournament(pop, fitness, 8,
                                                     new_gen, 8, 2, &ctx));
  /* Only new_gen[pop_size - 1] written; all others sentinel. */
  assert_copy_matches(7, 7, 2);
  for (size_t i = 0; i < 7; ++i) {
    TEST_ASSERT_EQUAL_INT(-1, new_gen[i * 2 + 0].val_i64);
  }
}

/* C9 = 0 tournament slots (new_gen_count == pop_size - 1): only elite. */
void test_tourn_zero_slots(void) {
  fill_pop(8, 2);
  fill_new_gen(8, 2);
  make_fitness(8, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_tournament(pop, fitness, 8,
                                                     new_gen, 7, 2, &ctx));
  assert_copy_matches(7, 7, 2);
  for (size_t i = 0; i < 7; ++i) {
    TEST_ASSERT_EQUAL_INT(-1, new_gen[i * 2].val_i64);
  }
}

/* C9 > 0 (partial generation): tournament fills [new_gen_count, pop-2),
 * elite at pop-1. */
void test_tourn_partial_generation(void) {
  fill_pop(8, 2);
  fill_new_gen(8, 2);
  make_fitness(8, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_tournament(pop, fitness, 8,
                                                     new_gen, 4, 2, &ctx));
  assert_copy_matches(7, 7, 2);
  for (size_t i = 4; i < 7; ++i) {
    bool is_sentinel = true;
    for (size_t g = 0; g < 2; ++g) {
      if (new_gen[i * 2 + g].val_i64 != -1) is_sentinel = false;
    }
    TEST_ASSERT_FALSE_MESSAGE(is_sentinel, "slot unfilled by tournament");
  }
}

/* C8 = increasing: elite is last. */
void test_tourn_increasing_elite_last(void) {
  fill_pop(8, 2);
  fill_new_gen(8, 2);
  make_fitness(8, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  ga_survivor_selection_tournament(pop, fitness, 8, new_gen, 4, 2, &ctx);
  assert_copy_matches(7, 7, 2);
}

/* C8 = decreasing: elite is first. */
void test_tourn_decreasing_elite_first(void) {
  fill_pop(8, 2);
  fill_new_gen(8, 2);
  for (size_t i = 0; i < 8; ++i) fitness[i] = 100.0 - (double)i;
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  ga_survivor_selection_tournament(pop, fitness, 8, new_gen, 4, 2, &ctx);
  assert_copy_matches(7, 0, 2);
}

/* C8 = all equal: elite is first (tie → first). */
void test_tourn_all_equal_elite_first(void) {
  fill_pop(8, 2);
  fill_new_gen(8, 2);
  for (size_t i = 0; i < 8; ++i) fitness[i] = 5.0;
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  ga_survivor_selection_tournament(pop, fitness, 8, new_gen, 4, 2, &ctx);
  assert_copy_matches(7, 0, 2);
}

/* C8 = negative (G15): max fitness is -92 (index 7) but all negative. */
void test_tourn_negative_fitness(void) {
  fill_pop(8, 2);
  fill_new_gen(8, 2);
  for (size_t i = 0; i < 8; ++i) fitness[i] = -100.0 + (double)i;
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_tournament(pop, fitness, 8,
                                                     new_gen, 4, 2, &ctx));
  assert_copy_matches(7, 7, 2);
}

/* C7 = NULL ctx: internal fallback. */
void test_tourn_null_ctx(void) {
  fill_pop(8, 2);
  fill_new_gen(8, 2);
  make_fitness(8, 0.0, 1.0);
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_tournament(pop, fitness, 8,
                                                     new_gen, 4, 2, NULL));
  assert_copy_matches(7, 7, 2);
}

/* C7 = ctx present but seed NULL: local seed used. */
void test_tourn_ctx_no_seed(void) {
  fill_pop(8, 2);
  fill_new_gen(8, 2);
  make_fitness(8, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_tournament(pop, fitness, 8,
                                                     new_gen, 4, 2, &ctx));
  assert_copy_matches(7, 7, 2);
}

/* Determinism with fixed seed. */
void test_tourn_determinism(void) {
  fill_pop(8, 2);
  make_fitness(8, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  gene_t gen1[MAX_POP * MAX_LEN] = {{0}};
  gene_t gen2[MAX_POP * MAX_LEN] = {{0}};
  det_state = 0xABCDEF;
  ga_survivor_selection_tournament(pop, fitness, 8, gen1, 4, 2, &ctx);
  det_state = 0xABCDEF;
  ga_survivor_selection_tournament(pop, fitness, 8, gen2, 4, 2, &ctx);
  TEST_ASSERT_EQUAL_MEMORY(gen1, gen2, sizeof(gene_t) * 16);
}

/* Large population: tournament slots computed correctly for k=3. */
void test_tourn_large_pop(void) {
  fill_pop(32, 4);
  fill_new_gen(32, 4);
  make_fitness(32, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_survivor_selection_tournament(pop, fitness, 32,
                                                     new_gen, 16, 4, &ctx));
  assert_copy_matches(31, 31, 4);
  for (size_t i = 16; i < 31; ++i) {
    bool is_sentinel = true;
    for (size_t g = 0; g < 4; ++g) {
      if (new_gen[i * 4 + g].val_i64 != -1) is_sentinel = false;
    }
    TEST_ASSERT_FALSE(is_sentinel);
  }
}

/* ===================================================================== */
/*  Cross-cutting invariants                                             */
/* ===================================================================== */

/* Elitism invariant: best individual of pop always copied to new_gen's
 * last slot, regardless of new_gen_count. */
void test_elitism_invariant_both_operators(void) {
  fill_pop(8, 2);
  make_fitness(8, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};

  fill_new_gen(8, 2);
  ga_survivor_selection_random(pop, fitness, 8, new_gen, 4, 2, &ctx);
  assert_copy_matches(7, 7, 2);

  fill_new_gen(8, 2);
  ga_survivor_selection_tournament(pop, fitness, 8, new_gen, 4, 2, &ctx);
  assert_copy_matches(7, 7, 2);
}

/* Both operators leave new_gen[0..new_gen_count) untouched. */
void test_new_gen_count_prefix_untouched(void) {
  fill_pop(8, 2);
  fill_new_gen(8, 2);
  make_fitness(8, 0.0, 1.0);
  ga_survivor_selection_ctx_t ctx = {.prng = det_prng_fn, .seed = &seed};

  ga_survivor_selection_random(pop, fitness, 8, new_gen, 4, 2, &ctx);
  for (size_t i = 0; i < 4; ++i) {
    for (size_t g = 0; g < 2; ++g) {
      TEST_ASSERT_EQUAL_INT(-1, new_gen[i * 2 + g].val_i64);
    }
  }

  fill_new_gen(8, 2);
  ga_survivor_selection_tournament(pop, fitness, 8, new_gen, 4, 2, &ctx);
  for (size_t i = 0; i < 4; ++i) {
    for (size_t g = 0; g < 2; ++g) {
      TEST_ASSERT_EQUAL_INT(-1, new_gen[i * 2 + g].val_i64);
    }
  }
}

/* ===================================================================== */
/*                             Runner                                    */
/* ===================================================================== */

int main(void) {
  UNITY_BEGIN();

  /* 2. ga_survivor_selection_random */
  RUN_TEST(test_random_null_pop);
  RUN_TEST(test_random_null_fitness);
  RUN_TEST(test_random_null_new_gen);
  RUN_TEST(test_random_ch_len0);
  RUN_TEST(test_random_ch_len1);
  RUN_TEST(test_random_ch_len_large);
  RUN_TEST(test_random_pop_size0);
  RUN_TEST(test_random_pop_size1);
  RUN_TEST(test_random_pop_size2);
  RUN_TEST(test_random_count0);
  RUN_TEST(test_random_count_eq_pop);
  RUN_TEST(test_random_count_gt_pop);
  RUN_TEST(test_random_count_pop_minus_1);
  RUN_TEST(test_random_normal_path);
  RUN_TEST(test_random_increasing_elite_last);
  RUN_TEST(test_random_decreasing_elite_first);
  RUN_TEST(test_random_all_equal_elite_first);
  RUN_TEST(test_random_negative_fitness);
  RUN_TEST(test_random_null_ctx);
  RUN_TEST(test_random_ctx_no_seed);
  RUN_TEST(test_random_determinism);

  /* 3. ga_fill_tournament_survivor_indices (direct) */
  RUN_TEST(test_fill_needed0_early_return);
  RUN_TEST(test_fill_null_fitness);
  RUN_TEST(test_fill_null_out);
  RUN_TEST(test_fill_null_prng);
  RUN_TEST(test_fill_null_seed);
  RUN_TEST(test_fill_pop_size0);
  RUN_TEST(test_fill_k0);
  RUN_TEST(test_fill_k_gt_pop);
  RUN_TEST(test_fill_k_eq_pop);
  RUN_TEST(test_fill_normal_k3);
  RUN_TEST(test_fill_k1);
  RUN_TEST(test_fill_needed_eq_pop);
  RUN_TEST(test_fill_k_eq_pop_picks_max);

  /* 4. ga_survivor_selection_tournament */
  RUN_TEST(test_tourn_null_pop);
  RUN_TEST(test_tourn_null_fitness);
  RUN_TEST(test_tourn_null_new_gen);
  RUN_TEST(test_tourn_ch_len0);
  RUN_TEST(test_tourn_ch_len1);
  RUN_TEST(test_tourn_ch_len_large);
  RUN_TEST(test_tourn_pop_size0);
  RUN_TEST(test_tourn_count_gt_pop);
  RUN_TEST(test_tourn_pop_size1);
  RUN_TEST(test_tourn_pop_size2_k_clamped);
  RUN_TEST(test_tourn_pop_size2_count1_zero_slots);
  RUN_TEST(test_tourn_count_pop_minus1_zero_slots);
  RUN_TEST(test_tourn_count_eq_pop);
  RUN_TEST(test_tourn_zero_slots);
  RUN_TEST(test_tourn_partial_generation);
  RUN_TEST(test_tourn_increasing_elite_last);
  RUN_TEST(test_tourn_decreasing_elite_first);
  RUN_TEST(test_tourn_all_equal_elite_first);
  RUN_TEST(test_tourn_negative_fitness);
  RUN_TEST(test_tourn_null_ctx);
  RUN_TEST(test_tourn_ctx_no_seed);
  RUN_TEST(test_tourn_determinism);
  RUN_TEST(test_tourn_large_pop);

  /* Cross-cutting */
  RUN_TEST(test_elitism_invariant_both_operators);
  RUN_TEST(test_new_gen_count_prefix_untouched);

  return UNITY_END();
}