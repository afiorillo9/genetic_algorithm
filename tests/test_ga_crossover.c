/**
 * @file test_ga_crossover.c
 * @brief Unity unit tests for ga_crossover.c using Category Partition (CP).
 *
 * Category Partition summary (per function under test):
 *
 * 1. ga_crossover_single_point
 *    - C1: parent_a        { valid, NULL }
 *    - C2: parent_b        { valid, NULL }
 *    - C3: child_a         { valid, NULL }
 *    - C4: child_b         { valid, NULL }
 *    - C5: ch_config       { valid, NULL }
 *    - C6: length          { 1, 2, odd>2, even>2 }
 *    Constraints: C1..C5 [single] NULL only when all others valid.
 *
 * 2. ga_crossover_single_point_uniform_random
 *    - C1..C5: as above
 *    - C6: length          { 0, 1, 2, large }
 *    - C7: user_data       { NULL, ctx with defaults, ctx with prng, ctx w/o seed }
 *
 * 3. ga_crossover_double_point
 *    - C1..C5: as above
 *    - C6: length          { 0, 2, 3, 6, large }
 *
 * 4. ga_crossover_triple_point
 *    - C1..C5: as above
 *    - C6: length          { 0, 3, 4, 8, large }
 *
 * 5. ga_crossover_permutation
 *    - C1..C5: as above
 *    - C6: length          { 0, 1, 2, 5, large }
 *    - C7: user_data       { NULL, ctx with defaults, ctx with custom prng }
 *    - C8: parents         { valid permutations, duplicate genes [error] }
 *
 * 6. order_crossover_ox1 (via ga_crossover_permutation, plus direct tests)
 *    - C1: cut1,cut2       { adjacent, spanning, full-range }
 *    - C2: parents         { identity, distinct, reverse }
 */

#include "unity.h"
#include "ga_crossover.h"
#include "gene.h"
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

/* ===================================================================== */
/*                          Test Fixtures                                 */
/* ===================================================================== */

#define MAX_LEN 16

static ch_config_t      cfg;
static gene_specs_t     specs[MAX_LEN];
static gene_t           pa[MAX_LEN], pb[MAX_LEN];
static gene_t           ca[MAX_LEN], cb[MAX_LEN];
static ga_seed_t        seed;

/* Deterministic PRNG for tests (LCG). */
static uint64_t test_prng_state;
static uint64_t test_prng(ga_seed_t *s, uint64_t lo, uint64_t hi) {
  (void)s;
  test_prng_state = test_prng_state * 6364136223846793005ULL + 1442695040888963407ULL;
  if (hi <= lo) return lo;
  return lo + (test_prng_state % (hi - lo + 1));
}
static prng_range_u_f test_prng_fn = test_prng;

void setUp(void) {
  memset(&cfg, 0, sizeof cfg);
  memset(specs, 0, sizeof specs);
  memset(pa, 0, sizeof pa);
  memset(pb, 0, sizeof pb);
  memset(ca, 0, sizeof ca);
  memset(cb, 0, sizeof cb);
  cfg.specs  = specs;
  cfg.length = 0;
  test_prng_state = 0xDEADBEEFCAFEBABEULL;
  seed = 42;
}

void tearDown(void) {}

/* Helper: build a config of given length, all TYPE_INT. */
static void make_cfg(size_t len) {
  cfg.length = len;
  for (size_t i = 0; i < len; ++i) {
    specs[i].type = TYPE_INT;
    specs[i].min.val_i = 0;
    specs[i].max.val_i = 1000;
  }
}

/* Helper: fill parents with distinct recognizable values. */
static void fill_parents(size_t len) {
  for (size_t i = 0; i < len; ++i) {
    pa[i].val_i = (int)(100 + i);
    pb[i].val_i = (int)(200 + i);
  }
}

/* Helper: fill parents as permutations 0..len-1 (pa=identity, pb=shifted). */
static void fill_perm_parents(size_t len) {
  for (size_t i = 0; i < len; ++i) {
    pa[i].val_u = i;
    pb[i].val_u = (i + 1) % len;
  }
}

/* Assert helper: verify child is a valid permutation of [0, len). */
static void assert_permutation(const gene_t *c, size_t len) {
  bool seen[MAX_LEN] = {0};
  for (size_t i = 0; i < len; ++i) {
    TEST_ASSERT_TRUE_MESSAGE(c[i].val_u < len, "gene index out of range");
    TEST_ASSERT_FALSE_MESSAGE(seen[c[i].val_u], "duplicate gene in child");
    seen[c[i].val_u] = true;
  }
}

/* ===================================================================== */
/*                   1. ga_crossover_single_point                        */
/* ===================================================================== */

/* --- C1..C5: NULL pointer partitions (each isolated, others valid) --- */

void test_single_point_null_parent_a(void) {
  make_cfg(4); fill_parents(4);
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_crossover_single_point(NULL, pb, ca, cb, &cfg, NULL));
}

void test_single_point_null_parent_b(void) {
  make_cfg(4); fill_parents(4);
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_crossover_single_point(pa, NULL, ca, cb, &cfg, NULL));
}

void test_single_point_null_child_a(void) {
  make_cfg(4); fill_parents(4);
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_crossover_single_point(pa, pb, NULL, cb, &cfg, NULL));
}

void test_single_point_null_child_b(void) {
  make_cfg(4); fill_parents(4);
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_crossover_single_point(pa, pb, ca, NULL, &cfg, NULL));
}

void test_single_point_null_cfg(void) {
  make_cfg(4); fill_parents(4);
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_crossover_single_point(pa, pb, ca, cb, NULL, NULL));
}

/* --- C6: length = 1 (boundary) --- */

void test_single_point_len1(void) {
  make_cfg(1); fill_parents(1);
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_crossover_single_point(pa, pb, ca, cb, &cfg, NULL));
  /* point = 0, so child_a = parent_b, child_b = parent_a */
  TEST_ASSERT_EQUAL_INT(200, ca[0].val_i);
  TEST_ASSERT_EQUAL_INT(100, cb[0].val_i);
}

/* --- C6: length = 2 (min for meaningful midpoint split) --- */

void test_single_point_len2(void) {
  make_cfg(2); fill_parents(2);
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_crossover_single_point(pa, pb, ca, cb, &cfg, NULL));
  /* point = 1 */
  TEST_ASSERT_EQUAL_INT(100, ca[0].val_i);
  TEST_ASSERT_EQUAL_INT(201, ca[1].val_i);
  TEST_ASSERT_EQUAL_INT(200, cb[0].val_i);
  TEST_ASSERT_EQUAL_INT(101, cb[1].val_i);
}

/* --- C6: length odd (>2) --- */

void test_single_point_len_odd(void) {
  make_cfg(5); fill_parents(5);
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_crossover_single_point(pa, pb, ca, cb, &cfg, NULL));
  /* point = 2 */
  TEST_ASSERT_EQUAL_INT(100, ca[0].val_i);
  TEST_ASSERT_EQUAL_INT(101, ca[1].val_i);
  TEST_ASSERT_EQUAL_INT(202, ca[2].val_i);
  TEST_ASSERT_EQUAL_INT(203, ca[3].val_i);
  TEST_ASSERT_EQUAL_INT(204, ca[4].val_i);
}

/* --- C6: length even (>2) --- */

void test_single_point_len_even(void) {
  make_cfg(6); fill_parents(6);
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_crossover_single_point(pa, pb, ca, cb, &cfg, NULL));
  /* point = 3 */
  for (int i = 0; i < 3; ++i) {
    TEST_ASSERT_EQUAL_INT(100 + i, ca[i].val_i);
    TEST_ASSERT_EQUAL_INT(200 + i, cb[i].val_i);
  }
  for (int i = 3; i < 6; ++i) {
    TEST_ASSERT_EQUAL_INT(200 + i, ca[i].val_i);
    TEST_ASSERT_EQUAL_INT(100 + i, cb[i].val_i);
  }
}

/* ===================================================================== */
/*          2. ga_crossover_single_point_uniform_random                  */
/* ===================================================================== */

/* --- C6: length = 0 (invalid) --- */

void test_uniform_random_len0(void) {
  make_cfg(0);
  TEST_ASSERT_EQUAL(GA_ERR_INVALID_PARAM,
                    ga_crossover_single_point_uniform_random(
                        pa, pb, ca, cb, &cfg, NULL));
}

/* --- C6: length = 1 (invalid — no interior cut) --- */

void test_uniform_random_len1(void) {
  make_cfg(1); fill_parents(1);
  TEST_ASSERT_EQUAL(GA_ERR_INVALID_PARAM,
                    ga_crossover_single_point_uniform_random(
                        pa, pb, ca, cb, &cfg, NULL));
}

/* --- C5/C6: NULL cfg --- */

void test_uniform_random_null_cfg(void) {
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_crossover_single_point_uniform_random(
                        pa, pb, ca, cb, NULL, NULL));
}

/* --- C7: user_data = NULL (uses internal default PRNG) --- */

void test_uniform_random_null_ctx(void) {
  make_cfg(4); fill_parents(4);
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_crossover_single_point_uniform_random(
                        pa, pb, ca, cb, &cfg, NULL));
  /* Verify each child is a concatenation of parent segments. */
  size_t cut = 0;
  while (cut < 4 && ca[cut].val_i == 100 + (int)cut) ++cut;
  TEST_ASSERT_TRUE(cut >= 1 && cut <= 3); /* cut in [1,3] */
  for (size_t i = 0; i < cut; ++i) TEST_ASSERT_EQUAL_INT(100 + (int)i, ca[i].val_i);
  for (size_t i = cut; i < 4; ++i) TEST_ASSERT_EQUAL_INT(200 + (int)i, ca[i].val_i);
}

/* --- C7: ctx with custom PRNG --- */

void test_uniform_random_custom_prng(void) {
  make_cfg(8); fill_parents(8);
  ga_crossover_ctx_t ctx = {
      .user_data = NULL,
      .prng      = test_prng_fn,
      .seed      = &seed,
  };
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_crossover_single_point_uniform_random(
                        pa, pb, ca, cb, &cfg, &ctx));
  /* Verify at least one segment boundary exists. */
  bool found_boundary = false;
  for (size_t i = 1; i < 8; ++i) {
    if (ca[i].val_i != 100 + (int)i && ca[i].val_i == 200 + (int)i) {
      found_boundary = true; break;
    }
  }
  TEST_ASSERT_TRUE(found_boundary);
}

/* --- C7: ctx present but seed_ptr NULL (fallback path) --- */

void test_uniform_random_ctx_no_seed(void) {
  make_cfg(4); fill_parents(4);
  ga_crossover_ctx_t ctx = {0};  /* all fields NULL */
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_crossover_single_point_uniform_random(
                        pa, pb, ca, cb, &cfg, &ctx));
}

/* ===================================================================== */
/*                  3. ga_crossover_double_point                         */
/* ===================================================================== */

void test_double_point_null_child(void) {
  make_cfg(6); fill_parents(6);
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_crossover_double_point(pa, pb, NULL, cb, &cfg, NULL));
}

/* --- C6: length = 2 (invalid, < 3) --- */

void test_double_point_len2(void) {
  make_cfg(2); fill_parents(2);
  TEST_ASSERT_EQUAL(GA_ERR_INVALID_PARAM,
                    ga_crossover_double_point(pa, pb, ca, cb, &cfg, NULL));
}

/* --- C6: length = 3 (boundary valid) --- */

void test_double_point_len3(void) {
  make_cfg(3); fill_parents(3);
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_crossover_double_point(pa, pb, ca, cb, &cfg, NULL));
  /* points = {1, 2}; segment 0:[0,1) seg 1:[1,2) seg 2:[2,3) */
  TEST_ASSERT_EQUAL_INT(200, ca[0].val_i); /* seg0 child_a <- parent_b */
  TEST_ASSERT_EQUAL_INT(101, ca[1].val_i); /* seg1 child_a <- parent_a */
  TEST_ASSERT_EQUAL_INT(202, ca[2].val_i); /* seg2 child_a <- parent_b */
}

/* --- C6: length = 6 (typical) --- */

void test_double_point_len6(void) {
  make_cfg(6); fill_parents(6);
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_crossover_double_point(pa, pb, ca, cb, &cfg, NULL));
  /* points = {2, 4} */
  for (int i = 0; i < 2; ++i) TEST_ASSERT_EQUAL_INT(200 + i, ca[i].val_i);
  for (int i = 2; i < 4; ++i) TEST_ASSERT_EQUAL_INT(100 + i, ca[i].val_i);
  for (int i = 4; i < 6; ++i) TEST_ASSERT_EQUAL_INT(200 + i, ca[i].val_i);
}

/* ===================================================================== */
/*                  4. ga_crossover_triple_point                         */
/* ===================================================================== */

/* --- C6: length = 3 (invalid, < 4) --- */

void test_triple_point_len3(void) {
  make_cfg(3); fill_parents(3);
  TEST_ASSERT_EQUAL(GA_ERR_INVALID_PARAM,
                    ga_crossover_triple_point(pa, pb, ca, cb, &cfg, NULL));
}

/* --- C6: length = 4 (boundary valid) --- */

void test_triple_point_len4(void) {
  make_cfg(4); fill_parents(4);
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_crossover_triple_point(pa, pb, ca, cb, &cfg, NULL));
  /* points = {1,2,3} */
  TEST_ASSERT_EQUAL_INT(200, ca[0].val_i);
  TEST_ASSERT_EQUAL_INT(101, ca[1].val_i);
  TEST_ASSERT_EQUAL_INT(202, ca[2].val_i);
  TEST_ASSERT_EQUAL_INT(103, ca[3].val_i);
}

/* --- C6: length = 8 --- */

void test_triple_point_len8(void) {
  make_cfg(8); fill_parents(8);
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_crossover_triple_point(pa, pb, ca, cb, &cfg, NULL));
  /* points = {2,4,6}; alternating segments of width 2 */
  for (int i = 0; i < 2; ++i) TEST_ASSERT_EQUAL_INT(200 + i, ca[i].val_i);
  for (int i = 2; i < 4; ++i) TEST_ASSERT_EQUAL_INT(100 + i, ca[i].val_i);
  for (int i = 4; i < 6; ++i) TEST_ASSERT_EQUAL_INT(200 + i, ca[i].val_i);
  for (int i = 6; i < 8; ++i) TEST_ASSERT_EQUAL_INT(100 + i, ca[i].val_i);
}

/* --- NULL pointer partition --- */

void test_triple_point_null_cfg(void) {
  make_cfg(8); fill_parents(8);
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_crossover_triple_point(pa, pb, ca, cb, NULL, NULL));
}

/* ===================================================================== */
/*                  5. ga_crossover_permutation                          */
/* ===================================================================== */

void test_permutation_null_parent(void) {
  make_cfg(5);
  TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                    ga_crossover_permutation(NULL, pb, ca, cb, &cfg, NULL));
}

/* --- C6: length = 0 (invalid) --- */

void test_permutation_len0(void) {
  make_cfg(0);
  TEST_ASSERT_EQUAL(GA_ERR_INVALID_PARAM,
                    ga_crossover_permutation(pa, pb, ca, cb, &cfg, NULL));
}

/* --- C6: length = 1 (invalid) --- */

void test_permutation_len1(void) {
  make_cfg(1); fill_perm_parents(1);
  TEST_ASSERT_EQUAL(GA_ERR_INVALID_PARAM,
                    ga_crossover_permutation(pa, pb, ca, cb, &cfg, NULL));
}

/* --- C6: length = 2 (min valid) --- */

void test_permutation_len2(void) {
  make_cfg(2); fill_perm_parents(2);
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_crossover_permutation(pa, pb, ca, cb, &cfg, NULL));
  assert_permutation(ca, 2);
  assert_permutation(cb, 2);
}

/* --- C6: length = 5, C7=NULL ctx (OX1 invariance) --- */

void test_permutation_len5_default_ctx(void) {
  make_cfg(5); fill_perm_parents(5);
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_crossover_permutation(pa, pb, ca, cb, &cfg, NULL));
  assert_permutation(ca, 5);
  assert_permutation(cb, 5);
}

/* --- C7: custom PRNG for determinism --- */

void test_permutation_custom_prng(void) {
  make_cfg(8); fill_perm_parents(8);
  ga_crossover_ctx_t ctx = {
      .user_data = NULL,
      .prng      = test_prng_fn,
      .seed      = &seed,
  };
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_crossover_permutation(pa, pb, ca, cb, &cfg, &ctx));
  assert_permutation(ca, 8);
  assert_permutation(cb, 8);

  /* Repeat with same seed → same result (determinism check). */
  gene_t ca2[MAX_LEN], cb2[MAX_LEN];
  test_prng_state = 0xDEADBEEFCAFEBABEULL;
  TEST_ASSERT_EQUAL(GA_OK,
                    ga_crossover_permutation(pa, pb, ca2, cb2, &cfg, &ctx));
  TEST_ASSERT_EQUAL_MEMORY(ca, ca2, sizeof(gene_t) * 8);
  TEST_ASSERT_EQUAL_MEMORY(cb, cb2, sizeof(gene_t) * 8);
}

/* --- C8: parents with duplicate genes [property violation] --- */

void test_permutation_duplicate_parents_undefined(void) {
  /*
   * Not asserted to crash — documented UB. We only sanity-check that
   * OX1 still terminates on a small bad input (no infinite loop).
   */
  make_cfg(4);
  for (int i = 0; i < 4; ++i) { pa[i].val_u = 0; pb[i].val_u = 0; }
  ga_crossover_permutation(pa, pb, ca, cb, &cfg, NULL);
  TEST_PASS();
}

/* ===================================================================== */
/*             6. order_crossover_ox1 direct boundary tests              */
/* ===================================================================== */

void test_ox1_adjacent_cuts(void) {
  make_cfg(6); fill_perm_parents(6);
  TEST_ASSERT_EQUAL(GA_OK,
                    order_crossover_ox1(pa, pb, ca, cb, 6, 2, 3));
  assert_permutation(ca, 6);
  assert_permutation(cb, 6);
  /* Slice copied verbatim from parent_a into child_a. */
  TEST_ASSERT_EQUAL_UINT64(pa[2].val_u, ca[2].val_u);
}

void test_ox1_full_range(void) {
  make_cfg(6); fill_perm_parents(6);
  TEST_ASSERT_EQUAL(GA_OK,
                    order_crossover_ox1(pa, pb, ca, cb, 6, 0, 6));
  /* Whole chromosome copied; child_a == parent_a */
  TEST_ASSERT_EQUAL_MEMORY(pa, ca, sizeof(gene_t) * 6);
  TEST_ASSERT_EQUAL_MEMORY(pb, cb, sizeof(gene_t) * 6);
}

void test_ox1_identity_parents(void) {
  make_cfg(5);
  for (int i = 0; i < 5; ++i) { pa[i].val_u = i; pb[i].val_u = i; }
  TEST_ASSERT_EQUAL(GA_OK,
                    order_crossover_ox1(pa, pb, ca, cb, 5, 1, 3));
  assert_permutation(ca, 5);
  assert_permutation(cb, 5);
  /* Both children should equal identity since parents match. */
  for (int i = 0; i < 5; ++i) TEST_ASSERT_EQUAL_UINT64(i, ca[i].val_u);
}

void test_ox1_no_op_slice(void) {
  /* cut1 == cut2: nothing copied; output is still a permutation. */
  make_cfg(5); fill_perm_parents(5);
  TEST_ASSERT_EQUAL(GA_OK,
                    order_crossover_ox1(pa, pb, ca, cb, 5, 2, 2));
  assert_permutation(ca, 5);
  assert_permutation(cb, 5);
}

/* ===================================================================== */
/*                             Runner                                    */
/* ===================================================================== */

int main(void) {
  UNITY_BEGIN();

  /* ga_crossover_single_point */
  RUN_TEST(test_single_point_null_parent_a);
  RUN_TEST(test_single_point_null_parent_b);
  RUN_TEST(test_single_point_null_child_a);
  RUN_TEST(test_single_point_null_child_b);
  RUN_TEST(test_single_point_null_cfg);
  RUN_TEST(test_single_point_len1);
  RUN_TEST(test_single_point_len2);
  RUN_TEST(test_single_point_len_odd);
  RUN_TEST(test_single_point_len_even);

  /* ga_crossover_single_point_uniform_random */
  RUN_TEST(test_uniform_random_len0);
  RUN_TEST(test_uniform_random_len1);
  RUN_TEST(test_uniform_random_null_cfg);
  RUN_TEST(test_uniform_random_null_ctx);
  RUN_TEST(test_uniform_random_custom_prng);
  RUN_TEST(test_uniform_random_ctx_no_seed);

  /* ga_crossover_double_point */
  RUN_TEST(test_double_point_null_child);
  RUN_TEST(test_double_point_len2);
  RUN_TEST(test_double_point_len3);
  RUN_TEST(test_double_point_len6);

  /* ga_crossover_triple_point */
  RUN_TEST(test_triple_point_len3);
  RUN_TEST(test_triple_point_len4);
  RUN_TEST(test_triple_point_len8);
  RUN_TEST(test_triple_point_null_cfg);

  /* ga_crossover_permutation */
  RUN_TEST(test_permutation_null_parent);
  RUN_TEST(test_permutation_len0);
  RUN_TEST(test_permutation_len1);
  RUN_TEST(test_permutation_len2);
  RUN_TEST(test_permutation_len5_default_ctx);
  RUN_TEST(test_permutation_custom_prng);
  RUN_TEST(test_permutation_duplicate_parents_undefined);

  /* order_crossover_ox1 direct */
  RUN_TEST(test_ox1_adjacent_cuts);
  RUN_TEST(test_ox1_full_range);
  RUN_TEST(test_ox1_identity_parents);
  RUN_TEST(test_ox1_no_op_slice);

  return UNITY_END();
}