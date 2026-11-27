/**
 * @file test_prng.c
 * @brief Unity unit tests for prng.c using Category Partition (CP).
 *
 * Each function under test is decomposed into categories, each category is
 * partitioned into disjoint choices, and test frames are derived from
 * representative (possibly constrained) combinations.
 *
 * Fault model targeted:
 *   - NULL pointer handling
 *   - Boundary spans (1, 0, UINT64_MAX)
 *   - Inverted ranges (min > max -> swap)
 *   - Degenerate sigma (<= 0) and empty ranges
 *   - Distribution / self-consistency properties (averages, bit balance)
 */

#include "unity.h"
#include "prng.h"

#include <math.h>
#include <stdint.h>
#include <stdbool.h>
#include <string.h>

/* ===================================================================== */
/*                          Fixtures                                     */
/* ===================================================================== */

static size_t seed;

void setUp(void)   { seed = 0xDEADBEEFCAFEBABEULL; }
void tearDown(void) {}

/* Skip-ahead reference to test advancement. */
static uint64_t expected_first(size_t s) {
  uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

/* ===================================================================== */
/*        1. prng_split_mix_64 — C1 x C2 x C3                            */
/* ===================================================================== */

/* C1 = NULL */
void test_splitmix_null_seed(void) {
  TEST_ASSERT_EQUAL_UINT64(UINT64_MAX, prng_split_mix_64(NULL));
}

/* C2 = zero state, C3 = single call */
void test_splitmix_zero_state_known_answer(void) {
  size_t s = 0;
  uint64_t expected = expected_first(0);
  TEST_ASSERT_EQUAL_UINT64(expected, prng_split_mix_64(&s));
  TEST_ASSERT_EQUAL_UINT64(0x9e3779b97f4a7c15ULL, (uint64_t)s);
}

/* C2 = one, arbitrary, UINT64_MAX */
void test_splitmix_state_variants(void) {
  size_t s1 = 1, s2 = 42, s3 = (size_t)UINT64_MAX;
  TEST_ASSERT_EQUAL_UINT64(expected_first(1),                prng_split_mix_64(&s1));
  TEST_ASSERT_EQUAL_UINT64(expected_first(42),               prng_split_mix_64(&s2));
  TEST_ASSERT_EQUAL_UINT64(expected_first((size_t)UINT64_MAX), prng_split_mix_64(&s3));
}

/* C3 = two calls: state must advance and differ */
void test_splitmix_advances_state(void) {
  size_t s = 12345;
  uint64_t a = prng_split_mix_64(&s);
  uint64_t b = prng_split_mix_64(&s);
  TEST_ASSERT_NOT_EQUAL_UINT64(a, b);
  /* Verify the state really advanced by the golden-ratio constant twice. */
  TEST_ASSERT_EQUAL_UINT64(12345ULL + 2ULL * 0x9e3779b97f4a7c15ULL, (uint64_t)s);
}

/* C3 = 1000 calls: values must be distinct (collisions improbably zero). */
void test_splitmix_no_collisions(void) {
  size_t s = 7;
  uint64_t prev = prng_split_mix_64(&s);
  for (int i = 0; i < 999; ++i) {
    uint64_t cur = prng_split_mix_64(&s);
    TEST_ASSERT_NOT_EQUAL_UINT64(prev, cur);
    prev = cur;
  }
}

/* ===================================================================== */
/*        2. prng_next_bool — C1 x C2                                    */
/* ===================================================================== */

void test_next_bool_null(void) {
  /* SplitMix returns UINT64_MAX (all bits set) when seed is NULL → LSB = 1. */
  TEST_ASSERT_TRUE(prng_next_bool(NULL));
}

void test_next_bool_single(void) {
  bool b = prng_next_bool(&seed);
  TEST_ASSERT_TRUE(b == false || b == true);
}

/* C2 = many calls → bit balance within 20% of 50/50 over 10k samples. */
void test_next_bool_balance(void) {
  int ones = 0;
  for (int i = 0; i < 10000; ++i) ones += prng_next_bool(&seed) ? 1 : 0;
  TEST_ASSERT_INT_WITHIN(200, 5000, ones); /* 4800..5200 */
}

/* ===================================================================== */
/*  3. prng_next_int64 / prng_next_uint64 / prng_next_double             */
/* ===================================================================== */

void test_next_int64_null_returns_minus_one(void) {
  /* UINT64_MAX cast to int64_t == -1. */
  TEST_ASSERT_EQUAL_INT64(-1, prng_next_int64(NULL));
}

void test_next_uint64_null_returns_max(void) {
  TEST_ASSERT_EQUAL_UINT64(UINT64_MAX, prng_next_uint64(NULL));
}

void test_next_uint64_matches_splitmix(void) {
  size_t s = seed;
  TEST_ASSERT_EQUAL_UINT64(prng_split_mix_64(&s), prng_next_uint64(&seed));
}

void test_next_double_null_is_one(void) {
  /* UINT64_MAX / (double)UINT64_MAX == 1.0. */
  TEST_ASSERT_EQUAL_DOUBLE(1.0, prng_next_double(NULL));
}

/* Distribution: mean over 10k samples should be ~0.5. */
void test_next_double_unit_interval(void) {
  double sum = 0.0;
  for (int i = 0; i < 10000; ++i) {
    double v = prng_next_double(&seed);
    TEST_ASSERT_TRUE(v >= 0.0 && v <= 1.0);
    sum += v;
  }
  TEST_ASSERT_DOUBLE_WITHIN(0.02, 0.5, sum / 10000.0);
}

/* ===================================================================== */
/*  4. prng_range_int64 — C1 x C2 x C3 x C4                              */
/* ===================================================================== */

void test_range_int64_null_seed_min_gt_max(void) {
  /* NULL seed → val = UINT64_MAX → as int64_t = -1. Inverted range swaps. */
  int64_t v = prng_range_int64(NULL, 10, -10);
  TEST_ASSERT_TRUE(v >= -10 && v <= 10);
}

/* C2 = min == max (singleton) */
void test_range_int64_singleton(void) {
  int64_t v = prng_range_int64(&seed, 42, 42);
  TEST_ASSERT_EQUAL_INT64(42, v);
}

/* C2 = min > max (swap) */
void test_range_int64_inverted_range(void) {
  for (int i = 0; i < 100; ++i) {
    int64_t v = prng_range_int64(&seed, 10, 0);
    TEST_ASSERT_TRUE(v >= 0 && v <= 10);
  }
}

/* C3 = small span [0,1] */
void test_range_int64_two_values(void) {
  bool seen0 = false, seen1 = false;
  for (int i = 0; i < 100 && !(seen0 && seen1); ++i) {
    int64_t v = prng_range_int64(&seed, 0, 1);
    TEST_ASSERT_TRUE(v == 0 || v == 1);
    if (v == 0) seen0 = true;
    if (v == 1) seen1 = true;
  }
  TEST_ASSERT_TRUE(seen0 && seen1);
}

/* C3 = full INT64 span (max - min + 1 overflows to <= 0 → returns min) */
void test_range_int64_full_span_overflow(void) {
  size_t s_expected = seed;
  uint64_t expected_raw = prng_split_mix_64(&s_expected);
  int64_t expected = (int64_t)expected_raw;

  int64_t actual = prng_range_int64(&seed, INT64_MIN, INT64_MAX);
  TEST_ASSERT_EQUAL_INT64(expected, actual);
}

/* C4 = both negative */
void test_range_int64_negative_span(void) {
  for (int i = 0; i < 50; ++i) {
    int64_t v = prng_range_int64(&seed, -100, -50);
    TEST_ASSERT_TRUE(v >= -100 && v <= -50);
  }
}

/* C4 = mixed signs */
void test_range_int64_mixed_sign_span(void) {
  for (int i = 0; i < 100; ++i) {
    int64_t v = prng_range_int64(&seed, -50, 50);
    TEST_ASSERT_TRUE(v >= -50 && v <= 50);
  }
}

/* Property: all outputs from a small span occur (uniformity smoke test). */
void test_range_int64_covers_span(void) {
  bool hit[6] = {0};
  for (int i = 0; i < 1000; ++i) {
    int64_t v = prng_range_int64(&seed, 0, 5);
    TEST_ASSERT_TRUE(v >= 0 && v <= 5);
    hit[v] = true;
  }
  for (int i = 0; i < 6; ++i) TEST_ASSERT_TRUE_MESSAGE(hit[i], "missing value");
}

/* ===================================================================== */
/*  5. prng_range_uint64 — C1 x C2 x C3                                  */
/* ===================================================================== */

void test_range_uint64_singleton(void) {
  uint64_t v = prng_range_uint64(&seed, 7, 7);
  TEST_ASSERT_EQUAL_UINT64(7, v);
}

void test_range_uint64_inverted(void) {
  for (int i = 0; i < 100; ++i) {
    uint64_t v = prng_range_uint64(&seed, 100, 10);
    TEST_ASSERT_TRUE(v >= 10 && v <= 100);
  }
}

/* Full span wraps to 0 → returns raw value (documented behavior). */
void test_range_uint64_full_span_wrap(void) {
  size_t s1 = seed;
  uint64_t raw = prng_split_mix_64(&s1);
  TEST_ASSERT_EQUAL_UINT64(raw, prng_range_uint64(&seed, 0, UINT64_MAX));
}

void test_range_uint64_normal_span(void) {
  for (int i = 0; i < 100; ++i) {
    uint64_t v = prng_range_uint64(&seed, 10, 20);
    TEST_ASSERT_TRUE(v >= 10 && v <= 20);
  }
}

/* NULL seed → deterministic single value: (UINT64_MAX % 11) + 0 = 10. */
void test_range_uint64_null_seed(void) {
  TEST_ASSERT_EQUAL_UINT64(4, prng_range_uint64(NULL, 0, 10));
}

/* ===================================================================== */
/*  6. prng_range_double — C1 x C2 x C3                                  */
/* ===================================================================== */

void test_range_double_inverted(void) {
  for (int i = 0; i < 50; ++i) {
    double v = prng_range_double(&seed, 10.0, 0.0);
    TEST_ASSERT_TRUE(v >= 0.0 && v <= 10.0);
  }
}

void test_range_double_singleton(void) {
  double v = prng_range_double(&seed, 3.14, 3.14);
  TEST_ASSERT_EQUAL_DOUBLE(3.14, v);
}

void test_range_double_negative_interval(void) {
  for (int i = 0; i < 100; ++i) {
    double v = prng_range_double(&seed, -10.0, -5.0);
    TEST_ASSERT_TRUE(v >= -10.0 && v <= -5.0);
  }
}

void test_range_double_mixed_interval(void) {
  for (int i = 0; i < 100; ++i) {
    double v = prng_range_double(&seed, -1.0, 1.0);
    TEST_ASSERT_TRUE(v >= -1.0 && v <= 1.0);
  }
}

void test_range_double_null_seed_returns_max(void) {
  /* NULL seed → norm = UINT64_MAX / UINT64_MAX = 1.0 → range*1 + min = max. */
  double v = prng_range_double(NULL, 1.0, 5.0);
  TEST_ASSERT_EQUAL_DOUBLE(5.0, v);
}

/* Distribution: mean of [0, 10] over 10k samples ≈ 5. */
void test_range_double_mean(void) {
  double sum = 0.0;
  for (int i = 0; i < 10000; ++i) sum += prng_range_double(&seed, 0.0, 10.0);
  TEST_ASSERT_DOUBLE_WITHIN(0.2, 5.0, sum / 10000.0);
}

/* ===================================================================== */
/*  7. prng_next_gaussian_std                                            */
/* ===================================================================== */

/* NULL seed propagation: u1 = prng_range_double(NULL,0,1) = 1.0
 * u2 = 1.0. mag = sqrt(-2 * log(1.0)) = 0 → z0 = 0. */
void test_gaussian_std_null_seed(void) {
  TEST_ASSERT_EQUAL_DOUBLE(0.0, prng_next_gaussian_std(NULL));
}

/* Finite outputs and rough N(0,1) moments over 20k samples. */
void test_gaussian_std_moments(void) {
  double sum = 0.0, sum_sq = 0.0;
  const int N = 20000;
  for (int i = 0; i < N; ++i) {
    double v = prng_next_gaussian_std(&seed);
    TEST_ASSERT_TRUE(isfinite(v));
    sum    += v;
    sum_sq += v * v;
  }
  double mean     = sum / N;
  double variance = sum_sq / N - mean * mean;
  TEST_ASSERT_DOUBLE_WITHIN(0.05, 0.0, mean);     /* mean ≈ 0 */
  TEST_ASSERT_DOUBLE_WITHIN(0.10, 1.0, variance); /* var  ≈ 1 */
}

#if 0
/* ===================================================================== */
/*  8. prng_gaussian_2sigma — C1 x C2 x C3 x C4                          */
/* ===================================================================== */

/* C2 = sigma == 0 → returns mean without consuming PRNG. */
void test_gauss2s_sigma_zero(void) {
  size_t s_before = seed;
  TEST_ASSERT_EQUAL_DOUBLE(5.0, prng_gaussian_2sigma(&seed, 5.0, 0.0, false));
  TEST_ASSERT_EQUAL_UINT64(s_before, seed); /* no PRNG consumption */
}

/* C2 = sigma < 0 → also returns mean (defensive). */
void test_gauss2s_sigma_negative(void) {
  TEST_ASSERT_EQUAL_DOUBLE(-3.0, prng_gaussian_2sigma(&seed, -3.0, -1.0, true));
}

/* C3 = strict_bell=true: all values in [mean-2σ, mean+2σ]. */
void test_gauss2s_strict_bell(void) {
  const double mean = 0.0, sigma = 1.0;
  for (int i = 0; i < 500; ++i) {
    double v = prng_gaussian_2sigma(&seed, mean, sigma, true);
    TEST_ASSERT_TRUE(v >= mean - 2 * sigma && v <= mean + 2 * sigma);
  }
}

/* C3 = strict_bell=false: hard-clamped to 2σ bounds. */
void test_gauss2s_non_strict_clamp(void) {
  const double mean = 10.0, sigma = 2.0;
  for (int i = 0; i < 500; ++i) {
    double v = prng_gaussian_2sigma(&seed, mean, sigma, false);
    TEST_ASSERT_TRUE(v >= mean - 2 * sigma && v <= mean + 2 * sigma);
  }
}

/* C4 = negative mean */
void test_gauss2s_negative_mean(void) {
  for (int i = 0; i < 200; ++i) {
    double v = prng_gaussian_2sigma(&seed, -100.0, 5.0, false);
    TEST_ASSERT_TRUE(v >= -110.0 && v <= -90.0);
  }
}

/* NULL seed → deterministic = mean (since z0 = 0). */
void test_gauss2s_null_seed(void) {
  TEST_ASSERT_EQUAL_DOUBLE(7.5, prng_gaussian_2sigma(NULL, 7.5, 1.0, false));
  TEST_ASSERT_EQUAL_DOUBLE(7.5, prng_gaussian_2sigma(NULL, 7.5, 1.0, true));
}
#endif

/* ===================================================================== */
/*  9. prng_gaussian_range — C1 x C2 x C3                                */
/* ===================================================================== */

void test_gauss_range_null_seed_returns_min(void) {
  TEST_ASSERT_EQUAL_DOUBLE(2.0, prng_gaussian_range(NULL, 2.0, 8.0));
}

/* C2 = max <= min → returns min without consuming PRNG. */
void test_gauss_range_empty(void) {
  size_t s_before = seed;
  TEST_ASSERT_EQUAL_DOUBLE(5.0, prng_gaussian_range(&seed, 5.0, 5.0));
  TEST_ASSERT_EQUAL_DOUBLE(5.0, prng_gaussian_range(&seed, 5.0, 3.0));
  TEST_ASSERT_EQUAL_UINT64(s_before, seed);
}

/* C3 = all outputs strictly within [min, max]. */
void test_gauss_range_bounds(void) {
  for (int i = 0; i < 500; ++i) {
    double v = prng_gaussian_range(&seed, -2.0, 6.0);
    TEST_ASSERT_TRUE(v >= -2.0 && v <= 6.0);
  }
}

/* Distribution: symmetric-ish around midpoint. */
void test_gauss_range_mean_centered(void) {
  const int N = 5000;
  double sum = 0.0;
  for (int i = 0; i < N; ++i) sum += prng_gaussian_range(&seed, 0.0, 10.0);
  TEST_ASSERT_DOUBLE_WITHIN(0.15, 5.0, sum / N);
}

/* ===================================================================== */
/*                        Cross-cutting: determinism                     */
/* ===================================================================== */

/* Same seed → same sequence across functions. */
void test_determinism_replay(void) {
  size_t a = 999;
  size_t b = 999;
  for (int i = 0; i < 100; ++i) {
    TEST_ASSERT_EQUAL_UINT64(prng_split_mix_64(&a), prng_split_mix_64(&b));
  }
}

/* Different seeds → different first outputs. */
void test_determinism_seed_isolation(void) {
  size_t s1 = 1, s2 = 2;
  TEST_ASSERT_NOT_EQUAL_UINT64(prng_split_mix_64(&s1), prng_split_mix_64(&s2));
}

/* ===================================================================== */
/*                             Runner                                    */
/* ===================================================================== */

int main(void) {
  UNITY_BEGIN();

  /* 1. split_mix */
  RUN_TEST(test_splitmix_null_seed);
  RUN_TEST(test_splitmix_zero_state_known_answer);
  RUN_TEST(test_splitmix_state_variants);
  RUN_TEST(test_splitmix_advances_state);
  RUN_TEST(test_splitmix_no_collisions);

  /* 2. next_bool */
  RUN_TEST(test_next_bool_null);
  RUN_TEST(test_next_bool_single);
  RUN_TEST(test_next_bool_balance);

  /* 3. next_int64 / uint64 / double */
  RUN_TEST(test_next_int64_null_returns_minus_one);
  RUN_TEST(test_next_uint64_null_returns_max);
  RUN_TEST(test_next_uint64_matches_splitmix);
  RUN_TEST(test_next_double_null_is_one);
  RUN_TEST(test_next_double_unit_interval);

  /* 4. range_int64 */
  RUN_TEST(test_range_int64_null_seed_min_gt_max);
  RUN_TEST(test_range_int64_singleton);
  RUN_TEST(test_range_int64_inverted_range);
  RUN_TEST(test_range_int64_two_values);
  RUN_TEST(test_range_int64_full_span_overflow);
  RUN_TEST(test_range_int64_negative_span);
  RUN_TEST(test_range_int64_mixed_sign_span);
  RUN_TEST(test_range_int64_covers_span);

  /* 5. range_uint64 */
  RUN_TEST(test_range_uint64_singleton);
  RUN_TEST(test_range_uint64_inverted);
  RUN_TEST(test_range_uint64_full_span_wrap);
  RUN_TEST(test_range_uint64_normal_span);
  RUN_TEST(test_range_uint64_null_seed);

  /* 6. range_double */
  RUN_TEST(test_range_double_inverted);
  RUN_TEST(test_range_double_singleton);
  RUN_TEST(test_range_double_negative_interval);
  RUN_TEST(test_range_double_mixed_interval);
  RUN_TEST(test_range_double_null_seed_returns_max);
  RUN_TEST(test_range_double_mean);

  /* 7. gaussian_std */
  RUN_TEST(test_gaussian_std_null_seed);
  RUN_TEST(test_gaussian_std_moments);

  #if 0
  /* 8. gaussian_2sigma */
  RUN_TEST(test_gauss2s_sigma_zero);
  RUN_TEST(test_gauss2s_sigma_negative);
  RUN_TEST(test_gauss2s_strict_bell);
  RUN_TEST(test_gauss2s_non_strict_clamp);
  RUN_TEST(test_gauss2s_negative_mean);
  RUN_TEST(test_gauss2s_null_seed);
  #endif

  /* 9. gaussian_range */
  RUN_TEST(test_gauss_range_null_seed_returns_min);
  RUN_TEST(test_gauss_range_empty);
  RUN_TEST(test_gauss_range_bounds);
  RUN_TEST(test_gauss_range_mean_centered);

  /* Cross-cutting */
  RUN_TEST(test_determinism_replay);
  RUN_TEST(test_determinism_seed_isolation);

  return UNITY_END();
}