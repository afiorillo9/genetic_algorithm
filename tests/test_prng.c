/**
 * @file test_prng.c
 * @brief Unity unit tests for prng.c using Category Partition (CP) and
 *        targeted white-box branch tests.
 */

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <string.h>

#include "internals/prng_internal.h"
#include "prng.h"
#include "unity.h"

/* ===================================================================== */
/*                          Fixtures                                     */
/* ===================================================================== */

static size_t seed;

void setUp(void) { seed = 0xDEADBEEFCAFEBABEULL; }
void tearDown(void) {}

/* Skip-ahead reference to test advancement. */
static uint64_t expected_first(size_t s) {
    uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

/* Helper white-box per trovare un seed che produca z0 < -2.0 o z0 > +2.0 */
static bool find_seed_for_z0_threshold(bool want_high, size_t* out_seed) {
    for (size_t cand = 0; cand < 200000ULL; ++cand) {
        size_t probe = cand;
        double z0 = prng_next_gaussian_std(&probe);
        if (want_high && z0 > 2.0) {
            *out_seed = cand;
            return true;
        }
        if (!want_high && z0 < -2.0) {
            *out_seed = cand;
            return true;
        }
    }
    return false;
}

/* ===================================================================== */
/*        1. prng_split_mix_64 — C1 x C2 x C3                            */
/* ===================================================================== */

void test_splitmix_null_seed(void) {
    TEST_ASSERT_EQUAL_UINT64(UINT64_MAX, prng_split_mix_64(NULL));
}

void test_splitmix_zero_state_known_answer(void) {
    size_t s = 0;
    uint64_t expected = expected_first(0);
    TEST_ASSERT_EQUAL_UINT64(expected, prng_split_mix_64(&s));
    TEST_ASSERT_EQUAL_UINT64(0x9e3779b97f4a7c15ULL, (uint64_t)s);
}

void test_splitmix_state_variants(void) {
    size_t s1 = 1, s2 = 42, s3 = (size_t)UINT64_MAX;
    TEST_ASSERT_EQUAL_UINT64(expected_first(1), prng_split_mix_64(&s1));
    TEST_ASSERT_EQUAL_UINT64(expected_first(42), prng_split_mix_64(&s2));
    TEST_ASSERT_EQUAL_UINT64(expected_first((size_t)UINT64_MAX),
                             prng_split_mix_64(&s3));
}

void test_splitmix_advances_state(void) {
    size_t s = 12345;
    uint64_t a = prng_split_mix_64(&s);
    uint64_t b = prng_split_mix_64(&s);
    TEST_ASSERT_NOT_EQUAL_UINT64(a, b);
    TEST_ASSERT_EQUAL_UINT64(12345ULL + 2ULL * 0x9e3779b97f4a7c15ULL,
                             (uint64_t)s);
}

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
/*        2. prng_next_b — C1 x C2                                       */
/* ===================================================================== */

void test_next_bool_null(void) { TEST_ASSERT_TRUE(prng_next_b(NULL)); }

void test_next_bool_single(void) {
    bool b = prng_next_b(&seed);
    TEST_ASSERT_TRUE(b == false || b == true);
}

void test_next_bool_balance(void) {
    int ones = 0;
    for (int i = 0; i < 10000; ++i) ones += prng_next_b(&seed) ? 1 : 0;
    TEST_ASSERT_INT_WITHIN(200, 5000, ones);
}

/* ===================================================================== */
/*  3. prng_next_i64 / prng_next_u64 / prng_next_d                     */
/* ===================================================================== */

void test_next_int64_null_returns_minus_one(void) {
    TEST_ASSERT_EQUAL_INT64(-1, prng_next_i64(NULL));
}

void test_next_uint64_null_returns_max(void) {
    TEST_ASSERT_EQUAL_UINT64(UINT64_MAX, prng_next_u64(NULL));
}

void test_next_uint64_matches_splitmix(void) {
    size_t s = seed;
    TEST_ASSERT_EQUAL_UINT64(prng_split_mix_64(&s), prng_next_u64(&seed));
}

void test_next_double_null_is_one(void) {
    TEST_ASSERT_EQUAL_DOUBLE(1.0, prng_next_d(NULL));
}

void test_next_double_unit_interval(void) {
    double sum = 0.0;
    for (int i = 0; i < 10000; ++i) {
        double v = prng_next_d(&seed);
        TEST_ASSERT_TRUE(v >= 0.0 && v <= 1.0);
        sum += v;
    }
    TEST_ASSERT_DOUBLE_WITHIN(0.02, 0.5, sum / 10000.0);
}

/* ===================================================================== */
/*  4. prng_range_i64 — C1 x C2 x C3 x C4                              */
/* ===================================================================== */

void test_range_int64_null_seed_min_gt_max(void) {
    int64_t v = prng_range_i64(NULL, 10, -10);
    TEST_ASSERT_TRUE(v >= -10 && v <= 10);
}

void test_range_int64_singleton(void) {
    int64_t v = prng_range_i64(&seed, 42, 42);
    TEST_ASSERT_EQUAL_INT64(42, v);
}

void test_range_int64_inverted_range(void) {
    for (int i = 0; i < 100; ++i) {
        int64_t v = prng_range_i64(&seed, 10, 0);
        TEST_ASSERT_TRUE(v >= 0 && v <= 10);
    }
}

void test_range_int64_two_values(void) {
    bool seen0 = false, seen1 = false;
    for (int i = 0; i < 100 && !(seen0 && seen1); ++i) {
        int64_t v = prng_range_i64(&seed, 0, 1);
        TEST_ASSERT_TRUE(v == 0 || v == 1);
        if (v == 0) seen0 = true;
        if (v == 1) seen1 = true;
    }
    TEST_ASSERT_TRUE(seen0 && seen1);
}

void test_range_int64_full_span_overflow(void) {
    size_t s_expected = seed;
    uint64_t expected_raw = prng_split_mix_64(&s_expected);
    int64_t expected = (int64_t)expected_raw;

    int64_t actual = prng_range_i64(&seed, INT64_MIN, INT64_MAX);
    TEST_ASSERT_EQUAL_INT64(expected, actual);
}

void test_range_int64_negative_span(void) {
    for (int i = 0; i < 50; ++i) {
        int64_t v = prng_range_i64(&seed, -100, -50);
        TEST_ASSERT_TRUE(v >= -100 && v <= -50);
    }
}

void test_range_int64_mixed_sign_span(void) {
    for (int i = 0; i < 100; ++i) {
        int64_t v = prng_range_i64(&seed, -50, 50);
        TEST_ASSERT_TRUE(v >= -50 && v <= 50);
    }
}

void test_range_int64_covers_span(void) {
    bool hit[6] = {0};
    for (int i = 0; i < 1000; ++i) {
        int64_t v = prng_range_i64(&seed, 0, 5);
        TEST_ASSERT_TRUE(v >= 0 && v <= 5);
        hit[v] = true;
    }
    for (int i = 0; i < 6; ++i)
        TEST_ASSERT_TRUE_MESSAGE(hit[i], "missing value");
}

/* ===================================================================== */
/*  5. prng_range_u64 — C1 x C2 x C3                                     */
/* ===================================================================== */

void test_range_uint64_singleton(void) {
    uint64_t v = prng_range_u64(&seed, 7, 7);
    TEST_ASSERT_EQUAL_UINT64(7, v);
}

void test_range_uint64_inverted(void) {
    for (int i = 0; i < 100; ++i) {
        uint64_t v = prng_range_u64(&seed, 100, 10);
        TEST_ASSERT_TRUE(v >= 10 && v <= 100);
    }
}

void test_range_uint64_full_span_wrap(void) {
    size_t s1 = seed;
    uint64_t raw = prng_split_mix_64(&s1);
    TEST_ASSERT_EQUAL_UINT64(raw, prng_range_u64(&seed, 0, UINT64_MAX));
}

void test_range_uint64_normal_span(void) {
    for (int i = 0; i < 100; ++i) {
        uint64_t v = prng_range_u64(&seed, 10, 20);
        TEST_ASSERT_TRUE(v >= 10 && v <= 20);
    }
}

/* NULL seed -> val = UINT64_MAX; (UINT64_MAX % 11) + 0 == 10. */
void test_range_uint64_null_seed(void) {
    TEST_ASSERT_EQUAL_UINT64(4ULL, prng_range_u64(NULL, 0, 10));
}

/* ===================================================================== */
/*  6. prng_range_d — C1 x C2 x C3                                       */
/* ===================================================================== */

void test_range_double_inverted(void) {
    for (int i = 0; i < 50; ++i) {
        double v = prng_range_d(&seed, 10.0, 0.0);
        TEST_ASSERT_TRUE(v >= 0.0 && v <= 10.0);
    }
}

void test_range_double_singleton(void) {
    double v = prng_range_d(&seed, 3.14, 3.14);
    TEST_ASSERT_EQUAL_DOUBLE(3.14, v);
}

void test_range_double_negative_interval(void) {
    for (int i = 0; i < 100; ++i) {
        double v = prng_range_d(&seed, -10.0, -5.0);
        TEST_ASSERT_TRUE(v >= -10.0 && v <= -5.0);
    }
}

void test_range_double_mixed_interval(void) {
    for (int i = 0; i < 100; ++i) {
        double v = prng_range_d(&seed, -1.0, 1.0);
        TEST_ASSERT_TRUE(v >= -1.0 && v <= 1.0);
    }
}

void test_range_double_null_seed_returns_max(void) {
    double v = prng_range_d(NULL, 1.0, 5.0);
    TEST_ASSERT_EQUAL_DOUBLE(5.0, v);
}

void test_range_double_mean(void) {
    double sum = 0.0;
    for (int i = 0; i < 10000; ++i) sum += prng_range_d(&seed, 0.0, 10.0);
    TEST_ASSERT_DOUBLE_WITHIN(0.2, 5.0, sum / 10000.0);
}

/* ===================================================================== */
/*  7. prng_next_gaussian_std                                            */
/* ===================================================================== */

void test_gaussian_std_null_seed(void) {
    TEST_ASSERT_EQUAL_DOUBLE(0.0, prng_next_gaussian_std(NULL));
}

void test_gaussian_std_moments(void) {
    double sum = 0.0, sum_sq = 0.0;
    const int N = 20000;
    for (int i = 0; i < N; ++i) {
        double v = prng_next_gaussian_std(&seed);
        TEST_ASSERT_TRUE(isfinite(v));
        sum += v;
        sum_sq += v * v;
    }
    double mean = sum / N;
    double variance = sum_sq / N - mean * mean;
    TEST_ASSERT_DOUBLE_WITHIN(0.05, 0.0, mean);
    TEST_ASSERT_DOUBLE_WITHIN(0.10, 1.0, variance);
}

/* ===================================================================== */
/*  8. prng_gaussian_2sigma — White-box (richiede esposizione internals) */
/* ===================================================================== */

void test_gauss2s_sigma_zero(void) {
    size_t s_before = seed;
    TEST_ASSERT_EQUAL_DOUBLE(5.0, prng_gaussian_2sigma(&seed, 5.0, 0.0, false));
    TEST_ASSERT_EQUAL_UINT64(s_before, seed);
}

void test_gauss2s_sigma_negative(void) {
    TEST_ASSERT_EQUAL_DOUBLE(-3.0,
                             prng_gaussian_2sigma(&seed, -3.0, -1.0, true));
}

/* White-box: copre il ramo x < low (clamping inferiore con strict_bell=false).
 */
void test_gauss2s_non_strict_clamp_low(void) {
    size_t s = 0;
    TEST_ASSERT_TRUE(find_seed_for_z0_threshold(false, &s));
    const double mean = 10.0;
    const double sigma = 2.0;
    const double expected_low = mean - 2.0 * sigma; /* 6.0 */
    double v = prng_gaussian_2sigma(&s, mean, sigma, false);
    TEST_ASSERT_DOUBLE_WITHIN(1e-12, expected_low, v);
}

/* White-box: copre il ramo x > high (clamping superiore con strict_bell=false).
 */
void test_gauss2s_non_strict_clamp_high(void) {
    size_t s = 0;
    TEST_ASSERT_TRUE(find_seed_for_z0_threshold(true, &s));
    const double mean = 10.0;
    const double sigma = 2.0;
    const double expected_high = mean + 2.0 * sigma; /* 14.0 */
    double v = prng_gaussian_2sigma(&s, mean, sigma, false);
    TEST_ASSERT_DOUBLE_WITHIN(1e-12, expected_high, v);
}

/* White-box: copre il ciclo di retry in strict_bell=true quando il primo
 * campione cade fuori da [low, high] e un campione successivo rientra. */
void test_gauss2s_strict_bell_retry_path(void) {
    size_t s = 0;
    TEST_ASSERT_TRUE(find_seed_for_z0_threshold(true, &s));
    double v = prng_gaussian_2sigma(&s, 0.0, 1.0, true);
    TEST_ASSERT_TRUE(v >= -2.0 && v <= 2.0);
}

void test_gauss2s_null_seed(void) {
    TEST_ASSERT_EQUAL_DOUBLE(7.5, prng_gaussian_2sigma(NULL, 7.5, 1.0, false));
    TEST_ASSERT_EQUAL_DOUBLE(7.5, prng_gaussian_2sigma(NULL, 7.5, 1.0, true));
}

/* ===================================================================== */
/*  9. prng_gaussian_range & prng_random_seed                            */
/* ===================================================================== */

void test_gauss_range_null_seed_returns_min(void) {
    TEST_ASSERT_EQUAL_DOUBLE(2.0, prng_gaussian_range(NULL, 2.0, 8.0));
}

void test_gauss_range_empty(void) {
    size_t s_before = seed;
    TEST_ASSERT_EQUAL_DOUBLE(5.0, prng_gaussian_range(&seed, 5.0, 5.0));
    TEST_ASSERT_EQUAL_DOUBLE(5.0, prng_gaussian_range(&seed, 5.0, 3.0));
    TEST_ASSERT_EQUAL_UINT64(s_before, seed);
}

void test_gauss_range_bounds(void) {
    for (int i = 0; i < 500; ++i) {
        double v = prng_gaussian_range(&seed, -2.0, 6.0);
        TEST_ASSERT_TRUE(v >= -2.0 && v <= 6.0);
    }
}

void test_gauss_range_mean_centered(void) {
    const int N = 5000;
    double sum = 0.0;
    for (int i = 0; i < N; ++i) sum += prng_gaussian_range(&seed, 0.0, 10.0);
    TEST_ASSERT_DOUBLE_WITHIN(0.15, 5.0, sum / N);
}

void test_random_seed_non_zero_and_distinct(void) {
    prng_seed_t s1 = prng_random_seed();
    prng_seed_t s2 = prng_random_seed();
    TEST_ASSERT_NOT_EQUAL_UINT64(0U, (uint64_t)s1);
    TEST_ASSERT_NOT_EQUAL_UINT64(0U, (uint64_t)s2);
    TEST_ASSERT_NOT_EQUAL_UINT64((uint64_t)s1, (uint64_t)s2);
}

/* ===================================================================== */
/*                        Cross-cutting: determinism                     */
/* ===================================================================== */

void test_determinism_replay(void) {
    size_t a = 999;
    size_t b = 999;
    for (int i = 0; i < 100; ++i) {
        TEST_ASSERT_EQUAL_UINT64(prng_split_mix_64(&a), prng_split_mix_64(&b));
    }
}

void test_determinism_seed_isolation(void) {
    size_t s1 = 1, s2 = 2;
    TEST_ASSERT_NOT_EQUAL_UINT64(prng_split_mix_64(&s1),
                                 prng_split_mix_64(&s2));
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

    /* 8. gaussian_2sigma (white-box) */
    RUN_TEST(test_gauss2s_sigma_zero);
    RUN_TEST(test_gauss2s_sigma_negative);
    RUN_TEST(test_gauss2s_non_strict_clamp_low);
    RUN_TEST(test_gauss2s_non_strict_clamp_high);
    RUN_TEST(test_gauss2s_strict_bell_retry_path);
    RUN_TEST(test_gauss2s_null_seed);

    /* 9. gaussian_range & random_seed */
    RUN_TEST(test_gauss_range_null_seed_returns_min);
    RUN_TEST(test_gauss_range_empty);
    RUN_TEST(test_gauss_range_bounds);
    RUN_TEST(test_gauss_range_mean_centered);
    RUN_TEST(test_random_seed_non_zero_and_distinct);

    /* Cross-cutting */
    RUN_TEST(test_determinism_replay);
    RUN_TEST(test_determinism_seed_isolation);

    return UNITY_END();
}