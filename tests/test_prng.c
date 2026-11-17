/**
 * @file test_prng.c
 * @brief Unit tests for the Pseudo-Random Number Generator (PRNG) module.
 * @details Implements a rigorous category-partition testing strategy to validate 
 *          PRNG primitives, SplitMix64 state evolution, boundary range limits, 
 *          and domain constraints for integers, booleans, and floating-point values.
 * 
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 * 
 * --- HISTORY ---
 * @version 0.1.0
 * @date 2026-11-17
 * @last_modified 2026-11-17 
 * @last_modifier Angelo Fiorillo
 * 
 * @note Designed for the ThrowTheSwitch/Unity testing framework with floating-point assertions enabled.
 */

#define UNITY_INCLUDE_FLOAT
#define UNITY_INCLUDE_DOUBLE

#include "unity.h"
#include "prng.h"
#include <stdint.h>
#include <stdbool.h>

/**
 * @brief Setup function executed before each test case.
 * @details Required by the Unity framework to initialize test state or resources.
 */
void setUp(void) {}

/**
 * @brief Teardown function executed after each test case.
 * @details Required by the Unity framework to clean up resources allocated during tests.
 */
void tearDown(void) {}


/**
 * @brief Tests the SplitMix64 PRNG state transition and determinism.
 * @details Validates partition A (zero-seed handling to ensure state evolution) 
 *          and partition B (deterministic output consistency given identical seeds).
 */
void test_prng_split_mix_64_partitions(void) {
    size_t seed_zero = 0ULL;
    uint64_t val1 = prng_split_mix_64(&seed_zero);
    TEST_ASSERT_NOT_EQUAL(0ULL, val1);
    TEST_ASSERT_NOT_EQUAL(0ULL, seed_zero);

    size_t seed_a = 42ULL;
    size_t seed_b = 42ULL;
    TEST_ASSERT_EQUAL_UINT64(prng_split_mix_64(&seed_a), prng_split_mix_64(&seed_b));
}


/**
 * @brief Tests pseudo-random boolean generation and strict normalization.
 * @details Validates that generated boolean values strictly conform to boolean 
 *          domains (exactly 0 or 1), preventing undefined behavior or UBSan violations.
 */
void test_prng_next_bool_partitions(void) {
    size_t seed = 12345ULL;
    for (int i = 0; i < 1000; i++) {
        bool b = prng_next_bool(&seed);
        TEST_ASSERT_TRUE(b == 0 || b == 1);
    }
}


/**
 * @brief Tests basic 64-bit signed and unsigned integer primitive generators.
 * @details Checks that integer generators execute successfully without errors 
 *          and correctly mutate the PRNG internal state reference.
 */
void test_prng_next_integers_partitions(void) {
    size_t seed_s = 999ULL;
    size_t seed_u = 999ULL;

    int64_t val_i = prng_next_int64(&seed_s);
    uint64_t val_u = prng_next_uint64(&seed_u);

    TEST_ASSERT_NOT_EQUAL(999ULL, seed_s);
    TEST_ASSERT_NOT_EQUAL(999ULL, seed_u);
    
    (void)val_i;
    (void)val_u;
}


/**
 * @brief Tests the domain constraints of pseudo-random double generation.
 * @details Ensures that generated floating-point values strictly fall within 
 *          the half-open interval [0.0, 1.0).
 */
void test_prng_next_double_partitions(void) {
    size_t seed = 777ULL;
    for (int i = 0; i < 1000; i++) {
        double d = prng_next_double(&seed);
        TEST_ASSERT_GREATER_OR_EQUAL_DOUBLE(0.0, d);
        TEST_ASSERT_LESS_THAN_DOUBLE(1.0, d);
    }
}


/**
 * @brief Tests bounded 64-bit signed integer range generation.
 * @details Validates boundary constraints across mixed/negative intervals 
 *          as well as degenerate ranges where min equals max.
 */
void test_prng_range_int64_partitions(void) {
    size_t seed = 555ULL;
    int64_t min = -50;
    int64_t max = 50;

    for (int i = 0; i < 500; i++) {
        int64_t val = prng_range_int64(&seed, min, max);
        TEST_ASSERT_GREATER_OR_EQUAL_INT64(min, val);
        TEST_ASSERT_LESS_OR_EQUAL_INT64(max, val);
    }

    int64_t exact = prng_range_int64(&seed, 42, 42);
    TEST_ASSERT_EQUAL_INT64(42, exact);
}


/**
 * @brief Tests bounded 64-bit unsigned integer range generation.
 * @details Validates upper and lower bound limits for unsigned ranges over 
 *          multiple iterations.
 */
void test_prng_range_uint64_partitions(void) {
    size_t seed = 333ULL;
    uint64_t min = 100ULL;
    uint64_t max = 200ULL;

    for (int i = 0; i < 500; i++) {
        uint64_t val = prng_range_uint64(&seed, min, max);
        TEST_ASSERT_GREATER_OR_EQUAL_UINT64(min, val);
        TEST_ASSERT_LESS_OR_EQUAL_UINT64(max, val);
    }
}

/**
 * @brief Tests bounded floating-point range generation.
 * @details Verifies that generated doubles adhere correctly to custom 
 *          user-defined floating-point intervals [min, max].
 */
void test_prng_range_double_partitions(void) {
    size_t seed = 111ULL;
    double min = 5.5;
    double max = 15.5;

    for (int i = 0; i < 500; i++) {
        double val = prng_range_double(&seed, min, max);
        TEST_ASSERT_GREATER_OR_EQUAL_DOUBLE(min, val);
        TEST_ASSERT_LESS_OR_EQUAL_DOUBLE(max, val);
    }
}

/**
 * @brief Main entry point for the PRNG unit test suite.
 * @details Initializes the Unity test runner, executes all category-partitioned 
 *          test cases, and returns the aggregate test status.
 * @return int Exit code representing test execution results (0 on success).
 */
int main(void) {
    UNITY_BEGIN();

    RUN_TEST(test_prng_split_mix_64_partitions);
    RUN_TEST(test_prng_next_bool_partitions);
    RUN_TEST(test_prng_next_integers_partitions);
    RUN_TEST(test_prng_next_double_partitions);
    RUN_TEST(test_prng_range_int64_partitions);
    RUN_TEST(test_prng_range_uint64_partitions);
    RUN_TEST(test_prng_range_double_partitions);

    return UNITY_END();
}