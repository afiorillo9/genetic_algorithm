/**
 * @file test_gene.c
 * @brief Unit tests for polymorphic genes using the Category-Partition Method.
 * @details Validates PRNG dispatching, boundary conditions, negative ranges,
 *          degenerate intervals, and type-safe gene initializations.
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.2.0
 * @date 2026-11-17
 * @last_modified 2026-11-17
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Category-partition testing for boolean, signed, unsigned, and double gene
 * domains.
 * - Boundary value analysis for edge cases (min == max, negative ranges,
 * inverted bounds).
 * - Custom formatting helpers for test suite execution logs.
 *
 * @note Requires Unity framework with floating-point support enabled.
 */

#include <float.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "gene.h"
#include "prng.h"
#include "unity.h"

void setUp(void) {}
void tearDown(void) {}

/**************************************************************************************
********************************* BOOL PARTITION
***************************************
***************************************************************************************/

void test_gene_prng_bool_domain(void) {
  size_t seed = 123456789ULL;
  size_t size = 100;
  for (size_t i = 0; i < size; i++) {
    gene_t gene;
    gene_t min = {.val_b = false};
    gene_t max = {.val_b = true};
    gene_prng_bool(&seed, &gene, min, max);
    TEST_ASSERT_TRUE(gene.val_b == 0 || gene.val_b == 1);
  }
}

void test_gene_prng_bool_limit_zero(void) {
  size_t seed = 123456789ULL;
  gene_t gene;
  gene_t min = {.val_b = false};
  gene_t max = {.val_b = false};
  gene_prng_bool(&seed, &gene, min, max);
  TEST_ASSERT_EQUAL_INT(0, gene.val_b);
}

void test_gene_prng_bool_limit_one(void) {
  size_t seed = 123456789ULL;
  gene_t gene;
  gene_t min = {.val_b = true};
  gene_t max = {.val_b = true};
  gene_prng_bool(&seed, &gene, min, max);
  TEST_ASSERT_EQUAL_INT(1, gene.val_b);
}

/**************************************************************************************
********************************* INT64 PARTITION
***************************************
***************************************************************************************/

void test_gene_prng_int64_standard_range(void) {
  size_t seed = 987654321ULL;
  gene_t gene = {.val_i = 0};
  gene_t min = {.val_i = 0};
  gene_t max = {.val_i = 10};
  gene_prng_int64(&seed, &gene, min, max);
  TEST_ASSERT_GREATER_OR_EQUAL_INT64(min.val_i, gene.val_i);
  TEST_ASSERT_LESS_OR_EQUAL_INT64(max.val_i, gene.val_i);
}

void test_gene_prng_int64_half_negative_range(void) {
  size_t seed = 987654321ULL;
  gene_t gene = {.val_i = 0};
  gene_t min = {.val_i = -10};
  gene_t max = {.val_i = 2};
  gene_prng_int64(&seed, &gene, min, max);
  TEST_ASSERT_GREATER_OR_EQUAL_INT64(min.val_i, gene.val_i);
  TEST_ASSERT_LESS_OR_EQUAL_INT64(max.val_i, gene.val_i);
}

void test_gene_prng_int64_fully_negative_range(void) {
  size_t seed = 9876543321ULL;
  gene_t min = {.val_i = -10};
  gene_t max = {.val_i = -2};
  gene_t gene = {.val_i = 0};
  gene_prng_int64(&seed, &gene, min, max);
  TEST_ASSERT_GREATER_OR_EQUAL_INT64(min.val_i, gene.val_i);
  TEST_ASSERT_LESS_OR_EQUAL_INT64(max.val_i, gene.val_i);
}

void test_gene_prng_int64_degenerate_range(void) {
  size_t seed = 987654321ULL;
  gene_t gene = {.val_i = 0};
  gene_t min = {.val_i = 42};
  gene_t max = {.val_i = 42};
  gene_prng_int64(&seed, &gene, min, max);
  TEST_ASSERT_EQUAL_INT64(min.val_i, gene.val_i);
}

void test_gene_prng_int64_inverted_bounds(void) {
  size_t seed = 987654321ULL;
  gene_t gene = {.val_i = 0};
  gene_t min = {.val_i = 10};
  gene_t max = {.val_i = 0};
  gene_prng_int64(&seed, &gene, min, max);
  TEST_ASSERT_GREATER_OR_EQUAL_UINT64(max.val_i, gene.val_i);
  TEST_ASSERT_LESS_OR_EQUAL_UINT64(min.val_i, gene.val_i);
}

/**************************************************************************************
********************************* UINT64 PARTITION
***************************************
***************************************************************************************/

void test_gene_prng_uint64_standard_range(void) {
  size_t seed = 111222ULL;
  gene_t gene = {.val_u = 0};
  gene_t min = {.val_u = 100};
  gene_t max = {.val_u = 200};
  gene_prng_uint64(&seed, &gene, min, max);
  TEST_ASSERT_GREATER_OR_EQUAL_UINT64(min.val_u, gene.val_u);
  TEST_ASSERT_LESS_OR_EQUAL_UINT64(max.val_u, gene.val_u);
}

void test_gene_prng_uint64_degenerate_range(void) {
  size_t seed = 111222ULL;
  gene_t gene = {.val_u = 0};
  gene_t min = {.val_u = 100};
  gene_t max = {.val_u = 100};
  gene_prng_uint64(&seed, &gene, min, max);
  TEST_ASSERT_EQUAL(min.val_u, gene.val_u);
}

void test_gene_prng_uint64_inverted_bounds(void) {
  size_t seed = 987654321ULL;
  gene_t gene = {.val_u = 0};
  gene_t min = {.val_u = 10};
  gene_t max = {.val_u = 0};
  gene_prng_int64(&seed, &gene, min, max);
  TEST_ASSERT_GREATER_OR_EQUAL_UINT64(max.val_u, gene.val_u);
  TEST_ASSERT_LESS_OR_EQUAL_UINT64(min.val_u, gene.val_u);
}

/**************************************************************************************
********************************* DOUBLE PARTITION
***************************************
***************************************************************************************/

void test_gene_prng_double_standard_range(void) {
  size_t seed = 333444ULL;
  gene_t gene = {.val_d = 0.0};
  gene_t min = {.val_d = 5.5};
  gene_t max = {.val_d = 15.5};
  gene_prng_double(&seed, &gene, min, max);
  TEST_ASSERT_GREATER_OR_EQUAL_DOUBLE(min.val_d, gene.val_d);
  TEST_ASSERT_LESS_OR_EQUAL_DOUBLE(max.val_d, gene.val_d);
}

void test_gene_prng_double_inverted_range(void) {
  size_t seed = 333444ULL;
  gene_t gene = {.val_d = 0.0};
  gene_t min = {.val_d = 15.5};
  gene_t max = {.val_d = 5.5};
  gene_prng_double(&seed, &gene, min, max);
  TEST_ASSERT_GREATER_OR_EQUAL_DOUBLE(max.val_d, gene.val_d);
  TEST_ASSERT_LESS_OR_EQUAL_DOUBLE(min.val_d, gene.val_d);
}

void test_gene_prng_double_standard_half_negative_range(void) {
  size_t seed = 333444ULL;
  gene_t gene = {.val_d = 0.0};
  gene_t min = {.val_d = -5.5};
  gene_t max = {.val_d = 15.5};
  gene_prng_double(&seed, &gene, min, max);
  TEST_ASSERT_GREATER_OR_EQUAL_DOUBLE(min.val_d, gene.val_d);
  TEST_ASSERT_LESS_OR_EQUAL_DOUBLE(max.val_d, gene.val_d);
}

void test_gene_prng_double_standard_fully_negative_range(void) {
  size_t seed = 333444ULL;
  gene_t gene = {.val_d = 0.0};
  gene_t min = {.val_d = -15.2};
  gene_t max = {.val_d = -5.3};
  gene_prng_double(&seed, &gene, min, max);
  TEST_ASSERT_GREATER_OR_EQUAL_DOUBLE(min.val_d, gene.val_d);
  TEST_ASSERT_LESS_OR_EQUAL_DOUBLE(max.val_d, gene.val_d);
}

void test_gene_prng_double_standard_degenerate_range(void) {
  size_t seed = 333444ULL;
  gene_t gene = {.val_d = 0.0};
  gene_t min = {.val_d = -5.5};
  gene_t max = {.val_d = -5.5};
  gene_prng_double(&seed, &gene, min, max);
  TEST_ASSERT_GREATER_OR_EQUAL_DOUBLE(min.val_d, gene.val_d);
  TEST_ASSERT_LESS_OR_EQUAL_DOUBLE(max.val_d, gene.val_d);
}

void test_gene_prng_double_max_range(void) {
  size_t seed = 333444ULL;
  gene_t gene = {.val_d = 0.0};
  gene_t min = {.val_d = DBL_MIN};
  gene_t max = {.val_d = DBL_MAX};
  gene_prng_double(&seed, &gene, min, max);
  TEST_ASSERT_GREATER_OR_EQUAL_DOUBLE(min.val_d, gene.val_d);
  TEST_ASSERT_LESS_OR_EQUAL_DOUBLE(max.val_d, gene.val_d);
}

/**************************************************************************************
****************************** DISPATCHER PARTITION
************************************
***************************************************************************************/

void test_gene_prng_dispatch_default_bool_type(void) {
  prng_gene_f gene_bool = prng_dispatch_default(TYPE_BOOL);
  TEST_ASSERT_EQUAL(gene_prng_bool, gene_bool);
}

void test_gene_prng_dispatch_default_int64_type(void) {
  prng_gene_f gene_int = prng_dispatch_default(TYPE_INT);
  TEST_ASSERT_EQUAL(gene_prng_int64, gene_int);
}

void test_gene_prng_dispatch_default_uint64_type(void) {
  prng_gene_f gene_uint = prng_dispatch_default(TYPE_UINT);
  TEST_ASSERT_EQUAL(gene_prng_uint64, gene_uint);
}

void test_gene_prng_dispatch_default_double_type(void) {
  prng_gene_f gene_double = prng_dispatch_default(TYPE_DOUBLE);
  TEST_ASSERT_EQUAL(gene_prng_double, gene_double);
}

void test_gene_init_bool_type(void) {
  size_t seed = 1282374;
  gene_specs_t specs = {
      .type = TYPE_BOOL, .min.val_b = 0, .max.val_b = 1, .step.val_b = 1};
  gene_t gene;
  int status = gene_init(&seed, &specs, prng_dispatch_default, &gene);
  TEST_ASSERT_EQUAL(0, status);
  TEST_ASSERT_TRUE(gene.val_b == 0 || gene.val_b == 1);
}

void test_gene_init_int_type(void) {
  size_t seed = 1282374;
  gene_specs_t specs = {
      .type = TYPE_INT, .min.val_i = -10, .max.val_i = 10, .step.val_i = 1};
  gene_t gene;
  int status = gene_init(&seed, &specs, prng_dispatch_default, &gene);
  TEST_ASSERT_EQUAL(0, status);
  TEST_ASSERT_LESS_OR_EQUAL(specs.max.val_i, gene.val_i);
  TEST_ASSERT_GREATER_OR_EQUAL(specs.min.val_i, gene.val_i);
}

void test_gene_init_uint_type(void) {
  size_t seed = 1282374;
  gene_specs_t specs = {
      .type = TYPE_UINT, .min.val_u = 0, .max.val_u = 10, .step.val_u = 1};
  gene_t gene;
  int status = gene_init(&seed, &specs, prng_dispatch_default, &gene);
  TEST_ASSERT_EQUAL(0, status);
  TEST_ASSERT_LESS_OR_EQUAL(specs.max.val_u, gene.val_u);
  TEST_ASSERT_GREATER_OR_EQUAL(specs.min.val_u, gene.val_u);
}

void test_gene_init_double_type(void) {
  size_t seed = 1282374;
  gene_specs_t specs = {.type = TYPE_DOUBLE,
                        .min.val_d = 0.5,
                        .max.val_d = 10.7,
                        .step.val_d = 0.1};
  gene_t gene;
  int status = gene_init(&seed, &specs, prng_dispatch_default, &gene);
  TEST_ASSERT_EQUAL(0, status);
  TEST_ASSERT_LESS_OR_EQUAL(specs.max.val_d, gene.val_d);
  TEST_ASSERT_GREATER_OR_EQUAL(specs.min.val_d, gene.val_d);
}

void test_gene_init_dispatcher_null(void) {
  size_t seed = 1282374;
  gene_specs_t specs = {.type = TYPE_DOUBLE,
                        .min.val_d = 0.5,
                        .max.val_d = 10.7,
                        .step.val_d = 0.1};
  gene_t gene;
  int status = gene_init(&seed, &specs, NULL, &gene);
  TEST_ASSERT_EQUAL(1, status);
}

void test_gene_init_specs_null(void) {
  size_t seed = 1282374;
  gene_t gene;
  int status = gene_init(&seed, NULL, prng_dispatch_default, &gene);
  TEST_ASSERT_EQUAL(1, status);
}

void test_gene_init_seed_null(void) {
  gene_specs_t specs = {.type = TYPE_DOUBLE,
                        .min.val_d = 0.5,
                        .max.val_d = 10.7,
                        .step.val_d = 0.1};
  gene_t gene;
  int status = gene_init(NULL, &specs, prng_dispatch_default, &gene);
  TEST_ASSERT_EQUAL(1, status);
}

void test_gene_init_gene_null(void) {
  size_t seed = 1282374;
  gene_specs_t specs = {.type = TYPE_DOUBLE,
                        .min.val_d = 0.5,
                        .max.val_d = 10.7,
                        .step.val_d = 0.1};
  int status = gene_init(&seed, &specs, prng_dispatch_default, NULL);
  TEST_ASSERT_EQUAL(1, status);
}

/**************************************************************************************
**************************** GENE TO DOUBLE PARTITION
**********************************
***************************************************************************************/

void test_gene_to_double_type_bool(void) {
  gene_t gene;
  gene.val_b = 1;
  double result = gene_to_double(gene, TYPE_BOOL);
  TEST_ASSERT_LESS_OR_EQUAL(1 + GENE_EPSILON, result);
  TEST_ASSERT_GREATER_OR_EQUAL(1 - GENE_EPSILON, result);
}

void test_gene_to_double_type_int(void) {
  gene_t gene;
  int64_t val = -176;
  gene.val_i = val;
  double result = gene_to_double(gene, TYPE_INT);
  TEST_ASSERT_LESS_OR_EQUAL(val + GENE_EPSILON, result);
  TEST_ASSERT_GREATER_OR_EQUAL(val - GENE_EPSILON, result);
}

void test_gene_to_double_type_int_max(void) {
  gene_t gene;
  int64_t val = INT64_MAX;
  gene.val_i = val;
  double result = gene_to_double(gene, TYPE_INT);
  TEST_ASSERT_DOUBLE_WITHIN(1e12, (double)val, result);
}
void test_gene_to_double_type_int_min(void) {
  gene_t gene;
  int64_t val = INT64_MIN;
  gene.val_i = val;
  double result = gene_to_double(gene, TYPE_INT);
  TEST_ASSERT_LESS_OR_EQUAL(val + GENE_EPSILON, result);
  TEST_ASSERT_GREATER_OR_EQUAL(val, result);
}

void test_gene_to_double_type_uint(void) {
  gene_t gene;
  uint64_t val = 176;
  gene.val_u = val;
  double result = gene_to_double(gene, TYPE_UINT);
  TEST_ASSERT_LESS_OR_EQUAL(val + GENE_EPSILON, result);
  TEST_ASSERT_GREATER_OR_EQUAL(val - GENE_EPSILON, result);
}

void test_gene_to_double_type_uint_max(void) {
  gene_t gene;
  uint64_t val = UINT_MAX;
  gene.val_u = val;
  double result = gene_to_double(gene, TYPE_UINT);
  TEST_ASSERT_LESS_OR_EQUAL(val, result);
  TEST_ASSERT_GREATER_OR_EQUAL(val - GENE_EPSILON, result);
}

void test_gene_to_double_type_double(void) {
  gene_t gene;
  double val = 10.6;
  gene.val_d = val;
  double result = gene_to_double(gene, TYPE_DOUBLE);
  TEST_ASSERT_LESS_OR_EQUAL(val + GENE_EPSILON, result);
  TEST_ASSERT_GREATER_OR_EQUAL(val - GENE_EPSILON, result);
}

void test_gene_to_double_type_double_max(void) {
  gene_t gene;
  double val = DBL_MAX;
  gene.val_d = val;
  double result = gene_to_double(gene, TYPE_DOUBLE);
  TEST_ASSERT_EQUAL_DOUBLE(val, result);
}

void test_gene_to_double_type_double_min(void) {
  gene_t gene;
  double val = DBL_MIN;
  gene.val_d = val;
  double result = gene_to_double(gene, TYPE_DOUBLE);
  TEST_ASSERT_EQUAL_DOUBLE(val, result);
}

void test_gene_to_double_type_unkown(void) {
  gene_t gene;
  gene.val_d = 12.3;
  double result = gene_to_double(gene, 100);
  TEST_ASSERT_LESS_OR_EQUAL(GENE_EPSILON, result);
  TEST_ASSERT_GREATER_OR_EQUAL(-GENE_EPSILON, result);
}

/**************************************************************************************
****************************** GENE IS EQUAL PARTITION
*********************************
***************************************************************************************/

/**************************************************************************************
****************************** GENE IS EQUAL PARTITION
*********************************
***************************************************************************************/

void test_gene_is_equal_bool_true(void) {
  gene_t a = {.val_b = true};
  gene_t b = {.val_b = true};
  gene_specs_t specs_a = {.type = TYPE_BOOL,
                          .min.val_b = false,
                          .max.val_b = true,
                          .step.val_b = true};
  gene_specs_t specs_b = {.type = TYPE_BOOL,
                          .min.val_b = false,
                          .max.val_b = true,
                          .step.val_b = true};
  TEST_ASSERT_TRUE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_gene_is_equal_bool_false_value(void) {
  gene_t a = {.val_b = true};
  gene_t b = {.val_b = false};
  gene_specs_t specs_a = {.type = TYPE_BOOL,
                          .min.val_b = false,
                          .max.val_b = true,
                          .step.val_b = true};
  gene_specs_t specs_b = {.type = TYPE_BOOL,
                          .min.val_b = false,
                          .max.val_b = true,
                          .step.val_b = true};
  TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_gene_is_equal_int64_true(void) {
  gene_t a = {.val_i = 42};
  gene_t b = {.val_i = 42};
  gene_specs_t specs_a = {
      .type = TYPE_INT, .min.val_i = 0, .max.val_i = 100, .step.val_i = 1};
  gene_specs_t specs_b = {
      .type = TYPE_INT, .min.val_i = 0, .max.val_i = 100, .step.val_i = 1};
  TEST_ASSERT_TRUE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_gene_is_equal_int64_false_specs(void) {
  gene_t a = {.val_i = 42};
  gene_t b = {.val_i = 42};
  gene_specs_t specs_a = {
      .type = TYPE_INT, .min.val_i = 0, .max.val_i = 100, .step.val_i = 1};
  gene_specs_t specs_b = {.type = TYPE_INT,
                          .min.val_i = 0,
                          .max.val_i = 50,
                          .step.val_i = 1};  // Max diverso!
  TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_gene_is_equal_uint64_true(void) {
  gene_t a = {.val_u = 100ULL};
  gene_t b = {.val_u = 100ULL};
  gene_specs_t specs_a = {
      .type = TYPE_UINT, .min.val_u = 0, .max.val_u = 1000, .step.val_u = 1};
  gene_specs_t specs_b = {
      .type = TYPE_UINT, .min.val_u = 0, .max.val_u = 1000, .step.val_u = 1};
  TEST_ASSERT_TRUE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_gene_is_equal_double_true_within_epsilon(void) {
  gene_t a = {.val_d = 10.0000001};
  gene_t b = {.val_d = 10.0000002};
  gene_specs_t specs_a = {.type = TYPE_DOUBLE,
                          .min.val_d = 0.0,
                          .max.val_d = 20.0,
                          .step.val_d = 0.1};
  gene_specs_t specs_b = {.type = TYPE_DOUBLE,
                          .min.val_d = 0.0,
                          .max.val_d = 20.0,
                          .step.val_d = 0.1};
  TEST_ASSERT_TRUE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_gene_is_equal_double_false_value(void) {
  gene_t a = {.val_d = 10.0};
  gene_t b = {.val_d = 10.5};
  gene_specs_t specs_a = {.type = TYPE_DOUBLE,
                          .min.val_d = 0.0,
                          .max.val_d = 20.0,
                          .step.val_d = 0.1};
  gene_specs_t specs_b = {.type = TYPE_DOUBLE,
                          .min.val_d = 0.0,
                          .max.val_d = 20.0,
                          .step.val_d = 0.1};
  TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_gene_is_equal_null_specs_guard(void) {
  gene_t a = {.val_i = 10};
  gene_t b = {.val_i = 10};
  gene_specs_t specs_valid = {
      .type = TYPE_INT, .min.val_i = 0, .max.val_i = 20, .step.val_i = 1};
  TEST_ASSERT_FALSE(gene_is_equal(a, NULL, b, &specs_valid));
  TEST_ASSERT_FALSE(gene_is_equal(a, &specs_valid, b, NULL));
  TEST_ASSERT_FALSE(gene_is_equal(a, NULL, b, NULL));
}

void test_gene_is_equal_mismatched_types(void) {
  gene_t a = {.val_i = 10};
  gene_t b = {.val_u = 10ULL};
  gene_specs_t specs_a = {
      .type = TYPE_INT, .min.val_i = 0, .max.val_i = 20, .step.val_i = 1};
  gene_specs_t specs_b = {
      .type = TYPE_UINT, .min.val_u = 0, .max.val_u = 20, .step.val_u = 1};
  TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

//=========================================================================================

static void print_title(const char* title) {
  printf("\n*****************************");
  printf("\n%s", title);
  printf("\n*****************************\n");
}

static void print_sub_title(const char* sub_title) {
  printf("\n === %s ===\n", sub_title);
}

int main(void) {
  UNITY_BEGIN();

  print_title(" TEST SUITE: GENE MODULE ");

  print_sub_title("TEST GENE PRNG BOOL");
  RUN_TEST(test_gene_prng_bool_domain);
  RUN_TEST(test_gene_prng_bool_limit_zero);
  RUN_TEST(test_gene_prng_bool_limit_one);

  print_sub_title("TEST GENE PRNG INT64");
  RUN_TEST(test_gene_prng_int64_standard_range);
  RUN_TEST(test_gene_prng_int64_half_negative_range);
  RUN_TEST(test_gene_prng_int64_fully_negative_range);
  RUN_TEST(test_gene_prng_int64_degenerate_range);
  RUN_TEST(test_gene_prng_int64_inverted_bounds);

  print_sub_title("TEST GENE PRNG UINT64");
  RUN_TEST(test_gene_prng_uint64_standard_range);
  RUN_TEST(test_gene_prng_uint64_degenerate_range);
  RUN_TEST(test_gene_prng_uint64_inverted_bounds);

  print_sub_title("TEST GENE PRNG DOUBLE");
  RUN_TEST(test_gene_prng_double_standard_range);
  RUN_TEST(test_gene_prng_double_inverted_range);
  RUN_TEST(test_gene_prng_double_standard_half_negative_range);
  RUN_TEST(test_gene_prng_double_standard_fully_negative_range);
  RUN_TEST(test_gene_prng_double_standard_degenerate_range);
  RUN_TEST(test_gene_prng_double_max_range);

  print_sub_title("TEST GENE PRNG DISPATCHER");
  RUN_TEST(test_gene_prng_dispatch_default_bool_type);
  RUN_TEST(test_gene_prng_dispatch_default_int64_type);
  RUN_TEST(test_gene_prng_dispatch_default_uint64_type);
  RUN_TEST(test_gene_prng_dispatch_default_double_type);

  print_sub_title("TEST GENE INIT");
  RUN_TEST(test_gene_init_bool_type);
  RUN_TEST(test_gene_init_int_type);
  RUN_TEST(test_gene_init_uint_type);
  RUN_TEST(test_gene_init_double_type);
  RUN_TEST(test_gene_init_dispatcher_null);
  RUN_TEST(test_gene_init_gene_null);
  RUN_TEST(test_gene_init_seed_null);
  RUN_TEST(test_gene_init_specs_null);

  print_sub_title("TEST GENE TO DOUBLE");
  RUN_TEST(test_gene_to_double_type_bool);
  RUN_TEST(test_gene_to_double_type_int);
  RUN_TEST(test_gene_to_double_type_uint);
  RUN_TEST(test_gene_to_double_type_double);
  RUN_TEST(test_gene_to_double_type_int_min);
  RUN_TEST(test_gene_to_double_type_int_max);
  RUN_TEST(test_gene_to_double_type_uint_max);
  RUN_TEST(test_gene_to_double_type_double_min);
  RUN_TEST(test_gene_to_double_type_double_max);

  print_sub_title("TEST GENE IN EQUAL");
  RUN_TEST(test_gene_is_equal_bool_false_value);
  RUN_TEST(test_gene_is_equal_bool_true);
  RUN_TEST(test_gene_is_equal_double_false_value);
  RUN_TEST(test_gene_is_equal_double_true_within_epsilon);
  RUN_TEST(test_gene_is_equal_int64_false_specs);
  RUN_TEST(test_gene_is_equal_int64_true);
  RUN_TEST(test_gene_is_equal_mismatched_types);
  RUN_TEST(test_gene_is_equal_null_specs_guard);
  RUN_TEST(test_gene_is_equal_uint64_true);

  return UNITY_END();
}