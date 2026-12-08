/**
 * @file test_gene.c
 * @brief Unity unit tests for gene.c using Category Partition (CP) and
 *        targeted white-box branch tests.
 *
 * Fault model targeted:
 *   - NULL pointer handling across all public entry points
 *   - Dispatch table completeness and out-of-range type rejection
 *   - Fixed-bound fast path in gene_prng_b
 *   - Bounds ordering (min < max, min == max, min > max) in all generators
 *   - Short-circuit branches in GENE_X_IS_EQUAL (val, min, max, step)
 *   - Epsilon tolerance edge cases (<, ==, > GENE_EPSILON) in gene_d_is_equal
 *   - Cross-type comparison rejection in gene_is_equal
 *   - Specification initializer macros (GENE_BOOL, GENE_INT, GENE_UINT,
 * GENE_DOUBLE)
 *   - Print and to_double round-trip for all four types
 */

#include "gene.h"
#include "prng.h"
#include "unity.h"
/* Se esponi gli helper static inline tramite gene_internals.h:
 * #include "gene_internals.h"
 */

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

/* ===================================================================== */
/*                          Fixtures                                     */
/* ===================================================================== */

static size_t seed;
static gene_t g_out;
static gene_specs_t specs_a, specs_b;

void setUp(void) {
    seed = 0xDEADBEEFCAFEBABEULL;
    memset(&g_out, 0, sizeof g_out);
    memset(&specs_a, 0, sizeof specs_a);
    memset(&specs_b, 0, sizeof specs_b);
}

void tearDown(void) {}

/* Helper: capture stdout from gene_print. */
static void capture_print(const gene_t g, const gene_specs_t* specs, char* buf,
                          size_t buf_sz) {
    FILE* saved = stdout;
    FILE* f = tmpfile();
    TEST_ASSERT_NOT_NULL(f);
    stdout = f;
    gene_print(g, specs);
    stdout = saved;
    rewind(f);
    size_t n = fread(buf, 1, buf_sz - 1, f);
    buf[n] = '\0';
    fclose(f);
}

/* Helper: build a spec of the given type. */
static void make_spec(gene_specs_t* s, gene_type_t type) {
    memset(s, 0, sizeof *s);
    s->type = type;
}

/* Helper: custom dispatcher that returns NULL. */
static prng_gene_f null_dispatcher(gene_type_t type) {
    (void)type;
    return NULL;
}

/* ===================================================================== */
/*   0. Specification Initializer Macros                                 */
/* ===================================================================== */

void test_spec_macros_defaults(void) {
    gene_specs_t sb = GENE_BOOL;
    TEST_ASSERT_EQUAL_INT(TYPE_BOOL, sb.type);
    TEST_ASSERT_FALSE(sb.min.val_b);
    TEST_ASSERT_TRUE(sb.max.val_b);
    TEST_ASSERT_TRUE(sb.step.val_b);

    gene_specs_t si = GENE_INT(-10, 25);
    TEST_ASSERT_EQUAL_INT(TYPE_INT, si.type);
    TEST_ASSERT_EQUAL_INT64(-10, si.min.val_i64);
    TEST_ASSERT_EQUAL_INT64(25, si.max.val_i64);
    TEST_ASSERT_EQUAL_INT64(1, si.step.val_i64);

    gene_specs_t su = GENE_UINT(5U, 50U);
    TEST_ASSERT_EQUAL_INT(TYPE_UINT, su.type);
    TEST_ASSERT_EQUAL_UINT64(5U, su.min.val_u64);
    TEST_ASSERT_EQUAL_UINT64(50U, su.max.val_u64);
    TEST_ASSERT_EQUAL_UINT64(1U, su.step.val_u64);

    gene_specs_t sd = GENE_DOUBLE(-1.5, 3.5);
    TEST_ASSERT_EQUAL_INT(TYPE_DOUBLE, sd.type);
    TEST_ASSERT_EQUAL_DOUBLE(-1.5, sd.min.val_d);
    TEST_ASSERT_EQUAL_DOUBLE(3.5, sd.max.val_d);
    TEST_ASSERT_EQUAL_DOUBLE(GENE_EPSILON, sd.step.val_d);
}

/* ===================================================================== */
/*   1. gene_prng_b — C1 x C2 x C3 x C4                                  */
/* ===================================================================== */

void test_prng_bool_fixed_false(void) {
    gene_t min = {.val_b = false}, max = {.val_b = false};
    size_t s_before = seed;
    gene_prng_b(&seed, &g_out, min, max);
    TEST_ASSERT_FALSE(g_out.val_b);
    TEST_ASSERT_EQUAL_UINT64(s_before, seed);
}

void test_prng_bool_fixed_true(void) {
    gene_t min = {.val_b = true}, max = {.val_b = true};
    size_t s_before = seed;
    gene_prng_b(&seed, &g_out, min, max);
    TEST_ASSERT_TRUE(g_out.val_b);
    TEST_ASSERT_EQUAL_UINT64(s_before, seed);
}

void test_prng_bool_variable_reaches_both(void) {
    gene_t min = {.val_b = false}, max = {.val_b = true};
    bool seen_false = false, seen_true = false;
    for (int i = 0; i < 200 && !(seen_false && seen_true); ++i) {
        gene_prng_b(&seed, &g_out, min, max);
        if (g_out.val_b)
            seen_true = true;
        else
            seen_false = true;
    }
    TEST_ASSERT_TRUE(seen_false && seen_true);
}

void test_prng_bool_null_seed(void) {
    gene_t min = {.val_b = false}, max = {.val_b = true};
    gene_prng_b(NULL, &g_out, min, max);
    TEST_ASSERT_TRUE(g_out.val_b);
}

/* ===================================================================== */
/*   2. gene_prng_i64 — C1 x C2 x C3                                     */
/* ===================================================================== */

void test_prng_int64_normal_range(void) {
    gene_t min = {.val_i64 = 0}, max = {.val_i64 = 100};
    for (int i = 0; i < 50; ++i) {
        gene_prng_i64(&seed, &g_out, min, max);
        TEST_ASSERT_TRUE(g_out.val_i64 >= 0 && g_out.val_i64 <= 100);
    }
}

void test_prng_int64_singleton(void) {
    gene_t min = {.val_i64 = 42}, max = {.val_i64 = 42};
    gene_prng_i64(&seed, &g_out, min, max);
    TEST_ASSERT_EQUAL_INT64(42, g_out.val_i64);
}

void test_prng_int64_inverted_range(void) {
    gene_t min = {.val_i64 = 100}, max = {.val_i64 = 0};
    for (int i = 0; i < 50; ++i) {
        gene_prng_i64(&seed, &g_out, min, max);
        TEST_ASSERT_TRUE(g_out.val_i64 >= 0 && g_out.val_i64 <= 100);
    }
}

void test_prng_int64_negative_range(void) {
    gene_t min = {.val_i64 = -100}, max = {.val_i64 = -50};
    for (int i = 0; i < 50; ++i) {
        gene_prng_i64(&seed, &g_out, min, max);
        TEST_ASSERT_TRUE(g_out.val_i64 >= -100 && g_out.val_i64 <= -50);
    }
}

void test_prng_int64_mixed_sign_range(void) {
    gene_t min = {.val_i64 = -10}, max = {.val_i64 = 10};
    for (int i = 0; i < 100; ++i) {
        gene_prng_i64(&seed, &g_out, min, max);
        TEST_ASSERT_TRUE(g_out.val_i64 >= -10 && g_out.val_i64 <= 10);
    }
}

void test_prng_int64_null_seed(void) {
    gene_t min = {.val_i64 = 0}, max = {.val_i64 = 10};
    gene_prng_i64(NULL, &g_out, min, max);
    TEST_ASSERT_TRUE(g_out.val_i64 >= 0 && g_out.val_i64 <= 10);
}

/* ===================================================================== */
/*   3. gene_prng_u64 — C1 x C2 x C3                                     */
/* ===================================================================== */

void test_prng_uint64_normal(void) {
    gene_t min = {.val_u64 = 10}, max = {.val_u64 = 20};
    for (int i = 0; i < 50; ++i) {
        gene_prng_u64(&seed, &g_out, min, max);
        TEST_ASSERT_TRUE(g_out.val_u64 >= 10 && g_out.val_u64 <= 20);
    }
}

void test_prng_uint64_singleton(void) {
    gene_t min = {.val_u64 = 7}, max = {.val_u64 = 7};
    gene_prng_u64(&seed, &g_out, min, max);
    TEST_ASSERT_EQUAL_UINT64(7, g_out.val_u64);
}

void test_prng_uint64_inverted(void) {
    gene_t min = {.val_u64 = 100}, max = {.val_u64 = 0};
    for (int i = 0; i < 50; ++i) {
        gene_prng_u64(&seed, &g_out, min, max);
        TEST_ASSERT_TRUE(g_out.val_u64 <= 100);
    }
}

void test_prng_uint64_full_span(void) {
    gene_t min = {.val_u64 = 0}, max = {.val_u64 = UINT64_MAX};
    gene_prng_u64(&seed, &g_out, min, max);
    (void)g_out.val_u64;
    TEST_PASS();
}

void test_prng_uint64_null_seed(void) {
    gene_t min = {.val_u64 = 0}, max = {.val_u64 = 10};
    gene_prng_u64(NULL, &g_out, min, max);
    TEST_ASSERT_EQUAL_UINT64(4ULL, g_out.val_u64);
}

/* ===================================================================== */
/*   4. gene_prng_d — C1 x C2 x C3                                       */
/* ===================================================================== */

void test_prng_double_normal(void) {
    gene_t min = {.val_d = 0.0}, max = {.val_d = 1.0};
    for (int i = 0; i < 50; ++i) {
        gene_prng_d(&seed, &g_out, min, max);
        TEST_ASSERT_TRUE(g_out.val_d >= 0.0 && g_out.val_d <= 1.0);
    }
}

void test_prng_double_singleton(void) {
    gene_t min = {.val_d = 3.14}, max = {.val_d = 3.14};
    gene_prng_d(&seed, &g_out, min, max);
    TEST_ASSERT_EQUAL_DOUBLE(3.14, g_out.val_d);
}

void test_prng_double_inverted(void) {
    gene_t min = {.val_d = 10.0}, max = {.val_d = 0.0};
    for (int i = 0; i < 50; ++i) {
        gene_prng_d(&seed, &g_out, min, max);
        TEST_ASSERT_TRUE(g_out.val_d >= 0.0 && g_out.val_d <= 10.0);
    }
}

void test_prng_double_negative_range(void) {
    gene_t min = {.val_d = -5.0}, max = {.val_d = -1.0};
    for (int i = 0; i < 50; ++i) {
        gene_prng_d(&seed, &g_out, min, max);
        TEST_ASSERT_TRUE(g_out.val_d >= -5.0 && g_out.val_d <= -1.0);
    }
}

void test_prng_double_null_seed(void) {
    gene_t min = {.val_d = 1.0}, max = {.val_d = 5.0};
    gene_prng_d(NULL, &g_out, min, max);
    TEST_ASSERT_EQUAL_DOUBLE(5.0, g_out.val_d);
}

/* ===================================================================== */
/*   5. prng_dispatch_default — C1                                       */
/* ===================================================================== */

void test_dispatch_bool(void) {
    TEST_ASSERT_EQUAL_PTR(gene_prng_b, prng_dispatch_default(TYPE_BOOL));
}

void test_dispatch_int(void) {
    TEST_ASSERT_EQUAL_PTR(gene_prng_i64, prng_dispatch_default(TYPE_INT));
}

void test_dispatch_uint(void) {
    TEST_ASSERT_EQUAL_PTR(gene_prng_u64, prng_dispatch_default(TYPE_UINT));
}

void test_dispatch_double(void) {
    TEST_ASSERT_EQUAL_PTR(gene_prng_d, prng_dispatch_default(TYPE_DOUBLE));
}

void test_dispatch_out_of_range_negative(void) {
    TEST_ASSERT_NULL(prng_dispatch_default((gene_type_t)-1));
}

void test_dispatch_out_of_range_count(void) {
    TEST_ASSERT_NULL(prng_dispatch_default((gene_type_t)TYPE_COUNT));
}

/* ===================================================================== */
/*   6. gene_init — C1 x C2 x C3 x C4 x C5                               */
/* ===================================================================== */

void test_init_null_seed(void) {
    make_spec(&specs_a, TYPE_INT);
    TEST_ASSERT_EQUAL_INT(
        1, gene_init(NULL, &specs_a, prng_dispatch_default, &g_out));
}

void test_init_null_specs(void) {
    TEST_ASSERT_EQUAL_INT(
        1, gene_init(&seed, NULL, prng_dispatch_default, &g_out));
}

void test_init_null_dispatcher(void) {
    make_spec(&specs_a, TYPE_INT);
    TEST_ASSERT_EQUAL_INT(1, gene_init(&seed, &specs_a, NULL, &g_out));
}

void test_init_null_out(void) {
    make_spec(&specs_a, TYPE_INT);
    TEST_ASSERT_EQUAL_INT(
        1, gene_init(&seed, &specs_a, prng_dispatch_default, NULL));
}

void test_init_dispatcher_returns_null(void) {
    make_spec(&specs_a, TYPE_INT);
    TEST_ASSERT_EQUAL_INT(1,
                          gene_init(&seed, &specs_a, null_dispatcher, &g_out));
}

void test_init_bool_ok(void) {
    make_spec(&specs_a, TYPE_BOOL);
    specs_a.min.val_b = false;
    specs_a.max.val_b = true;
    TEST_ASSERT_EQUAL_INT(
        0, gene_init(&seed, &specs_a, prng_dispatch_default, &g_out));
}

void test_init_int_ok(void) {
    make_spec(&specs_a, TYPE_INT);
    specs_a.min.val_i64 = 0;
    specs_a.max.val_i64 = 100;
    TEST_ASSERT_EQUAL_INT(
        0, gene_init(&seed, &specs_a, prng_dispatch_default, &g_out));
    TEST_ASSERT_TRUE(g_out.val_i64 >= 0 && g_out.val_i64 <= 100);
}

void test_init_uint_ok(void) {
    make_spec(&specs_a, TYPE_UINT);
    specs_a.min.val_u64 = 10;
    specs_a.max.val_u64 = 20;
    TEST_ASSERT_EQUAL_INT(
        0, gene_init(&seed, &specs_a, prng_dispatch_default, &g_out));
    TEST_ASSERT_TRUE(g_out.val_u64 >= 10 && g_out.val_u64 <= 20);
}

void test_init_double_ok(void) {
    make_spec(&specs_a, TYPE_DOUBLE);
    specs_a.min.val_d = 0.0;
    specs_a.max.val_d = 1.0;
    TEST_ASSERT_EQUAL_INT(
        0, gene_init(&seed, &specs_a, prng_dispatch_default, &g_out));
    TEST_ASSERT_TRUE(g_out.val_d >= 0.0 && g_out.val_d <= 1.0);
}

void test_init_unknown_type(void) {
    specs_a.type = (gene_type_t)TYPE_COUNT;
    TEST_ASSERT_EQUAL_INT(
        1, gene_init(&seed, &specs_a, prng_dispatch_default, &g_out));
}

/* ===================================================================== */
/*   7. gene_print — C1 x C2                                             */
/* ===================================================================== */

void test_print_null_specs(void) {
    char buf[16];
    gene_t g = {.val_i64 = 42};
    capture_print(g, NULL, buf, sizeof buf);
    TEST_ASSERT_EQUAL_STRING("?", buf);
}

void test_print_bool(void) {
    char buf[16];
    gene_t g = {.val_b = 1};
    make_spec(&specs_a, TYPE_BOOL);
    capture_print(g, &specs_a, buf, sizeof buf);
    TEST_ASSERT_EQUAL_STRING("1", buf);
}

void test_print_int(void) {
    char buf[32];
    gene_t g = {.val_i64 = -42};
    make_spec(&specs_a, TYPE_INT);
    capture_print(g, &specs_a, buf, sizeof buf);
    TEST_ASSERT_EQUAL_STRING("-42", buf);
}

void test_print_uint(void) {
    char buf[32];
    gene_t g = {.val_u64 = 1000};
    make_spec(&specs_a, TYPE_UINT);
    capture_print(g, &specs_a, buf, sizeof buf);
    TEST_ASSERT_EQUAL_STRING("1000", buf);
}

void test_print_double(void) {
    char buf[32];
    gene_t g = {.val_d = 3.5};
    make_spec(&specs_a, TYPE_DOUBLE);
    capture_print(g, &specs_a, buf, sizeof buf);
    TEST_ASSERT_TRUE(strncmp(buf, "3.5", 3) == 0);
}

void test_print_unknown_type(void) {
    char buf[16];
    gene_t g = {.val_i64 = 42};
    specs_a.type = (gene_type_t)TYPE_COUNT;
    capture_print(g, &specs_a, buf, sizeof buf);
    TEST_ASSERT_EQUAL_STRING("?", buf);
}

/* ===================================================================== */
/*   8. gene_to_double — C1 x C2                                         */
/* ===================================================================== */

void test_to_double_bool_false(void) {
    gene_t g = {.val_b = 0};
    TEST_ASSERT_EQUAL_DOUBLE(0.0, gene_to_double(g, TYPE_BOOL));
}

void test_to_double_bool_true(void) {
    gene_t g = {.val_b = 1};
    TEST_ASSERT_EQUAL_DOUBLE(1.0, gene_to_double(g, TYPE_BOOL));
}

void test_to_double_int_positive(void) {
    gene_t g = {.val_i64 = 42};
    TEST_ASSERT_EQUAL_DOUBLE(42.0, gene_to_double(g, TYPE_INT));
}

void test_to_double_int_negative(void) {
    gene_t g = {.val_i64 = -7};
    TEST_ASSERT_EQUAL_DOUBLE(-7.0, gene_to_double(g, TYPE_INT));
}

void test_to_double_uint(void) {
    gene_t g = {.val_u64 = 1000};
    TEST_ASSERT_EQUAL_DOUBLE(1000.0, gene_to_double(g, TYPE_UINT));
}

void test_to_double_double_fractional(void) {
    gene_t g = {.val_d = 3.14159};
    TEST_ASSERT_EQUAL_DOUBLE(3.14159, gene_to_double(g, TYPE_DOUBLE));
}

void test_to_double_unknown(void) {
    gene_t g = {.val_i64 = 42};
    TEST_ASSERT_EQUAL_DOUBLE(0.0, gene_to_double(g, (gene_type_t)TYPE_COUNT));
}

/* ===================================================================== */
/*   9. Type-specific equality (white-box branch coverage)               */
/* ===================================================================== */

/* --- gene_b_is_equal --- */

static void make_bool_specs(bool min, bool max, bool step) {
    make_spec(&specs_a, TYPE_BOOL);
    make_spec(&specs_b, TYPE_BOOL);
    specs_a.min.val_b = specs_b.min.val_b = min;
    specs_a.max.val_b = specs_b.max.val_b = max;
    specs_a.step.val_b = specs_b.step.val_b = step;
}

void test_b_equal_all_match(void) {
    make_bool_specs(false, true, false);
    gene_t a = {.val_b = 1}, b = {.val_b = 1};
    TEST_ASSERT_TRUE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_b_unequal_values(void) {
    make_bool_specs(false, true, false);
    gene_t a = {.val_b = 1}, b = {.val_b = 0};
    TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_b_unequal_min(void) {
    make_bool_specs(false, true, false);
    specs_b.min.val_b = true;
    gene_t a = {.val_b = 1}, b = {.val_b = 1};
    TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_b_unequal_max(void) {
    make_bool_specs(false, true, false);
    specs_b.max.val_b = false;
    gene_t a = {.val_b = 0}, b = {.val_b = 0};
    TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_b_unequal_step(void) {
    make_bool_specs(false, true, false);
    specs_b.step.val_b = true;
    gene_t a = {.val_b = 1}, b = {.val_b = 1};
    TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

/* --- gene_u64_is_equal (4 short-circuit branches of GENE_X_IS_EQUAL) --- */

static void make_uint_specs(uint64_t min, uint64_t max, uint64_t step) {
    make_spec(&specs_a, TYPE_UINT);
    make_spec(&specs_b, TYPE_UINT);
    specs_a.min.val_u64 = specs_b.min.val_u64 = min;
    specs_a.max.val_u64 = specs_b.max.val_u64 = max;
    specs_a.step.val_u64 = specs_b.step.val_u64 = step;
}

void test_u64_unequal_values(void) {
    make_uint_specs(0U, 100U, 1U);
    gene_t a = {.val_u64 = 10U}, b = {.val_u64 = 11U};
    TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_u64_unequal_min(void) {
    make_uint_specs(0U, 100U, 1U);
    specs_b.min.val_u64 = 1U;
    gene_t a = {.val_u64 = 10U}, b = {.val_u64 = 10U};
    TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_u64_unequal_max(void) {
    make_uint_specs(0U, 100U, 1U);
    specs_b.max.val_u64 = 200U;
    gene_t a = {.val_u64 = 10U}, b = {.val_u64 = 10U};
    TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_u64_unequal_step(void) {
    make_uint_specs(0U, 100U, 1U);
    specs_b.step.val_u64 = 2U;
    gene_t a = {.val_u64 = 10U}, b = {.val_u64 = 10U};
    TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

/* --- gene_i64_is_equal (4 short-circuit branches of GENE_X_IS_EQUAL) --- */

static void make_int_specs(int64_t min, int64_t max, int64_t step) {
    make_spec(&specs_a, TYPE_INT);
    make_spec(&specs_b, TYPE_INT);
    specs_a.min.val_i64 = specs_b.min.val_i64 = min;
    specs_a.max.val_i64 = specs_b.max.val_i64 = max;
    specs_a.step.val_i64 = specs_b.step.val_i64 = step;
}

void test_i64_unequal_values(void) {
    make_int_specs(-50, 50, 1);
    gene_t a = {.val_i64 = -5}, b = {.val_i64 = 5};
    TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_i64_unequal_min(void) {
    make_int_specs(-50, 50, 1);
    specs_b.min.val_i64 = -40;
    gene_t a = {.val_i64 = 0}, b = {.val_i64 = 0};
    TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_i64_unequal_max(void) {
    make_int_specs(-50, 50, 1);
    specs_b.max.val_i64 = 60;
    gene_t a = {.val_i64 = 0}, b = {.val_i64 = 0};
    TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_i64_unequal_step(void) {
    make_int_specs(-50, 50, 1);
    specs_b.step.val_i64 = 5;
    gene_t a = {.val_i64 = 0}, b = {.val_i64 = 0};
    TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

/* --- gene_d_is_equal (epsilon boundary & spec branches) --- */

static void make_double_specs(double min, double max, double step) {
    make_spec(&specs_a, TYPE_DOUBLE);
    make_spec(&specs_b, TYPE_DOUBLE);
    specs_a.min.val_d = specs_b.min.val_d = min;
    specs_a.max.val_d = specs_b.max.val_d = max;
    specs_a.step.val_d = specs_b.step.val_d = step;
}

void test_d_equal_within_epsilon(void) {
    make_double_specs(0.0, 1.0, GENE_EPSILON);
    gene_t a = {.val_d = 0.5};
    gene_t b = {.val_d = 0.5 + 0.5 * GENE_EPSILON};
    TEST_ASSERT_TRUE(gene_is_equal(a, &specs_a, b, &specs_b));
}

/* Usa potenze di 2 (0.0 e 1.0/1048576.0) o 0.0 e GENE_EPSILON per evitare
 * errori di arrotondamento IEEE-754 */
void test_d_equal_at_exact_epsilon(void) {
    make_double_specs(0.0, 1.0, GENE_EPSILON);
    gene_t a = {.val_d = 0.0};
    gene_t b = {.val_d = GENE_EPSILON};
    TEST_ASSERT_TRUE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_d_unequal_beyond_epsilon(void) {
    make_double_specs(0.0, 1.0, GENE_EPSILON);
    gene_t a = {.val_d = 0.0};
    gene_t b = {.val_d = GENE_EPSILON * 1.01};
    TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_d_unequal_min_beyond_epsilon(void) {
    make_double_specs(0.0, 1.0, GENE_EPSILON);
    specs_b.min.val_d = 2.0 * GENE_EPSILON;
    gene_t a = {.val_d = 0.5}, b = {.val_d = 0.5};
    TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_d_unequal_max_beyond_epsilon(void) {
    make_double_specs(0.0, 1.0, GENE_EPSILON);
    specs_b.max.val_d = 1.0 + 2.0 * GENE_EPSILON;
    gene_t a = {.val_d = 0.5}, b = {.val_d = 0.5};
    TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_d_unequal_step_beyond_epsilon(void) {
    make_double_specs(0.0, 1.0, GENE_EPSILON);
    specs_b.step.val_d = 3.0 * GENE_EPSILON;
    gene_t a = {.val_d = 0.5}, b = {.val_d = 0.5};
    TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

/* ===================================================================== */
/*   10. gene_is_equal — C1 x C2 x C3 x C4                               */
/* ===================================================================== */

void test_is_equal_null_specs_a(void) {
    gene_t a = {.val_i64 = 1}, b = {.val_i64 = 1};
    make_spec(&specs_b, TYPE_INT);
    TEST_ASSERT_FALSE(gene_is_equal(a, NULL, b, &specs_b));
}

void test_is_equal_null_specs_b(void) {
    gene_t a = {.val_i64 = 1}, b = {.val_i64 = 1};
    make_spec(&specs_a, TYPE_INT);
    TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, NULL));
}

void test_is_equal_type_mismatch(void) {
    gene_t a = {.val_i64 = 1}, b = {.val_u64 = 1};
    make_spec(&specs_a, TYPE_INT);
    make_spec(&specs_b, TYPE_UINT);
    TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_is_equal_dispatches_bool(void) {
    make_bool_specs(false, true, false);
    gene_t a = {.val_b = 1}, b = {.val_b = 1};
    TEST_ASSERT_TRUE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_is_equal_dispatches_uint(void) {
    make_uint_specs(0, 100, 1);
    gene_t a = {.val_u64 = 5}, b = {.val_u64 = 5};
    TEST_ASSERT_TRUE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_is_equal_dispatches_int(void) {
    make_int_specs(-10, 10, 1);
    gene_t a = {.val_i64 = 5}, b = {.val_i64 = 5};
    TEST_ASSERT_TRUE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_is_equal_dispatches_double(void) {
    make_double_specs(0.0, 1.0, 0.01);
    gene_t a = {.val_d = 0.5}, b = {.val_d = 0.5};
    TEST_ASSERT_TRUE(gene_is_equal(a, &specs_a, b, &specs_b));
}

void test_dispatch_table_matches_xmacro(void) {
#define X(id, type, prefix, format)                         \
    TEST_ASSERT_NOT_NULL_MESSAGE(prng_dispatch_default(id), \
                                 "MISSING dispatch entry for " #id);
    PRNG_TYPE_DEFINITION_PARAM
#undef X
}

void test_is_equal_unknown_type(void) {
    make_spec(&specs_a, (gene_type_t)TYPE_COUNT);
    make_spec(&specs_b, (gene_type_t)TYPE_COUNT);
    gene_t a = {.val_i64 = 1}, b = {.val_i64 = 1};
    TEST_ASSERT_FALSE(gene_is_equal(a, &specs_a, b, &specs_b));
}

/* ===================================================================== */
/*   11. gene_swap — C3 value relation                                   */
/* ===================================================================== */

void test_swap_distinct(void) {
    gene_t a = {.val_i64 = 1}, b = {.val_i64 = 2};
    gene_swap(&a, &b);
    TEST_ASSERT_EQUAL_INT(2, a.val_i64);
    TEST_ASSERT_EQUAL_INT(1, b.val_i64);
}

void test_swap_equal(void) {
    gene_t a = {.val_i64 = 5}, b = {.val_i64 = 5};
    gene_swap(&a, &b);
    TEST_ASSERT_EQUAL_INT(5, a.val_i64);
    TEST_ASSERT_EQUAL_INT(5, b.val_i64);
}

void test_swap_double(void) {
    gene_t a = {.val_d = 1.5}, b = {.val_d = 2.5};
    gene_swap(&a, &b);
    TEST_ASSERT_EQUAL_DOUBLE(2.5, a.val_d);
    TEST_ASSERT_EQUAL_DOUBLE(1.5, b.val_d);
}

/* ===================================================================== */
/*   Cross-cutting: round-trip gene_init -> gene_to_double               */
/* ===================================================================== */

void test_roundtrip_int_to_double(void) {
    make_spec(&specs_a, TYPE_INT);
    specs_a.min.val_i64 = 100;
    specs_a.max.val_i64 = 200;
    TEST_ASSERT_EQUAL_INT(
        0, gene_init(&seed, &specs_a, prng_dispatch_default, &g_out));
    double d = gene_to_double(g_out, TYPE_INT);
    TEST_ASSERT_TRUE(d >= 100.0 && d <= 200.0);
}

/* ===================================================================== */
/*                             Runner                                    */
/* ===================================================================== */

int main(void) {
    UNITY_BEGIN();

    /* 0. Macros */
    RUN_TEST(test_spec_macros_defaults);

    /* 1. gene_prng_b */
    RUN_TEST(test_prng_bool_fixed_false);
    RUN_TEST(test_prng_bool_fixed_true);
    RUN_TEST(test_prng_bool_variable_reaches_both);
    RUN_TEST(test_prng_bool_null_seed);

    /* 2. gene_prng_i64 */
    RUN_TEST(test_prng_int64_normal_range);
    RUN_TEST(test_prng_int64_singleton);
    RUN_TEST(test_prng_int64_inverted_range);
    RUN_TEST(test_prng_int64_negative_range);
    RUN_TEST(test_prng_int64_mixed_sign_range);
    RUN_TEST(test_prng_int64_null_seed);

    /* 3. gene_prng_u64 */
    RUN_TEST(test_prng_uint64_normal);
    RUN_TEST(test_prng_uint64_singleton);
    RUN_TEST(test_prng_uint64_inverted);
    RUN_TEST(test_prng_uint64_full_span);
    RUN_TEST(test_prng_uint64_null_seed);

    /* 4. gene_prng_d */
    RUN_TEST(test_prng_double_normal);
    RUN_TEST(test_prng_double_singleton);
    RUN_TEST(test_prng_double_inverted);
    RUN_TEST(test_prng_double_negative_range);
    RUN_TEST(test_prng_double_null_seed);

    /* 5. prng_dispatch_default */
    RUN_TEST(test_dispatch_bool);
    RUN_TEST(test_dispatch_int);
    RUN_TEST(test_dispatch_uint);
    RUN_TEST(test_dispatch_double);
    RUN_TEST(test_dispatch_out_of_range_negative);
    RUN_TEST(test_dispatch_out_of_range_count);
    RUN_TEST(test_dispatch_table_matches_xmacro);

    /* 6. gene_init */
    RUN_TEST(test_init_null_seed);
    RUN_TEST(test_init_null_specs);
    RUN_TEST(test_init_null_dispatcher);
    RUN_TEST(test_init_null_out);
    RUN_TEST(test_init_dispatcher_returns_null);
    RUN_TEST(test_init_bool_ok);
    RUN_TEST(test_init_int_ok);
    RUN_TEST(test_init_uint_ok);
    RUN_TEST(test_init_double_ok);
    RUN_TEST(test_init_unknown_type);

    /* 7. gene_print */
    RUN_TEST(test_print_null_specs);
    RUN_TEST(test_print_bool);
    RUN_TEST(test_print_int);
    RUN_TEST(test_print_uint);
    RUN_TEST(test_print_double);
    RUN_TEST(test_print_unknown_type);

    /* 8. gene_to_double */
    RUN_TEST(test_to_double_bool_false);
    RUN_TEST(test_to_double_bool_true);
    RUN_TEST(test_to_double_int_positive);
    RUN_TEST(test_to_double_int_negative);
    RUN_TEST(test_to_double_uint);
    RUN_TEST(test_to_double_double_fractional);
    RUN_TEST(test_to_double_unknown);

    /* 9. Type-specific equality */
    RUN_TEST(test_b_equal_all_match);
    RUN_TEST(test_b_unequal_values);
    RUN_TEST(test_b_unequal_min);
    RUN_TEST(test_b_unequal_max);
    RUN_TEST(test_b_unequal_step);

    RUN_TEST(test_u64_unequal_values);
    RUN_TEST(test_u64_unequal_min);
    RUN_TEST(test_u64_unequal_max);
    RUN_TEST(test_u64_unequal_step);

    RUN_TEST(test_i64_unequal_values);
    RUN_TEST(test_i64_unequal_min);
    RUN_TEST(test_i64_unequal_max);
    RUN_TEST(test_i64_unequal_step);

    RUN_TEST(test_d_equal_within_epsilon);
    RUN_TEST(test_d_equal_at_exact_epsilon);
    RUN_TEST(test_d_unequal_beyond_epsilon);
    RUN_TEST(test_d_unequal_min_beyond_epsilon);
    RUN_TEST(test_d_unequal_max_beyond_epsilon);
    RUN_TEST(test_d_unequal_step_beyond_epsilon);

    /* 10. gene_is_equal */
    RUN_TEST(test_is_equal_null_specs_a);
    RUN_TEST(test_is_equal_null_specs_b);
    RUN_TEST(test_is_equal_type_mismatch);
    RUN_TEST(test_is_equal_dispatches_bool);
    RUN_TEST(test_is_equal_dispatches_uint);
    RUN_TEST(test_is_equal_dispatches_int);
    RUN_TEST(test_is_equal_dispatches_double);
    RUN_TEST(test_is_equal_unknown_type);

    /* 11. gene_swap */
    RUN_TEST(test_swap_distinct);
    RUN_TEST(test_swap_equal);
    RUN_TEST(test_swap_double);

    /* Cross-cutting */
    RUN_TEST(test_roundtrip_int_to_double);

    return UNITY_END();
}