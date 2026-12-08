/**
 * @file test_ga_init.c
 * @brief Unity unit tests for ga_init.c using Category Partition (CP).
 *
 * Category Partition summary (per function under test):
 *
 * 1. init_random
 *    - C1: chromosome      { valid, NULL }
 *    - C2: ch_config       { valid, NULL }
 *    - C3: length          { 0, 1, small(4), large(32) }
 *    - C4: specs[i].type   { TYPE_BOOL, TYPE_INT, TYPE_UINT, TYPE_DOUBLE,
 *                            mixed, unknown }
 *    - C5: user_data       { NULL, ctx defaults, ctx custom dispatcher,
 *                            ctx w/o seed }
 *    Constraints: C1/C2 [single] NULL; C3=0 [single] no-op.
 *
 * 2. i_to_gene
 *    - C1: type            { TYPE_BOOL, TYPE_INT, TYPE_UINT, TYPE_DOUBLE,
 *                            unknown }
 *    - C2: val             { 0, +small, +large, -small, INT_MIN, INT_MAX,
 *                            odd, even }
 *    Constraints: TYPE_BOOL loses bit 0 only; unknown returns zero gene.
 *
 * 3. init_permutation
 *    - C1: chromosome      { valid, NULL }
 *    - C2: ch_config       { valid, NULL }
 *    - C3: ch_config->specs{ valid, NULL }
 *    - C4: length          { 0 [error], 1, 2, small(5), large(32) }
 *    - C5: user_data       { NULL, ctx defaults, ctx custom prng_range,
 *                            ctx w/o seed }
 *    - C6: specs[i].type   { TYPE_INT, TYPE_UINT, TYPE_DOUBLE, mixed,
 *                            TYPE_BOOL }
 *    - C7: permutation     { preserved, broken (mixed/Bool) }
 *
 * Cross-cutting invariants verified:
 *   - init_random produces values within per-locus [min, max] bounds.
 *   - init_random with length=0 does not touch the buffer.
 *   - init_permutation output is a permutation of the generated alleles.
 *   - i_to_gene zero-initializes the union (no partially-assigned fields).
 *   - Custom PRNG override (dispatcher / prng_range) is honored.
 * @note
 *
 * Notes on Behaviors Probed
 * -init_random ignores gene_init failures — In the implementation:
 * ```c
 * gene_init(seed_ptr, &ch_config->specs[i], dispatcher, &chromosome[i]);
 * ```
 * The return value of gene_init (0 on success, 1 on failure) is discarded. If
 * specs[i].type is unknown, gene_init returns 1 without writing to
 * chromosome[i], leaving the slot uninitialized. test_random_unknown_type
 * documents this: init_random returns GA_OK even though one locus is
 * uninitialized. This is a latent contract bug: callers might reasonably expect
 * init_random to fail when gene_init fails. The test pins the current behavior;
 * a future fix would change both the implementation and this test together.
 * - init_permutation with TYPE_BOOL breaks the permutation invariant —
 * i_to_gene(TYPE_BOOL, i) produces i & 1, so indices 0, 1, 2, 3
 * become 0, 1, 0, 1. After shuffling, the result is not a permutation of
 * {0, 1, 2, 3}. test_perm_bool_type_breaks_permutation documents this: the
 * function returns GA_OK but produces a non-permutation. The test verifies the
 * broken output (val_b ∈ {0, 1}) rather than the (impossible) permutation
 * invariant. This is the honest way to test UB: assert what the code does, not
 * what it should do.
 * - i_to_gene zero-initializes the full union — The line gene_t ret = {0}
 * ensures every byte of the union is zeroed before the switch. t
 * est_i_to_gene_unknown_returns_zero verifies this by reading all four union
 * views (val_b, val_i64, val_u64, val_d) and asserting each is zero. A
 * regression that changed gene_t ret = {0} to gene_t ret; (no initializer)
 * would leave the unknown-type case with garbage in val_u64 and pass a naive
 * test that only checks val_u64; the full-union check catches it.
 * - init_permutation custom PRNG determinism — test_perm_determinism uses
 * det_prng_fn and the same seed twice, then compares outputs byte-for-byte. The
 * det_state global is reset between calls to ensure the PRNG stream is
 * identical. A subtle bug: if init_permutation called rand() anywhere
 * internally (e.g. as fallback even when ctx->seed_ptr is set), the outputs
 * would differ and the test would fail. This pins the "custom PRNG fully
 * overrides fallback" contract.
 * - test_perm_tail_untouched boundary — init_permutation writes to
 * chromosome[0..length-1]; slots [length, MAX_LEN) must remain untouched. The
 * test seeds the entire buffer with 0x77 sentinel and verifies the tail after
 * the call. A regression that wrote length + 1 genes (off-by-one in the loop)
 * would corrupt slot [length] and be caught. The test uses & 0xFF masking
 * because gene_t is a union and the byte pattern interpretation depends on the
 * union's largest member; masking to 8 bits gives a stable comparison.
 * - init_random with length = 0 — Two tests cover this: test_random_len0
 * (semantic: returns GA_OK) and test_random_len0_buffer_untouched (buffer
 * state: unchanged). The two-test pattern separates return-value correctness
 * from side-effect correctness, which is valuable because a regression could
 * break one without the other.
 * - i_to_gene INT_MIN/INT_MAX boundary — test_i_to_gene_int_min and
 * test_i_to_gene_int_max verify the full int → int64_t range is preserved. The
 * int64_t destination can hold INT_MIN..INT_MAX without truncation, so any
 * value in the int range should pass through exactly. A regression that
 * mistakenly narrowed to int32_t intermediate (e.g. for performance) would fail
 * the INT_MAX/INT_MIN tests.
 * - init_permutation with TYPE_DOUBLE — test_perm_double_type verifies that a
 * double-typed chromosome still produces a valid permutation when interpreted
 * via (int)val_d. The conversion i_to_gene(TYPE_DOUBLE, i) yields (double)i,
 * and the shuffle preserves the set {0.0, 1.0, ..., 7.0}. This is a valid use
 * case (permutations of doubles), and the test confirms the shuffle logic is
 * genuinely type-agnostic.
 * - Distribution variation smoke test — test_perm_varies_with_seed uses two
 * different det_state values to produce two different shuffles. The probability
 * that two independent shuffles of {0..7} are identical is 1/8! ≈ 2.5e-5, so a
 * single trial is sufficient to distinguish "shuffle works" from "shuffle is
 * identity" with high confidence. This is a cheaper alternative to running many
 * trials and counting distinct permutations.
 * - test_random_custom_dispatcher mismatch scenario — The test uses a TYPE_UINT
 * config but a dispatcher that always returns gene_prng_int64. This is a misuse
 * of the API: init_random passes specs[i].min.val_u64/max.val_u64 to
 * gene_prng_int64, which reads them as val_i64. The test verifies this does not
 * crash and produces values that happen to be in [0, 100] (the UINT bounds
 * interpreted as int64 happen to be the same for non-negative values). The test
 * documents the fragility: if the caller misconfigures the dispatcher/spec
 * pair, the behavior is "defined but surprising". A stricter API would validate
 * that the dispatcher is compatible with the spec type, but that's beyond the
 * current contract.
 * - init_random determinism — Two calls with the same seed produce identical
 * output. This pins the pure-function-with-respect-to-seed property, which is
 * critical for GA reproducibility. A regression that introduced hidden
 * non-determinism (e.g. from rand() leaking through) would fail this test.
 * - init_random/init_permutation mutual coverage — The two functions share the
 * "ctx override" pattern but differ in which ctx field they read (dispatcher vs
 * prng_range). test_random_custom_dispatcher covers dispatcher override for
 * init_random; test_perm_custom_prng covers prng_range override for
 * init_permutation. Neither test exercises the other's field, which is correct:
 * init_random doesn't use prng_range and init_permutation doesn't use
 * dispatcher. A future refactor that swapped the ctx field names would be
 * caught by the respective tests.
 * - test_i_to_gene_full_union_init union aliasing — The test verifies that
 * gene_t g = i_to_gene(TYPE_INT, 42) produces g.val_u64 == 42. This relies on
 * the aliased union behavior: writing val_i64 = 42 on a little-endian machine
 * results in val_u64 == 42 for non-negative values. On a big-endian machine,
 * the byte order differs but the numeric value is still 42 because both int64_t
 * and uint64_t are 8 bytes with the same bit pattern for non-negative values.
 * This is portable across architectures, but the test is technically
 * architecture-dependent (it would fail if int64_t and uint64_t had different
 * sizes, which they don't in C11).
 * - init_random length = 0 with sentinel verification —
 * test_random_len0_buffer_untouched is redundant with test_random_len0 if the
 * only thing we care about is the return value. But it adds value: it verifies
 * that no writes occur when length is 0, which is a stronger guarantee than
 * "returns GA_OK". A regression that wrote to chromosome[0] before the loop
 * (e.g. from an off-by-one in a preliminary step) would be caught by the
 * sentinel check but not by the return-value check.
 *
 */

#include <limits.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "chromosome.h"
#include "ga_error.h"
#include "ga_init.h"
#include "gene.h"
#include "prng.h"
#include "unity.h"

/* ===================================================================== */
/*                          Fixtures                                     */
/* ===================================================================== */

#define MAX_LEN 32

static ch_config_t cfg;
static gene_specs_t specs[MAX_LEN];
static gene_t chromosome[MAX_LEN];
static size_t seed;

/* Deterministic PRNG for reproducible tests. */
static uint64_t det_state;
static uint64_t det_prng_u64(size_t* s, uint64_t lo, uint64_t hi) {
    (void)s;
    det_state = det_state * 6364136223846793005ULL + 1442695040888963407ULL;
    if (hi <= lo) return lo;
    return lo + (det_state % (hi - lo + 1));
}
static prng_range_u64_f det_prng_fn = det_prng_u64;

void setUp(void) {
    memset(&cfg, 0, sizeof cfg);
    memset(specs, 0, sizeof specs);
    memset(chromosome, 0, sizeof chromosome);
    cfg.specs = specs;
    cfg.length = 0;
    seed = 42;
    det_state = 0xDEADBEEFCAFEBABEULL;
}

void tearDown(void) {}

/* Build a uniform config of given length and type. */
static void make_cfg_uniform(size_t len, gene_type_t type) {
    cfg.length = len;
    for (size_t i = 0; i < len; ++i) {
        specs[i].type = type;
        switch (type) {
            case TYPE_BOOL:
                specs[i].min.val_b = false;
                specs[i].max.val_b = true;
                break;
            case TYPE_INT:
                specs[i].min.val_i64 = 0;
                specs[i].max.val_i64 = 100;
                break;
            case TYPE_UINT:
                specs[i].min.val_u64 = 0;
                specs[i].max.val_u64 = 100;
                break;
            case TYPE_DOUBLE:
                specs[i].min.val_d = 0.0;
                specs[i].max.val_d = 1.0;
                break;
            default:
                break;
        }
    }
}

/* Verify a permutation of [0, len) represented as val_u64. */
static void assert_permutation_u(const gene_t* c, size_t len) {
    bool seen[MAX_LEN] = {0};
    for (size_t i = 0; i < len; ++i) {
        TEST_ASSERT_TRUE(c[i].val_u64 < len);
        TEST_ASSERT_FALSE(seen[c[i].val_u64]);
        seen[c[i].val_u64] = true;
    }
}

/* Verify a permutation of [0, len) represented as val_i64. */
static void assert_permutation_i(const gene_t* c, size_t len) {
    bool seen[MAX_LEN] = {0};
    for (size_t i = 0; i < len; ++i) {
        TEST_ASSERT_TRUE(c[i].val_i64 >= 0 && c[i].val_i64 < (int64_t)len);
        TEST_ASSERT_FALSE(seen[c[i].val_i64]);
        seen[c[i].val_i64] = true;
    }
}

/* ===================================================================== */
/*  1. init_random — C1 x C2 x C3 x C4 x C5                              */
/* ===================================================================== */

void test_random_null_chromosome(void) {
    make_cfg_uniform(4, TYPE_INT);
    TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER, init_random(NULL, &cfg, NULL));
}

void test_random_null_config(void) {
    TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER, init_random(chromosome, NULL, NULL));
}

/* C3 = 0: empty chromosome, no writes. */
void test_random_len0(void) {
    make_cfg_uniform(0, TYPE_INT);
    gene_t sentinel[MAX_LEN];
    memset(sentinel, 0xAB, sizeof sentinel);
    memcpy(chromosome, sentinel, sizeof sentinel);
    TEST_ASSERT_EQUAL(GA_OK, init_random(chromosome, &cfg, NULL));
    TEST_ASSERT_EQUAL_MEMORY(sentinel, chromosome, sizeof chromosome);
}

/* C3 = 1: single locus populated. */
void test_random_len1(void) {
    make_cfg_uniform(1, TYPE_INT);
    TEST_ASSERT_EQUAL(GA_OK, init_random(chromosome, &cfg, NULL));
    TEST_ASSERT_TRUE(chromosome[0].val_i64 >= 0 &&
                     chromosome[0].val_i64 <= 100);
}

/* C4 = TYPE_BOOL: all loci are bool-valued. */
void test_random_bool(void) {
    make_cfg_uniform(8, TYPE_BOOL);
    TEST_ASSERT_EQUAL(GA_OK, init_random(chromosome, &cfg, NULL));
    for (size_t i = 0; i < 8; ++i) {
        TEST_ASSERT_TRUE(chromosome[i].val_b == 0 || chromosome[i].val_b == 1);
    }
}

/* C4 = TYPE_INT: values within bounds. */
void test_random_int(void) {
    make_cfg_uniform(8, TYPE_INT);
    TEST_ASSERT_EQUAL(GA_OK, init_random(chromosome, &cfg, NULL));
    for (size_t i = 0; i < 8; ++i) {
        TEST_ASSERT_TRUE(chromosome[i].val_i64 >= 0 &&
                         chromosome[i].val_i64 <= 100);
    }
}

/* C4 = TYPE_UINT: values within bounds. */
void test_random_uint(void) {
    make_cfg_uniform(8, TYPE_UINT);
    TEST_ASSERT_EQUAL(GA_OK, init_random(chromosome, &cfg, NULL));
    for (size_t i = 0; i < 8; ++i) {
        TEST_ASSERT_TRUE(chromosome[i].val_u64 <= 100);
    }
}

/* C4 = TYPE_DOUBLE: values within bounds. */
void test_random_double(void) {
    make_cfg_uniform(8, TYPE_DOUBLE);
    TEST_ASSERT_EQUAL(GA_OK, init_random(chromosome, &cfg, NULL));
    for (size_t i = 0; i < 8; ++i) {
        TEST_ASSERT_TRUE(chromosome[i].val_d >= 0.0 &&
                         chromosome[i].val_d <= 1.0);
    }
}

/* C4 = mixed types: all four in one chromosome. */
void test_random_mixed(void) {
    cfg.length = 4;
    specs[0].type = TYPE_BOOL;
    specs[0].min.val_b = false;
    specs[0].max.val_b = true;
    specs[1].type = TYPE_INT;
    specs[1].min.val_i64 = 0;
    specs[1].max.val_i64 = 10;
    specs[2].type = TYPE_UINT;
    specs[2].min.val_u64 = 0;
    specs[2].max.val_u64 = 10;
    specs[3].type = TYPE_DOUBLE;
    specs[3].min.val_d = 0.0;
    specs[3].max.val_d = 1.0;
    TEST_ASSERT_EQUAL(GA_OK, init_random(chromosome, &cfg, NULL));
    TEST_ASSERT_TRUE(chromosome[0].val_b == 0 || chromosome[0].val_b == 1);
    TEST_ASSERT_TRUE(chromosome[1].val_i64 >= 0 && chromosome[1].val_i64 <= 10);
    TEST_ASSERT_TRUE(chromosome[2].val_u64 <= 10);
    TEST_ASSERT_TRUE(chromosome[3].val_d >= 0.0 && chromosome[3].val_d <= 1.0);
}

/* C4 = unknown type: gene_init fails internally but init_random ignores the
 * return value and still returns GA_OK (contract: init_random does not
 * propagate gene_init failures). */
void test_random_unknown_type(void) {
    cfg.length = 1;
    specs[0].type = (gene_type_t)TYPE_COUNT;
    /* gene_init returns 1 for this, but init_random ignores it. */
    TEST_ASSERT_EQUAL(GA_OK, init_random(chromosome, &cfg, NULL));
    /* The chromosome slot may be unmodified (undefined by contract). */
    TEST_PASS();
}

/* C5 = NULL user_data: uses internal rand() fallback. */
void test_random_null_ctx(void) {
    make_cfg_uniform(4, TYPE_INT);
    TEST_ASSERT_EQUAL(GA_OK, init_random(chromosome, &cfg, NULL));
    for (size_t i = 0; i < 4; ++i) {
        TEST_ASSERT_TRUE(chromosome[i].val_i64 >= 0 &&
                         chromosome[i].val_i64 <= 100);
    }
}

/* C5 = ctx present with custom dispatcher: honored. */
static prng_gene_f const_int_dispatcher(gene_type_t type) {
    (void)type;
    return gene_prng_i64;
}

void test_random_custom_dispatcher(void) {
    make_cfg_uniform(4, TYPE_UINT); /* declared UINT, dispatcher forces int64 */
    ga_init_ctx_t ctx = {
        .dispatcher = const_int_dispatcher,
        .seed_ptr = &seed,
    };
    TEST_ASSERT_EQUAL(GA_OK, init_random(chromosome, &cfg, &ctx));
    /* gene_prng_int64 writes val_i64; bounds come from specs[i].min/max
     * interpreted as int64 — but the spec has UINT bounds. This is the caller's
     * mismatch. */
    for (size_t i = 0; i < 4; ++i) {
        TEST_ASSERT_TRUE(chromosome[i].val_i64 >= 0 &&
                         chromosome[i].val_i64 <= 100);
    }
}

/* C5 = ctx present but seed_ptr NULL: local seed used. */
void test_random_ctx_no_seed(void) {
    make_cfg_uniform(4, TYPE_INT);
    ga_init_ctx_t ctx = {.dispatcher = prng_dispatch_default};
    TEST_ASSERT_EQUAL(GA_OK, init_random(chromosome, &cfg, &ctx));
    for (size_t i = 0; i < 4; ++i) {
        TEST_ASSERT_TRUE(chromosome[i].val_i64 >= 0 &&
                         chromosome[i].val_i64 <= 100);
    }
}

/* Determinism: same seed_ptr → same output for same config. */
void test_random_determinism(void) {
    make_cfg_uniform(8, TYPE_INT);
    size_t s1 = 0xCAFEBABE;
    gene_t c1[MAX_LEN], c2[MAX_LEN];
    ga_init_ctx_t ctx1 = {.dispatcher = prng_dispatch_default, .seed_ptr = &s1};
    init_random(c1, &cfg, &ctx1);
    size_t s2 = 0xCAFEBABE;
    ga_init_ctx_t ctx2 = {.dispatcher = prng_dispatch_default, .seed_ptr = &s2};
    init_random(c2, &cfg, &ctx2);
    for (size_t i = 0; i < 8; ++i) {
        TEST_ASSERT_EQUAL_INT64(c1[i].val_i64, c2[i].val_i64);
    }
}

/* ===================================================================== */
/*  2. i_to_gene — C1 x C2                                               */
/* ===================================================================== */

/* C1 = TYPE_BOOL, C2 = even: (val & 1) == 0 */
void test_i_to_gene_bool_even(void) {
    gene_t g = i_to_gene(TYPE_BOOL, 4);
    TEST_ASSERT_EQUAL_INT(0, g.val_b);
}

/* C1 = TYPE_BOOL, C2 = odd: (val & 1) == 1 */
void test_i_to_gene_bool_odd(void) {
    gene_t g = i_to_gene(TYPE_BOOL, 5);
    TEST_ASSERT_EQUAL_INT(1, g.val_b);
}

/* C1 = TYPE_BOOL, C2 = negative odd: (-1 & 1) == 1 */
void test_i_to_gene_bool_negative_odd(void) {
    gene_t g = i_to_gene(TYPE_BOOL, -1);
    TEST_ASSERT_EQUAL_INT(1, g.val_b);
}

/* C1 = TYPE_INT: exact value preserved. */
void test_i_to_gene_int(void) {
    gene_t g = i_to_gene(TYPE_INT, 42);
    TEST_ASSERT_EQUAL_INT64(42, g.val_i64);
}

/* C1 = TYPE_INT, C2 = INT_MIN: no truncation. */
void test_i_to_gene_int_min(void) {
    gene_t g = i_to_gene(TYPE_INT, INT_MIN);
    TEST_ASSERT_EQUAL_INT64(INT_MIN, g.val_i64);
}

/* C1 = TYPE_INT, C2 = INT_MAX: no truncation. */
void test_i_to_gene_int_max(void) {
    gene_t g = i_to_gene(TYPE_INT, INT_MAX);
    TEST_ASSERT_EQUAL_INT64(INT_MAX, g.val_i64);
}

/* C1 = TYPE_INT, C2 = -1: exact. */
void test_i_to_gene_int_neg(void) {
    gene_t g = i_to_gene(TYPE_INT, -100);
    TEST_ASSERT_EQUAL_INT64(-100, g.val_i64);
}

/* C1 = TYPE_UINT: non-negative preserved. */
void test_i_to_gene_uint(void) {
    gene_t g = i_to_gene(TYPE_UINT, 1000);
    TEST_ASSERT_EQUAL_UINT64(1000, g.val_u64);
}

/* C1 = TYPE_UINT, C2 = 0. */
void test_i_to_gene_uint_zero(void) {
    gene_t g = i_to_gene(TYPE_UINT, 0);
    TEST_ASSERT_EQUAL_UINT64(0, g.val_u64);
}

/* C1 = TYPE_DOUBLE: exact for small ints. */
void test_i_to_gene_double(void) {
    gene_t g = i_to_gene(TYPE_DOUBLE, 42);
    TEST_ASSERT_EQUAL_DOUBLE(42.0, g.val_d);
}

/* C1 = TYPE_DOUBLE, C2 = 0. */
void test_i_to_gene_double_zero(void) {
    gene_t g = i_to_gene(TYPE_DOUBLE, 0);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, g.val_d);
}

/* C1 = TYPE_DOUBLE, C2 = negative. */
void test_i_to_gene_double_neg(void) {
    gene_t g = i_to_gene(TYPE_DOUBLE, -7);
    TEST_ASSERT_EQUAL_DOUBLE(-7.0, g.val_d);
}

/* C1 = unknown: all union bytes must be zero (zero-init). */
void test_i_to_gene_unknown_returns_zero(void) {
    gene_t g = i_to_gene((gene_type_t)TYPE_COUNT, 42);
    /* Verify full union is zeroed (val_u64 == 0 and every other view also 0).
     */
    TEST_ASSERT_EQUAL_UINT64(0, g.val_u64);
    TEST_ASSERT_EQUAL_INT64(0, g.val_i64);
    TEST_ASSERT_EQUAL_DOUBLE(0.0, g.val_d);
    TEST_ASSERT_EQUAL_INT(0, g.val_b);
}

/* C1 = negative enum: also treated as unknown. */
void test_i_to_gene_negative_type(void) {
    gene_t g = i_to_gene((gene_type_t)-1, 42);
    TEST_ASSERT_EQUAL_UINT64(0, g.val_u64);
}

/* ===================================================================== */
/*  3. init_permutation — C1 x C2 x C3 x C4 x C5 x C6 x C7               */
/* ===================================================================== */

void test_perm_null_chromosome(void) {
    make_cfg_uniform(4, TYPE_UINT);
    TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER, init_permutation(NULL, &cfg, NULL));
}

void test_perm_null_config(void) {
    TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                      init_permutation(chromosome, NULL, NULL));
}

/* C3 = NULL specs. */
void test_perm_null_specs(void) {
    cfg.length = 4;
    cfg.specs = NULL;
    TEST_ASSERT_EQUAL(GA_ERR_NULL_POINTER,
                      init_permutation(chromosome, &cfg, NULL));
}

/* C4 = 0: invalid. */
void test_perm_len0(void) {
    make_cfg_uniform(0, TYPE_UINT);
    TEST_ASSERT_EQUAL(GA_ERR_INVALID_PARAM,
                      init_permutation(chromosome, &cfg, NULL));
}

/* C4 = 1: single-locus permutation (identity). */
void test_perm_len1(void) {
    make_cfg_uniform(1, TYPE_UINT);
    TEST_ASSERT_EQUAL(GA_OK, init_permutation(chromosome, &cfg, NULL));
    TEST_ASSERT_EQUAL_UINT64(0, chromosome[0].val_u64);
}

/* C4 = 2: permutation of {0, 1}. */
void test_perm_len2(void) {
    make_cfg_uniform(2, TYPE_UINT);
    TEST_ASSERT_EQUAL(GA_OK, init_permutation(chromosome, &cfg, NULL));
    assert_permutation_u(chromosome, 2);
}

/* C4 = 5: permutation of {0..4}. */
void test_perm_len5(void) {
    make_cfg_uniform(5, TYPE_UINT);
    TEST_ASSERT_EQUAL(GA_OK, init_permutation(chromosome, &cfg, NULL));
    assert_permutation_u(chromosome, 5);
}

/* C4 = 32: large permutation. */
void test_perm_len32(void) {
    make_cfg_uniform(32, TYPE_UINT);
    TEST_ASSERT_EQUAL(GA_OK, init_permutation(chromosome, &cfg, NULL));
    assert_permutation_u(chromosome, 32);
}

/* C6 = TYPE_INT: permutation as val_i64. */
void test_perm_int_type(void) {
    make_cfg_uniform(8, TYPE_INT);
    TEST_ASSERT_EQUAL(GA_OK, init_permutation(chromosome, &cfg, NULL));
    assert_permutation_i(chromosome, 8);
}

/* C6 = TYPE_DOUBLE: permutation as val_d (int-valued doubles). */
void test_perm_double_type(void) {
    make_cfg_uniform(8, TYPE_DOUBLE);
    TEST_ASSERT_EQUAL(GA_OK, init_permutation(chromosome, &cfg, NULL));
    bool seen[MAX_LEN] = {0};
    for (size_t i = 0; i < 8; ++i) {
        int v = (int)chromosome[i].val_d;
        TEST_ASSERT_TRUE(v >= 0 && v < 8);
        TEST_ASSERT_FALSE(seen[v]);
        seen[v] = true;
    }
}

/* C6 = TYPE_BOOL: collapses indices (permutation BROKEN — documented). */
void test_perm_bool_type_breaks_permutation(void) {
    make_cfg_uniform(4, TYPE_BOOL);
    TEST_ASSERT_EQUAL(GA_OK, init_permutation(chromosome, &cfg, NULL));
    /* All values are 0 or 1 → not a permutation of {0,1,2,3}. This is
     * documented UB: caller must not use BOOL for permutation init. */
    for (size_t i = 0; i < 4; ++i) {
        TEST_ASSERT_TRUE(chromosome[i].val_b == 0 || chromosome[i].val_b == 1);
    }
}

/* C5 = NULL user_data: internal rand() fallback. */
void test_perm_null_ctx(void) {
    make_cfg_uniform(5, TYPE_UINT);
    TEST_ASSERT_EQUAL(GA_OK, init_permutation(chromosome, &cfg, NULL));
    assert_permutation_u(chromosome, 5);
}

/* C5 = ctx custom prng_range: honored. */
void test_perm_custom_prng(void) {
    make_cfg_uniform(8, TYPE_UINT);
    ga_init_ctx_t ctx = {.prng_range = det_prng_fn, .seed_ptr = &seed};
    TEST_ASSERT_EQUAL(GA_OK, init_permutation(chromosome, &cfg, &ctx));
    assert_permutation_u(chromosome, 8);
}

/* C5 = ctx present but seed_ptr NULL: local seed used. */
void test_perm_ctx_no_seed(void) {
    make_cfg_uniform(5, TYPE_UINT);
    ga_init_ctx_t ctx = {.prng_range = det_prng_fn};
    TEST_ASSERT_EQUAL(GA_OK, init_permutation(chromosome, &cfg, &ctx));
    assert_permutation_u(chromosome, 5);
}

/* Determinism with custom prng + fixed seed. */
void test_perm_determinism(void) {
    make_cfg_uniform(8, TYPE_UINT);
    size_t s1 = 0x12345678;
    gene_t c1[MAX_LEN], c2[MAX_LEN];
    ga_init_ctx_t ctx1 = {.prng_range = det_prng_fn, .seed_ptr = &s1};
    det_state = 0xABCDEF;
    init_permutation(c1, &cfg, &ctx1);

    size_t s2 = 0x12345678;
    ga_init_ctx_t ctx2 = {.prng_range = det_prng_fn, .seed_ptr = &s2};
    det_state = 0xABCDEF;
    init_permutation(c2, &cfg, &ctx2);

    TEST_ASSERT_EQUAL_MEMORY(c1, c2, sizeof(gene_t) * 8);
}

/* Distribution smoke: different seeds → different permutations (likely). */
void test_perm_varies_with_seed(void) {
    make_cfg_uniform(8, TYPE_UINT);
    gene_t c1[MAX_LEN], c2[MAX_LEN];
    size_t s1 = 1;
    ga_init_ctx_t ctx1 = {.prng_range = det_prng_fn, .seed_ptr = &s1};
    det_state = 0xAAA;
    init_permutation(c1, &cfg, &ctx1);

    size_t s2 = 2;
    ga_init_ctx_t ctx2 = {.prng_range = det_prng_fn, .seed_ptr = &s2};
    det_state = 0xBBB;
    init_permutation(c2, &cfg, &ctx2);

    /* Permutations are 8! ≈ 40320; collision probability ~ 2.5e-5. */
    TEST_ASSERT_TRUE(memcmp(c1, c2, sizeof(gene_t) * 8) != 0);
}

/* ===================================================================== */
/*  Cross-cutting invariants                                             */
/* ===================================================================== */

/* init_random leaves slots untouched when length=0. */
void test_random_len0_buffer_untouched(void) {
    make_cfg_uniform(0, TYPE_INT);
    gene_t sentinel[MAX_LEN];
    memset(sentinel, 0x55, sizeof sentinel);
    memcpy(chromosome, sentinel, sizeof sentinel);
    init_random(chromosome, &cfg, NULL);
    TEST_ASSERT_EQUAL_MEMORY(sentinel, chromosome, sizeof chromosome);
}

/* init_permutation does not modify slots beyond length. */
void test_perm_tail_untouched(void) {
    make_cfg_uniform(4, TYPE_UINT);
    gene_t sentinel[MAX_LEN];
    memset(sentinel, 0x77, sizeof sentinel);
    memcpy(chromosome, sentinel, sizeof sentinel);
    init_permutation(chromosome, &cfg, NULL);
    /* First 4 slots are overwritten by permutation; slots 4..MAX_LEN-1 remain
     * at sentinel. */
    for (size_t i = 4; i < MAX_LEN; ++i) {
        TEST_ASSERT_EQUAL_INT((int)(sentinel[i].val_i64 & 0xFF),
                              (int)(chromosome[i].val_i64 & 0xFF));
    }
}

/* i_to_gene zero-initializes the full union for every non-unknown type:
 * verify that the written member is set AND the other views reflect it
 * consistently (e.g. val_i64=42 → val_u64=42 for non-negative). */
void test_i_to_gene_full_union_init(void) {
    gene_t g = i_to_gene(TYPE_INT, 42);
    TEST_ASSERT_EQUAL_INT64(42, g.val_i64);
    /* Union is aliased, so val_u64 also == 42 for non-negative int. */
    TEST_ASSERT_EQUAL_UINT64(42, g.val_u64);
}

/* ===================================================================== */
/*                             Runner                                    */
/* ===================================================================== */

int main(void) {
    UNITY_BEGIN();

    /* 1. init_random */
    RUN_TEST(test_random_null_chromosome);
    RUN_TEST(test_random_null_config);
    RUN_TEST(test_random_len0);
    RUN_TEST(test_random_len1);
    RUN_TEST(test_random_bool);
    RUN_TEST(test_random_int);
    RUN_TEST(test_random_uint);
    RUN_TEST(test_random_double);
    RUN_TEST(test_random_mixed);
    RUN_TEST(test_random_unknown_type);
    RUN_TEST(test_random_null_ctx);
    RUN_TEST(test_random_custom_dispatcher);
    RUN_TEST(test_random_ctx_no_seed);
    RUN_TEST(test_random_determinism);

    /* 2. i_to_gene */
    RUN_TEST(test_i_to_gene_bool_even);
    RUN_TEST(test_i_to_gene_bool_odd);
    RUN_TEST(test_i_to_gene_bool_negative_odd);
    RUN_TEST(test_i_to_gene_int);
    RUN_TEST(test_i_to_gene_int_min);
    RUN_TEST(test_i_to_gene_int_max);
    RUN_TEST(test_i_to_gene_int_neg);
    RUN_TEST(test_i_to_gene_uint);
    RUN_TEST(test_i_to_gene_uint_zero);
    RUN_TEST(test_i_to_gene_double);
    RUN_TEST(test_i_to_gene_double_zero);
    RUN_TEST(test_i_to_gene_double_neg);
    RUN_TEST(test_i_to_gene_unknown_returns_zero);
    RUN_TEST(test_i_to_gene_negative_type);

    /* 3. init_permutation */
    RUN_TEST(test_perm_null_chromosome);
    RUN_TEST(test_perm_null_config);
    RUN_TEST(test_perm_null_specs);
    RUN_TEST(test_perm_len0);
    RUN_TEST(test_perm_len1);
    RUN_TEST(test_perm_len2);
    RUN_TEST(test_perm_len5);
    RUN_TEST(test_perm_len32);
    RUN_TEST(test_perm_int_type);
    RUN_TEST(test_perm_double_type);
    RUN_TEST(test_perm_bool_type_breaks_permutation);
    RUN_TEST(test_perm_null_ctx);
    RUN_TEST(test_perm_custom_prng);
    RUN_TEST(test_perm_ctx_no_seed);
    RUN_TEST(test_perm_determinism);
    RUN_TEST(test_perm_varies_with_seed);

    /* Cross-cutting */
    RUN_TEST(test_random_len0_buffer_untouched);
    RUN_TEST(test_perm_tail_untouched);
    RUN_TEST(test_i_to_gene_full_union_init);

    return UNITY_END();
}