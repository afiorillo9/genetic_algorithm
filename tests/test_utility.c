/**
 * @file test_ga_utility.c
 * @brief Unity unit tests for ga_utility.c using Category Partition (CP) and
 *        targeted white-box branch tests.
 *
 * Fault model targeted:
 *   - Injectable allocator wrapper delegation (malloc, calloc, realloc, free)
 *   - Ternary fallback to stdlib defaults when setting NULL allocator hooks
 *   - Full allocator reset via ga_allocator_reset
 *   - Short-circuit NULL and boundary size (0, 1, >1) guards in
 * ga_shuffle_indices
 *   - Tournament winner resolution (k=1, first/middle/last winner, strict >
 * tie-breaking)
 *   - Chromosome copy guards (NULL dst/src, zero length) and deep allele copy
 *   - Formatted stream output macro ga_print
 */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ga_error.h"
#include "ga_utility.h"
#include "gene.h"
#include "prng.h"
#include "unity.h"

/* ===================================================================== */
/*                          Fixtures & Mocks                             */
/* ===================================================================== */

static size_t seed;

static int mock_malloc_calls;
static int mock_calloc_calls;
static int mock_realloc_calls;
static int mock_free_calls;
static bool mock_fail_alloc;

static void* mock_malloc(size_t size) {
    mock_malloc_calls++;
    if (mock_fail_alloc) return NULL;
    return malloc(size);
}

static void* mock_calloc(size_t nmemb, size_t size) {
    mock_calloc_calls++;
    if (mock_fail_alloc) return NULL;
    return calloc(nmemb, size);
}

static void* mock_realloc(void* ptr, size_t size) {
    mock_realloc_calls++;
    if (mock_fail_alloc) return NULL;
    return realloc(ptr, size);
}

static void mock_free(void* ptr) {
    mock_free_calls++;
    free(ptr);
}

/* PRNG deterministico per verificare gli scambi esatti di Fisher-Yates:
 * restituisce sempre min (0). */
static uint64_t mock_prng_always_min(prng_seed_t* s, uint64_t min,
                                     uint64_t max) {
    (void)s;
    (void)max;
    return min;
}

void setUp(void) {
    seed = 0xDEADBEEFCAFEBABEULL;
    mock_malloc_calls = 0;
    mock_calloc_calls = 0;
    mock_realloc_calls = 0;
    mock_free_calls = 0;
    mock_fail_alloc = false;
    ga_allocator_reset();
}

void tearDown(void) { ga_allocator_reset(); }

/* ===================================================================== */
/*   1. Injectable Allocator — C1 (default vs custom vs NULL fallback)   */
/* ===================================================================== */

void test_allocator_default_lifecycle(void) {
    int* p = (int*)ga_malloc(sizeof(int));
    TEST_ASSERT_NOT_NULL(p);
    *p = 42;

    int* z = (int*)ga_calloc(4, sizeof(int));
    TEST_ASSERT_NOT_NULL(z);
    for (int i = 0; i < 4; ++i) {
        TEST_ASSERT_EQUAL_INT(0, z[i]);
    }

    int* p2 = (int*)ga_realloc(p, 2 * sizeof(int));
    TEST_ASSERT_NOT_NULL(p2);
    TEST_ASSERT_EQUAL_INT(42, p2[0]);

    ga_free(p2);
    ga_free(z);
}

void test_allocator_custom_hooks_and_failure_injection(void) {
    ga_allocator_set_malloc(mock_malloc);
    ga_allocator_set_calloc(mock_calloc);
    ga_allocator_set_realloc(mock_realloc);
    ga_allocator_set_free(mock_free);

    void* p1 = ga_malloc(16);
    TEST_ASSERT_NOT_NULL(p1);
    TEST_ASSERT_EQUAL_INT(1, mock_malloc_calls);

    void* p2 = ga_calloc(2, 8);
    TEST_ASSERT_NOT_NULL(p2);
    TEST_ASSERT_EQUAL_INT(1, mock_calloc_calls);

    void* p3 = ga_realloc(p1, 32);
    TEST_ASSERT_NOT_NULL(p3);
    TEST_ASSERT_EQUAL_INT(1, mock_realloc_calls);

    mock_fail_alloc = true;
    TEST_ASSERT_NULL(ga_malloc(16));
    TEST_ASSERT_NULL(ga_calloc(2, 8));
    TEST_ASSERT_NULL(ga_realloc(p3, 64));
    TEST_ASSERT_EQUAL_INT(2, mock_malloc_calls);
    TEST_ASSERT_EQUAL_INT(2, mock_calloc_calls);
    TEST_ASSERT_EQUAL_INT(2, mock_realloc_calls);

    mock_fail_alloc = false;
    ga_free(p3);
    ga_free(p2);
    TEST_ASSERT_EQUAL_INT(2, mock_free_calls);
}

/* White-box: copre il ramo falso (fallback a stdlib) del ternario in
 * ga_allocator_set_* quando viene passato NULL. */
void test_allocator_set_null_falls_back_to_stdlib(void) {
    ga_allocator_set_malloc(mock_malloc);
    ga_allocator_set_calloc(mock_calloc);
    ga_allocator_set_realloc(mock_realloc);
    ga_allocator_set_free(mock_free);

    ga_allocator_set_malloc(NULL);
    ga_allocator_set_calloc(NULL);
    ga_allocator_set_realloc(NULL);
    ga_allocator_set_free(NULL);

    TEST_ASSERT_EQUAL_PTR(malloc, ga_allocator.malloc);
    TEST_ASSERT_EQUAL_PTR(calloc, ga_allocator.calloc);
    TEST_ASSERT_EQUAL_PTR(realloc, ga_allocator.realloc);
    TEST_ASSERT_EQUAL_PTR(free, ga_allocator.free);

    void* p = ga_malloc(8);
    TEST_ASSERT_NOT_NULL(p);
    ga_free(p);
    TEST_ASSERT_EQUAL_INT(0, mock_malloc_calls);
    TEST_ASSERT_EQUAL_INT(0, mock_free_calls);
}

void test_allocator_reset_restores_all_defaults(void) {
    ga_allocator_set_malloc(mock_malloc);
    ga_allocator_set_calloc(mock_calloc);
    ga_allocator_set_realloc(mock_realloc);
    ga_allocator_set_free(mock_free);

    ga_allocator_reset();

    TEST_ASSERT_EQUAL_PTR(malloc, ga_allocator.malloc);
    TEST_ASSERT_EQUAL_PTR(calloc, ga_allocator.calloc);
    TEST_ASSERT_EQUAL_PTR(realloc, ga_allocator.realloc);
    TEST_ASSERT_EQUAL_PTR(free, ga_allocator.free);
}

/* ===================================================================== */
/*   2. ga_shuffle_indices — C1(indices) x C2(size) x C3(prng) x C4(seed)*/
/* ===================================================================== */

void test_shuffle_null_indices(void) {
    ga_shuffle_indices(NULL, 5, prng_range_u64, &seed);
    TEST_PASS();
}

void test_shuffle_zero_size(void) {
    size_t arr[3] = {10, 20, 30};
    ga_shuffle_indices(arr, 0, prng_range_u64, &seed);
    TEST_ASSERT_EQUAL_UINT64(10, arr[0]);
    TEST_ASSERT_EQUAL_UINT64(20, arr[1]);
    TEST_ASSERT_EQUAL_UINT64(30, arr[2]);
}

void test_shuffle_null_prng(void) {
    size_t arr[3] = {10, 20, 30};
    ga_shuffle_indices(arr, 3, NULL, &seed);
    TEST_ASSERT_EQUAL_UINT64(10, arr[0]);
    TEST_ASSERT_EQUAL_UINT64(20, arr[1]);
    TEST_ASSERT_EQUAL_UINT64(30, arr[2]);
}

void test_shuffle_null_seed(void) {
    size_t arr[3] = {10, 20, 30};
    ga_shuffle_indices(arr, 3, prng_range_u64, NULL);
    TEST_ASSERT_EQUAL_UINT64(10, arr[0]);
    TEST_ASSERT_EQUAL_UINT64(20, arr[1]);
    TEST_ASSERT_EQUAL_UINT64(30, arr[2]);
}

/* White-box: size == 1 supera la guardia (size < 1 falso) ma esce subito
 * dalla condizione del ciclo for (i = 0 -> i > 0 falso). */
void test_shuffle_singleton_array(void) {
    size_t arr[1] = {99};
    size_t s_before = seed;
    ga_shuffle_indices(arr, 1, prng_range_u64, &seed);
    TEST_ASSERT_EQUAL_UINT64(99, arr[0]);
    TEST_ASSERT_EQUAL_UINT64(s_before, seed);
}

/* White-box: verifica l'esatto ordine di scambio di Fisher-Yates con
 * PRNG deterministico che sceglie sempre j = 0.
 * [0, 1, 2, 3] -> i=3 swap(3,0): [3, 1, 2, 0]
 *              -> i=2 swap(2,0): [2, 1, 3, 0]
 *              -> i=1 swap(1,0): [1, 2, 3, 0] */
void test_shuffle_deterministic_swaps(void) {
    size_t arr[4] = {0, 1, 2, 3};
    ga_shuffle_indices(arr, 4, mock_prng_always_min, &seed);
    TEST_ASSERT_EQUAL_UINT64(1, arr[0]);
    TEST_ASSERT_EQUAL_UINT64(2, arr[1]);
    TEST_ASSERT_EQUAL_UINT64(3, arr[2]);
    TEST_ASSERT_EQUAL_UINT64(0, arr[3]);
}

void test_shuffle_preserves_permutation(void) {
    enum { N = 12 };
    size_t arr[N];
    bool seen[N] = {false};
    for (size_t i = 0; i < N; ++i) arr[i] = i;

    ga_shuffle_indices(arr, N, prng_range_u64, &seed);

    for (size_t i = 0; i < N; ++i) {
        TEST_ASSERT_TRUE(arr[i] < N);
        TEST_ASSERT_FALSE(seen[arr[i]]);
        seen[arr[i]] = true;
    }
}

/* ===================================================================== */
/*   3. ga_find_tournament_winner_k — C1(k) x C2(position) x C3(ties)    */
/* ===================================================================== */

/* White-box: k == 1 -> il ciclo for (j = 1; j < k; j++) non itera mai. */
void test_tournament_k_one(void) {
    double fitness[4] = {1.0, 99.0, 2.0, 3.0};
    size_t pool[4] = {2, 1, 0, 3};
    size_t winner = ga_find_tournament_winner_k(fitness, pool, 0, 1);
    TEST_ASSERT_EQUAL_UINT64(2, winner);
}

/* Vincitore gia' al primo slot del torneo (branch > sempre falso). */
void test_tournament_winner_at_start(void) {
    double fitness[5] = {10.0, 50.0, 20.0, 30.0, 5.0};
    size_t pool[5] = {0, 1, 2, 3, 4};
    size_t winner = ga_find_tournament_winner_k(fitness, pool, 1, 4);
    TEST_ASSERT_EQUAL_UINT64(1, winner);
}

/* Vincitore in posizione intermedia con start_idx > 0. */
void test_tournament_winner_in_middle(void) {
    double fitness[6] = {100.0, 1.0, 2.0, 85.0, 3.0, 99.0};
    size_t pool[6] = {0, 1, 2, 3, 4, 5};
    size_t winner = ga_find_tournament_winner_k(fitness, pool, 1, 4);
    TEST_ASSERT_EQUAL_UINT64(3, winner);
}

/* Vincitore all'ultima posizione del torneo. */
void test_tournament_winner_at_end(void) {
    double fitness[4] = {1.0, 2.0, 3.0, 4.0};
    size_t pool[4] = {0, 1, 2, 3};
    size_t winner = ga_find_tournament_winner_k(fitness, pool, 0, 4);
    TEST_ASSERT_EQUAL_UINT64(3, winner);
}

/* White-box: pareggio di fitness -> confronta con '>' stretto, quindi vince
 * il primo individuo incontrato nel gruppo. */
void test_tournament_tie_preserves_first(void) {
    double fitness[4] = {5.0, 10.0, 10.0, 2.0};
    size_t pool[4] = {0, 2, 1, 3};
    size_t winner = ga_find_tournament_winner_k(fitness, pool, 0, 4);
    TEST_ASSERT_EQUAL_UINT64(2, winner);
}

/* ===================================================================== */
/*   4. ga_copy_chromosome — C1(dst) x C2(src) x C3(ch_length)           */
/* ===================================================================== */

void test_copy_chromosome_null_dst(void) {
    gene_t src[2] = {{.val_i64 = 1}, {.val_i64 = 2}};
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          ga_copy_chromosome(NULL, src, 2));
}

void test_copy_chromosome_null_src(void) {
    gene_t dst[2] = {0};
    TEST_ASSERT_EQUAL_INT(GA_ERR_NULL_POINTER,
                          ga_copy_chromosome(dst, NULL, 2));
}

void test_copy_chromosome_zero_length(void) {
    gene_t src[1] = {{.val_i64 = 7}};
    gene_t dst[1] = {{.val_i64 = 99}};
    TEST_ASSERT_EQUAL_INT(GA_ERR_INVALID_PARAM,
                          ga_copy_chromosome(dst, src, 0));
    TEST_ASSERT_EQUAL_INT64(99, dst[0].val_i64);
}

void test_copy_chromosome_valid(void) {
    gene_t src[3] = {{.val_b = true}, {.val_i64 = -12345}, {.val_d = 3.14159}};
    gene_t dst[3] = {0};

    TEST_ASSERT_EQUAL_INT(GA_OK, ga_copy_chromosome(dst, src, 3));
    TEST_ASSERT_TRUE(dst[0].val_b);
    TEST_ASSERT_EQUAL_INT64(-12345, dst[1].val_i64);
    TEST_ASSERT_EQUAL_DOUBLE(3.14159, dst[2].val_d);
}

/* ===================================================================== */
/*   5. ga_print macro                                                   */
/* ===================================================================== */

void test_ga_print_macro_writes_to_stream(void) {
    FILE* f = tmpfile();
    TEST_ASSERT_NOT_NULL(f);

    ga_print(f, "gen=%d fit=%.2f", 10, 12.5);
    rewind(f);

    char buf[64] = {0};
    size_t n = fread(buf, 1, sizeof(buf) - 1, f);
    buf[n] = '\0';
    fclose(f);

    TEST_ASSERT_EQUAL_STRING("gen=10 fit=12.50", buf);
}

/* ===================================================================== */
/*                             Runner                                    */
/* ===================================================================== */

int main(void) {
    UNITY_BEGIN();

    /* 1. Allocator */
    RUN_TEST(test_allocator_default_lifecycle);
    RUN_TEST(test_allocator_custom_hooks_and_failure_injection);
    RUN_TEST(test_allocator_set_null_falls_back_to_stdlib);
    RUN_TEST(test_allocator_reset_restores_all_defaults);

    /* 2. Shuffle */
    RUN_TEST(test_shuffle_null_indices);
    RUN_TEST(test_shuffle_zero_size);
    RUN_TEST(test_shuffle_null_prng);
    RUN_TEST(test_shuffle_null_seed);
    RUN_TEST(test_shuffle_singleton_array);
    RUN_TEST(test_shuffle_deterministic_swaps);
    RUN_TEST(test_shuffle_preserves_permutation);

    /* 3. Tournament winner */
    RUN_TEST(test_tournament_k_one);
    RUN_TEST(test_tournament_winner_at_start);
    RUN_TEST(test_tournament_winner_in_middle);
    RUN_TEST(test_tournament_winner_at_end);
    RUN_TEST(test_tournament_tie_preserves_first);

    /* 4. Copy chromosome */
    RUN_TEST(test_copy_chromosome_null_dst);
    RUN_TEST(test_copy_chromosome_null_src);
    RUN_TEST(test_copy_chromosome_zero_length);
    RUN_TEST(test_copy_chromosome_valid);

    /* 5. Macro ga_print */
    RUN_TEST(test_ga_print_macro_writes_to_stream);

    return UNITY_END();
}