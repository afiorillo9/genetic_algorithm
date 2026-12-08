/**
 * @file test_ga_error.c
 * @brief Unity unit tests for ga_error.c using Category Partition (CP)
 *        and targeted white-box branch tests.
 *
 * CP categories:
 *   C1 - validità del parametro status rispetto a [0, GA_ERROR_COUNT)
 *        (C1.1 status==0, C1.2 interno, C1.3 ==GA_ERROR_COUNT, C1.4 <0)
 *   C2 - tipo di codice
 *        (C2.1 noto, C2.2 sentinella, C2.3 arbitrario fuori range)
 *   C3 - coerenza della stringa restituita
 *        (C3.1 non NULL, C3.2 match con GA_ERROR_LIST)
 *
 * White-box:
 *   - ramo TRUE di (0 <= status && status < GA_ERROR_COUNT):
 *     * status == 0          -> GA_OK
 *     * status interno       -> qualsiasi altro codice
 *   - ramo FALSE per status < 0          -> fallback GA_ERR_UNKNOW
 *   - ramo FALSE per status >= COUNT     -> fallback GA_ERR_UNKNOW
 */

#include <stddef.h>
#include <string.h>

#include "ga_error.h"
#include "unity.h"

/* ===================================================================== */
/*                          Fixtures                                     */
/* ===================================================================== */

void setUp(void) {}
void tearDown(void) {}

#if 0
/* Indice di GA_ERR_UNKNOW, ricavato da GA_ERROR_LIST per non hard-codare. */
static ga_status_t unknown_index(void) {
  return GA_ERR_UNKNOW;
}
#endif

/* ===================================================================== */
/*        1. Sanity / C2.1 — Codici noti restituiscono stringa           */
/* ===================================================================== */

void test_strerror_ok_returns_non_null(void) {
    const char* msg = ga_strerror(GA_OK);
    TEST_ASSERT_NOT_NULL(msg);
    TEST_ASSERT_TRUE(strlen(msg) > 0);
}

void test_strerror_null_pointer_code(void) {
    const char* msg = ga_strerror(GA_ERR_NULL_POINTER);
    TEST_ASSERT_NOT_NULL(msg);
    TEST_ASSERT_EQUAL_STRING("Null pointer argument encountered", msg);
}

void test_strerror_allocation_code(void) {
    TEST_ASSERT_EQUAL_STRING("Memory allocation failed",
                             ga_strerror(GA_ERR_ALLOCATION_FAILED));
}

void test_strerror_invalid_param_code(void) {
    TEST_ASSERT_EQUAL_STRING("Invalid parameter or configuration",
                             ga_strerror(GA_ERR_INVALID_PARAM));
}

void test_strerror_out_of_bounds_code(void) {
    TEST_ASSERT_EQUAL_STRING("Index or history capacity out of bounds",
                             ga_strerror(GA_ERR_OUT_OF_BOUNDS));
}

void test_strerror_pipeline_code(void) {
    TEST_ASSERT_EQUAL_STRING("Pipeline execution failed",
                             ga_strerror(GA_ERR_PIPELINE_FAILED));
}

void test_strerror_overflow_code(void) {
    TEST_ASSERT_EQUAL_STRING("Arithmetic or buffer overflow occurred",
                             ga_strerror(GA_ERR_OVERFLOW));
}

void test_strerror_unknown_code(void) {
    TEST_ASSERT_EQUAL_STRING("Unknown error code", ga_strerror(GA_ERR_UNKNOW));
}

/* ===================================================================== */
/*  2. C1.2 × C3.2 — iterazione su tutto il range valido                 */
/* ===================================================================== */

/* Tutti gli indici in [0, GA_ERROR_COUNT) devono produrre una stringa non NULL
 * e non vuota, e corrispondere al messaggio registrato in GA_ERROR_LIST. */
void test_strerror_all_valid_entries(void) {
    static const char* expected[] = {
#define X(code, msg) msg,
        GA_ERROR_LIST
#undef X
    };
    for (int i = 0; i < (int)GA_ERROR_COUNT; ++i) {
        const char* msg = ga_strerror((ga_status_t)i);
        TEST_ASSERT_NOT_NULL(msg);
        TEST_ASSERT_TRUE(strlen(msg) > 0);
        TEST_ASSERT_EQUAL_STRING(expected[i], msg);
    }
}

/* ===================================================================== */
/*  3. C1.1 — boundary inferiore valido (status == 0)                    */
/* ===================================================================== */

void test_strerror_boundary_lower(void) {
    /* GA_OK è il primo elemento: deve mappare al primo messaggio. */
    TEST_ASSERT_EQUAL_STRING("Success (No error)", ga_strerror((ga_status_t)0));
}

/* ===================================================================== */
/*  4. C1.3 — boundary superiore invalido (status == GA_ERROR_COUNT)     */
/* ===================================================================== */

/* White-box: ramo FALSE di (status < GA_ERROR_COUNT) -> fallback UNKNOW. */
void test_strerror_boundary_upper_count(void) {
    const char* expected = ga_strerror(GA_ERR_UNKNOW);
    TEST_ASSERT_EQUAL_PTR(expected, ga_strerror(GA_ERROR_COUNT));
}

/* White-box: valore appena oltre il boundary. */
void test_strerror_just_above_count(void) {
    const char* expected = ga_strerror(GA_ERR_UNKNOW);
    TEST_ASSERT_EQUAL_PTR(expected,
                          ga_strerror((ga_status_t)(GA_ERROR_COUNT + 1)));
}

/* C2.3: valore arbitrario lontano dal range. */
void test_strerror_far_above_count(void) {
    const char* expected = ga_strerror(GA_ERR_UNKNOW);
    TEST_ASSERT_EQUAL_PTR(expected, ga_strerror((ga_status_t)1000));
}

/* ===================================================================== */
/*  5. C1.4 — boundary inferiore invalido (status < 0)                   */
/* ===================================================================== */

/* White-box: ramo FALSE di (0 <= status) -> fallback UNKNOW. */
void test_strerror_negative_minus_one(void) {
    const char* expected = ga_strerror(GA_ERR_UNKNOW);
    TEST_ASSERT_EQUAL_PTR(expected, ga_strerror((ga_status_t)-1));
}

void test_strerror_negative_large(void) {
    const char* expected = ga_strerror(GA_ERR_UNKNOW);
    TEST_ASSERT_EQUAL_PTR(expected, ga_strerror((ga_status_t)(-1000)));
}

/* Caso limite: INT_MIN deve essere gestito senza UB (confronto sicuro). */
void test_strerror_int_min(void) {
    const char* expected = ga_strerror(GA_ERR_UNKNOW);
    TEST_ASSERT_EQUAL_PTR(expected,
                          ga_strerror((ga_status_t)(-2147483647 - 1)));
}

/* ===================================================================== */
/*  6. C3.1 — stabilità delle stringhe (pointer identity)                */
/* ===================================================================== */

/* La stessa chiamata deve restituire lo stesso puntatore (stringhe statiche).
 */
void test_strerror_stable_pointer(void) {
    const char* a = ga_strerror(GA_ERR_NULL_POINTER);
    const char* b = ga_strerror(GA_ERR_NULL_POINTER);
    TEST_ASSERT_EQUAL_PTR(a, b);
}

/* Il fallback deve restituire esattamente lo stesso puntatore del codice
 * GA_ERR_UNKNOW (non una stringa "unknown" separata). */
void test_strerror_fallback_matches_unknown_entry(void) {
    const char* unk = ga_strerror(GA_ERR_UNKNOW);
    TEST_ASSERT_EQUAL_PTR(unk, ga_strerror((ga_status_t)-1));
    TEST_ASSERT_EQUAL_PTR(unk, ga_strerror(GA_ERROR_COUNT));
    TEST_ASSERT_EQUAL_PTR(unk, ga_strerror((ga_status_t)9999));
}

/* ===================================================================== */
/*  7. C3.2 — coerenza dei messaggi tra enum e X-Macro                   */
/* ===================================================================== */

/* Verifica che GA_ERROR_COUNT corrisponda al numero di voci di GA_ERROR_LIST.
 */
void test_error_count_matches_list(void) {
    static const char* dummy[] = {
#define X(code, msg) msg,
        GA_ERROR_LIST
#undef X
    };
    TEST_ASSERT_EQUAL_UINT((size_t)GA_ERROR_COUNT,
                           sizeof(dummy) / sizeof(dummy[0]));
}

/* Verifica che i codici enum siano strettamente crescenti da 0. */
void test_error_codes_dense_and_ordered(void) {
    TEST_ASSERT_EQUAL_INT(0, (int)GA_OK);
    TEST_ASSERT_EQUAL_INT(1, (int)GA_ERR_NULL_POINTER);
    TEST_ASSERT_EQUAL_INT(2, (int)GA_ERR_ALLOCATION_FAILED);
    TEST_ASSERT_EQUAL_INT(3, (int)GA_ERR_INVALID_PARAM);
    TEST_ASSERT_EQUAL_INT(4, (int)GA_ERR_OUT_OF_BOUNDS);
    TEST_ASSERT_EQUAL_INT(5, (int)GA_ERR_PIPELINE_FAILED);
    TEST_ASSERT_EQUAL_INT(6, (int)GA_ERR_OVERFLOW);
    TEST_ASSERT_EQUAL_INT(7, (int)GA_ERR_UNKNOW);
    TEST_ASSERT_EQUAL_INT(8, (int)GA_ERROR_COUNT);
}

/* ===================================================================== */
/*                             Runner                                    */
/* ===================================================================== */

int main(void) {
    UNITY_BEGIN();

    /* 1. C2.1 — codici noti */
    RUN_TEST(test_strerror_ok_returns_non_null);
    RUN_TEST(test_strerror_null_pointer_code);
    RUN_TEST(test_strerror_allocation_code);
    RUN_TEST(test_strerror_invalid_param_code);
    RUN_TEST(test_strerror_out_of_bounds_code);
    RUN_TEST(test_strerror_pipeline_code);
    RUN_TEST(test_strerror_overflow_code);
    RUN_TEST(test_strerror_unknown_code);

    /* 2. C1.2 × C3.2 — range valido completo */
    RUN_TEST(test_strerror_all_valid_entries);

    /* 3. C1.1 — boundary inferiore */
    RUN_TEST(test_strerror_boundary_lower);

    /* 4. C1.3 — boundary superiore invalido */
    RUN_TEST(test_strerror_boundary_upper_count);
    RUN_TEST(test_strerror_just_above_count);
    RUN_TEST(test_strerror_far_above_count);

    /* 5. C1.4 — boundary inferiore invalido */
    RUN_TEST(test_strerror_negative_minus_one);
    RUN_TEST(test_strerror_negative_large);
    RUN_TEST(test_strerror_int_min);

    /* 6. C3.1 — stabilità puntatori */
    RUN_TEST(test_strerror_stable_pointer);
    RUN_TEST(test_strerror_fallback_matches_unknown_entry);

    /* 7. C3.2 — coerenza enum / X-Macro */
    RUN_TEST(test_error_count_matches_list);
    RUN_TEST(test_error_codes_dense_and_ordered);

    return UNITY_END();
}