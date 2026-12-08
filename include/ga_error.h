/**
 * @file ga_error.h
 * @brief Centralized error handling and status code definitions for the GA
 * engine.
 * @details Provides an X-Macro-based error management framework, defining the
 * `ga_status_t` enumeration and the `ga_strerror` function interface for
 * consistent, maintainable, and safe diagnostic error reporting across the
 * library.
 *
 * @defgroup ga_error Error Handling
 * @brief Centralized GA status codes and human-readable error message lookup.
 * @{
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.1.0
 * @date 2026-11-08
 * @last_modified 2026-11-09
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Centralized error registry using X-Macros (`GA_ERROR_LIST`).
 * - Automatic generation of the `ga_status_t` enum and boundary counting
 * (`GA_ERROR_COUNT`).
 * - Standardized string translation interface via `ga_strerror`.
 *
 * @note Maintain strict synchronization between `GA_ERROR_LIST` entries and any
 * external implementation maps.
 */

#ifndef GA_ERROR_H__
#define GA_ERROR_H__

/**
 * @brief Master X-Macro registry of GA status and error codes paired with
 * human-readable descriptions.
 *
 * Format: `X(error_code, message_string)`
 */
#define GA_ERROR_LIST                                                  \
    X(GA_OK, "Success (No error)")                                     \
    X(GA_ERR_NULL_POINTER, "Null pointer argument encountered")        \
    X(GA_ERR_ALLOCATION_FAILED, "Memory allocation failed")            \
    X(GA_ERR_INVALID_PARAM, "Invalid parameter or configuration")      \
    X(GA_ERR_OUT_OF_BOUNDS, "Index or history capacity out of bounds") \
    X(GA_ERR_PIPELINE_FAILED, "Pipeline execution failed")             \
    X(GA_ERR_OVERFLOW, "Arithmetic or buffer overflow occurred")       \
    X(GA_ERR_UNKNOW, "Unknown error code")

/**
 * @brief Status and error codes returned by GA engine and operator functions.
 */
typedef enum {
#define X(code, msg) code,
    GA_ERROR_LIST
#undef X
        GA_ERROR_COUNT /**< Total number of entries in `GA_ERROR_LIST`
                          (sentinel, not a valid status). */
} ga_status_t;

/**
 * @brief Converts a `ga_status_t` status code into a human-readable message
 * string.
 * @param[in] status Status code to translate.
 * @return Constant null-terminated description string corresponding to
 * `status`, or the unknown-error message if `status` is out of range.
 */
const char* ga_strerror(ga_status_t status);

/** @} */

#endif  // GA_ERROR_H__