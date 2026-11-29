/**
 * @file ga_error.c
 * @brief Implementation of centralized error handling and string conversion for
 * the GA engine.
 * @details Implements the `ga_strerror` function using X-Macros to map error
 * status codes defined in `ga_error.h` to descriptive human-readable string
 * messages. It incorporates strict bounds checking to ensure safe access and
 * prevent out-of-bounds errors.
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
 * @last_modified 2026-11-19
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Automated string generation for error codes via X-Macros.
 * - Safe bounds checking with a robust fallback for unknown or invalid status
 * codes.
 * - Decoupled error messaging infrastructure supporting clean diagnostics.
 *
 * @note Requires `ga_error.h` to be included and properly structured with
 * `GA_ERROR_LIST`.
 */

#include "ga_error.h"
#include "ga_utility.h"

/**
 * @brief Lookup table of human-readable error messages generated from
 * `GA_ERROR_LIST`.
 */
static const char* GA_ERROR_MESSAGES[] = {
#define X(error_code, msg) msg,
    GA_ERROR_LIST
#undef X
};


/**
 * @brief Converts a `ga_status_t` status code into a human-readable message
 * string.
 * @details Validates that `status` falls within `[0, GA_ERROR_COUNT)` before
 * indexing `GA_ERROR_MESSAGES`; falls back to
 * `GA_ERROR_MESSAGES[GA_ERR_UNKNOW]` otherwise.
 *
 * @param[in] status Error or status code to translate.
 * @return Constant null-terminated string describing `status`.
 */
const char* ga_strerror(ga_status_t status) {
  if (0 <= status && status < GA_ERROR_COUNT) {
    return GA_ERROR_MESSAGES[status];
  }
  return GA_ERROR_MESSAGES[GA_ERR_UNKNOW];
}

/** @} */