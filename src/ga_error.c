/**
 * @file ga_error.c
 * @brief Implementation of centralized error handling and string conversion for the GA engine.
 * @details Implements the ga_strerror function using X-Macros to map error status codes 
 *          defined in ga_error.h to descriptive human-readable string messages. It incorporates 
 *          strict bounds checking to ensure safe access and prevent out-of-bounds errors.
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
 * - Automated string generation for error codes via X-Macros.
 * - Safe bounds checking with a robust fallback for unknown or invalid status codes.
 * - Decoupled error messaging infrastructure supporting clean diagnostics.
 * 
 * @note Requires ga_error.h to be included and properly structured with GA_ERROR_LIST.
 */

#include"ga_error.h"

static const char* GA_ERROR_MESSAGES[] = {
    #define X(error_code, msg) msg,
    GA_ERROR_LIST
    #undef X
};

const char *ga_strerror(ga_status_t status){
    if(0 <= status && status < GA_ERROR_COUNT){
        return GA_ERROR_MESSAGES[status];
    }
    return GA_ERROR_MESSAGES[GA_ERR_UNKNOW];
}