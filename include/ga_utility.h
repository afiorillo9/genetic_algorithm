/**
 * @file ga_utility.h
 * @brief 
 * @details 
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.1.0
 * @date 2026-11-28
 * @last_modified 2026-11-28
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 
 *
 * @note 
 */

#ifndef GA_UNITY__
#define GA_UNITY__

#include <stdlib.h>
#include <stdio.h>

void *ga_malloc(size_t size);
void *ga_calloc(size_t nmemb, size_t size);
void *ga_realloc(void *ptr, size_t nmemb, size_t size);
void ga_free(void* ptr);

#define ga_print(stream,fmt, ...) fprintf(stream, fmt, __VA_ARGS__)

#endif //GA_UNITY__