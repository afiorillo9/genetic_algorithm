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

#include <stdlib.h>
#include <stdio.h>
#include "ga_utility.h"

#ifndef GA_DEBUG
    #define ga_malloc ga_malloc_impl
    #define ga_calloc ga_calloc_impl
    #define ga_realloc ga_realloc_impl
    #define ga_free ga_free_impl
#else
    #define ga_malloc ga_malloc_debug
    #define ga_calloc ga_calloc_debug
    #define ga_realloc ga_realloc_debug
    #define ga_free_debug
#endif


void *ga_malloc_impl(size_t size){
    return malloc(size);
}
void *ga_calloc__impl(size_t nmemb, size_t size){
    return calloc(nmemb, size);
}
void *ga_realloc_impl(void *ptr, size_t size){
    return realloc(ptr, size);
}
void ga_free_impl(void* ptr){
    free(ptr);
}


//debug function

void *ga_malloc_debug(size_t size){
    ga_print(stderr,"[DEBUG - %s %d]ga_malloc (%lu)",__FILE__, __LINE__, size);
    return malloc(size);
}
void *ga_calloc_debug(size_t nmemb, size_t size){
    ga_print(stderr,"[DEBUG - %s %d]ga_calloc (%lu)",__FILE__, __LINE__, size * nmemb);
    return calloc(nmemb, size);
}
void *ga_realloc_debug(void *ptr, size_t size){
    ga_print(stderr,"[DEBUG - %s %d]ga_realloc (%p  %lu)",__FILE__, __LINE__, ptr, size);
    return realloc(ptr, size);
}
void ga_free_debug(void* ptr){
    ga_print(stderr,"[DEBUG - %s %d]ga_free (%p)",__FILE__, __LINE__, ptr);
    free(ptr);
}


