/**
 * @file ga_utility.c
 * @brief Implementation of the injectable allocator.
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 */

#include "ga_utility.h"
#include <stdlib.h>
#include <stdio.h>


ga_allocator_t ga_allocator  = {
  .malloc = malloc,
  .calloc = calloc,
  .realloc = realloc,
  .free = free
};

void ga_allocator_reset(void){
  ga_allocator.malloc = malloc;
  ga_allocator.calloc = calloc;
  ga_allocator.realloc = realloc;
  ga_allocator.free = free;
};


void ga_allocator_set_malloc(ga_malloc_f new_malloc) {
  ga_allocator.malloc = new_malloc ? new_malloc : malloc;
}
void ga_allocator_set_calloc(ga_calloc_f new_calloc){
  ga_allocator.calloc = new_calloc ? new_calloc : calloc;
}
void ga_allocator_set_realloc(ga_realloc_f new_realloc){
  ga_allocator.realloc = new_realloc ? new_realloc : realloc;
}
void ga_allocator_set_free(ga_free_f new_free){
  ga_allocator.free = new_free ? new_free : free;
}


void *ga_malloc(size_t size){
  return ga_allocator.malloc(size);
}

void *ga_calloc(size_t nmemb, size_t size) {
  return ga_allocator.calloc(nmemb, size);
}

void *ga_realloc(void *ptr, size_t size) {
  return ga_allocator.realloc(ptr, size);
}

void ga_free(void *ptr) {
  ga_allocator.free(ptr);
}