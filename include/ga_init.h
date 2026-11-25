/**
 * @file ga_init.h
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
 * @date 2026-11-22
 * @last_modified 2026-11-22
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - [1...]
 * - [2...]
 * - [3...]
 *
 * @note []
 */

#ifndef __GA_INIT_H__
#define __GA_INIT_H__

#include "ga_engine.h"
#include "ga_error.h"
#include "gene.h"
#include "prng.h"

typedef struct ga_init_ctx_t {
  void* user_data;
  ga_seed_t* seed_ptr;
  prng_range_u_f prng_range;
  prng_dispatcher_f dispatcher;
} ga_init_ctx_t;

ga_status_t init_random(gene_t* chromosome, ch_config_t* ch_config,
                        void* user_data);
ga_status_t init_permutation(gene_t* chromosome, ch_config_t* ch_config,
                             void* user_data);

#endif  // __GA_INIT_H__