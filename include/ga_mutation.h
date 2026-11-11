/**
 * @file ga_mutation.h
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
 * @date 2026-11-08
 * @last_modified 2026-11-09
 * @last_modifier Angelo Fiorillo
 * 
 * --- MAIN FEATURES ---
 
 * 
 * @note 
 */

#ifndef __GA_MUTATION_H__
#define __GA_MUTATION_H__

#include"ga_engine.h"

size_t mutation_URR(gene_t *ch, ch_config_t* config, rate_t mutation_rate, void* user_data);

#endif // __GA_MUTATION_H__