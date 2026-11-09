/**
 * @file chromosome.h
 * @brief 
 *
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
 *
 * @last_modified 2026-11-09
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * 
 * @note
 */

 #ifndef __CHROMOSOME_H__
 #define __CHROMOSOME_H__

#include"gene.h"
#include<stdlib.h>


 typedef struct ch_config_t{
    size_t length;
    gene_specs_t *specs;
 }ch_config_t;


 #endif // __CHROMOSOME_H__