/**
 * @file ga_crossover.h
 * @brief Public interface declarations for Genetic Algorithm (GA) crossover operators.
 * @details Declares the function prototypes and configuration constants for standard 
 *          recombination strategies, including single-point (midpoint and uniform-random),
 *          double-point, and triple-point crossover methods. These operators manipulate 
 *          contiguous genomic buffers safely within the evolution pipeline.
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
 * - Standardized polymorphic signatures for all genetic crossover routines.
 * - Preset structural operators (single, double, and triple-point crossover).
 * - Stochastic variant support (uniform random single-point crossover).
 * - Safe, decoupled headers designed for modular engine orchestration.
 * 
 * @note Ensure the parent and child gene buffers are properly allocated before invoking these operators.
 */


#ifndef __GA_CROSSOVER_H__
#define __GA_CROSSOVER_H__


#define CROSSOVER_SEED 12345

ga_status_t crossover_single_point(gene_t* parent_a, gene_t *parent_b, gene_t* child_a, 
    gene_t* child_b, ch_config_t *ch_config,void* user_data);

ga_status_t crossover_single_point_uniform_random(gene_t* parent_a, gene_t *parent_b, 
    gene_t* child_a, gene_t* child_b, ch_config_t *ch_config, void* user_data);

ga_status_t crossover_double_point(gene_t* parent_a, gene_t *parent_b, 
    gene_t* child_a, gene_t* child_b, ch_config_t *ch_config, void* user_data);

ga_status_t crossover_triple_point(gene_t* parent_a, gene_t *parent_b, 
    gene_t* child_a, gene_t* child_b, ch_config_t *ch_config, void* user_data);

#endif //__GA_CROSSOVER_H__