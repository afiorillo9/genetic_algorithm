
/**
 * @file ga_survivor_selection.h
 * @brief Public interface declarations for Genetic Algorithm (GA) survivor selection operators.
 * @details 
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.2.0
 * @date 2026-11-18
 * @last_modified 2026-11-18
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 
 *
 * @note 
 */

#ifndef GA_SURVIVOR_SELECTION_H
#define GA_SURVIVOR_SELECTION_H

#include"gene.h"
#include"ga_engine.h"

ga_status_t ga_survivor_selection_random(
    gene_t *pop,
    double *fitness_scores,
    size_t pop_size,
    gene_t *new_gen,
    size_t new_gen_count,
    size_t ch_length,
    void *user_data
);

ga_status_t ga_survivor_selection_tournament(
    gene_t *pop,
    double *fitness_scores,
    size_t pop_size,
    gene_t *new_gen,
    size_t new_gen_count,
    size_t ch_length,
    void *user_data
);

#endif // GA_SURVIVOR_SELECTION_H