/**
 * @file ga_crossover.c
 * @brief Implementation of crossover operators for the Genetic Algorithm (GA) engine.
 * @details Provides concrete implementations of single-point, multi-point, and uniform-random
 *          crossover strategies for recombining parental chromosomes. Features internal 
 *          helper functions (`_crossover_single_point` and `_crossover_k_point`) to minimize 
 *          code duplication and ensure linear-time chromosome slicing.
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
 * - Generic K-point crossover engine supporting arbitrary slice boundaries.
 * - Single-point crossover variants (mid-point split and uniform-random cut position).
 * - Fixed multi-point presets (double-point and triple-point crossover).
 * - Bounds-checked, zero-copy segment-based recombination logic.
 * 
 * @note Ensure input parental chromosomes match the configuration length defined in ch_config.
 */

#include"ga_engine.h"
#include"ga_crossover.h"
#include"prng.h"


//================================ HELPER FUNCTION ================================
ga_status_t _crossover_single_point(gene_t* parent_a, 
    gene_t *parent_b, 
    gene_t* child_a, 
    gene_t* child_b, 
    ch_config_t *ch_config,
    size_t point,
    void* user_data)
{
    if(parent_a == NULL || parent_b == NULL || child_a == NULL || child_b == NULL || ch_config == NULL) 
        return GA_ERR_NULL_POINTER;
    for(size_t i = 0; i < ch_config->length; i++){
        if(i < point){
            child_a[i] = parent_a[i];
            child_b[i] = parent_b[i];
        }
        else{
            child_a[i] = parent_b[i];
            child_b[i] = parent_a[i];
        }
    }
    return GA_OK;
}

ga_status_t _crossover_k_point(gene_t* parent_a, gene_t *parent_b, gene_t* child_a, 
    gene_t* child_b, ch_config_t *ch_config, size_t* points, size_t points_size,
    void* user_data)
{
    (void)user_data;
    if (parent_a == NULL || parent_b == NULL || child_a == NULL || child_b == NULL || ch_config == NULL || (points_size > 0 && points == NULL)) 
        return GA_ERR_NULL_POINTER;
    if (points_size > ch_config->length || (points_size > 0 && points[points_size - 1] >= ch_config->length))
        return GA_ERR_INVALID_PARAM;
    size_t head = 0; 
    for (size_t i = 0; i <= points_size; i++) {
        size_t tail = (i < points_size) ? points[i] : ch_config->length;
        while (head < tail) {
            if (i & 1) {
                child_a[head] = parent_a[head];
                child_b[head] = parent_b[head];
            } else {
                child_a[head] = parent_b[head];
                child_b[head] = parent_a[head];
            }
            head++;
        }
    }
    return GA_OK;
}
//=================================================================================

ga_status_t crossover_single_point(gene_t* parent_a, 
    gene_t *parent_b, 
    gene_t* child_a, 
    gene_t* child_b, 
    ch_config_t *ch_config,
    void* user_data)
{
    if(parent_a == NULL || parent_b == NULL || child_a == NULL || child_b == NULL || ch_config == NULL) 
        return GA_ERR_NULL_POINTER;
    size_t point = ch_config->length / 2;
    return _crossover_single_point(parent_a, parent_b, child_a, child_b, ch_config, point, user_data);
}

ga_status_t crossover_single_point_uniform_random(gene_t* parent_a, 
    gene_t *parent_b, 
    gene_t* child_a, 
    gene_t* child_b, 
    ch_config_t *ch_config,
    void* user_data)
{
    if (parent_a == NULL || parent_b == NULL || child_a == NULL || child_b == NULL || ch_config == NULL) 
        return GA_ERR_NULL_POINTER;
    if (ch_config->length <= 1) {
        return GA_ERR_INVALID_PARAM;
    }
    static uint64_t prng_state = CROSSOVER_SEED; //TODO: incapsulate in ga struct
    size_t raw_rand = (size_t)split_mix_64(prng_state++);
    size_t point = 1 + (raw_rand % (ch_config->length - 1)); 
    return _crossover_single_point(parent_a, parent_b, child_a, child_b, ch_config, point, user_data);
}

ga_status_t crossover_double_point(gene_t* parent_a, gene_t *parent_b, 
    gene_t* child_a, gene_t* child_b, ch_config_t *ch_config, void* user_data)
{
    size_t points[2] = {0};
    points[0] = ch_config->length / 3;
    points[1] = points[0] * 2;
    return _crossover_k_point(parent_a, parent_b, child_a, child_b, 
        ch_config, points, 2, user_data);
}

ga_status_t crossover_triple_point(gene_t* parent_a, gene_t *parent_b, 
    gene_t* child_a, gene_t* child_b, ch_config_t *ch_config, void* user_data)
{
    if (parent_a == NULL || parent_b == NULL || child_a == NULL || child_b == NULL || ch_config == NULL) 
        return GA_ERR_NULL_POINTER;

    size_t points[3] = {0};
    points[0] = ch_config->length / 4;
    points[1] = points[0] * 2;
    points[2] = points[0] * 3;
    return _crossover_k_point(parent_a, parent_b, child_a, child_b, 
        ch_config, points, 3, user_data);
}