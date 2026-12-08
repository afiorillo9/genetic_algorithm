/**
 * @file chromosome.h
 * @brief Chromosome configuration and layout definitions for the GA engine.
 * @details Defines the core chromosome configuration structure (`ch_config_t`)
 * which specifies the length of a chromosome and points to an array of gene
 *          specifications (`gene_specs_t`), enabling heterogeneous and
 * polymorphic genomic structures within the engine.
 *
 * @defgroup chromosome Chromosome Configuration
 * @brief Chromosome layout metadata and memory footprint helpers.
 * @{
 *
 * --- COPYRIGHT & LICENSE ---
 * @author Angelo Fiorillo <angelofiorillo@hotmail.com>
 * @copyright 2026 Angelo Fiorillo
 * @license GPLv3
 *
 * --- HISTORY ---
 * @version 0.2.0
 * @date 2026-11-08
 * @last_modified 2026-11-19
 * @last_modifier Angelo Fiorillo
 *
 * --- MAIN FEATURES ---
 * - Heterogeneous gene layout configuration via dynamic specifications array.
 * - Size calculation utilities for memory allocation and buffer management.
 * - Decoupled data structures for flexible evolutionary operator integration.
 *
 * @note Chromosome specifications must be properly allocated and freed
 * alongside engine lifecycles to prevent memory leaks.
 */

#ifndef CHROMOSOME_H
#define CHROMOSOME_H

#include <stdlib.h>

#include "gene.h"

/**
 * @struct ch_config_t
 * @brief Configuration blueprint defining chromosome length and allele
 * specifications.
 */
typedef struct ch_config_t {
    size_t length;       /**< Number of genes (alleles) in the chromosome. */
    gene_specs_t* specs; /**< Array of gene specifications defining bounds and
                            types per locus. */
} ch_config_t;

/**
 * @brief Computes the total memory footprint required for a chromosome
 * configuration structure.
 * @param[in] ch_config Pointer to the chromosome configuration.
 * @return Total size in bytes including dynamic gene specifications, or `0` if
 * `ch_config` is `NULL`.
 */
size_t ch_sizeof(const ch_config_t* ch_config);

/** @} */

#endif  // CHROMOSOME_H