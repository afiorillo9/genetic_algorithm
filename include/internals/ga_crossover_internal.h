#ifndef GA_CROSSOVER_INTERNAL_H
#define GA_CROSSOVER_INTERNAL_H

#include"ga_error.h"
#include"gene.h"
#include"chromosome.h"

ga_status_t order_crossover_ox1(const gene_t *parent_a, const gene_t *parent_b,
                                gene_t *child_a, gene_t *child_b, size_t length,
                                size_t cut1, size_t cut2);
                                
ga_status_t crossover_single_point(gene_t *parent_a,
                                          gene_t *parent_b, gene_t *child_a,
                                          gene_t *child_b,
                                          ch_config_t *ch_config,
                                            size_t point);

ga_status_t crossover_k_point(gene_t *parent_a, gene_t *parent_b,
                                     gene_t *child_a, gene_t *child_b,
                                     ch_config_t *ch_config,
                                     const size_t *points,
                                     size_t points_size);


#endif // GA_CROSSOVER_INTERNAL_H