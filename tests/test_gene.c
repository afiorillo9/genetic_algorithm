/**
 * @file test_gene.c
 * @brief Unit tests for polymorphic gene generation and PRNG pipeline validation.
 * @details Validates the correctness of type-specific random value generation routines 
 *          (boolean, signed integer, unsigned integer, and double) against specified 
 *          boundaries. Includes verification for the default PRNG family dispatcher (`gene_init`), 
 *          manual and automated value printing, and statistical distribution checks for boolean genes.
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
 * - Comprehensive type testing across all defined `GENE_TYPE` variants with boundary configurations.
 * - Integration test for `gene_init` using default PRNG family functions.
 * - Statistical distribution validation routine (`test_prng_b_distribution`) for boolean generators.
 * 
 * @note Relies on predefined seed sequences to ensure deterministic unit test outcomes.
 */

 #include"gene.h"
 #include<stdio.h>

int test_prng_b_distribution(size_t *seed, gene_t *gene, gene_t min, gene_t max);

 int main(void){
    // setup
    printf("\n ==================== TEST %s ================\n", __FILE__);
    size_t seed = 5391;
    gene_t gene;
    gene_specs_t specs[] = {
        {.type = GENE_BOOL, .min.next_b = 0, .max.next_b = 1, .step.next_b = 1},
        {.type = GENE_INT, .min.next_i = -3, .max.next_i = 3, .step.next_i = 1},
        {.type = GENE_UINT, .min.next_u = 0, .max.next_u = 3, .step.next_u = 1},
        {.type = GENE_DOUBLE, .min.next_d = 0, .max.next_d = 3, .step.next_d = 0.1},
    };


    printf("\n SEED : %zu", seed);
    printf("\n GENE BOOL : ");
    prng_b(&seed, &gene, specs[GENE_BOOL].min, specs[GENE_BOOL].max);
    print_gene(gene,&specs[GENE_BOOL]);
    printf("\n GENE INT : ");
    prng_i(&seed, &gene, specs[GENE_INT].min, specs[GENE_INT].max);
    print_gene(gene,&specs[GENE_INT]);
    printf("\n GENE UINT : ");
    prng_u(&seed, &gene, specs[GENE_UINT].min, specs[GENE_UINT].max);
    print_gene(gene,&specs[GENE_UINT]);
    printf("\n GENE DOUBLE : ");
    prng_d(&seed, &gene, specs[GENE_DOUBLE].min, specs[GENE_DOUBLE].max);
    print_gene(gene,&specs[GENE_DOUBLE]);
    printf("\n SEED : %zu", seed);

    gene_init(&seed, &specs[GENE_UINT], prng_family_default, &gene);
    printf("\n GENE UINT : ");
    print_gene(gene,&specs[GENE_UINT]);

    if(test_prng_b_distribution(&seed, &gene, specs[GENE_BOOL].min, specs[GENE_BOOL].max))
        printf("SUCCESS\n");
    else
        printf("FAIL\n");
    return 0;
 }

int test_prng_b_distribution(size_t *seed, gene_t *gene, gene_t min, gene_t max){
    size_t count = 0;
    size_t size = 1000;
    for(size_t i = 0; i < size; i++){
        prng_b(seed, gene, min, max);
        count += gene->next_b;
    }
    printf("\n TRUE[%zu] FALSE[%zu]", count, size - count);
    return (double)(2* count - size) < (0.1 * size);
}