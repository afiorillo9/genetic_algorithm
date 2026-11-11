#include"ga_mutation.h"
#include"ga_engine.h"
#include"ga_error.h"
#include"gene.h"
#include"prng.h"
#include<stdio.h>

#define X(id, type, prefix, format)                                                 \
    type prng_uniform_##prefix (size_t* seed, type min, type max){                  \
        gene_specs_t specs = {.min.next_##prefix = min, .max.next_##prefix = max};  \
        gene_t ret;                                                                 \
        prng_##prefix(seed, &ret, specs.min, specs.max);                            \
        return ret.next_##prefix;                                                   \
    }                                                                               \
    GENE_DEFINITION_PARAM
#undef X


// Uniform Random Reset (URR)
size_t mutation_URR(gene_t *ch, ch_config_t* config, rate_t mutation_rate, void* user_data)
{
    if (ch == NULL || config == NULL || user_data == NULL) 
        return 0;
    mutation_ctx_t *ctx = (mutation_ctx_t*)user_data;
    if(ctx == NULL){
        return 0;
    }
    prng_env_t *prng_env = ctx->prng_env;
    size_t mutation_count = 0;
    for (size_t i = 0; i < config->length; i++) {
        rate_t rate = prng_default_range_d(prng_env->seed, 0.0, 1.0);
        if (rate <= mutation_rate) {
            prng_f prng_type = prng_env->prng_factory(config->specs[i].type);
            if(prng_type == NULL){
                printf("ERROR on prng_type[%s - %d]", __FILE__, __LINE__);
                return 0;
            }
            prng_type(prng_env->seed, &ch[i], config->specs[i].min, config->specs[i].max);
            mutation_count++;
        }
    }
    
    return mutation_count;
}