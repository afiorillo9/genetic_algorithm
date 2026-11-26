# 🧬 Genetic Algorithm Framework in C

![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)
![Language: C](https://img.shields.io/badge/Language-C-lightgrey.svg)
![Compiler: GCC](https://img.shields.io/badge/Compiler-GCC-green.svg)
![Sanitizers: ASan + UBSan](https://img.shields.io/badge/Sanitizers-ASan%20%2B%20UBSan-orange.svg)

A lightweight, general-purpose **Genetic Algorithm engine** written in pure C.  
It supports **heterogeneous chromosomes** (mixed `bool`, `int`, `uint`, `double` genes), a composable pipeline architecture, and three ready-to-run examples: **0/1 Knapsack**, **Travelling Salesman Problem (TSP)**, and **Hyperparameter Optimization (HPO)** via polynomial regression.

---

## Table of Contents

- [🧬 Genetic Algorithm Framework in C](#-genetic-algorithm-framework-in-c)
  - [Table of Contents](#table-of-contents)
  - [Architecture](#architecture)
    - [Internal Data Model](#internal-data-model)
  - [Project Structure](#project-structure)
  - [Prerequisites \& Quick Start](#prerequisites--quick-start)
  - [API Walkthrough](#api-walkthrough)
  - [Gene Types](#gene-types)
  - [Available Operators](#available-operators)
    - [Initialisation](#initialisation)
    - [Crossover](#crossover)
    - [Mutation](#mutation)
    - [Parent Selection](#parent-selection)
    - [Survivor Selection](#survivor-selection)
    - [PRNG (SplitMix64)](#prng-splitmix64)
  - [Examples](#examples)
    - [Example 1 — 0/1 Knapsack](#example-1--01-knapsack)
    - [Example 2 — Travelling Salesman Problem](#example-2--travelling-salesman-problem)
    - [Example 3 — Heterogeneous Hyperparameter Optimization](#example-3--heterogeneous-hyperparameter-optimization)
      - [4-Phase Storytelling](#4-phase-storytelling)
  - [Build Targets](#build-targets)
  - [Testing](#testing)
  - [Code Coverage](#code-coverage)
  - [License](#license)

---

## Architecture

The engine is built around a **pluggable pipeline** concept: each generation executes a user-defined sequence of operators (parent selection → crossover → mutation → survivor selection → fitness evaluation), all bound through function pointers.

```mermaid
flowchart TD
    A([ga_create]) --> B([ga_init])
    B --> C{ga_run loop\nper generation}
    C --> D[Parent Selection\ntournament 2/3/4]
    D --> E[Crossover\nsingle-point · double-point · OX1 · …]
    E --> F[Mutation\nurr · inversion · permutation]
    F --> G[Survivor Selection\ntournament · random]
    G --> H[Fitness Evaluation\nuser callback]
    H --> I{converged or\nmax gens?}
    I -- no --> C
    I -- yes --> J([ga_destroy])
```

### Internal Data Model

```
ga_t
├── ga_methods_t        — callbacks: init, fitness, crossover, mutation, parent_sel, survivor_sel
├── ch_config_t         — chromosome length + gene_specs_t[] (type, min, max, step)
├── ga_population_t     — chromosomes[], new_gen[], fitness_scores[], new_fitness_scores[]
├── ga_history_t        — per-gen: max[], min[], mean[], std_dev[], mutation_count, best_fitness_index
├── ga_params_t         — mutation_rate, parent_selection_rate, parent_selection_indices[]
└── ga_seed_pool_t      — 6 independent SplitMix64 PRNG seeds (INIT, PARENT_SEL, CROSSOVER, …)
```

---

## Project Structure

```
genetic_algorithm/
├── include/                    # Public headers
│   ├── ga_engine.h             # Core engine API (ga_create, ga_init, ga_run, ga_destroy)
│   ├── chromosome.h            # Chromosome and population types
│   ├── gene.h                  # Gene types (GENE_BOOL / INT / UINT / DOUBLE)
│   ├── ga_crossover.h          # Crossover operators
│   ├── ga_mutation.h           # Mutation operators
│   ├── ga_parent_selection.h   # Parent selection strategies
│   ├── ga_survivor_selection.h # Survivor selection strategies
│   ├── ga_init.h               # Population initialisation helpers
│   ├── ga_error.h              # Error codes
│   └── prng.h                  # SplitMix64 PRNG
├── src/                        # Engine implementation
├── examples/
│   ├── knapsack/knapsack.c     # 0/1 Knapsack (24 items)
│   ├── tsp/tsp.c               # TSP (12 cities)
│   └── heterogeneous/
│       ├── heterogeneous.c     # HPO with 9 mixed-type genes
│       └── plot.py             # 4-phase storytelling visualisation
├── tests/                      # Unity-based unit tests
├── docs/images/                # README assets (safe from make clean)
└── Makefile
```

---

## Prerequisites & Quick Start

```bash
# Dependencies
sudo apt install gcc make lcov python3-matplotlib python3-numpy

# Clone & build everything
git clone <repo-url>
cd genetic_algorithm
make           # builds all examples and runs tests

# Run individual examples
make run-knapsack
make run-tsp
make run-heterogeneous
```

---

## API Walkthrough

A minimal end-to-end usage of the engine:

```c
#include "ga_engine.h"
#include "ga_crossover.h"
#include "ga_mutation.h"
#include "ga_parent_selection.h"
#include "ga_survivor_selection.h"
#include "ga_init.h"

// 1. Describe the chromosome: 4 boolean genes
gene_spec_t specs[] = { GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL };
ch_config_t ch_cfg  = { .length = 4, .gene_specs = specs };

// 2. Wire up callbacks
ga_methods_t methods = {
    .init             = init_random,
    .fitness          = my_fitness_fn,
    .crossover        = ga_crossover_single_point,
    .mutation         = ga_mutation_urr,
    .parent_selection = ga_parent_selection_tournament_3,
    .survivor_selection = ga_survivor_selection_tournament,
};

// 3. Create engine
ga_t *ga = ga_create(&ch_cfg, &methods, /*pop=*/100, /*history=*/50, seeds);

// 4. Set parameters
ga_params_t params = { .mutation_rate = 0.05, .parent_selection_rate = 0.5 };
ga_init(ga, &params, &my_problem);

// 5. Build & run the pipeline
ga_pipeline_t pipeline[] = {
    { ga_parent_selection,   &parent_ctx   },
    { ga_crossover,          &crossover_ctx },
    { ga_mutation,           &mutation_ctx  },
    { ga_survivor_selection, &survivor_ctx  },
    { ga_fitness,            &my_problem    },
};
ga_run(ga, pipeline, 5, /*generations=*/100, NULL);

// 6. Read best result
int best = ga->history->best_fitness_index[ga->history->current_gen - 1];
double score = ga->population->fitness_scores[best];

// 7. Cleanup
ga_destroy(ga);
```

---

## Gene Types

Genes are declared with an X-macro (`TYPE_DEFINITION_PARAM`) and accessed through a tagged union:

| Macro | C type | Union field | printf |
|---|---|---|---|
| `GENE_BOOL` | `bool` | `.val_b` | `%d` |
| `GENE_INT(min, max)` | `int64_t` | `.val_i` | `%ld` |
| `GENE_UINT(min, max)` | `uint64_t` | `.val_u` | `%lu` |
| `GENE_DOUBLE(min, max)` | `double` | `.val_d` | `%f` |

Defining a heterogeneous chromosome with 9 genes:

```c
gene_spec_t specs[] = {
    GENE_BOOL,                          // use_standardization
    GENE_BOOL,                          // use_momentum
    GENE_INT(-4, 0),                    // lr_exponent
    GENE_UINT(1, 6),                    // poly_degree
    GENE_UINT(2, 64),                   // batch_size
    GENE_UINT(10, 100),                 // epochs
    GENE_DOUBLE(0.1, 1.0),              // lr_mantissa
    GENE_DOUBLE(0.0, 0.1),              // l2_lambda
    GENE_DOUBLE(0.0, 0.999),            // momentum_beta
};
```

---

## Available Operators

### Initialisation
| Function | Description |
|---|---|
| `init_random` | Uniform random init for all gene types |
| `init_permutation` | Permutation init for TSP-style problems |

### Crossover
| Function | Description |
|---|---|
| `ga_crossover_single_point` | Classic single-point crossover |
| `ga_crossover_single_point_uniform_random` | Single-point with random cut per gene |
| `ga_crossover_double_point` | Two-point crossover |
| `ga_crossover_triple_point` | Three-point crossover |
| `ga_crossover_permutation` | Order Crossover OX1 (for TSP) |

### Mutation
| Function | Description |
|---|---|
| `ga_mutation_urr` | Uniform random reset — replaces gene with new random value |
| `ga_mutation_permutation` | Swap two random loci |
| `ga_mutation_inversion` | Invert a random sub-sequence |

### Parent Selection
| Function | Description |
|---|---|
| `ga_parent_selection_tournament_2` | Binary tournament |
| `ga_parent_selection_tournament_3` | Tournament of 3 |
| `ga_parent_selection_tournament_4` | Tournament of 4 |

### Survivor Selection
| Function | Description |
|---|---|
| `ga_survivor_selection_random` | Random replacement |
| `ga_survivor_selection_tournament` | Tournament replacement with elitism |

### PRNG (SplitMix64)
| Function | Description |
|---|---|
| `prng_range_uint64(s, lo, hi)` | Uniform integer in `[lo, hi)` |
| `prng_range_double(s, lo, hi)` | Uniform double in `[lo, hi)` |
| `prng_range_int64(s, lo, hi)` | Uniform signed integer |
| `prng_next_gaussian_std(s)` | Standard normal N(0,1) |
| `prng_gaussian_range(s, mu, sigma)` | Gaussian with given mean & std |

---

## Examples

### Example 1 — 0/1 Knapsack

**Problem:** Select items from a catalogue of **24 objects** (varying weights and values) to maximise total value without exceeding a capacity of **15 kg**.

**Chromosome encoding:** Binary vector of length 24 (`GENE_BOOL`). Each bit represents whether item `i` is packed.

**Configuration:**
```c
.crossover          = ga_crossover_single_point
.mutation           = ga_mutation_urr
.parent_selection   = ga_parent_selection_tournament_3
.survivor_selection = ga_survivor_selection_tournament
.population_size    = 500
.generations        = 10
.mutation_rate      = 0.01
.parent_selection_rate = 0.50
```

**Benchmark results (Intel i7, single thread):**

| Method | Best Value | Time |
|---|---|---|
| Brute Force (2²⁴ combos) | **50.00** (weight 15/15) | ~1 250 ms |
| Genetic Algorithm | **48–49** | **~7 ms** |

> [!TIP]
> The GA finds a near-optimal solution in **~180× less time** than exhaustive search, in just 10 generations.

```bash
make run-knapsack
```

<details>
<summary>Sample output</summary>

```
========================================
         GENETIC ALGORITHM INFO
========================================
Current Generation      : 10
History Capacity        : 10
Population Size         : 500
Chromosome Length       : 24
Mutation Rate           : 0.0100
Parent Selection Size   : 250
Total Mutations         : 656
----------------------------------------
FITNESS STATISTICS (Generation 10):
  Mean Fitness          : 44.2080
  Std. Deviation        : 7.9592
  Min Fitness           : -9.0000
  Max Fitness           : 49.0000
  Best Fitness Val   : 49.0000 (at individual index 27)
========================================

=== Knapsack results (object: 24, capacity: 15.0) ===
GA total time   : 9.65 ms (create + init + run + destroy)
GA run time     : 6.69 ms
Brute Force     : 1234.11 ms
Brute force val : 50.0000 (peso: 15.00 / 15.00)
```
</details>

---

### Example 2 — Travelling Salesman Problem

**Problem:** Find the shortest round-trip tour through **12 cities** using a precomputed symmetric distance matrix.

**Chromosome encoding:** Permutation of `uint64` indices of length 11 (city 0 is fixed as start). Uses `init_permutation` and the OX1 crossover (`ga_crossover_permutation`).

**Configuration:**
```c
.init               = init_permutation
.crossover          = ga_crossover_permutation   // OX1
.mutation           = ga_mutation_inversion
.population_size    = 200
.generations        = 50
.mutation_rate      = 0.15
.parent_selection_rate = 0.50
```

**Benchmark results:**

| Method | Best Tour Distance | Time |
|---|---|---|
| Brute Force (11! = 5 365 tours evaluated) | **123.00** | ~341 ms |
| Genetic Algorithm | **123.00** | **~8 ms** |

> [!TIP]
> The GA finds the **provably optimal tour** in under 8 ms — **~43× faster** than brute force.

```bash
make run-tsp
```

<details>
<summary>Sample output</summary>

```
========================================
         GENETIC ALGORITHM INFO
========================================
Current Generation      : 50
History Capacity        : 50
Population Size         : 200
Chromosome Length       : 11
Mutation Rate           : 0.1500
Parent Selection Size   : 100
Total Mutations         : 659
----------------------------------------
FITNESS STATISTICS (Generation 50):
  Mean Fitness          : -124.3400
  Std. Deviation        : 4.8667
  Min Fitness           : -156.0000
  Max Fitness           : -123.0000
  Best Fitness Val   : -123.0000 (at individual index 0)
========================================

=== TSP results (city: 12, chromosome length: 11) ===
GA total time : 8.78 ms (create + init + run + destroy)
GA run time     : 7.73 ms
Brute Force     : 341.23 ms (tour valutati: 5365)
Opt             : 123.0000
```
</details>

---

### Example 3 — Heterogeneous Hyperparameter Optimization

**Problem:** Automatically tune the hyperparameters of a **polynomial regression** model trained on noisy data sampled from a 5th-degree polynomial. Nine genes of four different types are co-evolved simultaneously.

**Chromosome (9 genes, 4 types):**

| # | Gene | Type | Range | Description |
|---|---|---|---|---|
| 0 | `use_standardization` | `GENE_BOOL` | {false, true} | Standardize features |
| 1 | `use_momentum` | `GENE_BOOL` | {false, true} | Enable SGD momentum |
| 2 | `lr_exponent` | `GENE_INT` | [-4, 0] | Learning rate exponent |
| 3 | `poly_degree` | `GENE_UINT` | [1, 6] | Polynomial degree |
| 4 | `batch_size` | `GENE_UINT` | [2, 64] | Mini-batch size |
| 5 | `epochs` | `GENE_UINT` | [10, 100] | Training epochs |
| 6 | `lr_mantissa` | `GENE_DOUBLE` | [0.1, 1.0] | lr = mantissa × 10^exponent |
| 7 | `l2_lambda` | `GENE_DOUBLE` | [0.0, 0.1] | L2 regularisation strength |
| 8 | `momentum_beta` | `GENE_DOUBLE` | [0.0, 0.999] | Momentum coefficient |

**Configuration:**
```c
.crossover             = ga_crossover_single_point_uniform_random
.mutation              = ga_mutation_urr
.population_size       = 500
.generations           = 100
.mutation_rate         = 0.22
.parent_selection_rate = 0.65
```

#### 4-Phase Storytelling

The example exports a snapshot of the best chromosome at **4 checkpoints** (generations 1, 4, 15, 100), showing how the discovered hyperparameters progressively improve the fitted polynomial:

| Phase | Generation | Poly Degree | Val MSE | Key change |
|---|---|---|---|---|
| Baseline | — | 1 (linear) | ~20.4 | No optimisation |
| Phase 1 | 1 | 3 | ~15.4 | Degree discovered early |
| Phase 2 | 4 | 2 | ~13.1 | Momentum enabled |
| Phase 3 | 15 | 3 | ~12.2 | LR tuned |
| Phase 4 | 100 | 6 | ~6.0 | Full convergence |

![HPO Storytelling — 4-phase evolution of polynomial regression fit](docs/images/hpo_storytelling.png)

> [!NOTE]
> Each panel shows the dataset (noisy samples), the best-fit polynomial at that generation, and the validation MSE in the legend.

```bash
make run-heterogeneous       # run the GA and export CSV phase snapshots
python3 examples/heterogeneous/plot.py   # generate docs/images/hpo_storytelling.png
```

<details>
<summary>Sample output — best configuration found</summary>

```
=== HPO Heterogeneous (genes: 9 [BOOL/INT/UINT/DOUBLE]) ===
GA tempo totale : 13529 ms (create + init + run + destroy)
GA solo run     : 13526 ms (fitness score: 82601)

--- Baseline no opt ---
  [BOOL]   use_standardization : false
  [BOOL]   use_momentum        : false
  [INT]    lr_exponent         : -2
  [UINT]   poly_degree         : 1
  [UINT]   batch_size          : 16
  [UINT]   epochs              : 40
  [DOUBLE] lr_mantissa         : 0.5000  (eff. lr = 0.005)
  [DOUBLE] l2_lambda           : 0.0000
  [DOUBLE] momentum_beta       : 0.0000
  -> Train MSE                 : 13.284106
  -> Validation MSE            : 10.740802

--- Best configuration GA ---
  [BOOL]   use_standardization : false
  [BOOL]   use_momentum        : true
  [INT]    lr_exponent         : -2
  [UINT]   poly_degree         : 2
  [UINT]   batch_size          : 6
  [UINT]   epochs              : 20
  [DOUBLE] lr_mantissa         : 0.1886  (eff. lr = 0.00188579)
  [DOUBLE] l2_lambda           : 0.0059
  [DOUBLE] momentum_beta       : 0.9489
  -> Train MSE                 : 4.315289
  -> Validation MSE            : 3.562074
```
</details>

---

## Build Targets

| Target | Description |
|---|---|
| `make` | Build all examples + run tests |
| `make knapsack` | Compile the Knapsack example |
| `make run-knapsack` | Compile & run the Knapsack example |
| `make tsp` | Compile the TSP example |
| `make run-tsp` | Compile & run the TSP example |
| `make heterogeneous` | Compile the HPO example |
| `make run-heterogeneous` | Compile & run the HPO example |
| `make test` | Build & run Unity unit tests |
| `make coverage` | Run tests with lcov and generate HTML report |
| `make format` | Auto-format all C sources with `clang-format` |
| `make clean` | Remove build artefacts (binaries, objects, CSVs, PNGs) |

---

## Testing

The test suite uses the [Unity](https://github.com/ThrowTheSwitch/Unity) framework (included as a submodule):

```bash
make test
```

Tests cover the PRNG, gene operations, crossover operators, mutation operators, parent selection, and engine lifecycle.

---

## Code Coverage

```bash
make coverage
# Opens coverage report at coverage/index.html
```

The build is instrumented with `-fsanitize=address -fsanitize=undefined` on every compilation, catching memory errors and undefined behaviour at runtime.

---

## License

This project is licensed under the **GNU General Public License v3.0**.  
See [LICENSE](LICENSE) for details.
