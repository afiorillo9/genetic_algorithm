# Genetic Algorithm Framework in C

![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)
![Language: C](https://img.shields.io/badge/Language-C-lightgrey.svg)
![Compiler: GCC](https://img.shields.io/badge/Compiler-GCC-green.svg)
![Sanitizers: ASan + UBSan](https://img.shields.io/badge/Sanitizers-ASan%20%2B%20UBSan-orange.svg)

A modular genetic algorithm engine written in C, built around **heterogeneous chromosomes**: a single chromosome can mix `bool`, `int64_t`, `uint64_t` and `double` genes, each with its own bounds. Evolutionary operators are plugged in through function pointers and executed as a configurable per-generation pipeline.

## Motivation

The project has two aims:

1. **Engineering exercise.** Design and implement an evolutionary engine in C with attention to memory safety, testability and a small, explicit API.
2. **One engine, increasing structural complexity.** Show that the same core can move from a classic binary genetic algorithm to **Linear Genetic Programming (LGP)** without changes to the engine itself. The bridge is the heterogeneous chromosome: because each gene carries its own type, a chromosome can hold real-valued constants and integer-coded instructions side by side, which is what an LGP program requires.

The four included examples are ordered to follow this progression.

| # | Example | Gene types | What it exercises |
|---|---|---|---|
| 1 | [0/1 Knapsack](#example-1--01-knapsack) | `bool` | Binary encoding; comparison with exhaustive search |
| 2 | [Travelling Salesman Problem](#example-2--travelling-salesman-problem-tsp) | `uint64_t` | Permutation encoding, OX1 crossover; comparison with branch-and-bound |
| 3 | [Hyperparameter optimization](#example-3--heterogeneous-hyperparameter-optimization-hpo) | `bool`, `int64_t`, `uint64_t`, `double` | All four gene types in one chromosome |
| 4 | [Linear Genetic Programming](#example-4--linear-genetic-programming-lgp-symbolic-regression) | `uint64_t`, `double` | Instruction genes and constants in one chromosome; strong gene interdependence (epistasis) |

## Table of Contents

- [Features](#features)
- [Architecture](#architecture)
- [Project Structure](#project-structure)
- [Prerequisites and Quick Start](#prerequisites-and-quick-start)
- [API Walkthrough](#api-walkthrough)
- [Gene Types](#gene-types)
- [Available Operators](#available-operators)
- [Examples](#examples)
- [Build Targets](#build-targets)
- [Testing and Code Coverage](#testing-and-code-coverage)
- [Scope and Limitations](#scope-and-limitations)
- [License](#license)
- [References](#references)

---

## Features

- **Heterogeneous chromosomes:** `bool`, `int64_t`, `uint64_t` and `double` genes in the same chromosome, described by per-gene specifications.
- **Composable pipeline:** parent selection, crossover, mutation, survivor selection and fitness evaluation are assembled as an array of stages and passed to `ga_run`.
- **Pluggable operators:** initialization, selection, crossover and mutation are interchangeable callbacks.
- **Permutation support:** dedicated initialization, mutation and Order Crossover (OX1) for ordering problems.
- **Run history:** per-generation maximum, minimum, mean and standard deviation of fitness, plus mutation counts.
- **Independent PRNG streams:** six separate SplitMix64 seeds (initialization, parent selection, crossover, mutation, survivor selection, run).
- **Single contiguous population arena** with double buffering, and an injectable allocator.
- **Development tooling:** Unity unit tests, AddressSanitizer and UndefinedBehaviorSanitizer builds, `lcov` coverage, `clang-tidy` and `clang-format` targets, Doxygen configuration.

## Architecture

Each generation executes the sequence of stages supplied to `ga_run`. The default workflow is parent selection, crossover, mutation, survivor selection and fitness evaluation. The pipeline separates execution flow from the operators: the functions and context data bound to each stage determine its behavior.

```mermaid
flowchart TD
    A([ga_create]) --> B([ga_init])
    B --> C{ga_run loop<br/>per generation}
    C --> D[Parent selection<br/>tournament 2 / 3 / 4]
    D --> E[Crossover<br/>single / double / triple point, OX1]
    E --> F[Mutation<br/>uniform reset / swap / inversion]
    F --> G[Survivor selection<br/>tournament / random]
    G --> H[Fitness evaluation<br/>user callback]
    H --> I{Max generations<br/>reached?}
    I -- no --> C
    I -- yes --> J([Read results, ga_destroy])
```

### Internal Data Model

```text
ga_t
├── ga_methods_t        — callbacks: init, fitness, crossover, mutation, parent_selection, survivor_selection
├── ch_config_t         — chromosome length + gene_specs_t[] (type, min, max, step)
├── ga_population_t     — contiguous arena: chromosomes[], new_gen[], fitness_scores[], new_fitness_scores[]
├── ga_history_t        — per-gen: max[], min[], mean[], std_dev[], mutation_count, best_fitness_index
├── ga_params_t         — mutation_rate, parent_selection_rate, parent_selection_size, parent_selection_indices[]
└── ga_seed_pool_t      — 6 independent SplitMix64 PRNG seeds (INIT, PARENT_SELECTION, CROSSOVER, MUTATION, SURVIVOR_SELECTION, RUN)
```

## Project Structure

<details>
<summary>Expand tree project view</summary>

```text
genetic_algorithm/
├── include/                    # Public headers and internal white-box headers
│   ├── ga_engine.h             # Core engine API (ga_create, ga_init, ga_run, ga_destroy)
│   ├── chromosome.h            # Chromosome configuration (ch_config_t)
│   ├── gene.h                  # Polymorphic genes (GENE_BOOL / INT / UINT / DOUBLE)
│   ├── ga_crossover.h          # Crossover operators
│   ├── ga_mutation.h           # Mutation operators
│   ├── ga_parent_selection.h   # Parent selection strategies
│   ├── ga_survivor_selection.h # Survivor selection strategies
│   ├── ga_init.h               # Population initialization helpers
│   ├── ga_utility.h            # Injectable thread-local allocator and helpers
│   ├── ga_error.h              # X-Macro error codes (ga_status_t)
│   ├── prng.h                  # SplitMix64 PRNG
│   └── internals/              # Internal headers exposed for unit testing
├── src/                        # Engine implementation
├── examples/
│   ├── knapsack/               # 0/1 Knapsack (24 items) + output/
│   ├── tsp/                    # TSP (12 cities) + output/ (DOT and PNG tour plots)
│   ├── heterogeneous/          # HPO (9 mixed-type genes) + output/ (CSVs, plot.py, PNG)
│   └── genetic_programming/    # LGP symbolic regression + output/ (DAT, plot.sh, PNG, spotlight.md)
├── tests/                      # Unity-based unit tests
├── docs/                       # Doxygen pages and generated HTML documentation
├── Doxyfile                    # Doxygen configuration
└── Makefile
```
</details>


## Prerequisites and Quick Start

The core build and test workflow requires GCC, Make and `lcov`. The remaining tools are only used by the example visualization scripts.

```bash
# Core build and test dependencies (Debian/Ubuntu)
sudo apt install gcc make lcov

# Optional visualization dependencies
sudo apt install graphviz gnuplot python3-matplotlib python3-numpy

# Clone the repository (replace <repo-url> with the repository URL)
git clone <repo-url>
cd genetic_algorithm

# Build the engine and run the unit tests
make test

# Run the examples
make run-knapsack
make run-tsp
make run-heterogeneous
make run-gp
```

Each example writes its results under `examples/<name>/output/`.

## API Walkthrough

The following fragment shows the main steps to configure and run the engine. It is a structural example, not a standalone program: problem-specific callbacks and context structures (`my_fitness_fn`, `my_problem`, `parent_ctx`, and so on) are defined by the application. See the headers and the example applications for exact signatures.

```c
#include "ga_engine.h"
#include "ga_crossover.h"
#include "ga_mutation.h"
#include "ga_parent_selection.h"
#include "ga_survivor_selection.h"
#include "ga_init.h"

/* 1. Describe the chromosome: four boolean genes. */
gene_specs_t specs[] = { GENE_BOOL, GENE_BOOL, GENE_BOOL, GENE_BOOL };
ch_config_t ch_cfg = { .length = 4, .specs = specs };

/* 2. Configure operator callbacks. */
ga_methods_t methods = {
    .init               = init_random,
    .fitness            = my_fitness_fn,
    .crossover          = ga_crossover_single_point,
    .mutation           = ga_mutation_urr,
    .parent_selection   = ga_parent_selection_tournament_3,
    .survivor_selection = ga_survivor_selection_tournament,
};

/* 3. Configure parameters and PRNG seeds. */
ga_params_t params = { .mutation_rate = 0.05, .parent_selection_rate = 0.5 };
ga_seed_t seeds[GA_SEED_COUNT] = { 1, 2, 3, 4, 5, 6 };
ga_seed_pool_t seed_pool = { .capacity = GA_SEED_COUNT, .seeds = seeds };

/* 4. Create and initialize the engine (check the returned status in application code). */
ga_t *ga = NULL;
ga_create(/* population_size */ 100, &methods, &ch_cfg, &params, &seed_pool, &ga);

ga_init_ctx_t init_ctx = {
    .seed_ptr  = &ga->seed_pool.seeds[GA_SEED_INIT],
    .user_data = &my_problem
};
ga_init(ga, &init_ctx);

/* 5. Build and run the pipeline for 100 generations. */
ga_pipeline_t pipeline[] = {
    { ga_parent_selection,   &parent_ctx },
    { ga_crossover,          &crossover_ctx },
    { ga_mutation,           &mutation_ctx },
    { ga_survivor_selection, &survivor_ctx },
    { ga_fitness,            &my_problem },
};
ga_run(ga, pipeline, 5, /* generations */ 100, NULL);

/* 6. Read the best result and release resources. */
size_t best  = ga->history.best_fitness_index;
double score = ga->pop.fitness_scores[best];

ga_destroy(ga);
```

## Gene Types

Genes are declared through an X-Macro (`PRNG_TYPE_DEFINITION_PARAM`) and accessed through the `gene_t` tagged union and `gene_specs_t` descriptors.

| Macro | C type | Union field | `printf` format |
|---|---|---|---|
| `GENE_BOOL` | `bool` | `.val_b` | `%d` (after conversion to `int`) |
| `GENE_INT(min, max)` | `int64_t` | `.val_i64` | `%ld` |
| `GENE_UINT(min, max)` | `uint64_t` | `.val_u64` | `%lu` |
| `GENE_DOUBLE(min, max)` | `double` | `.val_d` | `%f` |


A heterogeneous chromosome with nine genes of mixed type (the one used in the HPO example):

```c
gene_specs_t specs[] = {
    GENE_BOOL,                // use_standardization
    GENE_BOOL,                // use_momentum
    GENE_INT(-6, 0),          // lr_exponent
    GENE_UINT(1, 6),          // poly_degree
    GENE_UINT(4, 32),         // batch_size
    GENE_UINT(5, 180),        // epochs
    GENE_DOUBLE(0.1, 0.99),   // lr_mantissa
    GENE_DOUBLE(0.0, 2.0),    // l2_lambda
    GENE_DOUBLE(0.1, 0.95),   // momentum_beta
};
```

## Available Operators

<details>
<summary>Expand the built-in operators and PRNG primitives</summary>

### Initialization (`ga_init.h`)

| Function | Description |
|---|---|
| `init_random` | Uniform random initialization across all gene types |
| `init_permutation` | Fisher–Yates permutation initialization for ordering and TSP problems |

### Crossover (`ga_crossover.h`)

| Function | Description |
|---|---|
| `ga_crossover_single_point` | Deterministic midpoint single-point crossover |
| `ga_crossover_single_point_uniform_random` | Single-point crossover with a uniformly sampled cut index |
| `ga_crossover_double_point` | Deterministic two-point crossover (`length/3`, `2·length/3`) |
| `ga_crossover_triple_point` | Deterministic three-point crossover (`length/4`, `2·length/4`, `3·length/4`) |
| `ga_crossover_permutation` | Order Crossover (OX1), preserving permutation invariants |

### Mutation (`ga_mutation.h`)

| Function | Description |
|---|---|
| `ga_mutation_urr` | Uniform random resetting: re-samples selected alleles within their bounds |
| `ga_mutation_permutation` | Swap mutation between random loci |
| `ga_mutation_inversion` | Reverses a subsequence between two random indices |

### Parent Selection (`ga_parent_selection.h`)

| Function | Description |
|---|---|
| `ga_parent_selection_tournament_2` | Two-way tournament without replacement |
| `ga_parent_selection_tournament_3` | Three-way tournament without replacement |
| `ga_parent_selection_tournament_4` | Four-way tournament without replacement |

### Survivor Selection (`ga_survivor_selection.h`)

| Function | Description |
|---|---|
| `ga_survivor_selection_random` | Uniform random survivor fill with elitism |
| `ga_survivor_selection_tournament` | Three-way tournament survivor fill with elitism |

### PRNG (`prng.h`, SplitMix64)

| Function | Description |
|---|---|
| `prng_range_u64(s, min, max)` | Uniform `uint64_t` in `[min, max]` |
| `prng_range_i64(s, min, max)` | Uniform `int64_t` in `[min, max]` |
| `prng_range_d(s, min, max)` | Uniform `double` in `[min, max]` |
| `prng_next_gaussian_std(s)` | Standard normal `N(0, 1)` via Box–Muller |
| `prng_gaussian_range(s, min, max)` | Two-sigma clipped Gaussian in `[min, max]` |

</details>

---

## Examples

The results below describe the included example runs. They are not general claims about the performance of genetic algorithms. Timings are wall-clock measurements of a single run and should be read as indicative only.

### Example 1 — 0/1 Knapsack

**Problem:** select items from a catalogue of 24 objects with different weights and values, maximizing total value without exceeding a capacity of 15.0 kg.
**Encoding:** binary vector of length 24 (`GENE_BOOL`).

| Method | Best value | Weight |
|---|---|---|
| Exhaustive search (2²⁴ = 16,777,216 states) | 50.00 | 15.00 / 15.00 |
| Genetic algorithm (population 500, 10 generations) | 50.00 | 15.00 / 15.00 |

The genetic algorithm reaches the same objective value as the exhaustive-search reference. The two methods return different item selections with equal value, so the optimum is not unique for this instance.

```bash
make run-knapsack
```

<details>
<summary>Sample output (<code>examples/knapsack/output/knapsack.out</code>)</summary>

```text
========================================
         GENETIC ALGORITHM INFO
========================================
Current Generation    : 10
Population Size      : 500
Chromosome Length    : 24
Mutation Rate        : 0.0100
Parent Selection Size: 250
Total Mutations      : 595
----------------------------------------
FITNESS STATISTICS (Generation 10):
  Mean Fitness       : 42.8680
  Std. Deviation     : 9.2279
  Min Fitness        : -29.0000
  Max Fitness        : 50.0000
  Best Fitness Val   : 50.0000 (at individual index 4)
========================================

  GA value         : 50.0000  (Selected items: 0 1 9 12 16 17 20)
  BF value         : 50.0000  (Selected items: 1 2 4 9 12 17)
  GA / BF          : 100.00 %
```

</details>

---

### Example 2 — Travelling Salesman Problem (TSP)

**Problem:** find the shortest round-trip tour through 12 cities using a precomputed symmetric distance matrix.
**Encoding:** permutation of 11 `GENE_UINT` city indices, with city `0` fixed as the start. Operators: `init_permutation`, Order Crossover (`ga_crossover_permutation`) and `ga_mutation_inversion`.

| Method | Best tour distance |
|---|---|
| Brute Force  | 123.00 |
| Genetic algorithm (population 200, 100 generations) | 123.00 (gap +0.00%) |

Branch-and-bound is an exact method, so 123.00 is the optimal distance for this instance, and the genetic algorithm reaches it. The two tours differ in city order but have the same length.

![TSP: GA and reference tour comparison](examples/tsp/output/tsp_solution.png)

| GA tour (123.00) | BF tour (123.00) |

```bash
make run-tsp
./examples/tsp/output/plot.sh   # render Graphviz .dot tours to PNG
```

<details>
<summary>Sample output (<code>examples/tsp/output/tsp.out</code>)</summary>

```text
  GA BEST INDIVIDUAL
  Tour     : 0 -> 1 -> 2 -> 3 -> 4 -> 5 -> 11 -> 8 -> 7 -> 10 -> 9 -> 6 -> 0
  Total distance   : 123.0000

  BRUTE FORCE BEST
  Tour     : 0 -> 1 -> 2 -> 3 -> 4 -> 5 -> 7 -> 8 -> 11 -> 10 -> 9 -> 6 -> 0
  Total distance   : 123.0000  (5365 tours evaluated)

  GA gap vs BF     : +0.00 %
```

</details>

---

### Example 3 — Heterogeneous Hyperparameter Optimization (HPO)

**Problem:** optimize nine hyperparameters, covering all four gene types, to train a polynomial regression model on noisy data sampled from a fifth-degree polynomial.

| # | Gene | Type | Range | Description |
|---|---|---|---|---|
| 0 | `use_standardization` | `GENE_BOOL` | `{false, true}` | Standardize features |
| 1 | `use_momentum` | `GENE_BOOL` | `{false, true}` | Enable SGD momentum |
| 2 | `lr_exponent` | `GENE_INT` | `[-6, 0]` | Learning-rate exponent |
| 3 | `poly_degree` | `GENE_UINT` | `[1, 6]` | Polynomial degree |
| 4 | `batch_size` | `GENE_UINT` | `[4, 32]` | Mini-batch size |
| 5 | `epochs` | `GENE_UINT` | `[5, 180]` | Training epochs |
| 6 | `lr_mantissa` | `GENE_DOUBLE` | `[0.1, 0.99]` | Mantissa of the learning rate |
| 7 | `l2_lambda` | `GENE_DOUBLE` | `[0.0, 2.0]` | L2 regularization strength |
| 8 | `momentum_beta` | `GENE_DOUBLE` | `[0.1, 0.95]` | Momentum coefficient |

The effective learning rate is

$$\text{lr} = \text{mantissa} \times 10^{\text{exponent}}$$

#### Evolution across four checkpoints

The table reports the best chromosome at generations 1, 20, 60 and 180, together with the baseline configuration.

| Checkpoint | Generation | Polynomial degree | Train MSE | Validation MSE | Observation |
|---|---|---|---|---|---|
| Baseline | — | 1 | 27.534 | 16.987 | Initial configuration |
| Phase 1 | 1 | 1 | 27.263 | 17.188 | Standardization enabled |
| Phase 2 | 20 | 6 | 7.763 | 4.890 | Higher-degree polynomial and momentum |
| Phase 3 | 60 | 6 | 4.584 | 2.338 | Regularization and learning rate adjusted |
| Phase 4 | 180 | 5 | 2.944 | 0.817 | Degree matching the data-generating polynomial |

![HPO: polynomial regression fit across four checkpoints](examples/heterogeneous/output/hpo_storytelling.png)

```bash
make run-heterogeneous                          # run the GA and export CSV checkpoints
python3 examples/heterogeneous/output/plot.py   # generate hpo_storytelling.png
```

<details>
<summary>Selected output (<code>examples/heterogeneous/output/heterogeneous.out</code>)</summary>

```text
--- Baseline no opt ---
  [BOOL]   use_standardization : false  |  [BOOL] use_momentum : false
  [UINT]   poly_degree         : 1      |  [DOUBLE] eff. lr     : 0.005
  -> Train MSE : 27.534431  |  Validation MSE : 16.986947

--- Phase 4 (Generations 180) ---
  [BOOL]   use_standardization : true
  [BOOL]   use_momentum        : true
  [INT]    lr_exponent         : -1
  [UINT]   poly_degree         : 5
  [UINT]   batch_size          : 16
  [UINT]   epochs              : 119
  [DOUBLE] lr_mantissa         : 0.9375 (eff. lr = 0.0937517)
  [DOUBLE] l2_lambda           : 0.0058
  [DOUBLE] momentum_beta       : 0.8898
  -> Train MSE                 : 2.944262
  -> Validation MSE            : 0.817306
```

</details>

---

### Example 4 — Linear Genetic Programming (LGP) Symbolic Regression

**Problem:** evolve a linear register-machine program that approximates the damped oscillation

$$f_{\text{target}}(x) = 10 \cdot \sin(x) \cdot e^{-0.5x}, \qquad x \in [0, 4\pi]$$

This example is the most demanding test of the heterogeneous chromosome: the meaning of each instruction gene depends on the others, so the genes are strongly interdependent. It uses only the engine's generic operators, with no LGP-specific crossover or mutation: `init_random`, three-way tournament parent selection, `ga_crossover_single_point`, `ga_mutation_urr` (mutation rate 0.015), three-way tournament survivor selection, parent selection rate 0.5.

**Chromosome encoding (86 genes):**

- 6 `GENE_DOUBLE` constants, each in `[-20, 20]`, loaded into `r[1]` to `r[6]`.
- 20 instructions of 4 `GENE_UINT` genes each, `[opcode, dest, src1, src2]`, executed in order on 11 registers:
  - `r[0]`: input `x`;
  - `r[1..6]`: constants (read-only);
  - `r[7..10]`: temporary registers, reset to 0 before each evaluation. The program output is `r[7]`.
- Instruction set: `{ADD, SUB, MUL, DIV, SIN, COS, EXP, LOG, POW, SQRT}`. Unary operations (`SIN`, `COS`, `EXP`, `LOG`, `SQRT`) ignore `src2`.

The gene bounds make every individual a valid program: `opcode` is in `[0, 9]`, `dest` in `[7, 10]` (only temporaries can be written) and `src1`, `src2` in `[0, 10]` (any register can be read). Operations are protected so that every program is numerically defined: `DIV` returns 0 for a zero divisor, `LOG` and `POW` return 0 for a non-positive first argument, `SQRT` returns 0 for a negative one, `EXP` clamps its argument at 50, and any non-finite result is replaced by 0.

Fitness is `1 / (1 + RMSE)`, computed over 150 equally spaced samples of `x` in `[0, 4π]`.

![LGP symbolic regression: evolved curve and target function](examples/genetic_programming/output/gp_results_2000.png)

![LGP symbolic regression: evolved curve and target function](examples/genetic_programming/output/gp_results.png)

In the included run (population 5,000, 5,000 generations) the best individual reaches fitness `0.95540966`, with RMSE `0.04667143` over the 150 sample points. These values reflect the precision of the printed output.

#### Evolved expression

The repository includes an algebraic analysis of the evolved program in [`spotlight.md`](examples/genetic_programming/output/spotlight.md). The reduced expression reported there is


$$
f_{\text{LGP}}(x) = 10.0004 \cdot \frac{\sin(x)}{\sqrt{\cos(e^{-7.8638}) \cdot e^x} + K \cdot \sqrt{\cos(e^{-7.8638}) \cdot e^x}}
$$

where

$$
K = \left(e^{-10.2311}\right)^{(\cos(e^{-7.8638}))^{7.8129}} \approx 3.603 \times 10^{-5}.
$$

By applying algebraic simplification:

1. **Unit synthesis:** $\cos(e^{-7.8638}) \approx \cos(0.00038) \approx 1$, so the term under the radical reduces to $e^x$.

2. **Fractional exponent identity:** Lacking the constant $-0.5$ in its initial register bank, the evolution discovered the identity
   $$
   \frac{1}{\sqrt{e^x}} = e^{-0.5x}
   $$
   and placed the radical in the denominator.

3. **Self-calibrating amplitude:** The small additive term $K \approx 3.6 \times 10^{-5}$ in the denominator compensates for the numerator constant ($10.0004$), yielding:

$$
f_{\text{LGP}}(x) \approx \frac{10.0004}{1.000036} \cdot \sin(x) \cdot e^{-0.5x} \approx 10.00004 \cdot \sin(x) \cdot e^{-0.5x}
$$


```bash
make run-gp                                      # run LGP and export the .dat file
./examples/genetic_programming/output/plot.sh    # render the gnuplot comparison PNG
```

<details>
<summary>Selected output (<code>examples/genetic_programming/output/gp.out</code>)</summary>

```text
========================================
         GENETIC ALGORITHM INFO
========================================
Current Generation    : 1000
Population Size      : 5000
Chromosome Length    : 86
Mutation Rate        : 0.0150
Parent Selection Size: 2500
Total Mutations      : 3227264
----------------------------------------
FITNESS STATISTICS (Generation 1000):
  Mean Fitness       : 0.8456
  Std. Deviation     : 0.3007
  Max Fitness        : 1.0000
  Best Fitness Val   : 1.0000 (at individual index 0)
========================================

Comparison exported to 'examples/genetic_programming/output/gp_results_20261207_191338.dat' (150 samples)
  -> Final RMSE: 0.000000
  -> Final MAE : 0.000000
```

</details>

---

## Build Targets

| Target | Description |
|---|---|
| `make` | Build the core library / main target |
| `make knapsack` / `make run-knapsack` | Compile / run the 0/1 Knapsack example |
| `make tsp` / `make run-tsp` | Compile / run the TSP example |
| `make heterogeneous` / `make run-heterogeneous` | Compile / run the HPO example |
| `make gp` / `make run-gp` | Compile / run the Linear Genetic Programming example |
| `make test` | Build and run the Unity unit tests |
| `make coverage` | Run the tests with `lcov` and generate the HTML coverage report |
| `make tidy` | Run `clang-tidy` static analysis |
| `make format` | Format C sources with `clang-format` (Google style) |
| `make clean` | Remove build artifacts |

## Testing and Code Coverage

The test suite uses the [Unity](https://github.com/ThrowTheSwitch/Unity) framework, included under `tests/unity/`. It covers the PRNG, gene operations, crossover, mutation, parent selection, survivor selection, utilities and allocator, error handling, and the engine lifecycle.

```bash
make test
make coverage   # generates coverage_report/html/index.html
```

Compilation targets use AddressSanitizer and UndefinedBehaviorSanitizer (`-fsanitize=address -fsanitize=undefined`) to help detect memory errors and undefined behavior at runtime.

## Scope and Limitations

- Results come from single runs of the included configurations. No multi-seed statistical analysis is reported.
- Timings are indicative, from a single run on one machine.
- The Knapsack and TSP instances are small enough to be solved exactly, which is what makes the reference comparison possible. The engine has not been benchmarked against other libraries or on large instances.
- In the LGP example, fitness and the reported RMSE and MAE use the same 150 sample points; no held-out set is used.
- The LGP example covers one target function. It demonstrates that the heterogeneous chromosome can represent and evolve programs, not general symbolic-regression performance.

## License

This project is licensed under the **GNU General Public License v3.0**. See [`LICENSE`](LICENSE) for details.

## References

Resources consulted during development, listed to identify the material used rather than to imply a broader literature review.

- **[1] GeeksforGeeks**, "Genetic Algorithms," Feb. 10, 2026. [Online]. Available: https://www.geeksforgeeks.org/dsa/genetic-algorithms/. Core GA workflow, selection, crossover and mutation operators.
- **[2] Wikipedia contributors**, "Genetic algorithm," *Wikipedia, The Free Encyclopedia*. [Online]. Available: https://en.wikipedia.org/wiki/Genetic_algorithm. Genetic algorithm concepts and chromosome encoding.
- **[3] Wikipedia contributors**, "Tournament selection," *Wikipedia, The Free Encyclopedia*. [Online]. Available: https://en.wikipedia.org/wiki/Tournament_selection. k-tournament selection.
- **[4] Wikipedia contributors**, "Crossover (evolutionary algorithm)," *Wikipedia, The Free Encyclopedia*. [Online]. Available: https://en.wikipedia.org/wiki/Crossover_(evolutionary_algorithm). Single-point, uniform and Order Crossover (OX1).
- **[5] Wikipedia contributors**, "Mutation (evolutionary algorithm)," *Wikipedia, The Free Encyclopedia*. [Online]. Available: https://en.wikipedia.org/wiki/Mutation_(evolutionary_algorithm). Uniform random reset and permutation mutation.
- **[6] Wikipedia contributors**, "Fisher–Yates shuffle," *Wikipedia, The Free Encyclopedia*. [Online]. Available: https://en.wikipedia.org/wiki/Fisher%E2%80%93Yates_shuffle. Unbiased in-place shuffling.
- **[7] Wikipedia contributors**, "Box–Muller transform," *Wikipedia, The Free Encyclopedia*. [Online]. Available: https://en.wikipedia.org/wiki/Box%E2%80%93Muller_transform. Standard normal sampling in `prng_next_gaussian_std`.
- **[8] Sebastiano Vigna**, "SplitMix64 C Reference Implementation," Rosetta Code. [Online]. Available: https://rosettacode.org/wiki/Pseudo-random_numbers/Splitmix64. Reference for `prng_split_mix_64`.
- **[9] Software Engineering Institute (SEI)**, "SEI CERT C Coding Standard," Carnegie Mellon University. [Online]. Available: https://cmu-sei.github.io/secure-coding-standards/sei-cert-c-coding-standard/. Secure C coding rules relevant to the `clang-tidy` workflow.
