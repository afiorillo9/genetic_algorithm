# Genetic Algorithm Framework (C)

A modular and agnostic **C** framework for building and running **Genetic Algorithms (GA)**[cite: 2]. Designed around a callback-driven architecture, contiguous memory buffers, and explicit PRNG context/seed management, it lets you compose custom evolutionary pipelines, polymorphic chromosomes, and interchangeable selection and recombination operators[cite: 1, 2, 7, 8].

> **Author:** Angelo Fiorillo (`angelofiorillo@hotmail.com`)  
> **License:** GPLv3[cite: 1, 2]

---

## Key Features

* **Agnostic & Modular Engine:** Orchestrates evolution through a configurable step pipeline (`ga_step_f`) and operator callback tables (`ga_methods_t`) covering initialization, fitness evaluation, crossover, mutation, parent selection, and survivor selection[cite: 2].
* **X-Macro Polymorphic Genes:** Native support for primitive types (`bool`, `int64_t`, `uint64_t`, `double`) via a unified `gene_t` union, helper configuration macros (`GENE_BOOL`, `GENE_INT`, `GENE_UINT`, `GENE_DOUBLE`), and range constraints (`min`, `max`, `step`)[cite: 7, 8].
* **Reproducible PRNG Subsystem (SplitMix64):** SplitMix64-based pseudo-random generation with dedicated per-stage seed slots (`ga_seed_pool_t`, `ga_seed_type_t`), bounded-range helpers, and Gaussian distribution generators[cite: 2, 8].
* **Built-in Evolutionary Operators:**
  * **Initialization:** Type/bound-aware random initialization (`init_random`) and permutation initialization (`init_permutation`)[cite: 3].
  * **Crossover:** Single-point (midpoint and uniform-random), double-point, triple-point, and permutation crossover[cite: 1].
  * **Mutation:** Uniform Random Resetting (`ga_mutation_urr`), permutation mutation (`ga_mutation_permutation`), and inversion mutation (`ga_mutation_inversion`)[cite: 4].
  * **Parent Selection:** Tournament selection without replacement (`k = 2, 3, 4`) backed by Fisher-Yates index shuffling[cite: 5].
  * **Survivor Selection:** Random selection (`ga_survivor_selection_random`) and tournament selection (`ga_survivor_selection_tournament`)[cite: 6].
* **Memory-Efficient Generations & History Tracking:** Uses contiguous population and offspring buffers with pointer swapping across generations, while tracking per-generation statistics (`min`, `max`, `mean`, `std_dev`, `mutation_count`, `best_fitness_index`)[cite: 2].
* **Sanitizers, Unit Tests & Code Coverage:** Built with AddressSanitizer and UndefinedBehaviorSanitizer (`-fsanitize=address,undefined`), integrated **Unity** unit tests, and HTML code coverage reporting via `lcov` / `genhtml`.

---

## Project Structure

* `include/` — Public headers for the core engine and evolutionary operators (`ga_engine.h`, `gene.h`, `prng.h`, `ga_init.h`, `ga_crossover.h`, `ga_mutation.h`, `ga_parent_selection.h`, `ga_survivor_selection.h`, `ga_error.h`)[cite: 1, 2, 3, 4, 5, 6, 7, 8, 9].
* `src/` — Framework C implementation files (`.c`).
* `examples/knapsack/` — Knapsack problem example (`knapsack.c`)[cite: 9].
* `examples/tsp/` — Travelling Salesperson Problem example (`tsp.c`)[cite: 9].
* `tests/` — Unity-based unit test suites (excluding `tests/unity/src/`)[cite: 9].
* `obj/` & `bin/` — Build output directories for compiled object files and binaries[cite: 9].
* `Makefile` — Build, execution, testing, formatting, and coverage automation[cite: 9].

---

## Prerequisites

* **GCC** (`gcc`) with sanitizer support (`-fsanitize=address -fsanitize=undefined`) and the standard math library (`-lm`)[cite: 9].
* **GNU Make** (`make`)[cite: 9].
* *(Optional)* `clang-format` for Google-style code formatting and `lcov` (`lcov` + `genhtml`) for HTML code coverage reports[cite: 9].

---

## Building and Running

The `Makefile` automatically compiles all `.c` sources in `src/`, links unit tests and example programs, and enables sanitizers by default[cite: 9].

### 1. Standard Build & Main Program Execution

```bash
make
make run
```

### 2. Standard Build & Knapsack Example Execution

```bash
make knapsack
make run-knapsack
```

### 2. Standard Build & TSP Example Execution

```bash
make tsp
make run-tsp
```