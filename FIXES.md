# Implementation notes and scoring fixes

## From official DockQ to fast-dockq

```mermaid
flowchart LR
    dockq["Official DockQ 2.1.3<br/>Python + Cython"]
    port["Experimental Rust port<br/>Reference scoring order and LRU caches"]
    exhaustive["fast-dockq with optimizations 1–3<br/>Score every valid mapping"]
    bnb["fast-dockq with BnB (default)<br/>Prune branches using score bounds"]
    dockq --> port --> exhaustive --> bnb
```

The Rust port follows DockQ’s scoring workflow. The optimized exhaustive implementation **reuses alignments and contacts** (#1), **skips reference chain pairs with no contacts** (#2), and **scores mappings as it generates them** (#3). The BnB mode uses the same precomputed interface scores and can skip a whole branch once its upper bound falls below the best score already found.

The bars show median full CLI time from process startup to exit, including loading the structures. Shorter bars mean faster runs.

![1A2K, one core. Official DockQ 2.1.3 took 528.55 ms, the experimental Rust port 28.86 ms and optimized exhaustive search 7.22 ms.](docs/assets/1a2k-implementation-cli.png)

On 1A2K, the Rust port was **18.31× faster** than official DockQ. The optimized exhaustive implementation was a further **4.00× faster** than the port.

![10CZ, eight cores. Optimized exhaustive search took 23.87 ms and default BnB took 23.75 ms.](docs/assets/10cz-implementation-cli.png)

On 10CZ, BnB saved **0.12 ms** over the full CLI run (1.005×).

![T1219v1, eight cores. Optimized exhaustive search took 32.29 ms and default BnB took 9.18 ms.](docs/assets/t1219v1-implementation-cli.png)

On T1219v1, BnB cut the full CLI time from 32.29 to 9.18 ms (**3.52× faster**). Both eight-core charts use the same time scale.

The 1A2K comparison measures the combined differences between implementations. A separate experiment switches optimizations #1–#3 on and off in all eight combinations to measure their individual effects. [Optimization timings and peak memory](#exhaustive-search-with-each-optimization-enabled-or-disabled)

## Rust implementation of DockQ v2

fast-dockq implements DockQ v2 parsing, interface scoring and chain mapping in Rust. The CLI and Python bindings call the same scoring code.

### Same-input comparison on one core

The official three-chain 1A2K example has two eligible mappings. We ran DockQ 2.1.3, an experimental Rust port of its scoring workflow, and the released fast-dockq on the same model and reference. Within each row all three implementations performed the same requested task.

| 1A2K workload | Official DockQ 2.1.3 | Rust reference-path port | Released fast-dockq |
|---|---:|---:|---:|
| Score `BAC:ABC` with both structures loaded | 38.45 ms | 11.12 ms | 1.04 ms |
| Fresh CLI, automatic exhaustive mapping | 528.55 ms | 28.86 ms | 7.22 ms |

On 1A2K, the Rust port scored the fixed mapping **3.46× faster than official DockQ**, and released fast-dockq was **10.71× faster than the port**. The first comparison preserves the reference scoring workflow but includes differences in numerical libraries and calling overhead. The second measures the combined effect of the released implementation. For the full CLI, the corresponding speedups were **18.31×** and **4.00×**, including startup and file parsing. All ratios use unrounded medians.

Fixed-map timing starts after imports, structure loading and mapping setup, with empty scoring caches, and ends when the interface results are returned. DockQ and released fast-dockq use the same Python API call. The experimental port times its native scoring entry point. Full CLI timing covers process startup, parsing, any worker setup, evaluation of both mappings, short text and JSON output, and exit.

Each cell is the median of 18 timed runs after one warm-up. All six tool orders occurred three times per workload. Every run started a fresh process pinned to the same Intel Xeon Silver 4310 core with a warm filesystem cache and single-threaded numerical libraries. All 108 runs matched the reference mapping `BAC:ABC`, interface order and integer counts. GlobalDockQ and the six per-interface floating-point metrics agreed within `1e-4`.

The experimental port follows the reference mapping order and dense residue-distance calculation, with six independent 128-entry LRU caches. A separate audit matched the reference cache-hit and miss sequence and residue-selection order for this fixture, which fits in those caches. DockQ uses Python 3.12, compiled Cython kernels, Biopython and NumPy. The port uses a native parser and nalgebra. The released tool uses its default scoring precision and optimizations. The eight-core 1ATN batch below measures a separate workload. [Official scoring implementation](https://github.com/wallnerlab/DockQ/blob/75db7ab4f6b824c70d120c5f620582e164ed5479/src/DockQ/DockQ.py) · [Rust primitives used by the experimental port](https://github.com/aarteixeira/dockq-rs/tree/5b31c1160b92e1c451c2be1c2b79759168f29868/dockq-core/src)

## Batch scoring and memory use in the released implementation

### Scoring a batch of models

A single call to `score_one_vs_many` loads the reference structure once. Rust worker threads share that structure and independently load and score each model. On the ten 1ATN poses with fixed chain assignments, fast-dockq at commit `1386175` took 20.35 ms on eight cores. DockQ 2.1.3 took 398.02 ms using eight Python workers and also loaded the reference once. The measured **19.56×** speedup covers the full batch, including worker setup, parsing and scoring. [Batch timing and method](BENCHMARKS.md#scoring-10-protein-docking-models)

### Memory use when scoring from Python

**Structure loading.** DockQ 2.1.3 uses parsers derived from Bio.PDB to represent chains, residues and atoms as Python objects. The fast-dockq Python API reads PDB and mmCIF files directly into Rust structures, so its scoring path does not construct a Bio.PDB object hierarchy. The import measurement below includes all dependencies loaded by each API. [DockQ parsers](https://github.com/wallnerlab/DockQ/blob/75db7ab4f6b824c70d120c5f620582e164ed5479/src/DockQ/parsers.py) · [fast-dockq Python binding](crates/dockq-py/src/lib.rs)

**Contact storage.** DockQ builds a float32 distance matrix for each chain pair it scores. For chains of lengths *m* and *n*, one matrix holds *m × n* values at four bytes each. fast-dockq stores native contact flags in a bitset and keeps lists of the residue pairs that meet interface, contact or clash cutoffs. [DockQ distance calculation](https://github.com/wallnerlab/DockQ/blob/75db7ab4f6b824c70d120c5f620582e164ed5479/src/DockQ/operations.pyx) · [fast-dockq contact storage](crates/dockq-core/src/contacts.rs)

| Peak resident memory through each stage | DockQ 2.1.3 | fast-dockq |
|---|---:|---:|
| Python before importing either scorer | 10.4 MiB | 10.5 MiB |
| After importing the scoring API | 46.4 MiB | 11.5 MiB |
| After scoring all ten models | 122.3 MiB | 14.4 MiB |

On 2026-12-11 we used the same Python 3.12 executable and fixed-map API to score the ten 1ATN poses sequentially, with one reference load and one CPU core. Each cell is the median of five fresh processes, using the Linux process high-water mark (`VmHWM` in `/proc/self/status`). These whole-process peaks include the interpreter, imported libraries, parsed structures and scoring allocations. [Input files and Python calls](BENCHMARKS.md#scoring-10-protein-docking-models)

## Searching for a chain mapping

In exhaustive search, many candidate mappings reuse the same chain pairs. We reuse their alignments and contacts (#1), skip reference pairs that never touch (#2), and evaluate mappings without storing the full list (#3).

1. **Reuse alignments and model contacts.** Prepare the aligned backbone coordinates and receptor superposition once for each required model–reference chain pairing. Reuse the contact and clash pairs for each model chain pair across interface calculations.
2. **Filter reference interfaces before scoring.** Compute contacts once for each reference chain pair. Skip pairs with no native contacts before scheduling interface calculations. On 1EXB this reduced the number of distinct interface queries from 400 to 224.
3. **Enumerate mappings without storing every candidate.** Store interface scores in a flat array. Each parallel depth-first search task updates its chain assignment in place and reuses its buffers as it backtracks. With #3 disabled, the experimental build stores all complete assignments and looks up their scores in a hash table. Both paths evaluate every valid mapping. [Search implementation](crates/dockq-core/src/chainmap.rs)

DockQ 2.1.3 uses a least-recently-used (LRU) cache on six functions, including chain alignment and residue-distance calculation. Each function keeps up to 128 results per process and evicts the least recently used entry when full. fast-dockq precomputes the chain-pair data and interface scores needed for a structure pair, then shares them across Rust search threads for the duration of that search. [DockQ cache definitions](https://github.com/wallnerlab/DockQ/blob/75db7ab4f6b824c70d120c5f620582e164ed5479/src/DockQ/DockQ.py)

### Exhaustive search with each optimization enabled or disabled

Both inputs have eight chains. The official 1EXB example has **576 candidate mappings** and 16 reference interfaces. The 10CZ benchmark model, made by perturbing the reference coordinates and relabelling the chains, has **40,320 candidate mappings** and 18 reference interfaces. All rows use the same experimental Rust release build based on `dfdd52f`. Even with all three optimizations disabled, the baseline computes each distinct interface score once for the search.

**Evaluating mappings without storing the full list**

On both 1EXB and 10CZ, enabling either #1 or #2 reduced median CLI time for every combination of the other two options, so we kept both enabled to measure the additional effect of #3.

![CLI time and peak memory (RSS) with #3 off and on. On 1EXB the medians changed from 32.48 to 32.42 ms and from 9.20 to 9.46 MiB. On 10CZ they fell from 37.83 to 24.08 ms and from 9.50 to 8.35 MiB.](docs/assets/exhaustive-search-optimization-3.png)

Bars show the percentage change in the median of eight CLI runs, relative to #3 off. On 1EXB the 0.06 ms time difference was within run-to-run variation, and the peak RSS ranges overlapped. On 10CZ the median run took 13.75 ms less and used 1.15 MiB less peak memory.

| Enabled optimizations | 1EXB time (ms) | 1EXB peak RSS (MiB) | 10CZ time (ms) | 10CZ peak RSS (MiB) |
|---|---:|---:|---:|---:|
| None (Rust baseline) | 53.45 | 9.23 | 110.04 | 9.29 |
| #3 | 53.48 | 9.19 | 93.70 | 7.81 |
| #1 | 45.41 | 9.40 | 62.56 | 9.69 |
| #1 + #3 | 45.68 | 9.46 | 50.47 | 8.17 |
| #2 | 39.12 | 8.89 | 82.44 | 9.12 |
| #2 + #3 | 39.68 | 8.89 | 67.85 | 7.04 |
| #1 + #2 | 32.48 | 9.20 | 37.83 | 9.50 |
| #1 + #2 + #3 | 32.42 | 9.46 | 24.08 | 8.35 |

Each value is the median of eight fresh CLI runs after one warm-up per configuration. The runs used default 64-bit scoring and exhaustive search on eight pinned physical cores of an Intel Xeon Silver 4310. Run order varied across rounds. Elapsed time includes CLI startup, loading and parsing both structures from a warm OS file cache, scoring, writing JSON and process exit. Peak RSS is the maximum resident memory of the whole Rust process during each run.

All 128 runs selected the same mapping as official DockQ for their input. The largest absolute GlobalDockQ differences were `6.94e-8` on 1EXB and `4.11e-9` on 10CZ.

### CPU cache measurements on AMD Ryzen 5 5600G

On 10CZ, scoring mappings as they were generated used **28.25 million fewer L1 data-cache loads (29.5%)** while evaluating the same 40,320 candidates and selecting the same mapping. L1 misses fell by **25.9%**. The miss rate rose slightly because loads fell faster than misses. On 1EXB, L1 loads fell by only 0.5% and median CLI time changed by 0.04 ms.

| Metric | 1EXB · store all mappings | 1EXB · score as generated | 10CZ · store all mappings | 10CZ · score as generated |
|---|---:|---:|---:|---:|
| L1 data-cache loads | 68,384,366 | 68,044,740 | 95,620,608 | 67,375,388 |
| L1 data-cache load misses | 1,703,992 | 1,688,848 | 1,970,944 | 1,460,064 |
| L1 load miss rate | 2.4927% | 2.4821% | 2.0612% | 2.1651% |
| Full CLI time (ms) | 19.17 | 19.13 | 20.90 | 14.87 |

This separate experiment used an AMD Ryzen 5 5600G with the process pinned to six physical cores (CPUs 0–5) and the CLI set to `--n_cpu 8`. Both configurations kept #1 and #2 enabled. Linux `perf stat` 7.0.14 on kernel `7.0.0-44-generic` counted user-space events across the launch wrapper and the full CLI. L1 counts and per-run miss rates are medians of eight runs per configuration. CLI times are medians of 16 runs across the L1 and L2 counter sessions.

On 10CZ, L2 misses on requests arising from L1 data-cache misses also fell, from 309,090 to 245,144 (20.7%). Last-level cache counters were unavailable on this system. The comparison measures the combined effect of the flat score table and the change in mapping enumeration.

## Finding the best mapping with branch and bound

Automatic chain mapping uses branch and bound by default. Explicit `--search exhaustive` evaluates every valid mapping using the same interface scores. The default BnB solver first builds a complete mapping to establish a score to beat. The basic solver used for comparison starts without this initial candidate and explores chains in input order using a simpler upper bound. Both solvers can skip an entire branch as soon as its upper bound falls below the best complete score found so far. [Branch-and-bound implementation](crates/dockq-core/src/bnb.rs)

### When does pruning reduce the full CLI time?

The 10CZ model has 40,320 possible mappings. For a larger search we used CASP16 submission `T1219v1TS015_1o` against chains A–J of PDB 9R7N. Its ten interchangeable chains give 3,628,800 possible mappings. The table compares exhaustive search with the default branch-and-bound solver. Both ran to a proven optimum on each input.

| Input | Timed region | Exhaustive | Branch and bound | Speedup |
|---|---|---:|---:|---:|
| 10CZ | Full CLI | 23.87 ms | 23.75 ms | 1.005× |
| 10CZ | Mapping search | 0.582 ms | 0.560 ms | 1.040× |
| T1219v1 | Full CLI | 32.29 ms | 9.18 ms | 3.52× |
| T1219v1 | Mapping search | 24.145 ms | 0.867 ms | 27.85× |

**10CZ.** Exhaustive search took about 2.4% of the full CLI time. It visited all 40,320 complete mappings. Branch and bound reached one complete mapping during tree traversal in every profiled run, in addition to evaluating initial candidates and computing bounds on partial mappings. The full CLI medians differed by only 0.12 ms, and branch and bound was faster in 56 of 100 pairs. Both modes selected `EBHCGAFD:ABCDEFGH` with GlobalDockQ 0.5873856053.

**T1219v1.** The exhaustive traversal had 90 times as many candidate mappings as 10CZ. Search accounted for about 75% of the exhaustive CLI time. Branch and bound cut the full CLI median from 32.29 ms to 9.18 ms and was faster in all 100 CLI pairs. Every run selected `GDCBFEAJHI:ABCDEFGHIJ` with GlobalDockQ 0.5919642373.

Both cases used the same default-precision release binary, eight pinned physical cores on an Intel Xeon Silver 4310 and a warm file cache. Each row reports medians from 100 pairs of fresh processes after four warm-ups per condition, with solver order alternating. Full CLI time includes startup, reading both structures, scoring and writing JSON, with profiling off. Separate runs with `DOCKQ_PROFILE=1` measured flat score-table setup and solving after interface scoring. Speedup is the ratio of the unrounded medians.

### When do the default BnB refinements pay off?

On 10CZ and T1219v1, basic BnB finished the mapping search in under 1 ms and won all 32 search-time pairs on each input. Its median advantage over the default BnB solver was only **0.18 ms** and **0.26 ms** for the full CLI, respectively.

On 13KK, the default solver’s initial candidate, search order and tighter upper bounds let it rule out entire branches earlier. Median node visits fell from **146.4 million to about 5,523**, and the full CLI was **73.8× faster**. We selected this strongly perturbed 14-chain model because basic BnB was slow in an earlier single-core study. It has 28 native interfaces and 87,178,291,200 candidate mappings.

| Input | Timed region | Basic BnB | Default BnB | Faster solver (ratio of medians) |
|---|---|---:|---:|---|
| 10CZ | Full CLI | 23.916 ms | 24.097 ms | Basic · 1.008× |
| 10CZ | Mapping search | 0.4585 ms | 0.5665 ms | Basic · 1.24× |
| T1219v1 | Full CLI | 10.565 ms | 10.821 ms | Basic · 1.024× |
| T1219v1 | Mapping search | 0.8475 ms | 1.0155 ms | Basic · 1.20× |
| 13KK | Full CLI | 3,553.74 ms | 48.16 ms | Default · **73.8×** |
| 13KK | Mapping search | 3,528.58 ms | 35.79 ms | Default · **98.6×** |

Both configurations used the same eight Xeon cores and timing boundaries as above. On 10CZ and T1219v1, each row summarizes 32 alternating pairs after four warm-ups per configuration. Basic BnB won 20/32 and 23/32 full CLI pairs, respectively. On 13KK the default solver won all eight pairs for each timing after one warm-up per configuration. The benchmark compared basic BnB (`DOCKQ_BNB_ABLATION=0`) with the default (`4`), measuring all refinements together.

Both solvers proved the same optimum and selected the same mapping on each input. On 13KK, official DockQ scored that fixed mapping within `2.55e-8` of fast-dockq’s GlobalDockQ of 0.0889928648.

With no early stopping, `--search bnb` returns a proven optimum. With a search budget such as `--time_limit 5`, check `exact` in the JSON output. If it is false, the optimum lies between `GlobalDockQ` (the score of the best mapping found) and `GlobalDockQ_UB`. With `--certify_capri`, the solver can stop once both bounds fall in the same GlobalDockQ quality band, even while the exact score is still unresolved. [CLI search options](README.md#search-options)
