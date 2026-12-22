# Benchmarks and score agreement

The main comparison uses **official Python DockQ 2.1.3 and the public fast-dockq default (exact BnB, 64-bit scoring)**. Six official input pairs run with the same eight-core allocation and full CLI timing boundaries. Step-by-step Rust and search ablations are documented in [Implementation notes](FIXES.md).

## Six official examples on eight cores

The time figure and table use the **same official DockQ and final BnB runs as the first figure in [FIXES.md](FIXES.md#from-official-dockq-to-fast-dockq)**. The memory columns come from a separate measurement session.

![Full CLI elapsed time for official DockQ and the public fast-dockq default on six official inputs. Lower is faster.](docs/assets/default-cli-time.png)

![Sampled peak sum of RSS across the CLI process and its workers on six inputs. Shared pages may be counted repeatedly. Medians of eight runs.](docs/assets/default-cli-memory.png)

| Official input | DockQ time (ms) | fast-dockq time (ms) | Speedup | DockQ RSS (MiB) | fast-dockq RSS (MiB) | RSS reduction |
|---|---:|---:|---:|---:|---:|---:|
| 1A2K | 757.69 | 9.13 | **83.0×** | 221.72 | 5.05 | **97.7%** |
| dimer_dimer | 662.15 | 14.96 | **44.2×** | 66.64 | 6.87 | **89.7%** |
| model/native | 424.19 | 11.57 | **36.7×** | 60.17 | 5.37 | **91.1%** |
| 1EXB | 5,318.64 | 29.36 | **181.2×** | 1192.06 | 10.11 | **99.2%** |
| 6QWN | 677.75 | 13.06 | **51.9×** | 61.00 | 4.92 | **91.9%** |
| 1HHO/2HHB | 1,091.98 | 8.78 | **124.4×** | 239.44 | 4.42 | **98.2%** |

### Measurement conditions

Both sessions ran on 2026-12-11 using an Intel Xeon Silver 4310. Both tools were pinned to CPUs 0–7, eight physical cores on one socket, with `--n_cpu 8`. Official DockQ 2.1.3 used its compiled Cython kernels, Python 3.12.3, NumPy 1.26.4 and Biopython 1.88. BLAS/OpenMP thread counts were one.

**Time.** The shared stage-comparison session used the release build at `1386175`, default 64-bit scoring and explicit `--search bnb` for the final configuration, with `RAYON_NUM_THREADS=8`. Each setting received one warm-up and eight timed runs, interleaved with the other implementation stages in FIXES.md. Input and method order varied across rounds. All reported times are medians. Timing began after CPU affinity was applied, immediately before spawning the CLI, and ended at process exit. It includes startup, reading both structures from a warm file cache, mapping, scoring, short text and JSON output.

**Memory.** A separate session used a clean build at `fc9ae31` with the default search and precision settings. Its executable SHA-256 and Cargo dependency versions matched the `1386175` build exactly. Each tool received one warm-up and eight measured runs per input, with alternating tool order. The table reports medians of the per-run peaks. An observer on CPU 8 sampled `/proc` about every 1 ms, recursively summing RSS for the CLI process and its descendants at each sample. Shared pages can be counted in more than one process, and short peaks between samples can be missed. This sampled process-tree resident memory includes Python imports and worker processes for DockQ.

The longest observed interval between memory samples was 10.01 ms. All measured Rust results matched the official winning chain mapping and interface order. Protein interface integer counts matched exactly, and the largest absolute difference among GlobalDockQ and checked interface metrics was `4.44e-05`, below `1e-4`. Small-molecule comparisons included interface DockQ and ligand RMSD.

The six pairs are the official 1A2K, dimer_dimer, model/native, 1EXB, 6QWN and 1HHO/2HHB inputs. model/native used `--allowed_mismatches 1`, 6QWN used `--capri_peptide`, and 1HHO/2HHB used `--small_molecule --mapping :ABEFG`. Other cases used automatic mapping without extra scoring options.

<details>
<summary>Reproduce the CLI workload</summary>

Prepare the pinned reference implementation and fixtures using the [README verification setup](README.md#development-and-verification). Use each tool on the same files and output options, for example on 1A2K.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=8
taskset -c 0-7 .venv/bin/DockQ reference/DockQ/examples/1A2K_r_l_b.model.pdb reference/DockQ/examples/1A2K_r_l_b.pdb --n_cpu 8 --short --json dockq.json
taskset -c 0-7 ./target/release/fast-dockq reference/DockQ/examples/1A2K_r_l_b.model.pdb reference/DockQ/examples/1A2K_r_l_b.pdb --n_cpu 8 --search bnb --short --json fast.json
```

For the shared timing protocol, apply CPU affinity to the timer first, then measure from immediately before spawning the CLI through process exit. Set `--search bnb` explicitly on fast-dockq to reproduce the recorded final-stage invocation. For memory, sample the sum across the process tree during a separate run. An individual process's maximum RSS cannot supply that simultaneous total for multiple workers.

</details>

## Comparison with OpenStructure

![Full CLI time for DockQ, OpenStructure using QS mapping, and fast-dockq on the six official inputs and on 10CZ and T1219v1. OpenStructure is N/A on the small-molecule input. DockQ was still searching T1219v1 at the 60 s cutoff.](docs/assets/default-cli-qs-time.png)

On 2026-12-12 we measured all three CLIs on the six official inputs and on the two larger mapping searches from [FIXES.md](FIXES.md#from-official-dockq-to-fast-dockq), with the same files and eight cores for every tool. OpenStructure 2.12.0 selected chains by QS-score and then scored DockQ. fast-dockq v0.1.0 searched for the DockQ optimum with BnB. On the seven inputs OpenStructure scores, its median CLI time was **76.8–275.3×** that of fast-dockq. The 1HHO/2HHB workload includes small-molecule scoring, so the OpenStructure protein DockQ pipeline has no comparable entry. [OpenStructure CLI documentation](https://openstructure.org/docs/2.12/actions/#comparing-two-structures)

| Input | Candidate mappings | DockQ (ms) | OpenStructure (ms) | fast-dockq (ms) | DockQ / fast-dockq | OpenStructure / fast-dockq |
|---|---:|---:|---:|---:|---:|---:|
| 1A2K | 2 | 692.23 | 1,124.74 | 9.64 | **71.8×** | **116.7×** |
| dimer_dimer | 1 | 621.35 | 1,694.78 | 14.31 | **43.4×** | **118.4×** |
| model/native | 1 | 526.73 | 1,142.06 | 12.75 | **41.3×** | **89.6×** |
| 1EXB | 576 | 5,128.19 | 3,933.79 | 26.75 | **191.7×** | **147.1×** |
| 6QWN | 1 | 637.80 | 949.25 | 12.37 | **51.6×** | **76.8×** |
| 1HHO/2HHB | 2 | 1,061.26 | N/A | 10.15 | **104.6×** | N/A |
| 10CZ | 40,320 | 71,814.36 | 5,180.63 | 18.82 | **3,816×** | **275.3×** |
| T1219v1 | 3,628,800 | >60,000 | 1,851.16 | 9.45 | >6,349× | **195.9×** |

The six official inputs have at most 576 candidate mappings. DockQ 2.1.3 enumerates every candidate, so it needed 71.8 s on 10CZ and was still searching T1219v1 when stopped at 60 s. The six-input rows and the two larger rows come from separate sessions on the same day.

QS-based mapping became common because DockQ's own search does not finish on large complexes. fast-dockq removes that constraint: it finds the DockQ-optimal mapping in less time than the QS-mapped pipeline takes. On the [CASP16 models](#dockq-scores-with-qs-based-mapping) the QS assignment was the optimal one for 396 of 1,090 models and usually stayed close otherwise, with a median loss of 0.00017. Still, 120 models lost at least 0.01 GlobalDockQ, 19 changed quality band, and one of nine targets had a different top-ranked model.

For 10CZ and T1219v1 we passed each QS assignment to fast-dockq as a fixed `--mapping`, so both assignments were scored by the same DockQ scorer over the same native interfaces.

| Input | Native interfaces | QS assignment (model:native) | GlobalDockQ with QS assignment | GlobalDockQ at BnB optimum | Loss |
|---|---:|---|---:|---:|---:|
| 10CZ | 18 | `EBHCGAFD:ABCDEFGH` | 0.5873856053 | 0.5873856053 | 0 |
| T1219v1 | 21 | `GDCBFEAJHI:ABCDEFGHIJ` | 0.5919642373 | 0.5919642373 | 0 |

On both inputs the QS assignment was the DockQ-optimal assignment, so OpenStructure and fast-dockq differ here in time and not in score. OpenStructure's own average DockQ, 0.588 and 0.592, agrees to three decimals. These are two models, and the CASP16 comparison shows that the assignments do not always coincide.

<details>
<summary>Measurement conditions, verification, and commands</summary>

**Six official inputs.** Each setting had one warm-up and eight fresh CLI runs in varied tool order. The timer was pinned to CPUs 0–7, eight physical cores on one Intel Xeon Silver 4310 socket. Timings include process startup, parsing warm inputs, chain mapping, scoring, and output. DockQ 2.1.3 and fast-dockq at `d70c5c5` were both called with `--n_cpu 8`. fast-dockq used 64-bit scoring and BnB, with eight Rayon threads. Numerical library thread pools were set to one for all tools. The three tools shared the CPU allocation and used their own CLI execution models.

DockQ and fast-dockq selected identical mappings on all six inputs, with GlobalDockQ differences below `1e-4`. On the five OpenStructure inputs, all tools scored the same number of interfaces and their global scores agreed to three decimals. OpenStructure selected the same mapping with `--qs-score` and `--dockq` on these inputs. Its assignment differed from DockQ on 1EXB.

For the six official inputs, use the DockQ and fast-dockq invocations under [Measurement conditions](#measurement-conditions). The corresponding OpenStructure command for 1A2K is below.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
taskset -c 0-7 ost compare-structures \
  -m reference/DockQ/examples/1A2K_r_l_b.model.pdb \
  -r reference/DockQ/examples/1A2K_r_l_b.pdb \
  --dockq --fault-tolerant -o ost.json
```

Use `--dockq-capri-peptide` for the 6QWN peptide example.


**10CZ and T1219v1.** OpenStructure and fast-dockq times are medians of eight fresh CLI runs after one warm-up, with tool and input order alternating between rounds. The timer was pinned first, and each time runs from immediately before spawning the CLI to process exit. It includes startup, parsing warm inputs, chain mapping, scoring, and JSON output. fast-dockq was a release build of `5c16c2e`, whose source matches v0.1.0, with 64-bit scoring, `--n_cpu 8 --search bnb` and eight Rayon threads. Numerical library thread pools were set to one. Every fast-dockq run reported an exact optimum, and every run of each tool returned the same assignment.

The machine was the same shared Intel Xeon Silver 4310 server. Other users occupied CPUs 5 and 6 during this session, so the timer was pinned to CPUs 0–4, 7, 10 and 11, eight physical cores on the same socket. The six-input run used CPUs 0–7.

DockQ was timed in a follow-up session the same day with `--n_cpu 8 --short --json`, pinned to CPUs 2–4, 6–8, 10 and 11 because CPU 1 was occupied. The 10CZ value is the median of three runs without a warm-up, since each run takes over a minute. All three selected the fast-dockq mapping, with GlobalDockQ within `1e-4`. The T1219v1 run was stopped after 60 s, so its ratio is a lower bound.

| Input | Tool | Timed runs in run order (ms) |
|---|---|---|
| 10CZ | DockQ (three runs) | 71717.14, 71814.36, 72356.24 |
| 10CZ | OpenStructure | 5376.59, 5533.67, 5120.71, 5159.53, 5201.73, 4761.62, 5587.86, 5146.13 |
| 10CZ | fast-dockq | 22.29, 17.90, 18.67, 18.97, 18.48, 31.79, 23.36, 17.77 |
| T1219v1 | OpenStructure | 1456.59, 1856.63, 1931.44, 1845.68, 1925.11, 1904.51, 1828.69, 1653.06 |
| T1219v1 | fast-dockq | 9.34, 8.76, 8.08, 10.53, 9.32, 12.84, 9.56, 10.36 |

The 10CZ model perturbs the reference coordinates and relabels the chains. The T1219v1 input is CASP16 submission `T1219v1TS015_1o` against chains A–J of PDB 9R7N. Both are the inputs described in [FIXES.md](FIXES.md#when-does-pruning-reduce-the-full-cli-time). The submission file has no extension, so OpenStructure needs explicit formats.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=8
taskset -c 0-7 ost compare-structures -m model.pdb -mf pdb -r native.pdb -rf pdb \
  --dockq --fault-tolerant -o ost.json
taskset -c 0-7 ./target/release/fast-dockq model.pdb native.pdb --n_cpu 8 --search bnb --short --json fast.json
# Rescore the QS assignment from ost.json with the fast-dockq scorer
taskset -c 0-7 ./target/release/fast-dockq model.pdb native.pdb --n_cpu 8 --mapping EBHCGAFD:ABCDEFGH --short --json qs.json
```

OpenStructure's `chain_mapping` output maps each reference chain to a model chain. OpenStructure returned the same assignment with `--qs-score` as with `--dockq` on both inputs.

</details>

## Scoring 10 protein docking models

![Median Python batch time for ten 1ATN models with a fixed chain mapping on eight cores. fast-dockq took 20.35 ms and DockQ 2.1.3 took 398.02 ms (about 20× faster).](docs/assets/1atn-docking-models.png)

This batch experiment was recorded separately at commit `1386175`. With the chain mapping fixed, fast-dockq took **20.35 ms** to load and score the batch on eight cores. DockQ 2.1.3 took **398.02 ms**. The ratio of the unrounded medians was **19.56×**. Both tools ranked the ten models in the same order.

| How the ten models were scored | DockQ 2.1.3 | fast-dockq at `1386175` | Speedup |
|---|---:|---:|---:|
| 8 cores, models processed in parallel | 398.02 ms | 20.35 ms | **19.56×** |
| 1 core, identical Python calls in sequence | 1,056.31 ms | 38.69 ms | 27.30× |

The inputs were ten HADDOCK poses of the actin–DNase I complex (1ATN). Each tool loaded the experimental reference once per batch and used the fixed mapping A→A, B→B. The models scored between 0.010 and 0.032 DockQ. The largest absolute score difference between tools was `1.61e-8`. [Model files and reference](https://github.com/DeepRank/Deeprank-GNN/tree/544ee2b98a1d784047c25f4014f09a1effcdbcec/example/data)

On eight cores, DockQ distributed model files across eight Python worker processes. fast-dockq used its eight-thread `score_one_vs_many` batch API. On one core, both tools called `load_PDB` and `run_on_all_native_interfaces` for each model.

<details>
<summary>Timing protocol and individual runs</summary>

Measurements were recorded on 2026-12-11 on an Intel Xeon Silver 4310 at 2.10 GHz with Python 3.12, DockQ 2.1.3 with its compiled Cython extension, and a release build of fast-dockq commit `1386175` with default 64-bit scoring. The eight-core run was pinned to CPUs 0–7 and used one BLAS thread per process. Each batch started in a fresh Python process. Timing began after imports and covered reference loading, worker setup where applicable, model loading and scoring. After one warm-up per tool, five paired runs alternated tool order.

| CPU allocation | Tool | Five timed batches in run order (ms) |
|---|---|---|
| 8 cores | DockQ | 398.02, 413.00, 397.80, 400.77, 370.15 |
| 8 cores | fast-dockq | 20.35, 20.20, 20.31, 21.24, 21.34 |
| 1 core | DockQ | 1337.91, 1048.12, 1056.31, 1060.68, 1012.78 |
| 1 core | fast-dockq | 52.58, 38.69, 37.20, 40.43, 36.76 |

</details>

<details>
<summary>Reproduce the Python batch timings (Linux)</summary>

Use Bash and Python 3.12 with DockQ 2.1.3 and fast-dockq built from commit `1386175` in release mode. Download the pinned inputs into a temporary directory.

```bash
work=$(mktemp -d)
cd "$work"
base=https://raw.githubusercontent.com/DeepRank/Deeprank-GNN/544ee2b98a1d784047c25f4014f09a1effcdbcec/example/data
curl -fsSLO "$base/ref/1ATN/1ATN.pdb"
for i in {1..10}; do curl -fsSLO "$base/pdb/1ATN/1ATN_${i}w.pdb"; done
```

Save the following as `score.py` in that directory. It prints elapsed milliseconds followed by the ten scores in input order.

```python
import json
import multiprocessing as mp
import sys
from time import perf_counter

tool, cores = sys.argv[1], int(sys.argv[2])
paths = [f"1ATN_{i}w.pdb" for i in range(1, 11)]

def score_model(path):
    interfaces, total = run_on_all_native_interfaces(
        load_PDB(path), native, {"A": "A", "B": "B"}
    )
    assert list(interfaces) == ["AB"]
    return float(total)

if tool == "fast" and cores == 8:
    from fast_dockq import score_one_vs_many

    start = perf_counter()
    rows = score_one_vs_many("1ATN.pdb", paths, mapping="AB:AB", n_cpu=8)
    elapsed = perf_counter() - start
    assert [r["model"] for r in rows] == paths and all(r["ok"] for r in rows)
    scores = [r["result"]["GlobalDockQ"] for r in rows]
else:
    if tool == "dockq":
        from DockQ.DockQ import load_PDB, run_on_all_native_interfaces
    else:
        from fast_dockq.DockQ import load_PDB, run_on_all_native_interfaces

    start = perf_counter()
    native = load_PDB("1ATN.pdb")
    if cores == 8:
        with mp.get_context("fork").Pool(8) as pool:
            scores = pool.map(score_model, paths, chunksize=1)
    else:
        scores = [score_model(path) for path in paths]
    elapsed = perf_counter() - start

print(json.dumps([elapsed * 1000, scores]))
```

The recorded runs used CPU 0 alone or CPUs 0–7 together. Adjust the CPU IDs to match your machine. For each tool and core count, discard round 0 and take the median of rounds 1–5.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for cores in 8 1; do
  cpus=0-7
  if (( cores == 1 )); then cpus=0; fi
  export RAYON_NUM_THREADS="$cores"
  for round in {0..5}; do
    tools=(dockq fast)
    if (( round % 2 )); then tools=(fast dockq); fi
    for tool in "${tools[@]}"; do
      echo "cores=$cores round=$round tool=$tool"
      taskset -c "$cpus" python score.py "$tool" "$cores"
    done
  done
done
```

</details>

## CASP16 submissions

### Agreement across 1,090 models

On 2026-12-11 we rescored 1,090 selected models from the nine targets below with a fast-dockq release build at `2ff549e`. We compared them with archived official DockQ 2.1.3 CLI results. Both tools chose their mappings automatically. fast-dockq used default precision with `--search bnb --n_cpu 1` and no search budget. Both tools used `--allowed_mismatches 5` for H1267 and T1270o and zero for the other targets.

| CASP16 target | Models |
|---|---:|
| `H1202` | 150 |
| `H1227` | 60 |
| `H1232` | 150 |
| `H1236` | 150 |
| `H1267` | 120 |
| `T1228v1o` | 150 |
| `T1235o` | 60 |
| `T1239v1o` | 150 |
| `T1270o` | 100 |
| **Total** | **1,090** |

| Agreement with DockQ 2.1.3 | fast-dockq (64-bit default) |
|---|---:|
| Same winning mapping | 1,090/1,090 |
| Same interface order | 1,090/1,090 |
| Absolute GlobalDockQ difference below `1e-4` | **1,090/1,090** |
| Median absolute GlobalDockQ difference | `2.38e-8` |
| Maximum absolute GlobalDockQ difference | `1.88e-6` |

![Cumulative percentage of the 1,090 models within each absolute GlobalDockQ difference from DockQ 2.1.3. All models fell below the test tolerance of 0.0001.](docs/assets/casp16-score-agreement.png)

Both tools assigned every model to the same score band at GlobalDockQ thresholds 0.23, 0.49 and 0.80.

### DockQ scores with QS-based mapping

OpenStructure 2.12.0 selects chain assignments by QS-score. It enumerates small mapping spaces and uses a heuristic for larger ones. fast-dockq optimizes DockQ directly. To measure the effect of that choice, we rescored the QS assignments for the same 1,090 CASP16 models with the same DockQ scorer over the full set of native interfaces. [OpenStructure chain mapping](https://openstructure.org/docs/2.12/mol/alg/chain_mapping/#ost.mol.alg.chain_mapping.ChainMapper.GetQSScoreMapping)

| GlobalDockQ outcome with the QS assignment | Result |
|---|---:|
| Models where the QS assignment is the optimum | 396/1,090 |
| Median loss relative to the optimum | 0.00017 |
| Maximum loss | 0.05672 |
| Models losing at least 0.01 | 120/1,090 |
| Models changing quality band | 19/1,090 (1.7%) |
| Targets with a different top-ranked model | 1/9 |

### Archived single-core CLI times

We timed eight models per target, 72 in total. All tools for a given model ran on the same pinned core with single-threaded numerical libraries. Separate models could run concurrently on other cores. Each tool had one warm-up and three timed runs per model. Times include process startup, reading both structures, mapping, scoring, and output. The fast-dockq CLI printed short text and OpenStructure 2.12.0 wrote JSON. The archived fast-dockq build predates v0.1.0 and has no recorded commit ID.

| Target | fast-dockq BnB + DockQ (s) | OpenStructure QS-score CLI (s) | OpenStructure QS + DockQ (s) | Paired speedup vs. QS + DockQ |
|---|---:|---:|---:|---:|
| `H1202` | 0.009 | 0.704 | 0.905 | **100×** |
| `H1227` | 0.354 | 18.165 | 23.364 | **66×** |
| `H1232` | 0.021 | 1.024 | 1.700 | **82×** |
| `H1236` | 0.064 | 2.986 | 5.635 | **88×** |
| `H1267` | 0.046 | 1.541 | 2.955 | **64×** |
| `T1228v1o` | 0.070 | 2.868 | 5.101 | **73×** |
| `T1235o` | 0.024 | 1.337 | 1.946 | **81×** |
| `T1239v1o` | 0.079 | 2.914 | 5.243 | **67×** |
| `T1270o` | 0.091 | 5.119 | 7.208 | **80×** |

The three time columns are medians of the eight model times for each target. The final column divides the QS + DockQ time by the fast-dockq time for each model, then takes the median of those ratios. The QS-score CLI column includes the QS score and its output. The QS + DockQ column measures the OpenStructure pipeline that returns DockQ.

### Scoring many models in one process

The CLI times above start a new process for every model. To separate startup from scoring, on 2026-12-12 we scored 24 submissions per target in a single process with each tool and compared that with 24 separate CLI runs. All runs were pinned to one core.

| 24 models on one core | `T1235o` (s) | `H1236` (s) |
|---|---:|---:|
| OpenStructure CLI, one process per model | 41.31 | 120.05 |
| OpenStructure Python API, one process | 31.09 | 117.94 |
| fast-dockq CLI, one process per model | 0.320 | 0.876 |
| `fast-dockq batch`, one process | 0.215 | 0.625 |
| OpenStructure / fast-dockq, CLI per model | **129×** | **137×** |
| OpenStructure / fast-dockq, one process each | **145×** | **189×** |

Removing startup did not narrow the gap. On `T1235o`, OpenStructure saved about 0.43 s per model in one process, and fast-dockq's batch mode also saved its own startup and reference parsing. On `H1236`, OpenStructure's time per model rose from 4.2 s to 5.2 s over the course of the single process, so batching saved little there. We did not investigate that drift, and the `T1235o` column is the safer reference.

<details>
<summary>How the single-process runs were made</summary>

Models were sampled at an even stride from the sorted submission IDs. OpenStructure 2.12.0 loaded the reference once with `PDBPrep`, then for each model built a `Scorer` with default settings and read the DockQ results that `compare-structures --dockq` writes. Its chain assignments matched the per-model CLI runs for every model. fast-dockq at `5c16c2e`, whose source matches v0.1.0, ran `fast-dockq batch --native ... --models_from ... --n_cpu 1 --search bnb`. Times cover the whole process, including imports and reading all structures from a warm file cache. OpenStructure values are medians of two repeats and fast-dockq values are medians of six, with numerical library thread pools set to one. With `--n_cpu 8` the fast-dockq batch took 0.049 s and 0.133 s. OpenStructure can also be run as several processes, so those eight-core times are not compared with it.

</details>

## Score agreement with DockQ v2.1.3

All **11 validation configurations across five official input pairs** passed the numerical JSON checks. The winning chain mapping, interface order and integer counts matched exactly. Across GlobalDockQ and the per-interface metrics (DockQ, iRMSD, LRMSD, fnat, fnonnat and F1), the largest absolute difference was **`4.44e-5`**, below the `1e-4` test tolerance. [Parity checks](scripts/verify_parity.py)

The three-decimal CLI text comparison against the upstream fixtures differs on one ligand RMSD value in three 1EXB cases. For interface FH:EG, default mode prints 0.001 and the fixtures print 0.000.

<details>
<summary>Results for each reference case</summary>

| Reference case | Winning mapping | Interfaces | Max absolute difference across metrics |
|---|---|---:|---:|
| `1A2K` default | `BAC:ABC` | 3 | `4.44e-05` |
| `1A2K --no_align` | `BAC:ABC` | 3 | `4.44e-05` |
| `dimer_dimer` | `ABLH:ABLH` | 4 | `2.42e-06` |
| `model/native --allowed_mismatches 1` | `AB:AB` | 1 | `2.66e-05` |
| `1EXB` full 8-chain (576 combos) | `BACDFHEG:ABDCEGFH` | 16 | `1.16e-05` |
| `1EXB --mapping AB*:BA*` | `ABCDFHEG:BADCEGFH` | 16 | `1.16e-05` |
| `1EXB --mapping :ABC` | `ABC:ABC` | 2 | `2.03e-06` |
| `1EXB --mapping ABCDEFGH:BADCFEHG` | `ABCDEFGH:BADCFEHG` | 16 | `1.16e-05` |
| `1EXB` PDB `--mapping DH:AE` | `DH:AE` | 1 | `1.33e-05` |
| `1EXB` mmCIF.gz `--mapping DH:AE` | `DH:AE` | 1 | `1.33e-05` |
| `6qwn` mmCIF.gz `--capri_peptide` | `AF:BG` | 1 | `1.57e-06` |

</details>

## Ligand scoring: how often the matching decides the score

lDDT-PLI and BiSyRMSD are defined over a choice: which polymer chain corresponds to
which, which copy of an interchangeable ligand is which, and which automorphism of the
ligand is used. Existing tools pick that choice heuristically. `LigandScorer.solve`
optimises over all three jointly and certifies the optimum.

The question that decides whether the joint search is worth having is how often the
heuristic lands somewhere else. Measured on PoseBusters: 283 of the 308 entries -- every
one that could be prepared -- with 8 Boltz-2 poses each, 2264 poses, against peppr
0.13.1's default matching. Two symmetry conventions, run separately, because the larger
group both admits more mappings and gives the search more to find.

| | heuristic below optimum | above | top-1 changed | success flipped | worst gap |
|---|---|---|---|---|---|
| **element labels (OpenStructure)** | | | | | |
| lDDT-PLI | 697/2264 (30.8%) | 0 | 42/283 (14.8%) | 63 | 0.872 |
| BiSyRMSD | 786/2264 (34.7%) | 0 | 40/283 (14.1%) | 38 | 31.5 A |
| **peppr labels (+bond order, chirality)** | | | | | |
| lDDT-PLI | 496/2264 (21.9%) | 9 | 34/283 (12.0%) | 56 | 0.872 |
| BiSyRMSD | 598/2264 (26.4%) | 10 | 33/283 (11.7%) | 42 | 31.5 A |

"top-1 changed" is the fraction of entries where the heuristic ranks a different pose
first among the eight -- the number that matters if the scores are used to choose a
model. "Success flipped" counts poses that cross lDDT-PLI 0.8 or RMSD 2 A. Under element
labels the optimum was proved on every entry. Under peppr labels it was not; the
correction below says why, and why the two halves of the table are not the same kind of
number.

The search is validated rather than assumed. Compiled over peppr's own symmetry group,
the solver agrees with peppr's exhaustive `INDIVIDUAL` matching on all 265 entries cheap
enough to enumerate. Under the element group it differs on 31 of 255, every one of them
the solver scoring higher -- a larger group, not a better search.

**Correction to the peppr-label rows.** These were first published with a small caveat:
3 entries where peppr's heuristic edged above the optimum, blamed on peppr's heuristic
reaching a mapping its own enumeration misses. That diagnosis was wrong, and scoring a
second predictor's poses made the effect large enough to chase down -- on one entry peppr
scored a pose 3.4 A better than an optimum reported as proved.

The solver is not at fault. Permuting a pose's chains before it is handed over leaves the
score unchanged, so those permutations are searched. The group is at fault. Compiling
with peppr labels takes the reference ligand's mappings onto *itself* and reuses them for
every pose, while peppr maps the reference onto *each pose*; RDKit reads stereochemistry
off the 3D conformer, so the two sets differ. On that entry two copies of one ligand --
the same molecule -- gave 2 and 1 self-mappings, where an independent `networkx` count on
the element-labelled bond graph gives 8 and 8, and the mapping peppr used against a pose
lay outside the self-mapping set entirely. A different set, not a smaller one.

So the peppr-label rows compare two conventions, not two searches, and they bound the
gap in no reliable direction. Every "heuristic above optimum" case in every run sits on
that path. The element-label rows, which carry the claims above, are unaffected: they
label by element alone, never look at the conformer, and the independent count agrees
with them atom for atom.

The same measurement on a second predictor, Chai-1 0.6.1, over the same 283 entries and
8 poses each, scored against the same reference under element labels:

| | heuristic below optimum | above | top-1 changed | success flipped | worst gap |
|---|---|---|---|---|---|
| lDDT-PLI | 996/2264 (44.0%) | 0 | 66/283 (23.3%) | 98 | 0.825 |
| BiSyRMSD | 1118/2264 (49.4%) | 0 | 66/283 (23.3%) | 70 | 35.7 A |

Half the poses, against Boltz-2's third. How much the matching decides is a property of
the poses, not a constant -- but across 4528 poses from two predictors the heuristic is
never above the optimum.

Where the mapping count allows it, the same poses were also scored by peppr's own
exhaustive matching, its heuristic turned off and its own group searched to completion.
Under element labels that search is never above the optimum either -- 0 poses on either
predictor -- and below it on 227 of Boltz-2's and 369 of Chai-1's, by up to 0.40
lDDT-PLI. Exhausting a different group does not reach the same answer.
