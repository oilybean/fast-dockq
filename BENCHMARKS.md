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

## Scoring 10 protein docking models

The README figure uses a separately recorded batch experiment at commit `1386175`. With the chain mapping fixed, fast-dockq took **20.35 ms** to load and score the batch on eight cores. DockQ 2.1.3 took **398.02 ms**. The ratio of the unrounded medians was **19.56×**. Both tools ranked the ten models in the same order.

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
