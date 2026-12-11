# Benchmarks and score agreement

At commit `1386175`, fast-dockq scored ten 1ATN docking poses **19.56× faster** than DockQ 2.1.3 on eight cores using its branch-and-bound (BnB) default. On a separate set of 1,090 CASP16 models, BnB matched every winning mapping with a maximum absolute GlobalDockQ difference of `1.88e-6`. [CASP16 score agreement](#agreement-across-1090-models)

## Which search mode should I use?

**Keep the BnB default for routine scoring.** With no early stopping, both modes find an optimal mapping. For the fixed 1ATN batch and the two single-candidate peptide examples, the median paired time differences were under 1 ms. Use `--search exhaustive` to reproduce an exhaustive benchmark or to check a result by evaluating every candidate. On 1EXB, exhaustive search saved a median of 0.52 ms per CLI run in the paired comparison below.

**BnB pays off when mapping takes a substantial share of the run and branches can be skipped.** On T1219v1, mapping accounted for 75% of the exhaustive CLI time, and BnB cut the full run from 32.29 to 9.18 ms (3.52×). On 10CZ, even 40,320 candidates took just 0.58 ms to enumerate and score from the prepared table. The full CLI medians differed by only 0.12 ms. Candidate count alone gives no reliable cutoff for switching modes. [Eight-core search timings](FIXES.md#when-does-pruning-reduce-the-full-cli-time)

## Speedup across two benchmark sessions

Both sessions timed DockQ 2.1.3 and fast-dockq on the same Xeon Silver 4310 using the workload-specific protocols below. fast-dockq used 64-bit scoring in both. The rerun used public commit `1386175` with the search option omitted. Times are milliseconds. The 1ATN rows cover ten models after Python imports. The other rows cover the whole CLI invocation.

| Workload | Earlier DockQ | Earlier fast-dockq | Speedup | Rerun DockQ | Rerun fast-dockq | Speedup |
|---|---:|---:|---:|---:|---:|---:|
| 1ATN · 8 cores | 382.1 | 16.5 | 23.15× | 398.02 | 20.35 | **19.56×** |
| 1ATN · 1 core | 1,069.4 | 41.5 | 25.8× | 1,056.31 | 38.69 | **27.30×** |
| 1JMQ · up to 8 cores | 317.81 | 2.98 | 106.8× | 315.16 | 3.31 | **95.28×** |
| 6QWN · up to 8 cores | 757.61 | 13.98 | 54.2× | 702.82 | 14.09 | **49.88×** |
| 1EXB · up to 8 cores | 5,748.01 | 35.87 | 160.2× | 5,456.29 | 33.59 | **162.45×** |

For 1ATN on eight cores, both tools took longer in the rerun. For 6QWN, fast-dockq took nearly the same time while DockQ fell from 757.61 to 702.82 ms. Both changes affect the reported speedup. The tools agreed on the 1ATN ranking and all three CLI mappings in the rerun.

### Direct comparison of the two search modes

We also timed fast-dockq alone, alternating exhaustive search and BnB on the same input. On the eight-core 1ATN batch the median times were **16.73 and 16.84 ms**. BnB finished first in 12 of the 20 pairs. The **3.85 ms** difference between the separate sessions above was much larger than the difference between modes in this run. Its cause remains unresolved.

| Workload | Exhaustive median (ms) | BnB median (ms) | Median paired difference, BnB − exhaustive (ms) | BnB faster |
|---|---:|---:|---:|---:|
| 1ATN · 8 cores | 16.73 | 16.84 | −0.09 | 12/20 |
| 1ATN · 1 core | 55.91 | 55.09 | +0.31 | 5/20 |
| 1JMQ · 8-core limit | 2.558 | 2.560 | −0.015 | 11/20 |
| 6QWN · 8-core limit | 12.06 | 12.17 | +0.08 | 6/20 |
| 1EXB · 8-core limit | 27.57 | 28.27 | +0.52 | 8/20 |

Each row used two warm-ups per mode followed by 20 pairs of fresh processes, reversing the order each round. Each paired difference subtracts the exhaustive time from the BnB time in that same round. Runs were pinned to CPU 0 or CPUs 0–7. The 8-core batch and CLI comparisons used the same wheel or binary (`1386175`) with explicit search modes. The 1-core fixed-map Python API has no search argument, so that row compares the default in two release builds, `1b47aba` and `1386175`, built with the same locked dependencies.

The 1ATN chain assignment was fixed, and each peptide had one eligible mapping. Only 1EXB offered multiple candidates (576). Both modes returned identical scores on all inputs and identical winning mappings on the three CLI cases.

<details>
<summary>Speedup figure from the earlier exhaustive-default session</summary>

![Earlier speedups over DockQ 2.1.3. 1ATN, 23.15×. 1JMQ, 106.8×. 6QWN, 54.2×. 1EXB, 160.2×.](docs/assets/dockq-speedup-by-workload.png)

</details>

<details>
<summary>Earlier speed benchmarks and CASP16 score validation</summary>

| Workload | Reference | Result | What was checked |
|---|---|---|---|
| [10 docking poses, 1ATN](#scoring-10-protein-docking-models) | DockQ 2.1.3 | 23.15× on 8 cores | Same ranking, maximum DockQ difference `1.61e-8` |
| [Two peptide examples](#peptide-scoring) | DockQ 2.1.3 CLI | 106.8× on 1JMQ and 54.2× on 6QWN | Same mapping on both inputs, score differences below `2e-8` |
| [Nine CASP16 targets](#agreement-across-1090-models) | DockQ 2.1.3 | 1,090/1,090 public-build scores within `1e-4` | Same mapping and interface order on all 1,090 |
| [Eight-chain mapping search, 1EXB](#recorded-full-cli-timing-on-1exb) | DockQ 2.1.3 CLI | 160.2× on the eight-thread rerun | Same winning mapping over 576 candidates |

</details>

## Scoring 10 protein docking models

The README figure uses the 2026-12-11 measurement at commit `1386175`. With the chain mapping fixed, fast-dockq took **20.35 ms** to load and score the batch on eight cores. DockQ 2.1.3 took **398.02 ms**. The ratio of the unrounded medians was **19.56×**. Both tools ranked the ten models in the same order.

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

## Peptide scoring

In the earlier exhaustive-default session, both CLIs used `--capri_peptide --short --n_cpu 8` on the Xeon Silver 4310. Each time is the median of five fresh CLI invocations after one warm-up, with alternating tool order on 2026-12-11. The timings include startup, file parsing and scoring. Eight is the CLI worker limit. A single mapping candidate can use fewer workers.

| Peptide scoring | 1JMQ · 10 residues | 6QWN · 47 residues |
|---|---:|---:|
| DockQ 2.1.3 time | 317.81 ms | 757.61 ms |
| fast-dockq time | 2.98 ms | 13.98 ms |
| Speedup | 106.8× | 54.2× |
| Winning mapping (both tools) | `AP:AP` | `AF:BG` |
| DockQ score (rounded) | 0.853 | 0.872 |
| Absolute score difference | `8.36e-10` | `1.46e-8` |

For 1JMQ we scored NMR conformer 2 against conformer 1. For 6QWN we scored assembly 1 against assembly 2 using the files distributed with DockQ. [1JMQ NMR ensemble](https://www.rcsb.org/structure/1JMQ) · [DockQ example inputs](https://github.com/wallnerlab/DockQ/tree/75db7ab4f6b824c70d120c5f620582e164ed5479/examples)

## CASP16 submissions

### Agreement across 1,090 models

On 2026-12-11 we rescored all 1,090 models from nine targets with the fast-dockq release CLI and compared them with archived official DockQ 2.1.3 CLI results. Both tools chose their mappings automatically. fast-dockq used default precision with `--search bnb --n_cpu 1` and no search budget. Both tools used `--allowed_mismatches 5` for H1267 and T1270o and zero for the other targets.

| Agreement with DockQ 2.1.3 | fast-dockq (64-bit default) |
|---|---:|
| Same winning mapping | 1,090/1,090 |
| Same interface order | 1,090/1,090 |
| Absolute GlobalDockQ difference below `1e-4` | **1,090/1,090** |
| Median absolute GlobalDockQ difference | `2.38e-8` |
| Maximum absolute GlobalDockQ difference | `1.88e-6` |

![Cumulative percentage of the 1,090 models within each absolute GlobalDockQ difference from DockQ 2.1.3. All models fell below the test tolerance of 0.0001.](docs/assets/casp16-score-agreement.png)

Both tools assigned every model to the same score band at GlobalDockQ thresholds 0.23, 0.49 and 0.80. [Scoring fix for empty interface selections](FIXES.md#empty-interface-selections)

## Score agreement with DockQ v2.1.3

All **11 reference cases** passed the numerical JSON checks. The winning chain mapping, interface order and integer counts matched exactly. Across GlobalDockQ and the per-interface metrics (DockQ, iRMSD, LRMSD, fnat, fnonnat and F1), the largest absolute difference was **`4.44e-5`**, below the `1e-4` test tolerance. [Parity checks](scripts/verify_parity.py)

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

## Recorded full-CLI timing on 1EXB

The eight-chain 1EXB example searches 576 candidate mappings. Each timing includes CLI startup, structure loading and exhaustive mapping. The winning mapping was `BACDFHEG:ABDCEGFH`, with mean DockQ 0.852 over 16 interfaces.

| Measurement | DockQ 2.1.3 | fast-dockq | Speedup |
|---|---:|---:|---:|
| 2026-12-11 rerun, eight threads | 5,748.01 ms | 35.87 ms | 160.2× |

The CLI benchmark takes the best of two DockQ runs and the median of three timed fast-dockq runs after warm-up for this case. [CLI timing script](scripts/benchmark.sh)

<details>
<summary>Run the CLI parity checks and reproduce the 1EXB timing</summary>

From a fresh checkout with Rust and Python 3.12 installed, run the following commands. On public commit `1386175`, the CLI script uses the current BnB default in its `1EXB (8 chains, 576 combos, PDB)` row. To reproduce the earlier exhaustive search protocol, pass `--search exhaustive` to the fast-dockq warm-up and timed invocations.

```bash
git clone https://github.com/wallnerlab/DockQ.git reference/DockQ
git -C reference/DockQ checkout 75db7ab4f6b824c70d120c5f620582e164ed5479
python3.12 -m venv .venv
.venv/bin/python -m pip install ./reference/DockQ
cargo build --release
python3 scripts/verify_parity.py
bash scripts/benchmark.sh
```

</details>
