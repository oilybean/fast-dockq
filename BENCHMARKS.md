# Benchmarks and score agreement

With default 64-bit backbone superposition, fast-dockq scored **10 docking poses 23.15× faster** than DockQ 2.1.3 on eight cores. On a separate set of **1,090 CASP16 models**, it chose the same chain mapping every time. The largest absolute GlobalDockQ difference was **1.88 × 10⁻⁶**. [CASP16 score agreement](#agreement-across-1090-models)

**Speedup over DockQ 2.1.3 by workload**

![Speedup using default precision. Python batch on eight cores: 1ATN, 23.15×. CLI with up to eight cores: 1JMQ, 106.8×; 6QWN, 54.2×; 1EXB, 160.2×. Single-core CASP16 CLI: H1217, 54.7×; H1220, 39.0×.](docs/assets/dockq-speedup-by-workload.png)

Each bar compares both tools on the same input. The Python batch timing starts after imports. CLI timings include startup, and the 1EXB bar uses the eight-thread rerun.

<details>
<summary>Results by workload, including the OpenStructure comparison</summary>

| Workload | Reference | Result | What was checked |
|---|---|---|---|
| [10 docking poses, 1ATN](#scoring-10-protein-docking-models) | DockQ 2.1.3 | 23.15× on 8 cores | Same ranking, maximum DockQ difference `1.61e-8` |
| [Two peptide examples](#peptide-scoring) | DockQ 2.1.3 CLI | 106.8× on 1JMQ and 54.2× on 6QWN | Same mapping on both inputs, score differences below `2e-8` |
| [CASP16 rank-one submissions](#casp16-submissions) | DockQ 2.1.3 CLI | 54.7× on H1217 and 39.0× on H1220, 1 core | Same mapping on all 125 timed submissions |
| [Nine CASP16 targets](#agreement-across-1090-models) | DockQ 2.1.3 | 1,090/1,090 public-build scores within `1e-4` | Same mapping and interface order on all 1,090 |
| [Eight-chain mapping search, 1EXB](#recorded-full-cli-timing-on-1exb) | DockQ 2.1.3 CLI | 160.2× on the eight-thread rerun | Same winning mapping over 576 candidates |
| [Large homomer predictions](#large-homomers-and-openstructure) | OpenStructure 2.12.0 DockQ pipeline | 53.5× median paired time ratio, 1 core | 18/21 optima proved and 21/21 score bands certified by the study build |

</details>

## Scoring 10 protein docking models

On eight CPU cores, fast-dockq scored ten models in **16.5 ms** versus **382.1 ms** for DockQ 2.1.3. Both tools ranked all ten models in the same order. The **23.15×** speedup is the ratio of the unrounded median batch times.

| How the ten models were scored | DockQ 2.1.3 | fast-dockq (64-bit default) | Speedup |
|---|---:|---:|---:|
| 8 cores, models processed in parallel | 382.1 ms | 16.5 ms | **23.15×** |
| 1 core, identical Python calls in sequence | 1,069.4 ms | 41.5 ms | 25.8× |

The inputs were ten HADDOCK poses of the actin–DNase I complex (1ATN). Each tool loaded the experimental reference once per batch and used the fixed mapping A→A, B→B. The models scored between 0.010 and 0.032 DockQ. The largest absolute score difference between tools was `1.61e-8`. [Model files and reference](https://github.com/DeepRank/Deeprank-GNN/tree/544ee2b98a1d784047c25f4014f09a1effcdbcec/example/data)

On eight cores, DockQ distributed model files across eight Python worker processes. fast-dockq used its eight-thread `score_one_vs_many` batch API. On one core, both tools called `load_PDB` and `run_on_all_native_interfaces` for each model.

<details>
<summary>Timing protocol and individual runs</summary>

Measurements were recorded on 2026-12-11 on an Intel Xeon Silver 4310 at 2.10 GHz with Python 3.12, DockQ 2.1.3 with its compiled Cython extension, and a fast-dockq release build (Rust 1.100.1). Each batch started in a fresh Python process. Timing began after imports and covered reference loading, worker setup where applicable, model loading and scoring. After one warm-up per tool, five paired runs alternated tool order.

| CPU allocation | Tool | Five timed batches in run order (ms) |
|---|---|---|
| 8 cores | DockQ | 385.1, 381.0, 382.4, 382.1, 368.0 |
| 8 cores | fast-dockq | 15.3, 18.4, 20.3, 16.2, 16.5 |
| 1 core | DockQ | 1489.7, 1134.2, 1042.3, 1058.7, 1069.4 |
| 1 core | fast-dockq | 56.6, 41.4, 41.5, 41.5, 40.6 |

</details>

<details>
<summary>Reproduce the Python batch timings (Linux)</summary>

Use Bash and a Python environment with DockQ 2.1.3 and fast-dockq installed. Download the pinned inputs into a temporary directory.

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

Both CLIs used `--capri_peptide --short --n_cpu 8` on the Xeon Silver 4310. Each time is the median of five fresh CLI invocations after one warm-up, with alternating tool order on 2026-12-11. The timings include startup, file parsing and scoring. Eight is the CLI worker limit. A single mapping candidate can use fewer workers.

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

### Timing and scores on the same models

The historical study timed three commands on the same rank-one submissions. Each command ran once per model, on the same pinned core with `--n_cpu 1 --short --json`. The two Rust commands used `--search exhaustive` and `--search bnb`. The branch-and-bound command also set a five-second internal limit and returned an exact result on every timed input. The order cycled through the six possible permutations. The table gives median end-to-end seconds across models. The speedup divides the unrounded DockQ median by the unrounded branch-and-bound median.

| Single-core CLI comparison | H1217 | H1220 |
|---|---:|---:|
| Models timed / screened | 54/67 | 71/71 |
| DockQ 2.1.3 median time | 9.024 s | 2.949 s |
| Rust exhaustive median time | 0.165 s | 0.076 s |
| Rust branch-and-bound median time | 0.165 s | 0.076 s |
| Speedup (DockQ / branch-and-bound) | 54.7× | 39.0× |
| Same mapping across all three commands | 54/54 | 71/71 |
| Max absolute GlobalDockQ difference vs DockQ | `7.66e-7` | `1.44e-6` |

Eligibility required an exact result in a preliminary five-second screening run. The H1217 timing therefore covers 54 submissions. The maximum difference includes both Rust search modes. These are recorded study-build timings.

### Agreement across 1,090 models

On 2026-12-11 we rescored all 1,090 models from nine targets with the corrected release CLI and compared them with archived official DockQ 2.1.3 CLI results. Both tools chose their mappings automatically. fast-dockq used default precision with `--search bnb --n_cpu 1` and no search budget. Both tools used `--allowed_mismatches 5` for H1267 and T1270o and zero for the other targets.

| Agreement with DockQ 2.1.3 | Corrected build | Before fix (`4baf1b9`) |
|---|---:|---:|
| Same winning mapping | 1,090/1,090 | 1,090/1,090 |
| Same interface order | 1,090/1,090 | 1,090/1,090 |
| Absolute GlobalDockQ difference below `1e-4` | **1,090/1,090** | 1,089/1,090 |
| Median absolute GlobalDockQ difference | `2.38e-08` | `2.40e-8` |
| Maximum absolute GlobalDockQ difference | `1.88e-06` | 0.118675 |

**H1236TS059_4** was the one model that previously exceeded the tolerance. When a chain has no aligned residues in the interface selection, DockQ uses all its aligned backbone atoms for interface RMSD. With that correction, fast-dockq returned **0.0160617101** versus **0.0160617060** from DockQ (previously 0.134736 from fast-dockq). Both tools chose `ACEFGBHID:ABCDEFGHI`. The corrected release reproduced the archived study-build GlobalDockQ values for all 1,090 models. Across the full set, all 1,090 scores fell in the same bands at the GlobalDockQ thresholds 0.23, 0.49 and 0.80.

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

## Precision modes

fast-dockq uses double precision for backbone superposition by default. The optional `--float32-compat` mode uses single precision to reproduce DockQ's printed output. The following measurements used the same release build (`2ff549e`) on 2026-12-11.

| Workload (8 cores) | Default (64-bit) | Float32 compatibility |
|---|---:|---:|
| 1ATN, 10 distinct models, fixed-map Python batch | 19.58 ms | 19.65 ms |
| 1EXB, one eight-chain model, exhaustive CLI search | 34.38 ms | 33.97 ms |

Both modes ran on CPUs 0–7 of the same Xeon Silver 4310. Times are medians of 12 timed runs per mode after one warm-up each, alternating execution order. On 1ATN we timed `score_one_vs_many(..., mapping="AB:AB", n_cpu=8)` after import, toggling `float32_compat`. On 1EXB we timed the full `fast-dockq` process with `--short --n_cpu 8`, toggling `--float32-compat`. Median times differed by less than 0.5 ms on each workload.

**Score differences across 1,090 CASP16 models**

![Cumulative percentage of CASP16 models within each GlobalDockQ error. Median error is smaller in float32 mode, while the largest error is smaller in default mode. All models pass the 0.0001 tolerance in both modes.](docs/assets/casp16-score-agreement.png)

At any point on a curve, the height gives the percentage of models within that score difference. At 50%, the float32 median error is smaller. At 100%, the default mode has the smaller maximum error. Both curves reach 100% before the test tolerance of `1e-4`.

<details>
<summary>Exact differences, chain mappings and CLI text matches</summary>

| Agreement with DockQ 2.1.3 | Default (64-bit) | Float32 compatibility |
|---|---:|---:|
| Same winning chain mapping, CASP16 | 1,090/1,090 | 1,088/1,090 |
| Absolute GlobalDockQ difference below `1e-4`, CASP16 | 1,090/1,090 | 1,090/1,090 |
| Median absolute GlobalDockQ difference, CASP16 | `2.38e-08` | `1.35e-08` |
| Maximum absolute GlobalDockQ difference, CASP16 | `1.88e-06` | `2.39e-05` |
| Matching CLI text, 11 official examples | 8/11 | 11/11 |

</details>

Both modes used the same nine-target CASP16 inputs, automatic mapping and single-threaded search described above. Float32 selected different mappings on `T1239v1TS272_3o` and `T1239v1TS272_4o`. Both modes matched the official score band on all 1,090 models. For the 1EXB FH:EG interface, the unrounded ligand RMSD was 0.000497885 Å in DockQ, 0.000502755 Å in default mode and 0.000499293 Å in compatibility mode. The three-decimal outputs were 0.000, 0.001 and 0.000 Å, respectively. [CLI text checks](scripts/verify_parity.sh)

## Recorded full-CLI timing on 1EXB

The eight-chain 1EXB example searches 576 candidate mappings. Each timing includes CLI startup, structure loading and exhaustive mapping. The winning mapping was `BACDFHEG:ABDCEGFH`, with mean DockQ 0.852 over 16 interfaces.

| Measurement | DockQ 2.1.3 | fast-dockq | Speedup |
|---|---:|---:|---:|
| 2026-12-11 rerun, eight threads | 5,748.01 ms | 35.87 ms | 160.2× |
| Earlier measurements from separate runs | 5,311.7 ms | 22.0 ms | ≈241× |

The CLI benchmark takes the best of two DockQ runs and the median of three timed fast-dockq runs after warm-up for this case. The historical 241× figure pairs an earlier DockQ timing with a subsequent eight-thread fast-dockq timing. [CLI timing script](scripts/benchmark.sh)

<details>
<summary>Run the CLI parity checks and reproduce the 1EXB timing</summary>

From a fresh checkout with Rust and Python 3.12 installed, run the following commands. The CLI script reports the complete search in its `1EXB (8 chains, 576 combos, PDB)` row.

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

## Other recorded Python workloads

These historical runs used the official DockQ 2.1.3 fixed-map Python calls and the Rust extension with automatic mapping and `n_cpu=8`. They describe two different workflows. The 1ATN experiment above also assigns parallel workers to the DockQ baseline.

| Workload | DockQ 2.1.3 | Rust extension | Recorded ratio | Score check on the input |
|---|---:|---:|---:|---|
| 1A2K, the same model file scored 64 times against one reference | 3,263.5 ms | 67.8 ms | 48.1× | Fixed-map API comparison differed by `2.91e-8` |
| 1HHO against 2HHB, HEM and phosphate, in-process | 587.8 ms | 7.84 ms | 75.0× | Winning mapping `ABDCF:ABEFG`, GlobalDockQ 0.658917 to within `1e-4` |

DockQ scored the 64 inputs sequentially using a preloaded reference. The Rust batch used one timed call after warm-up. For the ligand pair, DockQ was timed once and Rust time was averaged over ten calls after warm-up, using `small_molecule=True` and `mapping=":ABEFG"`. The repository includes the input-level checks. [Python API verification](scripts/verify_python_api.py)

## Large homomers and OpenStructure

The study compared the Rust branch-and-bound search with the OpenStructure 2.12.0 DockQ pipeline on 21 deposited predictions for 15 targets with 14–24 chains. OpenStructure scored the mapping selected by its QS-score pipeline. The Rust search returned a feasible mapping and an upper bound if its 60-second search budget expired. Each model used the same pinned core for both tools, with one warm-up and three timed CLI invocations per tool in alternating order. [MoLPC2 benchmark data](https://github.com/hychim/molpc2/tree/20ed72908a0a0686cf2315e4753a3624ca090e3c/analysis)

| Models | OpenStructure median | Rust study build median | Median paired speedup | Search outcome |
|---|---:|---:|---:|---|
| All 21 | 7.614 s | 0.138 s | 53.5× | 18 proven optima, 3 score intervals |
| 18 with proven optima | 7.290 s | 0.128 s | 54.1× | Exact GlobalDockQ |
| 3 with score intervals | 208.093 s | 60.421 s | 3.44× | Each interval lay within one score band |

Speedup here is calculated **per model** before taking the median. All 21 score bands were certified. Rescoring the OpenStructure QS mappings on the same interfaces placed 20/21 in the same band and one in a lower band at the 0.80 threshold. These timings compare the complete mapping-and-scoring pipelines, which can return different mappings.
