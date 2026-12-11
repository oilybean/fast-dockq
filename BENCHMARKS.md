# Verification & Benchmark Results

All measurements below were recorded on the same machine:

- **Hardware**: Intel Xeon Silver 4310 @ 2.10 GHz (24 hardware threads)
- **Toolchain**: Rust 1.100.1 (`--release`, `opt-level = 3`, `lto = "thin"`, `codegen-units = 1`)
- **Reference oracle**: Official `bjornwallner/DockQ` v2.1.3 (Python 3.12 + compiled Cython `operations`)

## Scoring 10 protein docking models

![Ten HADDOCK models of the 1ATN protein dimer, scored on one core: fast-dockq was 25.8× faster using the same Python calls.](docs/assets/1atn-docking-models.png)

On 2026-12-11 we scored all ten HADDOCK poses in the DeepRank-GNN 1ATN example against its supplied actin–DNase I reference. Each pose has a different set of atomic coordinates. The two libraries ran identical fixed-map Python calls (A→A, B→B), with one native load per batch. [Pinned models and reference](https://github.com/DeepRank/Deeprank-GNN/tree/544ee2b98a1d784047c25f4014f09a1effcdbcec/example/data) · [Experimental structure](https://www.rcsb.org/structure/1ATN)

| Tool | Median time for 10 models | Five timed batches (ms, in run order) |
|---|---:|---|
| DockQ 2.1.3 | 1,069.4 ms | 1489.7, 1134.2, 1042.3, 1058.7, 1069.4 |
| fast-dockq, release build | 41.5 ms | 56.6, 41.4, 41.5, 41.5, 40.6 |

The ratio of the unrounded medians was 25.8×. Both tools gave the same ranking; the largest absolute difference between corresponding DockQ scores was 1.61e-8. This set contains low-scoring poses (DockQ 0.010–0.032). The benchmark measures scoring throughput for one target.

Each batch ran in a fresh Python 3.12 process pinned to one CPU on the Xeon Silver 4310. The timer covered structure loading and scoring, excluding interpreter startup and imports. After a warm-up batch per tool, we alternated tool order for five paired measurements. To reproduce with both packages installed, download the data into a temporary directory:

```bash
work=$(mktemp -d)
cd "$work"
base=https://raw.githubusercontent.com/DeepRank/Deeprank-GNN/544ee2b98a1d784047c25f4014f09a1effcdbcec/example/data
curl -fsSLO "$base/ref/1ATN/1ATN.pdb"
for i in {1..10}; do curl -fsSLO "$base/pdb/1ATN/1ATN_${i}w.pdb"; done
```

Save the following as `score.py` in that directory:

```python
import json
import sys
from time import perf_counter

if sys.argv[1] == "dockq":
    from DockQ.DockQ import load_PDB, run_on_all_native_interfaces
else:
    from fast_dockq.DockQ import load_PDB, run_on_all_native_interfaces

paths = [f"1ATN_{i}w.pdb" for i in range(1, 11)]
mapping = {"A": "A", "B": "B"}
start = perf_counter()
native = load_PDB("1ATN.pdb")
scores = []
for path in paths:
    interfaces, total = run_on_all_native_interfaces(load_PDB(path), native, mapping)
    assert list(interfaces) == ["AB"]
    scores.append(float(total))
print(json.dumps([perf_counter() - start, scores]))
```

Use the Python environment containing both packages, and set `cpu` to an available CPU (0 in the measured run). The first pair warms the filesystem cache; use the remaining five times per tool.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
cpu=0
for round in {0..5}; do
  tools=(dockq fast)
  if (( round % 2 )); then tools=(fast dockq); fi
  for tool in "${tools[@]}"; do taskset -c "$cpu" python score.py "$tool"; done
done
```

---

## 1. Numerical Parity vs Official DockQ v2.1.3

Command: `python3 scripts/verify_parity.py` (compares JSON outputs of `dockq-chainmap` vs official `DockQ`).

- **11 / 11 cases passed**
- Integer contact counts (`nat_correct`, `nat_total`, `nonnat_count`, `model_total`, `clashes`, `len1`, `len2`), interface ordering, and winning `best_mapping_str`: **100% exact match**
- Overall worst floating-point deviation (`GlobalDockQ`, `DockQ`, `iRMSD`, `LRMSD`, `fnat`, `fnonnat`, `F1`): **`4.44e-05`** (due to 64-bit SVD in `dockq-chainmap` vs 32-bit `float32` SVD in BioPython's `SVDSuperimposer`)

| Case | Winning Mapping | Interfaces | Max Float Diff | Status |
|---|---|---:|---:|---|
| `1A2K` default | `BAC:ABC` | 3 | `4.44e-05` | PASS |
| `1A2K --no_align` | `BAC:ABC` | 3 | `4.44e-05` | PASS |
| `dimer_dimer` | `ABLH:ABLH` | 4 | `2.42e-06` | PASS |
| `model/native --allowed_mismatches 1` | `AB:AB` | 1 | `2.66e-05` | PASS |
| `1EXB` full 8-chain (576 combos) | `BACDFHEG:ABDCEGFH` | 16 | `1.16e-05` | PASS |
| `1EXB --mapping AB*:BA*` | `ABCDFHEG:BADCEGFH` | 16 | `1.16e-05` | PASS |
| `1EXB --mapping :ABC` | `ABC:ABC` | 2 | `2.03e-06` | PASS |
| `1EXB --mapping ABCDEFGH:BADCFEHG` | `ABCDEFGH:BADCFEHG` | 16 | `1.16e-05` | PASS |
| `1EXB` PDB `--mapping DH:AE` | `DH:AE` | 1 | `1.33e-05` | PASS |
| `1EXB` mmCIF.gz `--mapping DH:AE` | `DH:AE` | 1 | `1.33e-05` | PASS |
| `6qwn` mmCIF.gz `--capri_peptide` | `AF:BG` | 1 | `1.57e-06` | PASS |

## Recorded full-CLI timing on 1EXB

The headline compares two historical end-to-end measurements on the eight-chain
PDB example (576 candidate mappings). DockQ 2.1.3 took 5,311.7 ms (best of two
process runs). In a subsequent eight-thread run, the optimized Rust release
CLI took 22.0 ms (median of three runs after warm-up, exhaustive search).
The rounded timings give approximately 241×. The winning mapping was
`BACDFHEG:ABDCEGFH`, with a mean DockQ of 0.852 over 16 native interfaces.

To repeat the comparison on your machine, run the following from the repository
root with Rust and Python 3.12 installed:

```bash
git clone https://github.com/wallnerlab/DockQ.git reference/DockQ
git -C reference/DockQ checkout 75db7ab4f6b824c70d120c5f620582e164ed5479
python3.12 -m venv .venv
.venv/bin/python -m pip install ./reference/DockQ
cargo build --release
python3 scripts/verify_parity.py
bash scripts/benchmark.sh
```

Read the `1EXB (8 chains, 576 combos, PDB)` row for the full mapping search.

On 2026-12-11 the commands above passed all 11 parity cases (maximum absolute difference 4.44e-05). The eight-thread 1EXB timing was 5,748.01 ms for DockQ 2.1.3 and 35.87 ms for fast-dockq, a 160.2× speedup in this run on the Xeon Silver 4310 with Rust 1.100.1 and Python 3.12.3.
