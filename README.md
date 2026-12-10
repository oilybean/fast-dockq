# dockq-chainmap

Fast, standalone Rust implementation of **DockQ v2** for biomolecular docking evaluation and multimer chain-mapping search, structured as a PyO3-ready core library (`dockq-core`), a drop-in CLI (`dockq-chainmap`), and Python bindings (`dockq_chainmap`).

## Workspace Layout

```
crates/
├── dockq-core/       # Pure Rust core library (zero unsafe)
│   ├── parser/       # Streaming PDB & mmCIF (.gz) parsers matching DockQ v2 / BioPython semantics
│   ├── structure     # Contiguous f32 coordinates, per-residue bounding spheres, sorted backbone indices, HetAtom
│   ├── align         # Integer-scaled Gotoh affine-gap global aligner (identical-sequence O(n) fast path)
│   ├── kabsch        # 64-bit SVD Kabsch superposition (nalgebra)
│   ├── contacts      # Bounding-sphere pruned sparse pair caches + 1-bit native contact bitset + O(1) index slicing
│   ├── scoring       # Cached chain-pair preparation (backbone + receptor Kabsch) & DockQ/iRMSD/LRMSD/fnat/F1
│   ├── small_molecule # Covalent bond graph + 1-WL / incremental-RMSD-pruned exact graph isomorphism LRMSD
│   ├── bnb           # Exact Branch-and-Bound solver (GLB / Hungarian LAP, inner-LAP, dual RC pruning, [LB, UB])
│   ├── chainmap      # Parallel unique-interface scoring + flat Vec<f64> zero-alloc Rayon DFS (Exhaustive / BnB)
│   └── batch         # Parallel `score_one_vs_many` (native parsed once) & `score_pairs`
├── dockq-cli/        # Drop-in CLI binary (`dockq-chainmap`) with `batch` subcommand
└── dockq-py/         # PyO3 Python bindings (`dockq_chainmap`) built via maturin
```

## Implemented Optimizations & Search Modes

1. **Per-chain-pair alignment, sparse contact & receptor Kabsch caching (`#1`)**:
   - Undirected native/model chain-pair contact & interface caches built once in parallel with bounding-sphere pruning.
   - O(1) inverse-index slicing handles unequal chain lengths and missing residues without recomputing heavy-atom distances.
   - Pre-extracted aligned backbone atoms and per-`(model, native)` chain-pair receptor Kabsch transforms eliminate redundant SVDs during `LRMSD`.
2. **Native interface pre-filtering (`#2`)**:
   - Non-contacting native chain pairs (`nat_total == 0`) are dropped before building the score table.
3. **Flat score table + zero-allocation Rayon-parallel DFS (`#3`, default `--search exhaustive`)**:
   - Contiguous `Vec<f64>` score table (`edges × M × M`) and zero-allocation parallel recursive DFS with deterministic first-wins lexicographic tie-breaking.
4. **Exact Branch-and-Bound + Gilmore–Lawler Bound (`--search bnb`, `#4`)**:
   - Max-back-degree variable ordering + multi-start Greedy/2-opt incumbent seeding (`< 0.1 ms`).
   - Incremental crossing-edge contribution matrix with `u64` bitmask state tracking.
   - Two-stage exact upper bound: fast Stage-1 grouped crossing bound (~50 ns) followed by **Stage-2 Gilmore–Lawler Bound (zero-alloc stack Hungarian LAP)** with **collision-free inner-LAP** for remaining free edges.
   - **Exact dual reduced-cost child pruning & LAP-guided branching** using Hungarian dual potentials at zero extra LAP solves.
   - **Certified `[LB, UB]` intervals & CAPRI early certification**: `--time_limit <SECS>` returns mathematically certified `[GlobalDockQ, GlobalDockQ_UB]` (`exact: false` if unproved); `--certify_capri` exits early as soon as `[LB, UB]` falls inside a single GlobalDockQ quality band (`< 0.23` Incorrect, `[0.23, 0.49)` Acceptable, `[0.49, 0.80)` Medium, `>= 0.80` High), e.g., certifying 20–24-mer `Incorrect` models at the root node.

## Usage

```bash
cargo build --release

# Standard evaluation (default: --search exhaustive)
./target/release/dockq-chainmap model.pdb native.pdb

# Short output, JSON export, thread count, and profiling
DOCKQ_PROFILE=1 ./target/release/dockq-chainmap model.pdb native.pdb --short --n_cpu 8 --json out.json

# Mapping constraints, CAPRI peptide, and small molecules
./target/release/dockq-chainmap model.pdb native.pdb --mapping AB*:BA*
./target/release/dockq-chainmap model.cif.gz native.cif.gz --capri_peptide
./target/release/dockq-chainmap 1HHO_hem.cif 2HHB_hem.cif --small_molecule --mapping :ABEFG

# Exact Branch-and-Bound for large multimers (with optional time budget / CAPRI class certification)
./target/release/dockq-chainmap model.pdb native.pdb --search bnb --n_cpu 8
./target/release/dockq-chainmap model.pdb native.pdb --search bnb --certify_capri --time_limit 5.0

# Parallel batch mode (native parsed once)
./target/release/dockq-chainmap batch --native native.pdb --models_dir ./models --search bnb --sort --n_cpu 8
./target/release/dockq-chainmap batch --pairs_from pairs.txt --format json -o results.json
```

Use `--float32-compat` for single-precision backbone superposition and RMSD in protein/peptide or nucleic-acid scoring. The default retains double-precision superposition. The option is available on the single-pair and batch CLI and as `float32_compat=True` on Python's `score`, `score_pairs`, and `score_one_vs_many`. Small-molecule symmetry scoring uses its existing calculation.

In the 11 official regression examples, the compatibility mode matches DockQ 2.1.3 CLI stdout byte for byte. Unrounded metrics can differ between SVD implementations. When two candidate mappings have nearly equal scores, the compatibility mode can select a different mapping from official DockQ, as observed for two CASP16 models. See the [fixed-mapping comparison](BENCHMARKS.md#official-dockq-fixed-mapping-check). Reproduce the text comparison with `bash scripts/verify_parity.sh --float32-compat` after building the release CLI and installing the reference executable at `.venv/bin/DockQ`.

### Python API (`dockq_chainmap`, PyO3)

Build & install into your active virtualenv:

```bash
maturin develop --release -m crates/dockq-py/Cargo.toml
```

```python
import dockq_chainmap as dcm

# Single pair (protein, nucleic acid, peptide, or small molecule)
res = dcm.score("model.pdb", "native.pdb", n_cpu=8)
res_bnb = dcm.score(
    "model.pdb",
    "native.pdb",
    search="bnb",
    certify_capri=True,
    time_limit=5.0,
    n_cpu=8,
)
print(res_bnb["GlobalDockQ"], res_bnb["GlobalDockQ_UB"], res_bnb["exact"], res_bnb["certified_capri_class"])

res_sm = dcm.score("1HHO_hem.cif", "2HHB_hem.cif", small_molecule=True, mapping=":ABEFG")

# Parallel batch (GIL released, native parsed once)
outcomes = dcm.score_one_vs_many("native.pdb", ["m1.pdb", "m2.pdb"], search="bnb", n_cpu=8)
pair_outcomes = dcm.score_pairs([("m1.pdb", "n1.pdb"), ("m2.pdb", "n2.pdb")], n_cpu=8)

# Drop-in DockQ-style API
model = dcm.load_PDB("model.pdb")
native = dcm.load_PDB("native.pdb")
ifaces, total_dockq = dcm.run_on_all_native_interfaces(model, native, chain_map={"A": "A", "B": "B"})
```

## Highlights

Full tables, protocols, and caveats are recorded in [BENCHMARKS.md](BENCHMARKS.md).

- **Reference parity**: **11 / 11** official `DockQ v2.1.3` test cases pass with 100% identical integer contact counts, interface ordering, and mappings (max floating-point diff `4.44e-05`), plus byte-for-byte CLI parity on `--small_molecule` (`1HHO_hem` vs `2HHB_hem`).
- **Exact GLB-BnB scaling**:
  - **Stage 4 (32 models, `A6`–`A14`, 8 cores)**: **32 / 32** solved in **0.99 s** total (7.2× faster than `../tmp/dockq_cli_bnb`).
  - **All 8 `A14` homomers (`8.72 × 10^10` permutations)**: `A14_13KK_low` drops from **144.3M → 5,545 nodes** (`0.055 s`, ~130× vs `../tmp/dockq_cli_bnb`).
  - **Giant homomers (`A16`, `A20`, `A24` Ferritin — up to `6.2 × 10^23` permutations)**: all **12 / 12** finish in **`< 0.2 s`** with `--certify_capri` (`A24_1AEW_med` exact in `0.179 s`; `A20_5I55_low` & `A24_1AEW_low` root-certified `Incorrect` at node 1).
  - **1-core ablation** (`A14_13KK_low` / `A24_1AEW_med`): GLB + collision-free inner-LAP + dual reduced-cost pruning reduces visited nodes from `144.3M → 4,314` (`259.3 ms`) on `A14_13KK_low` and turns `>60 s` timeouts into `48.1 ms` (`125` nodes) on `A24_1AEW_med`.
- **CASP16 mapping-transfer & end-to-end CLI study (9 targets / 8 unique PDB entries)**: See [BENCHMARKS.md Section 6](BENCHMARKS.md#6-casp16-mapping-transfer-and-cli-timing) for the full-native-denominator and sensitivity analyses of reusing OpenStructure (`QS-score`) or US-align (`TM-score`) mappings for GlobalDockQ, together with pinned 1-core end-to-end CLI wall-time comparisons.

## Verification & Validation

```bash
cargo fmt --all -- --check
cargo clippy --all-targets -- -D warnings
cargo test
cargo fmt --manifest-path crates/dockq-py/Cargo.toml -- --check
cargo check --manifest-path crates/dockq-py/Cargo.toml
python3 scripts/verify_parity.py          # 11/11 official DockQ v2 cases
```
