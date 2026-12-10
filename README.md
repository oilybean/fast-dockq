# Same results as DockQ v2, 241× faster

On the eight-chain 1EXB example, the recorded end-to-end times were 5.31 s for DockQ 2.1.3 and 22 ms for ExactDockQ with eight threads. Across the 11 reference cases, winning mappings, interface order and integer counts matched, with absolute differences below 0.0001 for floating-point scores. [Benchmark results](BENCHMARKS.md)

ExactDockQ finds the sequence-compatible chain mapping that maximizes **GlobalDockQ**, the mean DockQ score across native interfaces in a multimer. Its Rust command-line tool is `dockq-chainmap`. Use `--search bnb` for exact branch-and-bound search. The default search enumerates mappings exhaustively.

## Try the 1EXB example

With Rust, Cargo and curl installed, run these commands from the repository root. They build the CLI and download the eight-chain model and reference from a pinned revision of the upstream DockQ examples.

```bash
cargo build --release
base=https://raw.githubusercontent.com/bjornwallner/DockQ/75db7ab4f6b824c70d120c5f620582e164ed5479/examples
for file in 1EXB_r_l_b.model.pdb 1EXB_r_l_b.pdb; do
  curl -fsSL "$base/$file" -o "$file"
done
target/release/dockq-chainmap 1EXB_r_l_b.model.pdb 1EXB_r_l_b.pdb --search bnb --n_cpu 1 --short
```

Expected first line, followed by one line per interface:

```text
Total DockQ over 16 native interfaces: 0.852 with BACDFHEG:ABDCEGFH model:native mapping
```

Read the mapping column by column: model chain B maps to native chain A, model chain A to native chain B, and so on. The score is the optimal GlobalDockQ rounded to three decimals.

## Performance

On the low-quality 14-chain 13KK model, two configurations of the same release CLI used one thread and returned the same exact score (GlobalDockQ 0.089 at displayed precision). Both used chain ordering and a greedy initial mapping refined by pairwise swaps.

| Branch-and-bound configuration | Visited nodes | Search time | End-to-end CLI time |
|---|---:|---:|---:|
| Edge-wise upper bound | 144,296,470 | 30.670 s | 30.713 s |
| Assignment bounds and reduced-cost pruning | 4,314 | 0.259 s | 0.302 s |

That is about **102× faster end to end on this input**. The baseline exceeded 30 seconds and was timed once. The full solver time is the median of three runs after warm-up.

In a separate eight-thread benchmark on 12 perturbed 16-, 20- and 24-chain homomers, every run finished in under 0.2 s end to end. Ten runs established the exact score. On the two low-quality 20- and 24-chain inputs, class-based stopping certified GlobalDockQ below 0.23 while leaving the exact score unresolved. [Benchmark protocols and results](BENCHMARKS.md)

## Search options

- `--search bnb` precomputes interface scores and prunes partial mappings using upper bounds. With unrestricted search it returns a proven optimum.
- `--search bnb --time_limit 5` sets a five-second search budget. If `exact` is false, `GlobalDockQ` is the score of the best mapping found and `GlobalDockQ_UB` bounds the optimum from above.
- `--search bnb --certify_capri` allows early stopping when both bounds fall in the same GlobalDockQ quality band. The thresholds are 0.23, 0.49 and 0.80.

## CLI examples

```bash
cargo build --release

# Standard evaluation (default: --search exhaustive)
./target/release/dockq-chainmap model.pdb native.pdb

# Short output, JSON export, thread count, and profiling
DOCKQ_PROFILE=1 ./target/release/dockq-chainmap model.pdb native.pdb --short --n_cpu 8 --json out.json

# Mapping constraints, CAPRI peptide, and small molecules
./target/release/dockq-chainmap model.pdb native.pdb --mapping 'AB*:BA*'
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

## Verification & Validation

```bash
cargo fmt --all -- --check
cargo clippy --all-targets -- -D warnings
cargo test
cargo fmt --manifest-path crates/dockq-py/Cargo.toml -- --check
cargo check --manifest-path crates/dockq-py/Cargo.toml
python3 scripts/verify_parity.py          # 11/11 official DockQ v2 cases
```
