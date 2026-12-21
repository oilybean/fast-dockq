# fast-dockq: Faster DockQ v2 scoring

fast-dockq ran all six official DockQ examples **37–181× faster than DockQ v2** as a full CLI on eight CPU cores. On two larger chain-mapping searches it finished in about 20 ms and 8 ms, where DockQ v2 took 72 s on one and was still searching the other after 60 s. Across 11 validation configurations covering five official example pairs, its scores matched DockQ v2 within 0.0001.

[Benchmarks](https://github.com/oilybean/fast-dockq/blob/main/BENCHMARKS.md) · [Implementation notes and scoring fixes](https://github.com/oilybean/fast-dockq/blob/main/FIXES.md)

**Full CLI time on eight inputs (8 CPU cores)**

![Full CLI time for official DockQ 2.1.3 and fast-dockq on eight inputs. DockQ time divided by fast-dockq time is 83.0× for 1A2K, 44.2× for dimer_dimer, 36.7× for model/native, 181.2× for 1EXB, 51.9× for 6QWN, 124.4× for 1HHO/2HHB, 3,461× for 10CZ and over 7,775× for T1219v1.](https://raw.githubusercontent.com/oilybean/fast-dockq/main/docs/assets/dockq-vs-fast-dockq-cli.png)

Each time covers a fresh process from startup through parsing, chain mapping, scoring and output. Both tools selected the same chain mapping wherever DockQ finished. 10CZ is a perturbed, relabelled eight-chain reference, and T1219v1 is a ten-chain CASP16 submission. [Timing method and data](https://github.com/oilybean/fast-dockq/blob/main/FIXES.md#from-official-dockq-to-fast-dockq)

In a Python batch with a fixed chain mapping, fast-dockq scored ten 1ATN docking models about 20× faster than DockQ v2 on eight cores. [Batch timing](https://github.com/oilybean/fast-dockq/blob/main/BENCHMARKS.md#scoring-10-protein-docking-models)

## Install

```bash
python -m pip install fast-dockq
```

This installs the `fast_dockq` Python package and the `fast-dockq` command. You need Python 3.9 or later. Prebuilt wheels cover Linux (x86_64 and aarch64), macOS (Intel and Apple silicon) and Windows (x64). On other platforms pip builds from source, which needs Rust and Cargo.

### Install from source

Build from a checkout to get the native CLI binary or to run the parity checks. You need Python 3.9 or later, Rust and Cargo, and Git. The shell examples below use Bash on Linux or macOS. Run the source-build commands in later sections from the repository root with the virtual environment active.

```bash
git clone https://github.com/oilybean/fast-dockq.git
cd fast-dockq
python3 -m venv .venv
source .venv/bin/activate
python -m pip install .
```

## Python quick start

Download the official three-chain 1A2K model and reference using curl.

```bash
mkdir -p example_inputs
base=https://raw.githubusercontent.com/wallnerlab/DockQ/75db7ab4f6b824c70d120c5f620582e164ed5479/examples
for file in 1A2K_r_l_b.model.pdb 1A2K_r_l_b.pdb; do
  curl -fsSL "$base/$file" -o "example_inputs/$file"
done
```

Then score the model with automatic chain mapping.

```python
import fast_dockq

model_path = "example_inputs/1A2K_r_l_b.model.pdb"
native_path = "example_inputs/1A2K_r_l_b.pdb"
result = fast_dockq.score(model_path, native_path, n_cpu=8)
print(f"{result['GlobalDockQ']:.3f}", result["best_mapping_str"])
# 0.653 BAC:ABC
```

### Use an existing DockQ script

The official DockQ 2.1.3 fixed-map Python example works by changing **just the import line**. [Original example](https://github.com/wallnerlab/DockQ/blob/75db7ab4f6b824c70d120c5f620582e164ed5479/README.md#L213-L226)

```diff
-from DockQ.DockQ import load_PDB, run_on_all_native_interfaces
+from fast_dockq.DockQ import load_PDB, run_on_all_native_interfaces
```

Here is a complete call using the downloaded files.

```python
from fast_dockq.DockQ import load_PDB, run_on_all_native_interfaces

model = load_PDB("example_inputs/1A2K_r_l_b.model.pdb")
native = load_PDB("example_inputs/1A2K_r_l_b.pdb")
interfaces, total = run_on_all_native_interfaces(
    model, native, chain_map={"A": "A", "B": "B"}
)
print(f"{interfaces['AB']['DockQ']:.5f}")
# 0.94254
```

In `chain_map`, each key is a native chain and its value is the corresponding model chain. `total` is the sum of interface DockQ scores. For automatic mapping with DockQ's JSON fields, use `fast_dockq.DockQ.score(model_path, native_path)` and serialize the result with `json.dump`.

The compatible loader returns a Rust-backed structure with `chain_ids` and `path`. Scripts that traverse Bio.PDB atoms or residues still need the upstream loader.

## Command-line quick start

Installing the Python package also installs a `fast-dockq` command with the same options. Run it on the downloaded example.

```bash
fast-dockq example_inputs/1A2K_r_l_b.model.pdb example_inputs/1A2K_r_l_b.pdb --n_cpu 8 --short --json result.json
```

That command starts a Python interpreter before it reaches the Rust code. For the shortest start-up time, which is what the CLI timings in this README measure, build the native binary from a source checkout and call it directly.

```bash
cargo build --release
./target/release/fast-dockq example_inputs/1A2K_r_l_b.model.pdb example_inputs/1A2K_r_l_b.pdb --n_cpu 8 --short --json result.json
```

The first output line is followed by one line per interface.

```text
Total DockQ over 3 native interfaces: 0.653 with BAC:ABC model:native mapping
```

Read the mapping column by column. Model chain B maps to native chain A, model A to native B, and model C to native C. Automatic mapping uses exact branch and bound (BnB) by default.

## Score multiple models

For several predictions of the same complex, `score_one_vs_many` loads the native structure once and distributes models across Rust threads. Replace the paths below with your model files.

```python
import fast_dockq

outcomes = fast_dockq.score_one_vs_many(
    "native.pdb", ["model1.pdb", "model2.pdb"], n_cpu=8
)
for outcome in outcomes:
    if "error" in outcome:
        print(outcome["error"])
    else:
        result = outcome["result"]
        print(result["model"], result["GlobalDockQ"])
```

For pairs with different references, use `fast_dockq.score_pairs([("model1.pdb", "native1.pdb"), ("model2.pdb", "native2.pdb")], n_cpu=8)`.

The CLI also supports batch scoring.

```bash
./target/release/fast-dockq batch --native native.pdb --models_dir ./models --sort --n_cpu 8 --format json -o results.json
```

## Scoring options

These examples use your own model and native files. `--mapping` takes model chains on the left and native chains on the right.

```bash
# Constrain chain assignments and optimize the remaining chains
./target/release/fast-dockq model.pdb native.pdb --mapping 'AB*:BA*'

# Use the CAPRI peptide scoring cutoffs
./target/release/fast-dockq model.cif.gz native.cif.gz --capri_peptide

# Score small molecules, selecting native chains A, B, E, F and G
./target/release/fast-dockq 1HHO_hem.cif 2HHB_hem.cif --small_molecule --mapping :ABEFG
```

Python accepts the corresponding arguments, such as `capri_peptide=True` or `small_molecule=True, mapping=":ABEFG"`.

### Numerical precision

The default uses double-precision superposition. Use `--float32-compat` for single-precision backbone superposition and RMSD in protein, peptide or nucleic-acid scoring. Python accepts `float32_compat=True` on `score`, `score_pairs` and `score_one_vs_many`. Small-molecule symmetry scoring uses its existing calculation.

In the 11 reference validation configurations, compatibility mode matches DockQ 2.1.3 CLI stdout byte for byte. Unrounded metrics can differ between SVD implementations, and nearly tied scores can produce a different winning mapping. [Precision and score agreement](https://github.com/oilybean/fast-dockq/blob/main/BENCHMARKS.md)

## Search options

fast-dockq selects the sequence-compatible chain mapping with the largest sum of native-interface DockQ scores. With a fixed interface set, this also maximizes **GlobalDockQ**, the mean over those interfaces. Unrestricted BnB proves the optimum for the mapping objective.

- `--search exhaustive` evaluates every candidate mapping. In Python, use `search="exhaustive"`.
- `--search bnb --time_limit 5` gives the mapping search a five-second budget. Structure loading and interface preparation also contribute to the full CLI time.
- `--search bnb --certify_capri` allows early stopping when both bounds fall in the same GlobalDockQ quality band. The thresholds are 0.23, 0.49 and 0.80. Use this option when every candidate mapping scores the same number of interfaces.

When `exact` is false, `GlobalDockQ` is the score of the best mapping found. With that fixed interface count, `GlobalDockQ_UB` bounds the optimum from above, and a non-null `certified_capri_class` identifies the quality band containing the optimum.

```python
import fast_dockq

result = fast_dockq.score(
    "model.pdb", "native.pdb", search="bnb",
    time_limit=5.0, certify_capri=True, n_cpu=8,
)
print(result["GlobalDockQ"], result["GlobalDockQ_UB"], result["exact"])
print(result["certified_capri_class"])
```

Use `DOCKQ_PROFILE=1` before a CLI command to report phase timings. [Search performance and implementation](https://github.com/oilybean/fast-dockq/blob/main/FIXES.md#finding-the-best-mapping-with-branch-and-bound)

## Ligand scoring

`LigandScorer` computes lDDT-PLI and BiSyRMSD for many poses of one reference, and
chooses the matching those metrics are defined over rather than guessing it. The whole
target -- which atoms are a ligand, its binding site, its superposition anchors, which
ligands are copies of one molecule, their automorphisms, and which polymer chains are
interchangeable -- is compiled once from the reference file, with no Python chemistry
library involved.

```python
import numpy as np
from fast_dockq import LigandScorer

scorer, info = LigandScorer.from_file("reference.cif")

# poses: [n_poses, n_atoms, 3] float32, in info["coords"] atom order
lddt_pli, bisy_rmsd, chains, copies, nodes, proved = scorer.solve(poses, threads=8)
```

`solve` optimises jointly over the chain permutation, the assignment of interchangeable
ligand copies and each ligand's automorphisms, and returns the mapping it chose along
with `proved`, which says whether the optimum was certified rather than merely the best
found within the budget. Pass `time_limit` to bound the search.

`proved` certifies the optimum over the symmetry you handed in, which is as good as the
automorphisms you passed. If those came from matching a reference ligand against itself,
they are a group, and a tool that instead matches the reference against each pose -- as
peppr does, reading stereochemistry off the conformer -- can use a correspondence that is
not in it. The certificate is then still honest about the search and still says nothing
about that tool's answer. Element-labelled automorphisms do not have this problem,
because they do not depend on coordinates at all.

`score` is the cheaper path and is **not** the same answer: it holds the polymer chains
at the reference atom order. That is the wrong correspondence whenever a predictor puts
a ligand on the twin of the chain that holds it in the reference -- a homodimer then
scores against an empty site, lDDT-PLI 0 where the answer is 0.96. Use `score` only when
no chain is interchangeable, or when a fixed mapping is what you are after; it warns if
`set_chains` has said otherwise.

To drive the scorer from a target compiled elsewhere, build it atom by atom with
`LigandScorer(reference)`, `add_ligand(...)` and `set_chains(...)`; `ligand_automorphisms`
enumerates a ligand's symmetry from its bonds and element labels.

How often the matching changes the score, measured on PoseBusters:
[Benchmarks](https://github.com/oilybean/fast-dockq/blob/main/BENCHMARKS.md#ligand-scoring-how-often-the-matching-decides-the-score)

## Development and verification

The workspace has three crates.

- `crates/dockq-core` implements parsing, scoring, mapping and batch evaluation.
- `crates/dockq-cli` provides the CLI and batch subcommand.
- `crates/dockq-py` provides the Python bindings and DockQ compatibility API.

To run parity checks from a fresh checkout, first prepare the pinned official implementation and fixtures. These commands assume the `.venv` created above is active and `reference/DockQ` does not yet exist.

```bash
mkdir -p reference
git clone https://github.com/wallnerlab/DockQ.git reference/DockQ
git -C reference/DockQ checkout 75db7ab4f6b824c70d120c5f620582e164ed5479
python -m pip install ./reference/DockQ
cargo build --release
python -m pip install --force-reinstall .

python scripts/verify_parity.py
python scripts/verify_python_api.py
python scripts/verify_ligand_api.py
bash scripts/verify_parity.sh --float32-compat
```

The 11 parity configurations cover five official example pairs with different alignment, mapping and file-format settings. The Python checks also cover small-molecule scoring and batch results.

For development checks, run the following from the repository root.

```bash
cargo fmt --all -- --check
cargo clippy --all-targets -- -D warnings
cargo test
cargo fmt --manifest-path crates/dockq-py/Cargo.toml -- --check
cargo check --manifest-path crates/dockq-py/Cargo.toml
```
