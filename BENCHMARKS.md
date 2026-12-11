# Verification & Benchmark Results

All measurements below were recorded on the same machine:

- **Hardware**: Intel Xeon Silver 4310 @ 2.10 GHz (24 hardware threads)
- **Toolchain**: Rust 1.100.1 (`--release`, `opt-level = 3`, `lto = "thin"`, `codegen-units = 1`)
- **Reference oracle**: Official `bjornwallner/DockQ` v2.1.3 (Python 3.12 + compiled Cython `operations`)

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
