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

---

## 2. Speedup vs Official Python DockQ v2.1.3 (Full CLI)

Command: `bash scripts/benchmark.sh` (before `#1` sparse pair caching; with `#1–#3`, `1EXB` dropped further to `22 ms`).

| Case | Official Python DockQ v2 | `dockq-chainmap` (initial port) | `dockq-chainmap` (`#1–#3`, 8c) | Speedup vs Python |
|---|---:|---:|---:|---:|
| `1A2K` (3 chains, 2 combos, PDB) | 658.4 ms | 11.1 ms | — | 59.2× |
| `dimer_dimer` (4 chains, 1 combo, PDB) | 612.4 ms | 22.3 ms | — | 27.4× |
| `1EXB` (8 chains, 576 combos, PDB) | 5,311.7 ms | 50.6 ms | **22.0 ms** | **241×** |
| `1EXB` mmCIF.gz (`--mapping DH:AE`) | 427.1 ms | 13.9 ms | — | 30.8× |
| `6qwn` mmCIF.gz (`--capri_peptide`) | 472.7 ms | 13.9 ms | — | 34.1× |

---

## 3. 1:1 Multimer Benchmark (`H8`–`A12`): `#1–#3` Exhaustive Mode (`--n_cpu 8`)

This table reports the median of three runs after warm-up, with one run for `A12`. The solver used `--search exhaustive`.

Baselines from `../tmp`:
- `tmp_orig`: upstream `aarteixeira/dockq-rs` 0.1.0 binary (`../tmp/dockq_cli_orig`)
- `tmp_opt123`: `aarteixeira/dockq-rs` patched with `#1–#3` (`../tmp/dockq_cli_opt123`)
- `dockq-chainmap`: this from-scratch Rust implementation (`--search exhaustive`)

| Case (Permutations) | Ifaces | `tmp_orig` | `tmp_opt123` | **`dockq-chainmap` (`#1–#3`)** | vs `tmp_opt123` | Fixed `--mapping` | Parity |
|---|---:|---:|---:|---:|---:|---:|---|
| `H8_2E74` (1) | 21 | 0.073s | 0.045s | **0.013s** | **3.50×** | 0.012s | OK |
| `A4B4_1EXB` (576) | 16 | 0.281s | 0.088s | **0.022s** | **3.96×** | 0.020s | OK |
| `A7_1IF0` (5,040) | 9 | 0.455s | 0.030s | **0.009s** | **3.32×** | 0.007s | OK |
| `A8_10CZ` (40,320; unequal len 147–150) | 18 | 1.288s | 0.100s | **0.018s** | **5.51×** | 0.015s | OK |
| `A9_10AM` (362,880) | 9 | 7.936s | 0.127s | **0.035s** | **3.67×** | 0.029s | OK |
| `A10_10IK` (3.63M) | 9 | n/a | 0.105s | **0.041s** | **2.56×** | 0.018s | OK |
| `A11_10IJ` (39.9M) | 10 | n/a | 0.377s | **0.257s** | **1.46×** | 0.019s | OK |
| `A12_10UQ` (479M) | 25 | n/a | 3.941s | **3.366s** | **1.17×** | 0.027s | OK |

### Internal Phase Breakdown (`DOCKQ_PROFILE=1`, `dockq-chainmap --search exhaustive --n_cpu 8`)

| Case | Unique Queries | `native` | `prep` | `table` | `search` | `assemble` | `total_core` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `H8_2E74` | 21 | 1.60 ms | 0.33 ms | 0.10 ms | 0.02 ms | 0.19 ms | 2.23 ms |
| `A4B4_1EXB` | 224 | 1.61 ms | 0.76 ms | 0.37 ms | 0.14 ms | 0.18 ms | 3.06 ms |
| `A7_1IF0` | 378 | 0.69 ms | 0.85 ms | 0.44 ms | 0.27 ms | 0.07 ms | 2.33 ms |
| `A8_10CZ` | 1,008 | 1.68 ms | 0.60 ms | 1.45 ms | 0.47 ms | 0.19 ms | 4.38 ms |
| `A9_10AM` | 648 | 1.39 ms | 1.54 ms | 2.57 ms | 2.32 ms | 0.26 ms | 8.07 ms |
| `A10_10IK` | 810 | 1.10 ms | 0.78 ms | 2.40 ms | 21.01 ms | 0.26 ms | 25.56 ms |
| `A11_10IJ` | 1,100 | 1.52 ms | 1.06 ms | 3.00 ms | 232.35 ms | 0.53 ms | 238.46 ms |
| `A12_10UQ` | 3,300 | 1.88 ms | 1.90 ms | 5.93 ms | 3,326.86 ms | 0.78 ms | 3,337.36 ms |

Key takeaway: With `#1–#3` in place, score-table construction (`native + prep + table`) takes **< 10 ms even on `A12_10UQ` (3,300 unique interfaces)**, leaving pure combinatorial `search` as 98.8% of runtime on `A12` — cleanly isolating the target for `#4` (`--search bnb`).

---

## 4. Small-Molecule (`--small_molecule`) & In-Process PyO3 Batch Benchmarks

The Python batch benchmark used `n_cpu=8` and released the GIL in Rust.

| Workload | Official Python DockQ v2 | `dockq_chainmap` (PyO3 / Rust) | Speedup | Parity |
|---|---:|---:|---:|---|
| **`1A2K` 64-model batch** (in-process, `score_one_vs_many`) | 3,263.5 ms (50.99 ms/pair, fixed map) | **67.8 ms (1.06 ms/pair, auto chainmap)** | **48.1×** | Exact |
| **`1HHO_hem` vs `2HHB_hem`** (`--small_molecule`, HEM+PO4, in-process) | 587.8 ms (fixed map) | **7.84 ms** (auto chainmap) | **75.0×** | Exact (`< 1e-4`) |
| **`1HHO_hem` vs `2HHB_hem`** (`--small_molecule`, full CLI) | ~2,700 ms | **12.0 ms** | **~225×** | Byte-for-byte CLI match |
| **Drop-in `load_PDB` + `run_on_all_native_interfaces`** (`1A2K`) | — | — | — | Diff `2.91e-08` |

---

## 5. Exact Branch-and-Bound (`--search bnb`) Experiments (`A6`–`A14` & CASP16)

The BnB benchmark used `--n_cpu 8` and a 10 s per-model timeout for Stage 4, with 15 s on all eight `A14` models.

Solver (`crates/dockq-core/src/bnb.rs`):
- Max-back-degree variable ordering
- Multi-start Greedy + 2-opt incumbent seeding (`< 0.1 ms`)
- Incremental `contrib[q][b]` crossing matrix with `u64` bitmask `used`
- Two-stage exact upper bound:
  1. Cheap Stage 1 (~50 ns): grouped-by-slot crossing bound `min(row_ub, col_ub)` + unused-pair free-edge bound
  2. **Stage 2 Gilmore–Lawler Bound (GLB / Hungarian LAP)** on zero-alloc stack arrays (`r, c <= 32`), jointly coupling crossing edges and **collision-free inner-LAP** half-split free edges under the 1-to-1 bijection constraint
  3. **Exact Reduced-Cost Child Pruning & LAP-guided branching** using Hungarian dual potentials `(u, v)` at zero extra cost
- Rayon parallel DFS with shared atomic incumbent

### Stage 4 Stratified Budget Suite (32 models: CASP16 `A6`/`A8` + `A7`–`A14`, 10s timeout)

| Implementation | Completed | Total Wall Time | Parity vs Oracle |
|---|---:|---:|---|
| Official Python `DockQ` v2.1.3 *(from `../tmp/dockq-notes.md`)* | 8 / 32 | 285.33 s | 8 / 8 |
| Upstream `aarteixeira/dockq-rs` 0.1.0 *(from `../tmp/dockq-notes.md`)* | 18 / 32 | 175.30 s | 18 / 18 |
| `../tmp/dockq_cli_bnb` (`aarteixeira/dockq-rs` + BnB) | 32 / 32 | 7.14 s | 32 / 32 |
| `dockq-chainmap --search bnb` (baseline BnB) | 32 / 32 | 2.39 s | 32 / 32 |
| `dockq-chainmap --search bnb` (upgraded BnB, no GLB) | 32 / 32 | 1.74 s | 32 / 32 |
| **`dockq-chainmap --search bnb` (+ GLB / Hungarian LAP)** | **32 / 32** | **0.99 s (7.2× vs `tmp_bnb`)** | **32 / 32** |

### All 8 `A14` Homomers (87.2 Billion Permutations, 8 cores)

| Case | `tmp_bnb` | Upgraded BnB (no GLB) | **GLB / LAP BnB** | Nodes (no GLB → GLB) | vs `tmp_bnb` | Status |
|---|---:|---:|---:|---:|---:|---|
| `A14_10SS_sym` | 0.264 s | 0.049 s | **0.049 s** | 2,250 → **2,250** | **5.36×** | OK |
| `A14_10SS_high` | 0.276 s | 0.050 s | **0.046 s** | 2,250 → **2,250** | **6.05×** | OK |
| `A14_10SS_med` | 0.299 s | 0.049 s | **0.050 s** | 10,232 → **2,250** | **5.97×** | OK |
| `A14_10SS_low` | 0.697 s | 0.437 s | **0.050 s** | 12,898,774 → **2,296** (**5,618×**) | **14.05×** | OK |
| `A14_13KK_sym` | 0.060 s | 0.019 s | **0.018 s** | 2,250 → **2,250** | **3.33×** | OK |
| `A14_13KK_high` | 0.062 s | 0.017 s | **0.018 s** | 2,602 → **2,250** | **3.55×** | OK |
| `A14_13KK_med` | 0.066 s | 0.021 s | **0.016 s** | 50,770 → **2,250** | **4.26×** | OK |
| `A14_13KK_low` | 7.169 s | 3.572 s | **0.055 s** (`search 45.4 ms`) | 144,264,490 → **5,545** (**26,017×**) | **~130×** | OK |

### Giant Homomer Stress Suite: `A16` ($2.1 \times 10^{13}$), `A20` ($2.4 \times 10^{18}$), `A24` Ferritin ($6.2 \times 10^{23}$)

The CLI benchmark used `--n_cpu 8` and a 15 s timeout.

| Case | Ifaces | GDQ | `tmp_bnb` | **GLB-BnB v2** | Nodes | Status |
|---|---:|---:|---:|---:|---:|---|
| `A16_1NF4_sym` | 30 | 0.996 | 0.568 s | **0.065 s** | 255 | OK |
| `A16_1NF4_high` | 30 | 0.927 | 0.536 s | **0.064 s** | 255 | OK |
| `A16_1NF4_med` | 30 | 0.452 | 0.536 s | **0.065 s** | 255 | OK |
| `A16_1NF4_low` | 30 | 0.050 | 1.398 s | **0.068 s** | 292 | OK |
| `A20_5I55_sym` | 53 | 0.997 | 0.432 s | **0.035 s** | 399 | OK |
| `A20_5I55_high` | 53 | 0.949 | 0.455 s | **0.034 s** | 399 | OK |
| `A20_5I55_med` | 53 | 0.582 | 1.286 s | **0.053 s** | 399 | OK |
| `A20_5I55_low` (`--certify_capri`) | 53 | `[0.100, 0.135]` | TIMEOUT | **0.026 s** (`search 7.1 ms`) | **1 (root)** | **Certified GlobalDockQ < 0.23** |
| `A24_1AEW_sym` | 72 | 0.997 | 1.807 s | **0.139 s** | 647 | OK |
| `A24_1AEW_high` | 72 | 0.918 | 1.807 s | **0.174 s** | 703 | OK |
| `A24_1AEW_med` | 72 | 0.622 | TIMEOUT | **0.179 s** | 614 | OK |
| `A24_1AEW_low` (`--certify_capri`) | 72 | `[0.056, 0.071]` | TIMEOUT | **0.102 s** (`search 13.1 ms`) | **1 (root)** | **Certified GlobalDockQ < 0.23** |

*(With `--certify_capri`, all 12/12 giant homomer models up to 24-mer Ferritin finish in `< 0.2 s` — either exact GlobalDockQ or mathematically certified `[LB, UB]` with a certified GlobalDockQ threshold class at the root node)*

### GLB-BnB Solver Ablation (1 Core, Exact Search)

Ablation runs used a 60 s timeout and exact CLI search via `DOCKQ_BNB_ABLATION=0..4`, with `--search bnb --n_cpu 1` and no `--certify_capri` or `--time_limit`. Runs used `nice -n 19`, one warm-up, and three timed repeats except runs over 30 s. Reported values are `visited nodes (BnB search time from DOCKQ_PROFILE=1)`. Every completed stage returned the exact same `GlobalDockQ` as the full solver (`matches_full: true`).

| Stage | `A14_13KK_low` (14-mer, GDQ 0.089) | `A14_10SS_low` (14-mer, GDQ 0.039) | `A16_1NF4_low` (16-mer, GDQ 0.050) | `A20_5I55_med` (20-mer, GDQ 0.582) | `A24_1AEW_med` (24-mer, GDQ 0.622) |
|---|---:|---:|---:|---:|---:|
| **0. Basic BnB** *(input order, Stage-1 UB)* | 145,382,152 (28.87 s) | 12,159,452 (2.56 s) | 33,716,329 (9.15 s) | `TIMEOUT >60s` | `TIMEOUT >60s` |
| **1. + ordering & 2-opt** *(max-back-deg + seed)* | 144,296,470 (30.67 s) | 14,351,576 (3.50 s) | 23,935,522 (6.39 s) | 2,953,732 (1.71 s) | `TIMEOUT >60s` |
| **2. + GLB** *(Hungarian LAP, plain half-split)* | 99,441 (816.2 ms) | 310 (5.7 ms) | 620 (10.5 ms) | 551 (22.9 ms) | 1,889 (116.8 ms) |
| **3. + collision-free inner-LAP** *(free edges)* | 10,909 (607.5 ms) | 263 (23.5 ms) | 571 (37.1 ms) | 551 (173.1 ms) | 1,520 (550.7 ms) |
| **4. + dual RC pruning & LAP order** *(full)* | **4,314** (**259.3 ms**) | **197** (15.7 ms) | **292** (33.9 ms) | **399** (153.4 ms) | **125** (**48.1 ms**) |

Key observations:
- **GLB (Stage 2)** eliminates 1-to-1 bijection violations in the relaxation, cutting search trees by **$1{,}451\times$–$61{,}723\times$** over Stage 0/1 and bringing 20-mer/24-mer search from `>60 s` timeouts down to milliseconds.
- **Collision-free inner-LAP + dual reduced-cost pruning (Stages 3–4)** strictly tighten the search tree on every benchmark (`99,441 → 4,314` nodes on `A14_13KK_low`, `1,889 → 125` nodes on `A24_1AEW_med`). On easy trees already under ~600 nodes (`A14_10SS_low`, `A16_1NF4_low`, `A20_5I55_med`), the per-node inner-LAP adds ~10–150 ms overhead; on harder trees (`A14_13KK_low`, `A24_1AEW_med`), the dual reduced-cost pruning makes Stage 4 both **smallest in node count** and **fastest in wall time** (`259.3 ms` and `48.1 ms`).

---

## 6. CASP16 mapping transfer and CLI timing

All 1,090 selected model records across 9 targets (8 unique PDB entries; `T1228v1o` and `T1239v1o` share crystal structure `9DXD` and are dependent observations) were checked. 1,090 returned a sequence-constrained exact DockQ baseline and 0 failed.

### Definitions & Study Protocol
- **Mapping-transfer loss ($\Delta$)**: OpenStructure (QS-score) and US-align (TM-score) optimize their own structural objectives rather than DockQ. For each model, we define the signed difference $\Delta = \text{GlobalDockQ}(\text{exact DockQ-optimal mapping}) - \text{GlobalDockQ}(\text{tool mapping})$ when a tool's mapping is reused for DockQ scoring. Positive $\Delta$ measures mapping-transfer loss.
- **Primary & sensitivity analyses**: The primary analysis (`Full native denominator`) averages over all native interfaces defined by native self-comparison, treating any unmapped native interface from a partial mapping as `DockQ = 0`. Sensitivity analyses report `Complete mappings only` (excluding partial mappings) and `Evaluated interfaces only` (DockQ's default denominator over mapped interfaces).
- **Negative $\Delta$ retention**: Negative $\Delta$ values are retained rather than clipped. In US-align, sequence-unconstrained structural alignment can map heteromer chains across different sequence groups (outside DockQ's sequence-constrained search space), occasionally raising the resulting DockQ above the sequence-constrained optimum.
- **Threshold class changes**: Class changes count crossings of the GlobalDockQ thresholds `0.23`, `0.49`, and `0.80` (not an official CAPRI manual/committee assessment).

### Pooled Mapping-Transfer Loss Summary (9 Targets, 8 Unique PDB Entries)

| Mapping | Analysis | $N$ | $\Delta > 10^{-4}$ | $\Delta \ge 0.01$ | $\Delta \ge 0.05$ | $\Delta \ge 0.10$ | $\Delta < -10^{-4}$ | Min $\Delta$ | Max $\Delta$ | Class changes | Top-1 changes | Discordant / Comparable |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| OST QS-score | Full native denominator (primary) | 1090 | 583 | 120 | 1 | 0 | 0 | 0.00000 | 0.05672 | 19 | 1 / 9 | 4031 / 71325 (5.65%) |
| OST QS-score | Complete mappings only | 1090 | 583 | 120 | 1 | 0 | 0 | 0.00000 | 0.05672 | 19 | 1 / 9 | 4031 / 71325 (5.65%) |
| OST QS-score | Evaluated interfaces only | 1090 | 583 | 120 | 1 | 0 | 0 | -0.00000 | 0.05672 | 19 | 1 / 9 | 4031 / 71325 (5.65%) |
| US-align TM-score | Full native denominator (primary) | 1090 | 739 | 356 | 255 | 194 | 6 | -0.02766 | 0.45100 | 34 | 1 / 9 | 7815 / 71325 (10.96%) |
| US-align TM-score | Complete mappings only | 934 | 584 | 221 | 139 | 91 | 5 | -0.02766 | 0.45100 | 28 | 1 / 9 | 5936 / 58007 (10.23%) |
| US-align TM-score | Evaluated interfaces only | 1090 | 598 | 233 | 146 | 97 | 147 | -0.71481 | 0.45100 | 155 | 4 / 9 | 9691 / 71325 (13.59%) |

### Per-Target Coverage & Mapping-Transfer Breakdown (Primary: Full Native Denominator)

| Target | PDB | Stoich. | $N$ | Exact fail | OST ok / partial | OST ($\Delta>10^{-4}$ / $\ge0.01$ / Max $\Delta$ / Class $\Delta$ / Top-1) | US-align ok / partial | US-align ($\Delta>10^{-4}$ / $\ge0.01$ / $\ge0.10$ / Max $\Delta$ / Class $\Delta$ / Top-1) |
|---|---|---|---:|---:|---:|---|---:|---|
| `T1235o` | `8QPG` | `A6` | 60 | 0 | 60 / 0 | 35 / 3 / 0.014 / 0 / No | 60 / 0 | 46 / 3 / 0 / 0.017 / 0 / No |
| `H1236` | `8QPQ` | `A6B3` | 150 | 0 | 150 / 0 | 123 / 34 / 0.057 / 8 / No | 150 / 3 | 149 / 140 / 87 / 0.451 / 13 / No |
| `T1270o` | `9ZRJ` | `A6` | 100 | 0 | 100 / 0 | 80 / 10 / 0.016 / 1 / Yes | 100 / 13 | 75 / 13 / 8 / 0.242 / 1 / No |
| `H1227` | `9N8W` | `A6B1` | 60 | 0 | 60 / 0 | 2 / 0 / 0.001 / 0 / No | 60 / 1 | 9 / 7 / 4 / 0.139 / 1 / No |
| `T1228v1o` | `9DXD` | `A4` | 150 | 0 | 150 / 0 | 90 / 4 / 0.012 / 3 / No | 150 / 0 | 100 / 12 / 0 / 0.039 / 10 / Yes |
| `T1239v1o` | `9DXD` | `A4` | 150 | 0 | 150 / 0 | 81 / 1 / 0.013 / 5 / No | 150 / 5 | 97 / 9 / 0 / 0.041 / 4 / No |
| `H1202` | `8BWL` | `A2B2` | 150 | 0 | 150 / 0 | 42 / 1 / 0.021 / 1 / No | 150 / 9 | 73 / 0 / 0 / 0.010 / 0 / No |
| `H1232` | `9CN2` | `A2B2` | 150 | 0 | 150 / 0 | 83 / 66 / 0.038 / 0 / No | 150 / 18 | 81 / 67 / 0 / 0.035 / 0 / No |
| `H1267` | `9QBL` | `A2B2` | 120 | 0 | 120 / 0 | 47 / 1 / 0.040 / 1 / No | 120 / 107 | 109 / 105 / 95 / 0.138 / 5 / No |

### End-to-End CLI Wall Time (1 Core Pinned, Identical Subprocess Protocol)

Eight models per target were selected by deterministic stride over sorted eligible IDs. Each command ran as a fresh subprocess pinned to one CPU (`taskset`), with all thread pools limited to one (`--n_cpu 1`, `RAYON/OMP/OPENBLAS/MKL_NUM_THREADS=1`), using one warm-up run followed by three timed runs on the same input and core. Wall-clock times include process startup, file parsing, the requested calculation, and output. **Note that the tools perform different calculations** (`dockq-chainmap`: sequence-constrained exact BnB + full DockQ; `OST QS-score`: QS-score heuristic mapping; `OST DockQ`: OpenStructure's QS-mapped DockQ pipeline; `US-align`: TM-score multimer structural alignment). Each cell shows the target median of successful per-model medians in seconds (`s`), followed by `(successful / attempted)`. Failed or timed-out runs (`> 60 s` per invocation) do not contribute a time.

Measured CLI startup overhead (`--help` / `-h` median of 5 runs): `dockq`: 2.2 ms, `usalign`: 2.7 ms, `ost`: 661.0 ms.

| Target | `dockq-chainmap` BnB | OST QS-score | OST DockQ | US-align | `dockq-chainmap` Core Phases (`native setup` / `prep` / `table` / `search` / `asm`, ms) |
|---|---:|---:|---:|---:|---:|
| `T1235o` | 0.024 (8/8) | 1.337 (8/8) | 1.946 (8/8) | 1.378 (8/8) | 4.3 / 1.2 / 3.8 / 0.18 / 0.1 |
| `H1236` | 0.064 (8/8) | 2.986 (8/8) | 5.635 (8/8) | 14.890 (8/8) | 28.5 / 5.2 / 5.6 / 0.48 / 0.3 |
| `T1270o` | 0.091 (8/8) | 5.119 (8/8) | 7.208 (8/8) | 37.590 (8/8) | 47.4 / 9.2 / 4.9 / 0.17 / 0.2 |
| `H1227` | 0.354 (8/8) | 18.165 (8/8) | 23.364 (8/8) | — (0/8) | 233.6 / 43.8 / 12.4 / 0.11 / 0.5 |
| `T1228v1o` | 0.070 (8/8) | 2.868 (8/8) | 5.101 (8/8) | 31.277 (8/8) | 34.2 / 5.8 / 1.7 / 0.06 / 0.1 |
| `T1239v1o` | 0.079 (8/8) | 2.914 (8/8) | 5.243 (8/8) | 36.078 (8/8) | 38.5 / 7.8 / 1.7 / 0.08 / 0.2 |
| `H1202` | 0.009 (8/8) | 0.704 (8/8) | 0.905 (8/8) | 0.478 (8/8) | 1.3 / 0.3 / 0.2 / 0.02 / 0.1 |
| `H1232` | 0.021 (8/8) | 1.024 (8/8) | 1.700 (8/8) | 2.053 (8/8) | 6.5 / 1.2 / 0.3 / 0.03 / 0.1 |
| `H1267` | 0.046 (8/8) | 1.541 (8/8) | 2.955 (8/8) | 6.070 (8/8) | 19.6 / 3.6 / 0.4 / 0.03 / 0.1 |

Reproduce from the repository root with the project virtual environment and a release CLI (run CPU-intensive stages on compute nodes via Slurm):

The study used local scripts to obtain mappings, apply corrections, time the runs, and summarize the results.

## 7. Chai-1 chain-mapping pilot

The [Chai-1 technical report, section 4.5](https://chaiassets.com/chai-1/paper/technical_report_v1.pdf#page=9) enumerates permutations below 40,320 and uses anchored structural alignment for larger searches. The nine CASP16 targets above have at most 4,320 nominal permutations. This pilot tests the large-search branch on eight synthetic perturbations from two native structures.

For this reconstruction, each same-sequence chain pair anchors a Cα Kabsch fit. The anchor stays fixed while native chains in sorted ID order take the nearest unused model chain by transformed Cα centroid distance. Ties follow sorted model IDs. Each distinct complete assignment is scored with the same DockQ implementation. Both methods admit the full factorial space of identical chains. Every scored mapping was checked against the same set of native interfaces (53 for A20 and 72 for A24).

The one-second budget starts before method-specific parsing, in a single CPU process after imports. A threshold class is certified when the bounds fall in the same GlobalDockQ class. A feasible Chai-style score supplies a lower bound with universal upper bound 1.0. BnB supplies both bounds. Scores observed after the deadline are excluded from certification. The separate reference run allows three seconds of BnB search and retains its bounds on expiry. The Chai-style completion column uses all anchors, including those evaluated after one second.

| Model | Chai-style completed | Chai-style best by 1 s | BnB reference interval | BnB interval returned by 1 s |
|---|---:|---:|---:|---:|
| A20_5I55_sym | 0.99683 | 0.99683 | [0.99683, 0.99683] | [0.99683, 0.99683] |
| A20_5I55_high | 0.94883 | 0.94883 | [0.94883, 0.94883] | [0.94883, 0.94904] |
| A20_5I55_med | 0.58177 | 0.58177 | [0.58177, 0.58177] | [0.58177, 0.58320] |
| A20_5I55_low | 0.07149 | 0.07082 | [0.09972, 0.13522] | [0.09972, 0.13522] |
| A24_1AEW_sym | 0.99658 | 0.99658 | [0.99658, 0.99658] | [0.99658, 0.99658] |
| A24_1AEW_high | 0.91842 | 0.91842 | [0.91842, 0.91842] | [0.91826, 0.91988] |
| A24_1AEW_med | 0.62221 | 0.62221 | [0.62221, 0.62221] | [0.62221, 0.62759] |
| A24_1AEW_low | 0.04258 | 0.02313 | [0.05615, 0.07094] | [0.05615, 0.07094] |

At one second, the class of the Chai-style incumbent agreed with the certified reference class on 8/8 models. The optimal class was certified by the deadline on 4/8 for Chai-style mapping and 8/8 for BnB. Agreement is checked after the run against the reference. Certification uses only bounds available by the deadline.

These pilot rates use one run per model on two related perturbation series. The runs used one CPU and one BLAS and Rayon thread each.

## 8. H1227 preprocessing

The same eight H1227 CLI timing models ran on one allocated CPU. Each executable received one warmup and three measured fresh CLI invocations per model, with alternating binary order. Values are medians across the eight per-model medians. Setup and wall measurements use the profiled release CLI.

| Median time (ms) | Before | After sharing alignments by ordered sequence pair |
|---|---:|---:|
| Sequence alignment for grouping | 132.925 | 22.892 |
| Candidate pools and pair enumeration | 0.009 | 0.011 |
| Native contacts | 19.402 | 19.364 |
| Interface query enumeration | 0.010 | 0.009 |
| Total native setup | 152.340 | 42.285 |
| End-to-end CLI | 222.349 | 111.326 |

The baseline includes the phase instrumentation and aligns every candidate chain pair independently. The revised core shares sequence-only alignments and keeps coordinate and residue-number processing specific to each chain.

## 9. BnB interval validation against exhaustive search

Each model was rescored with the release CLI using exhaustive search over the same allowed mappings, mismatch settings and native interfaces. The audit requires every BnB interval to contain the exhaustive score (absolute tolerance 1e-9), every exact result to agree at both endpoints, and every reported threshold class to agree with the exhaustive score. Budgets below apply to solver search only.

| Search setting | Intervals checked | Exact | Class certified | Non-exact intervals |
|---|---:|---:|---:|---:|
| unlimited | 1090 | 1090 | 1090 | 0 |
| 1us | 1090 | 910 | 1083 | 180 |
| 1ms | 1090 | 1090 | 1090 | 0 |
| class_1ms | 1090 | 572 | 1090 | 518 |

The oracle uses the same parser and interface scoring code. This audit tests search and certification on the nine CASP16 targets.

## 10. CASP16 float32 compatibility mode

Both modes used the same optimized release executable, complete BnB search, mismatch settings and native interface set. Mapping changes compare the full winning mapping string; classes use unrounded GlobalDockQ with thresholds 0.23, 0.49 and 0.80.

The timing subset reuses the eight CLI sample IDs per target from section 6. Each mode ran as a fresh process pinned to the same single CPU, with one warmup and three measured runs. Mode order alternated across repetitions and the starting order alternated across models. Timed commands used short stdout; JSON for the 1,090 paired score checks was collected separately. Timing columns are medians of per-model medians. The paired ratio column uses the median of per-model float32/default ratios.

| Target | Timed | Default (ms) | Float32 (ms) | Paired ratio | Models scored | Mapping changes | Class changes | Max absolute score change |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| H1202 | 8 | 5.74 | 5.75 | 1.0031× | 150 | 0 | 0 | 2.93e-07 |
| H1227 | 8 | 111.44 | 111.22 | 0.9973× | 60 | 0 | 0 | 2.43e-05 |
| H1232 | 8 | 11.51 | 11.62 | 1.0014× | 150 | 0 | 0 | 6.91e-08 |
| H1236 | 8 | 26.59 | 26.31 | 0.9934× | 150 | 0 | 0 | 3.81e-07 |
| H1267 | 8 | 24.73 | 24.58 | 1.0012× | 120 | 0 | 0 | 7.36e-07 |
| T1228v1o | 8 | 28.14 | 28.16 | 0.9976× | 150 | 0 | 0 | 1.01e-07 |
| T1235o | 8 | 10.81 | 10.61 | 0.9784× | 60 | 0 | 0 | 2.72e-07 |
| T1239v1o | 8 | 29.25 | 29.18 | 0.9997× | 150 | 2 | 0 | 4.49e-07 |
| T1270o | 8 | 35.33 | 35.15 | 0.9952× | 100 | 0 | 0 | 8.3e-07 |
| All | 72 | 26.47 | 26.25 | 0.9978× | 1090 | 2 | 0 | 2.43e-05 |

**T1239v1TS272_3o**: default `CBDA:ABCD` (0.0692680794, Incorrect); float32 `DACB:ABCD` (0.0692680733, Incorrect).

**T1239v1TS272_4o**: default `DACB:ABCD` (0.0695833623, Incorrect); float32 `CBDA:ABCD` (0.0695833600, Incorrect).

The comparison used one allocated CPU and a release build. Per-model mappings, full-precision scores, classes, and individual timing repeats were recorded.

### Official DockQ fixed-mapping check

Each candidate was scored on the same six native interfaces. Values are GlobalDockQ from JSON before CLI rounding. Bold marks the mapping independently selected in the automatic run for each implementation.

| Model | Fixed model:native mapping | Official DockQ 2.1.3 | Rust default | Rust float32 |
|---|---|---:|---:|---:|
| T1239v1TS272_3o | `CBDA:ABCD` | **0.06926807909140503** | **0.06926807940383765** | 0.06926807142206379 |
| T1239v1TS272_3o | `DACB:ABCD` | 0.06926806689664843 | 0.06926807358458452 | **0.06926807330772762** |
| T1239v1TS272_4o | `CBDA:ABCD` | 0.06958335598815467 | 0.06958336014520207 | **0.06958336002558131** |
| T1239v1TS272_4o | `DACB:ABCD` | **0.06958335809313927** | **0.06958336232950026** | 0.06958335841050542 |

The official candidate gaps were 1.22 × 10⁻⁸ and 2.10 × 10⁻⁹, respectively. Rust default selected the official winner on both models. Float32 selected the other candidate on both, with the same GlobalDockQ threshold class (Incorrect).

## 11. Official DockQ 2.1.3 vs default Rust on CASP16

Both CLIs selected their own mapping on every model with the same mismatch allowance, native interface order and one thread. Rust used default precision and unrestricted BnB. Classes use the unrounded GlobalDockQ and thresholds 0.23, 0.49 and 0.80. Score agreement below uses the absolute difference between the two automatically selected scores.

| Target | N | Same mapping | Same class | Equal JSON score | Within 1e-6 | Within 1e-4 | Median absolute difference | Maximum |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| H1202 | 150 | 150 | 150 | 0 | 150 | 150 | 2.11e-08 | 1.66e-07 |
| H1227 | 60 | 60 | 60 | 0 | 56 | 60 | 3.08e-07 | 1.88e-06 |
| H1232 | 150 | 150 | 150 | 0 | 150 | 150 | 5.82e-09 | 3.82e-08 |
| H1236 | 150 | 150 | 150 | 0 | 149 | 149 | 2.02e-07 | 0.119 |
| H1267 | 120 | 120 | 120 | 0 | 120 | 120 | 5.81e-08 | 8.53e-07 |
| T1228v1o | 150 | 150 | 150 | 0 | 150 | 150 | 8.87e-09 | 9.64e-08 |
| T1235o | 60 | 60 | 60 | 0 | 60 | 60 | 1.82e-08 | 3.17e-07 |
| T1239v1o | 150 | 150 | 150 | 0 | 150 | 150 | 8.76e-09 | 4.05e-07 |
| T1270o | 100 | 100 | 100 | 0 | 100 | 100 | 1.8e-07 | 6.16e-07 |
| All | 1090 | 1090 | 1090 | 0 | 1085 | 1089 | 2.4e-08 | 0.119 |

All automatic mappings agreed. No cross-scoring of different selected candidates was required.

The comparison recorded per-model scores and mappings.
