# Implementation notes and scoring fixes

## Rust implementation of DockQ v2

fast-dockq implements DockQ v2 parsing, interface scoring and chain mapping in Rust. The CLI and Python bindings call the same scoring code.

**Scoring a batch of models.** A single call to `score_one_vs_many` loads the reference structure once. Rust worker threads share that structure and independently load and score each model. On the ten 1ATN poses with fixed chain assignments, fast-dockq took 16.5 ms on eight cores. DockQ 2.1.3 took 382.1 ms using eight Python workers and also loaded the reference once. The measured **23.15×** speedup covers the full batch, including worker setup, parsing and scoring. [Batch timing and method](BENCHMARKS.md#scoring-10-protein-docking-models)

**Searching for a chain mapping.** Many candidate mappings assign the same two model chains to the same reference interface. fast-dockq caches chain alignments and contacts, computes each distinct interface score once, then looks up those scores when evaluating a mapping. On 1EXB, the exhaustive search evaluated all **576 candidate mappings** across **16 interfaces** using **224 distinct interface calculations**. [1EXB benchmark](BENCHMARKS.md#recorded-full-cli-timing-on-1exb)

## Empty interface selections

On 2026-12-11, fast-dockq adopted DockQ 2.1.3’s rule for computing interface RMSD when an aligned chain has no residues in the interface selection. In that case, DockQ uses all aligned backbone atoms from that chain. Earlier fast-dockq builds omitted those atoms from the fit, which could inflate the DockQ score. Fix and regression test (`2ff549e`)

For CASP16 model **H1236TS059_4**, both tools chose the mapping `ACEFGBHID:ABCDEFGHI`. Correcting the atom selection changed the score for that same mapping.

| Scorer | GlobalDockQ |
|---|---:|
| fast-dockq before the fix (`4baf1b9`) | 0.1347363448 |
| fast-dockq with the fix (`2ff549e`) | 0.0160617101 |
| Official DockQ 2.1.3 | 0.0160617060 |

This was the only model in the 1,090-model validation set whose absolute GlobalDockQ difference previously exceeded `1e-4`. After the fix, all 1,090 passed that tolerance, with a maximum difference of `1.88e-6`. [CASP16 validation results](BENCHMARKS.md#agreement-across-1090-models)
