# Scoring fixes

## Empty interface selections

On 2026-12-11, fast-dockq adopted DockQ 2.1.3’s rule for computing interface RMSD when an aligned chain has no residues in the interface selection. In that case, DockQ uses all aligned backbone atoms from that chain. Earlier fast-dockq builds omitted those atoms from the fit, which could inflate the DockQ score. Fix and regression test (`2ff549e`)

For CASP16 model **H1236TS059_4**, both tools chose the mapping `ACEFGBHID:ABCDEFGHI`. Correcting the atom selection changed the score for that same mapping.

| Scorer | GlobalDockQ |
|---|---:|
| fast-dockq before the fix (`4baf1b9`) | 0.1347363448 |
| fast-dockq with the fix (`2ff549e`) | 0.0160617101 |
| Official DockQ 2.1.3 | 0.0160617060 |

This was the only model in the 1,090-model validation set whose absolute GlobalDockQ difference previously exceeded `1e-4`. After the fix, all 1,090 passed that tolerance, with a maximum difference of `1.88e-6`. [CASP16 validation results](BENCHMARKS.md#agreement-across-1090-models)
