#!/usr/bin/env python3
"""Verify the ligand scoring API, and that a chain swap is actually solved for.

The case that matters is the one a fixed chain correspondence gets wrong. A homodimer
holds a ligand in chain A; the predictor puts an identical ligand in the identical site
of chain B. Read at the reference atom order the pose looks like a total miss; read with
the chains exchanged it is perfect. `score` must report the miss (and say so), `solve`
must find the swap. Nothing here needs a data file: the structure is built in place, so
the test states the geometry it depends on rather than trusting a deposited one.
"""
import warnings

import numpy as np

import fast_dockq
from fast_dockq import LigandScorer

# Chain A is a 3x3x3 lattice; chain B is the same lattice moved far enough that the two
# copies share no contacts. The ligand sits in the middle of chain A.
grid = np.array([[x, y, z] for x in range(3) for y in range(3) for z in range(3)], float)
SHIFT = np.array([40.0, 0.0, 0.0])
chain_a = grid * 2.5
chain_b = chain_a + SHIFT
ligand = np.array([[2.5, 2.5, 2.5], [3.5, 2.5, 2.5], [2.5, 3.5, 2.5]])

reference = np.vstack([chain_a, chain_b, ligand])
n = len(chain_a)
atoms = list(range(2 * n, 2 * n + len(ligand)))

# The binding site is every chain-A atom within 6 A of the ligand; the anchors are the
# same atoms, which is what the superposition is pinned to.
near = np.linalg.norm(chain_a[:, None, :] - ligand[None, :, :], axis=2).min(axis=1)
site = [int(i) for i in np.flatnonzero(near < 6.0)]
assert len(site) >= 4, site

NO_CHAIN = 4294967295
chain_of = [0] * n + [1] * n + [NO_CHAIN] * len(ligand)


def build():
    scorer = LigandScorer([list(map(float, p)) for p in reference])
    scorer.add_ligand(
        atoms=atoms,
        site=site,
        anchors=site,
        iterative=False,
        autos=list(range(len(ligand))),  # identity only
        class_id=0,
        lddt_defined=True,
        rmsd_defined=True,
    )
    return scorer


# The pose: the protein is untouched (the two copies are identical, so it cannot tell
# them apart), and the ligand has moved into chain B's site.
pose = reference.copy()
pose[2 * n :] = ligand + SHIFT
poses = np.ascontiguousarray(pose[None, :, :], dtype=np.float32)

print("== the ligand API is importable from the package, not only from _core")
assert fast_dockq.LigandScorer is LigandScorer
assert callable(fast_dockq.ligand_automorphisms)

print("== chains left at the reference order: the swap is not available")
plain = build()
lddt, rmsd = plain.score(poses)
assert lddt[0] < 0.05, lddt[0]
assert rmsd[0] > 30.0, rmsd[0]
print(f"   lDDT-PLI {lddt[0]:.3f}  BiSyRMSD {rmsd[0]:.3f}")

print("== chains named interchangeable: score still fixes them, and warns")
fixed = build()
fixed.set_chains(chain_of, [[0, 1]])
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    lddt_fixed, rmsd_fixed = fixed.score(poses)
assert len(caught) == 1 and issubclass(caught[0].category, UserWarning), caught
assert "solve" in str(caught[0].message), caught[0].message
assert abs(lddt_fixed[0] - lddt[0]) < 1e-9, (lddt_fixed[0], lddt[0])
print(f"   warned: {caught[0].message}")

print("== solve finds the swap")
best_lddt, best_rmsd, perms, assign, nodes, proved = fixed.solve(poses, threads=1)
assert best_lddt[0] > 0.99, best_lddt[0]
assert best_rmsd[0] < 1e-3, best_rmsd[0]
assert proved, "the optimum should be proved on a target this small"
assert perms[0] == [1, 0], perms[0]
print(f"   lDDT-PLI {best_lddt[0]:.3f}  BiSyRMSD {best_rmsd[0]:.6f}  "
      f"chains {perms[0]}  nodes {nodes}  proved {proved}")

print("== a pose with no swap in it is left alone")
same = np.ascontiguousarray(reference[None, :, :], dtype=np.float32)
ident_lddt, ident_rmsd, ident_perms, _, _, ident_proved = fixed.solve(same, threads=1)
assert ident_lddt[0] > 0.99 and ident_rmsd[0] < 1e-3, (ident_lddt[0], ident_rmsd[0])
assert ident_proved
print(f"   lDDT-PLI {ident_lddt[0]:.3f}  BiSyRMSD {ident_rmsd[0]:.6f}  chains {ident_perms[0]}")

print("\nOK")
