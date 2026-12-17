//! The chain permutation, the ligand copy assignment and the ligand automorphisms,
//! optimised as one problem.
//!
//! The three symmetry groups are not independent. A ligand's lDDT-PLI and its
//! binding-site-aligned RMSD are read off the polymer atoms around it, so permuting
//! interchangeable polymer chains moves the ligand's score; and which copy of a ligand
//! answers for which is an assignment that has to be made after that move, not before.
//! Scoring the chains first and the ligands second therefore gives an answer that is
//! optimal for neither.
//!
//! What makes the joint problem tractable is that a ligand reads very few chains. Its
//! binding site and its superposition anchors lie in a handful of polymer chains — its
//! *support* — and nothing outside that support can change its score. So instead of
//! scoring every ligand under every one of the `C!` chain permutations, this module
//! scores each ligand pair once per assignment of its own support, of which there are at
//! most `C^s` for support size `s`, and then reads the ligand term of any permutation
//! back out of that table. For a homomer of twelve chains whose ligands each sit in a
//! two-chain pocket, that is 132 scorings rather than 479 001 600.
//!
//! The table also yields a valid upper bound for a partially assigned permutation: a
//! ligand pair can do no better than its best support assignment among those still
//! consistent with what has been fixed, and the copy assignment on top of those cell
//! bounds can do no better than the best assignment of the true cells. That is what
//! lets a branch-and-bound over chains carry the ligand term without losing exactness.
//!
//! The objective is one metric at a time. [`ScoringTarget`] optimises the automorphisms
//! separately for lDDT-PLI and for RMSD, as peppr does, so a cell's two numbers can come
//! from two different automorphisms; a weighted sum of them would be an upper bound on
//! the mixed objective rather than its optimum, and this module does not offer one.

use crate::error::{DockQError, Result};
use crate::ligand_metrics::{ScoringTarget, Scratch};

/// Which metric the joint optimisation maximises.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Objective {
    /// lDDT-PLI, averaged over the ligands that have a binding site. Higher is better.
    LddtPli,
    /// Binding-site-aligned ligand RMSD, averaged over the ligands. Lower is better, so
    /// the solver maximises its negation.
    NegRmsd,
}

/// A support assignment is enumerated per ligand, and the count is capped so that a
/// pathological binding site cannot silently turn the table build into the enumeration
/// it exists to avoid.
const MAX_SUPPORT_ASSIGNMENTS: usize = 100_000;

struct LigandSupport {
    /// Reference chain indices the ligand reads, ascending.
    chains: Vec<usize>,
    /// Every injective assignment of `chains` to pose chains, row-major
    /// `[n_assignments, chains.len()]`, each row within the interchangeable groups.
    assignments: Vec<usize>,
    n_assignments: usize,
}

impl LigandSupport {
    fn width(&self) -> usize {
        self.chains.len()
    }

    fn row(&self, t: usize) -> &[usize] {
        let w = self.width();
        &self.assignments[t * w..(t + 1) * w]
    }

    /// Whether assignment `t` agrees with everything already fixed.
    fn agrees(&self, t: usize, partial: &[Option<usize>]) -> bool {
        self.row(t)
            .iter()
            .zip(&self.chains)
            .all(|(&pose, &reference)| match partial[reference] {
                Some(fixed) => pose == fixed,
                None => true,
            })
    }

    /// The index of the assignment a full permutation induces.
    fn locate(&self, perm: &[usize]) -> usize {
        (0..self.n_assignments)
            .find(|&t| {
                self.row(t)
                    .iter()
                    .zip(&self.chains)
                    .all(|(&pose, &reference)| pose == perm[reference])
            })
            .expect("a full permutation induces one of the enumerated support assignments")
    }
}

/// The reference side of the joint problem, compiled once per target.
pub struct JointTarget {
    n_chains: usize,
    supports: Vec<LigandSupport>,
    /// Reference atom count, so a permutation can be expanded into an atom map.
    n_atoms: usize,
    /// Atom ranges of each chain, used to expand a permutation.
    chain_atoms: Vec<Vec<u32>>,
}

impl JointTarget {
    /// Compiles the supports.
    ///
    /// `chain_of` gives, for each reference atom, the index of the polymer chain that
    /// owns it, or `u32::MAX` for an atom that belongs to no polymer chain. `groups`
    /// partitions the polymer chains into sets whose members are interchangeable; a chain
    /// in no group is fixed to itself.
    pub fn compile(
        target: &ScoringTarget,
        chain_of: &[u32],
        groups: &[Vec<usize>],
    ) -> Result<Self> {
        let setup = |m: String| DockQError::LigandSetup(m);
        if chain_of.len() != target.n_atoms() {
            return Err(setup(format!(
                "chain_of has {} entries for {} atoms",
                chain_of.len(),
                target.n_atoms()
            )));
        }
        let n_chains = chain_of
            .iter()
            .filter(|&&c| c != u32::MAX)
            .map(|&c| c as usize + 1)
            .max()
            .unwrap_or(0);

        let mut group_of = vec![usize::MAX; n_chains];
        for (g, members) in groups.iter().enumerate() {
            for &c in members {
                if c >= n_chains {
                    return Err(setup(format!("group names chain {c}, which has no atoms")));
                }
                if group_of[c] != usize::MAX {
                    return Err(setup(format!("chain {c} is in more than one group")));
                }
                group_of[c] = g;
            }
        }

        let mut chain_atoms = vec![Vec::new(); n_chains];
        for (atom, &c) in chain_of.iter().enumerate() {
            if c != u32::MAX {
                chain_atoms[c as usize].push(atom as u32);
            }
        }
        for members in groups {
            let size = chain_atoms[members[0]].len();
            if members.iter().any(|&c| chain_atoms[c].len() != size) {
                return Err(setup(
                    "interchangeable chains differ in atom count, so no permutation of \
                     them is a relabelling"
                        .into(),
                ));
            }
        }

        let supports = (0..target.n_ligands())
            .map(|k| {
                let mut chains: Vec<usize> = target
                    .site_and_anchors(k)
                    .map(|a| chain_of[a as usize])
                    .filter(|&c| c != u32::MAX)
                    .map(|c| c as usize)
                    .collect();
                chains.sort_unstable();
                chains.dedup();
                enumerate_support(&chains, &group_of, groups)
            })
            .collect::<Result<Vec<_>>>()?;

        Ok(Self {
            n_chains,
            supports,
            n_atoms: target.n_atoms(),
            chain_atoms,
        })
    }

    pub fn n_chains(&self) -> usize {
        self.n_chains
    }

    /// The chains ligand `k` reads. Nothing outside them changes its score.
    pub fn support(&self, k: usize) -> &[usize] {
        &self.supports[k].chains
    }

    /// How many support assignments the table holds for ligand `k`.
    pub fn n_support_assignments(&self, k: usize) -> usize {
        self.supports[k].n_assignments
    }

    /// The atom map `perm` induces: reference atom `i` is played by pose atom `map[i]`.
    ///
    /// `perm[c]` is the pose chain that plays reference chain `c`. Hetero atoms, and
    /// atoms of chains in no group, map to themselves.
    pub fn atom_map(&self, perm: &[usize]) -> Vec<u32> {
        let mut map: Vec<u32> = (0..self.n_atoms as u32).collect();
        for (c, &image) in perm.iter().enumerate() {
            if image != c {
                for (&from, &to) in self.chain_atoms[c].iter().zip(&self.chain_atoms[image]) {
                    map[from as usize] = to;
                }
            }
        }
        map
    }

    /// Scores every (reference ligand, pose copy, support assignment) cell of one pose.
    pub fn tabulate(&self, target: &ScoringTarget, xyz: &[f32]) -> PoseTable {
        let mut buf = Scratch::default();
        let mut cells = Vec::new();
        let mut offsets = Vec::new();
        let mut classes = Vec::new();

        for class in target.class_members() {
            let m = class.len();
            let base = offsets.len();
            for &r in class {
                let support = &self.supports[r];
                // The map depends only on the reference ligand `r`, the pose atoms only
                // on the copy `c`, so the map is built once per support assignment and
                // reused down the row.
                let maps: Vec<Vec<u32>> = (0..support.n_assignments)
                    .map(|t| self.assignment_map(r, t))
                    .collect();
                for &c in class {
                    offsets.push(cells.len());
                    for map in &maps {
                        cells.push(target.pair_under(r, c, xyz, Some(map), &mut buf));
                    }
                }
            }
            classes.push(ClassBlock {
                members: class.clone(),
                base,
                m,
            });
        }
        offsets.push(cells.len());

        PoseTable {
            cells,
            offsets,
            classes,
            lddt_count: (0..target.n_ligands())
                .filter(|&k| target.lddt_defined(k))
                .count(),
            n_ligands: target.n_ligands(),
        }
    }

    /// The atom map of one support assignment of ligand `k`: only the chains in its
    /// support move, which is all its score can see.
    fn assignment_map(&self, k: usize, t: usize) -> Vec<u32> {
        let support = &self.supports[k];
        let mut map: Vec<u32> = (0..self.n_atoms as u32).collect();
        for (&reference, &image) in support.chains.iter().zip(support.row(t)) {
            if image != reference {
                for (&from, &to) in self.chain_atoms[reference]
                    .iter()
                    .zip(&self.chain_atoms[image])
                {
                    map[from as usize] = to;
                }
            }
        }
        map
    }
}

/// Every injective assignment of `chains` that respects the interchangeable groups.
fn enumerate_support(
    chains: &[usize],
    group_of: &[usize],
    groups: &[Vec<usize>],
) -> Result<LigandSupport> {
    struct Walk<'a> {
        chains: &'a [usize],
        group_of: &'a [usize],
        groups: &'a [Vec<usize>],
        row: Vec<usize>,
        /// Which members of each group this branch has already handed out.
        used: Vec<Vec<usize>>,
        out: Vec<usize>,
        n: usize,
    }

    impl Walk<'_> {
        fn step(&mut self, i: usize) -> Result<()> {
            if i == self.chains.len() {
                self.out.extend_from_slice(&self.row);
                self.n += 1;
                if self.n > MAX_SUPPORT_ASSIGNMENTS {
                    return Err(DockQError::LigandSetup(
                        "a ligand's binding site spans too many interchangeable chains for \
                         the joint table; its score would have to be searched, not tabulated"
                            .into(),
                    ));
                }
                return Ok(());
            }
            let c = self.chains[i];
            let g = self.group_of[c];
            if g == usize::MAX {
                // A chain in no group is fixed, so it plays itself.
                self.row[i] = c;
                return self.step(i + 1);
            }
            for slot in 0..self.groups[g].len() {
                let candidate = self.groups[g][slot];
                if self.used[g].contains(&candidate) {
                    continue;
                }
                self.used[g].push(candidate);
                self.row[i] = candidate;
                let outcome = self.step(i + 1);
                self.used[g].pop();
                outcome?;
            }
            Ok(())
        }
    }

    let mut walk = Walk {
        chains,
        group_of,
        groups,
        row: vec![0usize; chains.len()],
        used: vec![Vec::new(); groups.len()],
        out: Vec::new(),
        n: 0,
    };
    walk.step(0)?;
    Ok(LigandSupport {
        chains: chains.to_vec(),
        assignments: walk.out,
        n_assignments: walk.n,
    })
}

struct ClassBlock {
    members: Vec<usize>,
    /// Index into `offsets` of this class's first `(row, column)` cell block.
    base: usize,
    m: usize,
}

/// One pose's ligand term, as a function of the chain permutation.
pub struct PoseTable {
    /// `(lddt, rmsd)` per `(class, row, column, support assignment)`.
    cells: Vec<(f64, f64)>,
    /// Start of each `(class, row, column)` block in `cells`, with a final sentinel.
    offsets: Vec<usize>,
    classes: Vec<ClassBlock>,
    lddt_count: usize,
    n_ligands: usize,
}

impl PoseTable {
    fn block(&self, slot: usize) -> &[(f64, f64)] {
        &self.cells[self.offsets[slot]..self.offsets[slot + 1]]
    }

    /// The exact ligand term of a full chain permutation, with the copy assignment and
    /// the automorphisms closed over.
    pub fn value(&self, target: &JointTarget, perm: &[usize], objective: Objective) -> f64 {
        self.reduce(objective, |block, r, _c| {
            let k = r;
            let t = target.supports[k].locate(perm);
            Some(block[t])
        })
    }

    /// An upper bound on the ligand term of every full permutation that extends
    /// `partial`, where `partial[c]` is the pose chain already fixed to play reference
    /// chain `c`, if any.
    ///
    /// Each cell is relaxed to its best support assignment still consistent with
    /// `partial`, independently of the other cells; the copy assignment is then solved on
    /// those relaxed cells. Both steps only ever enlarge the feasible set, so the result
    /// is never below the true optimum over the extensions.
    pub fn bound(
        &self,
        target: &JointTarget,
        partial: &[Option<usize>],
        objective: Objective,
    ) -> f64 {
        self.reduce(objective, |block, r, _c| {
            let support = &target.supports[r];
            let mut best: Option<(f64, f64)> = None;
            for (t, &cell) in block.iter().enumerate() {
                if !support.agrees(t, partial) {
                    continue;
                }
                best = Some(match best {
                    None => cell,
                    // Each metric is relaxed in its own direction; only one of the two is
                    // ever read back, and relaxing the other costs nothing.
                    Some((l, r_)) => (max_or(l, cell.0), min_or(r_, cell.1)),
                });
            }
            best
        })
    }

    /// Shared skeleton of [`PoseTable::value`] and [`PoseTable::bound`]: pick one cell
    /// per `(row, column)`, then close the copy assignment and average as
    /// `ScoringTarget::score_pose` does.
    fn reduce(
        &self,
        objective: Objective,
        mut cell: impl FnMut(&[(f64, f64)], usize, usize) -> Option<(f64, f64)>,
    ) -> f64 {
        let mut lddt_sum = 0.0;
        let mut rmsd_sum = 0.0;
        let mut dp = Vec::new();
        let mut cost = Vec::new();

        for class in &self.classes {
            let m = class.m;
            cost.clear();
            cost.resize(m * m, 0.0);
            for (r, &k) in class.members.iter().enumerate() {
                for c in 0..m {
                    let picked = cell(self.block(class.base + r * m + c), k, class.members[c]);
                    let Some((lddt, rmsd)) = picked else {
                        // No support assignment survives, so no extension exists.
                        return f64::NEG_INFINITY;
                    };
                    cost[r * m + c] = match objective {
                        Objective::LddtPli => {
                            if lddt.is_nan() {
                                0.0
                            } else {
                                -lddt
                            }
                        }
                        Objective::NegRmsd => rmsd,
                    };
                }
            }
            let best = crate::ligand_metrics::assign_min(&cost, m, &mut dp);
            match objective {
                Objective::LddtPli => lddt_sum -= best,
                Objective::NegRmsd => rmsd_sum += best,
            }
        }

        match objective {
            Objective::LddtPli => {
                if self.lddt_count == 0 {
                    0.0
                } else {
                    lddt_sum / self.lddt_count as f64
                }
            }
            Objective::NegRmsd => {
                if self.n_ligands == 0 {
                    0.0
                } else {
                    -(rmsd_sum / self.n_ligands as f64)
                }
            }
        }
    }
}

#[inline]
fn max_or(a: f64, b: f64) -> f64 {
    if a.is_nan() || b > a {
        b
    } else {
        a
    }
}

#[inline]
fn min_or(a: f64, b: f64) -> f64 {
    if a.is_nan() || b < a {
        b
    } else {
        a
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two interchangeable chains, each a triangle, with one copy of a two-atom ligand
    /// sitting over each. The triangles are 20 A apart, so a ligand's score collapses if
    /// it is read against the wrong chain, and the two ligand atoms are the same element,
    /// so exchanging them is an automorphism.
    ///
    /// The two triangles are deliberately not congruent. Chains interchangeable by
    /// sequence need not be so by geometry, and if they were, exchanging the copies would
    /// already be a symmetry of the whole structure and the chain permutation would have
    /// nothing left to decide -- which is the one case this fixture must not be.
    ///
    /// Reference atoms: `0..3` chain 0, `3..6` chain 1, `6..8` ligand A, `8..10` ligand B.
    fn two_chain_homomer() -> (ScoringTarget, JointTarget, Vec<f32>) {
        let reference = vec![
            [0.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
            [0.0, 4.0, 0.0],
            [20.0, 0.0, 0.0],
            [26.0, 0.0, 0.0],
            [20.0, 6.0, 0.0],
            [1.0, 1.0, 3.0],
            [3.0, 1.0, 3.0],
            [21.0, 1.0, 3.0],
            [23.0, 1.0, 3.0],
        ];
        let mut target = ScoringTarget::new(reference.clone());
        for (atoms, site) in [(vec![6, 7], vec![0, 1, 2]), (vec![8, 9], vec![3, 4, 5])] {
            target
                .add_ligand(
                    atoms,
                    site.clone(),
                    site,
                    false,
                    vec![0, 1, 1, 0],
                    7,
                    true,
                    true,
                )
                .unwrap();
        }
        let chain_of = vec![0, 0, 0, 1, 1, 1, u32::MAX, u32::MAX, u32::MAX, u32::MAX];
        let joint = JointTarget::compile(&target, &chain_of, &[vec![0, 1]]).unwrap();

        // The pose is the reference with the two chains, and the two ligands, exchanged.
        // Only the swap recovers it.
        let order = [3, 4, 5, 0, 1, 2, 8, 9, 6, 7];
        let flat: Vec<f32> = order.iter().flat_map(|&i| reference[i]).collect();
        (target, joint, flat)
    }

    fn permutations() -> [[usize; 2]; 2] {
        [[0, 1], [1, 0]]
    }

    #[test]
    fn a_ligand_only_sees_the_chains_of_its_own_binding_site() {
        let (_, joint, _) = two_chain_homomer();
        assert_eq!(joint.support(0), &[0]);
        assert_eq!(joint.support(1), &[1]);
        // One chain of a group of two can land on either of them.
        assert_eq!(joint.n_support_assignments(0), 2);
    }

    #[test]
    fn the_table_reproduces_the_kernel_under_every_permutation() {
        let (target, joint, xyz) = two_chain_homomer();
        let table = joint.tabulate(&target, &xyz);
        let mut buf = Scratch::default();
        for perm in permutations() {
            let map = joint.atom_map(&perm);
            let (lddt, rmsd) = target.score_pose_mapped(&xyz, Some(&map), true, &mut buf);
            assert!(
                (table.value(&joint, &perm, Objective::LddtPli) - lddt).abs() < 1e-12,
                "lDDT-PLI disagrees at {perm:?}"
            );
            assert!(
                (table.value(&joint, &perm, Objective::NegRmsd) + rmsd).abs() < 1e-12,
                "RMSD disagrees at {perm:?}"
            );
        }
    }

    #[test]
    fn the_identity_of_the_table_is_the_plain_kernel() {
        let (target, joint, xyz) = two_chain_homomer();
        let table = joint.tabulate(&target, &xyz);
        let mut buf = Scratch::default();
        let (lddt, _) = target.score_pose(&xyz, true, &mut buf);
        assert!((table.value(&joint, &[0, 1], Objective::LddtPli) - lddt).abs() < 1e-12);
    }

    #[test]
    fn the_swap_is_the_optimum_and_the_identity_is_not() {
        let (target, joint, xyz) = two_chain_homomer();
        let table = joint.tabulate(&target, &xyz);
        let identity = table.value(&joint, &[0, 1], Objective::LddtPli);
        let swapped = table.value(&joint, &[1, 0], Objective::LddtPli);
        assert!((swapped - 1.0).abs() < 1e-12, "swap scored {swapped}");
        // The copy assignment alone cannot recover the swap: it can only pick which
        // ligand answers for which, not which chain each one is measured against.
        assert!(
            identity < swapped - 0.1,
            "identity scored {identity} against the swap's {swapped}"
        );
    }

    #[test]
    fn the_bound_is_above_every_permutation_it_admits() {
        let (target, joint, xyz) = two_chain_homomer();
        let table = joint.tabulate(&target, &xyz);
        for objective in [Objective::LddtPli, Objective::NegRmsd] {
            let open = table.bound(&joint, &[None, None], objective);
            let best = permutations()
                .iter()
                .map(|p| table.value(&joint, p, objective))
                .fold(f64::NEG_INFINITY, f64::max);
            assert!(
                open >= best - 1e-12,
                "bound {open} is below the optimum {best}"
            );
        }
    }

    #[test]
    fn a_fully_fixed_bound_is_the_value_it_fixes() {
        let (target, joint, xyz) = two_chain_homomer();
        let table = joint.tabulate(&target, &xyz);
        for perm in permutations() {
            for objective in [Objective::LddtPli, Objective::NegRmsd] {
                let fixed: Vec<Option<usize>> = perm.iter().map(|&v| Some(v)).collect();
                let bound = table.bound(&joint, &fixed, objective);
                let value = table.value(&joint, &perm, objective);
                assert!(
                    (bound - value).abs() < 1e-12,
                    "{perm:?}: bound {bound} against value {value}"
                );
            }
        }
    }

    #[test]
    fn fixing_one_chain_already_rules_the_identity_out() {
        let (target, joint, xyz) = two_chain_homomer();
        let table = joint.tabulate(&target, &xyz);
        // Chain 0 pinned to pose chain 0 is the identity branch, whose ligand term is
        // poor; the bound has to see that without the second chain being fixed.
        let pinned = table.bound(&joint, &[Some(0), None], Objective::LddtPli);
        let open = table.bound(&joint, &[None, None], Objective::LddtPli);
        assert!(
            pinned < open,
            "pinning the wrong chain did not lower the bound"
        );
    }
}
