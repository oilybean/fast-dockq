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

        let mut slot_ligand = Vec::new();
        for class in target.class_members() {
            let m = class.len();
            let base = offsets.len();
            for &r in class {
                let support = &self.supports[r];
                // The map depends only on the reference ligand `r`, the pose atoms only
                // on the copy `c`, so the map is built once per support assignment and
                // reused down the row.
                // The map and the superposition both depend only on `r` and the support
                // assignment, so they are computed once and reused down the row. For a
                // ring of sixteen copies that is sixteen Kabsch fits saved out of
                // seventeen, and the fit is the expensive part of a cell.
                let fitted: Vec<(Vec<u32>, Option<_>)> = (0..support.n_assignments)
                    .map(|t| {
                        let map = self.assignment_map(r, t);
                        let transform = target.site_transform(r, xyz, Some(&map));
                        (map, transform)
                    })
                    .collect();
                for &c in class {
                    offsets.push(cells.len());
                    slot_ligand.push(r);
                    for (map, transform) in &fitted {
                        cells.push(target.pair_under(
                            r,
                            c,
                            xyz,
                            Some(map),
                            transform.as_ref(),
                            &mut buf,
                        ));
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

        let radix = self.n_chains() + 1;
        let (patterns, reached, pattern_offsets) =
            PoseTable::index_patterns(self, &cells, &offsets, &slot_ligand, radix);

        PoseTable {
            cells,
            offsets,
            patterns,
            reached,
            pattern_offsets,
            radix,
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
    /// The same cells, relaxed ahead of time over every pattern of fixed chains: see
    /// [`PoseTable::index_patterns`]. Parallel to `cells` through `pattern_offsets`; a
    /// block is empty when its ligand was too wide to index and must be scanned.
    patterns: Vec<(f64, f64)>,
    /// Which pattern entries any support assignment actually reaches.
    reached: Vec<bool>,
    pattern_offsets: Vec<usize>,
    /// One more than the chain count: the digit a pattern uses for "not fixed yet".
    radix: usize,
    classes: Vec<ClassBlock>,
    lddt_count: usize,
    n_ligands: usize,
}

/// The largest pattern table one cell may have. Beyond it the block is scanned instead,
/// which is slower per bound but costs no memory.
const MAX_PATTERN_ENTRIES: usize = 1 << 16;

impl PoseTable {
    /// How many reference ligands the table covers.
    pub fn n_ligands(&self) -> usize {
        self.n_ligands
    }

    /// How many (ligand, copy, support assignment) cells were scored to build it.
    pub fn n_cells(&self) -> usize {
        self.cells.len()
    }

    fn block(&self, slot: usize) -> &[(f64, f64)] {
        &self.cells[self.offsets[slot]..self.offsets[slot + 1]]
    }

    /// Relaxes every cell ahead of time over every pattern of fixed chains.
    ///
    /// A bound asks each cell for its best support assignment among those that agree with
    /// what is already fixed. Scanning the block for that answer makes one bound cost a
    /// pass over the whole table, which is what the search was really paying for: on a
    /// fifteen-chain ring, 47 250 cell reads per bound and nine billion over a run.
    ///
    /// But the answer only depends on *which* of the ligand's chains are fixed and to
    /// what -- its pattern -- and the patterns are known from the pose alone. So each
    /// block is indexed by pattern once: a mixed-radix number over the support's
    /// positions, each digit either a pose chain or `radix - 1` for "still free". A bound
    /// then reads one entry per cell.
    ///
    /// The index is built by freeing one position at a time, each pass folding a digit's
    /// values into the free digit, so it costs `width` passes rather than one pass per
    /// pattern. `max_or` and `min_or` take NaN as their identity and are associative, so
    /// folding in this order gives exactly what scanning the block in order gives.
    fn index_patterns(
        target: &JointTarget,
        cells: &[(f64, f64)],
        offsets: &[usize],
        slot_ligand: &[usize],
        radix: usize,
    ) -> (Vec<(f64, f64)>, Vec<bool>, Vec<usize>) {
        const EMPTY: (f64, f64) = (f64::NAN, f64::NAN);
        let mut patterns = Vec::new();
        let mut reached = Vec::new();
        let mut pattern_offsets = Vec::with_capacity(offsets.len());

        for (slot, &k) in slot_ligand.iter().enumerate() {
            pattern_offsets.push(patterns.len());
            let support = &target.supports[k];
            let w = support.width();
            let Some(size) = radix.checked_pow(w as u32) else {
                continue;
            };
            if size > MAX_PATTERN_ENTRIES {
                continue;
            }

            let base = patterns.len();
            patterns.resize(base + size, EMPTY);
            reached.resize(base + size, false);
            let block = &cells[offsets[slot]..offsets[slot + 1]];

            // Each support assignment lands on the pattern that fixes every position.
            for (t, &cell) in block.iter().enumerate() {
                let mut at = 0;
                let mut stride = 1;
                for &image in support.row(t) {
                    at += image * stride;
                    stride *= radix;
                }
                patterns[base + at] = cell;
                reached[base + at] = true;
            }

            // Then free one position at a time.
            let mut stride = 1;
            for _ in 0..w {
                let free = (radix - 1) * stride;
                for at in 0..size {
                    if (at / stride) % radix != radix - 1 {
                        continue;
                    }
                    let (mut lddt, mut rmsd) = EMPTY;
                    let mut any = false;
                    for v in 0..radix - 1 {
                        let from = base + at - free + v * stride;
                        if !reached[from] {
                            continue;
                        }
                        let cell = patterns[from];
                        if any {
                            lddt = max_or(lddt, cell.0);
                            rmsd = min_or(rmsd, cell.1);
                        } else {
                            (lddt, rmsd) = cell;
                            any = true;
                        }
                    }
                    patterns[base + at] = (lddt, rmsd);
                    reached[base + at] = any;
                }
                stride *= radix;
            }
        }
        pattern_offsets.push(patterns.len());
        (patterns, reached, pattern_offsets)
    }

    /// Where `partial` puts reference ligand `k` in its block's pattern index.
    fn pattern_index(&self, target: &JointTarget, k: usize, partial: &[Option<usize>]) -> usize {
        let mut at = 0;
        let mut stride = 1;
        for &c in &target.supports[k].chains {
            at += partial[c].unwrap_or(self.radix - 1) * stride;
            stride *= self.radix;
        }
        at
    }

    /// The exact ligand term of a full chain permutation, with the copy assignment and
    /// the automorphisms closed over.
    pub fn value(&self, target: &JointTarget, perm: &[usize], objective: Objective) -> f64 {
        self.reduce(objective, |slot, r, _c| {
            let t = target.supports[r].locate(perm);
            Some(self.block(slot)[t])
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
    ///
    /// The relaxation itself was done when the table was built, so a cell is one lookup.
    /// What a cell asks for depends only on its reference ligand, so the lookup is
    /// located once per ligand rather than once per cell.
    pub fn bound(
        &self,
        target: &JointTarget,
        partial: &[Option<usize>],
        objective: Objective,
    ) -> f64 {
        let index: Vec<usize> = (0..target.supports.len())
            .map(|k| self.pattern_index(target, k, partial))
            .collect();
        self.reduce(objective, |slot, r, _c| {
            let (from, to) = (self.pattern_offsets[slot], self.pattern_offsets[slot + 1]);
            if from == to {
                return self.scan(slot, &target.supports[r], partial);
            }
            let at = from + index[r];
            self.reached[at].then(|| self.patterns[at])
        })
    }

    /// The bound computed by scanning every block, which is what the index replaces.
    /// Kept so a test can hold the index to it.
    #[cfg(test)]
    fn bound_by_scanning(
        &self,
        target: &JointTarget,
        partial: &[Option<usize>],
        objective: Objective,
    ) -> f64 {
        self.reduce(objective, |slot, r, _c| {
            self.scan(slot, &target.supports[r], partial)
        })
    }

    /// The relaxation done the slow way, for a ligand too wide to index.
    fn scan(
        &self,
        slot: usize,
        support: &LigandSupport,
        partial: &[Option<usize>],
    ) -> Option<(f64, f64)> {
        let mut best: Option<(f64, f64)> = None;
        for (t, &cell) in self.block(slot).iter().enumerate() {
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
    }

    /// Shared skeleton of [`PoseTable::value`] and [`PoseTable::bound`]: pick one cell
    /// per `(row, column)`, then close the copy assignment and average as
    /// `ScoringTarget::score_pose` does.
    fn reduce(
        &self,
        objective: Objective,
        mut cell: impl FnMut(usize, usize, usize) -> Option<(f64, f64)>,
    ) -> f64 {
        let mut lddt_sum = 0.0;
        let mut rmsd_sum = 0.0;
        let mut dp = Vec::new();
        let mut cost = Vec::new();
        let mut negated = Vec::new();

        for class in &self.classes {
            let m = class.m;
            cost.clear();
            cost.resize(m * m, 0.0);
            for (r, &k) in class.members.iter().enumerate() {
                for c in 0..m {
                    let picked = cell(class.base + r * m + c, k, class.members[c]);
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
            let best = assign_best(&cost, m, &mut negated, &mut dp);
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

/// Minimum-cost perfect assignment, by whichever of the two solvers suits the matrix.
///
/// [`crate::ligand_metrics::assign_min`] is a dynamic program over subsets of columns,
/// which costs `O(m^2 2^m)`. That is fine once per pose, which is all the kernel asks of
/// it, but the bound runs one per node, and a ring of sixteen copies of one ligand then
/// spends 16.8 million operations on every bound it evaluates -- enough to turn a search
/// that should take seconds into one that does not finish. The Hungarian algorithm
/// already in [`crate::bnb`] answers the same question in `O(m^3)`, which at sixteen
/// copies is four thousand times less work.
///
/// The subset DP is kept for the two cases the Hungarian implementation does not take:
/// a matrix wider than its stack arrays, and one holding a value that is not finite.
fn assign_best(cost: &[f64], m: usize, negated: &mut Vec<f64>, dp: &mut Vec<f64>) -> f64 {
    const MAX_LAP_DIM: usize = 32;
    if m > MAX_LAP_DIM || cost[..m * m].iter().any(|v| !v.is_finite()) {
        return crate::ligand_metrics::assign_min(cost, m, dp);
    }
    negated.clear();
    negated.extend(cost[..m * m].iter().map(|v| -v));
    -crate::bnb::hungarian_max(m, m, negated)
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

/// One pose's joint problem: the DockQ interfaces and the ligand term, over the same
/// numbering of reference chains.
///
/// `edges` names reference chain pairs that form an interface and `flat` holds, at
/// `e * n^2 + a * n + b`, the DockQ that reference edge `e` earns when its two chains are
/// played by pose chains `a` and `b`. The total maximised is
/// `sum(DockQ) + lambda * ligand`, where the ligand term is the target's own aggregate --
/// the number [`ScoringTarget::score_pose`] reports -- so `lambda` weighs a mean against
/// a sum and is the caller's to choose.
pub struct JointProblem<'a> {
    pub target: &'a JointTarget,
    pub table: &'a PoseTable,
    pub objective: Objective,
    pub lambda: f64,
    pub edges: &'a [(usize, usize)],
    pub flat: &'a [f64],
}

/// What the search proved.
#[derive(Clone, Debug)]
pub struct JointSolution {
    /// `perm[c]` is the pose chain that plays reference chain `c`.
    pub perm: Vec<usize>,
    pub total: f64,
    pub dockq: f64,
    pub ligand: f64,
    /// The bound at the root, before anything was decided. The search exhausts its
    /// tree, so the optimum is certified either way; this says how much the relaxation
    /// left on the table.
    pub root_bound: f64,
    /// Whether the search exhausted its tree. When it did, `perm` is a global optimum
    /// and `root_bound` only says how loose the relaxation was; when it did not, `perm`
    /// is the best found so far and `root_bound` is the certified ceiling above it.
    pub exact: bool,
    /// Permutations the tree search scored, against the `C!` it did not.
    pub nodes: u64,
    /// Permutations the incumbent's local search scored before the tree was entered.
    /// Separate from `nodes` because it is a different kind of work: it buys a starting
    /// answer and tighter pruning, not a proof.
    pub incumbent_nodes: u64,
    /// Bounds evaluated. This, not `nodes`, is what the search costs: a bound closes a
    /// subtree, and closing one early is the whole saving.
    pub bounds: u64,
}

struct Search<'a> {
    problem: &'a JointProblem<'a>,
    n: usize,
    /// Reference chains in the order they are decided.
    order: Vec<usize>,
    /// One buffer per depth, holding that node's candidates while they are ranked.
    /// Kept across nodes so the ranking costs no allocation.
    ranked: Vec<Vec<(f64, usize)>>,
    /// Allowed pose chains per reference chain, before exclusions.
    pools: Vec<Vec<usize>>,
    /// Pose chains already handed out.
    taken: Vec<bool>,
    partial: Vec<Option<usize>>,
    /// The same decisions as `partial`, as values a one-element slice can borrow.
    fixed: Vec<usize>,
    best: f64,
    best_perm: Vec<usize>,
    nodes: u64,
    incumbent_nodes: u64,
    bounds: u64,
    deadline: Option<std::time::Instant>,
    /// Set once the deadline passes, and never cleared: the tree was not exhausted.
    stopped: bool,
}

impl JointProblem<'_> {
    fn n_chains(&self) -> usize {
        self.target.n_chains()
    }

    /// The DockQ of a full permutation.
    pub fn dockq_of(&self, perm: &[usize]) -> f64 {
        let n = self.n_chains();
        self.edges
            .iter()
            .enumerate()
            .map(|(e, &(p, q))| self.flat[e * n * n + perm[p] * n + perm[q]])
            .sum()
    }

    /// The joint objective of a full permutation.
    pub fn total_of(&self, perm: &[usize]) -> f64 {
        self.dockq_of(perm) + self.lambda * self.table.value(self.target, perm, self.objective)
    }

    /// Every permutation, in enumeration order. Exponential by construction; it exists to
    /// check the search, and to answer small problems where a search would not pay.
    pub fn solve_exhaustive(&self, groups: &[Vec<usize>]) -> JointSolution {
        let mut best = f64::NEG_INFINITY;
        let mut best_perm = Vec::new();
        let mut nodes = 0u64;
        for perm in all_permutations(self.n_chains(), groups) {
            nodes += 1;
            let total = self.total_of(&perm);
            if total > best {
                best = total;
                best_perm = perm;
            }
        }
        self.finish(best_perm, best, best, true, nodes, 0, 0)
    }

    /// The joint optimum, by branch-and-bound over the chain permutation.
    ///
    /// The bound is the DockQ already earned, plus the best each undecided interface
    /// could still earn on its own, plus `lambda` times the ligand table's own bound.
    /// Every part of it relaxes a constraint rather than adding one, so the bound is
    /// never below the truth and an exhausted search returns a certified optimum.
    /// As [`JointProblem::solve`], giving up after `seconds`.
    ///
    /// The bound relaxes every ligand on its own, so it keeps nothing of the fact that
    /// two ligands reading the same chain must agree about it. Where the ligands are many
    /// and their supports overlap -- a twelve-chain ring with sixteen ligands in
    /// two- and three-chain pockets is the case that found this -- that is weak enough
    /// that the search does not finish. Stopping returns the best permutation found with
    /// the certified ceiling above it, which is an answer with a known error bar rather
    /// than no answer.
    pub fn solve_within(&self, groups: &[Vec<usize>], seconds: f64) -> JointSolution {
        self.search(groups, Some(seconds))
    }

    pub fn solve(&self, groups: &[Vec<usize>]) -> JointSolution {
        self.search(groups, None)
    }

    fn search(&self, groups: &[Vec<usize>], seconds: Option<f64>) -> JointSolution {
        let n = self.n_chains();
        let mut pools = vec![Vec::new(); n];
        for (c, pool) in pools.iter_mut().enumerate() {
            match groups.iter().find(|g| g.contains(&c)) {
                // A chain in no group is fixed to itself, which is a pool of one.
                None => pool.push(c),
                Some(g) => pool.extend_from_slice(g),
            }
        }

        let mut degree = vec![0usize; n];
        for &(p, q) in self.edges {
            degree[p] += 1;
            degree[q] += 1;
        }
        let mut in_support = vec![false; n];
        for k in 0..self.table.n_ligands() {
            for &c in self.target.support(k) {
                in_support[c] = true;
            }
        }

        // A chain that no ligand reads and no interface touches cannot change the total,
        // whatever it is given. Branching on it would multiply the search by the size of
        // its group for nothing, which on a real homomer is the difference between a
        // search and an enumeration: a sixteen-chain ring with five ligands has eleven
        // such chains and 20 922 789 888 000 permutations, of which all but a handful
        // differ only in them. They are left out of the search and filled in at the end.
        let decided: Vec<usize> = (0..n).filter(|&c| in_support[c] || degree[c] > 0).collect();

        // Among the rest, decide first the chains that constrain the most.
        let mut order = decided;
        order.sort_by_key(|&c| {
            (
                std::cmp::Reverse(in_support[c]),
                std::cmp::Reverse(degree[c]),
                pools[c].len(),
            )
        });

        let mut search = Search {
            problem: self,
            n,
            ranked: vec![Vec::new(); order.len() + 1],
            order,
            pools,
            taken: vec![false; n],
            partial: vec![None; n],
            fixed: vec![usize::MAX; n],
            best: f64::NEG_INFINITY,
            best_perm: Vec::new(),
            nodes: 0,
            incumbent_nodes: 0,
            bounds: 0,
            deadline: seconds
                .map(|s| std::time::Instant::now() + std::time::Duration::from_secs_f64(s)),
            stopped: false,
        };
        // A first incumbent prunes from the root, and when the time limit stops the
        // search it is the answer, so it is worth more than the handful of permutations
        // it costs.
        if let Some(seed) = search.greedy_seed() {
            let (perm, total) = search.two_opt(seed);
            search.best = total;
            search.best_perm = perm;
        }
        search.bounds += 1;
        let root = search.bound();
        search.step(0);

        let best = search.best;
        let exact = !search.stopped;
        self.finish(
            search.best_perm,
            best,
            root.max(best),
            exact,
            search.nodes,
            search.incumbent_nodes,
            search.bounds,
        )
    }

    // Grouping these would only move the list somewhere else: each is a distinct part of
    // the answer the solution reports.
    #[allow(clippy::too_many_arguments)]
    fn finish(
        &self,
        perm: Vec<usize>,
        total: f64,
        root_bound: f64,
        exact: bool,
        nodes: u64,
        incumbent_nodes: u64,
        bounds: u64,
    ) -> JointSolution {
        let (dockq, ligand) = if perm.is_empty() {
            (f64::NAN, f64::NAN)
        } else {
            (
                self.dockq_of(&perm),
                self.table.value(self.target, &perm, self.objective),
            )
        };
        JointSolution {
            perm,
            total,
            dockq,
            ligand,
            root_bound,
            exact,
            nodes,
            incumbent_nodes,
            bounds,
        }
    }
}

impl Search<'_> {
    /// The DockQ of the interfaces whose two chains are both decided.
    fn settled_dockq(&self) -> f64 {
        let n = self.n;
        self.problem
            .edges
            .iter()
            .enumerate()
            .filter_map(|(e, &(p, q))| {
                let (a, b) = (self.partial[p]?, self.partial[q]?);
                Some(self.problem.flat[e * n * n + a * n + b])
            })
            .sum()
    }

    /// The most each undecided interface could still earn, each judged alone. Relaxing
    /// the interfaces apart from each other can only raise the sum.
    fn open_dockq(&self) -> f64 {
        let n = self.n;
        let mut total = 0.0;
        for (e, &(p, q)) in self.problem.edges.iter().enumerate() {
            if self.partial[p].is_some() && self.partial[q].is_some() {
                continue;
            }
            let base = e * n * n;
            let mut best = f64::NEG_INFINITY;
            for &a in self.candidates(p) {
                for &b in self.candidates(q) {
                    if a == b {
                        continue;
                    }
                    let v = self.problem.flat[base + a * n + b];
                    if v > best {
                        best = v;
                    }
                }
            }
            if best.is_finite() {
                total += best;
            }
        }
        total
    }

    /// The pose chains reference chain `c` may still be given.
    fn candidates(&self, c: usize) -> &[usize] {
        match self.partial[c] {
            Some(_) => std::slice::from_ref(&self.fixed[c]),
            None => &self.pools[c],
        }
    }

    fn bound(&self) -> f64 {
        let ligand =
            self.problem
                .table
                .bound(self.problem.target, &self.partial, self.problem.objective);
        if ligand == f64::NEG_INFINITY {
            return f64::NEG_INFINITY;
        }
        self.settled_dockq() + self.open_dockq() + self.problem.lambda * ligand
    }

    /// One permutation taken greedily, to start the incumbent off above nothing.
    fn greedy_seed(&self) -> Option<Vec<usize>> {
        let mut perm = vec![usize::MAX; self.n];
        let mut taken = vec![false; self.n];
        // The chains the search decides come first, so that the ones it left out take
        // whatever is still free rather than the other way round.
        let rest: Vec<usize> = (0..self.n).filter(|c| !self.order.contains(c)).collect();
        for &c in self.order.iter().chain(rest.iter()) {
            let pick = self.pools[c].iter().copied().find(|&v| !taken[v])?;
            taken[pick] = true;
            perm[c] = pick;
        }
        Some(perm)
    }

    /// Fills in the chains the search left out, with any assignment their groups allow.
    ///
    /// They are there by definition unable to change the total, so which one they get
    /// does not matter -- only that the result is a permutation, since everything
    /// downstream indexes by it.
    fn complete(&self) -> Vec<usize> {
        let mut perm = vec![usize::MAX; self.n];
        let mut taken = self.taken.clone();
        for (c, slot) in perm.iter_mut().enumerate() {
            if let Some(v) = self.partial[c] {
                *slot = v;
            }
        }
        for (c, slot) in perm.iter_mut().enumerate() {
            if *slot == usize::MAX {
                let free = self.pools[c]
                    .iter()
                    .copied()
                    .find(|&v| !taken[v])
                    .expect("a group has room for every chain in it");
                taken[free] = true;
                *slot = free;
            }
        }
        perm
    }

    /// Exchanges pairs of chains until no exchange helps.
    ///
    /// The greedy seed hands every chain the first value still free, which on a ring is
    /// the identity and prunes nothing. Two-opt costs a few hundred table lookups and on
    /// the homomers that ran out of time it is the difference between returning the
    /// optimum unproved and returning something well below it.
    fn two_opt(&mut self, mut perm: Vec<usize>) -> (Vec<usize>, f64) {
        let mut best = self.problem.total_of(&perm);
        self.incumbent_nodes += 1;
        loop {
            let mut improved = false;
            for i in 0..self.order.len() {
                for j in (i + 1)..self.order.len() {
                    let (a, b) = (self.order[i], self.order[j]);
                    // Only an exchange both chains are allowed to make.
                    if !self.pools[a].contains(&perm[b]) || !self.pools[b].contains(&perm[a]) {
                        continue;
                    }
                    perm.swap(a, b);
                    let value = self.problem.total_of(&perm);
                    self.incumbent_nodes += 1;
                    if value > best + 1e-12 {
                        best = value;
                        improved = true;
                    } else {
                        perm.swap(a, b);
                    }
                }
            }
            if !improved {
                break;
            }
        }
        (perm, best)
    }

    fn step(&mut self, depth: usize) {
        if depth == self.order.len() {
            let perm = self.complete();
            self.nodes += 1;
            let total = self.problem.total_of(&perm);
            if total > self.best {
                self.best = total;
                self.best_perm = perm;
            }
            return;
        }
        let c = self.order[depth];
        // Every candidate is bounded before any is entered. The bounds cost the same
        // either way, but ranking them first means the most promising branch sets the
        // incumbent, and its siblings are then cut against a real answer rather than
        // against whatever the pool order happened to put first.
        let mut ranked = std::mem::take(&mut self.ranked[depth]);
        ranked.clear();
        for i in 0..self.pools[c].len() {
            if self.stopped {
                break;
            }
            // Checked per branch rather than per node: a node is a handful of
            // microseconds, and reading the clock is not much less.
            if let Some(deadline) = self.deadline {
                if self.bounds.is_multiple_of(256) && std::time::Instant::now() >= deadline {
                    self.stopped = true;
                    break;
                }
            }
            let v = self.pools[c][i];
            if self.taken[v] {
                continue;
            }
            self.taken[v] = true;
            self.partial[c] = Some(v);
            self.fixed[c] = v;
            self.bounds += 1;
            let bound = self.bound();
            self.partial[c] = None;
            self.fixed[c] = usize::MAX;
            self.taken[v] = false;
            if bound > self.best + 1e-12 {
                ranked.push((bound, v));
            }
        }
        ranked.sort_by(|a, b| b.0.total_cmp(&a.0));
        for &(bound, v) in ranked.iter() {
            if self.stopped {
                break;
            }
            // The incumbent may have improved since this branch was bounded, in which
            // case it no longer needs entering.
            if bound <= self.best + 1e-12 {
                continue;
            }
            self.taken[v] = true;
            self.partial[c] = Some(v);
            self.fixed[c] = v;
            self.step(depth + 1);
            self.partial[c] = None;
            self.fixed[c] = usize::MAX;
            self.taken[v] = false;
        }
        self.ranked[depth] = ranked;
    }
}

/// Every permutation of the chains that respects the interchangeable groups.
pub fn all_permutations(n_chains: usize, groups: &[Vec<usize>]) -> Vec<Vec<usize>> {
    let mut out = vec![vec![usize::MAX; n_chains]];
    for c in 0..n_chains {
        if !groups.iter().any(|g| g.contains(&c)) {
            for perm in &mut out {
                perm[c] = c;
            }
        }
    }
    for group in groups {
        let mut grown = Vec::new();
        for perm in &out {
            for assignment in permutations_of(group) {
                let mut next = perm.clone();
                for (&c, &v) in group.iter().zip(&assignment) {
                    next[c] = v;
                }
                grown.push(next);
            }
        }
        out = grown;
    }
    out
}

fn permutations_of(items: &[usize]) -> Vec<Vec<usize>> {
    if items.is_empty() {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for (i, &head) in items.iter().enumerate() {
        let mut rest = items.to_vec();
        rest.remove(i);
        for mut tail in permutations_of(&rest) {
            tail.insert(0, head);
            out.push(tail);
        }
    }
    out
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

    /// A deterministic stream, so a failure can be reproduced from its seed alone.
    struct Lcg(u64);

    impl Lcg {
        fn next(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }

        fn spread(&mut self, scale: f64) -> f32 {
            ((self.next() - 0.5) * scale) as f32
        }
    }

    /// `n_chains` interchangeable three-atom chains spaced along x, each jittered so no
    /// two are congruent, and `n_ligands` two-atom ligands whose binding sites span
    /// either one chain or two neighbouring ones. The pose is the reference under a
    /// random permutation of the chains, further jittered so the optimum is not a tie.
    fn random_instance(
        seed: u64,
        n_chains: usize,
        n_ligands: usize,
    ) -> (ScoringTarget, JointTarget, Vec<f32>, Vec<Vec<usize>>) {
        random_instance_with(seed, n_chains, n_ligands, true)
    }

    /// As [`random_instance`], choosing whether the ligands are copies of one molecule
    /// or each its own. The chain relaxation is only built in the second case, so a test
    /// of it has to be able to ask for one.
    fn random_instance_with(
        seed: u64,
        n_chains: usize,
        n_ligands: usize,
        one_molecule: bool,
    ) -> (ScoringTarget, JointTarget, Vec<f32>, Vec<Vec<usize>>) {
        let mut rng = Lcg(seed);
        let mut reference: Vec<[f32; 3]> = Vec::new();
        for c in 0..n_chains {
            let x = c as f32 * 12.0;
            for corner in [[0.0, 0.0, 0.0], [4.0, 0.0, 0.0], [0.0, 4.0, 0.0]] {
                reference.push([
                    x + corner[0] + rng.spread(1.5),
                    corner[1] + rng.spread(1.5),
                    corner[2] + rng.spread(1.5),
                ]);
            }
        }
        let n_polymer = reference.len();
        let mut sites = Vec::new();
        for k in 0..n_ligands {
            // Ligands alternate between a one-chain pocket and a two-chain one, so both
            // support widths are exercised.
            let home = k % n_chains;
            let mut site: Vec<u32> = (0..3).map(|i| (home * 3 + i) as u32).collect();
            if k % 2 == 1 && n_chains > 1 {
                let other = (home + 1) % n_chains;
                site.extend((0..3).map(|i| (other * 3 + i) as u32));
            }
            let anchor = reference[site[0] as usize];
            reference.push([anchor[0] + 1.0, anchor[1] + 1.0, anchor[2] + 3.0]);
            reference.push([anchor[0] + 3.0, anchor[1] + 1.0, anchor[2] + 3.0]);
            sites.push(site);
        }

        let mut target = ScoringTarget::new(reference.clone());
        for (k, site) in sites.into_iter().enumerate() {
            let base = (n_polymer + 2 * k) as u32;
            target
                .add_ligand(
                    vec![base, base + 1],
                    site.clone(),
                    site,
                    false,
                    vec![0, 1, 1, 0],
                    if one_molecule { 7 } else { k },
                    true,
                    true,
                )
                .unwrap();
        }

        let mut chain_of = vec![u32::MAX; reference.len()];
        for (atom, slot) in chain_of.iter_mut().take(n_polymer).enumerate() {
            *slot = (atom / 3) as u32;
        }
        let groups = vec![(0..n_chains).collect::<Vec<_>>()];
        let joint = JointTarget::compile(&target, &chain_of, &groups).unwrap();

        // Scramble the chains, then jitter everything.
        let mut shuffled: Vec<usize> = (0..n_chains).collect();
        for i in (1..n_chains).rev() {
            shuffled.swap(i, (rng.next() * (i + 1) as f64) as usize);
        }
        let mut pose = reference.clone();
        for (c, &image) in shuffled.iter().enumerate() {
            for i in 0..3 {
                pose[c * 3 + i] = reference[image * 3 + i];
            }
        }
        let mut flat: Vec<f32> = Vec::with_capacity(pose.len() * 3);
        for p in &pose {
            for &v in p {
                flat.push(v + rng.spread(0.6));
            }
        }
        (target, joint, flat, groups)
    }

    /// A DockQ table over the chain pairs, filled from the same stream.
    fn random_edges(seed: u64, n_chains: usize) -> (Vec<(usize, usize)>, Vec<f64>) {
        let mut rng = Lcg(seed);
        let edges: Vec<(usize, usize)> = (0..n_chains)
            .flat_map(|p| ((p + 1)..n_chains).map(move |q| (p, q)))
            .collect();
        let flat = (0..edges.len() * n_chains * n_chains)
            .map(|_| rng.next())
            .collect();
        (edges, flat)
    }

    #[test]
    fn the_search_finds_what_the_enumeration_finds() {
        for seed in 1..=12u64 {
            let n_chains = 3 + (seed as usize % 3);
            let n_ligands = 1 + (seed as usize % 3);
            let (target, joint, xyz, groups) = random_instance(seed, n_chains, n_ligands);
            let table = joint.tabulate(&target, &xyz);
            let (edges, flat) = random_edges(seed ^ 0x5eed, n_chains);
            for objective in [Objective::LddtPli, Objective::NegRmsd] {
                for lambda in [0.0, 1.0, 25.0] {
                    let problem = JointProblem {
                        target: &joint,
                        table: &table,
                        objective,
                        lambda,
                        edges: &edges,
                        flat: &flat,
                    };
                    let searched = problem.solve(&groups);
                    let enumerated = problem.solve_exhaustive(&groups);
                    assert!(
                        (searched.total - enumerated.total).abs() < 1e-9,
                        "seed {seed}, {objective:?}, lambda {lambda}: search found \
                         {} where enumeration found {}",
                        searched.total,
                        enumerated.total
                    );
                    assert!(
                        searched.root_bound >= enumerated.total - 1e-9,
                        "seed {seed}: root bound {} is below the optimum {}",
                        searched.root_bound,
                        enumerated.total
                    );
                }
            }
        }
    }

    #[test]
    fn the_solution_is_consistent_with_the_kernel_it_chose() {
        let (target, joint, xyz, groups) = random_instance(5, 4, 3);
        let table = joint.tabulate(&target, &xyz);
        let (edges, flat) = random_edges(5, 4);
        let problem = JointProblem {
            target: &joint,
            table: &table,
            objective: Objective::LddtPli,
            lambda: 10.0,
            edges: &edges,
            flat: &flat,
        };
        let solution = problem.solve(&groups);
        let mut buf = Scratch::default();
        let map = joint.atom_map(&solution.perm);
        let (lddt, _) = target.score_pose_mapped(&xyz, Some(&map), true, &mut buf);
        assert!(
            (solution.ligand - lddt).abs() < 1e-12,
            "the solver reports {} where the kernel scores {lddt}",
            solution.ligand
        );
        assert!((solution.total - (solution.dockq + 10.0 * lddt)).abs() < 1e-9);
    }

    #[test]
    fn the_chain_permutation_is_not_decided_by_dockq_alone() {
        // With no ligand weight the DockQ table alone picks the permutation; with a
        // large one the ligands do. If the two never disagreed there would be nothing
        // to solve jointly.
        let mut disagreements = 0;
        for seed in 1..=12u64 {
            let (target, joint, xyz, groups) = random_instance(seed, 4, 2);
            let table = joint.tabulate(&target, &xyz);
            let (edges, flat) = random_edges(seed ^ 0x5eed, 4);
            let of = |lambda| {
                JointProblem {
                    target: &joint,
                    table: &table,
                    objective: Objective::LddtPli,
                    lambda,
                    edges: &edges,
                    flat: &flat,
                }
                .solve(&groups)
                .perm
            };
            if of(0.0) != of(50.0) {
                disagreements += 1;
            }
        }
        assert!(
            disagreements > 0,
            "the ligand term never moved the chain permutation, so the fixture proves \
             nothing about solving them together"
        );
    }

    #[test]
    fn the_search_is_cheaper_than_the_enumeration_it_replaces() {
        // The point of the bound is that the permutations it never scores grow with the
        // chain count. If the search ever had to visit them all, the joint problem would
        // be no cheaper solved together than apart.
        let mut report = Vec::new();
        for n_chains in 4..=7usize {
            let (target, joint, xyz, groups) = random_instance(3, n_chains, 3);
            let table = joint.tabulate(&target, &xyz);
            let (edges, flat) = random_edges(3, n_chains);
            let problem = JointProblem {
                target: &joint,
                table: &table,
                objective: Objective::LddtPli,
                lambda: 20.0,
                edges: &edges,
                flat: &flat,
            };
            let start = std::time::Instant::now();
            let searched = problem.solve(&groups);
            let search_time = start.elapsed();
            let start = std::time::Instant::now();
            let enumerated = problem.solve_exhaustive(&groups);
            let enumeration_time = start.elapsed();
            assert!((searched.total - enumerated.total).abs() < 1e-9);
            report.push((
                n_chains,
                searched.bounds,
                enumerated.nodes,
                search_time,
                enumeration_time,
            ));
        }
        // A bound costs more than scoring one permutation, so the node counts alone
        // would flatter the search; the times are what decides where it starts to pay.
        for &(n, bounds, all, searched, enumerated) in &report {
            println!(
                "{n} chains: {bounds} bounds in {searched:?}, {all} permutations in {enumerated:?}"
            );
        }
        let (_, searched, all, _, _) = *report.last().unwrap();
        assert!(
            searched * 4 < all,
            "the bound pruned almost nothing at the largest size: {searched} of {all}"
        );
    }

    #[test]
    fn the_search_still_matches_the_enumeration_when_the_pockets_overlap() {
        // The case the chain relaxation exists for: more ligands than chains, their
        // supports overlapping, so the independent bound keeps almost nothing.
        for seed in 20..=27u64 {
            let n_chains = 5 + (seed as usize % 2);
            let (target, joint, xyz, groups) =
                random_instance_with(seed, n_chains, n_chains + 2, false);
            let table = joint.tabulate(&target, &xyz);
            let problem = JointProblem {
                target: &joint,
                table: &table,
                objective: Objective::LddtPli,
                lambda: 1.0,
                edges: &[],
                flat: &[],
            };
            let searched = problem.solve(&groups);
            let enumerated = problem.solve_exhaustive(&groups);
            assert!(
                (searched.total - enumerated.total).abs() < 1e-9,
                "seed {seed}: search found {} where enumeration found {}",
                searched.total,
                enumerated.total
            );
        }
    }

    #[test]
    fn the_indexed_bound_is_the_scanned_bound() {
        // The index is only worth having if it changed the price and nothing else, so
        // this holds it to the scan bit for bit, over partial assignments of every depth.
        let mut compared = 0;
        for seed in 60..=71u64 {
            let n_chains = 4 + (seed as usize % 3);
            let (target, joint, xyz, groups) = random_instance(seed, n_chains, n_chains);
            let table = joint.tabulate(&target, &xyz);
            for objective in [Objective::LddtPli, Objective::NegRmsd] {
                for perm in all_permutations(n_chains, &groups) {
                    for depth in 0..=n_chains {
                        let partial: Vec<Option<usize>> = (0..n_chains)
                            .map(|c| (c < depth).then_some(perm[c]))
                            .collect();
                        let fast = table.bound(&joint, &partial, objective);
                        let slow = table.bound_by_scanning(&joint, &partial, objective);
                        assert!(
                            fast.to_bits() == slow.to_bits() || (fast - slow).abs() < 1e-12,
                            "seed {seed}, {objective:?}, depth {depth}: {fast} != {slow}"
                        );
                        compared += 1;
                    }
                }
            }
        }
        assert!(compared > 1000, "only {compared} comparisons");
    }

    #[test]
    fn a_ligand_too_wide_to_index_still_gets_the_right_bound() {
        // Past the pattern budget the block is scanned instead. The budget is far above
        // anything a test fixture reaches, so this lowers it by hand to take that path.
        let n_chains = 5;
        let (target, joint, xyz, groups) = random_instance(3, n_chains, 3);
        let mut table = joint.tabulate(&target, &xyz);
        // Drop the index, which is what being over budget leaves behind.
        table.patterns.clear();
        table.reached.clear();
        table.pattern_offsets = vec![0; table.pattern_offsets.len()];
        for perm in all_permutations(n_chains, &groups) {
            for depth in 0..=n_chains {
                let partial: Vec<Option<usize>> = (0..n_chains)
                    .map(|c| (c < depth).then_some(perm[c]))
                    .collect();
                let scanned = table.bound(&joint, &partial, Objective::LddtPli);
                let truth = table.bound_by_scanning(&joint, &partial, Objective::LddtPli);
                assert_eq!(scanned.to_bits(), truth.to_bits());
            }
        }
    }

    #[test]
    fn the_two_assignment_solvers_agree() {
        // The bound swapped the subset DP for the Hungarian algorithm on speed alone.
        // They answer the same question, so they had better give the same number.
        let mut rng = Lcg(31);
        for m in 1..=8usize {
            for _ in 0..20 {
                let cost: Vec<f64> = (0..m * m).map(|_| rng.next() * 10.0).collect();
                let (mut dp, mut negated) = (Vec::new(), Vec::new());
                let hungarian = assign_best(&cost, m, &mut negated, &mut dp);
                let subset = crate::ligand_metrics::assign_min(&cost, m, &mut dp);
                assert!(
                    (hungarian - subset).abs() < 1e-9,
                    "m={m}: {hungarian} against {subset}"
                );
            }
        }
    }

    #[test]
    fn chains_no_ligand_reads_cost_the_search_nothing() {
        // Six chains and one ligand, which reads one of them. The other five are
        // interchangeable without effect, and a search that branched on them would do
        // 720 times the work for the same answer.
        let (target, joint, xyz, groups) = random_instance(9, 6, 1);
        let table = joint.tabulate(&target, &xyz);
        let problem = JointProblem {
            target: &joint,
            table: &table,
            objective: Objective::LddtPli,
            lambda: 1.0,
            edges: &[],
            flat: &[],
        };
        let searched = problem.solve(&groups);
        let enumerated = problem.solve_exhaustive(&groups);
        assert!((searched.total - enumerated.total).abs() < 1e-9);
        assert!(
            searched.bounds <= 8,
            "one ligand on one chain should cost about one chain's worth of bounds, not              {}",
            searched.bounds
        );
        // The answer is still a permutation: everything downstream indexes by it.
        let mut seen = searched.perm.clone();
        seen.sort_unstable();
        assert_eq!(seen, (0..6).collect::<Vec<_>>());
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
