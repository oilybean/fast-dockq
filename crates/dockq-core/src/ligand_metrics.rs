//! lDDT-PLI and binding-site-aligned ligand RMSD, optimised exactly over symmetry.
//!
//! The reference is compiled once into a [`ScoringTarget`]: binding sites, superposition
//! anchors, reference distances and ligand automorphisms are all resolved there, so a pose
//! costs only the work that moves with the coordinates. Poses are then scored from a flat
//! `[n_poses, n_atoms, 3]` float32 buffer, which a caller can hand over without copying.
//!
//! Two kinds of symmetry are handled, and both are optimised exactly rather than greedily:
//!
//! * the automorphisms of each ligand, from [`crate::ligand::MoleculeGraph`];
//! * the assignment of interchangeable copies of one molecule, by dynamic programming over
//!   subsets of columns, which is exact and costs `O(m^2 2^m)` for `m` copies.
//!
//! Polymer chain permutations are the third kind and are not handled here: the caller fixes
//! the chain correspondence before scoring. [`crate::chainmap`] solves that part.
//!
//! The definitions follow peppr's. lDDT-PLI counts, over the ligand-to-site atom pairs
//! within 6 A in either the reference or the pose, how many of the four tolerances
//! 0.5/1/2/4 A the distance deviation meets; the arithmetic is float32 up to the deviation,
//! as it is in biotite. The RMSD superposes the pose binding site onto the reference one
//! with the same iterative outlier schedule peppr uses, then measures the ligand.

use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

use nalgebra::Vector3;
use rayon::prelude::*;

use crate::error::{DockQError, Result};
use crate::kabsch::{kabsch, RigidTransform};

/// Contacts within 6 A count towards lDDT-PLI; stored squared, in float32 as biotite has it.
const LDDT_RADIUS_SQ: f32 = 36.0;
/// The four distance tolerances lDDT averages over.
const LDDT_BINS: [f64; 4] = [0.5, 1.0, 2.0, 4.0];
/// An anchor further than this from its reference after superposition is an outlier.
const OUTLIER_DISTANCE: f64 = 3.0;
/// peppr's cap on outlier-removal rounds.
const MAX_ITERATIONS: usize = 5;
/// Below this many anchors the superposition falls back to using all of them.
const MIN_ANCHORS: usize = 3;
/// The copy assignment is a subset DP, so the number of interchangeable copies is capped.
const MAX_COPIES: usize = 20;

struct Ligand {
    /// Global atom indices of the ligand, in reference order.
    atoms: Vec<u32>,
    /// Global atom indices of the binding-site atoms that are lDDT partners.
    site: Vec<u32>,
    /// Reference ligand-to-site distances, row-major `[L, S]`, float32 as in biotite.
    ref_d: Vec<f32>,
    /// Global atom indices of the superposition anchors.
    anchors: Vec<u32>,
    /// Whether the anchors are refined by iterative outlier removal.
    iterative: bool,
    /// Automorphisms, row-major `[n_auto, L]`: `autos[p][i]` is the pose atom (local
    /// index) matched to reference atom `i`.
    autos: Vec<u32>,
    n_auto: usize,
    /// Every `(i, a)` atom pair that occurs in at least one automorphism.
    pairs: Vec<(u32, u32)>,
    /// `[L, L]` lookup from `(i, a)` to its position in `pairs`.
    pair_slot: Vec<u32>,
    lddt_defined: bool,
    rmsd_defined: bool,
}

/// A reference structure compiled for scoring.
pub struct ScoringTarget {
    n_atoms: usize,
    ref_xyz: Vec<[f32; 3]>,
    ligands: Vec<Ligand>,
    /// Groups of ligand indices whose copies may be exchanged.
    classes: Vec<Vec<usize>>,
    class_of: Vec<usize>,
}

/// Per-thread buffers, reused across poses so scoring allocates nothing.
#[derive(Default)]
pub struct Scratch {
    site: Vec<[f32; 3]>,
    moved: Vec<Vector3<f64>>,
    table: Vec<(u32, u32, f64)>,
    dp: Vec<f64>,
    lddt_cost: Vec<f64>,
    rmsd_cost: Vec<f64>,
}

#[inline]
fn atom(xyz: &[f32], idx: u32) -> [f32; 3] {
    let o = idx as usize * 3;
    [xyz[o], xyz[o + 1], xyz[o + 2]]
}

/// The pose atom that plays reference atom `i` under a chain correspondence.
///
/// `None` is the identity, which is what a caller who has already fixed the
/// correspondence by atom order wants.
#[inline]
fn played_by(map: Option<&[u32]>, i: u32) -> u32 {
    match map {
        Some(m) => m[i as usize],
        None => i,
    }
}

#[inline]
fn to_f64(p: [f32; 3]) -> Vector3<f64> {
    Vector3::new(p[0] as f64, p[1] as f64, p[2] as f64)
}

impl ScoringTarget {
    /// Starts a target from the reference coordinates, one row per atom.
    pub fn new(ref_xyz: Vec<[f32; 3]>) -> Self {
        Self {
            n_atoms: ref_xyz.len(),
            ref_xyz,
            ligands: Vec::new(),
            classes: Vec::new(),
            class_of: Vec::new(),
        }
    }

    pub fn n_atoms(&self) -> usize {
        self.n_atoms
    }

    pub fn n_ligands(&self) -> usize {
        self.ligands.len()
    }

    /// The binding-site and anchor atoms of ligand `k`, which are the only reference
    /// atoms whose pose counterpart a polymer chain permutation can change.
    pub fn site_and_anchors(&self, k: usize) -> impl Iterator<Item = u32> + '_ {
        let lig = &self.ligands[k];
        lig.site.iter().chain(lig.anchors.iter()).copied()
    }

    /// What the target was built with, ligand by ligand. A compiler is only as good as
    /// these are, so they are readable rather than sealed in: two compilers can be held
    /// against each other field by field instead of only through the scores they lead to.
    pub fn ligand_atoms(&self, k: usize) -> &[u32] {
        &self.ligands[k].atoms
    }

    pub fn ligand_site(&self, k: usize) -> &[u32] {
        &self.ligands[k].site
    }

    pub fn ligand_anchors(&self, k: usize) -> &[u32] {
        &self.ligands[k].anchors
    }

    /// Whether the binding-site superposition removes outliers, which it does only when
    /// there were enough site residues to take one representative atom each.
    pub fn ligand_is_iterative(&self, k: usize) -> bool {
        self.ligands[k].iterative
    }

    pub fn ligand_n_automorphisms(&self, k: usize) -> usize {
        self.ligands[k].n_auto
    }

    /// The class of interchangeable copies ligand `k` belongs to.
    pub fn ligand_class(&self, k: usize) -> usize {
        self.class_of[k]
    }

    pub(crate) fn class_members(&self) -> &[Vec<usize>] {
        &self.classes
    }

    pub(crate) fn lddt_defined(&self, k: usize) -> bool {
        self.ligands[k].lddt_defined
    }

    /// The two metrics of reference ligand `r` measured against the pose copy `c` of the
    /// same molecule, under one chain correspondence. This is the cell the joint solver
    /// tabulates; [`ScoringTarget::score_pose_mapped`] is the same arithmetic with the
    /// assignment over copies closed on top.
    /// The superposition of reference ligand `r`'s binding site under one chain
    /// correspondence.
    ///
    /// It depends on the reference ligand and the correspondence, and not at all on which
    /// copy the ligand is about to be measured against, so a caller scoring a whole row
    /// of copies computes it once and passes it to [`ScoringTarget::pair_under`] for each.
    pub(crate) fn site_transform(
        &self,
        r: usize,
        xyz: &[f32],
        map: Option<&[u32]>,
    ) -> Option<RigidTransform> {
        let lig = &self.ligands[r];
        lig.rmsd_defined
            .then(|| self.binding_site_transform(lig, xyz, map))
    }

    pub(crate) fn pair_under(
        &self,
        r: usize,
        c: usize,
        xyz: &[f32],
        map: Option<&[u32]>,
        transform: Option<&RigidTransform>,
        buf: &mut Scratch,
    ) -> (f64, f64) {
        self.ligand_pair_scores(
            &self.ligands[r],
            &self.ligands[c].atoms,
            xyz,
            transform,
            true,
            map,
            buf,
        )
    }

    /// Adds one ligand.
    ///
    /// `atoms`, `site` and `anchors` index the reference. `autos` is row-major
    /// `[n_auto, atoms.len()]` and must contain the identity. `class_id` is shared by
    /// ligands that are copies of one molecule and so may be exchanged; `lddt_defined` and
    /// `rmsd_defined` say whether each metric exists for this ligand at all, which it does
    /// not when the structure has no polymer near it.
    #[allow(clippy::too_many_arguments)]
    pub fn add_ligand(
        &mut self,
        atoms: Vec<u32>,
        site: Vec<u32>,
        anchors: Vec<u32>,
        iterative: bool,
        autos: Vec<u32>,
        class_id: usize,
        lddt_defined: bool,
        rmsd_defined: bool,
    ) -> Result<()> {
        let setup = |message: &str| DockQError::LigandSetup(message.to_string());
        let l = atoms.len();
        if l == 0 {
            return Err(setup("a ligand needs at least one atom"));
        }
        let n = self.n_atoms as u32;
        if atoms.iter().chain(&site).chain(&anchors).any(|&i| i >= n) {
            return Err(setup("atom index out of range"));
        }
        if autos.is_empty() || !autos.len().is_multiple_of(l) {
            return Err(setup("autos must have shape [n_auto >= 1, L]"));
        }
        let n_auto = autos.len() / l;
        if autos.iter().any(|&a| a as usize >= l) {
            return Err(setup("automorphism index out of range"));
        }
        if rmsd_defined && anchors.is_empty() {
            return Err(setup("rmsd_defined requires anchors"));
        }

        // The automorphisms touch far fewer than all L^2 atom pairs, so the per-pose work
        // is done once per distinct pair and then read back through `pair_slot`.
        let mut pair_slot = vec![u32::MAX; l * l];
        let mut pairs = Vec::new();
        for p in 0..n_auto {
            for i in 0..l {
                let a = autos[p * l + i] as usize;
                if pair_slot[i * l + a] == u32::MAX {
                    pair_slot[i * l + a] = pairs.len() as u32;
                    pairs.push((i as u32, a as u32));
                }
            }
        }

        let s = site.len();
        let mut ref_d = Vec::with_capacity(l * s);
        for &i in &atoms {
            let p = self.ref_xyz[i as usize];
            for &j in &site {
                let q = self.ref_xyz[j as usize];
                let (dx, dy, dz) = (p[0] - q[0], p[1] - q[1], p[2] - q[2]);
                ref_d.push((dx * dx + dy * dy + dz * dz).sqrt());
            }
        }

        let index = self.ligands.len();
        match self.class_of.iter().position(|&c| c == class_id) {
            Some(first) => {
                if self.ligands[first].atoms.len() != l {
                    return Err(setup("copies of one molecule differ in size"));
                }
                let group = self
                    .classes
                    .iter_mut()
                    .find(|g| g.contains(&first))
                    .expect("every registered ligand belongs to a class");
                if group.len() >= MAX_COPIES {
                    return Err(setup("too many interchangeable copies in one class"));
                }
                group.push(index);
            }
            None => self.classes.push(vec![index]),
        }
        self.class_of.push(class_id);
        self.ligands.push(Ligand {
            atoms,
            site,
            ref_d,
            anchors,
            iterative,
            autos,
            n_auto,
            pairs,
            pair_slot,
            lddt_defined,
            rmsd_defined,
        });
        Ok(())
    }

    /// Superposes the pose binding site of one ligand onto the reference one, with the
    /// outlier-removal schedule of `peppr.bisyrmsd._superimpose_without_outliers`.
    fn binding_site_transform(
        &self,
        lig: &Ligand,
        xyz: &[f32],
        map: Option<&[u32]>,
    ) -> RigidTransform {
        let fixed: Vec<[f32; 3]> = lig
            .anchors
            .iter()
            .map(|&i| self.ref_xyz[i as usize])
            .collect();
        let mobile: Vec<[f32; 3]> = lig
            .anchors
            .iter()
            .map(|&i| atom(xyz, played_by(map, i)))
            .collect();
        if !lig.iterative {
            return kabsch(&fixed, &mobile);
        }

        let n = fixed.len();
        let mut inlier = vec![true; n];
        let mut sub_fixed = Vec::with_capacity(n);
        let mut sub_mobile = Vec::with_capacity(n);
        let mut transform = kabsch(&fixed, &mobile);
        for iteration in 0..MAX_ITERATIONS {
            if iteration > 0 {
                sub_fixed.clear();
                sub_mobile.clear();
                for i in 0..n {
                    if inlier[i] {
                        sub_fixed.push(fixed[i]);
                        sub_mobile.push(mobile[i]);
                    }
                }
                transform = kabsch(&sub_fixed, &sub_mobile);
            }
            let mut updated = inlier.clone();
            for i in 0..n {
                if inlier[i] {
                    let d = (transform.apply(mobile[i]) - to_f64(fixed[i])).norm();
                    updated[i] = d <= OUTLIER_DISTANCE;
                }
            }
            // As in peppr, the loop ends early only when no anchor at all is an outlier.
            if updated.iter().all(|&b| b) {
                break;
            }
            if updated.iter().filter(|&&b| b).count() < MIN_ANCHORS {
                transform = kabsch(&fixed, &mobile);
                break;
            }
            inlier = updated;
        }
        transform
    }

    /// Best lDDT-PLI and squared ligand deviation of reference ligand `lig` against the
    /// pose atoms `pose_atoms` of a copy of the same molecule, over the automorphisms.
    // The reference ligand, the pose it is measured in, how it is superposed, which
    // symmetries are open and where the scratch lives: each is a separate choice, and
    // grouping them into a struct would only move the list.
    #[allow(clippy::too_many_arguments)]
    fn ligand_pair_scores(
        &self,
        lig: &Ligand,
        pose_atoms: &[u32],
        xyz: &[f32],
        transform: Option<&RigidTransform>,
        symmetry: bool,
        map: Option<&[u32]>,
        buf: &mut Scratch,
    ) -> (f64, f64) {
        let l = lig.atoms.len();
        let s = lig.site.len();

        buf.site.clear();
        buf.site
            .extend(lig.site.iter().map(|&i| atom(xyz, played_by(map, i))));
        buf.moved.clear();
        if let Some(t) = transform {
            buf.moved
                .extend(pose_atoms.iter().map(|&i| t.apply(atom(xyz, i))));
        }

        // Conserved contacts and squared deviation for one (reference atom, pose atom) pair.
        let one_pair = |i: usize, a: usize, buf: &Scratch| -> (u32, u32, f64) {
            let mut num = 0u32;
            let mut den = 0u32;
            if lig.lddt_defined {
                let p = atom(xyz, pose_atoms[a]);
                let row = &lig.ref_d[i * s..(i + 1) * s];
                for (q, &dr) in buf.site.iter().zip(row) {
                    let dx = p[0] - q[0];
                    let dy = p[1] - q[1];
                    let dz = p[2] - q[2];
                    let d2 = dx * dx + dy * dy + dz * dz;
                    // A pair counts when it is a contact in the reference or in the pose.
                    if dr * dr <= LDDT_RADIUS_SQ || d2 <= LDDT_RADIUS_SQ {
                        den += 1;
                        let dev = (d2.sqrt() - dr).abs() as f64;
                        num += LDDT_BINS.iter().filter(|&&b| dev <= b).count() as u32;
                    }
                }
            }
            let sd = if transform.is_some() {
                (buf.moved[a] - to_f64(self.ref_xyz[lig.atoms[i] as usize])).norm_squared()
            } else {
                f64::NAN
            };
            (num, den, sd)
        };

        let (mut best_lddt, mut best_sd) = (f64::NAN, f64::NAN);
        if !symmetry || lig.n_auto <= 1 {
            let (mut num, mut den, mut sd) = (0u64, 0u64, 0.0f64);
            for i in 0..l {
                let (n_, d_, s_) = one_pair(i, i, buf);
                num += n_ as u64;
                den += d_ as u64;
                sd += s_;
            }
            if lig.lddt_defined && den > 0 {
                best_lddt = num as f64 / (4.0 * den as f64);
            }
            best_sd = sd;
        } else {
            // Taken out of `buf` so the scratch can still be read while filling it.
            let mut table = std::mem::take(&mut buf.table);
            table.clear();
            table.extend(
                lig.pairs
                    .iter()
                    .map(|&(i, a)| one_pair(i as usize, a as usize, buf)),
            );
            buf.table = table;
            for p in 0..lig.n_auto {
                let perm = &lig.autos[p * l..(p + 1) * l];
                let (mut num, mut den, mut sd) = (0u64, 0u64, 0.0f64);
                for (i, &a) in perm.iter().enumerate() {
                    let (n_, d_, s_) = buf.table[lig.pair_slot[i * l + a as usize] as usize];
                    num += n_ as u64;
                    den += d_ as u64;
                    sd += s_;
                }
                if lig.lddt_defined && den > 0 {
                    let v = num as f64 / (4.0 * den as f64);
                    // Negated comparisons, so that a NaN best is always replaced.
                    #[allow(clippy::neg_cmp_op_on_partial_ord)]
                    if !(best_lddt >= v) {
                        best_lddt = v;
                    }
                }
                #[allow(clippy::neg_cmp_op_on_partial_ord)]
                if !(best_sd <= sd) {
                    best_sd = sd;
                }
            }
        }
        let rmsd = if transform.is_some() {
            (best_sd / l as f64).sqrt()
        } else {
            f64::NAN
        };
        (best_lddt, rmsd)
    }

    /// lDDT-PLI and binding-site-aligned RMSD of one pose, as a flat `[n_atoms, 3]` slice.
    ///
    /// With `symmetry` the two metrics are each optimised exactly over the automorphisms
    /// and over the assignment of interchangeable copies; without it, every ligand is
    /// scored against itself in the given atom order.
    pub fn score_pose(&self, xyz: &[f32], symmetry: bool, buf: &mut Scratch) -> (f64, f64) {
        self.score_pose_mapped(xyz, None, symmetry, buf)
    }

    /// As [`ScoringTarget::score_pose`], under a chain correspondence.
    ///
    /// `map` sends each reference atom to the pose atom that plays it. It is read only
    /// for binding-site and anchor atoms, which are the only place a polymer chain
    /// permutation can reach: the ligand copies are matched by the assignment instead.
    /// Passing `None` is the identity.
    pub fn score_pose_mapped(
        &self,
        xyz: &[f32],
        map: Option<&[u32]>,
        symmetry: bool,
        buf: &mut Scratch,
    ) -> (f64, f64) {
        let mut lddt_sum = 0.0;
        let mut lddt_count = 0usize;
        let mut rmsd_sum = 0.0;

        for class in &self.classes {
            let m = class.len();
            buf.lddt_cost.clear();
            buf.lddt_cost.resize(m * m, 0.0);
            buf.rmsd_cost.clear();
            buf.rmsd_cost.resize(m * m, 0.0);
            for (r, &k) in class.iter().enumerate() {
                let lig = &self.ligands[k];
                let transform = lig
                    .rmsd_defined
                    .then(|| self.binding_site_transform(lig, xyz, map));
                for (c, &kp) in class.iter().enumerate() {
                    if !symmetry && r != c {
                        continue;
                    }
                    let (lddt, rmsd) = self.ligand_pair_scores(
                        lig,
                        &self.ligands[kp].atoms,
                        xyz,
                        transform.as_ref(),
                        symmetry,
                        map,
                        buf,
                    );
                    // Negated so both tables are minimised. An undefined lDDT row is
                    // constant across columns and so cannot affect the assignment.
                    buf.lddt_cost[r * m + c] = if lddt.is_nan() { 0.0 } else { -lddt };
                    buf.rmsd_cost[r * m + c] = rmsd;
                }
            }
            lddt_count += class
                .iter()
                .filter(|&&k| self.ligands[k].lddt_defined)
                .count();
            if symmetry && m > 1 {
                let lddt_cost = std::mem::take(&mut buf.lddt_cost);
                let rmsd_cost = std::mem::take(&mut buf.rmsd_cost);
                lddt_sum -= assign_min(&lddt_cost, m, &mut buf.dp);
                rmsd_sum += assign_min(&rmsd_cost, m, &mut buf.dp);
                buf.lddt_cost = lddt_cost;
                buf.rmsd_cost = rmsd_cost;
            } else {
                for r in 0..m {
                    lddt_sum -= buf.lddt_cost[r * m + r];
                    rmsd_sum += buf.rmsd_cost[r * m + r];
                }
            }
        }

        let lddt = if lddt_count > 0 {
            lddt_sum / lddt_count as f64
        } else {
            f64::NAN
        };
        let rmsd = if self.ligands.is_empty() {
            f64::NAN
        } else {
            rmsd_sum / self.ligands.len() as f64
        };
        (lddt, rmsd)
    }

    /// Scores a flat `[n_poses, n_atoms, 3]` float32 buffer, one entry per pose.
    pub fn score_many(
        &self,
        coords: &[f32],
        symmetry: bool,
        threads: usize,
    ) -> Result<(Vec<f64>, Vec<f64>)> {
        let stride = self.n_atoms * 3;
        if stride == 0 || !coords.len().is_multiple_of(stride) {
            return Err(DockQError::LigandSetup(format!(
                "coordinate buffer of {} values is not a whole number of {}-atom poses",
                coords.len(),
                self.n_atoms
            )));
        }
        let poses: Vec<&[f32]> = coords.chunks_exact(stride).collect();
        let run = || {
            poses
                .par_iter()
                .map(|xyz| {
                    // One scratch per rayon task, reused for every pose it is given.
                    thread_local_scratch(|buf| self.score_pose(xyz, symmetry, buf))
                })
                .unzip()
        };
        Ok(if threads <= 1 {
            let mut buf = Scratch::default();
            poses
                .iter()
                .map(|xyz| self.score_pose(xyz, symmetry, &mut buf))
                .unzip()
        } else {
            pool(threads).install(run)
        })
    }
}

thread_local! {
    static SCRATCH: std::cell::RefCell<Scratch> = std::cell::RefCell::new(Scratch::default());
}

fn thread_local_scratch<T>(f: impl FnOnce(&mut Scratch) -> T) -> T {
    SCRATCH.with(|cell| f(&mut cell.borrow_mut()))
}

/// Minimum-cost perfect assignment on an `m x m` matrix, by dynamic programming over
/// subsets of columns. Exact, and `O(m^2 2^m)`, which is why [`MAX_COPIES`] exists.
pub(crate) fn assign_min(cost: &[f64], m: usize, dp: &mut Vec<f64>) -> f64 {
    if m == 1 {
        return cost[0];
    }
    dp.clear();
    dp.resize(1 << m, f64::INFINITY);
    dp[0] = 0.0;
    for mask in 0usize..(1 << m) {
        let row = mask.count_ones() as usize;
        if row >= m || !dp[mask].is_finite() {
            continue;
        }
        for col in 0..m {
            if mask & (1 << col) == 0 {
                let v = dp[mask] + cost[row * m + col];
                let slot = &mut dp[mask | (1 << col)];
                if v < *slot {
                    *slot = v;
                }
            }
        }
    }
    dp[(1 << m) - 1]
}

/// Thread pools are kept per width, so repeated calls do not pay to start threads.
fn pool(threads: usize) -> Arc<rayon::ThreadPool> {
    static POOLS: OnceLock<Mutex<HashMap<usize, Arc<rayon::ThreadPool>>>> = OnceLock::new();
    let mut pools = POOLS.get_or_init(Default::default).lock().unwrap();
    pools
        .entry(threads)
        .or_insert_with(|| {
            Arc::new(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .expect("thread pool"),
            )
        })
        .clone()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Three site atoms forming a triangle, and a two-atom ligand above them whose atoms
    /// are the same element, so exchanging them is an automorphism.
    ///
    /// The triangle matters: three collinear anchors leave the superposition free to spin
    /// about their axis, and every RMSD here would be meaningless. Real binding sites are
    /// not collinear, so the module does not check for it.
    fn two_atom_ligand() -> (ScoringTarget, Vec<f32>) {
        let reference = vec![
            [0.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
            [0.0, 4.0, 0.0],
            [1.0, 1.0, 3.0],
            [3.0, 1.0, 3.0],
        ];
        let flat: Vec<f32> = reference.iter().flatten().copied().collect();
        let mut target = ScoringTarget::new(reference);
        target
            .add_ligand(
                vec![3, 4],
                vec![0, 1, 2],
                vec![0, 1, 2],
                false,
                // The identity, then the swap.
                vec![0, 1, 1, 0],
                0,
                true,
                true,
            )
            .unwrap();
        (target, flat)
    }

    fn score(target: &ScoringTarget, xyz: &[f32], symmetry: bool) -> (f64, f64) {
        target.score_pose(xyz, symmetry, &mut Scratch::default())
    }

    #[test]
    fn the_reference_scores_perfectly_against_itself() {
        let (target, flat) = two_atom_ligand();
        let (lddt, rmsd) = score(&target, &flat, true);
        assert_eq!(lddt, 1.0);
        assert!(rmsd < 1e-5, "rmsd was {rmsd}");
    }

    #[test]
    fn symmetry_undoes_a_relabelling_of_the_ligand() {
        let (target, flat) = two_atom_ligand();
        // The same physical pose, with the ligand's two atoms written the other way round.
        let mut swapped = flat.clone();
        for i in 0..3 {
            swapped.swap(9 + i, 12 + i);
        }

        let exact = score(&target, &swapped, true);
        assert_eq!(exact.0, 1.0);
        assert!(exact.1 < 1e-5, "rmsd was {}", exact.1);

        // Taking the atom order as given instead has to score the same pose as wrong.
        let fixed = score(&target, &swapped, false);
        assert!(fixed.0 < 1.0, "lddt without symmetry was {}", fixed.0);
        assert!(fixed.1 > 1.0, "rmsd without symmetry was {}", fixed.1);
    }

    #[test]
    fn moving_the_ligand_away_lowers_lddt_and_shows_up_in_the_rmsd() {
        let (target, flat) = two_atom_ligand();
        // Both ligand atoms 3 A further out, leaving the binding site where it was.
        let mut far = flat.clone();
        for i in [11, 14] {
            far[i] += 3.0;
        }
        let (lddt, rmsd) = score(&target, &far, true);
        assert!(lddt < 1.0, "lddt was {lddt}");
        assert!((rmsd - 3.0).abs() < 1e-5, "rmsd was {rmsd}");
    }

    #[test]
    fn copies_of_one_molecule_are_assigned_exactly() {
        // Two interchangeable single-atom ligands, written into the pose the wrong way
        // round. Exchanging them has to recover the perfect score.
        let reference = vec![
            [0.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
            [0.0, 4.0, 0.0],
            [1.0, 1.0, 3.0],
            [3.0, 1.0, 3.0],
        ];
        let flat: Vec<f32> = reference.iter().flatten().copied().collect();
        let mut target = ScoringTarget::new(reference);
        for atom in [3u32, 4] {
            target
                .add_ligand(
                    vec![atom],
                    vec![0, 1, 2],
                    vec![0, 1, 2],
                    false,
                    vec![0],
                    0,
                    true,
                    true,
                )
                .unwrap();
        }
        let mut swapped = flat.clone();
        for i in 0..3 {
            swapped.swap(9 + i, 12 + i);
        }
        let (lddt, rmsd) = score(&target, &swapped, true);
        assert_eq!(lddt, 1.0);
        assert!(rmsd < 1e-5, "rmsd was {rmsd}");
        assert!(score(&target, &swapped, false).0 < 1.0);
    }

    #[test]
    fn the_assignment_finds_the_minimum_a_greedy_pick_would_miss() {
        // Taking the smallest entry first pins row 0 to column 0 and costs 1 + 100; the
        // optimum pays 2 for row 0 to leave column 0 free, for 3 in all.
        let cost = [1.0, 2.0, 1.0, 100.0];
        assert_eq!(assign_min(&cost, 2, &mut Vec::new()), 3.0);
    }

    #[test]
    fn scoring_many_poses_agrees_with_scoring_them_one_by_one() {
        let (target, flat) = two_atom_ligand();
        let mut moved = flat.clone();
        moved[11] += 1.0;
        let mut batch = flat.clone();
        batch.extend_from_slice(&moved);
        let (lddt, rmsd) = target.score_many(&batch, true, 2).unwrap();
        assert_eq!(lddt.len(), 2);
        assert_eq!((lddt[0], rmsd[0]), score(&target, &flat, true));
        assert_eq!((lddt[1], rmsd[1]), score(&target, &moved, true));
    }

    #[test]
    fn a_buffer_that_is_not_whole_poses_is_rejected() {
        let (target, flat) = two_atom_ligand();
        assert!(target.score_many(&flat[..flat.len() - 1], true, 1).is_err());
    }

    #[test]
    fn a_ligand_may_not_point_outside_the_reference() {
        let mut target = ScoringTarget::new(vec![[0.0, 0.0, 0.0]]);
        assert!(target
            .add_ligand(vec![7], vec![], vec![], false, vec![0], 0, false, false)
            .is_err());
    }
}
