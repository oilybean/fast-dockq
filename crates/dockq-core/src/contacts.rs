use crate::constants::CLASH_THRESHOLD;
use crate::structure::{Chain, Vec3};

#[inline]
fn dist_sq(a: Vec3, b: Vec3) -> f32 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    dx * dx + dy * dy + dz * dz
}

/// Computes minimum squared heavy-atom distance between two residues if their bounding spheres
/// allow them to be within `cutoff`. Returns `None` if guaranteed `> cutoff`.
#[inline]
fn residue_min_dist_sq_within(
    chain1: &Chain,
    r1_idx: usize,
    chain2: &Chain,
    r2_idx: usize,
    cutoff: f32,
) -> Option<f32> {
    let r1 = &chain1.residues[r1_idx];
    let r2 = &chain2.residues[r2_idx];

    let max_center_d = r1.radius + r2.radius + cutoff;
    if dist_sq(r1.center, r2.center) > max_center_d * max_center_d {
        return None;
    }

    let atoms1 = chain1.residue_atoms(r1_idx);
    let atoms2 = chain2.residue_atoms(r2_idx);
    let mut min_d2 = f32::INFINITY;
    for &a in atoms1 {
        for &b in atoms2 {
            let d2 = dist_sq(a, b);
            if d2 < min_d2 {
                min_d2 = d2;
            }
        }
    }
    Some(min_d2)
}

/// Precomputed contact & interface cache for an undirected native chain pair `(a, b)` (`a < b`).
#[derive(Debug, Clone)]
pub struct NativePairCache {
    pub n_a: usize,
    pub n_b: usize,
    /// Total contacts on the full untouched native chains (`< fnat_thresh^2`).
    pub nat_total: usize,
    /// Compact 1-bit bitset of size `n_a * n_b` marking native contacts (`< fnat_thresh^2`).
    contact_bits: Vec<u64>,
    /// Sparse list of `(res_a, res_b)` pairs forming the native interface (`< iface_thresh^2`
    /// all-atom, or `< 8^2` CB/CA in `capri_peptide` mode).
    pub iface_pairs: Vec<(u32, u32)>,
}

impl NativePairCache {
    pub fn build(
        chain_a: &Chain,
        chain_b: &Chain,
        fnat_thresh: f32,
        iface_thresh: f32,
        capri_peptide: bool,
    ) -> Self {
        let n_a = chain_a.len();
        let n_b = chain_b.len();
        let fnat_sq = fnat_thresh * fnat_thresh;
        let iface_sq = iface_thresh * iface_thresh;
        let all_atom_cutoff = if capri_peptide {
            fnat_thresh
        } else {
            iface_thresh.max(fnat_thresh)
        };

        let n_words = (n_a * n_b).div_ceil(64);
        let mut contact_bits = vec![0u64; n_words];
        let mut iface_pairs = Vec::new();
        let mut nat_total = 0usize;

        for i in 0..n_a {
            let cb_a = if capri_peptide {
                chain_a.residues[i].cb_or_ca
            } else {
                None
            };
            let row_off = i * n_b;

            for j in 0..n_b {
                let d2 = residue_min_dist_sq_within(chain_a, i, chain_b, j, all_atom_cutoff);
                if let Some(d2_val) = d2 {
                    if d2_val < fnat_sq {
                        nat_total += 1;
                        let bit = row_off + j;
                        contact_bits[bit >> 6] |= 1u64 << (bit & 63);
                    }
                    if !capri_peptide && d2_val < iface_sq {
                        iface_pairs.push((i as u32, j as u32));
                    }
                }
                if capri_peptide {
                    if let (Some(ca), Some(cb)) = (cb_a, chain_b.residues[j].cb_or_ca) {
                        if dist_sq(ca, cb) < iface_sq {
                            iface_pairs.push((i as u32, j as u32));
                        }
                    }
                }
            }
        }

        Self {
            n_a,
            n_b,
            nat_total,
            contact_bits,
            iface_pairs,
        }
    }

    #[inline]
    pub fn is_contact(&self, r1: usize, r2: usize, transposed: bool) -> bool {
        let (a, b) = if transposed { (r2, r1) } else { (r1, r2) };
        let bit = a * self.n_b + b;
        (self.contact_bits[bit >> 6] >> (bit & 63)) & 1 != 0
    }
}

/// Precomputed sparse contact & clash cache for an undirected model chain pair `(a, b)` (`a < b`).
#[derive(Debug, Clone)]
pub struct ModelPairCache {
    /// Sparse list of `(res_a, res_b)` pairs with heavy-atom `min_dist_sq < fnat_thresh^2`.
    pub contact_pairs: Vec<(u32, u32)>,
    /// Sparse list of `(res_a, res_b)` pairs with heavy-atom `min_dist_sq < CLASH_THRESHOLD^2`.
    pub clash_pairs: Vec<(u32, u32)>,
}

impl ModelPairCache {
    pub fn build(chain_a: &Chain, chain_b: &Chain, fnat_thresh: f32) -> Self {
        let n_a = chain_a.len();
        let n_b = chain_b.len();
        let fnat_sq = fnat_thresh * fnat_thresh;
        let clash_sq = CLASH_THRESHOLD * CLASH_THRESHOLD;
        let cutoff = fnat_thresh.max(CLASH_THRESHOLD);

        let mut contact_pairs = Vec::new();
        let mut clash_pairs = Vec::new();

        for i in 0..n_a {
            for j in 0..n_b {
                if let Some(d2) = residue_min_dist_sq_within(chain_a, i, chain_b, j, cutoff) {
                    if d2 < fnat_sq {
                        contact_pairs.push((i as u32, j as u32));
                    }
                    if d2 < clash_sq {
                        clash_pairs.push((i as u32, j as u32));
                    }
                }
            }
        }

        Self {
            contact_pairs,
            clash_pairs,
        }
    }
}

#[derive(Debug, Clone)]
pub struct ContactAndInterfaceStats {
    pub nat_correct: usize,
    pub nonnat_count: usize,
    pub model_total: usize,
    pub clashes: usize,
    /// Sorted unique indices into the aligned slice `0..aligned_len_1`
    pub iface_res1: Vec<usize>,
    /// Sorted unique indices into the aligned slice `0..aligned_len_2`
    pub iface_res2: Vec<usize>,
}

/// Computes contact stats, clashes, and aligned interface residue subsets in `O(|contacts| + |iface|)`
/// from precomputed undirected `NativePairCache` and `ModelPairCache` using O(1) inverse-index
/// alignment maps (handles unequal lengths, missing residues, and transposed chain order).
#[allow(clippy::too_many_arguments)]
pub fn compute_stats_from_caches(
    native_cache: &NativePairCache,
    native_transposed: bool,
    model_cache: &ModelPairCache,
    model_transposed: bool,
    mod_to_aln1: &[u32],
    ref_to_aln1: &[u32],
    aln_ref1: &[usize],
    mod_to_aln2: &[u32],
    ref_to_aln2: &[u32],
    aln_ref2: &[usize],
) -> ContactAndInterfaceStats {
    let n1 = aln_ref1.len();
    let n2 = aln_ref2.len();

    let mut nat_correct = 0usize;
    let mut nonnat_count = 0usize;
    let mut model_total = 0usize;

    for &(pa, pb) in &model_cache.contact_pairs {
        let (m1, m2) = if model_transposed {
            (pb as usize, pa as usize)
        } else {
            (pa as usize, pb as usize)
        };
        let ai = mod_to_aln1[m1];
        if ai == u32::MAX {
            continue;
        }
        let aj = mod_to_aln2[m2];
        if aj == u32::MAX {
            continue;
        }
        model_total += 1;
        let r1 = aln_ref1[ai as usize];
        let r2 = aln_ref2[aj as usize];
        if native_cache.is_contact(r1, r2, native_transposed) {
            nat_correct += 1;
        } else {
            nonnat_count += 1;
        }
    }

    let mut clashes = 0usize;
    for &(pa, pb) in &model_cache.clash_pairs {
        let (m1, m2) = if model_transposed {
            (pb as usize, pa as usize)
        } else {
            (pa as usize, pb as usize)
        };
        if mod_to_aln1[m1] != u32::MAX && mod_to_aln2[m2] != u32::MAX {
            clashes += 1;
        }
    }

    let mut in_iface1 = vec![false; n1];
    let mut in_iface2 = vec![false; n2];
    for &(pa, pb) in &native_cache.iface_pairs {
        let (r1, r2) = if native_transposed {
            (pb as usize, pa as usize)
        } else {
            (pa as usize, pb as usize)
        };
        let ai = ref_to_aln1[r1];
        if ai == u32::MAX {
            continue;
        }
        let aj = ref_to_aln2[r2];
        if aj == u32::MAX {
            continue;
        }
        in_iface1[ai as usize] = true;
        in_iface2[aj as usize] = true;
    }

    let iface_res1 = in_iface1
        .into_iter()
        .enumerate()
        .filter_map(|(i, b)| b.then_some(i))
        .collect();
    let iface_res2 = in_iface2
        .into_iter()
        .enumerate()
        .filter_map(|(j, b)| b.then_some(j))
        .collect();

    ContactAndInterfaceStats {
        nat_correct,
        nonnat_count,
        model_total,
        clashes,
        iface_res1,
        iface_res2,
    }
}
