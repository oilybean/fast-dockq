use serde::Serialize;

use crate::align::{align_global, AlignmentResult};
use crate::contacts::{compute_stats_from_caches, ModelPairCache, NativePairCache};
use crate::kabsch::{kabsch, superimposed_rmsd, transformed_rmsd, RigidTransform};
use crate::structure::{Chain, Vec3};

#[derive(Debug, Clone, Serialize)]
pub struct InterfaceResult {
    pub native_chain1: String,
    pub native_chain2: String,
    pub model_chain1: String,
    pub model_chain2: String,
    #[serde(rename = "DockQ")]
    pub dockq: f64,
    #[serde(rename = "F1")]
    pub f1: f64,
    #[serde(rename = "iRMSD")]
    pub irmsd: f64,
    #[serde(rename = "LRMSD")]
    pub lrmsd: f64,
    pub fnat: f64,
    pub nat_correct: usize,
    pub nat_total: usize,
    pub fnonnat: f64,
    pub nonnat_count: usize,
    pub model_total: usize,
    pub clashes: usize,
    pub len1: usize,
    pub len2: usize,
    pub class1: &'static str,
    pub class2: &'static str,
    #[serde(skip)]
    pub atom_mapping: Vec<usize>,
    pub is_het: Option<String>,
}

#[inline]
pub fn dockq_formula(fnat: f64, irms: f64, lrms: f64) -> f64 {
    let i_term = 1.0 / (1.0 + (irms / 1.5) * (irms / 1.5));
    let l_term = 1.0 / (1.0 + (lrms / 8.5) * (lrms / 8.5));
    (fnat + i_term + l_term) / 3.0
}

#[inline]
pub fn f1_score(tp: usize, fp: usize, p: usize) -> f64 {
    let denom = tp + fp + p;
    if denom == 0 {
        0.0
    } else {
        (2 * tp) as f64 / denom as f64
    }
}

/// Aligns a model chain against a native chain, either by sequence (default) or by residue number
/// (`no_align = true`, matching DockQ's `align_chains(use_numbering=True)`).
pub fn align_chain_pair(
    model_chain: &Chain,
    native_chain: &Chain,
    no_align: bool,
) -> AlignmentResult {
    if no_align {
        let model_nums: Vec<i32> = model_chain.residues.iter().map(|r| r.id.resseq).collect();
        let native_nums: Vec<i32> = native_chain.residues.iter().map(|r| r.id.resseq).collect();
        align_global(&model_nums, &native_nums)
    } else {
        align_global(
            model_chain.sequence.as_bytes(),
            native_chain.sequence.as_bytes(),
        )
    }
}

/// Precomputed alignment + inverse residue maps + aligned backbone atoms + full-chain Kabsch transform
/// for a single `(model_chain, native_chain)` pair. Reused across all interfaces involving this pair.
#[derive(Debug, Clone)]
pub struct PreparedChainPair {
    pub aln: AlignmentResult,
    /// `mod_to_aln[orig_mod_res]` = aligned index `0..k`, or `u32::MAX` if not aligned
    pub mod_to_aln: Vec<u32>,
    /// `ref_to_aln[orig_ref_res]` = aligned index `0..k`, or `u32::MAX` if not aligned
    pub ref_to_aln: Vec<u32>,
    /// Matched backbone coordinates in native chain across all aligned residues (flat)
    pub backbone_native: Vec<Vec3>,
    /// Matched backbone coordinates in model chain across all aligned residues (flat)
    pub backbone_model: Vec<Vec3>,
    /// Prefix offsets into `backbone_{native,model}` for each aligned residue `0..=k`
    pub backbone_offsets: Vec<u32>,
    /// Optimal Kabsch transform mapping `backbone_model` onto `backbone_native` (for receptor LRMSD)
    pub receptor_kabsch: RigidTransform,
    compat_transform: Option<crate::kabsch::Transform32>,
}

impl PreparedChainPair {
    pub fn from_alignment(
        model_chain: &Chain,
        native_chain: &Chain,
        aln: AlignmentResult,
    ) -> Self {
        Self::prepare(model_chain, native_chain, aln, false)
    }

    pub(crate) fn prepare(model_chain: &Chain, native_chain: &Chain, aln: AlignmentResult, compat: bool) -> Self {
        let k = aln.matched_a.len();
        let mut mod_to_aln = vec![u32::MAX; model_chain.len()];
        let mut ref_to_aln = vec![u32::MAX; native_chain.len()];
        for (ai, (&ma, &rb)) in aln.matched_a.iter().zip(aln.matched_b.iter()).enumerate() {
            mod_to_aln[ma] = ai as u32;
            ref_to_aln[rb] = ai as u32;
        }

        let mut backbone_native = Vec::with_capacity(k * 4);
        let mut backbone_model = Vec::with_capacity(k * 4);
        let mut backbone_offsets = Vec::with_capacity(k + 1);
        backbone_offsets.push(0);

        for (&ma, &rb) in aln.matched_a.iter().zip(aln.matched_b.iter()) {
            let bb_m = &model_chain.residues[ma].backbone;
            let bb_r = &native_chain.residues[rb].backbone;
            let mut im = 0usize;
            let mut ir = 0usize;
            while im < bb_m.len() && ir < bb_r.len() {
                let (km, cm) = bb_m[im];
                let (kr, cr) = bb_r[ir];
                if km == kr {
                    backbone_model.push(cm);
                    backbone_native.push(cr);
                    im += 1;
                    ir += 1;
                } else if km < kr {
                    im += 1;
                } else {
                    ir += 1;
                }
            }
            backbone_offsets.push(backbone_native.len() as u32);
        }

        let receptor_kabsch = kabsch(&backbone_native, &backbone_model);

        let compat_transform = compat.then(|| crate::kabsch::Transform32::fit(&backbone_native, &backbone_model));
        Self {
            compat_transform,
            aln,
            mod_to_aln,
            ref_to_aln,
            backbone_native,
            backbone_model,
            backbone_offsets,
            receptor_kabsch,
        }
    }

    #[inline]
    pub(crate) fn append_backbone_subset(
        &self,
        subset: &[usize],
        out_model: &mut Vec<Vec3>,
        out_native: &mut Vec<Vec3>,
    ) {
        // DockQ's subset_atoms selects every aligned residue when this chain's subset is empty.
        if subset.is_empty() {
            out_model.extend_from_slice(&self.backbone_model);
            out_native.extend_from_slice(&self.backbone_native);
            return;
        }
        for &ai in subset {
            let s = self.backbone_offsets[ai] as usize;
            let e = self.backbone_offsets[ai + 1] as usize;
            out_model.extend_from_slice(&self.backbone_model[s..e]);
            out_native.extend_from_slice(&self.backbone_native[s..e]);
        }
    }
}

/// Fast DockQ score computation using precomputed undirected contact caches and prepared chain pairs.
/// Returns `None` if `native_cache.nat_total == 0`.
#[allow(clippy::too_many_arguments)]
pub fn calc_interface_dockq_cached(
    model_chain1: &Chain,
    model_chain2: &Chain,
    native_chain1: &Chain,
    native_chain2: &Chain,
    pair1: &PreparedChainPair,
    pair2: &PreparedChainPair,
    native_cache: &NativePairCache,
    native_transposed: bool,
    model_cache: &ModelPairCache,
    model_transposed: bool,
) -> Option<InterfaceResult> {
    let nat_total = native_cache.nat_total;
    if nat_total == 0 {
        return None;
    }

    let stats = compute_stats_from_caches(
        native_cache,
        native_transposed,
        model_cache,
        model_transposed,
        &pair1.mod_to_aln,
        &pair1.ref_to_aln,
        &pair1.aln.matched_b,
        &pair2.mod_to_aln,
        &pair2.ref_to_aln,
        &pair2.aln.matched_b,
    );

    let fnat = stats.nat_correct as f64 / nat_total as f64;
    let fnonnat = if stats.model_total > 0 {
        stats.nonnat_count as f64 / stats.model_total as f64
    } else {
        0.0
    };

    // iRMSD using pre-extracted backbone atom slices
    let cap_iface = (stats.iface_res1.len() + stats.iface_res2.len()) * 4;
    let mut sample_iface_atoms = Vec::with_capacity(cap_iface);
    let mut ref_iface_atoms = Vec::with_capacity(cap_iface);
    pair1.append_backbone_subset(&stats.iface_res1, &mut sample_iface_atoms, &mut ref_iface_atoms);
    pair2.append_backbone_subset(&stats.iface_res2, &mut sample_iface_atoms, &mut ref_iface_atoms);
    let irmsd = if pair1.compat_transform.is_some() {
        crate::kabsch::Transform32::fit(&sample_iface_atoms, &ref_iface_atoms)
            .rmsd(&sample_iface_atoms, &ref_iface_atoms)
    } else {
        superimposed_rmsd(&sample_iface_atoms, &ref_iface_atoms)
    };

    // Receptor vs ligand assignment matches DockQ.py: strictly larger full native chain is receptor;
    // on ties, chain 2 is receptor. Reuse precomputed full-chain Kabsch transform on the receptor!
    let len1 = native_chain1.len();
    let len2 = native_chain2.len();
    let chain1_is_receptor = len1 > len2;
    let (class1, class2) = if chain1_is_receptor {
        ("receptor", "ligand")
    } else {
        ("ligand", "receptor")
    };

    let (receptor, ligand) = if chain1_is_receptor { (pair1, pair2) } else { (pair2, pair1) };
    let lrmsd = match &receptor.compat_transform {
        Some(tf) => tf.rmsd(&ligand.backbone_native, &ligand.backbone_model),
        None => transformed_rmsd(&ligand.backbone_native, &ligand.backbone_model, &receptor.receptor_kabsch),
    };

    let f1 = f1_score(stats.nat_correct, stats.nonnat_count, nat_total);
    let dockq = dockq_formula(fnat, irmsd, lrmsd);

    Some(InterfaceResult {
        native_chain1: native_chain1.id.clone(),
        native_chain2: native_chain2.id.clone(),
        model_chain1: model_chain1.id.clone(),
        model_chain2: model_chain2.id.clone(),
        dockq,
        f1,
        irmsd,
        lrmsd,
        fnat,
        nat_correct: stats.nat_correct,
        nat_total,
        fnonnat,
        nonnat_count: stats.nonnat_count,
        model_total: stats.model_total,
        clashes: stats.clashes,
        len1,
        len2,
        class1,
        class2,
        atom_mapping: Vec::new(),
        is_het: None,
    })
}
