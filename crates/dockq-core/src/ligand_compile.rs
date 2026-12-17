//! Building a [`ScoringTarget`] from a parsed structure, with no help from Python.
//!
//! The ligand metrics need more than coordinates: which atoms are the ligand, which
//! receptor atoms are its binding site, which are the anchors the superposition uses, and
//! which ligands are copies of one molecule. Until now a caller assembled all of that
//! with biotite and peppr and handed it over. This module derives it from the structure
//! fast-dockq has already parsed, so `score` can report lDDT-PLI and binding-site-aligned
//! RMSD from a file and nothing else.
//!
//! The conventions are peppr's, and are stated here rather than inherited:
//!
//! * a **ligand** is a small-molecule chain, after solvent and single-atom residues are
//!   dropped. peppr drops the latter by looking up the chemical component dictionary for
//!   monoatomic ions; with no dictionary to consult, a one-atom residue is taken to be
//!   one. The two agree except on a one-atom component that is not an ion, which does not
//!   occur in a deposited structure.
//! * its **binding site** is every atom of every polymer residue with an atom within
//!   [`CompileOptions::site_cutoff`] of it. All atoms of the residue, not only the close
//!   ones.
//! * its **anchors** are one representative atom of each of those residues -- `CA` for a
//!   peptide, `C3'` for a nucleotide -- unless there are fewer than
//!   [`CompileOptions::min_anchor_residues`] of them, in which case every backbone atom
//!   of the site is used instead and the outlier-removal schedule is turned off.
//! * two ligands are **copies** when their residue name, atom names and elements agree in
//!   order.
//!
//! Hydrogens never reach here: the parsers drop them, as peppr's standardisation does.

use std::collections::hash_map::Entry;
use std::collections::HashMap;

use crate::constants::BACKBONE_ATOMS;
use crate::error::{DockQError, Result};
use crate::ligand::MoleculeGraph;
use crate::ligand_metrics::ScoringTarget;
use crate::structure::{Structure, Vec3};

/// Marks an atom that belongs to no polymer chain, and so no chain permutation can move.
pub const NO_CHAIN: u32 = u32::MAX;

/// Residue names biotite treats as solvent, and peppr therefore removes.
const SOLVENT: [&str; 8] = ["HOH", "DOD", "SOL", "WAT", "H2O", "TIP3", "TIP4", "TIP5"];

/// The one atom per binding-site residue the superposition uses when there are enough
/// residues to pick one each (`peppr.bisyrmsd._REPRESENTATIVE_ATOMS`).
const REPRESENTATIVE_ATOMS: [&str; 2] = ["CA", "C3'"];

/// What it superposes on otherwise (`peppr.bisyrmsd._BACKBONE_ATOMS`). This is
/// [`BACKBONE_ATOMS`] without `O`, which peppr does not count as backbone here.
fn is_peppr_backbone(name: &str) -> bool {
    name != "O" && BACKBONE_ATOMS.contains(&name)
}

/// The choices the compiler makes, all of them peppr's defaults.
#[derive(Debug, Clone, Copy)]
pub struct CompileOptions {
    /// A polymer residue this close to a ligand is part of its binding site, and of the
    /// set the superposition anchors are drawn from. peppr uses one radius for both.
    pub site_cutoff: f32,
    /// Below this many binding-site residues, the superposition falls back to all
    /// backbone atoms and stops removing outliers.
    pub min_anchor_residues: usize,
    /// Drop solvent residues, as peppr's standardisation does.
    pub drop_solvent: bool,
    /// Drop one-atom residues, which stand in for peppr's monoatomic ions.
    pub drop_monoatomic: bool,
}

impl Default for CompileOptions {
    fn default() -> Self {
        Self {
            site_cutoff: 4.0,
            min_anchor_residues: 3,
            drop_solvent: true,
            drop_monoatomic: true,
        }
    }
}

/// A structure compiled for ligand scoring, with the index every caller needs to read it.
pub struct CompiledTarget {
    pub target: ScoringTarget,
    /// Reference coordinates in the compiled order: every polymer atom, then every
    /// ligand atom. A pose is read in this order too.
    pub coords: Vec<Vec3>,
    /// Per compiled atom, the polymer chain that owns it, or [`NO_CHAIN`].
    pub chain_of: Vec<u32>,
    /// The chain id of each polymer chain, in the order `chain_of` indexes them.
    pub chain_ids: Vec<String>,
    /// The sequence of each polymer chain, so a caller can group the interchangeable
    /// ones without parsing the file again.
    pub chain_sequences: Vec<String>,
    /// Per ligand, its residue name and the chain it came from.
    pub ligands: Vec<(String, String)>,
}

impl CompiledTarget {
    /// Groups of polymer chain indices that carry the same sequence, and so may be
    /// exchanged. Chains alone in their sequence are left out, having nothing to swap
    /// with. This is what [`crate::joint::JointTarget::compile`] wants.
    pub fn sequence_groups(&self) -> Vec<Vec<usize>> {
        let mut by_sequence: HashMap<&str, Vec<usize>> = HashMap::new();
        for (c, sequence) in self.chain_sequences.iter().enumerate() {
            if !sequence.is_empty() {
                by_sequence.entry(sequence).or_default().push(c);
            }
        }
        let mut groups: Vec<Vec<usize>> = by_sequence
            .into_values()
            .filter(|members| members.len() > 1)
            .collect();
        groups.sort();
        groups
    }
}

/// One residue of the compiled polymer, as the binding-site search sees it.
struct SiteResidue {
    /// Compiled atom indices of the whole residue.
    atoms: Vec<u32>,
    /// Compiled atom index of each backbone atom, with its name.
    backbone: Vec<(&'static str, u32)>,
    centre: Vec3,
    radius: f32,
}

#[inline]
fn distance_squared(a: Vec3, b: Vec3) -> f32 {
    let (dx, dy, dz) = (a[0] - b[0], a[1] - b[1], a[2] - b[2]);
    dx * dx + dy * dy + dz * dz
}

/// Compiles a parsed structure into a target for the ligand metrics.
///
/// The structure must have been parsed with hetero atoms kept, or it holds no ligands,
/// and with the chains named by the label column. The author column gives a protein and
/// the ligands beside it one name, which leaves them in a single chain that is neither
/// polymer nor ligand; that is rejected here rather than scored.
pub fn compile_ligand_target(
    structure: &Structure,
    opts: &CompileOptions,
) -> Result<CompiledTarget> {
    let mut coords: Vec<Vec3> = Vec::new();
    let mut chain_of: Vec<u32> = Vec::new();
    let mut chain_ids = Vec::new();
    let mut chain_sequences = Vec::new();
    let mut residues: Vec<SiteResidue> = Vec::new();

    // A chain the parser marked as a small molecule, but which also holds polymer
    // residues, is the author-column naming showing through: the ligand and the protein
    // it sits in were given one name. Nothing downstream can separate them again, and
    // taking the chain as either one would quietly drop the other.
    for chain in &structure.chains {
        if chain.is_het.is_some() && chain.residues.iter().any(|r| !r.id.hetatm) {
            return Err(DockQError::LigandSetup(format!(
                "chain {} holds both polymer and small-molecule residues, so neither can                  be scored; parse with the label chain column, not the author one",
                chain.id
            )));
        }
    }

    // Polymer first. The ligand metrics index binding sites against the receptor, and
    // that only lines up with the whole structure when no ligand atom comes before one.
    for chain in &structure.chains {
        if chain.is_het.is_some() {
            continue;
        }
        let index = chain_ids.len();
        chain_ids.push(chain.id.clone());
        chain_sequences.push(chain.sequence.clone());
        for residue in &chain.residues {
            let start = residue.atom_start as usize;
            let len = residue.atom_len as usize;
            let base = coords.len() as u32;
            coords.extend_from_slice(&chain.atoms_xyz[start..start + len]);
            chain_of.extend(std::iter::repeat_n(index as u32, len));
            residues.push(SiteResidue {
                atoms: (base..base + len as u32).collect(),
                backbone: residue
                    .backbone
                    .iter()
                    .zip(&residue.backbone_slot)
                    .map(|(&(name_index, _), &slot)| {
                        (BACKBONE_ATOMS[name_index as usize], base + slot)
                    })
                    .collect(),
                centre: residue.center,
                radius: residue.radius,
            });
        }
    }

    // Then the ligands, each in its own chain, as the parser already separates them.
    struct Ligand {
        name: String,
        chain: String,
        atoms: Vec<u32>,
        elements: Vec<String>,
        names: Vec<String>,
    }
    let mut ligands: Vec<Ligand> = Vec::new();
    for chain in &structure.chains {
        let Some(name) = chain.is_het.clone() else {
            continue;
        };
        if opts.drop_solvent && SOLVENT.contains(&name.as_str()) {
            continue;
        }
        if opts.drop_monoatomic && chain.het_atoms.len() == 1 {
            continue;
        }
        if chain.het_atoms.is_empty() {
            continue;
        }
        let base = coords.len() as u32;
        coords.extend(chain.het_atoms.iter().map(|a| a.coord));
        chain_of.extend(std::iter::repeat_n(NO_CHAIN, chain.het_atoms.len()));
        ligands.push(Ligand {
            name,
            chain: chain.id.clone(),
            atoms: (base..coords.len() as u32).collect(),
            elements: chain.het_atoms.iter().map(|a| a.element.clone()).collect(),
            names: chain.het_atoms.iter().map(|a| a.name.clone()).collect(),
        });
    }

    let has_polymer = residues.iter().any(|r| !r.atoms.is_empty());
    let mut target = ScoringTarget::new(coords.clone());
    let mut classes: HashMap<(String, Vec<String>, Vec<String>), usize> = HashMap::new();
    let mut compiled_ligands = Vec::new();
    let cutoff_squared = opts.site_cutoff * opts.site_cutoff;

    for ligand in &ligands {
        let ligand_xyz: Vec<Vec3> = ligand.atoms.iter().map(|&i| coords[i as usize]).collect();

        // Binding site: every polymer residue with an atom within the cutoff. The
        // residue bounding spheres the parser already computed prune most of them away
        // before any atom pair is measured.
        let contacting: Vec<&SiteResidue> = residues
            .iter()
            .filter(|residue| {
                let reach = opts.site_cutoff + residue.radius;
                if !ligand_xyz
                    .iter()
                    .any(|&p| distance_squared(p, residue.centre) <= reach * reach)
                {
                    return false;
                }
                residue.atoms.iter().any(|&a| {
                    let q = coords[a as usize];
                    ligand_xyz
                        .iter()
                        .any(|&p| distance_squared(p, q) <= cutoff_squared)
                })
            })
            .collect();

        let site: Vec<u32> = contacting
            .iter()
            .flat_map(|residue| residue.atoms.iter().copied())
            .collect();

        // Anchors: one representative atom each, or the whole backbone when there are
        // too few residues to pick one each.
        let iterative = contacting.len() >= opts.min_anchor_residues;
        let anchors: Vec<u32> = contacting
            .iter()
            .flat_map(|residue| residue.backbone.iter())
            .filter(|(name, _)| {
                if iterative {
                    REPRESENTATIVE_ATOMS.contains(name)
                } else {
                    is_peppr_backbone(name)
                }
            })
            .map(|&(_, atom)| atom)
            .collect();

        let graph = MoleculeGraph::new(
            &ligand_xyz
                .iter()
                .map(|p| [p[0] as f64, p[1] as f64, p[2] as f64])
                .collect::<Vec<_>>(),
            &ligand.elements,
        );
        let (found, truncated) = graph.automorphisms();
        if truncated {
            return Err(DockQError::LigandSetup(format!(
                "ligand {} has more automorphisms than the search cap; its score would \
                 be a bound, not an optimum",
                ligand.name
            )));
        }
        let autos: Vec<u32> = found.into_iter().flatten().collect();

        let key = (
            ligand.name.clone(),
            ligand.names.clone(),
            ligand.elements.clone(),
        );
        let next = classes.len();
        let class_id = match classes.entry(key) {
            Entry::Occupied(slot) => *slot.get(),
            Entry::Vacant(slot) => *slot.insert(next),
        };

        let lddt_defined = has_polymer && !site.is_empty();
        let rmsd_defined = has_polymer && !anchors.is_empty();
        target.add_ligand(
            ligand.atoms.clone(),
            site,
            anchors,
            iterative,
            autos,
            class_id,
            lddt_defined,
            rmsd_defined,
        )?;
        compiled_ligands.push((ligand.name.clone(), ligand.chain.clone()));
    }

    Ok(CompiledTarget {
        target,
        coords,
        chain_of,
        chain_ids,
        chain_sequences,
        ligands: compiled_ligands,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::structure::{Chain, HetAtom, Residue, ResidueId};

    fn residue(resseq: i32, start: u32, atoms: &[(&str, Vec3)]) -> Residue {
        let mut backbone = Vec::new();
        let mut backbone_slot = Vec::new();
        for (slot, (name, coord)) in atoms.iter().enumerate() {
            if let Some(index) = crate::constants::backbone_atom_index(name) {
                backbone.push((index, *coord));
                backbone_slot.push(slot as u32);
            }
        }
        let centre = atoms[0].1;
        Residue {
            id: ResidueId {
                hetatm: false,
                resseq,
                icode: ' ',
            },
            resname: "ALA".into(),
            atom_start: start,
            atom_len: atoms.len() as u32,
            center: centre,
            radius: 2.0,
            cb_or_ca: Some(centre),
            backbone,
            backbone_slot,
        }
    }

    /// One peptide chain of `n_residues`, each a CA and a CB a little off it, spread
    /// along x at 3.8 A; then one ligand chain of two atoms sitting over the first few.
    ///
    /// The residues are spread so that the ligand reaches a controllable number of them:
    /// that number is what decides whether the superposition takes one representative
    /// atom per residue or falls back to the whole backbone.
    fn structure_with(n_residues: usize, ligand_at: Vec3) -> Structure {
        let mut atoms = Vec::new();
        let mut residues = Vec::new();
        for i in 0..n_residues {
            let x = i as f32 * 3.8;
            let ca = [x, 0.0, 0.0];
            let cb = [x, 1.5, 0.0];
            residues.push(residue(
                i as i32 + 1,
                atoms.len() as u32,
                &[("CA", ca), ("CB", cb)],
            ));
            atoms.push(ca);
            atoms.push(cb);
        }
        let polymer = Chain {
            id: "A".into(),
            sequence: "A".repeat(n_residues),
            is_het: None,
            residues,
            atoms_xyz: atoms,
            het_atoms: Vec::new(),
        };
        let ligand_atoms = vec![
            HetAtom {
                name: "C1".into(),
                element: "C".into(),
                coord: ligand_at,
            },
            HetAtom {
                name: "C2".into(),
                element: "C".into(),
                coord: [ligand_at[0] + 1.4, ligand_at[1], ligand_at[2]],
            },
        ];
        let ligand = Chain {
            id: "L".into(),
            sequence: "LIG".into(),
            is_het: Some("LIG".into()),
            residues: Vec::new(),
            atoms_xyz: ligand_atoms.iter().map(|a| a.coord).collect(),
            het_atoms: ligand_atoms,
        };
        Structure::new("test".into(), vec![polymer, ligand])
    }

    #[test]
    fn the_binding_site_is_every_atom_of_the_residues_in_reach() {
        // Over the second residue, close enough to reach the first three CAs.
        let structure = structure_with(6, [3.8, 2.5, 0.0]);
        let compiled = compile_ligand_target(&structure, &CompileOptions::default()).unwrap();
        assert_eq!(compiled.target.n_ligands(), 1);
        let site = compiled.target.ligand_site(0);
        // Whole residues, so the count is even: the site never holds a CA without its CB.
        assert_eq!(site.len() % 2, 0);
        assert!(!site.is_empty());
        for &atom in site {
            assert_eq!(compiled.chain_of[atom as usize], 0);
        }
    }

    #[test]
    fn few_site_residues_fall_back_to_the_whole_backbone() {
        // Far out along the chain and high above it, so only one residue is in reach.
        let crowded = structure_with(6, [3.8, 2.5, 0.0]);
        let lonely = structure_with(6, [0.0, 3.6, 0.0]);
        let a = compile_ligand_target(&crowded, &CompileOptions::default()).unwrap();
        let b = compile_ligand_target(&lonely, &CompileOptions::default()).unwrap();
        assert!(
            a.target.ligand_is_iterative(0),
            "three or more site residues should take one representative atom each"
        );
        assert!(
            !b.target.ligand_is_iterative(0),
            "too few site residues should turn outlier removal off"
        );
    }

    #[test]
    fn ligands_of_one_molecule_share_a_class_and_different_ones_do_not() {
        let mut structure = structure_with(6, [3.8, 2.5, 0.0]);
        let ligand = structure.chains[1].clone();
        let mut copy = ligand.clone();
        copy.id = "M".into();
        let mut other = ligand.clone();
        other.id = "N".into();
        other.is_het = Some("OTH".into());
        other.het_atoms[0].element = "N".into();
        let chains = vec![structure.chains[0].clone(), ligand, copy, other];
        structure = Structure::new("test".into(), chains);
        let compiled = compile_ligand_target(&structure, &CompileOptions::default()).unwrap();
        assert_eq!(compiled.target.n_ligands(), 3);
        assert_eq!(
            compiled.target.ligand_class(0),
            compiled.target.ligand_class(1)
        );
        assert_ne!(
            compiled.target.ligand_class(0),
            compiled.target.ligand_class(2)
        );
    }

    #[test]
    fn solvent_and_single_atom_residues_are_not_ligands() {
        let mut chains = structure_with(6, [3.8, 2.5, 0.0]).chains;
        let mut water = chains[1].clone();
        water.id = "W".into();
        water.is_het = Some("HOH".into());
        water.het_atoms.truncate(1);
        water.het_atoms[0].element = "O".into();
        let mut ion = chains[1].clone();
        ion.id = "I".into();
        ion.is_het = Some("ZN".into());
        ion.het_atoms.truncate(1);
        chains.push(water);
        chains.push(ion);
        let structure = Structure::new("test".into(), chains);

        let kept = compile_ligand_target(&structure, &CompileOptions::default()).unwrap();
        assert_eq!(
            kept.target.n_ligands(),
            1,
            "only the real ligand should remain"
        );

        let all = compile_ligand_target(
            &structure,
            &CompileOptions {
                drop_solvent: false,
                drop_monoatomic: false,
                ..CompileOptions::default()
            },
        )
        .unwrap();
        assert_eq!(all.target.n_ligands(), 3);
    }

    #[test]
    fn identical_chains_are_grouped_and_a_lone_chain_is_not() {
        let mut chains = structure_with(4, [3.8, 2.5, 0.0]).chains;
        let mut twin = chains[0].clone();
        twin.id = "B".into();
        let mut odd = chains[0].clone();
        odd.id = "C".into();
        odd.sequence = "AAA".into();
        chains.insert(1, twin);
        chains.insert(2, odd);
        let structure = Structure::new("test".into(), chains);
        let compiled = compile_ligand_target(&structure, &CompileOptions::default()).unwrap();
        assert_eq!(compiled.chain_ids, ["A", "B", "C"]);
        assert_eq!(compiled.sequence_groups(), vec![vec![0, 1]]);
    }

    #[test]
    fn every_polymer_atom_precedes_every_ligand_atom() {
        // The metrics index binding sites against the receptor, which only lines up with
        // the whole structure when the order holds. It is an invariant, not a habit.
        let structure = structure_with(6, [3.8, 2.5, 0.0]);
        let compiled = compile_ligand_target(&structure, &CompileOptions::default()).unwrap();
        let first_ligand = compiled
            .chain_of
            .iter()
            .position(|&c| c == NO_CHAIN)
            .expect("there is a ligand");
        assert!(compiled.chain_of[first_ligand..]
            .iter()
            .all(|&c| c == NO_CHAIN));
        assert_eq!(compiled.coords.len(), compiled.chain_of.len());
    }
}
