use rustc_hash::FxHashMap;

use crate::constants::{backbone_atom_index, resname_to_seq_piece};

pub type Vec3 = [f32; 3];

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct ResidueId {
    pub hetatm: bool,
    pub resseq: i32,
    pub icode: char,
}

#[derive(Debug, Clone)]
pub struct Residue {
    pub id: ResidueId,
    pub resname: String,
    /// Slice bounds into `Chain::atoms_xyz`
    pub atom_start: u32,
    pub atom_len: u32,
    /// Bounding sphere for fast inter-residue distance pruning
    pub center: Vec3,
    pub radius: f32,
    /// CB coordinate if present, otherwise CA coordinate (used by `capri_peptide`)
    pub cb_or_ca: Option<Vec3>,
    /// Backbone atoms present in this residue: `(backbone_atom_index, coord)`, sorted by index
    pub backbone: Vec<(u8, Vec3)>,
    /// Where each entry of `backbone` sits among this residue's atoms. `backbone` is
    /// sorted by atom index rather than kept in file order, so a caller that needs an
    /// atom's position in `Chain::atoms_xyz` -- and not just its coordinate -- cannot
    /// recover it without this.
    pub backbone_slot: Vec<u32>,
}

#[derive(Debug, Clone)]
pub struct HetAtom {
    pub name: String,
    pub element: String,
    pub coord: Vec3,
}

#[derive(Debug, Clone)]
pub struct Chain {
    pub id: String,
    pub sequence: String,
    pub is_het: Option<String>,
    pub residues: Vec<Residue>,
    pub atoms_xyz: Vec<Vec3>,
    /// Populated only for small-molecule (`is_het.is_some()`) chains.
    pub het_atoms: Vec<HetAtom>,
}

impl Chain {
    #[inline]
    pub fn len(&self) -> usize {
        self.residues.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.residues.is_empty()
    }

    #[inline]
    pub fn residue_atoms(&self, res_idx: usize) -> &[Vec3] {
        let r = &self.residues[res_idx];
        let start = r.atom_start as usize;
        &self.atoms_xyz[start..start + r.atom_len as usize]
    }
}

#[derive(Debug, Clone)]
pub struct Structure {
    pub path: String,
    pub chains: Vec<Chain>,
    chain_index: FxHashMap<String, usize>,
}

impl Structure {
    pub fn new(path: String, chains: Vec<Chain>) -> Self {
        let mut chain_index = FxHashMap::default();
        for (idx, c) in chains.iter().enumerate() {
            chain_index.insert(c.id.clone(), idx);
        }
        Self {
            path,
            chains,
            chain_index,
        }
    }

    #[inline]
    pub fn chain_by_id(&self, id: &str) -> Option<&Chain> {
        self.chain_index.get(id).map(|&idx| &self.chains[idx])
    }

    #[inline]
    pub fn chain_index_by_id(&self, id: &str) -> Option<usize> {
        self.chain_index.get(id).copied()
    }

    pub fn chain_ids(&self) -> Vec<String> {
        self.chains.iter().map(|c| c.id.clone()).collect()
    }
}

/// Intermediate builder used by both PDB and mmCIF parsers to handle disordered/altloc atoms
/// identically to BioPython's `StructureBuilder` and `DisorderedAtom`.
pub(crate) struct RawResidue {
    pub id: ResidueId,
    pub resname: String,
    /// Atom entries in insertion order; duplicate names resolved via highest occupancy.
    pub atoms: Vec<RawAtom>,
    pub atom_map: FxHashMap<String, usize>,
}

pub(crate) struct RawAtom {
    pub name: String,
    pub element: String,
    pub coord: Vec3,
    pub occupancy: Option<f32>,
}

impl RawResidue {
    pub fn new(id: ResidueId, resname: String) -> Self {
        Self {
            id,
            resname,
            atoms: Vec::with_capacity(12),
            atom_map: FxHashMap::default(),
        }
    }

    pub fn add_atom(&mut self, name: String, element: String, coord: Vec3, occupancy: Option<f32>) {
        if let Some(&idx) = self.atom_map.get(&name) {
            // BioPython DisorderedAtom.disordered_add: replace strictly if new occupancy > old occupancy
            let replace = match (occupancy, self.atoms[idx].occupancy) {
                (Some(new_occ), Some(old_occ)) => new_occ > old_occ,
                (Some(_), None) => true,
                _ => false,
            };
            if replace {
                self.atoms[idx].coord = coord;
                self.atoms[idx].occupancy = occupancy;
                self.atoms[idx].element = element;
            }
        } else {
            let idx = self.atoms.len();
            self.atom_map.insert(name.clone(), idx);
            self.atoms.push(RawAtom {
                name,
                element,
                coord,
                occupancy,
            });
        }
    }
}

pub(crate) struct RawChain {
    pub id: String,
    pub sequence: String,
    pub is_het: Option<String>,
    pub residues: Vec<RawResidue>,
    pub residue_map: FxHashMap<ResidueId, usize>,
}

impl RawChain {
    pub fn new(id: String) -> Self {
        Self {
            id,
            sequence: String::new(),
            is_het: None,
            residues: Vec::new(),
            residue_map: FxHashMap::default(),
        }
    }

    pub fn get_or_insert_residue(&mut self, id: ResidueId, resname: &str) -> usize {
        if let Some(&idx) = self.residue_map.get(&id) {
            return idx;
        }
        let idx = self.residues.len();
        self.residue_map.insert(id, idx);
        if !id.hetatm {
            resname_to_seq_piece(resname, &mut self.sequence);
        } else {
            self.sequence.clear();
            self.sequence.push_str(resname);
            self.is_het = Some(resname.to_string());
        }
        self.residues.push(RawResidue::new(id, resname.to_string()));
        idx
    }

    pub fn finalize(self) -> Chain {
        let total_atoms: usize = self.residues.iter().map(|r| r.atoms.len()).sum();
        let mut atoms_xyz = Vec::with_capacity(total_atoms);
        let mut residues = Vec::with_capacity(self.residues.len());
        let collect_het = self.is_het.is_some();
        let mut het_atoms = if collect_het {
            Vec::with_capacity(total_atoms)
        } else {
            Vec::new()
        };

        for raw_res in self.residues {
            let atom_start = atoms_xyz.len() as u32;
            let atom_len = raw_res.atoms.len() as u32;

            let mut cx = 0.0f64;
            let mut cy = 0.0f64;
            let mut cz = 0.0f64;
            let mut cb_coord: Option<Vec3> = None;
            let mut ca_coord: Option<Vec3> = None;
            let mut backbone: Vec<(u8, u32, Vec3)> = Vec::with_capacity(4);

            for (slot, atom) in raw_res.atoms.iter().enumerate() {
                atoms_xyz.push(atom.coord);
                if collect_het {
                    het_atoms.push(HetAtom {
                        name: atom.name.clone(),
                        element: atom.element.clone(),
                        coord: atom.coord,
                    });
                }
                cx += atom.coord[0] as f64;
                cy += atom.coord[1] as f64;
                cz += atom.coord[2] as f64;

                if atom.name == "CB" {
                    cb_coord = Some(atom.coord);
                } else if atom.name == "CA" {
                    ca_coord = Some(atom.coord);
                }
                if let Some(bb_idx) = backbone_atom_index(&atom.name) {
                    backbone.push((bb_idx, slot as u32, atom.coord));
                }
            }
            backbone.sort_unstable_by_key(|&(idx, _, _)| idx);
            let backbone_slot = backbone.iter().map(|&(_, slot, _)| slot).collect();
            let backbone = backbone
                .into_iter()
                .map(|(idx, _, coord)| (idx, coord))
                .collect();

            let (center, radius) = if atom_len > 0 {
                let n = atom_len as f64;
                let center = [(cx / n) as f32, (cy / n) as f32, (cz / n) as f32];
                let slice = &atoms_xyz[atom_start as usize..(atom_start + atom_len) as usize];
                let mut max_r2 = 0.0f32;
                for p in slice {
                    let dx = p[0] - center[0];
                    let dy = p[1] - center[1];
                    let dz = p[2] - center[2];
                    let r2 = dx * dx + dy * dy + dz * dz;
                    if r2 > max_r2 {
                        max_r2 = r2;
                    }
                }
                (center, max_r2.sqrt())
            } else {
                ([0.0; 3], 0.0)
            };

            residues.push(Residue {
                id: raw_res.id,
                resname: raw_res.resname,
                atom_start,
                atom_len,
                center,
                radius,
                cb_or_ca: cb_coord.or(ca_coord),
                backbone,
                backbone_slot,
            });
        }

        Chain {
            id: self.id,
            sequence: self.sequence,
            is_het: self.is_het,
            residues,
            atoms_xyz,
            het_atoms,
        }
    }
}
