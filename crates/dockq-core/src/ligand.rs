//! Exact correspondence for small molecules, with element labels.
//!
//! [`small_molecule`](crate::small_molecule) reproduces DockQ v2, which matches ligand atoms
//! by graph structure alone: its `create_graph` adds edges and no node attributes, and
//! `nx.vf2pp_all_isomorphisms` is called without a `node_match`, so a carbon may be matched
//! to a nitrogen of the same degree. The ligand metrics in this module follow OpenStructure
//! and peppr instead, which label every node by its element, so they need their own graph
//! and their own search. The two must not be merged: changing the DockQ path would change
//! DockQ scores.
//!
//! Bonds are derived from the geometry, as DockQ derives them: atoms `i` and `j` are bonded
//! when their distance is below the sum of their covalent radii plus [`BOND_TOLERANCE`].
//! That keeps the module independent of a chemical component dictionary.
//!
//! # Three tools, three groups
//!
//! "Symmetry-corrected" names a different group in each of the three tools, and the numbers
//! they report are therefore not comparable:
//!
//! | | atom labels | bond order | chirality |
//! |---|---|---|---|
//! | DockQ v2 (`vf2pp_all_isomorphisms`, no `node_match`) | ignored | ignored | ignored |
//! | OpenStructure (`ComputeSymmetries`) | element | ignored | ignored |
//! | peppr (RDKit `GetSubstructMatches(useChirality=True)`) | element | respected | respected |
//!
//! This module implements OpenStructure's group. On the 38 ligands of the pilot set it
//! agrees with peppr on 27; the 11 that differ are all phosphates, where peppr's double bond
//! pins the one oxygen that this module lets rotate with the other two. Neither is a search
//! failure: a larger group gives a weakly better score because it is an optimum over more
//! candidates. A caller that wants peppr's group has to supply bond orders, which this
//! module does not read today.

use crate::constants::{covalent_radius, BOND_TOLERANCE};

/// Automorphism searches stop here, as OpenStructure's `max_symmetries` does at 1e4.
pub const MAX_AUTOMORPHISMS: usize = 10_000;

/// A small molecule as an element-labelled graph.
pub struct MoleculeGraph {
    n: usize,
    /// One id per atom; two atoms share an id exactly when they are the same element.
    element: Vec<u32>,
    adj: Vec<Vec<usize>>,
    mat: Vec<bool>,
}

impl MoleculeGraph {
    /// Builds the graph of one molecule from its atom coordinates and element symbols.
    pub fn new(coords: &[[f64; 3]], elements: &[String]) -> Self {
        let n = coords.len();
        assert_eq!(n, elements.len(), "one element symbol per atom");

        let mut ids: Vec<&str> = elements.iter().map(String::as_str).collect();
        ids.sort_unstable();
        ids.dedup();
        let element: Vec<u32> = elements
            .iter()
            .map(|e| ids.binary_search(&e.as_str()).unwrap() as u32)
            .collect();

        let radii: Vec<f32> = elements.iter().map(|e| covalent_radius(e)).collect();
        let mut adj = vec![Vec::new(); n];
        let mut mat = vec![false; n * n];
        for i in 0..n {
            for j in (i + 1)..n {
                let dx = coords[i][0] - coords[j][0];
                let dy = coords[i][1] - coords[j][1];
                let dz = coords[i][2] - coords[j][2];
                let distance = ((dx * dx + dy * dy + dz * dz) as f32).sqrt();
                if distance < radii[i] + radii[j] + BOND_TOLERANCE {
                    adj[i].push(j);
                    adj[j].push(i);
                    mat[i * n + j] = true;
                    mat[j * n + i] = true;
                }
            }
        }
        Self {
            n,
            element,
            adj,
            mat,
        }
    }

    pub fn len(&self) -> usize {
        self.n
    }

    pub fn is_empty(&self) -> bool {
        self.n == 0
    }

    #[inline]
    fn has_edge(&self, u: usize, v: usize) -> bool {
        self.mat[u * self.n + v]
    }

    /// Colours that no automorphism can mix: element, then the colours of the neighbours,
    /// refined to a fixed point (1-WL). Atoms of different colour are never interchangeable,
    /// which is what makes the search below cheap.
    fn colours(&self) -> Vec<usize> {
        let mut colour: Vec<usize> = self.element.iter().map(|&e| e as usize).collect();
        for _ in 0..self.n {
            let mut signature: Vec<(usize, Vec<usize>)> = (0..self.n)
                .map(|u| {
                    let mut neighbours: Vec<usize> =
                        self.adj[u].iter().map(|&w| colour[w]).collect();
                    neighbours.sort_unstable();
                    (colour[u], neighbours)
                })
                .collect();
            let mut unique = signature.clone();
            unique.sort();
            unique.dedup();
            let next: Vec<usize> = signature
                .drain(..)
                .map(|s| unique.binary_search(&s).unwrap())
                .collect();
            if next == colour {
                break;
            }
            colour = next;
        }
        colour
    }

    /// Every automorphism of the molecule: each entry maps atom `i` to `perm[i]`.
    ///
    /// The identity is always first. The search stops at [`MAX_AUTOMORPHISMS`]; the second
    /// return value says whether it did, in which case the list is a subset and any score
    /// taken over it is a bound rather than the optimum.
    pub fn automorphisms(&self) -> (Vec<Vec<u32>>, bool) {
        if self.n == 0 {
            return (vec![Vec::new()], false);
        }
        let colour = self.colours();
        let n_colours = colour.iter().copied().max().unwrap() + 1;
        let mut candidates: Vec<Vec<usize>> = vec![Vec::new(); n_colours];
        for (v, &c) in colour.iter().enumerate() {
            candidates[c].push(v);
        }

        // Map the most constrained atom first, preferring atoms bonded to one already
        // mapped so an inconsistent choice is rejected at the next step rather than the last.
        let mut order = Vec::with_capacity(self.n);
        let mut placed = vec![false; self.n];
        let mut touching = vec![0usize; self.n];
        for _ in 0..self.n {
            let next = (0..self.n)
                .filter(|&u| !placed[u])
                .min_by_key(|&u| {
                    (
                        usize::from(touching[u] == 0),
                        candidates[colour[u]].len(),
                        usize::MAX - self.adj[u].len(),
                        u,
                    )
                })
                .unwrap();
            placed[next] = true;
            order.push(next);
            for &w in &self.adj[next] {
                touching[w] += 1;
            }
        }
        let back: Vec<Vec<usize>> = (0..self.n)
            .map(|d| {
                (0..d)
                    .filter(|&e| self.has_edge(order[d], order[e]))
                    .collect()
            })
            .collect();

        let mut found = Vec::new();
        let mut image = vec![0usize; self.n];
        let mut used = vec![false; self.n];
        self.walk(
            &order,
            &back,
            &candidates,
            &colour,
            0,
            &mut image,
            &mut used,
            &mut found,
        );
        let truncated = found.len() >= MAX_AUTOMORPHISMS;
        // The identity is an automorphism of every graph; callers rely on it being first.
        let identity: Vec<u32> = (0..self.n as u32).collect();
        if let Some(at) = found.iter().position(|p| *p == identity) {
            found.swap(0, at);
        }
        (found, truncated)
    }

    #[allow(clippy::too_many_arguments)]
    fn walk(
        &self,
        order: &[usize],
        back: &[Vec<usize>],
        candidates: &[Vec<usize>],
        colour: &[usize],
        depth: usize,
        image: &mut Vec<usize>,
        used: &mut Vec<bool>,
        found: &mut Vec<Vec<u32>>,
    ) {
        if found.len() >= MAX_AUTOMORPHISMS {
            return;
        }
        if depth == self.n {
            found.push(image.iter().map(|&v| v as u32).collect());
            return;
        }
        let u = order[depth];
        for &v in &candidates[colour[u]] {
            if used[v] {
                continue;
            }
            // `v` must be bonded to the images of exactly those earlier atoms that `u` is
            // bonded to: the forward checks give the bonds, the count rules out the rest.
            if !back[depth]
                .iter()
                .all(|&e| self.has_edge(v, image[order[e]]))
            {
                continue;
            }
            let bonded_to_mapped = (0..depth)
                .filter(|&e| self.has_edge(v, image[order[e]]))
                .count();
            if bonded_to_mapped != back[depth].len() {
                continue;
            }
            used[v] = true;
            image[u] = v;
            self.walk(
                order,
                back,
                candidates,
                colour,
                depth + 1,
                image,
                used,
                found,
            );
            used[v] = false;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A planar regular ring of `n` atoms with 1.39 A bonds, the geometry of benzene.
    fn ring(elements: &[&str]) -> MoleculeGraph {
        let n = elements.len();
        let radius = 0.695 / (std::f64::consts::PI / n as f64).sin();
        let coords: Vec<[f64; 3]> = (0..n)
            .map(|i| {
                let angle = 2.0 * std::f64::consts::PI * i as f64 / n as f64;
                [radius * angle.cos(), radius * angle.sin(), 0.0]
            })
            .collect();
        let elements: Vec<String> = elements.iter().map(|e| e.to_string()).collect();
        MoleculeGraph::new(&coords, &elements)
    }

    fn count(graph: &MoleculeGraph) -> usize {
        let (found, truncated) = graph.automorphisms();
        assert!(!truncated);
        assert_eq!(found[0], (0..graph.len() as u32).collect::<Vec<_>>());
        found.len()
    }

    #[test]
    fn benzene_has_the_symmetries_of_a_hexagon() {
        // Six rotations and six reflections.
        assert_eq!(count(&ring(&["C"; 6])), 12);
    }

    #[test]
    fn one_heteroatom_leaves_only_the_mirror() {
        // Pyridine's ring: the nitrogen pins the ring, and only the reflection through it
        // survives. Without element labels this would still report 12.
        assert_eq!(count(&ring(&["N", "C", "C", "C", "C", "C"])), 2);
    }

    #[test]
    fn two_opposite_heteroatoms_keep_four() {
        // Pyrazine: identity, the two mirrors and the half turn.
        assert_eq!(count(&ring(&["N", "C", "C", "N", "C", "C"])), 4);
    }

    #[test]
    fn a_chain_of_three_has_one_mirror() {
        let coords = [[0.0, 0.0, 0.0], [1.4, 0.0, 0.0], [2.8, 0.0, 0.0]];
        let elements = ["C".to_string(), "O".to_string(), "C".to_string()];
        assert_eq!(count(&MoleculeGraph::new(&coords, &elements)), 2);
    }

    #[test]
    fn unbonded_atoms_of_one_element_are_all_interchangeable() {
        let coords = [[0.0, 0.0, 0.0], [9.0, 0.0, 0.0], [0.0, 9.0, 0.0]];
        let elements = ["C".to_string(), "C".to_string(), "C".to_string()];
        assert_eq!(count(&MoleculeGraph::new(&coords, &elements)), 6);
    }

    #[test]
    fn an_empty_molecule_has_the_empty_map() {
        let graph = MoleculeGraph::new(&[], &[]);
        assert!(graph.is_empty());
        assert_eq!(graph.automorphisms().0, vec![Vec::<u32>::new()]);
    }
}
