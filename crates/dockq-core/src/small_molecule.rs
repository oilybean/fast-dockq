use rustc_hash::FxHashSet;

use crate::constants::{covalent_radius, BOND_TOLERANCE};
use crate::contacts::NativePairCache;
use crate::kabsch::kabsch;
use crate::scoring::{dockq_formula, InterfaceResult, PreparedChainPair};
use crate::structure::{Chain, HetAtom};

/// Builds an undirected covalent bond graph (adjacency list + flat adjacency matrix)
/// matching `DockQ.py::create_graph`: edge `(i, j)` exists for `i != j` iff
/// `dist(i, j) < covalent_radius(elem_i) + covalent_radius(elem_j) + BOND_TOLERANCE`.
struct BondGraph {
    n: usize,
    adj: Vec<Vec<usize>>,
    mat: Vec<bool>,
}

impl BondGraph {
    fn from_atoms(atoms: &[&HetAtom]) -> Self {
        let n = atoms.len();
        let radii: Vec<f32> = atoms.iter().map(|a| covalent_radius(&a.element)).collect();
        let mut adj = vec![Vec::new(); n];
        let mut mat = vec![false; n * n];

        for i in 0..n {
            let ci = atoms[i].coord;
            let ri = radii[i];
            for j in (i + 1)..n {
                let cj = atoms[j].coord;
                let dx = ci[0] - cj[0];
                let dy = ci[1] - cj[1];
                let dz = ci[2] - cj[2];
                let dist = (dx * dx + dy * dy + dz * dz).sqrt();
                let thresh = ri + radii[j] + BOND_TOLERANCE;
                if dist < thresh {
                    adj[i].push(j);
                    adj[j].push(i);
                    mat[i * n + j] = true;
                    mat[j * n + i] = true;
                }
            }
        }
        Self { n, adj, mat }
    }

    #[inline]
    fn has_edge(&self, u: usize, v: usize) -> bool {
        self.mat[u * self.n + v]
    }
}

/// Runs 3 iterations of joint 1-WL color refinement on `(ga, gb)` to compute exact structural
/// node invariants. Returns `None` immediately if the color multisets differ (graphs cannot
/// be isomorphic), otherwise `(colors_a, colors_b)` with shared integer color IDs.
fn wl_refine_joint(ga: &BondGraph, gb: &BondGraph) -> Option<(Vec<usize>, Vec<usize>)> {
    let n = ga.n;
    if gb.n != n {
        return None;
    }
    if n == 0 {
        return Some((Vec::new(), Vec::new()));
    }

    let mut ca: Vec<usize> = ga.adj.iter().map(|v| v.len()).collect();
    let mut cb: Vec<usize> = gb.adj.iter().map(|v| v.len()).collect();

    for _ in 0..3 {
        let mut sigs: Vec<(usize, Vec<usize>)> = Vec::with_capacity(2 * n);
        for u in 0..n {
            let mut neigh: Vec<usize> = ga.adj[u].iter().map(|&w| ca[w]).collect();
            neigh.sort_unstable();
            sigs.push((ca[u], neigh));
        }
        for v in 0..n {
            let mut neigh: Vec<usize> = gb.adj[v].iter().map(|&w| cb[w]).collect();
            neigh.sort_unstable();
            sigs.push((cb[v], neigh));
        }

        let mut unique = sigs.clone();
        unique.sort();
        unique.dedup();

        let mut next_a = vec![0usize; n];
        let mut next_b = vec![0usize; n];
        let mut cnt_a = vec![0usize; unique.len()];
        let mut cnt_b = vec![0usize; unique.len()];

        for u in 0..n {
            let id = unique.binary_search(&sigs[u]).unwrap();
            next_a[u] = id;
            cnt_a[id] += 1;
        }
        for v in 0..n {
            let id = unique.binary_search(&sigs[n + v]).unwrap();
            next_b[v] = id;
            cnt_b[id] += 1;
        }

        if cnt_a != cnt_b {
            return None;
        }
        ca = next_a;
        cb = next_b;
    }

    Some((ca, cb))
}

/// Finds the minimum squared Euclidean distance sum over all graph isomorphisms `ga -> gb`,
/// using 1-WL color partitioning, BFS-constrained node ordering, and exact incremental squared-
/// distance branch-and-bound pruning.
fn min_isomorphic_sq_dist(
    ga: &BondGraph,
    gb: &BondGraph,
    rot_sample: &[[f64; 3]],
    ref_coords: &[[f64; 3]],
) -> Option<(f64, Vec<usize>)> {
    let n = ga.n;
    if n == 0 || gb.n != n {
        return None;
    }

    let (ca, cb) = wl_refine_joint(ga, gb)?;
    let n_colors = ca.iter().copied().max().unwrap_or(0) + 1;
    let mut color_nodes_b: Vec<Vec<usize>> = vec![Vec::new(); n_colors];
    for (v, &col) in cb.iter().enumerate() {
        color_nodes_b[col].push(v);
    }

    // Order nodes of A: pick most constrained node (smallest color class, then highest degree),
    // preferring nodes adjacent to already-ordered nodes so adjacency constraints prune immediately.
    let mut order: Vec<usize> = Vec::with_capacity(n);
    let mut in_order = vec![false; n];
    let mut adj_to_ordered = vec![0usize; n];
    for _ in 0..n {
        let next_u = (0..n)
            .filter(|&u| !in_order[u])
            .min_by_key(|&u| {
                let has_parent = if adj_to_ordered[u] > 0 {
                    0usize
                } else {
                    1usize
                };
                let class_sz = color_nodes_b[ca[u]].len();
                let neg_deg = usize::MAX - ga.adj[u].len();
                (has_parent, class_sz, neg_deg, u)
            })
            .unwrap();
        in_order[next_u] = true;
        order.push(next_u);
        for &w in &ga.adj[next_u] {
            adj_to_ordered[w] += 1;
        }
    }

    // Precompute for each step `depth` which earlier steps `prev < depth` are adjacent in A.
    let mut back_adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for d in 0..n {
        let u = order[d];
        for (prev_d, &prev_u) in order.iter().enumerate().take(d) {
            if ga.has_edge(u, prev_u) {
                back_adj[d].push(prev_d);
            }
        }
    }

    // Precompute pairwise squared distance matrix `sq[u * n + v]`
    let mut sq_dist = vec![0.0f64; n * n];
    for u in 0..n {
        for v in 0..n {
            let dx = rot_sample[u][0] - ref_coords[v][0];
            let dy = rot_sample[u][1] - ref_coords[v][1];
            let dz = rot_sample[u][2] - ref_coords[v][2];
            sq_dist[u * n + v] = dx * dx + dy * dy + dz * dz;
        }
    }

    struct IsoCtx<'a> {
        n: usize,
        ga: &'a BondGraph,
        gb: &'a BondGraph,
        ca: &'a [usize],
        color_nodes_b: &'a [Vec<usize>],
        order: &'a [usize],
        back_adj: &'a [Vec<usize>],
        sq_dist: &'a [f64],
        map_at_depth: Vec<usize>,
        used_b: Vec<bool>,
        best_sq: f64,
        best_mapping: Vec<usize>,
    }

    fn dfs(ctx: &mut IsoCtx<'_>, depth: usize, partial_sq: f64) {
        if depth == ctx.n {
            if partial_sq < ctx.best_sq {
                ctx.best_sq = partial_sq;
                for (&u, &v) in ctx.order.iter().zip(&ctx.map_at_depth) {
                    ctx.best_mapping[u] = v;
                }
            }
            return;
        }

        let u = ctx.order[depth];
        let col = ctx.ca[u];
        let needed_back = ctx.back_adj[depth].len();

        for &v in &ctx.color_nodes_b[col] {
            if ctx.used_b[v] {
                continue;
            }

            let next_sq = partial_sq + ctx.sq_dist[u * ctx.n + v];
            if next_sq >= ctx.best_sq {
                continue;
            }

            // Exact edge consistency check against all earlier mapped nodes:
            // 1. Every earlier neighbor of `u` must be adjacent to `v` in B.
            // 2. No earlier non-neighbor of `u` may be adjacent to `v` in B.
            let mut ok = true;
            for &prev_d in &ctx.back_adj[depth] {
                if !ctx.gb.has_edge(v, ctx.map_at_depth[prev_d]) {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            // Verify non-edges: count total edges from `v` to mapped nodes must equal `needed_back`.
            let mut edges_to_mapped = 0usize;
            for prev_d in 0..depth {
                if ctx.gb.has_edge(v, ctx.map_at_depth[prev_d]) {
                    edges_to_mapped += 1;
                }
            }
            if edges_to_mapped != needed_back {
                continue;
            }

            ctx.used_b[v] = true;
            ctx.map_at_depth[depth] = v;
            dfs(ctx, depth + 1, next_sq);
            ctx.used_b[v] = false;
        }
    }

    let mut ctx = IsoCtx {
        n,
        ga,
        gb,
        ca: &ca,
        color_nodes_b: &color_nodes_b,
        order: &order,
        back_adj: &back_adj,
        sq_dist: &sq_dist,
        map_at_depth: vec![0; n],
        used_b: vec![false; n],
        best_sq: f64::INFINITY,
        best_mapping: vec![0; n],
    };

    // Suppress unused field warning
    let _ = ctx.ga.n;
    dfs(&mut ctx, 0, 0.0);
    ctx.best_sq
        .is_finite()
        .then_some((ctx.best_sq, ctx.best_mapping))
}

/// Computes symmetry-corrected ligand RMSD (`calc_sym_corrected_lrmsd` in `DockQ.py`)
/// for a protein/nucleic-acid receptor and a small-molecule (`is_het`) ligand.
#[allow(clippy::too_many_arguments)]
pub fn calc_sym_corrected_lrmsd(
    model_chain1: &Chain,
    model_chain2: &Chain,
    native_chain1: &Chain,
    native_chain2: &Chain,
    receptor_pair: &PreparedChainPair,
    native_cache: &NativePairCache,
    native_transposed: bool,
) -> Option<InterfaceResult> {
    let het0 = model_chain1.is_het.is_some();
    let het1 = model_chain2.is_het.is_some();

    let (sample_lig, ref_lig, lig_is_chain0) = match (het0, het1) {
        (true, false) => (model_chain1, native_chain1, true),
        (false, true) => (model_chain2, native_chain2, false),
        _ => return None,
    };

    if native_cache.iface_pairs.is_empty() {
        return None;
    }

    // Collect aligned receptor interface residue indices (within INTERFACE_THRESHOLD = 10A)
    let n_rec_aln = receptor_pair.aln.matched_b.len();
    let mut in_iface = vec![false; n_rec_aln];
    for &(pa, pb) in &native_cache.iface_pairs {
        let (r0, r1) = if native_transposed {
            (pb as usize, pa as usize)
        } else {
            (pa as usize, pb as usize)
        };
        let rec_res = if lig_is_chain0 { r1 } else { r0 };
        let ai = receptor_pair.ref_to_aln[rec_res];
        if ai != u32::MAX {
            in_iface[ai as usize] = true;
        }
    }
    let iface_res: Vec<usize> = in_iface
        .into_iter()
        .enumerate()
        .filter_map(|(i, b)| b.then_some(i))
        .collect();
    if iface_res.is_empty() {
        return None;
    }

    let mut sample_iface_atoms = Vec::with_capacity(iface_res.len() * 4);
    let mut ref_iface_atoms = Vec::with_capacity(iface_res.len() * 4);
    receptor_pair.append_backbone_subset(&iface_res, &mut sample_iface_atoms, &mut ref_iface_atoms);
    if sample_iface_atoms.is_empty() {
        return None;
    }

    // Superimpose sample receptor interface onto native receptor interface
    let tf = kabsch(&ref_iface_atoms, &sample_iface_atoms);

    // Filter ligand atoms to common atom names (matching DockQ.py lines 220-233)
    let ref_ids: FxHashSet<&str> = ref_lig.het_atoms.iter().map(|a| a.name.as_str()).collect();
    let sample_ids: FxHashSet<&str> = sample_lig
        .het_atoms
        .iter()
        .map(|a| a.name.as_str())
        .collect();

    let sample_filtered: Vec<&HetAtom> = sample_lig
        .het_atoms
        .iter()
        .filter(|a| ref_ids.contains(a.name.as_str()))
        .collect();
    let ref_filtered: Vec<&HetAtom> = ref_lig
        .het_atoms
        .iter()
        .filter(|a| sample_ids.contains(a.name.as_str()))
        .collect();

    if sample_filtered.is_empty() || sample_filtered.len() != ref_filtered.len() {
        return None;
    }

    let rot_sample: Vec<[f64; 3]> = sample_filtered
        .iter()
        .map(|a| {
            let p = tf.apply(a.coord);
            [p.x, p.y, p.z]
        })
        .collect();
    let ref_coords: Vec<[f64; 3]> = ref_filtered
        .iter()
        .map(|a| [a.coord[0] as f64, a.coord[1] as f64, a.coord[2] as f64])
        .collect();

    let sample_graph = BondGraph::from_atoms(&sample_filtered);
    let ref_graph = BondGraph::from_atoms(&ref_filtered);

    let (min_sq, atom_mapping) =
        min_isomorphic_sq_dist(&sample_graph, &ref_graph, &rot_sample, &ref_coords)?;
    let min_lrms = (min_sq / sample_filtered.len() as f64).sqrt();
    let dockq = dockq_formula(0.0, 0.0, min_lrms);

    Some(InterfaceResult {
        native_chain1: native_chain1.id.clone(),
        native_chain2: native_chain2.id.clone(),
        model_chain1: model_chain1.id.clone(),
        model_chain2: model_chain2.id.clone(),
        dockq,
        f1: 0.0,
        irmsd: 0.0,
        lrmsd: min_lrms,
        fnat: 0.0,
        nat_correct: 0,
        nat_total: 0,
        fnonnat: 0.0,
        nonnat_count: 0,
        model_total: 0,
        clashes: 0,
        len1: native_chain1.len(),
        len2: native_chain2.len(),
        class1: if lig_is_chain0 { "ligand" } else { "receptor" },
        class2: if lig_is_chain0 { "receptor" } else { "ligand" },
        atom_mapping,
        is_het: sample_lig.is_het.clone(),
    })
}
