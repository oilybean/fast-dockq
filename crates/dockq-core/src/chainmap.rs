use std::time::Instant;

use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use serde::Serialize;

use crate::align::AlignmentResult;
use crate::bnb::{capri_class, solve_bnb, BnbInput, BnbOptions};
use crate::constants::{
    FNAT_THRESHOLD, FNAT_THRESHOLD_PEPTIDE, INTERFACE_THRESHOLD, INTERFACE_THRESHOLD_PEPTIDE,
};
use crate::contacts::{ModelPairCache, NativePairCache};
use crate::error::{DockQError, Result};
use crate::scoring::{
    align_chain_pair, calc_interface_dockq_cached, InterfaceResult, PreparedChainPair,
};
use crate::small_molecule::calc_sym_corrected_lrmsd;
use crate::structure::Structure;

#[derive(Debug, Clone)]
pub struct ParsedMapping {
    /// Fixed `(native_chain_id, model_chain_id)` pairs in specification order
    pub initial_mapping: Vec<(String, String)>,
    pub model_chains_filter: Option<Vec<String>>,
    pub native_chains_filter: Option<Vec<String>>,
}

/// Parses DockQ's `--mapping MODELCHAINS:NATIVECHAINS` syntax (e.g. `AB:HL`, `:BC`, `*:BC`, `AB*:BA*`).
pub fn parse_mapping(mapping_str: Option<&str>) -> Result<ParsedMapping> {
    let Some(s) = mapping_str else {
        return Ok(ParsedMapping {
            initial_mapping: Vec::new(),
            model_chains_filter: None,
            native_chains_filter: None,
        });
    };

    let (model_part, native_part) = s
        .split_once(':')
        .ok_or_else(|| DockQError::InvalidMapping(s.to_string()))?;

    if native_part.is_empty() {
        return Err(DockQError::InvalidMapping(s.to_string()));
    }

    let mut initial_mapping = Vec::new();
    let mut model_chains_filter = None;
    let mut native_chains_filter = None;

    if model_part.is_empty() || model_part == "*" {
        native_chains_filter = Some(native_part.chars().map(|c| c.to_string()).collect());
    } else if model_part.len() == native_part.len() {
        for (nm, mm) in native_part.chars().zip(model_part.chars()) {
            if nm != '*' && mm != '*' {
                initial_mapping.push((nm.to_string(), mm.to_string()));
            }
        }
        if !model_part.ends_with('*') && !native_part.ends_with('*') {
            model_chains_filter = Some(model_part.chars().map(|c| c.to_string()).collect());
            native_chains_filter = Some(native_part.chars().map(|c| c.to_string()).collect());
        }
    }

    Ok(ParsedMapping {
        initial_mapping,
        model_chains_filter,
        native_chains_filter,
    })
}

/// Chain-mapping search strategy over the precomputed score table.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SearchMode {
    /// #3: zero-allocation Rayon-parallel exhaustive DFS (visits every permutation).
    Exhaustive,
    /// #4: same DFS plus exact Branch-and-Bound pruning (tight per-edge upper bounds).
    #[default]
    BranchAndBound,
}

#[derive(Debug, Clone, Default)]
pub struct DockQConfig {
    pub float32_compat: bool,
    pub no_align: bool,
    pub capri_peptide: bool,
    pub small_molecule: bool,
    pub allowed_mismatches: usize,
    pub mapping: Option<String>,
    pub n_threads: Option<usize>,
    pub search: SearchMode,
    /// Optional time budget (seconds) for Branch-and-Bound search; returns a certified `[LB, UB]` interval on expiry.
    pub time_limit_secs: Option<f64>,
    /// When `true` with `BranchAndBound`, stops as soon as `[LB, UB]` certifies a single CAPRI quality class
    /// (e.g., `UB < 0.23` certifies CAPRI Incorrect).
    pub certify_capri: bool,
}

#[derive(Debug, Clone, Serialize)]
pub struct DockQReport {
    pub model: String,
    pub native: String,
    pub best_dockq: f64,
    #[serde(rename = "GlobalDockQ")]
    pub global_dockq: f64,
    /// Certified upper bound on `GlobalDockQ` (equals `GlobalDockQ` when `exact == true`).
    #[serde(rename = "GlobalDockQ_UB")]
    pub global_dockq_ub: f64,
    /// `true` iff the reported `GlobalDockQ` is proved globally optimal.
    pub exact: bool,
    /// Certified CAPRI quality class when `capri_class(GlobalDockQ) == capri_class(GlobalDockQ_UB)`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub certified_capri_class: Option<&'static str>,
    /// Ordered `(native_chain_id, model_chain_id)` mapping
    pub best_mapping: Vec<(String, String)>,
    pub best_mapping_str: String,
    pub interfaces: Vec<InterfaceResult>,
    pub num_combinations: u128,
}

pub fn format_mapping_string(mapping: &[(String, String)]) -> String {
    let mut model_part = String::with_capacity(mapping.len());
    let mut native_part = String::with_capacity(mapping.len());
    for (nat, mod_id) in mapping {
        model_part.push_str(mod_id);
        native_part.push_str(nat);
    }
    format!("{model_part}:{native_part}")
}

#[inline]
fn profiling_enabled() -> bool {
    std::env::var_os("DOCKQ_PROFILE").is_some()
}

type Query = (usize, usize, usize, usize); // (ni, nj, mi, mj)

/// Evaluates DockQ across all native interfaces, searching homologous chain mappings.
///
/// Pipeline:
/// 1. Parallel grouping alignments (with identical-sequence fast path).
/// 2. #2: native chain-pair contact caches built once; non-contacting native pairs dropped.
/// 3. #1: per `(model, native)` chain-pair alignment/backbone/Kabsch preparation and per
///    undirected model chain-pair sparse contact caches, built once in parallel and reused via
///    O(1) inverse-index slicing (handles unequal lengths / missing residues).
/// 4. Every unique `(ni, nj, mi, mj)` interface scored once in parallel.
/// 5. #3: flat `Vec<f64>` score table + zero-allocation Rayon-parallel DFS with deterministic
///    first-wins tie-breaking (optionally #4 exact Branch-and-Bound).
pub fn run_dockq(
    model: &Structure,
    native: &Structure,
    parsed_mapping: &ParsedMapping,
    config: &DockQConfig,
) -> Result<DockQReport> {
    if let Some(n) = config.n_threads {
        if n > 0 {
            let _ = rayon::ThreadPoolBuilder::new().num_threads(n).build_global();
        }
    }
    let profile = profiling_enabled();
    let t_start = Instant::now();

    let model_chain_ids: Vec<String> = match &parsed_mapping.model_chains_filter {
        Some(v) => v.clone(),
        None => model.chain_ids(),
    };
    let native_chain_ids: Vec<String> = match &parsed_mapping.native_chains_filter {
        Some(v) => v.clone(),
        None => native.chain_ids(),
    };

    if model_chain_ids.len() < 2 || native_chain_ids.len() < 2 {
        return Err(DockQError::TooFewChains);
    }

    let resolve = |s: &Structure, which: &'static str, id: &str| {
        s.chain_index_by_id(id)
            .ok_or_else(|| DockQError::ChainNotFound {
                which,
                chain: id.to_string(),
            })
    };

    let mut model_indices = Vec::with_capacity(model_chain_ids.len());
    for id in &model_chain_ids {
        model_indices.push(resolve(model, "model", id)?);
    }
    let mut native_indices = Vec::with_capacity(native_chain_ids.len());
    for id in &native_chain_ids {
        native_indices.push(resolve(native, "native", id)?);
    }

    let mut init_pairs: Vec<(usize, usize)> =
        Vec::with_capacity(parsed_mapping.initial_mapping.len());
    let mut fixed_native: FxHashSet<usize> = FxHashSet::default();
    let mut fixed_model: FxHashSet<usize> = FxHashSet::default();
    for (nat_id, mod_id) in &parsed_mapping.initial_mapping {
        let ni = resolve(native, "native", nat_id)?;
        let mi = resolve(model, "model", mod_id)?;
        init_pairs.push((ni, mi));
        fixed_native.insert(ni);
        fixed_model.insert(mi);
    }

    let model_to_combo: Vec<usize> = model_indices
        .iter()
        .copied()
        .filter(|mi| !fixed_model.contains(mi))
        .collect();
    let native_to_combo: Vec<usize> = native_indices
        .iter()
        .copied()
        .filter(|ni| !fixed_native.contains(ni))
        .collect();

    let reverse_map = model_to_combo.len() < native_to_combo.len();

    // ---- 1. Grouping alignments (parallel; always sequence-based for polymers, exact resname for HETATM) ----
    let t_group_start = Instant::now();
    let sequence_pair = |mi: usize, ni: usize| {
        (
            model.chains[mi].sequence.as_str(),
            native.chains[ni].sequence.as_str(),
        )
    };
    // Grouping uses sequences only. Residue numbering and coordinates still belong
    // to the individual chains when preparing a pair for scoring.
    let mut sequences = FxHashSet::default();
    for &mi in &model_to_combo {
        if model.chains[mi].is_het.is_none() {
            for &ni in &native_to_combo {
                if native.chains[ni].is_het.is_none() {
                    sequences.insert(sequence_pair(mi, ni));
                }
            }
        }
    }
    let group_alns: FxHashMap<_, AlignmentResult> = sequences
        .into_iter()
        .collect::<Vec<_>>()
        .into_par_iter()
        .map(|(a, b)| {
            (
                (a, b),
                crate::align::align_global(a.as_bytes(), b.as_bytes()),
            )
        })
        .collect();

    let t_group_end = Instant::now();
    let is_homologous = |mi: usize, ni: usize| -> bool {
        match (&model.chains[mi].is_het, &native.chains[ni].is_het) {
            (None, None) => {
                group_alns[&sequence_pair(mi, ni)].n_mismatches <= config.allowed_mismatches
            }
            (Some(hm), Some(hn)) => hm == hn,
            _ => false,
        }
    };

    let mut pools: Vec<Vec<usize>> = Vec::new();
    let mut unmatched: Vec<String> = Vec::new();
    if !reverse_map {
        for &ni in &native_to_combo {
            let cluster: Vec<usize> = model_to_combo
                .iter()
                .copied()
                .filter(|&mi| is_homologous(mi, ni))
                .collect();
            if cluster.is_empty() {
                unmatched.push(native.chains[ni].id.clone());
            }
            pools.push(cluster);
        }
    } else {
        for &mi in &model_to_combo {
            let cluster: Vec<usize> = native_to_combo
                .iter()
                .copied()
                .filter(|&ni| is_homologous(mi, ni))
                .collect();
            if cluster.is_empty() {
                unmatched.push(model.chains[mi].id.clone());
            }
            pools.push(cluster);
        }
    }
    if !unmatched.is_empty() {
        return Err(DockQError::NoHomologousChain(unmatched));
    }

    let num_combinations = count_chain_combinations(&pools)?;
    if num_combinations == 0 {
        return Err(DockQError::NoValidMapping);
    }

    // ---- Unified slot representation ----
    // Forward: slot key = native chain, values = model chains.
    // Reverse: slot key = model chain, values = native chains.
    let mut slot_key: Vec<usize> = Vec::with_capacity(init_pairs.len() + pools.len());
    let mut slot_pool: Vec<Vec<usize>> = Vec::with_capacity(init_pairs.len() + pools.len());
    for &(ni, mi) in &init_pairs {
        if !reverse_map {
            slot_key.push(ni);
            slot_pool.push(vec![mi]);
        } else {
            slot_key.push(mi);
            slot_pool.push(vec![ni]);
        }
    }
    if !reverse_map {
        for (i, &ni) in native_to_combo.iter().enumerate() {
            slot_key.push(ni);
            slot_pool.push(pools[i].clone());
        }
    } else {
        for (i, &mi) in model_to_combo.iter().enumerate() {
            slot_key.push(mi);
            slot_pool.push(pools[i].clone());
        }
    }
    let n_slots = slot_key.len();
    // (slot, value) -> (native_idx, model_idx)
    let nm = |p: usize, v: usize| -> (usize, usize) {
        if !reverse_map {
            (slot_key[p], v)
        } else {
            (v, slot_key[p])
        }
    };

    let fnat_thresh = if config.capri_peptide {
        FNAT_THRESHOLD_PEPTIDE
    } else {
        FNAT_THRESHOLD
    };
    let iface_thresh = if config.capri_peptide {
        INTERFACE_THRESHOLD_PEPTIDE
    } else {
        INTERFACE_THRESHOLD
    };

    // ---- 2. Native chain-pair caches; drop non-contacting pairs (#2) ----
    let mut candidate_natives: Vec<usize> = {
        let mut s: FxHashSet<usize> = FxHashSet::default();
        for (p, pool) in slot_pool.iter().enumerate() {
            for &v in pool {
                s.insert(nm(p, v).0);
            }
        }
        s.into_iter().collect()
    };
    candidate_natives.sort_unstable();
    let mut nat_pairs: Vec<(usize, usize)> = Vec::new();
    for a in 0..candidate_natives.len() {
        for b in (a + 1)..candidate_natives.len() {
            nat_pairs.push((candidate_natives[a], candidate_natives[b]));
        }
    }
    let t_contacts = Instant::now();
    let native_caches: FxHashMap<(usize, usize), NativePairCache> = nat_pairs
        .into_par_iter()
        .filter_map(|(a, b)| {
            let het_a = native.chains[a].is_het.is_some();
            let het_b = native.chains[b].is_het.is_some();
            if het_a && het_b {
                return None;
            }
            let is_sm_pair = het_a || het_b;
            let c = NativePairCache::build(
                &native.chains[a],
                &native.chains[b],
                fnat_thresh,
                if is_sm_pair {
                    INTERFACE_THRESHOLD
                } else {
                    iface_thresh
                },
                !is_sm_pair && config.capri_peptide,
            );
            let has_iface = if is_sm_pair {
                !c.iface_pairs.is_empty()
            } else {
                c.nat_total > 0
            };
            has_iface.then_some(((a, b), c))
        })
        .collect();
    if native_caches.is_empty() {
        return Err(DockQError::NoNativeInterfaces);
    }
    let t_queries = Instant::now();
    let has_native_iface =
        |ni: usize, nj: usize| native_caches.contains_key(&(ni.min(nj), ni.max(nj)));

    // ---- Unique interface queries ----
    let mut unique_queries: FxHashSet<Query> = FxHashSet::default();
    for p in 0..n_slots {
        for q in (p + 1)..n_slots {
            for &vp in &slot_pool[p] {
                for &vq in &slot_pool[q] {
                    if vp == vq {
                        continue;
                    }
                    let (ni, mi) = nm(p, vp);
                    let (nj, mj) = nm(q, vq);
                    if ni != nj && mi != mj && has_native_iface(ni, nj) {
                        unique_queries.insert((ni, nj, mi, mj));
                    }
                }
            }
        }
    }
    if unique_queries.is_empty() {
        return Err(DockQError::NoNativeInterfaces);
    }
    let t_native = Instant::now();

    // ---- 3. #1: prepared (model, native) chain pairs + model chain-pair caches ----
    let mut needed_pairs: FxHashSet<(usize, usize)> = FxHashSet::default();
    let mut needed_model_pairs: FxHashSet<(usize, usize)> = FxHashSet::default();
    for &(ni, nj, mi, mj) in &unique_queries {
        let het_i = native.chains[ni].is_het.is_some();
        let het_j = native.chains[nj].is_het.is_some();
        if !het_i {
            needed_pairs.insert((mi, ni));
        }
        if !het_j {
            needed_pairs.insert((mj, nj));
        }
        if !het_i && !het_j {
            needed_model_pairs.insert((mi.min(mj), mi.max(mj)));
        }
    }
    let prepared: FxHashMap<(usize, usize), PreparedChainPair> = needed_pairs
        .into_iter()
        .collect::<Vec<_>>()
        .into_par_iter()
        .map(|(mi, ni)| {
            let aln = match (config.no_align, group_alns.get(&sequence_pair(mi, ni))) {
                (false, Some(a)) => a.clone(),
                _ => align_chain_pair(&model.chains[mi], &native.chains[ni], config.no_align),
            };
            (
                (mi, ni),
                PreparedChainPair::prepare(&model.chains[mi], &native.chains[ni], aln, config.float32_compat),
            )
        })
        .collect();
    let model_caches: FxHashMap<(usize, usize), ModelPairCache> = needed_model_pairs
        .into_iter()
        .collect::<Vec<_>>()
        .into_par_iter()
        .map(|(a, b)| {
            (
                (a, b),
                ModelPairCache::build(&model.chains[a], &model.chains[b], fnat_thresh),
            )
        })
        .collect();
    let t_prep = Instant::now();

    let compute_iface = |ni: usize, nj: usize, mi: usize, mj: usize| -> Option<InterfaceResult> {
        let (na, nb, nt) = if ni < nj {
            (ni, nj, false)
        } else {
            (nj, ni, true)
        };
        let ncache = native_caches.get(&(na, nb))?;
        let het_i = native.chains[ni].is_het.is_some();
        let het_j = native.chains[nj].is_het.is_some();
        if het_i || het_j {
            if het_i && het_j {
                return None;
            }
            let rec_pair = if het_i {
                prepared.get(&(mj, nj))?
            } else {
                prepared.get(&(mi, ni))?
            };
            return calc_sym_corrected_lrmsd(
                &model.chains[mi],
                &model.chains[mj],
                &native.chains[ni],
                &native.chains[nj],
                rec_pair,
                ncache,
                nt,
            );
        }
        let (ma, mb, mt) = if mi < mj {
            (mi, mj, false)
        } else {
            (mj, mi, true)
        };
        let mcache = model_caches.get(&(ma, mb))?;
        let p1 = prepared.get(&(mi, ni))?;
        let p2 = prepared.get(&(mj, nj))?;
        calc_interface_dockq_cached(
            &model.chains[mi],
            &model.chains[mj],
            &native.chains[ni],
            &native.chains[nj],
            p1,
            p2,
            ncache,
            nt,
            mcache,
            mt,
        )
    };

    // ---- 4. Score every unique interface once (parallel) ----
    let n_queries = unique_queries.len();
    let score_table: FxHashMap<Query, f64> = unique_queries
        .into_iter()
        .collect::<Vec<_>>()
        .into_par_iter()
        .filter_map(|(ni, nj, mi, mj)| {
            compute_iface(ni, nj, mi, mj).map(|r| ((ni, nj, mi, mj), r.dockq))
        })
        .collect();
    let t_table = Instant::now();

    // ---- 5. #3 / #4: flat score table + parallel zero-alloc DFS ----
    let n_vals = if !reverse_map {
        model.chains.len()
    } else {
        native.chains.len()
    };
    let problem = SearchProblem::build(n_slots, n_vals, &slot_pool, |p, vp, q, vq| {
        let (ni, mi) = nm(p, vp);
        let (nj, mj) = nm(q, vq);
        score_table.get(&(ni, nj, mi, mj)).copied()
    });
    let (best_assign, ub_total, is_exact, stats) = problem.solve(
        config.search,
        config.time_limit_secs,
        config.certify_capri,
    );
    let t_search = Instant::now();

    // ---- Assemble full results for the winning mapping only ----
    let winning_map: Vec<(usize, usize)> = (0..n_slots).map(|p| nm(p, best_assign[p])).collect();
    let mut interfaces: Vec<InterfaceResult> = Vec::new();
    for p in 0..n_slots {
        for q in (p + 1)..n_slots {
            let (ni, mi) = winning_map[p];
            let (nj, mj) = winning_map[q];
            if mi == mj || ni == nj || !has_native_iface(ni, nj) {
                continue;
            }
            if let Some(res) = compute_iface(ni, nj, mi, mj) {
                interfaces.push(res);
            }
        }
    }
    if interfaces.is_empty() {
        return Err(DockQError::NoNativeInterfaces);
    }

    let final_total_dockq: f64 = interfaces.iter().map(|r| r.dockq).sum();
    let n_ifaces_f = interfaces.len() as f64;
    let global_dockq = final_total_dockq / n_ifaces_f;
    let global_dockq_ub = if is_exact {
        global_dockq
    } else {
        (ub_total / n_ifaces_f).max(global_dockq)
    };
    let certified_capri_class = if capri_class(global_dockq) == capri_class(global_dockq_ub) {
        Some(capri_class(global_dockq))
    } else {
        None
    };
    let best_mapping: Vec<(String, String)> = winning_map
        .iter()
        .map(|&(ni, mi)| (native.chains[ni].id.clone(), model.chains[mi].id.clone()))
        .collect();
    let best_mapping_str = format_mapping_string(&best_mapping);
    let t_end = Instant::now();

    if profile {
        let ms = |a: Instant, b: Instant| (b - a).as_secs_f64() * 1e3;
        eprintln!(
            "[DOCKQ_SETUP] grouping={:.3}ms pools={:.3}ms contacts={:.3}ms queries={:.3}ms",
            ms(t_group_start, t_group_end),
            ms(t_group_end, t_contacts),
            ms(t_contacts, t_queries),
            ms(t_queries, t_native)
        );
        eprintln!(
            "[DOCKQ_PROFILE] combos={} edges={} queries={} native_pairs={} model_pairs={} | \
             native={:.2}ms prep={:.2}ms table={:.2}ms search={:.3}ms ({:?}, exact={}, lb={:.4}, ub={:.4}, capri={:?}, nodes={}, leaves={}, tasks={}) assemble={:.2}ms total_core={:.2}ms",
            num_combinations,
            problem.n_edges(),
            n_queries,
            native_caches.len(),
            model_caches.len(),
            ms(t_start, t_native),
            ms(t_native, t_prep),
            ms(t_prep, t_table),
            ms(t_table, t_search),
            config.search,
            is_exact,
            global_dockq,
            global_dockq_ub,
            certified_capri_class,
            stats.nodes,
            stats.leaves,
            stats.tasks,
            ms(t_search, t_end),
            ms(t_start, t_end),
        );
    }

    Ok(DockQReport {
        model: model.path.clone(),
        native: native.path.clone(),
        best_dockq: final_total_dockq,
        global_dockq,
        global_dockq_ub,
        exact: is_exact,
        certified_capri_class,
        best_mapping,
        best_mapping_str,
        interfaces,
        num_combinations,
    })
}

// ============================================================================================
// Search over flat score table
// ============================================================================================

#[derive(Debug, Default, Clone, Copy)]
pub struct SearchStats {
    pub nodes: u64,
    pub leaves: u64,
    pub tasks: usize,
}

/// Flat score-table search problem: assign a distinct value to each slot, maximizing the sum of
/// pairwise edge scores `score[e][a_p][a_q]` over edges `(p, q)` with `p < q`.
struct SearchProblem {
    n_slots: usize,
    n_vals: usize,
    pools: Vec<Vec<usize>>,
    /// Edges in exact `(p, q)` lexicographic order (= DockQ.py interface summation order).
    edges: Vec<(usize, usize)>,
    /// `flat[e * vv + a * n_vals + b]`
    flat: Vec<f64>,
    /// `back_edges[q]` = `(p, e)` for every edge ending at `q`
    back_edges: Vec<Vec<(usize, usize)>>,
}

impl SearchProblem {
    fn build<F>(n_slots: usize, n_vals: usize, pools: &[Vec<usize>], score: F) -> Self
    where
        F: Fn(usize, usize, usize, usize) -> Option<f64>,
    {
        let vv = n_vals * n_vals;
        let mut edges = Vec::new();
        let mut flat: Vec<f64> = Vec::new();

        for p in 0..n_slots {
            for q in (p + 1)..n_slots {
                let mut block = vec![0.0f64; vv];
                let mut any = false;
                for &a in &pools[p] {
                    for &b in &pools[q] {
                        if a == b {
                            continue;
                        }
                        if let Some(s) = score(p, a, q, b) {
                            block[a * n_vals + b] = s;
                            any = true;
                        }
                    }
                }
                if any {
                    edges.push((p, q));
                    flat.extend_from_slice(&block);
                }
            }
        }

        let mut back_edges = vec![Vec::new(); n_slots];
        for (e, &(p, q)) in edges.iter().enumerate() {
            back_edges[q].push((p, e));
        }

        Self {
            n_slots,
            n_vals,
            pools: pools.to_vec(),
            edges,
            flat,
            back_edges,
        }
    }

    fn n_edges(&self) -> usize {
        self.edges.len()
    }

    #[inline]
    fn edge_score(&self, e: usize, a: usize, b: usize) -> f64 {
        self.flat[e * self.n_vals * self.n_vals + a * self.n_vals + b]
    }

    #[inline]
    fn delta(&self, slot: usize, v: usize, assigned: &[usize]) -> f64 {
        let mut d = 0.0f64;
        for &(p, e) in &self.back_edges[slot] {
            d += self.edge_score(e, assigned[p], v);
        }
        d
    }

    /// Sum in exact DockQ.py order (interfaces in `(p, q)` lexicographic order, starting at 0.0).
    #[inline]
    fn python_order_sum(&self, assigned: &[usize]) -> f64 {
        let mut total = 0.0f64;
        for (e, &(p, q)) in self.edges.iter().enumerate() {
            total += self.edge_score(e, assigned[p], assigned[q]);
        }
        total
    }

    fn solve(
        &self,
        mode: SearchMode,
        time_limit_secs: Option<f64>,
        certify_capri: bool,
    ) -> (Vec<usize>, f64, bool, SearchStats) {
        if mode == SearchMode::BranchAndBound {
            let input = BnbInput {
                n_slots: self.n_slots,
                n_vals: self.n_vals,
                pools: &self.pools,
                edges: &self.edges,
                flat: &self.flat,
            };
            let opts = BnbOptions {
                time_limit_secs,
                certify_capri,
                // Research-only ablation switch for methodology benchmarks
                // (`DOCKQ_BNB_ABLATION=0..4`); defaults to the full solver.
                level: std::env::var("DOCKQ_BNB_ABLATION")
                    .ok()
                    .and_then(|s| s.parse::<u8>().ok())
                    .unwrap_or(crate::bnb::BNB_FULL_LEVEL),
            };
            let res = solve_bnb(&input, &opts);
            return (res.assign, res.ub_total, res.exact, res.stats);
        }

        // #3: Exhaustive Rayon-parallel zero-alloc DFS in exact lexicographic order.
        let target = (rayon::current_num_threads() * 32).max(1);
        let mut depth = 0usize;
        let mut prefixes: Vec<(Vec<usize>, f64)> = vec![(Vec::new(), 0.0)];
        while depth < self.n_slots && prefixes.len() < target {
            let mut next = Vec::with_capacity(prefixes.len() * self.pools[depth].len());
            let mut assigned = vec![usize::MAX; self.n_slots];
            for (pref, partial) in &prefixes {
                assigned[..depth].copy_from_slice(pref);
                for &v in &self.pools[depth] {
                    if pref.contains(&v) {
                        continue;
                    }
                    let d = self.delta(depth, v, &assigned);
                    let mut np = Vec::with_capacity(depth + 1);
                    np.extend_from_slice(pref);
                    np.push(v);
                    next.push((np, partial + d));
                }
            }
            prefixes = next;
            depth += 1;
        }

        type TaskOutcome = (Option<(f64, Vec<usize>)>, u64, u64);
        let results: Vec<TaskOutcome> = prefixes
            .par_iter()
            .map(|(pref, partial)| {
                let mut ctx = DfsCtx {
                    prob: self,
                    assigned: vec![usize::MAX; self.n_slots],
                    used: vec![false; self.n_vals],
                    best_score: -1.0,
                    best_assign: Vec::new(),
                    nodes: 0,
                    leaves: 0,
                };
                for (i, &v) in pref.iter().enumerate() {
                    ctx.assigned[i] = v;
                    ctx.used[v] = true;
                }
                ctx.dfs(depth, *partial);
                let found =
                    (!ctx.best_assign.is_empty()).then_some((ctx.best_score, ctx.best_assign));
                (found, ctx.nodes, ctx.leaves)
            })
            .collect();

        // Deterministic first-wins reduction in lexicographic task order.
        let mut stats = SearchStats {
            tasks: prefixes.len(),
            ..Default::default()
        };
        let mut best_score = -1.0f64;
        let mut best_assign: Vec<usize> = Vec::new();
        for (found, nodes, leaves) in results {
            stats.nodes += nodes;
            stats.leaves += leaves;
            if let Some((s, a)) = found {
                if s > best_score {
                    best_score = s;
                    best_assign = a;
                }
            }
        }
        (best_assign, best_score, true, stats)
    }
}

struct DfsCtx<'a> {
    prob: &'a SearchProblem,
    assigned: Vec<usize>,
    used: Vec<bool>,
    best_score: f64,
    best_assign: Vec<usize>,
    nodes: u64,
    leaves: u64,
}

const TIE_EPS: f64 = 1e-9;

impl DfsCtx<'_> {
    fn dfs(&mut self, slot: usize, partial: f64) {
        self.nodes += 1;
        let prob = self.prob;
        if slot == prob.n_slots {
            self.leaves += 1;
            if partial > self.best_score - TIE_EPS {
                let exact = prob.python_order_sum(&self.assigned);
                if exact > self.best_score {
                    self.best_score = exact;
                    self.best_assign.clear();
                    self.best_assign.extend_from_slice(&self.assigned);
                }
            }
            return;
        }

        for &v in &prob.pools[slot] {
            if self.used[v] {
                continue;
            }
            let d = prob.delta(slot, v, &self.assigned);
            self.used[v] = true;
            self.assigned[slot] = v;
            self.dfs(slot + 1, partial + d);
            self.used[v] = false;
        }
        self.assigned[slot] = usize::MAX;
    }
}

/// Counts valid distinct assignments across `pools`, matching DockQ.py's `count_chain_combinations`.
fn count_chain_combinations(pools: &[Vec<usize>]) -> Result<u128> {
    if pools.is_empty() {
        return Ok(1);
    }
    let mut counts: FxHashMap<&[usize], usize> = FxHashMap::default();
    for p in pools {
        *counts.entry(p.as_slice()).or_insert(0) += 1;
    }
    let mut total: u128 = 1;
    for (pool, k) in counts {
        let n = pool.len();
        if k > n {
            return Err(DockQError::NoValidMapping);
        }
        for i in 0..k {
            total = total.saturating_mul((n - i) as u128);
        }
    }
    Ok(total)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Brute-force reference: lexicographic enumeration with first-wins strict `>`.
    fn brute(prob: &SearchProblem) -> (f64, Vec<usize>) {
        fn rec(
            prob: &SearchProblem,
            slot: usize,
            a: &mut Vec<usize>,
            used: &mut Vec<bool>,
            best: &mut (f64, Vec<usize>),
        ) {
            if slot == prob.n_slots {
                let s = prob.python_order_sum(a);
                if s > best.0 {
                    *best = (s, a.clone());
                }
                return;
            }
            for &v in &prob.pools[slot] {
                if used[v] {
                    continue;
                }
                used[v] = true;
                a[slot] = v;
                rec(prob, slot + 1, a, used, best);
                used[v] = false;
            }
        }
        let mut best = (-1.0, Vec::new());
        let mut a = vec![0; prob.n_slots];
        let mut used = vec![false; prob.n_vals];
        rec(prob, 0, &mut a, &mut used, &mut best);
        best
    }

    #[test]
    fn test_exhaustive_and_bnb_match_bruteforce_with_ties() {
        // 6 slots, 6 interchangeable values, pseudo-random scores with many exact ties.
        let n = 6;
        let pools: Vec<Vec<usize>> = (0..n).map(|_| (0..n).collect()).collect();
        let mut seed: u64 = 12345;
        let mut rnd = move || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((seed >> 33) % 4) as f64 * 0.25
        };
        let mut tbl = vec![0.0; n * n * n * n];
        for v in tbl.iter_mut() {
            *v = rnd();
        }
        let prob = SearchProblem::build(n, n, &pools, |p, a, q, b| {
            Some(tbl[((p * n + a) * n + q) * n + b])
        });
        let (bs, ba) = brute(&prob);
        for mode in [SearchMode::Exhaustive, SearchMode::BranchAndBound] {
            let (a, _, exact, _) = prob.solve(mode, None, false);
            assert!(exact);
            assert_eq!(a, ba, "mode {mode:?}");
            assert!((prob.python_order_sum(&a) - bs).abs() < 1e-12);
        }
    }
}
