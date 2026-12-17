//! High-performance exact Branch-and-Bound solver for multimer chain mapping over a precomputed
//! flat DockQ score table.
//!
//! Techniques:
//! 1. Max-back-degree variable ordering (closes the most interface edges at shallow depth).
//! 2. Fast multi-start Greedy + 2-opt local search to seed a tight initial incumbent (< 0.1 ms).
//! 3. Incremental `contrib[q][b]` matrix maintaining exact crossing-edge contributions from all
//!    already-assigned slots to every unassigned slot `q` and candidate value `b`.
//! 4. Two-stage exact upper bound:
//!    - Stage 1 (cheap, ~50 ns): grouped-by-slot crossing bound `min(row_ub, col_ub)` + unused-pair
//!      free-edge bound.
//!    - Stage 2 (Gilmore–Lawler Bound / Hungarian LAP, zero-alloc stack arrays for `r, c <= 32`):
//!      couples crossing edges and half-split free edges into a single `r x c` Linear Assignment
//!      Problem enforcing the 1-to-1 bijection constraint across all remaining slots.
//! 5. Value ordering by descending `contrib[depth][v]` + Rayon parallel search with shared atomic
//!    incumbent.

use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::time::{Duration, Instant};

use rayon::prelude::*;

use crate::chainmap::SearchStats;

const TIE_EPS: f64 = 1e-9;
const MAX_LAP_DIM: usize = 32;

#[inline]
pub fn capri_class(gdq: f64) -> &'static str {
    if gdq >= 0.80 {
        "High"
    } else if gdq >= 0.49 {
        "Medium"
    } else if gdq >= 0.23 {
        "Acceptable"
    } else {
        "Incorrect"
    }
}

/// Ablation level of the solver (research / methodology benchmarks only; default = full).
/// - `0`: basic BnB (input variable order, no incumbent seeding, Stage-1 cheap bound only)
/// - `1`: + max-back-degree variable ordering + multi-start Greedy/2-opt incumbent seeding
/// - `2`: + Gilmore–Lawler Bound (Hungarian LAP) with plain half-split free edges
/// - `3`: + collision-free inner-LAP for free edges
/// - `4`: + exact dual reduced-cost child pruning & LAP-guided value ordering (full solver)
pub const BNB_FULL_LEVEL: u8 = 4;

pub(crate) struct BnbOptions {
    pub time_limit_secs: Option<f64>,
    pub certify_capri: bool,
    pub level: u8,
}

pub(crate) struct BnbResult {
    pub assign: Vec<usize>,
    /// Mathematically certified upper bound on total DockQ (`UB * n_edges >= best_total`).
    pub ub_total: f64,
    /// `true` iff global optimality was proved (`ub_total == best_total`).
    pub exact: bool,
    pub stats: SearchStats,
}

pub(crate) struct BnbInput<'a> {
    pub n_slots: usize,
    pub n_vals: usize,
    pub pools: &'a [Vec<usize>],
    /// Original edges `(p, q)` with `p < q` in DockQ.py summation order.
    pub edges: &'a [(usize, usize)],
    /// `flat[e * n_vals * n_vals + a * n_vals + b]`
    pub flat: &'a [f64],
}

impl BnbInput<'_> {
    #[inline]
    fn orig_edge_score(&self, e: usize, a: usize, b: usize) -> f64 {
        self.flat[e * self.n_vals * self.n_vals + a * self.n_vals + b]
    }

    fn python_order_sum(&self, orig_assign: &[usize]) -> f64 {
        let mut total = 0.0f64;
        for (e, &(p, q)) in self.edges.iter().enumerate() {
            total += self.orig_edge_score(e, orig_assign[p], orig_assign[q]);
        }
        total
    }
}

/// Solves the flat score-table assignment problem using exact Branch-and-Bound,
/// with optional `--time_limit` and `--certify_capri` early stopping that always returns
/// a mathematically certified `[LB, UB]` interval.
pub(crate) fn solve_bnb(input: &BnbInput<'_>, opts: &BnbOptions) -> BnbResult {
    let n = input.n_slots;
    let m = input.n_vals;
    let deadline = opts
        .time_limit_secs
        .filter(|&s| s > 0.0 && s.is_finite())
        .map(|s| Instant::now() + Duration::from_secs_f64(s));

    let level = opts.level.min(BNB_FULL_LEVEL);
    let order = if level >= 1 {
        compute_variable_order(input)
    } else {
        (0..n).collect()
    };
    let mut inv_order = vec![0usize; n];
    for (d, &orig) in order.iter().enumerate() {
        inv_order[orig] = d;
    }

    let re_pools: Vec<Vec<usize>> = order.iter().map(|&orig| input.pools[orig].clone()).collect();
    let mut re_pool_mask: Vec<u64> = vec![0u64; n];
    let use_bitmask = m <= 64;
    if use_bitmask {
        for (d, pool) in re_pools.iter().enumerate() {
            let mut mask = 0u64;
            for &v in pool {
                mask |= 1u64 << v;
            }
            re_pool_mask[d] = mask;
        }
    }

    let n_edges = input.edges.len();
    let mm = m * m;
    let mut re_edges: Vec<(usize, usize)> = Vec::with_capacity(n_edges);
    let mut re_flat: Vec<f64> = vec![0.0; n_edges * mm];
    let mut fwd_edges: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n]; // fwd_edges[du] = [(dv, re)]
    let mut bwd_edges: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n]; // bwd_edges[dv] = [(du, re)]
    let mut edge_sorted: Vec<Vec<(f64, u16, u16)>> = Vec::with_capacity(n_edges);
    let mut all_edges_from_depth: Vec<Vec<usize>> = vec![Vec::new(); n + 1];

    // For GLB half-split free-edge bounds:
    // `fwd_row_sorted[re * m + a]` = `(score, b)` sorted descending for edge `re = (du, dv)`
    // `bwd_col_sorted[re * m + b]` = `(score, a)` sorted descending for edge `re = (du, dv)`
    let mut fwd_row_sorted: Vec<Vec<(f64, u16)>> = vec![Vec::new(); n_edges * m];
    let mut bwd_col_sorted: Vec<Vec<(f64, u16)>> = vec![Vec::new(); n_edges * m];

    for (orig_e, &(p, q)) in input.edges.iter().enumerate() {
        let dp = inv_order[p];
        let dq = inv_order[q];
        let (du, dv, transposed) = if dp < dq {
            (dp, dq, false)
        } else {
            (dq, dp, true)
        };
        let re = re_edges.len();
        re_edges.push((du, dv));
        fwd_edges[du].push((dv, re));
        bwd_edges[dv].push((du, re));
        for list in all_edges_from_depth.iter_mut().take(du + 1) {
            list.push(re);
        }

        let base = re * mm;
        let mut pairs: Vec<(f64, u16, u16)> = Vec::new();
        for &a in &re_pools[du] {
            for &b in &re_pools[dv] {
                if a == b {
                    continue;
                }
                let s = if !transposed {
                    input.orig_edge_score(orig_e, a, b)
                } else {
                    input.orig_edge_score(orig_e, b, a)
                };
                re_flat[base + a * m + b] = s;
                if s > 0.0 {
                    pairs.push((s, a as u16, b as u16));
                    fwd_row_sorted[re * m + a].push((s, b as u16));
                    bwd_col_sorted[re * m + b].push((s, a as u16));
                }
            }
        }
        pairs.sort_unstable_by(|x, y| y.0.total_cmp(&x.0));
        edge_sorted.push(pairs);

        for a in 0..m {
            fwd_row_sorted[re * m + a].sort_unstable_by(|x, y| y.0.total_cmp(&x.0));
            bwd_col_sorted[re * m + a].sort_unstable_by(|x, y| y.0.total_cmp(&x.0));
        }
    }

    let is_bijection = use_bitmask && n == m && re_pools.iter().all(|p| p.len() == m);

    let re_prob = ReorderedProblem {
        n,
        m,
        mm,
        order: &order,
        re_pools: &re_pools,
        re_pool_mask: &re_pool_mask,
        re_flat: &re_flat,
        fwd_edges: &fwd_edges,
        bwd_edges: &bwd_edges,
        edge_sorted: &edge_sorted,
        fwd_row_sorted: &fwd_row_sorted,
        bwd_col_sorted: &bwd_col_sorted,
        free_edges: &all_edges_from_depth,
        is_bijection,
        level,
        orig: input,
    };

    // ---- Step 1: Fast multi-start Greedy + 2-opt incumbent seeding (< 0.1 ms) ----
    let (seed_score, seed_orig_assign) = if level >= 1 {
        seed_incumbent(&re_prob)
    } else {
        (-1.0, Vec::new())
    };
    let has_seed = !seed_orig_assign.is_empty();
    let incumbent = AtomicU64::new(seed_score.to_bits());
    let stop_flag = AtomicBool::new(false);

    // ---- Step 1b: Root-level GLB certification check (depth = 0) ----
    let n_edges_f = (n_edges.max(1)) as f64;
    let root_ub = {
        let root_ctx = BnbCtx {
            prob: &re_prob,
            incumbent: &incumbent,
            stop_flag: &stop_flag,
            deadline,
            assigned: vec![usize::MAX; n],
            used_mask: 0u64,
            used_vec: if use_bitmask {
                Vec::new()
            } else {
                vec![false; m]
            },
            contrib: vec![0.0f64; n * m],
            best_score: seed_score,
            best_orig_assign: Vec::new(),
            unexplored_ub: f64::NEG_INFINITY,
            aborted: false,
            nodes: 0,
            leaves: 0,
        };
        let cheap = root_ctx.cheap_upper_bound(0, 0.0);
        let glb = root_ctx
            .glb_lap_with_rc(0, 0.0)
            .map_or(f64::INFINITY, |(u, _, _, _)| u);
        cheap.min(glb).max(seed_score)
    };

    if has_seed && root_ub <= seed_score + TIE_EPS {
        return BnbResult {
            assign: seed_orig_assign,
            ub_total: seed_score,
            exact: true,
            stats: SearchStats {
                nodes: 1,
                leaves: 0,
                tasks: 0,
            },
        };
    }
    if opts.certify_capri
        && has_seed
        && capri_class(seed_score / n_edges_f) == capri_class(root_ub / n_edges_f)
    {
        return BnbResult {
            assign: seed_orig_assign,
            ub_total: root_ub,
            exact: false,
            stats: SearchStats {
                nodes: 1,
                leaves: 0,
                tasks: 0,
            },
        };
    }

    // ---- Step 2: Generate top-level prefix tasks for Rayon parallelism ----
    let target = (rayon::current_num_threads() * 24).max(1);
    let mut split_depth = 0usize;
    let mut prefixes: Vec<(Vec<usize>, f64)> = vec![(Vec::new(), 0.0)];
    while split_depth < n && prefixes.len() < target {
        let mut next = Vec::with_capacity(prefixes.len() * re_pools[split_depth].len());
        for (pref, partial) in &prefixes {
            let mut cands: Vec<(f64, usize)> = Vec::with_capacity(re_pools[split_depth].len());
            for &v in &re_pools[split_depth] {
                if pref.contains(&v) {
                    continue;
                }
                let mut d = 0.0f64;
                for (prev_d, &prev_v) in pref.iter().enumerate() {
                    for &(dv, re) in &fwd_edges[prev_d] {
                        if dv == split_depth {
                            d += re_flat[re * mm + prev_v * m + v];
                        }
                    }
                }
                cands.push((d, v));
            }
            cands.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));
            for (d, v) in cands {
                let mut np = Vec::with_capacity(split_depth + 1);
                np.extend_from_slice(pref);
                np.push(v);
                next.push((np, partial + d));
            }
        }
        prefixes = next;
        split_depth += 1;
    }

    // ---- Step 2b: When `certify_capri` is enabled, check shallow prefix UB before full DFS ----
    if opts.certify_capri && has_seed && split_depth > 0 {
        let shallow_ub: f64 = prefixes
            .par_iter()
            .map(|(pref, partial)| {
                let mut ctx = BnbCtx {
                    prob: &re_prob,
                    incumbent: &incumbent,
                    stop_flag: &stop_flag,
                    deadline,
                    assigned: vec![usize::MAX; n],
                    used_mask: 0u64,
                    used_vec: if use_bitmask {
                        Vec::new()
                    } else {
                        vec![false; m]
                    },
                    contrib: vec![0.0f64; n * m],
                    best_score: seed_score,
                    best_orig_assign: Vec::new(),
                    unexplored_ub: f64::NEG_INFINITY,
                    aborted: false,
                    nodes: 0,
                    leaves: 0,
                };
                for (d, &v) in pref.iter().enumerate() {
                    ctx.assigned[d] = v;
                    ctx.mark_used(v);
                    ctx.apply_forward(d, v, 1.0);
                }
                let cheap = ctx.cheap_upper_bound(split_depth, *partial);
                if cheap < seed_score - TIE_EPS {
                    return cheap;
                }
                let glb = ctx
                    .glb_lap_with_rc(split_depth, *partial)
                    .map_or(f64::INFINITY, |(u, _, _, _)| u);
                cheap.min(glb)
            })
            .reduce(|| f64::NEG_INFINITY, f64::max)
            .max(seed_score);

        if shallow_ub <= seed_score + TIE_EPS {
            return BnbResult {
                assign: seed_orig_assign,
                ub_total: seed_score,
                exact: true,
                stats: SearchStats {
                    nodes: prefixes.len() as u64,
                    leaves: 0,
                    tasks: prefixes.len(),
                },
            };
        }
        if capri_class(seed_score / n_edges_f) == capri_class(shallow_ub / n_edges_f) {
            return BnbResult {
                assign: seed_orig_assign,
                ub_total: shallow_ub,
                exact: false,
                stats: SearchStats {
                    nodes: prefixes.len() as u64,
                    leaves: 0,
                    tasks: prefixes.len(),
                },
            };
        }
    }

    // ---- Step 3: Parallel Branch-and-Bound DFS ----
    type TaskRes = (Option<(f64, Vec<usize>)>, f64, bool, u64, u64);
    let results: Vec<TaskRes> = prefixes
        .par_iter()
        .map(|(pref, partial)| {
            let mut ctx = BnbCtx {
                prob: &re_prob,
                incumbent: &incumbent,
                stop_flag: &stop_flag,
                deadline,
                assigned: vec![usize::MAX; n],
                used_mask: 0u64,
                used_vec: if use_bitmask {
                    Vec::new()
                } else {
                    vec![false; m]
                },
                contrib: vec![0.0f64; n * m],
                best_score: seed_score - TIE_EPS,
                best_orig_assign: Vec::new(),
                unexplored_ub: f64::NEG_INFINITY,
                aborted: false,
                nodes: 0,
                leaves: 0,
            };

            for (d, &v) in pref.iter().enumerate() {
                ctx.assigned[d] = v;
                ctx.mark_used(v);
                ctx.apply_forward(d, v, 1.0);
            }

            if ctx.stop_flag.load(Ordering::Relaxed)
                || ctx.deadline.is_some_and(|dl| Instant::now() >= dl)
            {
                ctx.stop_flag.store(true, Ordering::Relaxed);
                ctx.aborted = true;
                let cheap = ctx.cheap_upper_bound(split_depth, *partial);
                let glb = ctx
                    .glb_lap_with_rc(split_depth, *partial)
                    .map_or(f64::INFINITY, |(u, _, _, _)| u);
                ctx.unexplored_ub = cheap.min(glb);
            } else {
                ctx.dfs(split_depth, *partial);
            }

            let found = (!ctx.best_orig_assign.is_empty())
                .then_some((ctx.best_score, ctx.best_orig_assign));
            (found, ctx.unexplored_ub, ctx.aborted, ctx.nodes, ctx.leaves)
        })
        .collect();

    let mut stats = SearchStats {
        tasks: prefixes.len(),
        ..Default::default()
    };
    let mut best_score = seed_score;
    let mut best_assign = seed_orig_assign;
    let mut any_aborted = false;
    let mut max_unexplored_ub = f64::NEG_INFINITY;

    for (found, unexp_ub, aborted, nodes, leaves) in results {
        stats.nodes += nodes;
        stats.leaves += leaves;
        if aborted {
            any_aborted = true;
            if unexp_ub > max_unexplored_ub {
                max_unexplored_ub = unexp_ub;
            }
        }
        if let Some((s, a)) = found {
            if s > best_score + 1e-12 || ((s - best_score).abs() <= 1e-12 && a < best_assign) {
                best_score = s;
                best_assign = a;
            }
        }
    }

    let (ub_total, exact) = if !any_aborted {
        (best_score, true)
    } else {
        let ub = max_unexplored_ub.min(root_ub).max(best_score);
        (ub, ub <= best_score + TIE_EPS)
    };

    BnbResult {
        assign: best_assign,
        ub_total,
        exact,
        stats,
    }
}

fn compute_variable_order(input: &BnbInput<'_>) -> Vec<usize> {
    let n = input.n_slots;
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for &(p, q) in input.edges {
        adj[p].push(q);
        adj[q].push(p);
    }

    let mut order = Vec::with_capacity(n);
    let mut placed = vec![false; n];
    let mut back_deg = vec![0usize; n];

    for i in 0..n {
        if input.pools[i].len() == 1 {
            placed[i] = true;
            order.push(i);
            for &nb in &adj[i] {
                back_deg[nb] += 1;
            }
        }
    }

    while order.len() < n {
        let next = (0..n)
            .filter(|&i| !placed[i])
            .max_by_key(|&i| {
                let bdeg = back_deg[i];
                let tdeg = adj[i].len();
                let neg_pool = usize::MAX - input.pools[i].len();
                let neg_idx = usize::MAX - i;
                (bdeg, tdeg, neg_pool, neg_idx)
            })
            .unwrap();
        placed[next] = true;
        order.push(next);
        for &nb in &adj[next] {
            back_deg[nb] += 1;
        }
    }

    order
}

struct ReorderedProblem<'a> {
    n: usize,
    m: usize,
    mm: usize,
    order: &'a [usize],
    re_pools: &'a [Vec<usize>],
    re_pool_mask: &'a [u64],
    re_flat: &'a [f64],
    fwd_edges: &'a [Vec<(usize, usize)>],
    bwd_edges: &'a [Vec<(usize, usize)>],
    edge_sorted: &'a [Vec<(f64, u16, u16)>],
    fwd_row_sorted: &'a [Vec<(f64, u16)>],
    bwd_col_sorted: &'a [Vec<(f64, u16)>],
    free_edges: &'a [Vec<usize>],
    is_bijection: bool,
    level: u8,
    orig: &'a BnbInput<'a>,
}

fn seed_incumbent(prob: &ReorderedProblem<'_>) -> (f64, Vec<usize>) {
    let n = prob.n;
    let m = prob.m;
    let mut best_score = -1.0f64;
    let mut best_orig = Vec::new();

    if n == 0 {
        return (0.0, Vec::new());
    }

    let starts = prob.re_pools[0].len().min(16);
    let mut assigned = vec![usize::MAX; n];
    let mut used = vec![false; m];
    let mut orig_assign = vec![0usize; n];

    for &start_v in prob.re_pools[0].iter().take(starts) {
        assigned.fill(usize::MAX);
        used.fill(false);

        assigned[0] = start_v;
        used[start_v] = true;

        let mut ok = true;
        for d in 1..n {
            let mut best_v = usize::MAX;
            let mut best_delta = -1.0f64;
            for &v in &prob.re_pools[d] {
                if used[v] {
                    continue;
                }
                let mut delta = 0.0f64;
                for (prev_d, &prev_v) in assigned.iter().enumerate().take(d) {
                    for &(dv, re) in &prob.fwd_edges[prev_d] {
                        if dv == d {
                            delta += prob.re_flat[re * prob.mm + prev_v * m + v];
                        }
                    }
                }
                if delta > best_delta {
                    best_delta = delta;
                    best_v = v;
                }
            }
            if best_v == usize::MAX {
                ok = false;
                break;
            }
            assigned[d] = best_v;
            used[best_v] = true;
        }

        if !ok {
            continue;
        }

        for (d, &v) in assigned.iter().enumerate() {
            orig_assign[prob.order[d]] = v;
        }

        let mut cur_score = prob.orig.python_order_sum(&orig_assign);
        loop {
            let mut improved = false;
            for i in 0..n {
                for j in (i + 1)..n {
                    let vi = orig_assign[i];
                    let vj = orig_assign[j];
                    if prob.orig.pools[i].contains(&vj) && prob.orig.pools[j].contains(&vi) {
                        orig_assign.swap(i, j);
                        let ns = prob.orig.python_order_sum(&orig_assign);
                        if ns > cur_score + 1e-12 {
                            cur_score = ns;
                            improved = true;
                        } else {
                            orig_assign.swap(i, j);
                        }
                    }
                }
            }
            if !improved {
                break;
            }
        }

        if cur_score > best_score {
            best_score = cur_score;
            best_orig = orig_assign.clone();
        }
    }

    (best_score, best_orig)
}

/// Result of stack-array Hungarian LAP: optimal max weight plus exact reduced-cost penalties
/// `row0_rc[j] >= 0.0` for matching row `0` to column `j`.
/// Any assignment with `row 0 -> col j` has objective `<= total - row0_rc[j]`.
struct LapResult {
    total: f64,
    row0_rc: [f64; MAX_LAP_DIM],
}

/// Zero-allocation stack-array Hungarian algorithm for maximizing sum of weights in an `r x c`
/// matrix (`1 <= r <= c <= MAX_LAP_DIM`), stored row-major in `w[i * c + j]`.
#[inline]
fn hungarian_max_with_rc(r: usize, c: usize, w: &[f64]) -> LapResult {
    debug_assert!(r >= 1 && r <= c && c <= MAX_LAP_DIM);

    let mut max_w = f64::NEG_INFINITY;
    for &val in &w[..r * c] {
        if val > max_w {
            max_w = val;
        }
    }
    if !max_w.is_finite() {
        return LapResult {
            total: f64::NEG_INFINITY,
            row0_rc: [0.0; MAX_LAP_DIM],
        };
    }

    // 1-indexed arrays for classic Kuhn-Munkres / Jonker-Volgenant shortest augmenting path
    let mut u = [0.0f64; MAX_LAP_DIM + 1];
    let mut v = [0.0f64; MAX_LAP_DIM + 1];
    let mut p = [0usize; MAX_LAP_DIM + 1];
    let mut way = [0usize; MAX_LAP_DIM + 1];

    for i in 1..=r {
        p[0] = i;
        let mut j0 = 0usize;
        let mut minv = [f64::INFINITY; MAX_LAP_DIM + 1];
        let mut used = [false; MAX_LAP_DIM + 1];

        loop {
            used[j0] = true;
            let i0 = p[j0];
            let row_off = (i0 - 1) * c;
            let mut delta = f64::INFINITY;
            let mut j1 = 0usize;

            for j in 1..=c {
                if !used[j] {
                    let cost = max_w - w[row_off + (j - 1)];
                    let cur = cost - u[i0] - v[j];
                    if cur < minv[j] {
                        minv[j] = cur;
                        way[j] = j0;
                    }
                    if minv[j] < delta {
                        delta = minv[j];
                        j1 = j;
                    }
                }
            }

            for j in 0..=c {
                if used[j] {
                    u[p[j]] += delta;
                    v[j] -= delta;
                } else {
                    minv[j] -= delta;
                }
            }

            j0 = j1;
            if p[j0] == 0 {
                break;
            }
        }

        loop {
            let j1 = way[j0];
            p[j0] = p[j1];
            j0 = j1;
            if j0 == 0 {
                break;
            }
        }
    }

    let mut total = 0.0f64;
    for j in 1..=c {
        let row = p[j];
        if row != 0 {
            total += w[(row - 1) * c + (j - 1)];
        }
    }

    // Reduced costs for row 0 (1-indexed row 1): rc[j] = (max_w - w[0][j]) - u[1] - v[j+1] >= 0
    let mut row0_rc = [0.0f64; MAX_LAP_DIM];
    let u1 = u[1];
    for j in 0..c {
        let rc = (max_w - w[j]) - u1 - v[j + 1];
        row0_rc[j] = if rc > 0.0 { rc } else { 0.0 };
    }

    LapResult { total, row0_rc }
}

#[inline]
pub(crate) fn hungarian_max(r: usize, c: usize, w: &[f64]) -> f64 {
    hungarian_max_with_rc(r, c, w).total
}

struct BnbCtx<'a> {
    prob: &'a ReorderedProblem<'a>,
    incumbent: &'a AtomicU64,
    stop_flag: &'a AtomicBool,
    deadline: Option<Instant>,
    assigned: Vec<usize>,
    used_mask: u64,
    used_vec: Vec<bool>,
    contrib: Vec<f64>,
    best_score: f64,
    best_orig_assign: Vec<usize>,
    unexplored_ub: f64,
    aborted: bool,
    nodes: u64,
    leaves: u64,
}

impl BnbCtx<'_> {
    #[inline]
    fn is_used(&self, v: usize) -> bool {
        if self.used_vec.is_empty() {
            (self.used_mask >> v) & 1 != 0
        } else {
            self.used_vec[v]
        }
    }

    #[inline]
    fn mark_used(&mut self, v: usize) {
        if self.used_vec.is_empty() {
            self.used_mask |= 1u64 << v;
        } else {
            self.used_vec[v] = true;
        }
    }

    #[inline]
    fn unmark_used(&mut self, v: usize) {
        if self.used_vec.is_empty() {
            self.used_mask &= !(1u64 << v);
        } else {
            self.used_vec[v] = false;
        }
    }

    #[inline]
    fn apply_forward(&mut self, depth: usize, v: usize, sign: f64) {
        let m = self.prob.m;
        let mm = self.prob.mm;
        for &(dv, re) in &self.prob.fwd_edges[depth] {
            let row = &self.prob.re_flat[re * mm + v * m..re * mm + (v + 1) * m];
            let dst = &mut self.contrib[dv * m..(dv + 1) * m];
            if sign > 0.0 {
                for b in 0..m {
                    dst[b] += row[b];
                }
            } else {
                for b in 0..m {
                    dst[b] -= row[b];
                }
            }
        }
    }

    /// Stage 1 cheap exact upper bound (~50 ns).
    #[inline]
    fn cheap_upper_bound(&self, depth: usize, partial: f64) -> f64 {
        let prob = self.prob;
        let n = prob.n;
        let m = prob.m;
        let use_mask = self.used_vec.is_empty();

        let mut row_ub = 0.0f64;
        if use_mask {
            let avail_global = !self.used_mask;
            for q in depth..n {
                let mut mask = prob.re_pool_mask[q] & avail_global;
                let row = &self.contrib[q * m..(q + 1) * m];
                let mut best = 0.0f64;
                while mask != 0 {
                    let b = mask.trailing_zeros() as usize;
                    mask &= mask - 1;
                    let c = row[b];
                    if c > best {
                        best = c;
                    }
                }
                row_ub += best;
            }

            if prob.is_bijection {
                let mut col_ub = 0.0f64;
                let full_mask = if m == 64 { u64::MAX } else { (1u64 << m) - 1 };
                let mut avail = (!self.used_mask) & full_mask;
                while avail != 0 {
                    let b = avail.trailing_zeros() as usize;
                    avail &= avail - 1;
                    let mut best = 0.0f64;
                    for q in depth..n {
                        let c = self.contrib[q * m + b];
                        if c > best {
                            best = c;
                        }
                    }
                    col_ub += best;
                }
                if col_ub < row_ub {
                    row_ub = col_ub;
                }
            }
        } else {
            for q in depth..n {
                let row = &self.contrib[q * m..(q + 1) * m];
                let mut best = 0.0f64;
                for &b in &prob.re_pools[q] {
                    if !self.used_vec[b] {
                        let c = row[b];
                        if c > best {
                            best = c;
                        }
                    }
                }
                row_ub += best;
            }
        }

        let mut free_ub = 0.0f64;
        if use_mask {
            let used = self.used_mask;
            for &re in &prob.free_edges[depth] {
                for &(s, a, b) in &prob.edge_sorted[re] {
                    if ((used >> a) | (used >> b)) & 1 == 0 {
                        free_ub += s;
                        break;
                    }
                }
            }
        } else {
            for &re in &prob.free_edges[depth] {
                for &(s, a, b) in &prob.edge_sorted[re] {
                    if !self.used_vec[a as usize] && !self.used_vec[b as usize] {
                        free_ub += s;
                        break;
                    }
                }
            }
        }

        partial + row_ub + free_ub
    }

    /// Stage 2 Gilmore–Lawler Bound (GLB) via zero-allocation stack Hungarian LAP.
    /// Enforces the 1-to-1 bijection constraint jointly over all crossing AND collision-free
    /// half-split free edges, and returns `Some((glb_ub, c, avail_vals, row0_rc))` so the caller
    /// can perform exact Reduced-Cost Child Pruning and LAP-guided value ordering at zero extra cost.
    #[inline]
    fn glb_lap_with_rc(
        &self,
        depth: usize,
        partial: f64,
    ) -> Option<(f64, usize, [usize; MAX_LAP_DIM], [f64; MAX_LAP_DIM])> {
        let prob = self.prob;
        let n = prob.n;
        let m = prob.m;
        let r = n - depth;

        if prob.level < 2
            || !self.used_vec.is_empty()
            || m > MAX_LAP_DIM
            || !(3..=MAX_LAP_DIM).contains(&r)
        {
            return None;
        }

        // Collect unused model chains into stack array `avail_vals[0..c]`
        let full_mask = if m == 64 { u64::MAX } else { (1u64 << m) - 1 };
        let mut avail_mask = (!self.used_mask) & full_mask;
        let mut avail_vals = [0usize; MAX_LAP_DIM];
        let mut c = 0usize;
        while avail_mask != 0 {
            let b = avail_mask.trailing_zeros() as usize;
            avail_mask &= avail_mask - 1;
            avail_vals[c] = b;
            c += 1;
        }
        if c < r {
            return Some((f64::NEG_INFINITY, 0, avail_vals, [0.0; MAX_LAP_DIM]));
        }

        let used = self.used_mask;
        let mm = prob.mm;
        let mut w = [0.0f64; MAX_LAP_DIM * MAX_LAP_DIM];

        for i in 0..r {
            let q = depth + i;
            let pool_mask = prob.re_pool_mask[q];
            let contrib_row = &self.contrib[q * m..(q + 1) * m];
            let row_off = i * c;

            // Collect free incident edges `(re, is_fwd)` for slot `q` once per row
            let mut inc_edges = [(0usize, true); MAX_LAP_DIM];
            let mut deg_free = 0usize;
            for &(_dv, re) in &prob.fwd_edges[q] {
                inc_edges[deg_free] = (re, true);
                deg_free += 1;
            }
            for &(du, re) in &prob.bwd_edges[q] {
                if du >= depth {
                    inc_edges[deg_free] = (re, false);
                    deg_free += 1;
                }
            }

            for (j, &b) in avail_vals.iter().enumerate().take(c) {
                if (pool_mask >> b) & 1 == 0 {
                    w[row_off + j] = -1e9;
                    continue;
                }

                let mut val = contrib_row[b];

                if deg_free > 0 {
                    // Fast independent max + collision check via u64 bitmask
                    let mut q_free = 0.0f64;
                    let mut seen_other = 0u64;
                    let mut has_collision = false;

                    for &(re, is_fwd) in &inc_edges[..deg_free] {
                        let list = if is_fwd {
                            &prob.fwd_row_sorted[re * m + b]
                        } else {
                            &prob.bwd_col_sorted[re * m + b]
                        };
                        for &(s, other) in list {
                            if (used >> other) & 1 == 0 && other as usize != b {
                                q_free += s;
                                let bit = 1u64 << other;
                                if (seen_other & bit) != 0 {
                                    has_collision = true;
                                }
                                seen_other |= bit;
                                break;
                            }
                        }
                    }

                    // If two or more free neighbors of `q` collided on the same unused model chain,
                    // solve the exact tiny `deg_free x (c - 1)` inner LAP to eliminate the collision!
                    if has_collision && deg_free < c && prob.level >= 3 {
                        let ic = c - 1;
                        let mut iw = [0.0f64; MAX_LAP_DIM * MAX_LAP_DIM];
                        for (ei, &(re, is_fwd)) in inc_edges[..deg_free].iter().enumerate() {
                            let irow = ei * ic;
                            let base = re * mm;
                            let mut col_idx = 0usize;
                            for &other in &avail_vals[..c] {
                                if other == b {
                                    continue;
                                }
                                let s = if is_fwd {
                                    prob.re_flat[base + b * m + other]
                                } else {
                                    prob.re_flat[base + other * m + b]
                                };
                                iw[irow + col_idx] = s;
                                col_idx += 1;
                            }
                        }
                        q_free = hungarian_max(deg_free, ic, &iw);
                    }

                    val += 0.5 * q_free;
                }

                w[row_off + j] = val;
            }
        }

        let lap = hungarian_max_with_rc(r, c, &w);
        Some((partial + lap.total, c, avail_vals, lap.row0_rc))
    }

    fn dfs(&mut self, depth: usize, partial: f64) {
        self.nodes += 1;
        let prob = self.prob;
        let n = prob.n;

        if depth == n {
            self.leaves += 1;
            let inc = f64::from_bits(self.incumbent.load(Ordering::Relaxed)).max(self.best_score);
            if partial > inc - TIE_EPS {
                let mut orig_assign = vec![0usize; n];
                for (d, &v) in self.assigned.iter().enumerate() {
                    orig_assign[prob.order[d]] = v;
                }
                let exact = prob.orig.python_order_sum(&orig_assign);
                if exact > self.best_score + 1e-12
                    || ((exact - self.best_score).abs() <= 1e-12
                        && (self.best_orig_assign.is_empty()
                            || orig_assign < self.best_orig_assign))
                {
                    self.best_score = exact;
                    self.best_orig_assign = orig_assign;
                    atomic_max_f64(self.incumbent, exact);
                }
            }
            return;
        }

        let inc = f64::from_bits(self.incumbent.load(Ordering::Relaxed)).max(self.best_score);
        // Stage 1: cheap bound (~50 ns)
        let cheap_ub = self.cheap_upper_bound(depth, partial);
        if cheap_ub < inc - TIE_EPS {
            return;
        }

        // Check time budget periodically (every 256 nodes)
        if self.deadline.is_some()
            && (self.aborted
                || ((self.nodes & 255) == 0
                    && (self.stop_flag.load(Ordering::Relaxed)
                        || self.deadline.is_some_and(|dl| Instant::now() >= dl))))
        {
            self.stop_flag.store(true, Ordering::Relaxed);
            self.aborted = true;
            if cheap_ub > self.unexplored_ub {
                self.unexplored_ub = cheap_ub;
            }
            return;
        }

        // Stage 2: Gilmore–Lawler Bound (Hungarian LAP) + Reduced-Cost Child Pruning
        let m = prob.m;
        if let Some((lap_ub, c, avail_vals, row0_rc)) = self.glb_lap_with_rc(depth, partial) {
            let tight_ub = cheap_ub.min(lap_ub);
            if tight_ub < inc - TIE_EPS {
                return;
            }

            let pool_mask = prob.re_pool_mask[depth];
            let contrib_row = &self.contrib[depth * m..(depth + 1) * m];
            let mut cands = [(0.0f64, 0.0f64, 0usize); MAX_LAP_DIM];
            let mut n_cands = 0usize;
            for j in 0..c {
                let v = avail_vals[j];
                if (pool_mask >> v) & 1 == 0 {
                    continue;
                }
                let rc = if prob.level >= 4 { row0_rc[j] } else { 0.0 };
                if lap_ub - rc < inc - TIE_EPS {
                    continue;
                }
                cands[n_cands] = (rc, contrib_row[v], v);
                n_cands += 1;
            }
            for i in 1..n_cands {
                let key = cands[i];
                let mut k = i;
                while k > 0
                    && (cands[k - 1].0 > key.0 + 1e-12
                        || ((cands[k - 1].0 - key.0).abs() <= 1e-12 && cands[k - 1].1 < key.1))
                {
                    cands[k] = cands[k - 1];
                    k -= 1;
                }
                cands[k] = key;
            }

            for &(rc, delta, v) in &cands[..n_cands] {
                let cur_inc =
                    f64::from_bits(self.incumbent.load(Ordering::Relaxed)).max(self.best_score);
                let child_ub = (lap_ub - rc).min(tight_ub);
                if child_ub < cur_inc - TIE_EPS {
                    break;
                }
                if self.aborted {
                    if child_ub > self.unexplored_ub {
                        self.unexplored_ub = child_ub;
                    }
                    continue;
                }
                self.mark_used(v);
                self.assigned[depth] = v;
                self.apply_forward(depth, v, 1.0);
                self.dfs(depth + 1, partial + delta);
                self.apply_forward(depth, v, -1.0);
                self.unmark_used(v);
            }
            self.assigned[depth] = usize::MAX;
            return;
        }

        if depth + 1 == n {
            let row = &self.contrib[depth * m..(depth + 1) * m];
            let mut best_v = usize::MAX;
            let mut best_d = -1.0f64;
            for &v in &prob.re_pools[depth] {
                if !self.is_used(v) && row[v] > best_d {
                    best_d = row[v];
                    best_v = v;
                }
            }
            if best_v != usize::MAX {
                self.assigned[depth] = best_v;
                self.dfs(n, partial + best_d);
                self.assigned[depth] = usize::MAX;
            }
            return;
        }

        if m <= 64 {
            let mut cands = [(0.0f64, 0usize); 64];
            let mut n_cands = 0usize;
            let row = &self.contrib[depth * m..(depth + 1) * m];
            let mut mask = prob.re_pool_mask[depth] & !self.used_mask;
            while mask != 0 {
                let v = mask.trailing_zeros() as usize;
                mask &= mask - 1;
                cands[n_cands] = (row[v], v);
                n_cands += 1;
            }
            for i in 1..n_cands {
                let key = cands[i];
                let mut j = i;
                while j > 0 && cands[j - 1].0 < key.0 {
                    cands[j] = cands[j - 1];
                    j -= 1;
                }
                cands[j] = key;
            }

            for &(delta, v) in &cands[..n_cands] {
                self.mark_used(v);
                self.assigned[depth] = v;
                self.apply_forward(depth, v, 1.0);
                self.dfs(depth + 1, partial + delta);
                self.apply_forward(depth, v, -1.0);
                self.unmark_used(v);
            }
            self.assigned[depth] = usize::MAX;
        } else {
            let mut cands: Vec<(f64, usize)> = prob.re_pools[depth]
                .iter()
                .copied()
                .filter(|&v| !self.is_used(v))
                .map(|v| (self.contrib[depth * m + v], v))
                .collect();
            cands.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));
            for (delta, v) in cands {
                self.mark_used(v);
                self.assigned[depth] = v;
                self.apply_forward(depth, v, 1.0);
                self.dfs(depth + 1, partial + delta);
                self.apply_forward(depth, v, -1.0);
                self.unmark_used(v);
            }
            self.assigned[depth] = usize::MAX;
        }
    }
}

#[inline]
fn atomic_max_f64(a: &AtomicU64, v: f64) {
    let mut cur = a.load(Ordering::Relaxed);
    loop {
        if f64::from_bits(cur) >= v {
            return;
        }
        match a.compare_exchange_weak(cur, v.to_bits(), Ordering::Relaxed, Ordering::Relaxed) {
            Ok(_) => return,
            Err(x) => cur = x,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn brute_lap(r: usize, c: usize, w: &[f64]) -> f64 {
        fn rec(r: usize, c: usize, w: &[f64], row: usize, used: &mut [bool], acc: f64, best: &mut f64) {
            if row == r {
                if acc > *best {
                    *best = acc;
                }
                return;
            }
            for col in 0..c {
                if !used[col] {
                    used[col] = true;
                    rec(r, c, w, row + 1, used, acc + w[row * c + col], best);
                    used[col] = false;
                }
            }
        }
        let mut best = f64::NEG_INFINITY;
        let mut used = vec![false; c];
        rec(r, c, w, 0, &mut used, 0.0, &mut best);
        best
    }

    #[test]
    fn test_hungarian_max_exact_square_and_rect() {
        let mut seed: u64 = 987654321;
        let mut rnd = move || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 33) % 1000) as f64 / 100.0
        };
        for (r, c) in [(4, 4), (5, 5), (4, 6), (6, 6)] {
            let mut w = vec![0.0; r * c];
            for v in &mut w {
                *v = rnd();
            }
            let got = hungarian_max(r, c, &w);
            let exp = brute_lap(r, c, &w);
            assert!(
                (got - exp).abs() < 1e-9,
                "hungarian({r}x{c}): got {got}, expected {exp}"
            );
        }
    }
}
