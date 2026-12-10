/// Exact affine-gap global alignment (Gotoh) matching BioPython's `Align.PairwiseAligner`
/// configured in DockQ v2:
/// - `match_score = 5.0`
/// - `mismatch_score = 0.0`
/// - `open_gap_score = -4.0` (internal and end gaps)
/// - `extend_gap_score = -0.5` (internal and end gaps)
///
/// All scores are scaled by 2 to exact `i64` integers to eliminate floating-point drift.
const MATCH_SCORE: i64 = 10;
const MISMATCH_SCORE: i64 = 0;
const GAP_OPEN: i64 = -8;
const GAP_EXTEND: i64 = -1;
const NEG_INF: i64 = i64::MIN / 4;

const STATE_M: u8 = 0;
const STATE_IX: u8 = 1; // gap in B (advance i in A)
const STATE_IY: u8 = 2; // gap in A (advance j in B)

#[derive(Debug, Clone)]
pub struct AlignmentResult {
    /// Indices into `seq_a` for exact matches (`|` in DockQ)
    pub matched_a: Vec<usize>,
    /// Indices into `seq_b` for exact matches (`|` in DockQ)
    pub matched_b: Vec<usize>,
    /// Count of aligned non-gap mismatches (`.` in DockQ)
    pub n_mismatches: usize,
    /// Alignment score (unscaled)
    pub score: f64,
}

/// Performs global affine-gap alignment of `seq_a` (model) against `seq_b` (native).
pub fn align_global<T: Eq>(seq_a: &[T], seq_b: &[T]) -> AlignmentResult {
    let n = seq_a.len();
    let m = seq_b.len();

    // Fast path: identical sequences
    if n == m && seq_a == seq_b {
        let idx: Vec<usize> = (0..n).collect();
        return AlignmentResult {
            matched_a: idx.clone(),
            matched_b: idx,
            n_mismatches: 0,
            score: (n as i64 * MATCH_SCORE) as f64 / 2.0,
        };
    }

    if n == 0 || m == 0 {
        let len = n.max(m) as i64;
        let score = if len == 0 {
            0
        } else {
            GAP_OPEN + (len - 1) * GAP_EXTEND
        };
        return AlignmentResult {
            matched_a: Vec::new(),
            matched_b: Vec::new(),
            n_mismatches: 0,
            score: score as f64 / 2.0,
        };
    }

    let stride = m + 1;
    // Pack traceback predecessors into 1 byte per cell:
    // bits 0..2: predecessor state for M
    // bits 2..4: predecessor state for Ix
    // bits 4..6: predecessor state for Iy
    let mut tb = vec![0u8; (n + 1) * stride];

    let mut prev_m = vec![NEG_INF; stride];
    let mut prev_ix = vec![NEG_INF; stride];
    let mut prev_iy = vec![NEG_INF; stride];

    let mut curr_m = vec![NEG_INF; stride];
    let mut curr_ix = vec![NEG_INF; stride];
    let mut curr_iy = vec![NEG_INF; stride];

    // Row 0 initialization
    prev_m[0] = 0;
    for j in 1..=m {
        prev_iy[j] = GAP_OPEN + (j as i64 - 1) * GAP_EXTEND;
        // Predecessor of Iy[0, j] is M at j=1, Iy at j>1
        let pred_iy = if j == 1 { STATE_M } else { STATE_IY };
        tb[j] = pred_iy << 4;
    }

    for i in 1..=n {
        let row_off = i * stride;

        curr_m[0] = NEG_INF;
        curr_ix[0] = GAP_OPEN + (i as i64 - 1) * GAP_EXTEND;
        curr_iy[0] = NEG_INF;
        let pred_ix0 = if i == 1 { STATE_M } else { STATE_IX };
        tb[row_off] = pred_ix0 << 2;

        let ai = &seq_a[i - 1];

        for j in 1..=m {
            let sub = if *ai == seq_b[j - 1] {
                MATCH_SCORE
            } else {
                MISMATCH_SCORE
            };

            // M[i, j]: max(M[i-1, j-1], Ix[i-1, j-1], Iy[i-1, j-1]) + sub
            let mut best_m = prev_m[j - 1];
            let mut pred_m = STATE_M;
            if prev_ix[j - 1] > best_m {
                best_m = prev_ix[j - 1];
                pred_m = STATE_IX;
            }
            if prev_iy[j - 1] > best_m {
                best_m = prev_iy[j - 1];
                pred_m = STATE_IY;
            }
            curr_m[j] = best_m + sub;

            // Ix[i, j]: gap in B (from i-1, j)
            let from_m_x = prev_m[j] + GAP_OPEN;
            let from_ix_x = prev_ix[j] + GAP_EXTEND;
            let from_iy_x = prev_iy[j] + GAP_OPEN;
            let mut best_ix = from_m_x;
            let mut pred_ix = STATE_M;
            if from_ix_x > best_ix {
                best_ix = from_ix_x;
                pred_ix = STATE_IX;
            }
            if from_iy_x > best_ix {
                best_ix = from_iy_x;
                pred_ix = STATE_IY;
            }
            curr_ix[j] = best_ix;

            // Iy[i, j]: gap in A (from i, j-1)
            let from_m_y = curr_m[j - 1] + GAP_OPEN;
            let from_iy_y = curr_iy[j - 1] + GAP_EXTEND;
            let from_ix_y = curr_ix[j - 1] + GAP_OPEN;
            let mut best_iy = from_m_y;
            let mut pred_iy = STATE_M;
            if from_iy_y > best_iy {
                best_iy = from_iy_y;
                pred_iy = STATE_IY;
            }
            if from_ix_y > best_iy {
                best_iy = from_ix_y;
                pred_iy = STATE_IX;
            }
            curr_iy[j] = best_iy;

            tb[row_off + j] = pred_m | (pred_ix << 2) | (pred_iy << 4);
        }

        std::mem::swap(&mut prev_m, &mut curr_m);
        std::mem::swap(&mut prev_ix, &mut curr_ix);
        std::mem::swap(&mut prev_iy, &mut curr_iy);
    }

    // Choose best final state at (n, m)
    let mut best_score = prev_m[m];
    let mut state = STATE_M;
    if prev_ix[m] > best_score {
        best_score = prev_ix[m];
        state = STATE_IX;
    }
    if prev_iy[m] > best_score {
        best_score = prev_iy[m];
        state = STATE_IY;
    }

    // Traceback
    let mut matched_a = Vec::with_capacity(n.min(m));
    let mut matched_b = Vec::with_capacity(n.min(m));
    let mut n_mismatches = 0usize;

    let mut i = n;
    let mut j = m;
    while i > 0 || j > 0 {
        let bits = tb[i * stride + j];
        match state {
            STATE_M => {
                let pred = bits & 0b11;
                i -= 1;
                j -= 1;
                if seq_a[i] == seq_b[j] {
                    matched_a.push(i);
                    matched_b.push(j);
                } else {
                    n_mismatches += 1;
                }
                state = pred;
            }
            STATE_IX => {
                let pred = (bits >> 2) & 0b11;
                i -= 1;
                state = pred;
            }
            STATE_IY => {
                let pred = (bits >> 4) & 0b11;
                j -= 1;
                state = pred;
            }
            _ => unreachable!(),
        }
    }

    matched_a.reverse();
    matched_b.reverse();

    AlignmentResult {
        matched_a,
        matched_b,
        n_mismatches,
        score: best_score as f64 / 2.0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_align_scores_match_biopython() {
        let r1 = align_global(b"ACDE", b"AE");
        assert!((r1.score - 5.5).abs() < 1e-9);
        assert_eq!(r1.matched_a, vec![0, 3]);
        assert_eq!(r1.matched_b, vec![0, 1]);
        assert_eq!(r1.n_mismatches, 0);

        let r2 = align_global(b"ACDE", b"ADE");
        assert!((r2.score - 11.0).abs() < 1e-9);
        assert_eq!(r2.matched_a, vec![0, 2, 3]);
        assert_eq!(r2.matched_b, vec![0, 1, 2]);
        assert_eq!(r2.n_mismatches, 0);

        let r3 = align_global(b"ACDE", b"AXDE");
        assert!((r3.score - 15.0).abs() < 1e-9);
        assert_eq!(r3.matched_a, vec![0, 2, 3]);
        assert_eq!(r3.matched_b, vec![0, 2, 3]);
        assert_eq!(r3.n_mismatches, 1);
    }
}
