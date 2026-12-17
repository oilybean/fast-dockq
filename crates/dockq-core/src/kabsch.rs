use nalgebra::{Matrix3, Vector3};

use crate::structure::Vec3;

/// Rigid-body transformation `(rot, tran)` that transforms a column vector `p` via:
/// `p_transformed = rot * p + tran`.
#[derive(Debug, Clone, Copy)]
pub struct RigidTransform {
    pub rot: Matrix3<f64>,
    pub tran: Vector3<f64>,
}

impl RigidTransform {
    #[inline]
    pub fn apply(&self, p: Vec3) -> Vector3<f64> {
        let v = Vector3::new(p[0] as f64, p[1] as f64, p[2] as f64);
        self.rot * v + self.tran
    }

    /// As [`RigidTransform::apply`], for a point already in double precision.
    #[inline]
    pub fn apply_f64(&self, p: Vector3<f64>) -> Vector3<f64> {
        self.rot * p + self.tran
    }
}

/// Computes the optimal proper rigid transformation (Kabsch / SVD algorithm)
/// mapping `moving` coordinates onto `reference` coordinates, minimizing
/// `sum_i || rot * moving[i] + tran - reference[i] ||^2`.
///
/// Matches BioPython's `SVDSuperimposer.set(reference, moving); run()`.
pub fn kabsch(reference: &[Vec3], moving: &[Vec3]) -> RigidTransform {
    debug_assert_eq!(reference.len(), moving.len());
    let n = reference.len();
    if n == 0 {
        return RigidTransform {
            rot: Matrix3::identity(),
            tran: Vector3::zeros(),
        };
    }

    let inv_n = 1.0 / (n as f64);
    let mut mean_ref = Vector3::zeros();
    let mut mean_mov = Vector3::zeros();
    for i in 0..n {
        mean_ref += Vector3::new(
            reference[i][0] as f64,
            reference[i][1] as f64,
            reference[i][2] as f64,
        );
        mean_mov += Vector3::new(
            moving[i][0] as f64,
            moving[i][1] as f64,
            moving[i][2] as f64,
        );
    }
    mean_ref *= inv_n;
    mean_mov *= inv_n;

    // Cross-covariance matrix H = sum_i (moving_i - mean_mov) * (ref_i - mean_ref)^T
    // Then optimal R (column convention: R * mov' ~ ref') is V * diag(1, 1, d) * U^T
    // where H = U * S * V^T.
    let mut h = Matrix3::zeros();
    for i in 0..n {
        let r = Vector3::new(
            reference[i][0] as f64,
            reference[i][1] as f64,
            reference[i][2] as f64,
        ) - mean_ref;
        let m = Vector3::new(
            moving[i][0] as f64,
            moving[i][1] as f64,
            moving[i][2] as f64,
        ) - mean_mov;
        h += m * r.transpose();
    }

    let svd = h.svd(true, true);
    let u = svd.u.expect("SVD U matrix");
    let v_t = svd.v_t.expect("SVD V^T matrix");
    let v = v_t.transpose();
    let u_t = u.transpose();

    let mut rot = v * u_t;
    if rot.determinant() < 0.0 {
        let mut v_fixed = v;
        v_fixed.set_column(2, &(-v.column(2)));
        rot = v_fixed * u_t;
    }

    let tran = mean_ref - rot * mean_mov;
    RigidTransform { rot, tran }
}

/// Single-precision backbone superposition for DockQ text compatibility.
#[derive(Debug, Clone)]
pub struct Transform32 {
    rot: Matrix3<f32>,
    tran: Vector3<f32>,
}

impl Transform32 {
    pub fn fit(reference: &[Vec3], moving: &[Vec3]) -> Self {
        debug_assert_eq!(reference.len(), moving.len());
        if reference.is_empty() {
            return Self {
                rot: Matrix3::identity(),
                tran: Vector3::zeros(),
            };
        }
        let center = |coords: &[Vec3]| {
            coords
                .iter()
                .map(|&v| Vector3::from(v))
                .sum::<Vector3<f32>>()
                / coords.len() as f32
        };
        let r = center(reference);
        let m = center(moving);
        let mut h = Matrix3::zeros();
        for (&a, &b) in reference.iter().zip(moving) {
            h += (Vector3::from(b) - m) * (Vector3::from(a) - r).transpose();
        }
        let svd = h.svd(true, true);
        let ut = svd.u.unwrap().transpose();
        let mut v = svd.v_t.unwrap().transpose();
        if (v * ut).determinant() < 0.0 {
            v.column_mut(2).neg_mut();
        }
        let rot = v * ut;
        Self {
            tran: r - rot * m,
            rot,
        }
    }

    pub fn rmsd(&self, reference: &[Vec3], moving: &[Vec3]) -> f64 {
        if reference.is_empty() {
            return 0.0;
        }
        let sum: f32 = reference
            .iter()
            .zip(moving)
            .map(|(&r, &m)| {
                (self.rot * Vector3::from(m) + self.tran - Vector3::from(r)).norm_squared()
            })
            .sum();
        (sum as f64 / reference.len() as f64).sqrt()
    }
}

/// Computes the RMSD between `reference` and `moving` after optimal superposition.
pub fn superimposed_rmsd(reference: &[Vec3], moving: &[Vec3]) -> f64 {
    debug_assert_eq!(reference.len(), moving.len());
    let n = reference.len();
    if n == 0 {
        return 0.0;
    }
    let tf = kabsch(reference, moving);
    transformed_rmsd(reference, moving, &tf)
}

/// Computes the RMSD between `reference` and `tf.apply(moving)` without re-superimposing.
pub fn transformed_rmsd(reference: &[Vec3], moving: &[Vec3], tf: &RigidTransform) -> f64 {
    debug_assert_eq!(reference.len(), moving.len());
    let n = reference.len();
    if n == 0 {
        return 0.0;
    }
    let mut sum_sq = 0.0f64;
    for i in 0..n {
        let p = tf.apply(moving[i]);
        let dx = p.x - reference[i][0] as f64;
        let dy = p.y - reference[i][1] as f64;
        let dz = p.z - reference[i][2] as f64;
        sum_sq += dx * dx + dy * dy + dz * dz;
    }
    (sum_sq / (n as f64)).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_kabsch_exact_rigid_recovery() {
        let r_ref = [
            [1.0f32, 2.0, 3.0],
            [4.0, 1.0, 2.0],
            [2.0, 5.0, 1.0],
            [-1.0, 3.0, 4.0],
        ];
        // 90 deg rotation around Z + translation (10, -5, 2)
        let r_mov: Vec<Vec3> = r_ref
            .iter()
            .map(|p| [-p[1] + 10.0, p[0] - 5.0, p[2] + 2.0])
            .collect();
        let rmsd = superimposed_rmsd(&r_ref, &r_mov);
        assert!(rmsd < 1e-5, "expected ~0 RMSD, got {rmsd}");
    }
}
