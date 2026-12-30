use num::{BigInt, One, Signed, Zero};
use number_theory_fields::{embeddings::CEmbeddings, ring_of_integers::RingOfIntegers};

use super::multiply_power;
use crate::regulator::{unit_logs, RegulatorError};

#[derive(Debug, PartialEq, Eq)]
pub enum BasisError {
    IncompatibleEmbeddings,
    InvalidUnit { index: usize },
    Logarithm(RegulatorError),
    InsufficientPrecision,
    ReductionLimit,
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

fn subtract_multiple(x: &mut [f64], y: &[f64], q: f64) {
    for (a, b) in x.iter_mut().zip(y) {
        *a -= q * b;
    }
}

/// Heuristically reduce the supplied subgroup modulo roots of unity.
/// The embeddings must use the same integral basis as `ring`.
///
/// Each swap or multiplication by another generator's integer power preserves
/// the subgroup. Only verified torsion is discarded. Independence is estimated
/// from f64 logarithms; neither full rank nor saturation is guaranteed.
///
/// Returns an error for invalid units, unreliable logarithms, or a reduction
/// exceeding 256 passes per input per field degree. Individual reduction
/// exponents are limited to 65,536 to avoid runaway intermediate products.
pub fn unit_subgroup_basis(
    ring: &RingOfIntegers,
    embeddings: &CEmbeddings,
    candidates: &[Vec<BigInt>],
) -> Result<Vec<Vec<BigInt>>, BasisError> {
    let table = ring.mult_table();
    let n = table.deg();
    if embeddings.real() + 2 * embeddings.complex() != n {
        return Err(BasisError::IncompatibleEmbeddings);
    }
    for (index, unit) in candidates.iter().enumerate() {
        if unit.len() != n || !table.norm(unit).abs().is_one() {
            return Err(BasisError::InvalidUnit { index });
        }
    }

    // LLL with dependent inputs. The orthogonalized prefix ends just before
    // the current row. A swap invalidates only its last vector.
    let rank = embeddings.real() + embeddings.complex() - 1;
    let mut units = candidates.to_vec();
    let mut orthogonal: Vec<Vec<f64>> = Vec::new();
    let mut budget = units.len().saturating_mul(n).saturating_mul(256);
    'reduce: while orthogonal.len() < units.len() {
        budget = budget.checked_sub(1).ok_or(BasisError::ReductionLimit)?;
        let k = orthogonal.len();
        let logarithm =
            |unit: &[BigInt]| unit_logs(embeddings, unit, k).map_err(BasisError::Logarithm);
        let mut logs = logarithm(&units[k])?;
        for j in (0..k).rev() {
            let axis = &orthogonal[j];
            let q = (dot(&logs, axis) / dot(axis, axis)).round();
            if q == 0.0 {
                continue;
            }
            // Near-singular projections can otherwise trigger huge exact powers.
            if !q.is_finite() || q.abs() > 65_536.0 {
                return Err(BasisError::InsufficientPrecision);
            }
            let base = if q > 0.0 {
                table.inv(&units[j]).0 // The absolute norm is one.
            } else {
                units[j].clone()
            };
            multiply_power(table, &mut units[k], base, BigInt::from(q.abs() as u32));
            logs = logarithm(&units[k])?;
        }

        if logs.iter().all(|x| x.abs() < 1e-8) {
            // A primitive m-th root in degree n has phi(m) <= n and
            // phi(m)^2 >= m/2. Check the order exactly before dropping it.
            let mut power = units[k].clone();
            let mut order = 1;
            while !(power[0].is_one() && power[1..].iter().all(Zero::is_zero)) {
                if order >= 2 * n * n {
                    return Err(BasisError::InsufficientPrecision);
                }
                power = table.mul(&power, &units[k]);
                order += 1;
            }
            units.swap_remove(k);
            continue;
        }

        for (j, axis) in orthogonal.iter().enumerate() {
            let norm = dot(axis, axis);
            // Lovasz condition before projecting away the preceding axis.
            if j + 1 == k && dot(&logs, &logs) < 0.75 * norm {
                units.swap(k, k - 1);
                orthogonal.pop();
                continue 'reduce;
            }
            let q = dot(&logs, axis) / norm;
            subtract_multiple(&mut logs, axis, q);
        }
        if k >= rank || dot(&logs, &logs) < 1e-16 {
            return Err(BasisError::InsufficientPrecision);
        }
        orthogonal.push(logs);
    }
    Ok(units)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::regulator::regulator;
    use crate::unit_group::unit_candidates;
    use num::Complex;
    use number_theory_fields::{algebraic::Algebraic, polynomial::Polynomial};
    use std::f64::consts::{PI, SQRT_2};

    fn ring(coefficients: &[i32]) -> RingOfIntegers {
        let poly = Polynomial::from_raw(coefficients.iter().copied().map(BigInt::from).collect());
        RingOfIntegers::new(Algebraic::new(poly))
    }

    #[test]
    fn recovers_a_generator_from_coprime_powers() {
        let ring = ring(&[-2, 0, 1]);
        let emb = CEmbeddings::new(&[SQRT_2, -SQRT_2], &[], ring.order());
        let square = vec![3.into(), 2.into()];
        let cube = vec![7.into(), 5.into()];
        for units in [[square.clone(), cube.clone()], [cube, square]] {
            let basis = unit_subgroup_basis(&ring, &emb, &units).unwrap();
            assert_eq!(basis.len(), 1);
            assert_eq!(basis[0][0].abs(), 1.into());
            assert_eq!(basis[0][1].abs(), 1.into());
        }
    }

    #[test]
    fn does_not_enlarge_a_proper_subgroup() {
        let ring = ring(&[-2, 0, 1]);
        let emb = CEmbeddings::new(&[SQRT_2, -SQRT_2], &[], ring.order());
        let units = [
            vec![17.into(), 12.into()],
            vec![(-3).into(), 2.into()],
            vec![3.into(), 2.into()],
            vec![(-1).into(), 0.into()],
        ];
        let basis = unit_subgroup_basis(&ring, &emb, &units).unwrap();
        let r = regulator(&emb, &basis).unwrap();
        assert!((r - 2.0 * (1.0 + SQRT_2).ln()).abs() < 1e-12);
    }

    #[test]
    fn independent_cubic_units_and_a_mixed_relation() {
        let ring = ring(&[1, -3, 0, 1]);
        let roots = [2.0, 4.0, 8.0].map(|k| 2.0 * (k * PI / 9.0).cos());
        let emb = CEmbeddings::new(&roots, &[], ring.order());
        let table = ring.mult_table();
        let x = vec![0.into(), 1.into(), 0.into()];
        let y = vec![(-1).into(), 1.into(), 0.into()];
        let expected = regulator(&emb, &[x.clone(), y.clone()]).unwrap();
        let xy = table.mul(&x, &y);
        let units = [table.mul(&x, &x), table.mul(&y, &y), xy, x];
        let basis = unit_subgroup_basis(&ring, &emb, &units).unwrap();
        assert_eq!(basis.len(), 2);
        assert!((regulator(&emb, &basis).unwrap() - expected).abs() < 1e-10);
    }

    #[test]
    fn reduces_the_manual_cubic_candidates() {
        let ring = ring(&[-7, 0, 0, 1]);
        let root = 7.0_f64.cbrt();
        let other = Complex::from_polar(root, 2.0 * PI / 3.0);
        let emb = CEmbeddings::new(&[root], &[other], ring.order());
        let units = unit_candidates(&ring, 13, 24).unwrap();
        let basis = unit_subgroup_basis(&ring, &emb, &units).unwrap();
        assert_eq!(basis.len(), 1);
        let expected = -(2.0 - root).ln();
        assert!((regulator(&emb, &basis).unwrap() - expected).abs() < 1e-10);
    }

    #[test]
    fn gaussian_roots_of_unity_give_an_empty_basis() {
        let ring = ring(&[1, 0, 1]);
        let emb = CEmbeddings::new(&[], &[Complex::new(0.0, 1.0)], ring.order());
        let units = unit_candidates(&ring, 5, 8).unwrap();
        assert!(!units.is_empty());
        assert!(unit_subgroup_basis(&ring, &emb, &units).unwrap().is_empty());
    }

    #[test]
    fn zero_logs_alone_do_not_justify_discarding_a_unit() {
        let ring = ring(&[-2, 0, 1]);
        // These deliberately incorrect roots send 1 + sqrt(2) to 1 and -1.
        let emb = CEmbeddings::new(&[0.0, -2.0], &[], ring.order());
        assert_eq!(
            unit_subgroup_basis(&ring, &emb, &[vec![1.into(), 1.into()]]),
            Err(BasisError::InsufficientPrecision)
        );
    }

    #[test]
    fn rejects_nonunits_and_inconsistent_embeddings() {
        let ring = ring(&[-2, 0, 1]);
        let emb = CEmbeddings::new(&[SQRT_2, -SQRT_2], &[], ring.order());
        assert_eq!(
            unit_subgroup_basis(&ring, &emb, &[vec![2.into(), 0.into()]]),
            Err(BasisError::InvalidUnit { index: 0 })
        );
        let wrong = CEmbeddings::new(&[SQRT_2], &[], ring.order());
        assert_eq!(
            unit_subgroup_basis(&ring, &wrong, &[]),
            Err(BasisError::IncompatibleEmbeddings)
        );
    }
}
