//! Logarithmic embeddings and numerical regulators of supplied units.

use num::BigInt;
use number_theory_fields::embeddings::CEmbeddings;
use number_theory_linear::determinant_real;

#[derive(Debug, PartialEq, Eq)]
pub enum RegulatorError {
    EmptyEmbeddings,
    WrongDimension { expected: usize, actual: usize },
    WrongUnitCount { expected: usize, actual: usize },
    InvalidMagnitude,
    ProductFormulaMismatch { row: usize },
    NonFiniteDeterminant,
}

/// Return log |σ(x)| for each real embedding, followed by 2 log |τ(x)|
/// for one representative of each complex conjugate pair. Coordinates of
/// the nonzero element x must use the integral basis of `embeddings`.
pub fn log_embedding(
    embeddings: &CEmbeddings,
    element: &[BigInt],
) -> Result<Vec<f64>, RegulatorError> {
    let real = embeddings.real();
    let complex = embeddings.complex();
    if real + complex == 0 {
        return Err(RegulatorError::EmptyEmbeddings);
    }
    let degree = embeddings.deg();
    if element.len() != degree {
        return Err(RegulatorError::WrongDimension {
            expected: degree,
            actual: element.len(),
        });
    }
    (0..real + complex)
        .map(|i| {
            let magnitude = embeddings.compute(i, element).norm();
            if magnitude == 0.0 || !magnitude.is_finite() {
                return Err(RegulatorError::InvalidMagnitude);
            }
            let weight = if i < real { 1.0 } else { 2.0 };
            Ok(weight * magnitude.ln())
        })
        .collect()
}

pub(crate) fn unit_logs(
    embeddings: &CEmbeddings,
    unit: &[BigInt],
    row: usize,
) -> Result<Vec<f64>, RegulatorError> {
    let logs = log_embedding(embeddings, unit)?;
    // A unit has |N(u)| = 1. A large residual can indicate cancellation
    // when evaluating a small conjugate with f64 coordinates.
    if logs.iter().sum::<f64>().abs() > 1e-8 {
        return Err(RegulatorError::ProductFormulaMismatch { row });
    }
    Ok(logs)
}

/// Approximate the regulator for r1 + r2 - 1 supplied units, using the
/// absolute determinant after omitting the last embedding. Rank zero gives 1.
///
/// For independent units this is the regulator of their subgroup modulo
/// torsion. It equals the field regulator only for a full basis. Dependent
/// inputs can give zero or a small rounding residual. Verify units exactly
/// before calling: the log sum check only detects numerical inconsistencies.
pub fn regulator(embeddings: &CEmbeddings, units: &[Vec<BigInt>]) -> Result<f64, RegulatorError> {
    let rank = (embeddings.real() + embeddings.complex())
        .checked_sub(1)
        .ok_or(RegulatorError::EmptyEmbeddings)?;
    if units.len() != rank {
        return Err(RegulatorError::WrongUnitCount {
            expected: rank,
            actual: units.len(),
        });
    }
    let mut matrix = Vec::with_capacity(rank);
    for (row, unit) in units.iter().enumerate() {
        let mut logs = unit_logs(embeddings, unit, row)?;
        logs.pop();
        matrix.push(logs);
    }
    let value = determinant_real(&matrix).abs();
    if !value.is_finite() {
        return Err(RegulatorError::NonFiniteDeterminant);
    }
    Ok(value)
}

#[cfg(test)]
mod tests {
    use super::*;
    use num::Complex;
    use number_theory_fields::{algebraic::Algebraic, order::Order, polynomial::Polynomial};
    use std::f64::consts::{PI, SQRT_2};

    fn power_basis(coefficients: &[i32]) -> Order {
        let poly = Polynomial::from_raw(coefficients.iter().copied().map(BigInt::from).collect());
        Order::singly_gen(&Algebraic::new(poly))
    }

    #[test]
    fn squaring_a_real_quadratic_unit_doubles_the_regulator() {
        let order = power_basis(&[-2, 0, 1]);
        let emb = CEmbeddings::new(&[SQRT_2, -SQRT_2], &[], &order);
        let expected = (1.0 + SQRT_2).ln();
        let r = regulator(&emb, &[vec![1.into(), 1.into()]]).unwrap();
        let squared = regulator(&emb, &[vec![3.into(), 2.into()]]).unwrap();
        assert!((r - expected).abs() < 1e-12);
        assert!((squared - 2.0 * expected).abs() < 1e-12);
    }

    #[test]
    fn complex_pairs_count_twice_in_the_fifth_cyclotomic_field() {
        let order = power_basis(&[1, 1, 1, 1, 1]);
        let roots = [2.0, 4.0].map(|k| Complex::from_polar(1.0, k * PI / 5.0));
        let emb = CEmbeddings::new(&[], &roots, &order);
        // The absolute values of 1 + zeta_5 are phi and 1/phi.
        let unit = vec![1.into(), 1.into(), 0.into(), 0.into()];
        let expected = 2.0 * ((1.0 + 5.0_f64.sqrt()) / 2.0).ln();
        let logs = log_embedding(&emb, &unit).unwrap();
        assert!((logs[0] - expected).abs() < 1e-12);
        assert!((logs[1] + expected).abs() < 1e-12);
        assert!((regulator(&emb, &[unit]).unwrap() - expected).abs() < 1e-12);
    }

    #[test]
    fn real_and_complex_weights_in_a_mixed_signature() {
        // For x^3 - 2 the unit theta - 1 has norm 1.
        let order = power_basis(&[-2, 0, 0, 1]);
        let root = 2.0_f64.cbrt();
        let other = Complex::from_polar(root, 2.0 * PI / 3.0);
        let emb = CEmbeddings::new(&[root], &[other], &order);
        let unit = vec![(-1).into(), 1.into(), 0.into()];
        let logs = log_embedding(&emb, &unit).unwrap();
        assert!((logs[0] - (root - 1.0).ln()).abs() < 1e-12);
        assert!((logs[0] + logs[1]).abs() < 1e-12);
        assert!((regulator(&emb, &[unit]).unwrap() + logs[0]).abs() < 1e-12);
    }

    #[test]
    fn any_omitted_column_gives_the_same_cubic_regulator() {
        // For x^3 - 3x + 1, theta and theta - 1 are units.
        let order = power_basis(&[1, -3, 0, 1]);
        let mut roots = [2.0, 4.0, 8.0].map(|k| 2.0 * (k * PI / 9.0).cos());
        let units = [
            vec![0.into(), 1.into(), 0.into()],
            vec![(-1).into(), 1.into(), 0.into()],
        ];
        let emb = CEmbeddings::new(&roots, &[], &order);
        let r = regulator(&emb, &units).unwrap();
        assert!(r > 0.1);
        for _ in 0..2 {
            roots.rotate_left(1);
            let permuted = CEmbeddings::new(&roots, &[], &order);
            assert!((regulator(&permuted, &units).unwrap() - r).abs() < 1e-12);
        }
        assert_eq!(
            regulator(&emb, &[units[0].clone(), units[0].clone()]),
            Ok(0.0)
        );
    }

    #[test]
    fn imaginary_quadratic_rank_zero() {
        let order = power_basis(&[1, 0, 1]);
        let emb = CEmbeddings::new(&[], &[Complex::new(0.0, 1.0)], &order);
        assert_eq!(regulator(&emb, &[]), Ok(1.0));
    }

    #[test]
    fn rejects_bad_dimensions_and_unusable_logs() {
        let order = power_basis(&[-2, 0, 1]);
        let emb = CEmbeddings::new(&[SQRT_2, -SQRT_2], &[], &order);
        assert_eq!(
            regulator(&emb, &[]),
            Err(RegulatorError::WrongUnitCount {
                expected: 1,
                actual: 0
            })
        );
        assert_eq!(
            log_embedding(&emb, &[1.into()]),
            Err(RegulatorError::WrongDimension {
                expected: 2,
                actual: 1
            })
        );
        assert_eq!(
            log_embedding(&emb, &[0.into(), 0.into()]),
            Err(RegulatorError::InvalidMagnitude)
        );
        assert_eq!(
            log_embedding(&emb, &[BigInt::from(1) << 2000, 0.into()]),
            Err(RegulatorError::InvalidMagnitude)
        );
        assert_eq!(
            regulator(&emb, &[vec![2.into(), 0.into()]]),
            Err(RegulatorError::ProductFormulaMismatch { row: 0 })
        );
    }
}
