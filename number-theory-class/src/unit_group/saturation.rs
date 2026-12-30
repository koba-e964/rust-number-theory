//! Exhaustive p-saturation modulo roots of unity for small unit subgroups.

use super::multiply_power;
use crate::roots_of_unity::torsion_order;
use num::{BigInt, BigRational, Integer, One, Signed, Zero};
use number_theory_fields::{mult_table::MultTable, ring_of_integers::RingOfIntegers};

#[derive(Debug, PartialEq, Eq)]
pub enum SaturationError {
    NotPrime,
    InvalidUnit { index: usize },
    DependentGenerators,
    SearchLimit,
}

/// A basis modulo all roots of unity, saturated at the requested prime only.
#[derive(Debug, PartialEq, Eq)]
pub struct SaturatedBasis {
    pub free_basis: Vec<Vec<BigInt>>,
    /// Index of the input subgroup in the output, modulo torsion.
    pub index: BigInt,
}

/// Enlarge a subgroup of units modulo torsion until its quotient in the
/// ambient free unit group has no p-torsion. Neither full rank nor saturation
/// at any other prime is implied. Coordinates use the integral basis of `ring`.
///
/// This exhaustive algorithm is intended for small degrees, primes and units.
/// `max_candidates` counts integral coordinate vectors across all searches.
/// Exhaustion returns an error, never a partial saturation certificate.
/// Dependent inputs can also exhaust the budget before a relation is detected.
///
/// ```
/// use number_theory_class::unit_group::p_saturate;
/// use number_theory_fields::{
///     algebraic::Algebraic, polynomial::Polynomial, ring_of_integers::RingOfIntegers,
/// };
/// let poly = Polynomial::from_raw(vec![(-2).into(), 0.into(), 1.into()]);
/// let ring = RingOfIntegers::new(Algebraic::new(poly));
/// // 3 + 2√2 = (1 + √2)²
/// let result = p_saturate(&ring, &[vec![3.into(), 2.into()]], 2, 200).unwrap();
/// assert_eq!(result.index, 2.into());
/// ```
pub fn p_saturate(
    ring: &RingOfIntegers,
    basis: &[Vec<BigInt>],
    prime: u16,
    max_candidates: usize,
) -> Result<SaturatedBasis, SaturationError> {
    let p = u32::from(prime);
    if p < 2 || (2..=p.isqrt()).any(|d| p % d == 0) {
        return Err(SaturationError::NotPrime);
    }
    let table = ring.mult_table();
    for (index, unit) in basis.iter().enumerate() {
        if unit.len() != table.deg() || !table.norm(unit).abs().is_one() {
            return Err(SaturationError::InvalidUnit { index });
        }
    }
    if basis.len() >= table.deg() {
        return Err(SaturationError::DependentGenerators);
    }
    let mut free_basis = basis.to_vec();
    let mut index = BigInt::one();
    let mut remaining = max_candidates;
    let bounds = CoordinateBounds::new(table);
    // Every nonzero relation modulo p can be rescaled to have first
    // nonzero coefficient 1. Replacing that pivot by a p-th root keeps
    // the old subgroup and divides its covolume by p.
    'restart: loop {
        for pivot in 0..free_basis.len() {
            let mut powers = vec![0_u32; free_basis.len() - pivot - 1];
            loop {
                let mut product = free_basis[pivot].clone();
                for (unit, &power) in free_basis[pivot + 1..].iter().zip(&powers) {
                    multiply_power(table, &mut product, unit.clone(), power.into());
                }
                if torsion_order(table, &product).is_some() {
                    return Err(SaturationError::DependentGenerators);
                }
                if let Some(root) = find_root(table, &bounds, &product, p, &mut remaining)? {
                    free_basis[pivot] = root;
                    index *= p;
                    continue 'restart;
                }
                let Some(i) = powers.iter().position(|&e| e < p - 1) else {
                    break;
                };
                powers[..i].fill(0);
                powers[i] += 1;
            }
        }
        // A rational dependence would give a primitive integer one, hence
        // a nonzero relation modulo p. Completion also proves independence.
        return Ok(SaturatedBasis { free_basis, index });
    }
}

struct CoordinateBounds {
    basis: Vec<Vec<BigInt>>,
    dual_bounds: Vec<BigRational>,
}

// Every conjugate is an eigenvalue of multiplication, bounded by the
// maximum absolute column sum in integral basis coordinates.
fn conjugate_bound(table: &MultTable, basis: &[Vec<BigInt>], element: &[BigInt]) -> BigInt {
    basis
        .iter()
        .map(|w| table.mul(w, element).iter().map(Signed::abs).sum())
        .max()
        .unwrap()
}

impl CoordinateBounds {
    fn new(table: &MultTable) -> Self {
        let n = table.deg();
        let basis: Vec<_> = (0..n)
            .map(|i| {
                let mut w = vec![BigInt::zero(); n];
                w[i] = BigInt::one();
                w
            })
            .collect();
        let dual_bounds = table
            .trace_dual_basis()
            .iter()
            .map(|row| {
                let denominator = row.iter().fold(BigInt::one(), |d, x| d.lcm(x.denom()));
                let numerator: Vec<_> = row
                    .iter()
                    .map(|x| (x * &denominator).to_integer())
                    .collect();
                BigRational::new(conjugate_bound(table, &basis, &numerator) * n, denominator)
            })
            .collect();
        Self { basis, dual_bounds }
    }

    // If y^p = ζu, then |σ(y)| = |σ(u)|^(1/p). Each integer coordinate
    // Tr(y d_i) is bounded by n times the two conjugate bounds.
    fn for_root(&self, table: &MultTable, unit: &[BigInt], p: u32) -> Vec<BigInt> {
        let bound = conjugate_bound(table, &self.basis, unit);
        let ceiling = (bound - BigInt::one()).nth_root(p) + BigInt::one();
        self.dual_bounds
            .iter()
            .map(|d| (d * &ceiling).to_integer())
            .collect()
    }
}

fn find_root(
    table: &MultTable,
    bounds: &CoordinateBounds,
    unit: &[BigInt],
    p: u32,
    remaining: &mut usize,
) -> Result<Option<Vec<BigInt>>, SaturationError> {
    let limits = bounds.for_root(table, unit, p);
    let mut candidate: Vec<_> = limits.iter().map(|b| -b).collect();
    let inverse = table.inv(unit).0;
    // The box is symmetric and -1 is torsion. The odometer visits one
    // representative of each pair {y, -y} before it reaches the origin.
    while candidate.iter().any(|x| !x.is_zero()) {
        *remaining = remaining
            .checked_sub(1)
            .ok_or(SaturationError::SearchLimit)?;
        if table.norm(&candidate).abs().is_one() {
            let mut quotient = inverse.clone();
            multiply_power(table, &mut quotient, candidate.clone(), p.into());
            if torsion_order(table, &quotient).is_some() {
                return Ok(Some(candidate));
            }
        }
        let Some(i) = candidate.iter().zip(&limits).position(|(x, b)| x < b) else {
            return Ok(None);
        };
        for (x, b) in candidate[..i].iter_mut().zip(&limits) {
            *x = -b;
        }
        candidate[i] += 1;
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;
    use number_theory_fields::{algebraic::Algebraic, polynomial::Polynomial};

    fn ring(coefficients: &[i32]) -> RingOfIntegers {
        let poly = Polynomial::from_raw(coefficients.iter().copied().map(BigInt::from).collect());
        RingOfIntegers::new(Algebraic::new(poly))
    }

    #[test]
    fn repeated_square_roots_allow_a_torsion_factor() {
        let ring = ring(&[-2, 0, 1]);
        // -(1 + sqrt(2))^4
        let input = vec![(-17).into(), (-12).into()];
        let result = p_saturate(&ring, &[input], 2, 1000).unwrap();
        assert_eq!(result.index, 4.into());
        let u = &result.free_basis[0];
        assert!(u[0].abs().is_one() && u[1].abs().is_one());
        assert_eq!(u[0], u[1]);
    }

    #[test]
    fn saturation_is_local_to_the_requested_prime() {
        let ring = ring(&[-2, 0, 1]);
        let cube = [vec![7.into(), 5.into()]];
        let at_two = p_saturate(&ring, &cube, 2, 500).unwrap();
        assert!(at_two.index.is_one());
        assert_eq!(at_two.free_basis, cube);
        let at_three = p_saturate(&ring, &cube, 3, 500).unwrap();
        assert_eq!(at_three.index, 3.into());
        assert_eq!(ring.mult_table().norm(&at_three.free_basis[0]), (-1).into());
    }

    #[test]
    fn mixed_relation_in_a_real_cubic_field() {
        let ring = ring(&[1, -3, 0, 1]);
        let table = ring.mult_table();
        let x = vec![0.into(), 1.into(), 0.into()];
        let y = vec![(-1).into(), 1.into(), 0.into()];
        // u = x²/y, v = y. Only their product is a square modulo torsion.
        let u = table.mul(&table.mul(&x, &x), &table.inv(&y).0);
        let result = p_saturate(&ring, &[u, y.clone()], 2, 100_000).unwrap();
        assert_eq!(result.index, 2.into());
        let root = &result.free_basis[0];
        assert_eq!(table.mul(root, root), table.mul(&x, &x));
        assert_eq!(result.free_basis[1], y);
    }

    #[test]
    fn accepts_a_twist_by_a_primitive_eighth_root() {
        let ring = ring(&[1, 0, 0, 0, 1]);
        // ζ (1 + √2)² = 2 + 3ζ + 2ζ² in Q(ζ_8).
        let twisted = vec![2.into(), 3.into(), 2.into(), 0.into()];
        let result = p_saturate(&ring, &[twisted], 2, 3000).unwrap();
        assert_eq!(result.index, 2.into());
    }

    #[test]
    fn validates_inputs_and_never_certifies_an_unfinished_search() {
        let ring = ring(&[-2, 0, 1]);
        let square = [vec![3.into(), 2.into()]];
        for p in [0, 1, 4, 9] {
            assert_eq!(
                p_saturate(&ring, &square, p, 100),
                Err(SaturationError::NotPrime)
            );
        }
        for u in [vec![1.into()], vec![2.into(), 0.into()]] {
            assert_eq!(
                p_saturate(&ring, &[u], 2, 100),
                Err(SaturationError::InvalidUnit { index: 0 })
            );
        }
        assert_eq!(
            p_saturate(&ring, &[vec![(-1).into(), 0.into()]], 2, 100),
            Err(SaturationError::DependentGenerators)
        );
        assert_eq!(
            p_saturate(&ring, &square, 2, 1),
            Err(SaturationError::SearchLimit)
        );
        assert!(p_saturate(&ring, &[], 2, 0).unwrap().index.is_one());
    }
}
