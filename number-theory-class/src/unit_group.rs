//! Recover units from dependencies between principal ideal relations.

mod basis;
mod heuristic;
mod search;
pub use basis::{unit_subgroup_basis, BasisError};
pub use heuristic::{heuristic_unit_group, HeuristicUnitGroup, UnitGroupError};
pub use search::{search_unit_basis, SearchError};

use num::{BigInt, Integer, One, Signed, Zero};
use number_theory_fields::{mult_table::MultTable, ring_of_integers::RingOfIntegers};
use number_theory_linear::hnf::{hnf_with_ker, HNF};

use crate::{
    factor_base::FactorBase,
    relations::{Relation, RelationError},
};

#[derive(Debug)]
pub struct ReducedRelations {
    /// Row HNF of the relation matrix. Its dimension is the relation rank.
    pub hnf: HNF,
    /// Integral basis coordinates, one unit per left kernel basis vector.
    /// These may include torsion, duplicates, or multiplicatively dependent units.
    pub unit_candidates: Vec<Vec<BigInt>>,
}

#[derive(Debug, PartialEq, Eq)]
pub enum UnitError {
    Collection(RelationError),
    InvalidRelation { row: usize },
    NonIntegral { kernel_row: usize },
    NotUnit { kernel_row: usize },
}

/// Find verified units in integral basis coordinates. The defining polynomial
/// of the field generator must be monic.
///
/// The factor base includes rational primes up to `prime_bound`. In addition to
/// the rational prime relations, try at most `max_candidates` elements of the
/// form a + b w_i, where w_i runs over the nonconstant integral basis vectors.
/// Pairs with b > 0 and gcd(a, b) = 1 are visited by increasing |a| + b.
///
/// The result may be empty, contain repetitions or torsion, or generate only
/// a subgroup. Use [`FactorBase::collect_relations`] and [`FactorBase::reduce_relations`]
/// to supply a different search range or inspect the relation matrix.
///
/// ```
/// use number_theory_class::unit_group::unit_candidates;
/// use number_theory_fields::{
///     algebraic::Algebraic, polynomial::Polynomial, ring_of_integers::RingOfIntegers,
/// };
///
/// let poly = Polynomial::from_raw(vec![(-2).into(), 0.into(), 1.into()]);
/// let ring = RingOfIntegers::new(Algebraic::new(poly));
/// let units = unit_candidates(&ring, 2, 3).unwrap();
/// assert!(units.iter().any(|u| ring.mult_table().norm(u) == (-1).into()));
/// ```
pub fn unit_candidates(
    ring: &RingOfIntegers,
    prime_bound: usize,
    max_candidates: usize,
) -> Result<Vec<Vec<BigInt>>, UnitError> {
    let degree = ring.order().deg();
    if degree < 2 || max_candidates == 0 {
        return Ok(Vec::new());
    }
    let base = FactorBase::new(ring, prime_bound);
    let candidates = search_elements(degree);
    let relations = base
        .collect_relations(candidates, max_candidates, 0)
        .map_err(UnitError::Collection)?;
    Ok(base.reduce_relations(&relations)?.unit_candidates)
}

fn search_elements(degree: usize) -> impl Iterator<Item = Vec<BigInt>> {
    (1_i64..).flat_map(move |height| {
        (1 - height..height)
            .filter(move |a| a.gcd(&height) == 1)
            .flat_map(move |a| {
                let b = height - a.abs();
                (1..degree).map(move |i| {
                    let mut coords = vec![BigInt::zero(); degree];
                    coords[0] = a.into();
                    coords[i] = b.into();
                    coords
                })
            })
    })
}

impl FactorBase<'_> {
    /// Reduce relations collected over this base and verify the resulting units.
    /// A rank-deficient matrix can still yield units. No dependencies yield
    /// an empty candidate list.
    pub fn reduce_relations(&self, relations: &[Relation]) -> Result<ReducedRelations, UnitError> {
        let width = self.column_count();
        let mut rows = Vec::with_capacity(relations.len());
        for (row, relation) in relations.iter().enumerate() {
            if relation.exponents.len() != width
                || relation.generator.len() != self.table.deg()
                || relation.generator.iter().all(Zero::is_zero)
            {
                return Err(UnitError::InvalidRelation { row });
            }
            rows.push(relation.exponents.clone());
        }
        let (hnf, kernel) = hnf_with_ker(&rows);
        let mut unit_candidates = Vec::with_capacity(kernel.len());
        for (kernel_row, powers) in kernel.iter().enumerate() {
            unit_candidates.push(recover_unit(self.table, relations, powers, kernel_row)?);
        }
        Ok(ReducedRelations {
            hnf,
            unit_candidates,
        })
    }
}

// Multiply by a nonnegative power using repeated squaring.
fn multiply_power(
    table: &MultTable,
    product: &mut Vec<BigInt>,
    mut base: Vec<BigInt>,
    mut exponent: BigInt,
) {
    while !exponent.is_zero() {
        if exponent.is_odd() {
            *product = table.mul(product, &base);
        }
        exponent >>= 1;
        if !exponent.is_zero() {
            base = table.mul(&base, &base);
        }
    }
}

fn recover_unit(
    table: &MultTable,
    relations: &[Relation],
    powers: &[BigInt],
    kernel_row: usize,
) -> Result<Vec<BigInt>, UnitError> {
    // Multiply positive and negative powers separately so only one inversion
    // is needed, even when several exponents are negative.
    let mut numerator = vec![BigInt::zero(); table.deg()];
    numerator[0] = BigInt::one();
    let mut denominator = numerator.clone();
    for (relation, power) in relations.iter().zip(powers) {
        if power.is_zero() {
            continue;
        }
        let product = if power.is_negative() {
            &mut denominator
        } else {
            &mut numerator
        };
        multiply_power(table, product, relation.generator.clone(), power.abs());
    }

    let (inverse, divisor) = table.inv(&denominator);
    let mut unit = table.mul(&numerator, &inverse);
    for coordinate in &mut unit {
        let (quotient, remainder) = coordinate.div_rem(&divisor);
        if !remainder.is_zero() {
            return Err(UnitError::NonIntegral { kernel_row });
        }
        *coordinate = quotient;
    }
    if !table.norm(&unit).abs().is_one() {
        return Err(UnitError::NotUnit { kernel_row });
    }
    Ok(unit)
}

#[cfg(test)]
mod tests {
    use super::*;
    use number_theory_fields::{
        algebraic::Algebraic, polynomial::Polynomial, ring_of_integers::RingOfIntegers,
    };

    fn quadratic_ring(constant: i32) -> RingOfIntegers {
        RingOfIntegers::new(Algebraic::new(Polynomial::from_raw(vec![
            constant.into(),
            0.into(),
            1.into(),
        ])))
    }

    #[test]
    fn bounded_search_stops_before_the_first_unit() {
        let ring = quadratic_ring(-2);
        // With no primes in the base, only units give relations.
        // sqrt(2) is not a unit, but -1 + sqrt(2) is.
        assert!(unit_candidates(&ring, 1, 0).unwrap().is_empty());
        assert!(unit_candidates(&ring, 1, 1).unwrap().is_empty());
        let units = unit_candidates(&ring, 1, 2).unwrap();
        assert_eq!(units.len(), 1);
        assert_eq!(ring.mult_table().norm(&units[0]), (-1).into());
    }

    #[test]
    fn finds_a_nontrivial_unit_in_the_manual_cubic_example() {
        let poly = Polynomial::from_raw(vec![(-7).into(), 0.into(), 0.into(), 1.into()]);
        let ring = RingOfIntegers::new(Algebraic::new(poly));
        let units = unit_candidates(&ring, 13, 24).unwrap();
        assert!(units.iter().any(|u| u[1..].iter().any(|x| !x.is_zero())));
        for unit in units {
            assert!(ring.mult_table().norm(&unit).abs().is_one());
        }
    }

    #[test]
    fn degree_one_has_no_nonconstant_search_directions() {
        let poly = Polynomial::from_raw(vec![1.into(), 1.into()]);
        let ring = RingOfIntegers::new(Algebraic::new(poly));
        assert!(unit_candidates(&ring, 5, 10).unwrap().is_empty());
    }

    #[test]
    fn recovers_a_unit_from_two_nonunits() {
        // (2 + sqrt(2))^2 / 2 = 3 + 2 sqrt(2), up to inversion.
        let ring = quadratic_ring(-2);
        let base = FactorBase::new(&ring, 2);
        let relations = base
            .collect_relations([vec![2.into(), 1.into()]], 1, 2)
            .unwrap();
        let reduced = base.reduce_relations(&relations).unwrap();
        assert_eq!(reduced.hnf.determinant(), 1.into());
        assert_eq!(reduced.unit_candidates.len(), 1);
        let unit = &reduced.unit_candidates[0];
        assert_eq!(unit[0], 3.into());
        assert_eq!(unit[1].abs(), 2.into());
        assert_eq!(ring.mult_table().norm(unit), 1.into());
    }

    #[test]
    fn retains_negative_norm_units_without_prime_columns() {
        let ring = quadratic_ring(-2);
        let base = FactorBase::new(&ring, 1);
        let candidate = vec![1.into(), 1.into()];
        let relations = base.collect_relations([candidate.clone()], 1, 1).unwrap();
        let reduced = base.reduce_relations(&relations).unwrap();
        assert_eq!(reduced.hnf.dim(), 0);
        assert_eq!(reduced.unit_candidates, vec![candidate]);
    }

    #[test]
    fn no_dependencies_yield_no_candidates() {
        let ring = quadratic_ring(1);
        let base = FactorBase::new(&ring, 5);
        let relations = base.collect_relations([], 0, 3).unwrap();
        let reduced = base.reduce_relations(&relations).unwrap();
        assert_eq!(reduced.hnf.dim(), 3);
        assert_eq!(base.column_count(), 4);
        assert!(reduced.unit_candidates.is_empty());
        assert!(base
            .reduce_relations(&[])
            .unwrap()
            .unit_candidates
            .is_empty());
    }

    #[test]
    fn rejects_norm_one_quotient_outside_the_ring() {
        // Force a false relation: (2 + i)/(2 - i) has norm 1 but is not integral.
        let ring = quadratic_ring(1);
        let base = FactorBase::new(&ring, 5);
        let relations = [1, -1].map(|b| Relation {
            generator: vec![2.into(), b.into()],
            exponents: vec![0.into(), 0.into(), 1.into(), 0.into()],
        });
        assert_eq!(
            base.reduce_relations(&relations).unwrap_err(),
            UnitError::NonIntegral { kernel_row: 0 }
        );
    }

    #[test]
    fn rejects_nonunits_and_malformed_rows() {
        let ring = quadratic_ring(1);
        let base = FactorBase::new(&ring, 2);
        let mut rows = [Relation {
            generator: vec![2.into(), 0.into()],
            exponents: vec![0.into()],
        }];
        assert_eq!(
            base.reduce_relations(&rows).unwrap_err(),
            UnitError::NotUnit { kernel_row: 0 }
        );
        rows[0].generator[0] = 0.into();
        assert_eq!(
            base.reduce_relations(&rows).unwrap_err(),
            UnitError::InvalidRelation { row: 0 }
        );
        rows[0].generator[0] = 1.into();
        rows[0].exponents.clear();
        assert_eq!(
            base.reduce_relations(&rows).unwrap_err(),
            UnitError::InvalidRelation { row: 0 }
        );
    }
}
