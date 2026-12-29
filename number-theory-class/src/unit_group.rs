//! Recover units from dependencies between principal ideal relations.

use num::{BigInt, Integer, One, Signed, Zero};
use number_theory_fields::mult_table::MultTable;
use number_theory_linear::hnf::{hnf_with_ker, HNF};

use crate::{factor_base::FactorBase, relations::Relation};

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
    InvalidRelation { row: usize },
    NonIntegral { kernel_row: usize },
    NotUnit { kernel_row: usize },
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
        let mut exponent = power.abs();
        let mut base = relation.generator.clone();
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
