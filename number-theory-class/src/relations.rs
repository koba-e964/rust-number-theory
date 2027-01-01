//! Principal ideal relations over a fixed factor base.

use num::{BigInt, BigRational, One, Signed, Zero};

use crate::factor_base::FactorBase;

/// (generator) = product of the factor base ideals raised to the given powers.
#[derive(Debug, PartialEq, Eq)]
pub struct Relation {
    /// Coordinates in the integral basis used to build the factor base.
    pub generator: Vec<BigInt>,
    /// One exponent per column, in factor base order.
    pub exponents: Vec<BigInt>,
}

#[derive(Debug, PartialEq, Eq)]
pub enum RelationError {
    WrongDimension { expected: usize, actual: usize },
    InsufficientRelations { found: usize, required: usize },
}

impl FactorBase<'_> {
    /// Factors the principal ideal (a + bθ), where θ is the field generator.
    /// Returns integral-basis coordinates and exponents in factor-base column
    /// order, or None for zero, a nonintegral element, or a factor outside the base.
    pub fn factor_linear(&self, a: &BigInt, b: &BigInt) -> Option<Relation> {
        let theta = self.ring.theta();
        let mut coordinates = if theta.deg() == 1 {
            let coefficients = &theta.min_poly.dat;
            vec![BigRational::new(-&coefficients[0], coefficients[1].clone())]
        } else {
            self.ring.order().to_z_basis(theta)
        };
        for coefficient in &mut coordinates {
            *coefficient *= b;
        }
        coordinates[0] += a;
        let generator = coordinates
            .into_iter()
            .map(|x| x.is_integer().then(|| x.to_integer()))
            .collect::<Option<Vec<_>>>()?;
        let exponents = self.factor_principal(&generator, self.column_count())?;
        Some(Relation {
            generator,
            exponents,
        })
    }

    /// Include the relations for rational primes, then try at most
    /// `max_candidates` elements from the caller's search range.
    /// Zero and elements with factors outside the base are skipped.
    ///
    /// `minimum` counts rows, including the rational primes. Reaching this
    /// count does not guarantee full rank or independent units.
    pub fn collect_relations(
        &self,
        candidates: impl IntoIterator<Item = Vec<BigInt>>,
        max_candidates: usize,
        minimum: usize,
    ) -> Result<Vec<Relation>, RelationError> {
        let width = self.column_count();
        let degree = self.ring.mult_table().deg();
        let mut relations = Vec::new();
        for (p, start, factors) in self.decompositions() {
            let mut generator = vec![BigInt::zero(); degree];
            generator[0] = p.clone();
            let mut exponents = vec![BigInt::zero(); width];
            for (i, factor) in factors.iter().enumerate() {
                exponents[start + i] = factor.ramification_index.into();
            }
            relations.push(Relation {
                generator,
                exponents,
            });
        }

        self.extend_relations(&mut relations, candidates.into_iter().take(max_candidates))?;
        if relations.len() < minimum {
            return Err(RelationError::InsufficientRelations {
                found: relations.len(),
                required: minimum,
            });
        }
        Ok(relations)
    }

    pub(crate) fn extend_relations(
        &self,
        relations: &mut Vec<Relation>,
        candidates: impl Iterator<Item = Vec<BigInt>>,
    ) -> Result<(), RelationError> {
        let width = self.column_count();
        let degree = self.ring.mult_table().deg();
        for generator in candidates {
            if generator.len() != degree {
                return Err(RelationError::WrongDimension {
                    expected: degree,
                    actual: generator.len(),
                });
            }
            if let Some(exponents) = self.factor_principal(&generator, width) {
                relations.push(Relation {
                    generator,
                    exponents,
                });
            }
        }
        Ok(())
    }

    fn factor_principal(&self, generator: &[BigInt], width: usize) -> Option<Vec<BigInt>> {
        let mut remaining = self.ring.mult_table().norm(generator).abs();
        if remaining.is_zero() {
            return None;
        }
        let mut row = vec![BigInt::zero(); width];
        for (p, start, factors) in self.decompositions() {
            if remaining.is_one() {
                break;
            }
            if !(&remaining % p).is_zero() {
                continue;
            }
            for (i, factor) in factors.iter().enumerate() {
                let norm = factor.ideal.norm();
                if !(&remaining % &norm).is_zero() {
                    continue;
                }
                let mut power = factor.ideal.clone();
                // v_P(a) >= k iff a belongs to P^k. Each successful step
                // removes N(P) from |N(a)|, bounding the number of powers.
                while power.contains(generator) {
                    row[start + i] += 1;
                    remaining /= &norm;
                    if !(&remaining % &norm).is_zero() {
                        break;
                    }
                    power = &power * &factor.ideal;
                }
            }
            if (&remaining % p).is_zero() {
                return None;
            }
        }
        remaining.is_one().then_some(row)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use number_theory_fields::{
        algebraic::Algebraic, ideal::Ideal, polynomial::Polynomial,
        ring_of_integers::RingOfIntegers,
    };

    fn quadratic_ring(constant: i32) -> RingOfIntegers {
        RingOfIntegers::new(Algebraic::new(Polynomial::from_raw(vec![
            constant.into(),
            0.into(),
            1.into(),
        ])))
    }

    #[test]
    fn factors_linear_elements_in_the_maximal_order_basis() {
        let ring = quadratic_ring(-5);
        let base = FactorBase::new(&ring, 2);
        // (1 + sqrt(5))/2 is a unit, so (1 + sqrt(5)) = (2).
        let relation = base.factor_linear(&1.into(), &1.into()).unwrap();
        assert_eq!(relation.exponents, vec![1.into()]);
        assert_eq!(
            Ideal::principal(&relation.generator, ring.mult_table()),
            Ideal::principal(&[2.into(), 0.into()], ring.mult_table())
        );
        assert!(base.factor_linear(&0.into(), &0.into()).is_none());
        assert!(base.factor_linear(&3.into(), &0.into()).is_none());
    }

    #[test]
    fn reconstructs_principal_ideals_with_unequal_split_valuations() {
        let ring = quadratic_ring(1);
        let base = FactorBase::new(&ring, 5);
        // 10 + 5i = 5(2 + i), so the two primes above 5 have valuations 1 and 2.
        let relations = base
            .collect_relations([vec![10.into(), 5.into()]], 1, 4)
            .unwrap();
        assert_eq!(relations.len(), 4);
        let mut split = relations[3].exponents[2..].to_vec();
        split.sort();
        assert_eq!(split, vec![1.into(), 2.into()]);
        let table = ring.mult_table();
        for relation in relations {
            assert_eq!(relation.exponents.len(), base.column_count());
            let mut product = Ideal::principal(&[1.into(), 0.into()], table);
            for (_, start, factors) in base.decompositions() {
                for (i, factor) in factors.iter().enumerate() {
                    let e = usize::try_from(&relation.exponents[start + i]).unwrap();
                    for _ in 0..e {
                        product = &product * &factor.ideal;
                    }
                }
            }
            assert_eq!(product, Ideal::principal(&relation.generator, table));
        }
    }

    #[test]
    fn skips_zero_and_outside_factors_but_keeps_negative_norm_units() {
        let ring = quadratic_ring(-2);
        let base = FactorBase::new(&ring, 2);
        let candidates = [
            vec![0.into(), 0.into()],
            vec![6.into(), 0.into()],
            vec![1.into(), 1.into()],
            vec![0.into(), 1.into()],
        ];
        let relations = base.collect_relations(candidates, 4, 3).unwrap();
        assert_eq!(relations.len(), 3);
        assert_eq!(relations[0].exponents, vec![2.into()]);
        assert_eq!(relations[1].generator, vec![1.into(), 1.into()]);
        assert_eq!(relations[1].exponents, vec![0.into()]);
        assert_eq!(relations[2].exponents, vec![1.into()]);
    }

    #[test]
    fn stops_at_the_candidate_limit_and_reports_shortage() {
        let ring = quadratic_ring(1);
        let base = FactorBase::new(&ring, 1);
        let mut candidates = [vec![0.into(), 0.into()], vec![0.into(), 1.into()]].into_iter();
        assert_eq!(
            base.collect_relations(&mut candidates, 1, 1),
            Err(RelationError::InsufficientRelations {
                found: 0,
                required: 1
            })
        );
        assert_eq!(candidates.len(), 1);
        assert!(base.collect_relations(candidates, 1, 1).unwrap()[0]
            .exponents
            .is_empty());
    }

    #[test]
    fn rejects_wrong_dimension_before_computing_the_norm() {
        let ring = quadratic_ring(1);
        let base = FactorBase::new(&ring, 2);
        assert_eq!(
            base.collect_relations([vec![1.into()]], 1, 0),
            Err(RelationError::WrongDimension {
                expected: 2,
                actual: 1
            })
        );
    }
}
