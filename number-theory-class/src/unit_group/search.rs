use num::BigInt;
use number_theory_fields::{embeddings::CEmbeddings, ring_of_integers::RingOfIntegers};

use super::{search_elements, unit_subgroup_basis, BasisError, FactorBase, UnitError};

#[derive(Debug, PartialEq, Eq)]
pub enum SearchError {
    Relations(UnitError),
    Reduction(BasisError),
    InsufficientRank { found: usize, required: usize },
}

/// Search for a full-rank subgroup modulo torsion, using the same candidates
/// as [`super::unit_candidates`]. The embeddings must belong to `ring`.
///
/// Double the number of candidates examined at each checkpoint, up to
/// `max_candidates`. Retain all relations so dependencies can span batches.
/// The first numerically full-rank basis may have index greater than one.
pub fn search_unit_basis(
    ring: &RingOfIntegers,
    embeddings: &CEmbeddings,
    prime_bound: usize,
    max_candidates: usize,
) -> Result<Vec<Vec<BigInt>>, SearchError> {
    let degree = ring.order().deg();
    if embeddings.real() + 2 * embeddings.complex() != degree {
        return Err(SearchError::Reduction(BasisError::IncompatibleEmbeddings));
    }
    let required = embeddings.real() + embeddings.complex() - 1;
    if required == 0 {
        return Ok(Vec::new());
    }
    if max_candidates == 0 {
        return Err(SearchError::InsufficientRank { found: 0, required });
    }

    let base = FactorBase::new(ring, prime_bound);
    let mut candidates = search_elements(degree);
    let mut examined = required.min(max_candidates);
    let mut relations = base
        .collect_relations(&mut candidates, examined, 0)
        .map_err(|e| SearchError::Relations(UnitError::Collection(e)))?;
    loop {
        let reduced = base
            .reduce_relations(&relations)
            .map_err(SearchError::Relations)?;
        let basis = unit_subgroup_basis(ring, embeddings, &reduced.unit_candidates)
            .map_err(SearchError::Reduction)?;
        if basis.len() == required {
            return Ok(basis);
        }
        if examined == max_candidates {
            return Err(SearchError::InsufficientRank {
                found: basis.len(),
                required,
            });
        }
        let next = examined.saturating_mul(2).min(max_candidates);
        base.extend_relations(&mut relations, candidates.by_ref().take(next - examined))
            .map_err(|e| SearchError::Relations(UnitError::Collection(e)))?;
        examined = next;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use num::{Complex, Signed};
    use number_theory_fields::{algebraic::Algebraic, polynomial::Polynomial};
    use std::f64::consts::SQRT_2;

    #[test]
    fn continues_after_a_torsion_only_batch() {
        let poly = Polynomial::from_raw(vec![(-2).into(), 0.into(), 1.into()]);
        let ring = RingOfIntegers::new(Algebraic::new(poly));
        let emb = CEmbeddings::new(&[SQRT_2, -SQRT_2], &[], ring.order());
        // The first candidate sqrt(2) only yields the relation (sqrt(2))^2 / 2 = 1.
        for limit in [0, 1] {
            assert_eq!(
                search_unit_basis(&ring, &emb, 2, limit),
                Err(SearchError::InsufficientRank {
                    found: 0,
                    required: 1
                })
            );
        }
        let basis = search_unit_basis(&ring, &emb, 2, 2).unwrap();
        assert_eq!(basis.len(), 1);
        assert_eq!(basis[0][0].abs(), 1.into());
        assert_eq!(basis[0][1].abs(), 1.into());
    }

    #[test]
    fn last_batch_respects_a_non_power_of_two_limit() {
        let poly = Polynomial::from_raw(vec![(-3).into(), 0.into(), 1.into()]);
        let ring = RingOfIntegers::new(Algebraic::new(poly));
        let root = 3.0_f64.sqrt();
        let emb = CEmbeddings::new(&[root, -root], &[], ring.order());
        // With no primes in the base, the first usable element is -2 + sqrt(3).
        assert_eq!(
            search_unit_basis(&ring, &emb, 1, 3),
            Err(SearchError::InsufficientRank {
                found: 0,
                required: 1
            })
        );
        let basis = search_unit_basis(&ring, &emb, 1, 4).unwrap();
        assert_eq!(basis, vec![vec![(-2).into(), 1.into()]]);
    }

    #[test]
    fn rank_zero_requires_no_search() {
        let poly = Polynomial::from_raw(vec![1.into(), 0.into(), 1.into()]);
        let ring = RingOfIntegers::new(Algebraic::new(poly));
        let emb = CEmbeddings::new(&[], &[Complex::new(0.0, 1.0)], ring.order());
        assert!(search_unit_basis(&ring, &emb, 0, 0).unwrap().is_empty());
    }
}
