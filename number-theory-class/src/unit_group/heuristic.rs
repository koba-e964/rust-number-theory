use num::{BigInt, One, ToPrimitive};
use number_theory_fields::{
    embeddings::CEmbeddings, numerical_roots::try_find_roots_reim, polynomial::Polynomial,
    ring_of_integers::RingOfIntegers,
};

use super::{search_unit_basis, SearchError};
use crate::{
    regulator::{regulator, RegulatorError},
    roots_of_unity::{torsion_generator, TorsionGenerator},
};

/// A candidate decomposition of the unit group, without a completeness proof.
#[derive(Debug)]
pub struct HeuristicUnitGroup {
    /// The order of this generator is exact. Numerical enumeration may miss roots.
    pub torsion: TorsionGenerator,
    /// Candidate basis modulo torsion, in integral basis coordinates.
    pub free_basis: Vec<Vec<BigInt>>,
    /// Approximate regulator of the returned subgroup, possibly of index > 1.
    pub subgroup_regulator: f64,
}

#[derive(Debug, PartialEq, Eq)]
pub enum UnitGroupError {
    NonMonicPolynomial,
    NumericalEmbeddings,
    TorsionSearch,
    Search(SearchError),
    Regulator(RegulatorError),
}

/// Estimate the unit group of a ring defined by a monic irreducible polynomial.
///
/// Uses rational primes through `prime_bound` and tries at most `max_candidates`
/// elements as in [`search_unit_basis`]. Independence and completeness are
/// heuristic. In particular, increasing a bound need not improve a result
/// once the first full-rank subgroup is found.
///
/// ```
/// use number_theory_class::unit_group::heuristic_unit_group;
/// use number_theory_fields::{
///     algebraic::Algebraic, polynomial::Polynomial, ring_of_integers::RingOfIntegers,
/// };
///
/// let poly = Polynomial::from_raw(vec![(-2).into(), 0.into(), 1.into()]);
/// let ring = RingOfIntegers::new(Algebraic::new(poly));
/// let group = heuristic_unit_group(&ring, 2, 3).unwrap();
/// assert_eq!(group.torsion.order, 2);
/// assert_eq!(group.free_basis.len(), 1);
/// ```
pub fn heuristic_unit_group(
    ring: &RingOfIntegers,
    prime_bound: usize,
    max_candidates: usize,
) -> Result<HeuristicUnitGroup, UnitGroupError> {
    let poly = &ring.theta().min_poly;
    if !poly.coef_at(poly.deg()).is_one() {
        return Err(UnitGroupError::NonMonicPolynomial);
    }
    let coefficients = poly
        .dat
        .iter()
        .map(ToPrimitive::to_f64)
        .collect::<Option<Vec<_>>>()
        .ok_or(UnitGroupError::NumericalEmbeddings)?;
    let (real, complex) = try_find_roots_reim(Polynomial::from_raw(coefficients))
        .ok_or(UnitGroupError::NumericalEmbeddings)?;
    let embeddings = CEmbeddings::new(&real, &complex, ring.order());
    let torsion = torsion_generator(ring, &embeddings).ok_or(UnitGroupError::TorsionSearch)?;
    let free_basis = search_unit_basis(ring, &embeddings, prime_bound, max_candidates)
        .map_err(UnitGroupError::Search)?;
    let subgroup_regulator =
        regulator(&embeddings, &free_basis).map_err(UnitGroupError::Regulator)?;
    Ok(HeuristicUnitGroup {
        torsion,
        free_basis,
        subgroup_regulator,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use number_theory_fields::algebraic::Algebraic;

    fn quadratic(d: i32) -> RingOfIntegers {
        let poly = Polynomial::from_raw(vec![(-d).into(), 0.into(), 1.into()]);
        RingOfIntegers::new(Algebraic::new(poly))
    }

    #[test]
    fn real_quadratic_regulator() {
        let group = heuristic_unit_group(&quadratic(2), 2, 3).unwrap();
        assert!((group.subgroup_regulator - 2.0_f64.sqrt().ln_1p()).abs() < 1e-12);
    }

    #[test]
    fn gaussian_integers_need_no_search() {
        let group = heuristic_unit_group(&quadratic(-1), 0, 0).unwrap();
        assert_eq!(group.torsion.order, 4);
        assert!(group.free_basis.is_empty());
        assert_eq!(group.subgroup_regulator, 1.0);
    }

    #[test]
    fn insufficient_rank_propagates() {
        assert_eq!(
            heuristic_unit_group(&quadratic(2), 2, 1).unwrap_err(),
            UnitGroupError::Search(SearchError::InsufficientRank {
                found: 0,
                required: 1
            })
        );
    }
}
