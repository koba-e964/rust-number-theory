mod generation;
pub use generation::{minkowski_bound, verify_generation_for_bound, GenerationCheck};

use num::BigInt;
use number_theory_elementary::primes;

use number_theory_fields::{
    prime_decomp::{decompose, PrimeIdealFactor},
    ring_of_integers::RingOfIntegers,
};

/// Decompositions of small rational primes, grouped in increasing prime order.
pub struct FactorBase<'mul> {
    pub(crate) ring: &'mul RingOfIntegers,
    bound: usize,
    groups: Vec<(BigInt, Vec<PrimeIdealFactor<'mul>>)>,
}

impl<'mul> FactorBase<'mul> {
    /// Includes every factor returned by [`decompose`] for primes p <= bound.
    /// The bound applies to p, so a factor's norm can exceed it.
    ///
    /// Requires a monic defining polynomial, as does [`decompose`].
    pub fn new(ring: &'mul RingOfIntegers, bound: usize) -> Self {
        let groups = primes(bound)
            .into_iter()
            .map(|p| {
                let p = BigInt::from(p);
                let factors = decompose(ring, &p);
                (p, factors)
            })
            .collect();
        Self {
            ring,
            bound,
            groups,
        }
    }

    /// Number of columns in a relation matrix over this factor base.
    pub fn column_count(&self) -> usize {
        self.groups.iter().map(|(_, factors)| factors.len()).sum()
    }

    /// Yields each rational prime, its first column, and its factors in column order.
    pub fn decompositions(
        &self,
    ) -> impl Iterator<Item = (&BigInt, usize, &[PrimeIdealFactor<'mul>])> {
        self.groups.iter().scan(0, |offset, (p, factors)| {
            let start = *offset;
            *offset += factors.len();
            Some((p, start, factors.as_slice()))
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use number_theory_fields::{algebraic::Algebraic, polynomial::Polynomial};

    fn gaussian_integers() -> RingOfIntegers {
        RingOfIntegers::new(Algebraic::new(Polynomial::from_raw(vec![
            1.into(),
            0.into(),
            1.into(),
        ])))
    }

    #[test]
    fn columns_follow_rational_primes_including_split_factors() {
        let ring = gaussian_integers();
        let base = FactorBase::new(&ring, 7);
        // In Z[i], 2 ramifies, 3 and 7 are inert, and 5 splits.
        let groups: Vec<_> = base.decompositions().collect();
        let columns: Vec<_> = groups
            .iter()
            .map(|(p, start, factors)| ((*p).clone(), *start, factors.len()))
            .collect();
        assert_eq!(
            columns,
            vec![
                (2.into(), 0, 1),
                (3.into(), 1, 1),
                (5.into(), 2, 2),
                (7.into(), 4, 1),
            ]
        );
        assert_eq!(base.column_count(), 5);
        assert_eq!(groups[0].2[0].ramification_index, 2);
        assert_eq!(groups[3].2[0].ideal.norm(), 49.into());
    }

    #[test]
    fn split_prime_dividing_the_index_has_two_columns() {
        // In Q(sqrt(17)), 2 splits and divides the index of Z[sqrt(17)].
        let ring = RingOfIntegers::new(Algebraic::new(Polynomial::from_raw(vec![
            (-17).into(),
            0.into(),
            1.into(),
        ])));
        let base = FactorBase::new(&ring, 2);
        let (p, start, factors) = base.decompositions().next().unwrap();
        assert_eq!(p, &BigInt::from(2));
        assert_eq!(start, 0);
        assert_eq!(base.column_count(), 2);
        assert_eq!(factors.len(), 2);
        assert_ne!(factors[0].ideal, factors[1].ideal);
        assert!(factors.iter().all(|factor| factor.ideal.norm() == *p));
    }

    #[test]
    fn bound_below_two_gives_no_columns() {
        let ring = gaussian_integers();
        let base = FactorBase::new(&ring, 1);
        assert_eq!(base.column_count(), 0);
        assert!(base.decompositions().next().is_none());
    }
}
