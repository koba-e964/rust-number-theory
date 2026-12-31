use crate::primes;

/// The rational primes up to an inclusive bound, stored in increasing order.
///
/// ```
/// use number_theory_elementary::RationalFactorBase;
///
/// let base = RationalFactorBase::new(7);
/// assert_eq!(base.primes(), &[2, 3, 5, 7]);
/// assert!(RationalFactorBase::new(1).primes().is_empty());
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RationalFactorBase {
    primes: Vec<usize>,
}

impl RationalFactorBase {
    /// Collects all primes less than or equal to `bound`.
    pub fn new(bound: usize) -> Self {
        Self {
            primes: primes(bound),
        }
    }

    /// Borrows the primes in increasing order.
    pub fn primes(&self) -> &[usize] {
        &self.primes
    }
}
