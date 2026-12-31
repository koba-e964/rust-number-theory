use num::{BigInt, Integer, One, Zero};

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

    /// Returns exponents in the order of `primes()` whose prime powers multiply to `x`.
    /// Returns `None` for nonpositive inputs, factors outside the base, or exponents
    /// that do not fit in a `u32`. For one, every exponent is zero.
    pub fn try_factor(&self, x: &BigInt) -> Option<Vec<u32>> {
        if x <= &BigInt::zero() {
            return None;
        }
        let mut remaining = x.clone();
        let mut exponents = vec![0u32; self.primes.len()];
        for (&prime, exponent) in self.primes.iter().zip(&mut exponents) {
            if remaining.is_one() {
                break;
            }
            let divisor = BigInt::from(prime);
            loop {
                let (quotient, remainder) = remaining.div_rem(&divisor);
                if !remainder.is_zero() {
                    break;
                }
                *exponent = exponent.checked_add(1)?;
                remaining = quotient;
            }
        }
        remaining.is_one().then_some(exponents)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn factors_in_base_order() {
        let base = RationalFactorBase::new(7);
        let x = (BigInt::one() << 130) * 25;
        assert_eq!(base.try_factor(&x), Some(vec![130, 0, 2, 0]));
        assert_eq!(base.try_factor(&1.into()), Some(vec![0; 4]));
        for x in [0, -2, 11, 22] {
            assert_eq!(base.try_factor(&x.into()), None);
        }
    }

    #[test]
    fn only_one_factors_over_an_empty_base() {
        let base = RationalFactorBase::new(1);
        assert_eq!(base.try_factor(&1.into()), Some(vec![]));
        assert_eq!(base.try_factor(&2.into()), None);
    }
}
