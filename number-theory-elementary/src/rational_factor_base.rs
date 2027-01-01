use std::ops::Div;

use num::{BigInt, BigUint, Integer, One, ToPrimitive, Zero};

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

    /// Returns the exponents of `x` modulo 2^32 in the order of `primes()`.
    /// Returns `None` for nonpositive inputs or factors outside the base.
    /// For one, every exponent is zero.
    pub fn try_factor(&self, x: &BigInt) -> Option<Vec<u32>> {
        if x <= &BigInt::zero() {
            return None;
        }
        let mut exponents = vec![0u32; self.primes.len()];
        if let Some(word) = x.to_u64() {
            return factor_u64(word, &self.primes, &mut exponents).then_some(exponents);
        }
        let mut remaining = x.magnitude().clone();
        for (i, &prime) in self.primes.iter().enumerate() {
            if let Ok(small) = u32::try_from(prime) {
                if remainder_u32(&remaining, small) != 0 {
                    continue;
                }
                // Consuming the dividend lets scalar division reuse its storage.
                remaining = remaining.div(small);
                exponents[i] = 1;
            }
            let divisor = BigUint::from(prime);
            loop {
                if let Some(word) = remaining.to_u64() {
                    return factor_u64(word, &self.primes[i..], &mut exponents[i..])
                        .then_some(exponents);
                }
                let (quotient, remainder) = remaining.div_rem(&divisor);
                if !remainder.is_zero() {
                    break;
                }
                exponents[i] = exponents[i].wrapping_add(1);
                remaining = quotient;
            }
        }
        remaining.is_one().then_some(exponents)
    }
}

// Continue at the current prime, preserving any exponent already accumulated.
fn factor_u64(mut remaining: u64, primes: &[usize], exponents: &mut [u32]) -> bool {
    for (&prime, exponent) in primes.iter().zip(exponents) {
        let divisor = prime as u64;
        if remaining < divisor {
            break;
        }
        while remaining.is_multiple_of(divisor) {
            remaining /= divisor;
            *exponent = exponent.wrapping_add(1);
        }
    }
    remaining == 1
}

// Read base-2^32 digits most significant first. The partial remainder is
// smaller than the u32 divisor, so appending one digit always fits in u64.
fn remainder_u32(value: &BigUint, divisor: u32) -> u64 {
    value.iter_u32_digits().rev().fold(0, |remainder, digit| {
        ((remainder << 32) | u64::from(digit)) % u64::from(divisor)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scalar_remainder_matches_biguint_across_digit_boundaries() {
        for bits in [0, 31, 32, 33, 63, 64, 65, 127, 128, 129] {
            let power = BigUint::one() << bits as usize;
            for value in [&power - 1u32, power.clone(), &power + 1u32] {
                for divisor in [2, 3, 997, u32::MAX - 4, u32::MAX] {
                    assert_eq!(
                        BigUint::from(remainder_u32(&value, divisor)),
                        &value % divisor
                    );
                }
            }
        }
    }

    #[test]
    fn factor_across_u64_boundary() {
        let base = RationalFactorBase::new(5);
        for bits in [63usize, 64, 65, 130] {
            let power = BigInt::one() << bits;
            assert_eq!(base.try_factor(&power), Some(vec![bits as u32, 0, 0]));
            assert_eq!(
                base.try_factor(&(&power * 15)),
                Some(vec![bits as u32, 1, 1])
            );
            assert_eq!(base.try_factor(&(power * 7)), None);
        }
    }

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

    #[cfg(target_pointer_width = "64")]
    #[test]
    fn factors_with_a_prime_larger_than_u32() {
        let prime = 4_294_967_311usize;
        let base = RationalFactorBase {
            primes: vec![2, prime],
        };
        let x = BigInt::from(prime).pow(2) * 2;
        assert_eq!(base.try_factor(&x), Some(vec![1, 2]));
    }

    #[test]
    fn only_one_factors_over_an_empty_base() {
        let base = RationalFactorBase::new(1);
        assert_eq!(base.try_factor(&1.into()), Some(vec![]));
        assert_eq!(base.try_factor(&2.into()), None);
    }
}
