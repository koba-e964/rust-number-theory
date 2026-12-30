use num::{BigInt, Integer, One, Signed, Zero};
use std::fmt;

mod round2;

use crate::algebraic::Algebraic;
use crate::order::{non_monic_initial_order, Order};
use crate::{factorize, prime};

/// Finds an integral basis of Q(theta).
pub fn find_integral_basis(theta: &Algebraic) -> Order {
    let o = non_monic_initial_order(theta);
    let disc = o.discriminant(theta);
    let disc_fac = factorize::factorize(&disc.abs());
    maximal_order(theta, o, &disc_fac)
}

#[derive(Debug, PartialEq, Eq)]
pub enum FactorizationError {
    InvalidPrime(BigInt),
    ZeroExponent(BigInt),
    DuplicatePrime(BigInt),
    DiscriminantMismatch,
}

impl fmt::Display for FactorizationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidPrime(p) => write!(f, "{p} is not a prime"),
            Self::ZeroExponent(p) => write!(f, "the exponent of {p} must be positive"),
            Self::DuplicatePrime(p) => write!(f, "duplicate prime {p}"),
            Self::DiscriminantMismatch => write!(
                f,
                "the prime powers must multiply to the absolute discriminant of the initial order"
            ),
        }
    }
}

impl std::error::Error for FactorizationError {}

/// Find an integral basis using the complete factorization of the absolute
/// discriminant of the defining polynomial, before enlarging the initial order.
/// Supply distinct primes with positive exponents in any order. For discriminant
/// ±1 use an empty slice. This checks the product exactly and screens the supplied
/// primes with a probabilistic test. The caller is responsible for primality.
///
/// ```
/// use number_theory_fields::{algebraic::Algebraic, polynomial::Polynomial,
///     integral_basis::find_integral_basis_with_factorization};
/// // x² + 36 has discriminant -144, while Q(i) has discriminant -4.
/// let theta = Algebraic::new(Polynomial::from_raw(vec![36.into(), 0.into(), 1.into()]));
/// let order = find_integral_basis_with_factorization(&theta, &[(2.into(), 4), (3.into(), 2)])?;
/// assert_eq!(order.discriminant(&theta), (-4).into());
/// # Ok::<(), number_theory_fields::integral_basis::FactorizationError>(())
/// ```
pub fn find_integral_basis_with_factorization(
    theta: &Algebraic,
    factors: &[(BigInt, u64)],
) -> Result<Order, FactorizationError> {
    let order = non_monic_initial_order(theta);
    let mut remaining = order.discriminant(theta).abs();
    if remaining.is_zero() {
        return Err(FactorizationError::DiscriminantMismatch);
    }
    let mut factors = factors.to_vec();
    factors.sort_unstable();
    for (i, (p, e)) in factors.iter().enumerate() {
        if p <= &BigInt::one() {
            return Err(FactorizationError::InvalidPrime(p.clone()));
        }
        if *e == 0 {
            return Err(FactorizationError::ZeroExponent(p.clone()));
        }
        if i > 0 && factors[i - 1].0 == *p {
            return Err(FactorizationError::DuplicatePrime(p.clone()));
        }
        // Divide out the supplied factors so a bogus exponent cannot cause
        // an unbounded allocation for p^e.
        for _ in 0..*e {
            let (quotient, remainder) = remaining.div_rem(p);
            if !remainder.is_zero() {
                return Err(FactorizationError::DiscriminantMismatch);
            }
            remaining = quotient;
        }
    }
    if !remaining.is_one() {
        return Err(FactorizationError::DiscriminantMismatch);
    }
    for (p, _) in &factors {
        if !prime::is_prime(p) {
            return Err(FactorizationError::InvalidPrime(p.clone()));
        }
    }
    Ok(maximal_order(theta, order, &factors))
}

fn maximal_order(theta: &Algebraic, mut o: Order, disc_fac: &[(BigInt, u64)]) -> Order {
    // The exact products only depend on the order, not on the prime.
    let mut products = None;
    for &(ref p, mut e) in disc_fac {
        while e >= 2 {
            let table = products.get_or_insert_with(|| round2::Products::new(theta, &o));
            let Some((new_o, howmany)) = round2::one_step(table, p) else {
                break;
            };
            e -= 2 * howmany;
            o = new_o;
            products = None;
        }
    }
    o
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::polynomial::Polynomial;
    use crate::ring_of_integers::RingOfIntegers;

    #[test]
    fn supplied_factors_match_automatic_basis() {
        for (coefficients, factors) in [
            (vec![36, 0, 1], vec![(3, 2), (2, 4)]),
            (vec![-1, 0, 2], vec![(2, 3)]),
            (vec![-7, 0, 0, 1], vec![(3, 3), (7, 2)]),
            (vec![1, 1], vec![]),
        ] {
            let theta = Algebraic::new(Polynomial::from_raw(
                coefficients.into_iter().map(BigInt::from).collect(),
            ));
            let factors: Vec<_> = factors
                .into_iter()
                .map(|(p, e)| (BigInt::from(p), e))
                .collect();
            assert_eq!(
                find_integral_basis_with_factorization(&theta, &factors).unwrap(),
                find_integral_basis(&theta)
            );
        }
    }

    #[test]
    fn known_large_prime_skips_trial_division() {
        // The discriminant of x² + x + (p+1)/4 is -p and is square-free.
        let p = (BigInt::one() << 127usize) - BigInt::one();
        let theta = Algebraic::new(Polynomial::from_raw(vec![
            (&p + BigInt::one()) / 4,
            1.into(),
            1.into(),
        ]));
        let ring =
            RingOfIntegers::with_discriminant_factorization(theta, &[(p.clone(), 1)]).unwrap();
        assert_eq!(ring.order().discriminant(ring.theta()), -p);
        assert_eq!(ring.order(), &non_monic_initial_order(ring.theta()));
    }

    #[test]
    fn rejects_invalid_discriminant_factors() {
        use FactorizationError::*;
        let theta = Algebraic::new(Polynomial::from_raw(vec![36.into(), 0.into(), 1.into()]));
        for (factors, error) in [
            (vec![], DiscriminantMismatch),
            (vec![(2, 2)], DiscriminantMismatch), // field discriminant
            (vec![(2, u64::MAX)], DiscriminantMismatch),
            (vec![(2, 4), (3, 1)], DiscriminantMismatch),
            (vec![(2, 2), (2, 2), (3, 2)], DuplicatePrime(2.into())),
            (vec![(2, 0)], ZeroExponent(2.into())),
            (vec![(0, 1)], InvalidPrime(0.into())),
            (vec![(1, 1)], InvalidPrime(1.into())),
            (vec![(-2, 4), (3, 2)], InvalidPrime((-2).into())),
            (vec![(4, 2), (3, 2)], InvalidPrime(4.into())),
        ] {
            let factors: Vec<_> = factors
                .into_iter()
                .map(|(p, e)| (BigInt::from(p), e))
                .collect();
            assert_eq!(
                find_integral_basis_with_factorization(&theta, &factors),
                Err(error)
            );
        }
    }

    #[test]
    fn repeated_enlargements_then_a_different_prime() {
        // Z[12i] -> Z[6i] -> Z[3i]. The next 2-step leaves Z[3i]
        // unchanged, so the 3-step can reuse its exact products.
        let theta = Algebraic::new(Polynomial::from_raw(vec![144.into(), 0.into(), 1.into()]));
        let order = find_integral_basis(&theta);
        assert_eq!(
            order.basis_nth(1),
            vec![
                num::BigRational::from_integer(0.into()),
                num::BigRational::new(1.into(), 12.into())
            ]
        );
        assert_eq!(order.discriminant(&theta), (-4).into());
    }

    #[test]
    fn find_integral_basis_works_0() {
        let p = Polynomial::from_raw(vec![
            5.into(),
            6.into(),
            (-7).into(),
            6.into(),
            (-7).into(),
            6.into(),
        ]);
        let theta = Algebraic::new(p);
        let order = find_integral_basis(&theta);
        assert_eq!(order.discriminant(&theta), 7601837.into());
    }

    #[test]
    fn find_integral_basis_works_1() {
        // theta = -1+6i
        let p = Polynomial::from_raw(vec![37.into(), 2.into(), 1.into()]);
        let theta = Algebraic::new(p);
        let order = find_integral_basis(&theta);
        // Z_{Q(theta)} = Z[i]
        assert_eq!(order.discriminant(&theta), (-4).into());
    }

    #[test]
    fn find_integral_basis_works_seq3() {
        let p = Polynomial::from_raw(vec![4.into(), 3.into(), 2.into(), 1.into()]);
        let theta = Algebraic::new(p);
        let order = find_integral_basis(&theta);
        assert_eq!(order.discriminant(&theta), (-200).into());
    }

    #[test]
    fn find_integral_basis_works_seq4() {
        let p = Polynomial::from_raw(vec![5.into(), 4.into(), 3.into(), 2.into(), 1.into()]);
        let theta = Algebraic::new(p);
        let order = find_integral_basis(&theta);
        assert_eq!(order.discriminant(&theta), 10800.into());
    }

    #[test]
    fn find_integral_basis_works_seq5() {
        let p = Polynomial::from_raw(vec![
            6.into(),
            5.into(),
            4.into(),
            3.into(),
            2.into(),
            1.into(),
        ]);
        let theta = Algebraic::new(p);
        let order = find_integral_basis(&theta);
        assert_eq!(order.discriminant(&theta), 1037232.into());
    }

    #[test]
    fn find_integral_basis_works_seq6() {
        let p = Polynomial::from_raw(vec![
            7.into(),
            6.into(),
            5.into(),
            4.into(),
            3.into(),
            2.into(),
            1.into(),
        ]);
        let theta = Algebraic::new(p);
        let order = find_integral_basis(&theta);
        assert_eq!(order.discriminant(&theta), (-9834496).into());
    }

    #[test]
    fn find_integral_basis_works_seq7() {
        let p = Polynomial::from_raw(vec![
            8.into(),
            7.into(),
            6.into(),
            5.into(),
            4.into(),
            3.into(),
            2.into(),
            1.into(),
        ]);
        let theta = Algebraic::new(p);
        let order = find_integral_basis(&theta);
        assert_eq!(order.discriminant(&theta), (-241864704).into());
    }

    #[test]
    fn find_integral_basis_works_seq8() {
        let p = Polynomial::from_raw(vec![
            9.into(),
            8.into(),
            7.into(),
            6.into(),
            5.into(),
            4.into(),
            3.into(),
            2.into(),
            1.into(),
        ]);
        let theta = Algebraic::new(p);
        let order = find_integral_basis(&theta);
        assert_eq!(order.discriminant(&theta), 1180980000000u64.into());
    }

    #[test]
    fn find_integral_basis_works_seq10() {
        let p = Polynomial::from_raw(vec![
            11.into(),
            10.into(),
            9.into(),
            8.into(),
            7.into(),
            6.into(),
            5.into(),
            4.into(),
            3.into(),
            2.into(),
            1.into(),
        ]);
        let theta = Algebraic::new(p);
        let order = find_integral_basis(&theta);
        assert_eq!(order.discriminant(&theta), (-8640974550472704i64).into());
    }
}
