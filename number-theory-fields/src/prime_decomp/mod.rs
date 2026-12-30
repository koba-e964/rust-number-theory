use num::{BigInt, One, Zero};

use crate::{ideal::Ideal, order, ring_of_integers::RingOfIntegers};

mod bl;
mod simple;

/// A factor P^e of pO_K, with N(P) = p^f.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PrimeIdealFactor<'mul> {
    pub ideal: Ideal<'mul>,
    /// The exponent e of P in pO_K.
    pub ramification_index: usize,
    /// The degree f of the residue field over F_p.
    pub residue_degree: usize,
}

/// Decomposes a positive rational prime `p` in the given ring of integers.
pub fn decompose<'mul>(ring: &'mul RingOfIntegers, p: &BigInt) -> Vec<PrimeIdealFactor<'mul>> {
    let theta = ring.theta();
    let int_basis = ring.order();
    let mult_table = ring.mult_table();
    // Z[theta] need not be an order for a non-monic polynomial.
    // In that case work directly in O_K / p O_K via its multiplication table.
    let factors = if !theta.min_poly.dat[theta.deg()].is_one()
        || (order::index(int_basis, &order::trivial_order_monic(theta)) % p).is_zero()
    {
        bl::decompose(mult_table, p)
    } else {
        simple::decompose(theta, int_basis, mult_table, p)
    };
    factors
        .into_iter()
        .map(|(ideal, ramification_index)| {
            let residue_degree = power_of_p_exponent(&ideal.norm(), p)
                .expect("the norm of an ideal above p must be a power of p");
            PrimeIdealFactor {
                ideal,
                ramification_index,
                residue_degree,
            }
        })
        .collect()
}

fn power_of_p_exponent(x: &BigInt, p: &BigInt) -> Option<usize> {
    if x <= &BigInt::zero() || p <= &BigInt::one() {
        return None;
    }
    let mut t = x.clone();
    let mut e = 0usize;
    while &t % p == BigInt::zero() {
        t /= p;
        e += 1;
    }
    if t.is_one() {
        Some(e)
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{algebraic::Algebraic, polynomial::Polynomial};
    use num::traits::Pow;

    fn check_decomposition(theta: Algebraic, p: BigInt, expected: &[(usize, usize)]) {
        let ring = RingOfIntegers::new(theta);
        let factors = decompose(&ring, &p);
        let mut degrees = vec![];
        let mut elem = vec![BigInt::zero(); ring.order().deg()];
        elem[0] = BigInt::one();
        let mut product = Ideal::principal(&elem, ring.mult_table());
        let mut total_degree = 0;
        for factor in factors {
            let e = factor.ramification_index;
            let f = factor.residue_degree;
            degrees.push((e, f));
            total_degree += e * f;
            assert_eq!(factor.ideal.norm(), p.clone().pow(f));
            for _ in 0..e {
                product = &product * &factor.ideal;
            }
        }
        degrees.sort_unstable();
        assert_eq!(degrees, expected);
        assert_eq!(total_degree, ring.order().deg());
        elem[0] = p;
        assert_eq!(product, Ideal::principal(&elem, ring.mult_table()));
    }

    #[test]
    fn non_monic_generator() {
        // 2 theta^2 = 1, so the integral basis is 1, 2 theta.
        for (p, expected) in [
            (2, vec![(2, 1)]),
            (3, vec![(1, 2)]),
            (7, vec![(1, 1), (1, 1)]),
        ] {
            let theta = Algebraic::new(Polynomial::from_raw(vec![(-1).into(), 0.into(), 2.into()]));
            check_decomposition(theta, p.into(), &expected);
        }
    }

    #[test]
    fn decompose_dispatches_to_bl_for_index_dividing_prime() {
        // 2 is inert in Q(sqrt(5)) and divides the index of Z[sqrt(5)].
        let theta = Algebraic::new(Polynomial::from_raw(vec![(-5).into(), 0.into(), 1.into()]));
        check_decomposition(theta, 2.into(), &[(1, 2)]);
    }

    #[test]
    fn split_prime_above_the_old_enumeration_limit() {
        // theta = 449i has index 449 in Z[i]. 449 = (20 + 7i)(20 - 7i).
        let theta = Algebraic::new(Polynomial::from_raw(vec![
            201601.into(),
            0.into(),
            1.into(),
        ]));
        check_decomposition(theta, 449.into(), &[(1, 1), (1, 1)]);
    }

    #[test]
    fn more_primes_than_residue_values() {
        // Dedekind's cubic: three distinct primes above 2.
        let theta = Algebraic::new(Polynomial::from_raw(vec![
            8.into(),
            (-2).into(),
            1.into(),
            1.into(),
        ]));
        check_decomposition(theta, 2.into(), &[(1, 1), (1, 1), (1, 1)]);
    }

    #[test]
    fn ramification_index_larger_than_characteristic() {
        // theta = 2 * cbrt(2). One Frobenius step cannot kill all nilpotents.
        let theta = Algebraic::new(Polynomial::from_raw(vec![
            (-16).into(),
            0.into(),
            0.into(),
            1.into(),
        ]));
        check_decomposition(theta, 2.into(), &[(3, 1)]);
    }

    #[test]
    fn split_into_two_quadratic_residue_fields() {
        // theta = 3 * zeta_8. The order of 3 modulo 8 is two.
        let theta = Algebraic::new(Polynomial::from_raw(vec![
            81.into(),
            0.into(),
            0.into(),
            0.into(),
            1.into(),
        ]));
        check_decomposition(theta, 3.into(), &[(1, 2), (1, 2)]);
    }

    #[test]
    fn decompose_dispatches_to_simple_for_non_dividing_prime() {
        let theta = Algebraic::new(Polynomial::from_raw(vec![(-5).into(), 0.into(), 1.into()]));
        check_decomposition(theta, 3.into(), &[(1, 2)]);
    }

    #[test]
    fn decompose_ramified_prime() {
        let theta = Algebraic::new(Polynomial::from_raw(vec![(-5).into(), 0.into(), 1.into()]));
        check_decomposition(theta, 5.into(), &[(2, 1)]);
    }

    #[test]
    fn decompose_cubic_x3_plus_9x_plus_1_at_3() {
        let theta = Algebraic::new(Polynomial::from_raw(vec![
            1.into(),
            9.into(),
            0.into(),
            1.into(),
        ]));
        check_decomposition(theta, 3.into(), &[(1, 1), (2, 1)]);
    }
}
