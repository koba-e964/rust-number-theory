use crate::algebraic::Algebraic;
use crate::integral_basis::{
    find_integral_basis, find_integral_basis_with_factorization, FactorizationError,
};
use crate::mult_table::MultTable;
use crate::order::Order;
use crate::polynomial::{div_rem_bigrational, Polynomial};
use num::{BigInt, BigRational, Signed};

/// The maximal order of Q(theta) and its multiplication table in the same basis.
pub struct RingOfIntegers {
    theta: Algebraic,
    order: Order,
    mult_table: MultTable,
}

impl RingOfIntegers {
    /// Computes the ring of integers from a field generator created with
    /// [`Algebraic::new`] from an irreducible polynomial.
    pub fn new(theta: Algebraic) -> Self {
        let order = find_integral_basis(&theta);
        Self::from_order(theta, order)
    }

    /// Like [`Self::new`], using the defining polynomial's discriminant
    /// factorization. See [`find_integral_basis_with_factorization`] for the
    /// input requirements and the probabilistic primality check.
    pub fn with_discriminant_factorization(
        theta: Algebraic,
        factors: &[(BigInt, u64)],
    ) -> Result<Self, FactorizationError> {
        let order = find_integral_basis_with_factorization(&theta, factors)?;
        Ok(Self::from_order(theta, order))
    }

    fn from_order(theta: Algebraic, order: Order) -> Self {
        let mult_table = order.get_mult_table(&theta);
        Self {
            theta,
            order,
            mult_table,
        }
    }

    pub fn theta(&self) -> &Algebraic {
        &self.theta
    }

    pub fn order(&self) -> &Order {
        &self.order
    }

    /// Return the numbers of real embeddings and complex conjugate pairs.
    /// Count real roots by Sturm sign variations at -∞ and +∞, using
    /// exact arithmetic on the square-free defining polynomial.
    pub fn signature(&self) -> (usize, usize) {
        let poly = &self.theta.min_poly;
        let rational = |p: &Polynomial<num::BigInt>| {
            Polynomial::from_raw(
                p.dat
                    .iter()
                    .cloned()
                    .map(BigRational::from_integer)
                    .collect(),
            )
        };
        let mut a = rational(poly);
        let mut b = rational(&poly.differential());
        let mut minus = 0;
        let mut plus = 0;
        while !b.dat.is_empty() {
            let change = a.dat[a.deg()].is_negative() != b.dat[b.deg()].is_negative();
            plus += usize::from(change);
            // At -∞ the sign flips for odd degrees.
            minus += usize::from(change ^ ((a.deg() - b.deg()) % 2 == 1));
            let remainder = div_rem_bigrational(&a, &b).1;
            a = b;
            b = -remainder;
        }
        let real = minus - plus;
        (real, (poly.deg() - real) / 2)
    }

    pub fn mult_table(&self) -> &MultTable {
        &self.mult_table
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_signatures_include_sturm_degree_drops() {
        for (coefficients, expected) in [
            (vec![1, 1], (1, 0)),
            (vec![1, -3, 0, 1], (3, 0)),
            (vec![-7, 0, 0, 1], (1, 1)),
            (vec![1, 0, 0, 0, 1], (0, 2)),
            (vec![-2, 0, 0, 0, 1], (2, 1)),
        ] {
            let poly = Polynomial::from_raw(coefficients.into_iter().map(Into::into).collect());
            let ring = RingOfIntegers::new(Algebraic::new(poly));
            assert_eq!(ring.signature(), expected);
        }
    }

    #[test]
    fn multiplication_uses_the_maximal_order_basis() {
        // Z[sqrt(5)] has index 2 in the ring of integers.
        let poly = Polynomial::from_raw(vec![(-5).into(), 0.into(), 1.into()]);
        let ring = RingOfIntegers::new(Algebraic::new(poly));
        assert_eq!(ring.order().discriminant(ring.theta()), 5.into());

        let theta = ring.order().to_z_basis_int(ring.theta());
        assert_eq!(
            ring.mult_table().mul(&theta, &theta),
            vec![5.into(), 0.into()]
        );
    }
}
