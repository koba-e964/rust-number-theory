use crate::algebraic::Algebraic;
use crate::integral_basis::find_integral_basis;
use crate::mult_table::MultTable;
use crate::order::Order;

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

    pub fn mult_table(&self) -> &MultTable {
        &self.mult_table
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::polynomial::Polynomial;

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
