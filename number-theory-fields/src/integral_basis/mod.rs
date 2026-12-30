use num::Signed;

mod round2;

use crate::algebraic::Algebraic;
use crate::factorize;
use crate::order::{non_monic_initial_order, Order};

/// Finds an integral basis of Q(theta).
pub fn find_integral_basis(theta: &Algebraic) -> Order {
    let mut o = non_monic_initial_order(theta);
    let disc = o.discriminant(theta);
    let disc_fac = factorize::factorize(&disc.abs());
    // The exact products only depend on the order, not on the prime.
    let mut products = None;
    for &(ref p, mut e) in &disc_fac {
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
