use num::{BigInt, One, Zero};
use number_theory_fields::{
    embeddings::CEmbeddings, mult_table::MultTable, ring_of_integers::RingOfIntegers,
};
use number_theory_linear::cholesky::Cholesky;
use number_theory_linear::lll;

const DEFAULT_MARGIN: f64 = 0.0625;

/// A root of unity in integral basis coordinates and its exact order.
#[derive(Debug, PartialEq, Eq)]
pub struct TorsionGenerator {
    pub generator: Vec<BigInt>,
    pub order: usize,
}

/// Find a generator of the roots of unity using embeddings of the given ring.
/// In totally imaginary fields enumeration is numerical. The order is verified
/// exactly, but completeness of the enumeration is not certified.
/// Returns None on a dimension mismatch or if no candidate has the expected order.
pub fn torsion_generator(ring: &RingOfIntegers, emb: &CEmbeddings) -> Option<TorsionGenerator> {
    let table = ring.mult_table();
    if emb.real() + 2 * emb.complex() != table.deg() {
        return None;
    }
    if emb.real() > 0 {
        // A real embedding sends every root of unity to 1 or -1.
        let mut generator = vec![BigInt::zero(); table.deg()];
        generator[0] = -BigInt::one();
        return Some(TorsionGenerator {
            generator,
            order: 2,
        });
    }
    let candidates = roots_up_to_sign(emb, DEFAULT_MARGIN);
    let order = 2 * candidates.len();
    for root in candidates {
        // For instance, a primitive third root may represent a sixth root.
        let negative = root.iter().map(|x| -x).collect();
        for generator in [root, negative] {
            if torsion_order(table, &generator) == Some(order) {
                return Some(TorsionGenerator { generator, order });
            }
        }
    }
    None
}

pub(crate) fn torsion_order(table: &MultTable, unit: &[BigInt]) -> Option<usize> {
    // For a primitive m-th root, phi(m) <= n and phi(m)^2 >= m/2.
    let mut power = unit.to_vec();
    for order in 1..=2 * table.deg() * table.deg() {
        if power[0].is_one() && power[1..].iter().all(Zero::is_zero) {
            return Some(order);
        }
        power = table.mul(&power, unit);
    }
    None
}

/// Count the roots of unity. Totally imaginary fields use numerical enumeration.
pub fn find_muk(emb: &CEmbeddings) -> usize {
    find_muk_with_margin(emb, DEFAULT_MARGIN)
}

fn find_muk_with_margin(emb: &CEmbeddings, margin: f64) -> usize {
    if emb.real() > 0 {
        return 2;
    }
    2 * roots_up_to_sign(emb, margin).len()
}

#[allow(clippy::many_single_char_names, clippy::needless_range_loop)]
fn roots_up_to_sign(emb: &CEmbeddings, margin: f64) -> Vec<Vec<BigInt>> {
    let s = emb.complex();
    let n = 2 * s;
    let mut basis = vec![vec![0.0; n]; n];
    let sqrt2 = 2.0f64.sqrt();
    for i in 0..s {
        for j in 0..n {
            let val = emb.get(i, j);
            basis[j][2 * i] = val.re * sqrt2;
            basis[j][2 * i + 1] = val.im * sqrt2;
        }
    }
    let (lll, h) = lll(&basis);
    let mut q = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                q[i][j] += lll[i][k] * lll[j][k];
            }
        }
    }
    let cho = Cholesky::find(&q);
    let vecs = cho.find_short_vectors(n as f64 + margin);
    let mut roots = Vec::new();
    for (_sqdist, num) in vecs {
        let num: Vec<BigInt> = num.into_iter().map(BigInt::from).collect();
        let mut num_conv = vec![BigInt::zero(); n];
        for i in 0..n {
            for j in 0..n {
                num_conv[j] += &num[i] * &h[i][j];
            }
        }
        let mut ok = true;
        for i in 0..s {
            let val = emb.compute(i, &num_conv);
            let sqnorm = val.norm_sqr();
            if !sqnorm.is_finite() || (sqnorm - 1.0).abs() >= 1e-9 {
                ok = false;
            }
        }
        if ok {
            roots.push(num_conv);
        }
    }
    roots
}

#[cfg(test)]
mod tests {
    use super::*;
    use num::ToPrimitive;
    use number_theory_fields::algebraic::Algebraic;
    use number_theory_fields::integral_basis::find_integral_basis;
    use number_theory_fields::numerical_roots::find_roots_reim;
    use number_theory_fields::polynomial::Polynomial;

    fn find_muk_from_polynomial(poly_vec: &[BigInt]) -> usize {
        let poly = Polynomial::from_raw(poly_vec.to_vec());
        let poly_complex =
            Polynomial::from_raw(poly_vec.iter().map(|b| b.to_f64().unwrap()).collect());
        let theta = Algebraic::new(poly);
        let o = find_integral_basis(&theta);

        // Find embeddings and roots of unity
        let (roots_re, roots_im) = find_roots_reim(poly_complex);
        let basis = CEmbeddings::new(&roots_re, &roots_im, &o);
        find_muk_with_margin(&basis, 5.0)
    }

    #[test]
    fn real_embedding_forces_order_two() {
        let poly = Polynomial::from_raw(vec![1.into(), 1.into()]);
        let ring = RingOfIntegers::new(Algebraic::new(poly));
        let emb = CEmbeddings::new(&[-1.0], &[], ring.order());
        assert_eq!(find_muk(&emb), 2);
        let result = torsion_generator(&ring, &emb).unwrap();
        assert_eq!(result.generator, vec![(-1).into()]);
        assert_eq!(result.order, 2);
    }

    #[test]
    fn generators_have_the_expected_exact_order() {
        use num::Complex;
        use std::f64::consts::PI;
        for (coefficients, expected) in [
            (vec![1, 0, 1], 4),
            (vec![1, 1, 1], 6),
            (vec![1, 0, 0, 0, 1], 8),
            (vec![1, 1, 1, 1, 1], 10),
        ] {
            let poly = Polynomial::from_raw(coefficients.into_iter().map(BigInt::from).collect());
            let ring = RingOfIntegers::new(Algebraic::new(poly));
            let roots = match expected {
                4 => vec![Complex::new(0.0, 1.0)],
                6 => vec![Complex::from_polar(1.0, 2.0 * PI / 3.0)],
                8 => vec![
                    Complex::from_polar(1.0, PI / 4.0),
                    Complex::from_polar(1.0, 3.0 * PI / 4.0),
                ],
                _ => vec![
                    Complex::from_polar(1.0, 2.0 * PI / 5.0),
                    Complex::from_polar(1.0, 4.0 * PI / 5.0),
                ],
            };
            let emb = CEmbeddings::new(&[], &roots, ring.order());
            let result = torsion_generator(&ring, &emb).unwrap();
            assert_eq!(result.order, expected);
            let mut power = vec![BigInt::zero(); ring.order().deg()];
            power[0] = BigInt::one();
            let identity = power.clone();
            for _ in 1..expected {
                power = ring.mult_table().mul(&power, &result.generator);
                assert_ne!(power, identity);
            }
            assert_eq!(ring.mult_table().mul(&power, &result.generator), identity);
        }
    }

    #[test]
    fn find_muk_works_for_gaussian_ints() {
        // X^2 + 1. The ring of integers of Q(i) is Z[i].
        let poly_vec: Vec<BigInt> = vec![1.into(), 0.into(), 1.into()];
        let muk = find_muk_from_polynomial(&poly_vec);
        // It has four roots of unity, generated by i.
        assert_eq!(muk, 4);
    }

    #[test]
    fn find_muk_works_for_eisenstein_ints() {
        // X^2 + 3. The ring of integers of Q(sqrt(-3)) is Z[omega].
        let poly_vec: Vec<BigInt> = vec![3.into(), 0.into(), 1.into()];
        let muk = find_muk_from_polynomial(&poly_vec);
        // It has six roots of unity, generated by 1+omega.
        assert_eq!(muk, 6);
    }

    #[test]
    fn find_muk_works_for_qz8() {
        // The minimal polynomial of sqrt(2)+i. The ring of integers of Q(sqrt(2)+i)=Q(zeta_8) is Z[zeta_8].
        let poly_vec: Vec<BigInt> = vec![9.into(), 0.into(), (-2).into(), 0.into(), 1.into()];
        let muk = find_muk_from_polynomial(&poly_vec);
        // It has eight roots of unity, generated by zeta_8.
        assert_eq!(muk, 8);
    }

    #[test]
    fn find_muk_works_extra() {
        // The minimal polynomial of cbrt(2)+sqrt(-3). The ring of integers contains Z[omega].
        let poly_vec: Vec<BigInt> = vec![
            31.into(),
            36.into(),
            27.into(),
            (-4).into(),
            9.into(),
            0.into(),
            1.into(),
        ];
        let muk = find_muk_from_polynomial(&poly_vec);
        // It has six roots of unity, generated by 1+omega.
        assert_eq!(muk, 6);
    }

    #[test]
    fn find_muk_works_for_cubic() {
        // The minimal polynomial of cbrt(7).
        let poly_vec: Vec<BigInt> = vec![(-7).into(), 0.into(), 0.into(), 1.into()];
        let muk = find_muk_from_polynomial(&poly_vec);
        // It has two roots of unity, generated by -1.
        assert_eq!(muk, 2);
    }
}
