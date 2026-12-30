use num::{BigInt, BigRational, One, Zero};
use std::ops::{AddAssign, Mul, RemAssign};

use crate::algebraic::Algebraic;
use crate::order::Order;
use crate::polynomial::Polynomial;
use number_theory_linear::hnf::HNF;

pub(super) struct Products {
    basis: Vec<Vec<BigRational>>,
    // Row i stores the coordinates of w_i * w_j for j <= i.
    rows: Vec<Vec<Vec<BigInt>>>,
}

impl Products {
    pub(super) fn new(theta: &Algebraic, order: &Order) -> Self {
        let basis = order.basis();
        let elements: Vec<_> = basis.iter().map(|row| create_num(row, theta)).collect();
        let mut rows = Vec::with_capacity(basis.len());
        for (i, right) in elements.iter().enumerate() {
            let mut row = Vec::with_capacity(i + 1);
            // Algebraic multiplication iterates over the left polynomial.
            for left in &elements[..=i] {
                let prod = left * right;
                let mut coords = prod.expr.dat;
                coords.resize_with(basis.len(), BigRational::zero);
                solve_in_basis(&basis, &mut coords);
                assert!(coords.iter().all(BigRational::is_integer));
                row.push(coords.iter().map(|x| x.numer().clone()).collect());
            }
            rows.push(row);
        }
        Self { basis, rows }
    }
}

/// Return the larger order and the p-adic valuation of its index, if any.
#[allow(clippy::needless_range_loop)]
pub(super) fn one_step(products: &Products, p: &BigInt) -> Option<(Order, u64)> {
    let basis = &products.basis;
    let deg = basis.len();
    // I_p
    // pow should be a power of p and >= deg.
    let mut pow = BigInt::one();
    while pow < BigInt::from(deg) {
        pow *= p;
    }

    // Reduction modulo p² also suffices for the Frobenius calculation mod p.
    let p2 = p * p;
    let mut table = vec![vec![Vec::new(); deg]; deg];
    for (i, row) in products.rows.iter().enumerate() {
        for (j, coords) in row.iter().enumerate() {
            table[i][j] = coords.iter().map(|x| x % &p2).collect();
            if i != j {
                table[j][i] = table[i][j].clone();
            }
        }
    }

    // phi(w_i)
    let mut frobenius = Vec::with_capacity(2 * deg);
    for i in 0..deg {
        let mut val: Vec<BigInt> = vec![BigInt::zero(); deg];
        val[i] = BigInt::one();
        frobenius.push(pow_mod_p::<BigInt>(&val, &pow, &table, p));
    }
    // I_p + pO in terms of O's basis
    for i in 0..deg {
        let mut row = vec![BigInt::zero(); deg];
        row[i] = p.clone();
        frobenius.push(row);
    }
    // I_p in terms of O's basis
    let mut i_p = HNF::new(&HNF::kernel(&frobenius)).into_vecs();
    let i_p_len = i_p.len();
    for row in i_p.iter_mut() {
        row.truncate(deg);
    }

    // U_p
    let mut u_p = i_p.clone();

    for i in 0..i_p_len {
        // U_p is contained in I_p, so (pO) U_p is already in p I_p.
        if i_p[i].iter().all(|x| (x % p).is_zero()) {
            continue;
        }
        // U_p eta[i] + pI_p in terms of O's basis
        let mut tmp_basis = vec![vec![]; u_p.len() + i_p_len];
        for j in 0..u_p.len() {
            // Find eta[i] * eta[j] mod p^2
            let prod = mul_mod_p::<BigInt>(&i_p[i], &u_p[j], &table, &p2);
            tmp_basis[j] = prod;
        }
        for i in 0..i_p_len {
            tmp_basis[i + u_p.len()] = vec![BigInt::zero(); deg];
            for j in 0..deg {
                tmp_basis[i + u_p.len()][j] = &i_p[i][j] * p;
            }
        }
        // new_u_p is in terms of U_p + pI_p
        let mut new_u_p = HNF::new(&HNF::kernel(&tmp_basis)).into_vecs();
        for row in new_u_p.iter_mut() {
            row.truncate(u_p.len());
        }
        // In terms of O's basis
        let mut tmp_basis = vec![vec![BigInt::zero(); deg]; new_u_p.len()];
        for i in 0..new_u_p.len() {
            for j in 0..u_p.len() {
                if new_u_p[i][j].is_zero() {
                    continue;
                }
                for k in 0..deg {
                    tmp_basis[i][k] += &u_p[j][k] * &new_u_p[i][j];
                }
            }
        }
        let new_u_p = HNF::new(&tmp_basis);
        u_p = new_u_p.into_vecs();
    }

    assert!(u_p.len() <= deg);
    // U_p in O's basis
    let mut new_o_basis = vec![vec![BigInt::zero(); deg]; u_p.len() + deg];
    for i in 0..u_p.len() {
        new_o_basis[i].clone_from_slice(&u_p[i]);
    }
    for i in 0..deg {
        new_o_basis[u_p.len() + i][i] = p.clone();
    }
    let u_p = HNF::new(&new_o_basis);
    assert_eq!(u_p.dim(), deg);

    // pO <= U_p <= O and the new order is U_p / p. Each diagonal
    // entry in its numerator HNF is 1 or p; each 1 contributes index p.
    let howmany = (0..deg).filter(|&i| u_p.as_ref()[i][i].is_one()).count() as u64;
    if howmany == 0 {
        return None;
    }

    // Basis conversion: new O in terms of Q(theta)'s basis (theta^i)
    let mut new_o_basis = vec![vec![BigRational::zero(); deg]; deg];
    for i in 0..deg {
        for j in 0..deg {
            if u_p.as_ref()[i][j].is_zero() {
                continue;
            }
            let scale = BigRational::new(u_p.as_ref()[i][j].clone(), p.clone());
            for k in 0..=j {
                new_o_basis[i][k] += &scale * &basis[j][k];
            }
        }
    }
    Some((Order::from_basis(&new_o_basis), howmany))
}

// Order stores the basis in row HNF. Work from the last column to the
// first, subtracting each solved row's contribution to earlier columns.
fn solve_in_basis(basis: &[Vec<BigRational>], coords: &mut [BigRational]) {
    for (i, row) in basis.iter().enumerate().rev() {
        debug_assert!(row[i + 1..].iter().all(Zero::is_zero));
        let (residual, solved) = coords.split_at_mut(i);
        let x = &mut solved[0];
        if x.is_zero() {
            continue;
        }
        *x /= &row[i];
        for (entry, coefficient) in residual.iter_mut().zip(row) {
            if !coefficient.is_zero() {
                *entry -= &*x * coefficient;
            }
        }
    }
}

fn create_num(a: &[BigRational], theta: &Algebraic) -> Algebraic {
    Algebraic {
        min_poly: theta.min_poly.clone(),
        expr: Polynomial::from_raw(a.to_vec()),
    }
}

fn pow_mod_p<Int>(a: &[Int], e: &BigInt, table: &[Vec<Vec<Int>>], p: &Int) -> Vec<Int>
where
    Int: AddAssign + Zero + for<'a> RemAssign<&'a Int> + Clone,
    for<'a> &'a Int: Mul<&'a Int, Output = Int>,
{
    // The leading bit is set because e is a positive power of p.
    let mut prod = a.to_vec();
    for bit in (0..e.bits() - 1).rev() {
        prod = mul_mod_p::<Int>(&prod, &prod, table, p);
        if e.bit(bit) {
            prod = mul_mod_p::<Int>(&prod, a, table, p);
        }
    }
    prod
}

/// Complexity: O(n^3) operations
#[allow(clippy::needless_range_loop)]
fn mul_mod_p<Int>(a: &[Int], b: &[Int], table: &[Vec<Vec<Int>>], p: &Int) -> Vec<Int>
where
    Int: AddAssign + Zero + for<'a> RemAssign<&'a Int> + Clone,
    for<'a> &'a Int: Mul<&'a Int, Output = Int>,
{
    let n = a.len();
    let mut result = vec![Int::zero(); n];
    for i in 0..n {
        if a[i].is_zero() {
            continue;
        }
        for j in 0..n {
            if b[j].is_zero() {
                continue;
            }
            let coef = &a[i] * &b[j];
            for k in 0..n {
                result[k] += &coef * &table[i][j][k];
            }
        }
    }
    for i in 0..n {
        result[i] %= p;
    }
    result
}
