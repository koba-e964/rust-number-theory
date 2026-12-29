//! Decompose pO using Frobenius on O/pO, even when p divides [O : Z[theta]].
//! See Cohen, A Course in Computational Algebraic Number Theory, §6.2.

use num::{BigInt, Integer, One, Zero};
use number_theory_linear::hnf::HNF;

use crate::{
    ideal::Ideal, mult_table::MultTable, poly_mod::find_linear_factors, polynomial::Polynomial,
};

fn basis_vector(n: usize, i: usize) -> Vec<BigInt> {
    let mut v = vec![BigInt::zero(); n];
    v[i] = BigInt::one();
    v
}

fn multiply(table: &MultTable, x: &[BigInt], y: &[BigInt], p: &BigInt) -> Vec<BigInt> {
    table
        .mul(x, y)
        .into_iter()
        .map(|a| a.mod_floor(p))
        .collect()
}

fn power(table: &MultTable, mut x: Vec<BigInt>, exponent: &BigInt, p: &BigInt) -> Vec<BigInt> {
    let mut result = basis_vector(table.deg(), 0);
    let mut e = exponent.clone();
    while !e.is_zero() {
        if e.is_odd() {
            result = multiply(table, &result, &x, p);
        }
        e >>= 1;
        if !e.is_zero() {
            x = multiply(table, &x, &x, p);
        }
    }
    result
}

// Lift the left kernel modulo p to a lattice over Z. Project the integral
// solutions of xA + py = 0 onto the x coordinates.
fn kernel_lattice(mut rows: Vec<Vec<BigInt>>, p: &BigInt) -> HNF {
    let m = rows.len();
    let n = rows[0].len();
    for i in 0..n {
        let mut row = vec![BigInt::zero(); n];
        row[i] = p.clone();
        rows.push(row);
    }
    let mut kernel = HNF::kernel(&rows);
    for row in &mut kernel {
        row.truncate(m);
    }
    HNF::new(&kernel)
}

// For x^p = x, the minimal polynomial divides T^p - T. Its distinct
// roots are exactly the values of x in the different residue fields.
fn residue_values(table: &MultTable, x: &[BigInt], p: &BigInt) -> Vec<BigInt> {
    let mut powers = vec![basis_vector(table.deg(), 0)];
    for i in 0..table.deg() {
        powers.push(multiply(table, &powers[i], x, p));
    }
    // Lower triangular HNF orders relations by degree. Skip the trivial
    // relations pT^i to get the first monic relation.
    let relations = kernel_lattice(powers, p);
    let coefficients = relations
        .into_vecs()
        .into_iter()
        .enumerate()
        .find(|(i, row)| row[*i].is_one())
        .expect("the powers of x are linearly dependent")
        .1;
    let poly = Polynomial::from_raw(coefficients);
    let mut values = find_linear_factors::<BigInt>(&poly, p.clone());
    assert_eq!(values.len(), poly.deg());
    values.sort();
    values
}

pub(super) fn decompose<'mul>(table: &'mul MultTable, p: &BigInt) -> Vec<(Ideal<'mul>, usize)> {
    let n = table.deg();
    // A p-power q >= n kills the nilpotents and is injective on each
    // residue field. The kernel of x -> x^q thus lifts to rad(pO).
    let mut q = p.clone();
    while q < BigInt::from(n) {
        q *= p;
    }
    let frobenius: Vec<_> = (0..n)
        .map(|i| power(table, basis_vector(n, i), p, p))
        .collect();
    let radical = if q == *p {
        kernel_lattice(frobenius.clone(), p)
    } else {
        kernel_lattice(
            (0..n)
                .map(|i| power(table, basis_vector(n, i), &q, p))
                .collect(),
            p,
        )
    };
    let mut factors = vec![Ideal::new(radical, table)];

    // The Frobenius-fixed subalgebra is one copy of F_p per prime.
    // A basis separates every pair of primes, even if p is small.
    let mut difference = frobenius;
    for (i, row) in difference.iter_mut().enumerate() {
        row[i] -= 1;
    }
    for x in kernel_lattice(difference, p).into_vecs() {
        if x[1..].iter().all(|a| (a % p).is_zero()) {
            continue;
        }
        let mut refined = Vec::new();
        for value in residue_values(table, &x, p) {
            let mut shifted = x.clone();
            shifted[0] -= value;
            let principal = Ideal::principal(&shifted, table);
            for factor in &factors {
                let part = factor + &principal;
                if !part.norm().is_one() {
                    refined.push(part);
                }
            }
        }
        factors = refined;
    }

    // e(P) is the largest k for which p belongs to P^k.
    let mut rational_prime = vec![BigInt::zero(); n];
    rational_prime[0] = p.clone();
    factors
        .into_iter()
        .map(|ideal| {
            let mut power = ideal.clone();
            let mut e = 1;
            while e < n {
                power = &power * &ideal;
                if !power.contains(&rational_prime) {
                    break;
                }
                e += 1;
            }
            (ideal, e)
        })
        .collect()
}
