extern crate num;
extern crate rust_number_theory;

use num::BigInt;
use rust_number_theory::{
    algebraic::Algebraic, polynomial::Polynomial, prime_decomp::decompose,
    ring_of_integers::RingOfIntegers,
};

fn main() {
    // x^3 + 5x^2 + 6x - 3
    let poly: Polynomial<BigInt> =
        Polynomial::from_raw(vec![(-3).into(), 6.into(), 5.into(), 1.into()]);

    let p: BigInt = 3.into();
    let ring = RingOfIntegers::new(Algebraic::new(poly));
    let result = decompose(&ring, &p);
    println!("p = {}", p);
    for factor in result {
        println!(
            "N(ideal) = {}, e = {}, f = {}",
            factor.ideal.norm(),
            factor.ramification_index,
            factor.residue_degree
        );
    }
}
