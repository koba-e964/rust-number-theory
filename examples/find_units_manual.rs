//! Example: cargo run --example find_units_manual -- 13 24 -7 0 0 1

use num::{BigInt, One, Zero};
use rust_number_theory::{
    algebraic::Algebraic, class::unit_group::unit_candidates, discriminant::discriminant, poly_z,
    polynomial::Polynomial, ring_of_integers::RingOfIntegers,
};
use std::process::ExitCode;

const USAGE: &str = "Usage: find_units_manual PRIME_BOUND MAX_CANDIDATES C0 C1 ... CN
Supply a monic irreducible polynomial in ascending coefficient order.
Example for x^3 - 7: find_units_manual 13 24 -7 0 0 1";

fn run() -> Result<(), String> {
    let mut args = std::env::args().skip(1);
    let mut limit = || {
        args.next()
            .and_then(|s| s.parse::<usize>().ok())
            .ok_or_else(|| USAGE.to_owned())
    };
    let prime_bound = limit()?;
    let max_candidates = limit()?;
    let coefficients = args
        .map(|s| {
            s.parse::<BigInt>()
                .map_err(|_| format!("Invalid coefficient: {s}"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    if coefficients.len() < 2 || coefficients.last() != Some(&BigInt::one()) {
        return Err(USAGE.to_owned());
    }
    let poly = Polynomial::from_raw(coefficients);
    if discriminant(&poly).is_zero() || poly_z::factorize(&poly).1.len() != 1 {
        return Err("The defining polynomial must be irreducible.".to_owned());
    }
    let ring = RingOfIntegers::new(Algebraic::new(poly));
    let units = unit_candidates(&ring, prime_bound, max_candidates)
        .map_err(|error| format!("Unit search failed: {error:?}"))?;
    println!(
        "{} unit candidates in integral basis coordinates",
        units.len()
    );
    for unit in units {
        println!("{unit:?}");
    }
    Ok(())
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(message) => {
            eprintln!("{message}");
            ExitCode::FAILURE
        }
    }
}
