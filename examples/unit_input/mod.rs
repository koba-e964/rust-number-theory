use num::{BigInt, One, Zero};
use rust_number_theory::{
    algebraic::Algebraic, discriminant::discriminant, poly_z, polynomial::Polynomial,
    ring_of_integers::RingOfIntegers,
};

pub fn parse(
    usage_name: &str,
    mut args: impl Iterator<Item = String>,
) -> Result<(RingOfIntegers, usize, usize), String> {
    let usage = || {
        format!(
            "Usage: {usage_name} PRIME_BOUND MAX_CANDIDATES C0 C1 ... CN
Supply a monic irreducible polynomial in ascending coefficient order.
Example arguments for x^3 - 7: 13 24 -7 0 0 1"
        )
    };
    let mut limit = || {
        args.next()
            .and_then(|s| s.parse::<usize>().ok())
            .ok_or_else(usage)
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
        return Err(usage());
    }
    let poly = Polynomial::from_raw(coefficients);
    if discriminant(&poly).is_zero() || poly_z::factorize(&poly).1.len() != 1 {
        return Err("The defining polynomial must be irreducible.".to_owned());
    }
    let ring = RingOfIntegers::new(Algebraic::new(poly));
    Ok((ring, prime_bound, max_candidates))
}
