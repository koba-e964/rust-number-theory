use num::{BigInt, ToPrimitive, Zero};
use rust_number_theory::{
    algebraic::Algebraic, class::factor_base::minkowski_bound, discriminant::discriminant, poly_z,
    polynomial::Polynomial, ring_of_integers::RingOfIntegers,
};

pub fn parse(
    usage_name: &str,
    mut args: impl Iterator<Item = String>,
) -> Result<(RingOfIntegers, usize, usize), String> {
    let usage = || {
        format!(
            "Usage: {usage_name} (auto|PRIME_BOUND) CANDIDATES C0 C1 ... CN
Supply an irreducible polynomial in ascending coefficient order.
Example arguments for x^3 - 7: 13 24 -7 0 0 1"
        )
    };
    let prime_arg = args.next().ok_or_else(usage)?;
    let max_candidates = args
        .next()
        .and_then(|s| s.parse::<usize>().ok())
        .ok_or_else(usage)?;
    let coefficients = args
        .map(|s| {
            s.parse::<BigInt>()
                .map_err(|_| format!("Invalid coefficient: {s}"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    if coefficients.len() < 2 || coefficients.last().is_some_and(Zero::is_zero) {
        return Err(usage());
    }
    let (_, poly) = Polynomial::from_raw(coefficients).cont_pp();
    if discriminant(&poly).is_zero() || poly_z::factorize(&poly).1.len() != 1 {
        return Err("The defining polynomial must be irreducible.".to_owned());
    }
    let ring = RingOfIntegers::new(Algebraic::new(poly));
    let prime_bound = if prime_arg == "auto" {
        let bound = minkowski_bound(&ring);
        // Verification constructs dense matrices quadratic in the number
        // of prime ideals. Avoid accidentally allocating a huge base.
        bound.to_usize().filter(|&b| b <= 10_000).ok_or_else(|| format!(
            "Minkowski bound {bound} exceeds the automatic limit of 10000. Supply an explicit PRIME_BOUND."
        ))?
    } else {
        prime_arg
            .parse::<usize>()
            .ok()
            .filter(|&b| b < usize::MAX)
            .ok_or_else(usage)?
    };
    Ok((ring, prime_bound, max_candidates))
}
