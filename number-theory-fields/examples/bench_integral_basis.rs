//! Run with cargo run --release -p number-theory-fields --example bench_integral_basis
//! Optionally pass the number of samples, then coefficients in ascending order.
//! Custom inputs must define an irreducible polynomial of positive degree.

use std::{hint::black_box, time::Instant};

use num::{BigInt, Zero};
use number_theory_fields::{
    algebraic::Algebraic, integral_basis::find_integral_basis, polynomial::Polynomial,
};

fn measure(name: &str, coefficients: Vec<BigInt>, samples: usize, expected: Option<i64>) {
    let theta = Algebraic::new(Polynomial::from_raw(coefficients));
    let reference = find_integral_basis(&theta);
    let disc = reference.discriminant(&theta);
    if let Some(expected) = expected {
        assert_eq!(disc, expected.into());
    }
    let mut times = Vec::with_capacity(samples);
    for _ in 0..samples {
        let start = Instant::now();
        let order = black_box(find_integral_basis(black_box(&theta)));
        times.push(start.elapsed().as_secs_f64() * 1000.0);
        assert_eq!(order.basis(), reference.basis());
    }
    times.sort_by(f64::total_cmp);
    let median = (times[(samples - 1) / 2] + times[samples / 2]) / 2.0;
    println!(
        "{name:>10}  median {median:9.3} ms  min {:9.3} ms  max {:9.3} ms  disc {disc}",
        times[0],
        times[samples - 1]
    );
}

fn main() {
    let mut args = std::env::args().skip(1);
    let samples = args
        .next()
        .map_or(7, |s| s.parse::<usize>().expect("invalid sample count"));
    assert!(samples > 0, "sample count must be positive");
    let coefficients: Vec<BigInt> = args
        .map(|s| s.parse().expect("invalid coefficient"))
        .collect();
    if !coefficients.is_empty() {
        assert!(coefficients.len() >= 2 && !coefficients.last().unwrap().is_zero());
        measure("custom", coefficients, samples, None);
        return;
    }
    // Existing integral_basis regression cases, including the two slow cases.
    measure(
        "non-monic",
        [5, 6, -7, 6, -7, 6].map(BigInt::from).to_vec(),
        samples,
        Some(7601837),
    );
    for (degree, disc) in [
        (5, 1037232),
        (7, -241864704),
        (8, 1180980000000),
        (10, -8640974550472704),
    ] {
        let coefficients = (1..=degree + 1).rev().map(BigInt::from).collect();
        measure(&format!("seq{degree}"), coefficients, samples, Some(disc));
    }
}
