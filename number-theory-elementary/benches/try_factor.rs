use num::BigInt;
use number_theory_elementary::RationalFactorBase;
use std::{
    hint::black_box,
    time::{Duration, Instant},
};

fn measure(base: &RationalFactorBase, x: &BigInt, iterations: u32) -> f64 {
    let start = Instant::now();
    for _ in 0..iterations {
        black_box(base.try_factor(black_box(x)));
    }
    start.elapsed().as_secs_f64() * 1e9 / f64::from(iterations)
}

fn main() {
    let base = RationalFactorBase::new(1000);
    let cases = [
        ("early smooth: 360", BigInt::from(360), true),
        ("repeated factor: 3^640", BigInt::from(3).pow(640), true),
        ("late smooth: 997^12", BigInt::from(997).pow(12), true),
        ("outside base: 1009^103", BigInt::from(1009).pow(103), false),
        ("mixed: 2^32 * 1009", BigInt::from(1009) << 32, false),
    ];
    // Keep one workload running long enough for scripts/sample-try-factor.sh.
    if let Some(case) =
        std::env::args().find_map(|arg| arg.strip_prefix("--profile-case=").map(str::to_owned))
    {
        let (name, x, smooth) = cases
            .iter()
            .find(|(name, _, _)| name.split([' ', ':']).next() == Some(case.as_str()))
            .expect("expected early, repeated, late, outside, or mixed");
        assert_eq!(base.try_factor(x).is_some(), *smooth);
        println!("Profiling {name}");
        let start = Instant::now();
        while start.elapsed() < Duration::from_secs(5) {
            measure(&base, x, 256);
        }
        return;
    }
    for (name, x, smooth) in cases {
        assert_eq!(base.try_factor(&x).is_some(), smooth);
        let mut iterations = 1;
        while measure(&base, &x, iterations) * f64::from(iterations) < 10_000_000.0 {
            iterations *= 2;
        }
        let mut samples = [0.0; 9];
        for ns in &mut samples {
            *ns = measure(&base, &x, iterations);
        }
        samples.sort_by(f64::total_cmp);
        println!("{name:32} {:10.1} ns/call", samples[4]);
    }
}
