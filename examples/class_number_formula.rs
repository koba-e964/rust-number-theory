//! Compare ordinary and narrow analytic class number formulas under GRH.
//! cargo run --example class_number_formula -- 1024 2 3 -2 0 1

mod unit_input;

use num::{BigRational, Signed};
use rust_number_theory::class::{
    class_number::{automatic_cutoff, grh_estimate, ClassGroupKind},
    unit_group::{heuristic_unit_group, PreciseLogEmbeddings},
};
use std::process::ExitCode;

// Round outwards when displaying the rational interval.
fn decimal(value: &BigRational, upper: bool) -> String {
    let scaled = value * num::BigInt::from(1_000_000_000);
    let rounded = if upper { scaled.ceil() } else { scaled.floor() }.to_integer();
    let sign = if rounded.is_negative() { "-" } else { "" };
    let digits = format!("{:010}", rounded.abs());
    let (whole, fraction) = digits.split_at(digits.len() - 9);
    format!("{sign}{whole}.{fraction}")
}

fn run() -> Result<(), String> {
    let mut args = std::env::args().skip(1);
    let usage =
        "Usage: class_number_formula (auto|X) PRIME_BOUND MAX_CANDIDATES C0 ... CN (X >= 69)";
    let arg = args.next().ok_or(usage)?;
    let (ring, prime_bound, limit) = unit_input::parse("class_number_formula (auto|X)", args)?;
    let cutoff = if arg == "auto" {
        automatic_cutoff(&ring).map_err(|e| format!("Cutoff selection failed: {e:?}"))?
    } else {
        arg.parse::<usize>()
            .ok()
            .filter(|&x| x >= 69)
            .ok_or(usage)?
    };
    let group = heuristic_unit_group(&ring, prime_bound, limit)
        .map_err(|e| format!("Unit search failed: {e:?}"))?;
    let embeddings =
        PreciseLogEmbeddings::new(&ring, 128).map_err(|e| format!("Embedding failed: {e:?}"))?;
    let rank = embeddings
        .unit_signature_rank(&group.free_basis)
        .map_err(|e| format!("Signature calculation failed: {e:?}"))?;
    let (real, _) = ring.signature();
    let estimate = grh_estimate(&ring, cutoff).map_err(|e| format!("Estimation failed: {e:?}"))?;
    println!("Assuming GRH for K and Q (X = {cutoff})");
    if real == 0 {
        println!(
            "Also assuming the full roots-of-unity order is {}",
            group.torsion.order
        );
    }
    println!("Signature rank of candidate units including -1: {rank} of {real}");
    println!(
        "Upper bound for h+/h from these signs: {}",
        num::BigInt::from(1) << (real - rank)
    );
    for (kind, label) in [
        (ClassGroupKind::Ordinary, "log(h R)"),
        (ClassGroupKind::Narrow, "log(h+ R+)"),
    ] {
        let interval = estimate
            .log_h_regulator(kind, group.torsion.order)
            .map_err(|e| format!("Class number formula failed: {e:?}"))?;
        println!(
            "{label} in [{}, {}]",
            decimal(&interval.lower, false),
            decimal(&interval.upper, true)
        );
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

#[test]
fn rounds_both_endpoints_outwards() {
    let third = BigRational::new(1.into(), 3.into());
    assert_eq!(decimal(&third, false), "0.333333333");
    assert_eq!(decimal(&third, true), "0.333333334");
    assert_eq!(decimal(&(-&third), false), "-0.333333334");
    assert_eq!(decimal(&(-&third), true), "-0.333333333");
}
