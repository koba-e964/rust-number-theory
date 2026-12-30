//! Example: cargo run --example unit_group -- 13 24 -7 0 0 1

mod unit_input;

use rust_number_theory::class::factor_base::{verify_generation_for_bound, GenerationCheck};
use rust_number_theory::class::unit_group::{heuristic_unit_group, SearchError, UnitGroupError};
use rust_number_theory::{class::unit_group::HeuristicUnitGroup, ring_of_integers::RingOfIntegers};
use serde_json::{json, Value};
use std::process::ExitCode;

fn coordinates<T: ToString>(row: &[T]) -> Vec<String> {
    row.iter().map(ToString::to_string).collect()
}

const MAX_EXTRA_PRIMES: usize = 100;

fn generation_json(check: &GenerationCheck) -> Value {
    match check {
        GenerationCheck::Proven { norm_bound } => json!({
            "status": "Proven", "norm_bound": norm_bound.to_string(),
        }),
        GenerationCheck::Inconclusive {
            norm_bound,
            prime,
            ideal_norm,
        } => json!({
            "status": "Inconclusive", "norm_bound": norm_bound.to_string(),
            "prime": prime.to_string(), "ideal_norm": ideal_norm.to_string(),
        }),
        GenerationCheck::SearchLimit {
            norm_bound,
            next_prime,
        } => json!({
            "status": "SearchLimit", "norm_bound": norm_bound.to_string(),
            "next_prime": next_prime.to_string(),
        }),
    }
}

fn json_output(
    ring: &RingOfIntegers,
    group: &HeuristicUnitGroup,
    check: &GenerationCheck,
) -> Value {
    let integral_basis: Vec<_> = ring
        .order()
        .basis()
        .iter()
        .map(|row| coordinates(row))
        .collect();
    let free_basis: Vec<_> = group
        .free_basis
        .iter()
        .map(|row| coordinates(row))
        .collect();
    json!({
        "heuristic": true,
        "factor_base_generation": generation_json(check),
        "integral_basis": integral_basis,
        "torsion": {
            "order": group.torsion.order,
            "generator": coordinates(&group.torsion.generator),
        },
        "free_rank": free_basis.len(),
        "free_basis": free_basis,
        "subgroup_regulator": group.subgroup_regulator,
    })
}

fn run() -> Result<(), String> {
    let mut args = std::env::args().skip(1).peekable();
    let emit_json = args.next_if(|arg| arg == "--json").is_some();
    let (ring, prime_bound, max_candidates) = unit_input::parse("unit_group [--json]", args)?;
    let group =
        heuristic_unit_group(&ring, prime_bound, max_candidates).map_err(|error| match error {
            UnitGroupError::Search(SearchError::InsufficientRank { found, required }) => format!(
                "Found rank {found} of {required}. Try increasing MAX_CANDIDATES or PRIME_BOUND."
            ),
            _ => format!("Unit group computation failed: {error:?}"),
        })?;

    let check = verify_generation_for_bound(&ring, prime_bound, MAX_EXTRA_PRIMES);
    if emit_json {
        println!("{}", json_output(&ring, &group, &check));
        return Ok(());
    }

    println!("Heuristic unit group (completeness unverified)");
    print!("Factor base generation (ordinary class group): ");
    match check {
        GenerationCheck::Proven { norm_bound } =>
            println!("Proven (Minkowski norm bound: {norm_bound})"),
        GenerationCheck::Inconclusive { norm_bound, prime, ideal_norm } =>
            println!("Inconclusive (Minkowski norm bound: {norm_bound}, omitted ideal of norm {ideal_norm} above {prime})"),
        GenerationCheck::SearchLimit { norm_bound, next_prime } =>
            println!("SearchLimit (Minkowski norm bound: {norm_bound}, next prime: {next_prime})"),
    }
    println!("Integral basis rows in ascending powers of theta:");
    print!("{}", ring.order());
    println!("Torsion order: {}", group.torsion.order);
    println!("Torsion generator: {:?}", group.torsion.generator);
    println!("Free rank: {}", group.free_basis.len());
    for (i, unit) in group.free_basis.iter().enumerate() {
        println!("Free generator candidate {}: {unit:?}", i + 1);
    }
    println!(
        "Subgroup regulator (approx.): {:.12}",
        group.subgroup_regulator
    );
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
fn json_preserves_exact_coordinates_and_numeric_invariants() {
    let args = ["13", "24", "-5", "0", "1"].into_iter().map(String::from);
    let (ring, bound, limit) = unit_input::parse("unit_group", args).unwrap();
    let group = heuristic_unit_group(&ring, bound, limit).unwrap();
    let check = verify_generation_for_bound(&ring, bound, MAX_EXTRA_PRIMES);
    let output = json_output(&ring, &group, &check);
    assert_eq!(output["heuristic"], true);
    assert_eq!(
        output["factor_base_generation"],
        json!({"status":"Proven", "norm_bound":"1"})
    );
    assert_eq!(
        output["integral_basis"],
        json!([["1", "0"], ["1/2", "1/2"]])
    );
    assert_eq!(
        output["torsion"],
        json!({"order": 2, "generator": ["-1", "0"]})
    );
    assert_eq!(output["free_rank"], 1);
    assert!(output["free_basis"][0][0].is_string());
    assert!(output["subgroup_regulator"].is_number());
}

#[test]
fn generation_json_preserves_inconclusive_and_budget_details() {
    let args = ["1", "0", "5", "0", "1"].into_iter().map(String::from);
    let (ring, bound, _) = unit_input::parse("unit_group", args).unwrap();
    assert_eq!(
        generation_json(&verify_generation_for_bound(&ring, bound, 1)),
        json!({"status":"Inconclusive", "norm_bound":"2", "prime":"2", "ideal_norm":"2"})
    );
    assert_eq!(
        generation_json(&verify_generation_for_bound(&ring, bound, 0)),
        json!({"status":"SearchLimit", "norm_bound":"2", "next_prime":"2"})
    );
}
