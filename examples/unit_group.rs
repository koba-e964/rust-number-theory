//! Example: cargo run --example unit_group -- 13 24 -7 0 0 1

mod unit_input;

use rust_number_theory::class::unit_group::{heuristic_unit_group, SearchError, UnitGroupError};
use rust_number_theory::{class::unit_group::HeuristicUnitGroup, ring_of_integers::RingOfIntegers};
use serde_json::{json, Value};
use std::process::ExitCode;

fn coordinates<T: ToString>(row: &[T]) -> Vec<String> {
    row.iter().map(ToString::to_string).collect()
}

fn json_output(ring: &RingOfIntegers, group: &HeuristicUnitGroup) -> Value {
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

    if emit_json {
        println!("{}", json_output(&ring, &group));
        return Ok(());
    }

    println!("Heuristic unit group (completeness unverified)");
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
    let output = json_output(&ring, &group);
    assert_eq!(output["heuristic"], true);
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
