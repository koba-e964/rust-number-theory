//! Example: cargo run --example unit_group -- 13 24 -7 0 0 1

mod unit_input;

use rust_number_theory::class::unit_group::{heuristic_unit_group, SearchError, UnitGroupError};
use std::process::ExitCode;

fn run() -> Result<(), String> {
    let (ring, prime_bound, max_candidates) = unit_input::parse("unit_group")?;
    let group =
        heuristic_unit_group(&ring, prime_bound, max_candidates).map_err(|error| match error {
            UnitGroupError::Search(SearchError::InsufficientRank { found, required }) => format!(
                "Found rank {found} of {required}. Try increasing MAX_CANDIDATES or PRIME_BOUND."
            ),
            _ => format!("Unit group computation failed: {error:?}"),
        })?;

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
