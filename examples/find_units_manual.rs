//! Example: cargo run --example find_units_manual -- 13 24 -7 0 0 1

mod unit_input;
use rust_number_theory::class::unit_group::unit_candidates;
use std::process::ExitCode;

fn run() -> Result<(), String> {
    let (ring, prime_bound, max_candidates) =
        unit_input::parse("find_units_manual", std::env::args().skip(1))?;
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
