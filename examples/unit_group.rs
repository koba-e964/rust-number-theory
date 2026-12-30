//! Example: cargo run --example unit_group -- 13 24 -7 0 0 1

mod unit_input;

use rust_number_theory::class::factor_base::{verify_generation_for_bound, GenerationCheck};
#[cfg(test)]
use rust_number_theory::class::unit_group::verify_unit_group;
use rust_number_theory::class::unit_group::{
    heuristic_unit_group, verify_unit_group_with_progress, Proof, RelationSearch, SearchError,
    UnitGroupError, Verification, VerificationProgress,
};
use rust_number_theory::{class::unit_group::HeuristicUnitGroup, ring_of_integers::RingOfIntegers};
use serde_json::{json, Value};
use std::{
    process::ExitCode,
    time::{Duration, Instant},
};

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

fn proof_name(proof: Proof) -> &'static str {
    match proof {
        Proof::Unconditional => "Unconditional",
        Proof::UnderGrh => "UnderGRH",
        Proof::Inconclusive => "Inconclusive",
    }
}

fn verification_json(result: &Verification) -> Value {
    let number = |(n, proof): &(num::BigInt, Proof)| {
        json!({
            "value": n.to_string(), "proof": proof_name(*proof),
        })
    };
    json!({
        "units": proof_name(result.units),
        "class_number": result.class_number.as_ref().map(number),
        "class_group": result.class_group_invariant_factors().map(|(factors, proof)| {
            json!({"invariant_factors": coordinates(&factors), "proof": proof_name(proof)})
        }),
        "narrow_class_number": result.narrow_class_number.as_ref().map(number),
        "signature_rank": result.signature_rank,
        "prime_bound": result.prime_bound,
        "relation_candidates": result.relation_candidates,
        "relation_doublings": result.relation_doublings,
        "relation_index": result.relation_index.as_ref().map(ToString::to_string),
        "cutoff": result.cutoff,
        "inconclusive": result.inconclusive.map(|why| format!("{why:?}")),
    })
}

fn print_verification(result: &Verification) {
    println!(
        "Relation search: prime bound = {}, candidates = {}, doublings = {}",
        result.prime_bound, result.relation_candidates, result.relation_doublings
    );
    println!("Unit group completeness: {}", proof_name(result.units));
    if let Some(x) = result.cutoff {
        println!("Analytic comparison assumes GRH for K and Q (X = {x})");
    }
    for (label, number) in [
        ("Ordinary", &result.class_number),
        ("Narrow", &result.narrow_class_number),
    ] {
        match number {
            Some((n, proof)) => println!("{label} class number: {n} ({})", proof_name(*proof)),
            None => println!("{label} class number: Inconclusive"),
        }
    }
    match result.class_group_invariant_factors() {
        Some((factors, proof)) => {
            let group = if factors.is_empty() {
                "trivial".to_owned()
            } else {
                factors
                    .iter()
                    .map(|d| format!("C{d}"))
                    .collect::<Vec<_>>()
                    .join(" x ")
            };
            println!(
                "Ordinary ideal class group: {group} ({})",
                proof_name(proof)
            );
        }
        None => println!("Ordinary ideal class group: Inconclusive"),
    }
    if let Some(reason) = result.inconclusive {
        println!("Unresolved check: {reason:?}");
    }
}

fn report_progress(start: Instant, verbose: bool) -> impl FnMut(VerificationProgress) {
    let mut last = Instant::now();
    let mut reached_full_rank = false;
    move |event| {
        if !verbose {
            return;
        }
        use VerificationProgress::*;
        let message = match event {
            CheckingUnits => "Checking units and real signs".to_owned(),
            FactorBase { prime_bound } => {
                format!("Building and checking factor base through {prime_bound}")
            }
            Search {
                target,
                doublings: 0,
                ..
            } => format!("Collecting relations: target {target} candidates"),
            Search {
                examined,
                target,
                doublings,
            } => format!("RelationRank: doubling #{doublings}, {examined} -> {target} candidates"),
            Batch {
                examined,
                target,
                rank,
                columns,
            } => {
                let first_full_rank = !reached_full_rank && rank == columns;
                reached_full_rank |= first_full_rank;
                if examined < target && !first_full_rank && last.elapsed() < Duration::from_secs(1)
                {
                    return;
                }
                format!("Relations: {examined}/{target} candidates, rank {rank}/{columns}")
            }
            CheckingIndex { examined } => {
                format!("Checking relation index after {examined} candidates")
            }
            ExtendingIndex {
                examined,
                target,
                doublings,
            } => format!(
                "Product too large: doubling #{doublings}, {examined} -> {target} candidates"
            ),
            Regulator => "Bounding the regulator".to_owned(),
            AnalyticComparison { cutoff } => {
                format!("Comparing with the GRH class number formula (X = {cutoff})")
            }
        };
        eprintln!("[{:.2}s] {message}", start.elapsed().as_secs_f64());
        last = Instant::now();
    }
}

fn inputs(
    auto: bool,
    args: impl Iterator<Item = String>,
) -> Result<(RingOfIntegers, usize, usize), String> {
    // Keep the original positional form unambiguous for every polynomial degree.
    let defaults = auto.then(|| ["auto".to_owned(), "400".to_owned()]);
    unit_input::parse(
        "unit_group [--json] [--verbose] [--verify] [--cutoff X] [--max-doublings N] --auto C0 ... CN\n   or: unit_group [options]",
        defaults.into_iter().flatten().chain(args),
    )
}

fn run() -> Result<(), String> {
    let mut args = std::env::args().skip(1).peekable();
    let start = Instant::now();
    let mut verbose = false;
    let mut auto = false;
    let mut emit_json = false;
    let mut verify = false;
    let mut cutoff = None;
    let mut max_doublings = None;
    while let Some(arg) = args.next_if(|s| s.starts_with("--")) {
        match arg.as_str() {
            "--json" => emit_json = true,
            "--verbose" => verbose = true,
            "--auto" => auto = true,
            "--verify" => verify = true,
            "--max-doublings" => {
                verify = true;
                max_doublings = Some(
                    args.next()
                        .and_then(|s| s.parse::<u8>().ok())
                        .ok_or("Expected --max-doublings N with 0 <= N <= 255")?,
                );
            }
            "--cutoff" => {
                verify = true;
                cutoff = Some(
                    args.next()
                        .and_then(|s| s.parse::<usize>().ok())
                        .filter(|&x| x >= 69)
                        .ok_or("Expected --cutoff X with X >= 69")?,
                );
            }
            _ => return Err(format!("Unknown option: {arg}")),
        }
    }
    if verbose {
        eprintln!("[0.00s] Computing the ring of integers");
    }
    let (ring, prime_bound, max_candidates) = inputs(auto, args)?;
    if verbose {
        eprintln!(
            "[{:.2}s] Searching for units: prime bound {prime_bound}, candidate limit {max_candidates}",
            start.elapsed().as_secs_f64()
        );
    }
    let group =
        heuristic_unit_group(&ring, prime_bound, max_candidates).map_err(|error| match error {
            UnitGroupError::Search(SearchError::InsufficientRank { found, required }) => format!(
                "Found rank {found} of {required}. Try increasing CANDIDATES or PRIME_BOUND."
            ),
            _ => format!("Unit group computation failed: {error:?}"),
        })?;

    let verification = if verify {
        let mut search = RelationSearch::from(max_candidates);
        if let Some(limit) = max_doublings {
            search.max_doublings = limit;
        }
        Some(
            verify_unit_group_with_progress(
                &ring,
                &group,
                prime_bound,
                search,
                cutoff,
                report_progress(start, verbose),
            )
            .map_err(|error| format!("Verification failed: {error:?}"))?,
        )
    } else {
        None
    };
    let fallback;
    let check = if let Some(result) = &verification {
        &result.generation
    } else {
        fallback = verify_generation_for_bound(&ring, prime_bound, MAX_EXTRA_PRIMES);
        &fallback
    };
    if verbose {
        eprintln!("[{:.2}s] Finished", start.elapsed().as_secs_f64());
    }
    if emit_json {
        let mut output = json_output(&ring, &group, check);
        if let Some(result) = &verification {
            output["heuristic"] = json!(result.units == Proof::Inconclusive);
            output["verification"] = verification_json(result);
        }
        println!("{output}");
        return Ok(());
    }

    if let Some(result) = &verification {
        print_verification(result);
    } else {
        println!("Heuristic unit group (completeness unverified)");
    }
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

#[test]
fn verification_json_separates_unit_and_class_number_proofs() {
    let args = ["2", "0", "5", "0", "1"].into_iter().map(String::from);
    let (ring, bound, limit) = unit_input::parse("unit_group", args).unwrap();
    let group = heuristic_unit_group(&ring, bound, limit).unwrap();
    let result = verify_unit_group(&ring, &group, bound, limit, Some(1024)).unwrap();
    let json = verification_json(&result);
    assert_eq!(json["units"], "Unconditional");
    assert_eq!(
        json["class_number"],
        json!({"value":"2", "proof":"UnderGRH"})
    );
    assert_eq!(json["cutoff"], 1024);
    assert_eq!(
        json["class_group"],
        json!({"invariant_factors":["2"], "proof":"UnderGRH"})
    );
    let missing = verify_unit_group(&ring, &group, 0, limit, None).unwrap();
    let json = verification_json(&missing);
    assert_eq!(json["inconclusive"], "FactorBaseGeneration");
    assert!(json["class_number"].is_null());
    assert_eq!(json.get("class_group"), Some(&Value::Null));
}

#[test]
fn equal_class_numbers_can_have_different_class_groups() {
    for (constant, factors) in [("14", vec!["4"]), ("21", vec!["2", "2"])] {
        let args = ["auto", "400", constant, "0", "1"]
            .into_iter()
            .map(String::from);
        let (ring, bound, limit) = unit_input::parse("unit_group", args).unwrap();
        let group = heuristic_unit_group(&ring, bound, limit).unwrap();
        let result = verify_unit_group(&ring, &group, bound, limit, None).unwrap();
        let json = verification_json(&result);
        assert_eq!(json["class_number"]["value"], "4");
        assert_eq!(
            json["class_group"],
            json!({"invariant_factors": factors, "proof":"UnderGRH"})
        );
    }
}

#[test]
fn automatic_bound_uses_the_field_discriminant() {
    let args = ["auto", "400", "255255", "0", "1"]
        .into_iter()
        .map(String::from);
    let (_, bound, initial) = unit_input::parse("unit_group", args).unwrap();
    assert_eq!((bound, initial), (321, 400));
}

#[test]
fn auto_flag_leaves_polynomial_coefficients_intact() {
    let args = ["-7", "0", "0", "1"].into_iter().map(String::from);
    let (ring, bound, limit) = inputs(true, args).unwrap();
    assert_eq!((ring.order().deg(), bound, limit), (3, 10, 400));
}

#[test]
fn non_monic_input_preserves_the_generator() {
    // Both polynomials have the same roots as 2x^2 - 1.
    for coefficients in [["-1", "0", "2"], ["2", "0", "-4"]] {
        let args = ["2", "3"].into_iter().chain(coefficients).map(String::from);
        let (ring, bound, limit) = unit_input::parse("unit_group", args).unwrap();
        assert_eq!(
            ring.theta().min_poly.dat,
            vec![(-1).into(), 0.into(), 2.into()]
        );
        let group = heuristic_unit_group(&ring, bound, limit).unwrap();
        assert!((group.subgroup_regulator - 2.0_f64.sqrt().ln_1p()).abs() < 1e-12);
    }
}
