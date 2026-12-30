use num::bigint::Sign;
use num::BigInt;
use num::ToPrimitive;
use rust_number_theory::poly_mod::factorize_mod_p;
use rust_number_theory::poly_z;
use rust_number_theory::prime_decomp::decompose;
use rust_number_theory::ring_of_integers::RingOfIntegers;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::fs;
use std::path::PathBuf;
use std::str::FromStr;

use rust_number_theory::algebraic::Algebraic;
use rust_number_theory::discriminant;
use rust_number_theory::ecm;
use rust_number_theory::integral_basis;
use rust_number_theory::order;
use rust_number_theory::polynomial::Polynomial;
use rust_number_theory::resultant::resultant;

#[derive(Deserialize, Debug)]
struct InputConfig {
    input: Input,
    to_find: Vec<String>,
    discriminant_factorization: Option<DiscriminantFactors>,
}

#[derive(Debug)]
struct DiscriminantFactors(Vec<(BigInt, u64)>);

// Keep all entries so repeated YAML keys reach the duplicate-prime check.
impl<'de> Deserialize<'de> for DiscriminantFactors {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        struct FactorsVisitor;
        impl<'de> serde::de::Visitor<'de> for FactorsVisitor {
            type Value = DiscriminantFactors;

            fn expecting(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                f.write_str("a map from decimal primes to positive exponents")
            }

            fn visit_map<M: serde::de::MapAccess<'de>>(
                self,
                mut map: M,
            ) -> Result<Self::Value, M::Error> {
                let mut factors = Vec::new();
                while let Some((p, e)) = map.next_entry::<String, u64>()? {
                    let prime = p.parse().map_err(|_| {
                        serde::de::Error::custom(format!("invalid discriminant factor: {p}"))
                    })?;
                    factors.push((prime, e));
                }
                Ok(DiscriminantFactors(factors))
            }
        }
        deserializer.deserialize_map(FactorsVisitor)
    }
}

#[derive(Serialize, Deserialize, Debug, Clone)]
#[serde(rename_all = "lowercase")]
enum Input {
    Polynomials(Vec<Vec<BigIntBridge>>),
    Integer(BigIntBridge),
    #[serde(rename = "polynomial_and_primes")]
    PolynomialAndPrimes {
        polynomial: Vec<BigIntBridge>,
        primes: Vec<BigIntBridge>,
    },
}

#[derive(Serialize, Deserialize, Debug, PartialEq, Eq, Clone)]
#[serde(transparent)]
struct BigIntBridge(String);

impl From<BigIntBridge> for BigInt {
    fn from(BigIntBridge(x): BigIntBridge) -> Self {
        BigInt::from_str(&x).expect("invalid number")
    }
}

impl From<BigInt> for BigIntBridge {
    fn from(x: BigInt) -> Self {
        BigIntBridge(x.to_string())
    }
}

#[allow(unused)]
fn polynomial_bridge(x: Polynomial<BigInt>) -> Vec<BigIntBridge> {
    let mut dat = vec![];
    for elem in x.dat {
        dat.push(elem.into());
    }
    dat
}

fn polynomial_unbridge(x: Vec<BigIntBridge>) -> Polynomial<BigInt> {
    let mut dat = vec![];
    for elem in x {
        dat.push(elem.into());
    }
    Polynomial { dat }
}

#[derive(Debug, Clone)]
struct Opts {
    config: PathBuf,
}

fn opts() -> Opts {
    use bpaf::*;
    let config = positional("YAML|TOML").help("Configuration file");
    construct!(Opts { config })
        .to_options()
        .fallback_to_usage()
        .run()
}

fn main() -> Result<(), String> {
    let opts = opts();
    // ideally we want &opts.config here so opts remains valid for further use, but
    // since CI uses an old clippy - do as it says instead.
    let content = fs::read_to_string(opts.config).unwrap();
    let input_config: InputConfig = serde_yaml::from_str(&content).or_else(|yaml_error| {
        // A "nasty hack" suggested in https://github.com/toml-rs/toml-rs/issues/390#issuecomment-1095625417
        let config_json = toml::from_str::<serde_json::Value>(&content)
            .map_err(|e| format!("Invalid configuration (YAML: {yaml_error}, TOML: {e})"))?;
        serde_json::from_value(config_json).map_err(|e| e.to_string())
    })?;
    for to_find in input_config.to_find {
        if to_find == "resultant" {
            let polys = match input_config.input {
                Input::Polynomials(ref polys) => polys.clone(),
                _ => {
                    eprintln!("resultant accepts polynomials only");
                    continue;
                }
            };
            let p = polynomial_unbridge(polys[0].clone());
            let q = polynomial_unbridge(polys[1].clone());
            let res = resultant(&p, &q);
            let mut result = HashMap::new();
            result.insert("resultant", res.to_string());
            println!("{}", serde_json::to_string_pretty(&result).unwrap());
            continue;
        }
        if to_find == "discriminant" {
            let polys = match input_config.input {
                Input::Polynomials(ref polys) => polys.clone(),
                _ => {
                    eprintln!("discriminant accepts polynomials only");
                    continue;
                }
            };
            let p = polynomial_unbridge(polys[0].clone());
            let disc = discriminant::discriminant(&p);
            let mut result = HashMap::new();
            result.insert("discriminant", disc.to_string());
            println!("{}", serde_json::to_string_pretty(&result).unwrap());
            continue;
        }
        if to_find == "integral_basis" {
            let polys = match input_config.input {
                Input::Polynomials(ref polys) => polys.clone(),
                _ => {
                    eprintln!("integral_basis accepts polynomials only");
                    continue;
                }
            };
            let p = polynomial_unbridge(polys[0].clone());
            let theta = Algebraic::new(p);
            let o = match &input_config.discriminant_factorization {
                Some(DiscriminantFactors(factors)) => {
                    integral_basis::find_integral_basis_with_factorization(&theta, factors)
                        .map_err(|e| format!("Invalid discriminant factorization: {e}"))?
                }
                None => integral_basis::find_integral_basis(&theta),
            };
            let index = order::index(&o, &order::non_monic_initial_order(&theta));
            eprintln!("Z_K = {}", o);
            let mut result = HashMap::new();
            result.insert("reduced_index", index.to_string());
            result.insert("discriminant", o.discriminant(&theta).to_string());
            println!("{}", serde_json::to_string_pretty(&result).unwrap());
            continue;
        }
        if to_find == "factorization" {
            // TODO: employ faster algorithms
            match input_config.input {
                Input::Integer(ref value) => {
                    let value: BigInt = value.clone().into();
                    let result = ecm::factorize(&value);
                    let mut map = serde_json::Map::new();
                    for (p, e) in result {
                        map.insert(p.to_string(), serde_json::Value::Number(e.into()));
                    }
                    println!(
                        "{}",
                        serde_json::to_string_pretty(&serde_json::Value::Object(map)).unwrap(),
                    );
                }
                Input::Polynomials(ref polys) => {
                    let poly = polynomial_unbridge(polys[0].clone());
                    let (content, result) = poly_z::factorize(&poly);
                    #[derive(Serialize)]
                    struct Factor {
                        factor_vec: Vec<BigIntBridge>,
                        factor_str: String,
                        e: usize,
                    }
                    #[derive(Serialize)]
                    struct FactorizationData {
                        content: BigIntBridge,
                        factors: Vec<Factor>,
                    }
                    let mut factors = vec![];
                    for (f, e) in result {
                        let factor_vec: Vec<BigIntBridge> = polynomial_bridge(f.clone());
                        let factor_str = format!("{:?}", f);
                        factors.push(Factor {
                            factor_vec,
                            factor_str,
                            e,
                        });
                    }
                    println!(
                        "{}",
                        serde_json::to_string_pretty(&FactorizationData {
                            content: content.into(),
                            factors,
                        })
                        .unwrap(),
                    );
                }
                _ => {
                    eprintln!("factorization accepts integer or polynomials only");
                    continue;
                }
            };
            continue;
        }
        if to_find == "factorization-mod-p" {
            let (polynomial, primes) = match input_config.input {
                Input::PolynomialAndPrimes {
                    ref polynomial,
                    ref primes,
                } => (
                    polynomial_unbridge(polynomial.clone()),
                    primes
                        .iter()
                        .map(|p| p.clone().into())
                        .collect::<Vec<BigInt>>(),
                ),
                _ => {
                    eprintln!("factorization-mod-p accepts (polynomial, primes) only");
                    continue;
                }
            };
            #[derive(Serialize)]
            struct Factor {
                factor_vec: Vec<BigIntBridge>,
                factor_str: String,
                e: usize,
            }
            #[derive(Serialize)]
            struct FactorizationData {
                modulus: BigIntBridge,
                factors: Vec<Factor>,
            }
            let mut data = vec![];
            for p in primes {
                let mut factors = vec![];
                fn as_usize(a: &BigInt) -> usize {
                    let (sign, digits) = a.to_u64_digits();
                    match sign {
                        Sign::Plus => {}
                        _ => return 0,
                    }
                    if digits.len() >= 2 {
                        return 0;
                    }
                    digits[0].to_usize().unwrap_or(0)
                }
                let result = factorize_mod_p::<BigInt>(&polynomial, &p, as_usize(&p));
                for (f, e) in result {
                    let factor_vec: Vec<BigIntBridge> = polynomial_bridge(f.clone());
                    let factor_str = format!("{:?}", f);
                    factors.push(Factor {
                        factor_vec,
                        factor_str,
                        e,
                    });
                }
                data.push(FactorizationData {
                    modulus: p.into(),
                    factors,
                });
            }
            println!("{}", serde_json::to_string_pretty(&data).unwrap());
            continue;
        }
        if to_find == "prime-decomposition" {
            let (polynomial, primes) = match input_config.input {
                Input::PolynomialAndPrimes {
                    ref polynomial,
                    ref primes,
                } => (
                    polynomial_unbridge(polynomial.clone()),
                    primes
                        .iter()
                        .map(|p| p.clone().into())
                        .collect::<Vec<BigInt>>(),
                ),
                _ => {
                    eprintln!("factorization-mod-p accepts (polynomial, primes) only");
                    continue;
                }
            };
            #[derive(Serialize)]
            struct Factor {
                norm: BigIntBridge,
                e: usize,
            }
            #[derive(Serialize)]
            struct FactorizationData {
                modulus: BigIntBridge,
                factors: Vec<Factor>,
            }
            let ring = RingOfIntegers::new(Algebraic::new(polynomial));
            let mut data = vec![];
            for p in primes {
                let mut factors = vec![];
                for factor in decompose(&ring, &p) {
                    factors.push(Factor {
                        norm: factor.ideal.norm().into(),
                        e: factor.ramification_index,
                    });
                }
                data.push(FactorizationData {
                    modulus: p.into(),
                    factors,
                });
            }
            println!("{}", serde_json::to_string_pretty(&data).unwrap());
            continue;
        }
        eprintln!("Unrecognized command: {}", to_find);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn discriminant_factors_in_yaml_and_toml() {
        let yaml: InputConfig =
            serde_yaml::from_str(include_str!("../data/input-integral-basis-known.yml")).unwrap();
        let toml: InputConfig = toml::from_str(
            r#"
            to_find = ["integral_basis"]
            discriminant_factorization = { "2" = 4, "3" = 2 }
            [input]
            polynomials = [["36", "0", "1"]]
        "#,
        )
        .unwrap();
        for config in [yaml, toml] {
            let mut factors = config.discriminant_factorization.unwrap().0;
            factors.sort_unstable();
            assert_eq!(factors, vec![(2.into(), 4), (3.into(), 2)]);
        }
    }

    #[test]
    fn yaml_factor_keys_are_not_overwritten() {
        let factors: DiscriminantFactors = serde_yaml::from_str(r#"{"2": 3, "2": 4}"#).unwrap();
        assert_eq!(factors.0, vec![(2.into(), 3), (2.into(), 4)]);
    }
}
