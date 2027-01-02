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

#[derive(Deserialize, Debug)]
#[serde(rename_all = "kebab-case", deny_unknown_fields)]
enum Operation {
    Resultant {
        polynomials: [Vec<BigIntBridge>; 2],
    },
    Discriminant {
        polynomial: Vec<BigIntBridge>,
    },
    IntegralBasis {
        polynomial: Vec<BigIntBridge>,
        discriminant_factorization: Option<DiscriminantFactors>,
    },
    FactorInteger {
        integer: BigIntBridge,
    },
    FactorPolynomial {
        polynomial: Vec<BigIntBridge>,
    },
    FactorizationModP {
        polynomial: Vec<BigIntBridge>,
        primes: Vec<BigIntBridge>,
    },
    PrimeDecomposition {
        polynomial: Vec<BigIntBridge>,
        primes: Vec<BigIntBridge>,
        discriminant_factorization: Option<DiscriminantFactors>,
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

fn parse_config(content: &str) -> Result<Operation, String> {
    serde_yaml::from_str(content).or_else(|yaml_error| {
        toml::from_str(content)
            .map_err(|e| format!("Invalid configuration (YAML: {yaml_error}, TOML: {e})"))
    })
}

fn main() -> Result<(), String> {
    let opts = opts();
    // ideally we want &opts.config here so opts remains valid for further use, but
    // since CI uses an old clippy - do as it says instead.
    let content = fs::read_to_string(opts.config).unwrap();
    match parse_config(&content)? {
        Operation::Resultant {
            polynomials: [p, q],
        } => {
            let p = polynomial_unbridge(p);
            let q = polynomial_unbridge(q);
            let res = resultant(&p, &q);
            let mut result = HashMap::new();
            result.insert("resultant", res.to_string());
            println!("{}", serde_json::to_string_pretty(&result).unwrap());
        }
        Operation::Discriminant { polynomial } => {
            let p = polynomial_unbridge(polynomial);
            let disc = discriminant::discriminant(&p);
            let mut result = HashMap::new();
            result.insert("discriminant", disc.to_string());
            println!("{}", serde_json::to_string_pretty(&result).unwrap());
        }
        Operation::IntegralBasis {
            polynomial,
            discriminant_factorization,
        } => {
            let p = polynomial_unbridge(polynomial);
            let theta = Algebraic::new(p);
            let o = match &discriminant_factorization {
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
        }
        Operation::FactorInteger { integer } => {
            let value: BigInt = integer.into();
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
        Operation::FactorPolynomial { polynomial } => {
            let poly = polynomial_unbridge(polynomial);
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
        Operation::FactorizationModP { polynomial, primes } => {
            let polynomial = polynomial_unbridge(polynomial);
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
                let p: BigInt = p.into();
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
        }
        Operation::PrimeDecomposition {
            polynomial,
            primes,
            discriminant_factorization,
        } => {
            let polynomial = polynomial_unbridge(polynomial);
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
            let theta = Algebraic::new(polynomial);
            let ring = match discriminant_factorization {
                Some(DiscriminantFactors(factors)) => {
                    RingOfIntegers::with_discriminant_factorization(theta, &factors)
                        .map_err(|e| format!("Invalid discriminant factorization: {e}"))?
                }
                None => RingOfIntegers::new(theta),
            };
            let mut data = vec![];
            for p in primes {
                let p: BigInt = p.into();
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
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_example_configs_parse() {
        let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("data");
        for entry in fs::read_dir(data).unwrap() {
            let path = entry.unwrap().path();
            if matches!(
                path.extension().and_then(|s| s.to_str()),
                Some("toml" | "yml" | "yaml")
            ) {
                let content = fs::read_to_string(&path).unwrap();
                parse_config(&content).unwrap_or_else(|err| panic!("{}: {err}", path.display()));
            }
        }
    }

    #[test]
    fn config_requires_one_top_level_operation() {
        for input in [
            "operations: [{discriminant: {polynomial: ['1']}}]",
            "[[operations]]\n[operations.discriminant]\npolynomial = ['1']",
            "discriminant: {polynomial: ['1']}\nfactor-integer: {integer: '4'}",
            "[discriminant]\npolynomial = ['1']\n[factor-integer]\ninteger = '4'",
        ] {
            assert!(parse_config(input).is_err(), "{input}");
        }
    }

    #[test]
    fn operations_require_their_own_inputs() {
        for operation in [
            "discriminant: {integer: '4'}",
            "resultant: {polynomials: [['1']]}",
            "factor-integer: {integer: '4', discriminant_factorization: {}}",
            "unknown: {}",
        ] {
            assert!(parse_config(operation).is_err());
        }
    }

    #[test]
    fn discriminant_factors_in_yaml_and_toml() {
        let yaml: Operation =
            serde_yaml::from_str(include_str!("../data/input-integral-basis-known.yml")).unwrap();
        let toml: Operation = toml::from_str(
            r#"
            [integral-basis]
            discriminant_factorization = { "2" = 4, "3" = 2 }
            polynomial = ["36", "0", "1"]
        "#,
        )
        .unwrap();
        for config in [yaml, toml] {
            let Operation::IntegralBasis {
                discriminant_factorization: Some(DiscriminantFactors(mut factors)),
                ..
            } = config
            else {
                panic!("expected integral-basis with factors")
            };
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
