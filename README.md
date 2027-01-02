# rust-number-theory [![Rust](https://github.com/koba-e964/rust-number-theory/actions/workflows/rust.yml/badge.svg)](https://github.com/koba-e964/rust-number-theory/actions/workflows/rust.yml)
Rust implementation of algorithms in number theory.
Implemented algorithms include:

- HNF
- Discriminant / resultant of polyomials
- Integer Factorization

## Factorization
You can install `rfactor` (factorization utility command) via:

- brew:
  ```
  brew install koba-e964/tap/rfactor
  ```

- building from source:

  ```
  cargo install --git https://github.com/koba-e964/rust-number-theory --bin rfactor
  ```
`rfactor` seems to sometimes outperform the [`factor`](https://en.wikipedia.org/wiki/Factor_(Unix)) command.

You can install a specific version by running:
```
cargo install --git https://github.com/koba-e964/rust-number-theory --bin rfactor --tag [something like 0.1.1]
```

## Examples
Each file specifies one operation using its name as the top-level key.
Polynomial coefficients are decimal strings in ascending
order of degree. For example, `data/input-discriminant.yml` contains:

```yaml
discriminant:
  polynomial: ["3", "-2", "1", "2"]
```

If you feed this file to the executable, the discriminant of 2x^3 + x^2 - 2x + 3 will be found.
```
$ cargo run data/input-discriminant.yml
    Finished dev [unoptimized + debuginfo] target(s) in 0.37s
     Running `target/debug/rust-number-theory data/input-discriminant.yml`
{
  "discriminant": "-1132"
}
```

### Integral basis and prime decomposition with a known discriminant factorization

To skip trial division, supply the complete prime factorization of the
absolute discriminant of the defining polynomial. For example, x² + 36
has discriminant −144, so use 2⁴ × 3². The resulting field discriminant
is −4 and the index of the initial order is 6.

```yaml
integral-basis:
  polynomial: ["36", "0", "1"]
  discriminant_factorization: {"2": 4, "3": 2}
```

```sh
cargo run --release --locked -- data/input-integral-basis-known.yml
```

For prime ideal decomposition, supply the same factorization alongside the
rational primes to decompose. For example, this TOML input decomposes 2 and 5
in the field defined by x² + 36.

```toml
[prime-decomposition]
polynomial = ["36", "0", "1"]
primes = ["2", "5"]
discriminant_factorization = { "2" = 4, "3" = 2 }
```

Both operations accept YAML or TOML. Omit the option for automatic factorization.
Use distinct prime keys, positive exponents and an empty map for absolute
discriminant 1. The product is checked exactly. The primality check is
probabilistic, so use factors whose primality is already established.

Rust callers can pass a slice of `(BigInt, u64)` pairs in any order to
`integral_basis::find_integral_basis_with_factorization` or
`RingOfIntegers::with_discriminant_factorization`.

### Heuristic unit group

For the field defined by x² − 2, run

```sh
cargo run --example unit_group -- 2 3 -2 0 1
```

The first argument is an inclusive rational prime bound or `auto` for the
Minkowski bound. The second limits the candidates for the unit search.
The remaining arguments give the coefficients of an irreducible polynomial,
starting with the constant term. Non-monic polynomials are supported. For
example, `-1 0 2` defines the same field as `-2 0 1`.

Generator coordinates refer to the printed integral basis. In this example
the torsion order is 2, the free rank is 1, and the subgroup regulator is
approximately 0.881373587020. The search does not certify that the generators
span the entire unit group.

The factor base check reports whether the primes in the base generate the
ordinary ideal class group. `Proven` applies only to this statement.
`Inconclusive` identifies an omitted ideal within the Minkowski norm bound.
`SearchLimit` means the check needs more than 100 extra prime decompositions.
The JSON field `factor_base_generation` includes the status and norm bound.

To emit one JSON object on standard output, put `--json` before the bounds.

```sh
cargo run --quiet --example unit_group -- --json 13 24 -5 0 1
```

Rows of `integral_basis` use ascending powers of the defining root.
Entries in these rows and coordinates in `torsion.generator` and `free_basis`
are strings to preserve exact values such as `"1/2"` and large integers.
The order, rank and approximate `subgroup_regulator` are JSON numbers.
Errors go to standard error and set a nonzero exit status.

### Verify units and class numbers

For Q(√−255255), let the example choose the prime bound and start with 400
candidates.

```sh
cargo run --release --example unit_group -- --verify --auto --verbose 255255 0 1
```

Use `--auto` in place of both positional bounds (`auto 400`). Supply
`auto N` instead to choose a different initial candidate count.
`--verbose` prints elapsed time, candidate counts, relation rank, doublings
and verification stages to standard error. It works with `--json`.
Library callers can receive the same verification events through
`verify_unit_group_with_progress`.

The Minkowski bound is 321 here. Automatic selection is limited to 10000
because the relation matrices can grow quadratically in the base size.
An explicit prime bound overrides this limit.

Verification checks the initial rational prime relations and then batches
of up to 64 candidates. At full rank it checks the relation index and
stops on success. If more relations are needed, it reuses the regulator
and analytic bounds and repeats the comparison only when the index changes.
An index of one cannot decrease further.

The second positional argument sets the initial search budget. Verification
can double it up to eight times if rank is deficient or the candidate product
exceeds the analytic upper bound. In the example above the budget grows
from 400 to 3200, but verification succeeds after 1792 candidates.
A zero budget uses only the rational prime relations. Use
`--max-doublings 0` for a fixed budget or `--max-doublings N` to change
the retry limit. An exhausted search distinguishes `RelationRank` from
`IndexNotResolved`.

```sh
cargo run --example unit_group -- --verify 2 3 -2 0 1
cargo run --example unit_group -- --verify --json 13 24 -3 0 1
cargo run --example unit_group -- --cutoff 1024 2 0 5 0 1
```

The optional verification step reports the proof status of the unit group,
ordinary class number and narrow class number separately. `Unconditional`
uses exact checks. `UnderGRH` assumes GRH for K and Q. `Inconclusive` leaves
the corresponding claim open. Unverified class numbers are null in JSON.
Use `--cutoff X` to override automatic selection and enable verification.

`--verify` also displays the ordinary ideal class group. Each `Cn` denotes
a cyclic group of order n. For example, these fields both have class number
four under GRH, with different group structures.

```sh
cargo run --release --example unit_group -- --verify --auto 14 0 1  # C4
cargo run --release --example unit_group -- --verify --auto 21 0 1  # C2 x C2
```

`Verification::class_group_invariant_factors()` computes the invariant factors
from the verified relation matrix and returns the ordinary class number's
proof status. In JSON, `verification.class_group` contains `invariant_factors`
as decimal strings and `proof`. The trivial group has an empty list. If the
ordinary class number is unresolved, the entire field is null.

For a generating factor base, the relation index h′ is a multiple of h.
The verifier encloses the regulator R′ from the supplied units and checks
their torsion generator has exact order w′. The ratio of h′R′/w′ to hR/w
is a positive integer. Overlapping bounds excluding a ratio of two or more
prove completeness under GRH. Ordinary class number one follows unconditionally
when the generating base has relation index one. The narrow class number
also uses the rank of the real signs. The verifier does not compute the
structure of the narrow class group.

### Ordinary and narrow class number formulas

The first argument is `auto` or the prime-power cutoff X (at least 69). The rest
are the same arguments as for `unit_group`.

```sh
cargo run --example class_number_formula -- 1024 2 3 -2 0 1
cargo run --example class_number_formula -- 1024 13 24 -3 0 1
```

The intervals for log(h R) and log(h⁺ R⁺) assume GRH for the zeta functions
of K and Q, using [Belabas and Friedman, Theorem 1](https://arxiv.org/abs/1305.0035).
R⁺ uses totally positive units. In totally imaginary fields the example
also assumes that the candidate torsion generator has maximal order.
The library can bound log(h R / w) without this extra assumption.

The signature rank includes −1. With s independent signs at r real places,
the example reports 2^(r−s) as an upper bound for h⁺/h. This is exact when
the supplied units realize all possible unit signatures. The sign calculation
does not require GRH. The intervals alone do not certify completeness of the
unit group or determine either class number.
