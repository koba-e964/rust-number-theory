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
Take a look at the file `data/input-discriminant.yml`.

```
# Find the discriminant of 2x^3 + x^2 - 2x + 3.
# To feed this file to the executable, run `cargo run data/input-discriminant.yml'.
# The output should be {"discriminant":"-1132"}.
input:
  polynomials:
    -
      - '3'
      - '-2'
      - '1'
      - '2'

to_find:
  - 'discriminant'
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

### Heuristic unit group

For the field defined by x² − 2, run

```sh
cargo run --example unit_group -- 2 3 -2 0 1
```

The first two arguments bound the rational primes (inclusive) and the number
of candidates to try. The remaining arguments give the coefficients of a
monic irreducible polynomial, starting with the constant term.

Generator coordinates refer to the printed integral basis. In this example
the torsion order is 2, the free rank is 1, and the subgroup regulator is
approximately 0.881373587020. The search does not certify that the generators
span the entire unit group.
