## Workspace crates

- `number-theory-fields` depends on `number-theory-linear`. It owns the number field modules below, including `factorize` and the polynomial operations needed for prime decomposition.
- `number-theory-class` depends on `number-theory-fields`, `number-theory-linear`, and `number-theory-elementary`. It owns the class group and unit modules listed below.
- `rust-number-theory` re-exports the field modules and exposes `number-theory-class` as `class`. It retains the CLI, examples, `prime`, `ecm`, `ecm_parallel`, `perfect_power`, `inverse`, and `poly_z`, and depends on all four library crates.

## Module dependencies

Modules in a section below can depend on modules in sections above.

## elementary number theory (possibly with BigInt)
- prime
- ecm
- ecm_parallel
- factorize
- perfect_power
- inverse

## elementary polynomial operations
- discriminant
- numerical_roots
- polynomial
- poly_mod/prim
- resultant

## algebraic number theory (concepts)
- algebraic
- embeddings
- mult_table
- order

## integral basis
- ideal
- integral_basis

## ring of integers
- ring_of_integers

## factorization of polynomials
- poly_mod - poly_mod/prim
- poly_z

## decomposition of primes
- prime_decomp
- prime_decomp/simple
- prime_decomp/bl

## logarithm intervals
- class/logarithm

## ideal class group and units
- class/class_number
- class/roots_of_unity
- class/regulator
- class/factor_base

## factor base generation
- class/factor_base/generation

## principal ideal relations
- class/relations

## unit candidates
- class/unit_group
- class/unit_group/basis

## logarithmic embeddings of factored candidates
- class/unit_group/precise

## real signs and unit signatures
- class/unit_group/precise/signs

## unit subgroup saturation
- class/unit_group/saturation

## unit basis search
- class/unit_group/search

## heuristic unit group
- class/unit_group/heuristic

## unit and class group verification
- class/unit_group/verification
