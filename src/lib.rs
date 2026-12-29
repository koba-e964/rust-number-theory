//! Public entry point for the number theory workspace.

pub use number_theory_class as class;
pub use number_theory_fields::{
    algebraic, discriminant, embeddings, factorize, ideal, integral_basis, mult_table,
    numerical_roots, order, poly_mod, polynomial, prime_decomp, resultant, ring_of_integers,
};

pub mod ecm;
pub mod ecm_parallel;
pub mod inverse;
pub mod perfect_power;
pub mod poly_z;
pub mod prime;
