use num::{BigInt, Integer, One, Signed, Zero};
use number_theory_linear::hnf::HNF;

use super::{Proof, Verification};

impl Verification {
    /// Invariant factors of the ordinary ideal class group and their proof status.
    /// Each entry d denotes a cyclic group of order d and divides the next entry.
    /// An empty list denotes the trivial group. Returns None if the collected
    /// relations have not been proved to present the class group.
    pub fn class_group_invariant_factors(&self) -> Option<(Vec<BigInt>, Proof)> {
        let (order, proof) = self.class_number.as_ref()?;
        let hnf = self.relation_hnf.as_ref()?;
        if *proof == Proof::Inconclusive || hnf.dim() != hnf.deg() || hnf.determinant() != *order {
            return None;
        }
        Some((invariant_factors(hnf), *proof))
    }
}

// The rows present a finite quotient of Z^n. In lower row HNF a diagonal
// 1 is the only nonzero entry in its column, so that generator and its
// defining relation can be removed together before diagonalization.
fn invariant_factors(hnf: &HNF) -> Vec<BigInt> {
    let rows = hnf.as_ref();
    let keep: Vec<_> = (0..rows.len()).filter(|&i| !rows[i][i].is_one()).collect();
    let mut matrix: Vec<Vec<BigInt>> = keep
        .iter()
        .map(|&i| keep.iter().map(|&j| rows[i][j].clone()).collect())
        .collect();

    let mut factors: Vec<BigInt> = Vec::new();
    for k in 0..matrix.len() {
        // Isolate one cyclic summand by unimodular row and column operations.
        // Full rank ensures that column k has a nonzero entry in the block.
        let pivot = (k..matrix.len())
            .find(|&i| !matrix[i][k].is_zero())
            .unwrap();
        matrix.swap(k, pivot);
        loop {
            let (head, rest) = matrix.split_at_mut(k + 1);
            let pivot = &mut head[k];
            for row in rest {
                while !row[k].is_zero() {
                    let q = &row[k] / &pivot[k];
                    for (x, y) in row[k..].iter_mut().zip(&pivot[k..]) {
                        *x -= &q * y;
                    }
                    if !row[k].is_zero() {
                        // The nonzero remainder strictly shrinks the pivot.
                        std::mem::swap(row, pivot);
                    }
                }
            }
            if pivot[k + 1..].iter().all(Zero::is_zero) {
                break;
            }
            // Transposing the remaining block exchanges rows and columns
            // without changing its invariant factors.
            for i in k..matrix.len() {
                let (before, after) = matrix.split_at_mut(i);
                for j in k..i {
                    std::mem::swap(&mut before[j][i], &mut after[0][j]);
                }
            }
        }

        // Insert the new order into the divisibility chain using
        // C_a x C_b = C_gcd(a,b) x C_lcm(a,b).
        let mut carry = matrix[k][k].abs();
        for d in &mut factors {
            let (gcd, lcm) = d.gcd_lcm(&carry);
            *d = gcd;
            carry = lcm;
        }
        factors.push(carry);
    }
    factors.retain(|d| !d.is_one());
    factors
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn relations_determine_more_than_the_group_order() {
        let factors = |a: [[i32; 2]; 2]| {
            let rows = a.map(|row| row.map(BigInt::from).to_vec());
            invariant_factors(&HNF::new(&rows))
        };
        assert_eq!(factors([[2, 0], [0, 2]]), [BigInt::from(2), 2.into()]);
        assert_eq!(factors([[2, 0], [1, 2]]), [BigInt::from(4)]);
        assert_eq!(factors([[4, 0], [0, 6]]), [BigInt::from(2), 12.into()]);
    }

    #[test]
    fn eliminate_a_generator_and_reduce_coupled_relations() {
        // The second relation eliminates the second generator. In the
        // remaining 3x3 block the gcds of minors of sizes 1, 2, 3 are 2, 4, 240.
        let rows = [[4, 0, 0, 0], [1, 1, 0, 0], [2, 0, 6, 0], [2, 0, 4, 10]]
            .map(|row| row.map(BigInt::from).to_vec());
        assert_eq!(
            invariant_factors(&HNF::new(&rows)),
            [2, 2, 60].map(BigInt::from)
        );
    }
}
