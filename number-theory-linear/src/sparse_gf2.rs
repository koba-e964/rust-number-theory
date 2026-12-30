//! Sparse binary matrices and probabilistic right-kernel search.

use rand::Rng;

const WIDTH: usize = u64::BITS as usize;

/// Row-compressed matrix over GF(2).
pub struct SparseMatrix {
    cols: usize,
    ends: Vec<usize>,
    indices: Vec<usize>,
}

impl SparseMatrix {
    /// Column indices are zero-based. Repeated indices cancel in pairs.
    /// Returns the first out-of-range index, if any.
    pub fn from_rows(
        cols: usize,
        rows: impl IntoIterator<Item = impl IntoIterator<Item = usize>>,
    ) -> Result<Self, usize> {
        let mut ends = vec![0];
        let mut indices = Vec::new();
        for row in rows {
            for j in row {
                if j >= cols {
                    return Err(j);
                }
                indices.push(j);
            }
            ends.push(indices.len());
        }
        Ok(Self {
            cols,
            ends,
            indices,
        })
    }

    fn rows(&self) -> impl Iterator<Item = &[usize]> {
        self.ends.windows(2).map(|r| &self.indices[r[0]..r[1]])
    }

    /// Multiply 64 vectors in parallel. For rectangular A use the symmetric
    /// operator [0 A^T; A 0], with the right coordinates first.
    fn multiply(&self, x: &[u64], out: &mut [u64]) {
        if self.ends.len() - 1 == self.cols {
            for (y, row) in out.iter_mut().zip(self.rows()) {
                *y = row.iter().fold(0, |sum, &j| sum ^ x[j]);
            }
        } else {
            let (right, left) = out.split_at_mut(self.cols);
            right.fill(0);
            for ((y, &v), row) in left.iter_mut().zip(&x[self.cols..]).zip(self.rows()) {
                *y = 0;
                for &j in row {
                    *y ^= x[j];
                    right[j] ^= v;
                }
            }
        }
    }

    /// Run one block Wiedemann trial and return up to `limit` independent
    /// right-kernel vectors (at most 64). Each vector lists its set columns.
    /// A short or empty result does not certify the nullity. Pass a seeded
    /// RNG for reproducibility or advance the RNG for a fresh trial.
    pub fn right_kernel(&self, limit: usize, rng: &mut impl Rng) -> Vec<Vec<usize>> {
        if limit == 0 || self.cols == 0 {
            return Vec::new();
        }
        let rows = self.ends.len() - 1;
        let n = if rows == self.cols {
            rows
        } else {
            rows + self.cols
        };
        let steps = 2 * n.div_ceil(WIDTH) + 16;
        let start: Vec<u64> = (0..n).map(|_| rng.gen()).collect();
        // Hash coordinates into buckets, then mix buckets with a dense
        // binary projection. This keeps projection work linear in n.
        const BUCKETS: usize = 256;
        let masks: [u64; BUCKETS] = std::array::from_fn(|_| rng.gen());
        let buckets: Vec<usize> = (0..n).map(|_| rng.gen_range(0..BUCKETS)).collect();
        let mut state = start.clone();
        let mut next = vec![0; n];
        let mut moments = Vec::with_capacity(steps);
        for _ in 0..steps {
            self.multiply(&state, &mut next);
            std::mem::swap(&mut state, &mut next);
            let mut sums = [0; BUCKETS];
            for (&value, &bucket) in state.iter().zip(&buckets) {
                sums[bucket] ^= value;
            }
            let mut projected = [0; WIDTH];
            for (&mask, sum) in masks.iter().zip(sums) {
                let mut mask = mask;
                while mask != 0 {
                    projected[mask.trailing_zeros() as usize] ^= sum;
                    mask &= mask - 1;
                }
            }
            moments.push(transpose(projected));
        }

        let relations = generators(&moments);
        let mut solutions = Vec::new();
        let mut basis: Vec<(usize, Vec<u64>)> = Vec::new();
        // Reverse each denominator and accumulate all candidate vectors
        // together. Byte tables apply a 64-by-64 coefficient matrix to a
        // packed row of B^k V in eight lookups.
        state.copy_from_slice(&start);
        let mut candidates = vec![0u64; self.cols];
        let max_degree = relations.iter().map(|r| r.degree).max().unwrap_or(0);
        for k in 0..=max_degree {
            let mut columns = [0; WIDTH];
            for (lane, rel) in relations.iter().enumerate() {
                if let Some(d) = rel.degree.checked_sub(k) {
                    columns[lane] = rel.poly.get(d).copied().unwrap_or(0);
                }
            }
            let bits = transpose(columns);
            let mut tables = [[0; 256]; 8];
            for (table, group) in tables.iter_mut().zip(bits.chunks_exact(8)) {
                for (bit, &mask) in group.iter().enumerate() {
                    let half = 1 << bit;
                    for v in 0..half {
                        table[half + v] = table[v] ^ mask;
                    }
                }
            }
            for (out, &row) in candidates.iter_mut().zip(&state) {
                for (table, byte) in tables.iter().zip(row.to_le_bytes()) {
                    *out ^= table[usize::from(byte)];
                }
            }
            if k < max_degree {
                self.multiply(&state, &mut next);
                std::mem::swap(&mut state, &mut next);
            }
        }
        let invalid = self.rows().fold(0, |invalid, row| {
            invalid | row.iter().fold(0, |v, &j| v ^ candidates[j])
        });
        for lane in 0..relations.len() {
            if invalid >> lane & 1 != 0 {
                continue;
            }
            let mut reduced = vec![0u64; self.cols.div_ceil(WIDTH)];
            for (j, &v) in candidates.iter().enumerate() {
                reduced[j / WIDTH] |= ((v >> lane) & 1) << (j % WIDTH);
            }
            for (pivot, v) in &basis {
                if reduced[pivot / WIDTH] >> (pivot % WIDTH) & 1 != 0 {
                    for (word, &b) in reduced.iter_mut().zip(v) {
                        *word ^= b;
                    }
                }
            }
            if let Some((i, &word)) = reduced.iter().enumerate().find(|(_, w)| **w != 0) {
                let pivot = i * WIDTH + word.trailing_zeros() as usize;
                basis.push((pivot, reduced));
                solutions.push(
                    (0..self.cols)
                        .filter(|&j| candidates[j] >> lane & 1 != 0)
                        .collect(),
                );
                if solutions.len() == limit {
                    break;
                }
            }
        }
        solutions
    }
}

fn transpose(rows: [u64; WIDTH]) -> [u64; WIDTH] {
    let mut cols = [0; WIDTH];
    for (i, mut row) in rows.into_iter().enumerate() {
        while row != 0 {
            cols[row.trailing_zeros() as usize] |= 1 << i;
            row &= row - 1;
        }
    }
    cols
}

struct Relation {
    degree: usize,
    poly: Vec<u64>,
    residual: Vec<u64>,
    offset: usize,
}

// Incremental shifted approximant basis of [S(x) | I]. Each column
// represents (p,q) with residual S*p + q, where S starts at X^T B V.
// Track max(deg p, 1 + deg q), so coefficients from that degree onward
// are homogeneous recurrence equations. Only p is needed for recovery.
fn generators(moments: &[[u64; WIDTH]]) -> Vec<Relation> {
    let steps = moments.len();
    let mut basis = Vec::with_capacity(2 * WIDTH);
    for i in 0..WIDTH {
        basis.push(Relation {
            degree: 0,
            poly: vec![1 << i],
            residual: moments.iter().map(|s| s[i]).collect(),
            offset: 0,
        });
        let mut unit = vec![0; steps];
        unit[0] = 1 << i;
        basis.push(Relation {
            degree: 1,
            poly: vec![],
            residual: unit,
            offset: 0,
        });
    }
    for remaining in (1..=steps).rev() {
        basis.sort_by_key(|r| r.degree);
        let mut pivots = [None::<usize>; WIDTH];
        for i in 0..basis.len() {
            let (prior, rest) = basis.split_at_mut(i);
            let col = &mut rest[0];
            loop {
                let discrepancy = col.residual[col.offset];
                if discrepancy == 0 {
                    col.offset += 1;
                    break;
                }
                let bit = discrepancy.trailing_zeros() as usize;
                let Some(j) = pivots[bit] else {
                    pivots[bit] = Some(i);
                    break;
                };
                let src = &prior[j];
                for (a, b) in col.residual[col.offset..col.offset + remaining]
                    .iter_mut()
                    .zip(&src.residual[src.offset..])
                {
                    *a ^= b;
                }
                if col.poly.len() < src.poly.len() {
                    col.poly.resize(src.poly.len(), 0);
                }
                for (a, b) in col.poly.iter_mut().zip(&src.poly) {
                    *a ^= b;
                }
            }
        }
        // Multiplying a pivot by x postpones its current discrepancy to
        // the next order, so its residual buffer stays at the same offset.
        for j in pivots.into_iter().flatten() {
            let col = &mut basis[j];
            col.degree += 1;
            if !col.poly.is_empty() {
                col.poly.insert(0, 0);
            }
        }
    }
    basis.retain(|r| r.degree < steps && r.poly.iter().any(|&v| v != 0));
    basis.sort_by_key(|r| r.degree);
    basis.truncate(WIDTH);
    basis
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, SeedableRng};

    #[test]
    fn rectangular_and_square() {
        for extras in [0, 3, 7] {
            // Disjoint chains force each of three groups to be constant.
            let mut rows: Vec<Vec<usize>> = (3..240).map(|i| vec![i - 3, i]).collect();
            rows.extend((0..extras).map(|_| vec![0, 3]));
            let a = SparseMatrix::from_rows(240, rows).unwrap();
            let found = a.right_kernel(5, &mut StdRng::seed_from_u64(31));
            assert_eq!(found.len(), 3);
            let mut span = vec![0];
            for v in found {
                let mask = (0..3).fold(0, |m, j| m | (usize::from(v.contains(&j)) << j));
                assert_eq!(
                    v,
                    (0..240)
                        .filter(|j| mask >> (j % 3) & 1 != 0)
                        .collect::<Vec<_>>()
                );
                assert!(!span.contains(&mask));
                span.extend(span.clone().into_iter().map(|x| x ^ mask));
            }
        }
    }

    #[test]
    #[ignore = "release-mode scale check"]
    fn eighty_thousand_rows() {
        // Subtracting adjacent equations gives x[i] = x[i+5]. The
        // period has even parity, hence the right nullity is exactly four.
        let n = 80_000;
        let rows = (0..n).map(|i| (0..5).map(move |j| (i + j) % n));
        let a = SparseMatrix::from_rows(n, rows).unwrap();
        let found = a.right_kernel(4, &mut StdRng::seed_from_u64(42));
        assert_eq!(found.len(), 4);
        for v in found {
            let mut bits = vec![false; n];
            for j in v {
                bits[j] = true;
            }
            assert!(bits.iter().any(|&b| b));
            assert!((0..n).all(|i| !(0..5).fold(false, |p, j| p ^ bits[(i + j) % n])));
        }
    }

    #[test]
    fn boundary_cases() {
        let mut rng = StdRng::seed_from_u64(42);
        assert!(SparseMatrix::from_rows(1, [[1]]).is_err());
        let a = SparseMatrix::from_rows(2, [[0], [1]]).unwrap();
        assert!(a.right_kernel(4, &mut rng).is_empty());
        let a = SparseMatrix::from_rows(1, [[0, 0]]).unwrap();
        assert_eq!(a.right_kernel(2, &mut rng), vec![vec![0]]);
        assert!(a.right_kernel(0, &mut rng).is_empty());
    }
}
