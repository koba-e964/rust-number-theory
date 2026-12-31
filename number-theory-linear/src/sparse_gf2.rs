//! Sparse binary matrices and probabilistic right-kernel search.

use rand::Rng;

/// Per-column value used by the optional XOR constraint.
pub type AssocData = u64;
const WIDTH: usize = AssocData::BITS as usize;

const BLOCK_WIDTH: usize = u64::BITS as usize;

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

    /// Build a matrix with `rows` rows and one column per item in `cols`.
    /// Each column lists zero-based row indices. Repeated indices cancel in
    /// pairs. Returns the first out-of-range row index, if any.
    pub fn from_cols(
        rows: usize,
        cols: impl IntoIterator<Item = impl IntoIterator<Item = usize>>,
    ) -> Result<Self, usize> {
        let mut by_row = vec![Vec::new(); rows];
        let mut num_cols = 0;
        for col in cols {
            for i in col {
                by_row.get_mut(i).ok_or(i)?.push(num_cols);
            }
            num_cols += 1;
        }
        Self::from_rows(num_cols, by_row)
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
        let steps = 2 * n.div_ceil(BLOCK_WIDTH) + 16;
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
            let mut projected = [0; BLOCK_WIDTH];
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
            let mut columns = [0; BLOCK_WIDTH];
            for (lane, rel) in relations.iter().enumerate() {
                if let Some(d) = rel.degree.checked_sub(k) {
                    columns[lane] = rel.poly.get(d).copied().unwrap_or(0);
                }
            }
            let bits = transpose(columns);
            let mut tables = [[0; 256]; 8];
            for (table, group) in tables.iter_mut().zip(bits.chunks(8)) {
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
            let mut reduced = vec![0u64; self.cols.div_ceil(BLOCK_WIDTH)];
            for (j, &v) in candidates.iter().enumerate() {
                reduced[j / BLOCK_WIDTH] |= ((v >> lane) & 1) << (j % BLOCK_WIDTH);
            }
            for (pivot, v) in &basis {
                if reduced[pivot / BLOCK_WIDTH] >> (pivot % BLOCK_WIDTH) & 1 != 0 {
                    for (word, &b) in reduced.iter_mut().zip(v) {
                        *word ^= b;
                    }
                }
            }
            if let Some((i, &word)) = reduced.iter().enumerate().find(|(_, w)| **w != 0) {
                let pivot = i * BLOCK_WIDTH + word.trailing_zeros() as usize;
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

    /// Find independent right-kernel vectors whose selected column tags XOR to zero.
    /// Each result lists its set columns in ascending order. One randomized trial
    /// uses up to 64 ordinary kernel vectors and returns at most `limit` results.
    /// A short result does not certify the dimension of the constrained kernel.
    ///
    /// # Panics
    ///
    /// Panics if `tags` does not contain exactly one entry per matrix column.
    pub fn right_kernel_with_xor(
        &self,
        tags: &[AssocData],
        limit: usize,
        rng: &mut impl Rng,
    ) -> Vec<Vec<usize>> {
        assert_eq!(tags.len(), self.cols, "expected one tag per matrix column");
        if limit == 0 || self.cols == 0 {
            return Vec::new();
        }

        let count = limit.saturating_add(WIDTH).min(BLOCK_WIDTH);
        let candidates = self.right_kernel(count, rng);
        let mut lanes_by_column = vec![0u64; self.cols];
        let mut pivots = [None; WIDTH];
        let mut solutions = Vec::new();
        for (lane, columns) in candidates.into_iter().enumerate() {
            let mut combination = 1u64 << lane;
            let mut tag = 0;
            for j in columns {
                tag ^= tags[j];
                lanes_by_column[j] |= combination;
            }

            // Apply each pivot operation to both the tag and its coefficients
            // in the independent kernel basis. A dependency retains its new
            // lane, so the recovered vectors are also independent.
            while tag != 0 {
                let pivot = &mut pivots[tag.trailing_zeros() as usize];
                if let Some((pivot_tag, pivot_lanes)) = *pivot {
                    tag ^= pivot_tag;
                    combination ^= pivot_lanes;
                } else {
                    *pivot = Some((tag, combination));
                    break;
                }
            }
            if tag == 0 {
                solutions.push(
                    lanes_by_column
                        .iter()
                        .enumerate()
                        .filter_map(|(j, lanes)| {
                            ((lanes & combination).count_ones() % 2 == 1).then_some(j)
                        })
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

fn transpose(rows: [u64; BLOCK_WIDTH]) -> [u64; BLOCK_WIDTH] {
    let mut cols = [0; BLOCK_WIDTH];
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
fn generators(moments: &[[u64; BLOCK_WIDTH]]) -> Vec<Relation> {
    let steps = moments.len();
    let mut basis = Vec::with_capacity(2 * BLOCK_WIDTH);
    for i in 0..BLOCK_WIDTH {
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
        let mut pivots = [None::<usize>; BLOCK_WIDTH];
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
    basis.truncate(BLOCK_WIDTH);
    basis
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, SeedableRng};

    #[test]
    fn from_cols_preserves_dimensions_and_entries() {
        let cols = [vec![2, 0, 2], vec![], vec![0, 2], vec![]];
        let a = SparseMatrix::from_cols(3, cols).unwrap();
        let b = SparseMatrix::from_rows(4, [vec![0, 2], vec![], vec![0, 0, 2]]).unwrap();
        assert_eq!(a.cols, b.cols);
        assert!(a.rows().eq(b.rows()));

        let no_cols = SparseMatrix::from_cols(3, Vec::<Vec<usize>>::new()).unwrap();
        assert_eq!((no_cols.rows().count(), no_cols.cols), (3, 0));
        let no_rows = SparseMatrix::from_cols(0, [[], []]).unwrap();
        assert_eq!((no_rows.rows().count(), no_rows.cols), (0, 2));
        assert_eq!(SparseMatrix::from_cols(3, [[0, 2], [4, 3]]).err(), Some(4));
    }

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
    fn poc_linear_algebra_gf2() {
        // From poc/linear-algebra-gf2.sage
        #[allow(clippy::identity_op)]
        let cols = vec![
            vec![0],
            vec![3, 6 + 1, 6 + 2],
            vec![6 + 0],
            vec![2, 5],
            vec![0, 1, 4, 6 + 0],
            vec![0, 2, 3, 6 + 0, 6 + 4],
            vec![1, 6 + 2, 6 + 3],
            vec![3],
            vec![1, 2, 6 + 0, 6 + 1],
            vec![0, 1, 6 + 0],
            vec![2],
            vec![4, 6 + 0, 6 + 2, 6 + 4],
        ];
        let a = SparseMatrix::from_cols(6 + 5, cols).unwrap();
        let tags = vec![0, 1, 0, 1, 1, 0, 0, 1, 1, 2, 3, 1];
        let found = a.right_kernel_with_xor(&tags, 5, &mut StdRng::seed_from_u64(31));
        assert_eq!(found.len(), 1);
        assert_eq!(found[0], [1, 4, 5, 8, 11]);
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

        // Setting x[0] = 0 removes one of the four kernel dimensions.
        let mut tags = vec![0; n];
        tags[0] = AssocData::MAX;
        let tagged = a.right_kernel_with_xor(&tags, 4, &mut StdRng::seed_from_u64(42));
        assert_eq!(tagged.len(), 3);
        for v in tagged {
            assert!(!v.is_empty());
            assert!(!v.contains(&0));
            let mut bits = vec![false; n];
            for j in v {
                bits[j] = true;
            }
            assert!((0..n).all(|i| !(0..5).fold(false, |p, j| p ^ bits[(i + j) % n])));
        }
    }

    #[test]
    fn tagged_kernel_matches_exhaustive_search() {
        // x0 = x1 leaves three free bits. Vary the high tag bit over
        // every column pattern, with an independent low bit on column 2.
        let a = SparseMatrix::from_rows(4, [[0, 1]]).unwrap();
        for pattern in 0..16u32 {
            let tags: Vec<_> = (0..4)
                .map(|j| {
                    (AssocData::from((pattern >> j & 1) != 0) << (WIDTH - 1))
                        | AssocData::from(j == 2)
                })
                .collect();
            let expected: Vec<_> = (0..16u32)
                .filter(|&x| {
                    x & 1 == (x >> 1) & 1
                        && (0..4)
                            .filter(|j| x >> j & 1 != 0)
                            .fold(0, |v, j| v ^ tags[j])
                            == 0
                })
                .collect();
            for limit in [0, 1, usize::MAX] {
                let found = a.right_kernel_with_xor(&tags, limit, &mut StdRng::seed_from_u64(31));
                assert_eq!(found.len(), limit.min(expected.len().ilog2() as usize));
                let mut span = vec![0];
                for cols in found {
                    assert!(cols.windows(2).all(|p| p[0] < p[1]));
                    let x = cols.iter().fold(0, |v, j| v | (1 << j));
                    assert!(expected.contains(&x));
                    assert!(!span.contains(&x));
                    span.extend(span.clone().into_iter().map(|v| v ^ x));
                }
            }
        }
    }

    #[test]
    #[should_panic(expected = "expected one tag per matrix column")]
    fn tagged_kernel_requires_one_tag_per_column() {
        let a = SparseMatrix::from_rows(2, [[0, 1]]).unwrap();
        a.right_kernel_with_xor(&[0], 0, &mut StdRng::seed_from_u64(31));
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
