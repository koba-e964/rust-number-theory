//! Computes the Hermite normal form (HNF) of a given matrix.
use num::{BigInt, Integer, One, Signed, Zero};
use std::fmt::Display;

/// A matrix guaranteed to be in HNF.
///
/// Unlike the convention in \[Cohen\], an HNF is represented as a *lower*-triangular matrix and constructed by using only elementary *row* operations.
/// This convention is justified as follows: it is natural to treat an HNF as a sequence of basis vectors.
/// Sequences of vectors are indexed as `a[i][j]`; in this indexing,
/// `a[i]` is treated as a row vector in the ordinary matrix indexing.
/// Therefore, it is better understood as a sequence of row vectors than a sequence of column vectors.
#[allow(clippy::upper_case_acronyms)]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HNF(pub(crate) Vec<Vec<BigInt>>);

impl HNF {
    /// Construct the sum module of the given two modules. The resulting module is returned as an HNF.
    pub fn union(a: &HNF, b: &HNF) -> HNF {
        assert_eq!(a.0[0].len(), b.0[0].len());
        let rows = a.0.iter().chain(&b.0).cloned().collect();
        reduce::<true, false>(rows).0
    }
    /// Algorithm 2.4.4 in \[Cohen\]
    /// Computes the HNF of a given matrix.
    ///
    /// \[Cohen\]: Cohen, Henri. A course in computational algebraic number theory. Vol. 138. Springer Science & Business Media, 2013.
    pub fn new(a: &[Vec<BigInt>]) -> HNF {
        reduce::<true, false>(a.to_vec()).0
    }

    /// Returns a collection of row vectors u s.t. uA = 0.
    /// Returned elements are guaranteed to be linearly independent.
    pub fn kernel(a: &[Vec<BigInt>]) -> Vec<Vec<BigInt>> {
        let (_, mut u, nullity) = reduce::<false, true>(a.to_vec());
        u.truncate(nullity);
        u
    }

    pub fn as_vecs(&self) -> Vec<Vec<BigInt>> {
        self.0.clone()
    }

    pub fn into_vecs(self) -> Vec<Vec<BigInt>> {
        self.0
    }

    pub fn determinant(&self) -> BigInt {
        let mut prod = BigInt::from(1);
        if self.dim() != self.deg() {
            return BigInt::zero();
        }
        #[allow(clippy::needless_range_loop)]
        for i in 0..self.0.len() {
            prod *= &self.0[i][i];
        }
        prod
    }

    pub fn dim(&self) -> usize {
        self.0.len()
    }

    pub fn deg(&self) -> usize {
        if self.dim() == 0 {
            0
        } else {
            self.0[0].len()
        }
    }
}

impl Display for HNF {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> Result<(), std::fmt::Error> {
        let &HNF(inner) = &self;
        if inner.is_empty() {
            return write!(f, "()");
        }
        let n = inner[0].len();
        for row in inner {
            assert_eq!(row.len(), n);
            #[allow(clippy::needless_range_loop)]
            for j in 0..n {
                write!(f, "{}{}", row[j], if j + 1 == n { "\n" } else { " " })?;
            }
        }
        Ok(())
    }
}

impl AsRef<[Vec<BigInt>]> for HNF {
    fn as_ref(&self) -> &[Vec<BigInt>] {
        &self.0
    }
}

pub fn hnf_with_ker(a: &[Vec<BigInt>]) -> (HNF, Vec<Vec<BigInt>>) {
    let (form, mut transform, nullity) = hnf_with_u(a);
    transform.truncate(nullity);
    (form, transform)
}

/// Algorithm 2.4.4 in \[Cohen\].
/// Returns the HNF, a unimodular matrix U and the left nullity k.
/// The first k rows of UA are zero and the remaining rows form the HNF.
///
/// \[Cohen\]: Cohen, Henri. A course in computational algebraic number theory. Vol. 138. Springer Science & Business Media, 2013.
pub fn hnf_with_u(a: &[Vec<BigInt>]) -> (HNF, Vec<Vec<BigInt>>, usize) {
    reduce::<true, true>(a.to_vec())
}

// HNF-only callers need no transformation matrix. Kernel-only callers
// need the transformation of active rows, but can leave pivot rows unfinished.
fn reduce<const FORM: bool, const TRACK: bool>(
    mut a: Vec<Vec<BigInt>>,
) -> (HNF, Vec<Vec<BigInt>>, usize) {
    let n = a.len();
    let mut u = Vec::new();
    if TRACK {
        u = vec![vec![BigInt::zero(); n]; n];
        for (i, row) in u.iter_mut().enumerate() {
            row[i] = BigInt::one();
        }
    }

    // Rows [0, active) vanish in every column to the right of col.
    let mut active = n;
    for col in (0..a.first().map_or(0, Vec::len)).rev() {
        if active == 0 {
            break;
        }
        let pivot = active - 1;
        while let Some(first) = a[..pivot].iter().position(|row| !row[col].is_zero()) {
            // Preserve the first minimum on ties so U stays deterministic.
            let mut best = first;
            for j in first + 1..active {
                if a[best][col].magnitude().is_one() {
                    break;
                }
                let x = &a[j][col];
                if !x.is_zero() && x.magnitude() < a[best][col].magnitude() {
                    best = j;
                }
            }
            a.swap(best, pivot);
            if TRACK {
                u.swap(best, pivot);
            }
            for j in first..pivot {
                reduce_row::<TRACK>(&mut a, &mut u, j, pivot, col);
            }
        }
        if a[pivot][col].is_zero() {
            continue;
        }
        active -= 1;
        if FORM {
            if a[pivot][col].is_negative() {
                for x in &mut a[pivot][..=col] {
                    *x *= -1;
                }
                if TRACK {
                    for x in &mut u[pivot] {
                        *x *= -1;
                    }
                }
            }
            for j in pivot + 1..n {
                reduce_row::<TRACK>(&mut a, &mut u, j, pivot, col);
            }
        }
    }
    let form = if FORM {
        a.split_off(active)
    } else {
        Vec::new()
    };
    (HNF(form), u, active)
}

fn reduce_row<const TRACK: bool>(
    a: &mut [Vec<BigInt>],
    u: &mut [Vec<BigInt>],
    row: usize,
    pivot: usize,
    col: usize,
) {
    let x = &a[row][col];
    let divisor = &a[pivot][col];
    if x.is_zero() || (x.sign() == divisor.sign() && x.magnitude() < divisor.magnitude()) {
        return;
    }
    let q = if divisor.is_one() {
        x.clone()
    } else {
        x.div_floor(divisor)
    };
    subtract_multiple(a, row, pivot, col + 1, &q);
    if TRACK {
        subtract_multiple(u, row, pivot, u.len(), &q);
    }
}

fn subtract_multiple(
    matrix: &mut [Vec<BigInt>],
    row: usize,
    pivot: usize,
    width: usize,
    q: &BigInt,
) {
    let (target, source) = if row < pivot {
        let (before, after) = matrix.split_at_mut(pivot);
        (&mut before[row], &after[0])
    } else {
        let (before, after) = matrix.split_at_mut(row);
        (&mut after[0], &before[pivot])
    };
    for (x, y) in target.iter_mut().zip(&source[..width]) {
        if y.is_zero() {
            continue;
        }
        if q.is_one() {
            *x -= y;
        } else if q.magnitude().is_one() {
            *x += y;
        } else {
            *x -= y * q;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn specialized_reductions_match_the_full_transform() {
        // Include empty, tall, wide and singular inputs, negative pivots,
        // tied magnitudes and zero columns.
        for rows in 0..=6 {
            for cols in 0..=6 {
                for seed in 0..8 {
                    let a: Vec<Vec<BigInt>> = (0..rows)
                        .map(|i| {
                            (0..cols)
                                .map(|j| ((i * j + seed * i + j * j + seed) % 7 - 3).into())
                                .collect()
                        })
                        .collect();
                    let (form, transform, k) = hnf_with_u(&a);
                    assert_eq!(form.dim() + k, a.len());
                    assert_eq!(HNF::new(&a), form);
                    assert_eq!(HNF::kernel(&a), transform[..k]);
                    assert_eq!(hnf_with_ker(&a), (form.clone(), transform[..k].to_vec()));
                    for (i, row) in transform.iter().enumerate() {
                        for j in 0..cols as usize {
                            let value: BigInt = row.iter().zip(&a).map(|(c, r)| c * &r[j]).sum();
                            if i < k {
                                assert!(value.is_zero());
                            } else {
                                assert_eq!(value, form.0[i - k][j]);
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn zero_columns_give_the_entire_left_kernel() {
        let (hnf, kernel) = hnf_with_ker(&[vec![], vec![]]);
        assert_eq!(hnf.dim(), 0);
        assert_eq!(
            kernel,
            vec![vec![1.into(), 0.into()], vec![0.into(), 1.into()]]
        );
    }

    #[test]
    fn hnf_returns_nonnegative_matrix() {
        // 3 1
        // 1 1
        let a: Vec<Vec<BigInt>> = vec![vec![3.into(), 1.into()], vec![1.into(), 1.into()]];
        let hnf = HNF::new(&a);
        assert_eq!(
            hnf.0,
            vec![vec![2.into(), 0.into()], vec![1.into(), 1.into()]],
        )
    }

    #[test]
    fn hnf_works_with_zero_rows() {
        // 0 0
        // 3 1
        // 1 1
        let a: Vec<Vec<BigInt>> = vec![
            vec![0.into(), 0.into()],
            vec![3.into(), 1.into()],
            vec![1.into(), 1.into()],
        ];
        let hnf = HNF::new(&a);
        assert_eq!(
            hnf.0,
            vec![vec![2.into(), 0.into()], vec![1.into(), 1.into()]],
        );
    }

    #[test]
    fn hnf_works_with_zero_columns() {
        // 2 0 1 0
        // 1 1 0 0
        let a: Vec<Vec<BigInt>> = vec![
            vec![2.into(), 0.into(), 1.into(), 0.into()],
            vec![1.into(), 1.into(), 0.into(), 0.into()],
        ];
        let hnf = HNF::new(&a);
        assert_eq!(
            hnf.0,
            vec![
                vec![1.into(), 1.into(), 0.into(), 0.into()],
                vec![2.into(), 0.into(), 1.into(), 0.into()],
            ]
        );
    }

    #[test]
    fn hnf_terminates() {
        // 1516
        // -154
        // -336
        // -1423
        let a: Vec<Vec<BigInt>> = vec![
            vec![1516.into()],
            vec![(-154).into()],
            vec![(-336).into()],
            vec![(-1423).into()],
        ];
        let hnf = HNF::new(&a);
        assert_eq!(hnf.0.len(), 1);
    }

    #[test]
    fn kernel_works() {
        // 5 0
        // 7 0
        // 2 0
        let a: Vec<Vec<BigInt>> = vec![
            vec![5.into(), 0.into()],
            vec![7.into(), 0.into()],
            vec![2.into(), 0.into()],
        ];
        let kern = HNF::kernel(&a);
        let kern = HNF::new(&kern);
        // ker A is a 2-dimensional Z-module, spanned by e.g. {(-1 1 -1), (2 0 -5)}.
        // Whatever its "reduction" is, it has two rows, each of which A annihilates.
        assert_eq!(kern.0.len(), 2);
        for row in &kern.0 {
            assert_eq!(&row[0] * 5 + &row[1] * 7 + &row[2] * 2, 0.into());
        }
    }
}
