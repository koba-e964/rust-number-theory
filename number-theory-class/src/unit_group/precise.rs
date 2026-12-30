//! Bounded logarithms of products, using rational arithmetic and binary fixed point.

use super::FactoredUnitCandidate;
use num::{BigInt, BigRational as Q, Complex, Integer, One, Signed, ToPrimitive, Zero};
use number_theory_fields::{
    numerical_roots::try_find_roots_reim, polynomial::Polynomial, ring_of_integers::RingOfIntegers,
};

type Point = Complex<Q>;

#[derive(Debug, PartialEq, Eq)]
pub enum PrecisionError {
    /// The working precision is zero or overflows with guard bits.
    InvalidPrecision,
    /// Initial root search, refinement or separation failed.
    RootIsolation,
    /// The candidate comes from a different ring instance.
    IncompatibleRing,
    /// A bound on a factor magnitude includes zero.
    UnresolvedMagnitude,
}

/// Inclusive rational bounds for one weighted logarithm.
#[derive(Debug, PartialEq, Eq)]
pub struct LogInterval {
    pub lower: Q,
    pub upper: Q,
}

/// Reusable embeddings in a fixed order, real roots first and then one per
/// conjugate pair. Reuse this instance when comparing different candidates.
/// The order within each group can vary across initializations.
///
/// ```
/// use number_theory_class::{factor_base::FactorBase, unit_group::PreciseLogEmbeddings};
/// use number_theory_fields::{
///     algebraic::Algebraic, polynomial::Polynomial, ring_of_integers::RingOfIntegers,
/// };
/// use num::{BigInt, BigRational};
///
/// let poly = Polynomial::from_raw(vec![(-2).into(), 0.into(), 1.into()]);
/// let ring = RingOfIntegers::new(Algebraic::new(poly));
/// let base = FactorBase::new(&ring, 2);
/// let rows = base.collect_relations([vec![2.into(), 1.into()]], 1, 2).unwrap();
/// let reduced = base.reduce_relations_factored(&rows).unwrap();
/// let embeddings = PreciseLogEmbeddings::new(&ring, 128).unwrap();
/// let logs = embeddings.log_embedding(&reduced.unit_candidates[0]).unwrap();
/// let tolerance = BigRational::new(1.into(), BigInt::from(1) << 100);
/// assert!(logs.iter().all(|x| &x.upper - &x.lower < tolerance));
/// ```
pub struct PreciseLogEmbeddings<'ring> {
    ring: &'ring RingOfIntegers,
    roots: Vec<Point>,
    real: usize,
    radius: Q,
    log: BinaryLog,
}

impl<'ring> PreciseLogEmbeddings<'ring> {
    /// Use `bits` fractional bits (at least one), plus internal guard bits.
    /// This is working precision. Check the returned interval widths for
    /// accuracy, especially with large exponents or cancellation.
    /// The initial root search still requires suitable f64 approximations.
    pub fn new(ring: &'ring RingOfIntegers, bits: u32) -> Result<Self, PrecisionError> {
        if bits == 0 {
            return Err(PrecisionError::InvalidPrecision);
        }
        let work = bits
            .checked_add(32)
            .ok_or(PrecisionError::InvalidPrecision)?;
        let poly = &ring.theta().min_poly.dat;
        let approx = poly
            .iter()
            .map(ToPrimitive::to_f64)
            .collect::<Option<Vec<_>>>()
            .ok_or(PrecisionError::RootIsolation)?;
        let (re, im) = try_find_roots_reim(Polynomial::from_raw(approx))
            .ok_or(PrecisionError::RootIsolation)?;
        let real = re.len();
        let scale = BigInt::one() << work;
        let radius = Q::new(BigInt::one(), BigInt::one() << (bits + 16));
        let mut roots = Vec::new();
        for seed in re
            .into_iter()
            .map(Complex::from)
            .chain(im.into_iter().map(|z| Complex::new(z.re, z.im.abs())))
        {
            let root = refine(poly, seed, &scale, &radius).ok_or(PrecisionError::RootIsolation)?;
            roots.push(root);
        }
        if !disjoint(&roots, real, &radius, poly.len() - 1) {
            return Err(PrecisionError::RootIsolation);
        }
        Ok(Self {
            ring,
            roots,
            real,
            radius,
            log: BinaryLog::new(work),
        })
    }

    /// Enclose the sum of signed powers times log absolute values without
    /// expanding the product. Complex places have weight two. This does
    /// not verify the ideal relations or certify that the product is a unit.
    /// Increase precision if a factor cannot be separated from zero.
    pub fn log_embedding(
        &self,
        candidate: &FactoredUnitCandidate<'_, '_>,
    ) -> Result<Vec<LogInterval>, PrecisionError> {
        if !std::ptr::eq(self.ring.mult_table(), candidate.table) {
            return Err(PrecisionError::IncompatibleRing);
        }
        let mut sums = self
            .roots
            .iter()
            .map(|_| LogInterval {
                lower: Q::zero(),
                upper: Q::zero(),
            })
            .collect::<Vec<_>>();
        let degree = self.ring.order().deg();
        for (generator, exponent) in candidate.factors() {
            let coefficients: Vec<Q> = (0..degree)
                .map(|j| {
                    generator
                        .iter()
                        .enumerate()
                        .map(|(i, c)| self.ring.order().basis_coef(i, j) * c)
                        .sum()
                })
                .collect();
            for (i, (root, sum)) in self.roots.iter().zip(&mut sums).enumerate() {
                let (lo, hi) = magnitude_squared(&coefficients, root, &self.radius)
                    .ok_or(PrecisionError::UnresolvedMagnitude)?;
                // log |z|² includes the complex weight already.
                let weight = Q::new(
                    exponent.clone(),
                    if i < self.real { 2.into() } else { 1.into() },
                );
                let mut lower = self.log.bounds(lo).lower * &weight;
                let mut upper = self.log.bounds(hi).upper * &weight;
                if exponent.is_negative() {
                    std::mem::swap(&mut lower, &mut upper);
                }
                sum.lower += lower;
                sum.upper += upper;
            }
        }
        Ok(sums)
    }
}

fn size(z: &Point) -> Q {
    z.re.abs() + z.im.abs()
}

// The identity f'/f = sum 1/(z-root) puts some root within n |f/f'|.
// Test this bound exactly, even though Newton iterates are rounded.
fn refine(poly: &[BigInt], seed: Complex<f64>, scale: &BigInt, radius: &Q) -> Option<Point> {
    let mut z = Point::new(Q::from_float(seed.re)?, Q::from_float(seed.im)?);
    let round = |x: Q| Q::new((x.numer() * scale).div_floor(x.denom()), scale.clone());
    for _ in 0..(32 + scale.bits().ilog2()) {
        let mut value = Point::zero();
        let mut derivative = Point::zero();
        for c in poly.iter().rev() {
            derivative = derivative * &z + &value;
            value = value * &z + Q::from_integer(c.clone());
        }
        if derivative.is_zero() {
            return None;
        }
        let correction = value / derivative;
        if size(&correction) * BigInt::from(poly.len() - 1) <= *radius {
            return Some(z);
        }
        z -= correction;
        z = Point::new(round(z.re), round(z.im));
    }
    None
}

// Counting conjugates gives n disjoint disks, hence exactly one root per
// disk. A disk centered on the real axis must contain a real root.
fn disjoint(roots: &[Point], real: usize, radius: &Q, degree: usize) -> bool {
    let all: Vec<_> = roots
        .iter()
        .cloned()
        .chain(roots[real..].iter().map(Point::conj))
        .collect();
    let diameter_squared = (radius + radius).pow(2);
    all.len() == degree
        && all.iter().enumerate().all(|(i, z)| {
            all[..i]
                .iter()
                .all(|w| (z - w).norm_sqr() > diameter_squared)
        })
}

fn magnitude_squared(coefficients: &[Q], root: &Point, radius: &Q) -> Option<(Q, Q)> {
    let mut value = Point::zero();
    let mut error = Q::zero();
    let bound = size(root) + radius;
    for c in coefficients.iter().rev() {
        // Horner step with an uncertain root and exact coefficients.
        error = error * &bound + size(&value) * radius;
        value = value * root + c.clone();
    }
    let delta = (size(&value) * BigInt::from(2) + &error) * error;
    let squared = value.norm_sqr();
    (squared > delta).then(|| (&squared - &delta, squared + delta))
}

struct BinaryLog {
    scale: BigInt,
    ln_two: LogInterval,
}

impl BinaryLog {
    fn new(bits: u32) -> Self {
        let scale = BigInt::one() << bits;
        let ln_two = log_mantissa(Q::from_integer(2.into()), &scale);
        Self { scale, ln_two }
    }

    fn bounds(&self, x: Q) -> LogInterval {
        // Write x = 2^k m with 1 <= m < 2, including x below 1.
        let a = x.numer().bits();
        let b = x.denom().bits();
        let mut k = BigInt::from(a) - BigInt::from(b);
        let mut m = Q::new(
            x.numer() << b.saturating_sub(a),
            x.denom() << a.saturating_sub(b),
        );
        if m < Q::one() {
            m *= BigInt::from(2);
            k -= 1;
        }
        let mut result = log_mantissa(m, &self.scale);
        let (lo, hi) = if k.is_negative() {
            (&self.ln_two.upper, &self.ln_two.lower)
        } else {
            (&self.ln_two.lower, &self.ln_two.upper)
        };
        result.lower += lo * &k;
        result.upper += hi * k;
        result
    }
}

// log m = 2 atanh(t), t = (m-1)/(m+1) in [0, 1/3].
// At scale S, floor each odd power after multiplication by t². The
// rounding error stays below 1/(1-t²) <= 9/8 units. Including division
// by the odd index and doubling costs < 5 units per term. When the
// rounded power vanishes, the remaining tail is < 3 units.
fn log_mantissa(m: Q, scale: &BigInt) -> LogInterval {
    let a = m.numer() - m.denom();
    let b = m.numer() + m.denom();
    let mut power = scale * &a / &b;
    let (a2, b2) = (&a * &a, &b * &b);
    let mut sum = BigInt::zero();
    let mut terms = 0_u64;
    while !power.is_zero() {
        sum += &power / (2 * terms + 1);
        power = power * &a2 / &b2;
        terms += 1;
    }
    sum *= 2;
    LogInterval {
        lower: Q::new(sum.clone(), scale.clone()),
        upper: Q::new(sum + 5 * terms + 3, scale.clone()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::factor_base::FactorBase;
    use number_theory_fields::algebraic::Algebraic;

    fn ring(coefficients: &[i32]) -> RingOfIntegers {
        let poly = Polynomial::from_raw(coefficients.iter().copied().map(BigInt::from).collect());
        RingOfIntegers::new(Algebraic::new(poly))
    }

    fn tolerance(bits: u32) -> Q {
        Q::new(BigInt::one(), BigInt::one() << bits)
    }

    #[test]
    fn rejects_overlapping_disks_including_conjugates() {
        let radius = tolerance(64);
        let root = Point::new(Q::one(), radius.clone());
        assert!(!disjoint(&[root], 0, &radius, 2));
        assert!(!disjoint(&[Point::one(), Point::one()], 2, &radius, 2));
    }

    #[test]
    fn fractional_basis_matches_log_golden_ratio() {
        let ring = ring(&[-5, 0, 1]);
        let base = FactorBase::new(&ring, 1);
        let relations = base
            .collect_relations([vec![0.into(), 1.into()]], 1, 1)
            .unwrap();
        let reduced = base.reduce_relations_factored(&relations).unwrap();
        let embeddings = PreciseLogEmbeddings::new(&ring, 128).unwrap();
        let logs = embeddings
            .log_embedding(&reduced.unit_candidates[0])
            .unwrap();
        // log((1 + sqrt(5))/2), rounded to 60 decimal places.
        let expected = Q::new(
            "481211825059603447497758913424368423135184334385660519661018"
                .parse()
                .unwrap(),
            BigInt::from(10).pow(60),
        );
        assert_eq!(logs.len(), 2);
        for interval in logs {
            let target = if interval.lower.is_negative() {
                -&expected
            } else {
                expected.clone()
            };
            assert!(interval.lower <= target && target <= interval.upper);
            assert!(interval.upper - interval.lower < tolerance(128));
        }
    }

    #[test]
    fn mixed_signature_uses_double_complex_weight() {
        let ring = ring(&[-7, 0, 0, 1]);
        let base = FactorBase::new(&ring, 1);
        let relations = base
            .collect_relations([vec![4.into(), 2.into(), 1.into()]], 1, 1)
            .unwrap();
        let reduced = base.reduce_relations_factored(&relations).unwrap();
        let embeddings = PreciseLogEmbeddings::new(&ring, 96).unwrap();
        let logs = embeddings
            .log_embedding(&reduced.unit_candidates[0])
            .unwrap();
        assert_eq!(logs.len(), 2);
        assert!(logs[0].lower.abs() > Q::one());
        assert!((&logs[0].lower + &logs[1].lower) <= Q::zero());
        assert!((&logs[0].upper + &logs[1].upper) >= Q::zero());
        assert!(logs.iter().all(|x| &x.upper - &x.lower < tolerance(96)));
    }

    #[test]
    fn signed_powers_cancel_beyond_machine_precision() {
        let ring = ring(&[-2, 0, 1]);
        let generator = [BigInt::one(), BigInt::one()];
        let n = BigInt::one() << 128_usize;
        let candidate = FactoredUnitCandidate {
            table: ring.mult_table(),
            kernel_row: 0,
            factors: vec![(&generator, &n + 1), (&generator, -n)],
        };
        let evaluate = |bits| {
            PreciseLogEmbeddings::new(&ring, bits)
                .unwrap()
                .log_embedding(&candidate)
                .unwrap()
        };
        let low = evaluate(64);
        let high = evaluate(224);
        assert!(low.iter().all(|x| &x.upper - &x.lower > Q::one()));
        for interval in high {
            assert!(&interval.upper - &interval.lower < tolerance(96));
            assert!(
                (interval.lower.abs().to_f64().unwrap() - 2.0_f64.sqrt().ln_1p()).abs() < 1e-15
            );
        }
    }

    #[test]
    fn rejects_wrong_ring_and_reports_unresolved_small_conjugate() {
        let field = ring(&[-2, 0, 1]);
        let other = ring(&[-5, 0, 1]);
        let mut generator = vec![BigInt::one(), BigInt::one()];
        for _ in 0..5 {
            generator = field.mult_table().mul(&generator, &generator);
        }
        let candidate = FactoredUnitCandidate {
            table: field.mult_table(),
            kernel_row: 0,
            factors: vec![(&generator, BigInt::one())],
        };
        assert!(matches!(
            PreciseLogEmbeddings::new(&field, 0),
            Err(PrecisionError::InvalidPrecision)
        ));
        assert_eq!(
            PreciseLogEmbeddings::new(&other, 32)
                .unwrap()
                .log_embedding(&candidate),
            Err(PrecisionError::IncompatibleRing)
        );
        assert_eq!(
            PreciseLogEmbeddings::new(&field, 32)
                .unwrap()
                .log_embedding(&candidate),
            Err(PrecisionError::UnresolvedMagnitude)
        );
        let logs = PreciseLogEmbeddings::new(&field, 192)
            .unwrap()
            .log_embedding(&candidate)
            .unwrap();
        assert!(logs.iter().all(|x| &x.upper - &x.lower < tolerance(100)));
    }
}
