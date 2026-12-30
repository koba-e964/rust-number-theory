//! Analytic class number formula with explicit GRH-conditional error bounds.
//! See Belabas and Friedman, [Theorem 1](https://arxiv.org/abs/1305.0035).

use crate::logarithm::BinaryLog;
pub use crate::logarithm::LogInterval;
use num::{BigInt, BigRational as Q, Integer, One, Signed, Zero};
use number_theory_elementary::Primes;
use number_theory_fields::{prime_decomp::decompose, ring_of_integers::RingOfIntegers};

const BITS: u32 = 96;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ClassGroupKind {
    Ordinary,
    Narrow,
}

#[derive(Debug, PartialEq, Eq)]
pub enum FormulaError {
    CutoffBelow69,
    CutoffOverflow,
    NonMonicPolynomial,
    InvalidTorsionOrder,
}

/// Bounds conditional on GRH for the Dedekind zeta functions of K and Q.
/// Neither class group generation nor unit completeness is assumed.
#[derive(Debug)]
pub struct GrhEstimate {
    /// Natural logarithm of the residue at 1, including truncation and rounding.
    pub log_residue: LogInterval,
    /// Upper bound on the absolute truncation error in log residue.
    pub truncation_error: Q,
    real: usize,
    complex: usize,
    log_sqrt_disc: LogInterval,
}

impl GrhEstimate {
    /// Bound log(hR/w), where w counts torsion in the corresponding unit group.
    /// Narrow uses totally positive units and the same logarithmic weights.
    /// In particular w⁺ = 1 if there is a real embedding.
    pub fn log_h_regulator_over_torsion(&self, kind: ClassGroupKind) -> LogInterval {
        let log = BinaryLog::new(BITS);
        // Enclose 2π using adjacent decimal bounds for π, then apply monotonicity.
        let pi = BigInt::from(3_141_592_653_589_793_u64);
        let denominator = BigInt::from(500_000_000_000_000_u64);
        let lower = log.bounds(Q::new(pi.clone(), denominator.clone())).lower;
        let upper = log.bounds(Q::new(pi + 1, denominator)).upper;
        let real = match kind {
            ClassGroupKind::Ordinary => self.real,
            ClassGroupKind::Narrow => 0,
        };
        let ln_two = log.bounds(integer(2));
        LogInterval {
            lower: &self.log_residue.lower + &self.log_sqrt_disc.lower
                - upper * BigInt::from(self.complex)
                - ln_two.upper * BigInt::from(real),
            upper: &self.log_residue.upper + &self.log_sqrt_disc.upper
                - lower * BigInt::from(self.complex)
                - ln_two.lower * BigInt::from(real),
        }
    }

    /// Bound log(hR) or log(h⁺R⁺). Supply the **full** number of roots of
    /// unity of K in both cases. For totally imaginary fields this value is
    /// an additional hypothesis unless independently proved.
    pub fn log_h_regulator(
        &self,
        kind: ClassGroupKind,
        roots_of_unity: usize,
    ) -> Result<LogInterval, FormulaError> {
        if roots_of_unity == 0 || roots_of_unity % 2 != 0 || (self.real > 0 && roots_of_unity != 2)
        {
            return Err(FormulaError::InvalidTorsionOrder);
        }
        let mut result = self.log_h_regulator_over_torsion(kind);
        if self.real == 0 || kind == ClassGroupKind::Ordinary {
            let torsion = BinaryLog::new(BITS).bounds(integer(roots_of_unity));
            result.lower += torsion.lower;
            result.upper += torsion.upper;
        }
        Ok(result)
    }
}

fn integer(n: usize) -> Q {
    Q::from_integer(n.into())
}

// Return a dyadic lower bound and an upper bound one ulp above it.
fn sqrt_bounds(value: &Q) -> (Q, Q) {
    let floor = ((value.numer() << (2 * BITS)) / value.denom()).sqrt();
    let scale = BigInt::one() << BITS;
    (
        Q::new(floor.clone(), scale.clone()),
        Q::new(floor + 1, scale),
    )
}

// Theorem 1, with log |D| distributed inside the brackets.
fn error_bound(n: usize, x: usize, log: &BinaryLog, log_disc: &LogInterval) -> Q {
    let (root, _) = sqrt_bounds(&integer(x));
    let (_, sqrt_log_disc) = sqrt_bounds(&log_disc.upper);
    let log_ninth = log.bounds(integer(x) / BigInt::from(9)).lower;
    let log_triple = log.bounds(integer(x) * BigInt::from(3)).lower;
    let main = (Q::one() + Q::new(388.into(), 100.into()) / log_ninth)
        * (sqrt_log_disc + integer(2)).pow(2);
    let correction = Q::new(426.into(), 100.into()) * BigInt::from(n - 1) / &root;
    Q::new(2324.into(), 1000.into()) * (main + correction) / (root * log_triple)
}

// Sum the smoothed prime-power terms, rounding outwards after each
// contribution to avoid accumulating a denominator with every prime.
struct PrimeSum {
    x: usize,
    log_x: LogInterval,
    log_triple: LogInterval,
    scale: BigInt,
    lower: BigInt,
    upper: BigInt,
}

impl PrimeSum {
    fn new(x: usize, log: &BinaryLog) -> Self {
        Self {
            x,
            log_x: log.bounds(integer(x)),
            log_triple: log.bounds(integer(x) * BigInt::from(3)),
            scale: BigInt::one() << BITS,
            lower: BigInt::zero(),
            upper: BigInt::zero(),
        }
    }

    // For q = p^k, the coefficient of log p is the sum of residue degrees
    // f dividing k (one per prime ideal), minus 1 for the rational field.
    fn add(&mut self, p: usize, degrees: &[usize], log: &BinaryLog) {
        let log_p = log.bounds(integer(p));
        let mut q = p;
        let mut k = 1;
        while q < self.x {
            let total: usize = degrees.iter().filter(|&&f| k % f == 0).sum();
            if total != 1 {
                let (lo, hi) = self.term(q, k, &log_p);
                let coefficient = (BigInt::from(total) - BigInt::one()) * &self.scale;
                let (lo, hi) = if coefficient.is_negative() {
                    (hi, lo)
                } else {
                    (lo, hi)
                };
                self.lower += (lo.numer() * &coefficient).div_floor(lo.denom());
                self.upper += (hi.numer() * &coefficient).div_ceil(hi.denom());
            }
            q = q.saturating_mul(p);
            k += 1;
        }
    }

    fn term(&self, q: usize, k: usize, log_p: &LogInterval) -> (Q, Q) {
        let divisor = BigInt::from(k) * q;
        if q <= self.x / 9 {
            // The two square-root terms in B(X) - B(X/9) cancel.
            let term = Q::new(BigInt::one(), divisor);
            return (term.clone(), term);
        }
        // 3/(2 log(3X)) * (log X/(kq) - log p/sqrt(Xq)).
        // The exact difference is positive for q < X.
        let (lo, hi) = sqrt_bounds(&(integer(self.x) * BigInt::from(q)));
        let lower = (&self.log_x.lower / &divisor - &log_p.upper / lo).max(Q::zero());
        let upper = &self.log_x.upper / divisor - &log_p.lower / hi;
        let scale = Q::new(3.into(), 2.into());
        (
            lower * &scale / &self.log_triple.upper,
            upper * scale / &self.log_triple.lower,
        )
    }
}

/// Double X from 69 until the analytic error is at most 0.30, leaving
/// margin below log(2)/2 for interval rounding. No prime decompositions
/// are needed to choose X. The final verification still checks the bounds.
pub fn automatic_cutoff(ring: &RingOfIntegers) -> Result<usize, FormulaError> {
    let n = ring.order().deg();
    let mut x: usize = 69;
    if n == 1 {
        return Ok(x);
    }
    let log = BinaryLog::new(BITS);
    let disc = ring.order().discriminant(ring.theta()).abs();
    let log_disc = log.bounds(Q::from_integer(disc));
    while error_bound(n, x, &log, &log_disc) > Q::new(3.into(), 10.into()) {
        x = x.checked_mul(2).ok_or(FormulaError::CutoffOverflow)?;
    }
    Ok(x)
}

/// Enclose the log residue and obtain ordinary or narrow class number
/// formula bounds. Assumes GRH for K and Q. Decomposes each rational
/// prime below `cutoff` and counts all powers of norm strictly below it.
///
/// ```
/// use number_theory_class::class_number::{grh_estimate, ClassGroupKind};
/// use number_theory_fields::{
///     algebraic::Algebraic, polynomial::Polynomial, ring_of_integers::RingOfIntegers,
/// };
/// let poly = Polynomial::from_raw(vec![(-3).into(), 0.into(), 1.into()]);
/// let ring = RingOfIntegers::new(Algebraic::new(poly));
/// let estimate = grh_estimate(&ring, 128).unwrap();
/// let bounds = estimate.log_h_regulator(ClassGroupKind::Narrow, 2).unwrap();
/// assert!(bounds.lower < bounds.upper);
/// ```
pub fn grh_estimate(ring: &RingOfIntegers, cutoff: usize) -> Result<GrhEstimate, FormulaError> {
    if cutoff < 69 {
        return Err(FormulaError::CutoffBelow69);
    }
    let poly = &ring.theta().min_poly;
    if !poly.coef_at(poly.deg()).is_one() {
        return Err(FormulaError::NonMonicPolynomial);
    }
    let (real, complex) = ring.signature();
    let n = real + 2 * complex;
    if n == 1 {
        let zero = LogInterval {
            lower: Q::zero(),
            upper: Q::zero(),
        };
        return Ok(GrhEstimate {
            log_residue: zero.clone(),
            truncation_error: Q::zero(),
            real,
            complex,
            log_sqrt_disc: zero,
        });
    }
    let log = BinaryLog::new(BITS);
    let disc = ring.order().discriminant(ring.theta()).abs();
    let log_disc = log.bounds(Q::from_integer(disc));
    let truncation_error = error_bound(n, cutoff, &log, &log_disc);
    let mut sum = PrimeSum::new(cutoff, &log);
    for p in Primes::new().take_while(|&p| p < cutoff) {
        let factors = decompose(ring, &BigInt::from(p));
        let degrees: Vec<_> = factors.iter().map(|factor| factor.residue_degree).collect();
        sum.add(p, &degrees, &log);
    }
    Ok(GrhEstimate {
        log_residue: LogInterval {
            lower: Q::new(sum.lower, sum.scale.clone()) - &truncation_error,
            upper: Q::new(sum.upper, sum.scale) + &truncation_error,
        },
        truncation_error,
        real,
        complex,
        log_sqrt_disc: LogInterval {
            lower: log_disc.lower / BigInt::from(2),
            upper: log_disc.upper / BigInt::from(2),
        },
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use num::ToPrimitive;
    use number_theory_fields::{algebraic::Algebraic, polynomial::Polynomial};
    use ClassGroupKind::{Narrow, Ordinary};

    fn field(coefficients: &[i32]) -> RingOfIntegers {
        let p = Polynomial::from_raw(coefficients.iter().copied().map(BigInt::from).collect());
        RingOfIntegers::new(Algebraic::new(p))
    }

    #[test]
    fn compares_with_direct_prime_ideal_power_sums() {
        // Q(i), evaluated independently at 70 decimal digits using the
        // unsimplified B(X) and B(X/9). At X=144, X/9 is a prime power.
        let ring = field(&[1, 0, 1]);
        for (x, approx, error) in [
            (69, -0.24086385368680203, 1.5655439676912837),
            (144, -0.24039231498980766, 0.784420361929516),
        ] {
            let estimate = grh_estimate(&ring, x).unwrap();
            let lower = &estimate.log_residue.lower + &estimate.truncation_error;
            let upper = &estimate.log_residue.upper - &estimate.truncation_error;
            assert!(lower <= upper);
            assert!((lower.to_f64().unwrap() - approx).abs() < 1e-14);
            assert!((upper.to_f64().unwrap() - approx).abs() < 1e-14);
            assert!((estimate.truncation_error.to_f64().unwrap() - error).abs() < 1e-14);
            let ordinary = estimate.log_h_regulator(Ordinary, 4).unwrap();
            assert_eq!(ordinary, estimate.log_h_regulator(Narrow, 4).unwrap());
            assert!(ordinary.lower < Q::zero() && ordinary.upper > Q::zero());
        }
    }

    #[test]
    fn real_quadratic_narrow_product_has_a_factor_two() {
        let ring = field(&[-3, 0, 1]);
        let estimate = grh_estimate(&ring, 256).unwrap();
        let ordinary = estimate.log_h_regulator(Ordinary, 2).unwrap();
        let narrow = estimate.log_h_regulator(Narrow, 2).unwrap();
        let log_r = (2.0 + 3.0_f64.sqrt()).ln().ln();
        assert!(
            ordinary.lower.to_f64().unwrap() < log_r && ordinary.upper.to_f64().unwrap() > log_r
        );
        for delta in [narrow.lower - ordinary.lower, narrow.upper - ordinary.upper] {
            assert!((delta.to_f64().unwrap() - std::f64::consts::LN_2).abs() < 1e-14);
        }
        assert_eq!(
            estimate.log_h_regulator(Narrow, 1),
            Err(FormulaError::InvalidTorsionOrder)
        );
    }

    #[test]
    fn rational_field_and_cutoff() {
        let ring = field(&[1, 1]);
        assert!(matches!(
            grh_estimate(&ring, 68),
            Err(FormulaError::CutoffBelow69)
        ));
        let estimate = grh_estimate(&ring, 69).unwrap();
        assert!(estimate.truncation_error.is_zero());
        for kind in [Ordinary, Narrow] {
            let b = estimate.log_h_regulator(kind, 2).unwrap();
            assert!(b.lower <= Q::zero() && b.upper >= Q::zero());
        }
    }
}
