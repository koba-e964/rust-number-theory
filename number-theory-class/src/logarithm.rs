use num::{BigInt, BigRational as Q, One, Signed, Zero};

/// Inclusive rational bounds for one weighted logarithm.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LogInterval {
    pub lower: Q,
    pub upper: Q,
}

pub(crate) struct BinaryLog {
    scale: BigInt,
    ln_two: LogInterval,
}

impl BinaryLog {
    pub(crate) fn new(bits: u32) -> Self {
        let scale = BigInt::one() << bits;
        let ln_two = log_mantissa(Q::from_integer(2.into()), &scale);
        Self { scale, ln_two }
    }

    pub(crate) fn bounds(&self, x: Q) -> LogInterval {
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
