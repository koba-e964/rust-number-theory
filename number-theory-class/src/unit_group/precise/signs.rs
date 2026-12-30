use super::{evaluate, FactoredUnitCandidate, PreciseLogEmbeddings, PrecisionError};
use num::{BigInt, Integer, One, Signed, Zero};

impl PreciseLogEmbeddings<'_> {
    /// Signs in increasing order of the real roots of the defining polynomial.
    /// A set bit means negative, so multiplication corresponds to XOR.
    pub fn real_signs(&self, element: &[BigInt]) -> Result<Vec<bool>, PrecisionError> {
        if element.len() != self.ring.order().deg() || element.iter().all(Zero::is_zero) {
            return Err(PrecisionError::InvalidElement);
        }
        let coefficients = self.coefficients(element);
        self.roots[..self.real]
            .iter()
            .map(|root| {
                let (value, error) = evaluate(&coefficients, root, &self.radius);
                if value.re.abs() <= error {
                    return Err(PrecisionError::UnresolvedMagnitude);
                }
                Ok(value.re.is_negative())
            })
            .collect()
    }

    /// Evaluate signs without expanding the product. Only odd powers matter.
    pub fn factored_signs(
        &self,
        candidate: &FactoredUnitCandidate<'_, '_>,
    ) -> Result<Vec<bool>, PrecisionError> {
        if !std::ptr::eq(self.ring.mult_table(), candidate.table) {
            return Err(PrecisionError::IncompatibleRing);
        }
        let mut signs = vec![false; self.real];
        for (generator, power) in candidate.factors() {
            if power.is_odd() {
                for (bit, negative) in signs.iter_mut().zip(self.real_signs(generator)?) {
                    *bit ^= negative;
                }
            }
        }
        Ok(signs)
    }

    /// F₂ rank of the signatures of the supplied units and -1.
    /// For a complete generating set of the free part, h⁺/h = 2^(r₁-rank).
    /// Otherwise the resulting power of two is only an upper bound.
    pub fn unit_signature_rank(&self, units: &[Vec<BigInt>]) -> Result<usize, PrecisionError> {
        let table = self.ring.mult_table();
        let mut pivots: Vec<Option<Vec<bool>>> = vec![None; self.real];
        if self.real > 0 {
            pivots[0] = Some(vec![true; self.real]);
        }
        for (index, unit) in units.iter().enumerate() {
            if unit.len() != table.deg() || !table.norm(unit).abs().is_one() {
                return Err(PrecisionError::InvalidUnit { index });
            }
            let mut row = self.real_signs(unit)?;
            for (j, pivot) in pivots.iter_mut().enumerate() {
                if !row[j] {
                    continue;
                }
                let Some(existing) = pivot else {
                    *pivot = Some(row);
                    break;
                };
                for (bit, &value) in row.iter_mut().zip(existing.iter()) {
                    *bit ^= value;
                }
            }
        }
        Ok(pivots.iter().flatten().count())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use number_theory_fields::{
        algebraic::Algebraic, polynomial::Polynomial, ring_of_integers::RingOfIntegers,
    };

    fn quadratic(d: i32) -> RingOfIntegers {
        RingOfIntegers::new(Algebraic::new(Polynomial::from_raw(vec![
            (-d).into(),
            0.into(),
            1.into(),
        ])))
    }

    #[test]
    fn negative_norm_and_totally_positive_fundamental_units() {
        for (d, a, signs, rank) in [(2, 1, [true, false], 2), (3, 2, [false, false], 1)] {
            let ring = quadratic(d);
            let emb = PreciseLogEmbeddings::new(&ring, 96).unwrap();
            let unit = vec![BigInt::from(a), BigInt::one()];
            assert_eq!(emb.real_signs(&unit).unwrap(), signs);
            assert_eq!(emb.unit_signature_rank(&[]).unwrap(), 1);
            assert_eq!(
                emb.unit_signature_rank(&[unit.clone(), unit]).unwrap(),
                rank
            );
        }
    }

    #[test]
    fn factored_signs_use_exponent_parity() {
        let ring = quadratic(2);
        let emb = PreciseLogEmbeddings::new(&ring, 96).unwrap();
        let unit = [BigInt::one(), BigInt::one()];
        let minus_one = [BigInt::from(-1), BigInt::zero()];
        let product = FactoredUnitCandidate {
            table: ring.mult_table(),
            kernel_row: 0,
            factors: vec![
                (&unit, -BigInt::one()),
                (&minus_one, BigInt::one() << 128_usize),
            ],
        };
        assert_eq!(emb.factored_signs(&product).unwrap(), [true, false]);
        assert_eq!(
            emb.real_signs(&[0.into(), 0.into()]),
            Err(PrecisionError::InvalidElement)
        );
        assert_eq!(
            emb.unit_signature_rank(&[vec![2.into(), 0.into()]]),
            Err(PrecisionError::InvalidUnit { index: 0 })
        );
    }

    #[test]
    fn imaginary_fields_have_no_sign_conditions() {
        let ring = quadratic(-1);
        let emb = PreciseLogEmbeddings::new(&ring, 64).unwrap();
        assert!(emb.real_signs(&[0.into(), 1.into()]).unwrap().is_empty());
        assert_eq!(emb.unit_signature_rank(&[]).unwrap(), 0);
    }
}
