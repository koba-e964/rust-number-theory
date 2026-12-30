//! Compare the index of principal relations and the unit regulator with
//! the analytic class number formula. Only internally collected rows are trusted.

use super::{
    search_elements, FactorBase, HeuristicUnitGroup, PreciseLogEmbeddings, PrecisionError,
};
use crate::{
    class_number::{automatic_cutoff, grh_estimate, ClassGroupKind, FormulaError, LogInterval},
    factor_base::GenerationCheck,
    logarithm::BinaryLog,
    relations::RelationError,
    roots_of_unity::torsion_order,
};
use num::{BigInt, BigRational as Q, One, Signed, Zero};
use number_theory_fields::ring_of_integers::RingOfIntegers;
use number_theory_linear::{determinant, hnf::HNF};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Proof {
    Unconditional,
    UnderGrh,
    Inconclusive,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Inconclusive {
    FactorBaseGeneration,
    RelationRank,
    UnitRank,
    RegulatorIncludesZero,
    IndexNotResolved,
}

#[derive(Debug, PartialEq, Eq)]
pub enum VerificationError {
    InvalidTorsion,
    Precision(PrecisionError),
    Relations(RelationError),
    Formula(FormulaError),
}

/// Evidence for the supplied units and the exact relations collected here.
/// Class numbers are returned only when proved with the indicated assumptions.
#[derive(Debug)]
pub struct Verification {
    pub units: Proof,
    pub class_number: Option<(BigInt, Proof)>,
    pub narrow_class_number: Option<(BigInt, Proof)>,
    pub signature_rank: usize,
    pub generation: GenerationCheck,
    /// Rows in factor base order. Only a presentation of the ordinary
    /// class group when `class_number` is present, under the same assumptions.
    pub relation_hnf: Option<HNF>,
    /// Index in the free abelian group on the factor base, if finite.
    pub relation_index: Option<BigInt>,
    /// Actual cutoff, absent when no analytic comparison was needed or possible.
    pub cutoff: Option<usize>,
    pub inconclusive: Option<Inconclusive>,
}

// For each permutation the product changes by at most
// ∏(M_i + e_i) - ∏M_i, using row maxima of midpoints and radii.
// Sum over permutations, but compute the midpoint determinant in O(r³).
fn regulator_bounds(rows: &[Vec<LogInterval>]) -> (Q, Q) {
    let mut centers = Vec::new();
    let mut product = Q::one();
    let mut enlarged = Q::one();
    let mut factorial = BigInt::one();
    for (i, row) in rows.iter().enumerate() {
        let mut center = Vec::new();
        let mut maximum = Q::zero();
        let mut radius = Q::zero();
        for entry in row {
            let mid = (&entry.upper + &entry.lower) / BigInt::from(2);
            maximum = maximum.max(mid.abs());
            radius = radius.max(&entry.upper - &mid);
            center.push(mid);
        }
        centers.push(center);
        product *= &maximum;
        enlarged *= maximum + radius;
        factorial *= i + 1;
    }
    let det = determinant(&centers).abs();
    let error = (enlarged - product) * factorial;
    ((&det - &error).max(Q::zero()), det + error)
}

fn index_one(candidate: &LogInterval, actual: &LogInterval, log: &BinaryLog) -> bool {
    let ln_two = log.bounds(Q::from_integer(2.into()));
    // Require overlap as a consistency check, and exclude index 2 strictly.
    candidate.lower <= actual.upper
        && actual.lower <= candidate.upper
        && candidate.upper < &actual.lower + ln_two.lower
}

// HNF::new also builds a square transformation matrix. Reduce in
// batches so its dimension is bounded by the base size plus one batch.
fn relation_hnf(base: &FactorBase<'_>, max_candidates: usize) -> Result<HNF, RelationError> {
    let degree = base.ring.order().deg();
    let width = base.column_count();
    if width == 0 {
        return Ok(HNF::new(&[]));
    }
    let mut rows: Vec<_> = base
        .collect_relations([], 0, 0)?
        .into_iter()
        .map(|r| r.exponents)
        .collect();
    let mut candidates = search_elements(degree);
    let mut remaining = if degree == 1 { 0 } else { max_candidates };
    loop {
        let count = remaining.min(64);
        let mut batch = Vec::new();
        base.extend_relations(&mut batch, candidates.by_ref().take(count))?;
        rows.extend(batch.into_iter().map(|r| r.exponents));
        remaining -= count;
        let hnf = HNF::new(&rows);
        if remaining == 0 || (hnf.dim() == width && hnf.determinant().is_one()) {
            return Ok(hnf);
        }
        rows = hnf.into_vecs();
    }
}

/// Verify generators in the given ring independently of their heuristic
/// regulator. Collect relations over rational primes through `prime_bound`
/// with up to `max_candidates` search elements. Check generation with up to 100
/// extra prime decompositions. Use `None` for automatic GRH cutoff selection.
///
/// A proven relation index is the ordinary class number. The corresponding
/// HNF presents the ordinary class group, but this function does not compute
/// invariant factors or a presentation of the narrow class group.
///
/// ```
/// use number_theory_class::unit_group::{heuristic_unit_group, verify_unit_group, Proof};
/// use number_theory_fields::{
///     algebraic::Algebraic, polynomial::Polynomial, ring_of_integers::RingOfIntegers,
/// };
/// let poly = Polynomial::from_raw(vec![(-2).into(), 0.into(), 1.into()]);
/// let ring = RingOfIntegers::new(Algebraic::new(poly));
/// let group = heuristic_unit_group(&ring, 2, 3).unwrap();
/// let result = verify_unit_group(&ring, &group, 2, 3, None).unwrap();
/// assert_eq!(result.units, Proof::UnderGrh);
/// assert_eq!(result.class_number, Some((1.into(), Proof::Unconditional)));
/// ```
pub fn verify_unit_group(
    ring: &RingOfIntegers,
    group: &HeuristicUnitGroup,
    prime_bound: usize,
    max_candidates: usize,
    cutoff: Option<usize>,
) -> Result<Verification, VerificationError> {
    let table = ring.mult_table();
    if !ring.theta().min_poly.coef_at(table.deg()).is_one() {
        return Err(VerificationError::Formula(FormulaError::NonMonicPolynomial));
    }
    if cutoff.is_some_and(|x| x < 69) {
        return Err(VerificationError::Formula(FormulaError::CutoffBelow69));
    }
    if group.torsion.generator.len() != table.deg()
        || torsion_order(table, &group.torsion.generator) != Some(group.torsion.order)
    {
        return Err(VerificationError::InvalidTorsion);
    }
    let emb = PreciseLogEmbeddings::new(ring, 160).map_err(VerificationError::Precision)?;
    let signature_rank = emb
        .unit_signature_rank(&group.free_basis)
        .map_err(VerificationError::Precision)?;
    let (real, complex) = ring.signature();
    let rank = real + complex - 1;
    let base = FactorBase::new(ring, prime_bound);
    let generation = base.verify_generation(100);
    let mut result = Verification {
        units: Proof::Inconclusive,
        class_number: None,
        narrow_class_number: None,
        signature_rank,
        generation,
        relation_index: None,
        relation_hnf: None,
        cutoff: None,
        inconclusive: None,
    };
    // Rank zero means Q or an imaginary quadratic field. The only
    // exceptional quadratic torsion orders occur for D = -3 and -4.
    if rank == 0 && group.free_basis.is_empty() {
        let d = ring.order().discriminant(ring.theta());
        let w = if d == (-3).into() {
            6
        } else if d == (-4).into() {
            4
        } else {
            2
        };
        if group.torsion.order == w {
            result.units = Proof::Unconditional;
        }
    }
    if !matches!(result.generation, GenerationCheck::Proven { .. }) {
        result.inconclusive = Some(Inconclusive::FactorBaseGeneration);
        return Ok(result);
    }
    let hnf = relation_hnf(&base, max_candidates).map_err(VerificationError::Relations)?;
    if hnf.dim() != base.column_count() {
        result.inconclusive = Some(Inconclusive::RelationRank);
        return Ok(result);
    }
    let index = hnf.determinant().abs();
    result.relation_hnf = Some(hnf);
    result.relation_index = Some(index.clone());
    if index.is_one() {
        result.class_number = Some((index.clone(), Proof::Unconditional));
        if signature_rank == real || result.units == Proof::Unconditional {
            result.narrow_class_number =
                Some((&index << (real - signature_rank), Proof::Unconditional));
        }
        if result.units == Proof::Unconditional {
            return Ok(result);
        }
    }
    if group.free_basis.len() != rank {
        result.inconclusive = Some(Inconclusive::UnitRank);
        return Ok(result);
    }
    let mut logs = Vec::new();
    for unit in &group.free_basis {
        let mut row = emb
            .element_logs(unit)
            .map_err(VerificationError::Precision)?;
        row.pop();
        logs.push(row);
    }
    let (lo, hi) = regulator_bounds(&logs);
    if lo.is_zero() {
        result.inconclusive = Some(Inconclusive::RegulatorIncludesZero);
        return Ok(result);
    }

    // (h' R'/w') / (h R/w) is the product of three positive integral
    // indices: missing relations, missing free units, and missing torsion.
    let scale = Q::new(index.clone(), group.torsion.order.into());
    let log = BinaryLog::new(128);
    let candidate = LogInterval {
        lower: log.bounds(lo * &scale).lower,
        upper: log.bounds(hi * scale).upper,
    };
    let x = match cutoff {
        Some(x) => x,
        None => automatic_cutoff(ring).map_err(VerificationError::Formula)?,
    };
    result.cutoff = Some(x);
    let actual = grh_estimate(ring, x)
        .map_err(VerificationError::Formula)?
        .log_h_regulator_over_torsion(ClassGroupKind::Ordinary);
    if !index_one(&candidate, &actual, &log) {
        result.inconclusive = Some(Inconclusive::IndexNotResolved);
        return Ok(result);
    }
    if result.units != Proof::Unconditional {
        result.units = Proof::UnderGrh;
    }
    result
        .class_number
        .get_or_insert((index.clone(), Proof::UnderGrh));
    result
        .narrow_class_number
        .get_or_insert((index << (real - signature_rank), Proof::UnderGrh));
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::unit_group::heuristic_unit_group;
    use number_theory_fields::{algebraic::Algebraic, polynomial::Polynomial};
    use Proof::{Unconditional, UnderGrh};

    fn field(coefficients: &[i32]) -> RingOfIntegers {
        let poly = Polynomial::from_raw(coefficients.iter().copied().map(BigInt::from).collect());
        RingOfIntegers::new(Algebraic::new(poly))
    }

    #[test]
    fn automatic_cutoff_and_real_signatures() {
        for (d, prime, limit, narrow, proof) in
            [(2, 2, 3, 1, Unconditional), (3, 13, 24, 2, UnderGrh)]
        {
            let ring = field(&[-d, 0, 1]);
            let mut group = heuristic_unit_group(&ring, prime, limit).unwrap();
            // Never use the heuristic f64 output for the proof.
            group.subgroup_regulator = f64::NAN;
            let result = verify_unit_group(&ring, &group, prime, limit, None).unwrap();
            assert_eq!(result.units, UnderGrh);
            assert_eq!(result.class_number, Some((1.into(), Unconditional)));
            assert_eq!(result.narrow_class_number, Some((narrow.into(), proof)));
            assert_eq!(result.cutoff, Some(automatic_cutoff(&ring).unwrap()));
        }
    }

    #[test]
    fn missing_free_units_and_small_cutoff_do_not_pass() {
        let ring = field(&[-2, 0, 1]);
        let mut group = heuristic_unit_group(&ring, 2, 3).unwrap();
        let short = verify_unit_group(&ring, &group, 2, 3, Some(69)).unwrap();
        assert_eq!(short.inconclusive, Some(Inconclusive::IndexNotResolved));
        group.free_basis[0] = vec![3.into(), 2.into()];
        let square = verify_unit_group(&ring, &group, 2, 3, Some(1024)).unwrap();
        assert_eq!(square.units, Proof::Inconclusive);
        assert_eq!(square.narrow_class_number, None);
        group.free_basis[0] = vec![1.into(), 0.into()];
        assert_eq!(
            verify_unit_group(&ring, &group, 2, 3, None)
                .unwrap()
                .inconclusive,
            Some(Inconclusive::RegulatorIncludesZero)
        );
        group.free_basis.clear();
        assert_eq!(
            verify_unit_group(&ring, &group, 2, 3, None)
                .unwrap()
                .inconclusive,
            Some(Inconclusive::UnitRank)
        );
    }

    #[test]
    fn gaussian_units_need_no_grh_and_missing_torsion_fails() {
        let ring = field(&[1, 0, 1]);
        let mut group = heuristic_unit_group(&ring, 0, 0).unwrap();
        let result = verify_unit_group(&ring, &group, 0, 0, None).unwrap();
        assert_eq!(result.units, Unconditional);
        assert_eq!(result.cutoff, None);
        group.torsion.generator = vec![(-1).into(), 0.into()];
        assert!(matches!(
            verify_unit_group(&ring, &group, 0, 0, None),
            Err(VerificationError::InvalidTorsion)
        ));
        group.torsion.order = 2;
        let missing = verify_unit_group(&ring, &group, 0, 0, None).unwrap();
        assert_eq!(missing.inconclusive, Some(Inconclusive::IndexNotResolved));
        assert_eq!(missing.units, Proof::Inconclusive);
    }

    #[test]
    fn class_number_two_and_incomplete_factor_base() {
        let ring = field(&[5, 0, 1]);
        let group = heuristic_unit_group(&ring, 2, 0).unwrap();
        let empty = verify_unit_group(&ring, &group, 0, 0, None).unwrap();
        assert_eq!(empty.class_number, None);
        assert_eq!(empty.inconclusive, Some(Inconclusive::FactorBaseGeneration));
        let result = verify_unit_group(&ring, &group, 2, 0, None).unwrap();
        assert_eq!(result.units, Unconditional);
        assert_eq!(result.class_number, Some((2.into(), UnderGrh)));
        assert_eq!(result.narrow_class_number, result.class_number);
        let partial = verify_unit_group(&ring, &group, 3, 0, None).unwrap();
        assert_eq!(partial.inconclusive, Some(Inconclusive::RelationRank));
        assert_eq!(partial.class_number, None);
    }

    #[test]
    fn strict_index_boundary() {
        let log = BinaryLog::new(128);
        let actual = LogInterval {
            lower: Q::zero(),
            upper: Q::one(),
        };
        let candidate = LogInterval {
            lower: Q::zero(),
            upper: log.bounds(Q::from_integer(2.into())).lower,
        };
        assert!(!index_one(&candidate, &actual, &log));
    }

    #[test]
    fn regulator_encloses_all_corners_of_a_rank_two_minor() {
        let entry = |n: i32| LogInterval {
            lower: Q::from_integer(n.into()),
            upper: Q::from_integer((n + 1).into()),
        };
        let rows = vec![vec![entry(-3), entry(1)], vec![entry(2), entry(4)]];
        let (lo, hi) = regulator_bounds(&rows);
        for mask in 0..16 {
            let val = |i: usize| {
                let interval = &rows[i / 2][i % 2];
                if mask & (1 << i) == 0 {
                    &interval.lower
                } else {
                    &interval.upper
                }
            };
            let det = (val(0) * val(3) - val(1) * val(2)).abs();
            assert!(lo <= det && det <= hi);
        }
    }
}
