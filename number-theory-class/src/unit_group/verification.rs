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

/// Limits for collecting principal relations during verification.
/// A positive budget can double when the rank is deficient or the
/// candidate product still exceeds the analytic upper bound.
/// Zero tries just the rational prime relations. Set `max_doublings` to zero
/// for a fixed budget.
#[derive(Clone, Copy, Debug)]
pub struct RelationSearch {
    pub initial_candidates: usize,
    pub max_doublings: u8,
}

impl From<usize> for RelationSearch {
    fn from(initial_candidates: usize) -> Self {
        Self {
            initial_candidates,
            max_doublings: 8,
        }
    }
}

/// Synchronous progress events for [`verify_unit_group_with_progress`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VerificationProgress {
    CheckingUnits,
    FactorBase {
        prime_bound: usize,
    },
    /// Start of the initial search or a retry, with cumulative budgets.
    Search {
        examined: usize,
        target: usize,
        doublings: u8,
    },
    /// A batch of candidate elements has been processed and reduced.
    Batch {
        examined: usize,
        target: usize,
        rank: usize,
        columns: usize,
    },
    /// A new full-rank relation index is being tested.
    CheckingIndex {
        examined: usize,
    },
    /// The candidate product exceeds the analytic upper bound at a checkpoint.
    ExtendingIndex {
        examined: usize,
        target: usize,
        doublings: u8,
    },
    Regulator,
    AnalyticComparison {
        cutoff: usize,
    },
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
    pub prime_bound: usize,
    /// Total search elements examined, excluding rational prime relations.
    pub relation_candidates: usize,
    pub relation_doublings: u8,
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

// The unit basis, torsion order and analytic estimate are fixed throughout
// a relation search. Only the factor h′ in h′R′/w′ changes.
struct IndexComparison {
    regulator_over_torsion: (Q, Q),
    cutoff: usize,
    actual: LogInterval,
    log: BinaryLog,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Decision {
    Verified,
    // Finish the current budget, without doubling for a precision or unit issue.
    Unresolved,
    // The product is too large. Missing relations are one possible cause.
    TooLarge,
}

impl IndexComparison {
    fn prepare(
        ring: &RingOfIntegers,
        group: &HeuristicUnitGroup,
        emb: &PreciseLogEmbeddings<'_>,
        cutoff: Option<usize>,
        progress: &mut impl FnMut(VerificationProgress),
    ) -> Result<Option<Self>, VerificationError> {
        progress(VerificationProgress::Regulator);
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
            return Ok(None);
        }
        let x = match cutoff {
            Some(x) => x,
            None => automatic_cutoff(ring).map_err(VerificationError::Formula)?,
        };

        progress(VerificationProgress::AnalyticComparison { cutoff: x });
        let actual = grh_estimate(ring, x)
            .map_err(VerificationError::Formula)?
            .log_h_regulator_over_torsion(ClassGroupKind::Ordinary);
        let w = BigInt::from(group.torsion.order);
        Ok(Some(Self {
            regulator_over_torsion: (lo / &w, hi / w),
            cutoff: x,
            actual,
            log: BinaryLog::new(128),
        }))
    }

    fn check(&self, index: &BigInt) -> Decision {
        let (lo, hi) = &self.regulator_over_torsion;
        let candidate = LogInterval {
            lower: self.log.bounds(lo * index).lower,
            upper: self.log.bounds(hi * index).upper,
        };
        if index_one(&candidate, &self.actual, &self.log) {
            Decision::Verified
        } else if candidate.lower > self.actual.upper {
            Decision::TooLarge
        } else {
            Decision::Unresolved
        }
    }
}

// Reduce in batches to bound the number of rows by the base size plus one batch.
fn relation_hnf<P: FnMut(VerificationProgress)>(
    base: &FactorBase<'_>,
    search: RelationSearch,
    progress: &mut P,
    mut check: impl FnMut(&BigInt, &mut P) -> Result<Decision, VerificationError>,
) -> Result<(HNF, usize, u8), VerificationError> {
    let degree = base.ring.order().deg();
    let width = base.column_count();
    let mut rows: Vec<_> = base
        .collect_relations([], 0, 0)
        .map_err(VerificationError::Relations)?
        .into_iter()
        .map(|r| r.exponents.into_iter().map(|x| x.into()).collect())
        .collect();
    let mut candidates = search_elements(degree);
    let mut target = if degree == 1 {
        0
    } else {
        search.initial_candidates
    };
    let mut examined = 0;
    let mut doublings = 0;
    let mut previous = None;
    let mut decision = Decision::Unresolved;
    progress(VerificationProgress::Search {
        examined,
        target,
        doublings,
    });
    // If every prime has only one factor, the rational rows already
    // have full rank. This also handles the empty factor base.
    let mut count = if rows.len() == width {
        0
    } else {
        target.min(64)
    };
    loop {
        let mut batch = Vec::new();
        base.extend_relations(&mut batch, candidates.by_ref().take(count))
            .map_err(VerificationError::Relations)?;
        rows.extend(
            batch
                .into_iter()
                .map(|r| r.exponents.into_iter().map(|x| x.into()).collect()),
        );
        examined += count;
        let hnf = HNF::new(&rows);
        progress(VerificationProgress::Batch {
            examined,
            target,
            rank: hnf.dim(),
            columns: width,
        });
        let full_rank = hnf.dim() == width;
        if full_rank {
            let index = hnf.determinant().abs();
            if previous.as_ref() != Some(&index) {
                progress(VerificationProgress::CheckingIndex { examined });
                decision = check(&index, progress)?;
                // More relations cannot lower an index of one.
                if decision == Decision::Verified || index.is_one() {
                    return Ok((hnf, examined, doublings));
                }
                previous = Some(index);
            }
        }
        if examined == target {
            let next = target.saturating_mul(2);
            if (full_rank && decision != Decision::TooLarge)
                || doublings == search.max_doublings
                || next == target
            {
                return Ok((hnf, examined, doublings));
            }
            target = next;
            doublings += 1;
            progress(if full_rank {
                VerificationProgress::ExtendingIndex {
                    examined,
                    target,
                    doublings,
                }
            } else {
                VerificationProgress::Search {
                    examined,
                    target,
                    doublings,
                }
            });
        }
        count = (target - examined).min(64);
        rows = hnf.into_vecs();
    }
}

/// Verify generators in the given ring independently of their heuristic
/// regulator. Collect relations over rational primes through `prime_bound`
/// using [`RelationSearch`]. Passing a candidate count directly allows up
/// to eight doublings. Stop on the first certified full-rank index and
/// reuse analytic bounds if it changes. Check generation with up to 100
/// extra prime decompositions. Use `None` for automatic GRH cutoff selection.
///
/// A proven relation index is the ordinary class number. The corresponding
/// HNF presents the ordinary class group. Use
/// [`Verification::class_group_invariant_factors`] for its cyclic decomposition.
/// The narrow class group is not presented.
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
    search: impl Into<RelationSearch>,
    cutoff: Option<usize>,
) -> Result<Verification, VerificationError> {
    verify_unit_group_with_progress(ring, group, prime_bound, search, cutoff, |_| {})
}

/// Like [`verify_unit_group`], calling `progress` at stage changes and after
/// each batch of at most 64 candidates. No output is written by the library.
pub fn verify_unit_group_with_progress(
    ring: &RingOfIntegers,
    group: &HeuristicUnitGroup,
    prime_bound: usize,
    search: impl Into<RelationSearch>,
    cutoff: Option<usize>,
    mut progress: impl FnMut(VerificationProgress),
) -> Result<Verification, VerificationError> {
    progress(VerificationProgress::CheckingUnits);
    let table = ring.mult_table();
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
    progress(VerificationProgress::FactorBase { prime_bound });
    let base = FactorBase::new(ring, prime_bound);
    let generation = base.verify_generation(100);
    let mut result = Verification {
        units: Proof::Inconclusive,
        class_number: None,
        narrow_class_number: None,
        signature_rank,
        generation,
        prime_bound,
        relation_candidates: 0,
        relation_doublings: 0,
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
    let mut comparison: Option<IndexComparison> = None;
    let (hnf, examined, doublings) =
        relation_hnf(&base, search.into(), &mut progress, |index, progress| {
            if index.is_one() {
                result.class_number = Some((index.clone(), Proof::Unconditional));
                if signature_rank == real || result.units == Proof::Unconditional {
                    result.narrow_class_number =
                        Some((index << (real - signature_rank), Proof::Unconditional));
                }
                if result.units == Proof::Unconditional {
                    result.inconclusive = None;
                    return Ok(Decision::Verified);
                }
            }
            if group.free_basis.len() != rank {
                result.inconclusive = Some(Inconclusive::UnitRank);
                return Ok(Decision::Unresolved);
            }
            if result.inconclusive == Some(Inconclusive::RegulatorIncludesZero) {
                return Ok(Decision::Unresolved);
            }
            let comparison = match &comparison {
                Some(cached) => cached,
                None => {
                    let Some(bounds) =
                        IndexComparison::prepare(ring, group, &emb, cutoff, progress)?
                    else {
                        result.inconclusive = Some(Inconclusive::RegulatorIncludesZero);
                        return Ok(Decision::Unresolved);
                    };
                    result.cutoff = Some(bounds.cutoff);
                    comparison.insert(bounds)
                }
            };
            // The ratio is the product of the indices for relations, free units and torsion.
            let decision = comparison.check(index);
            if decision == Decision::Verified {
                result.inconclusive = None;
                if result.units != Proof::Unconditional {
                    result.units = Proof::UnderGrh;
                }
                result
                    .class_number
                    .get_or_insert((index.clone(), Proof::UnderGrh));
                result
                    .narrow_class_number
                    .get_or_insert((index << (real - signature_rank), Proof::UnderGrh));
            } else {
                result.inconclusive = Some(Inconclusive::IndexNotResolved);
            }
            Ok(decision)
        })?;
    result.relation_candidates = examined;
    result.relation_doublings = doublings;
    if hnf.dim() != base.column_count() {
        result.inconclusive = Some(Inconclusive::RelationRank);
    } else {
        result.relation_index = Some(hnf.determinant().abs());
        result.relation_hnf = Some(hnf);
    }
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
        for (poly, prime, limit, narrow, proof) in [
            ([-2, 0, 1], 2, 3, 1, Unconditional),
            ([-1, 0, 2], 2, 3, 1, Unconditional),
            ([-3, 0, 1], 13, 24, 2, UnderGrh),
        ] {
            let ring = field(&poly);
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
        assert_eq!(
            result.class_group_invariant_factors(),
            Some((vec![], Unconditional))
        );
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
    fn rank_retry_extends_the_same_search_and_stops_at_full_rank() {
        let ring = field(&[5, 0, 1]);
        let base = FactorBase::new(&ring, 3);
        // The second element -1 + sqrt(-5) connects the primes over 2 and 3.
        let fixed = |initial_candidates| RelationSearch {
            initial_candidates,
            max_doublings: 0,
        };
        let (partial, examined, retries) =
            relation_hnf(&base, fixed(1), &mut |_| {}, |_, _| Ok(Decision::Verified)).unwrap();
        assert_eq!((examined, retries), (1, 0));
        assert!(partial.dim() < base.column_count());
        let mut events = Vec::new();
        let (full, examined, retries) =
            relation_hnf(&base, 1.into(), &mut |e| events.push(e), |_, _| {
                Ok(Decision::Verified)
            })
            .unwrap();
        use VerificationProgress::{Batch, Search};
        assert_eq!(
            events,
            [
                Search {
                    examined: 0,
                    target: 1,
                    doublings: 0
                },
                Batch {
                    examined: 1,
                    target: 1,
                    rank: 2,
                    columns: 3
                },
                Search {
                    examined: 1,
                    target: 2,
                    doublings: 1
                },
                Batch {
                    examined: 2,
                    target: 2,
                    rank: 3,
                    columns: 3
                },
                VerificationProgress::CheckingIndex { examined: 2 },
            ]
        );
        assert_eq!((examined, retries), (2, 1));
        assert_eq!(full.dim(), base.column_count());
        assert_eq!(full.determinant(), 2.into());
        assert_eq!(
            full,
            relation_hnf(&base, fixed(2), &mut |_| {}, |_, _| Ok(Decision::Verified))
                .unwrap()
                .0
        );
    }

    #[test]
    fn exhausted_doublings_leave_rank_inconclusive() {
        let ring = field(&[255255, 0, 1]);
        let group = heuristic_unit_group(&ring, 321, 1).unwrap();
        let search = RelationSearch {
            initial_candidates: 1,
            max_doublings: 2,
        };
        let result = verify_unit_group(&ring, &group, 321, search, None).unwrap();
        assert_eq!(result.inconclusive, Some(Inconclusive::RelationRank));
        assert_eq!(result.relation_candidates, 4);
        assert_eq!(result.relation_doublings, 2);
        assert!(result.class_number.is_none());
        assert!(result.cutoff.is_none());
    }

    #[test]
    fn rechecks_a_smaller_index_without_recomputing_bounds() {
        // In Q(√−6), (2) and (3) give index 4. The relation from √−6
        // reduces it to the true class number 2.
        let ring = field(&[6, 0, 1]);
        let group = heuristic_unit_group(&ring, 3, 0).unwrap();
        let initial = verify_unit_group(&ring, &group, 3, 0, None).unwrap();
        assert_eq!(initial.relation_index, Some(4.into()));
        assert_eq!(initial.class_group_invariant_factors(), None);
        assert_eq!(initial.inconclusive, Some(Inconclusive::IndexNotResolved));
        let mut checks = Vec::new();
        let mut regulators = 0;
        let mut estimates = 0;
        let result = verify_unit_group_with_progress(&ring, &group, 3, 400, None, |e| match e {
            VerificationProgress::Regulator => regulators += 1,
            VerificationProgress::AnalyticComparison { .. } => estimates += 1,
            VerificationProgress::CheckingIndex { examined } => checks.push(examined),
            _ => (),
        })
        .unwrap();
        assert_eq!(checks, [0, 64]);
        assert_eq!((regulators, estimates), (1, 1));
        assert_eq!(result.relation_candidates, 64);
        assert_eq!(result.inconclusive, None);
        assert_eq!(result.class_number, Some((2.into(), UnderGrh)));
        assert_eq!(result.relation_hnf.unwrap().determinant(), 2.into());
    }

    #[test]
    fn unchanged_index_is_checked_once_even_if_precision_is_too_low() {
        let ring = field(&[5, 0, 1]);
        let group = heuristic_unit_group(&ring, 2, 0).unwrap();
        let mut checks = 0;
        let result = verify_unit_group_with_progress(&ring, &group, 2, 200, Some(69), |event| {
            if matches!(event, VerificationProgress::CheckingIndex { .. }) {
                checks += 1;
            }
        })
        .unwrap();
        assert_eq!(checks, 1);
        assert_eq!(result.relation_candidates, 200);
        assert_eq!(result.relation_doublings, 0);
        assert_eq!(result.inconclusive, Some(Inconclusive::IndexNotResolved));
        assert_eq!(result.class_number, None);
    }

    #[test]
    fn full_rank_at_a_checkpoint_can_still_need_more_relations() {
        let ring = field(&[6, 0, 1]);
        let base = FactorBase::new(&ring, 3);
        // Force an unresolved overestimate at every index to test the retry cap.
        let mut events = Vec::new();
        let (_, examined, doublings) = relation_hnf(
            &base,
            RelationSearch {
                initial_candidates: 1,
                max_doublings: 1,
            },
            &mut |e| events.push(e),
            |_, _| Ok(Decision::TooLarge),
        )
        .unwrap();
        assert_eq!((examined, doublings), (2, 1));
        assert!(events.contains(&VerificationProgress::ExtendingIndex {
            examined: 1,
            target: 2,
            doublings: 1
        }));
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
