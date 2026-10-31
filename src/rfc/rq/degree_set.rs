/// RFC 6330 Degree Set Generator
///
/// ！only generate the repair symbol degree set
/// # Overview
///
/// This module implements the RFC 6330 Encoding Symbol Generator (Enc[]) algorithm
/// for generating degree sets. Unlike random-based degree set generators, this
/// implementation follows the exact deterministic algorithm specified in RFC 6330
/// Section 5.3.5.3.
///
/// # Algorithm Split (Two Parts)
///
/// The original RFC 6330 Enc[] algorithm combines index generation and data XOR operations.
/// We split it into two parts:
///
/// **Part 1 (this module)**: Generate degree and index set
/// - Input: coded_id (Encoding Symbol ID)
/// - Output: Vec<usize> of intermediate symbol indices
/// - Logic: Uses tuple (d, a, b, d1, a1, b1) to compute which symbols to XOR
///
/// **Part 2 (in Encoder)**: Perform XOR operations
/// - Input: indices from Part 1
/// - Output: encoded symbol (XOR of selected intermediate symbols)
///
/// # RFC 6330 Algorithm (Section 5.3.5.3)
///
/// Given tuple (d, a, b, d1, a1, b1) from Tuple[K', X]:
///
/// ```text
/// result = C[b]
/// For j = 1, ..., d-1 do
///     b = (b + a) % W
///     result = result + C[b]
/// While (b1 >= P) do b1 = (b1+a1) % P1
/// result = result + C[W+b1]
/// For j = 1, ..., d1-1 do
///     b1 = (b1 + a1) % P1
///     While (b1 >= P) do b1 = (b1+a1) % P1
///     result = result + C[W+b1]
/// Return result
/// ```
///
/// We extract the index computation part:
/// - LT degree part: generate d indices starting from b
/// - PI degree part: generate d1 indices starting from b1, constrained by P
///
/// # Parameters
///
/// - W: Number of LT symbols (from RFC 6330 parameter table)
/// - P: Number of active PI symbols = L - W (where L = K' + S + H)
/// - P1: Smallest prime >= P
///
///
/// ## 3. Module Arithmetic for Index Generation
///
/// ```rust,ignore
/// b_current = (b_current + a) % W;
/// ```
///
/// This generates a pseudo-random sequence of indices in range [0, W):
/// - Ensures indices wrap around
/// - Creates deterministic but well-distributed connections
/// - Same seed (b, a) always produces same sequence
///
/// **Example:**
/// ```text
/// W = 10, a = 3, b = 2
/// Sequence: 2 -> 5 -> 8 -> 1 -> 4 -> 7 -> 0 -> 3 -> 6 -> 9 -> 2 ...
/// ```
///
/// ## 4. While Loop for Constraint Satisfaction
///
/// ```rust,ignore
/// while b1_current >= p {
///     b1_current = (b1_current + a1) % p1;
/// }
/// ```
///
/// RFC 6330 requires PI indices to be in range [0, P), not [0, P1):
/// - P1 is a prime number >= P (for mathematical properties)
/// - P is the actual number of PI symbols (P = L - W)
/// - This loop skips invalid indices by advancing b1 until valid
///
/// **Why this design?**
/// - Using prime P1 ensures good distribution via linear congruential generator
/// - But we only have P actual symbols, so must skip P <= index < P1
use super::tuple::TupleContext;

/// RFC 6330 compliant degree set generator
///
/// This generator follows the exact algorithm specified in RFC 6330 Section 5.3.5.3
/// for generating encoding symbol indices.
///
/// `W`, `P`, and `P1` live on the tuple context built in [`Self::new`].
///
/// # Example
///
/// ```ignore
/// use raptor_q::RFC6330DegreeSet;
///
/// let k = 100;
/// let mut degree_set = RFC6330DegreeSet::new(k);
///
/// // Generate degree set for encoding symbol 0
/// let (active_indices, inactive_indices) = degree_set.degree_set(0);
///
/// // active_indices contains the intermediate symbol indices to XOR
/// println!("Degree: {}", active_indices.len());
/// println!("Indices: {:?}", active_indices);
/// ```
pub struct RFC6330DegreeSet {
    /// K-dependent tuple parameters. Neighbor generation must not re-scan the RFC table.
    ctx: TupleContext,
}

impl RFC6330DegreeSet {
    /// Create a new RFC 6330 degree set generator
    ///
    /// # Arguments
    ///
    /// * `k` - Number of source symbols
    ///
    /// # Returns
    ///
    /// A new RFC6330DegreeSet instance configured with RFC 6330 parameters
    ///
    /// # Panics
    ///
    /// Panics if RFC 6330 parameters cannot be found for the given k value
    pub fn new(k: usize) -> Self {
        Self {
            ctx: TupleContext::from_k(k),
        }
    }

    /// Stream RFC 6330 Enc[] neighbor indices without allocating.
    ///
    /// Invokes `f_active` for each LT (W-region) index and `f_inactive` for each
    /// PI-local index in `0..P` (caller adds the active-region offset for flat IDs).
    pub fn for_each_indices(
        &self,
        coded_id: usize,
        f_active: &mut dyn FnMut(usize),
        f_inactive: &mut dyn FnMut(usize),
    ) {
        self.for_each_tagged(coded_id, &mut |is_inactive, idx| {
            if is_inactive {
                f_inactive(idx);
            } else {
                f_active(idx);
            }
        });
    }

    /// Stream flat public indices: active as-is, inactive as `local + inactive_offset`.
    pub fn for_each_flat(&self, coded_id: usize, inactive_offset: usize, f: &mut dyn FnMut(usize)) {
        let (d, a, b, d1, a1, b1) = self.ctx.generate(coded_id);
        let w = self.ctx.w();
        let p = self.ctx.p();
        let p1 = self.ctx.p1();

        let mut b_current = b;
        f(b_current);
        for _ in 0..d - 1 {
            b_current = (b_current + a) % w;
            f(b_current);
        }

        let mut b1_current = b1;
        while b1_current >= p {
            b1_current = (b1_current + a1) % p1;
        }
        f(b1_current + inactive_offset);
        for _ in 0..d1 - 1 {
            b1_current = (b1_current + a1) % p1;
            while b1_current >= p {
                b1_current = (b1_current + a1) % p1;
            }
            f(b1_current + inactive_offset);
        }
    }

    fn for_each_tagged(&self, coded_id: usize, f: &mut dyn FnMut(bool, usize)) {
        let (d, a, b, d1, a1, b1) = self.ctx.generate(coded_id);
        let w = self.ctx.w();
        let p = self.ctx.p();
        let p1 = self.ctx.p1();

        let mut b_current = b;
        f(false, b_current);
        for _ in 0..d - 1 {
            b_current = (b_current + a) % w;
            f(false, b_current);
        }

        let mut b1_current = b1;
        while b1_current >= p {
            b1_current = (b1_current + a1) % p1;
        }
        f(true, b1_current);
        for _ in 0..d1 - 1 {
            b1_current = (b1_current + a1) % p1;
            while b1_current >= p {
                b1_current = (b1_current + a1) % p1;
            }
            f(true, b1_current);
        }
    }

    /// Generate degree set for a coded symbol (allocating collect).
    pub fn degree_set(&mut self, coded_id: usize) -> (Vec<usize>, Vec<usize>) {
        let mut active_indices = Vec::new();
        let mut inactive_indices = Vec::new();
        self.for_each_indices(coded_id, &mut |i| active_indices.push(i), &mut |i| {
            inactive_indices.push(i)
        });
        (active_indices, inactive_indices)
    }

    /// Get the name of this degree set generator.
    pub fn name(&self) -> &str {
        "RFC6330"
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_rfc6330_degree_set_creation() {
        // Test that we can create a degree set generator for valid k values
        let k = 100;
        let degree_set = RFC6330DegreeSet::new(k);
        let w = degree_set.ctx.w();
        let p = degree_set.ctx.p();

        assert_eq!(w, crate::rfc::rq::params_table::find_w_for_k(k).unwrap());
        assert!(p > 0);
        assert!(degree_set.ctx.p1() >= p);
    }

    #[test]
    fn test_degree_set_generation() {
        // Test that degree set generation produces valid indices
        let k = 100;
        let mut degree_set = RFC6330DegreeSet::new(k);

        // Get RFC 6330 split parameters for validation
        let params = crate::rfc::rq::params_table::get_params(k).unwrap();
        let w = crate::rfc::rq::params_table::find_w_for_k(k).unwrap();
        let p = params.total_l - w;

        // Generate degree set for first encoding symbol
        let (active_indices, inactive_indices) = degree_set.degree_set(0);

        // Should have at least 1 index (degree >= 1)
        assert!(!active_indices.is_empty());

        // RFC 6330 returns LT indices and PI indices in separate local domains.
        assert!(!inactive_indices.is_empty());

        // LT indices live in [0, W)
        for &idx in &active_indices {
            assert!(idx < w, "Active index {} out of range [0, {})", idx, w);
        }

        // PI indices are local offsets in [0, P)
        for &idx in &inactive_indices {
            assert!(idx < p, "Inactive index {} out of range [0, {})", idx, p);
        }
    }

    #[test]
    fn test_deterministic_generation() {
        // Test that same coded_id produces same indices
        let k = 100;
        let mut degree_set1 = RFC6330DegreeSet::new(k);
        let mut degree_set2 = RFC6330DegreeSet::new(k);

        let coded_id = 42;
        let (indices1, _) = degree_set1.degree_set(coded_id);
        let (indices2, _) = degree_set2.degree_set(coded_id);

        assert_eq!(
            indices1, indices2,
            "Same coded_id should produce same indices"
        );
    }

    #[test]
    fn test_different_coded_ids() {
        // Test that different coded_ids produce different indices
        let k = 100;
        let mut degree_set = RFC6330DegreeSet::new(k);

        let (indices1, _) = degree_set.degree_set(0);
        let (indices2, _) = degree_set.degree_set(1);

        assert_ne!(
            indices1, indices2,
            "Different coded_ids should produce different indices"
        );
    }

    #[test]
    fn for_each_indices_matches_degree_set_collect() {
        let k = 149;
        let mut ds = RFC6330DegreeSet::new(k);
        for coded_id in [0usize, 1, 7, 42, 100] {
            let (active, inactive) = ds.degree_set(coded_id);
            let mut got_active = Vec::new();
            let mut got_inactive = Vec::new();
            ds.for_each_indices(coded_id, &mut |i| got_active.push(i), &mut |i| {
                got_inactive.push(i)
            });
            assert_eq!(got_active, active, "coded_id={coded_id} active");
            assert_eq!(got_inactive, inactive, "coded_id={coded_id} inactive");
        }
    }

    #[test]
    fn for_each_flat_matches_offset_collect() {
        let k = 100;
        let mut ds = RFC6330DegreeSet::new(k);
        let offset = ds.ctx.w();
        for coded_id in [0usize, 3, 50] {
            let (active, inactive) = ds.degree_set(coded_id);
            let mut expected: Vec<_> = active;
            expected.extend(inactive.into_iter().map(|i| i + offset));
            let mut got = Vec::new();
            ds.for_each_flat(coded_id, offset, &mut |i| got.push(i));
            assert_eq!(got, expected, "coded_id={coded_id}");
        }
    }

    #[test]
    fn fixed_degree_sets_remain_bit_identical() {
        let mut ds = RFC6330DegreeSet::new(149);
        assert_eq!(ds.degree_set(0), (vec![60, 149, 75], vec![4, 5]));
        assert_eq!(
            ds.degree_set(500),
            (vec![26, 90, 154, 55, 119, 20, 84, 148], vec![3, 15])
        );
    }
}
