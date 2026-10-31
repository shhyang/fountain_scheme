/// RFC 5053 LT Encoding Symbol Degree Set Generator
///
/// # Overview
///
/// This module implements the RFC 5053 LT Encoding Symbol Generator (LTEnc[])
/// algorithm for generating degree sets. This follows the deterministic algorithm
/// specified in RFC 5053 Section 5.4.4.3.
///
/// # Algorithm (RFC 5053 Section 5.4.4.3)
///
/// Given:
/// - K: number of source symbols
/// - L: number of intermediate symbols (derived from K)
/// - L': smallest prime >= L
/// - (d, a, b): triple from Triple generator
///
/// The LT Encoding Symbol Generator produces indices as follows:
///
/// ```text
/// While (b >= L) do b = (b + a) % L'
/// Let result = C[b]
/// For j = 1,...,min(d-1,L-1) do
///     b = (b + a) % L'
///     While (b >= L) do b = (b + a) % L'
///     result = result ^ C[b]
/// Return result
/// ```
///
/// We extract the index generation part:
/// - Generate indices for d symbols (or min(d, L) symbols)
/// - Each index is adjusted to be < L using the while loop
///
/// # Rust Concepts Explained
///
/// ## 1. Struct with Associated Functions
///
/// ```rust,ignore
/// pub struct RFC5053DegreeSet {
///     k: usize,
///     l: usize,
///     l_prime: usize,
/// }
///
/// impl RFC5053DegreeSet {
///     pub fn new(k: usize) -> Self { ... }
/// }
/// ```
use super::triple::generate_triple_with_params;
use crate::parameters::r10::generate_r10_parameters;

/// RFC 5053 compliant LT degree set generator
///
/// This generator follows the exact algorithm specified in RFC 5053 Section 5.4.4.3
/// for generating LT encoding symbol indices.
///
/// # Fields
///
/// - `k`: Original number of source symbols
/// - `l`: Number of intermediate symbols (L = K + S + H)
/// - `l_prime`: Smallest prime >= L (for linear congruential generator)
///
pub struct RFC5053DegreeSet {
    k: usize,
    s: usize,
    l: usize,
    l_prime: usize,
}

impl RFC5053DegreeSet {
    /// Create a new RFC 5053 degree set generator
    ///
    /// # Arguments
    ///
    /// * `k` - Number of source symbols
    ///
    /// # Returns
    ///
    /// A new RFC5053DegreeSet instance configured with RFC 5053 parameters
    ///
    /// # Algorithm
    ///
    /// 1. Calculate L from K (as per RFC 5053 Section 5.4.2.3)
    /// 2. Find smallest prime L' >= L
    ///
    /// # Note
    ///
    /// The calculation of L involves several steps:
    /// - Calculate X: smallest integer where X*(X-1) >= 2*K
    /// - Calculate S: smallest prime >= ceil(0.01*K) + X
    /// - Calculate H: smallest H where C(H, ceil(H/2)) >= K + S
    /// - L = K + S + H
    pub fn new(k: usize) -> Self {
        let params = generate_r10_parameters(k);
        let s = params.l;
        let l = params.num_total();
        let l_prime = crate::math_utils::smallest_prime_ge(l);
        Self { k, s, l, l_prime }
    }

    /// Stream RFC 5053 LTEnc[] neighbor indices without allocating.
    ///
    /// Invokes `f_active` for indices `< k+S` and `f_inactive` for local inactive
    /// indices (`b - (k+S)`), matching [`Self::degree_set`] semantics.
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
        self.for_each_tagged(coded_id, &mut |is_inactive, idx| {
            if is_inactive {
                f(idx + inactive_offset);
            } else {
                f(idx);
            }
        });
    }

    fn for_each_tagged(&self, coded_id: usize, f: &mut dyn FnMut(bool, usize)) {
        // S/H/L/L' are fixed for this K; do not recompute per ESI (merge regression).
        let h = (self.l - self.k - self.s) as u32;
        let (d, a, b) = generate_triple_with_params(
            self.k as u32,
            coded_id as u32,
            self.s as u32,
            h,
            self.l as u32,
            self.l_prime as u32,
        );

        if a < 1 || a >= self.l_prime as u32 {
            dbg!("self.l_prime", self.l_prime);
            panic!(
                "the a is invalid, return empty vectors, d={}, a={}, b={}",
                d, a, b
            );
        }
        if b >= self.l_prime as u32 {
            panic!(
                "the b is invalid, return empty vectors, d={}, a={}, b={}",
                d, a, b
            );
        }

        let threshold = self.k + self.s;
        let mut b_current = b as usize;
        let a_step = a as usize;

        while b_current >= self.l {
            b_current = (b_current + a_step) % self.l_prime;
        }

        if b_current < threshold {
            f(false, b_current);
        } else {
            f(true, b_current - threshold);
        }

        let iterations = std::cmp::min(d as usize - 1, self.l - 1);
        for _ in 0..iterations {
            b_current = (b_current + a_step) % self.l_prime;
            while b_current >= self.l {
                b_current = (b_current + a_step) % self.l_prime;
            }
            if b_current < threshold {
                f(false, b_current);
            } else {
                f(true, b_current - threshold);
            }
        }
    }

    /// Generate indices according to RFC 5053 LTEnc[] (allocating collect).
    ///
    /// Prefer [`Self::for_each_indices`] / [`Self::for_each_flat`] on hot paths.
    pub fn generate_indices(&self, coded_id: usize) -> (Vec<usize>, Vec<usize>) {
        let mut active_indices = Vec::new();
        let mut inactive_indices = Vec::new();
        self.for_each_indices(coded_id, &mut |i| active_indices.push(i), &mut |i| {
            inactive_indices.push(i)
        });
        (active_indices, inactive_indices)
    }

    /// Generate degree set for a coded symbol (allocating collect).
    pub fn degree_set(&mut self, coded_id: usize) -> (Vec<usize>, Vec<usize>) {
        self.generate_indices(coded_id)
    }

    /// Get the name of this degree set generator
    pub fn name(&self) -> &str {
        "RFC5053"
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_rfc5053_degree_set_creation() {
        // Test that we can create a degree set generator
        let k = 100;
        let degree_set = RFC5053DegreeSet::new(k);

        assert_eq!(degree_set.k, k);
        assert!(degree_set.l > k, "L should be greater than K");
        assert!(degree_set.l_prime >= degree_set.l, "L' should be >= L");
        assert!(
            crate::math_utils::is_prime(degree_set.l_prime),
            "L' should be prime"
        );
    }

    #[test]
    fn test_degree_set_generation() {
        // Test that degree set generation produces valid indices
        let k = 100;
        let degree_set = RFC5053DegreeSet::new(k);

        // Generate indices for first encoding symbol
        let (active_indices, inactive_indices) = degree_set.generate_indices(0);

        // Should have at least 1 index (degree >= 1)
        let total_indices = active_indices.len() + inactive_indices.len();
        assert!(total_indices > 0, "Should generate at least one index");

        // All active indices should be within valid range [0, k+l)
        for &idx in &active_indices {
            assert!(
                idx < k + degree_set.l,
                "Active index {} out of range [0, {})",
                idx,
                k + degree_set.l
            );
        }

        // All inactive indices should be within valid range [k+l, L)
        for &idx in &inactive_indices {
            assert!(
                idx >= k + degree_set.l,
                "Inactive index {} should be >= {}",
                idx,
                k + degree_set.l
            );
            assert!(
                idx < degree_set.l,
                "Inactive index {} out of range [0, {})",
                idx,
                degree_set.l
            );
        }
    }

    #[test]
    fn test_deterministic_generation() {
        // Test that same coded_id produces same indices
        let k = 100;
        let degree_set1 = RFC5053DegreeSet::new(k);
        let degree_set2 = RFC5053DegreeSet::new(k);

        let coded_id = 42;
        let (active1, inactive1) = degree_set1.generate_indices(coded_id);
        let (active2, inactive2) = degree_set2.generate_indices(coded_id);

        assert_eq!(
            active1, active2,
            "Same coded_id should produce same active indices"
        );
        assert_eq!(
            inactive1, inactive2,
            "Same coded_id should produce same inactive indices"
        );
    }

    #[test]
    fn test_different_coded_ids() {
        // Test that different coded_ids produce different indices
        let k = 100;
        let degree_set = RFC5053DegreeSet::new(k);

        let (active1, inactive1) = degree_set.generate_indices(0);
        let (active2, inactive2) = degree_set.generate_indices(1);

        // At least one should differ
        assert!(
            active1 != active2 || inactive1 != inactive2,
            "Different coded_ids should produce different indices"
        );
    }

    #[test]
    fn test_no_duplicate_indices() {
        // Test that indices don't have duplicates (though RFC allows it)
        let k = 100;
        let degree_set = RFC5053DegreeSet::new(k);

        for coded_id in 0..10 {
            let (active_indices, inactive_indices) = degree_set.generate_indices(coded_id);

            let active_unique_count = {
                let mut sorted = active_indices.clone();
                sorted.sort();
                sorted.dedup();
                sorted.len()
            };

            let inactive_unique_count = {
                let mut sorted = inactive_indices.clone();
                sorted.sort();
                sorted.dedup();
                sorted.len()
            };

            // Note: RFC 5053 doesn't require uniqueness, but it's typical
            // This test just documents the behavior
            println!(
                "coded_id {}: {} active ({} unique), {} inactive ({} unique)",
                coded_id,
                active_indices.len(),
                active_unique_count,
                inactive_indices.len(),
                inactive_unique_count
            );
        }
    }

    #[test]
    fn test_shared_r10_parameter_calculation() {
        // Test L calculation for various K values
        let test_cases = vec![
            (10, 17),   // Small K
            (100, 117), // Medium K
        ];

        for (k, expected_min_l) in test_cases {
            let l = generate_r10_parameters(k).num_total();
            assert!(l >= k, "L should be >= K");
            assert!(
                l >= expected_min_l,
                "L={} should be >= expected minimum {} for K={}",
                l,
                expected_min_l,
                k
            );
        }
    }

    #[test]
    fn test_degree_distribution() {
        // Test that degrees follow RFC 5053 distribution
        let k = 100;
        let degree_set = RFC5053DegreeSet::new(k);

        // Calculate the gap: [k, k+s+h)
        let params = generate_r10_parameters(k);
        let gap_start = k;
        let gap_end = params.num_total();

        let mut degrees = Vec::new();
        // Test source symbols [0, k)
        for coded_id in 0..k {
            let (active, inactive) = degree_set.generate_indices(coded_id);
            degrees.push(active.len() + inactive.len());
        }
        // Skip the gap [k, k+s+h) and test repair symbols [k+s+h, k+s+h+900)
        for coded_id in gap_end..(gap_end + 900) {
            let (active, inactive) = degree_set.generate_indices(coded_id);
            degrees.push(active.len() + inactive.len());
        }

        // Calculate average degree
        let avg_degree = degrees.iter().sum::<usize>() as f64 / degrees.len() as f64;

        // RFC 5053 degree distribution should have reasonable average
        // Typically between 2 and 10 for most K values
        println!(
            "Average degree for K={}: {:.2} (gap: [{}, {}))",
            k, avg_degree, gap_start, gap_end
        );
        assert!(avg_degree > 1.0, "Average degree should be > 1");
        assert!(avg_degree < 50.0, "Average degree should be < 50");
    }

    #[test]
    fn test_degree_set_generator_trait() {
        // Test the DegreeSetGenerator trait implementation
        let k = 100;
        let mut degree_set = RFC5053DegreeSet::new(k);

        // Test that trait method works
        let (active_indices, inactive_indices) = degree_set.degree_set(0);

        // Should have at least some indices
        let total = active_indices.len() + inactive_indices.len();
        assert!(total > 0, "Should have at least one index");

        // Verify name
        assert_eq!(degree_set.name(), "RFC5053");
    }

    #[test]
    fn test_degree_set_trait_consistency() {
        // Test that trait method produces same result as direct method
        let k = 100;
        let mut degree_set = RFC5053DegreeSet::new(k);

        let coded_id = 42;

        // Call through trait
        let (active_via_trait, inactive_via_trait) = degree_set.degree_set(coded_id);

        // Call direct method
        let (direct_active, direct_inactive) = degree_set.generate_indices(coded_id);

        // Should be identical
        assert_eq!(
            active_via_trait, direct_active,
            "Trait method should produce same active indices as direct method"
        );
        assert_eq!(
            inactive_via_trait, direct_inactive,
            "Trait method should produce same inactive indices as direct method"
        );
    }

    #[test]
    fn for_each_indices_matches_degree_set_collect() {
        let k = 100;
        let mut ds = RFC5053DegreeSet::new(k);
        for coded_id in [0usize, 1, 7, 42] {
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
        let ds = RFC5053DegreeSet::new(k);
        let offset = ds.k + ds.s;
        for coded_id in [0usize, 3, 50] {
            let (active, inactive) = ds.generate_indices(coded_id);
            let mut expected: Vec<_> = active;
            expected.extend(inactive.into_iter().map(|i| i + offset));
            let mut got = Vec::new();
            ds.for_each_flat(coded_id, offset, &mut |i| got.push(i));
            // Emit order follows the LT walk (interleaved); collect is active-then-inactive.
            expected.sort_unstable();
            got.sort_unstable();
            assert_eq!(got, expected, "coded_id={coded_id}");
        }
    }
}
