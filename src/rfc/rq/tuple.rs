use super::degree::{degree_for_v, max_degree_from_w};
/// Tuple Generator for RaptorQ (RFC 6330 Section 5.3.5.4)
///
/// # Overview
///
/// The tuple generator creates a 6-tuple (d, a, b, d1, a1, b1) that determines
/// which source symbols are combined to create each encoded symbol.
///
/// # Parameters
///
/// - `d`, `a`, `b`: Used for LT encoding (connecting to intermediate symbols)
/// - `d1`, `a1`, `b1`: Used for LDPC/HDPC precode connections
///
/// # Algorithm (from RFC 6330)
///
/// Given inputs K' (extended source symbols) and X (Encoding Symbol ID - ESI):
///
/// 1. Calculate intermediate values:
///    - A = 53591 + J*997, if (A % 2 == 0) then A = A + 1
///    - B = 10267*(J+1)
///    - y = (B + X*A) % 2^32
///
/// 2. Generate tuple elements:
///    - v = Rand[y, 0, 2^20]
///    - d = Deg[v]
///    - a = 1 + Rand[y, 1, W-1]
///    - b = Rand[y, 2, W]
///    - d1 = if (d < 4) { 2 + Rand[X, 3, 2] } else { 2 }
///    - a1 = 1 + Rand[X, 4, P1-1]
///    - b1 = Rand[X, 5, P1]
///
/// # Usage Example
///
/// ```ignore
/// use raptor_q::generators::tuple_gen;
///
/// let k = 100;  // source symbols
/// let x = 5;    // encoding symbol ID
///
/// let (d, a, b, d1, a1, b1) = tuple_gen::generate_tuple(x, k);
/// println!("Tuple: d={}, a={}, b={}, d1={}, a1={}, b1={}", d, a, b, d1, a1, b1);
use super::params_table;
use super::rand::rand;
use std::cell::RefCell;

/// K-dependent RFC 6330 tuple parameters.
///
/// `A`, `B`, `W`, `P`, `P1`, and the degree cap depend only on `K`. Building this
/// once per degree-set (and caching the last `K` for [`generate_tuple`]) keeps
/// symbol generation on the ESI-dependent `Rand` draws.
#[derive(Clone, Copy, Debug)]
pub(crate) struct TupleContext {
    k_prime: usize,
    /// HDPC count `H`, kept so the gap panic matches the historical message.
    h: usize,
    /// LDPC count `S` (`params.l`).
    ldpc_l: usize,
    /// `53591 + J*997`, forced odd.
    a_coeff: u32,
    /// `10267*(J+1)`.
    b_coeff: u32,
    w: u32,
    /// `P = L - W`.
    p: usize,
    p1: u32,
    max_degree: usize,
}

impl TupleContext {
    /// Load parameters for `k` (one table lookup and one primality search).
    ///
    /// # Panics
    ///
    /// Panics if the RFC parameter table has no row for `k`.
    #[must_use]
    pub(crate) fn from_k(k: usize) -> Self {
        let params = params_table::get_params(k)
            .unwrap_or_else(|| panic!("RaptorQ parameters not found for k={k}"));
        let w = params_table::find_w_for_k(k).expect("Failed to get W parameter for k");
        let p = params.total_l - w;
        let p1 = find_smallest_prime_gte(p);

        let j = params.j;
        let mut a_coeff = 53591 + j * 997;
        if a_coeff % 2 == 0 {
            a_coeff += 1;
        }
        let b_coeff = 10267 * (j + 1);

        Self {
            k_prime: params.k_prime,
            h: params.h,
            ldpc_l: params.l,
            a_coeff: a_coeff as u32,
            b_coeff: b_coeff as u32,
            w: w as u32,
            p,
            p1: p1 as u32,
            max_degree: max_degree_from_w(w),
        }
    }

    #[inline]
    #[must_use]
    pub(crate) fn w(self) -> usize {
        self.w as usize
    }

    #[inline]
    #[must_use]
    pub(crate) fn p(self) -> usize {
        self.p
    }

    #[inline]
    #[must_use]
    pub(crate) fn p1(self) -> usize {
        self.p1 as usize
    }

    /// Last-`k` cache for [`generate_tuple`]. The degree set calls [`Self::from_k`] once.
    #[must_use]
    fn cached(k: usize) -> Self {
        thread_local! {
            static LAST: RefCell<Option<(usize, TupleContext)>> = const { RefCell::new(None) };
        }
        LAST.with(|slot| {
            if let Some((cached_k, ctx)) = *slot.borrow() {
                if cached_k == k {
                    return ctx;
                }
            }
            let ctx = Self::from_k(k);
            *slot.borrow_mut() = Some((k, ctx));
            ctx
        })
    }

    /// ESI-dependent tuple. `k` constants come from `self`.
    ///
    /// # Panics
    ///
    /// Panics if `x` falls in the gap `[K', K'+H+S)`.
    #[must_use]
    pub(crate) fn generate(self, x: usize) -> (usize, usize, usize, usize, usize, usize) {
        let x_adjusted = if x >= self.k_prime {
            if x < self.k_prime + self.h + self.ldpc_l {
                panic!(
                    "Invalid encoding symbol ID: x={} is in the gap [k', k'+h+l). Valid ranges: [0, k') for source symbols, or [k'+h+l, ...) for repair symbols. (k'={}, h={}, l={})",
                    x, self.k_prime, self.h, self.ldpc_l
                );
            }
            x.saturating_sub(self.h + self.ldpc_l)
        } else {
            x
        };

        let x_u32 = x_adjusted as u32;
        let y = self.b_coeff.wrapping_add(x_u32.wrapping_mul(self.a_coeff));

        // v = Rand[y, 0, 2^20]; d = Deg[v]
        let v = rand(y, 0, 1 << 20);
        let d = degree_for_v(v, self.max_degree);

        // a = 1 + Rand[y, 1, W-1]
        let a = 1 + rand(y, 1, self.w - 1) as usize;
        // b = Rand[y, 2, W]
        let b = rand(y, 2, self.w) as usize;

        // d1 = if (d < 4) { 2 + Rand[X, 3, 2] } else { 2 }
        let d1 = if d < 4 {
            2 + rand(x_u32, 3, 2) as usize
        } else {
            2
        };

        // a1 = 1 + Rand[X, 4, P1-1]; b1 = Rand[X, 5, P1]
        let a1 = 1 + rand(x_u32, 4, self.p1 - 1) as usize;
        let b1 = rand(x_u32, 5, self.p1) as usize;

        (d, a, b, d1, a1, b1)
    }
}

/// Generate a tuple (d, a, b, d1, a1, b1) for a given encoding symbol.
///
/// K-dependent parameters are cached on this thread for the last `k`.
///
/// # Panics
///
/// Panics if parameters for `k` cannot be found, or if `x` is in `[K', K'+H+S)`.
#[inline]
pub fn generate_tuple(x: usize, k: usize) -> (usize, usize, usize, usize, usize, usize) {
    TupleContext::cached(k).generate(x)
}

/// Find the smallest prime number greater than or equal to n
///
/// # Algorithm
///
/// Uses a simple trial division to check primality.
/// This is sufficient for the relatively small values of L in RaptorQ.
///
/// # Arguments
///
/// * `n` - The lower bound
///
/// # Returns
///
/// The smallest prime >= n
///
/// # Rust Concept: Helper Functions
///
/// In Rust, helper functions are often defined as private (not marked `pub`)
/// within the same module. This keeps the implementation details hidden.
///
/// Python equivalent:
/// ```python
/// def _find_smallest_prime_gte(n):  # Leading _ suggests private
///     # Implementation
///     pass
/// ```
fn find_smallest_prime_gte(n: usize) -> usize {
    let mut candidate = n;
    loop {
        if is_prime(candidate) {
            return candidate;
        }
        candidate += 1;
    }
}

/// Check if a number is prime
///
/// # Algorithm
///
/// Uses trial division up to sqrt(n).
///
/// # Arguments
///
/// * `n` - The number to check
///
/// # Returns
///
/// `true` if n is prime, `false` otherwise
///
/// # Rust Concept: Early Returns
///
/// The `return` keyword allows early exit from a function.
/// The last expression in a Rust function is automatically returned (no `return` needed).
///
/// ```rust
/// fn max(a: i32, b: i32) -> i32 {
///     if a > b {
///         return a;  // Early return
///     }
///     b  // Implicit return (no semicolon)
/// }
/// ```
fn is_prime(n: usize) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 {
        return true;
    }
    if n % 2 == 0 {
        return false;
    }

    let limit = (n as f64).sqrt() as usize;
    for i in (3..=limit).step_by(2) {
        if n % i == 0 {
            return false;
        }
    }

    true
}

#[cfg(test)]
mod tests {
    use super::{find_smallest_prime_gte, is_prime};

    #[test]
    fn smallest_prime_gte_matches_trial_division() {
        assert_eq!(find_smallest_prime_gte(1), 2);
        assert_eq!(find_smallest_prime_gte(2), 2);
        assert_eq!(find_smallest_prime_gte(3), 3);
        assert_eq!(find_smallest_prime_gte(4), 5);
        assert_eq!(find_smallest_prime_gte(10), 11);
        assert_eq!(find_smallest_prime_gte(11), 11);
    }

    #[test]
    fn is_prime_small_values() {
        assert!(!is_prime(0));
        assert!(!is_prime(1));
        assert!(is_prime(2));
        assert!(is_prime(3));
        assert!(!is_prime(4));
        assert!(is_prime(5));
        assert!(!is_prime(6));
        assert!(is_prime(7));
        assert!(!is_prime(8));
        assert!(!is_prime(9));
        assert!(!is_prime(10));
        assert!(is_prime(11));
    }
}
