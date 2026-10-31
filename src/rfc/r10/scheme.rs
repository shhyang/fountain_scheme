use crate::precodes::hdpc_binary::R10HDPC;
use crate::precodes::ldpc::R10LDPC;
use crate::rfc::r10::degree_set::RFC5053DegreeSet;
use crate::rfc::r10::generate_r10_parameters;
/// *Raptor10 Systematic Code (RFC 5053)*
///
/// This module implements systematic fountain codes using Raptor10 (RFC 5053)
/// parameters and degree set generator.
///
/// # Overview
///
/// Raptor10 is a rateless erasure code specified in RFC 5053, which is simpler
/// than RaptorQ (RFC 6330) but still provides excellent performance for many applications.
///
/// # Features
///
/// - Uses RFC 5053 degree set generator
/// - Uses HDPC10 precode from fountain_scheme
/// - Uses default LDPC precode
/// - Supports systematic encoding
use fountain_engine::traits::{CodeScheme, HDPC, LDPC};
use fountain_engine::types::{CodeParams, CodeType, DecodingConfig, SubstitutionMethod};
use fountain_utility::BlockSizePolicy;

/// Raptor10 Systematic Code (RFC 5053)
///
/// This struct provides a systematic fountain code implementation using Raptor10
/// parameters as specified in RFC 5053.
///
/// # Components
///
/// - **Degree Set**: RFC 5053 LT encoding symbol generator
/// - **HDPC**: HDPC10 from fountain_scheme
/// - **LDPC**: Configurable LDPC type (default: ReversedLDPC)
///
/// # Parameters
///
/// Raptor10 calculates intermediate parameters L, S, H from the number of source symbols K:
/// - K: Number of source symbols
/// - L = K + S + H: Number of intermediate symbols
/// - S: LDPC symbols (smallest prime >= ceil(0.01*K) + X)
/// - H: HDPC symbols (smallest H where C(H, ceil(H/2)) >= K + S)
#[derive(Clone)]
pub struct Raptor10SysCode {
    params: CodeParams,
    //ldpc_creator: Box<dyn Fn(&CodeParams) -> Box<dyn LDPC>>,
    k: usize, // Store k for RFC5053DegreeSet creation
}

impl Raptor10SysCode {
    /// Create a new Raptor10 Systematic Code
    ///
    /// # Arguments
    ///
    /// * `k` - Number of source symbols
    /// * `_dmax` - Maximum degree for LT encoding (not used but kept for API compatibility)
    /// * `ldpc_type` - LDPC type
    ///
    /// # Returns
    ///
    /// A new `Raptor10SysCode` instance
    ///
    /// Parameters are derived by [`generate_r10_parameters`].
    pub fn new(k: usize, _dmax: usize) -> Self {
        let params = generate_r10_parameters(k);

        Self { params, k }
    }

    /// Create a new Raptor10 Systematic Code with default settings
    ///
    /// Uses HDPC10 and ReversedLDPC types
    ///
    /// # Arguments
    ///
    /// * `k` - Number of source symbols
    ///
    /// # Returns
    ///
    /// A new `Raptor10SysCode` instance with default settings
    pub fn new_with_default_setting(k: usize) -> Self {
        Self::new(k, 30.min(k))
    }

    fn dynamic_inactivation_budget(&self) -> usize {
        self.params.num_pre_inactive() + self.k / 2 + 10
    }
}

impl CodeScheme for Raptor10SysCode {
    /// Get the code parameters
    fn get_params(&self) -> CodeParams {
        self.params.clone()
    }

    /// Get the code type (Systematic)
    fn code_type(&self) -> CodeType {
        CodeType::Systematic
    }

    /// Create a degree set function using RFC 5053 degree set generator
    ///
    /// This uses the RFC 5053 LT Encoding Symbol Generator (LTEnc[])
    /// which deterministically generates indices for intermediate symbols
    /// to be XORed together for each encoding symbol.
    fn create_degree_set_fn(&self) -> Box<dyn FnMut(usize) -> Vec<usize>> {
        // Use RFC 5053 degree set
        let degree_set = RFC5053DegreeSet::new(self.k);
        let threshold = self.params.num_active();
        Box::new(move |coded_id| {
            let mut indices = Vec::new();
            degree_set.for_each_flat(coded_id, threshold, &mut |i| indices.push(i));
            indices
        })
    }

    /// Create precode instances (both HDPC and LDPC)
    ///
    /// Uses HDPC10 from fountain_scheme and configurable LDPC type
    fn create_precode(&self) -> (Option<Box<dyn HDPC>>, Option<Box<dyn LDPC>>) {
        // Create HDPC10 from fountain_scheme
        let hdpc: Option<Box<dyn HDPC>> = Some(Box::new(R10HDPC::new()));

        let ldpc: Option<Box<dyn LDPC>> = Some(Box::new(R10LDPC::new(&self.params)));

        (hdpc, ldpc)
    }

    fn decoding_config(&self) -> DecodingConfig {
        let mut config = DecodingConfig::default();
        if self.params.k > 500 {
            config.subs_method = SubstitutionMethod::Original;
        }
        config.with_max_inact_num(self.dynamic_inactivation_budget())
    }
}

impl BlockSizePolicy for Raptor10SysCode {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_raptor10_sys_creation() {
        let k = 50;
        let dmax = 30;
        let code = Raptor10SysCode::new(k, dmax);

        assert_eq!(code.get_params().k, k); // k should equal input k
        assert!(code.get_params().h > 0); // Should have HDPC symbols
        assert!(code.get_params().l > 0); // Should have LDPC symbols
        assert_eq!(code.code_type(), CodeType::Systematic);
    }

    #[test]
    fn test_raptor10_sys_with_default_setting() {
        let k = 100;
        let code = Raptor10SysCode::new_with_default_setting(k);

        assert_eq!(code.get_params().k, k);
        assert!(code.get_params().h > 0);
        assert!(code.get_params().l > 0);
        assert_eq!(code.code_type(), CodeType::Systematic);
    }

    #[test]
    fn test_degree_set_function() {
        let k = 20;
        let code = Raptor10SysCode::new_with_default_setting(k);
        let mut degree_set_fn = code.create_degree_set_fn();

        // Test that the degree set function works
        let sources = degree_set_fn(0);
        assert!(!sources.is_empty());
    }

    #[test]
    fn test_precode_creation() {
        let k = 25;
        let dmax = 15;
        let code = Raptor10SysCode::new(k, dmax);
        let (hdpc, ldpc) = code.create_precode();

        assert!(hdpc.is_some());
        assert!(ldpc.is_some());
    }

    #[test]
    fn test_rfc5053_parameters() {
        // Test that RFC 5053 parameter calculations work correctly
        let k = 100;
        let code = Raptor10SysCode::new_with_default_setting(k);
        let params = code.get_params();

        // L = K + S + H, where S = l, H = h
        let l_calculated = k + params.l + params.h;

        println!(
            "K={}, S={}, H={}, L={}",
            k, params.l, params.h, l_calculated
        );

        // Verify parameters are reasonable
        assert!(params.l > 0, "S (LDPC symbols) should be > 0");
        assert!(params.h > 0, "H (HDPC symbols) should be > 0");
        assert!(l_calculated > k, "L should be > K");
    }

    #[test]
    fn scheme_params_match_shared_r10_parameters_across_supported_k() {
        for k in 4..=8192 {
            let code = Raptor10SysCode::new_with_default_setting(k);
            let expected = generate_r10_parameters(k);
            let actual = code.get_params();
            assert_eq!(actual.k, expected.k, "K={k}");
            assert_eq!(actual.a, expected.a, "K={k}");
            assert_eq!(actual.b, expected.b, "K={k}");
            assert_eq!(actual.l, expected.l, "K={k}");
            assert_eq!(actual.h, expected.h, "K={k}");
            assert_eq!(actual.i, expected.i, "K={k}");
        }
    }
}
