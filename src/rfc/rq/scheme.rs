use super::degree_set::RFC6330DegreeSet;
use super::hdpc::rfc6330_hdpc;
use super::params_table;
use crate::precodes::{RQLDPC, ReversedLDPC};
use fountain_engine::traits::DataOperator;
use fountain_engine::traits::{CodeScheme, HDPC, LDPC};
use fountain_engine::types::{CodeParams, CodeType, DecodingConfig, SubstitutionMethod};
use fountain_engine::{Decoder, Encoder};
use fountain_utility::{BlockSizePolicy, PaddedDecoder, PaddedEncoder};

#[derive(Clone, Debug)]
pub enum LDPCType {
    /// Standard RaptorQ LDPC ([`fountain_scheme::precodes::RQLDPC`]).
    RQLDPC,
    /// Column-reversed LDPC for systematic-friendly layouts.
    ReversedLDPC,
}

impl LDPCType {
    fn create(&self, params: &CodeParams) -> Box<dyn LDPC> {
        match self {
            LDPCType::RQLDPC => Box::new(RQLDPC::new(params)),
            LDPCType::ReversedLDPC => Box::new(ReversedLDPC::new(params)),
        }
    }
}

/// RaptorQ Systematic Code with RFC 6330 Degree Set
///
/// This struct provides a systematic fountain code implementation using RaptorQ parameters,
/// RFC 6330's degree-set generator, RFC-aligned LDPC relationships, and RFC octet arithmetic.
///
/// GF(256) for HDPC and inactivation LU is configured automatically during precoding via
/// [`HDPC::gf_poly`](fountain_engine::traits::HDPC::gf_poly) on the RFC 6330 HDPC instance
/// from [`fountain_scheme::precodes::rq_hdpc`].
#[derive(Clone)]
pub struct RaptorQSysCode {
    params: CodeParams,
    ldpc_type: LDPCType,
    k: usize, // Store k for RFC6330DegreeSet creation
    subs_method: SubstitutionMethod,
}

/// Legacy name retained for callers of the standalone `raptor_q` crate.
#[allow(non_camel_case_types)]
pub type raptor_q_main = RaptorQSysCode;

impl RaptorQSysCode {
    /// Create a new RaptorQ Systematic Code with RFC 6330 degree set
    ///
    /// # Arguments
    ///
    /// * `k` - Number of source symbols
    /// * `_dmax` - Maximum degree for LT encoding (not used but kept for API compatibility)
    /// * `ldpc_type` - LDPC type
    ///
    /// # Returns
    ///
    /// A new `RaptorQSysCodeRFC6330` instance
    ///
    /// # Panics
    ///
    /// Panics if k is too large and parameters are not found in the RaptorQ table
    pub fn new(k: usize, _dmax: usize, ldpc_type: LDPCType) -> Self {
        let rq_params = params_table::get_params(k)
            .unwrap_or_else(|| panic!("RaptorQ parameters not found for k={}", k));
        let w = params_table::find_w_for_k(k)
            .unwrap_or_else(|| panic!("RaptorQ W parameter not found for k={}", k));

        let active_message_symbols = w
            .checked_sub(rq_params.l)
            .unwrap_or_else(|| panic!("Invalid RaptorQ parameters for k={}: W < S", k));
        let params = CodeParams::new(
            rq_params.k_prime,
            active_message_symbols,
            rq_params.l,
            rq_params.h,
        );

        Self {
            params,
            ldpc_type,
            k,
            subs_method: SubstitutionMethod::Direct,
        }
    }

    /// Create a new RaptorQ Systematic Code with RFC 6330 degree set and default settings
    pub fn new_with_default_setting(k: usize) -> Self {
        Self::new(k, 30.min(k), LDPCType::RQLDPC)
    }

    /// Override the back-substitution method used during decoding.
    pub fn with_subs_method(mut self, subs_method: SubstitutionMethod) -> Self {
        self.subs_method = subs_method;
        self
    }

    /// Application source block size K (RFC 6330 source symbols).
    pub fn source_symbols(&self) -> usize {
        self.k
    }

    /// RFC block size K′ used internally (`CodeParams.k`).
    pub fn block_symbols(&self) -> usize {
        self.params.k
    }

    /// Number of implicit zero padding symbols (`K′ − K`).
    pub fn num_padding(&self) -> usize {
        self.block_symbols().saturating_sub(self.source_symbols())
    }

    /// Creates an encoder. GF(256) is set during precoding from the HDPC `gf_poly()`.
    pub fn new_encoder(&self) -> Encoder {
        Encoder::new(self)
    }

    /// Creates an encoder with a data operator. Field sync uses `config_finite_field` at precoding.
    pub fn new_encoder_with_operator(&self, operator: Box<dyn DataOperator>) -> Encoder {
        Encoder::new_with_operator(self, operator)
    }

    /// Creates a decoder. GF(256) is set when the system solver configures the HDPC field.
    pub fn new_decoder(&self) -> Decoder {
        Decoder::new(self)
    }

    /// Creates a decoder with a data operator.
    pub fn new_decoder_with_operator(&self, operator: Box<dyn DataOperator>) -> Decoder {
        Decoder::new_with_operator(self, operator)
    }

    /// Creates a decoder with a data operator in execute-only mode (no operation log).
    pub fn new_decoder_with_operator_execute_only(
        &self,
        operator: Box<dyn DataOperator>,
    ) -> Decoder {
        Decoder::new_with_operator_execute_only(self, operator)
    }

    /// Padding-aware encoder ([`PaddedEncoder`](fountain_utility::PaddedEncoder)); same as [`Self::new_encoder`] when `K = K′`.
    pub fn padded_encoder(&self) -> PaddedEncoder<Self> {
        PaddedEncoder::new(self.clone())
    }

    /// Padding-aware encoder with a data operator.
    ///
    /// `symbol_len` may be `0` when `K > 0` to infer from `operator.get_vector(0)`.
    pub fn padded_encoder_with_operator(
        &self,
        operator: Box<dyn DataOperator>,
        symbol_len: usize,
    ) -> PaddedEncoder<Self> {
        PaddedEncoder::new_with_operator(self.clone(), operator, symbol_len)
    }

    /// Padding-aware decoder ([`PaddedDecoder`](fountain_utility::PaddedDecoder)).
    pub fn padded_decoder(&self) -> PaddedDecoder<Self> {
        PaddedDecoder::new(self.clone())
    }

    /// Padding-aware decoder with a data operator.
    pub fn padded_decoder_with_operator(
        &self,
        operator: Box<dyn DataOperator>,
        symbol_len: usize,
    ) -> PaddedDecoder<Self> {
        PaddedDecoder::new_with_operator(self.clone(), operator, symbol_len)
    }

    fn dynamic_inactivation_budget(&self) -> usize {
        self.params.num_pre_inactive() + self.params.k / 2 + 100
    }
}

impl CodeScheme for RaptorQSysCode {
    fn get_params(&self) -> CodeParams {
        self.params.clone()
    }

    fn code_type(&self) -> CodeType {
        CodeType::Systematic
    }

    fn create_degree_set_fn(&self) -> Box<dyn FnMut(usize) -> Vec<usize>> {
        let degree_set = RFC6330DegreeSet::new(self.k);
        let inactive_offset = self.params.num_active();
        Box::new(move |coded_id| {
            let mut indices = Vec::new();
            degree_set.for_each_flat(coded_id, inactive_offset, &mut |i| indices.push(i));
            indices
        })
    }

    fn create_precode(&self) -> (Option<Box<dyn HDPC>>, Option<Box<dyn LDPC>>) {
        let hdpc = if self.params.h == 0 {
            None
        } else {
            Some(rfc6330_hdpc(self.params.h))
        };
        let ldpc = if self.params.l == 0 {
            None
        } else {
            Some(self.ldpc_type.create(&self.params))
        };
        (hdpc, ldpc)
    }

    fn decoding_config(&self) -> DecodingConfig {
        let mut config = DecodingConfig::default();
        //config.inac_strategy = InactivationStrategy::TrailRun;
        if self.params.k > 500 {
            config.subs_method = SubstitutionMethod::Original;
        }
        config.max_inactive_num = self.dynamic_inactivation_budget();
        config
    }
}

impl BlockSizePolicy for RaptorQSysCode {
    fn source_symbols(&self) -> usize {
        Self::source_symbols(self)
    }

    fn block_symbols(&self) -> usize {
        Self::block_symbols(self)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fountain_engine::types::DecodeStatus;

    #[test]
    fn test_raptorq_sys_rfc6330_creation() {
        let k = 50;
        let dmax = 30;
        let ldpc_type = LDPCType::ReversedLDPC;

        let code = RaptorQSysCode::new(k, dmax, ldpc_type);

        assert!(code.get_params().k >= k);
        assert!(code.get_params().h > 0);
        assert!(code.get_params().l > 0);
        assert_eq!(code.code_type(), CodeType::Systematic);
    }

    #[test]
    fn test_raptorq_sys_rfc6330_with_default_setting() {
        let k = 100;
        let code = RaptorQSysCode::new_with_default_setting(k);

        assert!(code.get_params().k >= k);
        assert!(code.get_params().h > 0);
        assert!(code.get_params().l > 0);
        assert_eq!(code.code_type(), CodeType::Systematic);
    }

    #[test]
    fn test_degree_set_function() {
        let k = 20;
        let code = RaptorQSysCode::new_with_default_setting(k);
        let mut degree_set_fn = code.create_degree_set_fn();

        let sources = degree_set_fn(0);
        assert!(!sources.is_empty());
    }

    #[test]
    fn padding_counts_match_rfc_table() {
        let code = RaptorQSysCode::new(11, 11, LDPCType::RQLDPC);
        assert_eq!(code.source_symbols(), 11);
        assert_eq!(code.block_symbols(), 12);
        assert_eq!(code.num_padding(), 1);
    }

    #[test]
    fn no_padding_when_k_equals_k_prime() {
        let code = RaptorQSysCode::new(10, 10, LDPCType::RQLDPC);
        assert_eq!(code.num_padding(), 0);
    }

    #[test]
    fn test_precode_creation() {
        let k = 25;
        let dmax = 15;
        let ldpc_type = LDPCType::ReversedLDPC;

        let code = RaptorQSysCode::new(k, dmax, ldpc_type);
        let (hdpc, ldpc) = code.create_precode();

        assert!(hdpc.is_some());
        assert!(ldpc.is_some());
    }

    #[test]
    fn test_flat_degree_set_boundary_matches_rfc_w() {
        let k = 36479;
        let code = RaptorQSysCode::new_with_default_setting(k);
        let params = code.get_params();
        let rq_params = params_table::get_params(k).unwrap();
        let w = params_table::find_w_for_k(k).unwrap();

        assert_eq!(params.num_active(), w);
        assert_eq!(params.num_inactive(), rq_params.total_l - w);
    }

    #[test]
    fn k149_ldpc_rows_match_rfc_6330_examples() {
        let rq_params = params_table::get_params(149).unwrap();
        let w = params_table::find_w_for_k(149).unwrap();
        let params = CodeParams::new(rq_params.k_prime, w - rq_params.l, rq_params.l, rq_params.h);
        let ldpc = RQLDPC::new(&params);

        let mut active_row0 = Vec::new();
        ldpc.for_each_active_in_row(0, &mut |c| active_row0.push(c));
        active_row0.sort_unstable();
        assert_eq!(
            active_row0,
            vec![
                0, 21, 22, 23, 42, 44, 46, 63, 66, 69, 84, 88, 92, 105, 110, 115, 126, 132, 138
            ]
        );

        let mut inactive_row0 = Vec::new();
        ldpc.for_each_inactive_in_row(0, &mut |c| inactive_row0.push(c));
        inactive_row0.sort_unstable();
        assert_eq!(inactive_row0, vec![0, 1]);

        let mut active_col0 = Vec::new();
        ldpc.for_each_active_in_column(0, &mut |r| active_col0.push(r));
        active_col0.sort_unstable();
        assert_eq!(active_col0, vec![0, 1, 2]);
    }

    #[test]
    fn k149_round_trips_with_scheme_rqldpc() {
        let k = 149;
        let symbol_size = 4;
        let config = RaptorQSysCode::new_with_default_setting(k);
        let params = config.get_params();
        let k_prime = params.k;

        let mut message_vectors = vec![vec![0u8; symbol_size]; k_prime];
        for (i, vector) in message_vectors.iter_mut().enumerate() {
            for (j, value) in vector.iter_mut().enumerate() {
                *value = ((i * j + i + j) % 256) as u8;
            }
        }

        let mut vec_data_operater = fountain_utility::VecDataOperater::new(symbol_size);
        for (i, vector) in message_vectors.iter().enumerate() {
            vec_data_operater.insert_vector(vector, i);
        }

        let mut encoder = config.new_encoder_with_operator(Box::new(vec_data_operater));
        for coded_id in 0..k_prime {
            encoder.encode_coded_vector(coded_id);
        }

        let mut decoder = config.new_decoder_with_operator(Box::new(
            fountain_utility::VecDataOperater::new(symbol_size),
        ));
        let mut decoded = false;
        for coded_id in 0..k_prime {
            let coded_vector = encoder.manager.get_coded_vector(coded_id);
            if decoder.add_coded_vector(coded_id, &coded_vector) == DecodeStatus::Decoded {
                decoded = true;
                break;
            }
        }

        assert!(decoded);
        for (i, expected) in message_vectors.iter().enumerate() {
            assert_eq!(decoder.manager.get_data_vector(i), *expected);
        }
    }
}
