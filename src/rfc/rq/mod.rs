// Copyright (c) 2025 Shenghao Yang. All rights reserved.
// Licensed under the MIT License. See LICENSE-MIT for details.

//! RaptorQ (RFC 6330) parameters, LT generation, and systematic codec.

pub mod degree;
pub mod degree_set;
pub mod hdpc;
pub mod params_table;
pub mod rand;
pub mod scheme;
pub mod tuple;

pub use degree::degree_gen;
pub use degree_set::RFC6330DegreeSet;
pub use hdpc::{RFC6330_GF256_PRIMITIVE_POLYNOMIAL, rfc6330_hdpc};
pub use params_table::*;
pub use rand::{rand, rand_mix};
pub use scheme::{LDPCType, RaptorQSysCode};
pub use tuple::generate_tuple;

/// Re-export of [`crate::precodes::RQLDPC`] (RFC-aligned RaptorQ LDPC).
pub use crate::precodes::RQLDPC;

use fountain_utility::{PaddedDecoder, PaddedEncoder, PaddedRealSymbolSession};

/// Padding-aware RaptorQ encoder ([`fountain_utility::PaddedEncoder`]).
pub type RaptorQEncoder = PaddedEncoder<RaptorQSysCode>;

/// Padding-aware RaptorQ decoder ([`fountain_utility::PaddedDecoder`]).
pub type RaptorQDecoder = PaddedDecoder<RaptorQSysCode>;

/// [`RealSymbolSession`](fountain_utility::RealSymbolSession) for RFC 6330 padding.
#[allow(non_upper_case_globals)]
pub const RaptorQRealSymbolSession: PaddedRealSymbolSession = PaddedRealSymbolSession;

/// Legacy generator module paths retained for existing callers.
///
/// Module aliases (`degree_gen`, …) share names with value re-exports where the
/// original facade did; Rust keeps modules and functions in separate namespaces.
pub mod generators {
    pub use super::degree as degree_gen;
    pub use super::degree_set as rfc6330_degree_set;
    pub use super::rand as rand_num_gen;
    pub use super::tuple as tuple_gen;

    pub use super::degree::degree_gen;
    pub use super::degree_set::RFC6330DegreeSet;
    pub use super::hdpc::{RFC6330_GF256_PRIMITIVE_POLYNOMIAL, rfc6330_hdpc};
    pub use super::params_table::*;
    pub use super::rand::{rand, rand_mix};
    pub use super::scheme::{LDPCType, RaptorQSysCode};
    pub use super::tuple::generate_tuple;
    pub use super::{RQLDPC, RaptorQDecoder, RaptorQEncoder, RaptorQRealSymbolSession};
}

/// Legacy implementation module path retained for existing callers.
///
/// Prefer [`RaptorQSysCode`]. The type alias [`raptor_q_main`](scheme::raptor_q_main)
/// remains available as `rfc::rq::raptor_q_main::raptor_q_main`.
pub mod raptor_q_main {
    pub use super::scheme::*;
    pub use super::{RFC6330_GF256_PRIMITIVE_POLYNOMIAL, rfc6330_hdpc};
}
