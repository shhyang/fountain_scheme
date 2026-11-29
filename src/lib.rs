// Copyright (c) 2025 Shenghao Yang. All rights reserved.
// Licensed under the MIT License. See LICENSE-MIT for details.

//! Fountain Code Implementation Library
//!
//! This library provides specific implementations of fountain codes and configurations.
//!
//! Prefer the code scheme types (`RandomLTCode`, `LDPCLTCode`, `HDPCLTCode`, `BinaryHDPCLTCode`).
//! Use [`CodeType::Systematic`](fountain_engine::types::CodeType::Systematic) via `as_systematic()` where provided.
//!
//! **2.3:** Padding wrappers ([`PaddedEncoder`], [`BlockSizePolicy`]) and [`EncodingPlan`]
//! live in this crate (not `fountain_utility`).

/// Systematic encoder/decoder for LT codes with HDPC precode.
pub mod binary_hdpc_lt_scheme;
/// Degree-set generation strategies and distributions.
pub mod degree_sets;
/// Encoder/decoder for LT codes with HDPC precode.
pub mod hdpc_lt_scheme;
/// Encoder/decoder for LT codes with LDPC precode.
pub mod ldpc_lt_scheme;
/// Pure LT code encoder/decoder (no precodes).
pub mod lt_scheme;
/// Internal integer math helpers shared by modules.
pub(crate) mod math_utils;
/// Parameter-generation strategies that derive `CodeParams` from `k`.
pub mod parameters;
/// LDPC and HDPC precode implementations.
pub mod precodes;
/// Standards-compliant Raptor-10 (RFC 5053) and RaptorQ (RFC 6330) codecs.
pub mod rfc;

pub mod types;

/// Cross-validation utilities for LDPC and HDPC implementations.
pub mod validation;

/// Padding-aware encoder/decoder wrappers and [`BlockSizePolicy`].
pub mod padding_codec;
/// Deferred systematic-precoding plan.
pub mod encoding_plan;

pub use binary_hdpc_lt_scheme::*;
pub use encoding_plan::EncodingPlan;
pub use hdpc_lt_scheme::*;
pub use ldpc_lt_scheme::*;
pub use lt_scheme::*;
pub use padding_codec::{
    BlockSizePolicy, PaddedDecoder, PaddedEncoder, WithSourceK,
    install_systematic_operator_padding,
};

pub use validation::*;
