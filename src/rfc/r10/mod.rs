// Copyright (c) 2025 Shenghao Yang. All rights reserved.
// Licensed under the MIT License. See LICENSE-MIT for details.

//! Raptor-10 (RFC 5053) parameters and LT encoding-symbol generation.

pub mod degree;
pub mod degree_set;
pub mod rand;
pub mod scheme;
pub mod triple;

pub use crate::parameters::r10::generate_r10_parameters;
pub use degree::{deg, deg_optimized};
pub use degree_set::RFC5053DegreeSet;
pub use rand::rand;
pub use scheme::Raptor10SysCode;
pub use triple::{generate_triple, generate_triple_with_params};

use fountain_utility::{PaddedDecoder, PaddedEncoder};

/// Padding-aware Raptor10 encoder ([`fountain_utility::PaddedEncoder`]).
pub type Raptor10Encoder = PaddedEncoder<Raptor10SysCode>;

/// Padding-aware Raptor10 decoder ([`fountain_utility::PaddedDecoder`]).
pub type Raptor10Decoder = PaddedDecoder<Raptor10SysCode>;

/// Legacy generator module path retained for existing callers.
pub mod generator {
    pub use super::degree as degree_generator;
    pub use super::degree_set as rfc5053_degree_set;
    pub use super::rand as random_generator;
    pub use super::triple as triple_generator;
    pub use super::*;
}
