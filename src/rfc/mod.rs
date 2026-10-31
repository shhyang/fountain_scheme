// Copyright (c) 2025 Shenghao Yang. All rights reserved.
// Licensed under the MIT License. See LICENSE-MIT for details.

//! Standards-compliant Raptor codecs.
//!
//! This namespace contains the RFC 5053 Raptor-10 and RFC 6330 RaptorQ
//! implementations. These are distinct from the configurable research schemes
//! elsewhere in this crate.

/// RFC 5053 Raptor-10 codec.
pub mod r10;
/// RFC 6330 RaptorQ codec.
pub mod rq;
