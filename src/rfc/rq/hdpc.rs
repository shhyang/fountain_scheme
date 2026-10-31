// Copyright (c) 2025 Shenghao Yang. All rights reserved.
// Licensed under the MIT License. See LICENSE-MIT for details.

//! RFC 6330 HDPC field and delta-column wrapper.

use super::rand::rand;
use crate::precodes::rq_hdpc;
use fountain_engine::traits::HDPC;

/// RFC 6330 octet field: GF(256) with primitive polynomial `0x11D`.
pub const RFC6330_GF256_PRIMITIVE_POLYNOMIAL: u16 = 0x11D;

/// RFC 6330 HDPC (§5.3.3.4): delta-column rows from the RFC `Rand` function.
#[must_use]
pub fn rfc6330_hdpc(h: usize) -> Box<dyn HDPC> {
    let delta_column_fn = Box::new(move |j: usize| {
        let r1 = rand((j + 1) as u32, 6, h as u32) as usize;
        let r2 = (r1 + rand((j + 1) as u32, 7, (h - 1) as u32) as usize + 1) % h;
        vec![r1, r2]
    });
    rq_hdpc(delta_column_fn)
}
