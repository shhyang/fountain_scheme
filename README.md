# fountain_scheme

Configurable fountain code schemes built on `fountain_engine` **2.2**.

**RQ / R10:** use `fountain_scheme::rfc::rq` and `fountain_scheme::rfc::r10`.

## What's new in 2.2.1

- Depends on `fountain_engine` **2.2.0** and `fountain_utility` **2.2.0**
- RFC RaptorQ and Raptor-10 codecs retained

## Included Schemes

- **LT Code**: Pure Luby Transform codes with ideal soliton and robust soliton degree distributions.
- **LDPC-LT Code**: LT codes with LDPC precode for improved decoding performance.
- **HDPC-LT Code**: LT codes with HDPC (High-Density Parity Check) precode.
- **Systematic Codes**: Systematic variants of LDPC-LT and HDPC codes, where source symbols appear unmodified in the output.
- **RFC Raptor Codecs**: RFC 5053 Raptor-10 and RFC 6330 RaptorQ parameters, deterministic degree sets, precodes, and systematic codecs under `fountain_scheme::rfc`.

## Quick Start

Use the code scheme types (each implements `fountain_engine::traits::CodeScheme`). Pass any of them to `fountain_engine::Encoder` and `fountain_engine::Decoder`.

```rust
use fountain_scheme::validation::pseudo_rand::XorShift64;
use fountain_scheme::{BinaryHDPCLTCode, HDPCLTCode, LDPCLTCode, RandomLTCode};

let k = 100usize;
let rng = XorShift64::new(1);

let _lt = RandomLTCode::new_from_robust_soliton(k, rng.clone());
let _ldpc_lt = LDPCLTCode::new_with_ideal_soliton(k, rng.clone());
let _hdpc_lt = HDPCLTCode::new_with_ideal_soliton(k, rng.clone());
let mut sys = HDPCLTCode::new_with_ideal_soliton(k, rng.clone());
sys.as_systematic();
let _binary_hdpc = BinaryHDPCLTCode::new_with_ideal_soliton(k, rng);

let _raptor10 = fountain_scheme::rfc::r10::Raptor10SysCode::new_with_default_setting(k);
let _raptorq = fountain_scheme::rfc::rq::RaptorQSysCode::new_with_default_setting(k);
```

## Dependency

Requires **`fountain_engine` 2.2.0** and **`fountain_utility` 2.2.0** (GitHub tags until crates.io catches up):

```toml
[dependencies]
fountain_scheme = { git = "https://github.com/shhyang/fountain_scheme.git", tag = "v2.2.1" }
fountain_engine = { git = "https://github.com/shhyang/fountain_engine.git", tag = "v2.2.0" }
fountain_utility = { git = "https://github.com/shhyang/fountain_utility.git", tag = "v2.2.0" }
```

## License

MIT License. See [LICENSE-MIT](LICENSE-MIT) and [NOTICE](NOTICE).

Copyright (c) 2025, 2026 Shenghao Yang. All rights reserved.
