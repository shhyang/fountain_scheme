# fountain_scheme

Configurable fountain code schemes built on `fountain_engine` **2.3**.

**RQ / R10:** use `fountain_scheme::rfc::rq` and `fountain_scheme::rfc::r10`.

## What's new in 2.3.0

- Owns `PaddedEncoder` / `PaddedDecoder` / `BlockSizePolicy` / `EncodingPlan`
- Depends on `fountain_engine` **2.3.0** and `fountain_operators` **2.3.0**
- No runtime dependency on `fountain_utility`

## Included Schemes

- **LT Code**, **LDPC-LT**, **HDPC-LT**, **Systematic** variants
- **RFC Raptor Codecs**: Raptor-10 and RaptorQ under `fountain_scheme::rfc`

## Quick Start

```rust
use fountain_scheme::rfc::rq::{RaptorQEncoder, RaptorQSysCode};
use fountain_scheme::{BlockSizePolicy, PaddedEncoder};

let scheme = RaptorQSysCode::new_with_default_setting(11);
assert!(scheme.block_symbols() >= scheme.source_symbols());
let _enc = scheme.padded_encoder();
```

## Dependency

```toml
[dependencies]
fountain_scheme = "2.3.0"
fountain_engine = "2.3.0"
fountain_operators = "2.3.0" # SlabDataOperator / VecDataOperater
```

## License

MIT License. See [LICENSE-MIT](LICENSE-MIT) and [NOTICE](NOTICE).

Copyright (c) 2025, 2026 Shenghao Yang. All rights reserved.
