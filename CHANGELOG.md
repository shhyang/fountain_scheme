# Changelog

All notable changes to the published `fountain_scheme` crate are documented here.

## [2.3.0] - 2026-11-29

### Added

- **Owns** `padding_codec` and `encoding_plan` (`BlockSizePolicy`, `PaddedEncoder`,
  `PaddedDecoder`, `WithSourceK`, `EncodingPlan`, `install_systematic_operator_padding`).
- Depends on `fountain_operators` **2.3.0** for golden `VecDataOperater` in validation.

### Changed

- Depends on `fountain_engine` **2.3.0** (not utility at runtime).
- No `fountain_utility` dependency for this release (avoids a crates.io cycle with
  utility 2.3 → scheme 2.3). HDPC-LT harness kept under `dev_examples/` until
  utility 2.3.0 is published.
- RFC RaptorQ / Raptor-10 padded aliases use local padding types.
- `RaptorQRealSymbolSession` removed from this crate; use
  `fountain_utility::PaddedRealSymbolSession` for bench sessions.

## [2.2.2] - 2026-11-28

### Changed

- Depends on `fountain_engine` **2.2.1** and `fountain_utility` **2.2.1** via crates.io
  (no git dependency).

## [2.2.1] - 2026-11-28

### Changed

- Depends on `fountain_engine` **2.2.0** and `fountain_utility` **2.2.0**.
- RFC RaptorQ (`rfc::rq`) and Raptor-10 (`rfc::r10`) retained.

## [2.1.0] - 2026-10-31

### Added

- RFC 5053 Raptor-10 support under `rfc::r10`, including parameter generation, degree/triple generation, binary HDPC/LDPC precoding, and padded systematic codec aliases.
- RFC 6330 RaptorQ support under `rfc::rq`, including the standard parameter table, deterministic tuple/degree-set generation, GF(256) HDPC/LDPC precoding, and padded systematic codec aliases.
- MIT `NOTICE` and package `include` controls so the notice ships with the crate.

### Changed

- **`fountain_engine` dependency** bumped to **2.1.0**.
- **`fountain_utility` dependency** bumped to **2.1.0**.
- HDPC data operations use engine 2.1's contiguous `Range<usize>` data-ID spans.
- `CodeScheme::create_degree_set_fn` implementations return the engine 2.1 `Vec<usize>` callback form.
- RFC 6330 HDPC adapts its two-row delta-column callback to the published precode API's `Vec<usize>` signature.

## [2.0.0] - 2026-07-17

### Changed

- **`fountain_engine` dependency** bumped to **2.0.0** (SystemSolver-based engine).
- **`fountain_utility` dependency** bumped to **2.0.0**.
- **HDPC precodes:** `mul_data` paths use `add_one_to_vector` / `broadcast_add_owned`; validation uses `ensure_zero_one`.
- **Binary HDPC:** adds `mul_binary_packed` for the engine v2 packed GF(2) inactive path (in addition to dense `mul_binary`).

## [1.3.0] - 2026-06-08

### Changed

- **`fountain_engine` dependency** bumped to **1.3.1** (native padding: `new_with_num_source`, `DataManager::set_num_source`, `Solver::install_padding`).
- **`fountain_utility` dependency** bumped to **1.3.0** (`padding_codec` wrappers for scheme-agnostic padding).
- Integration tests and examples updated for `Encoder` / `Decoder` APIs that take `&CodeScheme` references.
- **RaptorQ HDPC** (`precodes/hdpc.rs`): `mul_binary` uses row-buffered `rq_mul_binary_from_rows` for fewer allocations during inactivation GE.
- Scheme sources synced from monorepo (`degree_sets`, `parameters`, `validation`, LT/LDPC/HDPC scheme types).

### Notes

- Published against the then-current `fountain_engine` 1.x surface; binary HDPC used dense `mul_binary` only.
