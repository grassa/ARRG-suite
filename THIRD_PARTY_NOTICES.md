# Third-Party Notices and Upstream Licenses

Original portions of `arrg-suite` are governed by the [LICENSE](LICENSE) file
(free for non-commercial use with attribution; commercial licenses available
via Semivara LLC, St. Augustine, FL — `c.j.grassa@gmail.com`).

Third-party components vendored in this repository or linked at build time
retain their own respective permissive licenses as summarized below.

---

## 1. Vendored C99 Sources

- **`tskit` and `kastore`** (`code/arrg-suite/vendor/tskit-c/`)
  - Copyright (c) 2018–2019 Tskit Developers
  - License: **MIT License** (full text in `code/arrg-suite/vendor/tskit-c/LICENSE`)
  - Note: Used for tree sequence table serialization, sorting, indexing, and integrity validation.

---

## 2. Rust Workspace Dependency Audit

A `cargo metadata` audit of the `arrg-suite` workspace (`271` packages total)
confirmed **zero mandatory copyleft dependencies** (no GPL/AGPL/MPL/CDDL).
All Cargo crates are distributed under permissive licenses:

- `MIT`, `Apache-2.0`, `BSD-2-Clause`, `BSD-3-Clause`, `ISC`, `Zlib`,
  `BSL-1.0`, `CC0-1.0`, `0BSD`, `Unlicense`, `Unicode-3.0`,
  `CDLA-Permissive-2.0`, and standard `OR` combinations thereof.
- Dual/multi-licensed crates such as `r-efi` (`MIT OR Apache-2.0 OR LGPL-2.1-or-later`)
  are used exclusively under their permissive `MIT` / `Apache-2.0` options.

Key direct crates include `anyhow`, `arrow`, `bitvec`, `bytemuck`, `cc`,
`clap`, `crossbeam-channel`, `flate2`, `indexmap`, `md-5`, `memmap2`,
`noodles`, `parking_lot`, `parquet`, `rand`, `rand_chacha`, `rand_distr`,
`rayon`, `rusqlite` (bundled SQLite — public domain), `serde`, `serde_json`,
`sha2`, `smallvec`, `tempfile`, `thiserror`, `ureq` (with pure-Rust `rustls`),
`xxhash-rust`, and `zstd`.

---

## 3. Protocol / Format Compatibility & Optional External Tools

- **Kraken 2 `.k2d` Binary Format** (`crates/arrg-prep/src/kraken.rs`):
  Format compatibility implemented from the MIT-licensed `DerrickWood/kraken2`
  specification (`opts.k2d`, `taxo.k2d`, `hash.k2d`). No Kraken 2 source code
  is redistributed in this repository.
- **Optional Runtime CLI Tools** (invoked via subprocess only if installed by
  the user; not linked or redistributed):
  - `minimap2` (MIT License)
  - `ggcat` (MIT License)
  - `fasterq-dump` / `sra-tools` (NCBI Public Domain)
