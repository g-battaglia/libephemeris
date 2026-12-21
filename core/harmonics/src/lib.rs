// SPDX-License-Identifier: AGPL-3.0
//! Immutable DE441-H1 coefficients. No files are opened at run time.
//!
//! This data-only crate uses NAIF target IDs, not public `LibEphemeris` IDs.
//! Use the `analytical` feature of `libephemeris-core` to evaluate the model.

#![deny(missing_docs)]

/// Sun relative to the SSB, planets and EMB relative to the Sun, Moon relative to Earth.
pub static CHANNELS: [&[u8]; 11] = [
    include_bytes!("../data/10.bin"),
    include_bytes!("../data/1.bin"),
    include_bytes!("../data/2.bin"),
    include_bytes!("../data/3.bin"),
    include_bytes!("../data/4.bin"),
    include_bytes!("../data/5.bin"),
    include_bytes!("../data/6.bin"),
    include_bytes!("../data/7.bin"),
    include_bytes!("../data/8.bin"),
    include_bytes!("../data/9.bin"),
    include_bytes!("../data/301.bin"),
];
