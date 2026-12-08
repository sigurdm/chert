// SPDX-License-Identifier: MIT OR Apache-2.0
//! `chert` — Clean-room exact computer algebra kernel in Zig, built on `lump`.
//!
//! ## Submodules (Layer 0 — Ground Rings)
//! - `Integer`: compact 8-byte tagged arbitrary-precision integer (`i63` inline, spilling to `lump.Int`).
//! - `Rational`: canonical arbitrary-precision exact rational (`num / den`).
//! - `Modulus`: full-64-bit word-sized modular arithmetic using Möller–Granlund invariant reciprocals.
//! - `primes`: deterministic 64-bit Miller–Rabin primality and prime search utilities.

pub const version = "0.1.0";

pub const Integer = @import("Integer.zig").Integer;
pub const Rational = @import("Rational.zig").Rational;
pub const Modulus = @import("Modulus.zig").Modulus;
pub const primes = @import("primes.zig");
pub const polynomial = @import("polynomial/root.zig");
pub const multivariate = @import("multivariate/root.zig");
pub const matrix = @import("matrix/root.zig");
pub const wire = @import("wire.zig");

test {
    _ = @import("tests.zig");
    _ = @import("polynomial/tests.zig");
    _ = @import("multivariate/tests.zig");
    _ = @import("matrix/tests.zig");
    _ = @import("wire.zig");
}
