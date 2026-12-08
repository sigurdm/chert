// SPDX-License-Identifier: MIT OR Apache-2.0
//! Dense univariate polynomial rings (`chert.polynomial`).
//!
//! - `Modular`: `Z/mZ[x]` and `GF(p)[x]` (Karatsuba mul, Euclidean div/gcd/xgcd, Cantor–Zassenhaus factoring)
//! - `Integer`: `Z[x]` (Karatsuba mul, modular GCD, subresultant resultant/discriminant, Hensel + Zassenhaus factoring)
//! - `Rational`: `Q[x]` (shared denominator, Euclidean div/gcd/xgcd, power series, orthogonal polynomials)

pub const Modular = @import("Modular.zig").Modular;
pub const Integer = @import("Integer.zig").Integer;
pub const Rational = @import("Rational.zig").Rational;
pub const roots = @import("roots.zig");
pub const rational_function = @import("rational_function.zig");
