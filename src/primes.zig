// SPDX-License-Identifier: MIT OR Apache-2.0
//! Deterministic 64-bit primality testing and small-prime utilities.
//!
//! Used by multimodular polynomial GCD, Hensel lifting, NTT, and exact linear algebra.

const std = @import("std");
const Modulus = @import("Modulus.zig").Modulus;

/// Deterministic 7-base witness set for all `u64` integers (Jim Sinclair, 2011).
const mr_bases_64 = [_]u64{
    2, 325, 9375, 28178, 450775, 9780504, 1795265022,
};

const small_primes = [_]u64{
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
};

/// Exact deterministic primality test for any 64-bit unsigned integer `n`.
pub fn isPrimeU64(n: u64) bool {
    if (n < 2) return false;
    inline for (small_primes) |p| {
        if (n == p) return true;
        if (n % p == 0) return false;
    }
    if (n < 59 * 59) return true;

    const ctx = Modulus.init(n) catch unreachable;
    const d_full = n - 1;
    const s: u6 = @intCast(@ctz(d_full));
    const d: u64 = d_full >> s;

    for (mr_bases_64) |base| {
        const a = ctx.reduceU64(base);
        if (a == 0) continue;
        var x = ctx.pow(a, d);
        if (x == 1 or x == d_full) continue;

        var composite = true;
        var r: u6 = 1;
        while (r < s) : (r += 1) {
            x = ctx.mul(x, x);
            if (x == d_full) {
                composite = false;
                break;
            }
            if (x == 1) return false;
        }
        if (composite) return false;
    }
    return true;
}

/// Return the smallest prime strictly greater than `n`, or `null` if none fits in `u64`
/// (largest 64-bit prime is `2^64 - 59 = 18446744073709551557`).
pub fn nextPrimeU64(n: u64) ?u64 {
    if (n < 2) return 2;
    if (n == 2) return 3;
    // Start at the smallest odd integer strictly greater than `n`.
    var cand: u64 = if ((n & 1) == 0) n + 1 else (std.math.add(u64, n, 2) catch return null);
    while (true) {
        if (isPrimeU64(cand)) return cand;
        cand = std.math.add(u64, cand, 2) catch return null;
    }
}

/// Return the largest prime strictly less than `n`, or `null` if `n <= 2`.
pub fn prevPrimeU64(n: u64) ?u64 {
    if (n <= 2) return null;
    if (n == 3) return 2;
    var cand: u64 = if ((n & 1) == 0) n - 1 else n - 2;
    while (cand >= 3) {
        if (isPrimeU64(cand)) return cand;
        cand -= 2;
    }
    return 2;
}

/// Return the smallest prime `p >= min_val` satisfying `p ≡ 1 (mod 2^log2_order)`
/// (useful for radix-2 NTT polynomial multiplication), or `null` if none fits in `u64`.
pub fn nttFriendlyPrime(min_val: u64, log2_order: u6) ?u64 {
    if (log2_order == 0) {
        if (isPrimeU64(min_val)) return min_val;
        return nextPrimeU64(min_val);
    }
    const step: u64 = @as(u64, 1) << log2_order;
    // Smallest k >= 1 such that k * step + 1 >= min_val.
    var cand: u64 = if (min_val <= step + 1)
        step + 1
    else blk: {
        const rem = (min_val - 1) % step;
        if (rem == 0) break :blk min_val;
        break :blk std.math.add(u64, min_val, step - rem) catch return null;
    };
    while (true) {
        if (isPrimeU64(cand)) return cand;
        cand = std.math.add(u64, cand, step) catch return null;
    }
}
