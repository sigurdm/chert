// SPDX-License-Identifier: MIT OR Apache-2.0
//! Deterministic 64-bit primality testing and precomputed 60-bit CRT prime utilities.
//!
//! Used by multimodular polynomial GCD, resultant, Hensel lifting, NTT, and exact linear algebra.

const std = @import("std");

/// Deterministic 7-base witness set for all `u64` integers (Jim Sinclair, 2011).
const mr_bases_64 = [_]u64{
    2, 325, 9375, 28178, 450775, 9780504, 1795265022,
};

const small_primes = [_]u64{
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
};

/// Largest 128 primes strictly below `2^60` (providing 7,680 bits of zero-cost CRT moduli,
/// each `< 2^60` so up to 256 modular products accumulate in `u128` without overflow).
pub const crt_primes_60 = [128]u64{
    1152921504606846883, 1152921504606846869, 1152921504606846803, 1152921504606846797,
    1152921504606846719, 1152921504606846697, 1152921504606846607, 1152921504606846581,
    1152921504606846577, 1152921504606846523, 1152921504606846419, 1152921504606846397,
    1152921504606846347, 1152921504606846307, 1152921504606846281, 1152921504606846269,
    1152921504606846259, 1152921504606846251, 1152921504606846223, 1152921504606846199,
    1152921504606846179, 1152921504606846097, 1152921504606846043, 1152921504606845993,
    1152921504606845977, 1152921504606845849, 1152921504606845839, 1152921504606845789,
    1152921504606845777, 1152921504606845683, 1152921504606845657, 1152921504606845647,
    1152921504606845527, 1152921504606845503, 1152921504606845473, 1152921504606845471,
    1152921504606845399, 1152921504606845387, 1152921504606845321, 1152921504606845317,
    1152921504606845269, 1152921504606845213, 1152921504606845167, 1152921504606845161,
    1152921504606845147, 1152921504606845101, 1152921504606845027, 1152921504606844957,
    1152921504606844933, 1152921504606844913, 1152921504606844849, 1152921504606844829,
    1152921504606844811, 1152921504606844787, 1152921504606844741, 1152921504606844717,
    1152921504606844691, 1152921504606844591, 1152921504606844519, 1152921504606844513,
    1152921504606844447, 1152921504606844417, 1152921504606844411, 1152921504606844289,
    1152921504606844279, 1152921504606844267, 1152921504606844243, 1152921504606844177,
    1152921504606844127, 1152921504606843871, 1152921504606843863, 1152921504606843779,
    1152921504606843733, 1152921504606843731, 1152921504606843707, 1152921504606843703,
    1152921504606843607, 1152921504606843547, 1152921504606843527, 1152921504606843493,
    1152921504606843479, 1152921504606843431, 1152921504606843421, 1152921504606843371,
    1152921504606843353, 1152921504606843347, 1152921504606843341, 1152921504606843313,
    1152921504606843299, 1152921504606843259, 1152921504606843233, 1152921504606843227,
    1152921504606843221, 1152921504606843199, 1152921504606843173, 1152921504606843163,
    1152921504606843107, 1152921504606843073, 1152921504606843031, 1152921504606842989,
    1152921504606842951, 1152921504606842911, 1152921504606842909, 1152921504606842833,
    1152921504606842809, 1152921504606842791, 1152921504606842753, 1152921504606842731,
    1152921504606842669, 1152921504606842651, 1152921504606842569, 1152921504606842527,
    1152921504606842513, 1152921504606842491, 1152921504606842381, 1152921504606842357,
    1152921504606842351, 1152921504606842293, 1152921504606842281, 1152921504606842141,
    1152921504606842123, 1152921504606842111, 1152921504606842083, 1152921504606842051,
    1152921504606842011, 1152921504606841993, 1152921504606841969, 1152921504606841939,
};

/// Descending iterator over 60-bit CRT primes (`< 2^60`), serving the first 128 primes
/// from `.rodata` in O(1) before falling back to `prevPrimeU64`.
pub const CrtPrimeIter = struct {
    idx: usize = 0,
    last: u64 = crt_primes_60[crt_primes_60.len - 1],

    pub fn next(self: *CrtPrimeIter) u64 {
        if (self.idx < crt_primes_60.len) {
            const p = crt_primes_60[self.idx];
            self.idx += 1;
            return p;
        }
        self.last = prevPrimeU64(self.last).?;
        return self.last;
    }
};

inline fn montMul(a: u64, b: u64, n: u64, neg_inv: u64) u64 {
    const t: u128 = @as(u128, a) * @as(u128, b);
    const m: u64 = @as(u64, @truncate(t)) *% neg_inv;
    const mn: u128 = @as(u128, m) * @as(u128, n);
    const ov = @addWithOverflow(t, mn);
    var res: u64 = @truncate(ov[0] >> 64);
    if (ov[1] != 0 or res >= n) res -%= n;
    return res;
}

inline fn montPow(base_m: u64, exp: u64, one_m: u64, n: u64, neg_inv: u64) u64 {
    var result: u64 = one_m;
    var b: u64 = base_m;
    var e: u64 = exp;
    while (e > 0) : (e >>= 1) {
        if ((e & 1) != 0) result = montMul(result, b, n, neg_inv);
        if (e > 1) b = montMul(b, b, n, neg_inv);
    }
    return result;
}

/// Exact deterministic primality test for any 64-bit unsigned integer `n`.
pub fn isPrimeU64(n: u64) bool {
    if (n < 2) return false;
    inline for (small_primes) |p| {
        if (n == p) return true;
        if (n % p == 0) return false;
    }
    if (n < 59 * 59) return true;

    // 64-bit Montgomery context for odd n >= 59*59.
    var inv: u64 = n;
    inv *%= 2 -% n *% inv;
    inv *%= 2 -% n *% inv;
    inv *%= 2 -% n *% inv;
    inv *%= 2 -% n *% inv;
    inv *%= 2 -% n *% inv;
    const neg_inv: u64 = 0 -% inv;

    const one_m: u64 = (0 -% n) % n; // 2^64 mod n
    const neg_one_m: u64 = n - one_m;
    const r2: u64 = @intCast((@as(u128, one_m) << 64) % @as(u128, n));

    const d_full = n - 1;
    const s: u6 = @intCast(@ctz(d_full));
    const d: u64 = d_full >> s;

    inline for (mr_bases_64) |base| {
        const a: u64 = if (base < n) base else base % n;
        if (a != 0) {
            const a_m = if (base == 2) blk: {
                const two_m = one_m +% one_m;
                break :blk if (two_m >= n or two_m < one_m) two_m -% n else two_m;
            } else montMul(a, r2, n, neg_inv);

            var x = montPow(a_m, d, one_m, n, neg_inv);
            if (x != one_m and x != neg_one_m) {
                var composite = true;
                var r: u6 = 1;
                while (r < s) : (r += 1) {
                    x = montMul(x, x, n, neg_inv);
                    if (x == neg_one_m) {
                        composite = false;
                        break;
                    }
                    if (x == one_m) return false;
                }
                if (composite) return false;
            }
        }
    }
    return true;
}

/// Return the smallest prime strictly greater than `n`, or `null` if none fits in `u64`
/// (largest 64-bit prime is `2^64 - 59 = 18446744073709551557`).
pub fn nextPrimeU64(n: u64) ?u64 {
    if (n < 2) return 2;
    if (n == 2) return 3;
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
