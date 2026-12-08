// SPDX-License-Identifier: MIT OR Apache-2.0
//! Full-64-bit word-sized modular arithmetic (`Z / mZ` and prime fields `GF(p)`).
//!
//! Uses Möller & Granlund (2011) normalized 2-by-1 invariant reciprocal reduction,
//! supporting every `u64` modulus `m >= 1` (including 63-bit and 64-bit primes)
//! without heap allocation.

const std = @import("std");
const Integer = @import("Integer.zig").Integer;

/// Precomputed modular context for arithmetic modulo `m` (`1 <= m <= maxInt(u64)`).
pub const Modulus = struct {
    /// Modulus `m >= 1`.
    m: u64,
    /// Leading-zero shift count normalizing `m` (`m_norm = m << norm >= 2^63`, `0` when `m == 1`).
    norm: u6,
    /// Normalized modulus `m << norm` (`0` when `m == 1`).
    m_norm: u64,
    /// Möller–Granlund invariant reciprocal `floor((2^128 - 1) / m_norm) - 2^64`.
    inv_norm: u64,

    pub const InitError = error{ZeroModulus};
    pub const InvertError = error{NotInvertible};

    /// Construct a modular context for `modulus >= 1`. Returns `error.ZeroModulus` if `modulus == 0`.
    pub fn init(modulus: u64) InitError!Modulus {
        if (modulus == 0) return error.ZeroModulus;
        if (modulus == 1) {
            return .{
                .m = 1,
                .norm = 0,
                .m_norm = 0,
                .inv_norm = 0,
            };
        }
        const norm: u6 = @intCast(@clz(modulus));
        const d: u64 = modulus << norm;
        // Exact floor((2^128 - 1) / d) - 2^64 = (((~d) << 64) | maxInt(u64)) / d.
        const num: u128 = (@as(u128, ~d) << 64) | std.math.maxInt(u64);
        const inv_norm: u64 = @intCast(num / @as(u128, d));
        return .{
            .m = modulus,
            .norm = norm,
            .m_norm = d,
            .inv_norm = inv_norm,
        };
    }

    /// Möller–Granlund Algorithm 4: exact remainder of `(hi * 2^64 + lo) mod d`
    /// given `d = self.m_norm >= 2^63` and `hi < d`.
    inline fn rem2By1Norm(d: u64, v: u64, hi: u64, lo: u64) u64 {
        std.debug.assert(hi < d);
        const q: u128 = @as(u128, v) * @as(u128, hi) + ((@as(u128, hi) << 64) | @as(u128, lo));
        const q1: u64 = @as(u64, @truncate(q >> 64)) +% 1;
        const q0: u64 = @truncate(q);
        var r: u64 = lo -% (q1 *% d);
        if (r > q0) {
            r +%= d;
        }
        if (r >= d) {
            r -= d;
        }
        return r;
    }

    /// Reduce an arbitrary `u64` into `[0, m - 1]`.
    pub inline fn reduceU64(self: Modulus, a: u64) u64 {
        if (self.m == 1) return 0;
        if (a < self.m) return a;
        if (self.norm == 0) {
            // m >= 2^63 so a < 2*m.
            return a - self.m;
        }
        const hi: u64 = a >> @intCast(64 - @as(u7, self.norm));
        const lo: u64 = a << self.norm;
        return rem2By1Norm(self.m_norm, self.inv_norm, hi, lo) >> self.norm;
    }

    /// Reduce an arbitrary `u128` into `[0, m - 1]`.
    pub inline fn reduceU128(self: Modulus, a: u128) u64 {
        if (self.m == 1) return 0;
        const hi: u64 = @truncate(a >> 64);
        const lo: u64 = @truncate(a);
        if (hi == 0) return self.reduceU64(lo);
        if (self.norm == 0) {
            const hi_red = if (hi >= self.m_norm) hi - self.m_norm else hi;
            return rem2By1Norm(self.m_norm, self.inv_norm, hi_red, lo);
        }
        const inv_shift: u6 = @intCast(64 - @as(u7, self.norm));
        // Shift 128-bit value left by `norm` into three 64-bit limbs (t2, t1, t0) with t2 < 2^norm <= m_norm.
        const t2: u64 = hi >> inv_shift;
        const t1: u64 = (hi << self.norm) | (lo >> inv_shift);
        const t0: u64 = lo << self.norm;
        const r1: u64 = if (t2 == 0 and t1 < self.m_norm)
            t1
        else
            rem2By1Norm(self.m_norm, self.inv_norm, t2, t1);
        return rem2By1Norm(self.m_norm, self.inv_norm, r1, t0) >> self.norm;
    }

    /// Reduce a signed `i64` into canonical residue `[0, m - 1]`.
    pub inline fn fromI64(self: Modulus, a: i64) u64 {
        if (self.m == 1) return 0;
        if (a >= 0) return self.reduceU64(@intCast(a));
        const mag: u64 = @abs(a);
        const r = self.reduceU64(mag);
        return if (r == 0) 0 else self.m - r;
    }

    /// Reduce a `chert.Integer` into canonical residue `[0, m - 1]` without heap allocation.
    pub fn fromInteger(self: Modulus, a: *const Integer) u64 {
        if (self.m == 1) return 0;
        if (a.isSmall()) return self.fromI64(a.smallVal());
        return a.modU64(self.m) catch unreachable;
    }

    /// Canonical addition `(a + b) mod m` for canonical `a, b < m`.
    pub inline fn add(self: Modulus, a: u64, b: u64) u64 {
        std.debug.assert(a < self.m and b < self.m);
        const rem = self.m - b;
        return if (a >= rem) a - rem else a + b;
    }

    /// Canonical subtraction `(a - b) mod m` for canonical `a, b < m`.
    pub inline fn sub(self: Modulus, a: u64, b: u64) u64 {
        std.debug.assert(a < self.m and b < self.m);
        return if (a >= b) a - b else (self.m - b) + a;
    }

    /// Canonical negation `(-a) mod m` for canonical `a < m`.
    pub inline fn neg(self: Modulus, a: u64) u64 {
        std.debug.assert(a < self.m);
        return if (a == 0) 0 else self.m - a;
    }

    /// Shoup precomputed multiplier for a fixed scalar `b < m` (exact for `m < 2^63`).
    pub const Precon = struct {
        b: u64,
        /// `floor((b * 2^64) / m)` when `m < 2^63`; unused when `m >= 2^63`.
        b_precon: u64,
    };

    /// Precompute a Shoup multiplier for repeated modular multiplication by `b < m`.
    pub inline fn initPrecon(self: Modulus, b: u64) Precon {
        std.debug.assert(b < self.m);
        if (self.m <= 1 or self.m >= (@as(u64, 1) << 63)) {
            return .{ .b = b, .b_precon = 0 };
        }
        // Exact floor((b * 2^64) / m) == floor((b_norm * 2^64) / m_norm) with 0 divisions.
        // Proof: inv_norm + 2^64 = floor((2^128 - 1) / m_norm) gives q in {q_true - 1, q_true}.
        const b_norm: u64 = b << self.norm;
        const q_approx: u128 = @as(u128, self.inv_norm) * @as(u128, b_norm) + (@as(u128, b_norm) << 64);
        var q: u64 = @truncate(q_approx >> 64);
        const r_exact: u128 = (@as(u128, b_norm) << 64) - @as(u128, q) * @as(u128, self.m_norm);
        if (r_exact >= self.m_norm) q += 1;
        return .{ .b = b, .b_precon = q };
    }

    /// Fast `(a * p.b) mod m` using Shoup precomputation (canonical in `[0, m)`).
    pub inline fn mulPrecon(self: Modulus, a: u64, p: Precon) u64 {
        if (self.m >= (@as(u64, 1) << 63)) return self.mul(a, p.b);
        if (self.m == 1) return 0;
        const q: u64 = @truncate((@as(u128, a) * @as(u128, p.b_precon)) >> 64);
        var r: u64 = (a *% p.b) -% (q *% self.m);
        if (r >= self.m) r -= self.m;
        return r;
    }

    /// Fast `(a * p.b) mod m` returning lazy residue in `[0, 2*m)` (requires `m < 2^63`).
    pub inline fn mulPreconLazy(self: Modulus, a: u64, p: Precon) u64 {
        std.debug.assert(self.m < (@as(u64, 1) << 63));
        const q: u64 = @truncate((@as(u128, a) * @as(u128, p.b_precon)) >> 64);
        return (a *% p.b) -% (q *% self.m);
    }

    /// Canonical multiplication `(a * b) mod m` for canonical `a, b < m`.
    pub inline fn mul(self: Modulus, a: u64, b: u64) u64 {
        std.debug.assert(a < self.m and b < self.m);
        if (self.m == 1) return 0;
        const prod: u128 = @as(u128, a) * @as(u128, b);
        if (self.norm == 0) {
            const hi: u64 = @truncate(prod >> 64);
            const lo: u64 = @truncate(prod);
            // Since a < m and b < m, prod < m^2 < m * 2^64, so hi < m = m_norm!
            return rem2By1Norm(self.m_norm, self.inv_norm, hi, lo);
        }
        // Shift prod left by `norm`: prod * 2^norm < m^2 * 2^norm = m_norm * m < m_norm * 2^64,
        // so high word is strictly < m_norm in a single 2-by-1 step!
        const shifted: u128 = prod << self.norm;
        const hi: u64 = @truncate(shifted >> 64);
        const lo: u64 = @truncate(shifted);
        return rem2By1Norm(self.m_norm, self.inv_norm, hi, lo) >> self.norm;
    }

    /// Fused multiply-add `(acc + a * b) mod m` for canonical `acc, a, b < m`.
    pub inline fn addMul(self: Modulus, acc: u64, a: u64, b: u64) u64 {
        std.debug.assert(acc < self.m and a < self.m and b < self.m);
        if (self.m == 1) return 0;
        const sum: u128 = @as(u128, a) * @as(u128, b) + @as(u128, acc);
        if (self.norm == 0) {
            const hi: u64 = @truncate(sum >> 64);
            const lo: u64 = @truncate(sum);
            // a*b + acc <= (m-1)^2 + (m-1) = m*(m-1) < m * 2^64, so hi < m = m_norm.
            return rem2By1Norm(self.m_norm, self.inv_norm, hi, lo);
        }
        const shifted: u128 = sum << self.norm;
        const hi: u64 = @truncate(shifted >> 64);
        const lo: u64 = @truncate(shifted);
        return rem2By1Norm(self.m_norm, self.inv_norm, hi, lo) >> self.norm;
    }

    /// Binary exponentiation `base^exp mod m` (`0^0 = 1 mod m`).
    pub fn pow(self: Modulus, base: u64, exp: u64) u64 {
        std.debug.assert(base < self.m);
        if (self.m == 1) return 0;
        var result: u64 = 1;
        var b: u64 = base;
        var e: u64 = exp;
        while (e > 0) : (e >>= 1) {
            if ((e & 1) != 0) {
                result = self.mul(result, b);
            }
            if (e > 1) {
                b = self.mul(b, b);
            }
        }
        return result;
    }

    /// Multiplicative inverse `a^-1 mod m` via extended Euclidean algorithm.
    /// Returns `error.NotInvertible` iff `gcd(a, m) != 1` (or `m == 1` with `a == 0` -> returns `0`? No,
    /// in `Z/1Z`, `0 * 0 = 0 = 1`, so `inv(0) = 0`; for `m >= 2`, `0` is never invertible).
    pub fn inv(self: Modulus, a: u64) InvertError!u64 {
        std.debug.assert(a < self.m);
        if (self.m == 1) return 0;
        if (a == 0) return error.NotInvertible;
        if (a == 1) return 1;

        var old_r: u64 = self.m;
        var r: u64 = a;
        var old_t: u64 = 0;
        var t: u64 = 1;
        var neg_t: bool = false; // tracks sign of `t` (old_t has opposite sign)

        while (r != 0) {
            const q = old_r / r;
            const new_r = old_r - q * r;
            old_r = r;
            r = new_r;

            // Since old_t and t have opposite signs at every step, |old_t - q*t| = |old_t| + q*|t| <= m.
            const new_t = old_t + q * t;
            old_t = t;
            t = new_t;
            neg_t = !neg_t;
        }
        if (old_r != 1) return error.NotInvertible;
        // Loop ended when r == 0; old_t holds the Bezout coefficient magnitude, with sign `!neg_t`?
        // Trace: before step 1, old_r=m (coeff 0), r=a (coeff +1, neg_t=false).
        // After k steps, r gets sign `neg_t` (flipped each step), so old_r has sign `!neg_t`?
        // Check a=3, m=7:
        // start: old_r=7, r=3, old_t=0, t=1, neg_t=false (t=+1)
        // iter 1: q=2, new_r=1, old_r=3, r=1, new_t=0+2*1=2, old_t=1, t=2, neg_t=true (t=-2 => 3*(-2) = -6 ≡ 1 mod 7!)
        // iter 2: q=3, new_r=0, old_r=1, r=0, new_t=1+3*2=7, old_t=2, t=7, neg_t=false -> old_t had sign `!neg_t == true` (negative)!
        // So old_t = -2 ≡ 5 mod 7 (3*5 = 15 ≡ 1 mod 7)!
        const old_neg = !neg_t;
        if (old_t == 0) return 0;
        return if (old_neg) self.m - old_t else old_t;
    }

    /// Canonical modular division `(a / b) mod m = a * b^-1 mod m`.
    pub fn div(self: Modulus, a: u64, b: u64) InvertError!u64 {
        std.debug.assert(a < self.m and b < self.m);
        const b_inv = try self.inv(b);
        return self.mul(a, b_inv);
    }
};
