// SPDX-License-Identifier: MIT OR Apache-2.0
//! Dense univariate polynomials over `Z / mZ` and prime fields `GF(p)` (`chert.polynomial.Modular`).
//!
//! ## Invariants
//! - Coefficients are stored little-endian (`coeffs[i]` is the coefficient of `x^i`).
//! - Every coefficient satisfies `0 <= coeffs[i] < mod.m`.
//! - Leading coefficient is non-zero (`coeffs.len == 0` iff the polynomial is zero).
//! - Value-returning primary API with explicit `std.mem.Allocator` and full OOM safety.

const std = @import("std");
const lump = @import("lump");
const Allocator = std.mem.Allocator;
const Modulus = @import("../Modulus.zig").Modulus;
const Integer = @import("../Integer.zig").Integer;
const primes = @import("../primes.zig");

const karatsuba_threshold: usize = 24;
const kronecker_threshold: usize = 48;

/// Dense univariate polynomial over `Z / mZ` (`chert.polynomial.Modular`).
pub const Modular = struct {
    mod: Modulus,
    coeffs: []u64 = &.{},

    pub const Error = Allocator.Error || error{
        ModulusMismatch,
        DivisionByZero,
        NotInvertible,
        NonExactDivision,
        NonPrimeModulus,
    };

    pub const DivRem = struct {
        q: Modular,
        r: Modular,

        pub fn deinit(self: *DivRem, alloc: Allocator) void {
            self.q.deinit(alloc);
            self.r.deinit(alloc);
        }
    };

    pub const GcdExt = struct {
        g: Modular,
        s: Modular,
        t: Modular,

        pub fn deinit(self: *GcdExt, alloc: Allocator) void {
            self.g.deinit(alloc);
            self.s.deinit(alloc);
            self.t.deinit(alloc);
        }
    };

    pub const Factor = struct {
        poly: Modular,
        exp: u32,
    };

    pub const Factorization = struct {
        leading: u64,
        factors: []Factor,

        pub fn deinit(self: *Factorization, alloc: Allocator) void {
            for (self.factors) |*f| f.poly.deinit(alloc);
            if (self.factors.len > 0) alloc.free(self.factors);
            self.factors = &.{};
            self.leading = 0;
        }
    };

    // -------------------------------------------------------------------------
    // Lifecycle & constructors
    // -------------------------------------------------------------------------

    pub fn initZero(mod: Modulus) Modular {
        return .{ .mod = mod, .coeffs = &.{} };
    }

    pub fn deinit(self: *Modular, alloc: Allocator) void {
        if (self.coeffs.len > 0) alloc.free(self.coeffs);
        self.coeffs = &.{};
    }

    pub fn clone(self: *const Modular, alloc: Allocator) Allocator.Error!Modular {
        if (self.coeffs.len == 0) return initZero(self.mod);
        const buf = try alloc.dupe(u64, self.coeffs);
        return .{ .mod = self.mod, .coeffs = buf };
    }

    pub fn fromU64(alloc: Allocator, mod: Modulus, c: u64) Allocator.Error!Modular {
        const v = mod.reduceU64(c);
        if (v == 0) return initZero(mod);
        const buf = try alloc.alloc(u64, 1);
        buf[0] = v;
        return .{ .mod = mod, .coeffs = buf };
    }

    pub fn fromI64(alloc: Allocator, mod: Modulus, c: i64) Allocator.Error!Modular {
        const v = mod.fromI64(c);
        if (v == 0) return initZero(mod);
        const buf = try alloc.alloc(u64, 1);
        buf[0] = v;
        return .{ .mod = mod, .coeffs = buf };
    }

    /// Construct polynomial from raw `u64` coefficients (reduced modulo `mod.m` and normalized).
    pub fn fromSlice(alloc: Allocator, mod: Modulus, raw: []const u64) Allocator.Error!Modular {
        var len = raw.len;
        while (len > 0 and mod.reduceU64(raw[len - 1]) == 0) len -= 1;
        if (len == 0) return initZero(mod);
        const buf = try alloc.alloc(u64, len);
        for (0..len) |i| buf[i] = mod.reduceU64(raw[i]);
        return .{ .mod = mod, .coeffs = buf };
    }

    /// Construct monomial `c * x^deg`.
    pub fn fromMonomial(alloc: Allocator, mod: Modulus, c: u64, deg: usize) Allocator.Error!Modular {
        const v = mod.reduceU64(c);
        if (v == 0) return initZero(mod);
        const buf = try alloc.alloc(u64, deg + 1);
        @memset(buf[0..deg], 0);
        buf[deg] = v;
        return .{ .mod = mod, .coeffs = buf };
    }

    /// Trim trailing zeros and shrink buffer to exact normalized length.
    fn fromOwnedNormalized(alloc: Allocator, mod: Modulus, buf: []u64) Allocator.Error!Modular {
        var len = buf.len;
        while (len > 0 and buf[len - 1] == 0) len -= 1;
        if (len == 0) {
            if (buf.len > 0) alloc.free(buf);
            return initZero(mod);
        }
        if (len == buf.len) return .{ .mod = mod, .coeffs = buf };
        const shrunk = try alloc.realloc(buf, len);
        return .{ .mod = mod, .coeffs = shrunk };
    }

    // -------------------------------------------------------------------------
    // Queries & comparison
    // -------------------------------------------------------------------------

    pub inline fn isZero(self: Modular) bool {
        return self.coeffs.len == 0;
    }

    pub inline fn isOne(self: Modular) bool {
        return self.coeffs.len == 1 and self.coeffs[0] == 1;
    }

    pub inline fn isMonic(self: Modular) bool {
        return self.coeffs.len > 0 and self.coeffs[self.coeffs.len - 1] == 1;
    }

    /// Polynomial degree, or `null` for the zero polynomial.
    pub inline fn degree(self: Modular) ?usize {
        return if (self.coeffs.len == 0) null else self.coeffs.len - 1;
    }

    pub inline fn coeff(self: Modular, i: usize) u64 {
        return if (i < self.coeffs.len) self.coeffs[i] else 0;
    }

    pub inline fn leadingCoeff(self: Modular) u64 {
        return if (self.coeffs.len == 0) 0 else self.coeffs[self.coeffs.len - 1];
    }

    pub fn eql(self: Modular, other: Modular) bool {
        return self.mod.m == other.mod.m and std.mem.eql(u64, self.coeffs, other.coeffs);
    }

    /// Canonical total ordering for deterministic factor sorting: by degree, then coeffs[0..len].
    pub fn compareCanonical(a: Modular, b: Modular) std.math.Order {
        if (a.coeffs.len != b.coeffs.len) {
            return std.math.order(a.coeffs.len, b.coeffs.len);
        }
        for (0..a.coeffs.len) |i| {
            if (a.coeffs[i] != b.coeffs[i]) {
                return std.math.order(a.coeffs[i], b.coeffs[i]);
            }
        }
        return .eq;
    }

    fn checkMod(self: Modular, other: Modular) error{ModulusMismatch}!void {
        if (self.mod.m != other.mod.m) return error.ModulusMismatch;
    }

    // -------------------------------------------------------------------------
    // Basic arithmetic
    // -------------------------------------------------------------------------

    pub fn neg(self: *const Modular, alloc: Allocator) Allocator.Error!Modular {
        if (self.coeffs.len == 0) return initZero(self.mod);
        const buf = try alloc.alloc(u64, self.coeffs.len);
        for (self.coeffs, 0..) |c, i| buf[i] = self.mod.neg(c);
        return .{ .mod = self.mod, .coeffs = buf };
    }

    pub fn scale(self: *const Modular, alloc: Allocator, scalar: u64) Allocator.Error!Modular {
        const s = self.mod.reduceU64(scalar);
        if (self.coeffs.len == 0 or s == 0) return initZero(self.mod);
        if (s == 1) return self.clone(alloc);
        const buf = try alloc.alloc(u64, self.coeffs.len);
        errdefer alloc.free(buf);
        for (self.coeffs, 0..) |c, i| buf[i] = self.mod.mul(c, s);
        return fromOwnedNormalized(alloc, self.mod, buf);
    }

    pub fn add(self: *const Modular, alloc: Allocator, other: *const Modular) (Allocator.Error || error{ModulusMismatch})!Modular {
        try self.checkMod(other.*);
        const max_len = @max(self.coeffs.len, other.coeffs.len);
        if (max_len == 0) return initZero(self.mod);
        const buf = try alloc.alloc(u64, max_len);
        errdefer alloc.free(buf);
        const min_len = @min(self.coeffs.len, other.coeffs.len);
        for (0..min_len) |i| buf[i] = self.mod.add(self.coeffs[i], other.coeffs[i]);
        if (self.coeffs.len > min_len) {
            @memcpy(buf[min_len..], self.coeffs[min_len..]);
        } else if (other.coeffs.len > min_len) {
            @memcpy(buf[min_len..], other.coeffs[min_len..]);
        }
        return fromOwnedNormalized(alloc, self.mod, buf);
    }

    pub fn sub(self: *const Modular, alloc: Allocator, other: *const Modular) (Allocator.Error || error{ModulusMismatch})!Modular {
        try self.checkMod(other.*);
        const max_len = @max(self.coeffs.len, other.coeffs.len);
        if (max_len == 0) return initZero(self.mod);
        const buf = try alloc.alloc(u64, max_len);
        errdefer alloc.free(buf);
        const min_len = @min(self.coeffs.len, other.coeffs.len);
        for (0..min_len) |i| buf[i] = self.mod.sub(self.coeffs[i], other.coeffs[i]);
        if (self.coeffs.len > min_len) {
            @memcpy(buf[min_len..], self.coeffs[min_len..]);
        } else if (other.coeffs.len > min_len) {
            for (min_len..other.coeffs.len) |i| buf[i] = self.mod.neg(other.coeffs[i]);
        }
        return fromOwnedNormalized(alloc, self.mod, buf);
    }

    /// Multiply by `x^k`.
    pub fn shiftLeft(self: *const Modular, alloc: Allocator, k: usize) Allocator.Error!Modular {
        if (self.coeffs.len == 0) return initZero(self.mod);
        if (k == 0) return self.clone(alloc);
        const buf = try alloc.alloc(u64, self.coeffs.len + k);
        @memset(buf[0..k], 0);
        @memcpy(buf[k..], self.coeffs);
        return .{ .mod = self.mod, .coeffs = buf };
    }

    /// Floor divide by `x^k`.
    pub fn shiftRight(self: *const Modular, alloc: Allocator, k: usize) Allocator.Error!Modular {
        if (k >= self.coeffs.len) return initZero(self.mod);
        if (k == 0) return self.clone(alloc);
        const buf = try alloc.dupe(u64, self.coeffs[k..]);
        return .{ .mod = self.mod, .coeffs = buf };
    }

    /// Truncate modulo `x^n`.
    pub fn truncate(self: *const Modular, alloc: Allocator, n: usize) Allocator.Error!Modular {
        if (n == 0 or self.coeffs.len == 0) return initZero(self.mod);
        const take = @min(self.coeffs.len, n);
        const buf = try alloc.dupe(u64, self.coeffs[0..take]);
        errdefer alloc.free(buf);
        return fromOwnedNormalized(alloc, self.mod, buf);
    }

    // -------------------------------------------------------------------------
    // Multiplication (Schoolbook + Karatsuba)
    // -------------------------------------------------------------------------

    fn mulSchoolbook(mod: Modulus, dst: []u64, a: []const u64, b: []const u64) void {
        @memset(dst, 0);
        for (a, 0..) |ai, i| {
            if (ai == 0) continue;
            for (b, 0..) |bj, j| {
                dst[i + j] = mod.addMul(dst[i + j], ai, bj);
            }
        }
    }

    inline fn writeU64AtBit(limbs: []u64, bit_pos: usize, w: u64) void {
        if (w == 0) return;
        const wi = bit_pos >> 6;
        const sh: u6 = @intCast(bit_pos & 63);
        limbs[wi] |= w << sh;
        if (sh != 0) {
            limbs[wi + 1] |= w >> @intCast(64 - @as(u7, sh));
        }
    }

    fn mulKroneckerMod(alloc: Allocator, mod: Modulus, dst: []u64, a: []const u64, b: []const u64) Allocator.Error!void {
        if (mod.m == 1) {
            @memset(dst, 0);
            return;
        }
        const m_bits: usize = 64 - @as(usize, @clz(mod.m));
        const min_len = @min(a.len, b.len);
        const sum_bits: usize = if (min_len <= 1) 1 else (64 - @as(usize, @clz(@as(u64, min_len - 1))) + 1);
        const stride_bits: usize = 2 * m_bits + sum_bits;
        std.debug.assert(stride_bits <= 192);

        const a_words = (a.len * stride_bits + 63) / 64 + 1;
        const b_words = (b.len * stride_bits + 63) / 64 + 1;
        const a_limbs = try alloc.alloc(u64, a_words);
        defer alloc.free(a_limbs);
        @memset(a_limbs, 0);
        for (a, 0..) |c, i| writeU64AtBit(a_limbs, i * stride_bits, c);

        const b_limbs = try alloc.alloc(u64, b_words);
        defer alloc.free(b_limbs);
        @memset(b_limbs, 0);
        for (b, 0..) |c, i| writeU64AtBit(b_limbs, i * stride_bits, c);

        var au = a_limbs.len;
        while (au > 0 and a_limbs[au - 1] == 0) au -= 1;
        var bu = b_limbs.len;
        while (bu > 0 and b_limbs[bu - 1] == 0) bu -= 1;
        if (au == 0 or bu == 0) {
            @memset(dst, 0);
            return;
        }

        var a_big = lump.Int.zero;
        defer a_big.deinit(alloc);
        try a_big.setLimbs(alloc, a_limbs[0..au], false);

        var b_big = lump.Int.zero;
        defer b_big.deinit(alloc);
        try b_big.setLimbs(alloc, b_limbs[0..bu], false);

        var prod_big = lump.Int.zero;
        defer prod_big.deinit(alloc);
        try prod_big.mul(alloc, &a_big, &b_big);

        const p_limbs = prod_big.limbs();
        const n_words = (stride_bits + 63) / 64; // 1, 2, or 3
        const top_rem: usize = stride_bits & 63;
        const top_mask: u64 = if (top_rem == 0) ~@as(u64, 0) else (@as(u64, 1) << @intCast(top_rem)) - 1;

        for (0..a.len + b.len - 1) |k| {
            var ws = [3]u64{ 0, 0, 0 };
            for (0..n_words) |wi_k| {
                const pos = k * stride_bits + wi_k * 64;
                const wi = pos >> 6;
                const sh: u6 = @intCast(pos & 63);
                var w: u64 = if (wi < p_limbs.len) p_limbs[wi] >> sh else 0;
                if (sh != 0 and wi + 1 < p_limbs.len) {
                    w |= p_limbs[wi + 1] << @intCast(64 - @as(u7, sh));
                }
                ws[wi_k] = w;
            }
            ws[n_words - 1] &= top_mask;

            var r: u64 = if (ws[2] != 0) mod.reduceU64(ws[2]) else 0;
            if (r != 0 or ws[1] != 0) {
                r = mod.reduceU128((@as(u128, r) << 64) | ws[1]);
            }
            dst[k] = mod.reduceU128((@as(u128, r) << 64) | ws[0]);
        }
    }

    fn mulSlice(alloc: Allocator, mod: Modulus, dst: []u64, a: []const u64, b: []const u64) Allocator.Error!void {
        if (a.len == 0 or b.len == 0) {
            @memset(dst, 0);
            return;
        }
        if (a.len < karatsuba_threshold or b.len < karatsuba_threshold) {
            mulSchoolbook(mod, dst, a, b);
            return;
        }
        if (a.len >= kronecker_threshold and b.len >= kronecker_threshold) {
            return mulKroneckerMod(alloc, mod, dst, a, b);
        }
        // Split at half of the larger operand; handle unbalanced sizes by splitting cleanly.
        if (a.len < b.len) return mulSlice(alloc, mod, dst, b, a);
        const half = (a.len + 1) / 2;
        if (b.len <= half) {
            // a = a0 + x^half * a1, b fits below half.
            @memset(dst, 0);
            const lo_len = half + b.len - 1;
            const lo = try alloc.alloc(u64, lo_len);
            defer alloc.free(lo);
            try mulSlice(alloc, mod, lo, a[0..half], b);

            const hi_a = a[half..];
            const hi_len = hi_a.len + b.len - 1;
            const hi = try alloc.alloc(u64, hi_len);
            defer alloc.free(hi);
            try mulSlice(alloc, mod, hi, hi_a, b);

            @memcpy(dst[0..lo_len], lo);
            for (hi, 0..) |v, i| {
                dst[half + i] = mod.add(dst[half + i], v);
            }
            return;
        }

        const a0 = a[0..half];
        const a1 = a[half..];
        const b0 = b[0..half];
        const b1 = b[half..];

        const z0_len = a0.len + b0.len - 1;
        const z2_len = a1.len + b1.len - 1;
        const sa_len = @max(a0.len, a1.len);
        const sb_len = @max(b0.len, b1.len);
        const z1_len = sa_len + sb_len - 1;

        const z0 = try alloc.alloc(u64, z0_len);
        defer alloc.free(z0);
        const z2 = try alloc.alloc(u64, z2_len);
        defer alloc.free(z2);
        const sa = try alloc.alloc(u64, sa_len);
        defer alloc.free(sa);
        const sb = try alloc.alloc(u64, sb_len);
        defer alloc.free(sb);
        const z1 = try alloc.alloc(u64, z1_len);
        defer alloc.free(z1);

        try mulSlice(alloc, mod, z0, a0, b0);
        try mulSlice(alloc, mod, z2, a1, b1);

        for (0..sa_len) |i| {
            const x = if (i < a0.len) a0[i] else 0;
            const y = if (i < a1.len) a1[i] else 0;
            sa[i] = mod.add(x, y);
        }
        for (0..sb_len) |i| {
            const x = if (i < b0.len) b0[i] else 0;
            const y = if (i < b1.len) b1[i] else 0;
            sb[i] = mod.add(x, y);
        }
        try mulSlice(alloc, mod, z1, sa, sb);

        // z1 = z1 - z0 - z2
        for (z0, 0..) |v, i| z1[i] = mod.sub(z1[i], v);
        for (z2, 0..) |v, i| z1[i] = mod.sub(z1[i], v);

        @memset(dst, 0);
        for (z0, 0..) |v, i| dst[i] = mod.add(dst[i], v);
        for (z1, 0..) |v, i| dst[half + i] = mod.add(dst[half + i], v);
        for (z2, 0..) |v, i| dst[2 * half + i] = mod.add(dst[2 * half + i], v);
    }

    pub fn mul(self: *const Modular, alloc: Allocator, other: *const Modular) (Allocator.Error || error{ModulusMismatch})!Modular {
        try self.checkMod(other.*);
        if (self.coeffs.len == 0 or other.coeffs.len == 0) return initZero(self.mod);
        const out_len = self.coeffs.len + other.coeffs.len - 1;
        const buf = try alloc.alloc(u64, out_len);
        errdefer alloc.free(buf);
        try mulSlice(alloc, self.mod, buf, self.coeffs, other.coeffs);
        return fromOwnedNormalized(alloc, self.mod, buf);
    }

    // -------------------------------------------------------------------------
    // Division, evaluation, composition, derivative, powers
    // -------------------------------------------------------------------------

    pub fn makeMonic(self: *const Modular, alloc: Allocator) (Allocator.Error || error{NotInvertible})!Modular {
        if (self.coeffs.len == 0) return initZero(self.mod);
        const lc = self.leadingCoeff();
        if (lc == 1) return self.clone(alloc);
        const lc_inv = try self.mod.inv(lc);
        return self.scale(alloc, lc_inv);
    }

    pub fn divRem(self: *const Modular, alloc: Allocator, divisor: *const Modular) Error!DivRem {
        try self.checkMod(divisor.*);
        if (divisor.isZero()) return error.DivisionByZero;
        if (self.coeffs.len < divisor.coeffs.len) {
            return .{ .q = initZero(self.mod), .r = try self.clone(alloc) };
        }
        const lc_inv = try self.mod.inv(divisor.leadingCoeff());
        const d_deg = divisor.coeffs.len - 1;
        const q_len = self.coeffs.len - d_deg;

        var r_buf: ?[]u64 = try alloc.dupe(u64, self.coeffs);
        errdefer if (r_buf) |rb| alloc.free(rb);
        var q_buf: ?[]u64 = try alloc.alloc(u64, q_len);
        errdefer if (q_buf) |qb| alloc.free(qb);
        @memset(q_buf.?, 0);

        var i: usize = q_len;
        while (i > 0) {
            i -= 1;
            const lead = r_buf.?[i + d_deg];
            if (lead == 0) continue;
            const qi = if (lc_inv == 1) lead else self.mod.mul(lead, lc_inv);
            q_buf.?[i] = qi;
            r_buf.?[i + d_deg] = 0;
            for (0..d_deg) |j| {
                const sub_term = self.mod.mul(qi, divisor.coeffs[j]);
                r_buf.?[i + j] = self.mod.sub(r_buf.?[i + j], sub_term);
            }
        }

        var q = try fromOwnedNormalized(alloc, self.mod, q_buf.?);
        q_buf = null;
        errdefer q.deinit(alloc);
        const r = try fromOwnedNormalized(alloc, self.mod, r_buf.?);
        r_buf = null;
        return .{ .q = q, .r = r };
    }

    pub fn divExact(self: *const Modular, alloc: Allocator, divisor: *const Modular) Error!Modular {
        var qr = try self.divRem(alloc, divisor);
        defer qr.r.deinit(alloc);
        errdefer qr.q.deinit(alloc);
        if (!qr.r.isZero()) return error.NonExactDivision;
        const q = qr.q;
        qr.q = initZero(self.mod);
        return q;
    }

    pub fn rem(self: *const Modular, alloc: Allocator, divisor: *const Modular) Error!Modular {
        var qr = try self.divRem(alloc, divisor);
        qr.q.deinit(alloc);
        return qr.r;
    }

    pub fn derivative(self: *const Modular, alloc: Allocator) Allocator.Error!Modular {
        if (self.coeffs.len <= 1) return initZero(self.mod);
        const buf = try alloc.alloc(u64, self.coeffs.len - 1);
        errdefer alloc.free(buf);
        for (1..self.coeffs.len) |i| {
            const mult = self.mod.reduceU64(@intCast(i));
            buf[i - 1] = self.mod.mul(self.coeffs[i], mult);
        }
        return fromOwnedNormalized(alloc, self.mod, buf);
    }

    /// Evaluate `self(x)` via Horner's method.
    pub fn eval(self: *const Modular, x_raw: u64) u64 {
        if (self.coeffs.len == 0) return 0;
        const x = self.mod.reduceU64(x_raw);
        var acc: u64 = self.coeffs[self.coeffs.len - 1];
        var i: usize = self.coeffs.len - 1;
        while (i > 0) {
            i -= 1;
            acc = self.mod.addMul(self.coeffs[i], acc, x);
        }
        return acc;
    }

    /// Polynomial composition `self(g(x))` via Horner's method.
    pub fn compose(self: *const Modular, alloc: Allocator, g: *const Modular) (Allocator.Error || error{ModulusMismatch})!Modular {
        try self.checkMod(g.*);
        if (self.coeffs.len == 0) return initZero(self.mod);
        var acc = try fromU64(alloc, self.mod, self.coeffs[self.coeffs.len - 1]);
        errdefer acc.deinit(alloc);
        var i: usize = self.coeffs.len - 1;
        while (i > 0) {
            i -= 1;
            const prod = try acc.mul(alloc, g);
            acc.deinit(alloc);
            acc = prod;
            if (self.coeffs[i] != 0) {
                var c = try fromU64(alloc, self.mod, self.coeffs[i]);
                defer c.deinit(alloc);
                const next = try acc.add(alloc, &c);
                acc.deinit(alloc);
                acc = next;
            }
        }
        return acc;
    }

    pub fn pow(self: *const Modular, alloc: Allocator, exp: u64) Allocator.Error!Modular {
        if (exp == 0) return fromU64(alloc, self.mod, 1);
        if (self.isZero()) return initZero(self.mod);
        var result = try fromU64(alloc, self.mod, 1);
        errdefer result.deinit(alloc);
        var base = try self.clone(alloc);
        defer base.deinit(alloc);
        var e = exp;
        while (e > 0) : (e >>= 1) {
            if ((e & 1) != 0) {
                const next = result.mul(alloc, &base) catch |err| switch (err) {
                    error.OutOfMemory => return error.OutOfMemory,
                    error.ModulusMismatch => unreachable,
                };
                result.deinit(alloc);
                result = next;
            }
            if (e > 1) {
                const sq = base.mul(alloc, &base) catch |err| switch (err) {
                    error.OutOfMemory => return error.OutOfMemory,
                    error.ModulusMismatch => unreachable,
                };
                base.deinit(alloc);
                base = sq;
            }
        }
        return result;
    }

    /// Compute `self^exp mod modulus_poly`.
    pub fn powMod(self: *const Modular, alloc: Allocator, exp: u64, modulus_poly: *const Modular) Error!Modular {
        try self.checkMod(modulus_poly.*);
        if (modulus_poly.isZero()) return error.DivisionByZero;
        if (modulus_poly.coeffs.len == 1) return initZero(self.mod);
        if (exp == 0) return fromU64(alloc, self.mod, 1);

        var result = try fromU64(alloc, self.mod, 1);
        errdefer result.deinit(alloc);
        var base = try self.rem(alloc, modulus_poly);
        defer base.deinit(alloc);

        var e = exp;
        while (e > 0) : (e >>= 1) {
            if ((e & 1) != 0) {
                var prod = try result.mul(alloc, &base);
                defer prod.deinit(alloc);
                const next = try prod.rem(alloc, modulus_poly);
                result.deinit(alloc);
                result = next;
            }
            if (e > 1) {
                var sq = try base.mul(alloc, &base);
                defer sq.deinit(alloc);
                const next_b = try sq.rem(alloc, modulus_poly);
                base.deinit(alloc);
                base = next_b;
            }
        }
        return result;
    }

    /// Compute `self^exp mod modulus_poly` for an arbitrary non-negative `Integer` exponent.
    pub fn powModInteger(self: *const Modular, alloc: Allocator, exp: *const Integer, modulus_poly: *const Modular) Error!Modular {
        try self.checkMod(modulus_poly.*);
        if (modulus_poly.isZero()) return error.DivisionByZero;
        if (modulus_poly.coeffs.len == 1) return initZero(self.mod);
        if (exp.isZero()) return fromU64(alloc, self.mod, 1);

        var scratch: [1]u64 = undefined;
        const big = exp.asBig(&scratch);
        const bit_len = big.bitLength();

        var result = try fromU64(alloc, self.mod, 1);
        errdefer result.deinit(alloc);
        var base = try self.rem(alloc, modulus_poly);
        defer base.deinit(alloc);

        var bit: usize = bit_len;
        while (bit > 0) {
            bit -= 1;
            var sq = try result.mul(alloc, &result);
            defer sq.deinit(alloc);
            const r_sq = try sq.rem(alloc, modulus_poly);
            result.deinit(alloc);
            result = r_sq;

            if (big.testBit(bit)) {
                var prod = try result.mul(alloc, &base);
                defer prod.deinit(alloc);
                const r_prod = try prod.rem(alloc, modulus_poly);
                result.deinit(alloc);
                result = r_prod;
            }
        }
        return result;
    }

    /// Exact resultant `Res(self, other) mod p` over a field `GF(p)[x]`.
    pub fn resultant(self: *const Modular, alloc: Allocator, other: *const Modular) Error!u64 {
        try self.checkMod(other.*);
        if (self.isZero() or other.isZero()) return 0;
        const da0 = self.degree().?;
        const db0 = other.degree().?;
        if (da0 == 0 and db0 == 0) return if (self.mod.m == 1) 0 else 1;
        if (da0 == 0) return self.mod.pow(self.coeffs[0], @intCast(db0));
        if (db0 == 0) return self.mod.pow(other.coeffs[0], @intCast(da0));

        var a = try self.clone(alloc);
        defer a.deinit(alloc);
        var b = try other.clone(alloc);
        defer b.deinit(alloc);

        var res: u64 = 1;
        while (b.coeffs.len > 1) {
            const da = a.coeffs.len - 1;
            const db = b.coeffs.len - 1;
            var qr = try a.divRem(alloc, &b);
            qr.q.deinit(alloc);
            var r = qr.r;
            errdefer r.deinit(alloc);

            if (r.isZero()) {
                r.deinit(alloc);
                return 0;
            }
            const dr = r.coeffs.len - 1;
            if ((da & 1) == 1 and (db & 1) == 1) {
                res = self.mod.neg(res);
            }
            res = self.mod.mul(res, self.mod.pow(b.coeffs[db], @intCast(da - dr)));

            a.deinit(alloc);
            a = b;
            b = r;
        }
        return self.mod.mul(res, self.mod.pow(b.coeffs[0], @intCast(a.coeffs.len - 1)));
    }

    // -------------------------------------------------------------------------
    // GCD & Extended GCD
    // -------------------------------------------------------------------------

    /// Canonical monic greatest common divisor (`gcd(0, 0) = 0`).
    pub fn gcd(self: *const Modular, alloc: Allocator, other: *const Modular) Error!Modular {
        try self.checkMod(other.*);
        var a = try self.clone(alloc);
        defer a.deinit(alloc);
        var b = try other.clone(alloc);
        defer b.deinit(alloc);

        while (!b.isZero()) {
            const r = try a.rem(alloc, &b);
            a.deinit(alloc);
            a = b;
            b = r;
        }
        return a.makeMonic(alloc);
    }

    /// Extended Euclidean algorithm: returns `{ g, s, t }` with `g` monic and `self*s + other*t == g`.
    pub fn gcdExt(self: *const Modular, alloc: Allocator, other: *const Modular) Error!GcdExt {
        try self.checkMod(other.*);
        var old_r = try self.clone(alloc);
        errdefer old_r.deinit(alloc);
        var r = try other.clone(alloc);
        defer r.deinit(alloc);

        var old_s = try fromU64(alloc, self.mod, 1);
        errdefer old_s.deinit(alloc);
        var s = initZero(self.mod);
        defer s.deinit(alloc);

        var old_t = initZero(self.mod);
        errdefer old_t.deinit(alloc);
        var t = try fromU64(alloc, self.mod, 1);
        defer t.deinit(alloc);

        while (!r.isZero()) {
            var qr = try old_r.divRem(alloc, &r);
            defer qr.deinit(alloc);

            // old_r, r = r, qr.r
            old_r.deinit(alloc);
            old_r = r;
            r = qr.r;
            qr.r = initZero(self.mod);

            // old_s, s = s, old_s - q * s
            var qs = try qr.q.mul(alloc, &s);
            defer qs.deinit(alloc);
            const next_s = try old_s.sub(alloc, &qs);
            old_s.deinit(alloc);
            old_s = s;
            s = next_s;

            // old_t, t = t, old_t - q * t
            var qt = try qr.q.mul(alloc, &t);
            defer qt.deinit(alloc);
            const next_t = try old_t.sub(alloc, &qt);
            old_t.deinit(alloc);
            old_t = t;
            t = next_t;
        }

        if (old_r.isZero()) {
            return .{ .g = old_r, .s = old_s, .t = old_t };
        }
        const lc = old_r.leadingCoeff();
        if (lc == 1) {
            return .{ .g = old_r, .s = old_s, .t = old_t };
        }
        const lc_inv = try self.mod.inv(lc);
        var g_monic = try old_r.scale(alloc, lc_inv);
        errdefer g_monic.deinit(alloc);
        var s_scaled = try old_s.scale(alloc, lc_inv);
        errdefer s_scaled.deinit(alloc);
        const t_scaled = try old_t.scale(alloc, lc_inv);

        old_r.deinit(alloc);
        old_s.deinit(alloc);
        old_t.deinit(alloc);
        return .{ .g = g_monic, .s = s_scaled, .t = t_scaled };
    }

    // -------------------------------------------------------------------------
    // Factorization over GF(p)[x] (Yun/Musser Square-Free + DDF + Cantor–Zassenhaus EDF)
    // -------------------------------------------------------------------------

    /// Extract exact `p`-th root of a polynomial whose non-zero terms all have degree divisible by `p`.
    fn pthRoot(self: *const Modular, alloc: Allocator) Allocator.Error!Modular {
        const p_usize: usize = @intCast(self.mod.m);
        if (self.coeffs.len == 0) return initZero(self.mod);
        const deg = self.coeffs.len - 1;
        const new_len = deg / p_usize + 1;
        const buf = try alloc.alloc(u64, new_len);
        for (0..new_len) |i| {
            // In GF(p), a^p == a so p-th root of coefficient is itself!
            buf[i] = self.coeffs[i * p_usize];
        }
        return fromOwnedNormalized(alloc, self.mod, buf);
    }

    fn appendOrMergeSquareFree(
        alloc: Allocator,
        list: *std.ArrayList(Factor),
        poly: *Modular,
        exp: u32,
    ) Allocator.Error!void {
        if (poly.coeffs.len <= 1) {
            poly.deinit(alloc);
            return;
        }
        for (list.items) |*item| {
            if (item.exp == exp) {
                const prod = item.poly.mul(alloc, poly) catch |err| switch (err) {
                    error.OutOfMemory => return error.OutOfMemory,
                    error.ModulusMismatch => unreachable,
                };
                item.poly.deinit(alloc);
                item.poly = prod;
                poly.deinit(alloc);
                return;
            }
        }
        try list.append(alloc, .{ .poly = poly.*, .exp = exp });
        poly.* = initZero(poly.mod);
    }

    fn squareFreeRec(
        alloc: Allocator,
        f: *const Modular,
        mult: u32,
        out: *std.ArrayList(Factor),
    ) Error!void {
        if (f.coeffs.len <= 1) return;
        var df = try f.derivative(alloc);
        defer df.deinit(alloc);

        if (df.isZero()) {
            var root = try f.pthRoot(alloc);
            defer root.deinit(alloc);
            const p_mult: u32 = std.math.mul(u32, mult, @intCast(f.mod.m)) catch return error.OutOfMemory;
            try squareFreeRec(alloc, &root, p_mult, out);
            return;
        }

        var c = try f.gcd(alloc, &df);
        defer c.deinit(alloc);
        var w = try f.divExact(alloc, &c);
        defer w.deinit(alloc);

        var i: u32 = 1;
        while (w.coeffs.len > 1) : (i += 1) {
            var y = try w.gcd(alloc, &c);
            errdefer y.deinit(alloc);
            var z = try w.divExact(alloc, &y);
            errdefer z.deinit(alloc);
            if (z.coeffs.len > 1) {
                try appendOrMergeSquareFree(alloc, out, &z, i * mult);
            } else {
                z.deinit(alloc);
            }
            const next_c = try c.divExact(alloc, &y);
            c.deinit(alloc);
            c = next_c;
            w.deinit(alloc);
            w = y;
        }

        if (c.coeffs.len > 1) {
            var root = try c.pthRoot(alloc);
            defer root.deinit(alloc);
            const p_mult: u32 = std.math.mul(u32, mult, @intCast(f.mod.m)) catch return error.OutOfMemory;
            try squareFreeRec(alloc, &root, p_mult, out);
        }
    }

    /// Square-free factorization over prime field `GF(p)[x]`.
    pub fn squareFree(self: *const Modular, alloc: Allocator) Error!Factorization {
        if (!primes.isPrimeU64(self.mod.m)) return error.NonPrimeModulus;
        if (self.isZero()) return .{ .leading = 0, .factors = &.{} };
        const lc = self.leadingCoeff();
        if (self.coeffs.len == 1) return .{ .leading = lc, .factors = &.{} };

        var monic = try self.makeMonic(alloc);
        defer monic.deinit(alloc);

        var list: std.ArrayList(Factor) = .empty;
        errdefer {
            for (list.items) |*item| item.poly.deinit(alloc);
            list.deinit(alloc);
        }
        try squareFreeRec(alloc, &monic, 1, &list);

        // Sort by exponent ascending for canonical square-free output.
        std.mem.sort(Factor, list.items, {}, struct {
            fn lessThan(_: void, a: Factor, b: Factor) bool {
                return a.exp < b.exp;
            }
        }.lessThan);

        return .{
            .leading = lc,
            .factors = try list.toOwnedSlice(alloc),
        };
    }

    /// Equal-degree factorization (Cantor–Zassenhaus) for a monic square-free polynomial `g`
    /// that is a product of distinct monic irreducibles of exact degree `d`.
    fn edfSplit(
        alloc: Allocator,
        g: *const Modular,
        d: usize,
        exp: u32,
        rng: std.Random,
        out: *std.ArrayList(Factor),
    ) Error!void {
        const g_deg = g.degree().?;
        if (g_deg == d) {
            var copy = try g.clone(alloc);
            errdefer copy.deinit(alloc);
            try out.append(alloc, .{ .poly = copy, .exp = exp });
            return;
        }

        const p = g.mod.m;
        // Precompute (p^d - 1) / 2 when p is odd.
        var cz_exp = Integer.zero;
        defer cz_exp.deinit(alloc);
        if (p > 2) {
            var p_int = try Integer.initU64(alloc, p);
            defer p_int.deinit(alloc);
            try cz_exp.pow(alloc, &p_int, @intCast(d));
            try cz_exp.sub(alloc, &cz_exp, &Integer.one);
            try cz_exp.shiftRightTrunc(alloc, &cz_exp, 1);
        }

        var one_poly = try fromU64(alloc, g.mod, 1);
        defer one_poly.deinit(alloc);

        var a_buf = try alloc.alloc(u64, g_deg);
        defer alloc.free(a_buf);

        while (true) {
            // Sample random polynomial a of degree < g_deg (non-constant).
            for (0..g_deg) |i| {
                a_buf[i] = g.mod.reduceU64(rng.int(u64));
            }
            var a = try fromSlice(alloc, g.mod, a_buf);
            defer a.deinit(alloc);
            if (a.coeffs.len <= 1) continue;

            var g1 = try a.gcd(alloc, g);
            if (g1.coeffs.len > 1 and g1.coeffs.len < g.coeffs.len) {
                defer g1.deinit(alloc);
                var g2 = try g.divExact(alloc, &g1);
                defer g2.deinit(alloc);
                try edfSplit(alloc, &g1, d, exp, rng, out);
                try edfSplit(alloc, &g2, d, exp, rng, out);
                return;
            }
            g1.deinit(alloc);

            var split_cand = initZero(g.mod);
            defer split_cand.deinit(alloc);

            if (p > 2) {
                var pw = try a.powModInteger(alloc, &cz_exp, g);
                defer pw.deinit(alloc);
                split_cand = try pw.sub(alloc, &one_poly);
            } else {
                // Characteristic 2: trace(a) = sum_{j=0}^{d-1} a^(2^j) mod g.
                var acc = try a.clone(alloc);
                errdefer acc.deinit(alloc);
                var cur = try a.clone(alloc);
                defer cur.deinit(alloc);
                for (1..d) |_| {
                    var sq = try cur.mul(alloc, &cur);
                    defer sq.deinit(alloc);
                    const next_cur = try sq.rem(alloc, g);
                    cur.deinit(alloc);
                    cur = next_cur;

                    const next_acc = try acc.add(alloc, &cur);
                    acc.deinit(alloc);
                    acc = next_acc;
                }
                split_cand = acc;
            }

            var factor1 = try split_cand.gcd(alloc, g);
            if (factor1.coeffs.len > 1 and factor1.coeffs.len < g.coeffs.len) {
                defer factor1.deinit(alloc);
                var factor2 = try g.divExact(alloc, &factor1);
                defer factor2.deinit(alloc);
                try edfSplit(alloc, &factor1, d, exp, rng, out);
                try edfSplit(alloc, &factor2, d, exp, rng, out);
                return;
            }
            factor1.deinit(alloc);
        }
    }

    /// Complete monic irreducible factorization over prime field `GF(p)[x]`.
    pub fn factor(self: *const Modular, alloc: Allocator) Error!Factorization {
        if (!primes.isPrimeU64(self.mod.m)) return error.NonPrimeModulus;
        if (self.isZero()) return .{ .leading = 0, .factors = &.{} };
        const lc = self.leadingCoeff();
        if (self.coeffs.len == 1) return .{ .leading = lc, .factors = &.{} };

        var sqf = try self.squareFree(alloc);
        defer sqf.deinit(alloc);

        var irreds: std.ArrayList(Factor) = .empty;
        errdefer {
            for (irreds.items) |*item| item.poly.deinit(alloc);
            irreds.deinit(alloc);
        }

        var x_poly = try fromMonomial(alloc, self.mod, 1, 1);
        defer x_poly.deinit(alloc);

        var prng = std.Random.DefaultPrng.init(0xC4E27_C2_ED);
        const rng = prng.random();

        for (sqf.factors) |sq_item| {
            var f_star = try sq_item.poly.clone(alloc);
            defer f_star.deinit(alloc);

            var h = try x_poly.rem(alloc, &f_star);
            defer h.deinit(alloc);

            var d: usize = 1;
            while (f_star.degree()) |fdeg| {
                if (fdeg < 2 * d) break;
                // h = h^p mod f_star
                const next_h = try h.powMod(alloc, self.mod.m, &f_star);
                h.deinit(alloc);
                h = next_h;

                var h_minus_x = try h.sub(alloc, &x_poly);
                defer h_minus_x.deinit(alloc);

                var g = try h_minus_x.gcd(alloc, &f_star);
                defer g.deinit(alloc);

                if (g.coeffs.len > 1) {
                    try edfSplit(alloc, &g, d, sq_item.exp, rng, &irreds);
                    const next_f = try f_star.divExact(alloc, &g);
                    f_star.deinit(alloc);
                    f_star = next_f;

                    if (f_star.coeffs.len > 1) {
                        const h_red = try h.rem(alloc, &f_star);
                        h.deinit(alloc);
                        h = h_red;
                    }
                }
                d += 1;
            }

            if (f_star.coeffs.len > 1) {
                var copy = try f_star.clone(alloc);
                errdefer copy.deinit(alloc);
                try irreds.append(alloc, .{ .poly = copy, .exp = sq_item.exp });
            }
        }

        // Canonical sort by (degree, coeffs).
        std.mem.sort(Factor, irreds.items, {}, struct {
            fn lessThan(_: void, a: Factor, b: Factor) bool {
                return a.poly.compareCanonical(b.poly) == .lt;
            }
        }.lessThan);

        return .{
            .leading = lc,
            .factors = try irreds.toOwnedSlice(alloc),
        };
    }
};
