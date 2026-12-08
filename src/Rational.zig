// SPDX-License-Identifier: MIT OR Apache-2.0
//! Canonical exact rational number (`Rational`) backed by `chert.Integer`.
//!
//! ## Representation & Invariants
//! - Stored as `{ num: Integer = .zero, den: Integer = .one }` (16 bytes inline with zero heap allocations
//!   whenever `|num|, den <= 2^62 - 1`).
//! - Canonical form maintained by all constructors and arithmetic operations:
//!   - `den > 0`
//!   - `gcd(|num|, den) == 1`
//!   - unique zero `0 / 1`
//! - Uses Henrici reduced-GCD formulas for `add`/`sub`/`mul`/`div` to minimize intermediate growth
//!   and keep results inline whenever possible.

const std = @import("std");
const lump = @import("lump");
const Integer = @import("Integer.zig").Integer;

const Allocator = std.mem.Allocator;

/// Canonical arbitrary-precision exact rational number (`num / den`).
pub const Rational = struct {
    num: Integer = .zero,
    den: Integer = .one,

    /// Canonical inline constants (`0/1` and `1/1`, zero allocation).
    pub const zero: Rational = .{ .num = .zero, .den = .one };
    pub const one: Rational = .{ .num = .one, .den = .one };
    pub const neg_one: Rational = .{ .num = .neg_one, .den = .one };

    pub const DivError = Allocator.Error || error{DivisionByZero};
    pub const ParseError = Allocator.Error || error{ InvalidBase, InvalidSyntax, DivisionByZero };
    pub const BaseError = Integer.BaseError;

    // -------------------------------------------------------------------------
    // Lifecycle & constructors
    // -------------------------------------------------------------------------

    pub fn init() Rational {
        return .zero;
    }

    pub fn deinit(self: *Rational, allocator: Allocator) void {
        self.num.deinit(allocator);
        self.den.deinit(allocator);
        self.* = .zero;
    }

    pub fn swap(a: *Rational, b: *Rational) void {
        Integer.swap(&a.num, &b.num);
        Integer.swap(&a.den, &b.den);
    }

    pub fn clone(self: *const Rational, allocator: Allocator) Allocator.Error!Rational {
        var n = try self.num.clone(allocator);
        errdefer n.deinit(allocator);
        const d = try self.den.clone(allocator);
        return .{ .num = n, .den = d };
    }

    pub fn initInt(allocator: Allocator, value: anytype) Allocator.Error!Rational {
        const n = try Integer.initInt(allocator, value);
        return .{ .num = n, .den = .one };
    }

    pub fn initRatio(allocator: Allocator, num_val: anytype, den_val: anytype) DivError!Rational {
        var res = Rational.zero;
        errdefer res.deinit(allocator);
        try res.setRatio(allocator, num_val, den_val);
        return res;
    }

    pub fn initFromIntegers(allocator: Allocator, num_val: *const Integer, den_val: *const Integer) DivError!Rational {
        var res = Rational.zero;
        errdefer res.deinit(allocator);
        try res.setFromIntegers(allocator, num_val, den_val);
        return res;
    }

    /// Parse `"num"` or `"num/den"` in `base` (`0` or `2..=62`) and canonicalize.
    pub fn initParse(allocator: Allocator, str: []const u8, base: u8) ParseError!Rational {
        var res = Rational.zero;
        errdefer res.deinit(allocator);
        try res.setParse(allocator, str, base);
        return res;
    }

    // -------------------------------------------------------------------------
    // Setters & canonicalization
    // -------------------------------------------------------------------------

    pub fn set(self: *Rational, allocator: Allocator, src: *const Rational) Allocator.Error!void {
        if (self == src) return;
        var tmp = try src.clone(allocator);
        self.deinit(allocator);
        self.* = tmp;
        tmp = .zero;
    }

    pub fn setInt(self: *Rational, allocator: Allocator, value: anytype) Allocator.Error!void {
        var n = try Integer.initInt(allocator, value);
        self.deinit(allocator);
        self.num = n;
        self.den = .one;
        n = .zero;
    }

    pub fn setRatio(self: *Rational, allocator: Allocator, num_val: anytype, den_val: anytype) DivError!void {
        var n = try Integer.initInt(allocator, num_val);
        defer n.deinit(allocator);
        var d = try Integer.initInt(allocator, den_val);
        defer d.deinit(allocator);
        try self.setFromIntegers(allocator, &n, &d);
    }

    pub fn setFromIntegers(self: *Rational, allocator: Allocator, num_val: *const Integer, den_val: *const Integer) DivError!void {
        if (den_val.isZero()) return error.DivisionByZero;
        if (num_val.isZero()) {
            self.deinit(allocator);
            self.* = .zero;
            return;
        }
        var tmp = Rational{
            .num = try num_val.clone(allocator),
            .den = .one,
        };
        errdefer tmp.deinit(allocator);
        try tmp.den.set(allocator, den_val);
        try tmp.canonicalize(allocator);
        self.deinit(allocator);
        self.* = tmp;
    }

    pub fn setParse(self: *Rational, allocator: Allocator, str: []const u8, base: u8) ParseError!void {
        if (base != 0 and (base < 2 or base > 62)) return error.InvalidBase;
        if (std.mem.indexOfScalar(u8, str, '/')) |slash| {
            // Reject multiple slashes.
            if (std.mem.indexOfScalarPos(u8, str, slash + 1, '/') != null) {
                return error.InvalidSyntax;
            }
            const num_str = str[0..slash];
            const den_str = str[slash + 1 ..];
            var n = try Integer.initParse(allocator, num_str, base);
            defer n.deinit(allocator);
            var d = try Integer.initParse(allocator, den_str, base);
            defer d.deinit(allocator);
            try self.setFromIntegers(allocator, &n, &d);
            return;
        }
        var n = try Integer.initParse(allocator, str, base);
        self.deinit(allocator);
        self.num = n;
        self.den = .one;
        n = .zero;
    }

    /// Reduce `(num, den)` to canonical form (`den > 0`, `gcd(|num|, den) == 1`, `0 -> 0/1`).
    pub fn canonicalize(self: *Rational, allocator: Allocator) DivError!void {
        if (self.den.isZero()) return error.DivisionByZero;
        if (self.num.isZero()) {
            self.den.deinit(allocator);
            self.den = .one;
            return;
        }
        if (self.den.isNegative()) {
            var new_num = try self.num.clone(allocator);
            errdefer new_num.deinit(allocator);
            try new_num.negate(allocator);
            var new_den = try self.den.clone(allocator);
            errdefer new_den.deinit(allocator);
            try new_den.negate(allocator);
            self.num.deinit(allocator);
            self.den.deinit(allocator);
            self.num = new_num;
            self.den = new_den;
        }
        if (self.den.isOne()) return;

        var g = Integer.zero;
        defer g.deinit(allocator);
        try g.gcd(allocator, &self.num, &self.den);
        if (!g.isOne()) {
            var new_num = Integer.zero;
            errdefer new_num.deinit(allocator);
            var new_den = Integer.zero;
            errdefer new_den.deinit(allocator);
            try new_num.divExact(allocator, &self.num, &g);
            try new_den.divExact(allocator, &self.den, &g);
            self.num.deinit(allocator);
            self.den.deinit(allocator);
            self.num = new_num;
            self.den = new_den;
        }
    }

    // -------------------------------------------------------------------------
    // Queries, comparisons & formatting
    // -------------------------------------------------------------------------

    pub inline fn isZero(self: Rational) bool {
        return self.num.isZero();
    }

    pub inline fn isOne(self: Rational) bool {
        return self.num.isOne() and self.den.isOne();
    }

    pub inline fn isInt(self: Rational) bool {
        return self.den.isOne();
    }

    pub inline fn isNegative(self: Rational) bool {
        return self.num.isNegative();
    }

    pub inline fn isPositive(self: Rational) bool {
        return self.num.isPositive();
    }

    pub inline fn sign(self: Rational) i2 {
        return self.num.sign();
    }

    pub inline fn eql(self: Rational, other: *const Rational) bool {
        return self.num.eql(&other.num) and self.den.eql(&other.den);
    }

    /// Exact ordering of `self` vs `other`. Allocates only when cross-multiplying big integers.
    pub fn order(self: *const Rational, allocator: Allocator, other: *const Rational) Allocator.Error!std.math.Order {
        const s1 = self.sign();
        const s2 = other.sign();
        if (s1 != s2) return std.math.order(s1, s2);
        if (s1 == 0) return .eq;
        if (self.den.eql(&other.den)) return self.num.order(&other.num);

        // Fast inline cross-multiplication in i128 when all 4 components fit in i63.
        if (self.num.isSmall() and self.den.isSmall() and other.num.isSmall() and other.den.isSmall()) {
            const lhs: i128 = @as(i128, self.num.smallVal()) * @as(i128, other.den.smallVal());
            const rhs: i128 = @as(i128, other.num.smallVal()) * @as(i128, self.den.smallVal());
            return std.math.order(lhs, rhs);
        }

        var lhs = Integer.zero;
        defer lhs.deinit(allocator);
        var rhs = Integer.zero;
        defer rhs.deinit(allocator);
        try lhs.mul(allocator, &self.num, &other.den);
        try rhs.mul(allocator, &other.num, &self.den);
        return lhs.order(&rhs);
    }

    /// Convert to IEEE 754 `f64` truncated toward zero (delegates to `lump.Rational` for exact high-precision scaling).
    pub fn toFloat64(self: *const Rational, allocator: Allocator) Allocator.Error!f64 {
        if (self.isZero()) return 0.0;
        var sn: [1]lump.Limb = undefined;
        var sd: [1]lump.Limb = undefined;
        const bn = self.num.asBig(&sn);
        const bd = self.den.asBig(&sd);
        const raw_mpq: lump.c.MpqStruct = .{
            ._mp_num = bn.inner.raw,
            ._mp_den = bd.inner.raw,
        };
        const lr = lump.Rational.fromRaw(raw_mpq);
        return lr.toFloat64(allocator);
    }

    /// Format as `"num"` (when `den == 1`) or `"num/den"` in `base`. Caller frees slice.
    pub fn toStringAlloc(self: *const Rational, allocator: Allocator, base: i8) (Allocator.Error || BaseError)![]u8 {
        const ns = try self.num.toStringAlloc(allocator, base);
        if (self.den.isOne()) return ns;
        defer allocator.free(ns);
        const ds = try self.den.toStringAlloc(allocator, base);
        defer allocator.free(ds);
        const out = try allocator.alloc(u8, ns.len + 1 + ds.len);
        @memcpy(out[0..ns.len], ns);
        out[ns.len] = '/';
        @memcpy(out[ns.len + 1 ..], ds);
        return out;
    }

    pub fn format(self: Rational, w: *std.Io.Writer) std.Io.Writer.Error!void {
        try self.num.format(w);
        if (!self.den.isOne()) {
            try w.writeByte('/');
            try self.den.format(w);
        }
    }

    // -------------------------------------------------------------------------
    // Arithmetic (Henrici reduced-GCD formulas)
    // -------------------------------------------------------------------------

    pub fn negate(self: *Rational, allocator: Allocator) Allocator.Error!void {
        try self.num.negate(allocator);
    }

    pub fn neg(self: *Rational, allocator: Allocator, a: *const Rational) Allocator.Error!void {
        if (self == a) return self.negate(allocator);
        var tmp = try a.clone(allocator);
        errdefer tmp.deinit(allocator);
        try tmp.negate(allocator);
        self.deinit(allocator);
        self.* = tmp;
    }

    pub fn absInPlace(self: *Rational, allocator: Allocator) Allocator.Error!void {
        try self.num.absInPlace(allocator);
    }

    pub fn abs(self: *Rational, allocator: Allocator, a: *const Rational) Allocator.Error!void {
        if (self == a) return self.absInPlace(allocator);
        var tmp = try a.clone(allocator);
        errdefer tmp.deinit(allocator);
        try tmp.absInPlace(allocator);
        self.deinit(allocator);
        self.* = tmp;
    }

    /// Multiplicative inverse `self = 1 / a` (aliasing-safe, `error.DivisionByZero` if `a == 0`).
    pub fn inv(self: *Rational, allocator: Allocator, a: *const Rational) DivError!void {
        if (a.isZero()) return error.DivisionByZero;
        var new_num = try a.den.clone(allocator);
        errdefer new_num.deinit(allocator);
        var new_den = try a.num.clone(allocator);
        errdefer new_den.deinit(allocator);
        if (new_den.isNegative()) {
            try new_num.negate(allocator);
            try new_den.negate(allocator);
        }
        self.deinit(allocator);
        self.* = .{ .num = new_num, .den = new_den };
    }

    /// Internal helper for `a + b` (when `is_sub == false`) or `a - b` (when `is_sub == true`).
    fn addSubImpl(self: *Rational, allocator: Allocator, a: *const Rational, b: *const Rational, comptime is_sub: bool) Allocator.Error!void {
        if (b.isZero()) return self.set(allocator, a);
        if (a.isZero()) {
            return if (is_sub) self.neg(allocator, b) else self.set(allocator, b);
        }

        var g = Integer.zero;
        defer g.deinit(allocator);
        try g.gcd(allocator, &a.den, &b.den);

        var res = Rational.zero;
        errdefer res.deinit(allocator);

        if (g.isOne()) {
            // t = a.num * b.den +/- b.num * a.den, den = a.den * b.den (already coprime!).
            var lhs = Integer.zero;
            defer lhs.deinit(allocator);
            try lhs.mul(allocator, &a.num, &b.den);
            if (is_sub) {
                try lhs.subMul(allocator, &b.num, &a.den);
            } else {
                try lhs.addMul(allocator, &b.num, &a.den);
            }
            if (lhs.isZero()) {
                self.deinit(allocator);
                self.* = .zero;
                return;
            }
            var den = Integer.zero;
            errdefer den.deinit(allocator);
            try den.mul(allocator, &a.den, &b.den);
            self.deinit(allocator);
            self.* = .{ .num = lhs, .den = den };
            lhs = .zero;
            return;
        }

        // Henrici's algorithm:
        // d1 = a.den / g, d2 = b.den / g
        // t = a.num * d2 +/- b.num * d1
        // g2 = gcd(|t|, g)
        // res.num = t / g2, res.den = d1 * (b.den / g2)
        var d1 = Integer.zero;
        defer d1.deinit(allocator);
        var d2 = Integer.zero;
        defer d2.deinit(allocator);
        d1.divExact(allocator, &a.den, &g) catch |err| switch (err) {
            error.DivisionByZero => unreachable,
            error.OutOfMemory => return error.OutOfMemory,
        };
        d2.divExact(allocator, &b.den, &g) catch |err| switch (err) {
            error.DivisionByZero => unreachable,
            error.OutOfMemory => return error.OutOfMemory,
        };

        var t = Integer.zero;
        defer t.deinit(allocator);
        try t.mul(allocator, &a.num, &d2);
        if (is_sub) {
            try t.subMul(allocator, &b.num, &d1);
        } else {
            try t.addMul(allocator, &b.num, &d1);
        }
        if (t.isZero()) {
            self.deinit(allocator);
            self.* = .zero;
            return;
        }

        var g2 = Integer.zero;
        defer g2.deinit(allocator);
        try g2.gcd(allocator, &t, &g);

        if (g2.isOne()) {
            try res.num.set(allocator, &t);
            try res.den.mul(allocator, &d1, &b.den);
        } else {
            var bden_red = Integer.zero;
            defer bden_red.deinit(allocator);
            res.num.divExact(allocator, &t, &g2) catch |err| switch (err) {
                error.DivisionByZero => unreachable,
                error.OutOfMemory => return error.OutOfMemory,
            };
            bden_red.divExact(allocator, &b.den, &g2) catch |err| switch (err) {
                error.DivisionByZero => unreachable,
                error.OutOfMemory => return error.OutOfMemory,
            };
            try res.den.mul(allocator, &d1, &bden_red);
        }

        self.deinit(allocator);
        self.* = res;
    }

    pub fn add(self: *Rational, allocator: Allocator, a: *const Rational, b: *const Rational) Allocator.Error!void {
        return self.addSubImpl(allocator, a, b, false);
    }

    pub fn sub(self: *Rational, allocator: Allocator, a: *const Rational, b: *const Rational) Allocator.Error!void {
        return self.addSubImpl(allocator, a, b, true);
    }

    /// `self = a * b` (aliasing-safe, cross-cancelled).
    pub fn mul(self: *Rational, allocator: Allocator, a: *const Rational, b: *const Rational) Allocator.Error!void {
        if (a.isZero() or b.isZero()) {
            self.deinit(allocator);
            self.* = .zero;
            return;
        }
        var g1 = Integer.zero;
        defer g1.deinit(allocator);
        var g2 = Integer.zero;
        defer g2.deinit(allocator);
        try g1.gcd(allocator, &a.num, &b.den);
        try g2.gcd(allocator, &b.num, &a.den);

        var n1 = Integer.zero;
        defer n1.deinit(allocator);
        var d2 = Integer.zero;
        defer d2.deinit(allocator);
        var n2 = Integer.zero;
        defer n2.deinit(allocator);
        var d1 = Integer.zero;
        defer d1.deinit(allocator);

        if (g1.isOne()) {
            try n1.set(allocator, &a.num);
            try d2.set(allocator, &b.den);
        } else {
            n1.divExact(allocator, &a.num, &g1) catch |err| switch (err) {
                error.DivisionByZero => unreachable,
                error.OutOfMemory => return error.OutOfMemory,
            };
            d2.divExact(allocator, &b.den, &g1) catch |err| switch (err) {
                error.DivisionByZero => unreachable,
                error.OutOfMemory => return error.OutOfMemory,
            };
        }
        if (g2.isOne()) {
            try n2.set(allocator, &b.num);
            try d1.set(allocator, &a.den);
        } else {
            n2.divExact(allocator, &b.num, &g2) catch |err| switch (err) {
                error.DivisionByZero => unreachable,
                error.OutOfMemory => return error.OutOfMemory,
            };
            d1.divExact(allocator, &a.den, &g2) catch |err| switch (err) {
                error.DivisionByZero => unreachable,
                error.OutOfMemory => return error.OutOfMemory,
            };
        }

        var res = Rational.zero;
        errdefer res.deinit(allocator);
        try res.num.mul(allocator, &n1, &n2);
        try res.den.mul(allocator, &d1, &d2);
        self.deinit(allocator);
        self.* = res;
    }

    /// `self = a / b` (aliasing-safe, `error.DivisionByZero` if `b == 0`).
    pub fn div(self: *Rational, allocator: Allocator, a: *const Rational, b: *const Rational) DivError!void {
        if (b.isZero()) return error.DivisionByZero;
        if (a.isZero()) {
            self.deinit(allocator);
            self.* = .zero;
            return;
        }
        var b_inv = Rational.zero;
        defer b_inv.deinit(allocator);
        try b_inv.inv(allocator, b);
        try self.mul(allocator, a, &b_inv);
    }

    /// `self += a * b` (aliasing-safe).
    pub fn addMul(self: *Rational, allocator: Allocator, a: *const Rational, b: *const Rational) Allocator.Error!void {
        var prod = Rational.zero;
        defer prod.deinit(allocator);
        try prod.mul(allocator, a, b);
        try self.add(allocator, self, &prod);
    }

    /// `self -= a * b` (aliasing-safe).
    pub fn subMul(self: *Rational, allocator: Allocator, a: *const Rational, b: *const Rational) Allocator.Error!void {
        var prod = Rational.zero;
        defer prod.deinit(allocator);
        try prod.mul(allocator, a, b);
        try self.sub(allocator, self, &prod);
    }

    /// Signed integer power `self = a^exp` (`0^0 = 1`, `error.DivisionByZero` if `a == 0` and `exp < 0`).
    pub fn pow(self: *Rational, allocator: Allocator, a: *const Rational, exp: i64) DivError!void {
        if (exp == 0) {
            self.deinit(allocator);
            self.* = .one;
            return;
        }
        if (exp < 0) {
            if (a.isZero()) return error.DivisionByZero;
            var base = Rational.zero;
            defer base.deinit(allocator);
            try base.inv(allocator, a);
            const mag: u64 = @abs(exp);
            var res = Rational.zero;
            errdefer res.deinit(allocator);
            try res.num.pow(allocator, &base.num, mag);
            try res.den.pow(allocator, &base.den, mag);
            self.deinit(allocator);
            self.* = res;
            return;
        }
        const mag: u64 = @intCast(exp);
        var res = Rational.zero;
        errdefer res.deinit(allocator);
        try res.num.pow(allocator, &a.num, mag);
        try res.den.pow(allocator, &a.den, mag);
        self.deinit(allocator);
        self.* = res;
    }
};
