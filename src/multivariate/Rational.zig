// SPDX-License-Identifier: MIT OR Apache-2.0
//! Sparse multivariate polynomials over `Q` (`chert.multivariate.Rational`).
//!
//! Stored with a single shared denominator `{ num: multivariate.Integer, den: Integer }`.

const std = @import("std");
const Allocator = std.mem.Allocator;
const IntegerCoeff = @import("../Integer.zig").Integer;
const RationalCoeff = @import("../Rational.zig").Rational;
const MPolyInt = @import("Integer.zig").Integer;
const MonomialOrder = @import("order.zig").MonomialOrder;

/// Sparse multivariate polynomial over `Q` (`chert.multivariate.Rational`).
pub const Rational = struct {
    num: MPolyInt,
    den: IntegerCoeff = .one,

    pub const Error = MPolyInt.Error;

    pub const Factorization = struct {
        content: RationalCoeff,
        factors: []MPolyInt.Factor,

        pub fn deinit(self: *Factorization, alloc: Allocator) void {
            self.content.deinit(alloc);
            for (self.factors) |*f| f.poly.deinit(alloc);
            if (self.factors.len > 0) alloc.free(self.factors);
            self.factors = &.{};
        }
    };

    pub fn initZero(nvars: u32, order: MonomialOrder) Rational {
        return .{ .num = MPolyInt.initZero(nvars, order), .den = .one };
    }

    pub inline fn len(self: Rational) usize {
        return self.num.len();
    }

    pub fn deinit(self: *Rational, alloc: Allocator) void {
        self.num.deinit(alloc);
        self.den.deinit(alloc);
        self.den = .one;
    }

    pub fn clone(self: *const Rational, alloc: Allocator) Allocator.Error!Rational {
        var n = try self.num.clone(alloc);
        errdefer n.deinit(alloc);
        const d = try self.den.clone(alloc);
        return .{ .num = n, .den = d };
    }

    fn canonicalize(self: *Rational, alloc: Allocator) Allocator.Error!void {
        if (self.num.isZero()) {
            self.den.deinit(alloc);
            self.den = .one;
            return;
        }
        if (self.den.isNegative()) {
            var nn = try self.num.neg(alloc);
            errdefer nn.deinit(alloc);
            var nd = try self.den.clone(alloc);
            errdefer nd.deinit(alloc);
            try nd.negate(alloc);
            self.num.deinit(alloc);
            self.den.deinit(alloc);
            self.num = nn;
            self.den = nd;
        }
        if (self.den.isOne()) return;

        var c = try self.num.content(alloc);
        defer c.deinit(alloc);
        var g = IntegerCoeff.zero;
        defer g.deinit(alloc);
        try g.gcd(alloc, &c, &self.den);
        if (!g.isOne()) {
            var new_num = self.num.divExactScalar(alloc, &g) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                else => unreachable,
            };
            errdefer new_num.deinit(alloc);
            var new_den = IntegerCoeff.zero;
            errdefer new_den.deinit(alloc);
            new_den.divExact(alloc, &self.den, &g) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                error.DivisionByZero => unreachable,
            };
            self.num.deinit(alloc);
            self.den.deinit(alloc);
            self.num = new_num;
            self.den = new_den;
        }
    }

    fn fromNumDenCanonical(alloc: Allocator, num: *MPolyInt, den: *IntegerCoeff) Allocator.Error!Rational {
        var res = Rational{ .num = num.*, .den = den.* };
        num.* = MPolyInt.initZero(res.num.nvars, res.num.order);
        den.* = .one;
        errdefer res.deinit(alloc);
        try res.canonicalize(alloc);
        return res;
    }

    pub fn fromIntegerMPoly(alloc: Allocator, p: *const MPolyInt) Allocator.Error!Rational {
        return .{ .num = try p.clone(alloc), .den = .one };
    }

    pub fn fromI64(alloc: Allocator, nvars: u32, order: MonomialOrder, c: i64) Allocator.Error!Rational {
        return .{ .num = try MPolyInt.fromI64(alloc, nvars, order, c), .den = .one };
    }

    pub fn fromTerms(
        alloc: Allocator,
        nvars: u32,
        order: MonomialOrder,
        coeffs_in: []const RationalCoeff,
        exps_flat: []const u64,
    ) Error!Rational {
        const nv: usize = nvars;
        if (exps_flat.len != coeffs_in.len * nv) return error.LengthMismatch;
        if (coeffs_in.len == 0) return initZero(nvars, order);

        var lcm_den = IntegerCoeff.one;
        errdefer lcm_den.deinit(alloc);
        for (coeffs_in) |*r| {
            if (r.isZero() or r.den.isOne()) continue;
            try lcm_den.lcm(alloc, &lcm_den, &r.den);
        }

        const int_coeffs = try alloc.alloc(IntegerCoeff, coeffs_in.len);
        @memset(int_coeffs, .zero);
        defer {
            for (int_coeffs) |*c| c.deinit(alloc);
            alloc.free(int_coeffs);
        }
        var scale_i = IntegerCoeff.zero;
        defer scale_i.deinit(alloc);
        for (coeffs_in, 0..) |*r, i| {
            if (r.isZero()) continue;
            scale_i.divExact(alloc, &lcm_den, &r.den) catch unreachable;
            try int_coeffs[i].mul(alloc, &r.num, &scale_i);
        }

        var num_p = try MPolyInt.fromTerms(alloc, nvars, order, int_coeffs, exps_flat);
        errdefer num_p.deinit(alloc);
        return fromNumDenCanonical(alloc, &num_p, &lcm_den);
    }

    pub inline fn isZero(self: Rational) bool {
        return self.num.isZero();
    }

    pub fn eql(self: *const Rational, other: *const Rational) bool {
        return self.den.eql(&other.den) and self.num.eql(&other.num);
    }

    pub fn neg(self: *const Rational, alloc: Allocator) Allocator.Error!Rational {
        if (self.isZero()) return initZero(self.num.nvars, self.num.order);
        var n = try self.num.neg(alloc);
        errdefer n.deinit(alloc);
        const d = try self.den.clone(alloc);
        return .{ .num = n, .den = d };
    }

    pub fn scale(self: *const Rational, alloc: Allocator, s: *const RationalCoeff) Allocator.Error!Rational {
        if (self.isZero() or s.isZero()) return initZero(self.num.nvars, self.num.order);
        var n = try self.num.scale(alloc, &s.num);
        errdefer n.deinit(alloc);
        var d = IntegerCoeff.zero;
        errdefer d.deinit(alloc);
        try d.mul(alloc, &self.den, &s.den);
        return fromNumDenCanonical(alloc, &n, &d);
    }

    fn addSubImpl(self: *const Rational, alloc: Allocator, other: *const Rational, comptime is_sub: bool) Error!Rational {
        if (self.num.nvars != other.num.nvars or self.num.order != other.num.order) return error.RingMismatch;
        if (other.isZero()) return self.clone(alloc);
        if (self.isZero()) return if (is_sub) other.neg(alloc) else other.clone(alloc);

        var g = IntegerCoeff.zero;
        defer g.deinit(alloc);
        try g.gcd(alloc, &self.den, &other.den);

        var d1 = IntegerCoeff.zero;
        defer d1.deinit(alloc);
        var d2 = IntegerCoeff.zero;
        defer d2.deinit(alloc);
        d1.divExact(alloc, &self.den, &g) catch unreachable;
        d2.divExact(alloc, &other.den, &g) catch unreachable;

        var a_s = try self.num.scale(alloc, &d2);
        defer a_s.deinit(alloc);
        var b_s = try other.num.scale(alloc, &d1);
        defer b_s.deinit(alloc);

        var sum_n = if (is_sub) try a_s.sub(alloc, &b_s) else try a_s.add(alloc, &b_s);
        errdefer sum_n.deinit(alloc);
        if (sum_n.isZero()) {
            sum_n.deinit(alloc);
            return initZero(self.num.nvars, self.num.order);
        }

        var den_p = IntegerCoeff.zero;
        errdefer den_p.deinit(alloc);
        try den_p.mul(alloc, &d1, &other.den);
        return fromNumDenCanonical(alloc, &sum_n, &den_p);
    }

    pub fn add(self: *const Rational, alloc: Allocator, other: *const Rational) Error!Rational {
        return self.addSubImpl(alloc, other, false);
    }

    pub fn sub(self: *const Rational, alloc: Allocator, other: *const Rational) Error!Rational {
        return self.addSubImpl(alloc, other, true);
    }

    pub fn mul(self: *const Rational, alloc: Allocator, other: *const Rational) Error!Rational {
        if (self.num.nvars != other.num.nvars or self.num.order != other.num.order) return error.RingMismatch;
        if (self.isZero() or other.isZero()) return initZero(self.num.nvars, self.num.order);
        var n = try self.num.mul(alloc, &other.num);
        errdefer n.deinit(alloc);
        var d = IntegerCoeff.zero;
        errdefer d.deinit(alloc);
        try d.mul(alloc, &self.den, &other.den);
        return fromNumDenCanonical(alloc, &n, &d);
    }

    pub fn pow(self: *const Rational, alloc: Allocator, exp: u64) Error!Rational {
        if (exp == 0) {
            const one_n = try MPolyInt.fromI64(alloc, self.num.nvars, self.num.order, 1);
            return .{ .num = one_n, .den = .one };
        }
        if (self.isZero()) return initZero(self.num.nvars, self.num.order);
        var n = try self.num.pow(alloc, exp);
        errdefer n.deinit(alloc);
        var d = IntegerCoeff.zero;
        errdefer d.deinit(alloc);
        try d.pow(alloc, &self.den, exp);
        return .{ .num = n, .den = d };
    }

    pub fn divExact(self: *const Rational, alloc: Allocator, divisor: *const Rational) Error!Rational {
        if (self.num.nvars != divisor.num.nvars or self.num.order != divisor.num.order) return error.RingMismatch;
        if (divisor.isZero()) return error.DivisionByZero;
        if (self.isZero()) return initZero(self.num.nvars, self.num.order);

        // (a_num / a_den) / (b_num / b_den):
        // Over Q[x...], divisor divides self iff pp(b_num) divides pp(a_num) over Z[x...]!
        var ppa = try self.num.primitivePart(alloc);
        defer ppa.deinit(alloc);
        var ppb = try divisor.num.primitivePart(alloc);
        defer ppb.deinit(alloc);

        var q_prim = try ppa.prim.divExact(alloc, &ppb.prim);
        errdefer q_prim.deinit(alloc);

        // Scale by (ppa.content * divisor.den) / (ppb.content * self.den)
        var s_num = IntegerCoeff.zero;
        defer s_num.deinit(alloc);
        try s_num.mul(alloc, &ppa.content, &divisor.den);
        var s_den = IntegerCoeff.zero;
        defer s_den.deinit(alloc);
        try s_den.mul(alloc, &ppb.content, &self.den);

        var n = try q_prim.scale(alloc, &s_num);
        q_prim.deinit(alloc);
        errdefer n.deinit(alloc);
        var d = try s_den.clone(alloc);
        errdefer d.deinit(alloc);
        return fromNumDenCanonical(alloc, &n, &d);
    }

    pub fn makeMonic(self: *const Rational, alloc: Allocator) Allocator.Error!Rational {
        if (self.isZero()) return initZero(self.num.nvars, self.num.order);
        var n = try self.num.clone(alloc);
        errdefer n.deinit(alloc);
        var d = try self.num.leadingCoeff().clone(alloc);
        errdefer d.deinit(alloc);
        return fromNumDenCanonical(alloc, &n, &d);
    }

    /// Monic greatest common divisor over `Q[x_0, ..., x_{n-1}]`.
    pub fn gcd(self: *const Rational, alloc: Allocator, other: *const Rational) Error!Rational {
        if (self.num.nvars != other.num.nvars or self.num.order != other.num.order) return error.RingMismatch;
        if (self.isZero()) return other.makeMonic(alloc);
        if (other.isZero()) return self.makeMonic(alloc);
        var g_int = try self.num.gcd(alloc, &other.num);
        defer g_int.deinit(alloc);
        var g_rat = try fromIntegerMPoly(alloc, &g_int);
        defer g_rat.deinit(alloc);
        return g_rat.makeMonic(alloc);
    }

    pub fn derivative(self: *const Rational, alloc: Allocator, var_idx: u32) Error!Rational {
        var dn = try self.num.derivative(alloc, var_idx);
        errdefer dn.deinit(alloc);
        if (dn.isZero()) return initZero(self.num.nvars, self.num.order);
        var d = try self.den.clone(alloc);
        errdefer d.deinit(alloc);
        return fromNumDenCanonical(alloc, &dn, &d);
    }

    pub fn squareFree(self: *const Rational, alloc: Allocator) Error!Factorization {
        if (self.isZero()) return .{ .content = .zero, .factors = &.{} };
        var sqf_int = try self.num.squareFree(alloc);
        errdefer sqf_int.deinit(alloc);
        const content = RationalCoeff.initFromIntegers(alloc, &sqf_int.content, &self.den) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            error.DivisionByZero => unreachable,
        };
        const factors = sqf_int.factors;
        sqf_int.factors = &.{};
        sqf_int.content.deinit(alloc);
        return .{ .content = content, .factors = factors };
    }

    /// Complete irreducible factorization of `self` over `Q[x_0, ..., x_{n-1}]`.
    pub fn factor(self: *const Rational, alloc: Allocator) Error!Factorization {
        return @import("factor.zig").factorRat(alloc, self);
    }

    /// Exact normal form (canonical remainder) of `self` modulo `basis` in `self.num.order`.
    pub fn normalForm(self: *const Rational, alloc: Allocator, basis: []const Rational) Error!Rational {
        return @import("groebner.zig").normalForm(alloc, self, basis);
    }
};
