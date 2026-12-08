// SPDX-License-Identifier: MIT OR Apache-2.0
//! Dense univariate polynomials over `Q` (`chert.polynomial.Rational`), truncated power series,
//! and classical orthogonal polynomials.
//!
//! ## Representation & Invariants
//! - Stored with a single shared denominator: `{ num: polynomial.Integer, den: Integer }`.
//! - `den > 0`, `gcd(content(num), den) == 1`, and `num.isZero() => den.isOne()`.

const std = @import("std");
const Allocator = std.mem.Allocator;
const IntegerCoeff = @import("../Integer.zig").Integer;
const RationalCoeff = @import("../Rational.zig").Rational;
const PolyInt = @import("Integer.zig").Integer;

/// Dense univariate polynomial over `Q` (`chert.polynomial.Rational`).
pub const Rational = struct {
    num: PolyInt = .initZero(),
    den: IntegerCoeff = .one,

    pub const Error = Allocator.Error || error{
        DivisionByZero,
        NotInvertible,
        NonExactDivision,
        InvalidSeriesConstant,
    };

    pub const DivRem = struct {
        q: Rational,
        r: Rational,

        pub fn deinit(self: *DivRem, alloc: Allocator) void {
            self.q.deinit(alloc);
            self.r.deinit(alloc);
        }
    };

    pub const GcdExt = struct {
        g: Rational,
        s: Rational,
        t: Rational,

        pub fn deinit(self: *GcdExt, alloc: Allocator) void {
            self.g.deinit(alloc);
            self.s.deinit(alloc);
            self.t.deinit(alloc);
        }
    };

    pub const Factorization = struct {
        /// Signed rational content (`self == content * prod(f.poly ^ f.exp)`).
        content: RationalCoeff,
        /// Primitive `polynomial.Integer` factors with `lc > 0`, sorted canonically.
        factors: []PolyInt.Factor,

        pub fn deinit(self: *Factorization, alloc: Allocator) void {
            self.content.deinit(alloc);
            for (self.factors) |*f| f.poly.deinit(alloc);
            if (self.factors.len > 0) alloc.free(self.factors);
            self.factors = &.{};
        }
    };

    pub const SinCos = struct {
        sin: Rational,
        cos: Rational,

        pub fn deinit(self: *SinCos, alloc: Allocator) void {
            self.sin.deinit(alloc);
            self.cos.deinit(alloc);
        }
    };

    // -------------------------------------------------------------------------
    // Lifecycle, normalization & constructors
    // -------------------------------------------------------------------------

    pub fn initZero() Rational {
        return .{ .num = .initZero(), .den = .one };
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
            var neg_num = try self.num.neg(alloc);
            errdefer neg_num.deinit(alloc);
            var neg_den = try self.den.clone(alloc);
            errdefer neg_den.deinit(alloc);
            try neg_den.negate(alloc);
            self.num.deinit(alloc);
            self.den.deinit(alloc);
            self.num = neg_num;
            self.den = neg_den;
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

    fn fromNumDenCanonical(alloc: Allocator, num: *PolyInt, den: *IntegerCoeff) Allocator.Error!Rational {
        var res = Rational{ .num = num.*, .den = den.* };
        num.* = .initZero();
        den.* = .one;
        errdefer res.deinit(alloc);
        try res.canonicalize(alloc);
        return res;
    }

    pub fn fromIntegerPoly(alloc: Allocator, p: *const PolyInt) Allocator.Error!Rational {
        return .{ .num = try p.clone(alloc), .den = .one };
    }

    pub fn fromI64(alloc: Allocator, c: i64) Allocator.Error!Rational {
        return .{ .num = try PolyInt.fromI64(alloc, c), .den = .one };
    }

    pub fn fromConstant(alloc: Allocator, c: *const RationalCoeff) Allocator.Error!Rational {
        if (c.isZero()) return initZero();
        var n = try PolyInt.fromConstant(alloc, &c.num);
        errdefer n.deinit(alloc);
        const d = try c.den.clone(alloc);
        return .{ .num = n, .den = d };
    }

    pub fn fromI64Slice(alloc: Allocator, raw: []const i64) Allocator.Error!Rational {
        return .{ .num = try PolyInt.fromI64Slice(alloc, raw), .den = .one };
    }

    pub fn fromRationalSlice(alloc: Allocator, raw: []const RationalCoeff) Allocator.Error!Rational {
        var len = raw.len;
        while (len > 0 and raw[len - 1].isZero()) len -= 1;
        if (len == 0) return initZero();

        // Compute LCM of all denominators.
        var lcm_den = IntegerCoeff.one;
        errdefer lcm_den.deinit(alloc);
        for (raw[0..len]) |*r| {
            if (r.isZero() or r.den.isOne()) continue;
            try lcm_den.lcm(alloc, &lcm_den, &r.den);
        }

        const buf = try alloc.alloc(IntegerCoeff, len);
        @memset(buf, .zero);
        errdefer {
            for (buf) |*x| x.deinit(alloc);
            alloc.free(buf);
        }
        var scale_i = IntegerCoeff.zero;
        defer scale_i.deinit(alloc);
        for (0..len) |i| {
            if (raw[i].isZero()) continue;
            scale_i.divExact(alloc, &lcm_den, &raw[i].den) catch unreachable;
            try buf[i].mul(alloc, &raw[i].num, &scale_i);
        }
        var num_p = PolyInt{ .coeffs = buf };
        return fromNumDenCanonical(alloc, &num_p, &lcm_den);
    }

    // -------------------------------------------------------------------------
    // Queries & conversions
    // -------------------------------------------------------------------------

    pub inline fn isZero(self: Rational) bool {
        return self.num.isZero();
    }

    pub inline fn isOne(self: Rational) bool {
        return self.num.isOne() and self.den.isOne();
    }

    pub inline fn isMonic(self: Rational) bool {
        if (self.num.isZero()) return false;
        return self.num.leadingCoeff().eql(&self.den);
    }

    pub inline fn degree(self: Rational) ?usize {
        return self.num.degree();
    }

    pub fn coeff(self: *const Rational, alloc: Allocator, i: usize) Allocator.Error!RationalCoeff {
        if (i >= self.num.coeffs.len or self.num.coeffs[i].isZero()) return .zero;
        return RationalCoeff.initFromIntegers(alloc, &self.num.coeffs[i], &self.den) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            error.DivisionByZero => unreachable,
        };
    }

    pub inline fn isConstant(self: Rational) bool {
        return self.num.coeffs.len <= 1;
    }

    /// Deterministic canonical 64-bit hash over `self`.
    pub fn hash(self: *const Rational) u64 {
        var h = self.num.hash();
        var scratch: [1]@import("lump").Limb = undefined;
        const big = self.den.asBig(&scratch);
        for (big.limbs()) |w| h = (h ^ w) *% 0x100000001b3;
        return h;
    }

    pub fn leadingCoeff(self: *const Rational, alloc: Allocator) Allocator.Error!RationalCoeff {
        if (self.num.isZero()) return .zero;
        return self.coeff(alloc, self.num.coeffs.len - 1);
    }

    pub fn eql(self: Rational, other: Rational) bool {
        return self.den.eql(&other.den) and self.num.eql(other.num);
    }

    fn toRationalSlice(self: *const Rational, alloc: Allocator) Allocator.Error![]RationalCoeff {
        const buf = try alloc.alloc(RationalCoeff, self.num.coeffs.len);
        @memset(buf, .zero);
        errdefer {
            for (buf) |*r| r.deinit(alloc);
            alloc.free(buf);
        }
        for (0..self.num.coeffs.len) |i| {
            buf[i] = try self.coeff(alloc, i);
        }
        return buf;
    }

    fn freeRationalSlice(alloc: Allocator, slice: []RationalCoeff) void {
        for (slice) |*r| r.deinit(alloc);
        alloc.free(slice);
    }

    // -------------------------------------------------------------------------
    // Arithmetic
    // -------------------------------------------------------------------------

    pub fn neg(self: *const Rational, alloc: Allocator) Allocator.Error!Rational {
        if (self.isZero()) return initZero();
        var n = try self.num.neg(alloc);
        errdefer n.deinit(alloc);
        const d = try self.den.clone(alloc);
        return .{ .num = n, .den = d };
    }

    pub fn scale(self: *const Rational, alloc: Allocator, scalar: *const RationalCoeff) Allocator.Error!Rational {
        if (self.isZero() or scalar.isZero()) return initZero();
        var n = try self.num.scale(alloc, &scalar.num);
        errdefer n.deinit(alloc);
        var d = IntegerCoeff.zero;
        errdefer d.deinit(alloc);
        try d.mul(alloc, &self.den, &scalar.den);
        return fromNumDenCanonical(alloc, &n, &d);
    }

    fn addSubImpl(self: *const Rational, alloc: Allocator, other: *const Rational, comptime is_sub: bool) Allocator.Error!Rational {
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

        var a_scaled = try self.num.scale(alloc, &d2);
        defer a_scaled.deinit(alloc);
        var b_scaled = try other.num.scale(alloc, &d1);
        defer b_scaled.deinit(alloc);

        var num_sum = if (is_sub)
            try a_scaled.sub(alloc, &b_scaled)
        else
            try a_scaled.add(alloc, &b_scaled);
        errdefer num_sum.deinit(alloc);

        if (num_sum.isZero()) {
            num_sum.deinit(alloc);
            return initZero();
        }

        var den_prod = IntegerCoeff.zero;
        errdefer den_prod.deinit(alloc);
        try den_prod.mul(alloc, &d1, &other.den);

        return fromNumDenCanonical(alloc, &num_sum, &den_prod);
    }

    pub fn add(self: *const Rational, alloc: Allocator, other: *const Rational) Allocator.Error!Rational {
        return self.addSubImpl(alloc, other, false);
    }

    pub fn sub(self: *const Rational, alloc: Allocator, other: *const Rational) Allocator.Error!Rational {
        return self.addSubImpl(alloc, other, true);
    }

    pub fn mul(self: *const Rational, alloc: Allocator, other: *const Rational) Allocator.Error!Rational {
        if (self.isZero() or other.isZero()) return initZero();
        var n = try self.num.mul(alloc, &other.num);
        errdefer n.deinit(alloc);
        var d = IntegerCoeff.zero;
        errdefer d.deinit(alloc);
        try d.mul(alloc, &self.den, &other.den);
        return fromNumDenCanonical(alloc, &n, &d);
    }

    pub fn shiftLeft(self: *const Rational, alloc: Allocator, k: usize) Allocator.Error!Rational {
        if (self.isZero()) return initZero();
        var n = try self.num.shiftLeft(alloc, k);
        errdefer n.deinit(alloc);
        const d = try self.den.clone(alloc);
        return .{ .num = n, .den = d };
    }

    pub fn shiftRight(self: *const Rational, alloc: Allocator, k: usize) Allocator.Error!Rational {
        var n = try self.num.shiftRight(alloc, k);
        errdefer n.deinit(alloc);
        if (n.isZero()) return initZero();
        var d = try self.den.clone(alloc);
        errdefer d.deinit(alloc);
        return fromNumDenCanonical(alloc, &n, &d);
    }

    pub fn truncate(self: *const Rational, alloc: Allocator, n_terms: usize) Allocator.Error!Rational {
        var n = try self.num.truncate(alloc, n_terms);
        errdefer n.deinit(alloc);
        if (n.isZero()) return initZero();
        var d = try self.den.clone(alloc);
        errdefer d.deinit(alloc);
        return fromNumDenCanonical(alloc, &n, &d);
    }

    /// Reciprocal polynomial `x^n * self(1/x)`.
    pub fn reverse(self: *const Rational, alloc: Allocator, n: usize) Allocator.Error!Rational {
        var num_rev = try self.num.reverse(alloc, n);
        errdefer num_rev.deinit(alloc);
        if (num_rev.isZero()) return initZero();
        var d = try self.den.clone(alloc);
        errdefer d.deinit(alloc);
        return fromNumDenCanonical(alloc, &num_rev, &d);
    }

    pub fn pow(self: *const Rational, alloc: Allocator, exp: u64) Allocator.Error!Rational {
        if (exp == 0) return fromI64(alloc, 1);
        if (self.isZero()) return initZero();
        var n = try self.num.pow(alloc, exp);
        errdefer n.deinit(alloc);
        var d = IntegerCoeff.zero;
        errdefer d.deinit(alloc);
        try d.pow(alloc, &self.den, exp);
        // Since gcd(content(num), den) == 1, num^exp / den^exp is already canonical!
        return .{ .num = n, .den = d };
    }

    pub fn makeMonic(self: *const Rational, alloc: Allocator) Allocator.Error!Rational {
        if (self.isZero()) return initZero();
        var n = try self.num.clone(alloc);
        errdefer n.deinit(alloc);
        var d = try self.num.leadingCoeff().clone(alloc);
        errdefer d.deinit(alloc);
        return fromNumDenCanonical(alloc, &n, &d);
    }

    // -------------------------------------------------------------------------
    // Division, GCD, XGCD, Resultant, Calculus, Composition, Factorization
    // -------------------------------------------------------------------------

    pub fn divRem(self: *const Rational, alloc: Allocator, divisor: *const Rational) Error!DivRem {
        if (divisor.isZero()) return error.DivisionByZero;
        if (self.num.coeffs.len < divisor.num.coeffs.len) {
            return .{ .q = initZero(), .r = try self.clone(alloc) };
        }
        const d_deg = divisor.num.coeffs.len - 1;
        const q_len = self.num.coeffs.len - d_deg;

        const r_buf = try self.toRationalSlice(alloc);
        defer freeRationalSlice(alloc, r_buf);
        const d_buf = try divisor.toRationalSlice(alloc);
        defer freeRationalSlice(alloc, d_buf);

        const q_buf = try alloc.alloc(RationalCoeff, q_len);
        @memset(q_buf, .zero);
        defer freeRationalSlice(alloc, q_buf);

        var lc_inv = RationalCoeff.zero;
        defer lc_inv.deinit(alloc);
        lc_inv.inv(alloc, &d_buf[d_deg]) catch unreachable;

        var i: usize = q_len;
        while (i > 0) {
            i -= 1;
            if (r_buf[i + d_deg].isZero()) continue;
            try q_buf[i].mul(alloc, &r_buf[i + d_deg], &lc_inv);
            r_buf[i + d_deg].deinit(alloc);
            r_buf[i + d_deg] = .zero;
            for (0..d_deg) |j| {
                if (d_buf[j].isZero()) continue;
                try r_buf[i + j].subMul(alloc, &q_buf[i], &d_buf[j]);
            }
        }

        var q = try fromRationalSlice(alloc, q_buf);
        errdefer q.deinit(alloc);
        const r = try fromRationalSlice(alloc, r_buf[0..d_deg]);
        return .{ .q = q, .r = r };
    }

    pub fn divExact(self: *const Rational, alloc: Allocator, divisor: *const Rational) Error!Rational {
        var qr = try self.divRem(alloc, divisor);
        defer qr.r.deinit(alloc);
        errdefer qr.q.deinit(alloc);
        if (!qr.r.isZero()) return error.NonExactDivision;
        const q = qr.q;
        qr.q = initZero();
        return q;
    }

    /// Monic greatest common divisor over `Q[x]` (`gcd(0, 0) = 0`).
    pub fn gcd(self: *const Rational, alloc: Allocator, other: *const Rational) Allocator.Error!Rational {
        if (self.isZero()) return other.makeMonic(alloc);
        if (other.isZero()) return self.makeMonic(alloc);
        var g_int = try self.num.gcd(alloc, &other.num);
        defer g_int.deinit(alloc);
        var g_rat = try fromIntegerPoly(alloc, &g_int);
        defer g_rat.deinit(alloc);
        return g_rat.makeMonic(alloc);
    }

    /// Monic least common multiple of `self` and `other` in `Q[x]` (`0` if either is `0`).
    pub fn lcm(self: *const Rational, alloc: Allocator, other: *const Rational) Allocator.Error!Rational {
        if (self.isZero() or other.isZero()) return initZero();
        var l_int = try self.num.lcm(alloc, &other.num);
        defer l_int.deinit(alloc);
        var l_rat = try fromIntegerPoly(alloc, &l_int);
        defer l_rat.deinit(alloc);
        return l_rat.makeMonic(alloc);
    }

    /// Extended Euclidean algorithm over `Q[x]`: `g` is monic and `self*s + other*t == g`.
    pub fn gcdExt(self: *const Rational, alloc: Allocator, other: *const Rational) Allocator.Error!GcdExt {
        var old_r = try self.clone(alloc);
        errdefer old_r.deinit(alloc);
        var r = try other.clone(alloc);
        defer r.deinit(alloc);

        var old_s = try fromI64(alloc, 1);
        errdefer old_s.deinit(alloc);
        var s = initZero();
        defer s.deinit(alloc);

        var old_t = initZero();
        errdefer old_t.deinit(alloc);
        var t = try fromI64(alloc, 1);
        defer t.deinit(alloc);

        while (!r.isZero()) {
            var qr = old_r.divRem(alloc, &r) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                else => unreachable,
            };
            defer qr.deinit(alloc);

            old_r.deinit(alloc);
            old_r = r;
            r = qr.r;
            qr.r = initZero();

            var qs = try qr.q.mul(alloc, &s);
            defer qs.deinit(alloc);
            const next_s = try old_s.sub(alloc, &qs);
            old_s.deinit(alloc);
            old_s = s;
            s = next_s;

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
        var lc = try old_r.leadingCoeff(alloc);
        defer lc.deinit(alloc);
        if (lc.isOne()) {
            return .{ .g = old_r, .s = old_s, .t = old_t };
        }
        var lc_inv = RationalCoeff.zero;
        defer lc_inv.deinit(alloc);
        lc_inv.inv(alloc, &lc) catch unreachable;

        var g_m = try old_r.scale(alloc, &lc_inv);
        errdefer g_m.deinit(alloc);
        var s_m = try old_s.scale(alloc, &lc_inv);
        errdefer s_m.deinit(alloc);
        const t_m = try old_t.scale(alloc, &lc_inv);

        old_r.deinit(alloc);
        old_s.deinit(alloc);
        old_t.deinit(alloc);
        return .{ .g = g_m, .s = s_m, .t = t_m };
    }

    pub fn resultant(self: *const Rational, alloc: Allocator, other: *const Rational) Allocator.Error!RationalCoeff {
        if (self.isZero() or other.isZero()) return .zero;
        const m = self.degree().?;
        const n = other.degree().?;
        if (m == 0 and n == 0) return .one;

        var res_num = try self.num.resultant(alloc, &other.num);
        defer res_num.deinit(alloc);
        if (res_num.isZero()) return .zero;

        var da_n = IntegerCoeff.zero;
        defer da_n.deinit(alloc);
        var db_m = IntegerCoeff.zero;
        defer db_m.deinit(alloc);
        try da_n.pow(alloc, &self.den, @intCast(n));
        try db_m.pow(alloc, &other.den, @intCast(m));
        var res_den = IntegerCoeff.zero;
        defer res_den.deinit(alloc);
        try res_den.mul(alloc, &da_n, &db_m);

        return RationalCoeff.initFromIntegers(alloc, &res_num, &res_den) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            error.DivisionByZero => unreachable,
        };
    }

    pub fn derivative(self: *const Rational, alloc: Allocator) Allocator.Error!Rational {
        var dn = try self.num.derivative(alloc);
        errdefer dn.deinit(alloc);
        if (dn.isZero()) return initZero();
        var d = try self.den.clone(alloc);
        errdefer d.deinit(alloc);
        return fromNumDenCanonical(alloc, &dn, &d);
    }

    /// `order`-th formal derivative `d^order / dx^order (self)`.
    pub fn derivativeOrder(self: *const Rational, alloc: Allocator, order: usize) Allocator.Error!Rational {
        var dn = try self.num.derivativeOrder(alloc, order);
        errdefer dn.deinit(alloc);
        if (dn.isZero()) return initZero();
        var d = try self.den.clone(alloc);
        errdefer d.deinit(alloc);
        return fromNumDenCanonical(alloc, &dn, &d);
    }

    /// Exact Taylor shift `self(x + c)` for rational `c`.
    pub fn taylorShift(self: *const Rational, alloc: Allocator, c: *const RationalCoeff) Allocator.Error!Rational {
        if (self.num.coeffs.len <= 1 or c.isZero()) return self.clone(alloc);
        if (c.den.isOne()) {
            var n_sh = try self.num.taylorShift(alloc, &c.num);
            errdefer n_sh.deinit(alloc);
            var d = try self.den.clone(alloc);
            errdefer d.deinit(alloc);
            return fromNumDenCanonical(alloc, &n_sh, &d);
        }
        var lin = try fromRationalSlice(alloc, &.{ c.*, RationalCoeff.one });
        defer lin.deinit(alloc);
        return self.compose(alloc, &lin);
    }

    /// Evaluate `self(x)` in IEEE-754 `f64` via Horner's method.
    pub fn evalDouble(self: *const Rational, alloc: Allocator, x: f64) Allocator.Error!f64 {
        if (self.isZero()) return 0.0;
        const n_val = self.num.evalDouble(x);
        const d_val = self.den.toFloat64();
        if (std.math.isFinite(n_val) and std.math.isFinite(d_val) and d_val != 0.0) {
            return n_val / d_val;
        }
        var acc: f64 = 0.0;
        var i: usize = self.num.coeffs.len;
        while (i > 0) {
            i -= 1;
            var ci = try self.coeff(alloc, i);
            defer ci.deinit(alloc);
            const cf = try ci.toFloat64(alloc);
            acc = acc * x + cf;
        }
        return acc;
    }

    /// Format as a human-readable polynomial string in `x` (caller frees slice).
    pub fn toStringAlloc(self: *const Rational, alloc: Allocator, base: i8) (Allocator.Error || IntegerCoeff.BaseError)![]u8 {
        if (self.isZero()) return alloc.dupe(u8, "0");
        if (self.den.isOne()) return self.num.toStringAlloc(alloc, base);
        var out: std.ArrayList(u8) = .empty;
        errdefer out.deinit(alloc);
        var first = true;
        var i: usize = self.num.coeffs.len;
        while (i > 0) {
            i -= 1;
            if (self.num.coeffs[i].isZero()) continue;
            var ci = try self.coeff(alloc, i);
            defer ci.deinit(alloc);
            const is_neg = ci.isNegative();
            if (is_neg) try ci.negate(alloc);

            if (first) {
                if (is_neg) try out.append(alloc, '-');
                first = false;
            } else {
                try out.appendSlice(alloc, if (is_neg) " - " else " + ");
            }
            if (i == 0 or !ci.isOne()) {
                const cs = try ci.toStringAlloc(alloc, base);
                defer alloc.free(cs);
                try out.appendSlice(alloc, cs);
                if (i > 0) try out.append(alloc, '*');
            }
            if (i == 1) {
                try out.append(alloc, 'x');
            } else if (i > 1) {
                const es = try std.fmt.allocPrint(alloc, "x^{d}", .{i});
                defer alloc.free(es);
                try out.appendSlice(alloc, es);
            }
        }
        return out.toOwnedSlice(alloc);
    }

    /// Formal antiderivative with constant term `0`.
    pub fn integral(self: *const Rational, alloc: Allocator) Allocator.Error!Rational {
        if (self.isZero()) return initZero();
        const out_len = self.num.coeffs.len + 1;
        const buf = try alloc.alloc(RationalCoeff, out_len);
        @memset(buf, .zero);
        defer freeRationalSlice(alloc, buf);

        for (0..self.num.coeffs.len) |i| {
            if (self.num.coeffs[i].isZero()) continue;
            var den_i = try IntegerCoeff.initU64(alloc, @intCast(i + 1));
            defer den_i.deinit(alloc);
            try den_i.mul(alloc, &den_i, &self.den);
            buf[i + 1] = RationalCoeff.initFromIntegers(alloc, &self.num.coeffs[i], &den_i) catch unreachable;
        }
        return fromRationalSlice(alloc, buf);
    }

    pub fn eval(self: *const Rational, alloc: Allocator, x: *const RationalCoeff) Allocator.Error!RationalCoeff {
        if (self.isZero()) return .zero;
        const n = self.num.coeffs.len;
        // Horner over Q
        var acc = try self.coeff(alloc, n - 1);
        errdefer acc.deinit(alloc);
        var i: usize = n - 1;
        while (i > 0) {
            i -= 1;
            try acc.mul(alloc, &acc, x);
            if (!self.num.coeffs[i].isZero()) {
                var ci = try self.coeff(alloc, i);
                defer ci.deinit(alloc);
                try acc.add(alloc, &acc, &ci);
            }
        }
        return acc;
    }

    pub fn compose(self: *const Rational, alloc: Allocator, g: *const Rational) Allocator.Error!Rational {
        if (self.isZero()) return initZero();
        const n = self.num.coeffs.len;
        var c_last = try self.coeff(alloc, n - 1);
        defer c_last.deinit(alloc);
        var acc = try fromConstant(alloc, &c_last);
        errdefer acc.deinit(alloc);
        var i: usize = n - 1;
        while (i > 0) {
            i -= 1;
            const prod = try acc.mul(alloc, g);
            acc.deinit(alloc);
            acc = prod;
            if (!self.num.coeffs[i].isZero()) {
                var ci = try self.coeff(alloc, i);
                defer ci.deinit(alloc);
                var cp = try fromConstant(alloc, &ci);
                defer cp.deinit(alloc);
                const next = try acc.add(alloc, &cp);
                acc.deinit(alloc);
                acc = next;
            }
        }
        return acc;
    }

    pub fn isSquareFree(self: *const Rational, alloc: Allocator) Allocator.Error!bool {
        if (self.isZero()) return false;
        if (self.num.coeffs.len <= 2) return true;
        var df = try self.num.derivative(alloc);
        defer df.deinit(alloc);
        var g = try self.num.gcd(alloc, &df);
        defer g.deinit(alloc);
        return g.degree().? == 0;
    }

    pub fn squareFree(self: *const Rational, alloc: Allocator) Allocator.Error!Factorization {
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

    /// Canonical factorization: `self == content * prod(f.poly ^ f.exp)` where `content` is
    /// a `Rational` and each `f.poly` is a primitive `polynomial.Integer` with `lc > 0`.
    pub fn factor(self: *const Rational, alloc: Allocator) Allocator.Error!Factorization {
        if (self.isZero()) return .{ .content = .zero, .factors = &.{} };
        var fac_int = try self.num.factor(alloc);
        errdefer fac_int.deinit(alloc);
        const content = RationalCoeff.initFromIntegers(alloc, &fac_int.content, &self.den) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            error.DivisionByZero => unreachable,
        };
        const factors = fac_int.factors;
        fac_int.factors = &.{};
        fac_int.content.deinit(alloc);
        return .{ .content = content, .factors = factors };
    }

    // -------------------------------------------------------------------------
    // Truncated Power Series (modulo x^n)
    // -------------------------------------------------------------------------

    pub fn mulLow(self: *const Rational, alloc: Allocator, other: *const Rational, n: usize) Allocator.Error!Rational {
        if (n == 0 or self.isZero() or other.isZero()) return initZero();
        var a_tr = try self.num.truncate(alloc, n);
        defer a_tr.deinit(alloc);
        var b_tr = try other.num.truncate(alloc, n);
        defer b_tr.deinit(alloc);
        var prod = try a_tr.mul(alloc, &b_tr);
        defer prod.deinit(alloc);
        var prod_tr = try prod.truncate(alloc, n);
        errdefer prod_tr.deinit(alloc);
        if (prod_tr.isZero()) return initZero();

        var d = IntegerCoeff.zero;
        errdefer d.deinit(alloc);
        try d.mul(alloc, &self.den, &other.den);
        return fromNumDenCanonical(alloc, &prod_tr, &d);
    }

    /// Multiplicative series inverse `1 / self mod x^n` via quadratic Newton iteration.
    pub fn invSeries(self: *const Rational, alloc: Allocator, n: usize) Error!Rational {
        if (n == 0) return initZero();
        var c0 = try self.coeff(alloc, 0);
        defer c0.deinit(alloc);
        if (c0.isZero()) return error.NotInvertible;

        var c0_inv = RationalCoeff.zero;
        defer c0_inv.deinit(alloc);
        c0_inv.inv(alloc, &c0) catch unreachable;

        var g = try fromConstant(alloc, &c0_inv);
        errdefer g.deinit(alloc);
        var two = try fromI64(alloc, 2);
        defer two.deinit(alloc);

        var k: usize = 1;
        while (k < n) {
            const k2 = @min(2 * k, n);
            var fg = try self.mulLow(alloc, &g, k2);
            defer fg.deinit(alloc);
            var two_minus_fg = try two.sub(alloc, &fg);
            defer two_minus_fg.deinit(alloc);
            const next_g = try g.mulLow(alloc, &two_minus_fg, k2);
            g.deinit(alloc);
            g = next_g;
            k = k2;
        }
        return g;
    }

    /// Series division `self / divisor mod x^n`.
    pub fn divSeries(self: *const Rational, alloc: Allocator, divisor: *const Rational, n: usize) Error!Rational {
        if (n == 0) return initZero();
        var inv_d = try divisor.invSeries(alloc, n);
        defer inv_d.deinit(alloc);
        return self.mulLow(alloc, &inv_d, n);
    }

    /// Formal logarithm `log(self) mod x^n` (requires `self(0) == 1`).
    pub fn logSeries(self: *const Rational, alloc: Allocator, n: usize) Error!Rational {
        if (n == 0) return initZero();
        var c0 = try self.coeff(alloc, 0);
        defer c0.deinit(alloc);
        if (!c0.isOne()) return error.InvalidSeriesConstant;
        if (n == 1) return initZero();

        var f_tr = try self.truncate(alloc, n);
        defer f_tr.deinit(alloc);
        var df = try f_tr.derivative(alloc);
        defer df.deinit(alloc);
        var q = try df.divSeries(alloc, &f_tr, n - 1);
        defer q.deinit(alloc);
        return q.integral(alloc);
    }

    /// Fast exact integer differential-equation recurrence for `exp(self) mod x^n` when `n <= 128`:
    /// writes `exp(F/d) = sum_{k=0}^{n-1} b_k / (d^k * k!) * x^k` with zero divisions/GCDs in the loop.
    fn expSeriesRecurrence(self: *const Rational, alloc: Allocator, n: usize) Allocator.Error!Rational {
        if (n == 1) return fromI64(alloc, 1);
        const m = @min(self.num.coeffs.len -| 1, n - 1);
        if (m == 0) return fromI64(alloc, 1);

        // Precompute w[j] = j * c_j * d^(j - 1) for j = 1..m.
        const w = try alloc.alloc(IntegerCoeff, m + 1);
        @memset(w, .zero);
        defer {
            for (w) |*c| c.deinit(alloc);
            alloc.free(w);
        }
        var d_pow = IntegerCoeff.one;
        defer d_pow.deinit(alloc);
        var j_int = IntegerCoeff.zero;
        defer j_int.deinit(alloc);
        for (1..m + 1) |j| {
            if (!self.num.coeffs[j].isZero()) {
                try j_int.setU64(alloc, @intCast(j));
                try w[j].mul(alloc, &self.num.coeffs[j], &j_int);
                if (!d_pow.isOne()) try w[j].mul(alloc, &w[j], &d_pow);
            }
            if (j < m and !self.den.isOne()) {
                try d_pow.mul(alloc, &d_pow, &self.den);
            }
        }

        const b = try alloc.alloc(IntegerCoeff, n);
        @memset(b, .zero);
        defer {
            for (b) |*c| c.deinit(alloc);
            alloc.free(b);
        }
        b[0] = .one;

        var ff = IntegerCoeff.one;
        defer ff.deinit(alloc);
        var term = IntegerCoeff.zero;
        defer term.deinit(alloc);
        var kmj = IntegerCoeff.zero;
        defer kmj.deinit(alloc);

        for (1..n) |k| {
            const lim = @min(k, m);
            try ff.setI64(alloc, 1);
            for (1..lim + 1) |j| {
                if (j > 1) {
                    try kmj.setU64(alloc, @intCast(k - j + 1));
                    try ff.mul(alloc, &ff, &kmj);
                }
                if (w[j].isZero() or b[k - j].isZero()) continue;
                try term.mul(alloc, &w[j], &ff);
                try b[k].addMul(alloc, &term, &b[k - j]);
            }
        }

        // Convert b_k / (d^k * k!) to shared denominator D = d^(n-1) * (n-1)!:
        // num[k] = b_k * d^(n - 1 - k) * ((n - 1)! / k!).
        const num_buf = try alloc.alloc(IntegerCoeff, n);
        @memset(num_buf, .zero);
        var num_owned: ?[]IntegerCoeff = num_buf;
        errdefer if (num_owned) |buf| {
            for (buf) |*c| c.deinit(alloc);
            alloc.free(buf);
        };

        var scale_k = IntegerCoeff.one;
        defer scale_k.deinit(alloc);
        var k_int = IntegerCoeff.zero;
        defer k_int.deinit(alloc);

        var idx: usize = n;
        while (idx > 0) {
            idx -= 1;
            if (!b[idx].isZero()) {
                try num_buf[idx].mul(alloc, &b[idx], &scale_k);
            }
            if (idx > 0) {
                try k_int.setU64(alloc, @intCast(idx));
                try scale_k.mul(alloc, &scale_k, &k_int);
                if (!self.den.isOne()) try scale_k.mul(alloc, &scale_k, &self.den);
            }
        }
        // Now scale_k == d^(n - 1) * (n - 1)!
        var den_out = try scale_k.clone(alloc);
        errdefer den_out.deinit(alloc);

        // Normalize trailing zeros of num_buf and wrap into PolyInt.
        var out_len = n;
        while (out_len > 0 and num_buf[out_len - 1].isZero()) {
            out_len -= 1;
            num_buf[out_len].deinit(alloc);
        }
        var poly_num = PolyInt.initZero();
        if (out_len == 0) {
            alloc.free(num_buf);
            num_owned = null;
        } else if (out_len < n) {
            const shrunk = alloc.realloc(num_buf, out_len) catch {
                const copy = try alloc.alloc(IntegerCoeff, out_len);
                for (0..out_len) |i| {
                    copy[i] = num_buf[i];
                    num_buf[i] = .zero;
                }
                alloc.free(num_buf);
                num_owned = null;
                poly_num = .{ .coeffs = copy };
                return fromNumDenCanonical(alloc, &poly_num, &den_out);
            };
            num_owned = null;
            poly_num = .{ .coeffs = shrunk };
        } else {
            num_owned = null;
            poly_num = .{ .coeffs = num_buf };
        }
        errdefer poly_num.deinit(alloc);
        return fromNumDenCanonical(alloc, &poly_num, &den_out);
    }

    /// Formal exponential `exp(self) mod x^n` (requires `self(0) == 0`).
    pub fn expSeries(self: *const Rational, alloc: Allocator, n: usize) Error!Rational {
        if (n == 0) return initZero();
        var c0 = try self.coeff(alloc, 0);
        defer c0.deinit(alloc);
        if (!c0.isZero()) return error.InvalidSeriesConstant;
        if (n <= 128) return self.expSeriesRecurrence(alloc, n);

        var g = try fromI64(alloc, 1);
        errdefer g.deinit(alloc);
        var one = try fromI64(alloc, 1);
        defer one.deinit(alloc);

        var k: usize = 1;
        while (k < n) {
            const k2 = @min(2 * k, n);
            var lg = try g.logSeries(alloc, k2);
            defer lg.deinit(alloc);
            var f_tr = try self.truncate(alloc, k2);
            defer f_tr.deinit(alloc);
            var one_minus_lg = try one.sub(alloc, &lg);
            defer one_minus_lg.deinit(alloc);
            var factor_poly = try one_minus_lg.add(alloc, &f_tr);
            defer factor_poly.deinit(alloc);
            const next_g = try g.mulLow(alloc, &factor_poly, k2);
            g.deinit(alloc);
            g = next_g;
            k = k2;
        }
        return g;
    }

    /// Formal square root `sqrt(self) mod x^n` via Newton iteration (requires `self(0) == 1`).
    pub fn sqrtSeries(self: *const Rational, alloc: Allocator, n: usize) Error!Rational {
        if (n == 0) return initZero();
        var c0 = try self.coeff(alloc, 0);
        defer c0.deinit(alloc);
        if (!c0.isOne()) return error.InvalidSeriesConstant;
        if (n == 1) return fromI64(alloc, 1);

        // Compute h = 1 / sqrt(f) mod x^n, then return f * h mod x^n.
        var h = try fromI64(alloc, 1);
        defer h.deinit(alloc);
        var one = try fromI64(alloc, 1);
        defer one.deinit(alloc);
        var half = try RationalCoeff.initRatio(alloc, 1, 2);
        defer half.deinit(alloc);

        var k: usize = 1;
        while (k < n) {
            const k2 = @min(2 * k, n);
            var h2 = try h.mulLow(alloc, &h, k2);
            defer h2.deinit(alloc);
            var fh2 = try self.mulLow(alloc, &h2, k2);
            defer fh2.deinit(alloc);
            var diff = try one.sub(alloc, &fh2);
            defer diff.deinit(alloc);
            var h_diff = try h.mulLow(alloc, &diff, k2);
            defer h_diff.deinit(alloc);
            var corr = try h_diff.scale(alloc, &half);
            defer corr.deinit(alloc);
            const next_h = try h.add(alloc, &corr);
            h.deinit(alloc);
            h = next_h;
            k = k2;
        }
        return self.mulLow(alloc, &h, n);
    }

    /// Simultaneous `sin(self) mod x^n` and `cos(self) mod x^n` (requires `self(0) == 0`).
    pub fn sinCosSeries(self: *const Rational, alloc: Allocator, n: usize) Error!SinCos {
        if (n == 0) return .{ .sin = initZero(), .cos = initZero() };
        var c0 = try self.coeff(alloc, 0);
        defer c0.deinit(alloc);
        if (!c0.isZero()) return error.InvalidSeriesConstant;

        const f_len = @min(self.num.coeffs.len, n);
        const f_buf = try alloc.alloc(RationalCoeff, f_len);
        @memset(f_buf, .zero);
        defer freeRationalSlice(alloc, f_buf);
        for (0..f_len) |i| f_buf[i] = try self.coeff(alloc, i);

        const s_buf = try alloc.alloc(RationalCoeff, n);
        @memset(s_buf, .zero);
        defer freeRationalSlice(alloc, s_buf);

        const c_buf = try alloc.alloc(RationalCoeff, n);
        @memset(c_buf, .zero);
        defer freeRationalSlice(alloc, c_buf);
        c_buf[0] = .one;

        var term = RationalCoeff.zero;
        defer term.deinit(alloc);
        var j_rat = RationalCoeff.zero;
        defer j_rat.deinit(alloc);
        var inv_k = RationalCoeff.zero;
        defer inv_k.deinit(alloc);

        for (1..n) |k| {
            const max_j = @min(k, if (f_len > 0) f_len - 1 else 0);
            var s_acc = RationalCoeff.zero;
            defer s_acc.deinit(alloc);
            var c_acc = RationalCoeff.zero;
            defer c_acc.deinit(alloc);

            for (1..max_j + 1) |j| {
                if (f_buf[j].isZero()) continue;
                try j_rat.setInt(alloc, j);
                try term.mul(alloc, &j_rat, &f_buf[j]);
                if (!c_buf[k - j].isZero()) {
                    try s_acc.addMul(alloc, &term, &c_buf[k - j]);
                }
                if (!s_buf[k - j].isZero()) {
                    try c_acc.subMul(alloc, &term, &s_buf[k - j]);
                }
            }
            try inv_k.setRatio(alloc, 1, k);
            try s_buf[k].mul(alloc, &s_acc, &inv_k);
            try c_buf[k].mul(alloc, &c_acc, &inv_k);
        }

        var sin_p = try fromRationalSlice(alloc, s_buf);
        errdefer sin_p.deinit(alloc);
        const cos_p = try fromRationalSlice(alloc, c_buf);
        return .{ .sin = sin_p, .cos = cos_p };
    }

    pub fn sinSeries(self: *const Rational, alloc: Allocator, n: usize) Error!Rational {
        var sc = try self.sinCosSeries(alloc, n);
        sc.cos.deinit(alloc);
        return sc.sin;
    }

    pub fn cosSeries(self: *const Rational, alloc: Allocator, n: usize) Error!Rational {
        var sc = try self.sinCosSeries(alloc, n);
        sc.sin.deinit(alloc);
        return sc.cos;
    }

    pub fn tanSeries(self: *const Rational, alloc: Allocator, n: usize) Error!Rational {
        var sc = try self.sinCosSeries(alloc, n);
        defer sc.deinit(alloc);
        return sc.sin.divSeries(alloc, &sc.cos, n);
    }

    /// Formal arcsine `asin(self) mod x^n = integral(self' / sqrt(1 - self^2)) mod x^n`
    /// (requires `self(0) == 0`).
    pub fn asinSeries(self: *const Rational, alloc: Allocator, n: usize) Error!Rational {
        if (n == 0) return initZero();
        var c0 = try self.coeff(alloc, 0);
        defer c0.deinit(alloc);
        if (!c0.isZero()) return error.InvalidSeriesConstant;
        if (n == 1) return initZero();

        var f_tr = try self.truncate(alloc, n);
        defer f_tr.deinit(alloc);
        var df = try f_tr.derivative(alloc);
        defer df.deinit(alloc);
        var f2 = try f_tr.mulLow(alloc, &f_tr, n - 1);
        defer f2.deinit(alloc);
        var one = try fromI64(alloc, 1);
        defer one.deinit(alloc);
        var one_minus_f2 = try one.sub(alloc, &f2);
        defer one_minus_f2.deinit(alloc);
        var sq = try one_minus_f2.sqrtSeries(alloc, n - 1);
        defer sq.deinit(alloc);
        var q = try df.divSeries(alloc, &sq, n - 1);
        defer q.deinit(alloc);
        return q.integral(alloc);
    }

    /// Formal arctangent `atan(self) mod x^n = integral(self' / (1 + self^2)) mod x^n`
    /// (requires `self(0) == 0`).
    pub fn atanSeries(self: *const Rational, alloc: Allocator, n: usize) Error!Rational {
        if (n == 0) return initZero();
        var c0 = try self.coeff(alloc, 0);
        defer c0.deinit(alloc);
        if (!c0.isZero()) return error.InvalidSeriesConstant;
        if (n == 1) return initZero();

        var f_tr = try self.truncate(alloc, n);
        defer f_tr.deinit(alloc);
        var df = try f_tr.derivative(alloc);
        defer df.deinit(alloc);
        var f2 = try f_tr.mulLow(alloc, &f_tr, n - 1);
        defer f2.deinit(alloc);
        var one = try fromI64(alloc, 1);
        defer one.deinit(alloc);
        var one_plus_f2 = try one.add(alloc, &f2);
        defer one_plus_f2.deinit(alloc);
        var q = try df.divSeries(alloc, &one_plus_f2, n - 1);
        defer q.deinit(alloc);
        return q.integral(alloc);
    }

    /// Simultaneous `sinh(self) mod x^n` and `cosh(self) mod x^n` (requires `self(0) == 0`).
    pub fn sinhCoshSeries(self: *const Rational, alloc: Allocator, n: usize) Error!struct { sinh: Rational, cosh: Rational } {
        if (n == 0) return .{ .sinh = initZero(), .cosh = initZero() };
        var c0 = try self.coeff(alloc, 0);
        defer c0.deinit(alloc);
        if (!c0.isZero()) return error.InvalidSeriesConstant;

        var e_pos = try self.expSeries(alloc, n);
        defer e_pos.deinit(alloc);
        var neg_self = try self.neg(alloc);
        defer neg_self.deinit(alloc);
        var e_neg = try neg_self.expSeries(alloc, n);
        defer e_neg.deinit(alloc);

        var half = RationalCoeff.initRatio(alloc, @as(i64, 1), @as(i64, 2)) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            error.DivisionByZero => unreachable,
        };
        defer half.deinit(alloc);

        var diff = try e_pos.sub(alloc, &e_neg);
        defer diff.deinit(alloc);
        var sum = try e_pos.add(alloc, &e_neg);
        defer sum.deinit(alloc);

        var sh = try diff.scale(alloc, &half);
        errdefer sh.deinit(alloc);
        const ch = try sum.scale(alloc, &half);
        return .{ .sinh = sh, .cosh = ch };
    }

    pub fn sinhSeries(self: *const Rational, alloc: Allocator, n: usize) Error!Rational {
        var sc = try self.sinhCoshSeries(alloc, n);
        sc.cosh.deinit(alloc);
        return sc.sinh;
    }

    pub fn coshSeries(self: *const Rational, alloc: Allocator, n: usize) Error!Rational {
        var sc = try self.sinhCoshSeries(alloc, n);
        sc.sinh.deinit(alloc);
        return sc.cosh;
    }

    pub fn tanhSeries(self: *const Rational, alloc: Allocator, n: usize) Error!Rational {
        var sc = try self.sinhCoshSeries(alloc, n);
        defer {
            sc.sinh.deinit(alloc);
            sc.cosh.deinit(alloc);
        }
        return sc.sinh.divSeries(alloc, &sc.cosh, n);
    }

    /// Fractional power series `self^(num_exp / den_exp) mod x^n`
    /// (requires `self(0) == 1` and `den_exp != 0`).
    pub fn powSeriesQ(self: *const Rational, alloc: Allocator, num_exp: i64, den_exp: u64, n: usize) Error!Rational {
        if (den_exp == 0) return error.DivisionByZero;
        if (n == 0) return initZero();
        var c0 = try self.coeff(alloc, 0);
        defer c0.deinit(alloc);
        if (!c0.isOne()) return error.InvalidSeriesConstant;
        if (n == 1 or num_exp == 0) return fromI64(alloc, 1);

        var exp_rat = RationalCoeff.initRatio(alloc, num_exp, den_exp) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            error.DivisionByZero => unreachable,
        };
        defer exp_rat.deinit(alloc);

        var lg = try self.logSeries(alloc, n);
        defer lg.deinit(alloc);
        var scaled = try lg.scale(alloc, &exp_rat);
        defer scaled.deinit(alloc);
        return scaled.expSeries(alloc, n);
    }

    /// Truncated series composition `self(g(x)) mod x^n` (requires `g(0) == 0`).
    pub fn composeSeries(self: *const Rational, alloc: Allocator, g: *const Rational, n: usize) Error!Rational {
        if (n == 0 or self.isZero()) return initZero();
        var g0 = try g.coeff(alloc, 0);
        defer g0.deinit(alloc);
        if (!g0.isZero()) return error.InvalidSeriesConstant;

        const max_deg = @min(self.num.coeffs.len, n);
        var c_last = try self.coeff(alloc, max_deg - 1);
        defer c_last.deinit(alloc);
        var acc = try fromConstant(alloc, &c_last);
        errdefer acc.deinit(alloc);

        var i: usize = max_deg - 1;
        while (i > 0) {
            i -= 1;
            const prod = try acc.mulLow(alloc, g, n);
            acc.deinit(alloc);
            acc = prod;
            if (!self.num.coeffs[i].isZero()) {
                var ci = try self.coeff(alloc, i);
                defer ci.deinit(alloc);
                var cp = try fromConstant(alloc, &ci);
                defer cp.deinit(alloc);
                const next = try acc.add(alloc, &cp);
                acc.deinit(alloc);
                acc = next;
            }
        }
        return acc;
    }

    /// Compositional inverse `g(x)` satisfying `self(g(x)) ≡ x (mod x^n)`
    /// (requires `self(0) == 0` and `self'(0) != 0`).
    pub fn revertSeries(self: *const Rational, alloc: Allocator, n: usize) Error!Rational {
        if (n == 0) return initZero();
        var c0 = try self.coeff(alloc, 0);
        defer c0.deinit(alloc);
        if (!c0.isZero()) return error.InvalidSeriesConstant;
        var c1 = try self.coeff(alloc, 1);
        defer c1.deinit(alloc);
        if (c1.isZero()) return error.NotInvertible;
        if (n == 1) return initZero();

        var c1_inv = RationalCoeff.zero;
        defer c1_inv.deinit(alloc);
        c1_inv.inv(alloc, &c1) catch unreachable;

        var g_const = try fromConstant(alloc, &c1_inv);
        defer g_const.deinit(alloc);
        var g = try g_const.shiftLeft(alloc, 1); // c1^-1 * x
        errdefer g.deinit(alloc);

        var x_poly = try fromI64Slice(alloc, &.{ 0, 1 });
        defer x_poly.deinit(alloc);

        var k: usize = 2;
        while (k < n) {
            const k2 = @min(2 * k, n);
            var fg = try self.composeSeries(alloc, &g, k2);
            defer fg.deinit(alloc);
            var f_tr = try self.truncate(alloc, k2 + 1);
            defer f_tr.deinit(alloc);
            var df = try f_tr.derivative(alloc);
            defer df.deinit(alloc);
            var dfg = try df.composeSeries(alloc, &g, k2);
            defer dfg.deinit(alloc);
            var diff = try fg.sub(alloc, &x_poly);
            defer diff.deinit(alloc);
            var step = try diff.divSeries(alloc, &dfg, k2);
            defer step.deinit(alloc);
            const next_g = try g.sub(alloc, &step);
            g.deinit(alloc);
            g = next_g;
            k = k2;
        }
        return g;
    }

    // -------------------------------------------------------------------------
    // Classical Orthogonal Polynomials
    // -------------------------------------------------------------------------

    /// Legendre polynomial `P_n(x)`.
    pub fn legendreP(alloc: Allocator, n: usize) Allocator.Error!Rational {
        if (n == 0) return fromI64(alloc, 1);
        if (n == 1) return fromI64Slice(alloc, &.{ 0, 1 });

        var p_prev2 = try fromI64(alloc, 1);
        defer p_prev2.deinit(alloc);
        var p_prev1 = try fromI64Slice(alloc, &.{ 0, 1 });
        errdefer p_prev1.deinit(alloc);

        var c1 = RationalCoeff.zero;
        defer c1.deinit(alloc);
        var c2 = RationalCoeff.zero;
        defer c2.deinit(alloc);

        for (2..n + 1) |k| {
            c1.setRatio(alloc, 2 * k - 1, k) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                error.DivisionByZero => unreachable,
            };
            c2.setRatio(alloc, k - 1, k) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                error.DivisionByZero => unreachable,
            };
            var x_p1 = try p_prev1.shiftLeft(alloc, 1);
            defer x_p1.deinit(alloc);
            var t1 = try x_p1.scale(alloc, &c1);
            defer t1.deinit(alloc);
            var t2 = try p_prev2.scale(alloc, &c2);
            defer t2.deinit(alloc);
            const cur = try t1.sub(alloc, &t2);
            p_prev2.deinit(alloc);
            p_prev2 = p_prev1;
            p_prev1 = cur;
        }
        return p_prev1;
    }

    /// Chebyshev polynomial of the first kind `T_n(x)`.
    pub fn chebyshevT(alloc: Allocator, n: usize) Allocator.Error!Rational {
        if (n == 0) return fromI64(alloc, 1);
        if (n == 1) return fromI64Slice(alloc, &.{ 0, 1 });

        var t_prev2 = try fromI64(alloc, 1);
        defer t_prev2.deinit(alloc);
        var t_prev1 = try fromI64Slice(alloc, &.{ 0, 1 });
        errdefer t_prev1.deinit(alloc);

        var two = try RationalCoeff.initInt(alloc, 2);
        defer two.deinit(alloc);

        for (2..n + 1) |_| {
            var x_t1 = try t_prev1.shiftLeft(alloc, 1);
            defer x_t1.deinit(alloc);
            var term1 = try x_t1.scale(alloc, &two);
            defer term1.deinit(alloc);
            const cur = try term1.sub(alloc, &t_prev2);
            t_prev2.deinit(alloc);
            t_prev2 = t_prev1;
            t_prev1 = cur;
        }
        return t_prev1;
    }

    /// Chebyshev polynomial of the second kind `U_n(x)`.
    pub fn chebyshevU(alloc: Allocator, n: usize) Allocator.Error!Rational {
        if (n == 0) return fromI64(alloc, 1);
        if (n == 1) return fromI64Slice(alloc, &.{ 0, 2 });

        var u_prev2 = try fromI64(alloc, 1);
        defer u_prev2.deinit(alloc);
        var u_prev1 = try fromI64Slice(alloc, &.{ 0, 2 });
        errdefer u_prev1.deinit(alloc);

        var two = try RationalCoeff.initInt(alloc, 2);
        defer two.deinit(alloc);
        for (2..n + 1) |_| {
            var x_u1 = try u_prev1.shiftLeft(alloc, 1);
            defer x_u1.deinit(alloc);
            var two_x_u1 = try x_u1.scale(alloc, &two);
            defer two_x_u1.deinit(alloc);
            const cur = try two_x_u1.sub(alloc, &u_prev2);
            u_prev2.deinit(alloc);
            u_prev2 = u_prev1;
            u_prev1 = cur;
        }
        return u_prev1;
    }

    /// Physicists' Hermite polynomial `H_n(x)`.
    pub fn hermiteH(alloc: Allocator, n: usize) Allocator.Error!Rational {
        if (n == 0) return fromI64(alloc, 1);
        if (n == 1) return fromI64Slice(alloc, &.{ 0, 2 });

        var h_prev2 = try fromI64(alloc, 1);
        defer h_prev2.deinit(alloc);
        var h_prev1 = try fromI64Slice(alloc, &.{ 0, 2 });
        errdefer h_prev1.deinit(alloc);

        var two = try RationalCoeff.initInt(alloc, 2);
        defer two.deinit(alloc);
        var c2 = RationalCoeff.zero;
        defer c2.deinit(alloc);

        for (2..n + 1) |k| {
            try c2.setInt(alloc, 2 * (k - 1));
            var x_h1 = try h_prev1.shiftLeft(alloc, 1);
            defer x_h1.deinit(alloc);
            var term1 = try x_h1.scale(alloc, &two);
            defer term1.deinit(alloc);
            var term2 = try h_prev2.scale(alloc, &c2);
            defer term2.deinit(alloc);
            const cur = try term1.sub(alloc, &term2);
            h_prev2.deinit(alloc);
            h_prev2 = h_prev1;
            h_prev1 = cur;
        }
        return h_prev1;
    }

    /// Laguerre polynomial `L_n(x)`.
    pub fn laguerreL(alloc: Allocator, n: usize) Allocator.Error!Rational {
        if (n == 0) return fromI64(alloc, 1);
        if (n == 1) return fromI64Slice(alloc, &.{ 1, -1 });

        var l_prev2 = try fromI64(alloc, 1);
        defer l_prev2.deinit(alloc);
        var l_prev1 = try fromI64Slice(alloc, &.{ 1, -1 });
        errdefer l_prev1.deinit(alloc);

        var c_lin = RationalCoeff.zero;
        defer c_lin.deinit(alloc);
        var c_prev2 = RationalCoeff.zero;
        defer c_prev2.deinit(alloc);

        for (2..n + 1) |k| {
            // L_k = ((2k - 1 - x) L_{k-1} - (k - 1) L_{k-2}) / k
            var lin = try fromI64Slice(alloc, &.{ @intCast(2 * k - 1), -1 });
            defer lin.deinit(alloc);
            c_lin.setRatio(alloc, 1, k) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                error.DivisionByZero => unreachable,
            };
            c_prev2.setRatio(alloc, k - 1, k) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                error.DivisionByZero => unreachable,
            };

            var p1 = try lin.mul(alloc, &l_prev1);
            defer p1.deinit(alloc);
            var t1 = try p1.scale(alloc, &c_lin);
            defer t1.deinit(alloc);
            var t2 = try l_prev2.scale(alloc, &c_prev2);
            defer t2.deinit(alloc);
            const cur = try t1.sub(alloc, &t2);
            l_prev2.deinit(alloc);
            l_prev2 = l_prev1;
            l_prev1 = cur;
        }
        return l_prev1;
    }

    /// Count the number of distinct real roots via exact Sturm sequence.
    pub fn countRealRoots(self: *const Rational, alloc: Allocator) @import("roots.zig").Error!usize {
        return @import("roots.zig").countRealRootsRat(alloc, self);
    }

    /// Isolate all real roots into strictly disjoint, ascending exact rational intervals.
    pub fn isolateRealRoots(self: *const Rational, alloc: Allocator) @import("roots.zig").Error!@import("roots.zig").RealRoots {
        return @import("roots.zig").isolateRealRootsRat(alloc, self);
    }

    /// Refine an isolating interval of `self` until `upper - lower <= max_width`.
    pub fn refineRealRoot(
        self: *const Rational,
        alloc: Allocator,
        interval: *const @import("roots.zig").RealRootInterval,
        max_width: *const RationalCoeff,
    ) @import("roots.zig").Error!@import("roots.zig").RealRootInterval {
        return @import("roots.zig").refineRealRootRat(alloc, self, interval, max_width);
    }

    /// Return all distinct exact rational roots of a non-zero `self`, sorted strictly ascending.
    pub fn rationalRoots(self: *const Rational, alloc: Allocator) @import("roots.zig").Error![]RationalCoeff {
        return self.num.rationalRoots(alloc);
    }
};
