// SPDX-License-Identifier: MIT OR Apache-2.0
//! Real root isolation and Sturm sequence root counting for univariate polynomials
//! (`chert.polynomial.roots`).
//!
//! ## Algorithms
//! - **Sturm sequences:** exact primitive signed pseudo-remainder Sturm chains over `Z[x]`
//!   (always scaling by strictly positive leading magnitudes to preserve signs).
//! - **Vincent–Collins–Akritas (VCA):** Descartes rule of signs via Möbius transformations
//!   `p(x) -> (x+1)^d p(1/(x+1))` and dyadic bisection, detecting exact dyadic/rational
//!   roots immediately and refining across square-free components to guarantee strictly
//!   disjoint, ascending isolating intervals `[lower_i, upper_i]` with `upper_i < lower_{i+1}`.

const std = @import("std");
const Allocator = std.mem.Allocator;
const IntegerCoeff = @import("../Integer.zig").Integer;
const RationalCoeff = @import("../Rational.zig").Rational;
const PolyInt = @import("Integer.zig").Integer;
const PolyRat = @import("Rational.zig").Rational;

pub const Error = Allocator.Error || error{
    ZeroPolynomial,
    InvalidInterval,
    InvalidTolerance,
};

/// Exact isolating interval for a single real root of a polynomial.
///
/// - When `lower.eql(&upper)`, the root is the exact rational number `lower`.
/// - Otherwise, the open interval `(lower, upper)` contains strictly one real root
///   of the polynomial, with multiplicity `multiplicity >= 1`.
pub const RealRootInterval = struct {
    lower: RationalCoeff,
    upper: RationalCoeff,
    multiplicity: u32,

    pub fn deinit(self: *RealRootInterval, alloc: Allocator) void {
        self.lower.deinit(alloc);
        self.upper.deinit(alloc);
        self.multiplicity = 0;
    }

    pub fn clone(self: *const RealRootInterval, alloc: Allocator) Allocator.Error!RealRootInterval {
        var lo = try self.lower.clone(alloc);
        errdefer lo.deinit(alloc);
        const hi = try self.upper.clone(alloc);
        return .{
            .lower = lo,
            .upper = hi,
            .multiplicity = self.multiplicity,
        };
    }

    /// Return `true` iff this interval represents an exact rational root (`lower == upper`).
    pub fn isExact(self: *const RealRootInterval) bool {
        return self.lower.eql(&self.upper);
    }

    /// Return exact interval width `upper - lower`.
    pub fn width(self: *const RealRootInterval, alloc: Allocator) Allocator.Error!RationalCoeff {
        var w = RationalCoeff.zero;
        errdefer w.deinit(alloc);
        try w.sub(alloc, &self.upper, &self.lower);
        return w;
    }
};

/// Result of real root isolation: strictly disjoint, ascending intervals.
pub const RealRoots = struct {
    intervals: []RealRootInterval,

    pub fn deinit(self: *RealRoots, alloc: Allocator) void {
        for (self.intervals) |*iv| iv.deinit(alloc);
        if (self.intervals.len > 0) alloc.free(self.intervals);
        self.intervals = &.{};
    }
};

// -----------------------------------------------------------------------------
// Exact Sign Evaluation & Helpers
// -----------------------------------------------------------------------------

/// Evaluate the exact sign (`-1`, `0`, or `1`) of `p(x)` for rational `x = num / den` (`den > 0`).
/// Uses homogeneous integer Horner evaluation so zero rational GCDs are needed.
pub fn evalSignRational(alloc: Allocator, p: *const PolyInt, x: *const RationalCoeff) Allocator.Error!i2 {
    if (p.isZero()) return 0;
    const d = p.coeffs.len - 1;
    if (d == 0) return p.coeffs[0].sign();
    if (x.isZero()) return p.coeffs[0].sign();

    var acc = try p.coeffs[d].clone(alloc);
    defer acc.deinit(alloc);

    if (x.den.isOne()) {
        var i: usize = d;
        while (i > 0) {
            i -= 1;
            try acc.mul(alloc, &acc, &x.num);
            try acc.add(alloc, &acc, &p.coeffs[i]);
        }
        return acc.sign();
    }

    var den_pow = IntegerCoeff.one;
    defer den_pow.deinit(alloc);
    var term = IntegerCoeff.zero;
    defer term.deinit(alloc);

    var i: usize = d;
    while (i > 0) {
        i -= 1;
        try acc.mul(alloc, &acc, &x.num);
        try den_pow.mul(alloc, &den_pow, &x.den);
        if (!p.coeffs[i].isZero()) {
            try term.mul(alloc, &p.coeffs[i], &den_pow);
            try acc.add(alloc, &acc, &term);
        }
    }
    return acc.sign();
}

/// Divide `p` by its strictly positive integer content `|content(p)|`, preserving all signs.
fn divByPosContent(alloc: Allocator, p: *const PolyInt) Allocator.Error!PolyInt {
    if (p.isZero()) return PolyInt.initZero();
    var c = try p.content(alloc);
    defer c.deinit(alloc);
    if (c.isZero() or c.isOne()) return p.clone(alloc);
    return p.divExactScalar(alloc, &c) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => unreachable,
    };
}

/// Strip all common powers of 2 from the coefficients of `p` in place (preserving sign).
fn stripCommonPow2(alloc: Allocator, p: *PolyInt) Allocator.Error!void {
    if (p.isZero()) return;
    var min_tz: usize = std.math.maxInt(usize);
    for (p.coeffs) |*c| {
        if (c.isZero()) continue;
        const tz = c.trailingZeros();
        if (tz < min_tz) {
            min_tz = tz;
            if (min_tz == 0) return;
        }
    }
    if (min_tz == 0 or min_tz == std.math.maxInt(usize)) return;
    for (p.coeffs) |*c| {
        if (!c.isZero()) {
            try c.shiftRightTrunc(alloc, c, min_tz);
        }
    }
}

/// Positive-scaled pseudo-remainder of `a` by `b`: returns `r` such that
/// `|lc(b)|^k * a = q * b + r` for some integer `k >= 0` with `deg(r) < deg(b)`.
/// Because `|lc(b)| > 0`, `r(x)` has the exact same sign as the rational remainder `a(x) mod b(x)`.
fn positivePseudoRem(alloc: Allocator, a: *const PolyInt, b: *const PolyInt) Allocator.Error!PolyInt {
    std.debug.assert(!b.isZero());
    if (a.isZero() or a.coeffs.len < b.coeffs.len) return a.clone(alloc);

    const db = b.coeffs.len - 1;
    const lc_b = b.coeffs[db];
    const lc_b_neg = lc_b.isNegative();
    var abs_lc_b = try lc_b.clone(alloc);
    defer abs_lc_b.deinit(alloc);
    if (lc_b_neg) try abs_lc_b.negate(alloc);

    const rem_buf = try alloc.alloc(IntegerCoeff, a.coeffs.len);
    @memset(rem_buf, .zero);
    var rem_owned: ?[]IntegerCoeff = rem_buf;
    errdefer if (rem_owned) |buf| {
        for (buf) |*c| c.deinit(alloc);
        alloc.free(buf);
    };
    for (a.coeffs, 0..) |*c, i| rem_buf[i] = try c.clone(alloc);

    var rem_len: usize = a.coeffs.len;
    var prod = IntegerCoeff.zero;
    defer prod.deinit(alloc);

    while (rem_len >= b.coeffs.len) {
        const shift = rem_len - b.coeffs.len;
        var lead = try rem_buf[rem_len - 1].clone(alloc);
        defer lead.deinit(alloc);

        // Scale rem[0..rem_len-1] by |lc_b| > 0 and cancel top term.
        rem_buf[rem_len - 1].deinit(alloc);
        rem_buf[rem_len - 1] = .zero;
        for (0..rem_len - 1) |i| {
            if (!rem_buf[i].isZero()) {
                try rem_buf[i].mul(alloc, &rem_buf[i], &abs_lc_b);
            }
        }
        // Subtract sign(lc_b) * lead * b[0..db] * x^shift.
        for (0..db) |j| {
            if (b.coeffs[j].isZero()) continue;
            try prod.mul(alloc, &lead, &b.coeffs[j]);
            if (lc_b_neg) {
                try rem_buf[shift + j].add(alloc, &rem_buf[shift + j], &prod);
            } else {
                try rem_buf[shift + j].sub(alloc, &rem_buf[shift + j], &prod);
            }
        }
        rem_len -= 1;
        while (rem_len > 0 and rem_buf[rem_len - 1].isZero()) rem_len -= 1;
    }

    if (rem_len == 0) {
        for (rem_buf) |*c| c.deinit(alloc);
        alloc.free(rem_buf);
        rem_owned = null;
        return PolyInt.initZero();
    }
    const shrunk = alloc.realloc(rem_buf, rem_len) catch {
        // Fallback: copy into exact-sized slice.
        const out = try alloc.alloc(IntegerCoeff, rem_len);
        for (0..rem_len) |i| {
            out[i] = rem_buf[i];
            rem_buf[i] = .zero;
        }
        for (rem_buf) |*c| c.deinit(alloc);
        alloc.free(rem_buf);
        rem_owned = null;
        return .{ .coeffs = out };
    };
    rem_owned = null;
    return .{ .coeffs = shrunk };
}

// -----------------------------------------------------------------------------
// Sturm Sequence & Exact Real Root Counting
// -----------------------------------------------------------------------------

/// Exact Sturm sequence for a square-free polynomial over `Z[x]`.
pub const SturmChain = struct {
    polys: []PolyInt,

    pub fn deinit(self: *SturmChain, alloc: Allocator) void {
        for (self.polys) |*p| p.deinit(alloc);
        if (self.polys.len > 0) alloc.free(self.polys);
        self.polys = &.{};
    }

    /// Build the Sturm chain for the square-free part of `p`.
    pub fn init(alloc: Allocator, p: *const PolyInt) Error!SturmChain {
        if (p.isZero()) return error.ZeroPolynomial;
        if (p.coeffs.len <= 1) return .{ .polys = &.{} };

        // Make square-free while preserving exact root set: p_sqf = p / gcd(p, p').
        var dp = try p.derivative(alloc);
        defer dp.deinit(alloc);
        var g = p.gcd(alloc, &dp) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            else => unreachable,
        };
        defer g.deinit(alloc);
        var p_sqf_raw = p.divExact(alloc, &g) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            else => unreachable,
        };
        defer p_sqf_raw.deinit(alloc);

        var s0 = try divByPosContent(alloc, &p_sqf_raw);
        errdefer s0.deinit(alloc);

        var s1_raw = try s0.derivative(alloc);
        defer s1_raw.deinit(alloc);
        var s1 = try divByPosContent(alloc, &s1_raw);
        errdefer s1.deinit(alloc);

        var list: std.ArrayList(PolyInt) = .empty;
        errdefer {
            for (list.items) |*item| item.deinit(alloc);
            list.deinit(alloc);
        }

        try list.append(alloc, s0);
        s0 = PolyInt.initZero();
        try list.append(alloc, s1);
        s1 = PolyInt.initZero();

        while (list.items[list.items.len - 1].coeffs.len > 1) {
            const prev2 = &list.items[list.items.len - 2];
            const prev1 = &list.items[list.items.len - 1];
            var rem = try positivePseudoRem(alloc, prev2, prev1);
            defer rem.deinit(alloc);
            if (rem.isZero()) break;
            var neg_rem = try rem.neg(alloc);
            defer neg_rem.deinit(alloc);
            var next_s = try divByPosContent(alloc, &neg_rem);
            errdefer next_s.deinit(alloc);
            try list.append(alloc, next_s);
            next_s = PolyInt.initZero();
        }

        return .{ .polys = try list.toOwnedSlice(alloc) };
    }

    /// Number of sign variations at `-infinity`.
    pub fn variationsNegInf(self: *const SturmChain) usize {
        var prev: i2 = 0;
        var count: usize = 0;
        for (self.polys) |*s| {
            if (s.isZero()) continue;
            const d = s.coeffs.len - 1;
            var sgn = s.coeffs[d].sign();
            if ((d & 1) == 1) sgn = -sgn;
            if (sgn != 0) {
                if (prev != 0 and prev != sgn) count += 1;
                prev = sgn;
            }
        }
        return count;
    }

    /// Number of sign variations at `+infinity`.
    pub fn variationsPosInf(self: *const SturmChain) usize {
        var prev: i2 = 0;
        var count: usize = 0;
        for (self.polys) |*s| {
            if (s.isZero()) continue;
            const sgn = s.coeffs[s.coeffs.len - 1].sign();
            if (sgn != 0) {
                if (prev != 0 and prev != sgn) count += 1;
                prev = sgn;
            }
        }
        return count;
    }

    /// Number of sign variations at rational point `x`.
    pub fn variationsAt(self: *const SturmChain, alloc: Allocator, x: *const RationalCoeff) Allocator.Error!usize {
        var prev: i2 = 0;
        var count: usize = 0;
        for (self.polys) |*s| {
            const sgn = try evalSignRational(alloc, s, x);
            if (sgn != 0) {
                if (prev != 0 and prev != sgn) count += 1;
                prev = sgn;
            }
        }
        return count;
    }

    /// Total number of distinct real roots in `(-infinity, +infinity)`.
    pub fn countAllRealRoots(self: *const SturmChain) usize {
        if (self.polys.len == 0) return 0;
        return self.variationsNegInf() - self.variationsPosInf();
    }

    /// Number of distinct real roots in the half-open interval `(a, b]`.
    pub fn countRealRootsHalfOpen(
        self: *const SturmChain,
        alloc: Allocator,
        a: *const RationalCoeff,
        b: *const RationalCoeff,
    ) Error!usize {
        if (try a.order(alloc, b) != .lt) return error.InvalidInterval;
        if (self.polys.len == 0) return 0;
        const va = try self.variationsAt(alloc, a);
        const vb = try self.variationsAt(alloc, b);
        return va - vb;
    }

    /// Number of distinct real roots in the open interval `(a, b)`.
    pub fn countRealRootsOpen(
        self: *const SturmChain,
        alloc: Allocator,
        a: *const RationalCoeff,
        b: *const RationalCoeff,
    ) Error!usize {
        const half = try self.countRealRootsHalfOpen(alloc, a, b);
        if (self.polys.len == 0) return 0;
        const at_b: usize = if ((try evalSignRational(alloc, &self.polys[0], b)) == 0) 1 else 0;
        return half - at_b;
    }

    /// Number of distinct real roots in the closed interval `[a, b]`.
    pub fn countRealRootsClosed(
        self: *const SturmChain,
        alloc: Allocator,
        a: *const RationalCoeff,
        b: *const RationalCoeff,
    ) Error!usize {
        const ord = try a.order(alloc, b);
        if (ord == .gt) return error.InvalidInterval;
        if (self.polys.len == 0) return 0;
        const at_a: usize = if ((try evalSignRational(alloc, &self.polys[0], a)) == 0) 1 else 0;
        if (ord == .eq) return at_a;
        const half = try self.countRealRootsHalfOpen(alloc, a, b);
        return half + at_a;
    }
};

/// Count the total number of distinct real roots of a non-zero `polynomial.Integer`.
pub fn countRealRootsInt(alloc: Allocator, p: *const PolyInt) Error!usize {
    var chain = try SturmChain.init(alloc, p);
    defer chain.deinit(alloc);
    return chain.countAllRealRoots();
}

/// Count the total number of distinct real roots of a non-zero `polynomial.Rational`.
pub fn countRealRootsRat(alloc: Allocator, p: *const PolyRat) Error!usize {
    return countRealRootsInt(alloc, &p.num);
}

// -----------------------------------------------------------------------------
// Vincent–Collins–Akritas (VCA) Real Root Isolation
// -----------------------------------------------------------------------------

/// Count Descartes sign variations in the coefficient slice of `p` (ignoring zeros).
fn signVariations(p: *const PolyInt) usize {
    var prev: i2 = 0;
    var count: usize = 0;
    for (p.coeffs) |*c| {
        const s = c.sign();
        if (s != 0) {
            if (prev != 0 and prev != s) count += 1;
            prev = s;
        }
    }
    return count;
}

/// Compute `p(x + 1)` via exact in-place Horner/Pascal shift.
fn taylorShift1(alloc: Allocator, p: *const PolyInt) Allocator.Error!PolyInt {
    if (p.coeffs.len <= 1) return p.clone(alloc);
    var res = try p.clone(alloc);
    errdefer res.deinit(alloc);
    const d = res.coeffs.len - 1;
    for (0..d) |i| {
        var j: usize = d;
        while (j > i) {
            j -= 1;
            try res.coeffs[j].add(alloc, &res.coeffs[j], &res.coeffs[j + 1]);
        }
    }
    return res;
}

/// Compute Möbius transform `(x + 1)^d * p(1 / (x + 1))` = `taylorShift1(reverse(p))`.
/// Maps roots of `p` in `(0, 1)` bijectively to roots in `(0, +infinity)`.
fn mobius01ToPosInf(alloc: Allocator, p: *const PolyInt) Allocator.Error!PolyInt {
    if (p.coeffs.len <= 1) return p.clone(alloc);
    const n = p.coeffs.len;
    const rev_buf = try alloc.alloc(IntegerCoeff, n);
    @memset(rev_buf, .zero);
    var rev_owned: ?[]IntegerCoeff = rev_buf;
    errdefer if (rev_owned) |buf| {
        for (buf) |*c| c.deinit(alloc);
        alloc.free(buf);
    };
    for (0..n) |i| {
        rev_buf[i] = try p.coeffs[n - 1 - i].clone(alloc);
    }
    var rev_len = n;
    while (rev_len > 0 and rev_buf[rev_len - 1].isZero()) rev_len -= 1;
    var rev = PolyInt{ .coeffs = rev_buf[0..rev_len] };
    // Run shift directly on a properly-sized buffer (preserving original degree d = n - 1).
    // Wait: (x+1)^d * p(1/(x+1)) uses degree d = n - 1 (even if p(0) == 0, rev_buf[n-1] == 0
    // is the x^{n-1} term, and shifting all n terms gives the exact degree-d Möbius transform!).
    // So do NOT truncate leading zeros of rev before taylorShift1!
    rev.coeffs = rev_buf;
    const d = n - 1;
    for (0..d) |i| {
        var j: usize = d;
        while (j > i) {
            j -= 1;
            try rev_buf[j].add(alloc, &rev_buf[j], &rev_buf[j + 1]);
        }
    }
    var out_len = n;
    while (out_len > 0 and rev_buf[out_len - 1].isZero()) out_len -= 1;
    if (out_len == 0) {
        for (rev_buf) |*c| c.deinit(alloc);
        alloc.free(rev_buf);
        rev_owned = null;
        return PolyInt.initZero();
    }
    if (out_len < n) {
        const shrunk = alloc.realloc(rev_buf, out_len) catch {
            const copy = try alloc.alloc(IntegerCoeff, out_len);
            for (0..out_len) |i| {
                copy[i] = rev_buf[i];
                rev_buf[i] = .zero;
            }
            for (rev_buf) |*c| c.deinit(alloc);
            alloc.free(rev_buf);
            rev_owned = null;
            return .{ .coeffs = copy };
        };
        rev_owned = null;
        return .{ .coeffs = shrunk };
    }
    rev_owned = null;
    return .{ .coeffs = rev_buf };
}

/// Compute `2^d * p(x / 2)`, i.e. multiply `c[i]` by `2^(d - i)`, then strip common powers of 2.
fn scaleHalf(alloc: Allocator, p: *const PolyInt) Allocator.Error!PolyInt {
    if (p.coeffs.len <= 1) return p.clone(alloc);
    var res = try p.clone(alloc);
    errdefer res.deinit(alloc);
    const d = res.coeffs.len - 1;
    for (0..d) |i| {
        if (!res.coeffs[i].isZero()) {
            try res.coeffs[i].shiftLeft(alloc, &res.coeffs[i], d - i);
        }
    }
    try stripCommonPow2(alloc, &res);
    return res;
}

/// Compute `p(2^k * x)`, i.e. multiply `c[i]` by `2^(k * i)`, then strip common powers of 2.
fn scalePow2(alloc: Allocator, p: *const PolyInt, k: usize) Allocator.Error!PolyInt {
    if (k == 0 or p.coeffs.len <= 1) return p.clone(alloc);
    var res = try p.clone(alloc);
    errdefer res.deinit(alloc);
    for (1..res.coeffs.len) |i| {
        if (!res.coeffs[i].isZero()) {
            try res.coeffs[i].shiftLeft(alloc, &res.coeffs[i], k * i);
        }
    }
    try stripCommonPow2(alloc, &res);
    return res;
}

/// Evaluate `p(1) == sum(p.coeffs)` and return true iff `p(1) == 0`.
fn evalOneIsZero(alloc: Allocator, p: *const PolyInt) Allocator.Error!bool {
    var acc = IntegerCoeff.zero;
    defer acc.deinit(alloc);
    for (p.coeffs) |*c| {
        try acc.add(alloc, &acc, c);
    }
    return acc.isZero();
}

/// Exact synthetic division of `p` by `(x - 1)`, assuming `p(1) == 0`.
fn divByXMinus1(alloc: Allocator, p: *const PolyInt) Allocator.Error!PolyInt {
    std.debug.assert(p.coeffs.len >= 2);
    const n = p.coeffs.len - 1;
    const buf = try alloc.alloc(IntegerCoeff, n);
    @memset(buf, .zero);
    errdefer {
        for (buf) |*c| c.deinit(alloc);
        alloc.free(buf);
    }
    buf[n - 1] = try p.coeffs[n].clone(alloc);
    var i: usize = n - 1;
    while (i > 0) {
        i -= 1;
        try buf[i].add(alloc, &buf[i + 1], &p.coeffs[i + 1]);
    }
    return .{ .coeffs = buf };
}

/// Compute `p(-x)` (negate all odd-degree coefficients).
fn negateVar(alloc: Allocator, p: *const PolyInt) Allocator.Error!PolyInt {
    var res = try p.clone(alloc);
    errdefer res.deinit(alloc);
    var i: usize = 1;
    while (i < res.coeffs.len) : (i += 2) {
        try res.coeffs[i].negate(alloc);
    }
    return res;
}

/// Shift out a single factor of `x` (assuming `p(0) == 0` and `p != 0`).
fn divByX(alloc: Allocator, p: *const PolyInt) Allocator.Error!PolyInt {
    std.debug.assert(p.coeffs.len >= 2 and p.coeffs[0].isZero());
    const n = p.coeffs.len - 1;
    const buf = try alloc.alloc(IntegerCoeff, n);
    @memset(buf, .zero);
    errdefer {
        for (buf) |*c| c.deinit(alloc);
        alloc.free(buf);
    }
    for (0..n) |i| buf[i] = try p.coeffs[i + 1].clone(alloc);
    return .{ .coeffs = buf };
}

/// Compute `k` such that every positive root `r` of `p` satisfies `0 < r < 2^k`.
/// Returns `null` if `p` provably has no positive real roots.
fn positiveRootBoundLog2(alloc: Allocator, p: *const PolyInt) Allocator.Error!?usize {
    if (p.coeffs.len <= 1) return null;
    const d = p.coeffs.len - 1;
    const lc_sgn = p.coeffs[d].sign();
    std.debug.assert(lc_sgn != 0);

    // Check if there is at least one sign change (otherwise Descartes guarantees 0 positive roots).
    var has_opp = false;
    var max_abs = IntegerCoeff.zero;
    defer max_abs.deinit(alloc);
    var tmp = IntegerCoeff.zero;
    defer tmp.deinit(alloc);

    for (0..d) |i| {
        const s = p.coeffs[i].sign();
        if (s == -lc_sgn) has_opp = true;
        if (s != 0) {
            try tmp.abs(alloc, &p.coeffs[i]);
            if (tmp.order(&max_abs) == .gt) {
                try max_abs.set(alloc, &tmp);
            }
        }
    }
    if (!has_opp) return null;

    // Cauchy bound: every root satisfies |r| < 1 + max_abs / |lc|.
    // Find minimal k >= 1 such that |lc| * 2^k > |lc| + max_abs.
    var abs_lc = IntegerCoeff.zero;
    defer abs_lc.deinit(alloc);
    try abs_lc.abs(alloc, &p.coeffs[d]);

    var rhs = IntegerCoeff.zero;
    defer rhs.deinit(alloc);
    try rhs.add(alloc, &abs_lc, &max_abs);

    var k: usize = if (rhs.bitLen() > abs_lc.bitLen()) rhs.bitLen() - abs_lc.bitLen() else 1;
    if (k == 0) k = 1;
    var lhs = IntegerCoeff.zero;
    defer lhs.deinit(alloc);
    try lhs.shiftLeft(alloc, &abs_lc, k);
    while (lhs.order(&rhs) != .gt) {
        k += 1;
        try lhs.shiftLeft(alloc, &lhs, 1);
    }
    return k;
}

/// Construct rational `(num * 2^scale_k) / 2^shift_k` cleanly.
fn dyadicRational(alloc: Allocator, num: *const IntegerCoeff, scale_k: usize, shift_k: usize) Allocator.Error!RationalCoeff {
    if (num.isZero()) return .zero;
    if (scale_k >= shift_k) {
        var n = IntegerCoeff.zero;
        defer n.deinit(alloc);
        try n.shiftLeft(alloc, num, scale_k - shift_k);
        return RationalCoeff.initFromIntegers(alloc, &n, &IntegerCoeff.one) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            error.DivisionByZero => unreachable,
        };
    }
    var den = IntegerCoeff.one;
    defer den.deinit(alloc);
    try den.shiftLeft(alloc, &den, shift_k - scale_k);
    return RationalCoeff.initFromIntegers(alloc, num, &den) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        error.DivisionByZero => unreachable,
    };
}

const TaggedInterval = struct {
    interval: RealRootInterval,
    sqf_idx: usize,
};

const VcaFrame = struct {
    poly: PolyInt,
    c: IntegerCoeff,
    shift: usize,

    fn deinit(self: *VcaFrame, alloc: Allocator) void {
        self.poly.deinit(alloc);
        self.c.deinit(alloc);
    }
};

/// Isolate all positive real roots of a square-free `p` (`p(0) != 0`), appending intervals
/// in strictly ascending order.
fn isolatePositiveSqf(
    alloc: Allocator,
    p: *const PolyInt,
    multiplicity: u32,
    sqf_idx: usize,
    out: *std.ArrayList(TaggedInterval),
) Allocator.Error!void {
    const scale_k = (try positiveRootBoundLog2(alloc, p)) orelse return;
    var scaled = try scalePow2(alloc, p, scale_k);
    errdefer scaled.deinit(alloc);

    var stack: std.ArrayList(VcaFrame) = .empty;
    defer {
        for (stack.items) |*fr| fr.deinit(alloc);
        stack.deinit(alloc);
    }

    try stack.append(alloc, .{
        .poly = scaled,
        .c = .zero,
        .shift = 0,
    });
    scaled = PolyInt.initZero();

    while (stack.items.len > 0) {
        var fr = stack.pop().?;
        defer fr.deinit(alloc);

        var mob = try mobius01ToPosInf(alloc, &fr.poly);
        defer mob.deinit(alloc);
        const v = signVariations(&mob);
        if (v == 0) continue;

        if (v == 1) {
            var c_plus_1 = IntegerCoeff.zero;
            defer c_plus_1.deinit(alloc);
            try c_plus_1.add(alloc, &fr.c, &IntegerCoeff.one);

            var lo = try dyadicRational(alloc, &fr.c, scale_k, fr.shift);
            errdefer lo.deinit(alloc);
            var hi = try dyadicRational(alloc, &c_plus_1, scale_k, fr.shift);
            errdefer hi.deinit(alloc);

            try out.append(alloc, .{
                .interval = .{ .lower = lo, .upper = hi, .multiplicity = multiplicity },
                .sqf_idx = sqf_idx,
            });
            lo = .zero;
            hi = .zero;
            continue;
        }

        // Bisect (c / 2^shift, (c+1) / 2^shift) at midpoint (2c + 1) / 2^(shift + 1).
        var h_left = try scaleHalf(alloc, &fr.poly);
        errdefer h_left.deinit(alloc);

        var two_c = IntegerCoeff.zero;
        defer two_c.deinit(alloc);
        try two_c.shiftLeft(alloc, &fr.c, 1);

        var mid_num = IntegerCoeff.zero;
        defer mid_num.deinit(alloc);
        try mid_num.add(alloc, &two_c, &IntegerCoeff.one);

        const next_shift = fr.shift + 1;
        const mid_is_root = try evalOneIsZero(alloc, &h_left);
        if (mid_is_root) {
            // Divide out (x - 1) from h_left; h_right = h_left_div(x + 1) automatically has x divided out too.
            const h_div = try divByXMinus1(alloc, &h_left);
            h_left.deinit(alloc);
            h_left = h_div;
        }

        var h_right = try taylorShift1(alloc, &h_left);
        errdefer h_right.deinit(alloc);
        try stripCommonPow2(alloc, &h_right);

        // Push right child first, then exact midpoint (if any), then left child?
        // Wait: if we push right child, we want exact midpoint emitted AFTER left child and BEFORE right child!
        // Since we use an explicit stack, let's handle exact midpoint by pushing a marker or
        // simply sorting at the end (we sort and separate across all square-free factors anyway!).
        if (mid_is_root) {
            var mid_rat = try dyadicRational(alloc, &mid_num, scale_k, next_shift);
            errdefer mid_rat.deinit(alloc);
            var mid_rat_hi = try mid_rat.clone(alloc);
            errdefer mid_rat_hi.deinit(alloc);
            try out.append(alloc, .{
                .interval = .{ .lower = mid_rat, .upper = mid_rat_hi, .multiplicity = multiplicity },
                .sqf_idx = sqf_idx,
            });
            mid_rat = .zero;
            mid_rat_hi = .zero;
        }

        if (h_right.coeffs.len > 1) {
            var c_r = try mid_num.clone(alloc);
            errdefer c_r.deinit(alloc);
            try stack.append(alloc, .{ .poly = h_right, .c = c_r, .shift = next_shift });
            h_right = PolyInt.initZero();
            c_r = .zero;
        } else {
            h_right.deinit(alloc);
        }

        if (h_left.coeffs.len > 1) {
            var c_l = try two_c.clone(alloc);
            errdefer c_l.deinit(alloc);
            try stack.append(alloc, .{ .poly = h_left, .c = c_l, .shift = next_shift });
            h_left = PolyInt.initZero();
            c_l = .zero;
        } else {
            h_left.deinit(alloc);
        }
    }
}

/// Perform one bisection step on an open isolating interval `iv` of a square-free polynomial `f`
/// (with derivative `df`). Handles the case where `iv.lower` itself is an adjacent root of `f`
/// via the exact right-limit sign `sign(f(lower+)) = sign(f'(lower))`.
/// Updates `iv` in place; if the midpoint is an exact root, collapses `iv` to `[mid, mid]`.
fn bisectOneStep(alloc: Allocator, f: *const PolyInt, df: *const PolyInt, iv: *RealRootInterval) Allocator.Error!void {
    if (iv.isExact()) return;

    var mid = RationalCoeff.zero;
    defer mid.deinit(alloc);
    try mid.add(alloc, &iv.lower, &iv.upper);
    var two_rat = RationalCoeff.initRatio(alloc, @as(i64, 2), @as(i64, 1)) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        error.DivisionByZero => unreachable,
    };
    defer two_rat.deinit(alloc);
    mid.div(alloc, &mid, &two_rat) catch unreachable;

    const s_mid = try evalSignRational(alloc, f, &mid);
    if (s_mid == 0) {
        var hi = try mid.clone(alloc);
        errdefer hi.deinit(alloc);
        iv.lower.deinit(alloc);
        iv.upper.deinit(alloc);
        iv.lower = mid;
        iv.upper = hi;
        mid = .zero;
        return;
    }

    var s_lo_plus = try evalSignRational(alloc, f, &iv.lower);
    if (s_lo_plus == 0) {
        // f is square-free, so f'(lower) != 0 and sign(f(lower + eps)) == sign(f'(lower)).
        s_lo_plus = try evalSignRational(alloc, df, &iv.lower);
    }

    if (s_lo_plus != s_mid) {
        // Root is in (lower, mid)
        iv.upper.deinit(alloc);
        iv.upper = mid;
        mid = .zero;
    } else {
        // Root is in (mid, upper)
        iv.lower.deinit(alloc);
        iv.lower = mid;
        mid = .zero;
    }
}

/// Isolate all real roots of a non-zero `polynomial.Integer`, returning strictly disjoint,
/// ascending intervals with exact multiplicities.
///
/// Guarantees:
/// - For every `i`, `intervals[i].lower <= intervals[i].upper`.
/// - For every `i + 1 < intervals.len`, `intervals[i].upper < intervals[i + 1].lower` strictly.
/// - Exact rational roots found at 0 or dyadic bisection points have `lower == upper`.
/// - Every open interval `(lower, upper)` contains strictly one real root of `p`, and
///   the square-free factor has strictly opposite signs at `lower` and `upper`.
pub fn isolateRealRootsInt(alloc: Allocator, p: *const PolyInt) Error!RealRoots {
    if (p.isZero()) return error.ZeroPolynomial;
    if (p.coeffs.len <= 1) return .{ .intervals = &.{} };

    var sqf = p.squareFree(alloc) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => unreachable,
    };
    defer sqf.deinit(alloc);

    var tagged: std.ArrayList(TaggedInterval) = .empty;
    errdefer {
        for (tagged.items) |*item| item.interval.deinit(alloc);
        tagged.deinit(alloc);
    }

    for (sqf.factors, 0..) |*fac, idx| {
        var f_nz = PolyInt.initZero();
        defer f_nz.deinit(alloc);

        if (fac.poly.coeffs.len > 0 and fac.poly.coeffs[0].isZero()) {
            // Exact root at 0.
            try tagged.append(alloc, .{
                .interval = .{ .lower = .zero, .upper = .zero, .multiplicity = fac.exp },
                .sqf_idx = idx,
            });
            f_nz = try divByX(alloc, &fac.poly);
        } else {
            f_nz = try fac.poly.clone(alloc);
        }

        if (f_nz.coeffs.len <= 1) continue;

        // Isolate positive roots of f_nz.
        try isolatePositiveSqf(alloc, &f_nz, fac.exp, idx, &tagged);

        // Isolate negative roots via f_nz(-x).
        var f_neg = try negateVar(alloc, &f_nz);
        defer f_neg.deinit(alloc);
        const before_neg = tagged.items.len;
        try isolatePositiveSqf(alloc, &f_neg, fac.exp, idx, &tagged);
        for (tagged.items[before_neg..]) |*item| {
            // Negate (a, b) -> (-b, -a).
            try item.interval.lower.negate(alloc);
            try item.interval.upper.negate(alloc);
            const tmp = item.interval.lower;
            item.interval.lower = item.interval.upper;
            item.interval.upper = tmp;
        }
    }

    // Precompute derivatives of each square-free factor for exact boundary-limit signs during bisection.
    const sqf_derivs = try alloc.alloc(PolyInt, sqf.factors.len);
    @memset(sqf_derivs, PolyInt.initZero());
    defer {
        for (sqf_derivs) |*d_poly| d_poly.deinit(alloc);
        alloc.free(sqf_derivs);
    }
    for (sqf.factors, 0..) |*fac, idx| {
        sqf_derivs[idx] = try fac.poly.derivative(alloc);
    }

    // Also ensure every open interval has non-zero f(lower) and f(upper) (strictly separating
    // open intervals from any adjacent exact roots of the same square-free factor!).
    for (tagged.items) |*item| {
        const f = &sqf.factors[item.sqf_idx].poly;
        const df = &sqf_derivs[item.sqf_idx];
        while (!item.interval.isExact()) {
            const s_lo = try evalSignRational(alloc, f, &item.interval.lower);
            const s_hi = try evalSignRational(alloc, f, &item.interval.upper);
            if (s_lo != 0 and s_hi != 0) break;
            try bisectOneStep(alloc, f, df, &item.interval);
        }
    }

    // Refine any overlapping or endpoint-touching intervals until every pair is strictly separated
    // (lower_i <= upper_i < lower_{i+1} <= upper_{i+1}).
    // Because square-free components are pairwise coprime, all roots are distinct and separation
    // is strictly positive, so refinement always terminates.
    const n = tagged.items.len;
    if (n > 1) {
        var separated = false;
        while (!separated) {
            // Sort by (lower, upper) via insertion sort (exact Rational.order can allocate).
            for (1..n) |i| {
                var j = i;
                while (j > 0) : (j -= 1) {
                    const ord_lo = try tagged.items[j - 1].interval.lower.order(alloc, &tagged.items[j].interval.lower);
                    const swap_needed = if (ord_lo == .gt)
                        true
                    else if (ord_lo == .eq)
                        (try tagged.items[j - 1].interval.upper.order(alloc, &tagged.items[j].interval.upper)) == .gt
                    else
                        false;
                    if (!swap_needed) break;
                    const tmp = tagged.items[j - 1];
                    tagged.items[j - 1] = tagged.items[j];
                    tagged.items[j] = tmp;
                }
            }

            separated = true;
            for (0..n - 1) |i| {
                const ord = try tagged.items[i].interval.upper.order(alloc, &tagged.items[i + 1].interval.lower);
                if (ord != .lt) {
                    separated = false;
                    // Bisect whichever of the two is non-exact (prefer the wider interval).
                    const a_exact = tagged.items[i].interval.isExact();
                    const b_exact = tagged.items[i + 1].interval.isExact();
                    if (!a_exact and !b_exact) {
                        var wa = try tagged.items[i].interval.width(alloc);
                        defer wa.deinit(alloc);
                        var wb = try tagged.items[i + 1].interval.width(alloc);
                        defer wb.deinit(alloc);
                        if ((try wa.order(alloc, &wb)) != .lt) {
                            const si = tagged.items[i].sqf_idx;
                            try bisectOneStep(alloc, &sqf.factors[si].poly, &sqf_derivs[si], &tagged.items[i].interval);
                        } else {
                            const si = tagged.items[i + 1].sqf_idx;
                            try bisectOneStep(alloc, &sqf.factors[si].poly, &sqf_derivs[si], &tagged.items[i + 1].interval);
                        }
                    } else if (!a_exact) {
                        const si = tagged.items[i].sqf_idx;
                        try bisectOneStep(alloc, &sqf.factors[si].poly, &sqf_derivs[si], &tagged.items[i].interval);
                    } else if (!b_exact) {
                        const si = tagged.items[i + 1].sqf_idx;
                        try bisectOneStep(alloc, &sqf.factors[si].poly, &sqf_derivs[si], &tagged.items[i + 1].interval);
                    } else {
                        // Two exact roots cannot be equal because square-free factors are pairwise coprime.
                        unreachable;
                    }
                    break;
                }
            }
        }
    }

    const out = try alloc.alloc(RealRootInterval, n);
    for (tagged.items, 0..) |*item, i| {
        out[i] = item.interval;
        item.interval = .{ .lower = .zero, .upper = .zero, .multiplicity = 0 };
    }
    tagged.deinit(alloc);
    return .{ .intervals = out };
}

/// Isolate all real roots of a non-zero `polynomial.Rational`.
pub fn isolateRealRootsRat(alloc: Allocator, p: *const PolyRat) Error!RealRoots {
    return isolateRealRootsInt(alloc, &p.num);
}

/// Refine an isolating interval `interval` of `p` via exact bisection until
/// `upper - lower <= max_width` (or an exact rational root is found).
pub fn refineRealRootInt(
    alloc: Allocator,
    p: *const PolyInt,
    interval: *const RealRootInterval,
    max_width: *const RationalCoeff,
) Error!RealRootInterval {
    if (p.isZero()) return error.ZeroPolynomial;
    if (!max_width.isPositive()) return error.InvalidTolerance;
    if ((try interval.lower.order(alloc, &interval.upper)) == .gt) return error.InvalidInterval;

    var res = try interval.clone(alloc);
    errdefer res.deinit(alloc);
    if (res.isExact()) return res;

    // Work on the square-free part of p so simple roots cross zero with opposite signs.
    var dp = try p.derivative(alloc);
    defer dp.deinit(alloc);
    var g = p.gcd(alloc, &dp) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => unreachable,
    };
    defer g.deinit(alloc);
    var sqf = p.divExact(alloc, &g) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => unreachable,
    };
    defer sqf.deinit(alloc);
    var dsqf = try sqf.derivative(alloc);
    defer dsqf.deinit(alloc);

    // Verify endpoint signs bracket a root (or handle open-interval boundary roots via dsqf).
    var s_lo = try evalSignRational(alloc, &sqf, &res.lower);
    if (s_lo == 0) s_lo = try evalSignRational(alloc, &dsqf, &res.lower);
    var s_hi = try evalSignRational(alloc, &sqf, &res.upper);
    if (s_hi == 0) s_hi = -(try evalSignRational(alloc, &dsqf, &res.upper));
    if (s_lo == 0 or s_hi == 0 or s_lo == s_hi) return error.InvalidInterval;

    while (!res.isExact()) {
        var w = try res.width(alloc);
        defer w.deinit(alloc);
        if ((try w.order(alloc, max_width)) != .gt) break;
        try bisectOneStep(alloc, &sqf, &dsqf, &res);
    }
    return res;
}

/// Refine an isolating interval of a `polynomial.Rational`.
pub fn refineRealRootRat(
    alloc: Allocator,
    p: *const PolyRat,
    interval: *const RealRootInterval,
    max_width: *const RationalCoeff,
) Error!RealRootInterval {
    return refineRealRootInt(alloc, &p.num, interval, max_width);
}
