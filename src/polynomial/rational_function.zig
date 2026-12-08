// SPDX-License-Identifier: MIT OR Apache-2.0
//! Partial fraction decomposition, Hermite reduction, and exact Rothstein–Trager
//! symbolic integration of univariate rational functions over `Q(x)`
//! (`chert.polynomial.rational_function`).
//!
//! ## Algorithms
//! - **Partial fractions:** irreducible (`partialFractions`) and square-free
//!   (`partialFractionsSquareFree`) decomposition via `polynomial.Rational.factor` /
//!   `squareFree`, extended-GCD primary splitting, and base-`F_i` expansion.
//! - **Hermite reduction:** exact Mack/Yun square-free reduction splitting any rational
//!   function `A/D` into `poly_quot + d/dx(rat_num/rat_den) + rem_num/rem_den` with
//!   `rem_den` monic and square-free.
//! - **Rothstein–Trager logarithmic integration:** exact resultant
//!   `R(t) = Res_x(C(x), B(x) - t C'(x))` via evaluation-interpolation, irreducible
//!   factorization over `Q[t]`, and Euclidean GCD in `K[x]` where `K = Q[t]/(r(t))`.

const std = @import("std");
const Allocator = std.mem.Allocator;
const IntegerCoeff = @import("../Integer.zig").Integer;
const RationalCoeff = @import("../Rational.zig").Rational;
const PolyInt = @import("Integer.zig").Integer;
const PolyRat = @import("Rational.zig").Rational;
const MPolyRat = @import("../multivariate/Rational.zig").Rational;

pub const Error = Allocator.Error || error{
    DivisionByZero,
};

/// Single partial fraction term `num(x) / base(x)^exp` with `deg(num) < deg(base)`,
/// `base` primitive with `lc(base) > 0`, `exp >= 1`, and `num != 0`.
pub const PartialFractionTerm = struct {
    num: PolyRat,
    base: PolyInt,
    exp: u32,

    pub fn deinit(self: *PartialFractionTerm, alloc: Allocator) void {
        self.num.deinit(alloc);
        self.base.deinit(alloc);
        self.exp = 0;
    }
};

/// Canonical partial fraction decomposition:
/// `A(x) / B(x) == poly(x) + sum_i terms[i].num(x) / terms[i].base(x)^terms[i].exp`.
pub const PartialFractionDecomposition = struct {
    poly: PolyRat,
    terms: []PartialFractionTerm,

    pub fn deinit(self: *PartialFractionDecomposition, alloc: Allocator) void {
        self.poly.deinit(alloc);
        for (self.terms) |*t| t.deinit(alloc);
        if (self.terms.len > 0) alloc.free(self.terms);
        self.terms = &.{};
    }
};

/// Result of Hermite reduction of `A(x) / D(x)`:
/// `A(x) / D(x) == poly_quot(x) + d/dx(rat_num(x) / rat_den(x)) + rem_num(x) / rem_den(x)`
/// where `rem_den` is monic and square-free, `deg(rem_num) < deg(rem_den)`,
/// `gcd(rem_num, rem_den) == 1`, `rat_den` is monic, and `gcd(rat_num, rat_den) == 1`.
pub const HermiteReduction = struct {
    poly_quot: PolyRat,
    rat_num: PolyRat,
    rat_den: PolyRat,
    rem_num: PolyRat,
    rem_den: PolyRat,

    pub fn deinit(self: *HermiteReduction, alloc: Allocator) void {
        self.poly_quot.deinit(alloc);
        self.rat_num.deinit(alloc);
        self.rat_den.deinit(alloc);
        self.rem_num.deinit(alloc);
        self.rem_den.deinit(alloc);
    }
};

/// Convenient rational-coefficient view of a degree-1 `LogarithmicTerm`:
/// represents `coeff * log(arg(x))`.
pub const RationalLogTerm = struct {
    coeff: RationalCoeff,
    arg: PolyRat,

    pub fn deinit(self: *RationalLogTerm, alloc: Allocator) void {
        self.coeff.deinit(alloc);
        self.arg.deinit(alloc);
    }
};

/// Exact Rothstein–Trager logarithmic term representing:
///   `sum_{alpha : residue_poly(alpha) = 0} alpha * log(arg_poly(alpha, x))`
/// where:
/// - `residue_poly` is an irreducible primitive `polynomial.Integer` in `t` with `lc > 0`
///   and `residue_poly(t) != t`.
/// - `arg_poly` is a bivariate `multivariate.Rational` in `(t, x)` (var 0 = `t`, var 1 = `x`,
///   `lex` order), monic in `x`, with `deg_t < deg(residue_poly)`.
pub const LogarithmicTerm = struct {
    residue_poly: PolyInt,
    arg_poly: MPolyRat,

    pub fn deinit(self: *LogarithmicTerm, alloc: Allocator) void {
        self.residue_poly.deinit(alloc);
        self.arg_poly.deinit(alloc);
    }

    /// If `residue_poly` is linear (`q*t - p`), return the explicit rational log term
    /// `(p/q) * log(arg(x))`; otherwise return `null`.
    pub fn asRationalLog(self: *const LogarithmicTerm, alloc: Allocator) Allocator.Error!?RationalLogTerm {
        if (self.residue_poly.coeffs.len != 2) return null;
        // r(t) = c0 + c1 * t = 0 => t = -c0 / c1.
        var neg_c0 = try self.residue_poly.coeffs[0].clone(alloc);
        defer neg_c0.deinit(alloc);
        try neg_c0.negate(alloc);
        var coeff = RationalCoeff.initFromIntegers(alloc, &neg_c0, &self.residue_poly.coeffs[1]) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            error.DivisionByZero => unreachable,
        };
        errdefer coeff.deinit(alloc);

        // Since deg_t(arg_poly) < deg(r) = 1, arg_poly has degree 0 in var 0 (t) and depends only on var 1 (x).
        var max_x: usize = 0;
        for (0..self.arg_poly.len()) |i| {
            const ex = self.arg_poly.num.expAt(i, 1);
            if (ex > max_x) max_x = @intCast(ex);
        }
        const coeffs = try alloc.alloc(RationalCoeff, max_x + 1);
        @memset(coeffs, .zero);
        defer {
            for (coeffs) |*c| c.deinit(alloc);
            alloc.free(coeffs);
        }
        for (0..self.arg_poly.len()) |i| {
            const ex: usize = @intCast(self.arg_poly.num.expAt(i, 1));
            const ci = RationalCoeff.initFromIntegers(alloc, &self.arg_poly.num.coeffs[i], &self.arg_poly.den) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                error.DivisionByZero => unreachable,
            };
            coeffs[ex].deinit(alloc);
            coeffs[ex] = ci;
        }
        const arg = try PolyRat.fromRationalSlice(alloc, coeffs);
        return .{ .coeff = coeff, .arg = arg };
    }
};

/// Exact complete symbolic antiderivative of a rational function `A(x) / D(x) in Q(x)`:
///   `integral(A(x)/D(x) dx) = poly_part(x) + rat_num(x)/rat_den(x) + sum_k log_terms[k]`.
pub const RationalIntegral = struct {
    poly_part: PolyRat,
    rat_num: PolyRat,
    rat_den: PolyRat,
    log_terms: []LogarithmicTerm,

    pub fn deinit(self: *RationalIntegral, alloc: Allocator) void {
        self.poly_part.deinit(alloc);
        self.rat_num.deinit(alloc);
        self.rat_den.deinit(alloc);
        for (self.log_terms) |*lt| lt.deinit(alloc);
        if (self.log_terms.len > 0) alloc.free(self.log_terms);
        self.log_terms = &.{};
    }
};

// -----------------------------------------------------------------------------
// Internal Rational-Function Arithmetic Helpers
// -----------------------------------------------------------------------------

fn makeMonic(alloc: Allocator, p: *const PolyRat) Allocator.Error!PolyRat {
    if (p.isZero()) return PolyRat.initZero();
    var lc = try p.leadingCoeff(alloc);
    defer lc.deinit(alloc);
    var inv_lc = RationalCoeff.zero;
    defer inv_lc.deinit(alloc);
    inv_lc.inv(alloc, &lc) catch unreachable;
    return p.scale(alloc, &inv_lc);
}

const FracPair = struct { num: PolyRat, den: PolyRat };

/// Reduce `(num, den)` to lowest terms with `den` monic (`den == 1` when `num == 0`).
fn reduceFrac(alloc: Allocator, num: *const PolyRat, den: *const PolyRat) Error!FracPair {
    if (den.isZero()) return error.DivisionByZero;
    if (num.isZero()) {
        return .{ .num = PolyRat.initZero(), .den = try PolyRat.fromI64(alloc, 1) };
    }
    var g = num.gcd(alloc, den) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => unreachable,
    };
    defer g.deinit(alloc);

    var n_div = if (g.isConstant())
        try num.clone(alloc)
    else
        num.divExact(alloc, &g) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            else => unreachable,
        };
    errdefer n_div.deinit(alloc);

    var d_div = if (g.isConstant())
        try den.clone(alloc)
    else
        den.divExact(alloc, &g) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            else => unreachable,
        };
    errdefer d_div.deinit(alloc);

    var lc_d = try d_div.leadingCoeff(alloc);
    defer lc_d.deinit(alloc);
    if (!lc_d.isOne()) {
        var inv_lc = RationalCoeff.zero;
        defer inv_lc.deinit(alloc);
        inv_lc.inv(alloc, &lc_d) catch unreachable;
        const n_scaled = try n_div.scale(alloc, &inv_lc);
        n_div.deinit(alloc);
        n_div = n_scaled;
        const d_scaled = try d_div.scale(alloc, &inv_lc);
        d_div.deinit(alloc);
        d_div = d_scaled;
    }
    return .{ .num = n_div, .den = d_div };
}

/// Add `a_num/a_den + b_num/b_den` in lowest terms with monic denominator.
fn addFrac(
    alloc: Allocator,
    a_num: *const PolyRat,
    a_den: *const PolyRat,
    b_num: *const PolyRat,
    b_den: *const PolyRat,
) Allocator.Error!FracPair {
    if (a_num.isZero()) {
        return reduceFrac(alloc, b_num, b_den) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            error.DivisionByZero => unreachable,
        };
    }
    if (b_num.isZero()) {
        return reduceFrac(alloc, a_num, a_den) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            error.DivisionByZero => unreachable,
        };
    }
    var g = a_den.gcd(alloc, b_den) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => unreachable,
    };
    defer g.deinit(alloc);

    var a_den_red = if (g.isConstant()) try a_den.clone(alloc) else a_den.divExact(alloc, &g) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => unreachable,
    };
    defer a_den_red.deinit(alloc);

    var b_den_red = if (g.isConstant()) try b_den.clone(alloc) else b_den.divExact(alloc, &g) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => unreachable,
    };
    defer b_den_red.deinit(alloc);

    var t1 = try a_num.mul(alloc, &b_den_red);
    defer t1.deinit(alloc);
    var t2 = try b_num.mul(alloc, &a_den_red);
    defer t2.deinit(alloc);
    var num_sum = try t1.add(alloc, &t2);
    defer num_sum.deinit(alloc);
    var den_lcm = try a_den.mul(alloc, &b_den_red);
    defer den_lcm.deinit(alloc);

    return reduceFrac(alloc, &num_sum, &den_lcm) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        error.DivisionByZero => unreachable,
    };
}

// -----------------------------------------------------------------------------
// Partial Fraction Decomposition
// -----------------------------------------------------------------------------

fn partialFractionsWithFactors(
    alloc: Allocator,
    poly_quot: *PolyRat,
    rem_scaled: *const PolyRat,
    factors: []const PolyInt.Factor,
) Allocator.Error!PartialFractionDecomposition {
    var terms_list: std.ArrayList(PartialFractionTerm) = .empty;
    errdefer {
        for (terms_list.items) |*t| t.deinit(alloc);
        terms_list.deinit(alloc);
    }

    if (rem_scaled.isZero() or factors.len == 0) {
        const qp = poly_quot.*;
        poly_quot.* = PolyRat.initZero();
        return .{ .poly = qp, .terms = try terms_list.toOwnedSlice(alloc) };
    }

    const k = factors.len;
    // Precompute primary powers Q_i = F_i^{e_i} as PolyRat, and suffix products S_i = prod_{j=i}^{k-1} Q_j.
    const qs = try alloc.alloc(PolyRat, k);
    @memset(qs, PolyRat.initZero());
    defer {
        for (qs) |*q| q.deinit(alloc);
        alloc.free(qs);
    }
    const f_rats = try alloc.alloc(PolyRat, k);
    @memset(f_rats, PolyRat.initZero());
    defer {
        for (f_rats) |*f| f.deinit(alloc);
        alloc.free(f_rats);
    }
    for (factors, 0..) |*fac, i| {
        f_rats[i] = try PolyRat.fromIntegerPoly(alloc, &fac.poly);
        qs[i] = try f_rats[i].pow(alloc, fac.exp);
    }

    const suffix = try alloc.alloc(PolyRat, k);
    @memset(suffix, PolyRat.initZero());
    defer {
        for (suffix) |*s| s.deinit(alloc);
        alloc.free(suffix);
    }
    suffix[k - 1] = try qs[k - 1].clone(alloc);
    if (k >= 2) {
        var idx: usize = k - 1;
        while (idx > 0) {
            idx -= 1;
            suffix[idx] = try qs[idx].mul(alloc, &suffix[idx + 1]);
        }
    }

    var rem_num = try rem_scaled.clone(alloc);
    defer rem_num.deinit(alloc);

    for (0..k) |i| {
        var primary_num = PolyRat.initZero();
        defer primary_num.deinit(alloc);

        if (i + 1 == k) {
            primary_num = rem_num;
            rem_num = PolyRat.initZero();
        } else {
            const rest = &suffix[i + 1];
            var xg = qs[i].gcdExt(alloc, rest) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                else => unreachable,
            };
            defer xg.deinit(alloc);
            // xg.g is monic 1 since Q_i and rest are coprime.
            var num_t = try rem_num.mul(alloc, &xg.t);
            defer num_t.deinit(alloc);
            var dr = num_t.divRem(alloc, &qs[i]) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                else => unreachable,
            };
            defer dr.deinit(alloc);

            primary_num = dr.r;
            dr.r = PolyRat.initZero();

            var num_s = try rem_num.mul(alloc, &xg.s);
            defer num_s.deinit(alloc);
            var q_rest = try dr.q.mul(alloc, rest);
            defer q_rest.deinit(alloc);
            const next_rem = try num_s.add(alloc, &q_rest);
            rem_num.deinit(alloc);
            rem_num = next_rem;
        }

        if (primary_num.isZero()) continue;

        // Base-F_i expansion: primary_num / F_i^{e_i} = sum_{e=1}^{e_i} c_e / F_i^e.
        const e_max = factors[i].exp;
        const c_arr = try alloc.alloc(PolyRat, e_max);
        @memset(c_arr, PolyRat.initZero());
        defer {
            for (c_arr) |*c| c.deinit(alloc);
            alloc.free(c_arr);
        }

        var cur = try primary_num.clone(alloc);
        defer cur.deinit(alloc);
        var step: usize = 0;
        while (step < e_max and !cur.isZero()) : (step += 1) {
            var dr = cur.divRem(alloc, &f_rats[i]) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                else => unreachable,
            };
            defer dr.deinit(alloc);
            // step = 0 -> exponent e_max (stored at index e_max - 1), ..., step = e_max - 1 -> exp 1 (index 0).
            c_arr[e_max - 1 - step] = dr.r;
            dr.r = PolyRat.initZero();
            cur.deinit(alloc);
            cur = dr.q;
            dr.q = PolyRat.initZero();
        }

        for (0..e_max) |j| {
            if (c_arr[j].isZero()) continue;
            var base_copy = try factors[i].poly.clone(alloc);
            errdefer base_copy.deinit(alloc);
            try terms_list.append(alloc, .{
                .num = c_arr[j],
                .base = base_copy,
                .exp = @intCast(j + 1),
            });
            c_arr[j] = PolyRat.initZero();
        }
    }

    const qp = poly_quot.*;
    poly_quot.* = PolyRat.initZero();
    return .{
        .poly = qp,
        .terms = try terms_list.toOwnedSlice(alloc),
    };
}

/// Compute the full irreducible partial fraction decomposition of `num / den` over `Q(x)`.
pub fn partialFractions(alloc: Allocator, num: *const PolyRat, den: *const PolyRat) Error!PartialFractionDecomposition {
    if (den.isZero()) return error.DivisionByZero;
    var red = try reduceFrac(alloc, num, den);
    defer {
        red.num.deinit(alloc);
        red.den.deinit(alloc);
    }

    var dr = red.num.divRem(alloc, &red.den) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => unreachable,
    };
    defer dr.deinit(alloc);

    if (dr.r.isZero() or red.den.isConstant()) {
        const qp = dr.q;
        dr.q = PolyRat.initZero();
        return .{ .poly = qp, .terms = &.{} };
    }

    var fac = red.den.factor(alloc) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => unreachable,
    };
    defer fac.deinit(alloc);

    var inv_c = RationalCoeff.zero;
    defer inv_c.deinit(alloc);
    inv_c.inv(alloc, &fac.content) catch unreachable;
    var rem_scaled = try dr.r.scale(alloc, &inv_c);
    defer rem_scaled.deinit(alloc);

    return partialFractionsWithFactors(alloc, &dr.q, &rem_scaled, fac.factors);
}

/// Compute the square-free partial fraction decomposition of `num / den` over `Q(x)`
/// (faster than full factorization when irreducible splitting is not required).
pub fn partialFractionsSquareFree(alloc: Allocator, num: *const PolyRat, den: *const PolyRat) Error!PartialFractionDecomposition {
    if (den.isZero()) return error.DivisionByZero;
    var red = try reduceFrac(alloc, num, den);
    defer {
        red.num.deinit(alloc);
        red.den.deinit(alloc);
    }

    var dr = red.num.divRem(alloc, &red.den) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => unreachable,
    };
    defer dr.deinit(alloc);

    if (dr.r.isZero() or red.den.isConstant()) {
        const qp = dr.q;
        dr.q = PolyRat.initZero();
        return .{ .poly = qp, .terms = &.{} };
    }

    var sqf = red.den.num.squareFree(alloc) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => unreachable,
    };
    defer sqf.deinit(alloc);

    // red.den == (sqf.content / red.den.den) * prod(sqf.factors)
    var scale_inv = RationalCoeff.initFromIntegers(alloc, &red.den.den, &sqf.content) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        error.DivisionByZero => unreachable,
    };
    defer scale_inv.deinit(alloc);

    var rem_scaled = try dr.r.scale(alloc, &scale_inv);
    defer rem_scaled.deinit(alloc);

    // Canonical sort of square-free factors.
    std.mem.sort(PolyInt.Factor, sqf.factors, {}, struct {
        fn lessThan(_: void, a: PolyInt.Factor, b: PolyInt.Factor) bool {
            return a.poly.compareCanonical(b.poly) == .lt;
        }
    }.lessThan);

    return partialFractionsWithFactors(alloc, &dr.q, &rem_scaled, sqf.factors);
}

// -----------------------------------------------------------------------------
// Hermite Reduction
// -----------------------------------------------------------------------------

/// Perform exact Hermite reduction on `num / den` over `Q(x)`:
///   `num / den == poly_quot + d/dx(rat_num / rat_den) + rem_num / rem_den`
/// with `rem_den` monic square-free and `deg(rem_num) < deg(rem_den)`.
pub fn hermiteReduce(alloc: Allocator, num: *const PolyRat, den: *const PolyRat) Error!HermiteReduction {
    if (den.isZero()) return error.DivisionByZero;
    var red = try reduceFrac(alloc, num, den);
    defer {
        red.num.deinit(alloc);
        red.den.deinit(alloc);
    }

    var dr = red.num.divRem(alloc, &red.den) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => unreachable,
    };
    defer dr.deinit(alloc);

    var poly_quot = dr.q;
    dr.q = PolyRat.initZero();
    errdefer poly_quot.deinit(alloc);

    if (dr.r.isZero() or red.den.isConstant()) {
        var one1 = try PolyRat.fromI64(alloc, 1);
        errdefer one1.deinit(alloc);
        const one2 = try PolyRat.fromI64(alloc, 1);
        return .{
            .poly_quot = poly_quot,
            .rat_num = PolyRat.initZero(),
            .rat_den = one1,
            .rem_num = PolyRat.initZero(),
            .rem_den = one2,
        };
    }

    // Square-free decomposition of red.den.num:
    // red.den is already monic, so red.den == prod(monic(V_i)^{e_i})!
    var sqf = red.den.num.squareFree(alloc) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => unreachable,
    };
    defer sqf.deinit(alloc);

    var a_cur = try dr.r.clone(alloc);
    defer a_cur.deinit(alloc);
    var d_cur = try red.den.clone(alloc);
    defer d_cur.deinit(alloc);

    var rat_num = PolyRat.initZero();
    errdefer rat_num.deinit(alloc);
    var rat_den = try PolyRat.fromI64(alloc, 1);
    errdefer rat_den.deinit(alloc);

    for (sqf.factors) |*fac| {
        if (fac.exp < 2) continue;

        var v_raw = try PolyRat.fromIntegerPoly(alloc, &fac.poly);
        defer v_raw.deinit(alloc);
        var v = try makeMonic(alloc, &v_raw);
        defer v.deinit(alloc);
        var dv = try v.derivative(alloc);
        defer dv.deinit(alloc);

        var v_pow_k = try v.pow(alloc, fac.exp);
        defer v_pow_k.deinit(alloc);
        var u = d_cur.divExact(alloc, &v_pow_k) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            else => unreachable,
        };
        defer u.deinit(alloc);

        // u * v' is coprime to v since v is square-free and gcd(u, v) == 1.
        var u_dv = try u.mul(alloc, &dv);
        defer u_dv.deinit(alloc);
        var xg = u_dv.gcdExt(alloc, &v) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            else => unreachable,
        };
        defer xg.deinit(alloc);

        var j: u32 = fac.exp;
        while (j >= 2) : (j -= 1) {
            // b = (-a_cur * xg.s / (j - 1)) mod v
            var a_s = try a_cur.mul(alloc, &xg.s);
            defer a_s.deinit(alloc);
            var coeff_neg = RationalCoeff.initRatio(alloc, @as(i64, -1), @as(i64, j - 1)) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                error.DivisionByZero => unreachable,
            };
            defer coeff_neg.deinit(alloc);
            var scaled = try a_s.scale(alloc, &coeff_neg);
            defer scaled.deinit(alloc);

            var dr_b = scaled.divRem(alloc, &v) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                else => unreachable,
            };
            defer dr_b.deinit(alloc);
            const b = &dr_b.r;

            if (!b.isZero()) {
                // Accumulate b / v^{j-1} into (rat_num, rat_den).
                var v_jm1 = try v.pow(alloc, j - 1);
                defer v_jm1.deinit(alloc);
                const sum_f = try addFrac(alloc, &rat_num, &rat_den, b, &v_jm1);
                rat_num.deinit(alloc);
                rat_den.deinit(alloc);
                rat_num = sum_f.num;
                rat_den = sum_f.den;
            }

            // a_new = (a_cur + (j - 1) * b * u * v' - b' * u * v) / v
            var b_u_dv = try b.mul(alloc, &u_dv);
            defer b_u_dv.deinit(alloc);
            var jm1_rat = try RationalCoeff.initInt(alloc, @as(i64, j - 1));
            defer jm1_rat.deinit(alloc);
            var t1 = try b_u_dv.scale(alloc, &jm1_rat);
            defer t1.deinit(alloc);
            var t2 = try a_cur.add(alloc, &t1);
            defer t2.deinit(alloc);

            var db = try b.derivative(alloc);
            defer db.deinit(alloc);
            var db_u = try db.mul(alloc, &u);
            defer db_u.deinit(alloc);
            var db_u_v = try db_u.mul(alloc, &v);
            defer db_u_v.deinit(alloc);

            var numer_v = try t2.sub(alloc, &db_u_v);
            defer numer_v.deinit(alloc);
            const next_a = numer_v.divExact(alloc, &v) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                else => unreachable,
            };
            a_cur.deinit(alloc);
            a_cur = next_a;
        }

        // Update d_cur = u * v (multiplicity of v is now 1).
        const next_d = try u.mul(alloc, &v);
        d_cur.deinit(alloc);
        d_cur = next_d;
    }

    const rem_red = reduceFrac(alloc, &a_cur, &d_cur) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        error.DivisionByZero => unreachable,
    };

    return .{
        .poly_quot = poly_quot,
        .rat_num = rat_num,
        .rat_den = rat_den,
        .rem_num = rem_red.num,
        .rem_den = rem_red.den,
    };
}

// -----------------------------------------------------------------------------
// Rothstein–Trager Logarithmic Integration
// -----------------------------------------------------------------------------

/// Interpolate the unique polynomial `P(t) in Q[t]` of degree `< ys.len` such that
/// `P(k) = ys[k]` for `k = 0, 1, ..., ys.len - 1` using exact Newton divided differences.
fn interpolateSequentialInts(alloc: Allocator, ys: []const RationalCoeff) Allocator.Error!PolyRat {
    const n = ys.len;
    if (n == 0) return PolyRat.initZero();

    // Forward divided differences table in-place: dd[i] will hold f[0, 1, ..., i].
    const dd = try alloc.alloc(RationalCoeff, n);
    @memset(dd, .zero);
    defer {
        for (dd) |*x| x.deinit(alloc);
        alloc.free(dd);
    }
    for (ys, 0..) |*y, i| dd[i] = try y.clone(alloc);

    var diff = RationalCoeff.zero;
    defer diff.deinit(alloc);
    var step_r = RationalCoeff.zero;
    defer step_r.deinit(alloc);

    for (1..n) |step| {
        try step_r.setInt(alloc, @as(i64, @intCast(step)));
        var i: usize = n;
        while (i > step) {
            i -= 1;
            try diff.sub(alloc, &dd[i], &dd[i - 1]);
            dd[i].div(alloc, &diff, &step_r) catch unreachable;
        }
    }

    // Horner reconstruction: P(t) = dd[0] + (t - 0)(dd[1] + (t - 1)(...))
    var acc = try PolyRat.fromConstant(alloc, &dd[n - 1]);
    errdefer acc.deinit(alloc);

    var k: usize = n - 1;
    while (k > 0) {
        k -= 1;
        // acc = acc * (t - k) + dd[k]
        var lin = try PolyRat.fromI64Slice(alloc, &.{ -@as(i64, @intCast(k)), 1 });
        defer lin.deinit(alloc);
        var prod = try acc.mul(alloc, &lin);
        defer prod.deinit(alloc);
        var c_poly = try PolyRat.fromConstant(alloc, &dd[k]);
        defer c_poly.deinit(alloc);
        const next_acc = try prod.add(alloc, &c_poly);
        acc.deinit(alloc);
        acc = next_acc;
    }
    return acc;
}

/// Arithmetic in `K[x]` where `K = Q[t] / (r(t))` and `r(t)` is an irreducible `PolyRat`.
const KPoly = struct {
    /// Coefficients in `x` (degree `i` has coefficient `coeffs[i] in K`, reduced mod `r(t)`).
    coeffs: []PolyRat,

    fn deinit(self: *KPoly, alloc: Allocator) void {
        for (self.coeffs) |*c| c.deinit(alloc);
        if (self.coeffs.len > 0) alloc.free(self.coeffs);
        self.coeffs = &.{};
    }

    fn isZero(self: *const KPoly) bool {
        return self.coeffs.len == 0;
    }

    fn normalize(alloc: Allocator, buf: []PolyRat) Allocator.Error!KPoly {
        var len = buf.len;
        while (len > 0 and buf[len - 1].isZero()) {
            buf[len - 1].deinit(alloc);
            len -= 1;
        }
        if (len == 0) {
            alloc.free(buf);
            return .{ .coeffs = &.{} };
        }
        if (len == buf.len) return .{ .coeffs = buf };
        const shrunk = alloc.realloc(buf, len) catch {
            const out = try alloc.alloc(PolyRat, len);
            for (0..len) |i| {
                out[i] = buf[i];
                buf[i] = PolyRat.initZero();
            }
            alloc.free(buf);
            return .{ .coeffs = out };
        };
        return .{ .coeffs = shrunk };
    }

    fn kMul(alloc: Allocator, a: *const PolyRat, b: *const PolyRat, mod_r: *const PolyRat) Allocator.Error!PolyRat {
        if (a.isZero() or b.isZero()) return PolyRat.initZero();
        var prod = try a.mul(alloc, b);
        defer prod.deinit(alloc);
        var dr = prod.divRem(alloc, mod_r) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            else => unreachable,
        };
        defer dr.deinit(alloc);
        const res = dr.r;
        dr.r = PolyRat.initZero();
        return res;
    }

    fn kInv(alloc: Allocator, a: *const PolyRat, mod_r: *const PolyRat) Allocator.Error!PolyRat {
        var xg = a.gcdExt(alloc, mod_r) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            else => unreachable,
        };
        defer xg.deinit(alloc);
        // Because mod_r is irreducible and a != 0 mod mod_r, xg.g == 1 and a * xg.s == 1 (mod mod_r).
        var dr = xg.s.divRem(alloc, mod_r) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            else => unreachable,
        };
        defer dr.deinit(alloc);
        const res = dr.r;
        dr.r = PolyRat.initZero();
        return res;
    }

    fn makeMonicInX(alloc: Allocator, p: *const KPoly, mod_r: *const PolyRat) Allocator.Error!KPoly {
        if (p.coeffs.len == 0) return .{ .coeffs = &.{} };
        var inv_lc = try kInv(alloc, &p.coeffs[p.coeffs.len - 1], mod_r);
        defer inv_lc.deinit(alloc);
        const out = try alloc.alloc(PolyRat, p.coeffs.len);
        @memset(out, PolyRat.initZero());
        errdefer {
            for (out) |*c| c.deinit(alloc);
            alloc.free(out);
        }
        for (p.coeffs, 0..) |*c, i| {
            out[i] = try kMul(alloc, c, &inv_lc, mod_r);
        }
        return .{ .coeffs = out };
    }

    fn remInX(alloc: Allocator, a: *const KPoly, b: *const KPoly, mod_r: *const PolyRat) Allocator.Error!KPoly {
        std.debug.assert(!b.isZero());
        if (a.coeffs.len < b.coeffs.len) {
            const copy = try alloc.alloc(PolyRat, a.coeffs.len);
            @memset(copy, PolyRat.initZero());
            errdefer {
                for (copy) |*c| c.deinit(alloc);
                alloc.free(copy);
            }
            for (a.coeffs, 0..) |*c, i| copy[i] = try c.clone(alloc);
            return .{ .coeffs = copy };
        }

        const rem_buf = try alloc.alloc(PolyRat, a.coeffs.len);
        @memset(rem_buf, PolyRat.initZero());
        var rem_owned: ?[]PolyRat = rem_buf;
        errdefer if (rem_owned) |buf| {
            for (buf) |*c| c.deinit(alloc);
            alloc.free(buf);
        };
        for (a.coeffs, 0..) |*c, i| rem_buf[i] = try c.clone(alloc);

        var inv_lc_b = try kInv(alloc, &b.coeffs[b.coeffs.len - 1], mod_r);
        defer inv_lc_b.deinit(alloc);

        var rem_len = a.coeffs.len;
        const db = b.coeffs.len - 1;
        while (rem_len >= b.coeffs.len) {
            const shift = rem_len - b.coeffs.len;
            var factor = try kMul(alloc, &rem_buf[rem_len - 1], &inv_lc_b, mod_r);
            defer factor.deinit(alloc);

            rem_buf[rem_len - 1].deinit(alloc);
            rem_buf[rem_len - 1] = PolyRat.initZero();

            for (0..db) |j| {
                if (b.coeffs[j].isZero()) continue;
                var prod = try kMul(alloc, &factor, &b.coeffs[j], mod_r);
                defer prod.deinit(alloc);
                const diff = try rem_buf[shift + j].sub(alloc, &prod);
                rem_buf[shift + j].deinit(alloc);
                rem_buf[shift + j] = diff;
            }
            rem_len -= 1;
            while (rem_len > 0 and rem_buf[rem_len - 1].isZero()) rem_len -= 1;
        }

        const res = try normalize(alloc, rem_buf);
        rem_owned = null;
        return res;
    }

    fn clone(self: *const KPoly, alloc: Allocator) Allocator.Error!KPoly {
        if (self.coeffs.len == 0) return .{ .coeffs = &.{} };
        const buf = try alloc.alloc(PolyRat, self.coeffs.len);
        @memset(buf, PolyRat.initZero());
        errdefer {
            for (buf) |*c| c.deinit(alloc);
            alloc.free(buf);
        }
        for (self.coeffs, 0..) |*c, i| buf[i] = try c.clone(alloc);
        return .{ .coeffs = buf };
    }

    fn gcdMonic(alloc: Allocator, a_in: *const KPoly, b_in: *const KPoly, mod_r: *const PolyRat) Allocator.Error!KPoly {
        var a = try a_in.clone(alloc);
        defer a.deinit(alloc);
        var b = try b_in.clone(alloc);
        defer b.deinit(alloc);

        while (!b.isZero()) {
            const r = try remInX(alloc, &a, &b, mod_r);
            a.deinit(alloc);
            a = b;
            b = r;
        }
        return makeMonicInX(alloc, &a, mod_r);
    }

    /// Convert `KPoly` (`sum_i c_i(t) x^i`) to a 2-variable `MPolyRat` in `(t, x)` (var 0 = `t`, var 1 = `x`, `lex`).
    fn toBivariate(self: *const KPoly, alloc: Allocator) Allocator.Error!MPolyRat {
        var coeffs_list: std.ArrayList(RationalCoeff) = .empty;
        defer {
            for (coeffs_list.items) |*c| c.deinit(alloc);
            coeffs_list.deinit(alloc);
        }
        var exps_list: std.ArrayList(u64) = .empty;
        defer exps_list.deinit(alloc);

        for (self.coeffs, 0..) |*ct, x_deg| {
            for (0..ct.num.coeffs.len) |t_deg| {
                if (ct.num.coeffs[t_deg].isZero()) continue;
                var rc = RationalCoeff.initFromIntegers(alloc, &ct.num.coeffs[t_deg], &ct.den) catch |err| switch (err) {
                    error.OutOfMemory => return error.OutOfMemory,
                    error.DivisionByZero => unreachable,
                };
                errdefer rc.deinit(alloc);
                try coeffs_list.append(alloc, rc);
                rc = .zero;
                try exps_list.append(alloc, @intCast(t_deg));
                try exps_list.append(alloc, @intCast(x_deg));
            }
        }

        return MPolyRat.fromTerms(alloc, 2, .lex, coeffs_list.items, exps_list.items) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            else => unreachable,
        };
    }
};

/// Lift `C(x) in Q[x]` into `K[x]` (constant-in-`t` coefficients).
fn liftConstToKPoly(alloc: Allocator, p: *const PolyRat) Allocator.Error!KPoly {
    if (p.isZero()) return .{ .coeffs = &.{} };
    const n = p.num.coeffs.len;
    const buf = try alloc.alloc(PolyRat, n);
    @memset(buf, PolyRat.initZero());
    errdefer {
        for (buf) |*c| c.deinit(alloc);
        alloc.free(buf);
    }
    for (0..n) |i| {
        if (p.num.coeffs[i].isZero()) continue;
        var rc = RationalCoeff.initFromIntegers(alloc, &p.num.coeffs[i], &p.den) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            error.DivisionByZero => unreachable,
        };
        defer rc.deinit(alloc);
        buf[i] = try PolyRat.fromConstant(alloc, &rc);
    }
    return .{ .coeffs = buf };
}

/// Construct `B(x) - t * C'(x)` inside `K[x]` (reduced modulo `mod_r(t)`).
fn buildBMinusTCpInK(alloc: Allocator, b: *const PolyRat, cp: *const PolyRat, mod_r: *const PolyRat) Allocator.Error!KPoly {
    const n = @max(b.num.coeffs.len, cp.num.coeffs.len);
    if (n == 0) return .{ .coeffs = &.{} };
    const buf = try alloc.alloc(PolyRat, n);
    @memset(buf, PolyRat.initZero());
    var buf_owned: ?[]PolyRat = buf;
    errdefer if (buf_owned) |arr| {
        for (arr) |*c| c.deinit(alloc);
        alloc.free(arr);
    };

    for (0..n) |i| {
        var b_i = RationalCoeff.zero;
        defer b_i.deinit(alloc);
        if (i < b.num.coeffs.len and !b.num.coeffs[i].isZero()) {
            b_i = RationalCoeff.initFromIntegers(alloc, &b.num.coeffs[i], &b.den) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                error.DivisionByZero => unreachable,
            };
        }
        var neg_cp_i = RationalCoeff.zero;
        defer neg_cp_i.deinit(alloc);
        if (i < cp.num.coeffs.len and !cp.num.coeffs[i].isZero()) {
            neg_cp_i = RationalCoeff.initFromIntegers(alloc, &cp.num.coeffs[i], &cp.den) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                error.DivisionByZero => unreachable,
            };
            try neg_cp_i.negate(alloc);
        }
        var raw_t = try PolyRat.fromRationalSlice(alloc, &.{ b_i, neg_cp_i });
        defer raw_t.deinit(alloc);
        if (!raw_t.isZero()) {
            var dr = raw_t.divRem(alloc, mod_r) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                else => unreachable,
            };
            defer dr.deinit(alloc);
            buf[i] = dr.r;
            dr.r = PolyRat.initZero();
        }
    }
    const res = try KPoly.normalize(alloc, buf);
    buf_owned = null;
    return res;
}

/// Compute the exact complete symbolic antiderivative of `num(x) / den(x) in Q(x)`
/// using polynomial integration + Hermite reduction + Rothstein–Trager logarithmic integration.
pub fn integrateRational(alloc: Allocator, num: *const PolyRat, den: *const PolyRat) Error!RationalIntegral {
    if (den.isZero()) return error.DivisionByZero;

    var herm = try hermiteReduce(alloc, num, den);
    defer herm.deinit(alloc);

    var poly_part = try herm.poly_quot.integral(alloc);
    errdefer poly_part.deinit(alloc);
    var rat_num = herm.rat_num;
    herm.rat_num = PolyRat.initZero();
    errdefer rat_num.deinit(alloc);
    var rat_den = herm.rat_den;
    herm.rat_den = PolyRat.initZero();
    errdefer rat_den.deinit(alloc);

    var log_list: std.ArrayList(LogarithmicTerm) = .empty;
    errdefer {
        for (log_list.items) |*lt| lt.deinit(alloc);
        log_list.deinit(alloc);
    }

    if (!herm.rem_num.isZero() and !herm.rem_den.isConstant()) {
        // C = herm.rem_den (monic, square-free, deg = n >= 1), B = herm.rem_num (deg < n, gcd(B, C) == 1).
        const c_poly = &herm.rem_den;
        const b_poly = &herm.rem_num;
        const n = c_poly.num.coeffs.len - 1;
        var cp_poly = try c_poly.derivative(alloc);
        defer cp_poly.deinit(alloc);

        // Compute Rothstein-Trager resultant R(t) = Res_x(C(x), B(x) - t * C'(x)) via
        // evaluation at t = 0, 1, ..., n and exact Newton interpolation.
        const ys = try alloc.alloc(RationalCoeff, n + 1);
        @memset(ys, .zero);
        defer {
            for (ys) |*y| y.deinit(alloc);
            alloc.free(ys);
        }

        for (0..n + 1) |k| {
            var neg_k = try RationalCoeff.initInt(alloc, -@as(i64, @intCast(k)));
            defer neg_k.deinit(alloc);
            var scaled_cp = try cp_poly.scale(alloc, &neg_k);
            defer scaled_cp.deinit(alloc);
            var b_minus_kcp = try b_poly.add(alloc, &scaled_cp);
            defer b_minus_kcp.deinit(alloc);

            ys[k] = try c_poly.resultant(alloc, &b_minus_kcp);
        }

        var res_t = try interpolateSequentialInts(alloc, ys);
        defer res_t.deinit(alloc);

        var r_fac = res_t.factor(alloc) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            else => unreachable,
        };
        defer r_fac.deinit(alloc);

        var c_in_k = try liftConstToKPoly(alloc, c_poly);
        defer c_in_k.deinit(alloc);

        for (r_fac.factors) |*rf| {
            // Skip r(t) = t (zero residue contributes 0 * log(...)).
            if (rf.poly.coeffs.len == 2 and rf.poly.coeffs[0].isZero()) continue;

            var mod_r = try PolyRat.fromIntegerPoly(alloc, &rf.poly);
            defer mod_r.deinit(alloc);

            var bm_tcp = try buildBMinusTCpInK(alloc, b_poly, &cp_poly, &mod_r);
            defer bm_tcp.deinit(alloc);

            var v_k = try KPoly.gcdMonic(alloc, &c_in_k, &bm_tcp, &mod_r);
            defer v_k.deinit(alloc);

            var v_biv = try v_k.toBivariate(alloc);
            errdefer v_biv.deinit(alloc);
            var r_copy = try rf.poly.clone(alloc);
            errdefer r_copy.deinit(alloc);

            try log_list.append(alloc, .{
                .residue_poly = r_copy,
                .arg_poly = v_biv,
            });
            r_copy = PolyInt.initZero();
            v_biv = MPolyRat.initZero(2, .lex);
        }
    }

    return .{
        .poly_part = poly_part,
        .rat_num = rat_num,
        .rat_den = rat_den,
        .log_terms = try log_list.toOwnedSlice(alloc),
    };
}
