// SPDX-License-Identifier: MIT OR Apache-2.0
//! Clean-room multivariate polynomial factorization over `Z[x_0, ..., x_{n-1}]`
//! and `Q[x_0, ..., x_{n-1}]` (`chert.multivariate`).
//!
//! ## Algorithm
//! 1. Extract integer content and monomial factors `x_i^{e_i}`.
//! 2. Compute Musser square-free decomposition (`squareFree`).
//! 3. For each primitive, monomial-free, square-free factor:
//!    - 1 active variable: delegate to `polynomial.Integer.factor`.
//!    - >= 2 active variables: select main variable `x_m` minimizing leading-coefficient
//!      degree inflation, extract `x_m`-content recursively, find a small integer
//!      evaluation point `a` keeping `lc_{x_m}(f)(a) != 0` and `f(x_m, a)` square-free,
//!      factor univariate `f(x_m, a)`, transform `f(x_m, y + a)` into a strictly monic
//!      polynomial `F(X, y) = L(y)^{d-1} f(X/L(y), y + a) in Z[y][X]`, run binary-tree
//!      ideal-adic Hensel lifting modulo `(<y>^{D_y + 1}, p^{2^k})`, and recombine true
//!      factors via Zassenhaus subset search verified by exact multivariate division.

const std = @import("std");
const Allocator = std.mem.Allocator;
const IntegerCoeff = @import("../Integer.zig").Integer;
const RationalCoeff = @import("../Rational.zig").Rational;
const Modulus = @import("../Modulus.zig").Modulus;
const primes = @import("../primes.zig");
const PolyMod = @import("../polynomial/Modular.zig").Modular;
const PolyInt = @import("../polynomial/Integer.zig").Integer;
const ord = @import("order.zig");
const MonomialOrder = ord.MonomialOrder;
const MPolyInt = @import("Integer.zig").Integer;
const MPolyRat = @import("Rational.zig").Rational;

pub const Error = MPolyInt.Error;

// -----------------------------------------------------------------------------
// Univariate helpers over Z/MZ[X] (for Hensel lifting Bézout cofactors & updates)
// -----------------------------------------------------------------------------

fn modReduceInt(alloc: Allocator, x: *const IntegerCoeff, m: *const IntegerCoeff) Allocator.Error!IntegerCoeff {
    var r = IntegerCoeff.zero;
    errdefer r.deinit(alloc);
    r.remFloor(alloc, x, m) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        error.DivisionByZero => unreachable,
    };
    return r;
}

fn modPolyNormalize(alloc: Allocator, coeffs: []IntegerCoeff) Allocator.Error!PolyInt {
    var len = coeffs.len;
    while (len > 0 and coeffs[len - 1].isZero()) {
        coeffs[len - 1].deinit(alloc);
        len -= 1;
    }
    if (len == 0) {
        alloc.free(coeffs);
        return PolyInt.initZero();
    }
    if (len == coeffs.len) return .{ .coeffs = coeffs };
    const shrunk = alloc.realloc(coeffs, len) catch {
        const out = try alloc.alloc(IntegerCoeff, len);
        for (0..len) |i| {
            out[i] = coeffs[i];
            coeffs[i] = .zero;
        }
        alloc.free(coeffs);
        return .{ .coeffs = out };
    };
    return .{ .coeffs = shrunk };
}

fn polyModReduce(alloc: Allocator, p: *const PolyInt, m: *const IntegerCoeff) Allocator.Error!PolyInt {
    if (p.isZero()) return PolyInt.initZero();
    const buf = try alloc.alloc(IntegerCoeff, p.coeffs.len);
    @memset(buf, .zero);
    var owned: ?[]IntegerCoeff = buf;
    errdefer if (owned) |b| {
        for (b) |*c| c.deinit(alloc);
        alloc.free(b);
    };
    for (p.coeffs, 0..) |*c, i| {
        buf[i] = try modReduceInt(alloc, c, m);
    }
    const res = try modPolyNormalize(alloc, buf);
    owned = null;
    return res;
}

fn polyMulMod(alloc: Allocator, a: *const PolyInt, b: *const PolyInt, m: *const IntegerCoeff) Allocator.Error!PolyInt {
    if (a.isZero() or b.isZero()) return PolyInt.initZero();
    var prod = try a.mul(alloc, b);
    defer prod.deinit(alloc);
    return polyModReduce(alloc, &prod, m);
}

fn polyAddMod(alloc: Allocator, a: *const PolyInt, b: *const PolyInt, m: *const IntegerCoeff) Allocator.Error!PolyInt {
    var sum = try a.add(alloc, b);
    defer sum.deinit(alloc);
    return polyModReduce(alloc, &sum, m);
}

fn polySubMod(alloc: Allocator, a: *const PolyInt, b: *const PolyInt, m: *const IntegerCoeff) Allocator.Error!PolyInt {
    var diff = try a.sub(alloc, b);
    defer diff.deinit(alloc);
    return polyModReduce(alloc, &diff, m);
}

/// Divide `a` by monic `b` modulo `m` (assuming `b` is monic: `lc(b) == 1`).
fn polyDivRemMonicMod(
    alloc: Allocator,
    a: *const PolyInt,
    b: *const PolyInt,
    m: *const IntegerCoeff,
) Allocator.Error!struct { q: PolyInt, r: PolyInt } {
    std.debug.assert(!b.isZero());
    if (a.coeffs.len < b.coeffs.len) {
        return .{ .q = PolyInt.initZero(), .r = try polyModReduce(alloc, a, m) };
    }
    const db = b.coeffs.len - 1;
    const q_len = a.coeffs.len - db;

    const r_buf = try alloc.alloc(IntegerCoeff, a.coeffs.len);
    @memset(r_buf, .zero);
    var r_owned: ?[]IntegerCoeff = r_buf;
    errdefer if (r_owned) |buf| {
        for (buf) |*c| c.deinit(alloc);
        alloc.free(buf);
    };
    for (a.coeffs, 0..) |*c, i| r_buf[i] = try modReduceInt(alloc, c, m);

    const q_buf = try alloc.alloc(IntegerCoeff, q_len);
    @memset(q_buf, .zero);
    var q_owned: ?[]IntegerCoeff = q_buf;
    errdefer if (q_owned) |buf| {
        for (buf) |*c| c.deinit(alloc);
        alloc.free(buf);
    };

    var prod = IntegerCoeff.zero;
    defer prod.deinit(alloc);

    var i: usize = q_len;
    while (i > 0) {
        i -= 1;
        const lead_idx = i + db;
        if (r_buf[lead_idx].isZero()) continue;
        const qi = try modReduceInt(alloc, &r_buf[lead_idx], m);
        q_buf[i] = qi;
        r_buf[lead_idx].deinit(alloc);
        r_buf[lead_idx] = .zero;
        if (q_buf[i].isZero()) continue;
        for (0..db) |j| {
            if (b.coeffs[j].isZero()) continue;
            try prod.mul(alloc, &q_buf[i], &b.coeffs[j]);
            try r_buf[i + j].sub(alloc, &r_buf[i + j], &prod);
            r_buf[i + j].remFloor(alloc, &r_buf[i + j], m) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                error.DivisionByZero => unreachable,
            };
        }
    }

    var q_poly = try modPolyNormalize(alloc, q_buf);
    q_owned = null;
    errdefer q_poly.deinit(alloc);

    const r_poly = try modPolyNormalize(alloc, r_buf);
    r_owned = null;
    return .{ .q = q_poly, .r = r_poly };
}

fn polyRemMonicMod(alloc: Allocator, a: *const PolyInt, b: *const PolyInt, m: *const IntegerCoeff) Allocator.Error!PolyInt {
    var dr = try polyDivRemMonicMod(alloc, a, b, m);
    dr.q.deinit(alloc);
    return dr.r;
}

/// Convert `PolyInt` to `PolyMod` modulo `modulus`.
fn polyIntToMod(alloc: Allocator, p: *const PolyInt, modulus: Modulus) Allocator.Error!PolyMod {
    if (p.isZero()) return PolyMod.initZero(modulus);
    const buf = try alloc.alloc(u64, p.coeffs.len);
    defer alloc.free(buf);
    for (p.coeffs, 0..) |*c, i| {
        buf[i] = c.modU64(modulus.m) catch unreachable;
    }
    return PolyMod.fromSlice(alloc, modulus, buf);
}

/// Convert `PolyMod` to `PolyInt` with coefficients in `[0, p)`.
fn polyModToInt(alloc: Allocator, pm: *const PolyMod) Allocator.Error!PolyInt {
    if (pm.isZero()) return PolyInt.initZero();
    const buf = try alloc.alloc(IntegerCoeff, pm.coeffs.len);
    @memset(buf, .zero);
    errdefer {
        for (buf) |*c| c.deinit(alloc);
        alloc.free(buf);
    }
    for (pm.coeffs, 0..) |w, i| {
        buf[i] = try IntegerCoeff.initU64(alloc, w);
    }
    return .{ .coeffs = buf };
}

/// Compute univariate Bézout cofactors `S, T in (Z/MZ)[X]` for monic coprime `A, B in Z[X]`
/// where `M = p^(2^k)` (`k = lift_rounds`), satisfying:
///   `S * A + T * B == 1 (mod M)` with `deg(S) < deg(B)` and `deg(T) < deg(A)`.
fn computeLiftedBezout(
    alloc: Allocator,
    a: *const PolyInt,
    b: *const PolyInt,
    prime_mod: Modulus,
    lift_rounds: usize,
) Allocator.Error!struct { s: PolyInt, t: PolyInt } {
    var a_p = try polyIntToMod(alloc, a, prime_mod);
    defer a_p.deinit(alloc);
    var b_p = try polyIntToMod(alloc, b, prime_mod);
    defer b_p.deinit(alloc);

    var xg = a_p.gcdExt(alloc, &b_p) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => unreachable,
    };
    defer xg.deinit(alloc);

    var s = try polyModToInt(alloc, &xg.s);
    errdefer s.deinit(alloc);
    var t = try polyModToInt(alloc, &xg.t);
    errdefer t.deinit(alloc);

    var cur_m = try IntegerCoeff.initU64(alloc, prime_mod.m);
    defer cur_m.deinit(alloc);

    var one_p = try PolyInt.fromI64(alloc, 1);
    defer one_p.deinit(alloc);

    for (0..lift_rounds) |_| {
        var next_m = IntegerCoeff.zero;
        defer next_m.deinit(alloc);
        try next_m.mul(alloc, &cur_m, &cur_m);

        // E = (S * A + T * B - 1) mod next_m
        var sa = try polyMulMod(alloc, &s, a, &next_m);
        defer sa.deinit(alloc);
        var tb = try polyMulMod(alloc, &t, b, &next_m);
        defer tb.deinit(alloc);
        var satb = try polyAddMod(alloc, &sa, &tb, &next_m);
        defer satb.deinit(alloc);
        var e_poly = try polySubMod(alloc, &satb, &one_p, &next_m);
        defer e_poly.deinit(alloc);

        if (!e_poly.isZero()) {
            // Divide E * S by monic B mod next_m: E * S = q * B + r
            var es = try polyMulMod(alloc, &e_poly, &s, &next_m);
            defer es.deinit(alloc);
            var dr = try polyDivRemMonicMod(alloc, &es, b, &next_m);
            defer {
                dr.q.deinit(alloc);
                dr.r.deinit(alloc);
            }

            // S' = (S - r) mod next_m
            // T' = (T - E * T - A * q) mod next_m
            const next_s = try polySubMod(alloc, &s, &dr.r, &next_m);
            errdefer {
                var tmp = next_s;
                tmp.deinit(alloc);
            }
            var et = try polyMulMod(alloc, &e_poly, &t, &next_m);
            defer et.deinit(alloc);
            var aq = try polyMulMod(alloc, a, &dr.q, &next_m);
            defer aq.deinit(alloc);
            var corr_t = try polyAddMod(alloc, &et, &aq, &next_m);
            defer corr_t.deinit(alloc);
            const next_t = try polySubMod(alloc, &t, &corr_t, &next_m);

            s.deinit(alloc);
            t.deinit(alloc);
            s = next_s;
            t = next_t;
        }
        try cur_m.set(alloc, &next_m);
    }

    return .{ .s = s, .t = t };
}

// -----------------------------------------------------------------------------
// Multivariate helpers for shifting, evaluation, monic transform, and mod-M ops
// -----------------------------------------------------------------------------

/// Compute total degree in all variables other than `main_v`.
fn totalOtherDegree(p: *const MPolyInt, main_v: u32) u64 {
    var max_d: u64 = 0;
    for (0..p.coeffs.len) |t| {
        var s: u64 = 0;
        for (0..p.nvars) |v| {
            if (v == main_v) continue;
            s +|= p.expAt(t, v);
        }
        if (s > max_d) max_d = s;
    }
    return max_d;
}

/// Evaluate all variables `v != main_v` at `point[v]`, returning a univariate `PolyInt` in `main_v`.
fn evalAllExceptMain(
    alloc: Allocator,
    p: *const MPolyInt,
    main_v: u32,
    point: []const IntegerCoeff,
) Allocator.Error!PolyInt {
    if (p.isZero()) return PolyInt.initZero();
    const deg_m: usize = @intCast((p.degree(main_v) catch unreachable).?);
    const acc = try alloc.alloc(IntegerCoeff, deg_m + 1);
    @memset(acc, .zero);
    var acc_owned: ?[]IntegerCoeff = acc;
    errdefer if (acc_owned) |buf| {
        for (buf) |*c| c.deinit(alloc);
        alloc.free(buf);
    };

    var term_val = IntegerCoeff.zero;
    defer term_val.deinit(alloc);
    var pow_val = IntegerCoeff.zero;
    defer pow_val.deinit(alloc);

    for (0..p.coeffs.len) |t| {
        try term_val.set(alloc, &p.coeffs[t]);
        var vanished = false;
        for (0..p.nvars) |v| {
            if (v == main_v) continue;
            const e = p.expAt(t, v);
            if (e == 0) continue;
            if (point[v].isZero()) {
                vanished = true;
                break;
            }
            try pow_val.pow(alloc, &point[v], e);
            try term_val.mul(alloc, &term_val, &pow_val);
        }
        if (!vanished) {
            const em: usize = @intCast(p.expAt(t, main_v));
            try acc[em].add(alloc, &acc[em], &term_val);
        }
    }

    const res = try modPolyNormalize(alloc, acc);
    acc_owned = null;
    return res;
}

/// Substitute `x_v -> x_v + shift_v` for a single variable `var_idx` (with `shift_v != 0`).
fn shiftSingleVar(alloc: Allocator, p: *const MPolyInt, var_idx: u32, shift_v: *const IntegerCoeff) Error!MPolyInt {
    if (p.isZero() or shift_v.isZero()) return p.clone(alloc);
    const cols = try p.collectInVar(alloc, var_idx);
    defer {
        for (cols) |*c| c.deinit(alloc);
        alloc.free(cols);
    }
    if (cols.len <= 1) return p.clone(alloc);

    // Horner evaluation in var_idx of sum c_k * (x_v + shift_v)^k in full `p.nvars` ring:
    var x_v = try MPolyInt.fromVariable(alloc, p.nvars, p.order, var_idx);
    defer x_v.deinit(alloc);
    var s_poly = try MPolyInt.fromConstant(alloc, p.nvars, p.order, shift_v);
    defer s_poly.deinit(alloc);
    var lin = try x_v.add(alloc, &s_poly);
    defer lin.deinit(alloc);

    var acc = try MPolyInt.uncollectInVar(alloc, &.{cols[cols.len - 1]}, var_idx, p.order);
    errdefer acc.deinit(alloc);
    var k: usize = cols.len - 1;
    while (k > 0) {
        k -= 1;
        var prod = try acc.mul(alloc, &lin);
        defer prod.deinit(alloc);
        var ck_lifted = try MPolyInt.uncollectInVar(alloc, &.{cols[k]}, var_idx, p.order);
        defer ck_lifted.deinit(alloc);
        const next_acc = try prod.add(alloc, &ck_lifted);
        acc.deinit(alloc);
        acc = next_acc;
    }
    return acc;
}

/// Shift all variables `v != main_v` by `shifts[v]` (or `-shifts[v]` if `negate_shift` is true).
fn shiftOtherVars(
    alloc: Allocator,
    p: *const MPolyInt,
    main_v: u32,
    shifts: []const IntegerCoeff,
    negate_shift: bool,
) Error!MPolyInt {
    var cur = try p.clone(alloc);
    errdefer cur.deinit(alloc);
    var s = IntegerCoeff.zero;
    defer s.deinit(alloc);
    for (0..p.nvars) |v| {
        if (v == main_v or shifts[v].isZero()) continue;
        try s.set(alloc, &shifts[v]);
        if (negate_shift) try s.negate(alloc);
        const next = try shiftSingleVar(alloc, &cur, @intCast(v), &s);
        cur.deinit(alloc);
        cur = next;
    }
    return cur;
}

/// Reduce all coefficients of `p` modulo `m` into `[0, m)` (dropping terms congruent to 0).
fn mpolyModReduce(alloc: Allocator, p: *const MPolyInt, m: *const IntegerCoeff) Error!MPolyInt {
    if (p.isZero()) return MPolyInt.initZero(p.nvars, p.order);
    var cs: std.ArrayList(IntegerCoeff) = .empty;
    defer {
        for (cs.items) |*c| c.deinit(alloc);
        cs.deinit(alloc);
    }
    var es: std.ArrayList(u64) = .empty;
    defer es.deinit(alloc);

    for (0..p.coeffs.len) |t| {
        var r = try modReduceInt(alloc, &p.coeffs[t], m);
        errdefer r.deinit(alloc);
        if (r.isZero()) continue;
        try cs.append(alloc, r);
        r = .zero;
        for (0..p.nvars) |v| try es.append(alloc, p.expAt(t, v));
    }
    return MPolyInt.fromTerms(alloc, p.nvars, p.order, cs.items, es.items);
}

/// Reduce all coefficients of `p` symmetrically into `(-m/2, m/2]`.
fn mpolySymmetricMod(alloc: Allocator, p: *const MPolyInt, m: *const IntegerCoeff) Error!MPolyInt {
    if (p.isZero()) return MPolyInt.initZero(p.nvars, p.order);
    var half_m = IntegerCoeff.zero;
    defer half_m.deinit(alloc);
    try half_m.shiftRightFloor(alloc, m, 1);

    var cs: std.ArrayList(IntegerCoeff) = .empty;
    defer {
        for (cs.items) |*c| c.deinit(alloc);
        cs.deinit(alloc);
    }
    var es: std.ArrayList(u64) = .empty;
    defer es.deinit(alloc);

    for (0..p.coeffs.len) |t| {
        var r = try modReduceInt(alloc, &p.coeffs[t], m);
        errdefer r.deinit(alloc);
        if (r.isZero()) continue;
        if (r.order(&half_m) == .gt) {
            try r.sub(alloc, &r, m);
        }
        try cs.append(alloc, r);
        r = .zero;
        for (0..p.nvars) |v| try es.append(alloc, p.expAt(t, v));
    }
    return MPolyInt.fromTerms(alloc, p.nvars, p.order, cs.items, es.items);
}

/// Truncate `p` to total degree `<= max_y_deg` in variables `v != main_v` and reduce coeffs mod `m`.
fn mpolyTruncMod(
    alloc: Allocator,
    p: *const MPolyInt,
    main_v: u32,
    max_y_deg: u64,
    m: *const IntegerCoeff,
) Error!MPolyInt {
    if (p.isZero()) return MPolyInt.initZero(p.nvars, p.order);
    var cs: std.ArrayList(IntegerCoeff) = .empty;
    defer {
        for (cs.items) |*c| c.deinit(alloc);
        cs.deinit(alloc);
    }
    var es: std.ArrayList(u64) = .empty;
    defer es.deinit(alloc);

    for (0..p.coeffs.len) |t| {
        var yd: u64 = 0;
        for (0..p.nvars) |v| {
            if (v == main_v) continue;
            yd +|= p.expAt(t, v);
        }
        if (yd > max_y_deg) continue;
        var r = try modReduceInt(alloc, &p.coeffs[t], m);
        errdefer r.deinit(alloc);
        if (r.isZero()) continue;
        try cs.append(alloc, r);
        r = .zero;
        for (0..p.nvars) |v| try es.append(alloc, p.expAt(t, v));
    }
    return MPolyInt.fromTerms(alloc, p.nvars, p.order, cs.items, es.items);
}

/// Split `p` into homogeneous slices by total `y`-degree (all vars != `main_v`),
/// returning `buckets[0..max_y_deg + 1]` reduced modulo `m`.
fn splitByYDegree(
    alloc: Allocator,
    p: *const MPolyInt,
    main_v: u32,
    max_y_deg: usize,
    m: *const IntegerCoeff,
) Error![]MPolyInt {
    const buckets = try alloc.alloc(MPolyInt, max_y_deg + 1);
    for (buckets) |*b| b.* = MPolyInt.initZero(p.nvars, p.order);
    errdefer {
        for (buckets) |*b| b.deinit(alloc);
        alloc.free(buckets);
    }

    const c_lists = try alloc.alloc(std.ArrayList(IntegerCoeff), max_y_deg + 1);
    @memset(c_lists, .empty);
    defer {
        for (c_lists) |*l| {
            for (l.items) |*c| c.deinit(alloc);
            l.deinit(alloc);
        }
        alloc.free(c_lists);
    }
    const e_lists = try alloc.alloc(std.ArrayList(u64), max_y_deg + 1);
    @memset(e_lists, .empty);
    defer {
        for (e_lists) |*l| l.deinit(alloc);
        alloc.free(e_lists);
    }

    for (0..p.coeffs.len) |t| {
        var yd: u64 = 0;
        for (0..p.nvars) |v| {
            if (v == main_v) continue;
            yd +|= p.expAt(t, v);
        }
        if (yd > max_y_deg) continue;
        var r = try modReduceInt(alloc, &p.coeffs[t], m);
        errdefer r.deinit(alloc);
        if (r.isZero()) continue;
        const d_idx: usize = @intCast(yd);
        try c_lists[d_idx].append(alloc, r);
        r = .zero;
        for (0..p.nvars) |v| try e_lists[d_idx].append(alloc, p.expAt(t, v));
    }

    for (0..max_y_deg + 1) |d| {
        if (c_lists[d].items.len > 0) {
            buckets[d] = try MPolyInt.fromTerms(alloc, p.nvars, p.order, c_lists[d].items, e_lists[d].items);
        }
    }
    return buckets;
}

/// Compare two `y`-exponent slices (ignoring `main_v`) lexicographically.
fn compareYExps(a: []const u64, b: []const u64, main_v: u32) std.math.Order {
    for (0..a.len) |v| {
        if (v == main_v) continue;
        if (a[v] != b[v]) return std.math.order(a[v], b[v]);
    }
    return .eq;
}

/// Ideal-adic linear Hensel lift of a single binary split `(A_0, B_0)` of monic `F_node`
/// modulo `(<y>^{max_y_deg + 1}, M)` where `M = prime_mod^(2^lift_rounds)`.
fn liftPairModIdeal(
    alloc: Allocator,
    f_node: *const MPolyInt,
    a0: *const PolyInt,
    b0: *const PolyInt,
    main_v: u32,
    max_y_deg: usize,
    prime_mod: Modulus,
    lift_rounds: usize,
    m: *const IntegerCoeff,
) Error!struct { a: MPolyInt, b: MPolyInt } {
    const nv: usize = f_node.nvars;
    var a0_m = try polyModReduce(alloc, a0, m);
    defer a0_m.deinit(alloc);
    var b0_m = try polyModReduce(alloc, b0, m);
    defer b0_m.deinit(alloc);

    var bez = try computeLiftedBezout(alloc, &a0_m, &b0_m, prime_mod, lift_rounds);
    defer {
        bez.s.deinit(alloc);
        bez.t.deinit(alloc);
    }

    const f_by_deg = try splitByYDegree(alloc, f_node, main_v, max_y_deg, m);
    defer {
        for (f_by_deg) |*b| b.deinit(alloc);
        alloc.free(f_by_deg);
    }

    const a_by_deg = try alloc.alloc(MPolyInt, max_y_deg + 1);
    for (a_by_deg) |*p| p.* = MPolyInt.initZero(f_node.nvars, f_node.order);
    defer {
        for (a_by_deg) |*p| p.deinit(alloc);
        alloc.free(a_by_deg);
    }
    const b_by_deg = try alloc.alloc(MPolyInt, max_y_deg + 1);
    for (b_by_deg) |*p| p.* = MPolyInt.initZero(f_node.nvars, f_node.order);
    defer {
        for (b_by_deg) |*p| p.deinit(alloc);
        alloc.free(b_by_deg);
    }

    a_by_deg[0] = try MPolyInt.fromUnivariate(alloc, f_node.nvars, f_node.order, main_v, &a0_m);
    b_by_deg[0] = try MPolyInt.fromUnivariate(alloc, f_node.nvars, f_node.order, main_v, &b0_m);

    const deg_a0 = a0_m.coeffs.len - 1;
    const deg_b0 = b0_m.coeffs.len - 1;
    const max_e_len = deg_a0 + deg_b0; // deg_X(E_t) < deg_a0 + deg_b0 strictly

    for (1..max_y_deg + 1) |t| {
        // E_t = (F_t - sum_{j=1}^{t-1} A_j * B_{t-j}) mod M
        var e_t = try f_by_deg[t].clone(alloc);
        defer e_t.deinit(alloc);

        for (1..t) |j| {
            if (a_by_deg[j].isZero() or b_by_deg[t - j].isZero()) continue;
            var prod = try a_by_deg[j].mul(alloc, &b_by_deg[t - j]);
            defer prod.deinit(alloc);
            var prod_m = try mpolyModReduce(alloc, &prod, m);
            defer prod_m.deinit(alloc);
            var diff = try e_t.sub(alloc, &prod_m);
            defer diff.deinit(alloc);
            const next_e = try mpolyModReduce(alloc, &diff, m);
            e_t.deinit(alloc);
            e_t = next_e;
        }
        if (e_t.isZero()) continue;

        // Sort term indices of e_t by their y-monomial (ignoring main_v) so we group each y^alpha cleanly.
        const n_terms = e_t.coeffs.len;
        const term_exps = try alloc.alloc(u64, n_terms * nv);
        defer alloc.free(term_exps);
        for (0..n_terms) |ti| {
            for (0..nv) |v| term_exps[ti * nv + v] = e_t.expAt(ti, v);
        }
        const idxs = try alloc.alloc(usize, n_terms);
        defer alloc.free(idxs);
        for (0..n_terms) |i| idxs[i] = i;

        const GroupCtx = struct {
            exps: []const u64,
            nv: usize,
            main_v: u32,

            fn lessThan(ctx: @This(), i: usize, j: usize) bool {
                const ea = ctx.exps[i * ctx.nv .. (i + 1) * ctx.nv];
                const eb = ctx.exps[j * ctx.nv .. (j + 1) * ctx.nv];
                return compareYExps(ea, eb, ctx.main_v) == .lt;
            }
        };
        std.mem.sort(usize, idxs, GroupCtx{ .exps = term_exps, .nv = nv, .main_v = main_v }, GroupCtx.lessThan);

        var da_coeffs: std.ArrayList(IntegerCoeff) = .empty;
        defer {
            for (da_coeffs.items) |*c| c.deinit(alloc);
            da_coeffs.deinit(alloc);
        }
        var da_exps: std.ArrayList(u64) = .empty;
        defer da_exps.deinit(alloc);

        var db_coeffs: std.ArrayList(IntegerCoeff) = .empty;
        defer {
            for (db_coeffs.items) |*c| c.deinit(alloc);
            db_coeffs.deinit(alloc);
        }
        var db_exps: std.ArrayList(u64) = .empty;
        defer db_exps.deinit(alloc);

        var pos: usize = 0;
        while (pos < n_terms) {
            const first_idx = idxs[pos];
            const y_alpha = term_exps[first_idx * nv .. (first_idx + 1) * nv];
            var end = pos + 1;
            while (end < n_terms) : (end += 1) {
                const next_exps = term_exps[idxs[end] * nv .. (idxs[end] + 1) * nv];
                if (compareYExps(y_alpha, next_exps, main_v) != .eq) break;
            }

            // Assemble univariate e_alpha(X) from idxs[pos..end].
            const e_buf = try alloc.alloc(IntegerCoeff, max_e_len);
            @memset(e_buf, .zero);
            var e_owned: ?[]IntegerCoeff = e_buf;
            errdefer if (e_owned) |buf| {
                for (buf) |*c| c.deinit(alloc);
                alloc.free(buf);
            };
            for (idxs[pos..end]) |ti| {
                const ex: usize = @intCast(term_exps[ti * nv + main_v]);
                try e_buf[ex].add(alloc, &e_buf[ex], &e_t.coeffs[ti]);
                e_buf[ex].remFloor(alloc, &e_buf[ex], m) catch |err| switch (err) {
                    error.OutOfMemory => return error.OutOfMemory,
                    error.DivisionByZero => unreachable,
                };
            }
            var e_alpha = try modPolyNormalize(alloc, e_buf);
            e_owned = null;
            defer e_alpha.deinit(alloc);

            if (!e_alpha.isZero()) {
                // dA_alpha = (e_alpha * T_0) mod (A_0, M)
                var et0 = try polyMulMod(alloc, &e_alpha, &bez.t, m);
                defer et0.deinit(alloc);
                var da_alpha = try polyRemMonicMod(alloc, &et0, &a0_m, m);
                defer da_alpha.deinit(alloc);

                for (da_alpha.coeffs, 0..) |*c, x_deg| {
                    if (c.isZero()) continue;
                    var cc = try c.clone(alloc);
                    errdefer cc.deinit(alloc);
                    try da_coeffs.append(alloc, cc);
                    cc = .zero;
                    for (0..nv) |v| {
                        try da_exps.append(alloc, if (v == main_v) @intCast(x_deg) else y_alpha[v]);
                    }
                }

                // dB_alpha = (e_alpha * S_0) mod (B_0, M)
                var es0 = try polyMulMod(alloc, &e_alpha, &bez.s, m);
                defer es0.deinit(alloc);
                var db_alpha = try polyRemMonicMod(alloc, &es0, &b0_m, m);
                defer db_alpha.deinit(alloc);

                for (db_alpha.coeffs, 0..) |*c, x_deg| {
                    if (c.isZero()) continue;
                    var cc = try c.clone(alloc);
                    errdefer cc.deinit(alloc);
                    try db_coeffs.append(alloc, cc);
                    cc = .zero;
                    for (0..nv) |v| {
                        try db_exps.append(alloc, if (v == main_v) @intCast(x_deg) else y_alpha[v]);
                    }
                }
            }
            pos = end;
        }

        if (da_coeffs.items.len > 0) {
            a_by_deg[t] = try MPolyInt.fromTerms(alloc, f_node.nvars, f_node.order, da_coeffs.items, da_exps.items);
        }
        if (db_coeffs.items.len > 0) {
            b_by_deg[t] = try MPolyInt.fromTerms(alloc, f_node.nvars, f_node.order, db_coeffs.items, db_exps.items);
        }
    }

    // Reassemble A and B by summing across y-degrees.
    var a_out = MPolyInt.initZero(f_node.nvars, f_node.order);
    errdefer a_out.deinit(alloc);
    var b_out = MPolyInt.initZero(f_node.nvars, f_node.order);
    errdefer b_out.deinit(alloc);

    for (0..max_y_deg + 1) |d| {
        if (!a_by_deg[d].isZero()) {
            const next_a = try a_out.add(alloc, &a_by_deg[d]);
            a_out.deinit(alloc);
            a_out = next_a;
        }
        if (!b_by_deg[d].isZero()) {
            const next_b = try b_out.add(alloc, &b_by_deg[d]);
            b_out.deinit(alloc);
            b_out = next_b;
        }
    }
    return .{ .a = a_out, .b = b_out };
}

/// Recursively lift monic univariate factors `u_factors` of `f_node` via a binary tree
/// modulo `(<y>^{max_y_deg + 1}, M)`.
fn liftTreeModIdeal(
    alloc: Allocator,
    f_node: *const MPolyInt,
    u_factors: []const PolyInt,
    main_v: u32,
    max_y_deg: usize,
    prime_mod: Modulus,
    lift_rounds: usize,
    m: *const IntegerCoeff,
    out: *std.ArrayList(MPolyInt),
) Error!void {
    if (u_factors.len == 1) {
        var copy = try mpolyTruncMod(alloc, f_node, main_v, max_y_deg, m);
        errdefer copy.deinit(alloc);
        try out.append(alloc, copy);
        copy = MPolyInt.initZero(f_node.nvars, f_node.order);
        return;
    }
    const mid = u_factors.len / 2;

    var a0 = try PolyInt.fromI64(alloc, 1);
    defer a0.deinit(alloc);
    for (u_factors[0..mid]) |*u| {
        const next = try a0.mul(alloc, u);
        a0.deinit(alloc);
        a0 = next;
    }

    var b0 = try PolyInt.fromI64(alloc, 1);
    defer b0.deinit(alloc);
    for (u_factors[mid..]) |*u| {
        const next = try b0.mul(alloc, u);
        b0.deinit(alloc);
        b0 = next;
    }

    var pair = try liftPairModIdeal(alloc, f_node, &a0, &b0, main_v, max_y_deg, prime_mod, lift_rounds, m);
    defer {
        pair.a.deinit(alloc);
        pair.b.deinit(alloc);
    }

    try liftTreeModIdeal(alloc, &pair.a, u_factors[0..mid], main_v, max_y_deg, prime_mod, lift_rounds, m, out);
    try liftTreeModIdeal(alloc, &pair.b, u_factors[mid..], main_v, max_y_deg, prime_mod, lift_rounds, m, out);
}

/// Convert a true monic factor `H(X, y)` of `F(X, y) = L(y)^{d-1} f_shift(X/L(y), y)`
/// back to the primitive factor `h(x, y)` of `f_shift(x, y)` via `X -> L(y) * x` and
/// dividing by its `main_v`-content (over `Z[y]`, where `l_y` lives in `nvars - 1` vars).
fn unmonicFactor(
    alloc: Allocator,
    h_monic: *const MPolyInt,
    l_y: *const MPolyInt,
    main_v: u32,
) Error!MPolyInt {
    if (l_y.isConstant() and l_y.leadingCoeff().isOne()) {
        var pp = try h_monic.primitivePart(alloc);
        defer pp.deinit(alloc);
        const res = pp.prim;
        pp.prim = MPolyInt.initZero(h_monic.nvars, h_monic.order);
        return res;
    }

    const sub_nv = l_y.nvars;
    const cols = try h_monic.collectInVar(alloc, main_v);
    defer {
        for (cols) |*c| c.deinit(alloc);
        alloc.free(cols);
    }

    // Substitute X = L(y) * x in (nvars - 1)-variable coefficient ring: term j gets multiplied by L(y)^j.
    const scaled = try alloc.alloc(MPolyInt, cols.len);
    for (scaled) |*p| p.* = MPolyInt.initZero(sub_nv, h_monic.order);
    defer {
        for (scaled) |*p| p.deinit(alloc);
        alloc.free(scaled);
    }

    var l_pow = try MPolyInt.fromI64(alloc, sub_nv, h_monic.order, 1);
    defer l_pow.deinit(alloc);
    for (cols, 0..) |*c, j| {
        if (!c.isZero()) {
            scaled[j] = try c.mul(alloc, &l_pow);
        }
        if (j + 1 < cols.len) {
            const next_lp = try l_pow.mul(alloc, l_y);
            l_pow.deinit(alloc);
            l_pow = next_lp;
        }
    }

    // Divide out content in Z[y] (which equals L(y)^m / lc_x(h) up to sign).
    var cont = try MPolyInt.polyContentOverRing(alloc, scaled);
    defer cont.deinit(alloc);

    if (!cont.isConstant()) {
        for (scaled) |*s| {
            if (!s.isZero()) {
                const q = try s.divExact(alloc, &cont);
                s.deinit(alloc);
                s.* = q;
            }
        }
    }

    var h_full = try MPolyInt.uncollectInVar(alloc, scaled, main_v, h_monic.order);
    defer h_full.deinit(alloc);

    var pp = try h_full.primitivePart(alloc);
    defer pp.deinit(alloc);
    const res = pp.prim;
    pp.prim = MPolyInt.initZero(h_monic.nvars, h_monic.order);
    return res;
}

/// Core recursive factorization of a primitive, monomial-free, square-free `MPolyInt`.
fn factorSquareFreePrimitive(
    alloc: Allocator,
    f_in: *const MPolyInt,
    mult: u32,
    out: *std.ArrayList(MPolyInt.Factor),
) Error!void {
    if (f_in.isConstant()) return;

    var pp_in = try f_in.primitivePart(alloc);
    defer pp_in.deinit(alloc);
    const f = &pp_in.prim;

    // Count active variables.
    var active_count: usize = 0;
    var last_active: u32 = 0;
    for (0..f.nvars) |v| {
        const dv = (try f.degree(@intCast(v))).?;
        if (dv > 0) {
            active_count += 1;
            last_active = @intCast(v);
        }
    }
    if (active_count == 0) return;

    // Single active variable: delegate to univariate polynomial.Integer.factor!
    if (active_count == 1) {
        var u = try f.toUnivariate(alloc, last_active);
        defer u.deinit(alloc);
        var u_fac = u.factor(alloc) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            else => unreachable,
        };
        defer u_fac.deinit(alloc);
        for (u_fac.factors) |*uf| {
            var mp = try MPolyInt.fromUnivariate(alloc, f.nvars, f.order, last_active, &uf.poly);
            errdefer mp.deinit(alloc);
            var mp_pp = try mp.primitivePart(alloc);
            mp.deinit(alloc);
            errdefer mp_pp.deinit(alloc);
            try out.append(alloc, .{ .poly = mp_pp.prim, .exp = mult * uf.exp });
            mp_pp.prim = MPolyInt.initZero(f.nvars, f.order);
            mp_pp.content.deinit(alloc);
        }
        return;
    }

    // Choose main variable minimizing monic degree inflation (d - 1) * deg_y(lc_v(f)) + deg_y(f).
    var main_v: u32 = last_active;
    var best_score: u64 = std.math.maxInt(u64);
    var best_deg_m: u64 = std.math.maxInt(u64);
    for (0..f.nvars) |v| {
        const dv = (try f.degree(@intCast(v))).?;
        if (dv == 0) continue;
        const cols_v = try f.collectInVar(alloc, @intCast(v));
        defer {
            for (cols_v) |*c| c.deinit(alloc);
            alloc.free(cols_v);
        }
        const lc_deg: u64 = cols_v[cols_v.len - 1].totalDegree() orelse 0;
        const y_deg = totalOtherDegree(f, @intCast(v));
        const score = (dv - 1) *| lc_deg +| y_deg;
        if (score < best_score or (score == best_score and dv < best_deg_m)) {
            best_score = score;
            best_deg_m = dv;
            main_v = @intCast(v);
        }
    }

    // Separate content in main_v (over Z[other vars]).
    const cols_main = try f.collectInVar(alloc, main_v);
    defer {
        for (cols_main) |*c| c.deinit(alloc);
        alloc.free(cols_main);
    }
    var cont_sub = try MPolyInt.polyContentOverRing(alloc, cols_main);
    defer cont_sub.deinit(alloc);
    if (!cont_sub.isConstant()) {
        var cont_v = try MPolyInt.uncollectInVar(alloc, &.{cont_sub}, main_v, f.order);
        defer cont_v.deinit(alloc);
        try factorSquareFreePrimitive(alloc, &cont_v, mult, out);
        var f_prim_v = try f.divExact(alloc, &cont_v);
        defer f_prim_v.deinit(alloc);
        try factorSquareFreePrimitive(alloc, &f_prim_v, mult, out);
        return;
    }

    const lc_main = &cols_main[cols_main.len - 1];
    const deg_m = cols_main.len - 1;
    const sub_nv: u32 = f.nvars - 1;

    // Find a small integer evaluation point `eval_pt` for other active variables such that:
    //   1) lc_main(eval_pt) != 0
    //   2) f_0(x) = f(main_v = x, others = eval_pt) is square-free.
    const eval_pt = try alloc.alloc(IntegerCoeff, f.nvars);
    @memset(eval_pt, .zero);
    defer {
        for (eval_pt) |*c| c.deinit(alloc);
        alloc.free(eval_pt);
    }
    const eval_pt_sub = try alloc.alloc(IntegerCoeff, sub_nv);
    @memset(eval_pt_sub, .zero);
    defer {
        for (eval_pt_sub) |*c| c.deinit(alloc);
        alloc.free(eval_pt_sub);
    }

    var f0 = PolyInt.initZero();
    defer f0.deinit(alloc);

    var rng_state: u64 = 0x9e3779b97f4a7c15;
    var attempt: usize = 0;
    while (true) : (attempt += 1) {
        if (attempt == 0) {
            for (eval_pt) |*c| {
                c.deinit(alloc);
                c.* = .zero;
            }
        } else {
            // Deterministic growing range of small integers: first +/-1, +/-2, ...
            const bound: i64 = @intCast(@min(1 + attempt / 2, 1000));
            for (0..f.nvars) |v| {
                if (v == main_v) continue;
                const dv = (try f.degree(@intCast(v))).?;
                if (dv == 0) continue;
                rng_state = rng_state *% 6364136223846793005 +% 1442695040888963407;
                const span: u64 = @intCast(2 * bound + 1);
                const val: i64 = @as(i64, @intCast((rng_state >> 17) % span)) - bound;
                try eval_pt[v].setI64(alloc, val);
            }
        }

        // Copy non-main_v coordinates into eval_pt_sub for lc_main (which has sub_nv vars).
        var sv: usize = 0;
        for (0..f.nvars) |v| {
            if (v == main_v) continue;
            try eval_pt_sub[sv].set(alloc, &eval_pt[v]);
            sv += 1;
        }

        // Check lc_main(eval_pt_sub) != 0.
        var lc_val = try lc_main.eval(alloc, eval_pt_sub);
        defer lc_val.deinit(alloc);
        if (lc_val.isZero()) continue;

        var cand_f0 = try evalAllExceptMain(alloc, f, main_v, eval_pt);
        errdefer cand_f0.deinit(alloc);
        if (cand_f0.coeffs.len != deg_m + 1) {
            cand_f0.deinit(alloc);
            continue;
        }
        var df0 = try cand_f0.derivative(alloc);
        defer df0.deinit(alloc);
        var g0 = cand_f0.gcd(alloc, &df0) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            else => unreachable,
        };
        defer g0.deinit(alloc);
        if (g0.coeffs.len <= 1) {
            f0 = cand_f0;
            break;
        }
        cand_f0.deinit(alloc);
    }

    // Factor univariate f_0(x) over Z[x].
    var u_fac = f0.factor(alloc) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => unreachable,
    };
    defer u_fac.deinit(alloc);

    // Irreducibility shortcut!
    if (u_fac.factors.len <= 1) {
        var f_copy = try f.clone(alloc);
        errdefer f_copy.deinit(alloc);
        try out.append(alloc, .{ .poly = f_copy, .exp = mult });
        f_copy = MPolyInt.initZero(f.nvars, f.order);
        return;
    }

    // Shift other variables y_v = x_v - eval_pt[v], so f_shift(main_v, 0) == f0(main_v).
    var f_shift = try shiftOtherVars(alloc, f, main_v, eval_pt, false);
    defer f_shift.deinit(alloc);

    const cols_shift = try f_shift.collectInVar(alloc, main_v);
    defer {
        for (cols_shift) |*c| c.deinit(alloc);
        alloc.free(cols_shift);
    }
    const l_y = &cols_shift[deg_m];

    // Monic transformation in (sub_nv)-var coeff ring:
    // F(X, y) = L(y)^{d-1} * f_shift(X / L(y), y) = X^d + sum_{j=0}^{d-1} c_j(y) * L(y)^{d-1-j} X^j.
    const f_monic_cols = try alloc.alloc(MPolyInt, deg_m + 1);
    for (f_monic_cols) |*p| p.* = MPolyInt.initZero(sub_nv, f.order);
    defer {
        for (f_monic_cols) |*p| p.deinit(alloc);
        alloc.free(f_monic_cols);
    }
    f_monic_cols[deg_m] = try MPolyInt.fromI64(alloc, sub_nv, f.order, 1);

    var l_pow = try MPolyInt.fromI64(alloc, sub_nv, f.order, 1);
    defer l_pow.deinit(alloc);
    var j_idx: usize = deg_m;
    while (j_idx > 0) {
        j_idx -= 1;
        if (!cols_shift[j_idx].isZero()) {
            f_monic_cols[j_idx] = try cols_shift[j_idx].mul(alloc, &l_pow);
        }
        if (j_idx > 0) {
            const next_lp = try l_pow.mul(alloc, l_y);
            l_pow.deinit(alloc);
            l_pow = next_lp;
        }
    }

    var f_monic = try MPolyInt.uncollectInVar(alloc, f_monic_cols, main_v, f.order);
    defer f_monic.deinit(alloc);

    // Construct monic integer base factors U_i(X) in Z[X] from u_fac.factors[i]:
    //   U_i(X) = X^{d_i} + sum_{j=0}^{d_i - 1} (u_{i,j} * (L_0 / lc(u_i)) * L_0^{d_i - 1 - j}) X^j
    const l0 = &f0.coeffs[deg_m];
    const r = u_fac.factors.len;
    const u_monics = try alloc.alloc(PolyInt, r);
    for (u_monics) |*u| u.* = PolyInt.initZero();
    defer {
        for (u_monics) |*u| u.deinit(alloc);
        alloc.free(u_monics);
    }

    for (u_fac.factors, 0..) |*uf, idx| {
        const di = uf.poly.coeffs.len - 1;
        var q_i = IntegerCoeff.zero;
        defer q_i.deinit(alloc);
        q_i.divExactChecked(alloc, l0, &uf.poly.coeffs[di]) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            else => unreachable,
        };

        const u_buf = try alloc.alloc(IntegerCoeff, di + 1);
        @memset(u_buf, .zero);
        errdefer {
            for (u_buf) |*c| c.deinit(alloc);
            alloc.free(u_buf);
        }
        u_buf[di] = .one;

        var scale_pow = try q_i.clone(alloc);
        defer scale_pow.deinit(alloc);
        var k: usize = di;
        while (k > 0) {
            k -= 1;
            if (!uf.poly.coeffs[k].isZero()) {
                try u_buf[k].mul(alloc, &uf.poly.coeffs[k], &scale_pow);
            }
            if (k > 0) {
                try scale_pow.mul(alloc, &scale_pow, l0);
            }
        }
        u_monics[idx] = .{ .coeffs = u_buf };
    }

    // Compute Gelfond coefficient bound for any factor H(X, y) | F(X, y):
    //   ||H||_inf <= 2^(sum_v deg_v(F)) * ||F||_1
    var sum_degs: usize = 0;
    for (0..f_monic.nvars) |v| {
        sum_degs += @intCast((try f_monic.degree(@intCast(v))) orelse 0);
    }
    var max_c_bits: usize = 1;
    for (f_monic.coeffs) |*c| {
        const bl = c.bitLen();
        if (bl > max_c_bits) max_c_bits = bl;
    }
    const len_bits: usize = if (f_monic.coeffs.len <= 1) 1 else (64 - @as(usize, @clz(@as(u64, f_monic.coeffs.len))));
    const needed_bits: usize = sum_degs + max_c_bits + len_bits + 4;

    // Pick a 60-bit prime p such that F(X, 0) mod p is square-free (i.e. prod(U_i) mod p is square-free).
    var f0_monic = try PolyInt.fromI64(alloc, 1);
    defer f0_monic.deinit(alloc);
    for (u_monics) |*u| {
        const next = try f0_monic.mul(alloc, u);
        f0_monic.deinit(alloc);
        f0_monic = next;
    }

    var p_val: u64 = primes.prevPrimeU64((@as(u64, 1) << 60) - 1).?;
    var prime_mod: Modulus = undefined;
    while (true) {
        prime_mod = Modulus.init(p_val) catch unreachable;
        var fp = try polyIntToMod(alloc, &f0_monic, prime_mod);
        defer fp.deinit(alloc);
        if (fp.coeffs.len == f0_monic.coeffs.len) {
            var dfp = try fp.derivative(alloc);
            defer dfp.deinit(alloc);
            var gp = fp.gcd(alloc, &dfp) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                else => unreachable,
            };
            defer gp.deinit(alloc);
            if (gp.coeffs.len <= 1) break;
        }
        p_val = primes.prevPrimeU64(p_val - 1).?;
    }

    // Choose lift_rounds k so M = p^(2^k) has > needed_bits bits.
    var lift_rounds: usize = 0;
    var m_big = try IntegerCoeff.initU64(alloc, p_val);
    defer m_big.deinit(alloc);
    while (m_big.bitLen() <= needed_bits) {
        try m_big.mul(alloc, &m_big, &m_big);
        lift_rounds += 1;
    }

    const max_y_deg: usize = @intCast(totalOtherDegree(&f_monic, main_v));

    // Binary-tree ideal-adic Hensel lift!
    var lifted: std.ArrayList(MPolyInt) = .empty;
    defer {
        for (lifted.items) |*p| p.deinit(alloc);
        lifted.deinit(alloc);
    }
    try liftTreeModIdeal(alloc, &f_monic, u_monics, main_v, max_y_deg, prime_mod, lift_rounds, &m_big, &lifted);

    // Zassenhaus subset recombination verified by exact multivariate division into F_rem!
    var active = try alloc.alloc(usize, lifted.items.len);
    defer alloc.free(active);
    for (0..lifted.items.len) |i| active[i] = i;
    var active_len: usize = lifted.items.len;

    var f_monic_rem = try f_monic.clone(alloc);
    defer f_monic_rem.deinit(alloc);
    var f_shift_rem = try f_shift.clone(alloc);
    defer f_shift_rem.deinit(alloc);

    var subset_size: usize = 1;
    while (subset_size * 2 <= active_len) {
        var found_factor = false;

        // Lexicographic combination generator over indices 0..active_len of size subset_size.
        const comb = try alloc.alloc(usize, subset_size);
        defer alloc.free(comb);
        for (0..subset_size) |i| comb[i] = i;

        while (true) {
            const rem_y_deg: u64 = totalOtherDegree(&f_monic_rem, main_v);

            // Multiply lifted factors in comb modulo (<y>^{rem_y_deg + 1}, M).
            var h_mod = try lifted.items[active[comb[0]]].clone(alloc);
            defer h_mod.deinit(alloc);
            for (1..subset_size) |ci| {
                var prod = try h_mod.mul(alloc, &lifted.items[active[comb[ci]]]);
                defer prod.deinit(alloc);
                const next_h = try mpolyTruncMod(alloc, &prod, main_v, rem_y_deg, &m_big);
                h_mod.deinit(alloc);
                h_mod = next_h;
            }

            var h_cand = try mpolySymmetricMod(alloc, &h_mod, &m_big);
            defer h_cand.deinit(alloc);

            // Exact trial division directly in Z[X, y]!
            const div_res = f_monic_rem.divExact(alloc, &h_cand);
            if (div_res) |q_monic_val| {
                var q_monic = q_monic_val;
                errdefer q_monic.deinit(alloc);

                // Recover true primitive factor h_shift(x, y) of f_shift and shift back y -> y - a!
                var h_shift = try unmonicFactor(alloc, &h_cand, l_y, main_v);
                defer h_shift.deinit(alloc);

                var q_shift = try f_shift_rem.divExact(alloc, &h_shift);
                errdefer q_shift.deinit(alloc);

                var h_orig_raw = try shiftOtherVars(alloc, &h_shift, main_v, eval_pt, true);
                defer h_orig_raw.deinit(alloc);
                var h_orig_pp = try h_orig_raw.primitivePart(alloc);
                errdefer h_orig_pp.deinit(alloc);

                try out.append(alloc, .{ .poly = h_orig_pp.prim, .exp = mult });
                h_orig_pp.prim = MPolyInt.initZero(f.nvars, f.order);
                h_orig_pp.content.deinit(alloc);

                f_monic_rem.deinit(alloc);
                f_monic_rem = q_monic;
                f_shift_rem.deinit(alloc);
                f_shift_rem = q_shift;

                // Remove comb indices from active (in reverse order so indices stay valid).
                var ci_rev: usize = subset_size;
                while (ci_rev > 0) {
                    ci_rev -= 1;
                    const pos_rm = comb[ci_rev];
                    var k_mv = pos_rm;
                    while (k_mv + 1 < active_len) : (k_mv += 1) {
                        active[k_mv] = active[k_mv + 1];
                    }
                    active_len -= 1;
                }

                found_factor = true;
                break;
            } else |err| switch (err) {
                error.NonExactDivision => {},
                else => return err,
            }

            // Advance combination.
            var adv: usize = subset_size;
            var advanced = false;
            while (adv > 0) {
                adv -= 1;
                if (comb[adv] < active_len - subset_size + adv) {
                    comb[adv] += 1;
                    for (adv + 1..subset_size) |k_fill| {
                        comb[k_fill] = comb[k_fill - 1] + 1;
                    }
                    advanced = true;
                    break;
                }
            }
            if (!advanced) break;
        }

        if (!found_factor) {
            subset_size += 1;
        }
    }

    // Remaining f_shift_rem is irreducible!
    if (!f_shift_rem.isConstant()) {
        var rem_orig_raw = try shiftOtherVars(alloc, &f_shift_rem, main_v, eval_pt, true);
        defer rem_orig_raw.deinit(alloc);
        var rem_pp = try rem_orig_raw.primitivePart(alloc);
        errdefer rem_pp.deinit(alloc);
        try out.append(alloc, .{ .poly = rem_pp.prim, .exp = mult });
        rem_pp.prim = MPolyInt.initZero(f.nvars, f.order);
        rem_pp.content.deinit(alloc);
    }
}

/// Complete irreducible factorization of `f` over `Z[x_0, ..., x_{n-1}]`.
///
/// Guarantees:
/// - `f == content * prod(factor.poly ^ factor.exp)`.
/// - Every `factor.poly` is primitive, irreducible, and has `leadingCoeff() > 0`.
/// - `factors` are sorted canonically and contain no duplicates.
pub fn factorInt(alloc: Allocator, f: *const MPolyInt) Error!MPolyInt.Factorization {
    if (f.isZero()) return .{ .content = .zero, .factors = &.{} };

    var pp = try f.primitivePart(alloc);
    errdefer pp.deinit(alloc);
    if (pp.prim.isConstant()) {
        const c = pp.content;
        pp.content = .zero;
        pp.prim.deinit(alloc);
        return .{ .content = c, .factors = &.{} };
    }

    var irreds: std.ArrayList(MPolyInt.Factor) = .empty;
    errdefer {
        for (irreds.items) |*item| item.poly.deinit(alloc);
        irreds.deinit(alloc);
    }

    // 1. Extract monomial factors x_v^{min_e[v]}.
    const min_exps = try alloc.alloc(u64, f.nvars);
    defer alloc.free(min_exps);
    var has_monomial = false;
    for (0..f.nvars) |v| {
        var m_e: u64 = std.math.maxInt(u64);
        for (0..pp.prim.coeffs.len) |t| m_e = @min(m_e, pp.prim.expAt(t, v));
        min_exps[v] = m_e;
        if (m_e > 0) {
            has_monomial = true;
            var xv = try MPolyInt.fromVariable(alloc, f.nvars, f.order, @intCast(v));
            errdefer xv.deinit(alloc);
            try irreds.append(alloc, .{ .poly = xv, .exp = @intCast(m_e) });
            xv = MPolyInt.initZero(f.nvars, f.order);
        }
    }

    var f_rem = if (has_monomial) try pp.prim.shiftDownExps(alloc, min_exps) else try pp.prim.clone(alloc);
    defer f_rem.deinit(alloc);

    // 2. Square-free decomposition + factor each square-free component.
    if (!f_rem.isConstant()) {
        var sqf = try f_rem.squareFree(alloc);
        defer sqf.deinit(alloc);
        for (sqf.factors) |*sq_item| {
            try factorSquareFreePrimitive(alloc, &sq_item.poly, sq_item.exp, &irreds);
        }
    }

    // 3. Sort canonically and merge any duplicate irreducible factors.
    std.mem.sort(MPolyInt.Factor, irreds.items, {}, struct {
        fn lessThan(_: void, a: MPolyInt.Factor, b: MPolyInt.Factor) bool {
            return a.poly.compareCanonical(&b.poly) == .lt;
        }
    }.lessThan);

    var write_idx: usize = 0;
    for (0..irreds.items.len) |read_idx| {
        if (write_idx > 0 and irreds.items[write_idx - 1].poly.eql(&irreds.items[read_idx].poly)) {
            irreds.items[write_idx - 1].exp += irreds.items[read_idx].exp;
            irreds.items[read_idx].poly.deinit(alloc);
            irreds.items[read_idx].poly = MPolyInt.initZero(f.nvars, f.order);
        } else {
            if (write_idx != read_idx) {
                irreds.items[write_idx] = irreds.items[read_idx];
                irreds.items[read_idx].poly = MPolyInt.initZero(f.nvars, f.order);
            }
            write_idx += 1;
        }
    }
    irreds.items.len = write_idx;

    const content_out = pp.content;
    pp.content = .zero;
    pp.prim.deinit(alloc);
    return .{
        .content = content_out,
        .factors = try irreds.toOwnedSlice(alloc),
    };
}

/// Complete irreducible factorization of `f` over `Q[x_0, ..., x_{n-1}]` in canonical form:
/// rational content + primitive `multivariate.Integer` factors with `lc > 0`.
pub fn factorRat(alloc: Allocator, f: *const MPolyRat) Error!MPolyRat.Factorization {
    if (f.num.isZero()) return .{ .content = .zero, .factors = &.{} };
    var fac_int = try factorInt(alloc, &f.num);
    errdefer fac_int.deinit(alloc);

    const content_rat = RationalCoeff.initFromIntegers(alloc, &fac_int.content, &f.den) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        error.DivisionByZero => unreachable,
    };
    const factors = fac_int.factors;
    fac_int.factors = &.{};
    fac_int.content.deinit(alloc);
    return .{
        .content = content_rat,
        .factors = factors,
    };
}
