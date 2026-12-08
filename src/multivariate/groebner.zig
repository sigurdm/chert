// SPDX-License-Identifier: MIT OR Apache-2.0
//! Reduced Gröbner bases and multivariate normal forms over `Q[x_0, ..., x_{n-1}]`
//! (`chert.multivariate.groebner`).
//!
//! ## Algorithms
//! - **Normal form (`normalForm`):** exact multivariate division algorithm in any
//!   `MonomialOrder` (`lex`, `deglex`, `degrevlex`).
//! - **Gröbner basis (`groebnerBasis`):** Buchberger's algorithm executed over primitive
//!   `multivariate.Integer` polynomials (eliminating rational denominator overhead in
//!   the inner loop) with **Gebauer–Möller criteria** (Product + Chain criteria) and
//!   **sugar degree** pair selection, followed by minimalization, full inter-reduction,
//!   and monic canonical sorting to produce the **unique reduced Gröbner basis**.

const std = @import("std");
const Allocator = std.mem.Allocator;
const IntegerCoeff = @import("../Integer.zig").Integer;
const RationalCoeff = @import("../Rational.zig").Rational;
const ord = @import("order.zig");
const MonomialOrder = ord.MonomialOrder;
const MPolyInt = @import("Integer.zig").Integer;
const MPolyRat = @import("Rational.zig").Rational;

pub const Error = MPolyRat.Error;

/// Owned reduced Gröbner basis over `Q[x_0, ..., x_{n-1}]`.
pub const Basis = struct {
    polys: []MPolyRat,

    pub fn deinit(self: *Basis, alloc: Allocator) void {
        for (self.polys) |*p| p.deinit(alloc);
        if (self.polys.len > 0) alloc.free(self.polys);
        self.polys = &.{};
    }
};

// -----------------------------------------------------------------------------
// Monomial Helpers
// -----------------------------------------------------------------------------

fn lmDivides(divisor: *const MPolyInt, dividend: *const MPolyInt) bool {
    std.debug.assert(!divisor.isZero() and !dividend.isZero());
    for (0..divisor.nvars) |v| {
        if (divisor.expAt(0, v) > dividend.expAt(0, v)) return false;
    }
    return true;
}

fn expDivides(a: []const u64, b: []const u64) bool {
    for (a, b) |ea, eb| {
        if (ea > eb) return false;
    }
    return true;
}

fn expEql(a: []const u64, b: []const u64) bool {
    for (a, b) |ea, eb| {
        if (ea != eb) return false;
    }
    return true;
}

fn expDisjoint(a: []const u64, b: []const u64) bool {
    for (a, b) |ea, eb| {
        if (ea > 0 and eb > 0) return false;
    }
    return true;
}

fn expLcm(out: []u64, a: []const u64, b: []const u64) void {
    for (0..out.len) |v| out[v] = @max(a[v], b[v]);
}

fn expTotalDeg(e: []const u64) u64 {
    var s: u64 = 0;
    for (e) |x| s +|= x;
    return s;
}

fn lmCopy(p: *const MPolyInt, out: []u64) void {
    for (0..out.len) |v| out[v] = p.expAt(0, v);
}

/// Construct `scalar * x^{shift} * g` efficiently.
fn scaleShiftInt(
    alloc: Allocator,
    g: *const MPolyInt,
    scalar: *const IntegerCoeff,
    shift: []const u64,
) Allocator.Error!MPolyInt {
    if (g.isZero() or scalar.isZero()) return MPolyInt.initZero(g.nvars, g.order);
    const nv: usize = g.nvars;
    const n = g.coeffs.len;

    const c_buf = try alloc.alloc(IntegerCoeff, n);
    @memset(c_buf, .zero);
    defer {
        for (c_buf) |*c| c.deinit(alloc);
        alloc.free(c_buf);
    }
    const e_buf = try alloc.alloc(u64, n * nv);
    defer alloc.free(e_buf);

    for (0..n) |t| {
        try c_buf[t].mul(alloc, &g.coeffs[t], scalar);
        for (0..nv) |v| {
            e_buf[t * nv + v] = g.expAt(t, v) + shift[v];
        }
    }
    return MPolyInt.fromTerms(alloc, g.nvars, g.order, c_buf, e_buf) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => unreachable,
    };
}

/// Remove the leading term (index 0) from non-zero `p`, returning the tail.
fn dropLeadingTermInt(alloc: Allocator, p: *const MPolyInt) Allocator.Error!MPolyInt {
    if (p.coeffs.len <= 1) return MPolyInt.initZero(p.nvars, p.order);
    const nv: usize = p.nvars;
    const rem_n = p.coeffs.len - 1;
    const c_buf = try alloc.alloc(IntegerCoeff, rem_n);
    @memset(c_buf, .zero);
    defer {
        for (c_buf) |*c| c.deinit(alloc);
        alloc.free(c_buf);
    }
    const e_buf = try alloc.alloc(u64, rem_n * nv);
    defer alloc.free(e_buf);

    for (0..rem_n) |t| {
        c_buf[t] = try p.coeffs[t + 1].clone(alloc);
        for (0..nv) |v| e_buf[t * nv + v] = p.expAt(t + 1, v);
    }
    return MPolyInt.fromTerms(alloc, p.nvars, p.order, c_buf, e_buf) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => unreachable,
    };
}

// -----------------------------------------------------------------------------
// Exact Normal Form (Multivariate Division over Q)
// -----------------------------------------------------------------------------

/// Compute the exact normal form (canonical remainder) of `f` modulo `basis` in `f.order`.
/// Every element of `basis` must share `f.num.nvars` and `f.num.order`.
pub fn normalForm(alloc: Allocator, f: *const MPolyRat, basis: []const MPolyRat) Error!MPolyRat {
    const nv = f.num.nvars;
    const order = f.num.order;
    for (basis) |*g| {
        if (g.num.nvars != nv or g.num.order != order) return error.RingMismatch;
    }
    if (f.isZero() or basis.len == 0) return f.clone(alloc);

    // Work with primitive integer copies of non-zero basis elements for fast cross-multiplied reduction,
    // tracking exact denominator scaling so the exact rational value of `f mod basis` is preserved!
    var basis_int: std.ArrayList(MPolyInt) = .empty;
    defer {
        for (basis_int.items) |*g| g.deinit(alloc);
        basis_int.deinit(alloc);
    }
    for (basis) |*g| {
        if (g.isZero()) continue;
        var pp = try g.num.primitivePart(alloc);
        errdefer pp.deinit(alloc);
        try basis_int.append(alloc, pp.prim);
        pp.prim = MPolyInt.initZero(nv, order);
        pp.content.deinit(alloc);
    }
    if (basis_int.items.len == 0) return f.clone(alloc);

    var cur_num = try f.num.clone(alloc);
    defer cur_num.deinit(alloc);
    var cur_den = try f.den.clone(alloc);
    defer cur_den.deinit(alloc);

    var rem_coeffs: std.ArrayList(RationalCoeff) = .empty;
    defer {
        for (rem_coeffs.items) |*c| c.deinit(alloc);
        rem_coeffs.deinit(alloc);
    }
    var rem_exps: std.ArrayList(u64) = .empty;
    defer rem_exps.deinit(alloc);

    const shift = try alloc.alloc(u64, nv);
    defer alloc.free(shift);

    var g_gcd = IntegerCoeff.zero;
    defer g_gcd.deinit(alloc);
    var m_cur = IntegerCoeff.zero;
    defer m_cur.deinit(alloc);
    var m_g = IntegerCoeff.zero;
    defer m_g.deinit(alloc);

    while (!cur_num.isZero()) {
        var reduced = false;
        for (basis_int.items) |*g| {
            if (!lmDivides(g, &cur_num)) continue;
            for (0..nv) |v| shift[v] = cur_num.expAt(0, v) - g.expAt(0, v);

            const lc_c = cur_num.leadingCoeff();
            const lc_g = g.leadingCoeff(); // > 0
            try g_gcd.gcd(alloc, lc_c, lc_g);
            m_cur.divExact(alloc, lc_g, &g_gcd) catch unreachable; // > 0
            m_g.divExact(alloc, lc_c, &g_gcd) catch unreachable;

            var lhs = try cur_num.scale(alloc, &m_cur);
            defer lhs.deinit(alloc);
            var rhs = try scaleShiftInt(alloc, g, &m_g, shift);
            defer rhs.deinit(alloc);
            const next_num = try lhs.sub(alloc, &rhs);
            cur_num.deinit(alloc);
            cur_num = next_num;
            try cur_den.mul(alloc, &cur_den, &m_cur);

            // Periodically cancel common integer factor between cur_num and cur_den to prevent swell.
            if (!cur_num.isZero() and cur_den.bitLen() > 128) {
                var c = try cur_num.content(alloc);
                defer c.deinit(alloc);
                var cg = IntegerCoeff.zero;
                defer cg.deinit(alloc);
                try cg.gcd(alloc, &c, &cur_den);
                if (!cg.isOne()) {
                    const cn_div = cur_num.divExactScalar(alloc, &cg) catch |err| switch (err) {
                        error.OutOfMemory => return error.OutOfMemory,
                        else => unreachable,
                    };
                    cur_num.deinit(alloc);
                    cur_num = cn_div;
                    cur_den.divExact(alloc, &cur_den, &cg) catch unreachable;
                }
            }
            reduced = true;
            break;
        }
        if (!reduced) {
            // Move leading term into remainder.
            var rc = RationalCoeff.initFromIntegers(alloc, cur_num.leadingCoeff(), &cur_den) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                error.DivisionByZero => unreachable,
            };
            errdefer rc.deinit(alloc);
            try rem_coeffs.append(alloc, rc);
            rc = .zero;
            for (0..nv) |v| try rem_exps.append(alloc, cur_num.expAt(0, v));

            const tail = try dropLeadingTermInt(alloc, &cur_num);
            cur_num.deinit(alloc);
            cur_num = tail;
        }
    }

    return MPolyRat.fromTerms(alloc, nv, order, rem_coeffs.items, rem_exps.items);
}

// -----------------------------------------------------------------------------
// Primitive Integer Normal Form (for Buchberger inner loop & inter-reduction)
// -----------------------------------------------------------------------------

const SugarReduction = struct {
    poly: MPolyInt,
    sugar: u64,
};

/// Reduce `f_in` (with initial sugar degree `init_sugar`) modulo `basis` (optionally skipping
/// index `skip_idx`) over `Q` using primitive integer arithmetic (only exact up to a positive
/// rational constant!). Returns primitive polynomial (`lc > 0`, or zero) and updated sugar degree.
fn reducePrimitiveInt(
    alloc: Allocator,
    f_in: *const MPolyInt,
    init_sugar: u64,
    basis: []const MPolyInt,
    basis_sugar: []const u64,
    skip_idx: ?usize,
) Error!SugarReduction {
    const nv = f_in.nvars;
    const order = f_in.order;
    if (f_in.isZero()) return .{ .poly = MPolyInt.initZero(nv, order), .sugar = init_sugar };

    var cur = try f_in.clone(alloc);
    defer cur.deinit(alloc);
    var sugar = init_sugar;

    // Collect remainder terms with a shared positive integer denominator `cur_scale` so
    // `rem_num / cur_scale + cur / cur_scale` stays proportional to `f_in` throughout!
    var rem_num = MPolyInt.initZero(nv, order);
    defer rem_num.deinit(alloc);

    const shift = try alloc.alloc(u64, nv);
    defer alloc.free(shift);
    var g_gcd = IntegerCoeff.zero;
    defer g_gcd.deinit(alloc);
    var m_cur = IntegerCoeff.zero;
    defer m_cur.deinit(alloc);
    var m_g = IntegerCoeff.zero;
    defer m_g.deinit(alloc);

    var steps: usize = 0;
    while (!cur.isZero()) {
        var reduced = false;
        for (basis, 0..) |*g, idx| {
            if (skip_idx) |sk| {
                if (idx == sk) continue;
            }
            if (g.isZero() or !lmDivides(g, &cur)) continue;

            var shift_deg: u64 = 0;
            for (0..nv) |v| {
                shift[v] = cur.expAt(0, v) - g.expAt(0, v);
                shift_deg +|= shift[v];
            }
            if (basis_sugar.len > idx) {
                const cand_sugar = basis_sugar[idx] +| shift_deg;
                if (cand_sugar > sugar) sugar = cand_sugar;
            }

            const lc_c = cur.leadingCoeff();
            const lc_g = g.leadingCoeff();
            try g_gcd.gcd(alloc, lc_c, lc_g);
            m_cur.divExact(alloc, lc_g, &g_gcd) catch unreachable;
            m_g.divExact(alloc, lc_c, &g_gcd) catch unreachable;

            var lhs = try cur.scale(alloc, &m_cur);
            defer lhs.deinit(alloc);
            var rhs = try scaleShiftInt(alloc, g, &m_g, shift);
            defer rhs.deinit(alloc);
            const next_cur = try lhs.sub(alloc, &rhs);
            cur.deinit(alloc);
            cur = next_cur;

            if (!rem_num.isZero() and !m_cur.isOne()) {
                const scaled_rem = try rem_num.scale(alloc, &m_cur);
                rem_num.deinit(alloc);
                rem_num = scaled_rem;
            }

            steps += 1;
            if ((steps & 7) == 0) {
                // Cancel common content between cur and rem_num to keep integers small.
                var c_cur = try cur.content(alloc);
                defer c_cur.deinit(alloc);
                var c_rem = try rem_num.content(alloc);
                defer c_rem.deinit(alloc);
                var cg = IntegerCoeff.zero;
                defer cg.deinit(alloc);
                try cg.gcd(alloc, &c_cur, &c_rem);
                if (!cg.isZero() and !cg.isOne()) {
                    if (!cur.isZero()) {
                        const c_div = cur.divExactScalar(alloc, &cg) catch |err| switch (err) {
                            error.OutOfMemory => return error.OutOfMemory,
                            else => unreachable,
                        };
                        cur.deinit(alloc);
                        cur = c_div;
                    }
                    if (!rem_num.isZero()) {
                        const r_div = rem_num.divExactScalar(alloc, &cg) catch |err| switch (err) {
                            error.OutOfMemory => return error.OutOfMemory,
                            else => unreachable,
                        };
                        rem_num.deinit(alloc);
                        rem_num = r_div;
                    }
                }
            }

            reduced = true;
            break;
        }
        if (!reduced) {
            // Move leading term of cur into rem_num.
            var lt_exps = try alloc.alloc(u64, nv);
            defer alloc.free(lt_exps);
            for (0..nv) |v| lt_exps[v] = cur.expAt(0, v);
            var lt_poly = try MPolyInt.fromTerms(alloc, nv, order, cur.coeffs[0..1], lt_exps);
            defer lt_poly.deinit(alloc);
            const next_rem = try rem_num.add(alloc, &lt_poly);
            rem_num.deinit(alloc);
            rem_num = next_rem;

            const tail = try dropLeadingTermInt(alloc, &cur);
            cur.deinit(alloc);
            cur = tail;
        }
    }

    if (rem_num.isZero()) return .{ .poly = MPolyInt.initZero(nv, order), .sugar = sugar };
    var pp = try rem_num.primitivePart(alloc);
    defer pp.deinit(alloc);
    const out_poly = pp.prim;
    pp.prim = MPolyInt.initZero(nv, order);
    return .{ .poly = out_poly, .sugar = sugar };
}

// -----------------------------------------------------------------------------
// Buchberger's Algorithm with Gebauer–Möller Criteria & Sugar Selection
// -----------------------------------------------------------------------------

const CritPair = struct {
    i: usize,
    j: usize,
    lcm: []u64,
    sugar: u64,

    fn deinit(self: *CritPair, alloc: Allocator) void {
        if (self.lcm.len > 0) alloc.free(self.lcm);
        self.lcm = &.{};
    }
};

/// Gebauer–Möller `UPDATE(G, P, h)` — inserts primitive polynomial `h` (sugar `h_sugar`)
/// into basis `G` and updates critical pair queue `P`, discarding all pairs eliminated by
/// the Chain (B) and Product (M/F) criteria.
fn gebauerMollerUpdate(
    alloc: Allocator,
    basis: *std.ArrayList(MPolyInt),
    basis_lm: *std.ArrayList([]u64),
    basis_sugar: *std.ArrayList(u64),
    pairs: *std.ArrayList(CritPair),
    h_in: *MPolyInt,
    h_sugar: u64,
    nv: usize,
) Allocator.Error!void {
    const t = basis.items.len;
    const m_t = try alloc.alloc(u64, nv);
    errdefer alloc.free(m_t);
    lmCopy(h_in, m_t);

    // Scratch buffers for LCM checks.
    const lcm_it = try alloc.alloc(u64, nv);
    defer alloc.free(lcm_it);
    const lcm_jt = try alloc.alloc(u64, nv);
    defer alloc.free(lcm_jt);

    // 1. B-criterion: prune existing pairs (i, j) in `pairs` where m_t | lcm(m_i, m_j),
    //    lcm(m_i, m_t) != lcm(m_i, m_j), and lcm(m_j, m_t) != lcm(m_i, m_j).
    var w: usize = 0;
    for (0..pairs.items.len) |idx| {
        const p = pairs.items[idx];
        var keep = true;
        if (expDivides(m_t, p.lcm)) {
            expLcm(lcm_it, basis_lm.items[p.i], m_t);
            expLcm(lcm_jt, basis_lm.items[p.j], m_t);
            if (!expEql(lcm_it, p.lcm) and !expEql(lcm_jt, p.lcm)) {
                keep = false;
            }
        }
        if (keep) {
            pairs.items[w] = p;
            w += 1;
        } else {
            var dead = p;
            dead.deinit(alloc);
        }
    }
    pairs.items.len = w;

    // 2. Build candidate new pairs (i, t) for i = 0..t-1, applying M-criterion and F-criterion.
    const Cand = struct {
        i: usize,
        lcm: []u64,
        disjoint: bool,
        keep: bool,
    };
    var cands = try alloc.alloc(Cand, t);
    for (cands) |*c| c.* = .{ .i = 0, .lcm = &.{}, .disjoint = false, .keep = true };
    defer {
        for (cands) |*c| {
            if (c.lcm.len > 0) alloc.free(c.lcm);
        }
        alloc.free(cands);
    }

    for (0..t) |i| {
        const l = try alloc.alloc(u64, nv);
        expLcm(l, basis_lm.items[i], m_t);
        cands[i] = .{
            .i = i,
            .lcm = l,
            .disjoint = expDisjoint(basis_lm.items[i], m_t),
            .keep = true,
        };
    }

    // M-criterion: drop cands[i] if there exists k != i with lcm(k, t) strictly dividing lcm(i, t),
    // or equal lcm where k < i (keeping only one representative per equal LCM; prefer disjoint if any!).
    for (0..t) |i| {
        if (!cands[i].keep) continue;
        for (0..t) |k| {
            if (k == i or !cands[k].keep) continue;
            if (expDivides(cands[k].lcm, cands[i].lcm)) {
                if (!expEql(cands[k].lcm, cands[i].lcm)) {
                    // Strictly divides: drop i.
                    cands[i].keep = false;
                    break;
                } else {
                    // Equal LCM: if k is disjoint and i isn't, or both same and k < i, drop i.
                    if ((cands[k].disjoint and !cands[i].disjoint) or (cands[k].disjoint == cands[i].disjoint and k < i)) {
                        cands[i].keep = false;
                        break;
                    }
                }
            }
        }
    }

    // F-criterion (Product criterion): among surviving candidates, drop any with disjoint LMs!
    const deg_mt = expTotalDeg(m_t);
    for (cands) |*c| {
        if (!c.keep or c.disjoint) continue;
        const deg_lcm = expTotalDeg(c.lcm);
        const deg_mi = expTotalDeg(basis_lm.items[c.i]);
        const s1 = basis_sugar.items[c.i] +| (deg_lcm - deg_mi);
        const s2 = h_sugar +| (deg_lcm - deg_mt);
        const pair_lcm = c.lcm;
        c.lcm = &.{};
        errdefer alloc.free(pair_lcm);
        try pairs.append(alloc, .{
            .i = c.i,
            .j = t,
            .lcm = pair_lcm,
            .sugar = @max(s1, s2),
        });
    }

    try basis.ensureUnusedCapacity(alloc, 1);
    try basis_lm.ensureUnusedCapacity(alloc, 1);
    try basis_sugar.ensureUnusedCapacity(alloc, 1);
    basis.appendAssumeCapacity(h_in.*);
    h_in.* = MPolyInt.initZero(@intCast(nv), .degrevlex);
    basis_lm.appendAssumeCapacity(m_t);
    basis_sugar.appendAssumeCapacity(h_sugar);
}

/// Compute S-polynomial of primitive `g_i` and `g_j` with precomputed `lcm`.
fn computeSPoly(
    alloc: Allocator,
    gi: *const MPolyInt,
    gj: *const MPolyInt,
    lcm: []const u64,
) Error!MPolyInt {
    const nv: usize = gi.nvars;
    const shift_i = try alloc.alloc(u64, nv);
    defer alloc.free(shift_i);
    const shift_j = try alloc.alloc(u64, nv);
    defer alloc.free(shift_j);

    for (0..nv) |v| {
        shift_i[v] = lcm[v] - gi.expAt(0, v);
        shift_j[v] = lcm[v] - gj.expAt(0, v);
    }

    var d = IntegerCoeff.zero;
    defer d.deinit(alloc);
    try d.gcd(alloc, gi.leadingCoeff(), gj.leadingCoeff());

    var mult_i = IntegerCoeff.zero;
    defer mult_i.deinit(alloc);
    mult_i.divExact(alloc, gj.leadingCoeff(), &d) catch unreachable;

    var mult_j = IntegerCoeff.zero;
    defer mult_j.deinit(alloc);
    mult_j.divExact(alloc, gi.leadingCoeff(), &d) catch unreachable;

    var ti = try scaleShiftInt(alloc, gi, &mult_i, shift_i);
    defer ti.deinit(alloc);
    var tj = try scaleShiftInt(alloc, gj, &mult_j, shift_j);
    defer tj.deinit(alloc);

    return ti.sub(alloc, &tj);
}

/// Compute the **unique reduced monic Gröbner basis** of the ideal generated by `generators`
/// over `Q[x_0, ..., x_{n-1}]` in the monomial order of `generators[0]`.
///
/// Guarantees:
/// - Every basis element is monic (`leadingCoeff() == 1`).
/// - No term of any basis element is divisible by the leading monomial of any other basis element.
/// - Every S-polynomial of pairs in the basis reduces to `0`.
/// - Basis elements are sorted canonically in ascending order of their leading monomials.
pub fn groebnerBasis(alloc: Allocator, generators: []const MPolyRat) Error!Basis {
    if (generators.len == 0) return .{ .polys = &.{} };

    const nv = generators[0].num.nvars;
    const order = generators[0].num.order;
    for (generators[1..]) |*g| {
        if (g.num.nvars != nv or g.num.order != order) return error.RingMismatch;
    }

    var basis: std.ArrayList(MPolyInt) = .empty;
    defer {
        for (basis.items) |*p| p.deinit(alloc);
        basis.deinit(alloc);
    }
    var basis_lm: std.ArrayList([]u64) = .empty;
    defer {
        for (basis_lm.items) |lm| alloc.free(lm);
        basis_lm.deinit(alloc);
    }
    var basis_sugar: std.ArrayList(u64) = .empty;
    defer basis_sugar.deinit(alloc);

    var pairs: std.ArrayList(CritPair) = .empty;
    defer {
        for (pairs.items) |*p| p.deinit(alloc);
        pairs.deinit(alloc);
    }

    // Insert non-zero generators via Gebauer–Möller update (checking for unit ideal early).
    var is_unit_ideal = false;
    for (generators) |*gen| {
        if (gen.isZero()) continue;
        var pp = try gen.num.primitivePart(alloc);
        defer pp.deinit(alloc);
        if (pp.prim.isConstant()) {
            is_unit_ideal = true;
            break;
        }
        const s_deg = pp.prim.totalDegree() orelse 0;
        var h = pp.prim;
        pp.prim = MPolyInt.initZero(nv, order);
        errdefer h.deinit(alloc);
        try gebauerMollerUpdate(alloc, &basis, &basis_lm, &basis_sugar, &pairs, &h, s_deg, nv);
    }

    if (is_unit_ideal) {
        const out = try alloc.alloc(MPolyRat, 1);
        errdefer alloc.free(out);
        out[0] = try MPolyRat.fromI64(alloc, nv, order, 1);
        return .{ .polys = out };
    }
    if (basis.items.len == 0) return .{ .polys = &.{} };

    // Main Buchberger loop with sugar + normal selection!
    while (pairs.items.len > 0) {
        // Select pair minimizing (sugar, lcm in monomial order).
        var best_idx: usize = 0;
        for (1..pairs.items.len) |k| {
            const cur = &pairs.items[k];
            const best = &pairs.items[best_idx];
            if (cur.sugar < best.sugar or (cur.sugar == best.sugar and ord.compareU64(cur.lcm, best.lcm, order) == .lt)) {
                best_idx = k;
            }
        }
        var pair = pairs.swapRemove(best_idx);
        defer pair.deinit(alloc);

        var s_poly = try computeSPoly(alloc, &basis.items[pair.i], &basis.items[pair.j], pair.lcm);
        defer s_poly.deinit(alloc);
        if (s_poly.isZero()) continue;

        var red = try reducePrimitiveInt(alloc, &s_poly, pair.sugar, basis.items, basis_sugar.items, null);
        errdefer red.poly.deinit(alloc);
        if (red.poly.isZero()) continue;

        if (red.poly.isConstant()) {
            red.poly.deinit(alloc);
            const out = try alloc.alloc(MPolyRat, 1);
            errdefer alloc.free(out);
            out[0] = try MPolyRat.fromI64(alloc, nv, order, 1);
            return .{ .polys = out };
        }

        try gebauerMollerUpdate(alloc, &basis, &basis_lm, &basis_sugar, &pairs, &red.poly, red.sugar, nv);
    }

    // Minimalize: keep only basis elements whose LM is not divisible by any other's LM.
    const keep = try alloc.alloc(bool, basis.items.len);
    defer alloc.free(keep);
    @memset(keep, true);
    for (0..basis.items.len) |i| {
        if (!keep[i]) continue;
        for (0..basis.items.len) |j| {
            if (i == j or !keep[j]) continue;
            if (expDivides(basis_lm.items[j], basis_lm.items[i])) {
                if (!expEql(basis_lm.items[j], basis_lm.items[i]) or j < i) {
                    keep[i] = false;
                    break;
                }
            }
        }
    }

    var min_basis: std.ArrayList(MPolyInt) = .empty;
    defer {
        for (min_basis.items) |*p| p.deinit(alloc);
        min_basis.deinit(alloc);
    }
    for (0..basis.items.len) |i| {
        if (keep[i]) {
            try min_basis.append(alloc, basis.items[i]);
            basis.items[i] = MPolyInt.initZero(nv, order);
        }
    }

    // Full inter-reduction: reduce each element modulo all other minimal basis elements.
    for (0..min_basis.items.len) |i| {
        var red = try reducePrimitiveInt(alloc, &min_basis.items[i], 0, min_basis.items, &.{}, i);
        min_basis.items[i].deinit(alloc);
        min_basis.items[i] = red.poly;
        red.poly = MPolyInt.initZero(nv, order);
    }

    // Convert to monic MPolyRat and sort canonically by ascending leading monomial in `order`.
    const out = try alloc.alloc(MPolyRat, min_basis.items.len);
    for (out) |*p| p.* = MPolyRat.initZero(nv, order);
    errdefer {
        for (out) |*p| p.deinit(alloc);
        alloc.free(out);
    }
    for (min_basis.items, 0..) |*g, i| {
        var gr = try MPolyRat.fromIntegerMPoly(alloc, g);
        defer gr.deinit(alloc);
        out[i] = try gr.makeMonic(alloc);
    }

    // Sort by ascending leading monomial in `order`.
    const n_out = out.len;
    if (n_out > 1) {
        const lm_a = try alloc.alloc(u64, nv);
        defer alloc.free(lm_a);
        const lm_b = try alloc.alloc(u64, nv);
        defer alloc.free(lm_b);
        for (1..n_out) |i| {
            var j = i;
            while (j > 0) : (j -= 1) {
                lmCopy(&out[j - 1].num, lm_a);
                lmCopy(&out[j].num, lm_b);
                if (ord.compareU64(lm_a, lm_b, order) != .gt) break;
                const tmp = out[j - 1];
                out[j - 1] = out[j];
                out[j] = tmp;
            }
        }
    }

    return .{ .polys = out };
}

/// Return `true` iff `f` belongs to the ideal generated by the Gröbner basis `gb`.
pub fn idealContains(alloc: Allocator, f: *const MPolyRat, gb: []const MPolyRat) Error!bool {
    var nf = try normalForm(alloc, f, gb);
    defer nf.deinit(alloc);
    return nf.isZero();
}
