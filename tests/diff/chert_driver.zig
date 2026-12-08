// SPDX-License-Identifier: MIT OR Apache-2.0
//! Canonical line-protocol differential test driver for `chert` (Layer 0 + Layer 1).

const std = @import("std");
const chert = @import("chert");

const Integer = chert.Integer;
const Rational = chert.Rational;
const Modulus = chert.Modulus;
const primes = chert.primes;
const PolyMod = chert.polynomial.Modular;
const PolyInt = chert.polynomial.Integer;
const PolyRat = chert.polynomial.Rational;
const MonomialOrder = chert.multivariate.MonomialOrder;
const MPolyInt = chert.multivariate.Integer;
const MPolyRat = chert.multivariate.Rational;
const MatMod = chert.matrix.Modular;
const MatInt = chert.matrix.Integer;
const MatRat = chert.matrix.Rational;

fn writeInteger(out: *std.ArrayList(u8), alloc: std.mem.Allocator, x: *const Integer) !void {
    const s = try x.toStringAlloc(alloc, 10);
    defer alloc.free(s);
    try out.appendSlice(alloc, s);
}

fn writeRational(out: *std.ArrayList(u8), alloc: std.mem.Allocator, x: *const Rational) !void {
    const s = try x.toStringAlloc(alloc, 10);
    defer alloc.free(s);
    try out.appendSlice(alloc, s);
}

fn parsePolyMod(alloc: std.mem.Allocator, mod: Modulus, s: []const u8) !PolyMod {
    std.debug.assert(s.len >= 2 and s[0] == '[' and s[s.len - 1] == ']');
    const inner = s[1 .. s.len - 1];
    if (inner.len == 0) return PolyMod.initZero(mod);
    var coeffs: std.ArrayList(u64) = .empty;
    defer coeffs.deinit(alloc);
    var it = std.mem.splitScalar(u8, inner, ',');
    while (it.next()) |tok| {
        const v = try std.fmt.parseInt(u64, tok, 10);
        try coeffs.append(alloc, v);
    }
    return PolyMod.fromSlice(alloc, mod, coeffs.items);
}

fn writePolyMod(out: *std.ArrayList(u8), alloc: std.mem.Allocator, p: *const PolyMod) !void {
    try out.append(alloc, '[');
    for (p.coeffs, 0..) |c, i| {
        if (i > 0) try out.append(alloc, ',');
        const s = try std.fmt.allocPrint(alloc, "{d}", .{c});
        defer alloc.free(s);
        try out.appendSlice(alloc, s);
    }
    try out.append(alloc, ']');
}

fn parsePolyInt(alloc: std.mem.Allocator, s: []const u8) !PolyInt {
    std.debug.assert(s.len >= 2 and s[0] == '[' and s[s.len - 1] == ']');
    const inner = s[1 .. s.len - 1];
    if (inner.len == 0) return PolyInt.initZero();
    var coeffs: std.ArrayList(Integer) = .empty;
    defer {
        for (coeffs.items) |*c| c.deinit(alloc);
        coeffs.deinit(alloc);
    }
    var it = std.mem.splitScalar(u8, inner, ',');
    while (it.next()) |tok| {
        const v = try Integer.initParse(alloc, tok, 10);
        try coeffs.append(alloc, v);
    }
    return PolyInt.fromSlice(alloc, coeffs.items);
}

fn writePolyInt(out: *std.ArrayList(u8), alloc: std.mem.Allocator, p: *const PolyInt) !void {
    try out.append(alloc, '[');
    for (p.coeffs, 0..) |*c, i| {
        if (i > 0) try out.append(alloc, ',');
        try writeInteger(out, alloc, c);
    }
    try out.append(alloc, ']');
}

fn parsePolyRat(alloc: std.mem.Allocator, s: []const u8) !PolyRat {
    std.debug.assert(s.len >= 2 and s[0] == '[' and s[s.len - 1] == ']');
    const inner = s[1 .. s.len - 1];
    if (inner.len == 0) return PolyRat.initZero();
    var coeffs: std.ArrayList(Rational) = .empty;
    defer {
        for (coeffs.items) |*c| c.deinit(alloc);
        coeffs.deinit(alloc);
    }
    var it = std.mem.splitScalar(u8, inner, ',');
    while (it.next()) |tok| {
        const v = try Rational.initParse(alloc, tok, 10);
        try coeffs.append(alloc, v);
    }
    return PolyRat.fromRationalSlice(alloc, coeffs.items);
}

fn writePolyRat(out: *std.ArrayList(u8), alloc: std.mem.Allocator, p: *const PolyRat) !void {
    try out.append(alloc, '[');
    for (0..p.num.coeffs.len) |i| {
        if (i > 0) try out.append(alloc, ',');
        var ci = try p.coeff(alloc, i);
        defer ci.deinit(alloc);
        try writeRational(out, alloc, &ci);
    }
    try out.append(alloc, ']');
}

fn parseOrder(s: []const u8) !MonomialOrder {
    if (std.mem.eql(u8, s, "LEX")) return .lex;
    if (std.mem.eql(u8, s, "DEGLEX")) return .deglex;
    if (std.mem.eql(u8, s, "DEGREVLEX")) return .degrevlex;
    return error.UnknownOrder;
}

fn parseMPolyInt(alloc: std.mem.Allocator, nvars: u32, order: MonomialOrder, s: []const u8) !MPolyInt {
    std.debug.assert(s.len >= 2 and s[0] == '{' and s[s.len - 1] == '}');
    const inner = s[1 .. s.len - 1];
    if (inner.len == 0) return MPolyInt.initZero(nvars, order);
    var coeffs: std.ArrayList(Integer) = .empty;
    defer {
        for (coeffs.items) |*c| c.deinit(alloc);
        coeffs.deinit(alloc);
    }
    var exps: std.ArrayList(u64) = .empty;
    defer exps.deinit(alloc);

    var term_it = std.mem.splitScalar(u8, inner, ';');
    while (term_it.next()) |term_s| {
        const colon = std.mem.indexOfScalar(u8, term_s, ':').?;
        const c = try Integer.initParse(alloc, term_s[0..colon], 10);
        try coeffs.append(alloc, c);
        var exp_it = std.mem.splitScalar(u8, term_s[colon + 1 ..], ',');
        for (0..nvars) |_| {
            const ev = try std.fmt.parseInt(u64, exp_it.next().?, 10);
            try exps.append(alloc, ev);
        }
    }
    return MPolyInt.fromTerms(alloc, nvars, order, coeffs.items, exps.items);
}

fn writeMPolyInt(out: *std.ArrayList(u8), alloc: std.mem.Allocator, p: *const MPolyInt) !void {
    try out.append(alloc, '{');
    for (0..p.coeffs.len) |t| {
        if (t > 0) try out.append(alloc, ';');
        try writeInteger(out, alloc, &p.coeffs[t]);
        try out.append(alloc, ':');
        for (0..p.nvars) |v| {
            if (v > 0) try out.append(alloc, ',');
            const es = try std.fmt.allocPrint(alloc, "{d}", .{p.expAt(t, v)});
            defer alloc.free(es);
            try out.appendSlice(alloc, es);
        }
    }
    try out.append(alloc, '}');
}

fn parseMPolyRat(alloc: std.mem.Allocator, nvars: u32, order: MonomialOrder, s: []const u8) !MPolyRat {
    std.debug.assert(s.len >= 2 and s[0] == '{' and s[s.len - 1] == '}');
    const inner = s[1 .. s.len - 1];
    if (inner.len == 0) return MPolyRat.initZero(nvars, order);
    var coeffs: std.ArrayList(Rational) = .empty;
    defer {
        for (coeffs.items) |*c| c.deinit(alloc);
        coeffs.deinit(alloc);
    }
    var exps: std.ArrayList(u64) = .empty;
    defer exps.deinit(alloc);

    var term_it = std.mem.splitScalar(u8, inner, ';');
    while (term_it.next()) |term_s| {
        const colon = std.mem.indexOfScalar(u8, term_s, ':').?;
        const c = try Rational.initParse(alloc, term_s[0..colon], 10);
        try coeffs.append(alloc, c);
        var exp_it = std.mem.splitScalar(u8, term_s[colon + 1 ..], ',');
        for (0..nvars) |_| {
            const ev = try std.fmt.parseInt(u64, exp_it.next().?, 10);
            try exps.append(alloc, ev);
        }
    }
    return MPolyRat.fromTerms(alloc, nvars, order, coeffs.items, exps.items);
}

fn writeMPolyRat(out: *std.ArrayList(u8), alloc: std.mem.Allocator, p: *const MPolyRat) !void {
    try out.append(alloc, '{');
    for (0..p.num.coeffs.len) |t| {
        if (t > 0) try out.append(alloc, ';');
        var c = try Rational.initFromIntegers(alloc, &p.num.coeffs[t], &p.den);
        defer c.deinit(alloc);
        try writeRational(out, alloc, &c);
        try out.append(alloc, ':');
        for (0..p.num.nvars) |v| {
            if (v > 0) try out.append(alloc, ',');
            const es = try std.fmt.allocPrint(alloc, "{d}", .{p.num.expAt(t, v)});
            defer alloc.free(es);
            try out.appendSlice(alloc, es);
        }
    }
    try out.append(alloc, '}');
}

fn parseMatMod(alloc: std.mem.Allocator, mod: Modulus, rows: usize, cols: usize, s: []const u8) !MatMod {
    const inner = s[1 .. s.len - 1];
    if (rows == 0 or cols == 0) return MatMod.initZero(alloc, mod, rows, cols);
    const buf = try alloc.alloc(u64, rows * cols);
    defer alloc.free(buf);
    var r_it = std.mem.splitScalar(u8, inner, ';');
    var idx: usize = 0;
    while (r_it.next()) |row_s| {
        var c_it = std.mem.splitScalar(u8, row_s, ',');
        while (c_it.next()) |tok| {
            buf[idx] = try std.fmt.parseInt(u64, tok, 10);
            idx += 1;
        }
    }
    return MatMod.fromSlice(alloc, mod, rows, cols, buf);
}

fn writeMatMod(out: *std.ArrayList(u8), alloc: std.mem.Allocator, m: *const MatMod) !void {
    try out.append(alloc, '[');
    for (0..m.rows) |r| {
        if (r > 0) try out.append(alloc, ';');
        for (0..m.cols) |c| {
            if (c > 0) try out.append(alloc, ',');
            const es = try std.fmt.allocPrint(alloc, "{d}", .{m.data[r * m.cols + c]});
            defer alloc.free(es);
            try out.appendSlice(alloc, es);
        }
    }
    try out.append(alloc, ']');
}

fn parseMatInt(alloc: std.mem.Allocator, rows: usize, cols: usize, s: []const u8) !MatInt {
    const inner = s[1 .. s.len - 1];
    if (rows == 0 or cols == 0) return MatInt.initZero(alloc, rows, cols);
    const buf = try alloc.alloc(Integer, rows * cols);
    @memset(buf, .zero);
    defer {
        for (buf) |*v| v.deinit(alloc);
        alloc.free(buf);
    }
    var r_it = std.mem.splitScalar(u8, inner, ';');
    var idx: usize = 0;
    while (r_it.next()) |row_s| {
        var c_it = std.mem.splitScalar(u8, row_s, ',');
        while (c_it.next()) |tok| {
            buf[idx] = try Integer.initParse(alloc, tok, 10);
            idx += 1;
        }
    }
    return MatInt.fromSlice(alloc, rows, cols, buf);
}

fn writeMatInt(out: *std.ArrayList(u8), alloc: std.mem.Allocator, m: *const MatInt) !void {
    try out.append(alloc, '[');
    for (0..m.rows) |r| {
        if (r > 0) try out.append(alloc, ';');
        for (0..m.cols) |c| {
            if (c > 0) try out.append(alloc, ',');
            try writeInteger(out, alloc, &m.data[r * m.cols + c]);
        }
    }
    try out.append(alloc, ']');
}

fn parseMatRat(alloc: std.mem.Allocator, rows: usize, cols: usize, s: []const u8) !MatRat {
    const inner = s[1 .. s.len - 1];
    if (rows == 0 or cols == 0) return MatRat.initZero(alloc, rows, cols);
    const buf = try alloc.alloc(Rational, rows * cols);
    @memset(buf, .zero);
    defer {
        for (buf) |*v| v.deinit(alloc);
        alloc.free(buf);
    }
    var r_it = std.mem.splitScalar(u8, inner, ';');
    var idx: usize = 0;
    while (r_it.next()) |row_s| {
        var c_it = std.mem.splitScalar(u8, row_s, ',');
        while (c_it.next()) |tok| {
            buf[idx] = try Rational.initParse(alloc, tok, 10);
            idx += 1;
        }
    }
    return MatRat.fromRationalSlice(alloc, rows, cols, buf);
}

fn writeMatRat(out: *std.ArrayList(u8), alloc: std.mem.Allocator, m: *const MatRat) !void {
    try out.append(alloc, '[');
    for (0..m.rows()) |r| {
        if (r > 0) try out.append(alloc, ';');
        for (0..m.cols()) |c| {
            if (c > 0) try out.append(alloc, ',');
            var v = try m.get(alloc, r, c);
            defer v.deinit(alloc);
            try writeRational(out, alloc, &v);
        }
    }
    try out.append(alloc, ']');
}

fn handleLine(alloc: std.mem.Allocator, line: []const u8, out: *std.ArrayList(u8)) !void {
    const trimmed = std.mem.trim(u8, line, " \t\r\n");
    if (trimmed.len == 0) return;

    var tok = std.mem.tokenizeScalar(u8, trimmed, ' ');
    const op = tok.next() orelse return;

    if (std.mem.eql(u8, op, "INT_ADD") or
        std.mem.eql(u8, op, "INT_SUB") or
        std.mem.eql(u8, op, "INT_MUL") or
        std.mem.eql(u8, op, "INT_GCD") or
        std.mem.eql(u8, op, "INT_LCM"))
    {
        var a = try Integer.initParse(alloc, tok.next().?, 10);
        defer a.deinit(alloc);
        var b = try Integer.initParse(alloc, tok.next().?, 10);
        defer b.deinit(alloc);
        var r = Integer.zero;
        defer r.deinit(alloc);

        if (std.mem.eql(u8, op, "INT_ADD")) {
            try r.add(alloc, &a, &b);
        } else if (std.mem.eql(u8, op, "INT_SUB")) {
            try r.sub(alloc, &a, &b);
        } else if (std.mem.eql(u8, op, "INT_MUL")) {
            try r.mul(alloc, &a, &b);
        } else if (std.mem.eql(u8, op, "INT_GCD")) {
            try r.gcd(alloc, &a, &b);
        } else {
            try r.lcm(alloc, &a, &b);
        }
        try writeInteger(out, alloc, &r);
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "INT_DIVREM_T") or std.mem.eql(u8, op, "INT_DIVREM_F")) {
        var n = try Integer.initParse(alloc, tok.next().?, 10);
        defer n.deinit(alloc);
        var d = try Integer.initParse(alloc, tok.next().?, 10);
        defer d.deinit(alloc);
        var q = Integer.zero;
        defer q.deinit(alloc);
        var r = Integer.zero;
        defer r.deinit(alloc);

        if (std.mem.eql(u8, op, "INT_DIVREM_T")) {
            try q.divRemTrunc(alloc, &r, &n, &d);
        } else {
            try q.divRemFloor(alloc, &r, &n, &d);
        }
        try writeInteger(out, alloc, &q);
        try out.append(alloc, ' ');
        try writeInteger(out, alloc, &r);
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "INT_POW")) {
        var base = try Integer.initParse(alloc, tok.next().?, 10);
        defer base.deinit(alloc);
        const exp = try std.fmt.parseInt(u64, tok.next().?, 10);
        var r = Integer.zero;
        defer r.deinit(alloc);
        try r.pow(alloc, &base, exp);
        try writeInteger(out, alloc, &r);
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "INT_SQRTREM")) {
        var a = try Integer.initParse(alloc, tok.next().?, 10);
        defer a.deinit(alloc);
        var root = Integer.zero;
        defer root.deinit(alloc);
        var rem = Integer.zero;
        defer rem.deinit(alloc);
        try root.sqrtRem(alloc, &rem, &a);
        try writeInteger(out, alloc, &root);
        try out.append(alloc, ' ');
        try writeInteger(out, alloc, &rem);
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "RAT_ADD") or
        std.mem.eql(u8, op, "RAT_SUB") or
        std.mem.eql(u8, op, "RAT_MUL") or
        std.mem.eql(u8, op, "RAT_DIV"))
    {
        var a = try Rational.initParse(alloc, tok.next().?, 10);
        defer a.deinit(alloc);
        var b = try Rational.initParse(alloc, tok.next().?, 10);
        defer b.deinit(alloc);
        var r = Rational.zero;
        defer r.deinit(alloc);

        if (std.mem.eql(u8, op, "RAT_ADD")) {
            try r.add(alloc, &a, &b);
        } else if (std.mem.eql(u8, op, "RAT_SUB")) {
            try r.sub(alloc, &a, &b);
        } else if (std.mem.eql(u8, op, "RAT_MUL")) {
            try r.mul(alloc, &a, &b);
        } else {
            try r.div(alloc, &a, &b);
        }
        try writeRational(out, alloc, &r);
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "RAT_POW")) {
        var a = try Rational.initParse(alloc, tok.next().?, 10);
        defer a.deinit(alloc);
        const exp = try std.fmt.parseInt(i64, tok.next().?, 10);
        var r = Rational.zero;
        defer r.deinit(alloc);
        try r.pow(alloc, &a, exp);
        try writeRational(out, alloc, &r);
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "MOD_OPS")) {
        const m = try std.fmt.parseInt(u64, tok.next().?, 10);
        const a_raw = try std.fmt.parseInt(u64, tok.next().?, 10);
        const b_raw = try std.fmt.parseInt(u64, tok.next().?, 10);
        const e = try std.fmt.parseInt(u64, tok.next().?, 10);

        const ctx = try Modulus.init(m);
        const a = ctx.reduceU64(a_raw);
        const b = ctx.reduceU64(b_raw);
        const s_add = ctx.add(a, b);
        const s_sub = ctx.sub(a, b);
        const s_mul = ctx.mul(a, b);
        const s_pow = ctx.pow(a, e);

        const inv_str = if (ctx.inv(a)) |iv|
            try std.fmt.allocPrint(alloc, "{d}", .{iv})
        else |_|
            try alloc.dupe(u8, "NONE");
        defer alloc.free(inv_str);

        const line_out = try std.fmt.allocPrint(
            alloc,
            "{d} {d} {d} {d} {s}\n",
            .{ s_add, s_sub, s_mul, s_pow, inv_str },
        );
        defer alloc.free(line_out);
        try out.appendSlice(alloc, line_out);
    } else if (std.mem.eql(u8, op, "PRIME")) {
        const n = try std.fmt.parseInt(u64, tok.next().?, 10);
        const is_p: u8 = if (primes.isPrimeU64(n)) 1 else 0;
        const next_str = if (primes.nextPrimeU64(n)) |np|
            try std.fmt.allocPrint(alloc, "{d}", .{np})
        else
            try alloc.dupe(u8, "NONE");
        defer alloc.free(next_str);
        const line_out = try std.fmt.allocPrint(alloc, "{d} {s}\n", .{ is_p, next_str });
        defer alloc.free(line_out);
        try out.appendSlice(alloc, line_out);
    } else if (std.mem.eql(u8, op, "PMOD_OPS")) {
        const p = try std.fmt.parseInt(u64, tok.next().?, 10);
        const mod = try Modulus.init(p);
        var a = try parsePolyMod(alloc, mod, tok.next().?);
        defer a.deinit(alloc);
        var b = try parsePolyMod(alloc, mod, tok.next().?);
        defer b.deinit(alloc);

        var p_add = try a.add(alloc, &b);
        defer p_add.deinit(alloc);
        var p_sub = try a.sub(alloc, &b);
        defer p_sub.deinit(alloc);
        var p_mul = try a.mul(alloc, &b);
        defer p_mul.deinit(alloc);
        var p_gcd = try a.gcd(alloc, &b);
        defer p_gcd.deinit(alloc);

        try writePolyMod(out, alloc, &p_add);
        try out.append(alloc, ' ');
        try writePolyMod(out, alloc, &p_sub);
        try out.append(alloc, ' ');
        try writePolyMod(out, alloc, &p_mul);
        try out.append(alloc, ' ');
        if (!b.isZero()) {
            var qr = try a.divRem(alloc, &b);
            defer qr.deinit(alloc);
            try writePolyMod(out, alloc, &qr.q);
            try out.append(alloc, ' ');
            try writePolyMod(out, alloc, &qr.r);
        } else {
            try out.appendSlice(alloc, "NONE NONE");
        }
        try out.append(alloc, ' ');
        try writePolyMod(out, alloc, &p_gcd);
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "PMOD_FACTOR")) {
        const p = try std.fmt.parseInt(u64, tok.next().?, 10);
        const mod = try Modulus.init(p);
        var f = try parsePolyMod(alloc, mod, tok.next().?);
        defer f.deinit(alloc);
        var fac = try f.factor(alloc);
        defer fac.deinit(alloc);

        const lc_s = try std.fmt.allocPrint(alloc, "{d}", .{fac.leading});
        defer alloc.free(lc_s);
        try out.appendSlice(alloc, lc_s);
        for (fac.factors) |item| {
            try out.append(alloc, ' ');
            try writePolyMod(out, alloc, &item.poly);
            const es = try std.fmt.allocPrint(alloc, "^{d}", .{item.exp});
            defer alloc.free(es);
            try out.appendSlice(alloc, es);
        }
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "PINT_OPS")) {
        var a = try parsePolyInt(alloc, tok.next().?);
        defer a.deinit(alloc);
        var b = try parsePolyInt(alloc, tok.next().?);
        defer b.deinit(alloc);

        var p_add = try a.add(alloc, &b);
        defer p_add.deinit(alloc);
        var p_sub = try a.sub(alloc, &b);
        defer p_sub.deinit(alloc);
        var p_mul = try a.mul(alloc, &b);
        defer p_mul.deinit(alloc);
        var p_gcd = try a.gcd(alloc, &b);
        defer p_gcd.deinit(alloc);
        var res = try a.resultant(alloc, &b);
        defer res.deinit(alloc);
        var disc = try a.discriminant(alloc);
        defer disc.deinit(alloc);

        try writePolyInt(out, alloc, &p_add);
        try out.append(alloc, ' ');
        try writePolyInt(out, alloc, &p_sub);
        try out.append(alloc, ' ');
        try writePolyInt(out, alloc, &p_mul);
        try out.append(alloc, ' ');
        try writePolyInt(out, alloc, &p_gcd);
        try out.append(alloc, ' ');
        try writeInteger(out, alloc, &res);
        try out.append(alloc, ' ');
        try writeInteger(out, alloc, &disc);
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "PINT_FACTOR")) {
        var f = try parsePolyInt(alloc, tok.next().?);
        defer f.deinit(alloc);
        var fac = try f.factor(alloc);
        defer fac.deinit(alloc);

        try writeInteger(out, alloc, &fac.content);
        for (fac.factors) |item| {
            try out.append(alloc, ' ');
            try writePolyInt(out, alloc, &item.poly);
            const es = try std.fmt.allocPrint(alloc, "^{d}", .{item.exp});
            defer alloc.free(es);
            try out.appendSlice(alloc, es);
        }
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "PRAT_OPS")) {
        var a = try parsePolyRat(alloc, tok.next().?);
        defer a.deinit(alloc);
        var b = try parsePolyRat(alloc, tok.next().?);
        defer b.deinit(alloc);

        var p_add = try a.add(alloc, &b);
        defer p_add.deinit(alloc);
        var p_sub = try a.sub(alloc, &b);
        defer p_sub.deinit(alloc);
        var p_mul = try a.mul(alloc, &b);
        defer p_mul.deinit(alloc);
        var p_gcd = try a.gcd(alloc, &b);
        defer p_gcd.deinit(alloc);
        var res = try a.resultant(alloc, &b);
        defer res.deinit(alloc);
        var da = try a.derivative(alloc);
        defer da.deinit(alloc);
        var ia = try a.integral(alloc);
        defer ia.deinit(alloc);

        try writePolyRat(out, alloc, &p_add);
        try out.append(alloc, ' ');
        try writePolyRat(out, alloc, &p_sub);
        try out.append(alloc, ' ');
        try writePolyRat(out, alloc, &p_mul);
        try out.append(alloc, ' ');
        if (!b.isZero()) {
            var qr = try a.divRem(alloc, &b);
            defer qr.deinit(alloc);
            try writePolyRat(out, alloc, &qr.q);
            try out.append(alloc, ' ');
            try writePolyRat(out, alloc, &qr.r);
        } else {
            try out.appendSlice(alloc, "NONE NONE");
        }
        try out.append(alloc, ' ');
        try writePolyRat(out, alloc, &p_gcd);
        try out.append(alloc, ' ');
        try writeRational(out, alloc, &res);
        try out.append(alloc, ' ');
        try writePolyRat(out, alloc, &da);
        try out.append(alloc, ' ');
        try writePolyRat(out, alloc, &ia);
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "PRAT_SERIES")) {
        const kind = tok.next().?;
        const n = try std.fmt.parseInt(usize, tok.next().?, 10);
        var f = try parsePolyRat(alloc, tok.next().?);
        defer f.deinit(alloc);

        var res = if (std.mem.eql(u8, kind, "INV"))
            try f.invSeries(alloc, n)
        else if (std.mem.eql(u8, kind, "EXP"))
            try f.expSeries(alloc, n)
        else if (std.mem.eql(u8, kind, "LOG"))
            try f.logSeries(alloc, n)
        else if (std.mem.eql(u8, kind, "SIN"))
            try f.sinSeries(alloc, n)
        else if (std.mem.eql(u8, kind, "COS"))
            try f.cosSeries(alloc, n)
        else if (std.mem.eql(u8, kind, "TAN"))
            try f.tanSeries(alloc, n)
        else if (std.mem.eql(u8, kind, "ASIN"))
            try f.asinSeries(alloc, n)
        else if (std.mem.eql(u8, kind, "ATAN"))
            try f.atanSeries(alloc, n)
        else if (std.mem.eql(u8, kind, "SINH"))
            try f.sinhSeries(alloc, n)
        else if (std.mem.eql(u8, kind, "COSH"))
            try f.coshSeries(alloc, n)
        else if (std.mem.eql(u8, kind, "TANH"))
            try f.tanhSeries(alloc, n)
        else if (std.mem.eql(u8, kind, "SQRT"))
            try f.sqrtSeries(alloc, n)
        else if (std.mem.eql(u8, kind, "REVERT"))
            try f.revertSeries(alloc, n)
        else
            return error.UnknownCommand;
        defer res.deinit(alloc);

        try writePolyRat(out, alloc, &res);
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "PRAT_ORTHO")) {
        const kind = tok.next().?;
        const n = try std.fmt.parseInt(usize, tok.next().?, 10);
        var res = if (std.mem.eql(u8, kind, "LEGENDRE"))
            try PolyRat.legendreP(alloc, n)
        else if (std.mem.eql(u8, kind, "LAGUERRE"))
            try PolyRat.laguerreL(alloc, n)
        else if (std.mem.eql(u8, kind, "CHEBYSHEV_U"))
            try PolyRat.chebyshevU(alloc, n)
        else
            return error.UnknownCommand;
        defer res.deinit(alloc);
        try writePolyRat(out, alloc, &res);
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "PINT_EXTRA")) {
        var a = try parsePolyInt(alloc, tok.next().?);
        defer a.deinit(alloc);
        var b = try parsePolyInt(alloc, tok.next().?);
        defer b.deinit(alloc);
        const shift_val = try std.fmt.parseInt(i64, tok.next().?, 10);
        const rev_n = try std.fmt.parseInt(usize, tok.next().?, 10);
        var shift_int = try Integer.initI64(alloc, shift_val);
        defer shift_int.deinit(alloc);

        var p_lcm = try a.lcm(alloc, &b);
        defer p_lcm.deinit(alloc);
        var p_sh = try a.taylorShift(alloc, &shift_int);
        defer p_sh.deinit(alloc);
        var p_rev = try a.reverse(alloc, rev_n);
        defer p_rev.deinit(alloc);
        var p_ml = try a.mulLow(alloc, &b, rev_n);
        defer p_ml.deinit(alloc);

        try writePolyInt(out, alloc, &p_lcm);
        try out.append(alloc, ' ');
        try writePolyInt(out, alloc, &p_sh);
        try out.append(alloc, ' ');
        try writePolyInt(out, alloc, &p_rev);
        try out.append(alloc, ' ');
        try writePolyInt(out, alloc, &p_ml);
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "MPINT_OPS")) {
        const nv = try std.fmt.parseInt(u32, tok.next().?, 10);
        const order = try parseOrder(tok.next().?);
        var a = try parseMPolyInt(alloc, nv, order, tok.next().?);
        defer a.deinit(alloc);
        var b = try parseMPolyInt(alloc, nv, order, tok.next().?);
        defer b.deinit(alloc);

        var p_add = try a.add(alloc, &b);
        defer p_add.deinit(alloc);
        var p_sub = try a.sub(alloc, &b);
        defer p_sub.deinit(alloc);
        var p_mul = try a.mul(alloc, &b);
        defer p_mul.deinit(alloc);
        var p_gcd = try a.gcd(alloc, &b);
        defer p_gcd.deinit(alloc);
        var da0 = try a.derivative(alloc, 0);
        defer da0.deinit(alloc);

        try writeMPolyInt(out, alloc, &p_add);
        try out.append(alloc, ' ');
        try writeMPolyInt(out, alloc, &p_sub);
        try out.append(alloc, ' ');
        try writeMPolyInt(out, alloc, &p_mul);
        try out.append(alloc, ' ');
        try writeMPolyInt(out, alloc, &p_gcd);
        try out.append(alloc, ' ');
        try writeMPolyInt(out, alloc, &da0);
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "MPINT_DIVEXACT")) {
        const nv = try std.fmt.parseInt(u32, tok.next().?, 10);
        const order = try parseOrder(tok.next().?);
        var a = try parseMPolyInt(alloc, nv, order, tok.next().?);
        defer a.deinit(alloc);
        var b = try parseMPolyInt(alloc, nv, order, tok.next().?);
        defer b.deinit(alloc);

        const q_res = a.divExact(alloc, &b);
        if (q_res) |q_val| {
            var q = q_val;
            defer q.deinit(alloc);
            try writeMPolyInt(out, alloc, &q);
        } else |err| switch (err) {
            error.NonExactDivision => try out.appendSlice(alloc, "NON_EXACT"),
            else => return err,
        }
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "MPINT_FACTOR") or std.mem.eql(u8, op, "MPINT_FACTOR_PROD")) {
        const nv = try std.fmt.parseInt(u32, tok.next().?, 10);
        const order = try parseOrder(tok.next().?);
        var f = try parseMPolyInt(alloc, nv, order, tok.next().?);
        defer f.deinit(alloc);
        if (std.mem.eql(u8, op, "MPINT_FACTOR_PROD")) {
            var g = try parseMPolyInt(alloc, nv, order, tok.next().?);
            defer g.deinit(alloc);
            const prod = try f.mul(alloc, &g);
            f.deinit(alloc);
            f = prod;
        }
        var fac = try f.factor(alloc);
        defer fac.deinit(alloc);

        try writeInteger(out, alloc, &fac.content);
        if (fac.factors.len > 0) {
            const strs = try alloc.alloc([]u8, fac.factors.len);
            defer {
                for (strs) |s| alloc.free(s);
                alloc.free(strs);
            }
            for (fac.factors, 0..) |*item, i| {
                var sb: std.ArrayList(u8) = .empty;
                errdefer sb.deinit(alloc);
                try writeMPolyInt(&sb, alloc, &item.poly);
                const es = try std.fmt.allocPrint(alloc, "^{d}", .{item.exp});
                defer alloc.free(es);
                try sb.appendSlice(alloc, es);
                strs[i] = try sb.toOwnedSlice(alloc);
            }
            std.mem.sort([]u8, strs, {}, struct {
                fn lessThan(_: void, a: []u8, b: []u8) bool {
                    return std.mem.order(u8, a, b) == .lt;
                }
            }.lessThan);
            for (strs) |s| {
                try out.append(alloc, ' ');
                try out.appendSlice(alloc, s);
            }
        }
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "MPRAT_OPS")) {
        const nv = try std.fmt.parseInt(u32, tok.next().?, 10);
        const order = try parseOrder(tok.next().?);
        var a = try parseMPolyRat(alloc, nv, order, tok.next().?);
        defer a.deinit(alloc);
        var b = try parseMPolyRat(alloc, nv, order, tok.next().?);
        defer b.deinit(alloc);

        var p_add = try a.add(alloc, &b);
        defer p_add.deinit(alloc);
        var p_sub = try a.sub(alloc, &b);
        defer p_sub.deinit(alloc);
        var p_mul = try a.mul(alloc, &b);
        defer p_mul.deinit(alloc);
        var p_gcd = try a.gcd(alloc, &b);
        defer p_gcd.deinit(alloc);

        try writeMPolyRat(out, alloc, &p_add);
        try out.append(alloc, ' ');
        try writeMPolyRat(out, alloc, &p_sub);
        try out.append(alloc, ' ');
        try writeMPolyRat(out, alloc, &p_mul);
        try out.append(alloc, ' ');
        try writeMPolyRat(out, alloc, &p_gcd);
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "MATMOD_SQ")) {
        const p = try std.fmt.parseInt(u64, tok.next().?, 10);
        const n = try std.fmt.parseInt(usize, tok.next().?, 10);
        const mod = try Modulus.init(p);
        var a = try parseMatMod(alloc, mod, n, n, tok.next().?);
        defer a.deinit(alloc);
        var b = try parseMatMod(alloc, mod, n, n, tok.next().?);
        defer b.deinit(alloc);

        var m_add = try a.add(alloc, &b);
        defer m_add.deinit(alloc);
        var m_sub = try a.sub(alloc, &b);
        defer m_sub.deinit(alloc);
        var m_mul = try a.mul(alloc, &b);
        defer m_mul.deinit(alloc);
        const d = try a.det(alloc);
        var rr = try a.rref(alloc);
        defer rr.deinit(alloc);
        var cp = try a.charPoly(alloc);
        defer cp.deinit(alloc);

        try writeMatMod(out, alloc, &m_add);
        try out.append(alloc, ' ');
        try writeMatMod(out, alloc, &m_sub);
        try out.append(alloc, ' ');
        try writeMatMod(out, alloc, &m_mul);
        const dr = try std.fmt.allocPrint(alloc, " {d} {d} ", .{ d, rr.rank });
        defer alloc.free(dr);
        try out.appendSlice(alloc, dr);
        try writeMatMod(out, alloc, &rr.matrix);
        try out.append(alloc, ' ');
        try writePolyMod(out, alloc, &cp);
        try out.append(alloc, ' ');
        if (a.inv(alloc)) |inv_val| {
            var inv_m = inv_val;
            defer inv_m.deinit(alloc);
            try writeMatMod(out, alloc, &inv_m);
        } else |err| switch (err) {
            error.SingularMatrix => try out.appendSlice(alloc, "SING"),
            else => return err,
        }
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "MATINT_SQ")) {
        const n = try std.fmt.parseInt(usize, tok.next().?, 10);
        var a = try parseMatInt(alloc, n, n, tok.next().?);
        defer a.deinit(alloc);
        var b = try parseMatInt(alloc, n, n, tok.next().?);
        defer b.deinit(alloc);

        var m_add = try a.add(alloc, &b);
        defer m_add.deinit(alloc);
        var m_sub = try a.sub(alloc, &b);
        defer m_sub.deinit(alloc);
        var m_mul = try a.mul(alloc, &b);
        defer m_mul.deinit(alloc);
        var d = try a.det(alloc);
        defer d.deinit(alloc);
        const rk = try a.rank(alloc);
        var cp = try a.charPoly(alloc);
        defer cp.deinit(alloc);

        try writeMatInt(out, alloc, &m_add);
        try out.append(alloc, ' ');
        try writeMatInt(out, alloc, &m_sub);
        try out.append(alloc, ' ');
        try writeMatInt(out, alloc, &m_mul);
        try out.append(alloc, ' ');
        try writeInteger(out, alloc, &d);
        const rks = try std.fmt.allocPrint(alloc, " {d} ", .{rk});
        defer alloc.free(rks);
        try out.appendSlice(alloc, rks);
        try writePolyInt(out, alloc, &cp);
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "MATRAT_SQ")) {
        const n = try std.fmt.parseInt(usize, tok.next().?, 10);
        var a = try parseMatRat(alloc, n, n, tok.next().?);
        defer a.deinit(alloc);
        var b = try parseMatRat(alloc, n, n, tok.next().?);
        defer b.deinit(alloc);

        var m_add = try a.add(alloc, &b);
        defer m_add.deinit(alloc);
        var m_sub = try a.sub(alloc, &b);
        defer m_sub.deinit(alloc);
        var m_mul = try a.mul(alloc, &b);
        defer m_mul.deinit(alloc);
        var d = try a.det(alloc);
        defer d.deinit(alloc);
        var rr = try a.rref(alloc);
        defer rr.deinit(alloc);
        var cp = try a.charPoly(alloc);
        defer cp.deinit(alloc);

        try writeMatRat(out, alloc, &m_add);
        try out.append(alloc, ' ');
        try writeMatRat(out, alloc, &m_sub);
        try out.append(alloc, ' ');
        try writeMatRat(out, alloc, &m_mul);
        try out.append(alloc, ' ');
        try writeRational(out, alloc, &d);
        const rks = try std.fmt.allocPrint(alloc, " {d} ", .{rr.rank});
        defer alloc.free(rks);
        try out.appendSlice(alloc, rks);
        try writeMatRat(out, alloc, &rr.matrix);
        try out.append(alloc, ' ');
        try writePolyRat(out, alloc, &cp);
        try out.append(alloc, ' ');
        if (a.inv(alloc)) |inv_val| {
            var inv_m = inv_val;
            defer inv_m.deinit(alloc);
            try writeMatRat(out, alloc, &inv_m);
        } else |err| switch (err) {
            error.SingularMatrix => try out.appendSlice(alloc, "SING"),
            else => return err,
        }
        try out.append(alloc, '\n');
    } else if (std.mem.eql(u8, op, "MATRAT_SOLVE")) {
        const n = try std.fmt.parseInt(usize, tok.next().?, 10);
        const k = try std.fmt.parseInt(usize, tok.next().?, 10);
        var a = try parseMatRat(alloc, n, n, tok.next().?);
        defer a.deinit(alloc);
        var b = try parseMatRat(alloc, n, k, tok.next().?);
        defer b.deinit(alloc);

        var sol = try a.solve(alloc, &b);
        defer sol.deinit(alloc);
        switch (sol) {
            .unique => |*x| {
                try out.appendSlice(alloc, "UNIQUE ");
                try writeMatRat(out, alloc, x);
            },
            else => try out.appendSlice(alloc, "SING"),
        }
        try out.append(alloc, '\n');
    } else {
        return error.UnknownCommand;
    }
}

pub fn main(init: std.process.Init) !void {
    const io = init.io;
    var da: std.heap.DebugAllocator(.{}) = .init;
    defer {
        if (da.deinit() != .ok) @panic("memory leak detected in chert_driver");
    }
    const alloc = da.allocator();

    var arg_it = try init.minimal.args.iterateAllocator(alloc);
    defer arg_it.deinit();
    _ = arg_it.skip();
    const input_path = arg_it.next();

    var input_buf: std.ArrayList(u8) = .empty;
    defer input_buf.deinit(alloc);
    var chunk: [16384]u8 = undefined;
    var in_file = if (input_path) |p|
        try std.Io.Dir.cwd().openFile(io, p, .{})
    else
        std.Io.File.stdin();
    defer if (input_path != null) in_file.close(io);
    var reader = in_file.readerStreaming(io, &chunk);
    while (true) {
        var tmp: [4096]u8 = undefined;
        const n = reader.interface.readSliceShort(&tmp) catch break;
        if (n == 0) break;
        try input_buf.appendSlice(alloc, tmp[0..n]);
    }

    var out: std.ArrayList(u8) = .empty;
    defer out.deinit(alloc);

    var lines = std.mem.splitScalar(u8, input_buf.items, '\n');
    while (lines.next()) |line| {
        try handleLine(alloc, line, &out);
    }

    try std.Io.File.stdout().writeStreamingAll(io, out.items);
}
