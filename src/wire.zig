// SPDX-License-Identifier: MIT OR Apache-2.0
//! Packed Binary Wire Format v1 (`chert.wire`) for single-call FFI and WASM linear-memory transfer.
//!
//! Format layout (little-endian, see `doc/API.md` Section 5):
//! - Header: 4 bytes `['C', 'H', 'R', 0x01]` + `type_tag: u8`.
//! - `IntVal`: `0x00` (zero), `0x01` + `i64 LE`, `0x02`/`0x03` (+/- multi-limb: `u32 n_limbs` + `u64[n_limbs]`).
//! - Strictly validates all lengths, tags, denominators, and trailing bytes (zero panics on untrusted input).

const std = @import("std");
const lump = @import("lump");
const Allocator = std.mem.Allocator;
const Integer = @import("Integer.zig").Integer;
const Rational = @import("Rational.zig").Rational;
const PolyInt = @import("polynomial/Integer.zig").Integer;
const PolyRat = @import("polynomial/Rational.zig").Rational;
const MonomialOrder = @import("multivariate/order.zig").MonomialOrder;
const MPolyInt = @import("multivariate/Integer.zig").Integer;
const MPolyRat = @import("multivariate/Rational.zig").Rational;
const MatInt = @import("matrix/Integer.zig").Integer;
const MatRat = @import("matrix/Rational.zig").Rational;

pub const magic = [4]u8{ 'C', 'H', 'R', 0x01 };

pub const TypeTag = enum(u8) {
    integer = 0x01,
    rational = 0x02,
    polynomial_integer = 0x10,
    polynomial_rational = 0x11,
    multivariate_integer = 0x20,
    multivariate_rational = 0x21,
    matrix_integer = 0x30,
    matrix_rational = 0x31,
};

pub const DecodeError = Allocator.Error || error{
    MalformedWire,
    TypeMismatch,
    DivisionByZero,
};

// -----------------------------------------------------------------------------
// Low-level Writer / Reader helpers
// -----------------------------------------------------------------------------

fn writeU32(out: *std.ArrayList(u8), alloc: Allocator, v: u32) Allocator.Error!void {
    var b: [4]u8 = undefined;
    std.mem.writeInt(u32, &b, v, .little);
    try out.appendSlice(alloc, &b);
}

fn writeU64(out: *std.ArrayList(u8), alloc: Allocator, v: u64) Allocator.Error!void {
    var b: [8]u8 = undefined;
    std.mem.writeInt(u64, &b, v, .little);
    try out.appendSlice(alloc, &b);
}

fn writeI64(out: *std.ArrayList(u8), alloc: Allocator, v: i64) Allocator.Error!void {
    var b: [8]u8 = undefined;
    std.mem.writeInt(i64, &b, v, .little);
    try out.appendSlice(alloc, &b);
}

fn writeHeader(out: *std.ArrayList(u8), alloc: Allocator, tag: TypeTag) Allocator.Error!void {
    try out.appendSlice(alloc, &magic);
    try out.append(alloc, @intFromEnum(tag));
}

fn writeIntVal(out: *std.ArrayList(u8), alloc: Allocator, x: *const Integer) Allocator.Error!void {
    if (x.isZero()) {
        try out.append(alloc, 0x00);
        return;
    }
    if (x.toInt(i64)) |v| {
        try out.append(alloc, 0x01);
        try writeI64(out, alloc, v);
        return;
    } else |_| {}

    var scratch: [1]lump.Limb = undefined;
    const big = x.asBig(&scratch);
    const limbs = big.limbs();
    try out.append(alloc, if (big.isNegative()) 0x03 else 0x02);
    try writeU32(out, alloc, @intCast(limbs.len));
    for (limbs) |w| try writeU64(out, alloc, w);
}

const Reader = struct {
    buf: []const u8,
    pos: usize = 0,

    fn readByte(self: *Reader) error{MalformedWire}!u8 {
        if (self.pos >= self.buf.len) return error.MalformedWire;
        const b = self.buf[self.pos];
        self.pos += 1;
        return b;
    }

    fn readBytes(self: *Reader, n: usize) error{MalformedWire}![]const u8 {
        if (n > self.buf.len - self.pos) return error.MalformedWire;
        const s = self.buf[self.pos .. self.pos + n];
        self.pos += n;
        return s;
    }

    fn readU32(self: *Reader) error{MalformedWire}!u32 {
        const s = try self.readBytes(4);
        return std.mem.readInt(u32, s[0..4], .little);
    }

    fn readU64(self: *Reader) error{MalformedWire}!u64 {
        const s = try self.readBytes(8);
        return std.mem.readInt(u64, s[0..8], .little);
    }

    fn readI64(self: *Reader) error{MalformedWire}!i64 {
        const s = try self.readBytes(8);
        return std.mem.readInt(i64, s[0..8], .little);
    }

    fn expectHeader(self: *Reader, expected: TypeTag) DecodeError!void {
        const hdr = try self.readBytes(4);
        if (!std.mem.eql(u8, hdr, &magic)) return error.MalformedWire;
        const raw_tag = try self.readByte();
        if (raw_tag != @intFromEnum(expected)) return error.TypeMismatch;
    }

    fn expectEof(self: *const Reader) error{MalformedWire}!void {
        if (self.pos != self.buf.len) return error.MalformedWire;
    }

    fn readIntVal(self: *Reader, alloc: Allocator) DecodeError!Integer {
        const tag = try self.readByte();
        switch (tag) {
            0x00 => return .zero,
            0x01 => {
                const v = try self.readI64();
                return Integer.initI64(alloc, v);
            },
            0x02, 0x03 => {
                const n_limbs: usize = try self.readU32();
                if (n_limbs == 0) return error.MalformedWire;
                // Ensure remaining buffer actually contains n_limbs * 8 bytes before allocating!
                if (n_limbs > (self.buf.len - self.pos) / 8) return error.MalformedWire;
                const limbs = try alloc.alloc(lump.Limb, n_limbs);
                defer alloc.free(limbs);
                for (0..n_limbs) |i| limbs[i] = try self.readU64();
                const big_const = lump.Int.Const.fromLimbs(limbs, tag == 0x03);
                return Integer.initFromBig(alloc, big_const.asInt());
            },
            else => return error.MalformedWire,
        }
    }
};

// -----------------------------------------------------------------------------
// Encode / Decode for Layer 0–3 Types
// -----------------------------------------------------------------------------

pub fn encodeInteger(alloc: Allocator, x: *const Integer) Allocator.Error![]u8 {
    var out: std.ArrayList(u8) = .empty;
    errdefer out.deinit(alloc);
    try writeHeader(&out, alloc, .integer);
    try writeIntVal(&out, alloc, x);
    return out.toOwnedSlice(alloc);
}

pub fn decodeInteger(alloc: Allocator, bytes: []const u8) DecodeError!Integer {
    var r = Reader{ .buf = bytes };
    try r.expectHeader(.integer);
    var v = try r.readIntVal(alloc);
    errdefer v.deinit(alloc);
    try r.expectEof();
    return v;
}

pub fn encodeRational(alloc: Allocator, x: *const Rational) Allocator.Error![]u8 {
    var out: std.ArrayList(u8) = .empty;
    errdefer out.deinit(alloc);
    try writeHeader(&out, alloc, .rational);
    try writeIntVal(&out, alloc, &x.num);
    try writeIntVal(&out, alloc, &x.den);
    return out.toOwnedSlice(alloc);
}

pub fn decodeRational(alloc: Allocator, bytes: []const u8) DecodeError!Rational {
    var r = Reader{ .buf = bytes };
    try r.expectHeader(.rational);
    var n = try r.readIntVal(alloc);
    defer n.deinit(alloc);
    var d = try r.readIntVal(alloc);
    defer d.deinit(alloc);
    try r.expectEof();
    return Rational.initFromIntegers(alloc, &n, &d);
}

pub fn encodePolyInt(alloc: Allocator, p: *const PolyInt) Allocator.Error![]u8 {
    var out: std.ArrayList(u8) = .empty;
    errdefer out.deinit(alloc);
    try writeHeader(&out, alloc, .polynomial_integer);
    try writeU32(&out, alloc, @intCast(p.coeffs.len));
    for (p.coeffs) |*c| try writeIntVal(&out, alloc, c);
    return out.toOwnedSlice(alloc);
}

pub fn decodePolyInt(alloc: Allocator, bytes: []const u8) DecodeError!PolyInt {
    var r = Reader{ .buf = bytes };
    try r.expectHeader(.polynomial_integer);
    const n: usize = try r.readU32();
    if (n > r.buf.len - r.pos) return error.MalformedWire;
    const coeffs = try alloc.alloc(Integer, n);
    @memset(coeffs, .zero);
    defer {
        for (coeffs) |*c| c.deinit(alloc);
        alloc.free(coeffs);
    }
    for (0..n) |i| coeffs[i] = try r.readIntVal(alloc);
    try r.expectEof();
    return PolyInt.fromSlice(alloc, coeffs);
}

pub fn encodePolyRat(alloc: Allocator, p: *const PolyRat) Allocator.Error![]u8 {
    var out: std.ArrayList(u8) = .empty;
    errdefer out.deinit(alloc);
    try writeHeader(&out, alloc, .polynomial_rational);
    try writeIntVal(&out, alloc, &p.den);
    try writeU32(&out, alloc, @intCast(p.num.coeffs.len));
    for (p.num.coeffs) |*c| try writeIntVal(&out, alloc, c);
    return out.toOwnedSlice(alloc);
}

pub fn decodePolyRat(alloc: Allocator, bytes: []const u8) DecodeError!PolyRat {
    var r = Reader{ .buf = bytes };
    try r.expectHeader(.polynomial_rational);
    var den = try r.readIntVal(alloc);
    defer den.deinit(alloc);
    if (den.isZero()) return error.DivisionByZero;
    const n: usize = try r.readU32();
    if (n > r.buf.len - r.pos) return error.MalformedWire;
    const rats = try alloc.alloc(Rational, n);
    @memset(rats, .zero);
    defer {
        for (rats) |*x| x.deinit(alloc);
        alloc.free(rats);
    }
    for (0..n) |i| {
        var ci = try r.readIntVal(alloc);
        defer ci.deinit(alloc);
        rats[i] = try Rational.initFromIntegers(alloc, &ci, &den);
    }
    try r.expectEof();
    return PolyRat.fromRationalSlice(alloc, rats);
}

pub fn encodeMPolyInt(alloc: Allocator, p: *const MPolyInt) Allocator.Error![]u8 {
    var out: std.ArrayList(u8) = .empty;
    errdefer out.deinit(alloc);
    try writeHeader(&out, alloc, .multivariate_integer);
    try writeU32(&out, alloc, p.nvars);
    try out.append(alloc, @intFromEnum(p.order));
    try writeU32(&out, alloc, @intCast(p.coeffs.len));
    for (0..p.coeffs.len) |t| {
        try writeIntVal(&out, alloc, &p.coeffs[t]);
        for (0..p.nvars) |v| try writeU64(&out, alloc, p.expAt(t, v));
    }
    return out.toOwnedSlice(alloc);
}

pub fn decodeMPolyInt(alloc: Allocator, bytes: []const u8) DecodeError!MPolyInt {
    var r = Reader{ .buf = bytes };
    try r.expectHeader(.multivariate_integer);
    const nvars = try r.readU32();
    const ord_raw = try r.readByte();
    const order: MonomialOrder = switch (ord_raw) {
        0 => .lex,
        1 => .deglex,
        2 => .degrevlex,
        else => return error.MalformedWire,
    };
    const nterms: usize = try r.readU32();
    const min_term_bytes: usize = 1 + @as(usize, nvars) * 8;
    if (nterms > (r.buf.len - r.pos) / min_term_bytes) return error.MalformedWire;

    const coeffs = try alloc.alloc(Integer, nterms);
    @memset(coeffs, .zero);
    defer {
        for (coeffs) |*c| c.deinit(alloc);
        alloc.free(coeffs);
    }
    const exps = try alloc.alloc(u64, nterms * @as(usize, nvars));
    defer alloc.free(exps);

    for (0..nterms) |t| {
        coeffs[t] = try r.readIntVal(alloc);
        for (0..nvars) |v| exps[t * @as(usize, nvars) + v] = try r.readU64();
    }
    try r.expectEof();
    return MPolyInt.fromTerms(alloc, nvars, order, coeffs, exps) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => return error.MalformedWire,
    };
}

pub fn encodeMPolyRat(alloc: Allocator, p: *const MPolyRat) Allocator.Error![]u8 {
    var out: std.ArrayList(u8) = .empty;
    errdefer out.deinit(alloc);
    try writeHeader(&out, alloc, .multivariate_rational);
    try writeIntVal(&out, alloc, &p.den);
    try writeU32(&out, alloc, p.num.nvars);
    try out.append(alloc, @intFromEnum(p.num.order));
    try writeU32(&out, alloc, @intCast(p.num.coeffs.len));
    for (0..p.num.coeffs.len) |t| {
        try writeIntVal(&out, alloc, &p.num.coeffs[t]);
        for (0..p.num.nvars) |v| try writeU64(&out, alloc, p.num.expAt(t, v));
    }
    return out.toOwnedSlice(alloc);
}

pub fn decodeMPolyRat(alloc: Allocator, bytes: []const u8) DecodeError!MPolyRat {
    var r = Reader{ .buf = bytes };
    try r.expectHeader(.multivariate_rational);
    var den = try r.readIntVal(alloc);
    defer den.deinit(alloc);
    if (den.isZero()) return error.DivisionByZero;
    const nvars = try r.readU32();
    const ord_raw = try r.readByte();
    const order: MonomialOrder = switch (ord_raw) {
        0 => .lex,
        1 => .deglex,
        2 => .degrevlex,
        else => return error.MalformedWire,
    };
    const nterms: usize = try r.readU32();
    const min_term_bytes: usize = 1 + @as(usize, nvars) * 8;
    if (nterms > (r.buf.len - r.pos) / min_term_bytes) return error.MalformedWire;

    const rats = try alloc.alloc(Rational, nterms);
    @memset(rats, .zero);
    defer {
        for (rats) |*x| x.deinit(alloc);
        alloc.free(rats);
    }
    const exps = try alloc.alloc(u64, nterms * @as(usize, nvars));
    defer alloc.free(exps);

    for (0..nterms) |t| {
        var ci = try r.readIntVal(alloc);
        defer ci.deinit(alloc);
        rats[t] = try Rational.initFromIntegers(alloc, &ci, &den);
        for (0..nvars) |v| exps[t * @as(usize, nvars) + v] = try r.readU64();
    }
    try r.expectEof();
    return MPolyRat.fromTerms(alloc, nvars, order, rats, exps) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => return error.MalformedWire,
    };
}

pub fn encodeMatInt(alloc: Allocator, m: *const MatInt) Allocator.Error![]u8 {
    var out: std.ArrayList(u8) = .empty;
    errdefer out.deinit(alloc);
    try writeHeader(&out, alloc, .matrix_integer);
    try writeU32(&out, alloc, @intCast(m.rows));
    try writeU32(&out, alloc, @intCast(m.cols));
    for (m.data) |*v| try writeIntVal(&out, alloc, v);
    return out.toOwnedSlice(alloc);
}

pub fn decodeMatInt(alloc: Allocator, bytes: []const u8) DecodeError!MatInt {
    var r = Reader{ .buf = bytes };
    try r.expectHeader(.matrix_integer);
    const nrows: usize = try r.readU32();
    const ncols: usize = try r.readU32();
    const total = std.math.mul(usize, nrows, ncols) catch return error.MalformedWire;
    if (total > r.buf.len - r.pos) return error.MalformedWire;

    var m = try MatInt.initZero(alloc, nrows, ncols);
    errdefer m.deinit(alloc);
    for (0..total) |i| m.data[i] = try r.readIntVal(alloc);
    try r.expectEof();
    return m;
}

pub fn encodeMatRat(alloc: Allocator, m: *const MatRat) Allocator.Error![]u8 {
    var out: std.ArrayList(u8) = .empty;
    errdefer out.deinit(alloc);
    try writeHeader(&out, alloc, .matrix_rational);
    try writeIntVal(&out, alloc, &m.den);
    try writeU32(&out, alloc, @intCast(m.num.rows));
    try writeU32(&out, alloc, @intCast(m.num.cols));
    for (m.num.data) |*v| try writeIntVal(&out, alloc, v);
    return out.toOwnedSlice(alloc);
}

pub fn decodeMatRat(alloc: Allocator, bytes: []const u8) DecodeError!MatRat {
    var r = Reader{ .buf = bytes };
    try r.expectHeader(.matrix_rational);
    var den = try r.readIntVal(alloc);
    defer den.deinit(alloc);
    if (den.isZero()) return error.DivisionByZero;
    const nrows: usize = try r.readU32();
    const ncols: usize = try r.readU32();
    const total = std.math.mul(usize, nrows, ncols) catch return error.MalformedWire;
    if (total > r.buf.len - r.pos) return error.MalformedWire;

    const entries = try alloc.alloc(Rational, total);
    @memset(entries, .zero);
    defer {
        for (entries) |*x| x.deinit(alloc);
        alloc.free(entries);
    }
    for (0..total) |i| {
        var ci = try r.readIntVal(alloc);
        defer ci.deinit(alloc);
        entries[i] = try Rational.initFromIntegers(alloc, &ci, &den);
    }
    try r.expectEof();
    return MatRat.fromRationalSlice(alloc, nrows, ncols, entries) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => return error.MalformedWire,
    };
}

test "wire v1 round-trips and malformed input rejection" {
    const alloc = std.testing.allocator;

    // Big Integer > 128 bits
    var big = try Integer.initParse(alloc, "-1234567890123456789012345678901234567890", 10);
    defer big.deinit(alloc);
    const w_big = try encodeInteger(alloc, &big);
    defer alloc.free(w_big);
    var big_rt = try decodeInteger(alloc, w_big);
    defer big_rt.deinit(alloc);
    try std.testing.expect(big_rt.eql(&big));

    // Type mismatch & truncated / corrupted wire rejected cleanly
    try std.testing.expectError(error.TypeMismatch, decodeRational(alloc, w_big));
    try std.testing.expectError(error.MalformedWire, decodeInteger(alloc, w_big[0 .. w_big.len - 1]));
    try std.testing.expectError(error.MalformedWire, decodeInteger(alloc, "BAD!"));

    // PolynomialRational round-trip
    var pr = try PolyRat.legendreP(alloc, 6);
    defer pr.deinit(alloc);
    const w_pr = try encodePolyRat(alloc, &pr);
    defer alloc.free(w_pr);
    var pr_rt = try decodePolyRat(alloc, w_pr);
    defer pr_rt.deinit(alloc);
    try std.testing.expect(pr_rt.eql(pr));

    // MultivariatePolynomialInteger round-trip
    var mp = try MPolyInt.fromTermsI64(alloc, 3, .degrevlex, &.{ 5, -7, 11 }, &.{ 2, 1, 0, 0, 3, 1, 0, 0, 0 });
    defer mp.deinit(alloc);
    const w_mp = try encodeMPolyInt(alloc, &mp);
    defer alloc.free(w_mp);
    var mp_rt = try decodeMPolyInt(alloc, w_mp);
    defer mp_rt.deinit(alloc);
    try std.testing.expect(mp_rt.eql(&mp));

    // MatrixRational round-trip
    var r1 = try Rational.initRatio(alloc, -7, 13);
    defer r1.deinit(alloc);
    var r2 = try Rational.initRatio(alloc, 22, 7);
    defer r2.deinit(alloc);
    var mr = try MatRat.fromRationalSlice(alloc, 2, 2, &.{ r1, Rational.zero, Rational.one, r2 });
    defer mr.deinit(alloc);
    const w_mr = try encodeMatRat(alloc, &mr);
    defer alloc.free(w_mr);
    var mr_rt = try decodeMatRat(alloc, w_mr);
    defer mr_rt.deinit(alloc);
    try std.testing.expect(mr_rt.eql(&mr));

    // Every truncated prefix of every wire message must reject cleanly with zero leaks!
    for (0..w_big.len) |k| {
        try std.testing.expectError(error.MalformedWire, decodeInteger(alloc, w_big[0..k]));
    }
    for (0..w_pr.len) |k| {
        if (k < 5) {
            try std.testing.expectError(error.MalformedWire, decodePolyRat(alloc, w_pr[0..k]));
        } else {
            const res = decodePolyRat(alloc, w_pr[0..k]);
            try std.testing.expect(std.meta.isError(res));
        }
    }
    for (0..w_mp.len) |k| {
        const res = decodeMPolyInt(alloc, w_mp[0..k]);
        try std.testing.expect(std.meta.isError(res));
    }
    for (0..w_mr.len) |k| {
        const res = decodeMatRat(alloc, w_mr[0..k]);
        try std.testing.expect(std.meta.isError(res));
    }

    // OOM safety on wire encode/decode
    try std.testing.checkAllAllocationFailures(alloc, oomWorkloadWire, .{});
}

fn oomWorkloadWire(alloc: Allocator) !void {
    var big = try Integer.initParse(alloc, "99999999999999999999999999999999", 10);
    defer big.deinit(alloc);
    const wb = try encodeInteger(alloc, &big);
    defer alloc.free(wb);
    var br = try decodeInteger(alloc, wb);
    defer br.deinit(alloc);

    var mp = try MPolyInt.fromTermsI64(alloc, 2, .degrevlex, &.{ 3, -5 }, &.{ 2, 1, 0, 3 });
    defer mp.deinit(alloc);
    const wm = try encodeMPolyInt(alloc, &mp);
    defer alloc.free(wm);
    var mr = try decodeMPolyInt(alloc, wm);
    defer mr.deinit(alloc);
}
