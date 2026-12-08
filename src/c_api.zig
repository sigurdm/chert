// SPDX-License-Identifier: MIT OR Apache-2.0
//! Narrow, opaque-handle C ABI for `chert` (`include/chert.h`), designed for FFI consumers
//! such as Dart (`dart:ffi` / `ffigen` / `NativeFinalizer` / `TypedData`).

const std = @import("std");
const builtin = @import("builtin");
const chert = @import("chert.zig");

const c_alloc = if (builtin.link_libc)
    std.heap.c_allocator
else if (builtin.cpu.arch.isWasm())
    std.heap.wasm_allocator
else
    std.heap.page_allocator;

pub const ChertStatus = enum(c_int) {
    ok = 0,
    oom = 1,
    null_arg = 2,
    div_by_zero = 3,
    not_invertible = 4,
    non_exact = 5,
    invalid_base = 6,
    invalid_syntax = 7,
    negative_operand = 8,
    overflow = 9,
    dimension_mismatch = 10,
    not_square = 11,
    singular_matrix = 12,
    ring_mismatch = 13,
    invalid_variable = 14,
    invalid_series = 15,
    malformed_wire = 16,
    out_of_bounds = 17,
    zero_polynomial = 18,
    invalid_interval = 19,
};

pub const ChertSolveKind = enum(c_int) {
    unique = 0,
    underdetermined = 1,
    inconsistent = 2,
};

pub const ChertInteger = opaque {};
pub const ChertRational = opaque {};
pub const ChertPolynomialInteger = opaque {};
pub const ChertPolynomialRational = opaque {};
pub const ChertPolynomialFactorization = opaque {};
pub const ChertMultivariatePolynomialInteger = opaque {};
pub const ChertMultivariatePolynomialRational = opaque {};
pub const ChertMatrixInteger = opaque {};
pub const ChertMatrixRational = opaque {};
pub const ChertMatrixSolveResult = opaque {};
pub const ChertRealRoots = opaque {};
pub const ChertPartialFractions = opaque {};
pub const ChertRationalIntegral = opaque {};
pub const ChertMultivariateFactorization = opaque {};
pub const ChertGroebnerBasis = opaque {};

fn unwrap(comptime T: type, p: anytype) ?*T {
    return if (p) |ptr| @ptrCast(@alignCast(ptr)) else null;
}
fn unwrapConst(comptime T: type, p: anytype) ?*const T {
    return if (p) |ptr| @ptrCast(@alignCast(ptr)) else null;
}
fn wrap(comptime Opaque: type, p: anytype) *Opaque {
    return @ptrCast(p);
}

fn boxCreate(comptime T: type, comptime Opaque: type, value: T, out: ?*?*Opaque) ChertStatus {
    const out_ptr = out orelse {
        var v = value;
        v.deinit(c_alloc);
        return .null_arg;
    };
    const obj = c_alloc.create(T) catch {
        var v = value;
        v.deinit(c_alloc);
        return .oom;
    };
    obj.* = value;
    out_ptr.* = wrap(Opaque, obj);
    return .ok;
}

fn mapError(err: anyerror) ChertStatus {
    return switch (err) {
        error.OutOfMemory => .oom,
        error.DivisionByZero => .div_by_zero,
        error.NotInvertible => .not_invertible,
        error.NonExactDivision => .non_exact,
        error.InvalidBase => .invalid_base,
        error.InvalidSyntax => .invalid_syntax,
        error.NegativeOperand => .negative_operand,
        error.Overflow, error.NegativeIntoUnsigned, error.ExponentOverflow => .overflow,
        error.DimensionMismatch, error.LengthMismatch => .dimension_mismatch,
        error.NotSquare => .not_square,
        error.SingularMatrix => .singular_matrix,
        error.RingMismatch, error.ModulusMismatch => .ring_mismatch,
        error.InvalidVariable => .invalid_variable,
        error.InvalidSeriesConstant => .invalid_series,
        error.MalformedWire, error.TypeMismatch => .malformed_wire,
        error.OutOfBounds => .out_of_bounds,
        error.ZeroPolynomial => .zero_polynomial,
        error.InvalidInterval, error.InvalidTolerance => .invalid_interval,
        else => .oom,
    };
}

fn allocCString(slice: []const u8) std.mem.Allocator.Error![*:0]u8 {
    const buf = try c_alloc.allocSentinel(u8, slice.len, 0);
    @memcpy(buf[0..slice.len], slice);
    return buf.ptr;
}

fn exportBytes(bytes: []u8, out_buf: ?*?[*]u8, out_len: ?*usize) ChertStatus {
    const ob = out_buf orelse {
        c_alloc.free(bytes);
        return .null_arg;
    };
    const ol = out_len orelse {
        c_alloc.free(bytes);
        return .null_arg;
    };
    ob.* = bytes.ptr;
    ol.* = bytes.len;
    return .ok;
}

pub export fn chert_version() [*:0]const u8 {
    return chert.version;
}

pub export fn chert_free_string(str: ?[*:0]u8) void {
    const ptr = str orelse return;
    const len = std.mem.len(ptr);
    c_alloc.free(ptr[0 .. len + 1]);
}

pub export fn chert_free_bytes(buf: ?[*]u8, len: usize) void {
    const ptr = buf orelse return;
    if (len == 0) return;
    c_alloc.free(ptr[0..len]);
}

pub export fn chert_alloc_scratch(byte_len: usize) ?*anyopaque {
    if (byte_len == 0) return null;
    const buf = c_alloc.alignedAlloc(u8, .@"8", byte_len) catch return null;
    return @ptrCast(buf.ptr);
}

pub export fn chert_free_scratch(buf: ?*anyopaque, byte_len: usize) void {
    const raw = buf orelse return;
    if (byte_len == 0) return;
    const ptr: [*]align(8) u8 = @ptrCast(@alignCast(raw));
    c_alloc.free(ptr[0..byte_len]);
}

// =============================================================================
// Layer 0: Integer & Rational & Primes
// =============================================================================

pub export fn chert_integer_create(out: ?*?*ChertInteger) ChertStatus {
    return boxCreate(chert.Integer, ChertInteger, .zero, out);
}

pub export fn chert_integer_from_i64(value: i64, out: ?*?*ChertInteger) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const val = chert.Integer.initI64(c_alloc, value) catch |err| return mapError(err);
    return boxCreate(chert.Integer, ChertInteger, val, out_ptr);
}

pub export fn chert_integer_from_str(str: ?[*]const u8, len: usize, base: u8, out: ?*?*ChertInteger) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const s_ptr = str orelse return .null_arg;
    const val = chert.Integer.initParse(c_alloc, s_ptr[0..len], base) catch |err| return mapError(err);
    return boxCreate(chert.Integer, ChertInteger, val, out_ptr);
}

pub export fn chert_integer_from_wire(buf: ?[*]const u8, len: usize, out: ?*?*ChertInteger) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const b_ptr = buf orelse return .null_arg;
    const val = chert.wire.decodeInteger(c_alloc, b_ptr[0..len]) catch |err| return mapError(err);
    return boxCreate(chert.Integer, ChertInteger, val, out_ptr);
}

pub export fn chert_integer_to_wire(val: ?*const ChertInteger, out_buf: ?*?[*]u8, out_len: ?*usize) ChertStatus {
    const v = unwrapConst(chert.Integer, val) orelse return .null_arg;
    const bytes = chert.wire.encodeInteger(c_alloc, v) catch |err| return mapError(err);
    return exportBytes(bytes, out_buf, out_len);
}

pub export fn chert_integer_destroy(val: ?*ChertInteger) void {
    const ptr = unwrap(chert.Integer, val) orelse return;
    ptr.deinit(c_alloc);
    c_alloc.destroy(ptr);
}

pub export fn chert_integer_to_i64(val: ?*const ChertInteger, out: ?*i64) ChertStatus {
    const v = unwrapConst(chert.Integer, val) orelse return .null_arg;
    const o = out orelse return .null_arg;
    o.* = v.toInt(i64) catch |err| return mapError(err);
    return .ok;
}

pub export fn chert_integer_to_f64(val: ?*const ChertInteger, out: ?*f64) ChertStatus {
    const v = unwrapConst(chert.Integer, val) orelse return .null_arg;
    const o = out orelse return .null_arg;
    o.* = v.toFloat64();
    return .ok;
}

pub export fn chert_integer_to_str(val: ?*const ChertInteger, base: i8, out_str: ?*?[*:0]u8, out_len: ?*usize) ChertStatus {
    const v = unwrapConst(chert.Integer, val) orelse return .null_arg;
    const os = out_str orelse return .null_arg;
    const s = v.toStringAlloc(c_alloc, base) catch |err| return mapError(err);
    defer c_alloc.free(s);
    const c_str = allocCString(s) catch return .oom;
    os.* = c_str;
    if (out_len) |ol| ol.* = s.len;
    return .ok;
}

pub export fn chert_integer_cmp(a: ?*const ChertInteger, b: ?*const ChertInteger, out_cmp: ?*i32) ChertStatus {
    const pa = unwrapConst(chert.Integer, a) orelse return .null_arg;
    const pb = unwrapConst(chert.Integer, b) orelse return .null_arg;
    const oc = out_cmp orelse return .null_arg;
    oc.* = switch (pa.order(pb)) {
        .lt => -1,
        .eq => 0,
        .gt => 1,
    };
    return .ok;
}

pub export fn chert_integer_add(dst: ?*ChertInteger, a: ?*const ChertInteger, b: ?*const ChertInteger) ChertStatus {
    const pd = unwrap(chert.Integer, dst) orelse return .null_arg;
    const pa = unwrapConst(chert.Integer, a) orelse return .null_arg;
    const pb = unwrapConst(chert.Integer, b) orelse return .null_arg;
    pd.add(c_alloc, pa, pb) catch |err| return mapError(err);
    return .ok;
}

pub export fn chert_integer_sub(dst: ?*ChertInteger, a: ?*const ChertInteger, b: ?*const ChertInteger) ChertStatus {
    const pd = unwrap(chert.Integer, dst) orelse return .null_arg;
    const pa = unwrapConst(chert.Integer, a) orelse return .null_arg;
    const pb = unwrapConst(chert.Integer, b) orelse return .null_arg;
    pd.sub(c_alloc, pa, pb) catch |err| return mapError(err);
    return .ok;
}

pub export fn chert_integer_mul(dst: ?*ChertInteger, a: ?*const ChertInteger, b: ?*const ChertInteger) ChertStatus {
    const pd = unwrap(chert.Integer, dst) orelse return .null_arg;
    const pa = unwrapConst(chert.Integer, a) orelse return .null_arg;
    const pb = unwrapConst(chert.Integer, b) orelse return .null_arg;
    pd.mul(c_alloc, pa, pb) catch |err| return mapError(err);
    return .ok;
}

pub export fn chert_integer_divrem_trunc(
    q: ?*ChertInteger,
    r: ?*ChertInteger,
    n: ?*const ChertInteger,
    d: ?*const ChertInteger,
) ChertStatus {
    const pq = unwrap(chert.Integer, q) orelse return .null_arg;
    const pr = unwrap(chert.Integer, r) orelse return .null_arg;
    const pn = unwrapConst(chert.Integer, n) orelse return .null_arg;
    const pd = unwrapConst(chert.Integer, d) orelse return .null_arg;
    if (pq == pr) return .null_arg;
    pq.divRemTrunc(c_alloc, pr, pn, pd) catch |err| return mapError(err);
    return .ok;
}

pub export fn chert_integer_gcd(dst: ?*ChertInteger, a: ?*const ChertInteger, b: ?*const ChertInteger) ChertStatus {
    const pd = unwrap(chert.Integer, dst) orelse return .null_arg;
    const pa = unwrapConst(chert.Integer, a) orelse return .null_arg;
    const pb = unwrapConst(chert.Integer, b) orelse return .null_arg;
    pd.gcd(c_alloc, pa, pb) catch |err| return mapError(err);
    return .ok;
}

pub export fn chert_rational_create(out: ?*?*ChertRational) ChertStatus {
    return boxCreate(chert.Rational, ChertRational, .zero, out);
}

pub export fn chert_rational_from_i64(num: i64, den: i64, out: ?*?*ChertRational) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const val = chert.Rational.initRatio(c_alloc, num, den) catch |err| return mapError(err);
    return boxCreate(chert.Rational, ChertRational, val, out_ptr);
}

pub export fn chert_rational_from_str(str: ?[*]const u8, len: usize, base: u8, out: ?*?*ChertRational) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const s_ptr = str orelse return .null_arg;
    const val = chert.Rational.initParse(c_alloc, s_ptr[0..len], base) catch |err| return mapError(err);
    return boxCreate(chert.Rational, ChertRational, val, out_ptr);
}

pub export fn chert_rational_from_wire(buf: ?[*]const u8, len: usize, out: ?*?*ChertRational) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const b_ptr = buf orelse return .null_arg;
    const val = chert.wire.decodeRational(c_alloc, b_ptr[0..len]) catch |err| return mapError(err);
    return boxCreate(chert.Rational, ChertRational, val, out_ptr);
}

pub export fn chert_rational_to_wire(val: ?*const ChertRational, out_buf: ?*?[*]u8, out_len: ?*usize) ChertStatus {
    const v = unwrapConst(chert.Rational, val) orelse return .null_arg;
    const bytes = chert.wire.encodeRational(c_alloc, v) catch |err| return mapError(err);
    return exportBytes(bytes, out_buf, out_len);
}

pub export fn chert_rational_destroy(val: ?*ChertRational) void {
    const ptr = unwrap(chert.Rational, val) orelse return;
    ptr.deinit(c_alloc);
    c_alloc.destroy(ptr);
}

pub export fn chert_rational_to_str(val: ?*const ChertRational, base: i8, out_str: ?*?[*:0]u8, out_len: ?*usize) ChertStatus {
    const v = unwrapConst(chert.Rational, val) orelse return .null_arg;
    const os = out_str orelse return .null_arg;
    const s = v.toStringAlloc(c_alloc, base) catch |err| return mapError(err);
    defer c_alloc.free(s);
    const c_str = allocCString(s) catch return .oom;
    os.* = c_str;
    if (out_len) |ol| ol.* = s.len;
    return .ok;
}

pub export fn chert_rational_to_f64(val: ?*const ChertRational, out: ?*f64) ChertStatus {
    const v = unwrapConst(chert.Rational, val) orelse return .null_arg;
    const o = out orelse return .null_arg;
    o.* = v.toFloat64(c_alloc) catch |err| return mapError(err);
    return .ok;
}

pub export fn chert_rational_add(dst: ?*ChertRational, a: ?*const ChertRational, b: ?*const ChertRational) ChertStatus {
    const pd = unwrap(chert.Rational, dst) orelse return .null_arg;
    const pa = unwrapConst(chert.Rational, a) orelse return .null_arg;
    const pb = unwrapConst(chert.Rational, b) orelse return .null_arg;
    pd.add(c_alloc, pa, pb) catch |err| return mapError(err);
    return .ok;
}

pub export fn chert_rational_sub(dst: ?*ChertRational, a: ?*const ChertRational, b: ?*const ChertRational) ChertStatus {
    const pd = unwrap(chert.Rational, dst) orelse return .null_arg;
    const pa = unwrapConst(chert.Rational, a) orelse return .null_arg;
    const pb = unwrapConst(chert.Rational, b) orelse return .null_arg;
    pd.sub(c_alloc, pa, pb) catch |err| return mapError(err);
    return .ok;
}

pub export fn chert_rational_mul(dst: ?*ChertRational, a: ?*const ChertRational, b: ?*const ChertRational) ChertStatus {
    const pd = unwrap(chert.Rational, dst) orelse return .null_arg;
    const pa = unwrapConst(chert.Rational, a) orelse return .null_arg;
    const pb = unwrapConst(chert.Rational, b) orelse return .null_arg;
    pd.mul(c_alloc, pa, pb) catch |err| return mapError(err);
    return .ok;
}

pub export fn chert_rational_div(dst: ?*ChertRational, a: ?*const ChertRational, b: ?*const ChertRational) ChertStatus {
    const pd = unwrap(chert.Rational, dst) orelse return .null_arg;
    const pa = unwrapConst(chert.Rational, a) orelse return .null_arg;
    const pb = unwrapConst(chert.Rational, b) orelse return .null_arg;
    pd.div(c_alloc, pa, pb) catch |err| return mapError(err);
    return .ok;
}

pub export fn chert_is_prime_u64(n: u64) bool {
    return chert.primes.isPrimeU64(n);
}

pub export fn chert_next_prime_u64(n: u64, out_prime: ?*u64) bool {
    const op = out_prime orelse return false;
    if (chert.primes.nextPrimeU64(n)) |p| {
        op.* = p;
        return true;
    }
    return false;
}

// =============================================================================
// Layer 1: PolynomialInteger, PolynomialRational, PolynomialFactorization
// =============================================================================

const PolyInt = chert.polynomial.Integer;
const PolyRat = chert.polynomial.Rational;

pub export fn chert_polynomial_integer_from_i64(coeffs: ?[*]const i64, len: usize, out: ?*?*ChertPolynomialInteger) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const slice: []const i64 = if (len == 0) &.{} else (coeffs orelse return .null_arg)[0..len];
    const p = PolyInt.fromI64Slice(c_alloc, slice) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, p, out_ptr);
}

pub export fn chert_polynomial_integer_from_wire(buf: ?[*]const u8, len: usize, out: ?*?*ChertPolynomialInteger) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const b_ptr = buf orelse return .null_arg;
    const p = chert.wire.decodePolyInt(c_alloc, b_ptr[0..len]) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, p, out_ptr);
}

pub export fn chert_polynomial_integer_to_wire(poly: ?*const ChertPolynomialInteger, out_buf: ?*?[*]u8, out_len: ?*usize) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const bytes = chert.wire.encodePolyInt(c_alloc, p) catch |err| return mapError(err);
    return exportBytes(bytes, out_buf, out_len);
}

pub export fn chert_polynomial_integer_destroy(poly: ?*ChertPolynomialInteger) void {
    const ptr = unwrap(PolyInt, poly) orelse return;
    ptr.deinit(c_alloc);
    c_alloc.destroy(ptr);
}

pub export fn chert_polynomial_integer_degree(poly: ?*const ChertPolynomialInteger) i64 {
    const p = unwrapConst(PolyInt, poly) orelse return -1;
    return if (p.degree()) |d| @intCast(d) else -1;
}

pub export fn chert_polynomial_integer_add(a: ?*const ChertPolynomialInteger, b: ?*const ChertPolynomialInteger, out: ?*?*ChertPolynomialInteger) ChertStatus {
    const pa = unwrapConst(PolyInt, a) orelse return .null_arg;
    const pb = unwrapConst(PolyInt, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.add(c_alloc, pb) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_sub(a: ?*const ChertPolynomialInteger, b: ?*const ChertPolynomialInteger, out: ?*?*ChertPolynomialInteger) ChertStatus {
    const pa = unwrapConst(PolyInt, a) orelse return .null_arg;
    const pb = unwrapConst(PolyInt, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.sub(c_alloc, pb) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_mul(a: ?*const ChertPolynomialInteger, b: ?*const ChertPolynomialInteger, out: ?*?*ChertPolynomialInteger) ChertStatus {
    const pa = unwrapConst(PolyInt, a) orelse return .null_arg;
    const pb = unwrapConst(PolyInt, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.mul(c_alloc, pb) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_div_exact(a: ?*const ChertPolynomialInteger, b: ?*const ChertPolynomialInteger, out: ?*?*ChertPolynomialInteger) ChertStatus {
    const pa = unwrapConst(PolyInt, a) orelse return .null_arg;
    const pb = unwrapConst(PolyInt, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.divExact(c_alloc, pb) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_gcd(a: ?*const ChertPolynomialInteger, b: ?*const ChertPolynomialInteger, out: ?*?*ChertPolynomialInteger) ChertStatus {
    const pa = unwrapConst(PolyInt, a) orelse return .null_arg;
    const pb = unwrapConst(PolyInt, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.gcd(c_alloc, pb) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_resultant(a: ?*const ChertPolynomialInteger, b: ?*const ChertPolynomialInteger, out: ?*?*ChertInteger) ChertStatus {
    const pa = unwrapConst(PolyInt, a) orelse return .null_arg;
    const pb = unwrapConst(PolyInt, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.resultant(c_alloc, pb) catch |err| return mapError(err);
    return boxCreate(chert.Integer, ChertInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_factor(poly: ?*const ChertPolynomialInteger, out: ?*?*ChertPolynomialFactorization) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    var fac_int = p.factor(c_alloc) catch |err| return mapError(err);
    errdefer fac_int.deinit(c_alloc);
    const content_rat = chert.Rational{ .num = fac_int.content, .den = .one };
    const fac_rat = PolyRat.Factorization{ .content = content_rat, .factors = fac_int.factors };
    fac_int.content = .zero;
    fac_int.factors = &.{};
    return boxCreate(PolyRat.Factorization, ChertPolynomialFactorization, fac_rat, out_ptr);
}

pub export fn chert_polynomial_rational_from_i64(coeffs: ?[*]const i64, len: usize, out: ?*?*ChertPolynomialRational) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const slice: []const i64 = if (len == 0) &.{} else (coeffs orelse return .null_arg)[0..len];
    const p = PolyRat.fromI64Slice(c_alloc, slice) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, p, out_ptr);
}

pub export fn chert_polynomial_rational_from_wire(buf: ?[*]const u8, len: usize, out: ?*?*ChertPolynomialRational) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const b_ptr = buf orelse return .null_arg;
    const p = chert.wire.decodePolyRat(c_alloc, b_ptr[0..len]) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, p, out_ptr);
}

pub export fn chert_polynomial_rational_to_wire(poly: ?*const ChertPolynomialRational, out_buf: ?*?[*]u8, out_len: ?*usize) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const bytes = chert.wire.encodePolyRat(c_alloc, p) catch |err| return mapError(err);
    return exportBytes(bytes, out_buf, out_len);
}

pub export fn chert_polynomial_rational_destroy(poly: ?*ChertPolynomialRational) void {
    const ptr = unwrap(PolyRat, poly) orelse return;
    ptr.deinit(c_alloc);
    c_alloc.destroy(ptr);
}

pub export fn chert_polynomial_rational_degree(poly: ?*const ChertPolynomialRational) i64 {
    const p = unwrapConst(PolyRat, poly) orelse return -1;
    return if (p.degree()) |d| @intCast(d) else -1;
}

pub export fn chert_polynomial_rational_add(a: ?*const ChertPolynomialRational, b: ?*const ChertPolynomialRational, out: ?*?*ChertPolynomialRational) ChertStatus {
    const pa = unwrapConst(PolyRat, a) orelse return .null_arg;
    const pb = unwrapConst(PolyRat, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.add(c_alloc, pb) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_sub(a: ?*const ChertPolynomialRational, b: ?*const ChertPolynomialRational, out: ?*?*ChertPolynomialRational) ChertStatus {
    const pa = unwrapConst(PolyRat, a) orelse return .null_arg;
    const pb = unwrapConst(PolyRat, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.sub(c_alloc, pb) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_mul(a: ?*const ChertPolynomialRational, b: ?*const ChertPolynomialRational, out: ?*?*ChertPolynomialRational) ChertStatus {
    const pa = unwrapConst(PolyRat, a) orelse return .null_arg;
    const pb = unwrapConst(PolyRat, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.mul(c_alloc, pb) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_divrem(
    a: ?*const ChertPolynomialRational,
    b: ?*const ChertPolynomialRational,
    out_q: ?*?*ChertPolynomialRational,
    out_r: ?*?*ChertPolynomialRational,
) ChertStatus {
    const pa = unwrapConst(PolyRat, a) orelse return .null_arg;
    const pb = unwrapConst(PolyRat, b) orelse return .null_arg;
    const oq = out_q orelse return .null_arg;
    const or_p = out_r orelse return .null_arg;
    var qr = pa.divRem(c_alloc, pb) catch |err| return mapError(err);
    errdefer qr.deinit(c_alloc);

    const q_obj = c_alloc.create(PolyRat) catch return .oom;
    errdefer c_alloc.destroy(q_obj);
    const r_obj = c_alloc.create(PolyRat) catch return .oom;
    q_obj.* = qr.q;
    r_obj.* = qr.r;
    qr.q = PolyRat.initZero();
    qr.r = PolyRat.initZero();
    oq.* = wrap(ChertPolynomialRational, q_obj);
    or_p.* = wrap(ChertPolynomialRational, r_obj);
    return .ok;
}

pub export fn chert_polynomial_rational_gcd(a: ?*const ChertPolynomialRational, b: ?*const ChertPolynomialRational, out: ?*?*ChertPolynomialRational) ChertStatus {
    const pa = unwrapConst(PolyRat, a) orelse return .null_arg;
    const pb = unwrapConst(PolyRat, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.gcd(c_alloc, pb) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_derivative(poly: ?*const ChertPolynomialRational, out: ?*?*ChertPolynomialRational) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.derivative(c_alloc) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_integral(poly: ?*const ChertPolynomialRational, out: ?*?*ChertPolynomialRational) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.integral(c_alloc) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_factor(poly: ?*const ChertPolynomialRational, out: ?*?*ChertPolynomialFactorization) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const fac = p.factor(c_alloc) catch |err| return mapError(err);
    return boxCreate(PolyRat.Factorization, ChertPolynomialFactorization, fac, out_ptr);
}

pub export fn chert_polynomial_rational_exp_series(poly: ?*const ChertPolynomialRational, order: usize, out: ?*?*ChertPolynomialRational) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.expSeries(c_alloc, order) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_log_series(poly: ?*const ChertPolynomialRational, order: usize, out: ?*?*ChertPolynomialRational) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.logSeries(c_alloc, order) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_sin_series(poly: ?*const ChertPolynomialRational, order: usize, out: ?*?*ChertPolynomialRational) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.sinSeries(c_alloc, order) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_cos_series(poly: ?*const ChertPolynomialRational, order: usize, out: ?*?*ChertPolynomialRational) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.cosSeries(c_alloc, order) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_inv_series(poly: ?*const ChertPolynomialRational, order: usize, out: ?*?*ChertPolynomialRational) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.invSeries(c_alloc, order) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_revert_series(poly: ?*const ChertPolynomialRational, order: usize, out: ?*?*ChertPolynomialRational) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.revertSeries(c_alloc, order) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_legendre_p(n: usize, out: ?*?*ChertPolynomialRational) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const res = PolyRat.legendreP(c_alloc, n) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_laguerre_l(n: usize, out: ?*?*ChertPolynomialRational) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const res = PolyRat.laguerreL(c_alloc, n) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_factorization_content(fac: ?*const ChertPolynomialFactorization, out_content: ?*?*ChertRational) ChertStatus {
    const f = unwrapConst(PolyRat.Factorization, fac) orelse return .null_arg;
    const out_ptr = out_content orelse return .null_arg;
    const copy = f.content.clone(c_alloc) catch |err| return mapError(err);
    return boxCreate(chert.Rational, ChertRational, copy, out_ptr);
}

pub export fn chert_polynomial_factorization_count(fac: ?*const ChertPolynomialFactorization) usize {
    const f = unwrapConst(PolyRat.Factorization, fac) orelse return 0;
    return f.factors.len;
}

pub export fn chert_polynomial_factorization_get(
    fac: ?*const ChertPolynomialFactorization,
    index: usize,
    out_poly: ?*?*ChertPolynomialInteger,
    out_exp: ?*u32,
) ChertStatus {
    const f = unwrapConst(PolyRat.Factorization, fac) orelse return .null_arg;
    const op = out_poly orelse return .null_arg;
    const oe = out_exp orelse return .null_arg;
    if (index >= f.factors.len) return .out_of_bounds;
    const copy = f.factors[index].poly.clone(c_alloc) catch |err| return mapError(err);
    const st = boxCreate(PolyInt, ChertPolynomialInteger, copy, op);
    if (st != .ok) return st;
    oe.* = f.factors[index].exp;
    return .ok;
}

pub export fn chert_polynomial_factorization_destroy(fac: ?*ChertPolynomialFactorization) void {
    const ptr = unwrap(PolyRat.Factorization, fac) orelse return;
    ptr.deinit(c_alloc);
    c_alloc.destroy(ptr);
}

// =============================================================================
// Layer 2: MultivariatePolynomialInteger
// =============================================================================

const MPolyInt = chert.multivariate.Integer;
const MonomialOrder = chert.multivariate.MonomialOrder;

pub export fn chert_multivariate_polynomial_integer_from_i64(
    nvars: u32,
    order_raw: c_int,
    coeffs: ?[*]const i64,
    exps: ?[*]const u32,
    nterms: usize,
    out: ?*?*ChertMultivariatePolynomialInteger,
) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const order: MonomialOrder = switch (order_raw) {
        0 => .lex,
        1 => .deglex,
        2 => .degrevlex,
        else => return .malformed_wire,
    };
    const c_slice: []const i64 = if (nterms == 0) &.{} else (coeffs orelse return .null_arg)[0..nterms];
    const e_len = std.math.mul(usize, nterms, nvars) catch return .overflow;
    const e_slice: []const u32 = if (e_len == 0) &.{} else (exps orelse return .null_arg)[0..e_len];
    const p = MPolyInt.fromTermsI64(c_alloc, nvars, order, c_slice, e_slice) catch |err| return mapError(err);
    return boxCreate(MPolyInt, ChertMultivariatePolynomialInteger, p, out_ptr);
}

pub export fn chert_multivariate_polynomial_integer_from_wire(
    buf: ?[*]const u8,
    len: usize,
    out: ?*?*ChertMultivariatePolynomialInteger,
) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const b_ptr = buf orelse return .null_arg;
    const p = chert.wire.decodeMPolyInt(c_alloc, b_ptr[0..len]) catch |err| return mapError(err);
    return boxCreate(MPolyInt, ChertMultivariatePolynomialInteger, p, out_ptr);
}

pub export fn chert_multivariate_polynomial_integer_to_wire(
    poly: ?*const ChertMultivariatePolynomialInteger,
    out_buf: ?*?[*]u8,
    out_len: ?*usize,
) ChertStatus {
    const p = unwrapConst(MPolyInt, poly) orelse return .null_arg;
    const bytes = chert.wire.encodeMPolyInt(c_alloc, p) catch |err| return mapError(err);
    return exportBytes(bytes, out_buf, out_len);
}

pub export fn chert_multivariate_polynomial_integer_destroy(poly: ?*ChertMultivariatePolynomialInteger) void {
    const ptr = unwrap(MPolyInt, poly) orelse return;
    ptr.deinit(c_alloc);
    c_alloc.destroy(ptr);
}

pub export fn chert_multivariate_polynomial_integer_len(poly: ?*const ChertMultivariatePolynomialInteger) usize {
    const p = unwrapConst(MPolyInt, poly) orelse return 0;
    return p.len();
}

pub export fn chert_multivariate_polynomial_integer_add(
    a: ?*const ChertMultivariatePolynomialInteger,
    b: ?*const ChertMultivariatePolynomialInteger,
    out: ?*?*ChertMultivariatePolynomialInteger,
) ChertStatus {
    const pa = unwrapConst(MPolyInt, a) orelse return .null_arg;
    const pb = unwrapConst(MPolyInt, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.add(c_alloc, pb) catch |err| return mapError(err);
    return boxCreate(MPolyInt, ChertMultivariatePolynomialInteger, res, out_ptr);
}

pub export fn chert_multivariate_polynomial_integer_mul(
    a: ?*const ChertMultivariatePolynomialInteger,
    b: ?*const ChertMultivariatePolynomialInteger,
    out: ?*?*ChertMultivariatePolynomialInteger,
) ChertStatus {
    const pa = unwrapConst(MPolyInt, a) orelse return .null_arg;
    const pb = unwrapConst(MPolyInt, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.mul(c_alloc, pb) catch |err| return mapError(err);
    return boxCreate(MPolyInt, ChertMultivariatePolynomialInteger, res, out_ptr);
}

pub export fn chert_multivariate_polynomial_integer_div_exact(
    a: ?*const ChertMultivariatePolynomialInteger,
    b: ?*const ChertMultivariatePolynomialInteger,
    out: ?*?*ChertMultivariatePolynomialInteger,
) ChertStatus {
    const pa = unwrapConst(MPolyInt, a) orelse return .null_arg;
    const pb = unwrapConst(MPolyInt, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.divExact(c_alloc, pb) catch |err| return mapError(err);
    return boxCreate(MPolyInt, ChertMultivariatePolynomialInteger, res, out_ptr);
}

pub export fn chert_multivariate_polynomial_integer_gcd(
    a: ?*const ChertMultivariatePolynomialInteger,
    b: ?*const ChertMultivariatePolynomialInteger,
    out: ?*?*ChertMultivariatePolynomialInteger,
) ChertStatus {
    const pa = unwrapConst(MPolyInt, a) orelse return .null_arg;
    const pb = unwrapConst(MPolyInt, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.gcd(c_alloc, pb) catch |err| return mapError(err);
    return boxCreate(MPolyInt, ChertMultivariatePolynomialInteger, res, out_ptr);
}

// =============================================================================
// Layer 3: MatrixRational & SolveResult
// =============================================================================

const MatRat = chert.matrix.Rational;

pub export fn chert_matrix_rational_from_i64(
    rows: usize,
    cols: usize,
    entries: ?[*]const i64,
    out: ?*?*ChertMatrixRational,
) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const total = std.math.mul(usize, rows, cols) catch return .overflow;
    const slice: []const i64 = if (total == 0) &.{} else (entries orelse return .null_arg)[0..total];
    const m = MatRat.fromI64Slice(c_alloc, rows, cols, slice) catch |err| return mapError(err);
    return boxCreate(MatRat, ChertMatrixRational, m, out_ptr);
}

pub export fn chert_matrix_rational_from_wire(buf: ?[*]const u8, len: usize, out: ?*?*ChertMatrixRational) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const b_ptr = buf orelse return .null_arg;
    const m = chert.wire.decodeMatRat(c_alloc, b_ptr[0..len]) catch |err| return mapError(err);
    return boxCreate(MatRat, ChertMatrixRational, m, out_ptr);
}

pub export fn chert_matrix_rational_to_wire(mat: ?*const ChertMatrixRational, out_buf: ?*?[*]u8, out_len: ?*usize) ChertStatus {
    const m = unwrapConst(MatRat, mat) orelse return .null_arg;
    const bytes = chert.wire.encodeMatRat(c_alloc, m) catch |err| return mapError(err);
    return exportBytes(bytes, out_buf, out_len);
}

pub export fn chert_matrix_rational_destroy(mat: ?*ChertMatrixRational) void {
    const ptr = unwrap(MatRat, mat) orelse return;
    ptr.deinit(c_alloc);
    c_alloc.destroy(ptr);
}

pub export fn chert_matrix_rational_rows(mat: ?*const ChertMatrixRational) usize {
    const m = unwrapConst(MatRat, mat) orelse return 0;
    return m.rows();
}

pub export fn chert_matrix_rational_cols(mat: ?*const ChertMatrixRational) usize {
    const m = unwrapConst(MatRat, mat) orelse return 0;
    return m.cols();
}

pub export fn chert_matrix_rational_mul(a: ?*const ChertMatrixRational, b: ?*const ChertMatrixRational, out: ?*?*ChertMatrixRational) ChertStatus {
    const ma = unwrapConst(MatRat, a) orelse return .null_arg;
    const mb = unwrapConst(MatRat, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = ma.mul(c_alloc, mb) catch |err| return mapError(err);
    return boxCreate(MatRat, ChertMatrixRational, res, out_ptr);
}

pub export fn chert_matrix_rational_det(mat: ?*const ChertMatrixRational, out: ?*?*ChertRational) ChertStatus {
    const m = unwrapConst(MatRat, mat) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = m.det(c_alloc) catch |err| return mapError(err);
    return boxCreate(chert.Rational, ChertRational, res, out_ptr);
}

pub export fn chert_matrix_rational_rref(
    mat: ?*const ChertMatrixRational,
    out_rref: ?*?*ChertMatrixRational,
    out_rank: ?*usize,
) ChertStatus {
    const m = unwrapConst(MatRat, mat) orelse return .null_arg;
    const or_p = out_rref orelse return .null_arg;
    var rr = m.rref(c_alloc) catch |err| return mapError(err);
    const rk = rr.rank;
    const mat_val = rr.matrix;
    rr.matrix = .{ .num = .{ .rows = 0, .cols = 0, .data = &.{} }, .den = .one };
    rr.deinit(c_alloc);
    const st = boxCreate(MatRat, ChertMatrixRational, mat_val, or_p);
    if (st != .ok) return st;
    if (out_rank) |rk_ptr| rk_ptr.* = rk;
    return .ok;
}

pub export fn chert_matrix_rational_inv(mat: ?*const ChertMatrixRational, out: ?*?*ChertMatrixRational) ChertStatus {
    const m = unwrapConst(MatRat, mat) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = m.inv(c_alloc) catch |err| return mapError(err);
    return boxCreate(MatRat, ChertMatrixRational, res, out_ptr);
}

pub export fn chert_matrix_rational_charpoly(mat: ?*const ChertMatrixRational, out: ?*?*ChertPolynomialRational) ChertStatus {
    const m = unwrapConst(MatRat, mat) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = m.charPoly(c_alloc) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_matrix_rational_solve(
    a: ?*const ChertMatrixRational,
    rhs: ?*const ChertMatrixRational,
    out: ?*?*ChertMatrixSolveResult,
) ChertStatus {
    const ma = unwrapConst(MatRat, a) orelse return .null_arg;
    const mb = unwrapConst(MatRat, rhs) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = ma.solve(c_alloc, mb) catch |err| return mapError(err);
    return boxCreate(MatRat.SolveResult, ChertMatrixSolveResult, res, out_ptr);
}

pub export fn chert_matrix_solve_result_kind(res: ?*const ChertMatrixSolveResult) ChertSolveKind {
    const r = unwrapConst(MatRat.SolveResult, res) orelse return .inconsistent;
    return switch (r.*) {
        .unique => .unique,
        .underdetermined => .underdetermined,
        .inconsistent => .inconsistent,
    };
}

pub export fn chert_matrix_solve_result_particular(res: ?*const ChertMatrixSolveResult, out: ?*?*ChertMatrixRational) ChertStatus {
    const r = unwrapConst(MatRat.SolveResult, res) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const src = switch (r.*) {
        .unique => |*x| x,
        .underdetermined => |*u| &u.particular,
        .inconsistent => return .singular_matrix,
    };
    const copy = src.clone(c_alloc) catch |err| return mapError(err);
    return boxCreate(MatRat, ChertMatrixRational, copy, out_ptr);
}

pub export fn chert_matrix_solve_result_nullspace(res: ?*const ChertMatrixSolveResult, out: ?*?*ChertMatrixRational) ChertStatus {
    const r = unwrapConst(MatRat.SolveResult, res) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const src = switch (r.*) {
        .underdetermined => |*u| &u.nullspace,
        else => return .singular_matrix,
    };
    const copy = src.clone(c_alloc) catch |err| return mapError(err);
    return boxCreate(MatRat, ChertMatrixRational, copy, out_ptr);
}

pub export fn chert_matrix_solve_result_destroy(res: ?*ChertMatrixSolveResult) void {
    const ptr = unwrap(MatRat.SolveResult, res) orelse return;
    ptr.deinit(c_alloc);
    c_alloc.destroy(ptr);
}

// =============================================================================
// M4: Real Root Isolation, Partial Fractions, Rational Integration,
//     Multivariate Factorization, and Gröbner Bases
// =============================================================================

const RealRoots = chert.polynomial.roots.RealRoots;
const PartialFractions = chert.polynomial.rational_function.PartialFractionDecomposition;
const RationalIntegral = chert.polynomial.rational_function.RationalIntegral;
const MPolyRat = chert.multivariate.Rational;
const GroebnerBasis = chert.multivariate.groebner.Basis;

pub export fn chert_polynomial_integer_count_real_roots(
    poly: ?*const ChertPolynomialInteger,
    out_count: ?*usize,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const cnt_ptr = out_count orelse return .null_arg;
    cnt_ptr.* = p.countRealRoots(c_alloc) catch |err| return mapError(err);
    return .ok;
}

pub export fn chert_polynomial_integer_isolate_real_roots(
    poly: ?*const ChertPolynomialInteger,
    out: ?*?*ChertRealRoots,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.isolateRealRoots(c_alloc) catch |err| return mapError(err);
    return boxCreate(RealRoots, ChertRealRoots, res, out_ptr);
}

pub export fn chert_real_roots_count(roots: ?*const ChertRealRoots) usize {
    const r = unwrapConst(RealRoots, roots) orelse return 0;
    return r.intervals.len;
}

pub export fn chert_real_roots_get(
    roots: ?*const ChertRealRoots,
    index: usize,
    out_lower: ?*?*ChertRational,
    out_upper: ?*?*ChertRational,
    out_multiplicity: ?*u32,
) ChertStatus {
    const r = unwrapConst(RealRoots, roots) orelse return .null_arg;
    if (index >= r.intervals.len) return .out_of_bounds;
    const lo_ptr = out_lower orelse return .null_arg;
    const hi_ptr = out_upper orelse return .null_arg;

    var lo = r.intervals[index].lower.clone(c_alloc) catch |err| return mapError(err);
    errdefer lo.deinit(c_alloc);
    const hi = r.intervals[index].upper.clone(c_alloc) catch |err| return mapError(err);

    const st_lo = boxCreate(chert.Rational, ChertRational, lo, lo_ptr);
    if (st_lo != .ok) {
        var hi_tmp = hi;
        hi_tmp.deinit(c_alloc);
        return st_lo;
    }
    const st_hi = boxCreate(chert.Rational, ChertRational, hi, hi_ptr);
    if (st_hi != .ok) {
        chert_rational_destroy(lo_ptr.*);
        lo_ptr.* = null;
        return st_hi;
    }
    if (out_multiplicity) |mp| mp.* = r.intervals[index].multiplicity;
    return .ok;
}

pub export fn chert_real_roots_destroy(roots: ?*ChertRealRoots) void {
    const ptr = unwrap(RealRoots, roots) orelse return;
    ptr.deinit(c_alloc);
    c_alloc.destroy(ptr);
}

pub export fn chert_polynomial_rational_partial_fractions(
    num: ?*const ChertPolynomialRational,
    den: ?*const ChertPolynomialRational,
    out: ?*?*ChertPartialFractions,
) ChertStatus {
    const n = unwrapConst(PolyRat, num) orelse return .null_arg;
    const d = unwrapConst(PolyRat, den) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = chert.polynomial.rational_function.partialFractions(c_alloc, n, d) catch |err| return mapError(err);
    return boxCreate(PartialFractions, ChertPartialFractions, res, out_ptr);
}

pub export fn chert_partial_fractions_poly(
    pf: ?*const ChertPartialFractions,
    out_poly: ?*?*ChertPolynomialRational,
) ChertStatus {
    const p = unwrapConst(PartialFractions, pf) orelse return .null_arg;
    const out_ptr = out_poly orelse return .null_arg;
    const copy = p.poly.clone(c_alloc) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, copy, out_ptr);
}

pub export fn chert_partial_fractions_count(pf: ?*const ChertPartialFractions) usize {
    const p = unwrapConst(PartialFractions, pf) orelse return 0;
    return p.terms.len;
}

pub export fn chert_partial_fractions_get(
    pf: ?*const ChertPartialFractions,
    index: usize,
    out_num: ?*?*ChertPolynomialRational,
    out_base: ?*?*ChertPolynomialInteger,
    out_exp: ?*u32,
) ChertStatus {
    const p = unwrapConst(PartialFractions, pf) orelse return .null_arg;
    if (index >= p.terms.len) return .out_of_bounds;
    const num_ptr = out_num orelse return .null_arg;
    const base_ptr = out_base orelse return .null_arg;

    var num_copy = p.terms[index].num.clone(c_alloc) catch |err| return mapError(err);
    errdefer num_copy.deinit(c_alloc);
    const base_copy = p.terms[index].base.clone(c_alloc) catch |err| return mapError(err);

    const st_n = boxCreate(PolyRat, ChertPolynomialRational, num_copy, num_ptr);
    if (st_n != .ok) {
        var b_tmp = base_copy;
        b_tmp.deinit(c_alloc);
        return st_n;
    }
    const st_b = boxCreate(PolyInt, ChertPolynomialInteger, base_copy, base_ptr);
    if (st_b != .ok) {
        chert_polynomial_rational_destroy(num_ptr.*);
        num_ptr.* = null;
        return st_b;
    }
    if (out_exp) |ep| ep.* = p.terms[index].exp;
    return .ok;
}

pub export fn chert_partial_fractions_destroy(pf: ?*ChertPartialFractions) void {
    const ptr = unwrap(PartialFractions, pf) orelse return;
    ptr.deinit(c_alloc);
    c_alloc.destroy(ptr);
}

pub export fn chert_polynomial_rational_integrate(
    num: ?*const ChertPolynomialRational,
    den: ?*const ChertPolynomialRational,
    out: ?*?*ChertRationalIntegral,
) ChertStatus {
    const n = unwrapConst(PolyRat, num) orelse return .null_arg;
    const d = unwrapConst(PolyRat, den) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = chert.polynomial.rational_function.integrateRational(c_alloc, n, d) catch |err| return mapError(err);
    return boxCreate(RationalIntegral, ChertRationalIntegral, res, out_ptr);
}

pub export fn chert_rational_integral_poly(
    integ: ?*const ChertRationalIntegral,
    out_poly: ?*?*ChertPolynomialRational,
) ChertStatus {
    const r = unwrapConst(RationalIntegral, integ) orelse return .null_arg;
    const out_ptr = out_poly orelse return .null_arg;
    const copy = r.poly_part.clone(c_alloc) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, copy, out_ptr);
}

pub export fn chert_rational_integral_rat(
    integ: ?*const ChertRationalIntegral,
    out_num: ?*?*ChertPolynomialRational,
    out_den: ?*?*ChertPolynomialRational,
) ChertStatus {
    const r = unwrapConst(RationalIntegral, integ) orelse return .null_arg;
    const num_ptr = out_num orelse return .null_arg;
    const den_ptr = out_den orelse return .null_arg;
    var n_copy = r.rat_num.clone(c_alloc) catch |err| return mapError(err);
    errdefer n_copy.deinit(c_alloc);
    const d_copy = r.rat_den.clone(c_alloc) catch |err| return mapError(err);
    const st_n = boxCreate(PolyRat, ChertPolynomialRational, n_copy, num_ptr);
    if (st_n != .ok) {
        var dt = d_copy;
        dt.deinit(c_alloc);
        return st_n;
    }
    const st_d = boxCreate(PolyRat, ChertPolynomialRational, d_copy, den_ptr);
    if (st_d != .ok) {
        chert_polynomial_rational_destroy(num_ptr.*);
        num_ptr.* = null;
        return st_d;
    }
    return .ok;
}

pub export fn chert_rational_integral_log_count(integ: ?*const ChertRationalIntegral) usize {
    const r = unwrapConst(RationalIntegral, integ) orelse return 0;
    return r.log_terms.len;
}

pub export fn chert_rational_integral_log_get(
    integ: ?*const ChertRationalIntegral,
    index: usize,
    out_residue_poly: ?*?*ChertPolynomialInteger,
    out_arg_poly: ?*?*ChertMultivariatePolynomialRational,
) ChertStatus {
    const r = unwrapConst(RationalIntegral, integ) orelse return .null_arg;
    if (index >= r.log_terms.len) return .out_of_bounds;
    const res_ptr = out_residue_poly orelse return .null_arg;
    const arg_ptr = out_arg_poly orelse return .null_arg;

    var res_copy = r.log_terms[index].residue_poly.clone(c_alloc) catch |err| return mapError(err);
    errdefer res_copy.deinit(c_alloc);
    const arg_copy = r.log_terms[index].arg_poly.clone(c_alloc) catch |err| return mapError(err);

    const st_r = boxCreate(PolyInt, ChertPolynomialInteger, res_copy, res_ptr);
    if (st_r != .ok) {
        var at = arg_copy;
        at.deinit(c_alloc);
        return st_r;
    }
    const st_a = boxCreate(MPolyRat, ChertMultivariatePolynomialRational, arg_copy, arg_ptr);
    if (st_a != .ok) {
        chert_polynomial_integer_destroy(res_ptr.*);
        res_ptr.* = null;
        return st_a;
    }
    return .ok;
}

pub export fn chert_rational_integral_destroy(integ: ?*ChertRationalIntegral) void {
    const ptr = unwrap(RationalIntegral, integ) orelse return;
    ptr.deinit(c_alloc);
    c_alloc.destroy(ptr);
}

pub export fn chert_multivariate_polynomial_integer_factor(
    poly: ?*const ChertMultivariatePolynomialInteger,
    out: ?*?*ChertMultivariateFactorization,
) ChertStatus {
    const p = unwrapConst(MPolyInt, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    var fac_int = p.factor(c_alloc) catch |err| return mapError(err);
    errdefer fac_int.deinit(c_alloc);
    const content_rat = chert.Rational.initFromIntegers(c_alloc, &fac_int.content, &chert.Integer.one) catch |err| return mapError(err);
    const factors = fac_int.factors;
    fac_int.factors = &.{};
    fac_int.content.deinit(c_alloc);
    return boxCreate(MPolyRat.Factorization, ChertMultivariateFactorization, .{
        .content = content_rat,
        .factors = factors,
    }, out_ptr);
}

pub export fn chert_multivariate_factorization_content(
    fac: ?*const ChertMultivariateFactorization,
    out_content: ?*?*ChertRational,
) ChertStatus {
    const f = unwrapConst(MPolyRat.Factorization, fac) orelse return .null_arg;
    const out_ptr = out_content orelse return .null_arg;
    const copy = f.content.clone(c_alloc) catch |err| return mapError(err);
    return boxCreate(chert.Rational, ChertRational, copy, out_ptr);
}

pub export fn chert_multivariate_factorization_count(fac: ?*const ChertMultivariateFactorization) usize {
    const f = unwrapConst(MPolyRat.Factorization, fac) orelse return 0;
    return f.factors.len;
}

pub export fn chert_multivariate_factorization_get(
    fac: ?*const ChertMultivariateFactorization,
    index: usize,
    out_poly: ?*?*ChertMultivariatePolynomialInteger,
    out_exp: ?*u32,
) ChertStatus {
    const f = unwrapConst(MPolyRat.Factorization, fac) orelse return .null_arg;
    if (index >= f.factors.len) return .out_of_bounds;
    const out_ptr = out_poly orelse return .null_arg;
    const copy = f.factors[index].poly.clone(c_alloc) catch |err| return mapError(err);
    const st = boxCreate(MPolyInt, ChertMultivariatePolynomialInteger, copy, out_ptr);
    if (st != .ok) return st;
    if (out_exp) |ep| ep.* = f.factors[index].exp;
    return .ok;
}

pub export fn chert_multivariate_factorization_destroy(fac: ?*ChertMultivariateFactorization) void {
    const ptr = unwrap(MPolyRat.Factorization, fac) orelse return;
    ptr.deinit(c_alloc);
    c_alloc.destroy(ptr);
}

pub export fn chert_multivariate_polynomial_rational_from_i64(
    nvars: u32,
    order_raw: c_int,
    coeffs: ?[*]const i64,
    exps: ?[*]const u32,
    nterms: usize,
    out: ?*?*ChertMultivariatePolynomialRational,
) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const order: chert.multivariate.MonomialOrder = switch (order_raw) {
        0 => .lex,
        1 => .deglex,
        2 => .degrevlex,
        else => return .invalid_syntax,
    };
    const cs = if (nterms == 0) &[_]i64{} else (coeffs orelse return .null_arg)[0..nterms];
    const es = if (nterms == 0 or nvars == 0) &[_]u32{} else (exps orelse return .null_arg)[0 .. nterms * @as(usize, nvars)];
    var mi = MPolyInt.fromTermsI64(c_alloc, nvars, order, cs, es) catch |err| return mapError(err);
    defer mi.deinit(c_alloc);
    const mr = MPolyRat.fromIntegerMPoly(c_alloc, &mi) catch |err| return mapError(err);
    return boxCreate(MPolyRat, ChertMultivariatePolynomialRational, mr, out_ptr);
}

pub export fn chert_multivariate_polynomial_rational_from_wire(
    buf: ?[*]const u8,
    len: usize,
    out: ?*?*ChertMultivariatePolynomialRational,
) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const slice = if (len == 0) &[_]u8{} else (buf orelse return .null_arg)[0..len];
    const res = chert.wire.decodeMPolyRat(c_alloc, slice) catch |err| return mapError(err);
    return boxCreate(MPolyRat, ChertMultivariatePolynomialRational, res, out_ptr);
}

pub export fn chert_multivariate_polynomial_rational_to_wire(
    poly: ?*const ChertMultivariatePolynomialRational,
    out_buf: ?*?[*]u8,
    out_len: ?*usize,
) ChertStatus {
    const p = unwrapConst(MPolyRat, poly) orelse return .null_arg;
    const buf_ptr = out_buf orelse return .null_arg;
    const len_ptr = out_len orelse return .null_arg;
    const bytes = chert.wire.encodeMPolyRat(c_alloc, p) catch |err| return mapError(err);
    buf_ptr.* = bytes.ptr;
    len_ptr.* = bytes.len;
    return .ok;
}

pub export fn chert_multivariate_polynomial_rational_destroy(poly: ?*ChertMultivariatePolynomialRational) void {
    const ptr = unwrap(MPolyRat, poly) orelse return;
    ptr.deinit(c_alloc);
    c_alloc.destroy(ptr);
}

pub export fn chert_multivariate_polynomial_rational_len(poly: ?*const ChertMultivariatePolynomialRational) usize {
    const p = unwrapConst(MPolyRat, poly) orelse return 0;
    return p.len();
}

pub export fn chert_multivariate_polynomial_rational_groebner_basis(
    gens: ?[*]const ?*const ChertMultivariatePolynomialRational,
    ngens: usize,
    out: ?*?*ChertGroebnerBasis,
) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    if (ngens == 0) {
        return boxCreate(GroebnerBasis, ChertGroebnerBasis, .{ .polys = &.{} }, out_ptr);
    }
    const gen_ptrs = (gens orelse return .null_arg)[0..ngens];
    const tmp = c_alloc.alloc(MPolyRat, ngens) catch return .oom;
    defer c_alloc.free(tmp);
    for (gen_ptrs, 0..) |gp, i| {
        const unwrapped = unwrapConst(MPolyRat, gp) orelse return .null_arg;
        tmp[i] = unwrapped.*;
    }
    const res = chert.multivariate.groebner.groebnerBasis(c_alloc, tmp) catch |err| return mapError(err);
    return boxCreate(GroebnerBasis, ChertGroebnerBasis, res, out_ptr);
}

pub export fn chert_multivariate_polynomial_rational_normal_form(
    poly: ?*const ChertMultivariatePolynomialRational,
    basis: ?*const ChertGroebnerBasis,
    out: ?*?*ChertMultivariatePolynomialRational,
) ChertStatus {
    const p = unwrapConst(MPolyRat, poly) orelse return .null_arg;
    const b = unwrapConst(GroebnerBasis, basis) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.normalForm(c_alloc, b.polys) catch |err| return mapError(err);
    return boxCreate(MPolyRat, ChertMultivariatePolynomialRational, res, out_ptr);
}

pub export fn chert_groebner_basis_count(basis: ?*const ChertGroebnerBasis) usize {
    const b = unwrapConst(GroebnerBasis, basis) orelse return 0;
    return b.polys.len;
}

pub export fn chert_groebner_basis_get(
    basis: ?*const ChertGroebnerBasis,
    index: usize,
    out_poly: ?*?*ChertMultivariatePolynomialRational,
) ChertStatus {
    const b = unwrapConst(GroebnerBasis, basis) orelse return .null_arg;
    if (index >= b.polys.len) return .out_of_bounds;
    const out_ptr = out_poly orelse return .null_arg;
    const copy = b.polys[index].clone(c_alloc) catch |err| return mapError(err);
    return boxCreate(MPolyRat, ChertMultivariatePolynomialRational, copy, out_ptr);
}

pub export fn chert_groebner_basis_destroy(basis: ?*ChertGroebnerBasis) void {
    const ptr = unwrap(GroebnerBasis, basis) orelse return;
    ptr.deinit(c_alloc);
    c_alloc.destroy(ptr);
}

// =============================================================================
// Section 3 Complete Polynomial C ABI (PolynomialInteger & PolynomialRational)
// =============================================================================

pub export fn chert_polynomial_integer_from_integers(
    coeffs: ?[*]const ?*const ChertInteger,
    len: usize,
    out: ?*?*ChertPolynomialInteger,
) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    if (len == 0) return boxCreate(PolyInt, ChertPolynomialInteger, PolyInt.initZero(), out_ptr);
    const ptrs = (coeffs orelse return .null_arg)[0..len];
    const tmp = c_alloc.alloc(chert.Integer, len) catch return .oom;
    defer c_alloc.free(tmp);
    for (ptrs, 0..) |cp, i| {
        const v = unwrapConst(chert.Integer, cp) orelse return .null_arg;
        tmp[i] = v.*;
    }
    const p = PolyInt.fromSlice(c_alloc, tmp) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, p, out_ptr);
}

pub export fn chert_polynomial_integer_from_monomial(
    coeff: ?*const ChertInteger,
    deg: usize,
    out: ?*?*ChertPolynomialInteger,
) ChertStatus {
    const c = unwrapConst(chert.Integer, coeff) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const p = PolyInt.fromMonomial(c_alloc, c, deg) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, p, out_ptr);
}

pub export fn chert_polynomial_integer_clone(
    poly: ?*const ChertPolynomialInteger,
    out: ?*?*ChertPolynomialInteger,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const c = p.clone(c_alloc) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, c, out_ptr);
}

pub export fn chert_polynomial_integer_len(poly: ?*const ChertPolynomialInteger) usize {
    const p = unwrapConst(PolyInt, poly) orelse return 0;
    return p.coeffs.len;
}

pub export fn chert_polynomial_integer_is_zero(poly: ?*const ChertPolynomialInteger) bool {
    const p = unwrapConst(PolyInt, poly) orelse return true;
    return p.isZero();
}

pub export fn chert_polynomial_integer_is_one(poly: ?*const ChertPolynomialInteger) bool {
    const p = unwrapConst(PolyInt, poly) orelse return false;
    return p.isOne();
}

pub export fn chert_polynomial_integer_is_monic(poly: ?*const ChertPolynomialInteger) bool {
    const p = unwrapConst(PolyInt, poly) orelse return false;
    return p.isMonic();
}

pub export fn chert_polynomial_integer_eql(a: ?*const ChertPolynomialInteger, b: ?*const ChertPolynomialInteger) bool {
    const pa = unwrapConst(PolyInt, a) orelse return false;
    const pb = unwrapConst(PolyInt, b) orelse return false;
    return pa.eql(pb.*);
}

pub export fn chert_polynomial_integer_hash(poly: ?*const ChertPolynomialInteger) u64 {
    const p = unwrapConst(PolyInt, poly) orelse return 0;
    return p.hash();
}

pub export fn chert_polynomial_integer_coeff(
    poly: ?*const ChertPolynomialInteger,
    index: usize,
    out: ?*?*ChertInteger,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const c = p.coeff(index);
    const copy = c.clone(c_alloc) catch |err| return mapError(err);
    return boxCreate(chert.Integer, ChertInteger, copy, out_ptr);
}

pub export fn chert_polynomial_integer_coeff_f64(
    poly: ?*const ChertPolynomialInteger,
    index: usize,
    out: ?*f64,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    out_ptr.* = p.coeff(index).toFloat64();
    return .ok;
}

pub export fn chert_polynomial_integer_leading_coeff(
    poly: ?*const ChertPolynomialInteger,
    out: ?*?*ChertInteger,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const copy = p.leadingCoeff().clone(c_alloc) catch |err| return mapError(err);
    return boxCreate(chert.Integer, ChertInteger, copy, out_ptr);
}

pub export fn chert_polynomial_integer_content(
    poly: ?*const ChertPolynomialInteger,
    out: ?*?*ChertInteger,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const c = p.content(c_alloc) catch |err| return mapError(err);
    return boxCreate(chert.Integer, ChertInteger, c, out_ptr);
}

pub export fn chert_polynomial_integer_primitive_part(
    poly: ?*const ChertPolynomialInteger,
    out_content: ?*?*ChertInteger,
    out_prim: ?*?*ChertPolynomialInteger,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const c_ptr = out_content orelse return .null_arg;
    const p_ptr = out_prim orelse return .null_arg;
    var pp = p.primitivePart(c_alloc) catch |err| return mapError(err);
    const st_c = boxCreate(chert.Integer, ChertInteger, pp.content, c_ptr);
    if (st_c != .ok) {
        pp.prim.deinit(c_alloc);
        return st_c;
    }
    const st_p = boxCreate(PolyInt, ChertPolynomialInteger, pp.prim, p_ptr);
    if (st_p != .ok) {
        chert_integer_destroy(c_ptr.*);
        c_ptr.* = null;
        return st_p;
    }
    return .ok;
}

pub export fn chert_polynomial_integer_to_str(
    poly: ?*const ChertPolynomialInteger,
    base: i8,
    out_str: ?*?[*:0]u8,
    out_len: ?*usize,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const os = out_str orelse return .null_arg;
    const s = p.toStringAlloc(c_alloc, base) catch |err| return mapError(err);
    defer c_alloc.free(s);
    const c_str = allocCString(s) catch return .oom;
    os.* = c_str;
    if (out_len) |ol| ol.* = s.len;
    return .ok;
}

pub export fn chert_polynomial_integer_neg(a: ?*const ChertPolynomialInteger, out: ?*?*ChertPolynomialInteger) ChertStatus {
    const pa = unwrapConst(PolyInt, a) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.neg(c_alloc) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_scale(
    a: ?*const ChertPolynomialInteger,
    scalar: ?*const ChertInteger,
    out: ?*?*ChertPolynomialInteger,
) ChertStatus {
    const pa = unwrapConst(PolyInt, a) orelse return .null_arg;
    const sc = unwrapConst(chert.Integer, scalar) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.scale(c_alloc, sc) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_div_exact_scalar(
    a: ?*const ChertPolynomialInteger,
    divisor: ?*const ChertInteger,
    out: ?*?*ChertPolynomialInteger,
) ChertStatus {
    const pa = unwrapConst(PolyInt, a) orelse return .null_arg;
    const d = unwrapConst(chert.Integer, divisor) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.divExactScalar(c_alloc, d) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_mul_low(
    a: ?*const ChertPolynomialInteger,
    b: ?*const ChertPolynomialInteger,
    order: usize,
    out: ?*?*ChertPolynomialInteger,
) ChertStatus {
    const pa = unwrapConst(PolyInt, a) orelse return .null_arg;
    const pb = unwrapConst(PolyInt, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.mulLow(c_alloc, pb, order) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_shift_left(
    poly: ?*const ChertPolynomialInteger,
    k: usize,
    out: ?*?*ChertPolynomialInteger,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.shiftLeft(c_alloc, k) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_shift_right(
    poly: ?*const ChertPolynomialInteger,
    k: usize,
    out: ?*?*ChertPolynomialInteger,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.shiftRight(c_alloc, k) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_truncate(
    poly: ?*const ChertPolynomialInteger,
    n: usize,
    out: ?*?*ChertPolynomialInteger,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.truncate(c_alloc, n) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_reverse(
    poly: ?*const ChertPolynomialInteger,
    n: usize,
    out: ?*?*ChertPolynomialInteger,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.reverse(c_alloc, n) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_pow(
    poly: ?*const ChertPolynomialInteger,
    exp: u64,
    out: ?*?*ChertPolynomialInteger,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.pow(c_alloc, exp) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_pseudo_divrem(
    a: ?*const ChertPolynomialInteger,
    b: ?*const ChertPolynomialInteger,
    out_q: ?*?*ChertPolynomialInteger,
    out_r: ?*?*ChertPolynomialInteger,
) ChertStatus {
    const pa = unwrapConst(PolyInt, a) orelse return .null_arg;
    const pb = unwrapConst(PolyInt, b) orelse return .null_arg;
    const q_ptr = out_q orelse return .null_arg;
    const r_ptr = out_r orelse return .null_arg;
    var pdr = pa.pseudoDivRem(c_alloc, pb) catch |err| return mapError(err);
    const st_q = boxCreate(PolyInt, ChertPolynomialInteger, pdr.q, q_ptr);
    if (st_q != .ok) {
        pdr.r.deinit(c_alloc);
        return st_q;
    }
    const st_r = boxCreate(PolyInt, ChertPolynomialInteger, pdr.r, r_ptr);
    if (st_r != .ok) {
        chert_polynomial_integer_destroy(q_ptr.*);
        q_ptr.* = null;
        return st_r;
    }
    return .ok;
}

pub export fn chert_polynomial_integer_derivative(
    poly: ?*const ChertPolynomialInteger,
    order: usize,
    out: ?*?*ChertPolynomialInteger,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.derivativeOrder(c_alloc, order) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_compose(
    p: ?*const ChertPolynomialInteger,
    q: ?*const ChertPolynomialInteger,
    out: ?*?*ChertPolynomialInteger,
) ChertStatus {
    const pp = unwrapConst(PolyInt, p) orelse return .null_arg;
    const pq = unwrapConst(PolyInt, q) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pp.compose(c_alloc, pq) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_taylor_shift(
    poly: ?*const ChertPolynomialInteger,
    c: ?*const ChertInteger,
    out: ?*?*ChertPolynomialInteger,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const cv = unwrapConst(chert.Integer, c) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.taylorShift(c_alloc, cv) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_eval(
    poly: ?*const ChertPolynomialInteger,
    x: ?*const ChertInteger,
    out: ?*?*ChertInteger,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const xv = unwrapConst(chert.Integer, x) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.eval(c_alloc, xv) catch |err| return mapError(err);
    return boxCreate(chert.Integer, ChertInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_eval_f64(
    poly: ?*const ChertPolynomialInteger,
    x: f64,
    out: ?*f64,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    out_ptr.* = p.evalDouble(x);
    return .ok;
}

pub export fn chert_polynomial_integer_lcm(
    a: ?*const ChertPolynomialInteger,
    b: ?*const ChertPolynomialInteger,
    out: ?*?*ChertPolynomialInteger,
) ChertStatus {
    const pa = unwrapConst(PolyInt, a) orelse return .null_arg;
    const pb = unwrapConst(PolyInt, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.lcm(c_alloc, pb) catch |err| return mapError(err);
    return boxCreate(PolyInt, ChertPolynomialInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_discriminant(
    poly: ?*const ChertPolynomialInteger,
    out: ?*?*ChertInteger,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.discriminant(c_alloc) catch |err| return mapError(err);
    return boxCreate(chert.Integer, ChertInteger, res, out_ptr);
}

pub export fn chert_polynomial_integer_is_squarefree(
    poly: ?*const ChertPolynomialInteger,
    out_is_sqf: ?*bool,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const out_ptr = out_is_sqf orelse return .null_arg;
    out_ptr.* = p.isSquareFree(c_alloc) catch |err| return mapError(err);
    return .ok;
}

pub export fn chert_polynomial_integer_squarefree(
    poly: ?*const ChertPolynomialInteger,
    out: ?*?*ChertPolynomialFactorization,
) ChertStatus {
    const p = unwrapConst(PolyInt, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    var sqf = p.squareFree(c_alloc) catch |err| return mapError(err);
    errdefer sqf.deinit(c_alloc);
    const content_rat = chert.Rational.initFromIntegers(c_alloc, &sqf.content, &chert.Integer.one) catch |err| return mapError(err);
    const factors = sqf.factors;
    sqf.factors = &.{};
    sqf.content.deinit(c_alloc);
    return boxCreate(PolyRat.Factorization, ChertPolynomialFactorization, .{
        .content = content_rat,
        .factors = factors,
    }, out_ptr);
}

// ---- PolynomialRational complete C ABI ----

pub export fn chert_polynomial_rational_from_rationals(
    coeffs: ?[*]const ?*const ChertRational,
    len: usize,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    if (len == 0) return boxCreate(PolyRat, ChertPolynomialRational, PolyRat.initZero(), out_ptr);
    const ptrs = (coeffs orelse return .null_arg)[0..len];
    const tmp = c_alloc.alloc(chert.Rational, len) catch return .oom;
    defer c_alloc.free(tmp);
    for (ptrs, 0..) |cp, i| {
        const v = unwrapConst(chert.Rational, cp) orelse return .null_arg;
        tmp[i] = v.*;
    }
    const p = PolyRat.fromRationalSlice(c_alloc, tmp) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, p, out_ptr);
}

pub export fn chert_polynomial_rational_from_intpoly_den(
    num: ?*const ChertPolynomialInteger,
    den: ?*const ChertInteger,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const pn = unwrapConst(PolyInt, num) orelse return .null_arg;
    const pd = unwrapConst(chert.Integer, den) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    if (pd.isZero()) return .div_by_zero;
    var pr = PolyRat.fromIntegerPoly(c_alloc, pn) catch |err| return mapError(err);
    defer pr.deinit(c_alloc);
    var scale_r = chert.Rational.initFromIntegers(c_alloc, &chert.Integer.one, pd) catch |err| return mapError(err);
    defer scale_r.deinit(c_alloc);
    const res = pr.scale(c_alloc, &scale_r) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_clone(
    poly: ?*const ChertPolynomialRational,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const c = p.clone(c_alloc) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, c, out_ptr);
}

pub export fn chert_polynomial_rational_len(poly: ?*const ChertPolynomialRational) usize {
    const p = unwrapConst(PolyRat, poly) orelse return 0;
    return p.num.coeffs.len;
}

pub export fn chert_polynomial_rational_is_zero(poly: ?*const ChertPolynomialRational) bool {
    const p = unwrapConst(PolyRat, poly) orelse return true;
    return p.isZero();
}

pub export fn chert_polynomial_rational_is_one(poly: ?*const ChertPolynomialRational) bool {
    const p = unwrapConst(PolyRat, poly) orelse return false;
    return p.isOne();
}

pub export fn chert_polynomial_rational_is_monic(poly: ?*const ChertPolynomialRational) bool {
    const p = unwrapConst(PolyRat, poly) orelse return false;
    return p.isMonic();
}

pub export fn chert_polynomial_rational_eql(a: ?*const ChertPolynomialRational, b: ?*const ChertPolynomialRational) bool {
    const pa = unwrapConst(PolyRat, a) orelse return false;
    const pb = unwrapConst(PolyRat, b) orelse return false;
    return pa.eql(pb.*);
}

pub export fn chert_polynomial_rational_hash(poly: ?*const ChertPolynomialRational) u64 {
    const p = unwrapConst(PolyRat, poly) orelse return 0;
    return p.hash();
}

pub export fn chert_polynomial_rational_coeff(
    poly: ?*const ChertPolynomialRational,
    index: usize,
    out: ?*?*ChertRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const c = p.coeff(c_alloc, index) catch |err| return mapError(err);
    return boxCreate(chert.Rational, ChertRational, c, out_ptr);
}

pub export fn chert_polynomial_rational_coeff_f64(
    poly: ?*const ChertPolynomialRational,
    index: usize,
    out: ?*f64,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    var c = p.coeff(c_alloc, index) catch |err| return mapError(err);
    defer c.deinit(c_alloc);
    out_ptr.* = c.toFloat64(c_alloc) catch |err| return mapError(err);
    return .ok;
}

pub export fn chert_polynomial_rational_leading_coeff(
    poly: ?*const ChertPolynomialRational,
    out: ?*?*ChertRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const c = p.leadingCoeff(c_alloc) catch |err| return mapError(err);
    return boxCreate(chert.Rational, ChertRational, c, out_ptr);
}

pub export fn chert_polynomial_rational_make_monic(
    poly: ?*const ChertPolynomialRational,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.makeMonic(c_alloc) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_to_str(
    poly: ?*const ChertPolynomialRational,
    base: i8,
    out_str: ?*?[*:0]u8,
    out_len: ?*usize,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const os = out_str orelse return .null_arg;
    const s = p.toStringAlloc(c_alloc, base) catch |err| return mapError(err);
    defer c_alloc.free(s);
    const c_str = allocCString(s) catch return .oom;
    os.* = c_str;
    if (out_len) |ol| ol.* = s.len;
    return .ok;
}

pub export fn chert_polynomial_rational_neg(a: ?*const ChertPolynomialRational, out: ?*?*ChertPolynomialRational) ChertStatus {
    const pa = unwrapConst(PolyRat, a) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.neg(c_alloc) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_scale(
    a: ?*const ChertPolynomialRational,
    scalar: ?*const ChertRational,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const pa = unwrapConst(PolyRat, a) orelse return .null_arg;
    const sc = unwrapConst(chert.Rational, scalar) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.scale(c_alloc, sc) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_mul_low(
    a: ?*const ChertPolynomialRational,
    b: ?*const ChertPolynomialRational,
    order: usize,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const pa = unwrapConst(PolyRat, a) orelse return .null_arg;
    const pb = unwrapConst(PolyRat, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.mulLow(c_alloc, pb, order) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_shift_left(
    poly: ?*const ChertPolynomialRational,
    k: usize,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.shiftLeft(c_alloc, k) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_shift_right(
    poly: ?*const ChertPolynomialRational,
    k: usize,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.shiftRight(c_alloc, k) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_truncate(
    poly: ?*const ChertPolynomialRational,
    n: usize,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.truncate(c_alloc, n) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_reverse(
    poly: ?*const ChertPolynomialRational,
    n: usize,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.reverse(c_alloc, n) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_pow(
    poly: ?*const ChertPolynomialRational,
    exp: u64,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.pow(c_alloc, exp) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_div_exact(
    a: ?*const ChertPolynomialRational,
    b: ?*const ChertPolynomialRational,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const pa = unwrapConst(PolyRat, a) orelse return .null_arg;
    const pb = unwrapConst(PolyRat, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.divExact(c_alloc, pb) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_lcm(
    a: ?*const ChertPolynomialRational,
    b: ?*const ChertPolynomialRational,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const pa = unwrapConst(PolyRat, a) orelse return .null_arg;
    const pb = unwrapConst(PolyRat, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.lcm(c_alloc, pb) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_gcd_ext(
    a: ?*const ChertPolynomialRational,
    b: ?*const ChertPolynomialRational,
    out_g: ?*?*ChertPolynomialRational,
    out_s: ?*?*ChertPolynomialRational,
    out_t: ?*?*ChertPolynomialRational,
) ChertStatus {
    const pa = unwrapConst(PolyRat, a) orelse return .null_arg;
    const pb = unwrapConst(PolyRat, b) orelse return .null_arg;
    const g_ptr = out_g orelse return .null_arg;
    const s_ptr = out_s orelse return .null_arg;
    const t_ptr = out_t orelse return .null_arg;
    var xg = pa.gcdExt(c_alloc, pb) catch |err| return mapError(err);
    const st_g = boxCreate(PolyRat, ChertPolynomialRational, xg.g, g_ptr);
    if (st_g != .ok) {
        xg.s.deinit(c_alloc);
        xg.t.deinit(c_alloc);
        return st_g;
    }
    const st_s = boxCreate(PolyRat, ChertPolynomialRational, xg.s, s_ptr);
    if (st_s != .ok) {
        chert_polynomial_rational_destroy(g_ptr.*);
        g_ptr.* = null;
        xg.t.deinit(c_alloc);
        return st_s;
    }
    const st_t = boxCreate(PolyRat, ChertPolynomialRational, xg.t, t_ptr);
    if (st_t != .ok) {
        chert_polynomial_rational_destroy(g_ptr.*);
        chert_polynomial_rational_destroy(s_ptr.*);
        g_ptr.* = null;
        s_ptr.* = null;
        return st_t;
    }
    return .ok;
}

pub export fn chert_polynomial_rational_resultant(
    a: ?*const ChertPolynomialRational,
    b: ?*const ChertPolynomialRational,
    out: ?*?*ChertRational,
) ChertStatus {
    const pa = unwrapConst(PolyRat, a) orelse return .null_arg;
    const pb = unwrapConst(PolyRat, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.resultant(c_alloc, pb) catch |err| return mapError(err);
    return boxCreate(chert.Rational, ChertRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_derivative_order(
    poly: ?*const ChertPolynomialRational,
    order: usize,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.derivativeOrder(c_alloc, order) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_compose(
    p: ?*const ChertPolynomialRational,
    q: ?*const ChertPolynomialRational,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const pp = unwrapConst(PolyRat, p) orelse return .null_arg;
    const pq = unwrapConst(PolyRat, q) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pp.compose(c_alloc, pq) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_taylor_shift(
    poly: ?*const ChertPolynomialRational,
    c: ?*const ChertRational,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const cv = unwrapConst(chert.Rational, c) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.taylorShift(c_alloc, cv) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_eval(
    poly: ?*const ChertPolynomialRational,
    x: ?*const ChertRational,
    out: ?*?*ChertRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const xv = unwrapConst(chert.Rational, x) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.eval(c_alloc, xv) catch |err| return mapError(err);
    return boxCreate(chert.Rational, ChertRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_eval_f64(
    poly: ?*const ChertPolynomialRational,
    x: f64,
    out: ?*f64,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    out_ptr.* = p.evalDouble(c_alloc, x) catch |err| return mapError(err);
    return .ok;
}

pub export fn chert_polynomial_rational_is_squarefree(
    poly: ?*const ChertPolynomialRational,
    out_is_sqf: ?*bool,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out_is_sqf orelse return .null_arg;
    out_ptr.* = p.isSquareFree(c_alloc) catch |err| return mapError(err);
    return .ok;
}

pub export fn chert_polynomial_rational_squarefree(
    poly: ?*const ChertPolynomialRational,
    out: ?*?*ChertPolynomialFactorization,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const sqf = p.squareFree(c_alloc) catch |err| return mapError(err);
    return boxCreate(PolyRat.Factorization, ChertPolynomialFactorization, sqf, out_ptr);
}

pub export fn chert_polynomial_rational_div_series(
    a: ?*const ChertPolynomialRational,
    b: ?*const ChertPolynomialRational,
    order: usize,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const pa = unwrapConst(PolyRat, a) orelse return .null_arg;
    const pb = unwrapConst(PolyRat, b) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pa.divSeries(c_alloc, pb, order) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_sqrt_series(
    poly: ?*const ChertPolynomialRational,
    order: usize,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.sqrtSeries(c_alloc, order) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_pow_series_q(
    poly: ?*const ChertPolynomialRational,
    num_exp: i64,
    den_exp: u64,
    order: usize,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.powSeriesQ(c_alloc, num_exp, den_exp, order) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_tan_series(
    poly: ?*const ChertPolynomialRational,
    order: usize,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.tanSeries(c_alloc, order) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_asin_series(
    poly: ?*const ChertPolynomialRational,
    order: usize,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.asinSeries(c_alloc, order) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_atan_series(
    poly: ?*const ChertPolynomialRational,
    order: usize,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.atanSeries(c_alloc, order) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_sinh_series(
    poly: ?*const ChertPolynomialRational,
    order: usize,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.sinhSeries(c_alloc, order) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_cosh_series(
    poly: ?*const ChertPolynomialRational,
    order: usize,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.coshSeries(c_alloc, order) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_tanh_series(
    poly: ?*const ChertPolynomialRational,
    order: usize,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const p = unwrapConst(PolyRat, poly) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = p.tanhSeries(c_alloc, order) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_compose_series(
    p: ?*const ChertPolynomialRational,
    q: ?*const ChertPolynomialRational,
    order: usize,
    out: ?*?*ChertPolynomialRational,
) ChertStatus {
    const pp = unwrapConst(PolyRat, p) orelse return .null_arg;
    const pq = unwrapConst(PolyRat, q) orelse return .null_arg;
    const out_ptr = out orelse return .null_arg;
    const res = pp.composeSeries(c_alloc, pq, order) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_chebyshev_t(n: usize, out: ?*?*ChertPolynomialRational) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const res = PolyRat.chebyshevT(c_alloc, n) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_chebyshev_u(n: usize, out: ?*?*ChertPolynomialRational) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const res = PolyRat.chebyshevU(c_alloc, n) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}

pub export fn chert_polynomial_rational_hermite_h(n: usize, out: ?*?*ChertPolynomialRational) ChertStatus {
    const out_ptr = out orelse return .null_arg;
    const res = PolyRat.hermiteH(c_alloc, n) catch |err| return mapError(err);
    return boxCreate(PolyRat, ChertPolynomialRational, res, out_ptr);
}
