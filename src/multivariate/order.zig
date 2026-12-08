// SPDX-License-Identifier: MIT OR Apache-2.0
//! Monomial orderings and auto-widening packed exponent storage for `chert.multivariate`.

const std = @import("std");
const Allocator = std.mem.Allocator;

/// Monomial term ordering (`lex`, `deglex`, `degrevlex`).
pub const MonomialOrder = enum(u8) {
    lex = 0,
    deglex = 1,
    degrevlex = 2,
};

/// Bytes per variable exponent in packed exponent arrays (`1`, `2`, `4`, or `8`).
pub const ExpWidth = enum(u8) {
    bits8 = 1,
    bits16 = 2,
    bits32 = 4,
    bits64 = 8,

    pub inline fn byteSize(self: ExpWidth) usize {
        return @intFromEnum(self);
    }

    pub inline fn maxVal(self: ExpWidth) u64 {
        return switch (self) {
            .bits8 => std.math.maxInt(u8),
            .bits16 => std.math.maxInt(u16),
            .bits32 => std.math.maxInt(u32),
            .bits64 => std.math.maxInt(u64),
        };
    }

    pub inline fn forMaxExp(max_exp: u64) ExpWidth {
        if (max_exp <= std.math.maxInt(u8)) return .bits8;
        if (max_exp <= std.math.maxInt(u16)) return .bits16;
        if (max_exp <= std.math.maxInt(u32)) return .bits32;
        return .bits64;
    }

    pub inline fn max(a: ExpWidth, b: ExpWidth) ExpWidth {
        return if (@intFromEnum(a) >= @intFromEnum(b)) a else b;
    }
};

/// Read exponent `var_idx` of term `term_idx` from packed byte buffer `buf`.
pub inline fn readExp(buf: []const u8, width: ExpWidth, nvars: usize, term_idx: usize, var_idx: usize) u64 {
    const stride = nvars * width.byteSize();
    const off = term_idx * stride + var_idx * width.byteSize();
    return switch (width) {
        .bits8 => buf[off],
        .bits16 => std.mem.readInt(u16, buf[off..][0..2], .little),
        .bits32 => std.mem.readInt(u32, buf[off..][0..4], .little),
        .bits64 => std.mem.readInt(u64, buf[off..][0..8], .little),
    };
}

/// Write exponent `var_idx` of term `term_idx` into packed byte buffer `buf`.
pub inline fn writeExp(buf: []u8, width: ExpWidth, nvars: usize, term_idx: usize, var_idx: usize, val: u64) void {
    const stride = nvars * width.byteSize();
    const off = term_idx * stride + var_idx * width.byteSize();
    switch (width) {
        .bits8 => buf[off] = @intCast(val),
        .bits16 => std.mem.writeInt(u16, buf[off..][0..2], @intCast(val), .little),
        .bits32 => std.mem.writeInt(u32, buf[off..][0..4], @intCast(val), .little),
        .bits64 => std.mem.writeInt(u64, buf[off..][0..8], val, .little),
    }
}

/// Compare two unpacked `u64` exponent slices according to `order`.
pub fn compareU64(a: []const u64, b: []const u64, order: MonomialOrder) std.math.Order {
    std.debug.assert(a.len == b.len);
    const n = a.len;
    switch (order) {
        .lex => {
            for (0..n) |i| {
                if (a[i] != b[i]) return std.math.order(a[i], b[i]);
            }
            return .eq;
        },
        .deglex => {
            var da: u128 = 0;
            var db: u128 = 0;
            for (0..n) |i| {
                da += a[i];
                db += b[i];
            }
            if (da != db) return std.math.order(da, db);
            for (0..n) |i| {
                if (a[i] != b[i]) return std.math.order(a[i], b[i]);
            }
            return .eq;
        },
        .degrevlex => {
            var da: u128 = 0;
            var db: u128 = 0;
            for (0..n) |i| {
                da += a[i];
                db += b[i];
            }
            if (da != db) return std.math.order(da, db);
            var i = n;
            while (i > 0) {
                i -= 1;
                if (a[i] != b[i]) {
                    // Smaller exponent in last differing variable is GREATER in degrevlex.
                    return std.math.order(b[i], a[i]);
                }
            }
            return .eq;
        },
    }
}

/// Compare two packed monomials (potentially of different `ExpWidth`) under `order`.
pub fn comparePacked(
    buf_a: []const u8,
    width_a: ExpWidth,
    idx_a: usize,
    buf_b: []const u8,
    width_b: ExpWidth,
    idx_b: usize,
    nvars: usize,
    order: MonomialOrder,
) std.math.Order {
    switch (order) {
        .lex => {
            for (0..nvars) |i| {
                const ea = readExp(buf_a, width_a, nvars, idx_a, i);
                const eb = readExp(buf_b, width_b, nvars, idx_b, i);
                if (ea != eb) return std.math.order(ea, eb);
            }
            return .eq;
        },
        .deglex => {
            var da: u128 = 0;
            var db: u128 = 0;
            for (0..nvars) |i| {
                da += readExp(buf_a, width_a, nvars, idx_a, i);
                db += readExp(buf_b, width_b, nvars, idx_b, i);
            }
            if (da != db) return std.math.order(da, db);
            for (0..nvars) |i| {
                const ea = readExp(buf_a, width_a, nvars, idx_a, i);
                const eb = readExp(buf_b, width_b, nvars, idx_b, i);
                if (ea != eb) return std.math.order(ea, eb);
            }
            return .eq;
        },
        .degrevlex => {
            var da: u128 = 0;
            var db: u128 = 0;
            for (0..nvars) |i| {
                da += readExp(buf_a, width_a, nvars, idx_a, i);
                db += readExp(buf_b, width_b, nvars, idx_b, i);
            }
            if (da != db) return std.math.order(da, db);
            var i = nvars;
            while (i > 0) {
                i -= 1;
                const ea = readExp(buf_a, width_a, nvars, idx_a, i);
                const eb = readExp(buf_b, width_b, nvars, idx_b, i);
                if (ea != eb) return std.math.order(eb, ea);
            }
            return .eq;
        },
    }
}

/// Allocate and repack exponent buffer to `new_width`.
pub fn repackExps(
    alloc: Allocator,
    src: []const u8,
    src_width: ExpWidth,
    dst_width: ExpWidth,
    nvars: usize,
    nterms: usize,
) Allocator.Error![]u8 {
    const out_bytes = nterms * nvars * dst_width.byteSize();
    if (out_bytes == 0) return &.{};
    if (src_width == dst_width) return alloc.dupe(u8, src[0..out_bytes]);
    const dst = try alloc.alloc(u8, out_bytes);
    for (0..nterms) |t| {
        for (0..nvars) |v| {
            const val = readExp(src, src_width, nvars, t, v);
            writeExp(dst, dst_width, nvars, t, v, val);
        }
    }
    return dst;
}
