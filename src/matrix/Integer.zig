// SPDX-License-Identifier: MIT OR Apache-2.0
//! Exact dense matrices over `Z` (`chert.matrix.Integer`).
//!
//! ## Algorithms
//! - Determinant & RREF: fraction-free Bareiss elimination (exact integer division at every step).
//! - Characteristic polynomial: division-free Berkowitz algorithm (`det(x*I - A)`).

const std = @import("std");
const Allocator = std.mem.Allocator;
const IntegerCoeff = @import("../Integer.zig").Integer;
const Modulus = @import("../Modulus.zig").Modulus;
const primes = @import("../primes.zig");
const MatMod = @import("Modular.zig").Modular;
const PolyInt = @import("../polynomial/Integer.zig").Integer;

/// Row-major dense matrix over `Z` (`chert.matrix.Integer`).
pub const Integer = struct {
    rows: usize,
    cols: usize,
    data: []IntegerCoeff = &.{},

    pub const Error = Allocator.Error || error{
        DimensionMismatch,
        NotSquare,
        DivisionByZero,
        NonExactDivision,
        OutOfBounds,
    };

    /// Fraction-free RREF result: `num / den` is the exact reduced row echelon form over `Q`,
    /// with `den > 0` and `gcd(content(num), den) == 1`.
    pub const RrefResult = struct {
        num: Integer,
        den: IntegerCoeff,
        pivots: []usize,
        rank: usize,

        pub fn deinit(self: *RrefResult, alloc: Allocator) void {
            self.num.deinit(alloc);
            self.den.deinit(alloc);
            if (self.pivots.len > 0) alloc.free(self.pivots);
            self.pivots = &.{};
            self.rank = 0;
        }
    };

    // -------------------------------------------------------------------------
    // Lifecycle & constructors
    // -------------------------------------------------------------------------

    pub fn initZero(alloc: Allocator, rows: usize, cols: usize) Allocator.Error!Integer {
        const total = std.math.mul(usize, rows, cols) catch return error.OutOfMemory;
        if (total == 0) return .{ .rows = rows, .cols = cols, .data = &.{} };
        const buf = try alloc.alloc(IntegerCoeff, total);
        @memset(buf, .zero);
        return .{ .rows = rows, .cols = cols, .data = buf };
    }

    pub fn initIdentity(alloc: Allocator, n: usize) Allocator.Error!Integer {
        var m = try initZero(alloc, n, n);
        for (0..n) |i| m.data[i * n + i] = .one;
        return m;
    }

    pub fn fromI64Slice(alloc: Allocator, rows: usize, cols: usize, entries: []const i64) Error!Integer {
        const total = std.math.mul(usize, rows, cols) catch return error.OutOfMemory;
        if (entries.len != total) return error.DimensionMismatch;
        var m = try initZero(alloc, rows, cols);
        errdefer m.deinit(alloc);
        for (entries, 0..) |v, i| m.data[i] = try IntegerCoeff.initI64(alloc, v);
        return m;
    }

    pub fn fromSlice(alloc: Allocator, rows: usize, cols: usize, entries: []const IntegerCoeff) Error!Integer {
        const total = std.math.mul(usize, rows, cols) catch return error.OutOfMemory;
        if (entries.len != total) return error.DimensionMismatch;
        var m = try initZero(alloc, rows, cols);
        errdefer m.deinit(alloc);
        for (entries, 0..) |*v, i| m.data[i] = try v.clone(alloc);
        return m;
    }

    pub fn deinit(self: *Integer, alloc: Allocator) void {
        for (self.data) |*v| v.deinit(alloc);
        if (self.data.len > 0) alloc.free(self.data);
        self.data = &.{};
        self.rows = 0;
        self.cols = 0;
    }

    pub fn clone(self: *const Integer, alloc: Allocator) Allocator.Error!Integer {
        var m = try initZero(alloc, self.rows, self.cols);
        errdefer m.deinit(alloc);
        for (self.data, 0..) |*v, i| m.data[i] = try v.clone(alloc);
        return m;
    }

    pub fn get(self: *const Integer, r: usize, c: usize) error{OutOfBounds}!*const IntegerCoeff {
        if (r >= self.rows or c >= self.cols) return error.OutOfBounds;
        return &self.data[r * self.cols + c];
    }

    pub fn set(self: *Integer, alloc: Allocator, r: usize, c: usize, val: *const IntegerCoeff) (Allocator.Error || error{OutOfBounds})!void {
        if (r >= self.rows or c >= self.cols) return error.OutOfBounds;
        try self.data[r * self.cols + c].set(alloc, val);
    }

    pub fn isZero(self: *const Integer) bool {
        for (self.data) |v| {
            if (!v.isZero()) return false;
        }
        return true;
    }

    pub fn eql(self: *const Integer, other: *const Integer) bool {
        if (self.rows != other.rows or self.cols != other.cols) return false;
        for (self.data, other.data) |a, b| {
            if (!a.eql(&b)) return false;
        }
        return true;
    }

    // -------------------------------------------------------------------------
    // Basic operations
    // -------------------------------------------------------------------------

    pub fn content(self: *const Integer, alloc: Allocator) Allocator.Error!IntegerCoeff {
        var g = IntegerCoeff.zero;
        errdefer g.deinit(alloc);
        for (self.data) |*v| {
            if (v.isZero()) continue;
            try g.gcd(alloc, &g, v);
            if (g.isOne()) break;
        }
        return g;
    }

    pub fn transpose(self: *const Integer, alloc: Allocator) Allocator.Error!Integer {
        var out = try initZero(alloc, self.cols, self.rows);
        errdefer out.deinit(alloc);
        for (0..self.rows) |r| {
            for (0..self.cols) |c| {
                out.data[c * self.rows + r] = try self.data[r * self.cols + c].clone(alloc);
            }
        }
        return out;
    }

    pub fn neg(self: *const Integer, alloc: Allocator) Allocator.Error!Integer {
        var out = try initZero(alloc, self.rows, self.cols);
        errdefer out.deinit(alloc);
        for (self.data, 0..) |*v, i| try out.data[i].neg(alloc, v);
        return out;
    }

    pub fn scale(self: *const Integer, alloc: Allocator, scalar: *const IntegerCoeff) Allocator.Error!Integer {
        var out = try initZero(alloc, self.rows, self.cols);
        if (scalar.isZero()) return out;
        errdefer out.deinit(alloc);
        for (self.data, 0..) |*v, i| try out.data[i].mul(alloc, v, scalar);
        return out;
    }

    pub fn divExactScalar(self: *const Integer, alloc: Allocator, d: *const IntegerCoeff) Error!Integer {
        if (d.isZero()) return error.DivisionByZero;
        var out = try initZero(alloc, self.rows, self.cols);
        errdefer out.deinit(alloc);
        for (self.data, 0..) |*v, i| try out.data[i].divExactChecked(alloc, v, d);
        return out;
    }

    pub fn add(self: *const Integer, alloc: Allocator, other: *const Integer) Error!Integer {
        if (self.rows != other.rows or self.cols != other.cols) return error.DimensionMismatch;
        var out = try initZero(alloc, self.rows, self.cols);
        errdefer out.deinit(alloc);
        for (0..self.data.len) |i| try out.data[i].add(alloc, &self.data[i], &other.data[i]);
        return out;
    }

    pub fn sub(self: *const Integer, alloc: Allocator, other: *const Integer) Error!Integer {
        if (self.rows != other.rows or self.cols != other.cols) return error.DimensionMismatch;
        var out = try initZero(alloc, self.rows, self.cols);
        errdefer out.deinit(alloc);
        for (0..self.data.len) |i| try out.data[i].sub(alloc, &self.data[i], &other.data[i]);
        return out;
    }

    pub fn mul(self: *const Integer, alloc: Allocator, other: *const Integer) Error!Integer {
        if (self.cols != other.rows) return error.DimensionMismatch;
        var out = try initZero(alloc, self.rows, other.cols);
        errdefer out.deinit(alloc);
        for (0..self.rows) |i| {
            for (0..self.cols) |k| {
                const aik = &self.data[i * self.cols + k];
                if (aik.isZero()) continue;
                for (0..other.cols) |j| {
                    const bkj = &other.data[k * other.cols + j];
                    if (bkj.isZero()) continue;
                    try out.data[i * other.cols + j].addMul(alloc, aik, bkj);
                }
            }
        }
        return out;
    }

    // -------------------------------------------------------------------------
    // Fraction-free Bareiss Elimination: det, rref, rank, nullspace
    // -------------------------------------------------------------------------

    /// Modular CRT determinant for `n >= 10`: computes `det(A mod p_k)` over 62-bit primes
    /// in pure `u64` arithmetic until `prod(p_k) > 2 * HadamardBound(A)`.
    fn detModularCrt(self: *const Integer, alloc: Allocator) Allocator.Error!IntegerCoeff {
        const n = self.rows;
        // Compute tight Hadamard bound: |det(A)| <= sqrt(prod_i sum_j A[i,j]^2).
        var sum_row_sq_bits: usize = 0;
        var sq = IntegerCoeff.zero;
        defer sq.deinit(alloc);
        var row_sum = IntegerCoeff.zero;
        defer row_sum.deinit(alloc);

        for (0..n) |i| {
            try row_sum.setI64(alloc, 0);
            for (0..n) |j| {
                const aij = &self.data[i * n + j];
                if (aij.isZero()) continue;
                try sq.mul(alloc, aij, aij);
                try row_sum.add(alloc, &row_sum, &sq);
            }
            if (row_sum.isZero()) return .zero;
            sum_row_sq_bits += row_sum.bitLen();
        }
        // prod(p_k) must strictly exceed 2 * |det(A)| < 2^((sum_row_sq_bits + 1) / 2 + 2).
        const needed_bits: usize = (sum_row_sq_bits + 1) / 2 + 3;

        var m_acc = IntegerCoeff.one;
        defer m_acc.deinit(alloc);
        var det_acc = IntegerCoeff.zero;
        errdefer det_acc.deinit(alloc);

        var mat_p = try MatMod.initZero(alloc, Modulus.init(2) catch unreachable, n, n);
        defer mat_p.deinit(alloc);

        var p_val: u64 = primes.prevPrimeU64((@as(u64, 1) << 62) - 1).?;
        var t_int = IntegerCoeff.zero;
        defer t_int.deinit(alloc);

        while (m_acc.bitLen() <= needed_bits) {
            const mod = Modulus.init(p_val) catch unreachable;
            mat_p.mod = mod;
            for (0..n * n) |idx| {
                mat_p.data[idx] = mod.fromInteger(&self.data[idx]);
            }
            const d_p = mat_p.det(alloc) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                else => unreachable,
            };

            if (m_acc.isOne()) {
                try det_acc.setU64(alloc, d_p);
                try m_acc.setU64(alloc, p_val);
            } else {
                // Garner CRT step: det_acc + k * m_acc == d_p (mod p_val)
                const det_mod_p = mod.fromInteger(&det_acc);
                const m_mod_p = mod.fromInteger(&m_acc);
                const inv_m = mod.inv(m_mod_p) catch unreachable;
                const k_p = mod.mul(mod.sub(d_p, det_mod_p), inv_m);
                if (k_p != 0) {
                    try t_int.setU64(alloc, k_p);
                    try det_acc.addMul(alloc, &m_acc, &t_int);
                }
                try t_int.setU64(alloc, p_val);
                try m_acc.mul(alloc, &m_acc, &t_int);
            }
            p_val = primes.prevPrimeU64(p_val - 1).?;
        }

        // Symmetric reduction into (-m_acc/2, m_acc/2].
        var half_m = IntegerCoeff.zero;
        defer half_m.deinit(alloc);
        try half_m.shiftRightFloor(alloc, &m_acc, 1);
        if (det_acc.order(&half_m) == .gt) {
            try det_acc.sub(alloc, &det_acc, &m_acc);
        }
        return det_acc;
    }

    /// Exact determinant via Bareiss elimination (`n < 10`) or modular CRT (`n >= 10`).
    pub fn det(self: *const Integer, alloc: Allocator) Error!IntegerCoeff {
        if (self.rows != self.cols) return error.NotSquare;
        const n = self.rows;
        if (n == 0) return .one;
        if (n >= 10) return self.detModularCrt(alloc);

        var mat = try self.clone(alloc);
        defer mat.deinit(alloc);

        var prev_piv = IntegerCoeff.one;
        defer prev_piv.deinit(alloc);
        var neg_sign = false;
        var tmp = IntegerCoeff.zero;
        defer tmp.deinit(alloc);

        for (0..n) |k| {
            var found: ?usize = null;
            for (k..n) |r| {
                if (!mat.data[r * n + k].isZero()) {
                    found = r;
                    break;
                }
            }
            const p = found orelse return .zero;
            if (p != k) {
                for (k..n) |j| IntegerCoeff.swap(&mat.data[k * n + j], &mat.data[p * n + j]);
                neg_sign = !neg_sign;
            }
            const piv = &mat.data[k * n + k];
            for (k + 1..n) |i| {
                const mik = &mat.data[i * n + k];
                for (k + 1..n) |j| {
                    try tmp.mul(alloc, piv, &mat.data[i * n + j]);
                    try tmp.subMul(alloc, mik, &mat.data[k * n + j]);
                    mat.data[i * n + j].divExact(alloc, &tmp, &prev_piv) catch |err| switch (err) {
                        error.OutOfMemory => return error.OutOfMemory,
                        error.DivisionByZero => unreachable,
                    };
                }
                mat.data[i * n + k].deinit(alloc);
                mat.data[i * n + k] = .zero;
            }
            try prev_piv.set(alloc, piv);
        }

        var d = try mat.data[(n - 1) * n + (n - 1)].clone(alloc);
        errdefer d.deinit(alloc);
        if (neg_sign) try d.negate(alloc);
        return d;
    }

    /// Fraction-free Bareiss full Gauss-Jordan RREF (`num / den` is exact RREF over `Q`).
    pub fn rref(self: *const Integer, alloc: Allocator) Allocator.Error!RrefResult {
        var mat = try self.clone(alloc);
        errdefer mat.deinit(alloc);
        var pivots: std.ArrayList(usize) = .empty;
        errdefer pivots.deinit(alloc);

        var prev_piv = IntegerCoeff.one;
        defer prev_piv.deinit(alloc);
        var tmp = IntegerCoeff.zero;
        defer tmp.deinit(alloc);
        var piv = IntegerCoeff.zero;
        defer piv.deinit(alloc);
        var mik = IntegerCoeff.zero;
        defer mik.deinit(alloc);

        var piv_row: usize = 0;
        for (0..self.cols) |col| {
            if (piv_row >= self.rows) break;
            var found: ?usize = null;
            for (piv_row..self.rows) |r| {
                if (!mat.data[r * self.cols + col].isZero()) {
                    found = r;
                    break;
                }
            }
            const r_idx = found orelse continue;
            if (r_idx != piv_row) {
                for (0..self.cols) |j| {
                    IntegerCoeff.swap(&mat.data[piv_row * self.cols + j], &mat.data[r_idx * self.cols + j]);
                }
            }
            try piv.set(alloc, &mat.data[piv_row * self.cols + col]);

            for (0..self.rows) |i| {
                if (i == piv_row) continue;
                try mik.set(alloc, &mat.data[i * self.cols + col]);
                for (0..self.cols) |j| {
                    if (j == col) continue;
                    try tmp.mul(alloc, &piv, &mat.data[i * self.cols + j]);
                    if (!mik.isZero()) {
                        try tmp.subMul(alloc, &mik, &mat.data[piv_row * self.cols + j]);
                    }
                    mat.data[i * self.cols + j].divExact(alloc, &tmp, &prev_piv) catch |err| switch (err) {
                        error.OutOfMemory => return error.OutOfMemory,
                        error.DivisionByZero => unreachable,
                    };
                }
                mat.data[i * self.cols + col].deinit(alloc);
                mat.data[i * self.cols + col] = .zero;
            }
            try prev_piv.set(alloc, &piv);
            try pivots.append(alloc, col);
            piv_row += 1;
        }

        var den = try prev_piv.clone(alloc);
        errdefer den.deinit(alloc);
        if (den.isNegative()) {
            try den.negate(alloc);
            for (mat.data) |*v| try v.negate(alloc);
        }

        // Canonicalize shared denominator with matrix content.
        if (piv_row == 0) {
            den.deinit(alloc);
            den = .one;
        } else if (!den.isOne()) {
            var c = try mat.content(alloc);
            defer c.deinit(alloc);
            var g = IntegerCoeff.zero;
            defer g.deinit(alloc);
            try g.gcd(alloc, &c, &den);
            if (!g.isOne()) {
                for (mat.data) |*v| {
                    v.divExact(alloc, v, &g) catch unreachable;
                }
                den.divExact(alloc, &den, &g) catch unreachable;
            }
        }

        const piv_slice = try pivots.toOwnedSlice(alloc);
        return .{
            .num = mat,
            .den = den,
            .pivots = piv_slice,
            .rank = piv_row,
        };
    }

    pub fn rank(self: *const Integer, alloc: Allocator) Allocator.Error!usize {
        var rr = try self.rref(alloc);
        defer rr.deinit(alloc);
        return rr.rank;
    }

    /// Primitive integer nullspace basis (`cols x (cols - rank)` matrix whose columns span `ker(self)`).
    pub fn nullspace(self: *const Integer, alloc: Allocator) Allocator.Error!Integer {
        var rr = try self.rref(alloc);
        defer rr.deinit(alloc);
        const nullity = self.cols - rr.rank;
        var basis = try initZero(alloc, self.cols, nullity);
        if (nullity == 0) return basis;
        errdefer basis.deinit(alloc);

        const is_piv = try alloc.alloc(bool, self.cols);
        defer alloc.free(is_piv);
        @memset(is_piv, false);
        for (rr.pivots) |p| is_piv[p] = true;

        var free_idx: usize = 0;
        var col_gcd = IntegerCoeff.zero;
        defer col_gcd.deinit(alloc);

        for (0..self.cols) |c| {
            if (is_piv[c]) continue;
            try basis.data[c * nullity + free_idx].set(alloc, &rr.den);
            try col_gcd.set(alloc, &rr.den);
            for (rr.pivots, 0..) |p, r| {
                const entry = &rr.num.data[r * self.cols + c];
                if (!entry.isZero()) {
                    try basis.data[p * nullity + free_idx].neg(alloc, entry);
                    try col_gcd.gcd(alloc, &col_gcd, entry);
                }
            }
            if (!col_gcd.isOne()) {
                for (0..self.cols) |row| {
                    const cell = &basis.data[row * nullity + free_idx];
                    if (!cell.isZero()) cell.divExact(alloc, cell, &col_gcd) catch unreachable;
                }
            }
            free_idx += 1;
        }
        return basis;
    }

    /// Exact characteristic polynomial `det(x * I - self)` via division-free Berkowitz algorithm.
    pub fn charPoly(self: *const Integer, alloc: Allocator) Error!PolyInt {
        if (self.rows != self.cols) return error.NotSquare;
        const n = self.rows;
        if (n == 0) return PolyInt.fromI64(alloc, 1);

        const p = try alloc.alloc(IntegerCoeff, n + 1);
        @memset(p, .zero);
        defer {
            for (p) |*v| v.deinit(alloc);
            alloc.free(p);
        }
        const next_p = try alloc.alloc(IntegerCoeff, n + 1);
        @memset(next_p, .zero);
        defer {
            for (next_p) |*v| v.deinit(alloc);
            alloc.free(next_p);
        }
        const toeplitz = try alloc.alloc(IntegerCoeff, n + 1);
        @memset(toeplitz, .zero);
        defer {
            for (toeplitz) |*v| v.deinit(alloc);
            alloc.free(toeplitz);
        }
        const v_cur = try alloc.alloc(IntegerCoeff, n);
        @memset(v_cur, .zero);
        defer {
            for (v_cur) |*v| v.deinit(alloc);
            alloc.free(v_cur);
        }
        const v_next = try alloc.alloc(IntegerCoeff, n);
        @memset(v_next, .zero);
        defer {
            for (v_next) |*v| v.deinit(alloc);
            alloc.free(v_next);
        }

        p[0] = .one;
        try p[1].neg(alloc, &self.data[(n - 1) * n + (n - 1)]);
        var cur_deg: usize = 1;

        var step: usize = n - 1;
        while (step > 0) {
            step -= 1;
            const m = cur_deg + 1;
            try toeplitz[0].set(alloc, &IntegerCoeff.one);
            try toeplitz[1].neg(alloc, &self.data[step * n + step]);

            for (0..cur_deg) |i| {
                try v_cur[i].set(alloc, &self.data[(step + 1 + i) * n + step]);
            }

            var dot = IntegerCoeff.zero;
            defer dot.deinit(alloc);

            for (2..m + 1) |k| {
                dot.deinit(alloc);
                dot = .zero;
                for (0..cur_deg) |j| {
                    try dot.addMul(alloc, &self.data[step * n + (step + 1 + j)], &v_cur[j]);
                }
                try toeplitz[k].neg(alloc, &dot);

                if (k < m) {
                    for (0..cur_deg) |i| {
                        v_next[i].deinit(alloc);
                        v_next[i] = .zero;
                        for (0..cur_deg) |j| {
                            try v_next[i].addMul(alloc, &self.data[(step + 1 + i) * n + (step + 1 + j)], &v_cur[j]);
                        }
                    }
                    for (0..cur_deg) |i| try v_cur[i].set(alloc, &v_next[i]);
                }
            }

            for (0..m + 1) |i| {
                next_p[i].deinit(alloc);
                next_p[i] = .zero;
                const j_max = @min(i, cur_deg);
                for (0..j_max + 1) |j| {
                    try next_p[i].addMul(alloc, &toeplitz[i - j], &p[j]);
                }
            }
            for (0..m + 1) |i| try p[i].set(alloc, &next_p[i]);
            cur_deg = m;
        }

        const out_coeffs = try alloc.alloc(IntegerCoeff, n + 1);
        @memset(out_coeffs, .zero);
        defer {
            for (out_coeffs) |*v| v.deinit(alloc);
            alloc.free(out_coeffs);
        }
        for (0..n + 1) |i| out_coeffs[i] = try p[n - i].clone(alloc);
        return PolyInt.fromSlice(alloc, out_coeffs);
    }
};
