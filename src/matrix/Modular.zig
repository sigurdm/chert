// SPDX-License-Identifier: MIT OR Apache-2.0
//! Exact dense matrices over `Z / mZ` and prime fields `GF(p)` (`chert.matrix.Modular`).

const std = @import("std");
const Allocator = std.mem.Allocator;
const Modulus = @import("../Modulus.zig").Modulus;
const PolyMod = @import("../polynomial/Modular.zig").Modular;

/// Row-major dense matrix over `Z / mZ` (`chert.matrix.Modular`).
pub const Modular = struct {
    mod: Modulus,
    rows: usize,
    cols: usize,
    data: []u64 = &.{},

    pub const Error = Allocator.Error || error{
        ModulusMismatch,
        DimensionMismatch,
        NotSquare,
        SingularMatrix,
        NotInvertible,
        OutOfBounds,
    };

    pub const RrefResult = struct {
        matrix: Modular,
        pivots: []usize,
        rank: usize,

        pub fn deinit(self: *RrefResult, alloc: Allocator) void {
            self.matrix.deinit(alloc);
            if (self.pivots.len > 0) alloc.free(self.pivots);
            self.pivots = &.{};
            self.rank = 0;
        }
    };

    // -------------------------------------------------------------------------
    // Lifecycle & constructors
    // -------------------------------------------------------------------------

    pub fn initZero(alloc: Allocator, mod: Modulus, rows: usize, cols: usize) Allocator.Error!Modular {
        const total = std.math.mul(usize, rows, cols) catch return error.OutOfMemory;
        if (total == 0) return .{ .mod = mod, .rows = rows, .cols = cols, .data = &.{} };
        const buf = try alloc.alloc(u64, total);
        @memset(buf, 0);
        return .{ .mod = mod, .rows = rows, .cols = cols, .data = buf };
    }

    pub fn initIdentity(alloc: Allocator, mod: Modulus, n: usize) Allocator.Error!Modular {
        var m = try initZero(alloc, mod, n, n);
        const one = mod.reduceU64(1);
        for (0..n) |i| m.data[i * n + i] = one;
        return m;
    }

    pub fn fromSlice(alloc: Allocator, mod: Modulus, rows: usize, cols: usize, entries: []const u64) Error!Modular {
        const total = std.math.mul(usize, rows, cols) catch return error.OutOfMemory;
        if (entries.len != total) return error.DimensionMismatch;
        if (total == 0) return .{ .mod = mod, .rows = rows, .cols = cols, .data = &.{} };
        const buf = try alloc.alloc(u64, total);
        for (entries, 0..) |v, i| buf[i] = mod.reduceU64(v);
        return .{ .mod = mod, .rows = rows, .cols = cols, .data = buf };
    }

    pub fn deinit(self: *Modular, alloc: Allocator) void {
        if (self.data.len > 0) alloc.free(self.data);
        self.data = &.{};
        self.rows = 0;
        self.cols = 0;
    }

    pub fn clone(self: *const Modular, alloc: Allocator) Allocator.Error!Modular {
        if (self.data.len == 0) return .{ .mod = self.mod, .rows = self.rows, .cols = self.cols, .data = &.{} };
        return .{
            .mod = self.mod,
            .rows = self.rows,
            .cols = self.cols,
            .data = try alloc.dupe(u64, self.data),
        };
    }

    pub inline fn getUnchecked(self: *const Modular, r: usize, c: usize) u64 {
        return self.data[r * self.cols + c];
    }

    pub inline fn setUnchecked(self: *Modular, r: usize, c: usize, val: u64) void {
        self.data[r * self.cols + c] = self.mod.reduceU64(val);
    }

    pub fn get(self: *const Modular, r: usize, c: usize) error{OutOfBounds}!u64 {
        if (r >= self.rows or c >= self.cols) return error.OutOfBounds;
        return self.data[r * self.cols + c];
    }

    pub fn set(self: *Modular, r: usize, c: usize, val: u64) error{OutOfBounds}!void {
        if (r >= self.rows or c >= self.cols) return error.OutOfBounds;
        self.data[r * self.cols + c] = self.mod.reduceU64(val);
    }

    pub fn eql(self: *const Modular, other: *const Modular) bool {
        return self.mod.m == other.mod.m and
            self.rows == other.rows and
            self.cols == other.cols and
            std.mem.eql(u64, self.data, other.data);
    }

    // -------------------------------------------------------------------------
    // Basic matrix operations
    // -------------------------------------------------------------------------

    pub fn transpose(self: *const Modular, alloc: Allocator) Allocator.Error!Modular {
        var out = try initZero(alloc, self.mod, self.cols, self.rows);
        for (0..self.rows) |r| {
            for (0..self.cols) |c| {
                out.data[c * self.rows + r] = self.data[r * self.cols + c];
            }
        }
        return out;
    }

    pub fn neg(self: *const Modular, alloc: Allocator) Allocator.Error!Modular {
        const out = try self.clone(alloc);
        for (out.data) |*v| v.* = self.mod.neg(v.*);
        return out;
    }

    pub fn scale(self: *const Modular, alloc: Allocator, s_raw: u64) Allocator.Error!Modular {
        const s = self.mod.reduceU64(s_raw);
        const out = try self.clone(alloc);
        for (out.data) |*v| v.* = self.mod.mul(v.*, s);
        return out;
    }

    pub fn add(self: *const Modular, alloc: Allocator, other: *const Modular) Error!Modular {
        if (self.mod.m != other.mod.m) return error.ModulusMismatch;
        if (self.rows != other.rows or self.cols != other.cols) return error.DimensionMismatch;
        var out = try initZero(alloc, self.mod, self.rows, self.cols);
        for (0..self.data.len) |i| out.data[i] = self.mod.add(self.data[i], other.data[i]);
        return out;
    }

    pub fn sub(self: *const Modular, alloc: Allocator, other: *const Modular) Error!Modular {
        if (self.mod.m != other.mod.m) return error.ModulusMismatch;
        if (self.rows != other.rows or self.cols != other.cols) return error.DimensionMismatch;
        var out = try initZero(alloc, self.mod, self.rows, self.cols);
        for (0..self.data.len) |i| out.data[i] = self.mod.sub(self.data[i], other.data[i]);
        return out;
    }

    pub fn mul(self: *const Modular, alloc: Allocator, other: *const Modular) Error!Modular {
        if (self.mod.m != other.mod.m) return error.ModulusMismatch;
        if (self.cols != other.rows) return error.DimensionMismatch;
        var out = try initZero(alloc, self.mod, self.rows, other.cols);
        for (0..self.rows) |i| {
            for (0..self.cols) |k| {
                const aik = self.data[i * self.cols + k];
                if (aik == 0) continue;
                const row_out = out.data[i * other.cols .. (i + 1) * other.cols];
                const row_b = other.data[k * other.cols .. (k + 1) * other.cols];
                for (0..other.cols) |j| {
                    row_out[j] = self.mod.addMul(row_out[j], aik, row_b[j]);
                }
            }
        }
        return out;
    }

    // -------------------------------------------------------------------------
    // Gaussian elimination: RREF, rank, det, nullspace, inv, charPoly
    // -------------------------------------------------------------------------

    pub fn rref(self: *const Modular, alloc: Allocator) Error!RrefResult {
        var mat = try self.clone(alloc);
        errdefer mat.deinit(alloc);
        var pivots: std.ArrayList(usize) = .empty;
        errdefer pivots.deinit(alloc);

        var piv_row: usize = 0;
        for (0..self.cols) |col| {
            if (piv_row >= self.rows) break;
            var found: ?usize = null;
            for (piv_row..self.rows) |r| {
                if (mat.data[r * self.cols + col] != 0) {
                    found = r;
                    break;
                }
            }
            const r_idx = found orelse continue;
            if (r_idx != piv_row) {
                for (0..self.cols) |j| {
                    std.mem.swap(u64, &mat.data[piv_row * self.cols + j], &mat.data[r_idx * self.cols + j]);
                }
            }
            const piv_val = mat.data[piv_row * self.cols + col];
            const piv_inv = try self.mod.inv(piv_val);
            if (piv_inv != 1) {
                for (col..self.cols) |j| {
                    mat.data[piv_row * self.cols + j] = self.mod.mul(mat.data[piv_row * self.cols + j], piv_inv);
                }
            }
            for (0..self.rows) |i| {
                if (i == piv_row) continue;
                const factor = mat.data[i * self.cols + col];
                if (factor == 0) continue;
                mat.data[i * self.cols + col] = 0;
                for (col + 1..self.cols) |j| {
                    const sub_v = self.mod.mul(factor, mat.data[piv_row * self.cols + j]);
                    mat.data[i * self.cols + j] = self.mod.sub(mat.data[i * self.cols + j], sub_v);
                }
            }
            try pivots.append(alloc, col);
            piv_row += 1;
        }

        const piv_slice = try pivots.toOwnedSlice(alloc);
        return .{
            .matrix = mat,
            .pivots = piv_slice,
            .rank = piv_row,
        };
    }

    pub fn rank(self: *const Modular, alloc: Allocator) Error!usize {
        var res = try self.rref(alloc);
        defer res.deinit(alloc);
        return res.rank;
    }

    pub fn det(self: *const Modular, alloc: Allocator) Error!u64 {
        if (self.rows != self.cols) return error.NotSquare;
        const n = self.rows;
        if (n == 0) return self.mod.reduceU64(1);
        if (self.mod.m == 1) return 0;

        var mat = try self.clone(alloc);
        defer mat.deinit(alloc);

        var d: u64 = 1;
        for (0..n) |k| {
            var found: ?usize = null;
            for (k..n) |r| {
                if (mat.data[r * n + k] != 0) {
                    found = r;
                    break;
                }
            }
            const p = found orelse return 0;
            if (p != k) {
                for (k..n) |j| {
                    std.mem.swap(u64, &mat.data[k * n + j], &mat.data[p * n + j]);
                }
                d = self.mod.neg(d);
            }
            const piv = mat.data[k * n + k];
            d = self.mod.mul(d, piv);
            const piv_inv = try self.mod.inv(piv);
            for (k + 1..n) |i| {
                const aik = mat.data[i * n + k];
                if (aik == 0) continue;
                const factor = self.mod.mul(aik, piv_inv);
                for (k + 1..n) |j| {
                    const sub_v = self.mod.mul(factor, mat.data[k * n + j]);
                    mat.data[i * n + j] = self.mod.sub(mat.data[i * n + j], sub_v);
                }
            }
        }
        return d;
    }

    pub fn inv(self: *const Modular, alloc: Allocator) Error!Modular {
        if (self.rows != self.cols) return error.NotSquare;
        const n = self.rows;
        if (n == 0) return initZero(alloc, self.mod, 0, 0);

        var aug = try initZero(alloc, self.mod, n, 2 * n);
        defer aug.deinit(alloc);
        const one = self.mod.reduceU64(1);
        for (0..n) |i| {
            @memcpy(aug.data[i * 2 * n .. i * 2 * n + n], self.data[i * n .. (i + 1) * n]);
            aug.data[i * 2 * n + n + i] = one;
        }
        var rr = try aug.rref(alloc);
        defer rr.deinit(alloc);
        if (rr.rank < n or rr.pivots[n - 1] >= n) return error.SingularMatrix;

        var out = try initZero(alloc, self.mod, n, n);
        for (0..n) |i| {
            @memcpy(out.data[i * n .. (i + 1) * n], rr.matrix.data[i * 2 * n + n .. (i + 1) * 2 * n]);
        }
        return out;
    }

    /// Canonical RREF nullspace basis (`cols x (cols - rank)` matrix whose columns span `ker(self)`).
    pub fn nullspace(self: *const Modular, alloc: Allocator) Error!Modular {
        var rr = try self.rref(alloc);
        defer rr.deinit(alloc);
        const nullity = self.cols - rr.rank;
        var basis = try initZero(alloc, self.mod, self.cols, nullity);
        if (nullity == 0) return basis;

        const is_piv = try alloc.alloc(bool, self.cols);
        defer alloc.free(is_piv);
        @memset(is_piv, false);
        for (rr.pivots) |p| is_piv[p] = true;

        const one = self.mod.reduceU64(1);
        var free_col_idx: usize = 0;
        for (0..self.cols) |c| {
            if (is_piv[c]) continue;
            basis.data[c * nullity + free_col_idx] = one;
            for (rr.pivots, 0..) |p, r| {
                const v = rr.matrix.data[r * self.cols + c];
                basis.data[p * nullity + free_col_idx] = self.mod.neg(v);
            }
            free_col_idx += 1;
        }
        return basis;
    }

    /// Characteristic polynomial `det(x * I - self)` via division-free Berkowitz algorithm.
    pub fn charPoly(self: *const Modular, alloc: Allocator) Error!PolyMod {
        if (self.rows != self.cols) return error.NotSquare;
        const n = self.rows;
        if (n == 0) return PolyMod.fromU64(alloc, self.mod, 1);

        // `p` stores polynomial coefficients high-degree-first: p[0] = c_k = 1, ..., p[k] = c_0.
        var p = try alloc.alloc(u64, n + 1);
        defer alloc.free(p);
        var next_p = try alloc.alloc(u64, n + 1);
        defer alloc.free(next_p);
        const toeplitz = try alloc.alloc(u64, n + 1);
        defer alloc.free(toeplitz);

        // Scratch vectors for computing R * M^k * C (size <= n).
        var v_cur = try alloc.alloc(u64, n);
        defer alloc.free(v_cur);
        var v_next = try alloc.alloc(u64, n);
        defer alloc.free(v_next);

        const one = self.mod.reduceU64(1);
        p[0] = one;
        p[1] = self.mod.neg(self.data[(n - 1) * n + (n - 1)]);
        var cur_deg: usize = 1;

        var step: usize = n - 1;
        while (step > 0) {
            step -= 1;
            // Leading submatrix starts at index `step`, size m = n - step = cur_deg + 1.
            // R = A[step, step+1..n], C = A[step+1..n, step], M = A[step+1..n, step+1..n] (size cur_deg).
            const m = cur_deg + 1;
            toeplitz[0] = one;
            toeplitz[1] = self.mod.neg(self.data[step * n + step]);

            // v_cur = C (length cur_deg)
            for (0..cur_deg) |i| {
                v_cur[i] = self.data[(step + 1 + i) * n + step];
            }

            for (2..m + 1) |k| {
                // dot = R * v_cur
                var dot: u64 = 0;
                for (0..cur_deg) |j| {
                    dot = self.mod.addMul(dot, self.data[step * n + (step + 1 + j)], v_cur[j]);
                }
                toeplitz[k] = self.mod.neg(dot);

                if (k < m) {
                    // v_next = M * v_cur
                    for (0..cur_deg) |i| {
                        var s: u64 = 0;
                        for (0..cur_deg) |j| {
                            s = self.mod.addMul(s, self.data[(step + 1 + i) * n + (step + 1 + j)], v_cur[j]);
                        }
                        v_next[i] = s;
                    }
                    @memcpy(v_cur[0..cur_deg], v_next[0..cur_deg]);
                }
            }

            // next_p[0..m+1] = Toeplitz(m+1 x cur_deg+1) * p[0..cur_deg+1]
            for (0..m + 1) |i| {
                var acc: u64 = 0;
                const j_max = @min(i, cur_deg);
                for (0..j_max + 1) |j| {
                    acc = self.mod.addMul(acc, toeplitz[i - j], p[j]);
                }
                next_p[i] = acc;
            }
            @memcpy(p[0 .. m + 1], next_p[0 .. m + 1]);
            cur_deg = m;
        }

        // Reverse `p[0..n+1]` (high-to-low) into little-endian `PolyMod` coeffs.
        const out_coeffs = try alloc.alloc(u64, n + 1);
        defer alloc.free(out_coeffs);
        for (0..n + 1) |i| {
            out_coeffs[i] = p[n - i];
        }
        return PolyMod.fromSlice(alloc, self.mod, out_coeffs);
    }
};
