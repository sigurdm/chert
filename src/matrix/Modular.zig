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

    /// Delayed-`u128` dot product helper: `sum_{s=0}^{len-1} a[s] * b[s] mod mod`.
    inline fn dotMod(mod: Modulus, a: []const u64, b: []const u64, chunk: usize) u64 {
        const len = a.len;
        if (len == 0) return 0;
        var s: usize = 0;
        if (chunk >= len) {
            var acc0: u128 = 0;
            var acc1: u128 = 0;
            var acc2: u128 = 0;
            var acc3: u128 = 0;
            while (s + 4 <= len) : (s += 4) {
                acc0 += @as(u128, a[s]) * @as(u128, b[s]);
                acc1 += @as(u128, a[s + 1]) * @as(u128, b[s + 1]);
                acc2 += @as(u128, a[s + 2]) * @as(u128, b[s + 2]);
                acc3 += @as(u128, a[s + 3]) * @as(u128, b[s + 3]);
            }
            var sum: u128 = acc0 + acc1 + acc2 + acc3;
            while (s < len) : (s += 1) {
                sum += @as(u128, a[s]) * @as(u128, b[s]);
            }
            return mod.reduceU128(sum);
        }
        var total: u64 = 0;
        while (s < len) {
            const end = @min(s + chunk, len);
            var acc: u128 = total;
            while (s < end) : (s += 1) {
                acc += @as(u128, a[s]) * @as(u128, b[s]);
            }
            total = mod.reduceU128(acc);
        }
        return total;
    }

    inline fn maxDotChunk(m: u64) usize {
        if (m <= 1) return 1024;
        const m1: u128 = m - 1;
        const max_prod = m1 * m1;
        // Leave headroom of `m - 1` for an added `total` or initial value.
        const lim = (std.math.maxInt(u128) - m1) / max_prod;
        return @intCast(@min(lim, @as(u128, 4096)));
    }

    pub fn mul(self: *const Modular, alloc: Allocator, other: *const Modular) Error!Modular {
        if (self.mod.m != other.mod.m) return error.ModulusMismatch;
        if (self.cols != other.rows) return error.DimensionMismatch;
        var out = try initZero(alloc, self.mod, self.rows, other.cols);
        errdefer out.deinit(alloc);
        if (self.rows == 0 or self.cols == 0 or other.cols == 0 or self.mod.m == 1) return out;

        const k_len = self.cols;
        const n_cols = other.cols;
        const chunk = maxDotChunk(self.mod.m);

        // Transpose `other` so both inner-product vectors are contiguous in memory.
        const bt = try alloc.alloc(u64, n_cols * k_len);
        defer alloc.free(bt);
        for (0..k_len) |k| {
            const row_b = other.data[k * n_cols .. (k + 1) * n_cols];
            for (0..n_cols) |j| {
                bt[j * k_len + k] = row_b[j];
            }
        }

        for (0..self.rows) |i| {
            const row_a = self.data[i * k_len .. (i + 1) * k_len];
            const row_out = out.data[i * n_cols .. (i + 1) * n_cols];
            for (0..n_cols) |j| {
                const col_b = bt[j * k_len .. (j + 1) * k_len];
                row_out[j] = dotMod(self.mod, row_a, col_b, chunk);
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

        const ncols = self.cols;
        var piv_row: usize = 0;
        for (0..ncols) |col| {
            if (piv_row >= self.rows) break;
            var found: ?usize = null;
            for (piv_row..self.rows) |r| {
                if (mat.data[r * ncols + col] != 0) {
                    found = r;
                    break;
                }
            }
            const r_idx = found orelse continue;
            if (r_idx != piv_row) {
                const row_a = mat.data[piv_row * ncols + col .. (piv_row + 1) * ncols];
                const row_b = mat.data[r_idx * ncols + col .. (r_idx + 1) * ncols];
                for (0..row_a.len) |j| std.mem.swap(u64, &row_a[j], &row_b[j]);
            }
            const piv_slice = mat.data[piv_row * ncols .. (piv_row + 1) * ncols];
            const piv_val = piv_slice[col];
            const piv_inv = try self.mod.inv(piv_val);
            if (piv_inv != 1) {
                const piv_inv_p = self.mod.initPrecon(piv_inv);
                piv_slice[col] = 1;
                for (col + 1..ncols) |j| {
                    piv_slice[j] = self.mod.mulPrecon(piv_slice[j], piv_inv_p);
                }
            }
            for (0..self.rows) |i| {
                if (i == piv_row) continue;
                const row_i = mat.data[i * ncols .. (i + 1) * ncols];
                const factor = row_i[col];
                if (factor == 0) continue;
                row_i[col] = 0;
                const factor_p = self.mod.initPrecon(factor);
                for (col + 1..ncols) |j| {
                    const sub_v = self.mod.mulPrecon(piv_slice[j], factor_p);
                    row_i[j] = self.mod.sub(row_i[j], sub_v);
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

    /// Determinant via Crout LU decomposition with delayed-`u128` dot products (`O(n^2)` reductions
    /// instead of `O(n^3)`), partial pivoting, and Shoup preconditioned scaling.
    pub fn det(self: *const Modular, alloc: Allocator) Error!u64 {
        if (self.rows != self.cols) return error.NotSquare;
        const n = self.rows;
        if (n == 0) return self.mod.reduceU64(1);
        if (self.mod.m == 1) return 0;
        if (n == 1) return self.data[0];

        // Small n < 12: Shoup-preconditioned Gaussian elimination (zero extra U_col buffer).
        if (n < 12) {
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
                    for (k..n) |j| std.mem.swap(u64, &mat.data[k * n + j], &mat.data[p * n + j]);
                    d = self.mod.neg(d);
                }
                const piv = mat.data[k * n + k];
                d = self.mod.mul(d, piv);
                const piv_inv = try self.mod.inv(piv);
                const row_k = mat.data[k * n .. (k + 1) * n];
                for (k + 1..n) |i| {
                    const row_i = mat.data[i * n .. (i + 1) * n];
                    const aik = row_i[k];
                    if (aik == 0) continue;
                    const factor_p = self.mod.initPrecon(self.mod.mul(aik, piv_inv));
                    for (k + 1..n) |j| {
                        row_i[j] = self.mod.sub(row_i[j], self.mod.mulPrecon(row_k[j], factor_p));
                    }
                }
            }
            return d;
        }

        // Crout LU with row-major `A` (stores L in lower triangle, original A in upper) and
        // column-major `u_col` (stores U[0..k, j] contiguously for fast u128 dot products).
        const a_buf = try alloc.dupe(u64, self.data);
        defer alloc.free(a_buf);
        const u_col = try alloc.alloc(u64, n * n);
        defer alloc.free(u_col);
        const col_k = try alloc.alloc(u64, n);
        defer alloc.free(col_k);

        const chunk = maxDotChunk(self.mod.m);
        var d: u64 = 1;

        for (0..n) |k| {
            const uk = u_col[k * n .. k * n + k];
            var found: ?usize = null;
            for (k..n) |i| {
                const dot = dotMod(self.mod, a_buf[i * n .. i * n + k], uk, chunk);
                const val = self.mod.sub(a_buf[i * n + k], dot);
                col_k[i] = val;
                if (found == null and val != 0) found = i;
            }
            const p = found orelse return 0;
            if (p != k) {
                // Swap entire row `k` and row `p` in `a_buf` (both L[*, 0..k] and untouched A[*, k+1..n]).
                const rk = a_buf[k * n .. (k + 1) * n];
                const rp = a_buf[p * n .. (p + 1) * n];
                for (0..n) |j| std.mem.swap(u64, &rk[j], &rp[j]);
                std.mem.swap(u64, &col_k[k], &col_k[p]);
                d = self.mod.neg(d);
            }

            const piv = col_k[k];
            d = self.mod.mul(d, piv);
            if (k + 1 == n) break;

            const piv_inv = try self.mod.inv(piv);
            const piv_inv_p = self.mod.initPrecon(piv_inv);
            for (k + 1..n) |i| {
                a_buf[i * n + k] = self.mod.mulPrecon(col_k[i], piv_inv_p);
            }

            const lk = a_buf[k * n .. k * n + k];
            const ak = a_buf[k * n .. (k + 1) * n];
            for (k + 1..n) |j| {
                const uj = u_col[j * n .. j * n + k];
                const dot = dotMod(self.mod, lk, uj, chunk);
                u_col[j * n + k] = self.mod.sub(ak[j], dot);
            }
        }
        return d;
    }

    /// Matrix inverse over `Z / mZ` via Crout LU + delayed-`u128` triangular solves.
    pub fn inv(self: *const Modular, alloc: Allocator) Error!Modular {
        if (self.rows != self.cols) return error.NotSquare;
        const n = self.rows;
        if (n == 0) return initZero(alloc, self.mod, 0, 0);
        if (self.mod.m == 1) return initZero(alloc, self.mod, n, n);

        // Crout LU with row permutation tracking: P * A = L * U.
        const lu = try alloc.dupe(u64, self.data);
        defer alloc.free(lu);
        const u_col = try alloc.alloc(u64, n * n);
        defer alloc.free(u_col);
        const col_k = try alloc.alloc(u64, n);
        defer alloc.free(col_k);
        const perm = try alloc.alloc(usize, n);
        defer alloc.free(perm);
        for (0..n) |i| perm[i] = i;

        const u_inv_diag = try alloc.alloc(u64, n);
        defer alloc.free(u_inv_diag);

        const chunk = maxDotChunk(self.mod.m);

        for (0..n) |k| {
            const uk = u_col[k * n .. k * n + k];
            var found: ?usize = null;
            for (k..n) |i| {
                const dot = dotMod(self.mod, lu[i * n .. i * n + k], uk, chunk);
                const val = self.mod.sub(lu[i * n + k], dot);
                col_k[i] = val;
                if (found == null and val != 0) found = i;
            }
            const p = found orelse return error.SingularMatrix;
            if (p != k) {
                const rk = lu[k * n .. (k + 1) * n];
                const rp = lu[p * n .. (p + 1) * n];
                for (0..n) |j| std.mem.swap(u64, &rk[j], &rp[j]);
                std.mem.swap(u64, &col_k[k], &col_k[p]);
                std.mem.swap(usize, &perm[k], &perm[p]);
            }

            const piv = col_k[k];
            const piv_inv = self.mod.inv(piv) catch |err| switch (err) {
                error.NotInvertible => return error.NotInvertible,
                else => unreachable,
            };
            u_inv_diag[k] = piv_inv;
            u_col[k * n + k] = piv;

            if (k + 1 < n) {
                const piv_inv_p = self.mod.initPrecon(piv_inv);
                for (k + 1..n) |i| {
                    lu[i * n + k] = self.mod.mulPrecon(col_k[i], piv_inv_p);
                }
                const lk = lu[k * n .. k * n + k];
                const ak = lu[k * n .. (k + 1) * n];
                for (k + 1..n) |j| {
                    const uj = u_col[j * n .. j * n + k];
                    const dot = dotMod(self.mod, lk, uj, chunk);
                    u_col[j * n + k] = self.mod.sub(ak[j], dot);
                }
            }
        }

        // Store U row-major for sequential backward substitution.
        const u_row = try alloc.alloc(u64, n * n);
        defer alloc.free(u_row);
        for (0..n) |i| {
            for (i..n) |j| u_row[i * n + j] = u_col[j * n + i];
        }

        var out = try initZero(alloc, self.mod, n, n);
        errdefer out.deinit(alloc);
        const y_col = try alloc.alloc(u64, n);
        defer alloc.free(y_col);
        const x_col = try alloc.alloc(u64, n);
        defer alloc.free(x_col);

        // Solve L * U * x_c = P * e_c for each column c = 0..n-1.
        // Note (P * e_c)[r] == 1 iff perm[r] == c, so find r0 with perm[r0] == c.
        const inv_perm = try alloc.alloc(usize, n);
        defer alloc.free(inv_perm);
        for (0..n) |r| inv_perm[perm[r]] = r;

        for (0..n) |c| {
            const r0 = inv_perm[c];
            @memset(y_col[0..r0], 0);
            y_col[r0] = 1;
            for (r0 + 1..n) |i| {
                const dot = dotMod(self.mod, lu[i * n + r0 .. i * n + i], y_col[r0..i], chunk);
                y_col[i] = self.mod.neg(dot);
            }
            var i: usize = n;
            while (i > 0) {
                i -= 1;
                const dot = dotMod(self.mod, u_row[i * n + i + 1 .. (i + 1) * n], x_col[i + 1 .. n], chunk);
                const rhs = self.mod.sub(y_col[i], dot);
                x_col[i] = self.mod.mul(rhs, u_inv_diag[i]);
            }
            for (0..n) |r| out.data[r * n + c] = x_col[r];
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

    /// Try `O(n^3)` upper-Hessenberg similarity reduction + Hessenberg recurrence for `det(x*I - self)`.
    /// Returns `null` if a non-unit pivot is encountered over a composite modulus (caller falls back to Berkowitz).
    fn tryCharPolyHessenberg(self: *const Modular, alloc: Allocator) Allocator.Error!?PolyMod {
        const n = self.rows;
        const h = try alloc.dupe(u64, self.data);
        defer alloc.free(h);

        // Reduce `h` in-place to upper Hessenberg form via similarity transforms.
        for (0..n -| 2) |m| {
            // Find pivot `i in m+1..n` with `h[i, m] != 0`.
            var piv_opt: ?usize = null;
            for (m + 1..n) |i| {
                if (h[i * n + m] != 0) {
                    piv_opt = i;
                    break;
                }
            }
            const piv = piv_opt orelse continue;
            const piv_val = h[piv * n + m];
            const piv_inv = self.mod.inv(piv_val) catch return null;

            if (piv != m + 1) {
                // Swap rows `m+1` and `piv` (columns `m..n`).
                for (m..n) |j| std.mem.swap(u64, &h[(m + 1) * n + j], &h[piv * n + j]);
                // Swap columns `m+1` and `piv` (all rows `0..n`) to preserve similarity!
                for (0..n) |r| std.mem.swap(u64, &h[r * n + (m + 1)], &h[r * n + piv]);
            }

            const row_p = h[(m + 1) * n .. (m + 2) * n];
            for (m + 2..n) |i| {
                const him = h[i * n + m];
                if (him == 0) continue;
                const u = self.mod.mul(him, piv_inv);
                const u_p = self.mod.initPrecon(u);
                h[i * n + m] = 0;
                // Row op: row[i] -= u * row[m+1] (for columns m+1..n)
                const row_i = h[i * n .. (i + 1) * n];
                for (m + 1..n) |j| {
                    row_i[j] = self.mod.sub(row_i[j], self.mod.mulPrecon(row_p[j], u_p));
                }
                // Inverse column op: col[m+1] += u * col[i] (for all rows 0..n)
                for (0..n) |r| {
                    const add_v = self.mod.mulPrecon(h[r * n + i], u_p);
                    h[r * n + (m + 1)] = self.mod.add(h[r * n + (m + 1)], add_v);
                }
            }
        }

        // Compute `p_k(x) = det(x*I - H[0..k, 0..k])` in `O(n^3 / 6)`:
        // p_0 = 1; p_k = (x - H[k-1,k-1]) * p_{k-1} - sum_{i=1}^{k-1} (prod_{j=i}^{k-1} H[j,j-1]) * H[i-1,k-1] * p_{i-1}.
        const stride = n + 1;
        const polys = try alloc.alloc(u64, (n + 1) * stride);
        defer alloc.free(polys);
        @memset(polys, 0);
        const one = self.mod.reduceU64(1);
        polys[0] = one; // p_0(x) = 1

        for (1..n + 1) |k| {
            const pk = polys[k * stride .. (k + 1) * stride];
            const prev = polys[(k - 1) * stride .. k * stride];
            const diag = h[(k - 1) * n + (k - 1)];
            const diag_p = self.mod.initPrecon(diag);

            // pk = (x - diag) * p_{k-1}
            pk[0] = self.mod.neg(self.mod.mulPrecon(prev[0], diag_p));
            for (1..k) |d| {
                pk[d] = self.mod.sub(prev[d - 1], self.mod.mulPrecon(prev[d], diag_p));
            }
            pk[k] = prev[k - 1];

            // Subtract sum_{i=k-1 down to 1} prod_{j=i}^{k-1} H[j, j-1] * H[i-1, k-1] * p_{i-1}
            var sub_prod: u64 = one;
            var i: usize = k - 1;
            while (i > 0) : (i -= 1) {
                sub_prod = self.mod.mul(sub_prod, h[i * n + (i - 1)]);
                if (sub_prod == 0) break;
                const h_entry = h[(i - 1) * n + (k - 1)];
                if (h_entry == 0) continue;
                const coeff = self.mod.mul(sub_prod, h_entry);
                if (coeff == 0) continue;
                const coeff_p = self.mod.initPrecon(coeff);
                const pi = polys[(i - 1) * stride .. i * stride];
                for (0..i) |d| {
                    pk[d] = self.mod.sub(pk[d], self.mod.mulPrecon(pi[d], coeff_p));
                }
            }
        }

        return try PolyMod.fromSlice(alloc, self.mod, polys[n * stride .. n * stride + n + 1]);
    }

    /// Characteristic polynomial `det(x * I - self)`: `O(n^3)` Hessenberg similarity reduction
    /// with automatic division-free Berkowitz fallback for non-invertible pivots over composite moduli.
    pub fn charPoly(self: *const Modular, alloc: Allocator) Error!PolyMod {
        if (self.rows != self.cols) return error.NotSquare;
        const n = self.rows;
        if (n == 0) return PolyMod.fromU64(alloc, self.mod, 1);
        if (n >= 3) {
            if (try self.tryCharPolyHessenberg(alloc)) |poly| return poly;
        }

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
