// SPDX-License-Identifier: MIT OR Apache-2.0
//! Black-box performance benchmark driver for `chert` (paired with `bench/flint_bench.c`).
//! Outputs `BENCH <name> <median_us> <checksum>` for apples-to-apples comparison.

const std = @import("std");
const chert = @import("chert");
const Integer = chert.Integer;
const Rational = chert.Rational;
const Modulus = chert.Modulus;
const PolyMod = chert.polynomial.Modular;
const PolyInt = chert.polynomial.Integer;
const PolyRat = chert.polynomial.Rational;
const MPolyInt = chert.multivariate.Integer;
const MatInt = chert.matrix.Integer;
const MatRat = chert.matrix.Rational;

const BenchRng = struct {
    state: u64,
    fn init(seed: u64) BenchRng {
        return .{ .state = seed };
    }
    fn nextU64(self: *BenchRng) u64 {
        self.state = self.state *% 6364136223846793005 +% 1442695040888963407;
        return self.state;
    }
    fn nextI64Range(self: *BenchRng, bound: i64) i64 {
        const span: u64 = @intCast(2 * bound + 1);
        return @as(i64, @intCast((self.nextU64() >> 17) % span)) - bound;
    }
};

fn nowNs() i128 {
    var ts: std.os.linux.timespec = undefined;
    _ = std.os.linux.clock_gettime(.MONOTONIC, &ts);
    return @as(i128, ts.sec) * 1_000_000_000 + @as(i128, ts.nsec);
}

fn emitBench(io: std.Io, alloc: std.mem.Allocator, name: []const u8, times_ns: []i128, checksum: u64) !void {
    std.mem.sort(i128, times_ns, {}, std.sort.asc(i128));
    const med_ns = times_ns[times_ns.len / 2];
    const med_us: f64 = @as(f64, @floatFromInt(med_ns)) / 1000.0;
    const line = try std.fmt.allocPrint(alloc, "BENCH {s} {d:.2} {d}\n", .{ name, med_us, checksum });
    defer alloc.free(line);
    var buf: [256]u8 = undefined;
    var w = std.Io.File.stdout().writer(io, &buf);
    try w.interface.writeAll(line);
    try w.interface.flush();
}

fn polyModHash(p: *const PolyMod) u64 {
    var h: u64 = p.coeffs.len;
    for (p.coeffs) |c| h = h *% 1099511628211 ^ c;
    return h;
}

fn polyIntHash(p: *const PolyInt) u64 {
    var h: u64 = p.coeffs.len;
    for (p.coeffs) |*c| {
        const v = c.modU64(1_000_000_007) catch 0;
        h = h *% 1099511628211 ^ v;
    }
    return h;
}

fn polyRatHash(p: *const PolyRat) u64 {
    const dv = p.den.modU64(1_000_000_007) catch 0;
    return polyIntHash(&p.num) *% 1099511628211 ^ dv;
}

fn mpolyIntHash(p: *const MPolyInt) u64 {
    var h: u64 = p.coeffs.len;
    for (0..p.coeffs.len) |t| {
        const v = p.coeffs[t].modU64(1_000_000_007) catch 0;
        h = h *% 1099511628211 ^ v;
        for (0..p.nvars) |v_idx| h = h *% 1099511628211 ^ p.expAt(t, v_idx);
    }
    return h;
}

pub fn main(init: std.process.Init) !void {
    const io = init.io;
    const alloc = std.heap.c_allocator;
    const prime_p: u64 = 1152921504606846883; // largest prime < 2^60
    const mod = try Modulus.init(prime_p);

    // 1. pmod_mul (deg 64, 256, 1024)
    for ([_]struct { deg: usize, name: []const u8, iters: usize }{
        .{ .deg = 64, .name = "pmod_mul_64", .iters = 25 },
        .{ .deg = 256, .name = "pmod_mul_256", .iters = 15 },
        .{ .deg = 1024, .name = "pmod_mul_1024", .iters = 9 },
    }) |cfg| {
        var rng = BenchRng.init(1001 + cfg.deg);
        const ca = try alloc.alloc(u64, cfg.deg + 1);
        defer alloc.free(ca);
        const cb = try alloc.alloc(u64, cfg.deg + 1);
        defer alloc.free(cb);
        for (0..cfg.deg + 1) |i| {
            ca[i] = rng.nextU64() % prime_p;
            cb[i] = rng.nextU64() % prime_p;
        }
        var a = try PolyMod.fromSlice(alloc, mod, ca);
        defer a.deinit(alloc);
        var b = try PolyMod.fromSlice(alloc, mod, cb);
        defer b.deinit(alloc);

        var times = try alloc.alloc(i128, cfg.iters);
        defer alloc.free(times);
        var chk: u64 = 0;
        for (0..cfg.iters + 1) |it| {
            const t0 = nowNs();
            var prod = try a.mul(alloc, &b);
            const t1 = nowNs();
            chk = polyModHash(&prod);
            prod.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    // 2. pmod_gcd_128 (shared degree-64 factor)
    {
        var rng = BenchRng.init(2001);
        const cg = try alloc.alloc(u64, 65);
        defer alloc.free(cg);
        const ca = try alloc.alloc(u64, 65);
        defer alloc.free(ca);
        const cb = try alloc.alloc(u64, 65);
        defer alloc.free(cb);
        for (0..65) |i| {
            cg[i] = rng.nextU64() % prime_p;
            ca[i] = rng.nextU64() % prime_p;
            cb[i] = rng.nextU64() % prime_p;
        }
        var g0 = try PolyMod.fromSlice(alloc, mod, cg);
        defer g0.deinit(alloc);
        var a0 = try PolyMod.fromSlice(alloc, mod, ca);
        defer a0.deinit(alloc);
        var b0 = try PolyMod.fromSlice(alloc, mod, cb);
        defer b0.deinit(alloc);
        var a = try a0.mul(alloc, &g0);
        defer a.deinit(alloc);
        var b = try b0.mul(alloc, &g0);
        defer b.deinit(alloc);

        var times: [11]i128 = undefined;
        var chk: u64 = 0;
        for (0..12) |it| {
            const t0 = nowNs();
            var g = try a.gcd(alloc, &b);
            const t1 = nowNs();
            chk = polyModHash(&g);
            g.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "pmod_gcd_128", &times, chk);
    }

    // 3. pmod_factor_32
    {
        const p_small: u64 = 65537;
        const m_small = try Modulus.init(p_small);
        var rng = BenchRng.init(3001);
        var cs: [33]u64 = undefined;
        for (0..32) |i| cs[i] = rng.nextU64() % p_small;
        cs[32] = 1;
        var f = try PolyMod.fromSlice(alloc, m_small, &cs);
        defer f.deinit(alloc);

        var times: [7]i128 = undefined;
        var chk: u64 = 0;
        for (0..8) |it| {
            const t0 = nowNs();
            var fac = try f.factor(alloc);
            const t1 = nowNs();
            chk = fac.factors.len;
            fac.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "pmod_factor_32", &times, chk);
    }

    // 4. pint_mul (deg 64, 256, 1024; 32-bit signed coefficients)
    for ([_]struct { deg: usize, name: []const u8, iters: usize }{
        .{ .deg = 64, .name = "pint_mul_64", .iters = 25 },
        .{ .deg = 256, .name = "pint_mul_256", .iters = 11 },
        .{ .deg = 1024, .name = "pint_mul_1024", .iters = 5 },
    }) |cfg| {
        var rng = BenchRng.init(4001 + cfg.deg);
        const ca = try alloc.alloc(i64, cfg.deg + 1);
        defer alloc.free(ca);
        const cb = try alloc.alloc(i64, cfg.deg + 1);
        defer alloc.free(cb);
        for (0..cfg.deg + 1) |i| {
            ca[i] = rng.nextI64Range(1_000_000_000);
            cb[i] = rng.nextI64Range(1_000_000_000);
        }
        var a = try PolyInt.fromI64Slice(alloc, ca);
        defer a.deinit(alloc);
        var b = try PolyInt.fromI64Slice(alloc, cb);
        defer b.deinit(alloc);

        var times = try alloc.alloc(i128, cfg.iters);
        defer alloc.free(times);
        var chk: u64 = 0;
        for (0..cfg.iters + 1) |it| {
            const t0 = nowNs();
            var prod = try a.mul(alloc, &b);
            const t1 = nowNs();
            chk = polyIntHash(&prod);
            prod.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    // 5. pint_gcd_64 (shared degree-32 factor)
    {
        var rng = BenchRng.init(5001);
        var cg: [33]i64 = undefined;
        var ca: [33]i64 = undefined;
        var cb: [33]i64 = undefined;
        for (0..33) |i| {
            cg[i] = rng.nextI64Range(1000);
            ca[i] = rng.nextI64Range(1000);
            cb[i] = rng.nextI64Range(1000);
        }
        cg[32] = 3;
        ca[32] = 5;
        cb[32] = 7;
        var g0 = try PolyInt.fromI64Slice(alloc, &cg);
        defer g0.deinit(alloc);
        var a0 = try PolyInt.fromI64Slice(alloc, &ca);
        defer a0.deinit(alloc);
        var b0 = try PolyInt.fromI64Slice(alloc, &cb);
        defer b0.deinit(alloc);
        var a = try a0.mul(alloc, &g0);
        defer a.deinit(alloc);
        var b = try b0.mul(alloc, &g0);
        defer b.deinit(alloc);

        var times: [11]i128 = undefined;
        var chk: u64 = 0;
        for (0..12) |it| {
            const t0 = nowNs();
            var g = try a.gcd(alloc, &b);
            const t1 = nowNs();
            chk = polyIntHash(&g);
            g.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "pint_gcd_64", &times, chk);
    }

    // 6. pint_factor_16 (product of 4 degree-4 polynomials) & pint_factor_sd8 (Swinnerton-Dyer deg 8)
    {
        var rng = BenchRng.init(6001);
        var f = try PolyInt.fromI64(alloc, 1);
        defer f.deinit(alloc);
        for (0..4) |_| {
            var c: [5]i64 = undefined;
            for (0..4) |i| c[i] = rng.nextI64Range(15);
            c[4] = rng.nextI64Range(3);
            if (c[4] == 0) c[4] = 1;
            var fi = try PolyInt.fromI64Slice(alloc, &c);
            defer fi.deinit(alloc);
            const next = try f.mul(alloc, &fi);
            f.deinit(alloc);
            f = next;
        }

        var times: [7]i128 = undefined;
        var chk: u64 = 0;
        for (0..8) |it| {
            const t0 = nowNs();
            var fac = try f.factor(alloc);
            const t1 = nowNs();
            chk = fac.factors.len;
            fac.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "pint_factor_16", &times, chk);

        // Swinnerton-Dyer degree 8: x^8 - 40x^6 + 352x^4 - 960x^2 + 576
        var sd8 = try PolyInt.fromI64Slice(alloc, &.{ 576, 0, -960, 0, 352, 0, -40, 0, 1 });
        defer sd8.deinit(alloc);
        for (0..8) |it| {
            const t0 = nowNs();
            var fac = try sd8.factor(alloc);
            const t1 = nowNs();
            chk = fac.factors.len;
            fac.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "pint_factor_sd8", &times, chk);
    }

    // 7. prat_exp_48 and prat_inv_64
    {
        var f = try PolyRat.fromI64Slice(alloc, &.{ 0, 1, -2, 3, -1 });
        defer f.deinit(alloc);
        var g = try PolyRat.fromI64Slice(alloc, &.{ 1, 2, -1, 3, -2, 1 });
        defer g.deinit(alloc);

        var times: [9]i128 = undefined;
        var chk: u64 = 0;
        for (0..10) |it| {
            const t0 = nowNs();
            var e = try f.expSeries(alloc, 48);
            const t1 = nowNs();
            chk = polyRatHash(&e);
            e.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "prat_exp_48", &times, chk);

        for (0..10) |it| {
            const t0 = nowNs();
            var inv = try g.invSeries(alloc, 64);
            const t1 = nowNs();
            chk = polyRatHash(&inv);
            inv.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "prat_inv_64", &times, chk);
    }

    // 8. mpint_mul_3v & mpint_divexact_3v & mpint_gcd_3v
    {
        var rng = BenchRng.init(8001);
        var ca: [35]i64 = undefined;
        var ea: [35 * 3]u32 = undefined;
        var cb: [35]i64 = undefined;
        var eb: [35 * 3]u32 = undefined;
        for (0..35) |i| {
            ca[i] = rng.nextI64Range(20);
            cb[i] = rng.nextI64Range(20);
            for (0..3) |v| {
                ea[i * 3 + v] = @intCast((rng.nextU64() >> 17) % 6);
                eb[i * 3 + v] = @intCast((rng.nextU64() >> 17) % 6);
            }
        }
        var a = try MPolyInt.fromTermsI64(alloc, 3, .degrevlex, &ca, &ea);
        defer a.deinit(alloc);
        var b = try MPolyInt.fromTermsI64(alloc, 3, .degrevlex, &cb, &eb);
        defer b.deinit(alloc);
        var prod_ref = try a.mul(alloc, &b);
        defer prod_ref.deinit(alloc);

        var times: [11]i128 = undefined;
        var chk: u64 = 0;
        for (0..12) |it| {
            const t0 = nowNs();
            var p = try a.mul(alloc, &b);
            const t1 = nowNs();
            chk = mpolyIntHash(&p);
            p.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "mpint_mul_3v", &times, chk);

        for (0..12) |it| {
            const t0 = nowNs();
            var q = try prod_ref.divExact(alloc, &a);
            const t1 = nowNs();
            chk = mpolyIntHash(&q);
            q.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "mpint_divexact_3v", &times, chk);

        // 3-var GCD with shared nontrivial factor
        var g_base = try MPolyInt.fromTermsI64(alloc, 3, .degrevlex, &.{ 2, -3, 1, 5 }, &.{ 2, 1, 0, 0, 2, 1, 1, 0, 2, 0, 0, 0 });
        defer g_base.deinit(alloc);
        var p1 = try MPolyInt.fromTermsI64(alloc, 3, .degrevlex, &.{ 1, 2, -1, 3 }, &.{ 2, 0, 1, 0, 1, 2, 1, 1, 0, 0, 0, 1 });
        defer p1.deinit(alloc);
        var p2 = try MPolyInt.fromTermsI64(alloc, 3, .degrevlex, &.{ 3, -1, 2, -4 }, &.{ 1, 2, 0, 2, 0, 0, 0, 1, 2, 0, 0, 0 });
        defer p2.deinit(alloc);
        var gp1 = try g_base.mul(alloc, &p1);
        defer gp1.deinit(alloc);
        var gp2 = try g_base.mul(alloc, &p2);
        defer gp2.deinit(alloc);

        for (0..12) |it| {
            const t0 = nowNs();
            var g = try gp1.gcd(alloc, &gp2);
            const t1 = nowNs();
            chk = mpolyIntHash(&g);
            g.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "mpint_gcd_3v", &times, chk);

        // 3-var factorization: (x+y+z+1)(x^2-y^2+2z-1)(2x-y+3z^2)
        var mf1 = try MPolyInt.fromTermsI64(alloc, 3, .degrevlex, &.{ 1, 1, 1, 1 }, &.{ 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0 });
        defer mf1.deinit(alloc);
        var mf2 = try MPolyInt.fromTermsI64(alloc, 3, .degrevlex, &.{ 1, -1, 2, -1 }, &.{ 2, 0, 0, 0, 2, 0, 0, 0, 1, 0, 0, 0 });
        defer mf2.deinit(alloc);
        var mf3 = try MPolyInt.fromTermsI64(alloc, 3, .degrevlex, &.{ 2, -1, 3 }, &.{ 1, 0, 0, 0, 1, 0, 0, 0, 2 });
        defer mf3.deinit(alloc);
        var m12 = try mf1.mul(alloc, &mf2);
        defer m12.deinit(alloc);
        var m123 = try m12.mul(alloc, &mf3);
        defer m123.deinit(alloc);

        var ftimes: [5]i128 = undefined;
        for (0..6) |it| {
            const t0 = nowNs();
            var fac = try m123.factor(alloc);
            const t1 = nowNs();
            chk = fac.factors.len;
            fac.deinit(alloc);
            if (it > 0) ftimes[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "mpint_factor_3v", &ftimes, chk);
    }

    // 9. matint_det_16, matint_det_24, matrat_solve_12, matrat_hilbert_10
    for ([_]struct { n: usize, name: []const u8, iters: usize }{
        .{ .n = 16, .name = "matint_det_16", .iters = 11 },
        .{ .n = 24, .name = "matint_det_24", .iters = 7 },
    }) |cfg| {
        var rng = BenchRng.init(9001 + cfg.n);
        const entries = try alloc.alloc(i64, cfg.n * cfg.n);
        defer alloc.free(entries);
        for (0..cfg.n * cfg.n) |i| entries[i] = rng.nextI64Range(100);
        var m = try MatInt.fromI64Slice(alloc, cfg.n, cfg.n, entries);
        defer m.deinit(alloc);

        var times = try alloc.alloc(i128, cfg.iters);
        defer alloc.free(times);
        var chk: u64 = 0;
        for (0..cfg.iters + 1) |it| {
            const t0 = nowNs();
            var d = try m.det(alloc);
            const t1 = nowNs();
            chk = d.modU64(1_000_000_007) catch 0;
            d.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    // matrat_solve_12 (dense 12x12 integer-entry system over Q)
    {
        const n: usize = 12;
        var rng = BenchRng.init(9501);
        const entries = try alloc.alloc(i64, n * n);
        defer alloc.free(entries);
        for (0..n * n) |i| entries[i] = rng.nextI64Range(50);
        var rhs_e: [n]i64 = undefined;
        for (0..n) |i| rhs_e[i] = rng.nextI64Range(50);
        var m = try MatRat.fromI64Slice(alloc, n, n, entries);
        defer m.deinit(alloc);
        var rhs = try MatRat.fromI64Slice(alloc, n, 1, &rhs_e);
        defer rhs.deinit(alloc);

        var times: [11]i128 = undefined;
        var chk: u64 = 0;
        for (0..12) |it| {
            const t0 = nowNs();
            var sol = try m.solve(alloc, &rhs);
            const t1 = nowNs();
            chk = switch (sol) {
                .unique => |*x| (x.den.modU64(1_000_000_007) catch 0) ^ (x.num.data[0].modU64(1_000_000_007) catch 0),
                else => 0,
            };
            sol.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "matrat_solve_12", &times, chk);
    }

    // matrat_hilbert_10 (10x10 Hilbert matrix solve)
    {
        const n: usize = 10;
        const entries = try alloc.alloc(Rational, n * n);
        @memset(entries, .zero);
        defer {
            for (entries) |*r| r.deinit(alloc);
            alloc.free(entries);
        }
        for (0..n) |r| {
            for (0..n) |c| {
                entries[r * n + c] = try Rational.initRatio(alloc, @as(i64, 1), @as(i64, @intCast(r + c + 1)));
            }
        }
        var m = try MatRat.fromRationalSlice(alloc, n, n, entries);
        defer m.deinit(alloc);
        var rhs_e: [n]i64 = undefined;
        for (0..n) |i| rhs_e[i] = @intCast(i + 1);
        var rhs = try MatRat.fromI64Slice(alloc, n, 1, &rhs_e);
        defer rhs.deinit(alloc);

        var times: [9]i128 = undefined;
        var chk: u64 = 0;
        for (0..10) |it| {
            const t0 = nowNs();
            var sol = try m.solve(alloc, &rhs);
            const t1 = nowNs();
            chk = switch (sol) {
                .unique => |*x| (x.den.modU64(1_000_000_007) catch 0) ^ (x.num.data[0].modU64(1_000_000_007) catch 0),
                else => 0,
            };
            sol.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "matrat_hilbert_10", &times, chk);
    }
}
