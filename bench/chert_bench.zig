// SPDX-License-Identifier: MIT OR Apache-2.0
//! Black-box performance benchmark driver for `chert` (paired with `bench/flint_bench.c`).
//! Outputs `BENCH <name> <median_us> <checksum>` for apples-to-apples comparison.

const std = @import("std");
const chert = @import("chert");
const Integer = chert.Integer;
const Rational = chert.Rational;
const Modulus = chert.Modulus;
const primes = chert.primes;
const PolyMod = chert.polynomial.Modular;
const PolyInt = chert.polynomial.Integer;
const PolyRat = chert.polynomial.Rational;
const MPolyInt = chert.multivariate.Integer;
const MatMod = chert.matrix.Modular;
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

fn shouldRun(filter: ?[]const u8, name: []const u8) bool {
    const f = filter orelse return true;
    return std.mem.indexOf(u8, name, f) != null;
}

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

fn intModP(x: *const Integer) u64 {
    return x.modU64(1_000_000_007) catch 0;
}

fn polyModHash(p: *const PolyMod) u64 {
    var h: u64 = p.coeffs.len;
    for (p.coeffs) |c| h = h *% 1099511628211 ^ c;
    return h;
}

fn polyIntHash(p: *const PolyInt) u64 {
    var h: u64 = p.coeffs.len;
    for (p.coeffs) |*c| h = h *% 1099511628211 ^ intModP(c);
    return h;
}

fn polyRatHash(p: *const PolyRat) u64 {
    return polyIntHash(&p.num) *% 1099511628211 ^ intModP(&p.den);
}

fn mpolyIntHash(p: *const MPolyInt) u64 {
    var h: u64 = p.coeffs.len;
    for (0..p.coeffs.len) |t| {
        h = h *% 1099511628211 ^ intModP(&p.coeffs[t]);
        for (0..p.nvars) |v_idx| h = h *% 1099511628211 ^ p.expAt(t, v_idx);
    }
    return h;
}

fn matModHash(m: *const MatMod) u64 {
    var h: u64 = m.rows *% 31 +% m.cols;
    for (m.data) |v| h = h *% 1099511628211 ^ v;
    return h;
}

fn matIntHash(m: *const MatInt) u64 {
    var h: u64 = m.rows *% 31 +% m.cols;
    for (m.data) |*v| h = h *% 1099511628211 ^ intModP(v);
    return h;
}

fn makeBigInt(alloc: std.mem.Allocator, rng: *BenchRng, nchunks60: usize) !Integer {
    var acc: Integer = .zero;
    errdefer acc.deinit(alloc);
    const neg = (rng.nextU64() & 1) != 0;
    var tmp: Integer = .zero;
    defer tmp.deinit(alloc);
    for (0..nchunks60) |_| {
        var shifted: Integer = .zero;
        defer shifted.deinit(alloc);
        try shifted.shiftLeft(alloc, &acc, 60);
        const limb: u64 = (rng.nextU64() >> 4) | 1;
        try tmp.setU64(alloc, limb);
        try acc.add(alloc, &shifted, &tmp);
    }
    if (neg) try acc.negate(alloc);
    return acc;
}

pub fn main(init: std.process.Init) !void {
    const io = init.io;
    const alloc = std.heap.c_allocator;

    var arg_it = try init.minimal.args.iterateAllocator(alloc);
    defer arg_it.deinit();
    _ = arg_it.skip();
    var filter: ?[]const u8 = null;
    while (arg_it.next()) |arg| {
        if (std.mem.startsWith(u8, arg, "--filter=")) {
            filter = arg["--filter=".len..];
        }
    }

    const prime_p: u64 = 1152921504606846883; // largest prime < 2^60
    const mod = try Modulus.init(prime_p);

    // =========================================================================
    // Layer 0: Ground Rings & Primes
    // =========================================================================
    if (shouldRun(filter, "int_mul_small")) {
        const N = 500;
        var rng = BenchRng.init(101);
        var as: [N]Integer = undefined;
        var bs: [N]Integer = undefined;
        for (0..N) |i| {
            as[i] = try Integer.initI64(alloc, rng.nextI64Range(1_000_000_000_000));
            bs[i] = try Integer.initI64(alloc, rng.nextI64Range(1_000_000_000_000));
        }
        defer for (0..N) |i| {
            as[i].deinit(alloc);
            bs[i].deinit(alloc);
        };
        var out: Integer = .zero;
        defer out.deinit(alloc);
        var times: [15]i128 = undefined;
        var chk: u64 = 0;
        for (0..16) |it| {
            var h: u64 = 0;
            const t0 = nowNs();
            for (0..N) |i| {
                try out.mul(alloc, &as[i], &bs[i]);
                h = h *% 1099511628211 ^ intModP(&out);
            }
            const t1 = nowNs();
            chk = h;
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "int_mul_small", &times, chk);
    }

    for ([_]struct { chunks: usize, count: usize, name: []const u8, iters: usize }{
        .{ .chunks = 4, .count = 200, .name = "int_mul_256b", .iters = 11 },
        .{ .chunks = 34, .count = 50, .name = "int_mul_2048b", .iters = 11 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
        var rng = BenchRng.init(120 + cfg.chunks);
        const as = try alloc.alloc(Integer, cfg.count);
        const bs = try alloc.alloc(Integer, cfg.count);
        defer {
            for (0..cfg.count) |i| {
                as[i].deinit(alloc);
                bs[i].deinit(alloc);
            }
            alloc.free(as);
            alloc.free(bs);
        }
        for (0..cfg.count) |i| {
            as[i] = try makeBigInt(alloc, &rng, cfg.chunks);
            bs[i] = try makeBigInt(alloc, &rng, cfg.chunks);
        }
        var out: Integer = .zero;
        defer out.deinit(alloc);
        var times = try alloc.alloc(i128, cfg.iters);
        defer alloc.free(times);
        var chk: u64 = 0;
        for (0..cfg.iters + 1) |it| {
            var h: u64 = 0;
            const t0 = nowNs();
            for (0..cfg.count) |i| {
                try out.mul(alloc, &as[i], &bs[i]);
                h = h *% 1099511628211 ^ intModP(&out);
            }
            const t1 = nowNs();
            chk = h;
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    if (shouldRun(filter, "int_gcd_small")) {
        const N = 500;
        var rng = BenchRng.init(141);
        var as: [N]Integer = undefined;
        var bs: [N]Integer = undefined;
        for (0..N) |i| {
            as[i] = try Integer.initI64(alloc, rng.nextI64Range(1_000_000_000_000_000));
            bs[i] = try Integer.initI64(alloc, rng.nextI64Range(1_000_000_000_000_000));
        }
        defer for (0..N) |i| {
            as[i].deinit(alloc);
            bs[i].deinit(alloc);
        };
        var out: Integer = .zero;
        defer out.deinit(alloc);
        var times: [11]i128 = undefined;
        var chk: u64 = 0;
        for (0..12) |it| {
            var h: u64 = 0;
            const t0 = nowNs();
            for (0..N) |i| {
                try out.gcd(alloc, &as[i], &bs[i]);
                h = h *% 1099511628211 ^ intModP(&out);
            }
            const t1 = nowNs();
            chk = h;
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "int_gcd_small", &times, chk);
    }

    if (shouldRun(filter, "int_gcd_512b")) {
        const N = 100;
        var rng = BenchRng.init(151);
        var as: [N]Integer = undefined;
        var bs: [N]Integer = undefined;
        for (0..N) |i| {
            as[i] = try makeBigInt(alloc, &rng, 9);
            bs[i] = try makeBigInt(alloc, &rng, 9);
        }
        defer for (0..N) |i| {
            as[i].deinit(alloc);
            bs[i].deinit(alloc);
        };
        var out: Integer = .zero;
        defer out.deinit(alloc);
        var times: [11]i128 = undefined;
        var chk: u64 = 0;
        for (0..12) |it| {
            var h: u64 = 0;
            const t0 = nowNs();
            for (0..N) |i| {
                try out.gcd(alloc, &as[i], &bs[i]);
                h = h *% 1099511628211 ^ intModP(&out);
            }
            const t1 = nowNs();
            chk = h;
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "int_gcd_512b", &times, chk);
    }

    if (shouldRun(filter, "rat_add_small") or shouldRun(filter, "rat_mul_small")) {
        const N = 500;
        var rng = BenchRng.init(161);
        var as: [N]Rational = undefined;
        var bs: [N]Rational = undefined;
        for (0..N) |i| {
            const na = rng.nextI64Range(1_000_000);
            const da: i64 = @intCast((rng.nextU64() >> 17) % 1_000_000 + 1);
            const nb = rng.nextI64Range(1_000_000);
            const db: i64 = @intCast((rng.nextU64() >> 17) % 1_000_000 + 1);
            as[i] = try Rational.initRatio(alloc, na, da);
            bs[i] = try Rational.initRatio(alloc, nb, db);
        }
        defer for (0..N) |i| {
            as[i].deinit(alloc);
            bs[i].deinit(alloc);
        };
        var out: Rational = .zero;
        defer out.deinit(alloc);
        var times: [11]i128 = undefined;
        var chk: u64 = 0;
        if (shouldRun(filter, "rat_add_small")) {
            for (0..12) |it| {
                var h: u64 = 0;
                const t0 = nowNs();
                for (0..N) |i| {
                    try out.add(alloc, &as[i], &bs[i]);
                    h = h *% 1099511628211 ^ intModP(&out.num) ^ intModP(&out.den);
                }
                const t1 = nowNs();
                chk = h;
                if (it > 0) times[it - 1] = t1 - t0;
            }
            try emitBench(io, alloc, "rat_add_small", &times, chk);
        }
        if (shouldRun(filter, "rat_mul_small")) {
            for (0..12) |it| {
                var h: u64 = 0;
                const t0 = nowNs();
                for (0..N) |i| {
                    try out.mul(alloc, &as[i], &bs[i]);
                    h = h *% 1099511628211 ^ intModP(&out.num) ^ intModP(&out.den);
                }
                const t1 = nowNs();
                chk = h;
                if (it > 0) times[it - 1] = t1 - t0;
            }
            try emitBench(io, alloc, "rat_mul_small", &times, chk);
        }
    }

    if (shouldRun(filter, "primes_is_prime_60b")) {
        const N = 200;
        var rng = BenchRng.init(171);
        var vals: [N]u64 = undefined;
        for (0..N) |i| vals[i] = ((rng.nextU64() >> 4) | (1 << 59)) | 1;
        var times: [11]i128 = undefined;
        var chk: u64 = 0;
        for (0..12) |it| {
            var h: u64 = 0;
            const t0 = nowNs();
            for (vals, 0..) |v, idx| {
                if (primes.isPrimeU64(v)) h = h *% 1099511628211 ^ (idx + 1);
            }
            const t1 = nowNs();
            chk = h;
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "primes_is_prime_60b", &times, chk);
    }

    // =========================================================================
    // Layer 1A: Modular Polynomials (PolyMod)
    // =========================================================================
    for ([_]struct { deg: usize, name: []const u8, iters: usize }{
        .{ .deg = 16, .name = "pmod_mul_16", .iters = 31 },
        .{ .deg = 64, .name = "pmod_mul_64", .iters = 25 },
        .{ .deg = 256, .name = "pmod_mul_256", .iters = 15 },
        .{ .deg = 1024, .name = "pmod_mul_1024", .iters = 9 },
        .{ .deg = 4096, .name = "pmod_mul_4096", .iters = 5 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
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

    for ([_]struct { deg: usize, name: []const u8, iters: usize }{
        .{ .deg = 64, .name = "pmod_divrem_64", .iters = 21 },
        .{ .deg = 256, .name = "pmod_divrem_256", .iters = 11 },
        .{ .deg = 1024, .name = "pmod_divrem_1024", .iters = 7 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
        var rng = BenchRng.init(1501 + cfg.deg);
        const ca = try alloc.alloc(u64, 2 * cfg.deg + 1);
        defer alloc.free(ca);
        const cb = try alloc.alloc(u64, cfg.deg + 1);
        defer alloc.free(cb);
        for (0..2 * cfg.deg + 1) |i| ca[i] = rng.nextU64() % prime_p;
        for (0..cfg.deg + 1) |i| cb[i] = rng.nextU64() % prime_p;
        if (cb[cfg.deg] == 0) cb[cfg.deg] = 1;
        var a = try PolyMod.fromSlice(alloc, mod, ca);
        defer a.deinit(alloc);
        var b = try PolyMod.fromSlice(alloc, mod, cb);
        defer b.deinit(alloc);

        var times = try alloc.alloc(i128, cfg.iters);
        defer alloc.free(times);
        var chk: u64 = 0;
        for (0..cfg.iters + 1) |it| {
            const t0 = nowNs();
            var qr = try a.divRem(alloc, &b);
            const t1 = nowNs();
            chk = polyModHash(&qr.q) ^ (polyModHash(&qr.r) *% 1099511628211);
            qr.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    for ([_]struct { half: usize, name: []const u8, iters: usize }{
        .{ .half = 16, .name = "pmod_gcd_32", .iters = 21 },
        .{ .half = 64, .name = "pmod_gcd_128", .iters = 11 },
        .{ .half = 256, .name = "pmod_gcd_512", .iters = 5 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
        const seed: u64 = if (cfg.half == 64) 2001 else 2001 + cfg.half;
        var rng = BenchRng.init(seed);
        const len = cfg.half + 1;
        const cg = try alloc.alloc(u64, len);
        defer alloc.free(cg);
        const ca = try alloc.alloc(u64, len);
        defer alloc.free(ca);
        const cb = try alloc.alloc(u64, len);
        defer alloc.free(cb);
        for (0..len) |i| {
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

        var times = try alloc.alloc(i128, cfg.iters);
        defer alloc.free(times);
        var chk: u64 = 0;
        for (0..cfg.iters + 1) |it| {
            const t0 = nowNs();
            var g = try a.gcd(alloc, &b);
            const t1 = nowNs();
            chk = polyModHash(&g);
            g.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    for ([_]struct { deg: usize, name: []const u8, iters: usize }{
        .{ .deg = 64, .name = "pmod_gcdext_64", .iters = 15 },
        .{ .deg = 256, .name = "pmod_gcdext_256", .iters = 7 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
        var rng = BenchRng.init(2401 + cfg.deg);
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
            var ge = try a.gcdExt(alloc, &b);
            const t1 = nowNs();
            chk = polyModHash(&ge.g) ^ (polyModHash(&ge.s) *% 1099511628211) ^ (polyModHash(&ge.t) *% 31);
            ge.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    for ([_]struct { deg: usize, name: []const u8, iters: usize }{
        .{ .deg = 32, .name = "pmod_resultant_32", .iters = 21 },
        .{ .deg = 128, .name = "pmod_resultant_128", .iters = 9 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
        var rng = BenchRng.init(2701 + cfg.deg);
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
            const r = try a.resultant(alloc, &b);
            const t1 = nowNs();
            chk = r;
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    for ([_]struct { deg: usize, p: u64, name: []const u8, iters: usize, seed: u64 }{
        .{ .deg = 16, .p = 65537, .name = "pmod_factor_16", .iters = 11, .seed = 3016 },
        .{ .deg = 32, .p = 65537, .name = "pmod_factor_32", .iters = 7, .seed = 3001 },
        .{ .deg = 64, .p = 65537, .name = "pmod_factor_64", .iters = 5, .seed = 3064 },
        .{ .deg = 32, .p = prime_p, .name = "pmod_factor_32_60b", .iters = 5, .seed = 3132 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
        const mf = try Modulus.init(cfg.p);
        var rng = BenchRng.init(cfg.seed);
        const cs = try alloc.alloc(u64, cfg.deg + 1);
        defer alloc.free(cs);
        for (0..cfg.deg) |i| cs[i] = rng.nextU64() % cfg.p;
        cs[cfg.deg] = 1;
        var f = try PolyMod.fromSlice(alloc, mf, cs);
        defer f.deinit(alloc);

        var times = try alloc.alloc(i128, cfg.iters);
        defer alloc.free(times);
        var chk: u64 = 0;
        for (0..cfg.iters + 1) |it| {
            const t0 = nowNs();
            var fac = try f.factor(alloc);
            const t1 = nowNs();
            chk = fac.factors.len;
            fac.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    // =========================================================================
    // Layer 1B: Integer Polynomials (PolyInt)
    // =========================================================================
    for ([_]struct { deg: usize, name: []const u8, iters: usize }{
        .{ .deg = 16, .name = "pint_mul_16", .iters = 31 },
        .{ .deg = 64, .name = "pint_mul_64", .iters = 25 },
        .{ .deg = 256, .name = "pint_mul_256", .iters = 11 },
        .{ .deg = 1024, .name = "pint_mul_1024", .iters = 5 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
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

    if (shouldRun(filter, "pint_mul_bigc_64")) {
        const deg = 64;
        var rng = BenchRng.init(4201);
        const ca = try alloc.alloc(Integer, deg + 1);
        const cb = try alloc.alloc(Integer, deg + 1);
        defer {
            for (0..deg + 1) |i| {
                ca[i].deinit(alloc);
                cb[i].deinit(alloc);
            }
            alloc.free(ca);
            alloc.free(cb);
        }
        for (0..deg + 1) |i| {
            ca[i] = try makeBigInt(alloc, &rng, 4);
            cb[i] = try makeBigInt(alloc, &rng, 4);
        }
        var a = try PolyInt.fromSlice(alloc, ca);
        defer a.deinit(alloc);
        var b = try PolyInt.fromSlice(alloc, cb);
        defer b.deinit(alloc);
        var times: [11]i128 = undefined;
        var chk: u64 = 0;
        for (0..12) |it| {
            const t0 = nowNs();
            var prod = try a.mul(alloc, &b);
            const t1 = nowNs();
            chk = polyIntHash(&prod);
            prod.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "pint_mul_bigc_64", &times, chk);
    }

    for ([_]struct { deg: usize, name: []const u8, iters: usize }{
        .{ .deg = 64, .name = "pint_divexact_64", .iters = 15 },
        .{ .deg = 256, .name = "pint_divexact_256", .iters = 7 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
        var rng = BenchRng.init(4401 + cfg.deg);
        const ca = try alloc.alloc(i64, cfg.deg + 1);
        defer alloc.free(ca);
        const cb = try alloc.alloc(i64, cfg.deg + 1);
        defer alloc.free(cb);
        for (0..cfg.deg + 1) |i| {
            ca[i] = rng.nextI64Range(10_000);
            cb[i] = rng.nextI64Range(10_000);
        }
        if (cb[cfg.deg] == 0) cb[cfg.deg] = 1;
        var a = try PolyInt.fromI64Slice(alloc, ca);
        defer a.deinit(alloc);
        var b = try PolyInt.fromI64Slice(alloc, cb);
        defer b.deinit(alloc);
        var prod = try a.mul(alloc, &b);
        defer prod.deinit(alloc);

        var times = try alloc.alloc(i128, cfg.iters);
        defer alloc.free(times);
        var chk: u64 = 0;
        for (0..cfg.iters + 1) |it| {
            const t0 = nowNs();
            var q = try prod.divExact(alloc, &b);
            const t1 = nowNs();
            chk = polyIntHash(&q);
            q.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    for ([_]struct { half: usize, name: []const u8, iters: usize }{
        .{ .half = 8, .name = "pint_gcd_16", .iters = 21 },
        .{ .half = 32, .name = "pint_gcd_64", .iters = 11 },
        .{ .half = 64, .name = "pint_gcd_128", .iters = 7 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
        const seed: u64 = if (cfg.half == 32) 5001 else 5001 + cfg.half;
        var rng = BenchRng.init(seed);
        const len = cfg.half + 1;
        const cg = try alloc.alloc(i64, len);
        defer alloc.free(cg);
        const ca = try alloc.alloc(i64, len);
        defer alloc.free(ca);
        const cb = try alloc.alloc(i64, len);
        defer alloc.free(cb);
        for (0..len) |i| {
            cg[i] = rng.nextI64Range(1000);
            ca[i] = rng.nextI64Range(1000);
            cb[i] = rng.nextI64Range(1000);
        }
        cg[cfg.half] = 3;
        ca[cfg.half] = 5;
        cb[cfg.half] = 7;
        var g0 = try PolyInt.fromI64Slice(alloc, cg);
        defer g0.deinit(alloc);
        var a0 = try PolyInt.fromI64Slice(alloc, ca);
        defer a0.deinit(alloc);
        var b0 = try PolyInt.fromI64Slice(alloc, cb);
        defer b0.deinit(alloc);
        var a = try a0.mul(alloc, &g0);
        defer a.deinit(alloc);
        var b = try b0.mul(alloc, &g0);
        defer b.deinit(alloc);

        var times = try alloc.alloc(i128, cfg.iters);
        defer alloc.free(times);
        var chk: u64 = 0;
        for (0..cfg.iters + 1) |it| {
            const t0 = nowNs();
            var g = try a.gcd(alloc, &b);
            const t1 = nowNs();
            chk = polyIntHash(&g);
            g.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    for ([_]struct { deg: usize, name: []const u8, iters: usize }{
        .{ .deg = 8, .name = "pint_resultant_8", .iters = 15 },
        .{ .deg = 16, .name = "pint_resultant_16", .iters = 11 },
        .{ .deg = 32, .name = "pint_resultant_32", .iters = 7 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
        var rng = BenchRng.init(5401 + cfg.deg);
        const ca = try alloc.alloc(i64, cfg.deg + 1);
        defer alloc.free(ca);
        const cb = try alloc.alloc(i64, cfg.deg + 1);
        defer alloc.free(cb);
        for (0..cfg.deg + 1) |i| {
            ca[i] = rng.nextI64Range(50);
            cb[i] = rng.nextI64Range(50);
        }
        if (ca[cfg.deg] == 0) ca[cfg.deg] = 1;
        if (cb[cfg.deg] == 0) cb[cfg.deg] = 1;
        var a = try PolyInt.fromI64Slice(alloc, ca);
        defer a.deinit(alloc);
        var b = try PolyInt.fromI64Slice(alloc, cb);
        defer b.deinit(alloc);

        var times = try alloc.alloc(i128, cfg.iters);
        defer alloc.free(times);
        var chk: u64 = 0;
        for (0..cfg.iters + 1) |it| {
            const t0 = nowNs();
            var r = try a.resultant(alloc, &b);
            const t1 = nowNs();
            chk = intModP(&r);
            r.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    if (shouldRun(filter, "pint_compose_32")) {
        var rng = BenchRng.init(5601);
        var ca: [33]i64 = undefined;
        var cb: [4]i64 = undefined;
        for (0..33) |i| ca[i] = rng.nextI64Range(20);
        for (0..4) |i| cb[i] = rng.nextI64Range(5);
        if (cb[3] == 0) cb[3] = 1;
        var a = try PolyInt.fromI64Slice(alloc, &ca);
        defer a.deinit(alloc);
        var b = try PolyInt.fromI64Slice(alloc, &cb);
        defer b.deinit(alloc);
        var times: [11]i128 = undefined;
        var chk: u64 = 0;
        for (0..12) |it| {
            const t0 = nowNs();
            var r = try a.compose(alloc, &b);
            const t1 = nowNs();
            chk = polyIntHash(&r);
            r.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "pint_compose_32", &times, chk);
    }

    for ([_]struct { deg: usize, name: []const u8, iters: usize }{
        .{ .deg = 64, .name = "pint_taylor_shift_64", .iters = 15 },
        .{ .deg = 256, .name = "pint_taylor_shift_256", .iters = 7 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
        var rng = BenchRng.init(5701 + cfg.deg);
        const ca = try alloc.alloc(i64, cfg.deg + 1);
        defer alloc.free(ca);
        for (0..cfg.deg + 1) |i| ca[i] = rng.nextI64Range(100);
        var a = try PolyInt.fromI64Slice(alloc, ca);
        defer a.deinit(alloc);
        var shift_c = try Integer.initI64(alloc, 3);
        defer shift_c.deinit(alloc);

        var times = try alloc.alloc(i128, cfg.iters);
        defer alloc.free(times);
        var chk: u64 = 0;
        for (0..cfg.iters + 1) |it| {
            const t0 = nowNs();
            var r = try a.taylorShift(alloc, &shift_c);
            const t1 = nowNs();
            chk = polyIntHash(&r);
            r.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    if (shouldRun(filter, "pint_sqfree_32")) {
        var rng = BenchRng.init(5801);
        var c1: [6]i64 = undefined;
        var c2: [6]i64 = undefined;
        var c3: [6]i64 = undefined;
        for (0..6) |i| {
            c1[i] = rng.nextI64Range(10);
            c2[i] = rng.nextI64Range(10);
            c3[i] = rng.nextI64Range(10);
        }
        c1[5] = 1;
        c2[5] = 2;
        c3[5] = 3;
        var f1 = try PolyInt.fromI64Slice(alloc, &c1);
        defer f1.deinit(alloc);
        var f2 = try PolyInt.fromI64Slice(alloc, &c2);
        defer f2.deinit(alloc);
        var f3 = try PolyInt.fromI64Slice(alloc, &c3);
        defer f3.deinit(alloc);
        var f2_2 = try f2.pow(alloc, 2);
        defer f2_2.deinit(alloc);
        var f3_3 = try f3.pow(alloc, 3);
        defer f3_3.deinit(alloc);
        var t12 = try f1.mul(alloc, &f2_2);
        defer t12.deinit(alloc);
        var f = try t12.mul(alloc, &f3_3);
        defer f.deinit(alloc);

        var times: [11]i128 = undefined;
        var chk: u64 = 0;
        for (0..12) |it| {
            const t0 = nowNs();
            var sf = try f.squareFree(alloc);
            const t1 = nowNs();
            var h: u64 = sf.factors.len;
            for (sf.factors) |*fe| h = h *% 1099511628211 ^ (fe.poly.coeffs.len *% 17 +% fe.exp);
            chk = h;
            sf.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "pint_sqfree_32", &times, chk);
    }

    if (shouldRun(filter, "pint_factor_16") or shouldRun(filter, "pint_factor_sd8")) {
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
        if (shouldRun(filter, "pint_factor_16")) {
            for (0..8) |it| {
                const t0 = nowNs();
                var fac = try f.factor(alloc);
                const t1 = nowNs();
                chk = fac.factors.len;
                fac.deinit(alloc);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            try emitBench(io, alloc, "pint_factor_16", &times, chk);
        }

        if (shouldRun(filter, "pint_factor_sd8")) {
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
    }

    if (shouldRun(filter, "pint_factor_24")) {
        var rng = BenchRng.init(6024);
        var f = try PolyInt.fromI64(alloc, 1);
        defer f.deinit(alloc);
        for (0..4) |_| {
            var c: [7]i64 = undefined;
            for (0..6) |i| c[i] = rng.nextI64Range(12);
            c[6] = rng.nextI64Range(2);
            if (c[6] == 0) c[6] = 1;
            var fi = try PolyInt.fromI64Slice(alloc, &c);
            defer fi.deinit(alloc);
            const next = try f.mul(alloc, &fi);
            f.deinit(alloc);
            f = next;
        }
        var times: [5]i128 = undefined;
        var chk: u64 = 0;
        for (0..6) |it| {
            const t0 = nowNs();
            var fac = try f.factor(alloc);
            const t1 = nowNs();
            chk = fac.factors.len;
            fac.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "pint_factor_24", &times, chk);
    }

    // =========================================================================
    // Layer 1C: Rational Polynomials & Power Series (PolyRat)
    // =========================================================================
    if (shouldRun(filter, "prat_mul_64") or shouldRun(filter, "prat_divrem_64")) {
        var rng = BenchRng.init(7001);
        var ra: [65]Rational = undefined;
        var rb: [65]Rational = undefined;
        for (0..65) |i| {
            ra[i] = try Rational.initRatio(alloc, rng.nextI64Range(200), @as(i64, @intCast((rng.nextU64() >> 17) % 13 + 1)));
            rb[i] = try Rational.initRatio(alloc, rng.nextI64Range(200), @as(i64, @intCast((rng.nextU64() >> 17) % 13 + 1)));
        }
        defer for (0..65) |i| {
            ra[i].deinit(alloc);
            rb[i].deinit(alloc);
        };
        var a = try PolyRat.fromRationalSlice(alloc, &ra);
        defer a.deinit(alloc);
        var b = try PolyRat.fromRationalSlice(alloc, &rb);
        defer b.deinit(alloc);
        var ab = try a.mul(alloc, &b);
        defer ab.deinit(alloc);

        var times: [15]i128 = undefined;
        var chk: u64 = 0;
        if (shouldRun(filter, "prat_mul_64")) {
            for (0..16) |it| {
                const t0 = nowNs();
                var p = try a.mul(alloc, &b);
                const t1 = nowNs();
                chk = polyRatHash(&p);
                p.deinit(alloc);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            try emitBench(io, alloc, "prat_mul_64", &times, chk);
        }
        if (shouldRun(filter, "prat_divrem_64")) {
            for (0..16) |it| {
                const t0 = nowNs();
                var qr = try ab.divRem(alloc, &b);
                const t1 = nowNs();
                chk = polyRatHash(&qr.q) ^ (polyRatHash(&qr.r) *% 1099511628211);
                qr.deinit(alloc);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            try emitBench(io, alloc, "prat_divrem_64", &times, chk);
        }
    }

    if (shouldRun(filter, "prat_gcd_32") or shouldRun(filter, "prat_gcdext_32")) {
        var rng = BenchRng.init(7051);
        var cg: [17]i64 = undefined;
        var ca: [17]i64 = undefined;
        var cb: [17]i64 = undefined;
        for (0..17) |i| {
            cg[i] = rng.nextI64Range(30);
            ca[i] = rng.nextI64Range(30);
            cb[i] = rng.nextI64Range(30);
        }
        cg[16] = 1;
        ca[16] = 2;
        cb[16] = 3;
        var g0 = try PolyRat.fromI64Slice(alloc, &cg);
        defer g0.deinit(alloc);
        var a0 = try PolyRat.fromI64Slice(alloc, &ca);
        defer a0.deinit(alloc);
        var b0 = try PolyRat.fromI64Slice(alloc, &cb);
        defer b0.deinit(alloc);
        var a = try a0.mul(alloc, &g0);
        defer a.deinit(alloc);
        var b = try b0.mul(alloc, &g0);
        defer b.deinit(alloc);

        var times: [11]i128 = undefined;
        var chk: u64 = 0;
        if (shouldRun(filter, "prat_gcd_32")) {
            for (0..12) |it| {
                const t0 = nowNs();
                var g = try a.gcd(alloc, &b);
                const t1 = nowNs();
                chk = polyRatHash(&g);
                g.deinit(alloc);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            try emitBench(io, alloc, "prat_gcd_32", &times, chk);
        }
        if (shouldRun(filter, "prat_gcdext_32")) {
            for (0..12) |it| {
                const t0 = nowNs();
                var ge = try a.gcdExt(alloc, &b);
                const t1 = nowNs();
                chk = polyRatHash(&ge.g) ^ (polyRatHash(&ge.s) *% 1099511628211) ^ (polyRatHash(&ge.t) *% 31);
                ge.deinit(alloc);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            try emitBench(io, alloc, "prat_gcdext_32", &times, chk);
        }
    }

    // Power series benchmarks (multiple orders + all transcendental series)
    {
        var f = try PolyRat.fromI64Slice(alloc, &.{ 0, 1, -2, 3, -1 });
        defer f.deinit(alloc);
        var g = try PolyRat.fromI64Slice(alloc, &.{ 1, 2, -1, 3, -2, 1 });
        defer g.deinit(alloc);

        for ([_]struct { n: usize, name: []const u8, iters: usize }{
            .{ .n = 16, .name = "prat_inv_16", .iters = 21 },
            .{ .n = 64, .name = "prat_inv_64", .iters = 9 },
            .{ .n = 256, .name = "prat_inv_256", .iters = 5 },
        }) |cfg| {
            if (!shouldRun(filter, cfg.name)) continue;
            var times = try alloc.alloc(i128, cfg.iters);
            defer alloc.free(times);
            var chk: u64 = 0;
            for (0..cfg.iters + 1) |it| {
                const t0 = nowNs();
                var res = try g.invSeries(alloc, cfg.n);
                const t1 = nowNs();
                chk = polyRatHash(&res);
                res.deinit(alloc);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            try emitBench(io, alloc, cfg.name, times, chk);
        }

        for ([_]struct { n: usize, name: []const u8, iters: usize }{
            .{ .n = 16, .name = "prat_exp_16", .iters = 21 },
            .{ .n = 48, .name = "prat_exp_48", .iters = 9 },
            .{ .n = 128, .name = "prat_exp_128", .iters = 5 },
        }) |cfg| {
            if (!shouldRun(filter, cfg.name)) continue;
            var times = try alloc.alloc(i128, cfg.iters);
            defer alloc.free(times);
            var chk: u64 = 0;
            for (0..cfg.iters + 1) |it| {
                const t0 = nowNs();
                var res = try f.expSeries(alloc, cfg.n);
                const t1 = nowNs();
                chk = polyRatHash(&res);
                res.deinit(alloc);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            try emitBench(io, alloc, cfg.name, times, chk);
        }

        for ([_]struct { n: usize, name: []const u8, iters: usize }{
            .{ .n = 16, .name = "prat_log_16", .iters = 21 },
            .{ .n = 64, .name = "prat_log_64", .iters = 9 },
        }) |cfg| {
            if (!shouldRun(filter, cfg.name)) continue;
            var times = try alloc.alloc(i128, cfg.iters);
            defer alloc.free(times);
            var chk: u64 = 0;
            for (0..cfg.iters + 1) |it| {
                const t0 = nowNs();
                var res = try g.logSeries(alloc, cfg.n);
                const t1 = nowNs();
                chk = polyRatHash(&res);
                res.deinit(alloc);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            try emitBench(io, alloc, cfg.name, times, chk);
        }

        for ([_]struct { n: usize, name: []const u8, iters: usize }{
            .{ .n = 16, .name = "prat_sqrt_16", .iters = 21 },
            .{ .n = 64, .name = "prat_sqrt_64", .iters = 9 },
        }) |cfg| {
            if (!shouldRun(filter, cfg.name)) continue;
            var times = try alloc.alloc(i128, cfg.iters);
            defer alloc.free(times);
            var chk: u64 = 0;
            for (0..cfg.iters + 1) |it| {
                const t0 = nowNs();
                var res = try g.sqrtSeries(alloc, cfg.n);
                const t1 = nowNs();
                chk = polyRatHash(&res);
                res.deinit(alloc);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            try emitBench(io, alloc, cfg.name, times, chk);
        }

        const SerKind = enum { sin, cos, tan, asin, atan, sinh, cosh, tanh };
        for ([_]struct { kind: SerKind, name: []const u8 }{
            .{ .kind = .sin, .name = "prat_sin_48" },
            .{ .kind = .cos, .name = "prat_cos_48" },
            .{ .kind = .tan, .name = "prat_tan_48" },
            .{ .kind = .asin, .name = "prat_asin_48" },
            .{ .kind = .atan, .name = "prat_atan_48" },
            .{ .kind = .sinh, .name = "prat_sinh_48" },
            .{ .kind = .cosh, .name = "prat_cosh_48" },
            .{ .kind = .tanh, .name = "prat_tanh_48" },
        }) |cfg| {
            if (!shouldRun(filter, cfg.name)) continue;
            var times: [9]i128 = undefined;
            var chk: u64 = 0;
            for (0..10) |it| {
                const t0 = nowNs();
                var res = switch (cfg.kind) {
                    .sin => try f.sinSeries(alloc, 48),
                    .cos => try f.cosSeries(alloc, 48),
                    .tan => try f.tanSeries(alloc, 48),
                    .asin => try f.asinSeries(alloc, 48),
                    .atan => try f.atanSeries(alloc, 48),
                    .sinh => try f.sinhSeries(alloc, 48),
                    .cosh => try f.coshSeries(alloc, 48),
                    .tanh => try f.tanhSeries(alloc, 48),
                };
                const t1 = nowNs();
                chk = polyRatHash(&res);
                res.deinit(alloc);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            try emitBench(io, alloc, cfg.name, &times, chk);
        }

        if (shouldRun(filter, "prat_compose_ser_32")) {
            var p = try g.invSeries(alloc, 32);
            defer p.deinit(alloc);
            var times: [9]i128 = undefined;
            var chk: u64 = 0;
            for (0..10) |it| {
                const t0 = nowNs();
                var res = try p.composeSeries(alloc, &f, 32);
                const t1 = nowNs();
                chk = polyRatHash(&res);
                res.deinit(alloc);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            try emitBench(io, alloc, "prat_compose_ser_32", &times, chk);
        }

        if (shouldRun(filter, "prat_revert_ser_24")) {
            var times: [9]i128 = undefined;
            var chk: u64 = 0;
            for (0..10) |it| {
                const t0 = nowNs();
                var res = try f.revertSeries(alloc, 24);
                const t1 = nowNs();
                chk = polyRatHash(&res);
                res.deinit(alloc);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            try emitBench(io, alloc, "prat_revert_ser_24", &times, chk);
        }

        if (shouldRun(filter, "prat_legendre_32")) {
            var times: [15]i128 = undefined;
            var chk: u64 = 0;
            for (0..16) |it| {
                const t0 = nowNs();
                var res = try PolyRat.legendreP(alloc, 32);
                const t1 = nowNs();
                chk = polyRatHash(&res);
                res.deinit(alloc);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            try emitBench(io, alloc, "prat_legendre_32", &times, chk);
        }

        if (shouldRun(filter, "prat_chebyshev_t_64")) {
            var times: [15]i128 = undefined;
            var chk: u64 = 0;
            for (0..16) |it| {
                const t0 = nowNs();
                var res = try PolyRat.chebyshevT(alloc, 64);
                const t1 = nowNs();
                chk = polyRatHash(&res);
                res.deinit(alloc);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            try emitBench(io, alloc, "prat_chebyshev_t_64", &times, chk);
        }
    }

    // =========================================================================
    // Layer 2: Sparse Multivariate Polynomials (MPolyInt)
    // =========================================================================
    for ([_]struct { nv: usize, nt: usize, max_e: u32, mul_name: []const u8, div_name: []const u8, seed: u64, iters: usize }{
        .{ .nv = 2, .nt = 20, .max_e = 8, .mul_name = "mpint_mul_2v_sm", .div_name = "mpint_divexact_2v_sm", .seed = 8101, .iters = 15 },
        .{ .nv = 3, .nt = 35, .max_e = 6, .mul_name = "mpint_mul_3v", .div_name = "mpint_divexact_3v", .seed = 8001, .iters = 11 },
        .{ .nv = 4, .nt = 60, .max_e = 5, .mul_name = "mpint_mul_4v_lg", .div_name = "mpint_divexact_4v_lg", .seed = 8201, .iters = 7 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.mul_name) and !shouldRun(filter, cfg.div_name)) continue;
        var rng = BenchRng.init(cfg.seed);
        const ca = try alloc.alloc(i64, cfg.nt);
        defer alloc.free(ca);
        const cb = try alloc.alloc(i64, cfg.nt);
        defer alloc.free(cb);
        const ea = try alloc.alloc(u32, cfg.nt * cfg.nv);
        defer alloc.free(ea);
        const eb = try alloc.alloc(u32, cfg.nt * cfg.nv);
        defer alloc.free(eb);
        for (0..cfg.nt) |i| {
            ca[i] = rng.nextI64Range(20);
            cb[i] = rng.nextI64Range(20);
            for (0..cfg.nv) |v| {
                ea[i * cfg.nv + v] = @intCast((rng.nextU64() >> 17) % cfg.max_e);
                eb[i * cfg.nv + v] = @intCast((rng.nextU64() >> 17) % cfg.max_e);
            }
        }
        var a = try MPolyInt.fromTermsI64(alloc, @intCast(cfg.nv), .degrevlex, ca, ea);
        defer a.deinit(alloc);
        var b = try MPolyInt.fromTermsI64(alloc, @intCast(cfg.nv), .degrevlex, cb, eb);
        defer b.deinit(alloc);
        var prod_ref = try a.mul(alloc, &b);
        defer prod_ref.deinit(alloc);

        var times = try alloc.alloc(i128, cfg.iters);
        defer alloc.free(times);
        var chk: u64 = 0;
        if (shouldRun(filter, cfg.mul_name)) {
            for (0..cfg.iters + 1) |it| {
                const t0 = nowNs();
                var p = try a.mul(alloc, &b);
                const t1 = nowNs();
                chk = mpolyIntHash(&p);
                p.deinit(alloc);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            try emitBench(io, alloc, cfg.mul_name, times, chk);
        }
        if (shouldRun(filter, cfg.div_name)) {
            for (0..cfg.iters + 1) |it| {
                const t0 = nowNs();
                var q = try prod_ref.divExact(alloc, &a);
                const t1 = nowNs();
                chk = mpolyIntHash(&q);
                q.deinit(alloc);
                if (it > 0) times[it - 1] = t1 - t0;
            }
            try emitBench(io, alloc, cfg.div_name, times, chk);
        }
    }

    if (shouldRun(filter, "mpint_gcd_2v")) {
        var g_base = try MPolyInt.fromTermsI64(alloc, 2, .degrevlex, &.{ 3, -2, 5, -1, 4 }, &.{ 3, 1, 1, 3, 2, 2, 1, 0, 0, 0 });
        defer g_base.deinit(alloc);
        var p1 = try MPolyInt.fromTermsI64(alloc, 2, .degrevlex, &.{ 2, 1, -3, 7 }, &.{ 3, 0, 1, 2, 0, 3, 0, 0 });
        defer p1.deinit(alloc);
        var p2 = try MPolyInt.fromTermsI64(alloc, 2, .degrevlex, &.{ 5, -4, 1, -2 }, &.{ 2, 1, 0, 3, 3, 0, 0, 0 });
        defer p2.deinit(alloc);
        var gp1 = try g_base.mul(alloc, &p1);
        defer gp1.deinit(alloc);
        var gp2 = try g_base.mul(alloc, &p2);
        defer gp2.deinit(alloc);
        var times: [11]i128 = undefined;
        var chk: u64 = 0;
        for (0..12) |it| {
            const t0 = nowNs();
            var g = try gp1.gcd(alloc, &gp2);
            const t1 = nowNs();
            chk = mpolyIntHash(&g);
            g.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "mpint_gcd_2v", &times, chk);
    }

    if (shouldRun(filter, "mpint_gcd_3v")) {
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
        var times: [11]i128 = undefined;
        var chk: u64 = 0;
        for (0..12) |it| {
            const t0 = nowNs();
            var g = try gp1.gcd(alloc, &gp2);
            const t1 = nowNs();
            chk = mpolyIntHash(&g);
            g.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "mpint_gcd_3v", &times, chk);
    }

    if (shouldRun(filter, "mpint_factor_2v")) {
        var mf1 = try MPolyInt.fromTermsI64(alloc, 2, .degrevlex, &.{ 1, -2, 3, 1 }, &.{ 2, 0, 1, 1, 0, 2, 0, 0 });
        defer mf1.deinit(alloc);
        var mf2 = try MPolyInt.fromTermsI64(alloc, 2, .degrevlex, &.{ 2, 1, -1, 5 }, &.{ 2, 1, 0, 2, 1, 0, 0, 0 });
        defer mf2.deinit(alloc);
        var mf3 = try MPolyInt.fromTermsI64(alloc, 2, .degrevlex, &.{ 1, 3, -2 }, &.{ 1, 0, 0, 1, 0, 0 });
        defer mf3.deinit(alloc);
        var m12 = try mf1.mul(alloc, &mf2);
        defer m12.deinit(alloc);
        var m123 = try m12.mul(alloc, &mf3);
        defer m123.deinit(alloc);
        var ftimes: [7]i128 = undefined;
        var chk: u64 = 0;
        for (0..8) |it| {
            const t0 = nowNs();
            var fac = try m123.factor(alloc);
            const t1 = nowNs();
            chk = fac.factors.len;
            fac.deinit(alloc);
            if (it > 0) ftimes[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, "mpint_factor_2v", &ftimes, chk);
    }

    if (shouldRun(filter, "mpint_factor_3v")) {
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
        var chk: u64 = 0;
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

    // =========================================================================
    // Layer 3: Exact Dense Matrices (MatMod, MatInt, MatRat)
    // =========================================================================
    for ([_]struct { n: usize, name: []const u8, iters: usize }{
        .{ .n = 32, .name = "matmod_mul_32", .iters = 15 },
        .{ .n = 64, .name = "matmod_mul_64", .iters = 9 },
        .{ .n = 128, .name = "matmod_mul_128", .iters = 5 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
        var rng = BenchRng.init(8601 + cfg.n);
        const da = try alloc.alloc(u64, cfg.n * cfg.n);
        defer alloc.free(da);
        const db = try alloc.alloc(u64, cfg.n * cfg.n);
        defer alloc.free(db);
        for (0..cfg.n * cfg.n) |i| {
            da[i] = rng.nextU64() % prime_p;
            db[i] = rng.nextU64() % prime_p;
        }
        var a = try MatMod.fromSlice(alloc, mod, cfg.n, cfg.n, da);
        defer a.deinit(alloc);
        var b = try MatMod.fromSlice(alloc, mod, cfg.n, cfg.n, db);
        defer b.deinit(alloc);
        var times = try alloc.alloc(i128, cfg.iters);
        defer alloc.free(times);
        var chk: u64 = 0;
        for (0..cfg.iters + 1) |it| {
            const t0 = nowNs();
            var prod = try a.mul(alloc, &b);
            const t1 = nowNs();
            chk = matModHash(&prod);
            prod.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    for ([_]struct { n: usize, name: []const u8, iters: usize }{
        .{ .n = 32, .name = "matmod_det_32", .iters = 15 },
        .{ .n = 64, .name = "matmod_det_64", .iters = 9 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
        var rng = BenchRng.init(8701 + cfg.n);
        const da = try alloc.alloc(u64, cfg.n * cfg.n);
        defer alloc.free(da);
        for (0..cfg.n * cfg.n) |i| da[i] = rng.nextU64() % prime_p;
        var a = try MatMod.fromSlice(alloc, mod, cfg.n, cfg.n, da);
        defer a.deinit(alloc);
        var times = try alloc.alloc(i128, cfg.iters);
        defer alloc.free(times);
        var chk: u64 = 0;
        for (0..cfg.iters + 1) |it| {
            const t0 = nowNs();
            const d = try a.det(alloc);
            const t1 = nowNs();
            chk = d;
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    for ([_]struct { n: usize, name: []const u8, iters: usize }{
        .{ .n = 16, .name = "matint_mul_16", .iters = 21 },
        .{ .n = 32, .name = "matint_mul_32", .iters = 11 },
        .{ .n = 64, .name = "matint_mul_64", .iters = 5 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
        var rng = BenchRng.init(8801 + cfg.n);
        const da = try alloc.alloc(i64, cfg.n * cfg.n);
        defer alloc.free(da);
        const db = try alloc.alloc(i64, cfg.n * cfg.n);
        defer alloc.free(db);
        for (0..cfg.n * cfg.n) |i| {
            da[i] = rng.nextI64Range(1000);
            db[i] = rng.nextI64Range(1000);
        }
        var a = try MatInt.fromI64Slice(alloc, cfg.n, cfg.n, da);
        defer a.deinit(alloc);
        var b = try MatInt.fromI64Slice(alloc, cfg.n, cfg.n, db);
        defer b.deinit(alloc);
        var times = try alloc.alloc(i128, cfg.iters);
        defer alloc.free(times);
        var chk: u64 = 0;
        for (0..cfg.iters + 1) |it| {
            const t0 = nowNs();
            var prod = try a.mul(alloc, &b);
            const t1 = nowNs();
            chk = matIntHash(&prod);
            prod.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    for ([_]struct { n: usize, name: []const u8, iters: usize }{
        .{ .n = 8, .name = "matint_det_8", .iters = 21 },
        .{ .n = 16, .name = "matint_det_16", .iters = 11 },
        .{ .n = 24, .name = "matint_det_24", .iters = 7 },
        .{ .n = 40, .name = "matint_det_40", .iters = 5 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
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
            chk = intModP(&d);
            d.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    for ([_]struct { n: usize, name: []const u8, iters: usize }{
        .{ .n = 12, .name = "matint_charpoly_12", .iters = 11 },
        .{ .n = 24, .name = "matint_charpoly_24", .iters = 5 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
        var rng = BenchRng.init(9201 + cfg.n);
        const entries = try alloc.alloc(i64, cfg.n * cfg.n);
        defer alloc.free(entries);
        for (0..cfg.n * cfg.n) |i| entries[i] = rng.nextI64Range(20);
        var m = try MatInt.fromI64Slice(alloc, cfg.n, cfg.n, entries);
        defer m.deinit(alloc);

        var times = try alloc.alloc(i128, cfg.iters);
        defer alloc.free(times);
        var chk: u64 = 0;
        for (0..cfg.iters + 1) |it| {
            const t0 = nowNs();
            var cp = try m.charPoly(alloc);
            const t1 = nowNs();
            chk = polyIntHash(&cp);
            cp.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    for ([_]struct { n: usize, name: []const u8, iters: usize }{
        .{ .n = 16, .name = "matint_rref_16", .iters = 11 },
        .{ .n = 24, .name = "matint_rref_24", .iters = 7 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
        const nc = cfg.n + 4;
        var rng = BenchRng.init(9301 + cfg.n);
        const entries = try alloc.alloc(i64, cfg.n * nc);
        defer alloc.free(entries);
        for (0..cfg.n * nc) |i| entries[i] = rng.nextI64Range(50);
        var m = try MatInt.fromI64Slice(alloc, cfg.n, nc, entries);
        defer m.deinit(alloc);

        const hmod = try Modulus.init(1_000_000_007);
        var times = try alloc.alloc(i128, cfg.iters);
        defer alloc.free(times);
        var chk: u64 = 0;
        for (0..cfg.iters + 1) |it| {
            const t0 = nowNs();
            var rr = try m.rref(alloc);
            const t1 = nowNs();
            const inv_den = try hmod.inv(intModP(&rr.den));
            var h: u64 = rr.rank;
            for (rr.num.data) |*v| h = h *% 1099511628211 ^ hmod.mul(intModP(v), inv_den);
            chk = h;
            rr.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    for ([_]struct { n: usize, name: []const u8, iters: usize, seed: u64 }{
        .{ .n = 8, .name = "matrat_solve_8", .iters = 15, .seed = 9508 },
        .{ .n = 12, .name = "matrat_solve_12", .iters = 11, .seed = 9501 },
        .{ .n = 24, .name = "matrat_solve_24", .iters = 7, .seed = 9524 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
        var rng = BenchRng.init(cfg.seed);
        const entries = try alloc.alloc(i64, cfg.n * cfg.n);
        defer alloc.free(entries);
        for (0..cfg.n * cfg.n) |i| entries[i] = rng.nextI64Range(50);
        const rhs_e = try alloc.alloc(i64, cfg.n);
        defer alloc.free(rhs_e);
        for (0..cfg.n) |i| rhs_e[i] = rng.nextI64Range(50);
        var m = try MatRat.fromI64Slice(alloc, cfg.n, cfg.n, entries);
        defer m.deinit(alloc);
        var rhs = try MatRat.fromI64Slice(alloc, cfg.n, 1, rhs_e);
        defer rhs.deinit(alloc);

        var times = try alloc.alloc(i128, cfg.iters);
        defer alloc.free(times);
        var chk: u64 = 0;
        for (0..cfg.iters + 1) |it| {
            const t0 = nowNs();
            var sol = try m.solve(alloc, &rhs);
            const t1 = nowNs();
            chk = switch (sol) {
                .unique => |*x| intModP(&x.den) ^ intModP(&x.num.data[0]),
                else => 0,
            };
            sol.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }

    for ([_]struct { n: usize, name: []const u8, iters: usize }{
        .{ .n = 8, .name = "matrat_hilbert_8", .iters = 11 },
        .{ .n = 10, .name = "matrat_hilbert_10", .iters = 9 },
        .{ .n = 14, .name = "matrat_hilbert_14", .iters = 5 },
    }) |cfg| {
        if (!shouldRun(filter, cfg.name)) continue;
        const entries = try alloc.alloc(Rational, cfg.n * cfg.n);
        @memset(entries, .zero);
        defer {
            for (entries) |*r| r.deinit(alloc);
            alloc.free(entries);
        }
        for (0..cfg.n) |r| {
            for (0..cfg.n) |c| {
                entries[r * cfg.n + c] = try Rational.initRatio(alloc, @as(i64, 1), @as(i64, @intCast(r + c + 1)));
            }
        }
        var m = try MatRat.fromRationalSlice(alloc, cfg.n, cfg.n, entries);
        defer m.deinit(alloc);
        const rhs_e = try alloc.alloc(i64, cfg.n);
        defer alloc.free(rhs_e);
        for (0..cfg.n) |i| rhs_e[i] = @intCast(i + 1);
        var rhs = try MatRat.fromI64Slice(alloc, cfg.n, 1, rhs_e);
        defer rhs.deinit(alloc);

        var times = try alloc.alloc(i128, cfg.iters);
        defer alloc.free(times);
        var chk: u64 = 0;
        for (0..cfg.iters + 1) |it| {
            const t0 = nowNs();
            var sol = try m.solve(alloc, &rhs);
            const t1 = nowNs();
            chk = switch (sol) {
                .unique => |*x| intModP(&x.den) ^ intModP(&x.num.data[0]),
                else => 0,
            };
            sol.deinit(alloc);
            if (it > 0) times[it - 1] = t1 - t0;
        }
        try emitBench(io, alloc, cfg.name, times, chk);
    }
}
