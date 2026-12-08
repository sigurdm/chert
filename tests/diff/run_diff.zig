// SPDX-License-Identifier: MIT OR Apache-2.0
//! Black-box differential test runner comparing `chert` against reference FLINT.
//!
//! Invoked via `zig build diff`.
//! - Generates deterministic boundary + PRNG test vectors covering Layer 0 (`Int`, `Rat`, `Mod`, `primes`).
//! - Runs `chert_driver` unconditionally (verifying zero leaks/crashes).
//! - Locates reference `libflint` via `--flint-prefix`, `$HOME/.local/opt/refflint`, `pkg-config flint`,
//!   or standard system paths.
//! - If `libflint` is absent: prints `SKIPPED (UNVERIFIED LOCALLY)` and exits non-zero if `--require-flint`.

const std = @import("std");
const Io = std.Io;
const Dir = Io.Dir;
const File = Io.File;
const Allocator = std.mem.Allocator;

fn fileExists(io: Io, path: []const u8) bool {
    Dir.cwd().access(io, path, .{}) catch return false;
    return true;
}

fn writeOut(io: Io, msg: []const u8) void {
    File.stdout().writeStreamingAll(io, msg) catch {};
}

fn writeErr(io: Io, msg: []const u8) void {
    File.stderr().writeStreamingAll(io, msg) catch {};
}

fn runCapture(
    alloc: Allocator,
    io: Io,
    env: *const std.process.Environ.Map,
    argv: []const []const u8,
) ![]u8 {
    var child = try std.process.spawn(io, .{
        .argv = argv,
        .environ_map = env,
        .stdin = .ignore,
        .stdout = .pipe,
        .stderr = .inherit,
    });

    var out_buf: std.ArrayList(u8) = .empty;
    errdefer out_buf.deinit(alloc);
    if (child.stdout) |*sout| {
        var rbuf: [16384]u8 = undefined;
        var reader = sout.readerStreaming(io, &rbuf);
        while (true) {
            var tmp: [4096]u8 = undefined;
            const n = reader.interface.readSliceShort(&tmp) catch break;
            if (n == 0) break;
            try out_buf.appendSlice(alloc, tmp[0..n]);
        }
        sout.close(io);
        child.stdout = null;
    }

    const term = try child.wait(io);
    if (!term.success()) return error.ChildFailed;
    return out_buf.toOwnedSlice(alloc);
}

fn appendRandInt(alloc: Allocator, buf: *std.ArrayList(u8), rng: std.Random, max_bits: usize) !void {
    const neg = rng.boolean();
    const bits = rng.uintAtMost(usize, max_bits);
    if (bits == 0) {
        try buf.append(alloc, '0');
        return;
    }
    if (neg) try buf.append(alloc, '-');
    // Generate decimal digits ~ bits * 0.301.
    const digits = @max(@as(usize, 1), (bits * 301) / 1000 + 1);
    try buf.append(alloc, '1' + rng.uintLessThan(u8, 9));
    for (1..digits) |_| {
        try buf.append(alloc, '0' + rng.uintLessThan(u8, 10));
    }
}

fn generateWorkload(alloc: Allocator, n_cases: usize) ![]u8 {
    var buf: std.ArrayList(u8) = .empty;
    errdefer buf.deinit(alloc);

    const boundaries = [_][]const u8{
        "0",
        "1",
        "-1",
        "2",
        "-2",
        "4611686018427387903", // 2^62 - 1
        "-4611686018427387904", // -2^62
        "4611686018427387904", // 2^62
        "-4611686018427387905", // -2^62 - 1
        "9223372036854775807", // 2^63 - 1
        "-9223372036854775808", // -2^63
        "18446744073709551615", // 2^64 - 1
        "18446744073709551616", // 2^64
        "-340282366920938463463374607431768211455",
        "340282366920938463463374607431768211457",
    };

    // Systematic Int boundary pairs
    for (boundaries) |a| {
        for (boundaries) |b| {
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "INT_ADD {s} {s}\n", .{ a, b }));
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "INT_SUB {s} {s}\n", .{ a, b }));
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "INT_MUL {s} {s}\n", .{ a, b }));
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "INT_GCD {s} {s}\n", .{ a, b }));
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "INT_LCM {s} {s}\n", .{ a, b }));
            if (!std.mem.eql(u8, b, "0")) {
                try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "INT_DIVREM_T {s} {s}\n", .{ a, b }));
                try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "INT_DIVREM_F {s} {s}\n", .{ a, b }));
            }
        }
        if (a[0] != '-') {
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "INT_SQRTREM {s}\n", .{a}));
        }
    }

    var prng = std.Random.DefaultPrng.init(0xC4E27_D1FF);
    const rng = prng.random();

    // Randomized Int cases
    for (0..n_cases) |_| {
        var a_s: std.ArrayList(u8) = .empty;
        var b_s: std.ArrayList(u8) = .empty;
        try appendRandInt(alloc, &a_s, rng, 256);
        try appendRandInt(alloc, &b_s, rng, 192);
        const a = a_s.items;
        const b = b_s.items;
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "INT_ADD {s} {s}\n", .{ a, b }));
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "INT_SUB {s} {s}\n", .{ a, b }));
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "INT_MUL {s} {s}\n", .{ a, b }));
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "INT_GCD {s} {s}\n", .{ a, b }));
        if (!std.mem.eql(u8, b, "0")) {
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "INT_DIVREM_T {s} {s}\n", .{ a, b }));
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "INT_DIVREM_F {s} {s}\n", .{ a, b }));
        }
        const e = rng.uintAtMost(u64, 15);
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "INT_POW {s} {d}\n", .{ a, e }));
        if (a[0] != '-') {
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "INT_SQRTREM {s}\n", .{a}));
        }
    }

    // Randomized Rat cases
    for (0..n_cases) |_| {
        var n1: std.ArrayList(u8) = .empty;
        var d1: std.ArrayList(u8) = .empty;
        var n2: std.ArrayList(u8) = .empty;
        var d2: std.ArrayList(u8) = .empty;
        try appendRandInt(alloc, &n1, rng, 160);
        try appendRandInt(alloc, &d1, rng, 128);
        try appendRandInt(alloc, &n2, rng, 160);
        try appendRandInt(alloc, &d2, rng, 128);
        const d1_nz = if (std.mem.eql(u8, d1.items, "0")) "1" else d1.items;
        const d2_nz = if (std.mem.eql(u8, d2.items, "0")) "1" else d2.items;
        const r1 = try std.fmt.allocPrint(alloc, "{s}/{s}", .{ n1.items, d1_nz });
        const r2 = try std.fmt.allocPrint(alloc, "{s}/{s}", .{ n2.items, d2_nz });
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "RAT_ADD {s} {s}\n", .{ r1, r2 }));
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "RAT_SUB {s} {s}\n", .{ r1, r2 }));
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "RAT_MUL {s} {s}\n", .{ r1, r2 }));
        if (!std.mem.eql(u8, n2.items, "0")) {
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "RAT_DIV {s} {s}\n", .{ r1, r2 }));
        }
        const pe: i64 = if (std.mem.eql(u8, n1.items, "0"))
            @intCast(rng.uintAtMost(u64, 6))
        else
            @as(i64, rng.intRangeAtMost(i64, -5, 5));
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "RAT_POW {s} {d}\n", .{ r1, pe }));
    }

    // Mod cases across 1-bit .. 64-bit moduli
    const mod_edges = [_]u64{
        1,
        2,
        3,
        12,
        65537,
        2147483647,
        (@as(u64, 1) << 62) - 57,
        (@as(u64, 1) << 63) - 25,
        (@as(u64, 1) << 63) + 1,
        std.math.maxInt(u64) - 58,
        std.math.maxInt(u64),
    };
    for (mod_edges) |m| {
        for (0..@max(@as(usize, 5), n_cases / 10)) |_| {
            const a = rng.int(u64);
            const b = rng.int(u64);
            const e = rng.int(u64);
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MOD_OPS {d} {d} {d} {d}\n", .{ m, a, b, e }));
        }
    }

    // Prime cases
    const prime_edges = [_]u64{
        0,
        1,
        2,
        3,
        4,
        561,
        341550071728321,
        2147483647,
        (@as(u64, 1) << 63) - 25,
        std.math.maxInt(u64) - 59,
        std.math.maxInt(u64) - 58,
        std.math.maxInt(u64),
    };
    for (prime_edges) |p| {
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PRIME {d}\n", .{p}));
    }
    for (0..n_cases) |_| {
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PRIME {d}\n", .{rng.int(u64)}));
    }

    // ---- Layer 1: Univariate Polynomials (Modular, Integer, Rational, Series, Orthogonal) ----
    const mod_primes = [_]u64{ 2, 3, 5, 17, 65537, (@as(u64, 1) << 62) - 57 };
    for (mod_primes) |p| {
        for (0..@max(@as(usize, 6), n_cases / 25)) |_| {
            const da = rng.uintAtMost(usize, 12);
            const db = rng.uintAtMost(usize, 10);
            var pa: std.ArrayList(u8) = .empty;
            var pb: std.ArrayList(u8) = .empty;
            try pa.append(alloc, '[');
            for (0..da) |i| {
                if (i > 0) try pa.append(alloc, ',');
                try pa.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}", .{rng.int(u64) % p}));
            }
            try pa.append(alloc, ']');
            try pb.append(alloc, '[');
            for (0..db) |i| {
                if (i > 0) try pb.append(alloc, ',');
                try pb.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}", .{rng.int(u64) % p}));
            }
            try pb.append(alloc, ']');
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PMOD_OPS {d} {s} {s}\n", .{ p, pa.items, pb.items }));
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PMOD_FACTOR {d} {s}\n", .{ p, pa.items }));
        }
    }

    // Integer polynomial ops & factoring (including structured products, cyclotomics, Swinnerton-Dyer)
    const int_poly_edges = [_][]const u8{
        "[]",
        "[0]",
        "[7]",
        "[-12]",
        "[0,1]",
        "[-1,0,1]",
        "[1,0,0,0,1]", // x^4 + 1 (Swinnerton-Dyer degree 4)
        "[1,0,-10,0,1]", // x^4 - 10x^2 + 1 (Swinnerton-Dyer degree 4)
        "[576,0,-960,0,352,0,-40,0,1]", // Swinnerton-Dyer degree 8 (splits mod EVERY prime!)
        "[-1,0,0,0,0,0,0,0,0,0,0,0,1]", // x^12 - 1 (6 cyclotomic factors)
        "[-1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1]", // x^15 - 1
        "[-36,0,49,0,-14,0,1]",
        "[0,0,-12,24,-12]",
        "[-6,11,-6,1]",
        "[6,-5,-2,1]",
        "[-3,5,2,-6,4]",
        "[12,-4,-15,5,3,-1]",
    };
    for (int_poly_edges) |f| {
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PINT_FACTOR {s}\n", .{f}));
        for (int_poly_edges[0..6]) |g| {
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PINT_OPS {s} {s}\n", .{ f, g }));
        }
    }
    // High-degree Karatsuba torture cases (deg 25..36 > karatsuba_threshold)
    for (0..8) |_| {
        const la = rng.intRangeAtMost(usize, 24, 36);
        const lb = rng.intRangeAtMost(usize, 22, 34);
        var pa: std.ArrayList(u8) = .empty;
        var pb: std.ArrayList(u8) = .empty;
        var ma: std.ArrayList(u8) = .empty;
        var mb: std.ArrayList(u8) = .empty;
        try pa.append(alloc, '[');
        try ma.append(alloc, '[');
        for (0..la) |i| {
            if (i > 0) {
                try pa.append(alloc, ',');
                try ma.append(alloc, ',');
            }
            const v = rng.intRangeAtMost(i64, -1000, 1000);
            try pa.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}", .{v}));
            try ma.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}", .{rng.int(u64) % 65537}));
        }
        try pa.append(alloc, ']');
        try ma.append(alloc, ']');
        try pb.append(alloc, '[');
        try mb.append(alloc, '[');
        for (0..lb) |i| {
            if (i > 0) {
                try pb.append(alloc, ',');
                try mb.append(alloc, ',');
            }
            const v = rng.intRangeAtMost(i64, -1000, 1000);
            try pb.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}", .{v}));
            try mb.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}", .{rng.int(u64) % 65537}));
        }
        try pb.append(alloc, ']');
        try mb.append(alloc, ']');
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PINT_OPS {s} {s}\n", .{ pa.items, pb.items }));
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PMOD_OPS 65537 {s} {s}\n", .{ ma.items, mb.items }));
    }
    for (0..@max(@as(usize, 20), n_cases / 10)) |_| {
        const la = rng.uintAtMost(usize, 8);
        const lb = rng.uintAtMost(usize, 7);
        var pa: std.ArrayList(u8) = .empty;
        var pb: std.ArrayList(u8) = .empty;
        try pa.append(alloc, '[');
        for (0..la) |i| {
            if (i > 0) try pa.append(alloc, ',');
            try pa.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}", .{rng.intRangeAtMost(i64, -20, 20)}));
        }
        try pa.append(alloc, ']');
        try pb.append(alloc, '[');
        for (0..lb) |i| {
            if (i > 0) try pb.append(alloc, ',');
            try pb.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}", .{rng.intRangeAtMost(i64, -20, 20)}));
        }
        try pb.append(alloc, ']');
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PINT_OPS {s} {s}\n", .{ pa.items, pb.items }));
        if (la <= 7) {
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PINT_FACTOR {s}\n", .{pa.items}));
        }
    }

    // Rational polynomial ops
    for (0..@max(@as(usize, 20), n_cases / 15)) |_| {
        const la = rng.uintAtMost(usize, 6);
        const lb = rng.uintAtMost(usize, 5);
        var pa: std.ArrayList(u8) = .empty;
        var pb: std.ArrayList(u8) = .empty;
        try pa.append(alloc, '[');
        for (0..la) |i| {
            if (i > 0) try pa.append(alloc, ',');
            const n_c = rng.intRangeAtMost(i64, -15, 15);
            const d_c = rng.intRangeAtMost(i64, 1, 12);
            try pa.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}/{d}", .{ n_c, d_c }));
        }
        try pa.append(alloc, ']');
        try pb.append(alloc, '[');
        for (0..lb) |i| {
            if (i > 0) try pb.append(alloc, ',');
            const n_c = rng.intRangeAtMost(i64, -15, 15);
            const d_c = rng.intRangeAtMost(i64, 1, 12);
            try pb.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}/{d}", .{ n_c, d_c }));
        }
        try pb.append(alloc, ']');
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PRAT_OPS {s} {s}\n", .{ pa.items, pb.items }));
    }

    // Power series & orthogonal polynomials
    const series_zero = [_][]const u8{ "[0,1]", "[0,1/2,-1/3,2/5]", "[0,-2,3/4,0,-1/7]" };
    const series_one = [_][]const u8{ "[1,1]", "[1,2/3,-1/5,3/7]", "[1,-1/2,0,5/6]" };
    const series_inv = [_][]const u8{ "[2,1]", "[-3/4,1/2,-5/6,1]" };
    for ([_]usize{ 0, 1, 2, 5, 10 }) |n| {
        for (series_zero) |f| {
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PRAT_SERIES EXP {d} {s}\n", .{ n, f }));
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PRAT_SERIES SIN {d} {s}\n", .{ n, f }));
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PRAT_SERIES COS {d} {s}\n", .{ n, f }));
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PRAT_SERIES TAN {d} {s}\n", .{ n, f }));
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PRAT_SERIES ASIN {d} {s}\n", .{ n, f }));
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PRAT_SERIES ATAN {d} {s}\n", .{ n, f }));
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PRAT_SERIES SINH {d} {s}\n", .{ n, f }));
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PRAT_SERIES COSH {d} {s}\n", .{ n, f }));
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PRAT_SERIES TANH {d} {s}\n", .{ n, f }));
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PRAT_SERIES REVERT {d} {s}\n", .{ n, f }));
        }
        for (series_one) |f| {
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PRAT_SERIES LOG {d} {s}\n", .{ n, f }));
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PRAT_SERIES SQRT {d} {s}\n", .{ n, f }));
        }
        if (n >= 1) {
            for (series_inv) |f| {
                try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PRAT_SERIES INV {d} {s}\n", .{ n, f }));
            }
        }
    }
    for (0..12) |n| {
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PRAT_ORTHO LEGENDRE {d}\n", .{n}));
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PRAT_ORTHO LAGUERRE {d}\n", .{n}));
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "PRAT_ORTHO CHEBYSHEV_U {d}\n", .{n}));
    }
    // Modular CRT resultant (deg 10..12) + PINT_EXTRA (lcm, taylor_shift, reverse, mullow)
    try buf.appendSlice(alloc, "PINT_OPS [1,-2,3,-1,2,0,-3,1,2,-1,1] [-1,1,0,2,-1,3,-2,1,0,1,2]\n");
    try buf.appendSlice(alloc, "PINT_OPS [2,-3,0,5,-7,1,4,-2,3,-1,6,-4,2] [3,1,-4,2,-5,0,7,-3,1,2,-1,5,3]\n");
    try buf.appendSlice(alloc, "PINT_EXTRA [-6,11,-6,1] [2,-3,1] 2 4\n");
    try buf.appendSlice(alloc, "PINT_EXTRA [0,0,5,-2,1] [0,3,-6,3] -3 3\n");
    try buf.appendSlice(alloc, "PINT_EXTRA [] [1,2,3] 5 2\n");

    // ---- Layer 2: Sparse Multivariate Polynomials (LEX, DEGLEX, DEGREVLEX) ----
    const mp_orders = [_][]const u8{ "LEX", "DEGLEX", "DEGREVLEX" };
    // Structured cases with non-trivial multivariate GCDs (2 and 3 variables)
    const mp3_pairs = [_][2][]const u8{
        .{ "{6:3,0,0;3:2,1,0;-3:1,2,0;-6:1,0,2;3:0,1,2}", "{-9:2,1,0;9:1,2,0;-3:1,0,1;3:0,1,1}" },
        .{ "{2:2,0,0;-2:0,2,0}", "{3:2,0,0;-6:1,1,0;3:0,2,0}" }, // 2(x-y)(x+y) & 3(x-y)^2
        .{ "{1:2,1,0;-1:0,1,2;1:1,2,0;-1:0,2,1}", "{1:1,1,0;-1:0,1,1}" },
        .{ "{}", "{5:1,2,0;-3:0,0,1}" },
        .{ "{4:2,1,1;-4:1,2,1;4:1,1,2}", "{-6:3,0,1;6:2,1,1;-6:2,0,2}" },
    };
    for (mp_orders) |ord_s| {
        for (mp3_pairs) |pair| {
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MPINT_OPS 3 {s} {s} {s}\n", .{ ord_s, pair[0], pair[1] }));
            if (!std.mem.eql(u8, pair[1], "{}")) {
                try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MPINT_DIVEXACT 3 {s} {s} {s}\n", .{ ord_s, pair[0], pair[1] }));
            }
        }
        // Random 2-var and 3-var integer & rational mpolys
        for (0..@max(@as(usize, 10), n_cases / 40)) |_| {
            const nv: usize = if (rng.boolean()) 2 else 3;
            var pa: std.ArrayList(u8) = .empty;
            var pb: std.ArrayList(u8) = .empty;
            var qa: std.ArrayList(u8) = .empty;
            var qb: std.ArrayList(u8) = .empty;
            const ta = rng.intRangeAtMost(usize, 1, 5);
            const tb = rng.intRangeAtMost(usize, 1, 5);
            try pa.append(alloc, '{');
            try qa.append(alloc, '{');
            for (0..ta) |ti| {
                if (ti > 0) {
                    try pa.append(alloc, ';');
                    try qa.append(alloc, ';');
                }
                const c = rng.intRangeAtMost(i64, -9, 9);
                const d = rng.intRangeAtMost(i64, 1, 7);
                try pa.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}:", .{c}));
                try qa.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}/{d}:", .{ c, d }));
                for (0..nv) |v| {
                    if (v > 0) {
                        try pa.append(alloc, ',');
                        try qa.append(alloc, ',');
                    }
                    const e = rng.uintAtMost(u64, 3);
                    const es = try std.fmt.allocPrint(alloc, "{d}", .{e});
                    try pa.appendSlice(alloc, es);
                    try qa.appendSlice(alloc, es);
                }
            }
            try pa.append(alloc, '}');
            try qa.append(alloc, '}');

            try pb.append(alloc, '{');
            try qb.append(alloc, '{');
            for (0..tb) |ti| {
                if (ti > 0) {
                    try pb.append(alloc, ';');
                    try qb.append(alloc, ';');
                }
                const c = rng.intRangeAtMost(i64, -9, 9);
                const d = rng.intRangeAtMost(i64, 1, 7);
                try pb.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}:", .{c}));
                try qb.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}/{d}:", .{ c, d }));
                for (0..nv) |v| {
                    if (v > 0) {
                        try pb.append(alloc, ',');
                        try qb.append(alloc, ',');
                    }
                    const e = rng.uintAtMost(u64, 3);
                    const es = try std.fmt.allocPrint(alloc, "{d}", .{e});
                    try pb.appendSlice(alloc, es);
                    try qb.appendSlice(alloc, es);
                }
            }
            try pb.append(alloc, '}');
            try qb.append(alloc, '}');

            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MPINT_OPS {d} {s} {s} {s}\n", .{ nv, ord_s, pa.items, pb.items }));
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MPRAT_OPS {d} {s} {s} {s}\n", .{ nv, ord_s, qa.items, qb.items }));
            if (nv <= 3 and ta <= 4 and tb <= 4) {
                try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MPINT_FACTOR_PROD {d} {s} {s} {s}\n", .{ nv, ord_s, pa.items, pb.items }));
            }
        }
        // Adversarial multivariate factorizations (classic + non-monic + 3-var + constant/zero)
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MPINT_FACTOR 2 {s} {{}}\n", .{ord_s}));
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MPINT_FACTOR 2 {s} {{-42:0,0}}\n", .{ord_s}));
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MPINT_FACTOR 2 {s} {{1:3,0;-1:0,3}}\n", .{ord_s}));
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MPINT_FACTOR 2 {s} {{1:4,0;-1:0,4}}\n", .{ord_s}));
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MPINT_FACTOR 3 {s} {{1:3,0,0;1:0,3,0;1:0,0,3;-3:1,1,1}}\n", .{ord_s}));
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MPINT_FACTOR_PROD 2 {s} {{2:1,1;3:1,0;-1:0,1;1:0,0}} {{3:2,1;-2:0,2;5:0,0}}\n", .{ord_s}));
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MPINT_FACTOR 2 {s} {{1:2,0;1:0,2;1:0,0}}\n", .{ord_s}));
        // Randomized 2-var and 3-var composite multivariate factorizations
        for (0..@max(@as(usize, 15), n_cases / 25)) |_| {
            const fnv: usize = if (rng.boolean()) 2 else 3;
            const t1 = rng.intRangeAtMost(usize, 2, 4);
            const t2 = rng.intRangeAtMost(usize, 2, 4);
            var f1: std.ArrayList(u8) = .empty;
            var f2: std.ArrayList(u8) = .empty;
            try f1.append(alloc, '{');
            for (0..t1) |ti| {
                if (ti > 0) try f1.append(alloc, ';');
                const c = rng.intRangeAtMost(i64, -7, 7);
                try f1.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}:", .{c}));
                for (0..fnv) |v| {
                    if (v > 0) try f1.append(alloc, ',');
                    try f1.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}", .{rng.uintAtMost(u64, 2)}));
                }
            }
            try f1.append(alloc, '}');
            try f2.append(alloc, '{');
            for (0..t2) |ti| {
                if (ti > 0) try f2.append(alloc, ';');
                const c = rng.intRangeAtMost(i64, -7, 7);
                try f2.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}:", .{c}));
                for (0..fnv) |v| {
                    if (v > 0) try f2.append(alloc, ',');
                    try f2.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}", .{rng.uintAtMost(u64, 2)}));
                }
            }
            try f2.append(alloc, '}');
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MPINT_FACTOR_PROD {d} {s} {s} {s}\n", .{ fnv, ord_s, f1.items, f2.items }));
        }
        // High-coefficient 2-var GCD case (forces recursive PRS fallback past gcdheu bit cap!)
        try buf.appendSlice(alloc, try std.fmt.allocPrint(
            alloc,
            "MPINT_OPS 2 {s} {{1234567890123456789012345678901:2,0;-1234567890123456789012345678901:0,2}} {{1234567890123456789012345678901:2,0;-2469135780246913578024691357802:1,1;1234567890123456789012345678901:0,2}}\n",
            .{ord_s},
        ));
    }

    // ---- Layer 3: Exact Matrices (Modular, Integer, Rational, Solve) ----
    // Hilbert matrices (n = 3, 4, 5, 6) — ill-conditioned rational stress test!
    for ([_]usize{ 3, 4, 5, 6 }) |hn| {
        var hm: std.ArrayList(u8) = .empty;
        var hr: std.ArrayList(u8) = .empty;
        try hm.append(alloc, '[');
        try hr.append(alloc, '[');
        for (0..hn) |r| {
            if (r > 0) {
                try hm.append(alloc, ';');
                try hr.append(alloc, ';');
            }
            for (0..hn) |c| {
                if (c > 0) try hm.append(alloc, ',');
                try hm.appendSlice(alloc, try std.fmt.allocPrint(alloc, "1/{d}", .{r + c + 1}));
            }
            try hr.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}", .{r + 1}));
        }
        try hm.append(alloc, ']');
        try hr.append(alloc, ']');
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MATRAT_SQ {d} {s} {s}\n", .{ hn, hm.items, hm.items }));
        try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MATRAT_SOLVE {d} 1 {s} {s}\n", .{ hn, hm.items, hr.items }));
    }
    // Singular & rank-deficient matrix stress tests
    try buf.appendSlice(alloc, "MATINT_SQ 4 [1,2,3,4;2,4,6,8;1,0,1,0;3,4,7,8] [0,0,0,0;0,0,0,0;0,0,0,0;0,0,0,0]\n");
    try buf.appendSlice(alloc, "MATRAT_SQ 4 [1/2,1,3/2,2;1,2,3,4;1/3,0,1/3,0;5/6,1,11/6,2] [1,0,0,0;0,1,0,0;0,0,1,0;0,0,0,1]\n");
    try buf.appendSlice(alloc, "MATRAT_SOLVE 4 1 [1/2,1,3/2,2;1,2,3,4;1/3,0,1/3,0;5/6,1,11/6,2] [1;2;3;4]\n");
    const mat_primes = [_]u64{ 2, 5, 101, 65537 };
    for (mat_primes) |p| {
        for ([_]usize{ 1, 2, 3, 4, 5 }) |n| {
            for (0..4) |_| {
                var ma: std.ArrayList(u8) = .empty;
                var mb: std.ArrayList(u8) = .empty;
                try ma.append(alloc, '[');
                try mb.append(alloc, '[');
                for (0..n) |r| {
                    if (r > 0) {
                        try ma.append(alloc, ';');
                        try mb.append(alloc, ';');
                    }
                    for (0..n) |c| {
                        if (c > 0) {
                            try ma.append(alloc, ',');
                            try mb.append(alloc, ',');
                        }
                        try ma.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}", .{rng.int(u64) % p}));
                        try mb.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}", .{rng.int(u64) % p}));
                    }
                }
                try ma.append(alloc, ']');
                try mb.append(alloc, ']');
                try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MATMOD_SQ {d} {d} {s} {s}\n", .{ p, n, ma.items, mb.items }));
            }
        }
    }

    for ([_]usize{ 1, 2, 3, 4, 5 }) |n| {
        for (0..@max(@as(usize, 6), n_cases / 50)) |_| {
            var ma: std.ArrayList(u8) = .empty;
            var mb: std.ArrayList(u8) = .empty;
            var qa: std.ArrayList(u8) = .empty;
            var qb: std.ArrayList(u8) = .empty;
            var qr: std.ArrayList(u8) = .empty;
            try ma.append(alloc, '[');
            try mb.append(alloc, '[');
            try qa.append(alloc, '[');
            try qb.append(alloc, '[');
            try qr.append(alloc, '[');
            for (0..n) |r| {
                if (r > 0) {
                    try ma.append(alloc, ';');
                    try mb.append(alloc, ';');
                    try qa.append(alloc, ';');
                    try qb.append(alloc, ';');
                    try qr.append(alloc, ';');
                }
                for (0..n) |c| {
                    if (c > 0) {
                        try ma.append(alloc, ',');
                        try mb.append(alloc, ',');
                        try qa.append(alloc, ',');
                        try qb.append(alloc, ',');
                    }
                    const va = rng.intRangeAtMost(i64, -12, 12);
                    const vb = rng.intRangeAtMost(i64, -12, 12);
                    const da = rng.intRangeAtMost(i64, 1, 7);
                    const db = rng.intRangeAtMost(i64, 1, 7);
                    try ma.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}", .{va}));
                    try mb.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}", .{vb}));
                    try qa.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}/{d}", .{ va, da }));
                    try qb.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}/{d}", .{ vb, db }));
                }
                for (0..2) |c| {
                    if (c > 0) try qr.append(alloc, ',');
                    const vr = rng.intRangeAtMost(i64, -10, 10);
                    const dr = rng.intRangeAtMost(i64, 1, 5);
                    try qr.appendSlice(alloc, try std.fmt.allocPrint(alloc, "{d}/{d}", .{ vr, dr }));
                }
            }
            try ma.append(alloc, ']');
            try mb.append(alloc, ']');
            try qa.append(alloc, ']');
            try qb.append(alloc, ']');
            try qr.append(alloc, ']');

            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MATINT_SQ {d} {s} {s}\n", .{ n, ma.items, mb.items }));
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MATRAT_SQ {d} {s} {s}\n", .{ n, qa.items, qb.items }));
            try buf.appendSlice(alloc, try std.fmt.allocPrint(alloc, "MATRAT_SOLVE {d} 2 {s} {s}\n", .{ n, qa.items, qr.items }));
        }
    }

    return buf.toOwnedSlice(alloc);
}

const FlintConfig = struct {
    include_dir: ?[]const u8,
    lib_dir: ?[]const u8,
};

fn findFlint(
    alloc: Allocator,
    io: Io,
    env: *const std.process.Environ.Map,
    explicit_prefix: ?[]const u8,
) ?FlintConfig {
    if (explicit_prefix) |pfx| {
        const hdr = std.fmt.allocPrint(alloc, "{s}/include/flint/flint.h", .{pfx}) catch return null;
        if (fileExists(io, hdr)) {
            return .{
                .include_dir = std.fmt.allocPrint(alloc, "{s}/include", .{pfx}) catch null,
                .lib_dir = std.fmt.allocPrint(alloc, "{s}/lib", .{pfx}) catch null,
            };
        }
    }
    if (env.get("HOME")) |home| {
        const pfx = std.fmt.allocPrint(alloc, "{s}/.local/opt/refflint", .{home}) catch return null;
        const hdr = std.fmt.allocPrint(alloc, "{s}/include/flint/flint.h", .{pfx}) catch return null;
        if (fileExists(io, hdr)) {
            return .{
                .include_dir = std.fmt.allocPrint(alloc, "{s}/include", .{pfx}) catch null,
                .lib_dir = std.fmt.allocPrint(alloc, "{s}/lib", .{pfx}) catch null,
            };
        }
    }
    const sys_headers = [_][]const u8{
        "/usr/include/flint/flint.h",
        "/usr/local/include/flint/flint.h",
        "/opt/homebrew/include/flint/flint.h",
    };
    const sys_inc = [_][]const u8{ "/usr/include", "/usr/local/include", "/opt/homebrew/include" };
    const sys_lib = [_][]const u8{ "/usr/lib", "/usr/local/lib", "/opt/homebrew/lib" };
    for (sys_headers, 0..) |h, i| {
        if (fileExists(io, h)) {
            return .{ .include_dir = sys_inc[i], .lib_dir = sys_lib[i] };
        }
    }
    return null;
}

pub fn main(init: std.process.Init) !void {
    const alloc = init.arena.allocator();
    const io = init.io;
    const env = init.environ_map;

    var arg_it = try init.minimal.args.iterateAllocator(alloc);
    defer arg_it.deinit();
    _ = arg_it.skip();

    var chert_driver_path: ?[]const u8 = null;
    var flint_oracle_src: ?[]const u8 = null;
    var flint_prefix: ?[]const u8 = null;
    var require_flint: bool = false;
    var n_cases: usize = 500;

    while (arg_it.next()) |arg| {
        if (std.mem.startsWith(u8, arg, "--chert-driver=")) {
            chert_driver_path = arg["--chert-driver=".len..];
        } else if (std.mem.startsWith(u8, arg, "--flint-oracle-src=")) {
            flint_oracle_src = arg["--flint-oracle-src=".len..];
        } else if (std.mem.startsWith(u8, arg, "--flint-prefix=")) {
            const p = arg["--flint-prefix=".len..];
            if (p.len > 0) flint_prefix = p;
        } else if (std.mem.eql(u8, arg, "--require-flint")) {
            require_flint = true;
        } else if (std.mem.startsWith(u8, arg, "--cases=")) {
            n_cases = try std.fmt.parseInt(usize, arg["--cases=".len..], 10);
        }
    }

    const driver = chert_driver_path orelse {
        writeErr(io, "run_diff: missing --chert-driver=<path>\n");
        std.process.exit(2);
    };
    const oracle_src = flint_oracle_src orelse {
        writeErr(io, "run_diff: missing --flint-oracle-src=<path>\n");
        std.process.exit(2);
    };

    const workload = try generateWorkload(alloc, n_cases);
    const line_count = std.mem.count(u8, workload, "\n");
    writeOut(io, try std.fmt.allocPrint(io_alloc: {
        break :io_alloc alloc;
    }, "Running chert_driver over {d} differential test cases...\n", .{line_count}));

    const workload_path = ".zig-cache/chert-diff-workload.txt";
    {
        var wf = try Dir.cwd().createFile(io, workload_path, .{});
        defer wf.close(io);
        try wf.writeStreamingAll(io, workload);
    }

    const chert_out = try runCapture(alloc, io, env, &.{ driver, workload_path });
    const chert_lines = std.mem.count(u8, chert_out, "\n");
    if (chert_lines != line_count) {
        writeErr(io, try std.fmt.allocPrint(
            alloc,
            "FAIL: chert_driver emitted {d} lines, expected {d}\n",
            .{ chert_lines, line_count },
        ));
        std.process.exit(1);
    }

    const flint_cfg = findFlint(alloc, io, env, flint_prefix) orelse {
        writeOut(
            io,
            "SKIPPED (UNVERIFIED LOCALLY): reference libflint not found " ++
                "(pass -Dflint-prefix=<dir> or install libflint-dev)\n",
        );
        if (require_flint) {
            writeErr(io, "FAIL: -Drequire-flint=true was set but libflint is unavailable\n");
            std.process.exit(1);
        }
        return;
    };

    // Compile flint_oracle.c into .zig-cache/chert-flint-oracle
    const oracle_bin = ".zig-cache/chert-flint-oracle";
    var cc_argv: std.ArrayList([]const u8) = .empty;
    try cc_argv.appendSlice(alloc, &.{ "zig", "cc", "-std=c99", "-O2", oracle_src, "-o", oracle_bin });
    if (flint_cfg.include_dir) |inc| {
        try cc_argv.append(alloc, try std.fmt.allocPrint(alloc, "-I{s}", .{inc}));
    }
    if (flint_cfg.lib_dir) |lib| {
        try cc_argv.append(alloc, try std.fmt.allocPrint(alloc, "-L{s}", .{lib}));
        try cc_argv.append(alloc, try std.fmt.allocPrint(alloc, "-Wl,-rpath,{s}", .{lib}));
    }
    if (env.get("HOME")) |home| {
        const refgmp_inc = try std.fmt.allocPrint(alloc, "{s}/.local/opt/refgmp/include", .{home});
        const refgmp_lib = try std.fmt.allocPrint(alloc, "{s}/.local/opt/refgmp/lib", .{home});
        if (fileExists(io, refgmp_inc)) {
            try cc_argv.append(alloc, try std.fmt.allocPrint(alloc, "-I{s}", .{refgmp_inc}));
        }
        if (fileExists(io, refgmp_lib)) {
            try cc_argv.append(alloc, try std.fmt.allocPrint(alloc, "-L{s}", .{refgmp_lib}));
            try cc_argv.append(alloc, try std.fmt.allocPrint(alloc, "-Wl,-rpath,{s}", .{refgmp_lib}));
        }
    }
    try cc_argv.appendSlice(alloc, &.{ "-lflint", "-lmpfr", "-lgmp", "-lm" });

    var cc_child = try std.process.spawn(io, .{
        .argv = cc_argv.items,
        .environ_map = env,
        .stdin = .ignore,
        .stdout = .inherit,
        .stderr = .inherit,
    });
    const cc_term = try cc_child.wait(io);
    if (!cc_term.success()) {
        writeErr(io, "FAIL: failed to compile tests/diff/flint_oracle.c against reference FLINT\n");
        std.process.exit(1);
    }

    const flint_out = try runCapture(alloc, io, env, &.{ oracle_bin, workload_path });

    var in_it = std.mem.splitScalar(u8, workload, '\n');
    var c_it = std.mem.splitScalar(u8, chert_out, '\n');
    var f_it = std.mem.splitScalar(u8, flint_out, '\n');
    var idx: usize = 0;
    var mismatches: usize = 0;

    while (in_it.next()) |cmd| {
        if (cmd.len == 0) continue;
        idx += 1;
        const c_line = c_it.next() orelse "<EOF>";
        const f_line = f_it.next() orelse "<EOF>";
        if (!std.mem.eql(u8, c_line, f_line)) {
            mismatches += 1;
            if (mismatches <= 10) {
                writeErr(io, try std.fmt.allocPrint(
                    alloc,
                    "MISMATCH #{d} [{s}]:\n  chert: {s}\n  flint: {s}\n",
                    .{ idx, cmd, c_line, f_line },
                ));
            }
        }
    }

    if (mismatches > 0) {
        writeErr(io, try std.fmt.allocPrint(
            alloc,
            "FAIL: {d} / {d} differential mismatches vs FLINT\n",
            .{ mismatches, idx },
        ));
        std.process.exit(1);
    }

    writeOut(io, try std.fmt.allocPrint(
        alloc,
        "PASS: {d} / {d} black-box differential cases matched reference FLINT\n",
        .{ idx, idx },
    ));
}
