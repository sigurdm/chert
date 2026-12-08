// SPDX-License-Identifier: MIT OR Apache-2.0
//! Black-box benchmark runner comparing `chert` vs. reference FLINT 3.1.3 side-by-side.

const std = @import("std");
const Allocator = std.mem.Allocator;
const Io = std.Io;
const Dir = std.Io.Dir;

const BenchRow = struct {
    name: []const u8,
    us: f64,
    checksum: u64,
};

fn writeOut(io: Io, msg: []const u8) void {
    var buf: [512]u8 = undefined;
    var w = Io.File.stdout().writer(io, &buf);
    w.interface.writeAll(msg) catch {};
    w.interface.flush() catch {};
}

fn fileExists(io: Io, path: []const u8) bool {
    Dir.cwd().access(io, path, .{}) catch return false;
    return true;
}

fn runCapture(alloc: Allocator, io: Io, env: *const std.process.Environ.Map, argv: []const []const u8) ![]u8 {
    const res = try std.process.run(alloc, io, .{
        .argv = argv,
        .environ_map = env,
        .stdout_limit = .limited(4 * 1024 * 1024),
        .stderr_limit = .limited(1024 * 1024),
    });
    if (res.term != .exited or res.term.exited != 0) {
        writeOut(io, res.stderr);
        return error.CommandFailed;
    }
    alloc.free(res.stderr);
    return res.stdout;
}

fn parseRows(alloc: Allocator, text: []const u8) ![]BenchRow {
    var list: std.ArrayList(BenchRow) = .empty;
    var lines = std.mem.splitScalar(u8, text, '\n');
    while (lines.next()) |line| {
        if (!std.mem.startsWith(u8, line, "BENCH ")) continue;
        var tok = std.mem.tokenizeScalar(u8, line, ' ');
        _ = tok.next(); // "BENCH"
        const name = tok.next() orelse continue;
        const us_s = tok.next() orelse continue;
        const chk_s = tok.next() orelse continue;
        try list.append(alloc, .{
            .name = name,
            .us = try std.fmt.parseFloat(f64, us_s),
            .checksum = try std.fmt.parseInt(u64, chk_s, 10),
        });
    }
    return list.toOwnedSlice(alloc);
}

pub fn main(init: std.process.Init) !void {
    const alloc = init.arena.allocator();
    const io = init.io;
    const env = init.environ_map;

    var arg_it = try init.minimal.args.iterateAllocator(alloc);
    defer arg_it.deinit();
    _ = arg_it.skip();

    var chert_bench_path: ?[]const u8 = null;
    var flint_bench_src: ?[]const u8 = null;
    var filter: ?[]const u8 = null;
    while (arg_it.next()) |arg| {
        if (std.mem.startsWith(u8, arg, "--chert-bench=")) {
            chert_bench_path = arg["--chert-bench=".len..];
        } else if (std.mem.startsWith(u8, arg, "--flint-bench-src=")) {
            flint_bench_src = arg["--flint-bench-src=".len..];
        } else if (std.mem.startsWith(u8, arg, "--filter=")) {
            filter = arg["--filter=".len..];
        }
    }

    var chert_argv: std.ArrayList([]const u8) = .empty;
    try chert_argv.append(alloc, chert_bench_path.?);
    if (filter) |f| try chert_argv.append(alloc, try std.fmt.allocPrint(alloc, "--filter={s}", .{f}));
    const chert_out = try runCapture(alloc, io, env, chert_argv.items);
    const chert_rows = try parseRows(alloc, chert_out);

    var flint_rows: ?[]BenchRow = null;
    if (env.get("HOME")) |home| {
        const flint_pfx = try std.fmt.allocPrint(alloc, "{s}/.local/opt/refflint", .{home});
        const gmp_pfx = try std.fmt.allocPrint(alloc, "{s}/.local/opt/refgmp", .{home});
        const hdr = try std.fmt.allocPrint(alloc, "{s}/include/flint/flint.h", .{flint_pfx});
        if (fileExists(io, hdr)) {
            const flint_bin = ".zig-cache/chert-flint-bench";
            const inc_f = try std.fmt.allocPrint(alloc, "-I{s}/include", .{flint_pfx});
            const lib_f = try std.fmt.allocPrint(alloc, "-L{s}/lib", .{flint_pfx});
            const rpath_f = try std.fmt.allocPrint(alloc, "-Wl,-rpath,{s}/lib", .{flint_pfx});
            const inc_g = try std.fmt.allocPrint(alloc, "-I{s}/include", .{gmp_pfx});
            const lib_g = try std.fmt.allocPrint(alloc, "-L{s}/lib", .{gmp_pfx});
            const rpath_g = try std.fmt.allocPrint(alloc, "-Wl,-rpath,{s}/lib", .{gmp_pfx});

            _ = try runCapture(alloc, io, env, &.{
                "zig",
                "cc",
                "-O3",
                "-std=c99",
                inc_f,
                inc_g,
                flint_bench_src.?,
                lib_f,
                lib_g,
                rpath_f,
                rpath_g,
                "-lflint",
                "-lmpfr",
                "-lgmp",
                "-lm",
                "-o",
                flint_bin,
            });
            var flint_argv: std.ArrayList([]const u8) = .empty;
            try flint_argv.append(alloc, flint_bin);
            if (filter) |f| try flint_argv.append(alloc, try std.fmt.allocPrint(alloc, "--filter={s}", .{f}));
            const flint_out = try runCapture(alloc, io, env, flint_argv.items);
            flint_rows = try parseRows(alloc, flint_out);
        }
    }

    writeOut(io, "\nBenchmark                |   chert (us) |   FLINT (us) | ratio (chert/FLINT) | checksum\n");
    writeOut(io, "-------------------------+--------------+--------------+---------------------+---------\n");
    var log_ratio_sum: f64 = 0.0;
    var ratio_count: usize = 0;
    var over_15: usize = 0;
    var under_or_eq_15: usize = 0;

    for (chert_rows, 0..) |row, i| {
        if (flint_rows) |frows| {
            if (i >= frows.len) return error.RowCountMismatch;
            const frow = frows[i];
            if (!std.mem.eql(u8, row.name, frow.name)) return error.RowNameMismatch;
            const ratio = if (frow.us > 0.0) row.us / frow.us else 0.0;
            if (ratio > 0.0) {
                log_ratio_sum += @log(ratio);
                ratio_count += 1;
            }
            const tag: []const u8 = if (ratio > 1.50) " >1.5x" else "";
            if (ratio > 1.50) over_15 += 1 else under_or_eq_15 += 1;
            const status = if (row.checksum == frow.checksum) "OK" else "MISMATCH!";
            writeOut(io, try std.fmt.allocPrint(
                alloc,
                "{s: <24} | {d: >12.2} | {d: >12.2} | {d: >12.2}x{s: <6} | {s}\n",
                .{ row.name, row.us, frow.us, ratio, tag, status },
            ));
            if (row.checksum != frow.checksum) return error.ChecksumMismatch;
        } else {
            writeOut(io, try std.fmt.allocPrint(
                alloc,
                "{s: <24} | {d: >12.2} |          N/A |                 N/A | {d}\n",
                .{ row.name, row.us, row.checksum },
            ));
        }
    }

    if (flint_rows != null and ratio_count > 0) {
        const gmean = @exp(log_ratio_sum / @as(f64, @floatFromInt(ratio_count)));
        writeOut(io, try std.fmt.allocPrint(
            alloc,
            "\nSummary: {d} benchmarks | <=1.50x: {d} | >1.50x: {d} | geomean: {d:.2}x\n",
            .{ ratio_count, under_or_eq_15, over_15, gmean },
        ));
    }
}
