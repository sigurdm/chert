// SPDX-License-Identifier: MIT OR Apache-2.0
//
// Full local verification harness for `chert` (replacement for remote CI):
//   1. Debug + ReleaseFast library builds (`zig build`)
//   2. Debug + ReleaseFast unit, boundary, aliasing, Sturm, Rothstein-Trager,
//      Buchberger, and `checkAllAllocationFailures` OOM tests (`zig build test`)
//   3. Static + shared C99 ABI smoke tests (`zig build c-smoke` + dynamic link)
//   4. Stripped-package consumer fetchability check (ONLY `build.zig.zon` `.paths`,
//      excluding `tests/`, `bench/`, `scripts/`)
//   5. Black-box FLINT 3.1.3 differential suite (Debug + ReleaseFast high-volume)
//   6. Cross-compilation check across Linux, Windows, and macOS targets (`--cross`)
//
// Usage:
//   dart run scripts/check_all.dart [--cross] [--diff-cases=2000]

import 'dart:convert';
import 'dart:io';
import 'dart:typed_data';

(int, int) readUleb128(Uint8List b, int off) {
  var result = 0;
  var shift = 0;
  while (true) {
    final byte = b[off++];
    result |= (byte & 0x7f) << shift;
    if ((byte & 0x80) == 0) return (result, off);
    shift += 7;
  }
}

void verifyStandaloneWasm(String wasmPath) {
  final b = File(wasmPath).readAsBytesSync();
  if (b.length < 8 ||
      b[0] != 0x00 ||
      b[1] != 0x61 ||
      b[2] != 0x73 ||
      b[3] != 0x6d) {
    stderr.writeln('FAIL: invalid WASM magic header in $wasmPath');
    exit(1);
  }
  var off = 8;
  var importCount = 0;
  var chertExports = 0;
  while (off < b.length) {
    final secId = b[off++];
    final (secLen, nextOff) = readUleb128(b, off);
    off = nextOff;
    final secEnd = off + secLen;
    if (secId == 2) {
      final (cnt, _) = readUleb128(b, off);
      importCount = cnt;
    } else if (secId == 7) {
      var (cnt, o) = readUleb128(b, off);
      for (var i = 0; i < cnt; i++) {
        final (nameLen, o2) = readUleb128(b, o);
        final name = utf8.decode(b.sublist(o2, o2 + nameLen));
        o = o2 + nameLen;
        o++; // kind
        final (_, o3) = readUleb128(b, o);
        o = o3;
        if (name.startsWith('chert_')) chertExports++;
      }
    }
    off = secEnd;
  }
  if (importCount != 0) {
    stderr.writeln('FAIL: $wasmPath has $importCount external WASM imports (expected 0)');
    exit(1);
  }
  if (chertExports < 200) {
    stderr.writeln('FAIL: $wasmPath exports only $chertExports chert_* symbols (expected >= 200)');
    exit(1);
  }
  stdout.writeln(
      'OK (WASM verify $wasmPath: ${b.length} bytes, 0 imports, $chertExports chert_* exports)');
}

Future<void> runStep(String label, String exe, List<String> args,
    {String? workingDirectory, Map<String, String>? environment}) async {
  stdout.writeln('\n==> $label');
  stdout.writeln('    \$ $exe ${args.join(' ')}');
  final sw = Stopwatch()..start();
  final proc = await Process.start(
    exe,
    args,
    workingDirectory: workingDirectory,
    environment: environment,
    mode: ProcessStartMode.inheritStdio,
  );
  final code = await proc.exitCode;
  sw.stop();
  if (code != 0) {
    stderr.writeln('FAIL ($code) in ${sw.elapsed.inSeconds}s: $label');
    exit(code);
  }
  stdout.writeln('OK ($label, ${sw.elapsed.inSeconds}s)');
}

void copyRecursive(Directory src, Directory dst) {
  dst.createSync(recursive: true);
  for (final entity in src.listSync(followLinks: false)) {
    final name = entity.uri.pathSegments.where((s) => s.isNotEmpty).last;
    if (entity is File) {
      entity.copySync('${dst.path}/$name');
    } else if (entity is Directory) {
      copyRecursive(entity, Directory('${dst.path}/$name'));
    }
  }
}

Future<void> main(List<String> args) async {
  var runCross = false;
  var diffCases = 2000;
  for (final a in args) {
    if (a == '--cross') {
      runCross = true;
    } else if (a.startsWith('--diff-cases=')) {
      diffCases = int.parse(a.substring('--diff-cases='.length));
    }
  }

  final repoRoot = Directory.current.path;
  final tmpBase = Platform.environment['TMPDIR'] ??
      '${Platform.environment['HOME']}/.cache/tmp';
  final workDir = Directory('$tmpBase/chert-check-all');
  if (workDir.existsSync()) workDir.deleteSync(recursive: true);
  workDir.createSync(recursive: true);

  try {
    // 1. Debug & ReleaseFast builds
    await runStep('Build (Debug)', 'zig', ['build']);
    await runStep('Build (ReleaseFast)', 'zig', ['build', '-Doptimize=ReleaseFast']);

    // 2. Unit & OOM tests (Debug & ReleaseFast)
    await runStep('Unit & OOM tests (Debug)', 'zig', ['build', 'test']);
    await runStep('Unit & OOM tests (ReleaseFast)', 'zig',
        ['build', 'test', '-Doptimize=ReleaseFast']);

    // 3. Static & Shared C99 ABI smoke tests
    await runStep('C ABI static smoke test (Debug)', 'zig', ['build', 'c-smoke']);
    await runStep('C ABI static smoke test (ReleaseFast)', 'zig',
        ['build', 'c-smoke', '-Doptimize=ReleaseFast']);

    final sharedSmokeBin = '${workDir.path}/c_smoke_shared';
    await runStep('C ABI shared library compile', 'zig', [
      'cc',
      '-std=c99',
      '-Wall',
      '-Wextra',
      '-Werror',
      '-I$repoRoot/zig-out/include',
      '$repoRoot/tests/c_smoke.c',
      '-L$repoRoot/zig-out/lib',
      '-Wl,-rpath,$repoRoot/zig-out/lib',
      '-lchert',
      '-lm',
      '-o',
      sharedSmokeBin,
    ]);
    await runStep('C ABI shared library run', sharedSmokeBin, []);

    // 4. Stripped-package consumer fetchability check (ONLY build.zig.zon .paths)
    final strippedChert = Directory('${workDir.path}/stripped/chert');
    strippedChert.createSync(recursive: true);
    const pkgPaths = [
      'build.zig',
      'build.zig.zon',
      'src',
      'include',
      'doc',
      'README.md',
      'CLEANROOM.md',
      'LICENSE-APACHE',
      'LICENSE-MIT',
    ];
    for (final rel in pkgPaths) {
      final srcPath = '$repoRoot/$rel';
      final dstPath = '${strippedChert.path}/$rel';
      if (FileSystemEntity.isDirectorySync(srcPath)) {
        copyRecursive(Directory(srcPath), Directory(dstPath));
      } else {
        File(srcPath).copySync(dstPath);
      }
    }
    Link('${workDir.path}/stripped/lump')
        .createSync('${Directory(repoRoot).parent.path}/lump');

    final consumerDir = Directory('${workDir.path}/consumer');
    Directory('${consumerDir.path}/src').createSync(recursive: true);
    File('${consumerDir.path}/build.zig.zon').writeAsStringSync('''
.{
    .name = .chert_consumer,
    .version = "0.0.1",
    .fingerprint = 0x247869273ff67ac1,
    .minimum_zig_version = "0.17.1",
    .dependencies = .{
        .chert = .{
            .path = "../stripped/chert",
        },
    },
    .paths = .{ "" },
}
''');
    File('${consumerDir.path}/build.zig').writeAsStringSync('''
const std = @import("std");
pub fn build(b: *std.Build) void {
    const target = b.standardTargetOptions(.{});
    const optimize = b.standardOptimizeOption(.{});
    const use_llvm: ?bool = if (target.result.cpu.arch == .x86_64 and optimize == .debug) true else null;
    const chert_dep = b.dependency("chert", .{ .target = target, .optimize = optimize });
    const exe = b.addExecutable(.{
        .name = "consumer",
        .root_module = b.createModule(.{
            .root_source_file = b.path("src/main.zig"),
            .target = target,
            .optimize = optimize,
            .imports = &.{ .{ .name = "chert", .module = chert_dep.module("chert") } },
        }),
        .use_llvm = use_llvm,
    });
    b.step("run", "Run consumer").dependOn(&b.addRunArtifact(exe).step);
}
''');
    File('${consumerDir.path}/src/main.zig').writeAsStringSync('''
const std = @import("std");
const chert = @import("chert");
pub fn main() !void {
    var gpa = std.heap.DebugAllocator(.{}).init;
    defer std.debug.assert(gpa.deinit() == .ok);
    const alloc = gpa.allocator();

    // Real roots
    var sd = try chert.polynomial.Integer.fromI64Slice(alloc, &.{ 1, 0, -10, 0, 1 });
    defer sd.deinit(alloc);
    var roots = try sd.isolateRealRoots(alloc);
    defer roots.deinit(alloc);
    std.debug.assert(roots.intervals.len == 4);

    // Rational integration
    var one = try chert.polynomial.Rational.fromI64(alloc, 1);
    defer one.deinit(alloc);
    var den = try chert.polynomial.Rational.fromI64Slice(alloc, &.{ -1, 0, 1 });
    defer den.deinit(alloc);
    var integ = try chert.polynomial.rational_function.integrateRational(alloc, &one, &den);
    defer integ.deinit(alloc);
    std.debug.assert(integ.log_terms.len == 2);

    // Multivariate factorization + Groebner basis
    var mv = try chert.multivariate.Integer.fromTermsI64(alloc, 2, .degrevlex, &.{ 1, -1 }, &.{ 3, 0, 0, 3 });
    defer mv.deinit(alloc);
    var mfac = try mv.factor(alloc);
    defer mfac.deinit(alloc);
    std.debug.assert(mfac.factors.len == 2);

    var g1i = try chert.multivariate.Integer.fromTermsI64(alloc, 2, .lex, &.{ 1, 1, -1 }, &.{ 2, 0, 0, 2, 0, 0 });
    defer g1i.deinit(alloc);
    var g2i = try chert.multivariate.Integer.fromTermsI64(alloc, 2, .lex, &.{ 1, -1 }, &.{ 1, 0, 0, 1 });
    defer g2i.deinit(alloc);
    var g1 = try chert.multivariate.Rational.fromIntegerMPoly(alloc, &g1i);
    defer g1.deinit(alloc);
    var g2 = try chert.multivariate.Rational.fromIntegerMPoly(alloc, &g2i);
    defer g2.deinit(alloc);
    var gb = try chert.multivariate.groebner.groebnerBasis(alloc, &.{ g1, g2 });
    defer gb.deinit(alloc);
    std.debug.assert(gb.polys.len == 2);

    std.debug.print("Stripped package consumer test OK (Layers 0-3 + M4)\\n", .{});
}
''');
    await runStep('Stripped package consumer (Debug)', 'zig', ['build', 'run'],
        workingDirectory: consumerDir.path);
    await runStep('Stripped package consumer (ReleaseFast)', 'zig',
        ['build', 'run', '-Doptimize=ReleaseFast'],
        workingDirectory: consumerDir.path);

    // 5. Black-box FLINT 3.1.3 differential verification
    await runStep('FLINT 3.1.3 diff suite (Debug)', 'zig',
        ['build', 'diff', '-Drequire-flint=true']);
    await runStep('FLINT 3.1.3 diff suite (ReleaseFast, cases=$diffCases)', 'zig', [
      'build',
      'diff',
      '-Doptimize=ReleaseFast',
      '-Drequire-flint=true',
      '-Ddiff-cases=$diffCases',
    ]);

    // 6. Cross-compilation checks (Desktop + Mobile + WebAssembly)
    if (runCross) {
      for (final target in [
        'x86_64-linux-gnu',
        'aarch64-linux-gnu',
        'x86_64-windows-gnu',
        'aarch64-macos',
        'wasm32-wasi',
        'wasm32-freestanding',
      ]) {
        await runStep('Cross-compile ($target, ReleaseFast)', 'zig',
            ['build', '-Dtarget=$target', '-Doptimize=ReleaseFast']);
      }
      for (final target in [
        'aarch64-linux-android',
        'aarch64-ios',
      ]) {
        await runStep('Cross-compile ($target static, ReleaseFast)', 'zig', [
          'build',
          '-Dtarget=$target',
          '-Dlinkage=static',
          '-Doptimize=ReleaseFast',
        ]);
      }
      await runStep('Standalone WASM reactor (ReleaseFast)', 'zig',
          ['build', 'wasm', '-Doptimize=ReleaseFast']);
      verifyStandaloneWasm('$repoRoot/zig-out/bin/chert.wasm');
      await runStep('Standalone WASM reactor (ReleaseSmall)', 'zig',
          ['build', 'wasm', '-Doptimize=ReleaseSmall']);
      verifyStandaloneWasm('$repoRoot/zig-out/bin/chert.wasm');
    }

    stdout.writeln('\nALL CHECKS PASSED!');
  } finally {
    if (workDir.existsSync()) workDir.deleteSync(recursive: true);
  }
}
