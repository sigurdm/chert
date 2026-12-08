// SPDX-License-Identifier: MIT OR Apache-2.0
//! Unit, boundary, exact linear algebra, and OOM tests for `chert.matrix`.

const std = @import("std");
const chert = @import("../chert.zig");

const Integer = chert.Integer;
const Rational = chert.Rational;
const Modulus = chert.Modulus;
const MatMod = chert.matrix.Modular;
const MatInt = chert.matrix.Integer;
const MatRat = chert.matrix.Rational;

test "matrix.Modular RREF, det, inv, nullspace, and Berkowitz charPoly" {
    const alloc = std.testing.allocator;
    const p = try Modulus.init(101);

    var a = try MatMod.fromSlice(alloc, p, 3, 3, &.{
        2, 1, 3,
        4, 5, 6,
        7, 8, 10,
    });
    defer a.deinit(alloc);

    var a_inv = try a.inv(alloc);
    defer a_inv.deinit(alloc);
    var prod = try a.mul(alloc, &a_inv);
    defer prod.deinit(alloc);
    var eye = try MatMod.initIdentity(alloc, p, 3);
    defer eye.deinit(alloc);
    try std.testing.expect(prod.eql(&eye));

    // det(a) == (-1)^3 * charPoly(0)
    const d = try a.det(alloc);
    var cp = try a.charPoly(alloc);
    defer cp.deinit(alloc);
    try std.testing.expectEqual(@as(usize, 3), cp.degree().?);
    try std.testing.expectEqual(d, p.neg(cp.coeff(0)));

    // Rank-deficient matrix nullspace check: A * N == 0
    var s = try MatMod.fromSlice(alloc, p, 3, 4, &.{
        1, 2, 3, 4,
        2, 4, 6, 8,
        1, 0, 1, 2,
    });
    defer s.deinit(alloc);
    var ns = try s.nullspace(alloc);
    defer ns.deinit(alloc);
    try std.testing.expectEqual(@as(usize, 4), ns.rows);
    try std.testing.expectEqual(@as(usize, 2), ns.cols);
    var check = try s.mul(alloc, &ns);
    defer check.deinit(alloc);
    var zero_m = try MatMod.initZero(alloc, p, 3, 2);
    defer zero_m.deinit(alloc);
    try std.testing.expect(check.eql(&zero_m));
}

test "matrix.Integer Bareiss det/rref/nullspace and Berkowitz charPoly" {
    const alloc = std.testing.allocator;

    var a = try MatInt.fromI64Slice(alloc, 3, 3, &.{
        2,  -1, 0,
        -1, 2,  -1,
        0,  -1, 2,
    });
    defer a.deinit(alloc);

    var d = try a.det(alloc);
    defer d.deinit(alloc);
    try std.testing.expectEqual(@as(i64, 4), try d.toInt(i64));

    // charPoly = x^3 - 6x^2 + 10x - 4
    var cp = try a.charPoly(alloc);
    defer cp.deinit(alloc);
    var expected_cp = try chert.polynomial.Integer.fromI64Slice(alloc, &.{ -4, 10, -6, 1 });
    defer expected_cp.deinit(alloc);
    try std.testing.expect(cp.eql(expected_cp));

    // Nullspace of rank-2 3x4 integer matrix
    var m = try MatInt.fromI64Slice(alloc, 3, 4, &.{
        1, 2, -1, 3,
        2, 4, -2, 6,
        3, 1, 2,  -1,
    });
    defer m.deinit(alloc);
    var ns = try m.nullspace(alloc);
    defer ns.deinit(alloc);
    try std.testing.expectEqual(@as(usize, 2), ns.cols);
    var prod = try m.mul(alloc, &ns);
    defer prod.deinit(alloc);
    try std.testing.expect(prod.isZero());
}

test "matrix.Rational det, inv, charPoly, and solve (unique, underdetermined, inconsistent)" {
    const alloc = std.testing.allocator;

    // Unique solve: [[1/2, 1/3], [1/4, -1/5]] * x = [[1], [0]]
    var r1 = try Rational.initRatio(alloc, 1, 2);
    defer r1.deinit(alloc);
    var r2 = try Rational.initRatio(alloc, 1, 3);
    defer r2.deinit(alloc);
    var r3 = try Rational.initRatio(alloc, 1, 4);
    defer r3.deinit(alloc);
    var r4 = try Rational.initRatio(alloc, -1, 5);
    defer r4.deinit(alloc);

    var a = try MatRat.fromRationalSlice(alloc, 2, 2, &.{ r1, r2, r3, r4 });
    defer a.deinit(alloc);
    var b = try MatRat.fromI64Slice(alloc, 2, 1, &.{ 1, 0 });
    defer b.deinit(alloc);

    var sol = try a.solve(alloc, &b);
    defer sol.deinit(alloc);
    switch (sol) {
        .unique => |*x| {
            var ax = try a.mul(alloc, x);
            defer ax.deinit(alloc);
            try std.testing.expect(ax.eql(&b));
        },
        else => return error.TestUnexpectedResult,
    }

    // Inverse check: A * A^-1 == I
    var a_inv = try a.inv(alloc);
    defer a_inv.deinit(alloc);
    var prod = try a.mul(alloc, &a_inv);
    defer prod.deinit(alloc);
    var eye = try MatRat.initIdentity(alloc, 2);
    defer eye.deinit(alloc);
    try std.testing.expect(prod.eql(&eye));

    // Underdetermined system
    var u_mat = try MatRat.fromI64Slice(alloc, 2, 3, &.{ 1, 2, 3, 2, 4, 6 });
    defer u_mat.deinit(alloc);
    var u_rhs = try MatRat.fromI64Slice(alloc, 2, 1, &.{ 5, 10 });
    defer u_rhs.deinit(alloc);
    var u_sol = try u_mat.solve(alloc, &u_rhs);
    defer u_sol.deinit(alloc);
    switch (u_sol) {
        .underdetermined => |*u| {
            var ax = try u_mat.mul(alloc, &u.particular);
            defer ax.deinit(alloc);
            try std.testing.expect(ax.eql(&u_rhs));
            try std.testing.expectEqual(@as(usize, 2), u.nullspace.cols());
            var an = try u_mat.mul(alloc, &u.nullspace);
            defer an.deinit(alloc);
            try std.testing.expect(an.num.isZero());
        },
        else => return error.TestUnexpectedResult,
    }

    // Inconsistent system
    var inc_rhs = try MatRat.fromI64Slice(alloc, 2, 1, &.{ 5, 11 });
    defer inc_rhs.deinit(alloc);
    var inc_sol = try u_mat.solve(alloc, &inc_rhs);
    defer inc_sol.deinit(alloc);
    try std.testing.expect(inc_sol == .inconsistent);
}

fn oomWorkloadMat(alloc: std.mem.Allocator) !void {
    var a = try MatRat.fromI64Slice(alloc, 3, 3, &.{
        2,  1, -1,
        -3, -1, 2,
        -2, 1, 2,
    });
    defer a.deinit(alloc);
    var b = try MatRat.fromI64Slice(alloc, 3, 1, &.{ 8, -11, -3 });
    defer b.deinit(alloc);
    var sol = try a.solve(alloc, &b);
    defer sol.deinit(alloc);
    var cp = try a.charPoly(alloc);
    defer cp.deinit(alloc);
    var inv_a = try a.inv(alloc);
    defer inv_a.deinit(alloc);
}

test "matrix OOM safety under checkAllAllocationFailures" {
    try std.testing.checkAllAllocationFailures(std.testing.allocator, oomWorkloadMat, .{});
}
