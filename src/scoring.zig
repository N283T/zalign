//! Structural-alignment scoring primitives.
const std = @import("std");

pub const Vec3 = [3]f64;
pub const Mat3 = [3][3]f64;

pub const ScoreError = error{ LengthMismatch, InvalidWeight, ZeroTotalWeight, NonFiniteCoordinate };

/// Computes the weighted RMSD after applying `rotation` and `translation` to
/// `moving`. Weights are per-pair and need not be normalized.
pub fn weightedRmsd(fixed: []const Vec3, moving: []const Vec3, weights: ?[]const f64, rotation: Mat3, translation: Vec3) ScoreError!f64 {
    if (fixed.len != moving.len or (weights != null and weights.?.len != fixed.len)) return error.LengthMismatch;
    var weight_scale: f64 = 1;
    if (weights) |ws| {
        weight_scale = 0;
        for (ws) |w| {
            if (!std.math.isFinite(w) or w < 0) return error.InvalidWeight;
            weight_scale = @max(weight_scale, w);
        }
        if (!(weight_scale > 0)) return error.ZeroTotalWeight;
    }
    var sw: f64 = 0;
    var ss: f64 = 0;
    for (fixed, moving, 0..) |a, b, i| {
        for (a) |x| if (!std.math.isFinite(x)) return error.NonFiniteCoordinate;
        for (b) |x| if (!std.math.isFinite(x)) return error.NonFiniteCoordinate;
        const w = if (weights) |ws| ws[i] / weight_scale else 1.0;
        var d2: f64 = 0;
        for (0..3) |k| {
            var delta = translation[k] - a[k];
            for (0..3) |j| delta += rotation[k][j] * b[j];
            d2 += delta * delta;
        }
        sw += w;
        ss += w * d2;
    }
    if (!(sw > 0)) return error.ZeroTotalWeight;
    return @sqrt(@max(0, ss / sw));
}

test "weighted RMSD is independently testable" {
    const fixed = [_]Vec3{ .{ 3, -2, 5 }, .{ 3, -1, 5 }, .{ 1, -2, 5 } };
    const moving = [_]Vec3{ .{ 0, 0, 0 }, .{ 1, 0, 0 }, .{ 0, 2, 0 } };
    const rotation: Mat3 = .{ .{ 0, -1, 0 }, .{ 1, 0, 0 }, .{ 0, 0, 1 } };
    const translation: Vec3 = .{ 3, -2, 5 };
    const weights = [_]f64{ 1, 2, 3 };
    const got = try weightedRmsd(&fixed, &moving, &weights, rotation, translation);
    try std.testing.expectApproxEqAbs(@as(f64, 0), got, 1e-12);

    const zero = [_]f64{ 0, 0, 0 };
    try std.testing.expectError(error.ZeroTotalWeight, weightedRmsd(&fixed, &moving, &zero, rotation, translation));

    const short = [_]Vec3{.{ 0, 0, 0 }};
    try std.testing.expectError(error.LengthMismatch, weightedRmsd(&fixed, &short, null, rotation, translation));
    const invalid = [_]f64{ 1, -1, 1 };
    try std.testing.expectError(error.InvalidWeight, weightedRmsd(&fixed, &moving, &invalid, rotation, translation));
}
