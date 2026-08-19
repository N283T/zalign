//! Structural-alignment scoring primitives.
const std = @import("std");

pub const Vec3 = [3]f64;
pub const Mat3 = [3][3]f64;

pub const ScoreError = error{ LengthMismatch, InvalidWeight, ZeroTotalWeight, NonFiniteCoordinate, InvalidNormalizationLength };

pub const TmScore = struct {
    score: f64,
    d0: f64,
    normalization_length: usize,
};

/// Protein TM-score length scale in angstroms, following the current
/// `parameter_set4final` definition in the official TMscore/US-align sources.
pub fn proteinTmD0(normalization_length: usize) ScoreError!f64 {
    if (normalization_length == 0) return error.InvalidNormalizationLength;
    if (normalization_length <= 21) return 0.5;
    return @max(0.5, 1.24 * std.math.cbrt(@as(f64, @floatFromInt(normalization_length - 15))) - 1.8);
}

/// Evaluates the standard, unweighted protein TM-score for a fixed CA
/// correspondence and transform. The denominator is the full reference-domain
/// length, so unmatched reference residues contribute zero.
pub fn tmScore(fixed: []const Vec3, moving: []const Vec3, rotation: Mat3, translation: Vec3, normalization_length: usize) ScoreError!TmScore {
    if (fixed.len != moving.len) return error.LengthMismatch;
    if (normalization_length == 0 or normalization_length < fixed.len) return error.InvalidNormalizationLength;
    const d0 = try proteinTmD0(normalization_length);
    const d02 = d0 * d0;
    for (rotation) |row| for (row) |x| if (!std.math.isFinite(x)) return error.NonFiniteCoordinate;
    for (translation) |x| if (!std.math.isFinite(x)) return error.NonFiniteCoordinate;
    var sum: f64 = 0;
    for (fixed, moving) |a, b| {
        for (a) |x| if (!std.math.isFinite(x)) return error.NonFiniteCoordinate;
        for (b) |x| if (!std.math.isFinite(x)) return error.NonFiniteCoordinate;
        var distance2: f64 = 0;
        for (0..3) |k| {
            var delta = translation[k] - a[k];
            for (0..3) |j| delta += rotation[k][j] * b[j];
            distance2 += delta * delta;
        }
        sum += 1.0 / (1.0 + distance2 / d02);
    }
    return .{ .score = sum / @as(f64, @floatFromInt(normalization_length)), .d0 = d0, .normalization_length = normalization_length };
}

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

test "protein TM-score scale follows official length boundary" {
    try std.testing.expectEqual(@as(f64, 0.5), try proteinTmD0(1));
    try std.testing.expectEqual(@as(f64, 0.5), try proteinTmD0(21));
    const expected = 1.24 * std.math.cbrt(@as(f64, 7)) - 1.8;
    try std.testing.expectApproxEqAbs(expected, try proteinTmD0(22), 1e-15);
    try std.testing.expectError(error.InvalidNormalizationLength, proteinTmD0(0));
}

test "TM-score evaluates fixed transform and reference normalization" {
    const fixed = [_]Vec3{ .{ 0, 0, 0 }, .{ 1, 0, 0 }, .{ 2, 0, 0 } };
    const moving = [_]Vec3{ .{ 0, 0, 0 }, .{ 1.5, 0, 0 }, .{ 3.5, 0, 0 } };
    const identity: Mat3 = .{ .{ 1, 0, 0 }, .{ 0, 1, 0 }, .{ 0, 0, 1 } };
    const got = try tmScore(&fixed, &moving, identity, .{ 0, 0, 0 }, 5);
    // Distances are 0, d0, and 3*d0; two unmatched reference residues add zero.
    try std.testing.expectApproxEqAbs((1.0 + 0.5 + 0.1) / 5.0, got.score, 1e-15);
    try std.testing.expectEqual(@as(f64, 0.5), got.d0);
    try std.testing.expectError(error.InvalidNormalizationLength, tmScore(&fixed, &moving, identity, .{ 0, 0, 0 }, 2));
    try std.testing.expectError(error.NonFiniteCoordinate, tmScore(&fixed, &moving, identity, .{ std.math.nan(f64), 0, 0 }, 5));
}
