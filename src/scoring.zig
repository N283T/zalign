//! Structural-alignment scoring primitives.
const std = @import("std");

pub const Vec3 = [3]f64;
pub const Mat3 = [3][3]f64;

pub const ScoreError = error{ LengthMismatch, InvalidWeight, ZeroTotalWeight, NonFiniteCoordinate, InvalidNormalizationLength, NoLddtContacts, InvalidInclusionRadius, InvalidCutoff };

pub const Gdt = struct {
    fractions: [4]f64,
    score: f64,
    normalization_length: usize,
};

pub const LddtCa = struct {
    score: f64,
    fractions: [4]f64,
    conserved: [4]usize,
    reference_contacts: usize,
    inclusion_radius: f64,
    sequence_separation: usize,
};

pub const gdt_ts_cutoffs = [4]f64{ 1, 2, 4, 8 };
pub const gdt_ha_cutoffs = [4]f64{ 0.5, 1, 2, 4 };
pub const lddt_cutoffs = [4]f64{ 0.5, 1, 2, 4 };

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

/// Evaluates GDT fractions for one fixed transform. This is deliberately not
/// named GDT-TS/GDT-HA: the standard scores maximize each cutoff separately.
/// Distances exactly on a cutoff do not pass, matching TMscore's `d < cutoff`.
pub fn gdtAtTransform(fixed: []const Vec3, moving: []const Vec3, rotation: Mat3, translation: Vec3, normalization_length: usize, cutoffs: [4]f64) ScoreError!Gdt {
    if (fixed.len != moving.len) return error.LengthMismatch;
    if (normalization_length == 0 or normalization_length < fixed.len) return error.InvalidNormalizationLength;
    for (rotation) |row| for (row) |x| if (!std.math.isFinite(x)) return error.NonFiniteCoordinate;
    for (translation) |x| if (!std.math.isFinite(x)) return error.NonFiniteCoordinate;
    for (cutoffs) |cutoff| if (!std.math.isFinite(cutoff) or !(cutoff > 0)) return error.InvalidCutoff;
    var counts = [4]usize{ 0, 0, 0, 0 };
    for (fixed, moving) |a, b| {
        for (a) |x| if (!std.math.isFinite(x)) return error.NonFiniteCoordinate;
        for (b) |x| if (!std.math.isFinite(x)) return error.NonFiniteCoordinate;
        var d2: f64 = 0;
        for (0..3) |k| {
            var delta = translation[k] - a[k];
            for (0..3) |j| delta += rotation[k][j] * b[j];
            d2 += delta * delta;
        }
        for (cutoffs, 0..) |cutoff, i| if (d2 < cutoff * cutoff) {
            counts[i] += 1;
        };
    }
    var result = Gdt{ .fractions = undefined, .score = 0, .normalization_length = normalization_length };
    const denominator = @as(f64, @floatFromInt(normalization_length));
    for (counts, 0..) |count, i| {
        result.fractions[i] = @as(f64, @floatFromInt(count)) / denominator;
        result.score += result.fractions[i] / 4.0;
    }
    return result;
}

/// Superposition-independent lDDT-Cα. `model_by_reference` has one slot per
/// reference Cα; null represents a missing correspondence. Every unordered
/// reference pair within `inclusion_radius` and separated by more than
/// `sequence_separation` positions is in the denominator. A missing endpoint
/// therefore contributes zero at every threshold. This CA-only variant has no
/// stereochemical checks and must not be called all-atom lDDT.
pub fn lddtCa(reference: []const Vec3, model_by_reference: []const ?Vec3, inclusion_radius: f64, sequence_separation: usize) ScoreError!LddtCa {
    if (reference.len != model_by_reference.len) return error.LengthMismatch;
    if (!std.math.isFinite(inclusion_radius) or !(inclusion_radius > 0)) return error.InvalidInclusionRadius;
    for (reference, model_by_reference) |a, model| {
        for (a) |x| if (!std.math.isFinite(x)) return error.NonFiniteCoordinate;
        if (model) |p| for (p) |x| if (!std.math.isFinite(x)) return error.NonFiniteCoordinate;
    }
    var conserved = [4]usize{ 0, 0, 0, 0 };
    var contacts: usize = 0;
    for (reference, 0..) |a, i| {
        for (reference[i + 1 ..], i + 1..) |b, j| {
            if (j - i <= sequence_separation) continue;
            var reference_d2: f64 = 0;
            for (0..3) |k| {
                const delta = a[k] - b[k];
                reference_d2 += delta * delta;
            }
            if (!(reference_d2 < inclusion_radius * inclusion_radius)) continue;
            contacts += 1;
            const ma = model_by_reference[i] orelse continue;
            const mb = model_by_reference[j] orelse continue;
            var model_d2: f64 = 0;
            for (0..3) |k| {
                const delta = ma[k] - mb[k];
                model_d2 += delta * delta;
            }
            const difference = @abs(@sqrt(model_d2) - @sqrt(reference_d2));
            // OpenStructure's official scorer treats the tolerance boundary as
            // conserved (`difference <= cutoff`).
            for (lddt_cutoffs, 0..) |cutoff, k| if (difference <= cutoff) {
                conserved[k] += 1;
            };
        }
    }
    if (contacts == 0) return error.NoLddtContacts;
    var result = LddtCa{ .score = 0, .fractions = undefined, .conserved = conserved, .reference_contacts = contacts, .inclusion_radius = inclusion_radius, .sequence_separation = sequence_separation };
    const denominator = @as(f64, @floatFromInt(contacts));
    for (conserved, 0..) |count, i| {
        result.fractions[i] = @as(f64, @floatFromInt(count)) / denominator;
        result.score += result.fractions[i] / 4.0;
    }
    return result;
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

test "fixed-transform GDT uses strict cutoffs and reference normalization" {
    const fixed = [_]Vec3{ .{ 0, 0, 0 }, .{ 0, 0, 0 }, .{ 0, 0, 0 }, .{ 0, 0, 0 } };
    const moving = [_]Vec3{ .{ 0.999, 0, 0 }, .{ 1, 0, 0 }, .{ 2, 0, 0 }, .{ 8, 0, 0 } };
    const identity: Mat3 = .{ .{ 1, 0, 0 }, .{ 0, 1, 0 }, .{ 0, 0, 1 } };
    const got = try gdtAtTransform(&fixed, &moving, identity, .{ 0, 0, 0 }, 5, gdt_ts_cutoffs);
    try std.testing.expectEqual([4]f64{ 0.2, 0.4, 0.6, 0.6 }, got.fractions);
    try std.testing.expectApproxEqAbs(@as(f64, 0.45), got.score, 1e-15);
    var bad_cutoffs = gdt_ts_cutoffs;
    bad_cutoffs[0] = 0;
    try std.testing.expectError(error.InvalidCutoff, gdtAtTransform(&fixed, &moving, identity, .{ 0, 0, 0 }, 5, bad_cutoffs));
    try std.testing.expectError(error.NonFiniteCoordinate, gdtAtTransform(&fixed, &moving, identity, .{ std.math.nan(f64), 0, 0 }, 5, gdt_ts_cutoffs));
}

test "lDDT-Ca is rigid-transform independent and missing contacts score zero" {
    const reference = [_]Vec3{ .{ 0, 0, 0 }, .{ 3, 0, 0 }, .{ 7, 0, 0 }, .{ 30, 0, 0 } };
    // A translated copy preserves the only included non-neighbor contact 0--2.
    const translated = [_]?Vec3{ .{ 10, 2, -3 }, .{ 13, 2, -3 }, .{ 17, 2, -3 }, .{ 40, 2, -3 } };
    const perfect = try lddtCa(&reference, &translated, 15, 1);
    try std.testing.expectEqual(@as(usize, 1), perfect.reference_contacts);
    try std.testing.expectEqual(@as(f64, 1), perfect.score);

    var missing = translated;
    missing[2] = null;
    const absent = try lddtCa(&reference, &missing, 15, 1);
    try std.testing.expectEqual(@as(f64, 0), absent.score);
    try std.testing.expectError(error.NoLddtContacts, lddtCa(reference[0..2], translated[0..2], 15, 1));
}

test "lDDT-Ca tolerance is inclusive and inclusion radius is strict" {
    const reference = [_]Vec3{ .{ 0, 0, 0 }, .{ 15, 0, 0 }, .{ 10, 0, 0 } };
    // Only 0--2 is inside 15 A. Its distance difference is exactly 0.5 A.
    const model = [_]?Vec3{ .{ 0, 0, 0 }, .{ 15, 0, 0 }, .{ 10.5, 0, 0 } };
    const got = try lddtCa(&reference, &model, 15, 0);
    try std.testing.expectEqual(@as(usize, 2), got.reference_contacts);
    try std.testing.expectEqual([4]f64{ 1, 1, 1, 1 }, got.fractions);
    try std.testing.expectApproxEqAbs(@as(f64, 1), got.score, 1e-15);
    try std.testing.expectError(error.InvalidInclusionRadius, lddtCa(&reference, &model, 0, 0));
    var nonfinite = model;
    nonfinite[2] = .{ std.math.nan(f64), 0, 0 };
    try std.testing.expectError(error.NonFiniteCoordinate, lddtCa(&reference, &nonfinite, 15, 0));
}

test "lDDT-Ca reference direction and unmatched zero contribution" {
    const full_reference = [_]Vec3{ .{ 0, 0, 0 }, .{ 3, 0, 0 }, .{ 7, 0, 0 } };
    const incomplete = [_]?Vec3{ .{ 0, 0, 0 }, .{ 3, 0, 0 }, null };
    const forward = try lddtCa(&full_reference, &incomplete, 15, 0);
    try std.testing.expectEqual(@as(usize, 3), forward.reference_contacts);
    try std.testing.expectApproxEqAbs(@as(f64, 1.0 / 3.0), forward.score, 1e-15);

    const short_reference = full_reference[0..2];
    const complete = [_]?Vec3{ .{ 0, 0, 0 }, .{ 3, 0, 0 } };
    const reverse = try lddtCa(short_reference, &complete, 15, 0);
    try std.testing.expectEqual(@as(f64, 1), reverse.score);
}
