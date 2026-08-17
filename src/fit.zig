//! Weighted least-squares rigid superposition.
const std = @import("std");

pub const Vec3 = [3]f64;
pub const Mat3 = [3][3]f64;

pub const Transform = struct {
    rotation: Mat3,
    translation: Vec3,
    rmsd: f64,
    determinant: f64,
    fixed_rank: u2,
    moving_rank: u2,
    covariance_rank: u2,

    pub fn apply(self: Transform, p: Vec3) Vec3 {
        var out: Vec3 = self.translation;
        for (0..3) |i| {
            for (0..3) |j| out[i] += self.rotation[i][j] * p[j];
        }
        return out;
    }

    /// Whether the optimum is unique under the selected determinant policy.
    /// A proper 3D rotation needs rank 2; an unrestricted orthogonal transform
    /// needs rank 3 because planar data cannot determine the normal's sign.
    pub fn rotationUnique(self: Transform, allow_reflection: bool) bool {
        const required_rank: u2 = if (allow_reflection) 3 else 2;
        return self.covariance_rank >= required_rank;
    }
};

pub const FitError = error{ LengthMismatch, TooFewPoints, InvalidWeight, ZeroTotalWeight, NonFiniteCoordinate };

/// Fits `moving` onto `fixed`. Weights are per-pair and need not be normalized.
/// The default proper fit has det(R)=+1. With allow_reflection, the better of
/// proper and improper orthogonal fits is returned.
pub fn superpose(fixed: []const Vec3, moving: []const Vec3, weights: ?[]const f64, allow_reflection: bool) FitError!Transform {
    if (fixed.len != moving.len or (weights != null and weights.?.len != fixed.len)) return error.LengthMismatch;
    if (fixed.len < 3) return error.TooFewPoints;
    var best = try properFit(fixed, moving, weights, false);
    if (allow_reflection) {
        const reflected = try properFit(fixed, moving, weights, true);
        const tie_tolerance = 1e-12 * @max(1.0, best.rmsd);
        if (reflected.rmsd + tie_tolerance < best.rmsd) best = reflected;
    }
    return best;
}

fn properFit(fixed: []const Vec3, moving: []const Vec3, weights: ?[]const f64, reflect_x: bool) FitError!Transform {
    var cf = Vec3{ 0, 0, 0 };
    var cm = Vec3{ 0, 0, 0 };
    var sw: f64 = 0;
    var weight_scale: f64 = 1;
    if (weights) |ws| {
        weight_scale = 0;
        for (ws) |w| {
            if (!std.math.isFinite(w) or w < 0) return error.InvalidWeight;
            weight_scale = @max(weight_scale, w);
        }
        if (!(weight_scale > 0)) return error.ZeroTotalWeight;
    }
    for (fixed, moving, 0..) |a, b0, i| {
        for (a) |x| if (!std.math.isFinite(x)) return error.NonFiniteCoordinate;
        for (b0) |x| if (!std.math.isFinite(x)) return error.NonFiniteCoordinate;
        const w = if (weights) |ws| ws[i] / weight_scale else 1.0;
        var b = b0;
        if (reflect_x) b[0] = -b[0];
        sw += w;
        for (0..3) |k| {
            cf[k] += w * a[k];
            cm[k] += w * b[k];
        }
    }
    if (!(sw > 0)) return error.ZeroTotalWeight;
    for (0..3) |k| {
        cf[k] /= sw;
        cm[k] /= sw;
    }

    var s: Mat3 = .{ .{ 0, 0, 0 }, .{ 0, 0, 0 }, .{ 0, 0, 0 } };
    var fixed_cov: Mat3 = .{ .{ 0, 0, 0 }, .{ 0, 0, 0 }, .{ 0, 0, 0 } };
    var moving_cov: Mat3 = .{ .{ 0, 0, 0 }, .{ 0, 0, 0 }, .{ 0, 0, 0 } };
    for (fixed, moving, 0..) |a, b0, i| {
        const w = if (weights) |ws| ws[i] / weight_scale else 1.0;
        var b = b0;
        if (reflect_x) b[0] = -b[0];
        for (0..3) |rr| {
            for (0..3) |c| {
                s[rr][c] += w * (b[rr] - cm[rr]) * (a[c] - cf[c]);
                fixed_cov[rr][c] += w * (a[rr] - cf[rr]) * (a[c] - cf[c]);
                moving_cov[rr][c] += w * (b[rr] - cm[rr]) * (b[c] - cm[c]);
            }
        }
    }
    const fixed_rank = symmetricRank3(fixed_cov);
    const moving_rank = symmetricRank3(moving_cov);
    const covariance_rank = matrixRank3(s);
    // Horn's 4x4 symmetric quaternion matrix for maximizing trace(R S).
    const tr = s[0][0] + s[1][1] + s[2][2];
    var n: [4][4]f64 = .{
        .{ tr, s[1][2] - s[2][1], s[2][0] - s[0][2], s[0][1] - s[1][0] },
        .{ s[1][2] - s[2][1], s[0][0] - s[1][1] - s[2][2], s[0][1] + s[1][0], s[2][0] + s[0][2] },
        .{ s[2][0] - s[0][2], s[0][1] + s[1][0], -s[0][0] + s[1][1] - s[2][2], s[1][2] + s[2][1] },
        .{ s[0][1] - s[1][0], s[2][0] + s[0][2], s[1][2] + s[2][1], -s[0][0] - s[1][1] + s[2][2] },
    };
    const q = largestEigenvector4(&n);
    var r = quatMatrix(q);
    if (reflect_x) {
        for (0..3) |i| r[i][0] = -r[i][0];
    }
    var t = cf;
    const original_cm = movingCentroid(moving, weights, weight_scale, sw);
    for (0..3) |i| {
        for (0..3) |j| t[i] -= r[i][j] * original_cm[j];
    }
    var ss: f64 = 0;
    for (fixed, moving, 0..) |a, b, i| {
        const w = if (weights) |ws| ws[i] / weight_scale else 1.0;
        var d2: f64 = 0;
        for (0..3) |k| {
            var v = t[k] - a[k];
            for (0..3) |j| v += r[k][j] * b[j];
            d2 += v * v;
        }
        ss += w * d2;
    }
    return .{
        .rotation = r,
        .translation = t,
        .rmsd = @sqrt(@max(0, ss / sw)),
        .determinant = if (reflect_x) -1 else 1,
        .fixed_rank = fixed_rank,
        .moving_rank = moving_rank,
        .covariance_rank = covariance_rank,
    };
}

// Numerical rank uses a relative 1e-12 cutoff on the eigenvalue spectrum.
// For configuration covariance this is a relative principal-variance cutoff;
// for the cross-covariance Gram matrix it is a squared-singular-value cutoff.
fn symmetricRank3(input: Mat3) u2 {
    var a = input;
    for (0..32) |_| {
        var p: usize = 0;
        var q: usize = 1;
        var mx = @abs(a[0][1]);
        for (0..3) |i| for (i + 1..3) |j| if (@abs(a[i][j]) > mx) {
            mx = @abs(a[i][j]);
            p = i;
            q = j;
        };
        const scale = @max(@abs(a[0][0]), @max(@abs(a[1][1]), @abs(a[2][2])));
        if (mx <= 1e-15 * @max(1.0, scale)) break;
        const phi = 0.5 * std.math.atan2(2 * a[p][q], a[q][q] - a[p][p]);
        const c = @cos(phi);
        const ss = @sin(phi);
        const app = a[p][p];
        const aqq = a[q][q];
        const apq = a[p][q];
        a[p][p] = c * c * app - 2 * ss * c * apq + ss * ss * aqq;
        a[q][q] = ss * ss * app + 2 * ss * c * apq + c * c * aqq;
        a[p][q] = 0;
        a[q][p] = 0;
        for (0..3) |k| if (k != p and k != q) {
            const akp = a[k][p];
            const akq = a[k][q];
            a[k][p] = c * akp - ss * akq;
            a[p][k] = a[k][p];
            a[k][q] = ss * akp + c * akq;
            a[q][k] = a[k][q];
        };
    }
    const largest = @max(@max(a[0][0], a[1][1]), a[2][2]);
    if (!(largest > 0)) return 0;
    const cutoff = largest * 1e-12;
    var rank: u2 = 0;
    for (0..3) |i| if (a[i][i] > cutoff) {
        rank += 1;
    };
    return rank;
}

fn matrixRank3(a: Mat3) u2 {
    var gram: Mat3 = .{ .{ 0, 0, 0 }, .{ 0, 0, 0 }, .{ 0, 0, 0 } };
    for (0..3) |i| for (0..3) |j| for (0..3) |k| {
        gram[i][j] += a[k][i] * a[k][j];
    };
    return symmetricRank3(gram);
}

fn movingCentroid(points: []const Vec3, weights: ?[]const f64, weight_scale: f64, sw: f64) Vec3 {
    var c = Vec3{ 0, 0, 0 };
    for (points, 0..) |p, i| {
        const w = if (weights) |ws| ws[i] / weight_scale else 1;
        for (0..3) |k| c[k] += w * p[k];
    }
    for (0..3) |k| c[k] /= sw;
    return c;
}

fn largestEigenvector4(a: *[4][4]f64) [4]f64 {
    // Jacobi diagonalization is deterministic and robust when the dominant
    // quaternion is not aligned with the initial power-iteration vector.
    var v: [4][4]f64 = .{ .{ 1, 0, 0, 0 }, .{ 0, 1, 0, 0 }, .{ 0, 0, 1, 0 }, .{ 0, 0, 0, 1 } };
    for (0..64) |_| {
        var p: usize = 0;
        var q: usize = 1;
        var mx = @abs(a[0][1]);
        for (0..4) |i| for (i + 1..4) |j| if (@abs(a[i][j]) > mx) {
            mx = @abs(a[i][j]);
            p = i;
            q = j;
        };
        if (mx < 1e-15) break;
        const phi = 0.5 * std.math.atan2(2 * a[p][q], a[q][q] - a[p][p]);
        const c = @cos(phi);
        const ss = @sin(phi);
        const app = a[p][p];
        const aqq = a[q][q];
        const apq = a[p][q];
        a[p][p] = c * c * app - 2 * ss * c * apq + ss * ss * aqq;
        a[q][q] = ss * ss * app + 2 * ss * c * apq + c * c * aqq;
        a[p][q] = 0;
        a[q][p] = 0;
        for (0..4) |k| if (k != p and k != q) {
            const akp = a[k][p];
            const akq = a[k][q];
            a[k][p] = c * akp - ss * akq;
            a[p][k] = a[k][p];
            a[k][q] = ss * akp + c * akq;
            a[q][k] = a[k][q];
        };
        for (0..4) |k| {
            const vkp = v[k][p];
            const vkq = v[k][q];
            v[k][p] = c * vkp - ss * vkq;
            v[k][q] = ss * vkp + c * vkq;
        }
    }
    var imax: usize = 0;
    for (1..4) |i| if (a[i][i] > a[imax][imax]) {
        imax = i;
    };
    return .{ v[0][imax], v[1][imax], v[2][imax], v[3][imax] };
}

fn quatMatrix(q: [4]f64) Mat3 {
    const w = q[0];
    const x = q[1];
    const y = q[2];
    const z = q[3];
    return .{ .{ 1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w) }, .{ 2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w) }, .{ 2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y) } };
}

test "known rigid transform" {
    const m = [_]Vec3{ .{ 0, 0, 0 }, .{ 1, 0, 0 }, .{ 0, 2, 0 }, .{ 0, 0, 3 } };
    const f = [_]Vec3{ .{ 3, -2, 5 }, .{ 3, -1, 5 }, .{ 1, -2, 5 }, .{ 3, -2, 8 } };
    const got = try superpose(&f, &m, null, false);
    try std.testing.expectApproxEqAbs(@as(f64, 0), got.rmsd, 1e-12);
    for (f, m) |a, b| for (got.apply(b), a) |x, y| try std.testing.expectApproxEqAbs(y, x, 1e-12);
}

test "reflection policy" {
    const m = [_]Vec3{ .{ 0, 0, 0 }, .{ 1, 0, 0 }, .{ 0, 1, 0 }, .{ 0, 0, 1 } };
    const f = [_]Vec3{ .{ 0, 0, 0 }, .{ -1, 0, 0 }, .{ 0, 1, 0 }, .{ 0, 0, 1 } };
    const proper = try superpose(&f, &m, null, false);
    const any = try superpose(&f, &m, null, true);
    try std.testing.expect(proper.rmsd > 0.1);
    try std.testing.expectApproxEqAbs(@as(f64, 0), any.rmsd, 1e-12);
    try std.testing.expectEqual(@as(f64, -1), any.determinant);
}

test "weighted noisy fit agrees with independent SVD reference" {
    const m = [_]Vec3{ .{ 0, 0, 0 }, .{ 1, 0, 0 }, .{ 0, 2, 0 }, .{ 0, 0, 3 }, .{ 1, 2, 3 } };
    const f = [_]Vec3{ .{ 2.01, -1, 4 }, .{ 2, 0.02, 4 }, .{ 2.01, -1, 6.02 }, .{ 5, -0.98, 4 }, .{ 5.02, -0.01, 5.98 } };
    const weights = [_]f64{ 1, 2, 3, 4, 5 };
    const got = try superpose(&f, &m, &weights, false);
    try std.testing.expectApproxEqAbs(@as(f64, 0.015529801785984256), got.rmsd, 1e-11);
    try std.testing.expectApproxEqAbs(@as(f64, 2.0009022024427967), got.translation[0], 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, -0.9867701758889985), got.translation[1], 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 4.007934862226901), got.translation[2], 1e-10);
    const huge_weights = [_]f64{ 1e300, 2e300, 3e300, 4e300, 5e300 };
    const scaled = try superpose(&f, &m, &huge_weights, false);
    try std.testing.expectApproxEqAbs(got.rmsd, scaled.rmsd, 1e-14);
}

test "configuration and covariance ranks diagnose planar and collinear fits" {
    const planar = [_]Vec3{ .{ 0, 0, 0 }, .{ 2, 0, 0 }, .{ 0, 3, 0 }, .{ 2, 3, 0 } };
    const planar_fixed = [_]Vec3{ .{ 1, 2, 3 }, .{ 1, 4, 3 }, .{ -2, 2, 3 }, .{ -2, 4, 3 } };
    const p = try superpose(&planar_fixed, &planar, null, false);
    try std.testing.expectEqual(@as(u2, 2), p.fixed_rank);
    try std.testing.expectEqual(@as(u2, 2), p.moving_rank);
    try std.testing.expectEqual(@as(u2, 2), p.covariance_rank);
    try std.testing.expect(p.rotationUnique(false));
    try std.testing.expect(!p.rotationUnique(true));

    const line = [_]Vec3{ .{ 0, 0, 0 }, .{ 1, 0, 0 }, .{ 2, 0, 0 }, .{ 4, 0, 0 } };
    const line_fixed = [_]Vec3{ .{ 5, 1, 2 }, .{ 5, 2, 2 }, .{ 5, 3, 2 }, .{ 5, 5, 2 } };
    const l = try superpose(&line_fixed, &line, null, false);
    try std.testing.expectEqual(@as(u2, 1), l.fixed_rank);
    try std.testing.expectEqual(@as(u2, 1), l.moving_rank);
    try std.testing.expectEqual(@as(u2, 1), l.covariance_rank);
    try std.testing.expect(!l.rotationUnique(false));
    try std.testing.expectApproxEqAbs(@as(f64, 0), l.rmsd, 1e-12);
}
