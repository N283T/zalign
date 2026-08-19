//! Deterministic atom correspondence for structural alignment.
const std = @import("std");
const pdb = @import("pdb.zig");

pub const Selection = enum { ca, backbone, heavy, all };
pub const Missing = enum { strict, skip };
pub const Weight = enum { uniform, occupancy, mass };
pub const MatchMode = enum { identity, order, sequence };
pub const Pair = struct { fixed: usize, moving: usize, weight: f64 };
pub const AtomIdentity = struct { chain: []const u8, res_seq: i32, ins_code: u8, name: []const u8 };
pub const ExplicitPair = struct { fixed: AtomIdentity, moving: AtomIdentity };
pub const Result = struct {
    pairs: []Pair,
    selected_fixed: usize,
    selected_moving: usize,
    unmatched_fixed: usize,
    unmatched_moving: usize,
    allocator: std.mem.Allocator,
    pub fn deinit(self: *Result) void {
        self.allocator.free(self.pairs);
    }
};

fn selected(a: pdb.Atom, selection: Selection) bool {
    return switch (selection) {
        .ca => std.mem.eql(u8, a.name, "CA"),
        .backbone => std.mem.eql(u8, a.name, "N") or std.mem.eql(u8, a.name, "CA") or std.mem.eql(u8, a.name, "C") or std.mem.eql(u8, a.name, "O"),
        .heavy => !(std.ascii.eqlIgnoreCase(a.element, "H") or std.ascii.eqlIgnoreCase(a.element, "D")),
        .all => true,
    };
}
const Key = struct { chain: []const u8, res_seq: i32, ins_code: u8, name: []const u8 };
const KeyContext = struct {
    pub fn hash(_: KeyContext, key: Key) u64 {
        var h = std.hash.Wyhash.init(0);
        h.update(key.chain);
        h.update(std.mem.asBytes(&key.res_seq));
        h.update(&.{key.ins_code});
        h.update(key.name);
        return h.final();
    }
    pub fn eql(_: KeyContext, a: Key, b: Key) bool {
        return a.res_seq == b.res_seq and a.ins_code == b.ins_code and std.mem.eql(u8, a.chain, b.chain) and std.mem.eql(u8, a.name, b.name);
    }
};
const KeyMap = std.HashMap(Key, usize, KeyContext, 80);
fn atomKey(a: pdb.Atom) Key {
    return .{ .chain = a.chain, .res_seq = a.res_seq, .ins_code = a.ins_code, .name = a.name };
}
fn identityKey(id: AtomIdentity) Key {
    return .{ .chain = id.chain, .res_seq = id.res_seq, .ins_code = id.ins_code, .name = id.name };
}
fn betterAlt(candidate: pdb.Atom, existing: pdb.Atom) bool {
    if (candidate.occupancy != existing.occupancy) return candidate.occupancy > existing.occupancy;
    const cr: u16 = if (candidate.alt_loc == ' ') 0 else if (candidate.alt_loc == 'A') 1 else candidate.alt_loc;
    const er: u16 = if (existing.alt_loc == ' ') 0 else if (existing.alt_loc == 'A') 1 else existing.alt_loc;
    return cr < er;
}
fn uniqueSelected(allocator: std.mem.Allocator, atoms: []const pdb.Atom, selection: Selection) ![]usize {
    var out = std.ArrayList(usize).empty;
    defer out.deinit(allocator);
    var positions = KeyMap.initContext(allocator, .{});
    defer positions.deinit();
    for (atoms, 0..) |a, i| {
        if (!selected(a, selection)) continue;
        if (positions.get(atomKey(a))) |j| {
            if (betterAlt(a, atoms[out.items[j]])) out.items[j] = i;
        } else {
            try positions.put(atomKey(a), out.items.len);
            try out.append(allocator, i);
        }
    }
    return out.toOwnedSlice(allocator);
}

/// Returns file-ordered, alternate-location-collapsed atom indices for a
/// selection. This is useful to construct reference-normalized scoring domains
/// without duplicating the correspondence layer's selection semantics.
pub fn selectedAtomIndices(allocator: std.mem.Allocator, atoms: []const pdb.Atom, selection: Selection) ![]usize {
    return uniqueSelected(allocator, atoms, selection);
}
fn atomicMass(e: []const u8) ?f64 {
    if (std.ascii.eqlIgnoreCase(e, "H")) return 1.008;
    if (std.ascii.eqlIgnoreCase(e, "C")) return 12.011;
    if (std.ascii.eqlIgnoreCase(e, "N")) return 14.007;
    if (std.ascii.eqlIgnoreCase(e, "O")) return 15.999;
    if (std.ascii.eqlIgnoreCase(e, "P")) return 30.974;
    if (std.ascii.eqlIgnoreCase(e, "S")) return 32.06;
    if (std.ascii.eqlIgnoreCase(e, "F")) return 18.998;
    if (std.ascii.eqlIgnoreCase(e, "CL")) return 35.45;
    if (std.ascii.eqlIgnoreCase(e, "BR")) return 79.904;
    if (std.ascii.eqlIgnoreCase(e, "I")) return 126.904;
    if (std.ascii.eqlIgnoreCase(e, "NA")) return 22.990;
    if (std.ascii.eqlIgnoreCase(e, "MG")) return 24.305;
    if (std.ascii.eqlIgnoreCase(e, "K")) return 39.098;
    if (std.ascii.eqlIgnoreCase(e, "CA")) return 40.078;
    if (std.ascii.eqlIgnoreCase(e, "FE")) return 55.845;
    if (std.ascii.eqlIgnoreCase(e, "ZN")) return 65.38;
    return null;
}
fn pairWeight(fixed: pdb.Atom, moving: pdb.Atom, weight: Weight) !f64 {
    return switch (weight) {
        .uniform => 1.0,
        .occupancy => @min(fixed.occupancy, moving.occupancy),
        .mass => atomicMass(fixed.element) orelse error.UnknownElementMass,
    };
}
pub fn match(allocator: std.mem.Allocator, fixed: []const pdb.Atom, moving: []const pdb.Atom, selection: Selection, missing: Missing, weight: Weight) !Result {
    const fi = try uniqueSelected(allocator, fixed, selection);
    defer allocator.free(fi);
    const mi = try uniqueSelected(allocator, moving, selection);
    defer allocator.free(mi);
    var pairs = std.ArrayList(Pair).empty;
    errdefer pairs.deinit(allocator);
    var matched_m = try allocator.alloc(bool, mi.len);
    defer allocator.free(matched_m);
    @memset(matched_m, false);
    var moving_by_key = KeyMap.initContext(allocator, .{});
    defer moving_by_key.deinit();
    for (mi, 0..) |midx, j| try moving_by_key.put(atomKey(moving[midx]), j);
    var unmatched_f: usize = 0;
    for (fi) |fidx| {
        const hit = moving_by_key.get(atomKey(fixed[fidx]));
        if (hit) |j| {
            matched_m[j] = true;
            const w = try pairWeight(fixed[fidx], moving[mi[j]], weight);
            try pairs.append(allocator, .{ .fixed = fidx, .moving = mi[j], .weight = w });
        } else unmatched_f += 1;
    }
    var unmatched_m: usize = 0;
    for (matched_m) |yes| if (!yes) {
        unmatched_m += 1;
    };
    if (missing == .strict and (unmatched_f != 0 or unmatched_m != 0)) return error.UnmatchedAtoms;
    if (pairs.items.len < 3) return error.TooFewMatchedAtoms;
    return .{ .pairs = try pairs.toOwnedSlice(allocator), .selected_fixed = fi.len, .selected_moving = mi.len, .unmatched_fixed = unmatched_f, .unmatched_moving = unmatched_m, .allocator = allocator };
}

/// Pairs the independently selected, altloc-collapsed atoms in file order.
/// This is explicit opt-in for structures whose identifier namespaces differ.
pub fn matchOrder(allocator: std.mem.Allocator, fixed: []const pdb.Atom, moving: []const pdb.Atom, selection: Selection, weight: Weight) !Result {
    const fi = try uniqueSelected(allocator, fixed, selection);
    defer allocator.free(fi);
    const mi = try uniqueSelected(allocator, moving, selection);
    defer allocator.free(mi);
    if (fi.len != mi.len) return error.OrderLengthMismatch;
    if (fi.len < 3) return error.TooFewMatchedAtoms;
    const pairs = try allocator.alloc(Pair, fi.len);
    errdefer allocator.free(pairs);
    for (fi, mi, 0..) |fidx, midx, i| pairs[i] = .{ .fixed = fidx, .moving = midx, .weight = try pairWeight(fixed[fidx], moving[midx], weight) };
    return .{ .pairs = pairs, .selected_fixed = fi.len, .selected_moving = mi.len, .unmatched_fixed = 0, .unmatched_moving = 0, .allocator = allocator };
}

fn requireSingleChain(atoms: []const pdb.Atom, selected_indices: []const usize) !void {
    if (selected_indices.len == 0) return;
    const chain = atoms[selected_indices[0]].chain;
    for (selected_indices[1..]) |i| {
        if (!std.mem.eql(u8, chain, atoms[i].chain)) return error.SequenceMatchRequiresSingleChain;
    }
}

/// Aligns two single-chain CA sequences by longest common subsequence of exact
/// residue names, then returns the corresponding CA atom pairs. This deliberately
/// conservative first sequence mode never treats a substitution as a match.
/// Traceback ties prefer an exact match, then a reference-side gap.
pub fn matchSequence(allocator: std.mem.Allocator, fixed: []const pdb.Atom, moving: []const pdb.Atom, weight: Weight) !Result {
    const fi = try uniqueSelected(allocator, fixed, .ca);
    defer allocator.free(fi);
    const mi = try uniqueSelected(allocator, moving, .ca);
    defer allocator.free(mi);
    try requireSingleChain(fixed, fi);
    try requireSingleChain(moving, mi);

    const cell_count = std.math.mul(usize, fi.len, mi.len) catch return error.SequenceAlignmentTooLarge;
    const directions = try allocator.alloc(u8, cell_count);
    defer allocator.free(directions);
    const previous = try allocator.alloc(u32, mi.len + 1);
    defer allocator.free(previous);
    const current = try allocator.alloc(u32, mi.len + 1);
    defer allocator.free(current);
    @memset(previous, 0);
    for (fi, 0..) |fidx, ii| {
        current[0] = 0;
        for (mi, 0..) |midx, jj| {
            const diagonal = previous[jj] + 1;
            const up = previous[jj + 1];
            const left = current[jj];
            const cell = ii * mi.len + jj;
            if (std.mem.eql(u8, fixed[fidx].res_name, moving[midx].res_name) and diagonal >= up and diagonal >= left) {
                current[jj + 1] = diagonal;
                directions[cell] = 1;
            } else if (up >= left) {
                current[jj + 1] = up;
                directions[cell] = 2;
            } else {
                current[jj + 1] = left;
                directions[cell] = 3;
            }
        }
        @memcpy(previous, current);
    }

    var pairs = std.ArrayList(Pair).empty;
    errdefer pairs.deinit(allocator);
    var i = fi.len;
    var j = mi.len;
    while (i > 0 and j > 0) {
        switch (directions[(i - 1) * mi.len + (j - 1)]) {
            1 => {
                const fidx = fi[i - 1];
                const midx = mi[j - 1];
                try pairs.append(allocator, .{ .fixed = fidx, .moving = midx, .weight = try pairWeight(fixed[fidx], moving[midx], weight) });
                i -= 1;
                j -= 1;
            },
            2 => i -= 1,
            3 => j -= 1,
            else => unreachable,
        }
    }
    std.mem.reverse(Pair, pairs.items);
    if (pairs.items.len < 3) return error.TooFewMatchedAtoms;
    const matched = pairs.items.len;
    return .{
        .pairs = try pairs.toOwnedSlice(allocator),
        .selected_fixed = fi.len,
        .selected_moving = mi.len,
        .unmatched_fixed = fi.len - matched,
        .unmatched_moving = mi.len - matched,
        .allocator = allocator,
    };
}

/// Matches an explicit, one-to-one list of author-identifier atom pairs.
/// Alternate locations use the same deterministic occupancy rule as other
/// correspondence modes. Every requested identity must exist exactly once
/// after alternate-location collapse.
pub fn matchExplicit(allocator: std.mem.Allocator, fixed: []const pdb.Atom, moving: []const pdb.Atom, requested: []const ExplicitPair, weight: Weight) !Result {
    if (requested.len < 3) return error.TooFewMatchedAtoms;
    var fixed_by_key = KeyMap.initContext(allocator, .{});
    defer fixed_by_key.deinit();
    var moving_by_key = KeyMap.initContext(allocator, .{});
    defer moving_by_key.deinit();
    for (fixed, 0..) |atom, i| {
        const gop = try fixed_by_key.getOrPut(atomKey(atom));
        if (!gop.found_existing or betterAlt(atom, fixed[gop.value_ptr.*])) gop.value_ptr.* = i;
    }
    for (moving, 0..) |atom, i| {
        const gop = try moving_by_key.getOrPut(atomKey(atom));
        if (!gop.found_existing or betterAlt(atom, moving[gop.value_ptr.*])) gop.value_ptr.* = i;
    }
    var used_fixed = KeyMap.initContext(allocator, .{});
    defer used_fixed.deinit();
    var used_moving = KeyMap.initContext(allocator, .{});
    defer used_moving.deinit();
    const pairs = try allocator.alloc(Pair, requested.len);
    errdefer allocator.free(pairs);
    for (requested, 0..) |pair, i| {
        const fk = identityKey(pair.fixed);
        const mk = identityKey(pair.moving);
        if (used_fixed.contains(fk)) return error.DuplicateExplicitReferenceAtom;
        if (used_moving.contains(mk)) return error.DuplicateExplicitMobileAtom;
        try used_fixed.put(fk, i);
        try used_moving.put(mk, i);
        const fi = fixed_by_key.get(fk) orelse return error.ExplicitReferenceAtomNotFound;
        const mi = moving_by_key.get(mk) orelse return error.ExplicitMobileAtomNotFound;
        pairs[i] = .{ .fixed = fi, .moving = mi, .weight = try pairWeight(fixed[fi], moving[mi], weight) };
    }
    return .{ .pairs = pairs, .selected_fixed = requested.len, .selected_moving = requested.len, .unmatched_fixed = 0, .unmatched_moving = 0, .allocator = allocator };
}

fn testAtom(name: []const u8, seq: i32, alt: u8, occupancy: f64, x: f64) pdb.Atom {
    return .{ .line = "", .hetero = false, .name = name, .res_name = "GLY", .chain = "A", .res_seq = seq, .ins_code = ' ', .alt_loc = alt, .element = "C", .occupancy = occupancy, .bfactor = 0, .coord = .{ x, 0, 0 } };
}

test "highest occupancy altloc produces one deterministic correspondence" {
    const allocator = std.testing.allocator;
    const fixed = [_]pdb.Atom{ testAtom("CA", 1, 'A', 0.4, 1), testAtom("CA", 1, 'B', 0.6, 2), testAtom("CA", 2, ' ', 1, 3), testAtom("CA", 3, ' ', 1, 4) };
    const moving = [_]pdb.Atom{ testAtom("CA", 1, ' ', 1, 5), testAtom("CA", 2, ' ', 1, 6), testAtom("CA", 3, ' ', 1, 7) };
    var result = try match(allocator, &fixed, &moving, .ca, .strict, .uniform);
    defer result.deinit();
    try std.testing.expectEqual(@as(usize, 3), result.pairs.len);
    try std.testing.expectEqual(@as(usize, 1), result.pairs[0].fixed);
}

test "strict rejects and skip intersects missing keys" {
    const allocator = std.testing.allocator;
    const fixed = [_]pdb.Atom{ testAtom("CA", 1, ' ', 1, 1), testAtom("CA", 2, ' ', 1, 2), testAtom("CA", 3, ' ', 1, 3), testAtom("CA", 4, ' ', 1, 4) };
    const moving = [_]pdb.Atom{ testAtom("CA", 1, ' ', 1, 1), testAtom("CA", 2, ' ', 1, 2), testAtom("CA", 3, ' ', 1, 3) };
    try std.testing.expectError(error.UnmatchedAtoms, match(allocator, &fixed, &moving, .ca, .strict, .uniform));
    var result = try match(allocator, &fixed, &moving, .ca, .skip, .uniform);
    defer result.deinit();
    try std.testing.expectEqual(@as(usize, 1), result.unmatched_fixed);
    try std.testing.expectEqual(@as(usize, 3), result.pairs.len);
}

test "order mode ignores identifier differences" {
    const allocator = std.testing.allocator;
    const fixed = [_]pdb.Atom{ testAtom("CA", 1, ' ', 1, 1), testAtom("CA", 2, ' ', 1, 2), testAtom("CA", 3, ' ', 1, 3) };
    const moving = [_]pdb.Atom{ testAtom("CA", 11, ' ', 1, 1), testAtom("CA", 12, ' ', 1, 2), testAtom("CA", 13, ' ', 1, 3) };
    var result = try matchOrder(allocator, &fixed, &moving, .ca, .uniform);
    defer result.deinit();
    try std.testing.expectEqual(@as(usize, 3), result.pairs.len);
}

test "sequence mode maps renumbered CA residues across an insertion" {
    const allocator = std.testing.allocator;
    var fixed = [_]pdb.Atom{ testAtom("CA", 1, ' ', 1, 1), testAtom("CA", 2, ' ', 1, 2), testAtom("CA", 3, ' ', 1, 3), testAtom("CA", 4, ' ', 1, 4) };
    fixed[0].res_name = "ALA";
    fixed[1].res_name = "GLY";
    fixed[2].res_name = "SER";
    fixed[3].res_name = "LEU";
    var moving = [_]pdb.Atom{ testAtom("CA", 11, ' ', 1, 1), testAtom("CA", 12, ' ', 1, 9), testAtom("CA", 13, ' ', 1, 3), testAtom("CA", 14, ' ', 1, 4) };
    moving[0].res_name = "ALA";
    moving[1].res_name = "VAL";
    moving[2].res_name = "SER";
    moving[3].res_name = "LEU";
    var result = try matchSequence(allocator, &fixed, &moving, .uniform);
    defer result.deinit();
    try std.testing.expectEqual(@as(usize, 3), result.pairs.len);
    try std.testing.expectEqual(@as(usize, 1), result.unmatched_fixed);
    try std.testing.expectEqual(@as(usize, 1), result.unmatched_moving);
    try std.testing.expectEqual(@as(usize, 0), result.pairs[0].fixed);
    try std.testing.expectEqual(@as(usize, 2), result.pairs[1].fixed);
    try std.testing.expectEqual(@as(usize, 2), result.pairs[1].moving);
}

test "sequence mode rejects implicit multi-chain concatenation" {
    const allocator = std.testing.allocator;
    var fixed = [_]pdb.Atom{ testAtom("CA", 1, ' ', 1, 1), testAtom("CA", 2, ' ', 1, 2), testAtom("CA", 3, ' ', 1, 3) };
    fixed[2].chain = "B";
    const moving = [_]pdb.Atom{ testAtom("CA", 11, ' ', 1, 1), testAtom("CA", 12, ' ', 1, 2), testAtom("CA", 13, ' ', 1, 3) };
    try std.testing.expectError(error.SequenceMatchRequiresSingleChain, matchSequence(allocator, &fixed, &moving, .uniform));
}

test "sequence mode resolves repeated-residue ties deterministically" {
    const allocator = std.testing.allocator;
    var fixed = [_]pdb.Atom{ testAtom("CA", 1, ' ', 1, 1), testAtom("CA", 2, ' ', 1, 2), testAtom("CA", 3, ' ', 1, 3), testAtom("CA", 4, ' ', 1, 4) };
    fixed[0].res_name = "ALA";
    fixed[1].res_name = "ALA";
    fixed[2].res_name = "GLY";
    fixed[3].res_name = "SER";
    var moving = [_]pdb.Atom{ testAtom("CA", 11, ' ', 1, 1), testAtom("CA", 12, ' ', 1, 3), testAtom("CA", 13, ' ', 1, 4) };
    moving[0].res_name = "ALA";
    moving[1].res_name = "GLY";
    moving[2].res_name = "SER";
    var result = try matchSequence(allocator, &fixed, &moving, .uniform);
    defer result.deinit();
    try std.testing.expectEqual(@as(usize, 1), result.pairs[0].fixed);
}

test "explicit pairs support different identifiers and reject reuse" {
    const allocator = std.testing.allocator;
    const fixed = [_]pdb.Atom{ testAtom("CA", 1, ' ', 1, 1), testAtom("CA", 2, ' ', 1, 2), testAtom("CA", 3, ' ', 1, 3) };
    const moving = [_]pdb.Atom{ testAtom("N", 11, ' ', 1, 1), testAtom("N", 12, ' ', 1, 2), testAtom("N", 13, ' ', 1, 3) };
    const requested = [_]ExplicitPair{
        .{ .fixed = .{ .chain = "A", .res_seq = 1, .ins_code = ' ', .name = "CA" }, .moving = .{ .chain = "A", .res_seq = 11, .ins_code = ' ', .name = "N" } },
        .{ .fixed = .{ .chain = "A", .res_seq = 2, .ins_code = ' ', .name = "CA" }, .moving = .{ .chain = "A", .res_seq = 12, .ins_code = ' ', .name = "N" } },
        .{ .fixed = .{ .chain = "A", .res_seq = 3, .ins_code = ' ', .name = "CA" }, .moving = .{ .chain = "A", .res_seq = 13, .ins_code = ' ', .name = "N" } },
    };
    var result = try matchExplicit(allocator, &fixed, &moving, &requested, .uniform);
    defer result.deinit();
    try std.testing.expectEqual(@as(usize, 3), result.pairs.len);

    var duplicate = requested;
    duplicate[2].fixed = duplicate[1].fixed;
    try std.testing.expectError(error.DuplicateExplicitReferenceAtom, matchExplicit(allocator, &fixed, &moving, &duplicate, .uniform));
}
