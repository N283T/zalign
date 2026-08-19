const std = @import("std");
const z = @import("zalign");

const FitObjective = enum { rmsd, tm };

const Reports = packed struct { gdt: bool = false, lddt_ca: bool = false };

const Config = struct {
    fixed_path: []const u8,
    moving_path: []const u8,
    output_path: ?[]const u8 = null,
    selection: z.alignment.Selection = .ca,
    missing: z.alignment.Missing = .strict,
    weight: z.alignment.Weight = .uniform,
    reflection: bool = false,
    json: bool = false,
    fixed_model: u32 = 1,
    moving_model: u32 = 1,
    fixed_chain: ?[]const u8 = null,
    moving_chain: ?[]const u8 = null,
    match_mode: z.alignment.MatchMode = .identity,
    pairs_path: ?[]const u8 = null,
    fit_objective: FitObjective = .rmsd,
    reports: Reports = .{},
};

fn usage(writer: *std.Io.Writer) !void {
    try writer.writeAll(
        \\Usage: zalign [OPTIONS] REFERENCE.{pdb,cif} MOBILE.{pdb,cif}
        \\
        \\Protein structure alignment, superposition, RMSD, and TM-score.
        \\Fit MOBILE onto REFERENCE using explicit, identity, order, or sequence correspondence.
        \\
        \\Options:
        \\  --select ca|backbone|heavy|all  Fit atom selection (default: ca)
        \\  --missing strict|skip          Unmatched-key policy (default: strict)
        \\  --match identity|order|sequence Correspondence mode (default: identity)
        \\  --pairs FILE                   Explicit 8-column atom pair list
        \\  --weight uniform|occupancy|mass Weighting (default: uniform)
        \\  --fit rmsd|tm                  Transform objective (default: rmsd)
        \\  --report gdt|lddt-ca|all       Add optimized GDT and/or lDDT-Cα evaluation
        \\  --allow-reflection             Permit an improper transform (det=-1)
        \\  --ref-model N                  Reference PDB model number (default: 1)
        \\  --mobile-model N               Mobile PDB model number (default: 1)
        \\  --ref-chain ID                 Select one reference author chain
        \\  --mobile-chain ID              Select and map one mobile author chain
        \\  -o, --output FILE              Write transformed mobile coordinates
        \\  --json                         Emit machine-readable result
        \\  -h, --help                     Show this help
        \\
    );
}

fn parseStructure(allocator: std.mem.Allocator, io: std.Io, path: []const u8, model: u32) !z.pdb.Structure {
    if (std.mem.endsWith(u8, path, ".cif") or std.mem.endsWith(u8, path, ".mmcif") or std.mem.endsWith(u8, path, ".cif.gz") or std.mem.endsWith(u8, path, ".mmcif.gz")) return z.mmcif.parseFile(allocator, io, path, model);
    return z.pdb.parseFile(allocator, io, path, model);
}

fn value(args: []const []const u8, i: *usize) ![]const u8 {
    i.* += 1;
    if (i.* >= args.len) return error.MissingOptionValue;
    return args[i.*];
}
fn parseArgs(args: []const []const u8) !?Config {
    var paths: [2]?[]const u8 = .{ null, null };
    var n: usize = 0;
    var dummy = Config{ .fixed_path = "", .moving_path = "" };
    var correspondence_option_seen = false;
    var i: usize = 1;
    while (i < args.len) : (i += 1) {
        const a = args[i];
        if (std.mem.eql(u8, a, "-h") or std.mem.eql(u8, a, "--help")) return null else if (std.mem.eql(u8, a, "--allow-reflection")) dummy.reflection = true else if (std.mem.eql(u8, a, "--json")) dummy.json = true else if (std.mem.eql(u8, a, "-o") or std.mem.eql(u8, a, "--output")) dummy.output_path = try value(args, &i) else if (std.mem.eql(u8, a, "--pairs")) {
            if (dummy.pairs_path != null) return error.DuplicatePairsOption;
            dummy.pairs_path = try value(args, &i);
        } else if (std.mem.eql(u8, a, "--select")) {
            correspondence_option_seen = true;
            const v = try value(args, &i);
            dummy.selection = std.meta.stringToEnum(z.alignment.Selection, v) orelse return error.InvalidSelection;
        } else if (std.mem.eql(u8, a, "--missing")) {
            correspondence_option_seen = true;
            const v = try value(args, &i);
            dummy.missing = std.meta.stringToEnum(z.alignment.Missing, v) orelse return error.InvalidMissingPolicy;
        } else if (std.mem.eql(u8, a, "--weight")) {
            const v = try value(args, &i);
            dummy.weight = std.meta.stringToEnum(z.alignment.Weight, v) orelse return error.InvalidWeight;
        } else if (std.mem.eql(u8, a, "--fit")) {
            const v = try value(args, &i);
            dummy.fit_objective = std.meta.stringToEnum(FitObjective, v) orelse return error.InvalidFitObjective;
        } else if (std.mem.eql(u8, a, "--report")) {
            const v = try value(args, &i);
            if (std.mem.eql(u8, v, "gdt")) dummy.reports.gdt = true else if (std.mem.eql(u8, v, "lddt-ca")) dummy.reports.lddt_ca = true else if (std.mem.eql(u8, v, "all")) dummy.reports = .{ .gdt = true, .lddt_ca = true } else return error.InvalidReportMetric;
        } else if (std.mem.eql(u8, a, "--match")) {
            correspondence_option_seen = true;
            const v = try value(args, &i);
            dummy.match_mode = std.meta.stringToEnum(z.alignment.MatchMode, v) orelse return error.InvalidMatchMode;
        } else if (std.mem.eql(u8, a, "--ref-model")) dummy.fixed_model = std.fmt.parseInt(u32, try value(args, &i), 10) catch return error.InvalidModel else if (std.mem.eql(u8, a, "--mobile-model")) dummy.moving_model = std.fmt.parseInt(u32, try value(args, &i), 10) catch return error.InvalidModel else if (std.mem.eql(u8, a, "--ref-chain")) dummy.fixed_chain = try value(args, &i) else if (std.mem.eql(u8, a, "--mobile-chain")) dummy.moving_chain = try value(args, &i) else if (std.mem.startsWith(u8, a, "-")) return error.UnknownOption else {
            if (n >= 2) return error.TooManyArguments;
            paths[n] = a;
            n += 1;
        }
    }
    if (n != 2) return error.MissingArguments;
    if (dummy.fixed_chain != null or dummy.moving_chain != null) correspondence_option_seen = true;
    if (dummy.pairs_path != null and correspondence_option_seen) return error.PairsOptionConflict;
    if (dummy.match_mode == .sequence and dummy.selection != .ca) return error.SequenceMatchRequiresCaSelection;
    if (dummy.fit_objective == .tm) {
        if (dummy.selection != .ca) return error.TmScoreRequiresCaSelection;
        if (dummy.weight != .uniform) return error.TmScoreRequiresUniformWeight;
        if (dummy.reflection) return error.TmScoreRequiresProperRotation;
        if (dummy.pairs_path != null) return error.TmScoreDoesNotSupportPairFiles;
    }
    if ((dummy.reports.gdt or dummy.reports.lddt_ca) and dummy.selection != .ca) return error.CaMetricRequiresCaSelection;
    if ((dummy.reports.gdt or dummy.reports.lddt_ca) and dummy.pairs_path != null) return error.CaMetricDoesNotSupportPairFiles;
    dummy.fixed_path = paths[0].?;
    dummy.moving_path = paths[1].?;
    return dummy;
}

fn filterAtoms(allocator: std.mem.Allocator, atoms: []const z.pdb.Atom, selected_chain: ?[]const u8, mapped_chain: ?[]const u8) ![]z.pdb.Atom {
    var out = std.ArrayList(z.pdb.Atom).empty;
    errdefer out.deinit(allocator);
    for (atoms) |atom| {
        if (selected_chain) |chain| if (!std.mem.eql(u8, atom.chain, chain)) continue;
        var copy = atom;
        if (mapped_chain) |chain| copy.chain = chain;
        try out.append(allocator, copy);
    }
    if (out.items.len == 0) return error.ChainNotFound;
    return out.toOwnedSlice(allocator);
}

fn validateTmInput(atoms: []const z.pdb.Atom) !void {
    var chain: ?[]const u8 = null;
    for (atoms) |atom| {
        if (!std.mem.eql(u8, atom.name, "CA")) continue;
        if (atom.hetero) return error.TmScoreRequiresProteinAtoms;
        if (chain) |first| {
            if (!std.mem.eql(u8, first, atom.chain)) return error.TmScoreRequiresSingleChain;
        } else chain = atom.chain;
    }
}

pub fn main(init: std.process.Init) !void {
    const allocator = init.gpa;
    const io = init.io;
    const az = try init.minimal.args.toSlice(init.arena.allocator());
    const args: []const []const u8 = @ptrCast(az);
    const config = parseArgs(args) catch |err| {
        std.debug.print("zalign: {s}\n", .{@errorName(err)});
        std.process.exit(2);
    } orelse {
        var buf: [4096]u8 = undefined;
        var w = std.Io.File.stdout().writer(io, &buf);
        try usage(&w.interface);
        try w.interface.flush();
        return;
    };
    var fixed = parseStructure(allocator, io, config.fixed_path, config.fixed_model) catch |err| {
        std.debug.print("zalign: reference: {s}\n", .{@errorName(err)});
        std.process.exit(1);
    };
    defer fixed.deinit();
    var moving = parseStructure(allocator, io, config.moving_path, config.moving_model) catch |err| {
        std.debug.print("zalign: mobile: {s}\n", .{@errorName(err)});
        std.process.exit(1);
    };
    defer moving.deinit();
    const fixed_atoms = filterAtoms(allocator, fixed.atoms, config.fixed_chain, null) catch |err| {
        std.debug.print("zalign: reference selection: {s}\n", .{@errorName(err)});
        std.process.exit(1);
    };
    defer allocator.free(fixed_atoms);
    const mapped_chain = if (config.fixed_chain != null and config.moving_chain != null) config.fixed_chain else null;
    const moving_atoms = filterAtoms(allocator, moving.atoms, config.moving_chain, mapped_chain) catch |err| {
        std.debug.print("zalign: mobile selection: {s}\n", .{@errorName(err)});
        std.process.exit(1);
    };
    defer allocator.free(moving_atoms);
    if (config.fit_objective == .tm or config.reports.gdt or config.reports.lddt_ca) {
        validateTmInput(fixed_atoms) catch |err| {
            std.debug.print("zalign: reference protein C-alpha metric domain: {s}\n", .{@errorName(err)});
            std.process.exit(1);
        };
        validateTmInput(moving_atoms) catch |err| {
            std.debug.print("zalign: mobile protein C-alpha metric domain: {s}\n", .{@errorName(err)});
            std.process.exit(1);
        };
    }
    // Build the intersection first so strict failures can report actionable counts.
    var explicit_pairs: ?z.pairfile.File = null;
    defer if (explicit_pairs) |*pairs| pairs.deinit();
    if (config.pairs_path) |path| {
        explicit_pairs = z.pairfile.parseFile(allocator, io, path) catch |err| {
            std.debug.print("zalign: pairs: {s}\n", .{@errorName(err)});
            std.process.exit(1);
        };
    }
    var alignment_result = (if (explicit_pairs) |pairs| z.alignment.matchExplicit(allocator, fixed_atoms, moving_atoms, pairs.pairs, config.weight) else switch (config.match_mode) {
        .identity => z.alignment.match(allocator, fixed_atoms, moving_atoms, config.selection, .skip, config.weight),
        .order => z.alignment.matchOrder(allocator, fixed_atoms, moving_atoms, config.selection, config.weight),
        .sequence => z.alignment.matchSequence(allocator, fixed_atoms, moving_atoms, config.weight),
    }) catch |err| {
        std.debug.print("zalign: alignment: {s}\n", .{@errorName(err)});
        std.process.exit(1);
    };
    defer alignment_result.deinit();
    if (config.pairs_path == null and config.match_mode != .order and config.missing == .strict and (alignment_result.unmatched_fixed != 0 or alignment_result.unmatched_moving != 0)) {
        std.debug.print("zalign: alignment: UnmatchedAtoms (reference {d}, mobile {d}); use --missing skip to fit the intersection\n", .{ alignment_result.unmatched_fixed, alignment_result.unmatched_moving });
        std.process.exit(1);
    }
    const fp = try allocator.alloc(z.superposition.Vec3, alignment_result.pairs.len);
    defer allocator.free(fp);
    const mp = try allocator.alloc(z.superposition.Vec3, alignment_result.pairs.len);
    defer allocator.free(mp);
    const ws = try allocator.alloc(f64, alignment_result.pairs.len);
    defer allocator.free(ws);
    for (alignment_result.pairs, 0..) |p, j| {
        fp[j] = fixed_atoms[p.fixed].coord;
        mp[j] = moving_atoms[p.moving].coord;
        ws[j] = p.weight;
    }
    var tm_result: ?z.superposition.TmSuperposition = null;
    const transform = switch (config.fit_objective) {
        .rmsd => z.superposition.superpose(fp, mp, ws, config.reflection) catch |err| {
            std.debug.print("zalign: superposition: {s}\n", .{@errorName(err)});
            std.process.exit(1);
        },
        .tm => blk: {
            const result = z.superposition.superposeTm(allocator, fp, mp, alignment_result.selected_fixed) catch |err| {
                std.debug.print("zalign: TM-score superposition: {s}\n", .{@errorName(err)});
                std.process.exit(1);
            };
            tm_result = result;
            break :blk result.transform;
        },
    };
    var gdt_result: ?z.superposition.GdtScores = null;
    if (config.reports.gdt) {
        gdt_result = z.superposition.optimizeGdt(allocator, fp, mp, alignment_result.selected_fixed) catch |err| {
            std.debug.print("zalign: GDT evaluation: {s}\n", .{@errorName(err)});
            std.process.exit(1);
        };
    }
    var lddt_result: ?z.scoring.LddtCa = null;
    if (config.reports.lddt_ca) {
        const reference_indices = z.alignment.selectedAtomIndices(allocator, fixed_atoms, .ca) catch |err| {
            std.debug.print("zalign: lDDT-Ca reference domain: {s}\n", .{@errorName(err)});
            std.process.exit(1);
        };
        defer allocator.free(reference_indices);
        const reference_ca = try allocator.alloc(z.scoring.Vec3, reference_indices.len);
        defer allocator.free(reference_ca);
        const model_by_reference = try allocator.alloc(?z.scoring.Vec3, reference_indices.len);
        defer allocator.free(model_by_reference);
        @memset(model_by_reference, null);
        for (reference_indices, 0..) |atom_index, i| reference_ca[i] = fixed_atoms[atom_index].coord;
        for (alignment_result.pairs) |pair| {
            for (reference_indices, 0..) |atom_index, i| if (atom_index == pair.fixed) {
                model_by_reference[i] = moving_atoms[pair.moving].coord;
                break;
            };
        }
        lddt_result = z.scoring.lddtCa(reference_ca, model_by_reference, 15.0, 0) catch |err| {
            std.debug.print("zalign: lDDT-Ca evaluation: {s}\n", .{@errorName(err)});
            std.process.exit(1);
        };
    }
    const rotation_unique = transform.rotationUnique(config.reflection);
    if (!rotation_unique) {
        std.debug.print("zalign: warning: rank-{d} cross-covariance; the optimal transform is not unique under the selected reflection policy\n", .{transform.covariance_rank});
    }
    var outbuf: [16384]u8 = undefined;
    var out = std.Io.File.stdout().writer(io, &outbuf);
    const match_name = if (config.pairs_path != null) "pairs" else @tagName(config.match_mode);
    if (config.json) {
        if (tm_result) |tm| {
            try out.interface.print("{{\"fit_objective\":\"tm\",\"tm_score\":{d:.9},\"tm_normalization\":\"reference\",\"tm_normalization_length\":{d},\"tm_d0_angstrom\":{d:.9},", .{ tm.score, tm.normalization_length, tm.d0 });
        } else {
            if (gdt_result != null or lddt_result != null) try out.interface.writeAll("{\"fit_objective\":\"rmsd\",") else try out.interface.writeAll("{");
        }
        if (gdt_result) |gdt| try out.interface.print("\"gdt_role\":\"evaluation\",\"gdt_ts\":{d:.9},\"gdt_ha\":{d:.9},\"gdt_normalization\":\"reference\",\"gdt_normalization_length\":{d},\"gdt_cutoff_fractions\":{{\"0.5\":{d:.9},\"1\":{d:.9},\"2\":{d:.9},\"4\":{d:.9},\"8\":{d:.9}}},\"gdt_search\":\"official_tmscore_fixed_correspondence\",", .{ gdt.ts.score, gdt.ha.score, gdt.ts.normalization_length, gdt.ha.fractions[0], gdt.ts.fractions[0], gdt.ts.fractions[1], gdt.ts.fractions[2], gdt.ts.fractions[3] });
        if (lddt_result) |lddt| try out.interface.print("\"lddt_ca_role\":\"evaluation\",\"lddt_ca\":{d:.9},\"lddt_ca_cutoff_fractions\":{{\"0.5\":{d:.9},\"1\":{d:.9},\"2\":{d:.9},\"4\":{d:.9}}},\"lddt_ca_reference_pairs\":{d},\"lddt_ca_inclusion_radius_angstrom\":{d:.1},\"lddt_ca_sequence_separation\":{d},\"lddt_ca_superposition_independent\":true,", .{ lddt.score, lddt.fractions[0], lddt.fractions[1], lddt.fractions[2], lddt.fractions[3], lddt.reference_contacts, lddt.inclusion_radius, lddt.sequence_separation });
        try out.interface.print("\"rmsd_angstrom\":{d:.9},\"matched_atoms\":{d},\"selected_reference\":{d},\"selected_mobile\":{d},\"unmatched_reference\":{d},\"unmatched_mobile\":{d},\"selection\":\"{s}\",\"match\":\"{s}\",\"missing_policy\":\"{s}\",\"weight\":\"{s}\",\"reference_model\":{d},\"mobile_model\":{d},\"reflection_allowed\":{s},\"reflected\":{s},\"determinant\":{d:.0},\"reference_geometry_rank\":{d},\"mobile_geometry_rank\":{d},\"cross_covariance_rank\":{d},\"rotation_unique\":{s},\"rotation\":[[{d:.12},{d:.12},{d:.12}],[{d:.12},{d:.12},{d:.12}],[{d:.12},{d:.12},{d:.12}]],\"translation_angstrom\":[{d:.12},{d:.12},{d:.12}]}}\n", .{ transform.rmsd, alignment_result.pairs.len, alignment_result.selected_fixed, alignment_result.selected_moving, alignment_result.unmatched_fixed, alignment_result.unmatched_moving, if (config.pairs_path != null) "explicit" else @tagName(config.selection), match_name, if (config.pairs_path != null) "exact" else @tagName(config.missing), @tagName(config.weight), config.fixed_model, config.moving_model, if (config.reflection) "true" else "false", if (transform.determinant < 0) "true" else "false", transform.determinant, transform.fixed_rank, transform.moving_rank, transform.covariance_rank, if (rotation_unique) "true" else "false", transform.rotation[0][0], transform.rotation[0][1], transform.rotation[0][2], transform.rotation[1][0], transform.rotation[1][1], transform.rotation[1][2], transform.rotation[2][0], transform.rotation[2][1], transform.rotation[2][2], transform.translation[0], transform.translation[1], transform.translation[2] });
    } else {
        if (tm_result) |tm| {
            try out.interface.print("TM-score {d:.6} (reference length {d}, d0 {d:.3} A)\nRMSD under TM-score transform {d:.6} A\n", .{ tm.score, tm.normalization_length, tm.d0, transform.rmsd });
        } else {
            try out.interface.print("RMSD {d:.6} A\n", .{transform.rmsd});
        }
        if (gdt_result) |gdt| try out.interface.print("GDT-TS {d:.6} [P1 {d:.6}, P2 {d:.6}, P4 {d:.6}, P8 {d:.6}]\nGDT-HA {d:.6} [P0.5 {d:.6}, P1 {d:.6}, P2 {d:.6}, P4 {d:.6}]\n", .{ gdt.ts.score, gdt.ts.fractions[0], gdt.ts.fractions[1], gdt.ts.fractions[2], gdt.ts.fractions[3], gdt.ha.score, gdt.ha.fractions[0], gdt.ha.fractions[1], gdt.ha.fractions[2], gdt.ha.fractions[3] });
        if (lddt_result) |lddt| try out.interface.print("lDDT-Cα {d:.6} (reference pairs {d}, radius {d:.1} A, sequence separation {d})\n", .{ lddt.score, lddt.reference_contacts, lddt.inclusion_radius, lddt.sequence_separation });
        try out.interface.print("Matched atoms: {d} (reference selected {d}, mobile selected {d})\nUnmatched: reference {d}, mobile {d}\nDeterminant: {d:.0}\nGeometry rank: reference {d}, mobile {d}, cross-covariance {d}\nRotation unique: {s}\nRotation:\n  {d:.9} {d:.9} {d:.9}\n  {d:.9} {d:.9} {d:.9}\n  {d:.9} {d:.9} {d:.9}\nTranslation (A): {d:.9} {d:.9} {d:.9}\n", .{ alignment_result.pairs.len, alignment_result.selected_fixed, alignment_result.selected_moving, alignment_result.unmatched_fixed, alignment_result.unmatched_moving, transform.determinant, transform.fixed_rank, transform.moving_rank, transform.covariance_rank, if (rotation_unique) "yes" else "no", transform.rotation[0][0], transform.rotation[0][1], transform.rotation[0][2], transform.rotation[1][0], transform.rotation[1][1], transform.rotation[1][2], transform.rotation[2][0], transform.rotation[2][1], transform.rotation[2][2], transform.translation[0], transform.translation[1], transform.translation[2] });
    }
    try out.interface.flush();
    if (config.output_path) |path| {
        if (std.mem.endsWith(u8, path, ".gz")) {
            std.debug.print("zalign: compressed output is not supported; use .pdb, .cif, or .mmcif\n", .{});
            std.process.exit(2);
        }
        const file = try std.Io.Dir.cwd().createFile(io, path, .{});
        defer file.close(io);
        var b: [16384]u8 = undefined;
        var w = file.writer(io, &b);
        if (std.mem.endsWith(u8, path, ".cif") or std.mem.endsWith(u8, path, ".mmcif")) {
            try z.mmcif.writeTransformed(moving, transform, &w.interface);
        } else {
            try z.pdb.writeTransformed(moving, transform, &w.interface);
        }
        try w.interface.flush();
    }
}

test "CLI defaults and explicit correspondence options" {
    const defaults = [_][]const u8{ "zalign", "reference.pdb", "mobile.cif.gz" };
    const a = (try parseArgs(&defaults)).?;
    try std.testing.expectEqual(z.alignment.Selection.ca, a.selection);
    try std.testing.expectEqual(z.alignment.MatchMode.identity, a.match_mode);
    const explicit = [_][]const u8{ "zalign", "--match", "order", "--ref-chain", "A", "--mobile-chain", "B", "r.cif", "m.cif" };
    const b = (try parseArgs(&explicit)).?;
    try std.testing.expectEqual(z.alignment.MatchMode.order, b.match_mode);
    try std.testing.expectEqualStrings("A", b.fixed_chain.?);
    try std.testing.expectEqualStrings("B", b.moving_chain.?);

    const sequence = [_][]const u8{ "zalign", "--match", "sequence", "--missing", "skip", "r.cif", "m.cif" };
    const s = (try parseArgs(&sequence)).?;
    try std.testing.expectEqual(z.alignment.MatchMode.sequence, s.match_mode);
    const non_ca_sequence = [_][]const u8{ "zalign", "--match", "sequence", "--select", "backbone", "r.cif", "m.cif" };
    try std.testing.expectError(error.SequenceMatchRequiresCaSelection, parseArgs(&non_ca_sequence));

    const tm = [_][]const u8{ "zalign", "--fit", "tm", "r.cif", "m.cif" };
    const t = (try parseArgs(&tm)).?;
    try std.testing.expectEqual(FitObjective.tm, t.fit_objective);
    const weighted_tm = [_][]const u8{ "zalign", "--fit", "tm", "--weight", "occupancy", "r.cif", "m.cif" };
    try std.testing.expectError(error.TmScoreRequiresUniformWeight, parseArgs(&weighted_tm));
    const reflected_tm = [_][]const u8{ "zalign", "--fit", "tm", "--allow-reflection", "r.cif", "m.cif" };
    try std.testing.expectError(error.TmScoreRequiresProperRotation, parseArgs(&reflected_tm));

    const pair_args = [_][]const u8{ "zalign", "--pairs", "atoms.tsv", "r.pdb", "m.pdb" };
    const c = (try parseArgs(&pair_args)).?;
    try std.testing.expectEqualStrings("atoms.tsv", c.pairs_path.?);
    const conflicting = [_][]const u8{ "zalign", "--pairs", "atoms.tsv", "--select", "ca", "r.pdb", "m.pdb" };
    try std.testing.expectError(error.PairsOptionConflict, parseArgs(&conflicting));
    const tm_pairs = [_][]const u8{ "zalign", "--fit", "tm", "--pairs", "atoms.tsv", "r.pdb", "m.pdb" };
    try std.testing.expectError(error.TmScoreDoesNotSupportPairFiles, parseArgs(&tm_pairs));
    const reports = [_][]const u8{ "zalign", "--report", "gdt", "--report", "lddt-ca", "r.pdb", "m.pdb" };
    const report_config = (try parseArgs(&reports)).?;
    try std.testing.expect(report_config.reports.gdt and report_config.reports.lddt_ca);
    const non_ca_report = [_][]const u8{ "zalign", "--report", "all", "--select", "backbone", "r.pdb", "m.pdb" };
    try std.testing.expectError(error.CaMetricRequiresCaSelection, parseArgs(&non_ca_report));
}
