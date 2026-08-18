//! Minimal mmCIF `_atom_site` reader using author identifiers when available.
const std = @import("std");
const pdb = @import("pdb.zig");
const gzip = @import("gzip.zig");
const superposition = @import("superposition.zig");

fn isMissing(s: []const u8) bool {
    return std.mem.eql(u8, s, ".") or std.mem.eql(u8, s, "?");
}
fn isControl(s: []const u8) bool {
    return std.mem.eql(u8, s, "loop_") or std.mem.eql(u8, s, "stop_") or std.mem.startsWith(u8, s, "data_") or std.mem.startsWith(u8, s, "save_") or std.mem.startsWith(u8, s, "_");
}

fn tokenize(allocator: std.mem.Allocator, data: []const u8) ![][]const u8 {
    var out = std.ArrayList([]const u8).empty;
    errdefer out.deinit(allocator);
    var i: usize = 0;
    var line_start = true;
    while (i < data.len) {
        if (std.ascii.isWhitespace(data[i])) {
            line_start = data[i] == '\n';
            i += 1;
            continue;
        }
        if (data[i] == '#') {
            while (i < data.len and data[i] != '\n') i += 1;
            continue;
        }
        if (line_start and data[i] == ';') {
            const start = i + 1;
            i += 1;
            while (i < data.len) : (i += 1) if (data[i] == '\n' and i + 1 < data.len and data[i + 1] == ';') break;
            if (i >= data.len) return error.UnterminatedTextField;
            try out.append(allocator, data[start..i]);
            i += 2;
            while (i < data.len and data[i] != '\n') i += 1;
            line_start = true;
            continue;
        }
        line_start = false;
        if (data[i] == '\'' or data[i] == '"') {
            const quote = data[i];
            i += 1;
            const start = i;
            while (i < data.len and data[i] != quote) i += 1;
            if (i >= data.len) return error.UnterminatedQuotedValue;
            try out.append(allocator, data[start..i]);
            i += 1;
            continue;
        }
        const start = i;
        while (i < data.len and !std.ascii.isWhitespace(data[i]) and data[i] != '#') i += 1;
        try out.append(allocator, data[start..i]);
    }
    return out.toOwnedSlice(allocator);
}
fn col(tags: []const []const u8, name: []const u8) ?usize {
    for (tags, 0..) |tag, i| if (std.mem.eql(u8, tag, name)) return i;
    return null;
}
fn choose(row: []const []const u8, primary: ?usize, fallback: ?usize) ?[]const u8 {
    if (primary) |i| if (!isMissing(row[i])) return row[i];
    if (fallback) |i| if (!isMissing(row[i])) return row[i];
    return null;
}
fn number(s: []const u8) !f64 {
    const x = std.fmt.parseFloat(f64, s) catch return error.InvalidAtomSiteNumber;
    if (!std.math.isFinite(x)) return error.InvalidAtomSiteNumber;
    return x;
}

pub fn parseFile(allocator: std.mem.Allocator, io: std.Io, path: []const u8, wanted_model: u32) !pdb.Structure {
    const data = try gzip.readFile(allocator, io, path);
    return parseDataOwned(allocator, data, wanted_model);
}
pub fn parseDataOwned(allocator: std.mem.Allocator, data: []u8, wanted_model: u32) !pdb.Structure {
    errdefer allocator.free(data);
    const tokens = try tokenize(allocator, data);
    defer allocator.free(tokens);
    var atoms = std.ArrayList(pdb.Atom).empty;
    errdefer atoms.deinit(allocator);
    var found_loop = false;
    var found_model = false;
    var i: usize = 0;
    while (i < tokens.len) {
        if (!std.mem.eql(u8, tokens[i], "loop_")) {
            i += 1;
            continue;
        }
        i += 1;
        const tag_start = i;
        while (i < tokens.len and std.mem.startsWith(u8, tokens[i], "_")) i += 1;
        const tags = tokens[tag_start..i];
        if (tags.len == 0) continue;
        var atom_loop = false;
        for (tags) |tag| if (std.mem.startsWith(u8, tag, "_atom_site.")) {
            atom_loop = true;
            break;
        };
        const value_start = i;
        while (i < tokens.len and !isControl(tokens[i])) i += 1;
        if (!atom_loop) continue;
        found_loop = true;
        const values = tokens[value_start..i];
        if (values.len % tags.len != 0) return error.MalformedAtomSiteLoop;
        const cx = col(tags, "_atom_site.Cartn_x") orelse return error.MissingCoordinateColumn;
        const cy = col(tags, "_atom_site.Cartn_y") orelse return error.MissingCoordinateColumn;
        const cz = col(tags, "_atom_site.Cartn_z") orelse return error.MissingCoordinateColumn;
        const atom_auth = col(tags, "_atom_site.auth_atom_id");
        const atom_label = col(tags, "_atom_site.label_atom_id");
        const comp_auth = col(tags, "_atom_site.auth_comp_id");
        const comp_label = col(tags, "_atom_site.label_comp_id");
        const chain_auth = col(tags, "_atom_site.auth_asym_id");
        const chain_label = col(tags, "_atom_site.label_asym_id");
        const seq_auth = col(tags, "_atom_site.auth_seq_id");
        const seq_label = col(tags, "_atom_site.label_seq_id");
        const elem = col(tags, "_atom_site.type_symbol");
        const alt = col(tags, "_atom_site.label_alt_id");
        const ins = col(tags, "_atom_site.pdbx_PDB_ins_code");
        const occ = col(tags, "_atom_site.occupancy");
        const bfac = col(tags, "_atom_site.B_iso_or_equiv");
        const model_col = col(tags, "_atom_site.pdbx_PDB_model_num");
        const group = col(tags, "_atom_site.group_PDB");
        var r: usize = 0;
        while (r < values.len) : (r += tags.len) {
            const row = values[r .. r + tags.len];
            const model = if (model_col) |c| std.fmt.parseInt(u32, row[c], 10) catch return error.InvalidModelNumber else 1;
            if (model != wanted_model) continue;
            found_model = true;
            const name = choose(row, atom_auth, atom_label) orelse return error.MissingAtomName;
            const res = choose(row, comp_auth, comp_label) orelse return error.MissingResidueName;
            const chain = choose(row, chain_auth, chain_label) orelse "";
            const seq = choose(row, seq_auth, seq_label) orelse return error.MissingResidueNumber;
            const occupancy = if (occ) |c| if (isMissing(row[c])) 1 else try number(row[c]) else 1;
            if (occupancy < 0) return error.InvalidOccupancy;
            const alt_text = if (alt) |c| row[c] else ".";
            const ins_text = if (ins) |c| row[c] else "?";
            try atoms.append(allocator, .{ .line = "", .hetero = if (group) |c| std.ascii.eqlIgnoreCase(row[c], "HETATM") else false, .name = name, .res_name = res, .chain = chain, .res_seq = std.fmt.parseInt(i32, seq, 10) catch return error.InvalidResidueNumber, .ins_code = if (isMissing(ins_text) or ins_text.len == 0) ' ' else ins_text[0], .alt_loc = if (isMissing(alt_text) or alt_text.len == 0) ' ' else alt_text[0], .element = if (elem) |c| row[c] else "", .occupancy = occupancy, .bfactor = if (bfac) |c| if (isMissing(row[c])) 0 else try number(row[c]) else 0, .coord = .{ try number(row[cx]), try number(row[cy]), try number(row[cz]) } });
        }
    }
    if (!found_loop) return error.NoAtomSiteLoop;
    if (!found_model) return error.ModelNotFound;
    return .{ .source = data, .atoms = try atoms.toOwnedSlice(allocator), .model = wanted_model, .allocator = allocator };
}

fn writeToken(writer: *std.Io.Writer, value: []const u8) !void {
    if (value.len == 0) return writer.writeByte('.');
    var needs_quote = value[0] == '_' or value[0] == '#' or value[0] == '$' or value[0] == ';' or value[0] == '\'' or value[0] == '"';
    for (value) |c| if (std.ascii.isWhitespace(c) or c == '#') {
        needs_quote = true;
        break;
    };
    if (!needs_quote) return writer.writeAll(value);
    if (std.mem.indexOfScalar(u8, value, '\'') == null) return writer.print("'{s}'", .{value});
    if (std.mem.indexOfScalar(u8, value, '"') == null) return writer.print("\"{s}\"", .{value});
    return error.UnrepresentableCifToken;
}

/// Writes a coordinate-only mmCIF data block for the transformed mobile model.
pub fn writeTransformed(structure: pdb.Structure, transform: superposition.Transform, writer: *std.Io.Writer) !void {
    try writer.writeAll(
        "data_zalign\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n_atom_site.label_atom_id\n_atom_site.label_alt_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n_atom_site.pdbx_PDB_ins_code\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.auth_seq_id\n_atom_site.auth_comp_id\n_atom_site.auth_asym_id\n_atom_site.auth_atom_id\n_atom_site.pdbx_PDB_model_num\n",
    );
    for (structure.atoms, 0..) |atom, i| {
        const p = transform.apply(atom.coord);
        try writer.print("{s} {d} ", .{ if (atom.hetero) "HETATM" else "ATOM", i + 1 });
        try writeToken(writer, atom.element);
        try writer.writeByte(' ');
        try writeToken(writer, atom.name);
        try writer.writeByte(' ');
        if (atom.alt_loc == ' ') try writer.writeByte('.') else try writer.writeByte(atom.alt_loc);
        try writer.writeByte(' ');
        try writeToken(writer, atom.res_name);
        try writer.writeByte(' ');
        try writeToken(writer, atom.chain);
        try writer.print(" {d} ", .{atom.res_seq});
        if (atom.ins_code == ' ') try writer.writeByte('?') else try writer.writeByte(atom.ins_code);
        try writer.print(" {d:.6} {d:.6} {d:.6} {d:.2} {d:.2} {d} ", .{ p[0], p[1], p[2], atom.occupancy, atom.bfactor, atom.res_seq });
        try writeToken(writer, atom.res_name);
        try writer.writeByte(' ');
        try writeToken(writer, atom.chain);
        try writer.writeByte(' ');
        try writeToken(writer, atom.name);
        try writer.print(" {d}\n", .{structure.model});
    }
    try writer.writeAll("#\n");
}

test "author identifiers and model" {
    const allocator = std.testing.allocator;
    const input = "data_x\nloop_\n_atom_site.group_PDB\n_atom_site.type_symbol\n_atom_site.label_atom_id\n_atom_site.label_alt_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n_atom_site.pdbx_PDB_ins_code\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.auth_seq_id\n_atom_site.auth_comp_id\n_atom_site.auth_asym_id\n_atom_site.auth_atom_id\n_atom_site.pdbx_PDB_model_num\nATOM C CA A GLY X 1 B 1 2 3 0.6 12 42 GLY Q CA 2\n";
    var s = try parseDataOwned(allocator, try allocator.dupe(u8, input), 2);
    defer s.deinit();
    try std.testing.expectEqual(@as(usize, 1), s.atoms.len);
    try std.testing.expectEqualStrings("Q", s.atoms[0].chain);
    try std.testing.expectEqual(@as(i32, 42), s.atoms[0].res_seq);
    try std.testing.expectEqual(@as(u8, 'B'), s.atoms[0].ins_code);
}
