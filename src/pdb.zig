//! Minimal, strict PDB coordinate reader and coordinate-preserving writer.
const std = @import("std");
const superposition = @import("superposition.zig");
const gzip = @import("gzip.zig");

pub const Atom = struct {
    line: []const u8,
    hetero: bool,
    name: []const u8,
    res_name: []const u8,
    chain: []const u8,
    res_seq: i32,
    ins_code: u8,
    alt_loc: u8,
    element: []const u8,
    occupancy: f64,
    bfactor: f64,
    coord: superposition.Vec3,
};

pub const Structure = struct {
    source: []u8,
    atoms: []Atom,
    model: u32,
    allocator: std.mem.Allocator,
    pub fn deinit(self: *Structure) void {
        self.allocator.free(self.atoms);
        self.allocator.free(self.source);
    }
};

fn field(line: []const u8, start: usize, end: usize) []const u8 {
    if (start >= line.len) return "";
    return line[start..@min(end, line.len)];
}
fn trimmed(line: []const u8, start: usize, end: usize) []const u8 {
    return std.mem.trim(u8, field(line, start, end), " \t\r");
}
fn formattedAtomName(name: []const u8, element: []const u8) [4]u8 {
    var out = [4]u8{ ' ', ' ', ' ', ' ' };
    const start: usize = if (element.len == 1 and name.len < 4 and (name.len == 0 or !std.ascii.isDigit(name[0]))) 1 else 0;
    @memcpy(out[start .. start + name.len], name);
    return out;
}

pub fn parseFile(allocator: std.mem.Allocator, io: std.Io, path: []const u8, wanted_model: u32) !Structure {
    const data = try gzip.readFile(allocator, io, path);
    return parseDataOwned(allocator, data, wanted_model);
}

/// Parses an allocator-owned PDB buffer. Ownership transfers on both success
/// and error, matching parseFile's lifetime semantics.
pub fn parseDataOwned(allocator: std.mem.Allocator, data: []u8, wanted_model: u32) !Structure {
    errdefer allocator.free(data);
    var atoms = std.ArrayList(Atom).empty;
    errdefer atoms.deinit(allocator);
    var current_model: u32 = 1;
    var saw_model = false;
    var found_model = false;
    var lines = std.mem.splitScalar(u8, data, '\n');
    while (lines.next()) |line| {
        if (std.mem.startsWith(u8, line, "MODEL ")) {
            saw_model = true;
            current_model = std.fmt.parseInt(u32, std.mem.trim(u8, field(line, 10, 14), " "), 10) catch return error.InvalidModelRecord;
            if (current_model == wanted_model) found_model = true;
            continue;
        }
        if (!(std.mem.startsWith(u8, line, "ATOM  ") or std.mem.startsWith(u8, line, "HETATM"))) continue;
        if ((saw_model and current_model != wanted_model) or (!saw_model and wanted_model != 1)) continue;
        found_model = true;
        if (line.len < 54) return error.ShortAtomRecord;
        const x = std.fmt.parseFloat(f64, trimmed(line, 30, 38)) catch return error.InvalidCoordinate;
        const y = std.fmt.parseFloat(f64, trimmed(line, 38, 46)) catch return error.InvalidCoordinate;
        const z = std.fmt.parseFloat(f64, trimmed(line, 46, 54)) catch return error.InvalidCoordinate;
        const occ = if (trimmed(line, 54, 60).len == 0) 1.0 else std.fmt.parseFloat(f64, trimmed(line, 54, 60)) catch return error.InvalidOccupancy;
        if (!std.math.isFinite(x) or !std.math.isFinite(y) or !std.math.isFinite(z)) return error.InvalidCoordinate;
        if (!std.math.isFinite(occ) or occ < 0) return error.InvalidOccupancy;
        const raw_name = field(line, 12, 16);
        var elem = trimmed(line, 76, 78);
        if (elem.len == 0) {
            if (raw_name.len >= 2 and raw_name[0] == ' ') {
                elem = raw_name[1..2];
            } else {
                const nm = std.mem.trim(u8, raw_name, " ");
                var pos: usize = 0;
                while (pos < nm.len and std.ascii.isDigit(nm[pos])) : (pos += 1) {}
                if (pos < nm.len) elem = nm[pos..@min(nm.len, pos + 2)];
            }
        }
        try atoms.append(allocator, .{
            .line = line,
            .hetero = std.mem.startsWith(u8, line, "HETATM"),
            .name = std.mem.trim(u8, raw_name, " "),
            .res_name = trimmed(line, 17, 20),
            .chain = trimmed(line, 21, 22),
            .res_seq = std.fmt.parseInt(i32, trimmed(line, 22, 26), 10) catch return error.InvalidResidueNumber,
            .ins_code = if (line.len > 26) line[26] else ' ',
            .alt_loc = if (line.len > 16) line[16] else ' ',
            .element = elem,
            .occupancy = occ,
            .bfactor = if (trimmed(line, 60, 66).len == 0) 0 else std.fmt.parseFloat(f64, trimmed(line, 60, 66)) catch 0,
            .coord = .{ x, y, z },
        });
    }
    if (!found_model) return error.ModelNotFound;
    return .{ .source = data, .atoms = try atoms.toOwnedSlice(allocator), .model = wanted_model, .allocator = allocator };
}

/// Writes the chosen mobile model as coordinate records. Original PDB columns
/// are preserved except XYZ; non-coordinate records are intentionally omitted.
pub fn writeTransformed(structure: Structure, transform: superposition.Transform, writer: *std.Io.Writer) !void {
    for (structure.atoms, 0..) |atom, atom_index| {
        const p = transform.apply(atom.coord);
        for (p) |x| if (x < -999.9995 or x >= 9999.9995) return error.CoordinateOutOfPdbRange;
        if (atom.line.len != 0) {
            try writer.writeAll(field(atom.line, 0, 30));
            try writer.print("{d:8.3}{d:8.3}{d:8.3}", .{ p[0], p[1], p[2] });
            if (atom.line.len > 54) try writer.writeAll(atom.line[54..]);
            try writer.writeByte('\n');
        } else {
            if (atom.chain.len > 1 or atom.name.len > 4 or atom.res_name.len > 3 or atom.element.len > 2 or atom.res_seq < -999 or atom.res_seq > 9999 or atom_index >= 99999) return error.UnrepresentableAsPdb;
            var res_buf: [16]u8 = undefined;
            const res_text = try std.fmt.bufPrint(&res_buf, "{d}", .{atom.res_seq});
            const atom_name = formattedAtomName(atom.name, atom.element);
            try writer.print("{s:<6}{d:5} {s}{c}{s:>3} {s:1}{s:>4}{c}   {d:8.3}{d:8.3}{d:8.3}{d:6.2}{d:6.2}          {s:>2}\n", .{
                if (atom.hetero) "HETATM" else "ATOM", atom_index + 1, &atom_name, atom.alt_loc, atom.res_name, atom.chain, res_text, atom.ins_code, p[0], p[1], p[2], atom.occupancy, atom.bfactor, atom.element,
            });
        }
    }
    try writer.writeAll("END\n");
}

test "parse altloc, insertion code, and model" {
    const allocator = std.testing.allocator;
    const line = "ATOM      1  CA AGLY B  12A      1.000   2.000   3.000  0.60 20.00           C  ";
    const text = try std.fmt.allocPrint(allocator, "MODEL        2\n{s}\nENDMDL\n", .{line});
    var structure = try parseDataOwned(allocator, text, 2);
    defer structure.deinit();
    try std.testing.expectEqual(@as(usize, 1), structure.atoms.len);
    try std.testing.expectEqualStrings("CA", structure.atoms[0].name);
    try std.testing.expectEqualStrings("B", structure.atoms[0].chain);
    try std.testing.expectEqual(@as(i32, 12), structure.atoms[0].res_seq);
    try std.testing.expectEqual(@as(u8, 'A'), structure.atoms[0].alt_loc);
    try std.testing.expectEqual(@as(u8, 'A'), structure.atoms[0].ins_code);
    try std.testing.expectApproxEqAbs(@as(f64, 0.6), structure.atoms[0].occupancy, 1e-12);
}
