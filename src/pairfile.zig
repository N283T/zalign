//! Parser for explicit author-identifier atom pair lists.
const std = @import("std");
const gzip = @import("gzip.zig");
const correspondence = @import("correspondence.zig");

pub const File = struct {
    source: []u8,
    pairs: []correspondence.ExplicitPair,
    allocator: std.mem.Allocator,

    pub fn deinit(self: *File) void {
        self.allocator.free(self.pairs);
        self.allocator.free(self.source);
    }
};

fn identity(chain_text: []const u8, seq_text: []const u8, ins_text: []const u8, atom_name: []const u8) !correspondence.AtomIdentity {
    if (atom_name.len == 0) return error.InvalidPairAtomName;
    const chain = if (std.mem.eql(u8, chain_text, ".") or std.mem.eql(u8, chain_text, "?")) "" else chain_text;
    const ins_code: u8 = if (std.mem.eql(u8, ins_text, ".") or std.mem.eql(u8, ins_text, "?")) ' ' else if (ins_text.len == 1) ins_text[0] else return error.InvalidPairInsertionCode;
    const res_seq = std.fmt.parseInt(i32, seq_text, 10) catch return error.InvalidPairResidueNumber;
    return .{ .chain = chain, .res_seq = res_seq, .ins_code = ins_code, .name = atom_name };
}

pub fn parseFile(allocator: std.mem.Allocator, io: std.Io, path: []const u8) !File {
    const data = try gzip.readFile(allocator, io, path);
    return parseDataOwned(allocator, data);
}

/// Each non-comment line has eight whitespace-separated fields:
/// ref_chain ref_resseq ref_icode ref_atom mobile_chain mobile_resseq
/// mobile_icode mobile_atom. A dot or question mark denotes a blank chain or
/// insertion code.
pub fn parseDataOwned(allocator: std.mem.Allocator, data: []u8) !File {
    errdefer allocator.free(data);
    var pairs = std.ArrayList(correspondence.ExplicitPair).empty;
    errdefer pairs.deinit(allocator);
    var lines = std.mem.splitScalar(u8, data, '\n');
    while (lines.next()) |raw_line| {
        const content = if (std.mem.indexOfScalar(u8, raw_line, '#')) |i| raw_line[0..i] else raw_line;
        const line = std.mem.trim(u8, content, " \t\r");
        if (line.len == 0) continue;
        var fields: [8][]const u8 = undefined;
        var count: usize = 0;
        var tokens = std.mem.tokenizeAny(u8, line, " \t\r");
        while (tokens.next()) |token| {
            if (count == fields.len) return error.InvalidPairColumnCount;
            fields[count] = token;
            count += 1;
        }
        if (count != fields.len) return error.InvalidPairColumnCount;
        try pairs.append(allocator, .{
            .fixed = try identity(fields[0], fields[1], fields[2], fields[3]),
            .moving = try identity(fields[4], fields[5], fields[6], fields[7]),
        });
    }
    if (pairs.items.len < 3) return error.TooFewExplicitPairs;
    return .{ .source = data, .pairs = try pairs.toOwnedSlice(allocator), .allocator = allocator };
}

test "parse explicit pairs with blank identifiers and comments" {
    const allocator = std.testing.allocator;
    const data = try allocator.dupe(u8,
        \\# reference                    mobile
        \\A 1 . CA B 11 ? N
        \\. -2 A C ? 42 . O # trailing comment
        \\LONG 3 . CB OTHER 9 B CG
        \\
    );
    var parsed = try parseDataOwned(allocator, data);
    defer parsed.deinit();
    try std.testing.expectEqual(@as(usize, 3), parsed.pairs.len);
    try std.testing.expectEqualStrings("", parsed.pairs[1].fixed.chain);
    try std.testing.expectEqual(@as(i32, -2), parsed.pairs[1].fixed.res_seq);
    try std.testing.expectEqual(@as(u8, 'A'), parsed.pairs[1].fixed.ins_code);
    try std.testing.expectEqualStrings("OTHER", parsed.pairs[2].moving.chain);
}

test "reject malformed explicit pair row" {
    const allocator = std.testing.allocator;
    const data = try allocator.dupe(u8, "A 1 . CA B 2 .\n");
    try std.testing.expectError(error.InvalidPairColumnCount, parseDataOwned(allocator, data));
}
