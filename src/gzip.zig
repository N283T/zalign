//! Bounded gzip-aware file reading using Zig's native flate decoder.
const std = @import("std");
const max_size = 1024 * 1024 * 1024;

pub fn readFile(allocator: std.mem.Allocator, io: std.Io, path: []const u8) ![]u8 {
    const raw = try std.Io.Dir.cwd().readFileAlloc(io, path, allocator, .limited(max_size));
    if (!(raw.len >= 2 and raw[0] == 0x1f and raw[1] == 0x8b)) return raw;
    defer allocator.free(raw);
    var input = std.Io.Reader.fixed(raw);
    var window: [std.compress.flate.max_window_len]u8 = undefined;
    var decoder = std.compress.flate.Decompress.init(&input, .gzip, &window);
    var output: std.Io.Writer.Allocating = .init(allocator);
    errdefer output.deinit();
    while (true) {
        const used = output.written().len;
        if (used > max_size) return error.DecompressedFileTooBig;
        _ = decoder.reader.stream(&output.writer, .limited(max_size + 1 - used)) catch |err| switch (err) {
            error.EndOfStream => break,
            error.WriteFailed => return error.OutOfMemory,
            error.ReadFailed => if (decoder.err) |detail| return detail else return err,
        };
    }
    if (output.written().len > max_size) return error.DecompressedFileTooBig;
    switch (decoder.container_metadata) {
        .gzip => |metadata| {
            var crc: std.hash.Crc32 = .init();
            crc.update(output.written());
            if (crc.final() != metadata.crc) return error.WrongGzipChecksum;
            if (@as(u32, @truncate(output.written().len)) != metadata.count) return error.WrongGzipSize;
        },
        .zlib, .raw => {},
    }
    return output.toOwnedSlice();
}
