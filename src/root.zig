pub const alignment = @import("alignment.zig");
pub const superposition = @import("superposition.zig");
pub const scoring = @import("scoring.zig");
pub const pdb = @import("pdb.zig");
pub const mmcif = @import("mmcif.zig");
pub const gzip = @import("gzip.zig");
pub const pairfile = @import("pairfile.zig");

// Transitional library aliases for the pre-rename 0.1.0 API.
pub const correspondence = alignment;
pub const fit = superposition;

test {
    _ = alignment;
    _ = superposition;
    _ = scoring;
    _ = pdb;
    _ = mmcif;
    _ = gzip;
    _ = pairfile;
}
