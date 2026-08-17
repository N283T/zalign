pub const fit = @import("fit.zig");
pub const pdb = @import("pdb.zig");
pub const mmcif = @import("mmcif.zig");
pub const gzip = @import("gzip.zig");
pub const correspondence = @import("correspondence.zig");
pub const pairfile = @import("pairfile.zig");

test {
    _ = fit;
    _ = pdb;
    _ = mmcif;
    _ = gzip;
    _ = correspondence;
    _ = pairfile;
}
