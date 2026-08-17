# zsuperpose

`zsuperpose` is a standalone Zig CLI for deterministic structural
superposition and RMSD calculation with explicit atom correspondence. It is an
independent member of the ZBioKit family.

This first MVP deliberately does one workflow well: fit one PDB or mmCIF model
onto another, report the transform, and optionally write all transformed
mobile atoms as PDB or coordinate-only mmCIF. Plain and gzip-compressed inputs
are accepted.

## Build

Zig 0.16.0 or newer is required. There are no runtime or package dependencies.

```sh
zig build test
zig build -Doptimize=ReleaseFast
./zig-out/bin/zsuperpose --help
```

## Examples

```sh
# C-alpha fit; strict correspondence is the default
zsuperpose reference.pdb mobile.pdb

# Backbone fit, tolerate missing atoms, and transform every mobile atom
zsuperpose --select backbone --missing skip \
  --output mobile_fitted.pdb reference.pdb mobile.pdb

# Occupancy-weighted fit with stable machine-readable output
zsuperpose --select heavy --weight occupancy --json reference.pdb mobile.pdb

# Compare both proper and improper orthogonal fits
zsuperpose --allow-reflection reference.pdb mirror_image.pdb

# Select one model from an NMR PDB
zsuperpose --ref-model 4 --mobile-model 7 ensemble.pdb ensemble.pdb

# Cross-format comparison; gzip is detected from the file contents
zsuperpose model.pdb model.cif.gz

# Explicitly map mobile chain B onto reference chain A
zsuperpose --ref-chain A --mobile-chain B reference.cif mobile.cif

# Explicit file-order pairing when identifiers intentionally differ
zsuperpose --match order reference.pdb renumbered-mobile.pdb
```

Diagnostics go to stderr; results go to stdout. Argument errors exit with
status 2 and data, matching, fitting, or output errors exit nonzero.

## Scientific definitions

For corresponding reference coordinates `y_i`, mobile coordinates `x_i`, and
non-negative weights `w_i`, zsuperpose minimizes

```text
sum_i w_i ||R x_i + t - y_i||^2
```

and reports the weighted RMSD in ångströms:

```text
sqrt(sum_i w_i ||R x_i + t - y_i||^2 / sum_i w_i)
```

The reported convention is therefore **mobile to reference**:
`x_reference ≈ R * x_mobile + t`. Calculations use `f64`. The implementation
uses Horn's symmetric quaternion eigensystem (a Kabsch-equivalent proper
least-squares solution), with a deterministic Jacobi eigensolver. RMSD is
recomputed directly after applying the transform.

By default `det(R) = +1`: mirror images cannot fit exactly. With
`--allow-reflection`, the program evaluates the best proper and best improper
orthogonal transforms and returns the lower-RMSD result. A tie remains proper.
The flag permits reflection; it does not force it.

### Atom correspondence

The identity key is:

```text
(author chain ID, author residue number, insertion code, atom name)
```

Residue name is intentionally not part of the key, so the same atom at a
mutated residue can correspond. No sequence alignment, chain assignment, or
atom-name guessing is performed. The default `--missing strict` rejects any
unmatched selected key. `--missing skip` fits the intersection and reports
dropped counts. At least three pairs are required.

For mmCIF, `auth_atom_id`, `auth_comp_id`, `auth_asym_id`, and `auth_seq_id`
are preferred, with the corresponding `label_*` columns as fallbacks. This
keeps correspondence compatible with conventional PDB author numbering.

`--ref-chain ID` and `--mobile-chain ID` restrict the inputs to one author
chain. When both are present, the mobile chain is explicitly mapped to the
reference chain before identity matching; no automatic chain search occurs.

The opt-in `--match order` mode pairs the independently selected,
altloc-collapsed atom lists in file order and requires equal counts. It is
useful for deliberately renumbered structures, but performs no chemical check;
`identity` remains the safer default.

Selections are intentionally small and auditable:

- `ca` (default): atom name `CA`
- `backbone`: `N`, `CA`, `C`, `O`
- `heavy`: elements other than H and D
- `all`: all `ATOM` and `HETATM` records

The default is `ca`, rather than `all`, because it is a useful and predictable
first structural comparison. A general selection language is deferred until
concrete use cases justify it.

### Weights

- `uniform` (default): every pair has weight 1
- `occupancy`: the smaller occupancy of the two corresponding atoms
- `mass`: the reference atom's standard atomic mass

Mass weighting supports common biomolecular elements H, C, N, O, P, S, F, Cl,
Br, I, Na, Mg, K, Ca, Fe, and Zn. It fails explicitly for an unknown element
rather than silently assigning a scientifically arbitrary mass.

### Alternate locations and models

One conformer is chosen independently for each identity key. The highest
occupancy wins; equal occupancies prefer blank altloc, then `A`, then lexical
altloc order. This avoids duplicate correspondence keys while retaining a
clear deterministic rule. Model numbers are selected explicitly with
`--ref-model` and `--mobile-model`; both default to 1. A missing requested
model is an error. Models are never mixed or fitted as an implicit ensemble.

### Transformed coordinate output

The fit selection determines the transform, but `--output` applies it to every
`ATOM`/`HETATM` record in the selected mobile model. Output format is selected
by the `.cif`/`.mmcif` extension; other names produce PDB. For PDB input and
PDB output, original coordinate-record columns are preserved except XYZ. Other
combinations create a standards-readable coordinate table. Headers,
connectivity, crystallographic metadata, and records for other models are
intentionally not round-tripped. Values that PDB cannot represent, including
out-of-range coordinates and multi-character chain IDs, are rejected rather
than truncated; mmCIF output does not have those PDB field-width limitations.

## Validation

The test suite includes exact rotation/translation, a mirrored tetrahedron,
strict/skip correspondence, altloc selection, and a weighted noisy fixture
whose transform and RMSD were independently generated with NumPy SVD. Local
development smoke tests use clean AlphaFold DB PDBs under `/Users/nagaet/pdb`
and experimental structures for alternate locations, insertion codes, and
multiple models. PyMOL 3.1 `pair_fit` is the external oracle for explicit,
unweighted proper fits; `align` is not used because it adds sequence alignment
and outlier rejection.

`/Users/nagaet/pdb` is read-only validation input. No source dataset is copied
or modified by the tool or tests.

## MVP boundaries and design notes

Implemented now:

- dependency-free Zig library and CLI
- PDB and mmCIF `_atom_site`, including gzip-compressed input
- `ATOM`/`HETATM`, altlocs, insertion codes, and specified models
- author-identity correspondence with strict or intersection behavior
- explicit reference/mobile chain selection and mapping
- explicit identity or equal-length file-order correspondence
- CA/backbone/heavy/all selection
- uniform/occupancy/mass weights
- proper and opt-in improper fitting
- text/JSON transform reporting and transformed PDB/mmCIF output

Deliberately deferred:

- metadata-preserving mmCIF transformed output
- custom correspondence files and automatic chain assignment
- sequence alignment, automatic chain assignment, symmetry/assembly expansion
- trajectories, batches, iterative outlier rejection, and custom weights
- rank diagnostics for collinear/coplanar selections (the returned optimum is
  valid, but the transform can be non-unique)

These are explicit boundaries, not implied behaviors. The core API already
accepts coordinate and weight arrays directly, so future parsers and explicit
pairing modes do not need to change the numerical definition.

## License

MIT
