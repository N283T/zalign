# zalign

`zalign` is a protein structure alignment, superposition, and scoring tool
written in Zig. It is a standalone CLI and library, and an independent member
of the ZBioKit family. Here, **alignment means structural correspondence and
geometric alignment**, not a sequence-alignment-only tool.

The MVP deliberately keeps the proven workflow small: establish explicit atom
correspondence, fit one PDB or mmCIF model onto another, report RMSD and the
transform, and optionally write all transformed mobile atoms as PDB or
coordinate-only mmCIF. Plain and gzip-compressed inputs are accepted.

## Build

Zig 0.16.0 or newer is required. There are no runtime or package dependencies.

```sh
zig build test
zig build -Doptimize=ReleaseFast
./zig-out/bin/zalign --help
```

## Examples

```sh
# C-alpha fit; strict correspondence is the default
zalign reference.pdb mobile.pdb

# Backbone fit, tolerate missing atoms, and transform every mobile atom
zalign --select backbone --missing skip \
  --output mobile_fitted.pdb reference.pdb mobile.pdb

# Occupancy-weighted fit with stable machine-readable output
zalign --select heavy --weight occupancy --json reference.pdb mobile.pdb

# Compare both proper and improper orthogonal fits
zalign --allow-reflection reference.pdb mirror_image.pdb

# Select one model from an NMR PDB
zalign --ref-model 4 --mobile-model 7 ensemble.pdb ensemble.pdb

# Cross-format comparison; gzip is detected from the file contents
zalign model.pdb model.cif.gz

# Explicitly map mobile chain B onto reference chain A
zalign --ref-chain A --mobile-chain B reference.cif mobile.cif

# Explicit file-order pairing when identifiers intentionally differ
zalign --match order reference.pdb renumbered-mobile.pdb

# Align renumbered single chains by exact residue-name sequence, allowing gaps
zalign --match sequence --missing skip \
  --ref-chain A --mobile-chain B reference.cif mobile.cif

# Pair arbitrary author-identified atoms using an explicit pair list
zalign --pairs atom-pairs.tsv reference.cif mobile.cif
```

Diagnostics go to stderr; results go to stdout. Argument errors exit with
status 2 and data, alignment, superposition, scoring, or output errors exit
nonzero.

## Architecture and scope

One CLI and repository own the complete structure-alignment workflow, while
the implementation keeps three independently testable layers:

1. `alignment`: residue/atom selection and correspondence
2. `superposition`: rotation, translation, reflection policy, and transformed
   coordinates
3. `scoring`: metrics computed from an alignment and transform

RMSD is the first scoring metric and is currently returned with the
superposition result for CLI compatibility. The actual weighted RMSD
calculation lives in the independent `scoring` module. Future TM-score, GDT,
and lDDT implementations belong in the same CLI and repository rather than in
separate tools. They are not claimed as implemented yet.

## Scientific definitions

For corresponding reference coordinates `y_i`, mobile coordinates `x_i`, and
non-negative weights `w_i`, zalign minimizes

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

The result also reports numerical ranks (0–3) for the centered reference and
mobile coordinate configurations and their cross-covariance. Rank 0 means all
positive-weight coordinates are coincident, rank 1 is collinear, rank 2 is
coplanar, and rank 3 spans 3D. Eigenvalues greater than `1e-12` of the largest
eigenvalue are counted (using the Gram matrix for cross-covariance). A proper
rotation is unique at cross-covariance rank 2 or 3. If reflection is allowed,
rank 3 is required because planar data cannot determine the normal's sign. The
CLI warns when the transform is non-unique under the selected policy, but still
returns a valid, deterministically chosen optimum.

By default `det(R) = +1`: mirror images cannot fit exactly. With
`--allow-reflection`, the program evaluates the best proper and best improper
orthogonal transforms and returns the lower-RMSD result. A tie remains proper.
The flag permits reflection; it does not force it.

### Atom correspondence

The identity key is:

```text
(author chain ID, author residue number, insertion code, atom name)
```

Residue name is intentionally not part of the identity key, so the same atom
at a mutated residue can correspond. Identity mode performs no sequence
alignment, chain assignment, or atom-name guessing. The default `--missing
strict` rejects any unmatched selected key. `--missing skip` fits the
intersection and reports dropped counts. At least three pairs are required.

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

The opt-in `--match sequence` mode is a conservative first sequence-derived
correspondence for renumbered chains and simple insertions/deletions. It:

- operates on CA atoms only (`--select ca`),
- requires each filtered input to contain exactly one author chain,
- computes a longest common subsequence (LCS) of exact, case-sensitive residue
  names in coordinate-record order, and
- pairs the CA atoms of the retained residue-name matches.

It does not use a substitution matrix: a mutation is represented as one
unmatched residue on each side rather than being guessed as a correspondence.
Repeated-residue ties are deterministic: an exact diagonal match wins first,
then a reference-side gap. With `--missing strict`, any residue omitted by the
LCS is an error; use `--missing skip` to accept substitutions or gaps and fit
the reported intersection. Multi-chain inputs must be narrowed explicitly
with `--ref-chain` and `--mobile-chain`; automatic chain assignment remains out
of scope. The implementation uses quadratic time and one byte per pair of
input residues for traceback, so it targets ordinary protein chains rather
than chromosome-scale sequences.

`--pairs FILE` reads an explicit one-to-one pair list and bypasses `--select`,
`--missing`, `--match`, and chain filtering. Those options are rejected when
combined with `--pairs`, rather than silently ignored. Each non-comment line
has eight whitespace-separated fields:

```text
ref_chain ref_resseq ref_icode ref_atom mobile_chain mobile_resseq mobile_icode mobile_atom
A         10         .         CA       B            42            A            N
```

`.` or `?` represents a blank chain or insertion code. Blank lines, full-line
comments, and trailing `#` comments are allowed. Residue numbers are signed
author residue numbers; chain IDs may contain multiple characters but no
whitespace. Every requested identity must exist, each atom may occur in only
one pair, and at least three pairs are required. Alternate locations are
collapsed by the same occupancy rule as other modes. `--weight` still applies
to explicit pairs. In JSON output, this mode reports `"selection":"explicit"`,
`"match":"pairs"`, and `"missing_policy":"exact"`.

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
strict/skip correspondence, altloc selection, sequence-derived correspondence
across renumbering and a residue replacement, multi-chain rejection, and a
weighted noisy fixture whose transform and RMSD were independently generated
with NumPy SVD. Local development smoke tests use clean AlphaFold DB structures
under `/Users/nagaet/pdb` and experimental structures for alternate locations,
insertion codes, and multiple models. PyMOL 3.1 `pair_fit` is the external
oracle for explicit, unweighted proper fits; `align` is not used because it
adds sequence alignment and outlier rejection.

`/Users/nagaet/pdb` is read-only validation input. No source dataset is copied
or modified by the tool or tests.

## MVP boundaries and design notes

Implemented now:

- dependency-free Zig library and CLI
- PDB and mmCIF `_atom_site`, including gzip-compressed input
- `ATOM`/`HETATM`, altlocs, insertion codes, and specified models
- author-identity correspondence with strict or intersection behavior
- explicit reference/mobile chain selection and mapping
- identity, equal-length file-order, and exact-residue LCS CA correspondence
- custom one-to-one author-identifier pair files
- CA/backbone/heavy/all selection
- uniform/occupancy/mass weights
- proper and opt-in improper fitting
- numerical geometry-rank and rotation-uniqueness diagnostics
- independently testable alignment, superposition, and RMSD-scoring modules
- text/JSON transform reporting and transformed PDB/mmCIF output

Deliberately deferred:

- metadata-preserving mmCIF transformed output
- substitution-matrix sequence alignment, automatic chain assignment,
  symmetry/assembly expansion
- TM-score, GDT, lDDT, and additional structural scores
- trajectories, batches, iterative outlier rejection, and custom weights

These are explicit boundaries, not implied behaviors. The core API already
accepts coordinate and weight arrays directly, so future parsers and explicit
pairing modes do not need to change the numerical definition.

## License

MIT
