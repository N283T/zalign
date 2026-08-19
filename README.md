# zalign

`zalign` is a protein structure alignment, superposition, and scoring tool
written in Zig. It is a standalone CLI and library, and an independent member
of the ZBioKit family. Here, **alignment means structural correspondence and
geometric alignment**, not a sequence-alignment-only tool.

The implementation establishes explicit atom correspondence, fits one PDB or
mmCIF model onto another using either RMSD or TM-score as the objective,
reports the score and transform, and can write all transformed mobile atoms as
PDB or coordinate-only mmCIF. Plain and gzip-compressed inputs are accepted.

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

# Standard protein CA TM-score fit, normalized by reference-chain length
zalign --fit tm --ref-chain A --mobile-chain B reference.cif mobile.cif

# Keep the RMSD transform, but also evaluate optimized GDT and lDDT-Cα
zalign --report all --missing skip reference.cif mobile.cif

# Machine-readable GDT only; --report is repeatable
zalign --report gdt --json reference.pdb mobile.pdb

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
2. `superposition`: rotation, translation, reflection policy, metric-specific
   transform searches, and transformed coordinates
3. `scoring`: pure fixed-coordinate/transform metric evaluation

Weighted RMSD, standard protein TM-score, optimized GDT-TS/GDT-HA, and
lDDT-Cα are implemented. Pure score evaluation lives in the independent
`scoring` module; least-squares and metric-specific transform searches live in
`superposition`. `--fit rmsd|tm` alone chooses the transform used for RMSD and
`--output`; `--report gdt|lddt-ca|all` adds evaluations without changing that
transform objective. This distinction is also explicit in JSON.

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

### TM-score

`--fit tm` selects the standard, unweighted protein CA TM-score objective for a
fixed correspondence. For matched reference coordinates `y_i`, mobile
coordinates `x_i`, and the full selected reference-chain CA length `L_ref`,
zalign searches for a proper rigid transform maximizing

```text
TM-score = (1 / L_ref) sum_i 1 / (1 + (d_i / d0)^2)
d_i      = ||R x_i + t - y_i||
```

For proteins, the length scale in ångströms is

```text
d0 = 0.5                                      when L_ref <= 21
d0 = max(0.5, 1.24 cbrt(L_ref - 15) - 1.8)  otherwise
```

The score is directional: `REFERENCE MOBILE` normalizes by the selected
reference length. Matched pairs appear in the sum; unmatched reference
residues remain in the denominator and therefore contribute zero. The
reported `rmsd_angstrom` is the all-pair RMSD under the **TM-score-optimal**
transform, not the minimum-RMSD value. Rotation, translation, and `--output`
likewise use the TM-score transform.

TM-score is not obtained by merely evaluating the RMSD-optimal transform.
Following the final fixed-correspondence search in the official
[TMscore.cpp](https://zhanggroup.org/TM-score/TMscore.cpp) and
[USalign.cpp](https://zhanggroup.org/US-align/bin/module/USalign.cpp), zalign
uses deterministic multistart proper fits from every contiguous fragment at up
to six lengths (`N`, `floor(N/2)`, ..., `4`). Each seed is expanded by distance
subset refits for at most 20 iterations. The search cutoff uses
`clamp(d0, 4.5, 8.0)`; the final score always sums every matched pair. This is
the established deterministic heuristic, not a claim of a mathematically
guaranteed global maximum.

The initial standard implementation intentionally requires `--select ca`,
`--weight uniform`, a proper rotation, one author chain per filtered input,
and protein `ATOM` CA records. It rejects `--allow-reflection`, nonuniform
weights, multi-chain domains, CA-named `HETATM` records, and `--pairs` rather
than silently labeling a nonstandard variant as TM-score. Identity, order, and
sequence-derived correspondence modes are supported. Use chain filters when
the input contains multiple protein chains.

### GDT-TS and GDT-HA

`--report gdt` evaluates protein Cα GDT for the established fixed
correspondence. It does **not** count distances under the RMSD- or TM-score-
selected output transform. For each candidate transform in the official
TMscore contiguous-fragment/distance-subset search, zalign independently keeps
the largest count at 0.5, 1, 2, 4, and 8 Å. Thus the five maxima can come from
different transforms; there is no single GDT transform. The reported scores
are

```text
GDT-TS = (P1 + P2 + P4 + P8) / 4
GDT-HA = (P0.5 + P1 + P2 + P4) / 4
```

where each `Pd` is the maximum matched Cα count divided by the full selected
reference-chain Cα length. Unmatched reference residues remain in that
denominator and contribute zero, so the score is directional. The proper,
uniform search is the official deterministic heuristic, not a proof of the
mathematical global maximum.

Definitions and implementation behavior were checked against the
[CASP GDT description](https://predictioncenter.org/casp16/doc/help.html#GDT_TS),
the [original LGA/GDT paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC168977/),
and official [TMscore.cpp](https://zhanggroup.org/TM-score/TMscore.cpp).

There is a historical boundary discrepancy: CASP/LGA descriptions and old
TMscore Fortran use `distance <= cutoff`, while current official
`TMscore.cpp` prints and implements `distance < cutoff`. zalign deliberately
uses the current C++ strict convention for reproducible oracle agreement. This
only differs for an exactly-on-cutoff synthetic case. The public
`scoring.gdtAtTransform` primitive is explicitly a fixed-transform evaluator;
it is not presented as formal optimized GDT.

The initial CLI report requires CA selection, one protein `ATOM` chain per
filtered input, and correspondence produced by identity, order, or sequence
mode. Explicit atom-pair files are rejected. Fit weights and reflection policy
can affect an RMSD output transform but never the independently searched,
unweighted proper GDT evaluation.

### lDDT-Cα

`--report lddt-ca` evaluates a deliberately named Cα-only lDDT variant. It is
superposition-independent: no rotation or translation participates. From the
full selected reference Cα domain, every unordered pair at reference distance
strictly below the standard 15 Å inclusion radius is eligible. The score is
the mean fraction whose model/reference distance difference passes 0.5, 1, 2,
and 4 Å. Following OpenStructure 2.11.1's official scorer, tolerance boundaries
are inclusive (`difference <= cutoff`). The standard sequence separation is
zero: distinct residues, including adjacent residues, are retained. The pure
API exposes a sequence-position exclusion for focused testing, while the CLI
fixes the standard value until richer residue metadata is needed.

The reference contact set is the denominator. If a corresponding mobile Cα is
missing, every reference contact involving it stays in the denominator and
contributes zero at all four thresholds; extra mobile atoms are ignored.
Consequently lDDT-Cα is directional. It is not all-atom lDDT: it has no side-
chain contacts or symmetry handling, compound-library expected atoms, or
stereochemical clash/bond/angle checks. JSON therefore uses the unambiguous
`lddt_ca` name and reports cutoff fractions, reference-pair count, radius, and
sequence separation.

The CA restriction and contact semantics follow the
[original lDDT paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC3799472/) and
[OpenStructure lDDT documentation](https://openstructure.org/docs/2.11/mol/alg/lddt/).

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
with NumPy SVD. TM-score tests cover the `d0` boundary, reference-length
normalization, exact rigid transforms, and a 10-inlier/1-outlier case that
distinguishes TM optimization from evaluating an RMSD fit. GDT tests separate
the fixed-transform primitive from cutoff-wise maxima and cover strict
boundaries, reference normalization, outliers, and short fits. lDDT-Cα tests
cover rigid-transform independence, missing-contact zero contributions,
sequence-neighbor exclusion, inclusive tolerance boundaries, strict radius
boundaries, and no-contact errors. Local development smoke tests use clean
AlphaFold DB structures under `/Users/nagaet/pdb` and
experimental structures for alternate locations, insertion codes, and
multiple models. PyMOL 3.1 `pair_fit` is the external RMSD oracle.

`tools/validate-tmscore-oracle.sh REFERENCE MOBILE` downloads and checksum-
verifies the official USalign 20260527 source, compiles it in a temporary
directory, runs fixed-index correspondence with `-TMscore 1`, and compares the
reference-normalized score to `zalign --fit tm`. The pinned source SHA-256 is
`5e05ddcd66d7ca7553954b7df94e938fcfbf1a5d94a81edf5b04e80f8d8913f5`.
The validation inputs must be compatible clean single-chain protein structures
whose CA residues correspond by index and by zalign's match mode. For 1D3Z
model 1 fitted onto 1UBQ, both contain 76 CA atoms; zalign reports
`0.974698778` and USalign prints `0.97470`.

`tools/validate-gdt-oracle.sh REFERENCE MOBILE` checksum-verifies and builds
official `TMscore.cpp` in a temporary directory (SHA-256
`02d24a35857b1076a432e97c4d63cad7993ac2cc6585a1b85a7c33031c84f8b1`).
For 1D3Z against 1UBQ it confirms GDT-TS `0.986842105` versus `0.9868`,
GDT-HA `0.934210526` versus `0.9342`, and all five cutoff fractions.

`tools/validate-lddt-ca-oracle.sh REFERENCE MOBILE` creates a temporary pixi
environment from the committed lock file for OpenStructure 2.11.1, converts
inputs to temporary PDB without modifying source data, and compares exact
conserved/checked counts. For the same structures both implementations give
`5561 / 5664 = 0.981814972`; there are 1,416 eligible reference Cα pairs.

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
- independently testable alignment, superposition, and scoring modules
- standard reference-normalized protein CA TM-score evaluation and transform
  optimization
- optimized, reference-normalized protein Cα GDT-TS/GDT-HA evaluation
- superposition-independent, directional lDDT-Cα evaluation
- text/JSON transform reporting and transformed PDB/mmCIF output

Deliberately deferred:

- metadata-preserving mmCIF transformed output
- substitution-matrix sequence alignment, automatic chain assignment,
  symmetry/assembly expansion
- all-atom lDDT and additional structural scores
- trajectories, batches, iterative outlier rejection, and custom weights

These are explicit boundaries, not implied behaviors. The core API already
accepts coordinate and weight arrays directly, so future parsers and explicit
pairing modes do not need to change the numerical definition.

## License

MIT
