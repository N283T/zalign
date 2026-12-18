# zalign — protein structure alignment, superposition, and scoring (RMSD, TM-score, GDT, lDDT-Cα) in one Zig CLI/library

Public, validated reference implementation of the ZBioKit family; maintained, not extended.

## Checks

```sh
zig fmt --check build.zig src
zig build test
```

Oracle scripts (each builds `zig-out/bin/zalign` in ReleaseFast if missing, takes
`REFERENCE MOBILE`; needs network):

- `tools/validate-tmscore-oracle.sh` — downloads, SHA-256-verifies and compiles
  official USalign (C++ compiler required). Pass for 1D3Z model 1 onto 1UBQ:
  zalign 0.974699 vs USalign 0.97470.
- `tools/validate-gdt-oracle.sh` — same for official `TMscore.cpp`; GDT-TS,
  GDT-HA and all five cutoff fractions agree at the oracle's printed precision.
- `tools/validate-lddt-ca-oracle.sh` — OpenStructure 2.11.1 from the locked pixi
  env in `tools/oracles/openstructure/` (pixi required); conserved/checked
  counts must match exactly.

A pinned-checksum mismatch is a failure, not something to bypass. Details and
expected values: README "Validation".

## Reference & data

- `$HOME/pdb` (AlphaFold DB under `$HOME/pdb/afdb`, plus experimental entries
  for altlocs, insertion codes, multiple models) is read-only validation input.
  Never modify it; keep small redistributable fixtures in this repo instead.
- PyMOL 3.1 `pair_fit` is the external RMSD oracle.

## Invariants

- Alignment/matching, superposition, and scoring stay in this one tool; do not
  split them into separate tools. Keep the three layers independently testable.
- Score definitions, cutoffs, normalization and correspondence rules are
  documented in README "Scientific definitions"; change code and README together.

## Do not

- Import sibling ZBioKit repos as libraries for convenience. The only considered
  exception is MD file I/O via `ztraj`, kept narrow and explicit. Copy small
  implementations instead, preserving license and attribution.
- Install oracle tools globally; use the scripts' temporary/pixi environments.
