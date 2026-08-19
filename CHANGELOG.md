# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.2.0] - 2026-08-19

### Added

- Numerical geometry-rank diagnostics for the reference, mobile, and
  cross-covariance matrices, including an explicit non-unique-rotation warning.
- Explicit one-to-one atom correspondence files via `--pairs FILE`.
- An independently testable RMSD scoring module, establishing separate
  alignment, superposition, and scoring layers.
- Deterministic single-chain CA correspondence via `--match sequence`, using
  exact residue-name longest common subsequence matching for renumbering and
  insertions/deletions without guessing mutation equivalences.
- Standard protein CA TM-score fitting via `--fit tm`, including reference-
  length normalization, official multistart fragment/subset search behavior,
  TM-optimal transforms, and reproducible USalign oracle validation.
- Optimized protein Cα GDT-TS and GDT-HA evaluation via `--report gdt`, with
  independent cutoff maxima over the official TMscore candidate search,
  reference-length normalization, and a pinned official TMscore oracle.
- Superposition-independent, directional lDDT-Cα via `--report lddt-ca`, with
  standard 15 Å contacts and 0.5/1/2/4 Å tolerances, explicit missing-contact
  semantics, and pinned OpenStructure 2.11.1 oracle validation.

### Changed

- Renamed the project, package, library module, and CLI from `zsuperpose` to
  `zalign` to cover protein structure alignment, superposition, and scoring in
  one tool.

## [0.1.0] - 2026-08-17

### Added

- Standalone Zig CLI and library for weighted structural superposition and RMSD.
- PDB and mmCIF input, including gzip-compressed files.
- Identity- and file-order-based explicit atom correspondence.
- CA, backbone, heavy-atom, and all-atom selections.
- Strict and intersection-based missing-atom policies.
- Uniform, occupancy, and atomic-mass weighting.
- Explicit chain mapping and model selection.
- Optional reflection and transformed PDB/mmCIF coordinate output.
- Human-readable and JSON result formats.

[Unreleased]: https://github.com/N283T/zalign/compare/v0.2.0...HEAD
[0.2.0]: https://github.com/N283T/zalign/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/N283T/zalign/tree/v0.1.0
