# Changelog

## v0.2.0-beta.1 — 2026-12-27

First public beta release.

### Added

- Nonredundant ungapped epitope register reconstruction.
- Residue-level identity and BLOSUM62 profiles.
- Immunogen coverage and retained-window support analysis.
- Comparative SVG register visualization.
- Seven-proteome biological benchmark manifest.
- Palythoa comparative register benchmark.
- Pipeline workflow diagram.
- Consolidated documentation and citation metadata.
- MIT License.

### Validation

- 9 scanner validation tests passed.
- 26 integration and module tests passed.
- All 12 original baseline checksums verified.
- 313,150 protein records across seven proteomes.
- 41,040,747,864 observed valid window-pair comparisons.
- 192,165 retained alignments.
- 34,982 reconstructed registers.

### Known limitations

- Register-level statistics remain descriptive.
- Bounded top-K retention may omit tied alignments.
- No permutation checkpoint/resume functionality.
- No gapped or conformational epitope modelling.

## v0.1.0 — Initial validated scanner

- Exhaustive ungapped peptide comparisons.
- Identity, BLOSUM62 and LCIM scoring.
- Numba-accelerated parallel computation.
- Composition-preserving permutation calibration.
- Holm-adjusted observed stratum maxima.
- Conservative individual-hit family bounds.
- Deterministic top-K retention.
- SHA-256 input and output provenance.
