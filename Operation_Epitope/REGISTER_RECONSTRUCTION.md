# EPIC v0.2.0 development — descriptive register reconstruction

This additive module consumes the frozen v0.1.0 scanner's outputs. It
does not alter the scanner, compute new p-values, or rescan the proteome.
The original scanner, matrix and input FASTA and hit table digests are
verified before use. No additional dependencies are required.

## Usage

From the repository root after activating the epitope environment:

```bash
python Operation_Epitope/epic_registers.py \
    --run-dir results/Palythoa_caribaeorum_v0.1_B100_seed42 \
    --outdir results/Palythoa_caribaeorum_registers_v0.2.0
```

The FASTA defaults to the path recorded in the source run's metadata.
Supply `--fasta /path/to/copied.faa` if it was relocated; the file must
match the recorded SHA-256 digest exactly. A new output directory is
required. The complete results are written in a temporary sibling
directory and published by rename only after successful processing.
The registry is sorted by protein record then signed register offset,
not by a new score or probability.

## Definition

For a retained ungapped window, let the register offset be
`target_start - immunogen_start` in the scanner's one-based coordinates.
A register groups windows having the same original FASTA record and
offset. Different records (including duplicate accessions or identical
protein sequences) remain distinct. For query position i, its target
coordinate is i + offset.

A position is **available** if it is within the target sequence, **scorable**
if the available target amino acid is canonical, and **covered** if
at least one retained window spans that position. Every covered position
is scorable, but many scorable positions may have no retained-window
support. An isolated motif can give rise to a register with additional
flanking sequence; the flanks do not acquire window support merely by
being available.

## Scientific outputs

### register_summary.tsv

One row per retained protein record and offset.

- `register_target_start/end`: target extent clipped to actual protein boundaries.
- `available_positions`, `scorable_positions`, `out_of_bounds_positions`,
  `noncanonical_positions`: counts separating sequence availability from scorability.
- `covered_positions`, `coverage_pct`: union of retained-window query positions;
  percentage is relative to the entire immunogen.
- `longest_covered_run`: longest uninterrupted span of coverage.
- `retained_windows`: count of distinct retained alignments supporting this offset.
  `protein_retained_windows` counts all retained alignments for that FASTA record;
  `window_support_fraction` is their ratio (0–1). These are descriptive,
  not independent evidence counts.
- Per-metric retained-window counts may overlap, because a window may
  have been retained in multiple strata.
- `covered_*`: scores counted once per covered residue pair.
  Identity percentages and mean BLOSUM62 use covered positions as denominator.
- `scorable_immunogen_pct`: scorable positions / immunogen length × 100.
- `full_*`: scores across all scorable positions in the projected
  ungapped register (including uncovered flanks). Percent identity and
  mean BLOSUM62 divide by the scorable position count, not the entire
  immunogen. Compare alongside scorability. LCIM cannot bridge a
  noncanonical, out-of-bounds or (for covered LCIM) uncovered position.
- `register_target_sequence`: one symbol per immunogen position,
  `-` for out-of-bounds; ambiguous residues are retained as letters.
- `register_pattern`: `|` exact, `+` nonidentity with positive
  BLOSUM62, `.` other canonical substitutions, `?` noncanonical,
  `-` out-of-bounds. `coverage_mask` marks covered positions with 1.
- `best_window_*`: original scanner's best-display-rank window within
  the register and its already recorded empirical p and family bound.
  These are not register-level probabilities.

### register_residues.tsv

One row per register and immunogen position, containing the actual
target residue and coordinate (NA if out of bounds), status, coverage,
total distinct-window support, per-metric retention support, exact-match
flag, BLOSUM62 score, positive-substitution flag, and pattern. Here the
`positive` flag includes positive-scoring identities, as in the scanner.
Unscorable positions have NA scores, not zero.

### register_metadata.json

Original scanner, FASTA, hit table, matrix and metadata digests, module
SHA-256, parameters, counts, selection scope and both TSV SHA-256 digests.

## Scope and limitations

This is a descriptive downstream reconstruction of offsets represented
in the retained top-K union. It is not an exhaustive full-register
search or a register significance procedure. Top-K cutoff ties can
exclude offsets and supporting windows; low window support does not
prove lack of similarity. No composite ranking, sequence deduplication,
gapped alignment, partial-register penalty or antibody binding inference
is implemented. Register-level calibration and retention-bias assessment
remain separate development stages.

## Validation

From inside Operation_Epitope:

```bash
python epitope_scanner.py validate --threads 4
python -m unittest discover -s tests -v
sha256sum -c SHA256SUMS
```

The 15 new tests exercise overlap, signed offsets, duplicate accessions,
coverage gaps, termini, ambiguity, score semantics, the known Palythoa
register, checksum and coordinate failures, duplicate windows, empty
output, deterministic row order, FASTA relocation, and output protection.
The tests that invoke a scanner run use the actual frozen scanner.

Development verification: all 15 new tests passed in a serial Python
execution of the original scanner source using a local Numba/llvmlite
import shim because the temporary build environment did not have the
compiled dependencies. That shim is NOT part of this release, and these
results do not constitute verification of the actual compiled scanner
environment. Repeat validation on HP-ubuntu using the established
epitope environment before treating this module as accepted.
