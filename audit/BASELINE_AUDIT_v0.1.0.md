# EPIC v0.1.0 Baseline Audit

Date: 2026-12-27
Platform: HP-ubuntu
Status: PASS

## Source integrity

- Original file checksums: 12/12 PASS
- Internal validation tests: 9/9 PASS
- CLI regression tests: 2/2 PASS
- Post-validation checksums: 12/12 PASS

## Biological benchmark panel

- Proteomes: 7
- Protein records: 313,150
- Amino acid residues: 189,215,046
- Observed valid comparisons: 41,040,747,864
- Shuffles per proteome: 100
- Total comparisons: 4,145,115,534,264
- Retained alignments: 192,165
- Input FASTA checksums: 7/7 PASS
- Scientific output checksums: 56/56 PASS

## Analytical consistency

All audited analytical parameters were consistent
across the seven proteomes.

Shuffled immunogen checksums were identical.

## Environment variation

NumPy versions 2.3.5 and 2.5.5 were recorded
across the benchmark runs.

All other audited environment fields were consistent.

The active environment at baseline freeze used:

- Python 3.12.16
- NumPy 2.5.5
- Numba 0.68.1
- llvmlite 0.50.0

## Canonical source

Operation_Epitope/epitope_scanner.py

SHA-256:
deeaab6feb18caa5beff4355cbdc5585a44d12bc3b69d832b2cb544d1e4b3dff

## Provenance

See benchmark_manifest_v0.1.0.json for dataset-level
parameters, input checksums, output checksums and
software environments.

The complete biological benchmark outputs are
preserved locally and excluded from Git.

## Development policy

The v0.1.0 baseline is frozen.
Subsequent development proceeds on a separate branch.
