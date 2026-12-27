# EPIC v0.2.0 development — comparative register fingerprints

The plot module visualizes previously reconstructed registers without
rescanning FASTA or re-ranking candidates. It uses Python's standard
library only and creates a vector SVG, suitable for zooming in a browser
or editing/exporting with Inkscape. No new third-party dependencies.

## Run the Palythoa pilot

From the repository root, after the seven register reconstructions have
completed:

```bash
python Operation_Epitope/epic_plot.py \
    --panel audit/palythoa_register_panel.tsv \
    --outdir results/Palythoa_register_panel_v0.2.0
```

Open the generated `register_plot.svg` in a browser or Inkscape. To create
a PDF, if Inkscape is installed:

```bash
inkscape results/Palythoa_register_panel_v0.2.0/register_plot.svg \
    --export-type=pdf \
    --export-filename=results/Palythoa_register_panel_v0.2.0/register_plot.pdf
```

The plot has a white publication background and editable text. All
candidates use the same immunogen coordinate axis and the same support
y-scale, with exact support counts shown above the bars. Position-specific
BLOSUM62 values are shown as signed numbers. The plot distinguishes
identities, positive substitutions, other substitutions, unavailable/
noncanonical positions and positions supported or unsupported by hits.
The number of retained windows assigned to a register divided by the
number retained for that protein is shown as descriptive coherence.

## Create a different panel

Use a TSV with exactly these column headers:

```text
run_dir    protein_record    protein_id    register_offset    label
```

Use actual tabs. Paths are resolved relative to the panel TSV. Each row
specifies the exact one-based FASTA record and signed offset; the accession
is independently checked as a safeguard against incorrect record selection.
Panel order determines visual order and does not imply a statistical rank.
A selected register must exist in the original v0.2.0 outputs. The module
requires identical immunogens, matrix digests, reported window-length
ranges and retention K across runs. The included Palythoa pilot manifest
references the investigator's existing results; it contains no biological
sequence data or fabricated residue support.

## Output and verification

- `register_plot.svg`: comparative sequence, score, support and coverage tracks.
- `panel_summary.tsv`: selected descriptive measurements and sequences.
- `plot_metadata.json`: selection manifest digest, plotting script digest,
  source metadata/output checksums, source settings and output checksums.

The source TSV byte digests, row counts, selected register coordinates,
residue patterns, support flags and selected summary totals are checked.
All files are prepared in a temporary sibling directory and published
only after successful completion. Existing directories are not overwritten.
The selected register outputs are treated as the source for BLOSUM62
values; the plotter does not implement a second substitution matrix.

Support counts depend on the original per-stratum top-K retention and
proteome composition. A shared display scale exposes differences without
implying independent support observations or a calibrated significance
test. Full-register scores remain descriptive: there is no new composite
ranking, and this plot is not evidence for antibody binding.

## Regression tests

```bash
cd Operation_Epitope
python -m unittest discover -s tests -p test_plot.py -v
```

Nine dependency-free plotting tests cover deterministic outputs, output
collisions, checksums, coordinate inconsistency, exact record selection,
duplicate selection, mixed immunogens, inconsistent retention settings
and accession mismatch. All nine passed in the development workspace.
An additional smoke test plotted five registers generated from a small
synthetic fixture by serial execution of the frozen scanner source
(using the temporary local Numba import shim, not part of this patch).
A five-row, 29-position synthetic layout was rendered and inspected.
The real seven-proteome data remain on HP-ubuntu and were not available
to this temporary build environment. Validate the real panel locally.
