# EPIC — Epitope Proteome Interrogation and Comparison

**v0.2.0 development milestone · beta release candidate**

EPIC is a standalone, offline Python pipeline for exhaustive, ungapped
comparison of a peptide immunogen against an annotated protein FASTA.
It combines exact sequence scoring, proteome-wide empirical calibration,
nonredundant epitope-register reconstruction and comparative residue-level
visualization.

EPIC was developed within the **C12orf29/IBAM (In Between Actin and Myosin)**
research project to investigate possible alternative antigens when
immunoreactivity and sequence-based homology searches appear to disagree.
The implementation is general-purpose: any canonical amino-acid immunogen
and compatible protein FASTA can be supplied.

> EPIC identifies **sequence-based candidate antigens**, not experimentally
> validated antibody-binding targets. It does not predict antibody affinity,
> epitope accessibility, protein expression or conformational mimicry.

![EPIC workflow: inputs, exhaustive scanning, stratum-wise ranking, permutation calibration, register reconstruction and comparative visualization](docs/EPIC_Flowchart_v0.2.0.svg)

## What EPIC does

| Stage | Method |
| --- | --- |
| **Scan** | Compare every eligible contiguous immunogen window against every equally long contiguous target window, without seed filtering or gaps. |
| **Score** | Exact identity count, summed BLOSUM62 substitution score, and longest contiguous identical motif (LCIM). |
| **Retain** | Independently select the exact top K alignments for each length–metric stratum, with deterministic cutoff ties; deduplicate the union. |
| **Calibrate** | Shuffle the full immunogen while preserving composition; estimate empirical probabilities against proteome-wide maximum scores. |
| **Reconstruct** | Group retained windows by original FASTA record and signed alignment offset; count overlapping residue pairs only once. |
| **Visualize** | Compare selected registers on a common immunogen coordinate axis, with sequence patterns, BLOSUM62 scores, window support and coverage. |

No annotation-derived score or arbitrary composite score is used. The scan
is exhaustive, but the retained candidate output is deliberately bounded.

## Installation

The frozen scanner was originally validated with Python 3.12.16,
NumPy 2.3.5 and Numba 0.68.1. The scanner uses CPU-based Numba parallelism;
the reconstruction and visualization modules require no additional Python
dependencies. No GPU, BLAST installation or online database service is needed.

From the repository root:

```bash
conda create -n epitope python=3.12 -y
conda activate epitope

python -m pip install -r Operation_Epitope/requirements.txt
```

An existing compatible Python environment can also be used. The first scan
may incur a Numba compilation overhead. Choose a thread count supported by
your environment; the examples below use a single thread for portability.

## Quick start: reproducible synthetic example

This example uses the small FASTA fixture included in the repository.
All commands below run from the repository root. Use new output directories
when repeating a run: EPIC refuses to overwrite existing results.

### 1. Scan a FASTA

```bash
python Operation_Epitope/epitope_scanner.py scan \
    --fasta Operation_Epitope/tests/synthetic_proteome.faa \
    --dataset-label synthetic_fixture \
    --immunogen YKDQPYLWARLDRKPNKQAEKRFKNFLHS \
    --min-length 5 --max-length 5 \
    --shuffles 3 --seed 42 \
    --top-per-length 1000 --threads 1 \
    --outdir results/demo_scan
```

The short window range and three permutations make this a smoke test,
**not a statistically resolved analysis**.

### 2. Reconstruct epitope registers

```bash
python Operation_Epitope/epic_registers.py \
    --run-dir results/demo_scan \
    --outdir results/demo_registers
```

The module reads the original FASTA path from the scan metadata. If the FASTA
has been relocated, supply `--fasta /path/to/proteome.faa`; its SHA-256 digest
must match the original input.

A register offset is defined as:

```text
register_offset = target_start - immunogen_start
target_position = immunogen_position + register_offset
```

Coordinates are one-based and inclusive. Each register represents a unique
combination of original FASTA record and offset; duplicate protein accessions
remain distinct records. Covered, scorable and available positions are reported
separately.

### 3. Select and plot registers

A panel manifest identifies exactly which FASTA records and offsets to compare.
For this fixture, select the embedded full immunogen and an embedded partial
match. The following command generates a tab-delimited manifest:

```bash
printf '%s\t%s\t%s\t%s\t%s\n' \
    run_dir protein_record protein_id register_offset label \
    demo_registers 1 embedded 2 "Full embedded immunogen" \
    demo_registers 3 c_terminal 2 "Partial embedded immunogen" \
    > results/demo_panel.tsv

python Operation_Epitope/epic_plot.py \
    --panel results/demo_panel.tsv \
    --outdir results/demo_plot
```

Paths in the panel manifest are relative to the manifest's location.
Open `results/demo_plot/register_plot.svg` in a browser or Inkscape.

The plot distinguishes exact identities, nonidentical positive-BLOSUM62
substitutions, other substitutions, ambiguous residues and out-of-bounds
positions. It uses a shared retained-window support scale across candidates.

## Run your own proteome analysis

The default immunogen is a 29-residue human IBAM/C12orf29 peptide:
`YKDQPYLWARLDRKPNKQAEKRFKNFLHS`. Supply your own sequence explicitly
with `--immunogen`.

```bash
python Operation_Epitope/epitope_scanner.py scan \
    --fasta /path/to/proteome.faa \
    --dataset-label assembly_accession_or_label \
    --immunogen YOUR_CANONICAL_AMINO_ACID_SEQUENCE \
    --min-length 5 --max-length 15 \
    --shuffles 1000 --seed 42 \
    --top-per-length 1000 --threads 1 \
    --outdir results/my_proteome_scan
```

Replace the FASTA path, dataset label and immunogen placeholder with your own
inputs. The immunogen must use the 20 canonical amino acids, and the window
range cannot exceed its length (supported lengths 1–64). FASTA input may be
plain text or gzip-compressed. Noncanonical target residues break eligible
windows; one terminal stop character per record is removed without shifting
internal coordinates.

For an exploratory scan without empirical calibration, use `--shuffles 0`.
A benchmark with a small residue sample can help estimate the required runtime:

```bash
python Operation_Epitope/epitope_scanner.py benchmark \
    --fasta /path/to/proteome.faa \
    --sample-residues 1000000 --threads 1 --shuffles 2
```

The sampled FASTA benchmark uses leading records, not a random sample.
The scanner does not provide checkpoint/resume for interrupted permutations.

## Statistical framework

With window lengths 5–15 and three metrics, the default search has **33
length–metric strata**. For an observed score `s`, let `M_b` be the
proteome-wide maximum in the same stratum for shuffled immunogen `b`.
Using `B` shuffles, EPIC calculates

```text
p_emp = (1 + count(M_b >= s)) / (B + 1)
```

Ties are counted as exceedances. This calibration uses a composition-preserving
permutation null and the full search space within each stratum. It does not
assume that overlapping peptide windows are independent.

- **Holm correction:** applied to the observed stratum maxima within one
  proteome run.
- **Conservative Bonferroni family bounds:** reported for individual retained
  alignments as `min(1, p_emp × number_of_eligible_strata)`.
- **No register-level p-value:** the reconstruction module carries forward
  existing best-window statistics and reports descriptive register scores.

With 100 shuffles, the minimum empirical probability is 1/101 ≈ 0.00990,
and the minimum 33-stratum family bound is approximately 0.327. With 1,000
shuffles these are approximately 0.001 and 0.033, respectively. Thus 100
shuffles are useful for exploration but cannot resolve a 5% family-adjusted
threshold with 33 strata. More permutations improve resolution, not the
biological validity of the null model.

Family adjustments are within an individual proteome run, not across a
multi-species panel. Neither the empirical probabilities nor BLOSUM62 scores
are probabilities of antibody binding.

## Outputs

| Module | Main outputs |
| --- | --- |
| Scanner | `epitope_hits.tsv`, `protein_summary.tsv`, `observed_maxima.tsv`, `null_maxima.tsv`, `shuffled_immunogens.tsv`, `score_histograms.tsv`, `retention.tsv`, `window_counts.tsv`, `run_metadata.json`, `run_summary.txt` |
| Register reconstruction | `register_summary.tsv`, `register_residues.tsv`, `register_metadata.json` |
| Visualization | `register_plot.svg`, `panel_summary.tsv`, `plot_metadata.json` |

Every stage preserves provenance using input and output checksums,
parameters and source metadata. Output directories are published only
after successful processing. Register coverage is the union of supported
immunogen positions, not an estimate of binding affinity. Counts of retained
overlapping windows are descriptive, depend on top-K retention and are not
independent evidence counts.

## Validation and benchmark audit

The v0.1.0 scanner was frozen before adding the v0.2.0 register and
visualization modules. The reference implementation and optimized search
were compared for exact scores, histograms, rankings and null maxima.
The regression fixtures cover coordinates, terminal windows, ambiguous
residues, duplicate accessions, ties, deterministic outputs, provenance
checks and failure handling.

The audited seven-proteome panel comprised:

| Quantity | Audited total |
| --- | ---: |
| Proteomes | 7 |
| Protein records | 313,150 |
| Amino-acid residues | 189,215,046 |
| Observed valid window-pair comparisons | 41,040,747,864 |
| Shuffles per proteome | 100 |
| Total valid window-pair comparisons, including shuffles | 4,145,115,534,264 |
| Retained distinct alignments | 192,165 |
| Reconstructed registers | 34,982 |
| Represented protein records across runs | 28,956 |

A comparison here means one valid pair of equally long positional windows,
scored using three metrics. Neither the comparison count nor the number of
retained windows represents independent statistical observations. The
benchmark totals are audit measurements, not biological significance claims.
Two NumPy versions (2.3.5 and 2.5.5) were recorded in the source runs;
the original pinned requirements remain unchanged.

Run the complete validation suite in your environment:

```bash
(
    set -e
    cd Operation_Epitope
    python epitope_scanner.py validate --threads 1
    python -m unittest discover -s tests -v
    sha256sum -c SHA256SUMS
)
```

The current development milestone contains 9 internal scanner tests and
26 unittest regression tests (35 test methods in total). The original
12-file SHA-256 manifest verifies the unmodified v0.1.0 release files;
new modules and their tests are tracked in Git separately.

## Real-world biological benchmark

The comparative register plot below illustrates five selected
protein registers from three Palythoa proteomes.

![EPIC comparative Palythoa register plot](docs/benchmarks/Palythoa_register_plot.svg)

The panel illustrates distributed sequence similarity versus
concentrated local motif similarity. It is a descriptive
sequence comparison, not an antibody-binding assay.

### Benchmark data availability

| Taxon | Source |
|---|---|
| Homo sapiens | [GCF_000001405.40](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/) |
| Actinia tenebrosa | [GCF_029948245.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_029948245.1/) |
| Hydra vulgaris | [GCF_037890685.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_037890685.1/) |
| Hydractinia symbiolongicarpus | [GCF_029227915.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_029227915.1/) |
| Palythoa caribaeorum | [Zenodo 19061252](https://zenodo.org/records/19061252) |
| Palythoa mizigama | [Zenodo 19061252](https://zenodo.org/records/19061252) |
| Palythoa umbrosa | [Zenodo 19061252](https://zenodo.org/records/19061252) |

Exact FASTA filenames, input checksums, analytical parameters,
software versions and scientific output checksums are recorded
in the [benchmark manifest](audit/benchmark_manifest_v0.1.0.json).

Assembly accessions alone do not guarantee identical annotation
files. Verify the input SHA-256 before attempting exact reproduction.

Additional figure provenance:

- [Register panel definition](audit/palythoa_register_panel.tsv)
- [Panel summary](docs/benchmarks/panel_summary.tsv)
- [Plot metadata](docs/benchmarks/plot_metadata.json)

The complete proteomes and bulk biological scan results are
not redistributed with this software release.

## Documentation

- [Scanner methods, parameters and output definitions](Operation_Epitope/README.md)
- [Original scanner validation and performance benchmarks](Operation_Epitope/VALIDATION.md)
- [Register reconstruction: definitions and limitations](Operation_Epitope/REGISTER_RECONSTRUCTION.md)
- [Comparative register plotting and panel manifests](Operation_Epitope/REGISTER_PLOT.md)
- [Seven-proteome baseline audit](audit/BASELINE_AUDIT_v0.1.0.md)

## Scientific scope and limitations

EPIC is designed for linear ungapped sequence comparisons. It cannot establish
antibody binding, protein expression, orthology, gene loss, or the identity
of an antigen in tissue. A long exact motif and broad substituted similarity
may lead to different candidate profiles. The tool retains both kinds of
evidence so they can be investigated independently.

The bounded top-K union may omit tied alignments and alternative offsets.
Register reconstruction examines only offsets represented in retained hits,
and may extend them into unsupported flanking sequence. Full-register
scores are therefore descriptive, not a second exhaustive significance test.
Sequence context, structural accessibility, cross-reactivity and experimental
validation remain necessary considerations.

## Release status

EPIC v0.2.0-beta.1 is the first public beta release.
All 35 validation and regression tests passed on HP-ubuntu
on 27 December 2026, and all 12 original v0.1.0 baseline
checksums were verified.

## License

MIT License. See [LICENSE](LICENSE).

---

## Author

Thor Einar Friis

[![ORCID](https://img.shields.io/badge/ORCID-0000--0002--4132--4912-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0000-0002-4132-4912)

Independent researcher, Bodø, Norway.

PhD in Molecular Biology, Queensland University of Technology (QUT).
