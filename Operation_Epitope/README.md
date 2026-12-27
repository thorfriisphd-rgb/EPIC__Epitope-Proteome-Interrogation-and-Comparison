# Operation Epitope — Proteome Scanner v0.1.0

An offline, standalone Python CLI for exhaustive ungapped linear peptide sequence
comparisons between an immunogen and proteins in a FASTA file. Developed as part
of the IBAM (In Between Actin and Myosin) project, specifically to investigate
the Actinia Paradox.

**Scientific scope:** reported immunoreactivity in the oral sphincter of
*Actinia tenebrosa*, coupled with unsuccessful genomic/transcriptomic searches
for an IBAM orthologue, motivates searching for alternative sequence-based
candidate antigens.

Default immunogen (provided by the investigator, 29 amino acids):

```text
YKDQPYLWARLDRKPNKQAEKRFKNFLHS
```

**Sequence resemblance is not demonstrated antibody binding.** The scanner
does not measure antigenicity, epitope accessibility, antibody affinity,
expression, or conformational mimicry. A negative scan does not establish IBAM
expression, nor does it exclude cross-reactivity or other explanations.
Palythoa and Hydra IBAM sequences are comparative sequence benchmarks,
**not experimentally validated antibody-binding controls**.

## Quick start

Requires Python 3.12 for the pinned, tested dependency set, NumPy and Numba
(with its transitive dependency llvmlite). The scanner itself is a single
Python file; the fixtures and CLI tests are provided separately. It requires
no BLAST, Biopython, database service, GPU or network access after installation.

On the research workstation, extract the package in
`~/c12orf29_env/MSA_ClustalO/Operation_Cnidaria/`:

```bash
cd ~/c12orf29_env/MSA_ClustalO/Operation_Cnidaria/
unzip ~/Downloads/Operation_Epitope_v0.1.0.zip
cd Operation_Epitope
# Use a dedicated environment to avoid changing other research pipelines.
conda create -n epitope python=3.12 -y
conda activate epitope
python -m pip install -r requirements.txt
python epitope_scanner.py validate --threads 4
python -m unittest discover -s tests -v
```

If Python/Numba are already compatible, there is no need to create another
environment. Use fewer threads if your environment has fewer CPU threads
available. JIT compilation on the first invocation can take a few seconds.

Locate the existing FASTAs, without moving or modifying them:

```bash
cd ~/c12orf29_env/MSA_ClustalO/Operation_Cnidaria/
find . -type f -path '*/Epitope_Hunt/*' \( -iname '*.faa' -o -iname '*.faa.gz' -o -iname '*.fasta' -o -iname '*.fasta.gz' -o -iname '*.fa' -o -iname '*.fa.gz' \) -print
```

Set the following two paths to the actual local files (placeholders below).
The Actinia assembly is GCF_029948245.1 and the Nematostella NV2 assembly is
GCA_033964005.1. The scanner records the input SHA-256, not an assumed assembly
identity; verify the files originate from those assemblies separately.

```bash
ACTINIA_FASTA="/absolute/path/to/Actinia_protein.faa"
NEMATOSTELLA_FASTA="/absolute/path/to/Nematostella_protein.faa"
SCANNER="$HOME/c12orf29_env/MSA_ClustalO/Operation_Cnidaria/Operation_Epitope/epitope_scanner.py"
```

Benchmark the local machine and input before starting permutations:

```bash
python "$SCANNER" benchmark --fasta "$ACTINIA_FASTA" \
    --sample-residues 1000000 --threads 12 --shuffles 2
```

First calibrated scan:

```bash
python "$SCANNER" scan --fasta "$ACTINIA_FASTA" --dataset-label GCF_029948245.1 \
    --min-length 5 --max-length 15 --shuffles 100 --seed 42 \
    --top-per-length 1000 --threads 12 \
    --outdir "$(dirname "$ACTINIA_FASTA")/results/actinia_v0.1_B100_seed42"
```

Repeat with Nematostella:

```bash
python "$SCANNER" scan --fasta "$NEMATOSTELLA_FASTA" --dataset-label GCA_033964005.1 \
    --min-length 5 --max-length 15 --shuffles 100 --seed 42 \
    --top-per-length 1000 --threads 12 \
    --outdir "$(dirname "$NEMATOSTELLA_FASTA")/results/nematostella_v0.1_B100_seed42"
```

Use a **new** output directory for every run. The scanner refuses to overwrite
an existing output directory. It writes finished results via a temporary
sibling directory. An interrupted run must be restarted; v0.1 has no
permutation checkpoint/resume mechanism.

For an exploratory scan without calibration, set `--shuffles 0`. For a more
adequately resolved family-adjusted analysis, use `--shuffles 1000` and a new
output directory (see statistical limitations below). Always preserve the
seed, original FASTA and run metadata. A benchmark using no FASTA generates
a synthetic uniform-amino-acid dataset; a benchmark using a FASTA uses the
leading records and truncates the final sampled record to the specified
residue count (not a random or necessarily representative subset).

Comparative benchmarks: put existing Palythoa/Hydra sequences into their own
protein FASTA files. Run `scan --fasta <benchmark.faa> --shuffles 0` with the
same immunogen and lengths, to compare raw scores and coordinates within
length classes. A permutation-calibrated scan of a small FASTA uses that
small search space, so its empirical p-values are not directly transferable
to a proteome-wide search. Do not interpret either homolog as a binding control.

## Algorithm

For every peptide length k (default 5 to 15, inclusive), every contiguous
immunogen window is compared, ungapped, to every eligible contiguous target
window of the same length. For a canonical target protein of length N and
immunogen length L, the number of comparisons at k is
`max(N-k+1,0) * (L-k+1)`. No seed filtering is used. The default immunogen
has 220 distinct *positional* windows across 11 lengths; identical sequences
at distinct immunogen positions remain distinct comparisons.

Three separate scores are calculated:

- Identity: exact identical residue count.
- BLOSUM62: raw sum of the standard canonical 20×20 substitution matrix.
  The TSV also reports mean score and count/percentage of positive-scoring
  substitutions (including exact matches with positive matrix scores).
- LCIM: longest contiguous identical motif within the aligned window.
  All equally longest motif occurrences and their coordinates are exported.

The BLOSUM62 matrix uses signed int8 values (min −4, max +11), in order
`ARNDCQEGHILKMFPSTWYV`; the embedded matrix's complete 400 entries were
independently checked against Biopython 1.89's BLOSUM62.
BLOSUM62 is an evolutionary substitution matrix, not a model of antibody
binding energy (Henikoff & Henikoff, PNAS 89:10915–10919, 1992).

### Optimized implementation

The reference engine evaluates every window directly in Python; the production
engine uses Numba on NumPy-encoded arrays. The latter extends each ungapped
pair of starting positions one residue at a time, accumulating identity,
substitution score, current exact-match run and maximum exact run. Unlike
recomputing each growing window from scratch, this reuses shorter-window scores
exactly. It does not require a full residue-pair matrix or store all alignments.

Canonical target runs are split into **start-position shards**. Each shard
owns disjoint start positions and can extend up to the end of its canonical
run, including past shard boundaries; it cannot cross an unknown residue
or protein boundary. Shards are grouped into blocks processed by Numba
parallel workers. Block histograms sum exactly; reductions do not rely on
floating-point accumulation.

1. Exhaustive observed scan builds integer score histograms for every
   length/metric and block.
2. Histograms specify an exact top-K cutoff and tie quota per channel.
   A second exhaustive scan collects precisely those entries. Workers
   write into independently allocated output ranges.
3. Each shuffled immunogen uses the same exhaustive comparison kernel,
   only retaining maximum scores per metric and length per block; maxima
   are reduced across blocks. No candidate output and no scoring shortcut
   are used for the null.
4. The union of the three top-K channels is deduplicated by record and
   both peptide coordinates. Annotations are attached only after selection.

This implementation uses no annotation-derived or presumed protein-function
score. All three metrics remain independent; there is no arbitrary composite.

### Coordinate and ambiguity rules

- All exported starts and ends are **1-based inclusive**.
- FASTA order, including duplicate accessions, is preserved in
  `protein_record` (1-based); `protein_id` is the first header token,
  `protein_annotation` is the complete header.
- FASTA may be multiline, lowercase or gzipped (gzip magic is detected).
  An isolated terminal stop marker `*` is stripped once per record and counted.
- Anything other than the standard 20 canonical amino acids (including
  X, B, Z, J, U, O and internal `*`) breaks a canonical run. Windows touching
  those positions are excluded. Internal coordinates are **not compressed**.
  Other characters, aligned gaps, empty records and missing headers are errors.
- The immunogen itself must contain only canonical amino acids (case is
  normalized). Configurable lengths are restricted to 1–64 and cannot exceed
  the immunogen length. The intended v0.1 application is 5–15.

## Empirical null and statistics

The full immunogen is randomly permuted using NumPy Generator/PCG64, preserving
the amino acid multiplicities exactly. Permutations are sampled independently
with replacement, so duplicates and the original sequence are possible.
All generated sequences are saved; identical seed and NumPy version produce
the same sequences. The same target FASTA, lengths, metrics and excluded-window
rules are used for observed and randomized immunogens.

For each shuffle b, each length k and each metric m, define M[b,k,m] as the
maximum of that score over **all valid query and target windows** of length k.
For an observed score s, the empirical tail probability is:

```text
p_emp = (1 + number of M[b,k,m] >= s) / (B + 1)
```

Ties count as exceedances. This is proteome-wide maximum-statistic calibration
within a length/metric stratum, *not* a per-comparison independent-frequency
test. It estimates the extremity of sequence resemblance conditional on
randomized immunogen ordering. The exchangeability assumption is a modelling
choice: native peptide order, biochemical motif patterns, structure and
binding behavior are not captured by this null.

Across the 11 lengths and 3 metrics (33 strata when all are eligible):

- `observed_maxima.tsv` reports both the empirical p and Holm-adjusted p
  for each observed stratum maximum.
- Every retained alignment has its three length-specific empirical p-values,
  and conservative Bonferroni family bounds (min(1, p × number of eligible
  strata)); the minimum raw p and corresponding family bound are provided
  for convenience. **Holm is applied to the 33 observed maxima, not incorrectly
  to the 33 p-values attached to an arbitrary selected hit.**
- These family adjustments apply within one proteome run, not across
  additional datasets or post hoc analyses.
- B=0 yields NA for empirical/adjusted p-values.
- B=100 gives minimum p=1/101 ≈ 0.00990 and, with 33 strata, minimum
  Bonferroni family bound ≈ 0.327. It is an exploratory setting.
- B=1000 gives minimum p=1/1001 ≈0.000999 and minimum family bound ≈0.0330.
  Even then, precision in the extreme tail is limited.

None of these quantities is a probability that the antibody binds the
protein, and neither low p nor an exact short motif proves cross-reactivity.

## Ranked output and interpretation

For each length and each metric, retain the largest K alignments (default
1000), ordered by descending score, then ascending FASTA record, target start,
immunogen start. If the cutoff is tied, some tied alignments are omitted
deterministically; the retention table explicitly reports how many. Increase
K if the tied group or broader candidates matter. The search itself is
exhaustive even when results are bounded. The histograms cover every alignment.

Each hit receives its **competition rank** for all three metrics within its
length: 1 + number of alignments with strictly better score. Tied alignments
therefore share a rank. Channel flags indicate why an alignment was retained,
not whether other channels had identical scores. Output display order uses
the minimum length-specific empirical p ascending, then longer length,
best stratum rank and coordinates. With B=0 it uses the same latter tie-breaks.
This is a convenience ordering, not a fourth biological score. All channels
and length strata should be examined separately.

| File | Purpose |
|---|---|
| epitope_hits.tsv | Deduplicated bounded union, sequences, coordinates, scores, competition ranks, p-values, channel flags |
| protein_summary.tsv | One row per protein represented in retained hits; links to individual best retained hit per channel |
| null_maxima.tsv | Every randomized immunogen's maximum for each length and metric |
| shuffled_immunogens.tsv | Full permutations in execution order |
| observed_maxima.tsv | Observed global maxima and Holm correction |
| retention.tsv | Top-K cutoff, counts above it, total/retained cutoff ties |
| score_histograms.tsv | Complete observed nonzero score counts by length/metric |
| window_counts.tsv | Possible, valid and excluded target windows and comparison counts |
| run_metadata.json | Input, script, matrix and scientific output SHA-256s, parameters, versions, counts and timings |
| run_summary.txt | Human-readable run overview |

In `alignment_pattern`, `|` denotes identity, `+` a nonidentical
positive-BLOSUM62 substitution, and `.` other substitution. Motifs are
semicolon separated (NA if none) with coordinates of the form
`immunogen_start-immunogen_end:target_start-target_end`.
`protein_summary.tsv` is **not** a complete ranking of all proteins or every
possible hit on each protein: it summarizes retained alignments only.
Protein annotations can be inspected downstream, but must not be used to
retroactively bias the score.

## Validation and benchmark

```bash
python epitope_scanner.py validate --threads 4
python -m unittest discover -s tests -v
python epitope_scanner.py benchmark --sample-residues 1000000 --threads 4
```

The self-test compares the complete optimized and reference sets of
alignment coordinates and all three scores, complete score histograms,
exact top-K channel memberships including ties, maxima-only null
calculations, empirical p-values, and thread-independent output. Tests
include the full 29-aa immunogen (all 220 embedded windows), terminal
hits, ambiguous positions, clustered/dispersed/conservative substitutions,
short proteins, duplicate IDs, negative scores, randomized datasets and
sharded boundary crossings. The separate integration tests exercise the
actual CLI, metadata checksums, FASTA fixtures, reproducible TSV bytes over
different thread counts, collision protection and empty-search behavior.

See `VALIDATION.md` for measured results on the build environment. The actual
Actinia and Nematostella FASTAs were not accessible there. No biological
candidate results were generated. Run the tests and benchmark on the target
workstation before starting biological analyses.

## Methodology wording

"All ungapped alignments between contiguous immunogen peptides of 5–15
residues and equally long canonical-residue windows of each annotated
protein were evaluated using exact identity, summed BLOSUM62 scores and
the longest contiguous identical motif. Empirical upper-tail probabilities
were estimated against proteome-wide maxima of scores obtained from
composition-preserving random permutations of the full immunogen, separately
for each length and metric. These comparisons were intended to identify
sequence-based alternative antigen candidates and did not assess antibody
binding."

In any manuscript, report FASTA assembly accession and checksum, scanner
version, length range, shuffles, seed, missing-window policy, retention limit,
family correction, observed results and limitations.
