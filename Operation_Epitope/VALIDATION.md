# Operation Epitope v0.1.0 — validation record

Date: 25 December 2026. Build/testing environment (not ROG-ubuntu):
Linux, Python 3.12.16, NumPy 2.3.5, Numba 0.68.1, llvmlite 0.50.0.
The runtime exposed AMD EPYC 9V74 and up to 9 Numba threads. The test
runs used 4 or 8 threads as indicated.

## Acceptance tests

| Test | Result |
|---|---|
| Canonical BLOSUM62 matrix: all 400 entries vs Biopython 1.89 | Exact |
| Complete reference vs optimized alignments, coordinates and all three scores | PASS |
| All 220 embedded windows of the 29-aa immunogen | PASS |
| Full score histograms and analytical comparison counts | PASS |
| Independent top-K rankings, deterministic cutoff ties | PASS |
| Longest exact motifs, known substitution scores, terminal/ambiguity rules | PASS |
| Randomized small proteomes, protein and shard boundaries | PASS |
| Composition-preserving shuffles and seed reproducibility | PASS |
| Maxima-only null scan vs brute-force null | PASS |
| Empirical p, tied exceedances, Holm and per-hit family bounds | PASS |
| Thread-independent histograms, hits, ranks and maxima | PASS |
| Real CLI fixture, all scientific TSVs byte-identical across 1/4 threads | PASS |
| Input/script/output checksum verification | PASS |
| No overwrite of existing result directory; empty search with B=0 | PASS |

The final release script passed 9 internal test methods and 2 CLI test
methods. Test methods contain multiple independent assertions and
randomized fixtures. Biopython was used for a one-time matrix check only;
it is not a runtime or test-suite requirement.

Commands executed:

```bash
python epitope_scanner.py validate --threads 4
python -m unittest discover -s tests -v
python epitope_scanner.py benchmark --sample-residues 1000000 --threads 4 --shuffles 2
python epitope_scanner.py benchmark --sample-residues 20399584 --threads 8 --shuffles 2
```

Final scanner SHA-256:
`deeaab6feb18caa5beff4355cbdc5585a44d12bc3b69d832b2cb544d1e4b3dff`

Canonical matrix SHA-256 (int8 row-major bytes):
`9b2ded231b0a76ede40547b504b71e9f20f8f629dc8b0b534311d2d952c97721`

## Benchmarks — synthetic data, JIT warm-up excluded

| Metric | 1M residues (4 threads) | Actinia-scale (8 threads) |
|---|---:|---:|
| Protein records | 1,667 | 34,000 |
| Residues | 1,000,000 | 20,399,584 |
| Exact valid comparisons per scan | 216,882,710 | 4,424,328,480 |
| Observed histogram pass | 0.422 s | 4.248 s |
| Observed top-K collection pass | 0.393 s | 3.955 s |
| Combined observed passes | 0.815 s | 8.203 s |
| Mean shuffled scan (2 replicates) | 0.280 s | 2.975 s |
| Retained distinct observed alignments (K=1000/length/metric) | 27,779 | 28,605 |

Using the measured full-scale mean null time, 100 permutations would take
about 5 minutes, and 1,000 about 50 minutes, plus observed scanning, input
parsing, compilation and writing on this environment. These are
extrapolations from only two shuffles, not measured full-permutation runs.
The actual protein lengths, composition, CPU and thread availability will
change the runtime. The real Actinia dataset has 33,784 records, whereas
the stress test has 34,000 synthetic records of approximately 600 aa;
the residue count—not biological sequence or exact record structure—is matched.

Benchmark JSON files preserve the actual measured timings and parameters.

## Limitations

No actual Actinia, Nematostella, Palythoa or Hydra FASTA was available in
the build workspace. These are computational validations only. The first
workstation run must confirm the actual Actinia record/residue counts
(33,784 proteins; 20,399,584 residues as supplied by the investigator),
the assembly identity/provenance of each FASTA, and local runtime.

Output is a bounded top-K union; some threshold ties can be omitted.
v0.1 excludes windows with ambiguous/noncanonical residues and has no
checkpoint/resume support. A sequence candidate, empirical probability or
negative search cannot establish antibody binding or IBAM expression.
