#!/usr/bin/env python3
"""EPIC v0.2.0: descriptive ungapped register reconstruction from v0.1 outputs."""
from __future__ import annotations

import argparse
from collections import defaultdict, Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import sys
import tempfile

import epitope_scanner as scanner

VERSION = "0.2.0"
AA_INDEX = {aa: i for i, aa in enumerate(scanner.AA)}
SCANNER_SHA = "deeaab6feb18caa5beff4355cbdc5585a44d12bc3b69d832b2cb544d1e4b3dff"
METRICS = tuple(scanner.METRICS)
KEY_COLUMNS = ("protein_record", "protein_id", "register_offset")
SUMMARY_COLUMNS = (
    *KEY_COLUMNS, "protein_annotation", "protein_length", "immunogen_length",
    "register_target_start", "register_target_end", "available_positions",
    "scorable_positions", "out_of_bounds_positions", "noncanonical_positions",
    "covered_positions", "coverage_pct", "longest_covered_run",
    "retained_windows", "protein_retained_windows", "window_support_fraction",
    "identity_retained_windows", "blosum62_retained_windows", "lcim_retained_windows",
    "covered_identity_count", "covered_identity_pct", "covered_blosum62_sum",
    "covered_blosum62_mean", "covered_positive_count", "covered_lcim",
    "scorable_immunogen_pct", "full_identity_count", "full_identity_pct_scorable",
    "full_blosum62_sum", "full_blosum62_mean", "full_positive_count", "full_lcim",
    "immunogen_sequence", "register_target_sequence", "register_pattern",
    "coverage_mask", "best_window_display_rank", "best_window_p",
    "best_window_p_family_bound",
)
RESIDUE_COLUMNS = (
    *KEY_COLUMNS, "immunogen_position", "target_position", "immunogen_aa",
    "target_aa", "status", "covered", "window_support",
    "identity_retention_support", "blosum62_retention_support",
    "lcim_retention_support", "exact_match", "blosum62", "positive", "pattern",
)


def longest_run(flags):
    best = current = 0
    for flag in flags:
        current = current + 1 if flag else 0
        best = max(best, current)
    return best


def percent(n, d):
    return 100.0 * n / d if d else None


def mean(n, d):
    return n / d if d else None


def pair(q, t):
    score = int(scanner.BLOSUM62[AA_INDEX[q], AA_INDEX[t]])
    exact = int(q == t)
    return exact, score, int(score > 0), "|" if exact else "+" if score > 0 else "."


def optional_p(value):
    if value == "NA" or value is None:
        return None
    p = float(value)
    if not math.isfinite(p) or not 0 <= p <= 1:
        raise ValueError(f"Invalid probability: {value}")
    return p


def read_hits(path, proteins, query, lo, hi):
    """Verify coordinates and sequence-derived fields; group by record and offset."""
    groups = defaultdict(list)
    seen = set()
    display_ranks = set()
    n = 0
    with Path(path).open(encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames != list(scanner.HIT_COLUMNS):
            raise ValueError("Unexpected v0.1.0 hit table schema")
        for line, h in enumerate(reader, 2):
            try:
                if None in h or any(v is None for v in h.values()):
                    raise ValueError("Malformed TSV row")
                r, t, q, k = (int(h[name]) for name in
                              ("protein_record", "target_start", "immunogen_start", "window_length"))
                if not 1 <= r <= len(proteins):
                    raise ValueError("Protein record out of range")
                p = proteins[r-1]
                if (h["protein_id"] != p.accession or h["protein_annotation"] != p.header
                        or int(h["protein_length"]) != len(p.sequence)):
                    raise ValueError("Protein record metadata does not match FASTA")
                if not (lo <= k <= hi and 1 <= t <= len(p.sequence)-k+1
                        and 1 <= q <= len(query)-k+1):
                    raise ValueError("Window coordinates or length outside bounds")
                if int(h["target_end"]) != t+k-1 or int(h["immunogen_end"]) != q+k-1:
                    raise ValueError("Inconsistent window endpoints")
                a, b = query[q-1:q+k-1], p.sequence[t-1:t+k-1]
                if a != h["immunogen_peptide"] or b != h["target_peptide"]:
                    raise ValueError("Peptide sequence mismatch")
                if any(x not in AA_INDEX for x in b):
                    raise ValueError("Retained window crosses a noncanonical residue")
                pairs = [pair(x, y) for x, y in zip(a, b)]
                observed = (sum(x[0] for x in pairs), sum(x[1] for x in pairs),
                            sum(x[2] for x in pairs), longest_run(x[0] for x in pairs),
                            "".join(x[3] for x in pairs))
                reported = tuple(int(h[x]) for x in
                                 ("identity_count", "blosum62_raw", "positive_count", "lcim")) + (h["alignment_pattern"],)
                if observed != reported:
                    raise ValueError("Window score or pattern mismatch")
                mask = tuple(int(h["retained_"+m]) for m in METRICS)
                if any(x not in (0, 1) for x in mask) or not any(mask):
                    raise ValueError("Invalid retention flags")
                key = (r, t, q, k)
                rank = int(h["display_rank"])
                if key in seen or rank < 1 or rank in display_ranks:
                    raise ValueError("Duplicate window or invalid/duplicate display rank")
                seen.add(key)
                display_ranks.add(rank)
                ps = [optional_p(h["p_"+m]) for m in METRICS]
                bp = optional_p(h["best_p"])
                if bp != min((v for v in ps if v is not None), default=None):
                    raise ValueError("Window best_p inconsistent with metric probabilities")
                groups[r, t-q].append((q, k, mask, rank, bp,
                                        optional_p(h["best_p_family_bound"])))
                n += 1
            except (ValueError, KeyError, TypeError, IndexError) as exc:
                raise ValueError(f"{path}: line {line}: {exc}") from exc
    if display_ranks != set(range(1, n+1)):
        raise ValueError("Display ranks are not consecutive")
    return groups, n


def reconstruct(protein, record, offset, query, windows, protein_windows):
    """Return one register summary and one residue row per query position."""
    L = len(query)
    support = [0] * L
    channels = [[0] * L for _ in METRICS]
    for q, k, mask, *_ in windows:
        for i in range(q-1, q+k-1):
            support[i] += 1
            for j, retained in enumerate(mask):
                channels[j][i] += retained
    key = (record, protein.accession, offset)
    rows, target, pattern = [], [], []
    canonical, covered = [], []
    available = 0
    for i, a in enumerate(query):
        t = i+1+offset
        exists = 1 <= t <= len(protein.sequence)
        b = protein.sequence[t-1] if exists else None
        available += int(exists)
        if not exists:
            status, symbol = "out_of_bounds", "-"
        elif b not in AA_INDEX:
            status, symbol = "noncanonical", "?"
        else:
            status = "canonical"
            symbol = pair(a, b)[3]
        c = status == "canonical"
        if support[i] and not c:
            raise ValueError("Covered position is not scorable")
        canonical.append(c)
        covered.append(bool(support[i]))
        target.append(b if exists else "-")
        pattern.append(symbol)
        exact, score, positive, _ = pair(a, b) if c else (None, None, None, symbol)
        rows.append((*key, i+1, t if exists else None, a, b, status, int(covered[-1]),
                     support[i], *(ch[i] for ch in channels), exact, score, positive, symbol))

    def scores(mask):
        vals = [pair(a, b) if selected else None
                for a, b, selected in zip(query, target, mask)]
        n = sum(mask)
        ident = sum(v[0] for v in vals if v is not None)
        raw = sum(v[1] for v in vals if v is not None)
        pos = sum(v[2] for v in vals if v is not None)
        lcim = longest_run(v is not None and v[0] for v in vals)
        return (ident if n else None, percent(ident, n), raw if n else None,
                mean(raw, n), pos if n else None, lcim if n else None)

    best = min(windows, key=lambda w: w[3])
    # Display ranks and probabilities here describe an individual original window.
    # They are not an empirical significance test of a register.
    ncovered, ncanonical = sum(covered), sum(canonical)
    summary = (
        *key, protein.header, len(protein.sequence), L,
        max(1, 1+offset), min(len(protein.sequence), L+offset),
        available, ncanonical, L-available, available-ncanonical,
        ncovered, percent(ncovered, L), longest_run(covered),
        len(windows), protein_windows, len(windows)/protein_windows,
        *(sum(w[2][j] for w in windows) for j in range(len(METRICS))),
        *scores(covered), percent(ncanonical, L), *scores(canonical),
        query, "".join(target), "".join(pattern),
        "".join("1" if x else "0" for x in covered),
        best[3], best[4], best[5],
    )
    return summary, rows


def run(run_dir, outdir, fasta_override=None):
    run_dir = Path(run_dir).expanduser().resolve(strict=True)
    out = Path(outdir).expanduser().absolute()
    if out.exists() or out.is_symlink():
        raise ValueError(f"Output directory already exists: {out}")
    meta_path = run_dir / "run_metadata.json"
    hits = run_dir / "epitope_hits.tsv"
    meta_bytes = meta_path.read_bytes()
    m = json.loads(meta_bytes)
    if m["scanner_version"] != "0.1.0" or m["script_sha256"] != SCANNER_SHA:
        raise ValueError("Requires the frozen v0.1.0 scanner provenance")
    if scanner.sha256(Path(scanner.__file__)) != SCANNER_SHA:
        raise ValueError("Imported scanner differs from the frozen v0.1.0 baseline")
    matrix_sha = hashlib.sha256(scanner.BLOSUM62.tobytes()).hexdigest()
    if m["matrix_sha256"] != matrix_sha or m["matrix_order"] != scanner.AA:
        raise ValueError("BLOSUM62 matrix provenance mismatch")
    if m["coordinate_system"] != "1-based inclusive; protein_record is FASTA order":
        raise ValueError("Unsupported coordinate convention")
    lo, hi = m["min_length"], m["max_length"]
    query = scanner.check_query(m["immunogen"], lo, hi)
    if query != m["immunogen"]:
        raise ValueError("Noncanonical immunogen metadata")
    fasta = Path(fasta_override if fasta_override is not None else m["fasta_path"]).expanduser().resolve(strict=True)
    expected_fasta = m["fasta_sha256"]
    expected_hits = m["scientific_output_sha256"]["epitope_hits.tsv"]
    if scanner.sha256(fasta) != expected_fasta:
        raise ValueError("Input FASTA checksum mismatch")
    if scanner.sha256(hits) != expected_hits:
        raise ValueError("Hit table checksum mismatch")
    proteins, stops = scanner.read_fasta(fasta)
    if (len(proteins) != m["protein_count"]
            or sum(len(p.sequence) for p in proteins) != m["residue_count"]
            or stops != m["terminal_stops_removed"]):
        raise ValueError("FASTA record/residue/stop counts differ from metadata")
    groups, n = read_hits(hits, proteins, query, lo, hi)
    if n != m["retained_alignments"]:
        raise ValueError("Hit count differs from metadata")
    counts = Counter()
    for (r, _), windows in groups.items():
        counts[r] += len(windows)
    if len(counts) != m["retained_proteins"]:
        raise ValueError("Retained protein count differs from metadata")
    if (scanner.sha256(fasta) != expected_fasta or scanner.sha256(hits) != expected_hits
            or meta_path.read_bytes() != meta_bytes):
        raise ValueError("Source inputs changed during reading")

    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(prefix=f".{out.name}.", dir=out.parent))
    try:
        with (tmp/"register_summary.tsv").open("w", encoding="utf-8", newline="") as sf, \
             (tmp/"register_residues.tsv").open("w", encoding="utf-8", newline="") as rf:
            sw = csv.writer(sf, delimiter="\t", lineterminator="\n")
            rw = csv.writer(rf, delimiter="\t", lineterminator="\n")
            sw.writerow(SUMMARY_COLUMNS)
            rw.writerow(RESIDUE_COLUMNS)
            def clean(row):
                return ["NA" if v is None else v for v in row]
            for (r, offset), windows in sorted(groups.items()):
                summary, rows = reconstruct(proteins[r-1], r, offset, query, windows, counts[r])
                sw.writerow(clean(summary))
                rw.writerows(clean(row) for row in rows)
        metadata = {
            "register_version": VERSION, "source_scanner_version": m["scanner_version"],
            "source_scanner_sha256": SCANNER_SHA, "register_script_sha256": scanner.sha256(Path(__file__)),
            "source_metadata_sha256": hashlib.sha256(meta_bytes).hexdigest(),
            "source_hits_sha256": expected_hits, "source_fasta_sha256": expected_fasta,
            "matrix_sha256": matrix_sha, "dataset_label": m["dataset_label"],
            "immunogen": query, "source_window_lengths": [lo, hi],
            "source_top_per_length_per_metric": m["top_per_length_per_metric"],
            "source_shuffles": m["shuffles"], "source_seed": m["random_seed"],
            "protein_count": len(proteins), "retained_proteins": len(counts),
            "retained_windows": n, "register_count": len(groups),
            "residue_rows": len(groups)*len(query),
            "register_key": ["protein_record", "target_start-immunogen_start"],
            "coordinate_system": m["coordinate_system"],
            "register_selection": "Only offsets represented in the v0.1 retained top-K union",
            "statistics": "Descriptive; best_window_p is inherited from one original window. No register-level p-value.",
            "scientific_output_sha256": {p.name: scanner.sha256(p) for p in sorted(tmp.glob("*.tsv"))},
        }
        (tmp/"register_metadata.json").write_text(json.dumps(metadata, indent=2)+"\n", encoding="utf-8")
        if out.exists() or out.is_symlink():
            raise ValueError(f"Output directory appeared during processing: {out}")
        tmp.rename(out)
    finally:
        if tmp.exists():
            shutil.rmtree(tmp)
    return metadata


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run-dir", type=Path, required=True, help="Original v0.1 result directory")
    p.add_argument("--fasta", type=Path, help="Relocated FASTA, must match recorded SHA-256")
    p.add_argument("--outdir", type=Path, required=True, help="New output directory")
    p.add_argument("--version", action="version", version=VERSION)
    args = p.parse_args(argv)
    try:
        m = run(args.run_dir, args.outdir, args.fasta)
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
        p.exit(1, f"ERROR: {exc}\n")
    print(f"PASS: {m['retained_windows']:,} windows -> {m['register_count']:,} registers "
          f"across {m['retained_proteins']:,} protein records; saved {args.outdir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
