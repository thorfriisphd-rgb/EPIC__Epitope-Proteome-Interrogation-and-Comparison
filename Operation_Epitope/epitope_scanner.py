#!/usr/bin/env python3
"""Operation Epitope: exhaustive, ungapped linear peptide candidate discovery.

Sequence resemblance is not demonstrated antibody binding. See README.md.
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import platform
import re
import shutil
import sys
import tempfile
import time
from dataclasses import dataclass

import numpy as np
import numba as nb
import llvmlite

VERSION = "0.1.0"
DEFAULT_IMMUNOGEN = "YKDQPYLWARLDRKPNKQAEKRFKNFLHS"
AA = "ARNDCQEGHILKMFPSTWYV"
METRICS = ("identity", "blosum62", "lcim")
LIMIT = 64
MISSING = -32768
# Standard BLOSUM62, canonical 20-residue submatrix, in AA order.
# Rows and columns: A R N D C Q E G H I L K M F P S T W Y V.
BLOSUM62 = np.array([
[ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0],
[-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3],
[-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3],
[-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3],
[ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1],
[-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2],
[-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2],
[ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3],
[-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3],
[-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3],
[-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1],
[-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2],
[-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1],
[-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1],
[-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2],
[ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2],
[ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0],
[-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3],
[-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1],
[ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4],
], dtype=np.int8)
ENCODE = np.full(256, 255, dtype=np.uint8)
for i, aa in enumerate(AA):
    ENCODE[ord(aa)] = i

DISCLAIMER = (
    "Sequence-based candidate discovery only; neither peptide resemblance nor an "
    "empirical permutation probability demonstrates antibody binding. A negative "
    "result does not establish IBAM expression or exclude an alternative antigen."
)

@dataclass(frozen=True)
class Protein:
    header: str
    sequence: str

    @property
    def accession(self):
        return self.header.split(maxsplit=1)[0]

@dataclass
class Dataset:
    proteins: list[Protein]
    encoded: np.ndarray
    shards: np.ndarray
    blocks: np.ndarray
    possible_target_windows: np.ndarray
    valid_target_windows: np.ndarray
    noncanonical: int

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

def read_fasta(path):
    """Read plain/gzipped protein FASTA; preserve record order and duplicate IDs."""
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    opener = gzip.open if gz else open
    proteins, header, pieces, stops = [], None, [], 0
    def finish():
        nonlocal stops
        seq = "".join(pieces).upper()
        if seq.endswith("*"):
            seq = seq[:-1]
            stops += 1
        if not seq or not re.fullmatch(r"[A-Z*]+", seq):
            raise ValueError(f"Empty or invalid protein sequence in FASTA record {header!r}")
        proteins.append(Protein(header, seq))
    with opener(path, "rt", encoding="utf-8") as fh:
        for lineno, line in enumerate(fh, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    finish()
                header, pieces = line[1:].strip(), []
                if not header:
                    raise ValueError(f"Empty FASTA header at line {lineno}")
            elif header is None:
                raise ValueError(f"Sequence precedes first header at line {lineno}")
            else:
                sequence_line = "".join(line.split())
                if not re.fullmatch(r"[A-Za-z*]+", sequence_line):
                    raise ValueError(f"Invalid character at FASTA line {lineno}; expected protein letters or *")
                pieces.append(sequence_line)
        if header is not None:
            finish()
    if not proteins:
        raise ValueError("No proteins in FASTA")
    return proteins, stops

def encode(seq):
    return ENCODE[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]

def check_query(query, lo, hi):
    query = query.strip().upper()
    if not query or any(aa not in AA for aa in query):
        raise ValueError("Immunogen must use only the 20 canonical amino acids")
    if not 1 <= lo <= hi <= min(len(query), LIMIT):
        raise ValueError(f"Require 1 <= min-length <= max-length <= min(immunogen length, {LIMIT})")
    return query

def prepare(proteins, lo, hi, shard_size=8192, block_size=32768):
    """Split at noncanonical positions, preserving original protein coordinates.

    Each shard owns a disjoint interval of possible START positions. Extension
    may pass its shard boundary, never the canonical run/protein boundary.
    """
    if shard_size < 1 or block_size < 1:
        raise ValueError("Invalid shard or block size")
    encoded = np.empty(sum(len(p.sequence) for p in proteins), dtype=np.uint8)
    shards, blocks = [], [0]
    possible = np.zeros(hi-lo+1, dtype=np.int64)
    valid = np.zeros_like(possible)
    flat, accumulated, unknown = 0, 0, 0
    pattern = re.compile(f"[{AA}]+")
    for r, p in enumerate(proteins):
        n = len(p.sequence)
        encoded[flat:flat+n] = encode(p.sequence)
        possible += np.maximum(0, n - np.arange(lo, hi+1) + 1)
        canonical = 0
        for m in pattern.finditer(p.sequence):
            a, b = m.span()
            canonical += b-a
            valid += np.maximum(0, b-a - np.arange(lo, hi+1) + 1)
            for start in range(a, b-lo+1, shard_size):
                count = min(shard_size, b-lo+1-start)
                shards.append((r, start, flat+start, count, flat+b))
                accumulated += count
                if accumulated >= block_size:
                    blocks.append(len(shards))
                    accumulated = 0
        unknown += n-canonical
        flat += n
    if blocks[-1] != len(shards):
        blocks.append(len(shards))
    return Dataset(proteins, encoded, np.asarray(shards, dtype=np.int64).reshape(-1,5),
                   np.array(blocks, dtype=np.int64), possible, valid, unknown)

# Independent, intentionally slow reference scanner. Does not use the encoded
# dataset, shards, optimized kernel or incremental identity calculations.
def brute_force(proteins, immunogen, lo, hi):
    matrix = {(a,b): int(BLOSUM62[i,j]) for i,a in enumerate(AA)
              for j,b in enumerate(AA)}
    for r, p in enumerate(proteins):
        for t in range(len(p.sequence)):
            for q in range(len(immunogen)):
                for k in range(lo, hi+1):
                    target, peptide = p.sequence[t:t+k], immunogen[q:q+k]
                    if len(target) != k or len(peptide) != k or any(a not in AA for a in target):
                        continue
                    paired = list(zip(peptide, target))
                    pattern = "".join("1" if a==b else "0" for a,b in paired)
                    ident = pattern.count("1")
                    lcim = max(map(len, pattern.split("0")))
                    similarity = sum(matrix[a,b] for a,b in paired)
                    yield (r,t,q,k,ident,similarity,lcim)

def permutations(query, n, seed):
    rng = np.random.Generator(np.random.PCG64(seed))
    return ["".join(rng.permutation(list(query))) for _ in range(n)]

def p_emp(null, observed):
    if len(null) == 0:
        return None
    return (1 + int(np.count_nonzero(null >= observed))) / (len(null)+1)

def holm(pvalues):
    """Holm step-down adjustment for observed stratum maxima, absent tests omitted."""
    result = [None] * len(pvalues)
    ordered = sorted((p,i) for i,p in enumerate(pvalues) if p is not None)
    running = 0.
    for j,(p,i) in enumerate(ordered):
        running = max(running, min(1., (len(ordered)-j)*p))
        result[i] = running
    return result

@nb.njit(parallel=True, cache=True)
def _scan_blocks(sequence, shards, blocks, query, matrix, lo, hi, hist, maxima, histogram):
    """Exact incremental extension: each valid (protein,t,q,k) once."""
    shift = 4*hi
    qn = len(query)
    for b in nb.prange(len(blocks)-1):
        for si in range(blocks[b], blocks[b+1]):
            _, _, start, count, end = shards[si]
            for t in range(start, start+count):
                tm = min(hi, end-t)
                for q in range(qn-lo+1):
                    length = min(tm, qn-q)
                    ident, raw, run, lcim = 0, 0, 0, 0
                    for j in range(length):
                        a, c = query[q+j], sequence[t+j]
                        raw += matrix[a,c]
                        if a == c:
                            ident += 1
                            run += 1
                            if run > lcim:
                                lcim = run
                        else:
                            run = 0
                        k = j+1-lo
                        if k >= 0:
                            if histogram:
                                hist[b,k,0,ident+shift] += 1
                                hist[b,k,1,raw+shift] += 1
                                hist[b,k,2,lcim+shift] += 1
                            else:
                                if ident > maxima[b,k,0]:
                                    maxima[b,k,0] = ident
                                if raw > maxima[b,k,1]:
                                    maxima[b,k,1] = raw
                                if lcim > maxima[b,k,2]:
                                    maxima[b,k,2] = lcim

@nb.njit(parallel=True, cache=True)
def _collect_blocks(sequence, shards, blocks, query, matrix, lo, hi,
                    cuts, offsets, ties, out):
    """Second exhaustive pass; exact global top K per stratum, deterministic ties.

    Histograms allocate nonoverlapping output ranges to each block, including
    the exact number of threshold ties to retain in record/t/q order.
    """
    shift = 4*hi
    qn = len(query)
    for b in nb.prange(len(blocks)-1):
        cursor = offsets[b].copy()
        tie_left = ties[b].copy()
        for si in range(blocks[b], blocks[b+1]):
            r, local, start, count, end = shards[si]
            for t in range(start, start+count):
                tm = min(hi, end-t)
                for q in range(qn-lo+1):
                    length = min(tm, qn-q)
                    ident, raw, run, lcim = 0, 0, 0, 0
                    for j in range(length):
                        a, c = query[q+j], sequence[t+j]
                        raw += matrix[a,c]
                        if a == c:
                            ident += 1
                            run += 1
                            if run > lcim:
                                lcim = run
                        else:
                            run = 0
                        k = j+1-lo
                        if k >= 0:
                            for m in range(3):
                                val = (ident if m==0 else (raw if m==1 else lcim)) + shift
                                if val > cuts[k,m] or (val == cuts[k,m] and tie_left[k,m] > 0):
                                    if val == cuts[k,m]:
                                        tie_left[k,m] -= 1
                                    i = cursor[k,m]
                                    out[i,0] = r
                                    out[i,1] = local+t-start
                                    out[i,2] = q
                                    out[i,3] = j+1
                                    out[i,4] = ident
                                    out[i,5] = raw
                                    out[i,6] = lcim
                                    cursor[k,m] += 1

def scan_histograms(ds, query, lo, hi):
    nbk, nl = len(ds.blocks)-1, hi-lo+1
    hist = np.zeros((nbk,nl,3,15*hi+1), dtype=np.int64)
    maxima = np.empty((0,0,0), dtype=np.int16)
    _scan_blocks(ds.encoded, ds.shards, ds.blocks, encode(query), BLOSUM62,
                 lo, hi, hist, maxima, True)
    return hist

def scan_maxima(ds, query, lo, hi):
    nbk, nl = len(ds.blocks)-1, hi-lo+1
    maxima = np.full((nbk,nl,3), MISSING, dtype=np.int16)
    dummy = np.empty((0,0,0,0), dtype=np.int64)
    _scan_blocks(ds.encoded, ds.shards, ds.blocks, encode(query), BLOSUM62,
                 lo, hi, dummy, maxima, False)
    if not nbk:
        return np.full((nl,3), MISSING, dtype=np.int16)
    return maxima.max(axis=0)

def maxima_from_hist(hist, hi):
    nl = hist.shape[0]
    result = np.full((nl,3), MISSING, dtype=np.int16)
    for k in range(nl):
        for m in range(3):
            occupied = np.flatnonzero(hist[k,m])
            if len(occupied):
                result[k,m] = int(occupied[-1])-4*hi
    return result

def select_top(ds, query, lo, hi, block_hist, top):
    """Return per-alignment metric-channel bitmasks, and retention accounting."""
    nl, bins = hi-lo+1, block_hist.shape[-1]
    hist = block_hist.sum(axis=0)
    cuts = np.full((nl,3), bins, dtype=np.int64)
    offsets = np.zeros(block_hist.shape[:3], dtype=np.int64)
    ties = np.zeros_like(offsets)
    ranges, details, cursor = {}, [], 0
    for k in range(nl):
        for m in range(3):
            n = int(hist[k,m].sum())
            keep = min(top, n)
            if not keep:
                details.append((k+lo,METRICS[m],n,0,None,0,0,0))
                ranges[k,m] = (cursor,cursor)
                continue
            cumulative = np.cumsum(hist[k,m,::-1])
            cut = bins - 1 - int(np.searchsorted(cumulative, keep, side="left"))
            cuts[k,m] = cut
            above = int(hist[k,m,cut+1:].sum())
            tie_total = int(hist[k,m,cut])
            remaining = keep-above
            begin = cursor
            for b in range(len(block_hist)):
                offsets[b,k,m] = cursor
                higher = int(block_hist[b,k,m,cut+1:].sum())
                quota = min(int(block_hist[b,k,m,cut]), remaining)
                ties[b,k,m] = quota
                cursor += higher+quota
                remaining -= quota
            assert cursor-begin == keep and remaining == 0
            ranges[k,m] = (begin,cursor)
            details.append((k+lo,METRICS[m],n,keep,cut-4*hi,above,
                            tie_total,keep-above))
    out = np.full((cursor,7), -1, dtype=np.int64)
    if cursor:
        _collect_blocks(ds.encoded, ds.shards, ds.blocks, encode(query), BLOSUM62,
                        lo, hi, cuts, offsets, ties, out)
    if np.any(out[:,0] < 0):
        raise RuntimeError("Internal error: candidate output allocation mismatch")
    candidates = {}
    for (k,m),(a,b) in ranges.items():
        for row in out[a:b]:
            key = tuple(map(int,row))
            candidates[key] = candidates.get(key,0) | (1<<m)
    return candidates, details

def verify_counts(ds, query, lo, hi, hist):
    q_windows = len(query)-np.arange(lo,hi+1)+1
    expected = q_windows * ds.valid_target_windows
    counts = hist.sum(axis=-1)
    if not np.array_equal(counts, np.repeat(expected[:,None],3,axis=1)):
        raise RuntimeError("Exhaustiveness check failed: histogram totals differ from valid window counts")
    return expected

def write_tsv(path, header, rows):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        for row in rows:
            w.writerow(["NA" if v is None else v for v in row])

def annotated_hits(ds, query, hits, hist, null, lo, hi):
    result = []
    strata = int(np.count_nonzero(hist.sum(axis=-1)))
    ranks = np.cumsum(hist[:,:,::-1],axis=-1)[:,:,::-1] - hist + 1
    for (r,t,q,k,ident,raw,lcim), mask in hits.items():
        p = ds.proteins[r]
        a,b = query[q:q+k],p.sequence[t:t+k]
        matrix = [int(BLOSUM62[AA.index(x),AA.index(y)]) for x,y in zip(a,b)]
        positive = sum(s>0 for s in matrix)
        eq = [x==y for x,y in zip(a,b)]
        pattern = "".join("|" if e else ("+" if s>0 else ".") for e,s in zip(eq,matrix))
        # All equally longest exact motif occurrences; coordinates are 1-based.
        runs = [m for m in re.finditer(r"1+", "".join("1" if e else "0" for e in eq))
                if len(m.group())==lcim]
        motif = ";".join(a[m.start():m.end()] for m in runs)
        motif_coordinates = ";".join(f"{q+m.start()+1}-{q+m.end()}:{t+m.start()+1}-{t+m.end()}"
                                     for m in runs)
        scores = (ident,raw,lcim)
        probs = [p_emp(null[:,k-lo,m],s) for m,s in enumerate(scores)]
        adjusted = [None if v is None else min(1.,v*strata) for v in probs]
        rank = [int(ranks[k-lo,m,s+4*hi]) for m,s in enumerate(scores)]
        best_p = min((v for v in probs if v is not None),default=None)
        result.append(dict(
            protein_record=r+1, protein_id=p.accession, protein_annotation=p.header,
            protein_length=len(p.sequence), target_start=t+1,target_end=t+k,
            immunogen_start=q+1,immunogen_end=q+k,window_length=k,
            immunogen_peptide=a,target_peptide=b,alignment_pattern=pattern,
            longest_exact_motif=motif or None, motif_coordinates=motif_coordinates or None,
            identity_count=ident,identity_pct=100*ident/k,blosum62_raw=raw,blosum62_mean=raw/k,
            positive_count=positive,positive_pct=100*positive/k,lcim=lcim,
            p_identity=probs[0],p_blosum62=probs[1],p_lcim=probs[2],
            p_identity_family_bound=adjusted[0],p_blosum62_family_bound=adjusted[1],
            p_lcim_family_bound=adjusted[2],
            rank_identity=rank[0],rank_blosum62=rank[1],rank_lcim=rank[2],
            retained_identity=int(bool(mask&1)),retained_blosum62=int(bool(mask&2)),
            retained_lcim=int(bool(mask&4)),best_p=best_p,
            best_p_family_bound=None if best_p is None else min(1.,best_p*strata),
            best_stratum_rank=min(rank)))
    # Display ordering only; channels remain independent.
    result.sort(key=lambda h:(h["best_p"] if h["best_p"] is not None else 2.,
                             -h["window_length"],h["best_stratum_rank"],
                             h["protein_record"],h["target_start"],h["immunogen_start"]))
    for i,h in enumerate(result,1):
        h["display_rank"] = i
    return result

HIT_COLUMNS = ("display_rank protein_record protein_id protein_annotation protein_length "
    "target_start target_end immunogen_start immunogen_end window_length immunogen_peptide target_peptide "
    "alignment_pattern longest_exact_motif motif_coordinates identity_count identity_pct blosum62_raw "
    "blosum62_mean positive_count positive_pct lcim rank_identity rank_blosum62 rank_lcim "
    "p_identity p_blosum62 p_lcim p_identity_family_bound p_blosum62_family_bound p_lcim_family_bound "
    "retained_identity retained_blosum62 retained_lcim best_p best_p_family_bound best_stratum_rank").split()

def protein_summary(hits):
    by_protein = collections.defaultdict(list)
    for h in hits:
        by_protein[h["protein_record"]].append(h)
    rows = []
    for group in by_protein.values():
        best = group[0]
        row = [best["protein_record"],best["protein_id"],best["protein_annotation"],
               best["protein_length"],len(group),best["display_rank"],best["best_p"],
               best["best_p_family_bound"]]
        for metric,field in zip(METRICS,("identity_count","blosum62_raw","lcim")):
            h = min(group,key=lambda h:(h["p_"+metric] if h["p_"+metric] is not None else 2.,
                -h["window_length"],h["rank_"+metric],h["target_start"],h["immunogen_start"]))
            row.extend([h["display_rank"],h["window_length"],h[field],h["p_"+metric],
                        h["target_start"],h["target_end"],h["immunogen_start"],h["immunogen_end"]])
        rows.append(row)
    rows.sort(key=lambda row:row[5])
    fields = ["protein_record","protein_id","protein_annotation","protein_length",
              "retained_alignments","best_hit_display_rank","best_p","best_p_family_bound"]
    for metric in METRICS:
        fields.extend([f"{metric}_{s}" for s in ("hit_display_rank","length","score","p",
                        "target_start","target_end","immunogen_start","immunogen_end")])
    return fields, rows

def observed_table(hist, null, lo, hi):
    maxima = maxima_from_hist(hist,hi)
    values = []
    for k in range(hi-lo+1):
        for m in range(3):
            v = int(maxima[k,m])
            values.append(None if v==MISSING else p_emp(null[:,k,m],v))
    adjusted = holm(values)
    rows = []
    i = 0
    for k in range(hi-lo+1):
        for m,name in enumerate(METRICS):
            v = int(maxima[k,m])
            rows.append((lo+k,name,None if v==MISSING else v,int(hist[k,m].sum()),
                         values[i],adjusted[i]))
            i += 1
    return rows

def scan_command(args):
    query = check_query(args.immunogen,args.min_length,args.max_length)
    lo,hi = args.min_length,args.max_length
    fasta = Path(args.fasta).expanduser().resolve(strict=True)
    out = Path(args.outdir).expanduser().absolute()
    if out.exists() or out.is_symlink():
        raise ValueError(f"Output directory already exists: {out} (choose a new run directory)")
    out.parent.mkdir(parents=True,exist_ok=True)
    start = time.perf_counter()
    checksum = sha256(fasta)
    proteins, stops = read_fasta(fasta)
    if sha256(fasta) != checksum:
        raise ValueError("Input FASTA changed during reading")
    ds = prepare(proteins,lo,hi)
    if not ds.valid_target_windows.any():
        print("WARNING: No eligible canonical target windows; outputs contain no hits.",file=sys.stderr)
    print(f"Operation Epitope {VERSION} | {len(proteins):,} proteins, {len(ds.encoded):,} residues "
          f"| {nb.get_num_threads()} threads",file=sys.stderr,flush=True)
    print("Observed scan: exhaustive histograms + exact top-K retrieval",file=sys.stderr,flush=True)
    tick = time.perf_counter()
    block_hist = scan_histograms(ds,query,lo,hi)
    hist = block_hist.sum(axis=0)
    expected = verify_counts(ds,query,lo,hi,hist)
    hist_seconds = time.perf_counter()-tick
    tick = time.perf_counter()
    hits,details = select_top(ds,query,lo,hi,block_hist,args.top_per_length)
    del block_hist
    retention_seconds = time.perf_counter()-tick
    print(f"Observed: {sum(map(int,expected)):,} comparisons; {len(hits):,} distinct retained "
          f"alignments in {hist_seconds+retention_seconds:.2f} s",file=sys.stderr,flush=True)
    shuffled = permutations(query,args.shuffles,args.seed)
    null = np.empty((len(shuffled),hi-lo+1,3), dtype=np.int16)
    null_times = []
    for i, permutation in enumerate(shuffled):
        tick = time.perf_counter()
        null[i] = scan_maxima(ds,permutation,lo,hi)
        seconds = time.perf_counter()-tick
        null_times.append(seconds)
        print(f"Shuffle {i+1}/{len(shuffled)}: {seconds:.2f} s "
              f"(ETA {np.mean(null_times)*(len(shuffled)-i-1)/60:.1f} min)",file=sys.stderr,flush=True)
    if len(shuffled) and not np.array_equal(null==MISSING,
            np.broadcast_to((hist.sum(axis=-1)==0),null.shape)):
        raise RuntimeError("Null search availability differs from observed search")
    annotated = annotated_hits(ds,query,hits,hist,null,lo,hi)
    protein_fields,protein_rows = protein_summary(annotated)
    elapsed = time.perf_counter()-start
    tmp = Path(tempfile.mkdtemp(prefix=f".{out.name}.",dir=out.parent))
    try:
        write_tsv(tmp/"epitope_hits.tsv",HIT_COLUMNS,([h[c] for c in HIT_COLUMNS] for h in annotated))
        write_tsv(tmp/"protein_summary.tsv",protein_fields,protein_rows)
        write_tsv(tmp/"null_maxima.tsv",["shuffle","window_length",*METRICS],
            ((i+1,k+lo,*[None if int(v)==MISSING else int(v) for v in null[i,k]])
             for i in range(len(shuffled)) for k in range(hi-lo+1)))
        write_tsv(tmp/"shuffled_immunogens.tsv",["shuffle","immunogen"],enumerate(shuffled,1))
        write_tsv(tmp/"observed_maxima.tsv",["window_length","metric","observed_max",
                  "valid_comparisons","p_empirical","p_holm"],observed_table(hist,null,lo,hi))
        write_tsv(tmp/"retention.tsv",["window_length","metric","valid_comparisons","retained",
                  "cutoff_score","strictly_above_cutoff","all_cutoff_ties","retained_cutoff_ties"],details)
        write_tsv(tmp/"score_histograms.tsv",["window_length","metric","score","count"],
            ((lo+k,m,score-4*hi,int(hist[k,i,score]))
             for k in range(hi-lo+1) for i,m in enumerate(METRICS)
             for score in np.flatnonzero(hist[k,i])))
        counts = []
        for k in range(lo,hi+1):
            n = len(query)-k+1
            possible = int(ds.possible_target_windows[k-lo])
            valid = int(ds.valid_target_windows[k-lo])
            counts.append(dict(window_length=k,immunogen_windows=n,possible_target_windows=possible,
                valid_target_windows=valid,excluded_target_windows=possible-valid,
                possible_comparisons=possible*n,valid_comparisons=valid*n,
                excluded_comparisons=(possible-valid)*n))
        write_tsv(tmp/"window_counts.tsv",list(counts[0]),(c.values() for c in counts))
        metadata = dict(
            scanner_version=VERSION,description=DISCLAIMER,
            immunogen=query,min_length=lo,max_length=hi,shuffles=args.shuffles,random_seed=args.seed,
            rng="numpy.random.Generator(numpy.random.PCG64); independent permutations with replacement",
            top_per_length_per_metric=args.top_per_length,threads=nb.get_num_threads(),
            dataset_label=args.dataset_label, fasta_path=str(fasta),fasta_sha256=checksum,
            fasta_size_bytes=fasta.stat().st_size,
            script_sha256=sha256(Path(__file__).resolve()),matrix="BLOSUM62 canonical 20x20",
            matrix_order=AA,matrix_sha256=hashlib.sha256(BLOSUM62.tobytes()).hexdigest(),
            matrix_dtype="int8",coordinate_system="1-based inclusive; protein_record is FASTA order",
            noncanonical_policy="exclude windows crossing any noncanonical residue; strip one terminal * per record",
            duplicate_id_policy="preserve separate records",
            retention_order="descending stratum score; ties ascending protein_record,target_start,immunogen_start",
            empirical_null="proteome-wide maximum per shuffle, window length and metric",
            family_adjustment="Holm on observed stratum maxima; Bonferroni bound on individual hit probabilities",
            python=platform.python_version(),numpy=np.__version__,numba=nb.__version__,
            llvmlite=llvmlite.__version__,numba_threading_layer=nb.threading_layer(),
            number_of_tested_strata=int(np.count_nonzero(hist.sum(axis=-1))),
            platform=platform.platform(),protein_count=len(proteins),residue_count=len(ds.encoded),
            terminal_stops_removed=stops,noncanonical_residue_count=ds.noncanonical,
            valid_comparisons=sum(map(int,expected)),window_counts=counts,
            retained_alignments=len(annotated),retained_proteins=len(protein_rows),
            observed_histogram_seconds=hist_seconds,observed_retention_seconds=retention_seconds,
            shuffle_seconds=null_times,elapsed_seconds=elapsed,command=sys.argv)
        # Output file digests exclude metadata and summary (avoid self-reference).
        metadata["scientific_output_sha256"] = {p.name:sha256(p) for p in sorted(tmp.glob("*.tsv"))}
        (tmp/"run_metadata.json").write_text(json.dumps(metadata,indent=2)+"\n",encoding="utf-8")
        (tmp/"run_summary.txt").write_text(
            f"Operation Epitope v{VERSION}\n{DISCLAIMER}\n\n"
            f"Input: {fasta}\nDataset label: {args.dataset_label or 'not supplied'}\nSHA-256: {checksum}\n"
            f"Immunogen: {query}\nLengths: {lo}-{hi}; shuffles: {args.shuffles}; seed: {args.seed}\n"
            f"Proteins: {len(proteins):,}; residues: {len(ds.encoded):,}; noncanonical: {ds.noncanonical:,}\n"
            f"Valid observed comparisons: {sum(map(int,expected)):,}\n"
            f"Retained alignments: {len(annotated):,}; proteins represented: {len(protein_rows):,}\n"
            f"Elapsed before output: {elapsed:.2f} s\n"
            + ("Uncalibrated scan: no empirical p-values.\n" if not args.shuffles else
                f"Minimum attainable empirical p: {1/(args.shuffles+1):.8g}\n")
            + "Search exhaustive; output bounded by top-K per length and metric. "
              "Cutoff ties may be omitted deterministically; see retention.tsv.\n",
            encoding="utf-8")
        if out.exists() or out.is_symlink():
            raise ValueError(f"Output directory appeared during scan: {out}")
        tmp.rename(out)
    finally:
        if tmp.exists():
            shutil.rmtree(tmp)
    print(f"Saved {out}",file=sys.stderr,flush=True)

def benchmark_command(args):
    lo,hi = args.min_length,args.max_length
    query = check_query(args.immunogen,lo,hi)
    if args.fasta:
        proteins,_ = read_fasta(Path(args.fasta).expanduser())
        source = "FASTA prefix (not a random sample)"
    else:
        rng = np.random.Generator(np.random.PCG64(args.seed))
        proteins = [Protein(f"synthetic_{i+1}", "".join(rng.choice(list(AA),size=min(600,args.sample_residues-i*600))))
                    for i in range(math.ceil(args.sample_residues/600))]
        source = "synthetic uniform amino acids, 600-aa records"
    sample, remaining = [], args.sample_residues
    for p in proteins:
        if remaining <= 0:
            break
        seq = p.sequence[:remaining]
        sample.append(Protein(p.header,seq))
        remaining -= len(seq)
    ds = prepare(sample,lo,hi)
    # Compile both kernels on a small warm-up fixture, not included in timings.
    warm = prepare([Protein("warm",query*2)],lo,hi)
    wh = scan_histograms(warm,query,lo,hi)
    select_top(warm,query,lo,hi,wh,2)
    scan_maxima(warm,query,lo,hi)
    start = time.perf_counter()
    bh = scan_histograms(ds,query,lo,hi)
    hist_seconds = time.perf_counter()-start
    counts = verify_counts(ds,query,lo,hi,bh.sum(axis=0))
    start = time.perf_counter()
    hits,_ = select_top(ds,query,lo,hi,bh,args.top_per_length)
    select_seconds = time.perf_counter()-start
    times = []
    for shuffled in permutations(query,args.shuffles,args.seed):
        start = time.perf_counter()
        scan_maxima(ds,shuffled,lo,hi)
        times.append(time.perf_counter()-start)
    n = sum(map(int,counts))
    print(json.dumps(dict(scanner_version=VERSION,script_sha256=sha256(Path(__file__).resolve()),
        python=platform.python_version(),numpy=np.__version__,numba=nb.__version__,llvmlite=llvmlite.__version__,
        benchmark_source=source,fasta_path=str(Path(args.fasta).expanduser().resolve()) if args.fasta else None,
        fasta_sha256=sha256(Path(args.fasta).expanduser()) if args.fasta else None,
        immunogen=query,seed=args.seed,shuffles=args.shuffles,top_per_length=args.top_per_length,
        residues=len(ds.encoded),proteins=len(sample),
        threads=nb.get_num_threads(),min_length=lo,max_length=hi,valid_comparisons=n,
        observed_histogram_seconds=hist_seconds,observed_retention_seconds=select_seconds,
        retained_alignments=len(hits),null_seconds=times,
        mean_null_seconds=float(np.mean(times)) if times else None,
        observed_comparisons_per_second=n/hist_seconds,
        null_comparisons_per_second=n/float(np.mean(times)) if times else None,
        note="JIT warm-up excluded; scaling to other proteomes or hardware is approximate."),indent=2))

def positive_int(value):
    n = int(value)
    if n < 1:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return n

def nonnegative_int(value):
    n = int(value)
    if n < 0:
        raise argparse.ArgumentTypeError("must be a nonnegative integer")
    return n

def parser():
    p = argparse.ArgumentParser(description=DISCLAIMER)
    p.add_argument("--version",action="version",version=VERSION)
    sub = p.add_subparsers(dest="command",required=True)
    def common(s,default_shuffles):
        s.add_argument("--immunogen",default=DEFAULT_IMMUNOGEN)
        s.add_argument("--min-length",type=positive_int,default=5)
        s.add_argument("--max-length",type=positive_int,default=15)
        s.add_argument("--shuffles",type=nonnegative_int,default=default_shuffles,
                       help="Permutations; 0 disables empirical calibration")
        s.add_argument("--seed",type=nonnegative_int,default=42)
        s.add_argument("--top-per-length",type=positive_int,default=1000,
                       help="Exact top K retained independently for each length and metric")
        s.add_argument("--threads",type=positive_int,default=min(12,nb.config.NUMBA_NUM_THREADS))
    s = sub.add_parser("scan",help="Scan a FASTA and write a new results directory")
    common(s,100)
    s.add_argument("--fasta",required=True)
    s.add_argument("--dataset-label",help="Optional user-supplied assembly accession/label; not inferred or verified")
    s.add_argument("--outdir",required=True)
    b = sub.add_parser("benchmark",help="Time observed and null scans without writing hit files")
    common(b,2)
    b.add_argument("--fasta",help="Optional FASTA; otherwise generate synthetic proteins")
    b.add_argument("--sample-residues",type=positive_int,default=1_000_000)
    v = sub.add_parser("validate",help="Run independent reference, exhaustive and reproducibility tests")
    v.add_argument("--threads",type=positive_int,default=min(4,nb.config.NUMBA_NUM_THREADS))
    return p

def main(argv=None):
    p = parser()
    args = p.parse_args(argv)
    try:
        nb.set_num_threads(args.threads)
        if args.command=="scan":
            scan_command(args)
        elif args.command=="benchmark":
            benchmark_command(args)
        else:
            validate()
    except (ValueError,OSError,RuntimeError) as exc:
        p.exit(1,f"ERROR: {exc}\n")
    return 0

def validate():
    """Standalone correctness tests, including exhaustive brute-force equality."""
    import unittest

    class Validation(unittest.TestCase):
        def compare(self,prots,query,lo,hi,top=6,shard=3,block=7):
            ds = prepare(prots,lo,hi,shard,block)
            ref = list(brute_force(prots,query,lo,hi))
            bh = scan_histograms(ds,query,lo,hi)
            hist = bh.sum(axis=0)
            verify_counts(ds,query,lo,hi,hist)
            reference_hist = np.zeros_like(hist)
            for row in ref:
                for m in range(3):
                    reference_hist[row[3]-lo,m,row[4+m]+4*hi] += 1
            np.testing.assert_array_equal(hist,reference_hist)
            maxima = np.full((hi-lo+1,3),MISSING,dtype=np.int16)
            for row in ref:
                for m in range(3):
                    maxima[row[3]-lo,m] = max(maxima[row[3]-lo,m],row[4+m])
            np.testing.assert_array_equal(scan_maxima(ds,query,lo,hi),maxima)
            np.testing.assert_array_equal(maxima_from_hist(hist,hi),maxima)
            all_hits,_ = select_top(ds,query,lo,hi,bh,max(1,len(ref)))
            self.assertEqual(all_hits,{row:7 for row in ref})
            hits,details = select_top(ds,query,lo,hi,bh,top)
            expected = {}
            for k in range(lo,hi+1):
                for m in range(3):
                    ranked = sorted((row for row in ref if row[3]==k),
                                    key=lambda r:(-r[4+m],r[0],r[1],r[2]))
                    for row in ranked[:top]:
                        expected[row] = expected.get(row,0)|(1<<m)
                    detail = details[(k-lo)*3+m]
                    self.assertEqual(detail[2],len(ranked))
                    self.assertEqual(detail[3],min(top,len(ranked)))
                    if ranked:
                        cutoff = ranked[min(top,len(ranked))-1][4+m]
                        above = sum(r[4+m]>cutoff for r in ranked)
                        tied = sum(r[4+m]==cutoff for r in ranked)
                        self.assertEqual(detail[4:],(cutoff,above,tied,min(top,len(ranked))-above))
            self.assertEqual(hits,expected)
            return ds,ref,hist,hits

        def test_matrix(self):
            self.assertEqual(BLOSUM62.shape,(20,20))
            np.testing.assert_array_equal(BLOSUM62,BLOSUM62.T)
            self.assertEqual((int(BLOSUM62.min()),int(BLOSUM62.max())),(-4,11))
            for a,b,v in [("W","W",11),("A","A",4),("K","R",2),("D","E",2),
                          ("I","V",3),("W","D",-4),("C","E",-4),("Y","F",3)]:
                self.assertEqual(int(BLOSUM62[AA.index(a),AA.index(b)]),v)

        def test_immunogen_all_windows_and_coordinates(self):
            q = DEFAULT_IMMUNOGEN
            ds,ref,hist,hits = self.compare([Protein("embedded","GG"+q+"VV")],q,5,15,19)
            expected = [(0,i+2,i,k,k,sum(int(BLOSUM62[AA.index(a),AA.index(a)]) for a in q[i:i+k]),k)
                        for k in range(5,16) for i in range(len(q)-k+1)]
            self.assertEqual(len(expected),220)
            self.assertTrue(set(expected).issubset(ref))
            complete,_ = select_top(ds,q,5,15,scan_histograms(ds,q,5,15),len(ref))
            annotated = annotated_hits(ds,q,complete,hist,np.empty((0,11,3),dtype=np.int16),5,15)
            by_key = {(a["target_start"],a["immunogen_start"],a["window_length"]):a for a in annotated}
            for r,t,i,k,ident,raw,lcim in expected:
                row = by_key[t+1,i+1,k]
                self.assertEqual((row["target_end"],row["immunogen_end"]),(t+k,i+k))
                self.assertEqual((row["identity_count"],row["lcim"]),(k,k))
                self.assertEqual(row["motif_coordinates"],f"{i+1}-{i+k}:{t+1}-{t+k}")
                self.assertIsNone(row["p_identity"])

        def test_known_scores_and_motifs(self):
            q = "YLWARLDRKP"
            proteins = [Protein("clustered","YLWARLDAAA"),Protein("dispersed","YLQARQDRQP"),
                        Protein("conservative","YIWARLDRKP"),Protein("terminal","XX"+q)]
            ds,ref,hist,hits = self.compare(proteins,q,10,10,100)
            scores = {r[0]:r[4:] for r in ref}
            self.assertEqual(scores[0][0::2],(7,7))
            self.assertEqual(scores[1][0::2],(7,2))
            self.assertEqual(scores[2][0::2],(9,8))
            self.assertEqual(scores[3][0::2],(10,10))
            self.assertEqual(scores[2][1],sum(int(BLOSUM62[AA.index(a),AA.index(a)]) for a in q)-2)
            annotated = annotated_hits(ds,q,hits,hist,np.empty((0,1,3)),10,10)
            row = next(h for h in annotated if h["protein_record"]==2)
            self.assertEqual(row["longest_exact_motif"],"YL;AR;DR")
            self.assertEqual(row["motif_coordinates"],"1-2:1-2;4-5:4-5;7-8:7-8")

        def test_boundaries_ambiguities_duplicates_ties(self):
            proteins = [Protein("same first","AAAAA"),Protein("same second","AAAAA"),
                        Protein("broken","AAAAAXAAAAA"),Protein("too_short","AAAA"),
                        Protein("noncanonical","XXXXXX"),Protein("internal stop","AAAAA*AAAAA")]
            ds,ref,hist,hits = self.compare(proteins,"AAAAAAAA",5,8,1,1,2)
            self.assertEqual(ds.valid_target_windows.tolist(),[6,0,0,0])
            self.assertEqual(len(ref),24)
            self.assertTrue(all(row[0]==0 and row[1]==0 and row[2]==0 for row in hits))
            self.assertEqual(ds.noncanonical,8)
            self.compare([Protein("a","WW"),Protein("b","XX")],"AAAAAA",5,6)
            self.compare([Protein("negative","DDDDD")],"WWWWW",5,5)

        def test_randomized_exactness(self):
            rng = np.random.default_rng(481)
            for rep in range(10):
                q = "".join(rng.choice(list(AA),size=9))
                proteins = [Protein(str(i),"".join(rng.choice(list(AA+"X"),size=int(rng.integers(1,25)))))
                            for i in range(8)]
                self.compare(proteins,q,1+rep%4,5+rep%5,5,1+rep%6,2+rep%9)

        def test_null_and_empirical_statistics(self):
            q = "AAKRYLDQ"
            shuffled = permutations(q,12,42)
            self.assertEqual(shuffled,permutations(q,12,42))
            self.assertNotEqual(shuffled,permutations(q,12,43))
            self.assertTrue(all(collections.Counter(s)==collections.Counter(q) for s in shuffled))
            proteins = [Protein("a","AKRLYAAAA"),Protein("b","KXYLDQKRYLDQ")]
            ds,_,_,_ = self.compare(proteins,q,3,7)
            for s in shuffled:
                ref = np.full((5,3),MISSING,dtype=np.int16)
                for row in brute_force(proteins,s,3,7):
                    ref[row[3]-3] = np.maximum(ref[row[3]-3],row[4:])
                np.testing.assert_array_equal(scan_maxima(ds,s,3,7),ref)
            vals=np.array([1,2,2,3])
            self.assertEqual(p_emp(vals,2),.8)
            self.assertEqual(p_emp(vals,4),.2)
            self.assertEqual(p_emp(vals,1),1.)
            self.assertIsNone(p_emp(np.array([]),1))
            self.assertEqual(holm([.03,.01,.04,None]),[.06,.03,.06,None])

        def test_fasta_parser(self):
            with tempfile.TemporaryDirectory() as d:
                p=Path(d)/"fixture.faa.gz"
                with gzip.open(p,"wt",encoding="utf-8") as f:
                    f.write(">dup first héader\naAa\nAA*\n\n>dup second\nAA XAA\n>short\nA\n")
                proteins,stops=read_fasta(p)
                self.assertEqual(stops,1)
                self.assertEqual([x.sequence for x in proteins],["AAAAA","AAXAA","A"])
                self.assertEqual([x.accession for x in proteins],["dup","dup","short"])
                self.assertEqual(proteins[0].header,"dup first héader")
                self.compare(proteins,"AAAAA",5,5)
                bad=Path(d)/"bad.faa"
                for data in ["AAA\n",">\nAAA\n",">a\nA-A\n",">a\n>b\nA\n",">a\nA1A\n"]:
                    bad.write_text(data)
                    with self.assertRaises(ValueError):
                        read_fasta(bad)

        def test_parallel_determinism(self):
            initial=nb.get_num_threads()
            q="AWARNKQH"
            proteins=[Protein(str(i),"AAAWARNKQHAAA"+("X" if i%2 else "C")) for i in range(12)]
            ds=prepare(proteins,3,8,2,4)
            result=[]
            try:
                for threads in sorted({1,min(4,initial)}):
                    nb.set_num_threads(threads)
                    bh=scan_histograms(ds,q,3,8)
                    candidates,details=select_top(ds,q,3,8,bh,9)
                    maxima=scan_maxima(ds,q[::-1],3,8)
                    result.append((bh,candidates,details,maxima))
            finally:
                nb.set_num_threads(initial)
            if len(result)>1:
                np.testing.assert_array_equal(result[0][0],result[1][0])
                self.assertEqual(result[0][1:3],result[1][1:3])
                np.testing.assert_array_equal(result[0][3],result[1][3])

        def test_annotation_ranks_and_p(self):
            q="AAAAAK"
            proteins=[Protein("one","AAAAAK"),Protein("two","AAAARK")]
            ds,ref,hist,hits=self.compare(proteins,q,5,6,100)
            null=np.stack([scan_maxima(ds,s,5,6) for s in permutations(q,3,42)])
            rows=annotated_hits(ds,q,hits,hist,null,5,6)
            for h in rows:
                for m,field in enumerate(("identity_count","blosum62_raw","lcim")):
                    score=h[field]
                    rank=1+sum(x[3]==h["window_length"] and x[4+m]>score for x in ref)
                    p=(1+sum(int(x)>=score for x in null[:,h["window_length"]-5,m]))/4
                    self.assertEqual(h["rank_"+METRICS[m]],rank)
                    self.assertEqual(h["p_"+METRICS[m]],p)
                    self.assertEqual(h["p_"+METRICS[m]+"_family_bound"],min(1.,p*6))
            self.assertEqual(len(protein_summary(rows)[1]),2)

    suite = unittest.defaultTestLoader.loadTestsFromTestCase(Validation)
    report = unittest.TextTestRunner(verbosity=2).run(suite)
    if not report.wasSuccessful():
        raise SystemExit(1)
    print(f"PASS: {report.testsRun} validation tests | exact exhaustive equivalence, top-K and null maxima")

if __name__ == "__main__":
    sys.exit(main())
