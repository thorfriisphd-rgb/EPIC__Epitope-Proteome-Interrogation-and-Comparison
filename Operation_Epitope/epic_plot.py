#!/usr/bin/env python3
"""Plot audited EPIC v0.2.0 registers as a comparative, vector SVG fingerprint."""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import shutil
import sys
import tempfile
import textwrap
from xml.sax.saxutils import escape

VERSION = "0.2.0"
PANEL_FIELDS = ("run_dir", "protein_record", "protein_id", "register_offset", "label")
TABLES = ("register_summary.tsv", "register_residues.tsv")
COLORS = {"|": "#177d69", "+": "#4379a9", ".": "#e5e7eb", "?": "#f7e4b7", "-": "#ffffff"}
INK = "#18252d"
MUTED = "#53636b"


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def rows(data):
    reader = csv.DictReader(io.StringIO(data.decode("utf-8"), newline=""), delimiter="\t")
    if reader.fieldnames is None or len(set(reader.fieldnames)) != len(reader.fieldnames):
        raise ValueError("Missing or duplicate TSV headers")
    for row in reader:
        if None in row or any(v is None for v in row.values()):
            raise ValueError("Malformed TSV row")
        yield row


def load_run(directory, requested):
    """Select only requested records while validating original bytes and metadata."""
    mp = directory / "register_metadata.json"
    metadata_bytes = mp.read_bytes()
    meta = json.loads(metadata_bytes)
    if (meta["register_version"] != VERSION
            or meta["coordinate_system"] != "1-based inclusive; protein_record is FASTA order"):
        raise ValueError(f"Unsupported register format: {directory}")
    if set(meta["scientific_output_sha256"]) != set(TABLES):
        raise ValueError(f"Unexpected scientific output inventory: {directory}")
    query = meta["immunogen"]
    if not query or any(a not in "ARNDCQEGHILKMFPSTWYV" for a in query):
        raise ValueError("Invalid immunogen")
    selected = {}
    residues = {key: [] for key in requested}
    observed = {}
    for filename in TABLES:
        data = (directory / filename).read_bytes()
        digest = sha256(data)
        if digest != meta["scientific_output_sha256"][filename]:
            raise ValueError(f"Checksum mismatch: {directory / filename}")
        count = 0
        for row in rows(data):
            count += 1
            key = (int(row["protein_record"]), int(row["register_offset"]))
            if key not in requested:
                continue
            if filename == TABLES[0]:
                if key in selected:
                    raise ValueError(f"Duplicate register: {key}")
                selected[key] = row
            else:
                residues[key].append(row)
        observed[filename] = count
    if (observed[TABLES[0]] != meta["register_count"]
            or observed[TABLES[1]] != meta["residue_rows"]
            or meta["residue_rows"] != meta["register_count"]*len(query)):
        raise ValueError("Register or residue row counts differ from metadata")
    if selected.keys() != requested:
        raise ValueError(f"Requested registers not found: {requested - selected.keys()}")
    for key, summary in selected.items():
        residues[key].sort(key=lambda r: int(r["immunogen_position"]))
        validate_register(query, summary, residues[key])
    return query, selected, residues, {
        "register_metadata_sha256": sha256(metadata_bytes),
        "register_script_sha256": meta["register_script_sha256"],
        "source_matrix_sha256": meta["matrix_sha256"],
        "source_window_lengths": meta["source_window_lengths"],
        "source_top_per_length_per_metric": meta["source_top_per_length_per_metric"],
        "scientific_output_sha256": meta["scientific_output_sha256"],
        "dataset_label": meta["dataset_label"],
    }


def validate_register(query, s, rr):
    L = len(query)
    if s["immunogen_sequence"] != query or int(s["immunogen_length"]) != L:
        raise ValueError("Summary immunogen does not match metadata")
    if [int(r["immunogen_position"]) for r in rr] != list(range(1, L+1)):
        raise ValueError("Missing or duplicate residue positions")
    total = int(s["retained_windows"])
    if total < 1:
        raise ValueError("A selected register must have retained windows")
    target, pattern, mask, scores, identities, available, exact_run, lcim = [], [], [], [], [], 0, 0, 0
    for i, r in enumerate(rr, 1):
        if any(r[k] != s[k] for k in ("protein_record", "register_offset", "protein_id")):
            raise ValueError("Residue key differs from register summary")
        if r["immunogen_aa"] != query[i-1]:
            raise ValueError("Residue immunogen sequence mismatch")
        support, covered = int(r["window_support"]), int(r["covered"])
        if not 0 <= support <= total or covered != int(support > 0):
            raise ValueError("Invalid residue coverage or support count")
        for k in ("identity", "blosum62", "lcim"):
            if not 0 <= int(r[k+"_retention_support"]) <= support:
                raise ValueError("Invalid retention-channel support count")
        status = r["status"]
        t = i + int(s["register_offset"])
        exists = 1 <= t <= int(s["protein_length"])
        if exists != (status != "out_of_bounds"):
            raise ValueError("Residue availability conflicts with register coordinates")
        if r["target_position"] != (str(t) if exists else "NA"):
            raise ValueError("Incorrect target coordinate")
        aa = r["target_aa"] if exists else "-"
        available += exists
        if status == "canonical":
            if aa not in "ARNDCQEGHILKMFPSTWYV":
                raise ValueError("Noncanonical residue marked scorable")
            score = int(r["blosum62"])
            exact = int(aa == query[i-1])
            if not -4 <= score <= 11 or int(r["exact_match"]) != exact or int(r["positive"]) != int(score > 0):
                raise ValueError("Invalid scorable residue")
            symbol = "|" if exact else "+" if score > 0 else "."
            scores.append(score)
            identities.append(exact)
            exact_run = exact_run+1 if exact else 0
            lcim = max(lcim, exact_run)
        elif status in ("noncanonical", "out_of_bounds"):
            if (support or any(r[k] != "NA" for k in ("exact_match", "blosum62", "positive"))
                    or (status == "noncanonical" and (len(aa) != 1 or aa in "ARNDCQEGHILKMFPSTWYV"))
                    or (status == "out_of_bounds" and r["target_aa"] != "NA")):
                raise ValueError("Unscorable position contains invalid residue or score")
            symbol = "?" if exists else "-"
            exact_run = 0
        else:
            raise ValueError(f"Unknown residue status: {status}")
        if r["pattern"] != symbol:
            raise ValueError("Residue match pattern mismatch")
        target.append(aa)
        pattern.append(symbol)
        mask.append(str(covered))
    if ("".join(target) != s["register_target_sequence"]
            or "".join(pattern) != s["register_pattern"]
            or "".join(mask) != s["coverage_mask"]):
        raise ValueError("Register sequence or coverage does not match residue table")
    for name, value in (
        ("available_positions", available), ("scorable_positions", len(scores)),
        ("covered_positions", mask.count("1")), ("full_identity_count", sum(identities)),
        ("full_blosum62_sum", sum(scores)), ("full_lcim", lcim),
    ):
        if int(s[name]) != value:
            raise ValueError(f"Summary/residue disagreement: {name}")


def load_panel(path):
    panel_bytes = path.read_bytes()
    panel = list(rows(panel_bytes))
    if not panel:
        raise ValueError("Panel is empty")
    if tuple(panel[0]) != PANEL_FIELDS:
        raise ValueError("Unexpected panel TSV schema")
    groups, selection = {}, []
    for r in panel:
        directory = (path.parent / r["run_dir"]).resolve(strict=True)
        key = int(r["protein_record"]), int(r["register_offset"])
        if key[0] < 1 or not r["label"].strip() or not r["protein_id"].strip():
            raise ValueError("Missing panel label/ID or invalid protein_record")
        if len(r["label"]) > 90 or len(r["protein_id"]) > 120:
            raise ValueError("Panel label or protein ID too long for figure layout")
        if key in groups.setdefault(directory, set()):
            raise ValueError("Duplicate panel register")
        groups[directory].add(key)
        selection.append((directory, key, r))
    loaded = {d: load_run(d, keys) for d, keys in groups.items()}
    queries = {v[0] for v in loaded.values()}
    if len(queries) != 1:
        raise ValueError("All panel entries must have identical immunogens")
    settings = {(v[3]["source_matrix_sha256"], tuple(v[3]["source_window_lengths"]),
                 v[3]["source_top_per_length_per_metric"]) for v in loaded.values()}
    if len(settings) != 1:
        raise ValueError("Panel runs must share matrix, window lengths and retention K")
    entries = []
    for d, key, r in selection:
        q, ss, rr, provenance = loaded[d]
        s = ss[key]
        if s["protein_id"] != r["protein_id"]:
            raise ValueError("Panel protein ID does not match requested FASTA record")
        entries.append({"selection": r, "summary": s, "residues": rr[key], "source": provenance})
    return queries.pop(), entries, sha256(panel_bytes)


def svg_text(x, y, value, size=12, fill=INK, weight=400, anchor="start", family="sans-serif"):
    return (f'<text x="{x}" y="{y}" font-size="{size}" fill="{fill}" '
            f'font-weight="{weight}" text-anchor="{anchor}" font-family="{family}">{escape(str(value))}</text>')


def rect(x, y, w, h, fill, stroke="none", radius=2):
    return f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{radius}" fill="{fill}" stroke="{stroke}"/>'


def score_color(x):
    if x is None:
        return "#f4f1ea"
    # Signed scores use fixed, symmetric-intensity endpoints (absolute value / 11).
    base = (23, 125, 105) if x > 0 else (174, 66, 48)
    t = min(abs(x)/11, 1) * .72
    return "#"+"".join(f"{round(250*(1-t)+c*t):02x}" for c in base)


def plot_svg(query, entries):
    """Each track shares a position axis; the support track shares one y scale."""
    L = len(query)
    left, cell, right = 300, 28, 22
    width = max(820, left+cell*L+right)
    row_h = max(175, max(
        max(66, 24+15*len(textwrap.wrap(e["selection"]["label"],width=32))
            +12*len(textwrap.wrap(e["summary"]["protein_id"],width=39)))+60
        for e in entries))
    top = 171
    height = top+len(entries)*row_h+67
    peak = max(int(r["window_support"]) for e in entries for r in e["residues"])
    if peak < 1:
        raise ValueError("Panel has no supported positions")
    # Common support scale; round up for an interpretable axis.
    step = max(1, 10**max(0, int(math.log10(peak))-1))
    scale = math.ceil(peak/step)*step
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">',
           '<title id="title">EPIC comparative register fingerprints</title>',
           '<desc id="desc">Target residues, signed BLOSUM62 scores, measured window support and coverage at each immunogen position.</desc>',
           rect(0,0,width,height,"#ffffff",radius=0),
           svg_text(20,31,"EPIC register fingerprints",24,weight=700),
           svg_text(20,52,"Aligned to a common immunogen • measured retained-window support",12,fill=MUTED)]
    for j,(symbol,label) in enumerate((("|","Identity"),("+","Positive substitution"),(".","Other substitution"),("?","Noncanonical"),("-","Out of bounds"))):
        x = 20 + [0,120,300,470,600][j]
        out += [rect(x,66,16,16,COLORS[symbol],"#b7c2c6"),
                svg_text(x+22,79,label,11)]
    out += [svg_text(20,105,"BLOSUM62: signed score per residue (NA = unscorable)",11,fill=MUTED),
            svg_text(20,122,f"Support: distinct retained windows per residue; shared scale 0–{scale}",11,fill=MUTED),
            svg_text(20,151,"Immunogen",14,weight=700)]
    for i, aa in enumerate(query):
        x = left+i*cell
        out += [svg_text(x+cell/2,132,i+1,10,fill=MUTED,anchor="middle"),
                rect(x+1,137,cell-2,24,"#324550"),
                svg_text(x+cell/2,154,aa,13,fill="#ffffff",weight=700,anchor="middle",family="monospace")]
    for j,entry in enumerate(entries):
        s, rr, selection = entry["summary"],entry["residues"],entry["selection"]
        y = top+j*row_h
        out += [rect(13,y,width-26,row_h-7,"#f6f8f9",radius=4)]
        label_lines=textwrap.wrap(selection["label"],width=32)
        for k,line in enumerate(label_lines):
            out.append(svg_text(24,y+19+k*15,line,14,weight=700))
        id_lines=textwrap.wrap(s["protein_id"],width=39)
        start_y=y+20+len(label_lines)*15
        for k,line in enumerate(id_lines):
            out.append(svg_text(24,start_y+k*12,line,10,fill=MUTED,family="monospace"))
        info_y=max(y+66,start_y+len(id_lines)*12+4)
        out += [svg_text(24,info_y,f"Record {s['protein_record']} · offset {int(s['register_offset']):+d}",11,fill=MUTED),
                svg_text(24,info_y+15,f"Identity {s['full_identity_count']}/{s['scorable_positions']} · LCIM {s['full_lcim']}",12),
                svg_text(24,info_y+30,f"BLOSUM62 {int(s['full_blosum62_sum']):+d} · {s['retained_windows']} windows",12),
                svg_text(24,info_y+45,f"Coverage {s['covered_positions']}/{L} · coherence {100*float(s['window_support_fraction']):.0f}%",11,fill=MUTED)]
        # Track labels directly above each group of aligned columns.
        for dy, lab in ((12,"Target residue"),(50,"BLOSUM62"),(88,"Retained-window support"),(150,"Coverage")):
            out.append(svg_text(left,y+dy,lab,10,fill=MUTED))
        base = y+140
        out.append(f'<line x1="{left}" y1="{base}" x2="{left+L*cell}" y2="{base}" stroke="#b7c2c6" stroke-width="1"/>')
        for i,r in enumerate(rr):
            x=left+i*cell
            symbol=r["pattern"]
            aa=r["target_aa"] if r["status"]!="out_of_bounds" else "-"
            out += [rect(x+1,y+16,cell-2,21,COLORS[symbol],"#aebbc0" if symbol=="-" else "none"),
                    svg_text(x+cell/2,y+31,aa,13,fill="#ffffff" if symbol in ("|","+") else INK,weight=700,anchor="middle",family="monospace")]
            score=int(r["blosum62"]) if r["blosum62"]!="NA" else None
            out += [rect(x+1,y+54,cell-2,21,score_color(score)),
                    svg_text(x+cell/2,y+69,f"{score:+d}" if score is not None else "NA",10,anchor="middle")]
            support=int(r["window_support"])
            bar_h=34*support/scale
            if support:
                out.append(rect(x+4,base-bar_h,cell-8,bar_h,"#467eab",radius=1))
            out.append(svg_text(x+cell/2,y+98,support,9,fill=MUTED,anchor="middle"))
            out.append(rect(x+1,y+154,cell-2,9,"#177d69" if r["covered"]=="1" else "#ffffff","#aebbc0",radius=1))
    foot=top+len(entries)*row_h
    out += [svg_text(20,foot+19,"Coverage: green = one or more retained windows; white = uncovered.",11,fill=MUTED),
            svg_text(20,foot+37,"Descriptive sequence evidence only. Top-K retention is not exhaustive register selection; no register-level significance test.",11,fill=MUTED),
            "</svg>"]
    return "\n".join(out)+"\n",scale


def run(panel, outdir):
    panel = Path(panel).expanduser().resolve(strict=True)
    out = Path(outdir).expanduser().absolute()
    if out.exists() or out.is_symlink():
        raise ValueError(f"Output directory already exists: {out}")
    query, entries, panel_sha = load_panel(panel)
    svg, scale = plot_svg(query, entries)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(prefix=f".{out.name}.",dir=out.parent))
    try:
        (tmp/"register_plot.svg").write_text(svg,encoding="utf-8")
        cols = ("label","run_dir","protein_record","protein_id","register_offset","scorable_positions",
                "covered_positions","retained_windows","window_support_fraction","full_identity_count",
                "full_blosum62_sum","full_lcim","immunogen_sequence","register_target_sequence",
                "register_pattern","coverage_mask")
        with (tmp/"panel_summary.tsv").open("w",encoding="utf-8",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=cols,delimiter="\t",lineterminator="\n")
            writer.writeheader()
            for e in entries:
                combined={**e["summary"],**e["selection"]}
                writer.writerow({k:combined[k] for k in cols})
        meta = {"plot_version":VERSION,"plot_script_sha256":sha256(Path(__file__).read_bytes()),
                "panel_sha256":panel_sha,"immunogen":query,"common_window_support_scale_max":scale,
                "selection_scope":"User-supplied register panel; descriptive comparison only",
                "entries":[{"selection":e["selection"],"source":e["source"]} for e in entries],
                "scientific_output_sha256":{p.name:sha256(p.read_bytes()) for p in sorted(tmp.iterdir())}}
        (tmp/"plot_metadata.json").write_text(json.dumps(meta,indent=2)+"\n",encoding="utf-8")
        if out.exists() or out.is_symlink():
            raise ValueError(f"Output directory appeared during processing: {out}")
        tmp.rename(out)
    finally:
        if tmp.exists():
            shutil.rmtree(tmp)
    return len(entries)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panel",required=True,type=Path)
    p.add_argument("--outdir",required=True,type=Path)
    p.add_argument("--version",action="version",version=VERSION)
    a=p.parse_args(argv)
    try:
        n=run(a.panel,a.outdir)
    except (OSError,ValueError,KeyError,TypeError) as exc:
        p.exit(1,f"ERROR: {exc}\n")
    print(f"PASS: plotted {n} audited registers; saved {a.outdir}")
    return 0


if __name__=="__main__":
    sys.exit(main())
