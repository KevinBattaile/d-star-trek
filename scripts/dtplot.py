#!/usr/bin/env python3
"""
dtplot.py — Modern jdtplot-style visualizer for d*TREK log files.

Parses and plots:
  - dtintegrate logs (crystal & detector/source refinement vs Seq, stage timing)
  - dtscaleaverage logs (Scale/B-factor vs Batch, Rmerge/Rmeas/Rpim vs Batch,
    Completeness vs Resolution, Rmerge & Merging R-factors vs Resolution,
    Rmerge vs I/sigma)
  - dtfind logs (2D spot counts vs rotation angle / image)
  - dtstream / --stream-zmq JSONL, TSV, or CSV outputs (spots, resolution,
    I/sigma, rank score vs frame/omega)

Outputs:
  - Interactive Matplotlib GUI window (--show)
  - High-DPI PNG and multi-page vector PDF export (--png, --pdf)
  - Self-contained offline interactive HTML/JS report (--html) — zero external deps
  - Structured JSON export (--json)

Examples:
  python3 scripts/dtplot.py dtintegrate.log dtscaleaverage.log --html report.html
  python3 scripts/dtplot.py dtscaleaverage.log --show --pdf scaling.pdf --png plots/
  python3 scripts/dtplot.py dtstream.jsonl --html live_spots.html
"""

from __future__ import annotations

import argparse
import csv
import html
import json
import math
import os
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple


# ---------------------------------------------------------------------------
# Numeric & parsing helpers
# ---------------------------------------------------------------------------

def _to_float(tok: str) -> Optional[float]:
    tok = tok.strip()
    if not tok or tok in ("---", "--", "N/A", "nan", "NaN", "inf", "-inf"):
        return None
    try:
        val = float(tok)
        return val if math.isfinite(val) else None
    except ValueError:
        return None


def _to_int(tok: str) -> Optional[int]:
    tok = tok.strip()
    if not tok or tok in ("---", "--"):
        return None
    try:
        return int(tok)
    except ValueError:
        return None


def _batch_sort_key(batch_label: str, fallback_idx: int) -> float:
    """Extract numeric batch index when available (e.g. '0042' or 'S0042'), else fallback_idx."""
    m = re.search(r"(-?\d+)$", batch_label.strip())
    if m:
        return float(int(m.group(1)))
    return float(fallback_idx + 1)


def _is_dashed_line(line: str) -> bool:
    s = line.strip()
    return len(s) >= 20 and set(s) <= {"-", "="}


# ---------------------------------------------------------------------------
# Log parsers
# ---------------------------------------------------------------------------

def parse_dtintegrate_text(text: str, source_name: str) -> Dict[str, Any]:
    """Parse dtintegrate crystal refinement, detector/source refinement, stage timing, or --diag-tsv."""
    lines = text.splitlines()
    crystal_rows: List[Dict[str, Any]] = []
    detector_rows: List[Dict[str, Any]] = []
    combined_crystal_rows: List[Dict[str, Any]] = []
    combined_detector_rows: List[Dict[str, Any]] = []
    stage_timing: Dict[str, float] = {}
    agg_timing: Dict[str, float] = {}

    # Support direct parsing of `dtintegrate --diag-tsv` files
    if lines and lines[0].startswith("Seq\tSeqMid\tChunk\ta\tb\tc\t"):
        reader = csv.DictReader(lines, delimiter="\t")
        for r in reader:
            seq = _to_int(r.get("Seq", ""))
            if seq is None:
                continue
            crystal_rows.append({
                "Seq": seq,
                "a": _to_float(r.get("a", "")),
                "b": _to_float(r.get("b", "")),
                "c": _to_float(r.get("c", "")),
                "alp": _to_float(r.get("alp", "")),
                "bet": _to_float(r.get("bet", "")),
                "gam": _to_float(r.get("gam", "")),
                "Rot1": _to_float(r.get("Rot1", "")),
                "Rot2": _to_float(r.get("Rot2", "")),
                "Rot3": _to_float(r.get("Rot3", "")),
                "Mos": _to_float(r.get("Mos", "")),
                "MosMod": _to_float(r.get("MosMod", "")),
            })
            detector_rows.append({
                "Seq": seq,
                "TransX": _to_float(r.get("TransX", "")),
                "TransY": _to_float(r.get("TransY", "")),
                "Dist": _to_float(r.get("Dist", "")),
                "RotZ": _to_float(r.get("RotZ", "")),
                "RotX": _to_float(r.get("RotX", "")),
                "RotY": _to_float(r.get("RotY", "")),
                "SrcRot1": _to_float(r.get("SrcRot1", "")),
                "SrcRot2": _to_float(r.get("SrcRot2", "")),
                "rmsMM": _to_float(r.get("rmsMM", "")),
                "rmsDeg": _to_float(r.get("rmsDeg", "")),
            })
        out: Dict[str, Any] = {}
        if crystal_rows:
            out["integrate_crystal"] = {"source": source_name, "rows": crystal_rows}
        if detector_rows:
            out["integrate_detector"] = {"source": source_name, "rows": detector_rows}
        return out

    i = 0
    n = len(lines)
    while i < n:
        line = lines[i]

        # Crystal refinement summary table (prefer halo-filtered combined table when present)
        if "Summary of crystal refinement results during integration" in line:
            is_combined = "halo-filtered, combined" in line
            target = combined_crystal_rows if is_combined else crystal_rows
            i += 1
            dashes_seen = 0
            while i < n and dashes_seen < 2:
                if _is_dashed_line(lines[i]):
                    dashes_seen += 1
                i += 1
            while i < n:
                s = lines[i].strip()
                if not s or _is_dashed_line(s) or s.startswith("Avg:"):
                    break
                parts = s.split()
                if len(parts) >= 12:
                    seq = _to_int(parts[0])
                    vals = [_to_float(p) for p in parts[1:12]]
                    if seq is not None and all(v is not None for v in vals):
                        target.append({
                            "Seq": seq,
                            "a": vals[0], "b": vals[1], "c": vals[2],
                            "alp": vals[3], "bet": vals[4], "gam": vals[5],
                            "Rot1": vals[6], "Rot2": vals[7], "Rot3": vals[8],
                            "Mos": vals[9], "MosMod": vals[10],
                        })
                i += 1
            continue

        # Detector & source refinement summary table
        if "Summary of detector and source refinement results during integration" in line:
            is_combined = "halo-filtered, combined" in line
            target = combined_detector_rows if is_combined else detector_rows
            i += 1
            dashes_seen = 0
            while i < n and dashes_seen < 2:
                if _is_dashed_line(lines[i]):
                    dashes_seen += 1
                i += 1
            while i < n:
                s = lines[i].strip()
                if not s or _is_dashed_line(s) or s.startswith("Avg:"):
                    break
                parts = s.split()
                if len(parts) >= 11:
                    seq = _to_int(parts[0])
                    vals = [_to_float(p) for p in parts[1:11]]
                    if seq is not None and all(v is not None for v in vals):
                        target.append({
                            "Seq": seq,
                            "TransX": vals[0], "TransY": vals[1], "Dist": vals[2],
                            "RotZ": vals[3], "RotX": vals[4], "RotY": vals[5],
                            "SrcRot1": vals[6], "SrcRot2": vals[7],
                            "rmsMM": vals[8], "rmsDeg": vals[9],
                        })
                i += 1
            continue

        # Aggregated or single-worker stage timing summary
        if "Aggregated stage timing across" in line or "Stage timing summary" in line:
            t_target = agg_timing if "Aggregated stage timing" in line else stage_timing
            i += 1
            while i < n:
                m = re.match(r"^\s*([A-Za-z0-9 /&_-]+?)\s*:\s*([0-9.]+)\s*s", lines[i])
                if m:
                    label = m.group(1).strip()
                    sec = _to_float(m.group(2))
                    if sec is not None:
                        t_target[label] = sec
                elif "Total frame reads" in lines[i] or "Total refine batches" in lines[i]:
                    pass
                else:
                    break
                i += 1
            continue

        i += 1

    final_crystal = combined_crystal_rows if combined_crystal_rows else crystal_rows
    final_detector = combined_detector_rows if combined_detector_rows else detector_rows
    final_timing = agg_timing if agg_timing else stage_timing

    out = {}
    if final_crystal:
        out["integrate_crystal"] = {"source": source_name, "rows": final_crystal}
    if final_detector:
        out["integrate_detector"] = {"source": source_name, "rows": final_detector}
    if final_timing:
        out["integrate_timing"] = {"source": source_name, "stages": final_timing}
    return out


def _parse_reso_range_prefix(line: str) -> Optional[Tuple[float, float, List[str]]]:
    """Parse d*TREK resolution range prefix like ' 32.10 - 5.12  ...' -> (r_low, r_high, rest_tokens)."""
    m = re.match(r"^\s*([0-9.]+)\s*-\s*([0-9.]+)\s+(.*)$", line)
    if not m:
        return None
    r_low = _to_float(m.group(1))
    r_high = _to_float(m.group(2))
    if r_low is None or r_high is None:
        return None
    return r_low, r_high, m.group(3).split()


def parse_dtscaleaverage_text(text: str, source_name: str) -> Dict[str, Any]:
    """Parse dtscaleaverage batch, resolution, completeness, and I/sigma tables."""
    lines = text.splitlines()
    n = len(lines)
    out: Dict[str, Any] = {}

    i = 0
    while i < n:
        s = lines[i].strip()

        # 1. Scale & B-factor vs Batch ("Reflections in input file")
        if s == "Reflections in input file":
            i += 1
            dashes = 0
            while i < n and dashes < 2:
                if _is_dashed_line(lines[i]):
                    dashes += 1
                i += 1
            rows = []
            while i < n:
                row_s = lines[i].strip()
                if not row_s or _is_dashed_line(row_s) or row_s.startswith("All batches"):
                    break
                parts = row_s.split()
                if len(parts) >= 8:
                    rows.append({
                        "Batch": parts[0],
                        "BatchNum": _batch_sort_key(parts[0], len(rows)),
                        "Scale": _to_float(parts[1]),
                        "Bfactor": _to_float(parts[2]),
                        "NumRefs": _to_int(parts[3]),
                        "NumExcluded": _to_int(parts[4]),
                        "NumRejs": _to_int(parts[5]),
                        "NumOvlps": _to_int(parts[6]),
                        "NumSingles": _to_int(parts[7]),
                    })
                i += 1
            if rows:
                out["scale_batch_factors"] = {"source": source_name, "rows": rows}
            continue

        # 2. Rmerge / Rmeas / Rpim vs Batch
        if s in ("Rmerge vs Batch", "Rmeas vs Batch", "Rpim vs Batch"):
            metric = s.split()[0]  # Rmerge, Rmeas, Rpim
            key = f"scale_{metric.lower()}_batch"
            i += 1
            dashes = 0
            while i < n and dashes < 2:
                if _is_dashed_line(lines[i]):
                    dashes += 1
                i += 1
            rows = []
            while i < n:
                row_s = lines[i].strip()
                if not row_s or _is_dashed_line(row_s) or row_s.startswith("All batches"):
                    break
                parts = row_s.split()
                if len(parts) >= 10:
                    rows.append({
                        "Batch": parts[0],
                        "BatchNum": _batch_sort_key(parts[0], len(rows)),
                        "AvgCounts": _to_float(parts[1]),
                        "NumObs": _to_int(parts[2]),
                        "NumRejs": _to_int(parts[3]),
                        "NumOvlps": _to_int(parts[4]),
                        "NumSingle": _to_int(parts[5]),
                        "IOverSig": _to_float(parts[6]),
                        "ChiSq": _to_float(parts[7]),
                        "R_batch": _to_float(parts[8]),
                        "R_cumul": _to_float(parts[9]),
                    })
                i += 1
            if rows:
                out[key] = {"source": source_name, "metric": metric, "rows": rows}
            continue

        # 3. Completeness vs Resolution
        if s == "Completeness vs Resolution":
            i += 1
            dashes = 0
            while i < n and dashes < 2:
                if _is_dashed_line(lines[i]):
                    dashes += 1
                i += 1
            rows = []
            while i < n:
                row_s = lines[i].strip()
                if not row_s or _is_dashed_line(row_s):
                    break
                parsed = _parse_reso_range_prefix(lines[i])
                if parsed and len(parsed[2]) >= 9:
                    r_low, r_high, tok = parsed
                    rows.append({
                        "ResoLow": r_low,
                        "ResoHigh": r_high,
                        "Label": f"{r_low:.2f}-{r_high:.2f}",
                        "InvD2": 1.0 / (r_high * r_high) if r_high > 0 else 0.0,
                        "CalcUnique": _to_int(tok[0]),
                        "NumObs": _to_int(tok[1]),
                        "NumRejs": _to_int(tok[2]),
                        "NumMults": _to_int(tok[3]),
                        "NumSingle": _to_int(tok[4]),
                        "NumUnique": _to_int(tok[5]),
                        "AvgMult": _to_float(tok[6]),
                        "CompShell": _to_float(tok[7]),
                        "CompCumul": _to_float(tok[8]),
                    })
                i += 1
            if rows:
                out["scale_completeness_reso"] = {"source": source_name, "rows": rows}
            continue

        # 4. Rmerge vs Resolution
        if s == "Rmerge vs Resolution":
            i += 1
            dashes = 0
            while i < n and dashes < 2:
                if _is_dashed_line(lines[i]):
                    dashes += 1
                i += 1
            rows = []
            while i < n:
                row_s = lines[i].strip()
                if not row_s or _is_dashed_line(row_s):
                    break
                parsed = _parse_reso_range_prefix(lines[i])
                if parsed and len(parsed[2]) >= 9:
                    r_low, r_high, tok = parsed
                    rows.append({
                        "ResoLow": r_low,
                        "ResoHigh": r_high,
                        "Label": f"{r_low:.2f}-{r_high:.2f}",
                        "InvD2": 1.0 / (r_high * r_high) if r_high > 0 else 0.0,
                        "AvgCounts": _to_float(tok[0]),
                        "NumRejs": _to_int(tok[1]),
                        "NumMults": _to_int(tok[2]),
                        "ISigUnavg": _to_float(tok[3]),
                        "ISigAvg": _to_float(tok[4]),
                        "ChiSq": _to_float(tok[5]),
                        "ModelEadd": _to_float(tok[6]),
                        "RmergeShell": _to_float(tok[7]),
                        "RmergeCumul": _to_float(tok[8]),
                    })
                i += 1
            if rows:
                out["scale_rmerge_reso"] = {"source": source_name, "rows": rows}
            continue

        # 5. Merging R factors vs Resolution (3R table)
        if s == "Merging R factors vs Resolution":
            i += 1
            dashes = 0
            while i < n and dashes < 2:
                if _is_dashed_line(lines[i]):
                    dashes += 1
                i += 1
            rows = []
            while i < n:
                row_s = lines[i].strip()
                if not row_s or _is_dashed_line(row_s):
                    break
                parsed = _parse_reso_range_prefix(lines[i])
                if parsed and len(parsed[2]) >= 10:
                    r_low, r_high, tok = parsed
                    rows.append({
                        "ResoLow": r_low,
                        "ResoHigh": r_high,
                        "Label": f"{r_low:.2f}-{r_high:.2f}",
                        "InvD2": 1.0 / (r_high * r_high) if r_high > 0 else 0.0,
                        "ISigUnavg": _to_float(tok[0]),
                        "ISigAvg": _to_float(tok[1]),
                        "ChiSqA": _to_float(tok[2]),
                        "RmeasAShell": _to_float(tok[3]),
                        "RmeasACumul": _to_float(tok[4]),
                        "ChiSq": _to_float(tok[5]),
                        "RmergeShell": _to_float(tok[6]),
                        "RmergeCumul": _to_float(tok[7]),
                        "RmeasShell": _to_float(tok[8]),
                        "RmeasCumul": _to_float(tok[9]),
                    })
                i += 1
            if rows:
                out["scale_3r_reso"] = {"source": source_name, "rows": rows}
            continue

        # 6. Rmerge vs Intensity/SigmaI
        if s == "Rmerge vs Intensity/SigmaI":
            i += 1
            dashes = 0
            while i < n and dashes < 2:
                if _is_dashed_line(lines[i]):
                    dashes += 1
                i += 1
            rows = []
            while i < n:
                row_s = lines[i].strip()
                if not row_s or _is_dashed_line(row_s):
                    break
                m = re.match(r"^\s*([<>]?\s*[0-9.]+)\s*-\s*([<>]?\s*[0-9.]+)\s+(.*)$", lines[i])
                if m:
                    lbl = f"{m.group(1).replace(' ', '')}-{m.group(2).replace(' ', '')}"
                    tok = m.group(3).split()
                    if len(tok) >= 9:
                        rows.append({
                            "Bin": lbl,
                            "AvgCounts": _to_float(tok[0]),
                            "NumObs": _to_int(tok[1]),
                            "NumRejs": _to_int(tok[2]),
                            "NumMults": _to_int(tok[3]),
                            "ISigUnavg": _to_float(tok[4]),
                            "ISigAvg": _to_float(tok[5]),
                            "ChiSq": _to_float(tok[6]),
                            "RmergeShell": _to_float(tok[7]),
                            "RmergeCumul": _to_float(tok[8]),
                        })
                i += 1
            if rows:
                out["scale_rmerge_isig"] = {"source": source_name, "rows": rows}
            continue

        i += 1

    return out


def parse_dtfind_text(text: str, source_name: str) -> Dict[str, Any]:
    """Parse dtfind 2D spot-search log lines."""
    rows: List[Dict[str, Any]] = []
    pat = re.compile(
        r"(\d+)\s+preliminary spots found in 2D search with rotation angle\s+([-0-9.]+)\s+degs",
        re.IGNORECASE,
    )
    for line in text.splitlines():
        m = pat.search(line)
        if m:
            rows.append({
                "ImageIdx": len(rows) + 1,
                "RotDeg": float(m.group(2)),
                "Spots": int(m.group(1)),
            })
    if rows:
        return {"find_spots": {"source": source_name, "rows": rows}}
    return {}


def parse_stream_text(text: str, source_name: str) -> Dict[str, Any]:
    """Parse dtstream / --stream-zmq JSONL, TSV, or CSV per-frame metrics."""
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    if not lines:
        return {}

    rows: List[Dict[str, Any]] = []

    # JSON Lines
    if lines[0].startswith("{"):
        for ln in lines:
            if not ln.startswith("{"):
                continue
            try:
                obj = json.loads(ln)
            except json.JSONDecodeError:
                continue
            if "frame" in obj and ("spots" in obj or "rank_score" in obj):
                rows.append({
                    "frame": obj.get("frame"),
                    "omega_start": obj.get("omega_start"),
                    "spots": obj.get("spots"),
                    "strong_spots": obj.get("strong_spots"),
                    "mean_i_over_sig": obj.get("mean_i_over_sig"),
                    "est_reso_A": obj.get("est_reso_A"),
                    "best_reso_A": obj.get("best_reso_A"),
                    "rank_score": obj.get("rank_score"),
                    "decode_ms": obj.get("decode_ms"),
                    "analyze_ms": obj.get("analyze_ms"),
                })
        if rows:
            rows.sort(key=lambda r: (r["frame"] if r["frame"] is not None else 0))
            return {"stream_frames": {"source": source_name, "rows": rows}}
        return {}

    # TSV / CSV
    delim = "\t" if "\t" in lines[0] else ("," if "," in lines[0] else None)
    if delim and "frame" in lines[0] and "spots" in lines[0]:
        reader = csv.DictReader(lines, delimiter=delim)
        for r in reader:
            rows.append({
                "frame": _to_int(r.get("frame", "")),
                "omega_start": _to_float(r.get("omega_start", "")),
                "spots": _to_int(r.get("spots", "")),
                "strong_spots": _to_int(r.get("strong_spots", "")),
                "mean_i_over_sig": _to_float(r.get("mean_i_over_sig", "")),
                "est_reso_A": _to_float(r.get("est_reso_A", "")),
                "best_reso_A": _to_float(r.get("best_reso_A", "")),
                "rank_score": _to_int(r.get("rank_score", "")),
                "decode_ms": _to_float(r.get("decode_ms", "")),
                "analyze_ms": _to_float(r.get("analyze_ms", "")),
            })
        if rows:
            rows.sort(key=lambda r: (r["frame"] if r["frame"] is not None else 0))
            return {"stream_frames": {"source": source_name, "rows": rows}}
    return {}


def parse_file(path: Path) -> Dict[str, Any]:
    """Auto-detect and parse all supported d*TREK tables from a single file."""
    text = path.read_text(encoding="utf-8", errors="replace")
    src = path.name
    merged: Dict[str, Any] = {}
    for parser in (
        parse_stream_text,
        parse_dtintegrate_text,
        parse_dtscaleaverage_text,
        parse_dtfind_text,
    ):
        res = parser(text, src)
        merged.update(res)
    return merged


def collect_inputs(paths: Sequence[str]) -> Dict[str, Any]:
    """Parse one or more files (or directories containing worker.log / *.log files)."""
    all_files: List[Path] = []
    for p_str in paths:
        p = Path(p_str)
        if p.is_dir():
            # Support passing a .dtintegrate_par_* scratch dir directly
            worker_logs = sorted(p.glob("chunk_*/worker.log"))
            if worker_logs:
                all_files.extend(worker_logs)
            else:
                all_files.extend(sorted(p.glob("*.log")))
                all_files.extend(sorted(p.glob("*.jsonl")))
        elif p.is_file():
            all_files.append(p)
        else:
            print(f"WARNING: input path not found: {p}", file=sys.stderr)

    combined: Dict[str, Any] = {}
    for fpath in all_files:
        parsed = parse_file(fpath)
        for key, val in parsed.items():
            if key not in combined:
                combined[key] = val
            elif "rows" in val and "rows" in combined[key]:
                # Merge rows across multiple logs (e.g. parallel chunk worker.logs)
                combined[key]["rows"].extend(val["rows"])
                if combined[key]["source"] != val["source"]:
                    combined[key]["source"] = f"{combined[key]['source']}, {val['source']}"

    # Sort and deduplicate merged dtintegrate tables by Seq
    for key in ("integrate_crystal", "integrate_detector"):
        if key in combined:
            by_seq: Dict[int, Dict[str, Any]] = {}
            for row in combined[key]["rows"]:
                by_seq[row["Seq"]] = row
            combined[key]["rows"] = [by_seq[k] for k in sorted(by_seq.keys())]

    return combined


# ---------------------------------------------------------------------------
# Plot specification builder (shared by Matplotlib and HTML/JS renderers)
# ---------------------------------------------------------------------------

def build_plot_sections(data: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Convert parsed d*TREK tables into declarative dashboard sections & charts."""
    sections: List[Dict[str, Any]] = []

    # ------------------------------------------------------------------
    # Section 1: dtintegrate — Crystal Refinement
    # ------------------------------------------------------------------
    if "integrate_crystal" in data:
        rows = data["integrate_crystal"]["rows"]
        src = data["integrate_crystal"]["source"]
        seqs = [r["Seq"] for r in rows]
        mean_a = sum(r["a"] for r in rows) / len(rows)
        mean_b = sum(r["b"] for r in rows) / len(rows)
        mean_c = sum(r["c"] for r in rows) / len(rows)
        mean_mos = sum(r["Mos"] for r in rows) / len(rows)

        charts = [
            {
                "id": "int_cell_abc",
                "title": "Unit Cell Lengths (a, b, c) vs Image Seq",
                "xlabel": "Image Sequence #",
                "ylabel": "Cell Length (Å)",
                "x": seqs,
                "series": [
                    {"name": "a (Å)", "y": [r["a"] for r in rows], "color": "#2563eb"},
                    {"name": "b (Å)", "y": [r["b"] for r in rows], "color": "#16a34a"},
                    {"name": "c (Å)", "y": [r["c"] for r in rows], "color": "#ea580c"},
                ],
            },
            {
                "id": "int_rot_angles",
                "title": "Crystal Orientation Angles vs Image Seq",
                "xlabel": "Image Sequence #",
                "ylabel": "Orientation Angle (°)",
                "x": seqs,
                "series": [
                    {"name": "Rot1 (°)", "y": [r["Rot1"] for r in rows], "color": "#7c3aed"},
                    {"name": "Rot2 (°)", "y": [r["Rot2"] for r in rows], "color": "#0891b2"},
                    {"name": "Rot3 (°)", "y": [r["Rot3"] for r in rows], "color": "#db2777"},
                ],
            },
            {
                "id": "int_mosaicity",
                "title": "Refined Mosaicity vs Image Seq",
                "xlabel": "Image Sequence #",
                "ylabel": "Mosaicity (°)",
                "x": seqs,
                "series": [
                    {"name": "Mos (°)", "y": [r["Mos"] for r in rows], "color": "#dc2626"},
                    {"name": "MosMod (°)", "y": [r["MosMod"] for r in rows], "color": "#2563eb", "dash": True},
                ],
            },
            {
                "id": "int_cell_angles",
                "title": "Unit Cell Angles (α, β, γ) vs Image Seq",
                "xlabel": "Image Sequence #",
                "ylabel": "Angle (°)",
                "x": seqs,
                "series": [
                    {"name": "alpha (°)", "y": [r["alp"] for r in rows], "color": "#2563eb"},
                    {"name": "beta (°)", "y": [r["bet"] for r in rows], "color": "#16a34a"},
                    {"name": "gamma (°)", "y": [r["gam"] for r in rows], "color": "#ea580c"},
                ],
            },
        ]
        sections.append({
            "id": "integrate_crystal",
            "title": "dtintegrate — Crystal Refinement",
            "subtitle": f"Source: {src} ({len(rows)} refinement batches)",
            "kpis": [
                {"label": "Batches", "value": str(len(rows))},
                {"label": "Mean a / b / c (Å)", "value": f"{mean_a:.2f} / {mean_b:.2f} / {mean_c:.2f}"},
                {"label": "Mean Mosaicity", "value": f"{mean_mos:.2f}°"},
            ],
            "charts": charts,
            "table_columns": ["Seq", "a", "b", "c", "alp", "bet", "gam", "Rot1", "Rot2", "Rot3", "Mos", "MosMod"],
            "table_rows": rows,
        })

    # ------------------------------------------------------------------
    # Section 2: dtintegrate — Detector, Source & Residuals
    # ------------------------------------------------------------------
    if "integrate_detector" in data:
        rows = data["integrate_detector"]["rows"]
        src = data["integrate_detector"]["source"]
        seqs = [r["Seq"] for r in rows]
        mean_dist = sum(r["Dist"] for r in rows) / len(rows)
        mean_rmsmm = sum(r["rmsMM"] for r in rows) / len(rows)
        mean_rmsdeg = sum(r["rmsDeg"] for r in rows) / len(rows)

        charts = [
            {
                "id": "int_rms",
                "title": "Spot Position & Rotation Residuals (rmsMM, rmsDeg)",
                "xlabel": "Image Sequence #",
                "ylabel": "rmsMM (mm)",
                "ylabel2": "rmsDeg (°)",
                "x": seqs,
                "series": [
                    {"name": "rmsMM (mm)", "y": [r["rmsMM"] for r in rows], "color": "#2563eb", "axis": 1},
                    {"name": "rmsDeg (°)", "y": [r["rmsDeg"] for r in rows], "color": "#dc2626", "axis": 2},
                ],
            },
            {
                "id": "int_det_dist",
                "title": "Detector Distance (Dist) vs Image Seq",
                "xlabel": "Image Sequence #",
                "ylabel": "Distance (mm)",
                "x": seqs,
                "series": [
                    {"name": "Dist (mm)", "y": [r["Dist"] for r in rows], "color": "#0891b2"},
                ],
            },
            {
                "id": "int_det_trans",
                "title": "Detector Beam Shift (TransX, TransY) vs Image Seq",
                "xlabel": "Image Sequence #",
                "ylabel": "Shift (mm)",
                "x": seqs,
                "series": [
                    {"name": "TransX (mm)", "y": [r["TransX"] for r in rows], "color": "#16a34a"},
                    {"name": "TransY (mm)", "y": [r["TransY"] for r in rows], "color": "#ea580c"},
                ],
            },
            {
                "id": "int_det_rot",
                "title": "Detector & Source Rotations vs Image Seq",
                "xlabel": "Image Sequence #",
                "ylabel": "Angle (°)",
                "x": seqs,
                "series": [
                    {"name": "RotZ", "y": [r["RotZ"] for r in rows], "color": "#2563eb"},
                    {"name": "RotX", "y": [r["RotX"] for r in rows], "color": "#16a34a"},
                    {"name": "RotY", "y": [r["RotY"] for r in rows], "color": "#ea580c"},
                    {"name": "SrcRot1", "y": [r["SrcRot1"] for r in rows], "color": "#7c3aed", "dash": True},
                    {"name": "SrcRot2", "y": [r["SrcRot2"] for r in rows], "color": "#db2777", "dash": True},
                ],
            },
        ]

        if "integrate_timing" in data:
            stages = data["integrate_timing"]["stages"]
            stage_items = [(k, v) for k, v in stages.items() if "Total" not in k]
            if stage_items:
                charts.append({
                    "id": "int_stage_timing",
                    "title": "Integration Stage Wall Time Breakdown",
                    "type": "bar",
                    "xlabel": "Stage",
                    "ylabel": "Time (s)",
                    "x_labels": [k for k, _ in stage_items],
                    "x": list(range(len(stage_items))),
                    "series": [
                        {"name": "Seconds", "y": [v for _, v in stage_items], "color": "#0ea5e9"},
                    ],
                })

        sections.append({
            "id": "integrate_detector",
            "title": "dtintegrate — Detector, Source & Residuals",
            "subtitle": f"Source: {src} ({len(rows)} refinement batches)",
            "kpis": [
                {"label": "Mean Dist", "value": f"{mean_dist:.2f} mm"},
                {"label": "Mean rmsMM", "value": f"{mean_rmsmm:.3f} mm"},
                {"label": "Mean rmsDeg", "value": f"{mean_rmsdeg:.3f}°"},
            ],
            "charts": charts,
            "table_columns": ["Seq", "TransX", "TransY", "Dist", "RotZ", "RotX", "RotY", "SrcRot1", "SrcRot2", "rmsMM", "rmsDeg"],
            "table_rows": rows,
        })

    # ------------------------------------------------------------------
    # Section 3: dtscaleaverage — Batch Statistics (jdtplot classic!)
    # ------------------------------------------------------------------
    if "scale_batch_factors" in data or "scale_rmerge_batch" in data:
        charts = []
        kpis = []
        src_parts = []
        table_cols: List[str] = []
        table_rows: List[Dict[str, Any]] = []

        if "scale_batch_factors" in data:
            frows = data["scale_batch_factors"]["rows"]
            src_parts.append(data["scale_batch_factors"]["source"])
            bx = [r["BatchNum"] for r in frows]
            blabels = [r["Batch"] for r in frows]
            scales = [r["Scale"] for r in frows if r["Scale"] is not None]
            bfacs = [r["Bfactor"] for r in frows if r["Bfactor"] is not None]
            if scales:
                kpis.append({"label": "Scale Range", "value": f"{min(scales):.3f} – {max(scales):.3f}"})
            if bfacs:
                kpis.append({"label": "B-factor Range", "value": f"{min(bfacs):.2f} – {max(bfacs):.2f}"})
            charts.append({
                "id": "scale_factors_batch",
                "title": "Batch Scale Factor & Relative B-Factor",
                "xlabel": "Batch",
                "ylabel": "Scale Factor",
                "ylabel2": "B-Factor (Å²)",
                "x": bx,
                "x_labels": blabels,
                "series": [
                    {"name": "Scale Factor", "y": [r["Scale"] for r in frows], "color": "#2563eb", "axis": 1},
                    {"name": "B-Factor", "y": [r["Bfactor"] for r in frows], "color": "#ea580c", "axis": 2},
                ],
            })
            table_cols = ["Batch", "Scale", "Bfactor", "NumRefs", "NumRejs", "NumOvlps", "NumSingles"]
            table_rows = frows

        if "scale_rmerge_batch" in data:
            rrows = data["scale_rmerge_batch"]["rows"]
            if data["scale_rmerge_batch"]["source"] not in src_parts:
                src_parts.append(data["scale_rmerge_batch"]["source"])
            bx = [r["BatchNum"] for r in rrows]
            blabels = [r["Batch"] for r in rrows]
            rm_vals = [r["R_batch"] for r in rrows if r["R_batch"] is not None]
            if rm_vals:
                kpis.append({"label": "Mean Batch Rmerge", "value": f"{sum(rm_vals)/len(rm_vals):.3f}"})
                kpis.append({"label": "Max Batch Rmerge", "value": f"{max(rm_vals):.3f}"})

            rmerge_series = [
                {"name": "Rmerge (batch)", "y": [r["R_batch"] for r in rrows], "color": "#dc2626"},
                {"name": "Rmerge (cumul)", "y": [r["R_cumul"] for r in rrows], "color": "#2563eb", "dash": True},
            ]
            if "scale_rmeas_batch" in data:
                mrows = data["scale_rmeas_batch"]["rows"]
                if len(mrows) == len(rrows):
                    rmerge_series.append(
                        {"name": "Rmeas (batch)", "y": [r["R_batch"] for r in mrows], "color": "#7c3aed"}
                    )
            charts.append({
                "id": "scale_rmerge_batch",
                "title": "Rmerge vs Batch (Outlier Batch Detection)",
                "xlabel": "Batch",
                "ylabel": "R-factor",
                "x": bx,
                "x_labels": blabels,
                "series": rmerge_series,
            })
            charts.append({
                "id": "scale_isig_chisq_batch",
                "title": "I/σ(I) & Reduced χ² vs Batch",
                "xlabel": "Batch",
                "ylabel": "I/σ(I) (unavg)",
                "ylabel2": "Reduced χ²",
                "x": bx,
                "x_labels": blabels,
                "series": [
                    {"name": "I/σ(I)", "y": [r["IOverSig"] for r in rrows], "color": "#16a34a", "axis": 1},
                    {"name": "Reduced χ²", "y": [r["ChiSq"] for r in rrows], "color": "#db2777", "axis": 2},
                ],
            })
            charts.append({
                "id": "scale_rejs_batch",
                "title": "Observations & Rejections vs Batch",
                "xlabel": "Batch",
                "ylabel": "Num Observations",
                "ylabel2": "Num Rejections",
                "x": bx,
                "x_labels": blabels,
                "series": [
                    {"name": "Num Obs", "y": [r["NumObs"] for r in rrows], "color": "#0891b2", "axis": 1},
                    {"name": "Num Rejs", "y": [r["NumRejs"] for r in rrows], "color": "#dc2626", "axis": 2},
                ],
            })
            table_cols = ["Batch", "AvgCounts", "NumObs", "NumRejs", "IOverSig", "ChiSq", "R_batch", "R_cumul"]
            table_rows = rrows

        sections.append({
            "id": "scale_batch",
            "title": "dtscaleaverage — Statistics vs Batch",
            "subtitle": f"Source: {', '.join(src_parts)} ({len(table_rows)} batches)",
            "kpis": kpis,
            "charts": charts,
            "table_columns": table_cols,
            "table_rows": table_rows,
        })

    # ------------------------------------------------------------------
    # Section 4: dtscaleaverage — Resolution Shell Statistics
    # ------------------------------------------------------------------
    if any(k in data for k in ("scale_completeness_reso", "scale_rmerge_reso", "scale_3r_reso")):
        charts = []
        kpis = []
        src_parts = []
        table_cols = []
        table_rows = []

        if "scale_3r_reso" in data or "scale_rmerge_reso" in data:
            if "scale_3r_reso" in data:
                rrows = data["scale_3r_reso"]["rows"]
                src_parts.append(data["scale_3r_reso"]["source"])
                rx = [r["InvD2"] for r in rrows]
                rlabels = [f"{r['ResoHigh']:.2f}Å" for r in rrows]
                r_series = [
                    {"name": "Rmerge (shell)", "y": [r["RmergeShell"] for r in rrows], "color": "#dc2626"},
                    {"name": "Rmeas (shell)", "y": [r["RmeasShell"] for r in rrows], "color": "#7c3aed"},
                    {"name": "Rmerge (cumul)", "y": [r["RmergeCumul"] for r in rrows], "color": "#2563eb", "dash": True},
                ]
                last_rm = next((r["RmergeCumul"] for r in reversed(rrows) if r["RmergeCumul"] is not None), None)
                outer_rm = rrows[-1]["RmergeShell"]
                if last_rm is not None:
                    kpis.append({"label": "Overall Rmerge", "value": f"{last_rm:.3f}"})
                if outer_rm is not None:
                    kpis.append({"label": f"Outer ({rrows[-1]['Label']} Å) Rmerge", "value": f"{outer_rm:.3f}"})
                table_cols = ["Label", "ISigUnavg", "ISigAvg", "ChiSq", "RmergeShell", "RmergeCumul", "RmeasShell", "RmeasCumul"]
                table_rows = rrows
            else:
                rrows = data["scale_rmerge_reso"]["rows"]
                src_parts.append(data["scale_rmerge_reso"]["source"])
                rx = [r["InvD2"] for r in rrows]
                rlabels = [f"{r['ResoHigh']:.2f}Å" for r in rrows]
                r_series = [
                    {"name": "Rmerge (shell)", "y": [r["RmergeShell"] for r in rrows], "color": "#dc2626"},
                    {"name": "Rmerge (cumul)", "y": [r["RmergeCumul"] for r in rrows], "color": "#2563eb", "dash": True},
                ]
                table_cols = ["Label", "AvgCounts", "NumRejs", "ISigUnavg", "ISigAvg", "ChiSq", "RmergeShell", "RmergeCumul"]
                table_rows = rrows

            charts.append({
                "id": "scale_rfactors_reso",
                "title": "Merging R-Factors vs Resolution (1/d²)",
                "xlabel": "Resolution Shell High Limit (1/d² scale)",
                "ylabel": "R-factor",
                "x": rx,
                "x_labels": rlabels,
                "series": r_series,
            })
            charts.append({
                "id": "scale_isig_reso",
                "title": "Mean I/σ(I) & Reduced χ² vs Resolution",
                "xlabel": "Resolution Shell High Limit (1/d² scale)",
                "ylabel": "I/σ(I)",
                "ylabel2": "Reduced χ²",
                "x": rx,
                "x_labels": rlabels,
                "series": [
                    {"name": "I/σ(I) avg", "y": [r["ISigAvg"] for r in rrows], "color": "#16a34a", "axis": 1},
                    {"name": "I/σ(I) unavg", "y": [r["ISigUnavg"] for r in rrows], "color": "#0891b2", "axis": 1, "dash": True},
                    {"name": "Reduced χ²", "y": [r["ChiSq"] for r in rrows], "color": "#db2777", "axis": 2},
                ],
            })

        if "scale_completeness_reso" in data:
            crows = data["scale_completeness_reso"]["rows"]
            if data["scale_completeness_reso"]["source"] not in src_parts:
                src_parts.append(data["scale_completeness_reso"]["source"])
            cx = [r["InvD2"] for r in crows]
            clabels = [f"{r['ResoHigh']:.2f}Å" for r in crows]
            overall_comp = next((r["CompCumul"] for r in reversed(crows) if r["CompCumul"] is not None), None)
            if overall_comp is not None:
                kpis.append({"label": "Overall Completeness", "value": f"{overall_comp:.1f}%"})
            charts.append({
                "id": "scale_comp_mult_reso",
                "title": "Completeness (%) & Multiplicity vs Resolution",
                "xlabel": "Resolution Shell High Limit (1/d² scale)",
                "ylabel": "Completeness (%)",
                "ylabel2": "Multiplicity",
                "x": cx,
                "x_labels": clabels,
                "series": [
                    {"name": "%Comp (shell)", "y": [r["CompShell"] for r in crows], "color": "#2563eb", "axis": 1},
                    {"name": "%Comp (cumul)", "y": [r["CompCumul"] for r in crows], "color": "#0891b2", "axis": 1, "dash": True},
                    {"name": "Avg Mult", "y": [r["AvgMult"] for r in crows], "color": "#ea580c", "axis": 2},
                ],
            })
            if not table_rows:
                table_cols = ["Label", "CalcUnique", "NumObs", "NumUnique", "AvgMult", "CompShell", "CompCumul"]
                table_rows = crows

        if "scale_rmerge_isig" in data:
            irows = data["scale_rmerge_isig"]["rows"]
            charts.append({
                "id": "scale_rmerge_isig",
                "title": "Rmerge vs Intensity/SigmaI Bin",
                "type": "bar",
                "xlabel": "I/σ(I) Bin",
                "ylabel": "Rmerge",
                "x": list(range(len(irows))),
                "x_labels": [r["Bin"] for r in irows],
                "series": [
                    {"name": "Rmerge (bin)", "y": [r["RmergeShell"] for r in irows], "color": "#7c3aed"},
                ],
            })

        sections.append({
            "id": "scale_reso",
            "title": "dtscaleaverage — Statistics vs Resolution",
            "subtitle": f"Source: {', '.join(src_parts)} ({len(table_rows)} resolution shells)",
            "kpis": kpis,
            "charts": charts,
            "table_columns": table_cols,
            "table_rows": table_rows,
        })

    # ------------------------------------------------------------------
    # Section 5: dtfind — Spot Counts per Image
    # ------------------------------------------------------------------
    if "find_spots" in data:
        rows = data["find_spots"]["rows"]
        src = data["find_spots"]["source"]
        spots = [r["Spots"] for r in rows]
        sections.append({
            "id": "find_spots",
            "title": "dtfind — Preliminary Spots per Image",
            "subtitle": f"Source: {src} ({len(rows)} images)",
            "kpis": [
                {"label": "Images", "value": str(len(rows))},
                {"label": "Mean Spots", "value": f"{sum(spots)/len(spots):.1f}"},
                {"label": "Max Spots", "value": str(max(spots))},
            ],
            "charts": [
                {
                    "id": "find_spots_rot",
                    "title": "2D Preliminary Spots vs Rotation Angle",
                    "xlabel": "Rotation Angle (°)",
                    "ylabel": "Spot Count",
                    "x": [r["RotDeg"] for r in rows],
                    "series": [
                        {"name": "Spots", "y": spots, "color": "#2563eb"},
                    ],
                },
            ],
            "table_columns": ["ImageIdx", "RotDeg", "Spots"],
            "table_rows": rows,
        })

    # ------------------------------------------------------------------
    # Section 6: dtstream / Eiger Live Stream
    # ------------------------------------------------------------------
    if "stream_frames" in data:
        rows = data["stream_frames"]["rows"]
        src = data["stream_frames"]["source"]
        frames = [r["frame"] if r["frame"] is not None else idx for idx, r in enumerate(rows)]
        spots = [r["spots"] for r in rows]
        valid_spots = [s for s in spots if s is not None]
        resos = [r["est_reso_A"] for r in rows if r["est_reso_A"] is not None and r["est_reso_A"] > 0]
        kpis = [{"label": "Frames", "value": str(len(rows))}]
        if valid_spots:
            kpis.append({"label": "Mean / Max Spots", "value": f"{sum(valid_spots)/len(valid_spots):.1f} / {max(valid_spots)}"})
        if resos:
            kpis.append({"label": "Best Est. Reso", "value": f"{min(resos):.2f} Å"})

        charts = [
            {
                "id": "stream_spots",
                "title": "Spots & Strong Spots per Frame",
                "xlabel": "Frame Index",
                "ylabel": "Spot Count",
                "x": frames,
                "series": [
                    {"name": "Total Spots", "y": spots, "color": "#2563eb"},
                    {"name": "Strong Spots", "y": [r["strong_spots"] for r in rows], "color": "#16a34a"},
                ],
            },
            {
                "id": "stream_reso_rank",
                "title": "Estimated Resolution (Å) & Rank Score per Frame",
                "xlabel": "Frame Index",
                "ylabel": "Resolution (Å)",
                "ylabel2": "Rank Score",
                "x": frames,
                "series": [
                    {"name": "Est. Reso (Å)", "y": [r["est_reso_A"] for r in rows], "color": "#ea580c", "axis": 1},
                    {"name": "Rank Score", "y": [r["rank_score"] for r in rows], "color": "#7c3aed", "axis": 2},
                ],
            },
        ]
        sections.append({
            "id": "stream_frames",
            "title": "dtstream — Live Per-Frame Spots & Ranking",
            "subtitle": f"Source: {src} ({len(rows)} frames)",
            "kpis": kpis,
            "charts": charts,
            "table_columns": ["frame", "omega_start", "spots", "strong_spots", "mean_i_over_sig", "est_reso_A", "rank_score"],
            "table_rows": rows,
        })

    return sections


# ---------------------------------------------------------------------------
# Matplotlib Renderer (Interactive Window + PNG / PDF Export)
# ---------------------------------------------------------------------------

def render_matplotlib(
    sections: List[Dict[str, Any]],
    show_window: bool = False,
    png_path: Optional[str] = None,
    pdf_path: Optional[str] = None,
    dpi: int = 150,
) -> bool:
    """Render dashboard sections via Matplotlib for interactive display and/or PNG/PDF export."""
    try:
        import matplotlib
        if not show_window:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.backends.backend_pdf import PdfPages
    except ImportError:
        print(
            "NOTE: matplotlib is not installed in this Python interpreter "
            f"({sys.executable}); skipping Matplotlib window/PNG/PDF rendering.\n"
            "      Install matplotlib (e.g. `conda install matplotlib` or `pip install matplotlib`) "
            "or open the generated standalone HTML report.",
            file=sys.stderr,
        )
        return False

    figures = []
    for sec in sections:
        charts = sec["charts"]
        n_charts = len(charts)
        ncols = 1 if n_charts == 1 else 2
        nrows = math.ceil(n_charts / ncols)
        fig, axes = plt.subplots(
            nrows, ncols,
            figsize=(7.2 * ncols, 4.2 * nrows),
            squeeze=False,
        )
        fig.suptitle(f"{sec['title']}\n{sec['subtitle']}", fontsize=12, fontweight="bold")
        axes_flat = [axes[r][c] for r in range(nrows) for c in range(ncols)]

        for idx, ch in enumerate(charts):
            ax = axes_flat[idx]
            ax2 = None
            has_axis2 = any(s.get("axis", 1) == 2 for s in ch["series"])
            if has_axis2:
                ax2 = ax.twinx()

            x_vals = ch["x"]
            is_bar = ch.get("type") == "bar"
            handles = []
            labels = []

            for s in ch["series"]:
                target_ax = ax2 if (s.get("axis", 1) == 2 and ax2 is not None) else ax
                xs_clean = []
                ys_clean = []
                for xv, yv in zip(x_vals, s["y"]):
                    if xv is not None and yv is not None:
                        xs_clean.append(xv)
                        ys_clean.append(yv)
                if not xs_clean:
                    continue
                if is_bar:
                    h = target_ax.bar(xs_clean, ys_clean, color=s.get("color", "#2563eb"), alpha=0.85, label=s["name"])
                    handles.append(h)
                    labels.append(s["name"])
                else:
                    ls = "--" if s.get("dash") else "-"
                    marker = "o" if len(xs_clean) <= 40 else None
                    (line_h,) = target_ax.plot(
                        xs_clean, ys_clean,
                        color=s.get("color", "#2563eb"),
                        linestyle=ls,
                        linewidth=1.8,
                        marker=marker,
                        markersize=3.5,
                        label=s["name"],
                    )
                    handles.append(line_h)
                    labels.append(s["name"])

            ax.set_title(ch["title"], fontsize=10, fontweight="bold")
            ax.set_xlabel(ch.get("xlabel", ""), fontsize=9)
            ax.set_ylabel(ch.get("ylabel", ""), fontsize=9)
            ax.grid(True, linestyle=":", alpha=0.5)
            if ax2 is not None and ch.get("ylabel2"):
                ax2.set_ylabel(ch["ylabel2"], fontsize=9)

            if ch.get("x_labels") and len(ch["x_labels"]) == len(x_vals):
                step = max(1, len(x_vals) // 8)
                tick_idx = list(range(0, len(x_vals), step))
                if tick_idx[-1] != len(x_vals) - 1:
                    tick_idx.append(len(x_vals) - 1)
                ax.set_xticks([x_vals[k] for k in tick_idx])
                ax.set_xticklabels([ch["x_labels"][k] for k in tick_idx], rotation=28, ha="right", fontsize=8)

            if handles:
                ax.legend(handles, labels, fontsize=8, loc="best", framealpha=0.85)

        for idx in range(n_charts, len(axes_flat)):
            axes_flat[idx].axis("off")

        fig.tight_layout(rect=[0, 0, 1, 0.94])
        figures.append((sec["id"], fig))

    if pdf_path:
        out_pdf = Path(pdf_path)
        out_pdf.parent.mkdir(parents=True, exist_ok=True)
        with PdfPages(str(out_pdf)) as pdf:
            for _, fig in figures:
                pdf.savefig(fig, dpi=dpi)
        print(f"Wrote PDF report: {out_pdf}")

    if png_path:
        p = Path(png_path)
        if p.suffix.lower() == ".png":
            p.parent.mkdir(parents=True, exist_ok=True)
            if len(figures) == 1:
                figures[0][1].savefig(str(p), dpi=dpi)
                print(f"Wrote PNG: {p}")
            else:
                for sec_id, fig in figures:
                    out_file = p.with_name(f"{p.stem}_{sec_id}.png")
                    fig.savefig(str(out_file), dpi=dpi)
                    print(f"Wrote PNG: {out_file}")
        else:
            p.mkdir(parents=True, exist_ok=True)
            for sec_id, fig in figures:
                out_file = p / f"dtplot_{sec_id}.png"
                fig.savefig(str(out_file), dpi=dpi)
                print(f"Wrote PNG: {out_file}")

    if show_window:
        plt.show()
    else:
        for _, fig in figures:
            plt.close(fig)

    return True


# ---------------------------------------------------------------------------
# Standalone Offline Interactive HTML/JS Report Generator (Zero Dependencies)
# ---------------------------------------------------------------------------

_HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
  :root {
    --bg: #f8fafc;
    --surface: #ffffff;
    --border: #e2e8f0;
    --text: #0f172a;
    --muted: #64748b;
    --accent: #2563eb;
    --grid: #e2e8f0;
    --tooltip-bg: rgba(15, 23, 42, 0.94);
    --tooltip-fg: #f8fafc;
  }
  [data-theme="dark"] {
    --bg: #0b1120;
    --surface: #111827;
    --border: #1f2937;
    --text: #f1f5f9;
    --muted: #94a3b8;
    --accent: #60a5fa;
    --grid: #1f2937;
    --tooltip-bg: rgba(248, 250, 252, 0.96);
    --tooltip-fg: #0f172a;
  }
  * { box-sizing: border-box; }
  body {
    margin: 0;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
    background: var(--bg);
    color: var(--text);
    line-height: 1.45;
  }
  header {
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    justify-content: space-between;
    gap: 12px;
    padding: 16px 24px;
    background: var(--surface);
    border-bottom: 1px solid var(--border);
    position: sticky;
    top: 0;
    z-index: 20;
  }
  header h1 { margin: 0; font-size: 1.2rem; letter-spacing: -0.01em; }
  header .meta { font-size: 0.85rem; color: var(--muted); }
  .toolbar { display: flex; gap: 8px; align-items: center; flex-wrap: wrap; }
  button.btn {
    padding: 6px 12px;
    border-radius: 6px;
    border: 1px solid var(--border);
    background: var(--surface);
    color: var(--text);
    font-size: 0.82rem;
    cursor: pointer;
  }
  button.btn:hover { border-color: var(--accent); color: var(--accent); }
  nav.tabs {
    display: flex;
    flex-wrap: wrap;
    gap: 6px;
    padding: 12px 24px 0 24px;
    border-bottom: 1px solid var(--border);
    background: var(--surface);
  }
  nav.tabs button {
    padding: 8px 14px;
    border: none;
    border-bottom: 2px solid transparent;
    background: transparent;
    color: var(--muted);
    font-size: 0.88rem;
    font-weight: 600;
    cursor: pointer;
  }
  nav.tabs button.active {
    color: var(--accent);
    border-bottom-color: var(--accent);
  }
  main { padding: 20px 24px 48px 24px; max-width: 1500px; margin: 0 auto; }
  .section { display: none; }
  .section.active { display: block; }
  .section-head { margin-bottom: 14px; }
  .section-head h2 { margin: 0 0 4px 0; font-size: 1.15rem; }
  .section-head p { margin: 0; font-size: 0.86rem; color: var(--muted); }
  .kpis {
    display: flex;
    flex-wrap: wrap;
    gap: 12px;
    margin: 14px 0 18px 0;
  }
  .kpi {
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: 8px;
    padding: 10px 14px;
    min-width: 150px;
  }
  .kpi .k-label { font-size: 0.76rem; color: var(--muted); text-transform: uppercase; letter-spacing: 0.04em; }
  .kpi .k-val { font-size: 1.05rem; font-weight: 700; margin-top: 2px; }
  .grid {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(540px, 1fr));
    gap: 16px;
  }
  .card {
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: 10px;
    padding: 14px 16px 12px 16px;
    position: relative;
  }
  .card-head {
    display: flex;
    justify-content: space-between;
    align-items: center;
    gap: 8px;
    margin-bottom: 6px;
  }
  .card-head h3 { margin: 0; font-size: 0.95rem; }
  .card-actions { display: flex; gap: 6px; }
  .card-actions button {
    padding: 3px 8px;
    font-size: 0.74rem;
    border-radius: 4px;
    border: 1px solid var(--border);
    background: transparent;
    color: var(--muted);
    cursor: pointer;
  }
  .card-actions button:hover { color: var(--accent); border-color: var(--accent); }
  .legend {
    display: flex;
    flex-wrap: wrap;
    gap: 10px;
    margin-bottom: 6px;
    font-size: 0.78rem;
  }
  .legend-item {
    display: inline-flex;
    align-items: center;
    gap: 5px;
    cursor: pointer;
    user-select: none;
  }
  .legend-item.hidden { opacity: 0.35; text-decoration: line-through; }
  .swatch { width: 14px; height: 3px; border-radius: 2px; display: inline-block; }
  .chart-wrap { position: relative; width: 100%; }
  svg.plot { width: 100%; height: 320px; display: block; user-select: none; }
  .tooltip {
    position: fixed;
    pointer-events: none;
    background: var(--tooltip-bg);
    color: var(--tooltip-fg);
    padding: 7px 10px;
    border-radius: 6px;
    font-size: 0.78rem;
    box-shadow: 0 4px 16px rgba(0,0,0,0.22);
    z-index: 100;
    display: none;
    white-space: nowrap;
  }
  details.data-table {
    margin-top: 20px;
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: 8px;
    padding: 10px 14px;
  }
  details.data-table summary { cursor: pointer; font-weight: 600; font-size: 0.88rem; }
  .table-scroll { overflow-x: auto; margin-top: 10px; max-height: 360px; }
  table { border-collapse: collapse; width: 100%; font-size: 0.8rem; font-variant-numeric: tabular-nums; }
  th, td { padding: 5px 8px; border-bottom: 1px solid var(--border); text-align: right; }
  th:first-child, td:first-child { text-align: left; }
  th { position: sticky; top: 0; background: var(--surface); color: var(--muted); }
  .hint { font-size: 0.75rem; color: var(--muted); margin-top: 4px; }
</style>
</head>
<body>
<header>
  <div>
    <h1>__TITLE__</h1>
    <div class="meta">d*TREK Interactive Log Visualizer (dtplot.py) &mdash; Drag horizontally on any chart to zoom, double-click to reset.</div>
  </div>
  <div class="toolbar">
    <button class="btn" id="themeBtn" type="button">Toggle Dark Mode</button>
    <button class="btn" id="showAllBtn" type="button">Show All Sections</button>
  </div>
</header>
<nav class="tabs" id="tabs"></nav>
<main id="app"></main>
<div class="tooltip" id="tooltip"></div>

<script>
const SECTIONS = __DATA_JSON__;

const state = {
  activeTab: SECTIONS.length ? SECTIONS[0].id : null,
  showAll: false,
  hiddenSeries: {},   // chartId -> Set(seriesIdx)
  zoomRange: {},      // chartId -> [xMin, xMax]
};

const tooltipEl = document.getElementById("tooltip");

function fmtVal(v) {
  if (v === null || v === undefined || Number.isNaN(v)) return "---";
  if (Math.abs(v) >= 1000) return v.toFixed(1);
  if (Math.abs(v) >= 10) return v.toFixed(2);
  if (Math.abs(v) >= 0.1 || v === 0) return v.toFixed(3);
  return v.toExponential(2);
}

function niceTicks(minVal, maxVal, count) {
  if (!Number.isFinite(minVal) || !Number.isFinite(maxVal)) return [0, 1];
  if (minVal === maxVal) {
    const pad = Math.abs(minVal) > 0 ? Math.abs(minVal) * 0.1 : 1.0;
    minVal -= pad; maxVal += pad;
  }
  const span = maxVal - minVal;
  const rawStep = span / Math.max(1, count);
  const mag = Math.pow(10, Math.floor(Math.log10(rawStep)));
  const norm = rawStep / mag;
  let step = mag;
  if (norm > 5) step = 10 * mag;
  else if (norm > 2) step = 5 * mag;
  else if (norm > 1) step = 2 * mag;
  const start = Math.floor(minVal / step) * step;
  const end = Math.ceil(maxVal / step) * step;
  const ticks = [];
  for (let v = start; v <= end + step * 0.5; v += step) {
    ticks.push(Math.abs(v) < step * 1e-9 ? 0 : v);
    if (ticks.length > 20) break;
  }
  return ticks;
}

function downloadSvg(svgEl, filename) {
  const clone = svgEl.cloneNode(true);
  clone.setAttribute("xmlns", "http://www.w3.org/2000/svg");
  const bg = getComputedStyle(document.body).getPropertyValue("--surface").trim() || "#ffffff";
  const rect = document.createElementNS("http://www.w3.org/2000/svg", "rect");
  rect.setAttribute("width", "100%");
  rect.setAttribute("height", "100%");
  rect.setAttribute("fill", bg);
  clone.insertBefore(rect, clone.firstChild);
  const blob = new Blob([new XMLSerializer().serializeToString(clone)], {type: "image/svg+xml;charset=utf-8"});
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url; a.download = filename; a.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

function downloadPng(svgEl, filename) {
  const clone = svgEl.cloneNode(true);
  clone.setAttribute("xmlns", "http://www.w3.org/2000/svg");
  const w = svgEl.clientWidth || 680;
  const h = svgEl.clientHeight || 320;
  clone.setAttribute("width", w);
  clone.setAttribute("height", h);
  const bg = getComputedStyle(document.body).getPropertyValue("--surface").trim() || "#ffffff";
  const rect = document.createElementNS("http://www.w3.org/2000/svg", "rect");
  rect.setAttribute("width", w); rect.setAttribute("height", h); rect.setAttribute("fill", bg);
  clone.insertBefore(rect, clone.firstChild);
  const svgStr = new XMLSerializer().serializeToString(clone);
  const img = new Image();
  const blob = new Blob([svgStr], {type: "image/svg+xml;charset=utf-8"});
  const url = URL.createObjectURL(blob);
  img.onload = () => {
    const scale = 2;
    const canvas = document.createElement("canvas");
    canvas.width = w * scale; canvas.height = h * scale;
    const ctx = canvas.getContext("2d");
    ctx.scale(scale, scale);
    ctx.drawImage(img, 0, 0);
    URL.revokeObjectURL(url);
    const a = document.createElement("a");
    a.href = canvas.toDataURL("image/png");
    a.download = filename;
    a.click();
  };
  img.src = url;
}

function drawChart(chart, svgEl) {
  const W = Math.max(460, svgEl.clientWidth || 640);
  const H = 320;
  svgEl.setAttribute("viewBox", `0 0 ${W} ${H}`);
  while (svgEl.firstChild) svgEl.removeChild(svgEl.firstChild);

  const hidden = state.hiddenSeries[chart.id] || new Set();
  const hasAxis2 = chart.series.some((s, idx) => !hidden.has(idx) && (s.axis || 1) === 2);
  const pad = { l: 58, r: hasAxis2 ? 58 : 20, t: 16, b: 48 };
  const pw = W - pad.l - pad.r;
  const ph = H - pad.t - pad.b;

  const styles = getComputedStyle(document.body);
  const textCol = styles.getPropertyValue("--text").trim() || "#0f172a";
  const mutedCol = styles.getPropertyValue("--muted").trim() || "#64748b";
  const gridCol = styles.getPropertyValue("--grid").trim() || "#e2e8f0";

  const ns = "http://www.w3.org/2000/svg";
  const el = (tag, attrs, parent) => {
    const node = document.createElementNS(ns, tag);
    for (const [k, v] of Object.entries(attrs || {})) node.setAttribute(k, String(v));
    if (parent) parent.appendChild(node);
    return node;
  };

  const xs = chart.x || [];
  if (!xs.length) return;

  const isBar = chart.type === "bar";
  const zoom = state.zoomRange[chart.id];
  let xMin = zoom ? zoom[0] : Math.min(...xs);
  let xMax = zoom ? zoom[1] : Math.max(...xs);
  if (isBar) { xMin -= 0.5; xMax += 0.5; }
  if (xMin === xMax) { xMin -= 1; xMax += 1; }

  const visibleIdx = [];
  for (let i = 0; i < xs.length; i++) {
    if (xs[i] >= xMin && xs[i] <= xMax) visibleIdx.push(i);
  }
  const idxRange = visibleIdx.length ? visibleIdx : xs.map((_, i) => i);

  function computeYBounds(axisNum) {
    let mn = Infinity, mx = -Infinity;
    chart.series.forEach((s, si) => {
      if (hidden.has(si) || (s.axis || 1) !== axisNum) return;
      for (const i of idxRange) {
        const y = s.y[i];
        if (y !== null && y !== undefined && Number.isFinite(y)) {
          if (y < mn) mn = y;
          if (y > mx) mx = y;
        }
      }
    });
    if (!Number.isFinite(mn)) return [0, 1];
    if (isBar) mn = Math.min(0, mn);
    const ticks = niceTicks(mn, mx, 5);
    return [ticks[0], ticks[ticks.length - 1], ticks];
  }

  const [y1Min, y1Max, y1Ticks] = computeYBounds(1);
  const [y2Min, y2Max, y2Ticks] = hasAxis2 ? computeYBounds(2) : [0, 1, []];

  const xScale = v => pad.l + ((v - xMin) / (xMax - xMin)) * pw;
  const y1Scale = v => pad.t + ph - ((v - y1Min) / (y1Max - y1Min)) * ph;
  const y2Scale = v => pad.t + ph - ((v - y2Min) / (y2Max - y2Min)) * ph;

  // Grid & Y1 ticks
  for (const tv of y1Ticks) {
    const py = y1Scale(tv);
    el("line", {x1: pad.l, x2: pad.l + pw, y1: py, y2: py, stroke: gridCol, "stroke-dasharray": "2,3"}, svgEl);
    const t = el("text", {x: pad.l - 7, y: py + 4, "text-anchor": "end", fill: mutedCol, "font-size": 11}, svgEl);
    t.textContent = fmtVal(tv);
  }
  if (hasAxis2) {
    for (const tv of y2Ticks) {
      const py = y2Scale(tv);
      const t = el("text", {x: pad.l + pw + 7, y: py + 4, "text-anchor": "start", fill: mutedCol, "font-size": 11}, svgEl);
      t.textContent = fmtVal(tv);
    }
  }

  // Axes borders
  el("line", {x1: pad.l, x2: pad.l + pw, y1: pad.t + ph, y2: pad.t + ph, stroke: mutedCol}, svgEl);
  el("line", {x1: pad.l, x2: pad.l, y1: pad.t, y2: pad.t + ph, stroke: mutedCol}, svgEl);
  if (hasAxis2) {
    el("line", {x1: pad.l + pw, x2: pad.l + pw, y1: pad.t, y2: pad.t + ph, stroke: mutedCol}, svgEl);
  }

  // X ticks
  if (chart.x_labels && chart.x_labels.length === xs.length) {
    const step = Math.max(1, Math.floor(idxRange.length / 7));
    for (let k = 0; k < idxRange.length; k += step) {
      const i = idxRange[k];
      const px = xScale(xs[i]);
      el("line", {x1: px, x2: px, y1: pad.t + ph, y2: pad.t + ph + 4, stroke: mutedCol}, svgEl);
      const t = el("text", {
        x: px, y: pad.t + ph + 16,
        "text-anchor": "middle", fill: mutedCol, "font-size": 10.5
      }, svgEl);
      t.textContent = chart.x_labels[i];
    }
  } else {
    const xTicks = niceTicks(xMin, xMax, 6);
    for (const tv of xTicks) {
      if (tv < xMin - 1e-9 || tv > xMax + 1e-9) continue;
      const px = xScale(tv);
      el("line", {x1: px, x2: px, y1: pad.t + ph, y2: pad.t + ph + 4, stroke: mutedCol}, svgEl);
      const t = el("text", {x: px, y: pad.t + ph + 16, "text-anchor": "middle", fill: mutedCol, "font-size": 11}, svgEl);
      t.textContent = Number.isInteger(tv) ? String(tv) : fmtVal(tv);
    }
  }

  // Axis labels
  const xl = el("text", {x: pad.l + pw / 2, y: H - 6, "text-anchor": "middle", fill: textCol, "font-size": 11.5, "font-weight": 600}, svgEl);
  xl.textContent = chart.xlabel || "";
  const yl = el("text", {
    x: 14, y: pad.t + ph / 2,
    transform: `rotate(-90 14 ${pad.t + ph / 2})`,
    "text-anchor": "middle", fill: textCol, "font-size": 11.5, "font-weight": 600
  }, svgEl);
  yl.textContent = chart.ylabel || "";
  if (hasAxis2 && chart.ylabel2) {
    const y2l = el("text", {
      x: W - 12, y: pad.t + ph / 2,
      transform: `rotate(90 ${W - 12} ${pad.t + ph / 2})`,
      "text-anchor": "middle", fill: textCol, "font-size": 11.5, "font-weight": 600
    }, svgEl);
    y2l.textContent = chart.ylabel2;
  }

  // Clip path for plotted data
  const clipId = `clip_${chart.id}`;
  const defs = el("defs", {}, svgEl);
  const cp = el("clipPath", {id: clipId}, defs);
  el("rect", {x: pad.l, y: pad.t, width: pw, height: ph}, cp);
  const gData = el("g", {"clip-path": `url(#${clipId})`}, svgEl);

  // Series
  chart.series.forEach((s, si) => {
    if (hidden.has(si)) return;
    const yFn = (s.axis || 1) === 2 ? y2Scale : y1Scale;
    const col = s.color || "#2563eb";
    if (isBar) {
      const barW = Math.max(6, (pw / Math.max(1, idxRange.length)) * 0.65);
      const baseY = yFn(0);
      for (const i of idxRange) {
        const yv = s.y[i];
        if (yv === null || yv === undefined) continue;
        const px = xScale(xs[i]) - barW / 2;
        const py = yFn(yv);
        el("rect", {
          x: px, y: Math.min(py, baseY), width: barW, height: Math.max(1, Math.abs(baseY - py)),
          fill: col, opacity: 0.85, rx: 3
        }, gData);
      }
    } else {
      let d = "";
      let penDown = false;
      const pts = [];
      for (const i of idxRange) {
        const yv = s.y[i];
        if (yv === null || yv === undefined) { penDown = false; continue; }
        const px = xScale(xs[i]);
        const py = yFn(yv);
        d += (penDown ? "L" : "M") + px.toFixed(1) + "," + py.toFixed(1);
        penDown = true;
        pts.push([px, py]);
      }
      if (d) {
        const attrs = {d, fill: "none", stroke: col, "stroke-width": 2};
        if (s.dash) attrs["stroke-dasharray"] = "5,4";
        el("path", attrs, gData);
      }
      if (pts.length <= 45) {
        for (const [px, py] of pts) {
          el("circle", {cx: px, cy: py, r: 3, fill: col}, gData);
        }
      }
    }
  });

  // Crosshair & brush zoom overlay
  const crosshair = el("line", {
    x1: pad.l, x2: pad.l, y1: pad.t, y2: pad.t + ph,
    stroke: mutedCol, "stroke-dasharray": "3,3", visibility: "hidden"
  }, svgEl);
  const brush = el("rect", {
    x: pad.l, y: pad.t, width: 0, height: ph,
    fill: "rgba(37,99,235,0.16)", stroke: "#2563eb", "stroke-width": 1, visibility: "hidden"
  }, svgEl);
  const hit = el("rect", {x: pad.l, y: pad.t, width: pw, height: ph, fill: "transparent", cursor: "crosshair"}, svgEl);

  let dragStart = null;
  function clientToSvgX(ev) {
    const r = svgEl.getBoundingClientRect();
    return ((ev.clientX - r.left) / r.width) * W;
  }

  hit.addEventListener("mousedown", ev => {
    if (isBar) return;
    dragStart = Math.max(pad.l, Math.min(pad.l + pw, clientToSvgX(ev)));
    brush.setAttribute("x", dragStart);
    brush.setAttribute("width", 0);
    brush.setAttribute("visibility", "visible");
  });

  hit.addEventListener("mousemove", ev => {
    const sx = Math.max(pad.l, Math.min(pad.l + pw, clientToSvgX(ev)));
    if (dragStart !== null) {
      brush.setAttribute("x", Math.min(dragStart, sx));
      brush.setAttribute("width", Math.abs(sx - dragStart));
      tooltipEl.style.display = "none";
      return;
    }
    const xData = xMin + ((sx - pad.l) / pw) * (xMax - xMin);
    let bestI = idxRange[0], bestDist = Infinity;
    for (const i of idxRange) {
      const dist = Math.abs(xs[i] - xData);
      if (dist < bestDist) { bestDist = dist; bestI = i; }
    }
    const snapX = xScale(xs[bestI]);
    crosshair.setAttribute("x1", snapX);
    crosshair.setAttribute("x2", snapX);
    crosshair.setAttribute("visibility", "visible");

    const xLabelStr = (chart.x_labels && chart.x_labels[bestI]) ? chart.x_labels[bestI] : fmtVal(xs[bestI]);
    let htmlTip = `<div style="font-weight:700;margin-bottom:3px">${chart.xlabel || "X"}: ${xLabelStr}</div>`;
    chart.series.forEach((s, si) => {
      if (hidden.has(si)) return;
      htmlTip += `<div><span style="display:inline-block;width:9px;height:9px;border-radius:2px;background:${s.color};margin-right:6px"></span>${s.name}: <b>${fmtVal(s.y[bestI])}</b></div>`;
    });
    tooltipEl.innerHTML = htmlTip;
    tooltipEl.style.display = "block";
    const tx = Math.min(window.innerWidth - 240, ev.clientX + 14);
    const ty = Math.max(12, ev.clientY - 12);
    tooltipEl.style.left = tx + "px";
    tooltipEl.style.top = ty + "px";
  });

  window.addEventListener("mouseup", ev => {
    if (dragStart === null) return;
    const sx = Math.max(pad.l, Math.min(pad.l + pw, clientToSvgX(ev)));
    brush.setAttribute("visibility", "hidden");
    const distPx = Math.abs(sx - dragStart);
    if (distPx > 10) {
      const a = xMin + ((Math.min(dragStart, sx) - pad.l) / pw) * (xMax - xMin);
      const b = xMin + ((Math.max(dragStart, sx) - pad.l) / pw) * (xMax - xMin);
      state.zoomRange[chart.id] = [a, b];
      drawChart(chart, svgEl);
    }
    dragStart = null;
  });

  hit.addEventListener("mouseleave", () => {
    crosshair.setAttribute("visibility", "hidden");
    tooltipEl.style.display = "none";
  });

  hit.addEventListener("dblclick", () => {
    delete state.zoomRange[chart.id];
    drawChart(chart, svgEl);
  });
}

function buildApp() {
  const tabsEl = document.getElementById("tabs");
  const appEl = document.getElementById("app");
  tabsEl.innerHTML = "";
  appEl.innerHTML = "";

  const chartNodes = [];

  SECTIONS.forEach(sec => {
    const tbtn = document.createElement("button");
    tbtn.textContent = sec.title;
    tbtn.dataset.sec = sec.id;
    tbtn.className = (!state.showAll && state.activeTab === sec.id) ? "active" : "";
    tbtn.onclick = () => {
      state.showAll = false;
      state.activeTab = sec.id;
      updateVisibility();
    };
    tabsEl.appendChild(tbtn);

    const secDiv = document.createElement("section");
    secDiv.className = "section" + ((state.showAll || state.activeTab === sec.id) ? " active" : "");
    secDiv.id = "sec_" + sec.id;

    let kpiHtml = "";
    if (sec.kpis && sec.kpis.length) {
      kpiHtml = `<div class="kpis">` + sec.kpis.map(k =>
        `<div class="kpi"><div class="k-label">${k.label}</div><div class="k-val">${k.value}</div></div>`
      ).join("") + `</div>`;
    }

    secDiv.innerHTML = `
      <div class="section-head">
        <h2>${sec.title}</h2>
        <p>${sec.subtitle}</p>
      </div>
      ${kpiHtml}
      <div class="grid" id="grid_${sec.id}"></div>
    `;

    const gridEl = secDiv.querySelector(`#grid_${sec.id}`);
    sec.charts.forEach(ch => {
      const card = document.createElement("div");
      card.className = "card";
      card.innerHTML = `
        <div class="card-head">
          <h3>${ch.title}</h3>
          <div class="card-actions">
            <button type="button" data-act="reset">Reset Zoom</button>
            <button type="button" data-act="svg">SVG</button>
            <button type="button" data-act="png">PNG</button>
          </div>
        </div>
        <div class="legend"></div>
        <div class="chart-wrap"><svg class="plot"></svg></div>
      `;
      const legendEl = card.querySelector(".legend");
      const svgEl = card.querySelector("svg.plot");

      ch.series.forEach((s, si) => {
        const item = document.createElement("span");
        item.className = "legend-item";
        item.innerHTML = `<span class="swatch" style="background:${s.color}"></span><span>${s.name}</span>`;
        item.onclick = () => {
          if (!state.hiddenSeries[ch.id]) state.hiddenSeries[ch.id] = new Set();
          if (state.hiddenSeries[ch.id].has(si)) {
            state.hiddenSeries[ch.id].delete(si);
            item.classList.remove("hidden");
          } else {
            state.hiddenSeries[ch.id].add(si);
            item.classList.add("hidden");
          }
          drawChart(ch, svgEl);
        };
        legendEl.appendChild(item);
      });

      card.querySelector('[data-act="reset"]').onclick = () => {
        delete state.zoomRange[ch.id];
        drawChart(ch, svgEl);
      };
      card.querySelector('[data-act="svg"]').onclick = () => downloadSvg(svgEl, `${ch.id}.svg`);
      card.querySelector('[data-act="png"]').onclick = () => downloadPng(svgEl, `${ch.id}.png`);

      gridEl.appendChild(card);
      chartNodes.push([ch, svgEl]);
    });

    if (sec.table_columns && sec.table_rows && sec.table_rows.length) {
      const det = document.createElement("details");
      det.className = "data-table";
      const cols = sec.table_columns;
      const headerRow = cols.map(c => `<th>${c}</th>`).join("");
      const bodyRows = sec.table_rows.map(r =>
        `<tr>` + cols.map(c => {
          const val = r[c];
          if (typeof val === "number") return `<td>${Number.isInteger(val) ? val : fmtVal(val)}</td>`;
          return `<td>${val === null || val === undefined ? "---" : val}</td>`;
        }).join("") + `</tr>`
      ).join("");
      det.innerHTML = `
        <summary>Parsed Data Table (${sec.table_rows.length} rows)</summary>
        <div class="table-scroll"><table><thead><tr>${headerRow}</tr></thead><tbody>${bodyRows}</tbody></table></div>
      `;
      secDiv.appendChild(det);
    }

    appEl.appendChild(secDiv);
  });

  function redrawAll() {
    for (const [ch, svgEl] of chartNodes) {
      if (svgEl.offsetParent !== null) drawChart(ch, svgEl);
    }
  }

  function updateVisibility() {
    document.querySelectorAll("nav.tabs button").forEach(b => {
      b.classList.toggle("active", !state.showAll && b.dataset.sec === state.activeTab);
    });
    document.querySelectorAll("section.section").forEach(s => {
      s.classList.toggle("active", state.showAll || s.id === "sec_" + state.activeTab);
    });
    document.getElementById("showAllBtn").textContent = state.showAll ? "Tabbed View" : "Show All Sections";
    requestAnimationFrame(redrawAll);
  }

  document.getElementById("showAllBtn").onclick = () => {
    state.showAll = !state.showAll;
    updateVisibility();
  };
  document.getElementById("themeBtn").onclick = () => {
    const isDark = document.documentElement.getAttribute("data-theme") === "dark";
    document.documentElement.setAttribute("data-theme", isDark ? "light" : "dark");
    requestAnimationFrame(redrawAll);
  };
  window.addEventListener("resize", () => requestAnimationFrame(redrawAll));
  updateVisibility();
}

buildApp();
</script>
</body>
</html>
"""


def render_html_report(sections: List[Dict[str, Any]], out_path: str, title: str) -> None:
    """Write a self-contained offline interactive HTML/JS report."""
    p = Path(out_path)
    p.parent.mkdir(parents=True, exist_ok=True)
    # Prevent accidental </script> breakout inside JSON payload
    payload = json.dumps(sections, allow_nan=False).replace("</", "<\\/")
    page = _HTML_TEMPLATE.replace("__TITLE__", html.escape(title)).replace("__DATA_JSON__", payload)
    p.write_text(page, encoding="utf-8")
    print(f"Wrote standalone HTML report: {p}")


# ---------------------------------------------------------------------------
# CLI Entrypoint
# ---------------------------------------------------------------------------

def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        prog="dtplot.py",
        description="Modern jdtplot-style visualizer for d*TREK log files (dtintegrate, dtscaleaverage, dtfind, dtstream).",
    )
    ap.add_argument(
        "inputs",
        nargs="+",
        help="One or more d*TREK log/stream files (or a directory containing chunk_*/worker.log or *.log).",
    )
    ap.add_argument(
        "--show",
        action="store_true",
        help="Open interactive Matplotlib window(s).",
    )
    ap.add_argument(
        "--png",
        metavar="PATH",
        help="Export high-DPI PNG file(s) (pass a .png path or an output directory).",
    )
    ap.add_argument(
        "--pdf",
        metavar="FILE.pdf",
        help="Export a multi-page vector PDF report via Matplotlib.",
    )
    ap.add_argument(
        "--html",
        metavar="FILE.html",
        help="Export a standalone offline interactive HTML/JS report (zero external deps).",
    )
    ap.add_argument(
        "--json",
        metavar="FILE.json",
        help="Export parsed tables and plot data as JSON.",
    )
    ap.add_argument(
        "--title",
        default=None,
        help="Custom report title.",
    )
    ap.add_argument(
        "--dpi",
        type=int,
        default=150,
        help="DPI for PNG/PDF exports (default: 150).",
    )
    ap.add_argument(
        "--list",
        action="store_true",
        help="List detected tables and row counts, then exit.",
    )

    args = ap.parse_args(argv)
    data = collect_inputs(args.inputs)
    sections = build_plot_sections(data)

    if not sections:
        print(
            "ERROR: No recognized d*TREK log tables found in input(s): "
            + ", ".join(args.inputs),
            file=sys.stderr,
        )
        return 1

    if args.list:
        print("Detected d*TREK plot sections:")
        for sec in sections:
            print(f"  - {sec['id']}: {sec['title']} ({len(sec['charts'])} charts, {len(sec['table_rows'])} rows)")
        return 0

    title = args.title or ("d*TREK Log Report — " + ", ".join(Path(p).name for p in args.inputs[:3]))

    if args.json:
        jp = Path(args.json)
        jp.parent.mkdir(parents=True, exist_ok=True)
        jp.write_text(json.dumps({"data": data, "sections": sections}, indent=2), encoding="utf-8")
        print(f"Wrote JSON summary: {jp}")

    explicit_output = bool(args.show or args.png or args.pdf or args.html or args.json)
    html_out = args.html
    show_window = args.show

    if not explicit_output:
        # Default when invoked as `dtplot.py foo.log`: write HTML report + open GUI if available
        stem = Path(args.inputs[0]).stem or "dtplot"
        html_out = f"{stem}_report.html"
        has_display = bool(os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY") or sys.platform == "darwin")
        show_window = has_display

    if html_out:
        render_html_report(sections, html_out, title)

    if show_window or args.png or args.pdf:
        render_matplotlib(
            sections,
            show_window=show_window,
            png_path=args.png,
            pdf_path=args.pdf,
            dpi=args.dpi,
        )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
