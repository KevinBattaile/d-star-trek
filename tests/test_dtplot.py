#!/usr/bin/env python3
"""Unit and integration tests for scripts/dtplot.py."""

import importlib.util
import json
import subprocess
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
DTPLOT_PY = REPO_ROOT / "scripts" / "dtplot.py"

SAMPLE_INTEGRATE_LOG = """
Summary of crystal refinement results during integration
------------------------------------------------------------------------------------
  Seq    a      b      c     alp    bet    gam    Rot1    Rot2    Rot3   Mos  MosMod
------------------------------------------------------------------------------------
    4  52.01  58.00  44.02  90.00  90.00  90.00   12.01  -18.02   27.01  0.34  0.34
    8  52.00  58.01  44.00  90.00  90.00  90.00   12.00  -18.01   27.00  0.36  0.36
   12  51.99  57.99  44.01  90.00  90.00  90.00   11.98  -18.00   27.02  0.35  0.35
------------------------------------------------------------------------------------
 Avg:  52.00  58.00  44.01  90.00  90.00  90.00   12.00  -18.01   27.01  0.35  0.35

Summary of detector and source refinement results during integration
------------------------------------------------------------------------------
  Seq  TransX TransY  Dist   RotZ   RotX   RotY  SrcRot1 SrcRot2  rmsMM rmsDeg
------------------------------------------------------------------------------
    4    0.01  -0.02  90.02   0.00   0.01  -0.01    0.00    0.00   0.042  0.031
    8    0.02  -0.01  90.01   0.01   0.00  -0.01    0.00    0.00   0.039  0.028
   12    0.01  -0.02  90.00   0.00   0.01   0.00    0.00    0.00   0.041  0.030
------------------------------------------------------------------------------

Stage timing summary (88 frame reads, 22 refine batches):
  Image read/decompress :    0.012 s (  0.4%)
  Predict & sort        :    0.754 s ( 23.4%)
  Shoebox build/integ   :    1.548 s ( 48.0%)
  Refinement batches    :    0.635 s ( 19.7%)
  Profile fitting       :    0.252 s (  7.8%)
  Setup / summary       :    0.025 s (  0.8%)
  Total nIntegrate      :    3.226 s
"""

SAMPLE_SCALE_LOG = """
Iout = Iin*Scale_factor*exp(2B_factor*sin^2(Theta)/lambda^2)
Reflections in input file
--------------------------------------------------------------------------------
        Batch   Scale       B       Num       Num      Num       Num       Num
         name  factor  factor      refs  excluded     rejs     ovlps   singles
--------------------------------------------------------------------------------
         0001   1.000   0.000       240         0        2       230         8
         0002   1.012  -0.045       245         0        3       235         7
         0003   0.995   0.020       238         0        1       229         8
--------------------------------------------------------------------------------
  All batches     ---     ---       723         0        6       694        23

Rmerge vs Batch
--------------------------------------------------------------------------------
         Batch Average     Num   Num     Num     Num  I/sig  Rducd Rmerge Rmerge
          name  counts     obs  rejs   ovlps  single  unavg  ChiSq  batch  cumul
--------------------------------------------------------------------------------
          0001    4210     240     2     230       8   18.4   1.05  0.041  0.041
          0002    4180     245     3     235       7   17.9   1.08  0.045  0.043
          0003    4150     238     1     229       8   18.1   1.02  0.043  0.043
--------------------------------------------------------------------------------
   All batches    4180     723     6     694      23   18.1   1.05  0.043  0.043

Completeness vs Resolution
--------------------------------------------------------------------------------
Resolution       Calc     Num    Num     Num     Num    Num    Avg  %Comp  %Comp
   range       unique     obs   rejs   mults  single unique   mult  shell  cumul
--------------------------------------------------------------------------------
 30.00 - 4.00     500    2400     10     480      10    490   4.90   98.0   98.0
  4.00 - 2.80     520    2350     12     495      15    510   4.61   98.1   98.0
  2.80 - 2.00     540    2100     18     470      30    500   4.20   92.6   96.2
--------------------------------------------------------------------------------

Merging R factors vs Resolution
--------------------------------------------------------------------------------
Resolution   I/sig I/sig  Rducd RmeasA RmeasA Rducd Rmerge Rmerge  Rmeas  Rmeas
   range     unavg   avg ChiSqA  shell  cumul ChiSq  shell  cumul  shell  cumul
--------------------------------------------------------------------------------
 30.00 - 4.00  24.5  48.2   1.01  0.032  0.032  1.02  0.028  0.028  0.031  0.031
  4.00 - 2.80  14.1  29.0   1.05  0.058  0.044  1.06  0.052  0.039  0.059  0.044
  2.80 - 2.00   4.2   8.5   1.12  0.195  0.068  1.10  0.178  0.061  0.201  0.069
--------------------------------------------------------------------------------

Rmerge vs Intensity/SigmaI
--------------------------------------------------------------------------------
Int/sigmaI    Average     Num    Num     Num  I/sig  I/sig  Rducd Rmerge Rmerge
   range       counts     obs   rejs   mults  unavg    avg  ChiSq  shell  cumul
--------------------------------------------------------------------------------
    >20 -  >20   12000    1200      5     300   32.1   60.4   1.01  0.021  0.021
     10 -   20    4200    1500      8     400   14.8   28.2   1.04  0.045  0.032
     <2 -    2     180     800     15     250    1.1    2.1   1.15  0.312  0.058
--------------------------------------------------------------------------------
"""

SAMPLE_FIND_LOG = """
142 preliminary spots found in 2D search with rotation angle 0.25 degs.
155 preliminary spots found in 2D search with rotation angle 0.75 degs.
149 preliminary spots found in 2D search with rotation angle 1.25 degs.
"""

SAMPLE_STREAM_JSONL = "\n".join([
    json.dumps({"series": 1, "frame": 0, "omega_start": 0.0, "omega_end": 0.2, "spots": 120, "strong_spots": 45, "mean_i_over_sig": 12.3, "est_reso_A": 2.15, "rank_score": 88}),
    json.dumps({"series": 1, "frame": 1, "omega_start": 0.2, "omega_end": 0.4, "spots": 135, "strong_spots": 52, "mean_i_over_sig": 13.1, "est_reso_A": 2.02, "rank_score": 92}),
    json.dumps({"series": 1, "frame": 2, "omega_start": 0.4, "omega_end": 0.6, "spots": 128, "strong_spots": 49, "mean_i_over_sig": 12.8, "est_reso_A": 2.08, "rank_score": 90}),
]) + "\n"


def main() -> int:
    assert DTPLOT_PY.is_file(), f"Missing {DTPLOT_PY}"

    with tempfile.TemporaryDirectory(prefix="test_dtplot_") as tmp:
        td = Path(tmp)
        f_int = td / "dtintegrate.log"
        f_scl = td / "dtscaleaverage.log"
        f_fnd = td / "dtfind.log"
        f_str = td / "dtstream.jsonl"

        f_int.write_text(SAMPLE_INTEGRATE_LOG, encoding="utf-8")
        f_scl.write_text(SAMPLE_SCALE_LOG, encoding="utf-8")
        f_fnd.write_text(SAMPLE_FIND_LOG, encoding="utf-8")
        f_str.write_text(SAMPLE_STREAM_JSONL, encoding="utf-8")

        out_html = td / "report.html"
        out_json = td / "report.json"

        cmd = [
            sys.executable, str(DTPLOT_PY),
            str(f_int), str(f_scl), str(f_fnd), str(f_str),
            "--html", str(out_html),
            "--json", str(out_json),
        ]

        has_mpl = importlib.util.find_spec("matplotlib") is not None
        out_pdf = td / "report.pdf"
        out_png_dir = td / "pngs"
        if has_mpl:
            cmd.extend(["--pdf", str(out_pdf), "--png", str(out_png_dir)])

        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            print("STDOUT:", proc.stdout)
            print("STDERR:", proc.stderr)
            return proc.returncode

        # Verify JSON output & all 6 dashboard sections parsed
        assert out_json.is_file()
        parsed = json.loads(out_json.read_text(encoding="utf-8"))
        sec_ids = [s["id"] for s in parsed["sections"]]
        expected_ids = [
            "integrate_crystal",
            "integrate_detector",
            "scale_batch",
            "scale_reso",
            "find_spots",
            "stream_frames",
        ]
        for eid in expected_ids:
            assert eid in sec_ids, f"Missing expected section {eid} in {sec_ids}"

        assert len(parsed["data"]["integrate_crystal"]["rows"]) == 3
        assert len(parsed["data"]["integrate_detector"]["rows"]) == 3
        assert len(parsed["data"]["scale_batch_factors"]["rows"]) == 3
        assert len(parsed["data"]["scale_rmerge_batch"]["rows"]) == 3
        assert len(parsed["data"]["scale_completeness_reso"]["rows"]) == 3
        assert len(parsed["data"]["scale_3r_reso"]["rows"]) == 3
        assert len(parsed["data"]["scale_rmerge_isig"]["rows"]) == 3
        assert len(parsed["data"]["find_spots"]["rows"]) == 3
        assert len(parsed["data"]["stream_frames"]["rows"]) == 3

        # Verify standalone HTML report
        assert out_html.is_file()
        html_text = out_html.read_text(encoding="utf-8")
        assert "<!DOCTYPE html>" in html_text
        assert "const SECTIONS =" in html_text
        assert "Rmerge vs Batch" in html_text
        assert "Unit Cell Lengths" in html_text
        assert "__DATA_JSON__" not in html_text

        if has_mpl:
            assert out_pdf.is_file() and out_pdf.stat().st_size > 1000
            pngs = list(out_png_dir.glob("*.png"))
            assert len(pngs) == len(expected_ids), f"Expected {len(expected_ids)} PNGs, got {len(pngs)}"
            print(f"Verified HTML + JSON + PDF + {len(pngs)} PNG exports (matplotlib available)")
        else:
            print("Verified HTML + JSON exports (matplotlib not installed in this python; skipped PDF/PNG)")

    print("PASS: test_dtplot")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
