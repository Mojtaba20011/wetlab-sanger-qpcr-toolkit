"""
Integrity tests for Stage 05 deliverables (HTML report, PNG+SVG vector pairs, audit JSONs & pinned deps).
"""
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def test_report_html_exists_and_assets_resolve():
    rpt = ROOT / "results" / "report.html"
    assert rpt.exists(), "results/report.html missing"
    text = rpt.read_text(encoding="utf-8")
    assert len(text) > 5000
    for m in re.finditer(r'(?:src|href)=["\']([^"\']+)["\']', text):
        tgt = m.group(1).strip()
        if tgt.startswith(("http://", "https://", "mailto:", "data:", "#")):
            continue
        assert (rpt.parent / tgt).resolve().exists(), f"Broken HTML asset: {tgt}"


def test_all_five_figure_pairs_have_editable_svg_text():
    expected = [
        "fig0_stage01_input_forensics",
        "fig1_qpcr_miqe_audit",
        "fig2_sanger_chromatogram_audit",
        "fig3_primer_pseudogene_audit",
        "fig4_wetlab_triage_summary",
    ]
    fig_dir = ROOT / "results" / "figures"
    for stem in expected:
        png = fig_dir / f"{stem}.png"
        svg = fig_dir / f"{stem}.svg"
        assert png.exists() and png.stat().st_size > 20_000, f"Bad PNG: {png}"
        assert svg.exists() and svg.stat().st_size > 10_000, f"Bad SVG: {svg}"
        svg_txt = svg.read_text(encoding="utf-8", errors="ignore")
        assert "<text" in svg_txt, f"SVG lacks editable <text> elements: {svg}"


def test_all_audit_jsons_zero_blockers():
    aud_dir = ROOT / "results" / "audits"
    names = [
        "metadata_forensics_report.json",
        "stage02_hypothesis_audit.json",
        "stage03_hypothesis_audit.json",
        "stage04_hypothesis_audit.json",
        "hypothesis_audit_report.json",
    ]
    for name in names:
        p = aud_dir / name
        assert p.exists(), f"Missing audit JSON: {p}"
        data = json.loads(p.read_text(encoding="utf-8"))
        assert data.get("schema_version") == "3.0"
        assert int(data.get("severity_counts", {}).get("BLOCKER", 1)) == 0


def test_requirements_txt_all_pinned():
    req = ROOT / "requirements.txt"
    assert req.exists()
    for line in req.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        assert "==" in s, f"Unpinned dependency: {s}"
