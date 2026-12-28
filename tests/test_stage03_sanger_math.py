"""
SYNTHETIC_UNIT_TEST — Unit tests for Stage 03 Sanger chromatogram math primitives.
Strictly verifies algorithm correctness on synthetic fixtures (never empirical claims).
"""
import importlib.util
from pathlib import Path
import numpy as np
import pytest

SCRIPT_PATH = Path(__file__).resolve().parent.parent / "src" / "03_sanger_ab1_forensics.py"
spec = importlib.util.spec_from_file_location("stage03_sanger", SCRIPT_PATH)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def test_mott_trim_all_high_q_keeps_full():
    s, e = mod.mott_trim([50] * 100, p_cutoff=0.05)
    assert (s, e) == (0, 100)


def test_mott_trim_strips_low_q_tails():
    quals = [5] * 20 + [40] * 80 + [4] * 25
    s, e = mod.mott_trim(quals, p_cutoff=0.05)
    assert 15 <= s <= 21
    assert 99 <= e <= 105


def test_mott_trim_all_failed_returns_empty():
    s, e = mod.mott_trim([5] * 50, p_cutoff=0.05)
    assert (s, e) == (0, 0)


def test_call_iupac_codes():
    assert mod.call_iupac("A", "G", 0.10, het_thresh=0.25) == "A"
    assert mod.call_iupac("A", "G", 0.50, het_thresh=0.25) == "R"
    assert mod.call_iupac("C", "T", 0.40, het_thresh=0.25) == "Y"
    assert mod.call_iupac("G", "C", 0.35, het_thresh=0.25) == "S"
    assert mod.call_iupac("A", "T", 0.35, het_thresh=0.25) == "W"
    assert mod.call_iupac("G", "T", 0.35, het_thresh=0.25) == "K"
    assert mod.call_iupac("A", "C", 0.35, het_thresh=0.25) == "M"


def test_phase_shift_and_classifier_separates_three_archetypes():
    rng = np.random.default_rng(123)
    n = 300

    # 1) Clean WT
    q_wt = np.full(n, 55)
    r_wt = rng.uniform(0.01, 0.05, n)
    ps_wt = mod.detect_phase_shift(q_wt, r_wt)
    assert mod.classify_trace(55.0, 1.0, float((r_wt >= 0.25).mean()), ps_wt) == "CLEAN_WT_OR_HOMOZYGOUS"

    # 2) Indel phase-shift at base 150
    q_ind = np.concatenate([np.full(150, 52), np.full(150, 16)])
    r_ind = np.concatenate([rng.uniform(0.01, 0.05, 150), rng.uniform(0.35, 0.65, 150)])
    ps_ind = mod.detect_phase_shift(q_ind, r_ind)
    assert 145 <= ps_ind["changepoint_idx"] <= 155
    assert mod.classify_trace(30.0, 0.5, float((r_ind >= 0.25).mean()), ps_ind) == "INDEL_PHASE_SHIFT"

    # 3) Global low-quality failure (no clean upstream plateau)
    q_bad = rng.integers(10, 24, n)
    r_bad = rng.uniform(0.28, 0.55, n)
    ps_bad = mod.detect_phase_shift(q_bad, r_bad)
    assert mod.classify_trace(float(np.median(q_bad)), 0.0, float((r_bad >= 0.25).mean()), ps_bad) == "GLOBAL_LOW_QUALITY_FAIL"
