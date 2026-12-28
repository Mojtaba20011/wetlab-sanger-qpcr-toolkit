"""
SYNTHETIC_UNIT_TEST — Unit tests for Stage 02 RT-qPCR mathematical primitives.
Strictly verifies formula correctness on analytical synthetic inputs (never empirical claims).
"""
import importlib.util
from pathlib import Path
import numpy as np
import pandas as pd
import pytest

SCRIPT_PATH = Path(__file__).resolve().parent.parent / "src" / "02_qpcr_miqe_pfaffl_audit.py"
spec = importlib.util.spec_from_file_location("stage02_qpcr", SCRIPT_PATH)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def test_efficiency_from_slope_ideal():
    slope_100 = -1.0 / np.log10(2.0)  # -3.321928...
    e_factor, e_pct = mod.efficiency_from_slope(slope_100)
    assert e_factor == pytest.approx(2.0, abs=1e-6)
    assert e_pct == pytest.approx(100.0, abs=1e-4)


def test_efficiency_from_slope_off_ideal():
    e_low, pct_low = mod.efficiency_from_slope(-3.6)
    e_high, pct_high = mod.efficiency_from_slope(-3.1)
    assert pct_low == pytest.approx(89.57, abs=0.05)
    assert pct_high == pytest.approx(110.17, abs=0.05)
    assert e_low < 2.0 < e_high


def test_efficiency_invalid_positive_slope():
    e_factor, e_pct = mod.efficiency_from_slope(0.5)
    assert np.isnan(e_factor) and np.isnan(e_pct)


def test_pfaffl_reduces_to_2ddct_at_equal_100pct():
    dcq_t, dcq_r = 3.0, 1.0  # ddCt = -(3-1) -> ratio = 2^(3-1) = 4.0
    r_pfaffl = mod.pfaffl_ratio(2.0, dcq_t, 2.0, dcq_r)
    r_naive = 2.0 ** (dcq_t - dcq_r)
    assert r_pfaffl == pytest.approx(r_naive, rel=1e-9)
    assert r_pfaffl == pytest.approx(4.0, rel=1e-9)


def test_pfaffl_diverges_from_naive_when_efficiency_drops():
    # With E_target=1.80, E_ref=2.0, dcq_t=5.0, dcq_r=0.0
    r_pfaffl = mod.pfaffl_ratio(1.80, 5.0, 2.0, 0.0)
    r_naive = 2.0 ** 5.0
    assert r_pfaffl == pytest.approx(1.80 ** 5.0, rel=1e-9)
    assert r_pfaffl < r_naive * 0.65  # >35% overestimation by naive 2^-ddCt


def test_interpolate_threshold_cq_exact_log_linear():
    cycles = np.arange(1, 21, dtype=float)
    f_corr = 0.01 * (2.0 ** (cycles - 10.0))  # crosses 0.01 at cycle 10, 0.02 at cycle 11
    cq = mod.interpolate_threshold_cq(cycles, f_corr, threshold=0.01 * np.sqrt(2.0), min_cycle=5)
    assert cq == pytest.approx(10.5, abs=1e-4)


def test_genorm_ranks_stable_refs_below_noisy_ref():
    rng = np.random.default_rng(7)
    n = 60
    base = np.ones(n)
    df = pd.DataFrame({
        "REF_STABLE_A": base * np.exp(rng.normal(0, 0.02, n)),
        "REF_STABLE_B": base * np.exp(rng.normal(0, 0.02, n)),
        "REF_NOISY": base * np.exp(rng.normal(0, 0.65, n)),
    })
    stab, vdf = mod.genorm_stepwise(df)
    assert stab.loc[stab["gene"] == "REF_NOISY", "rank"].iloc[0] == 3
    assert stab.loc[stab["gene"] == "REF_STABLE_A", "rank"].iloc[0] == 1
    assert stab.loc[stab["gene"] == "REF_STABLE_B", "rank"].iloc[0] == 1
    assert len(vdf) == 1
