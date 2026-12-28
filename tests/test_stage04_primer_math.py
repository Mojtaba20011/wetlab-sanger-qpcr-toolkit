"""
SYNTHETIC_UNIT_TEST — Unit tests for Stage 04 primer binding, coordinate projection & thermo QC.
Strictly verifies algorithm correctness on synthetic fixtures (never empirical claims).
"""
import importlib.util
from pathlib import Path
import pytest

SCRIPT_PATH = Path(__file__).resolve().parent.parent / "src" / "04_primer_pseudogene_audit.py"
spec = importlib.util.spec_from_file_location("stage04_primer", SCRIPT_PATH)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def test_best_primer_binding_distinguishes_5p_vs_3p_mismatch():
    # Non-palindromic 20-mer core
    core = "ATGCTAGCCGTTACGGACTT"
    template = "AAAA" + core + "TTTT"
    # 5' mismatch only -> 3'-5nt should be 0 mismatches
    p_5p = "G" + core[1:]
    b5 = mod.best_primer_binding(p_5p, template)
    assert b5["found"] and b5["strand"] == "+" and b5["total_mm"] == 1 and b5["mm_3p_5nt"] == 0 and b5["mm_term_1nt"] == 0

    # 3' terminal mismatch -> mm_term_1nt == 1 and mm_3p_5nt == 1
    p_3p = core[:-1] + "A"
    b3 = mod.best_primer_binding(p_3p, template)
    assert b3["found"] and b3["strand"] == "+" and b3["total_mm"] == 1 and b3["mm_3p_5nt"] == 1 and b3["mm_term_1nt"] == 1

    # Reverse strand exact match
    p_rc = mod.revcomp(core)
    br = mod.best_primer_binding(p_rc, template)
    assert br["found"] and br["strand"] == "-" and br["total_mm"] == 0


def test_cdna_interval_to_grch38_plus_and_minus_strand():
    exons_plus = [
        {"exon_num": 1, "chrom": "10", "strand": 1, "genomic_start": 1001, "genomic_end": 1010, "cdna_start_1": 1, "cdna_end_1": 10, "downstream_intron_bp": 5000},
        {"exon_num": 2, "chrom": "10", "strand": 1, "genomic_start": 6011, "genomic_end": 6020, "cdna_start_1": 11, "cdna_end_1": 20, "downstream_intron_bp": None},
    ]
    res_f = mod.cdna_interval_to_grch38(exons_plus, 1, 6, 15, is_reverse_primer=False)
    assert res_f["spans_junction"] and res_f["max_intron_bp"] == 5000
    assert res_f["genomic_positions_3p_5nt"] == {6011, 6012, 6013, 6014, 6015}

    res_r = mod.cdna_interval_to_grch38(exons_plus, 1, 6, 15, is_reverse_primer=True)
    assert res_r["genomic_positions_3p_5nt"] == {1006, 1007, 1008, 1009, 1010}

    exons_minus = [
        {"exon_num": 1, "chrom": "17", "strand": -1, "genomic_start": 5001, "genomic_end": 5010, "cdna_start_1": 1, "cdna_end_1": 10, "downstream_intron_bp": 2000},
        {"exon_num": 2, "chrom": "17", "strand": -1, "genomic_start": 2991, "genomic_end": 3000, "cdna_start_1": 11, "cdna_end_1": 20, "downstream_intron_bp": None},
    ]
    res_m = mod.cdna_interval_to_grch38(exons_minus, -1, 6, 15, is_reverse_primer=False)
    assert res_m["spans_junction"] and res_m["max_intron_bp"] == 2000
    assert res_m["genomic_positions_3p_5nt"] == {2996, 2997, 2998, 2999, 3000}


def test_audit_primer_pair_thermo_flags_bad_pair():
    bad = mod.audit_primer_pair_thermo("ATATATATATATATATATAT", "GCGCGCGCGCGCGCGCGCGC")
    assert not bad["thermo_pass"]
    assert bad["delta_tm"] > 20.0
