# Pipeline Specification (`wetlab-sanger-qpcr-toolkit`)

> **Status:** Complete & Self-Audited — All Stages `01` through `05` plus `src/reconcile_numbers.py` are implemented, executed, and SHA-256 locked.

---

## 1. Executed Modular Pipeline

| Stage | Script Path | Primary Inputs | Generated Outputs | Core Responsibility |
|---|---|---|---|---|
| **01** | `src/01_verify_inputs_and_metadata.py` | `data/raw/qpcr/*`, `data/raw/sanger/*`, `data/refs/*` | `input_checksums.csv`, `vermeulen_reactions_clean.csv`, `stage01_*.csv`, `01_metadata_forensics.md`, `metadata_forensics_report.json`, `fig0_stage01_input_forensics.png/.svg` | SHA-256 & magic-byte checks, deterministic recovery of `192` NTC `target=NaN` wells, `ALUsq` 45-cycle flagging, RDML/Sanger/RefSeq inventory. |
| **02** | `src/02_qpcr_miqe_pfaffl_audit.py` | `vermeulen_reactions_clean.csv`, curves, RDMLs, `stage02_gtex_ref_stability.csv` | `qpcr_efficiency.csv`, `qpcr_ref_stability.csv`, `qpcr_pfaffl_vs_ddct.csv`, `stage02_*.csv`, `02_hypothesis_audit_qpcr.md`, `fig1_qpcr_miqe_audit.png/.svg` | Dual-method Cq (Threshold vs. SDM), MIQE efficiency & NTC audit, `geNorm` (with/without `ALUsq`), `Pfaffl` vs. `2^(-ΔΔCt)`, 500-iter permutation null, RDML verification. |
| **03** | `src/03_sanger_ab1_forensics.py` | `data/raw/sanger/**/*.ab1`, `batch_example.xlsx`, `reference1.fasta` | `sanger_trace_qc.csv`, `sanger_heterozygous_peaks.csv`, `stage03_*.csv`, `03_hypothesis_audit_sanger.md`, `fig2_sanger_chromatogram_audit.png/.svg` | `FWO_1`-aware ABIF channel parsing, Mott trimming (`p=0.05`/`0.01`), IUPAC het-peak calling, indel phase-shift detection, Cas9 cut-site accuracy, `tracy` alignment, 4,000-shuffle null. |
| **04** | `src/04_primer_pseudogene_audit.py` | `data/refs/*`, `stage04_ensembl_mane_structures.json`, `stage04_gnomad_exonic_variants.csv` | `primer_thermo_qc.csv`, `primer_pseudogene_mismatches.csv`, `stage04_*.csv`, `04_hypothesis_audit_primers.md`, `fig3_primer_pseudogene_audit.png/.svg` | `primer3-py` thermo QC, GRCh38 `MANE Select` exon projection, `26`-junction scan, `9`-pair scorecard, `gnomAD v4` `3'`-5nt SNP audit, 500-draw random CDS null. |
| **05** | `src/05_build_report.py` | Outputs from Stages `01`–`04` | `hypothesis_audit_report.json/.md`, `fig4_wetlab_triage_summary.png/.svg`, `results/report.html` | Unified `bio-hypothesis-auditor` v3.0 report, cross-pillar triage summary figure, and standalone responsive HTML report. |
| **Audit** | `src/reconcile_numbers.py` | `src/`, `results/tables/`, `results/figures/`, `docs/`, `README.md`, `results/report.html` | `results/audits/reconciliation_audit.json`, `results/audits/reconciliation_audit.md` | **Audit-Runs-LAST** check verifying exact numeric parity, AST dependencies, links, SVG vector text, non-robust caveat compliance, and SHA-256 lock (`--strict`, `--verify-lock`). |

---

## 2. Zero-Trust Quality Gates

1. **`bio-metadata-forensics` (Stage `01`):** `BLOCKER = 0`, `MAJOR = 2`, `MINOR = 3` (`30/30` files OK, `192` NTC wells recovered).
2. **`bio-hypothesis-auditor` (Stages `02`–`05`):** All three pillar hypotheses (`H1`, `H2`, `H3`) evaluated with explicit counterfactual baselines and empirical null calibration (`ROBUST`); non-robust entities cataloged in `hypothesis_audit_report.json`.
3. **`bio-reviewer2-critic` (Post Stage `05`):** Isolated read-only 4-persona critic review, visual inspection of all 5 figures (`Fig 0`–`Fig 4`), and verified SHA-256 lock via `src/reconcile_numbers.py --verify-lock`.

---

## 3. Automated Tests (`pytest`)

- `tests/test_stage02_qpcr_math.py`: `7` tests (`efficiency_from_slope`, `pfaffl_ratio`, `interpolate_threshold_cq`, `genorm_stepwise`).
- `tests/test_stage03_sanger_math.py`: `5` tests (`mott_trim`, `call_iupac`, `detect_phase_shift`, `classify_trace`).
- `tests/test_stage04_primer_math.py`: `3` tests (`best_primer_binding`, `cdna_interval_to_grch38`, `audit_primer_pair_thermo`).
- `tests/test_stage05_report_integrity.py`: `4` tests (HTML assets, 5 PNG+SVG editable vector figure pairs, Stage 01–05 JSON `BLOCKER == 0`, pinned `requirements.txt`).
- Exact dependency pins (`==`) are locked in `requirements.txt` and verified inside Python `3.14.8`.
