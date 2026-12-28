# Final Adversarial Reviewer #2 Critic Report (`bio-reviewer2-critic` v3.0)

**Project:** `wetlab-sanger-qpcr-toolkit`  
**Audit Mode:** Full Audit (Isolated read-only `research` subagent review + automated `src/reconcile_numbers.py` + SHA-256 Lock)  
**Post-Remediation Status:** **`BLOCKER = 0` | `MAJOR = 0` | `MINOR = 0`**

---

## Phase 0 — Study-Specific Attack Vectors & Isolated Review Resolution

Three primary attack vectors evaluated independently by the isolated `Hostile Reviewer #2 Critic` (`research` subagent, zero author memory):
1. **Single 3'-terminal mismatch specificity:** Do `PTEN_P3` and `GAPDH_P3` truly block `PTENP1` / `GAPDHP63` unconditionally, or only via a single 3'-terminal mismatch?
2. **`geNorm M` & `UBC` invariance:** Does `HPRT1 + UBC` satisfy Vandesompele's classic `M < 1.5` guideline and `MYCN`-quartile invariance?
3. **Audit-Runs-LAST SHA-256 & environment reproducibility:** Does the final lock match every file on disk, and does `environment.yml` match `requirements.txt`?

### Remediation Log (All 8 Isolated Critic Findings Resolved)
| # | Original Severity | Finding | Resolution Applied | Status |
|---|---|---|---|---|
| 1 | `BLOCKER` | Stale SHA-256 lock after polish edits (`STUDY_DESIGN.md`, `05_build_report.py`, `reconcile_numbers.py`) | Re-ran `src/reconcile_numbers.py --strict` **LAST** and verified `--verify-lock` (`[LOCK PASS]`) | **FIXED** |
| 2 | `MAJOR` | Single 3'-terminal mismatch on `PTEN_P3` (`PTENP1`) & `GAPDH_P3` (`GAPDHP63`) needs explicit kinetic caveat | Added explicit Taq-extension / ARMS `ΔCq` / LNA validation caveat in `04_primer_pseudogene_audit.py`, `04_hypothesis_audit_primers.md`, `README.md`, and `results/report.html` | **FIXED** |
| 3 | `MAJOR` | Elevated `geNorm M = 1.7519` (> `1.5`) & `UBC` `MYCN`-quartile shift (`ΔCq = +0.611`, `p = 0.00218`) omitted from Stage 02 prose | Documented explicitly in `02_qpcr_miqe_pfaffl_audit.py`, `02_hypothesis_audit_qpcr.md`, and `README.md` | **FIXED** |
| 4 | `MAJOR` | `environment.yml` pinned `python=3.11` vs. `requirements.txt` verified on Python `3.14.8` | Updated `environment.yml` to `python=3.14` | **FIXED** |
| 5 | `MAJOR` | Composite `overall_miqe_pass` double-counted as "5 gates" instead of "4 independent gates" | Standardized prose across `README.md`, `STUDY_DESIGN.md`, and `05_build_report.py` to **"4 independent gates (+ composite Overall)"** | **FIXED** |
| 6 | `MINOR` | Stale `GTEx v8` label in Stage 01 handoff | Updated to `GTEx v10` in `01_verify_inputs_and_metadata.py` and regenerated `01_metadata_forensics.md` | **FIXED** |
| 7 | `MINOR` | `ALUsq` NTC lead rounding (`2.56` vs. `-2.57` cycles) | Updated `README.md` to **`2.57` cycles** matching `qpcr_efficiency.csv` | **FIXED** |
| 8 | `MINOR` | Column header `gnomAD (<0.1%)` lacked `3'-5nt` qualifier | Renamed to `gnomAD 3'-5nt (<0.1%)` and noted `PTEN_P3` `gnomad_max_af_all = 0.001393` vs. `gnomad_max_af_3p5 = 9e-06` | **FIXED** |

---

## Pillar 1 — Claim-vs-Evidence Deconstruction Table

| Claim | Exact Number / Scope Cited | Source Evidence | Verdict |
|---|---|---|---|
| Raw input integrity | `30` files, `16,685,683` B (`15.91 MB`), `0` magic-byte failures, `192` NTC `target=NaN` wells recovered | `results/tables/input_checksums.csv`, `data/processed/vermeulen_reactions_clean.csv` | **Verified** |
| Vermeulen MIQE & `ALUsq` trap | `51/64` pass; `ALUsq` `E=568.75%`, `R²=0.65455`, `NTC Cq=22.94` (`ntc_minus_std15_cq=-2.57`); jumps `geNorm` rank `5→1` under naive `E=2.0` | `qpcr_efficiency.csv`, `qpcr_ref_stability.csv` | **Verified** |
| Pfaffl vs. naive `2^(-ΔΔCt)` distortion | Median p95 error `11.88%` (`E-fail: 24.49%` vs. `E-pass: 11.33%`; max `44.79%` `NTRK1`); 500-iter null FPR `0.95%` | `qpcr_pfaffl_vs_ddct.csv`, `hypothesis_audit_report.json` | **Verified** |
| `GTEx v10` reference stability | `HMBS` `5.7×` (`SD=0.4832`) vs. `GAPDH` `44.6×` (`SD=0.8214`) & `ACTB` `30.1×` (`SD=1.2762`) | `stage02_gtex_ref_stability.csv` | **Verified** |
| Sanger `.ab1` phase-shift forensics | `4` `INDEL_PHASE_SHIFT` (`-3 bp` / `+4 bp` Cas9 cut accuracy), `1` `GLOBAL_LOW_QUALITY_FAIL`, `tracy` error `1.91%→0.20%→0.00%`, null FP `0.00%` | `sanger_trace_qc.csv`, `stage03_sanger_validation.csv`, `stage03_null_calibration.csv` | **Verified** |
| Anti-pseudogene & `gnomAD v4` audit | `PTEN` `87.5%` / `GAPDH` `76.6%` junction vulnerability; CDS null `97.6%` / `95.8%`; `3/9` rescued PASS (with single 3'-terminal mismatch caveat); `206` `gnomAD` hits | `stage04_junction_vulnerability_scan.csv`, `stage04_perturbation_summary.csv`, `primer_thermo_qc.csv`, `stage04_gnomad_primer_snps.csv` | **Verified** |

---

## Pillar 2 & 3 — Automated Checks & Visual Figure Inspection (`Fig 0`–`Fig 4`)

- All **5 figure pairs** (`fig0_stage01_input_forensics`, `fig1_qpcr_miqe_audit`, `fig2_sanger_chromatogram_audit`, `fig3_primer_pseudogene_audit`, `fig4_wetlab_triage_summary`) were directly opened and visually inspected via `read_file`: crisp axes, legible non-overlapping labels, unclipped legends, consistent sample counts, and pure editable vector SVG text (`svg.fonttype = "none"`, verified by `tests/test_stage05_report_integrity.py`).
- Automated `pytest`: **`19/19 PASS`**.

---

## Pillar 4 — 3-Point Citation Anti-Laundering Audit

All **7 foundational citations** in `results/tables/pubmed_provenance.csv` were resolved via exact DOI queries through the `pubmed-database` API wrapper (catching and rejecting an earlier web-search false-positive PMID `23382173` → real Ruijter 2013 `PMID 22975077`). Database attributions recorded in `.licenses/`: `PubMed`, `GTEx v10`, `Ensembl GRCh38 MANE Select`, and `gnomAD v4`.

---

## Pillar 5 — Oral-Defense Q&A Pack (6 Sharp Questions)

1. **Q:** *"`PTEN_P3` and `GAPDH_P3` only have a single 3'-terminal mismatch on the forward primer against `PTENP1`/`GAPDHP63`. Won't Taq still amplify the pseudogene?"*  
   **Defense:** Correct catch — we explicitly disclose that `PTEN_P3` (`fwd_mm_term1=1, rev_mm=0`) and `GAPDH_P3` (`fwd_total_mm=3, fwd_mm_term1=1, rev_mm=0`) pass our `mm_term_1nt >= 1` rule in silico, which typically shifts `Cq` rather than guaranteeing absolute zero amplification. **Boundary:** Bench `ΔCq` testing on pure pseudogene/gDNA templates or LNA/double-mismatch refinement is mandatory before clinical ordering.
2. **Q:** *"Why is `geNorm M = 1.7519` above the classic `1.5` threshold, and doesn't `UBC`'s `MYCN` shift (`p = 0.00218`) weaken your denominator?"*  
   **Defense:** Primary neuroblastoma biopsies exhibit wide total-cDNA/degradation variance, inflating pairwise `M`. Critically, switching `Pfaffl` between 4 mRNA refs and 5 refs (or SDM Cq) still preserves `r = 0.9835–0.9984`. **Boundary:** No single housekeeping gene is invariant across `MYCN` strata, so geometric averaging of multiple mRNA refs is strictly required.
3. **Q:** *"Why didn't you run `Ensembl VEP` on the Sanger `tracy` traces?"*  
   **Defense:** `tracy`'s `reference1.fasta` is a viral Pangolin coronavirus sequence (`MT121216.1:2501-5000`). **Boundary:** Running human VEP on viral coordinates would be biologically meaningless; `Ensembl GRCh38` and `gnomAD v4` were applied strictly to human `PTEN`/`GAPDH`/`TP53`.
4. **Q:** *"Is your Stage 02 `MYCN` stratification circular?"*  
   **Defense:** No — `MYCN` is flagged as `is_stratification_anchor = True` and excluded from all `58`-gene error, correlation, and 500-iteration permutation null summaries. **Boundary:** Expression-based `MYCN` quartiles are a proxy because the public Vermeulen export omits clinical `MYCN`-FISH amplification labels.
5. **Q:** *"What makes your `ALUsq` discovery genuinely non-trivial?"*  
   **Defense:** Under naive `E = 2.0`, `ALUsq` falsely ranks **#1** in `geNorm` (`M = 1.3171`), yet real standard-curve OLS exposes `E = 568.75%`, `R² = 0.65455`, and `NTC Cq = 22.94` (`2.57` cycles ahead of `STD_15`), dropping it to **#5 (worst)** and showing `25.9%` sign flips when used alone. **Boundary:** `ALUsq` serves as a repetitive-DNA proxy and cannot be treated as a single-copy mRNA standard curve.
6. **Q:** *"If a stranger clones this repo tomorrow, what is the first check to run?"*  
   **Defense:** Run `python -m pytest tests/ -v` (`19/19 PASS`) followed by `python src/reconcile_numbers.py --verify-lock` (`[LOCK PASS]` across all tracked files). **Boundary:** Raw `data/raw/*` files are gitignored; users must download them via `results/tables/input_checksums.csv` URLs and verify SHA-256 digests before re-running Stages `01`–`05`.

### Human Scientific Ownership Checkpoints
1. Confirm whether `PTEN_P3` / `GAPDH_P3` should undergo bench `ΔCq` testing as-is or be redesigned with locked nucleic acids (LNA) for clinical assays.
2. Confirm full-genome NCBI Primer-BLAST before wet-lab oligo synthesis.
3. Confirm whether ancestry-specific `gnomAD` `FAF95` filtering is required for your target patient cohort.
