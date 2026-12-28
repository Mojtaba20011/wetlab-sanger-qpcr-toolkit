# Stage 02 — RT-qPCR MIQE, Pfaffl & geNorm Hypothesis Audit (`bio-hypothesis-auditor` v3.0)

**Status:** Complete  
**Figure:** [`fig1_qpcr_miqe_audit.png`](../figures/fig1_qpcr_miqe_audit.png)  
**Key Verdict (`H1`):** **`ROBUST` (core efficiency-distortion finding confirmed across all counterfactuals)**

---

## Phase 0 — Hypothesis Card

1. **Claim–Baseline–Falsification Triplet:** Naive `2^(-ΔΔCt)` assuming `E = 100%` introduces systematic relative-quantification error in genes with real standard-curve efficiency outside `[90%, 110%]` compared against **Pfaffl (2001)** efficiency-corrected multi-reference normalization. *Falsified if* `95th-percentile % error` stays `< 10%` across efficiency-failing targets or if `geNorm`/SDM flips direction.
2. **Causal / Information-Flow Map:** `input_cDNA_copies` → `fluorescence_curve` → `Cq_extraction (Threshold vs. SDM)` → `E_standard_curve` → `normalized_expression`. Potential confounders: `NTC primer-dimer`, `ALUsq repetitive normalizer`, and `MYCN stratification circularity` (resolved by excluding `MYCN` from all non-anchor summaries).
3. **Load-Bearing Assumptions Stress-Tested:** (1) Threshold vs. SDM Cq extraction; (2) `E = 2.0` vs. real OLS `E`; (3) Including vs. excluding repetitive `ALUsq` in `geNorm`; (4) Single-ref `ALUsq` vs. 4-mRNA-ref geometric mean; (5) 500-iteration label-permutation null test.

---

## 1. MIQE Standard-Curve & NTC Forensics (`n = 64` targets)

- **Overall MIQE Pass (`90% ≤ E ≤ 110%`, `R² ≥ 0.99`, `ntc_status != NTC_FAIL`):** **`51 / 64`**
- **Efficiency out of `[90%, 110%]`:** `8 / 64`
- **Linearity `R² < 0.99`:** `3 / 64`
- **NTC Forensic Resolution:** `NTC_CLEAN = 50` | `NTC_LATE_WARN (ΔCq ≥ 5 or Cq ≥ 38) = 8` | `NTC_FAIL = 6`
- **Dual-Method Cq Agreement (Threshold vs. SDM):** Pearson `r = 0.9981`, median `|ΔCq| = 2.3273` cycles.

## 2. Pfaffl vs. Naive `2^(-ΔΔCt)` Quantification Distortion (`n = 58` non-anchor TOIs, `N = 366` samples)

- **Median 95th-percentile `|% Error|` across all 58 TOIs:** **`11.88%`** (max: **`44.79%`** in **`NTRK1`**)
- **E-pass genes (`90–110%`) median p95 error:** `11.33%` vs. **E-fail genes:** `24.49%`

### Counterfactual Perturbation Matrix

| Counterfactual Model | n Genes | Pearson `r` vs. Pfaffl | Spearman `ρ` | Median `|Δlog₂FC|` | Max `|Δlog₂FC|` | Sign Concordance |
|---|---:|---:|---:|---:|---:|---:|
| Naive 2^-ddCt (4 mRNA refs, E=2.0) | 58 | `0.9987` | `0.9965` | `0.0293` | `0.2772` | `98.3%` |
| Naive 2^-ddCt (ALUsq only, E=2.0) | 58 | `0.9599` | `0.9161` | `0.4558` | `1.6416` | `74.1%` |
| Pfaffl (5 refs incl. ALUsq) | 58 | `0.9835` | `0.9673` | `0.1961` | `0.7375` | `84.5%` |
| Pfaffl (SDM Cq, 4 mRNA refs) | 58 | `0.9984` | `0.9946` | `0.0447` | `0.1782` | `98.3%` |

### Null Calibration (500-Iteration Label Permutation, `seed=42`)
- **Median `|log₂FC_null|`:** `0.2254` (95th percentile: `0.3203`)
- **Null false-positive rate at `|t| ≥ 2.58` (`p < 0.01`):** `0.95%` (well-calibrated!)

## 3. Vermeulen `geNorm` Stability & `MYCN`-Quartile Confounding Check

> **Domain Caveat:** In this heterogeneous neuroblastoma cohort, the top `geNorm` mRNA pair (`HPRT1` + `UBC`) yields **`M = 1.7519`** (above Vandesompele et al. 2002's classic `M = 1.5` guideline for homogeneous tissues), and **`UBC`** shifts mildly between `MYCN`-high and `MYCN`-low quartiles (`ΔCq = +0.611`, Mann-Whitney `p = 0.00218`). `ALUsq` fails both `geNorm` (`rank 5`, `M = 2.9154` with real efficiency) and `MYCN` invariance (`ΔCq = -0.329`, `p = 0.03835`). Multi-reference geometric averaging (never single-gene normalization) is therefore mandatory.

## 4. GTEx v10 54-Tissue Baseline Stability Cross-Validation

| Gene | Role | Median TPM | `log₂(TPM+1)` SD | `log₂(TPM+1)` CV | Max/Min Ratio | Top Tissue |
|---|---|---:|---:|---:|---:|---|
| `HMBS` | Vermeulen_mRNA_ref | `8.42` | `0.4832` | `0.1498` | `5.7×` | `Cells_EBV-transformed_lymphocytes` |
| `SDHA` | Vermeulen_mRNA_ref | `89.12` | `0.6217` | `0.0966` | `9.7×` | `Heart_Left_Ventricle` |
| `UBC` | Vermeulen_mRNA_ref | `300.41` | `0.7064` | `0.0864` | `8.0×` | `Cervix_Ectocervix` |
| `HPRT1` | Vermeulen_mRNA_ref | `25.10` | `0.8133` | `0.1665` | `11.2×` | `Cells_EBV-transformed_lymphocytes` |
| `GAPDH` | Classic_ref | `1481.90` | `0.8214` | `0.0776` | `44.6×` | `Cells_EBV-transformed_lymphocytes` |
| `PTEN` | Pillar3_target | `20.76` | `0.8267` | `0.1852` | `7.3×` | `Cells_EBV-transformed_lymphocytes` |
| `TP53` | Pillar3_target | `14.86` | `1.1681` | `0.3151` | `38.0×` | `Cells_EBV-transformed_lymphocytes` |
| `ACTB` | Classic_ref | `1481.37` | `1.2762` | `0.1198` | `30.1×` | `Cells_EBV-transformed_lymphocytes` |

## 5. Official RDML Multi-Instrument Verification

| File | Assay / Instrument | Key Metric | QC / NTC | Verdict |
|---|---|---|---|---|
| `stepone_std.rdml` | StepOne RNase P (5-pt STD) | `slope=-3.477, E=93.9%, R²=0.9995` | NTC Cq=[40.0, 40.0, 40.0] | **PASS** |
| `BioRad_qPCR_melt.rdml` | Bio-Rad EvaGreen Melt Curve | `single_peaks=1/24, Tm=57.00±6.78°C` | H2O NTC plotted in Fig 1D | **WARN_MULTIPEAK** |
| `QPCRCourseApril2015_plate_1_.rdml` | QPCRCourse (SCX/ANF/cTNI/GAPDH/HPRT) | `n=17, r(GAPDH,HPRT)=0.034, SD(ΔCq)=4.28` | 34 unkn samples, no NTC tag | **WARN_REF_DRIFT** |
| `lc96_bACTXY.rdml` | LightCycler 96 4-plex (bACT/X/Y/IPC) | `96 reactions, 19,200 raw fluorescence points` | 5 STD + 6 unkn + 1 NTP | **PASS_INFO** |
