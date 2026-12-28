# Stage 03 — Sanger `.ab1` Chromatogram Forensics Audit (`bio-hypothesis-auditor` v3.0)

**Status:** Complete  
**Figure:** [`fig2_sanger_chromatogram_audit.png`](../figures/fig2_sanger_chromatogram_audit.png)  
**Key Verdict (`H2`):** **`ROBUST` (cleanly separates real indel phase-shifts from global low-quality failure)**

---

## Phase 0 — Hypothesis Card

1. **Claim–Baseline–Falsification Triplet:** Combining **Mott trimming** + **upstream-plateau phase-shift detection** separates genuine heterozygous indel phase-shifts from global low-quality sequencing failure, outperforming naive median-Phred QC (`Qmed < 25 => FAIL`). *Falsified if* `low_quality_control.ab1` is misclassified as `INDEL_PHASE_SHIFT`, if edited traces fail to localize near the Cas9 cut site, or if permutation null shows inflated false positives.
2. **Causal / Information-Flow Map:** `raw_ab1_trace (DATA9-12)` → `peak_ratio + PCON2_Q` → `Mott_trim` & `changepoint_detection` → `forensic_class`. Confounder: both real heterozygous indels and failed capillary runs lower median Phred Q; only real indels exhibit a **clean high-Q upstream plateau** before the abrupt double-peak step.
3. **Counterfactual Perturbations:** (a) Naive `Qmed < 25` QC vs. 4-class forensic classifier; (b) `het_thresh` `0.20` / `0.25` / `0.33`; (c) Mott cutoff `p=0.05` vs. `p=0.01`; (d) 500-iteration within-trace permutation null calibration.

---

## 1. All-8 `.ab1` Trace Forensic Classification

| File | Len (bp) | Raw `Q_med` | Mott `p=0.05` Ret. | Het Peaks (`≥0.25`) | Upst. `Q` | `Δr` (2nd Peak) | CP (bp) | Null `p` | Forensic Class |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `donor_example_control.ab1` | `679` | `62` | `94.8%` | `1` | `60.0` | `+0.014` | `582` | `0.9800` | **CLEAN_WT_OR_HOMOZYGOUS** |
| `good_example_control.ab1` | `330` | `59` | `97.3%` | `1` | `58.0` | `+0.009` | `246` | `0.8323` | **CLEAN_WT_OR_HOMOZYGOUS** |
| `low_quality_control.ab1` | `797` | `18` | `63.0%` | `559` | `20.5` | `+0.197` | `713` | `0.0020` | **GLOBAL_LOW_QUALITY_FAIL** |
| `donor_example_knockin.ab1` | `694` | `17` | `69.7%` | `381` | `52.1` | `+0.585` | `223` | `0.0020` | **INDEL_PHASE_SHIFT** |
| `good_example_edited.ab1` | `333` | `46` | `78.4%` | `74` | `50.8` | `+0.422` | `234` | `0.0020` | **INDEL_PHASE_SHIFT** |
| `heterozygous.ab1` | `605` | `14` | `30.4%` | `291` | `34.2` | `+0.516` | `208` | `0.0020` | **INDEL_PHASE_SHIFT** |
| `input1_r.ab1` | `1125` | `58` | `90.5%` | `173` | `52.2` | `+0.394` | `1037` | `0.0020` | **INDEL_PHASE_SHIFT** |
| `input1_f.ab1` | `1141` | `44` | `87.8%` | `300` | `44.3` | `+0.359` | `1023` | `0.0020` | **MIXED_OR_TRAILING_NOISE** |

- **Naive `Qmed < 25` QC Trap Caught:** Naive filtering falsely discards **`donor_example_knockin.ab1, heterozygous.ab1`** as low-quality failures even though they contain textbook clean upstream plateaus transitioning abruptly into heterozygous double peaks!
- **Permutation Null Calibration (`500` shuffles/trace, `seed=42`):** Max false-positive `INDEL_PHASE_SHIFT` rate across all 8 traces = **`0.00%`**.

## 2. Synthego ICE Ground-Truth Cas9 Cut-Site Verification

| Edited Trace | sgRNA Guide (20 nt) | True SpCas9 Cut | Detected CP | Offset |
|---|---|---:|---:|---:|
| `good_example_edited.ab1` | `CCAGAGGCTGATGCTCACCA` (`-`) | `237` bp | `234` bp | **`-3 bp`** |
| `donor_example_knockin.ab1` | `AAGTGCAGCTCGTCCGGCGT` (`-`) | `219` bp | `223` bp | **`+4 bp`** |

## 3. Galaxy `tracy` Reference Alignment (`MT121216.1:2501-5000`, viral)

| Trace | Trimming Mode | Strand | Aligned (bp) | Mismatches | Indels | Identity % | Error Rate % |
|---|---|---|---:|---:|---:|---:|---:|
| `input1_f.ab1` | `raw_untrimmed` | `+` | `1152` | `5` | `17` | `98.09%` | `1.91%` |
| `input1_f.ab1` | `mott_p0.05` | `+` | `1004` | `0` | `2` | `99.80%` | `0.20%` |
| `input1_f.ab1` | `mott_p0.01` | `+` | `840` | `0` | `0` | `100.00%` | `0.00%` |
| `input1_r.ab1` | `raw_untrimmed` | `-` | `1123` | `0` | `6` | `99.47%` | `0.53%` |
| `input1_r.ab1` | `mott_p0.05` | `-` | `1019` | `0` | `1` | `99.90%` | `0.10%` |
| `input1_r.ab1` | `mott_p0.01` | `-` | `990` | `0` | `0` | `100.00%` | `0.00%` |

> _Note: `reference1.fasta` is a viral Pangolin coronavirus sequence (`MT121216.1`); human `Ensembl VEP` and `gnomAD` population variant auditing are intentionally reserved for the human `PTEN`/`PTENP1`, `GAPDH`/`GAPDHP*`, and `TP53` loci in **Stage 04**._
