# Unified Hypothesis Audit Report (`bio-hypothesis-auditor` v3.0)

**Consolidated Severity Counts:** `BLOCKER=0` | `MAJOR=1` | `MINOR=2`

## Pillar-Level Verdicts
| Hypothesis | Pillar | Verdict | Primary Counterfactual Evidence |
|---|---|---|---|
| `H1` | RT-qPCR MIQE / Pfaffl / geNorm | **`ROBUST`** | `MIQE pass = 51/64`; `E-fail` median p95 error `24.49%` vs. `E-pass` `11.33%`; 500-iter null FPR `0.95%` |
| `H2` | Sanger `.ab1` Phase-Shift Forensics | **`ROBUST`** | Separates `4` `INDEL_PHASE_SHIFT` from `low_quality_control.ab1` (`GLOBAL_LOW_QUALITY_FAIL`); Cas9 cut offsets `-3 bp` / `+4 bp`; 4,000-shuffle null FP `0.00%` |
| `H3` | Anti-Pseudogene & `gnomAD` Primer Audit | **`ROBUST`** | `PTEN` junction vulnerability `87.5%`, `GAPDH` `76.6%`; `3/9` rescued pairs pass all 4 independent gates (single 3'-terminal mismatch caveat noted for `PTEN_P3`/`GAPDH_P3`) |

## Non-Robust Entities (Explicit Caveat Register)
| Entity ID | Pillar | Verdict | Reason |
|---|---|---|---|
| `ALUsq` | H1_qPCR | `ARTIFACT_OR_CONFOUNDED` | E=568.75%, R2=0.65455, NTC_FAIL |
| `CAMTA1` | H1_qPCR | `FRAGILE` | E=86.85%, R2=0.99668, NTC_LATE_WARN |
| `CDKN3` | H1_qPCR | `FRAGILE` | E=87.31%, R2=0.99825, NTC_CLEAN |
| `TYMS` | H1_qPCR | `FRAGILE` | E=87.38%, R2=0.99809, NTC_LATE_WARN |
| `PMP22` | H1_qPCR | `FRAGILE` | E=87.89%, R2=0.99667, NTC_CLEAN |
| `NTRK1` | H1_qPCR | `FRAGILE` | E=88.16%, R2=0.9982, NTC_CLEAN |
| `MCM2` | H1_qPCR | `ARTIFACT_OR_CONFOUNDED` | E=88.86%, R2=0.99342, NTC_FAIL |
| `BIRC5` | H1_qPCR | `FRAGILE` | E=89.04%, R2=0.98907, NTC_CLEAN |
| `DPYSL3` | H1_qPCR | `ARTIFACT_OR_CONFOUNDED` | E=91.88%, R2=0.99879, NTC_FAIL |
| `PAICS` | H1_qPCR | `ARTIFACT_OR_CONFOUNDED` | E=92.03%, R2=0.9972, NTC_FAIL |
| `MAP2K4` | H1_qPCR | `ARTIFACT_OR_CONFOUNDED` | E=92.7%, R2=0.99681, NTC_FAIL |
| `PRDM2` | H1_qPCR | `FRAGILE` | E=95.75%, R2=0.98642, NTC_LATE_WARN |
| `NM23A` | H1_qPCR | `ARTIFACT_OR_CONFOUNDED` | E=100.88%, R2=0.99118, NTC_FAIL |
| `low_quality_control.ab1` | H2_Sanger | `ARTIFACT_OR_CONFOUNDED` | GLOBAL_LOW_QUALITY_FAIL |
| `input1_f.ab1` | H2_Sanger | `FRAGILE` | MIXED_OR_TRAILING_NOISE |
| `PTEN_P1_Naive_SingleExon` | H3_Primer | `ARTIFACT_OR_CONFOUNDED` | gdna=False, pg=False, gnomad=True |
| `PTEN_P2_Naive_JunctionOnly` | H3_Primer | `ARTIFACT_OR_CONFOUNDED` | gdna=True, pg=False, gnomad=True |
| `GAPDH_P1_Naive_SingleExon` | H3_Primer | `ARTIFACT_OR_CONFOUNDED` | gdna=False, pg=False, gnomad=True |
| `GAPDH_P2_Naive_JunctionOnly` | H3_Primer | `ARTIFACT_OR_CONFOUNDED` | gdna=True, pg=False, gnomad=True |
| `TP53_P1_Naive_SingleExon` | H3_Primer | `ARTIFACT_OR_CONFOUNDED` | gdna=False, pg=True, gnomad=True |
| `TP53_P2_ShortIntron_Trap` | H3_Primer | `ARTIFACT_OR_CONFOUNDED` | gdna=False, pg=True, gnomad=True |

## Untested Space & Blind Spots
- Vermeulen raw data provides fluorescence curves without per-patient clinical outcome/age/MYCN covariates, so Stage 02 evaluates technical MIQE/Pfaffl/geNorm performance rather than clinical survival.
- Sanger .ab1 traces come from public benchmark kits (Synthego ICE, sangerseqR, Galaxy tracy) rather than matched PTEN/GAPDH clinical amplicons; Pillar 2 & Pillar 3 are intentionally decoupled.
- No-RT (minus reverse-transcriptase) controls are not annotated inside the Vermeulen plate table; gDNA contamination is audited conceptually in Pillar 3 via exon-spanning primer checks.
- Exact same-plate well swaps among unknown neuroblastoma cDNA samples (n=366) cannot be detected from SYBR fluorescence alone without orthogonal SNP/sample fingerprinting.
- No per-patient clinical survival/MYCN-FISH status labels accompany the raw Vermeulen fluorescence export; MYCN quartiles are an expression proxy.
- GTEx v10 reflects non-diseased adult tissues rather than pediatric neuroblastoma tumor biology.
- No-RT controls are absent from the Vermeulen plates; genomic DNA exclusion is audited in Stage 04 via exon-spanning primer checks.
- Galaxy tracy reference1.fasta is viral (MT121216.1, Pangolin coronavirus), so human Ensembl VEP annotation is intentionally reserved for Stage 04 human genes (PTEN/GAPDH/TP53).
- Full multi-allele ICE/TIDE linear-regression deconvolution into exact indel percentage histograms is beyond the Phase-Shift forensic gate.
- Sanger traces are public benchmark files rather than matched PTEN/GAPDH clinical amplicons (explicitly separated from Pillar 3).
- Local specificity checks covered RefSeq PTEN/PTENP1 and GAPDH/GAPDHP1/63/72; full-genome NCBI Primer-BLAST should be run once before ordering wet-lab oligos.
- gnomAD AF represents global allele frequency; ancestry-stratified FAF95 checks are recommended for population-specific clinical cohorts.
