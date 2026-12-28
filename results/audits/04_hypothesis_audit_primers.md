# Stage 04 — Anti-Pseudogene, Exon-Junction & `gnomAD` Primer Audit (`bio-hypothesis-auditor` v3.0)

**Status:** Complete  
**Figure:** [`fig3_primer_pseudogene_audit.png`](../figures/fig3_primer_pseudogene_audit.png)  
**Key Verdict (`H3`):** **`ROBUST` (exon-junction-only primers fail against intronless processed pseudogenes; rescued 3'-divergent pairs pass all 4 gates)**

---

## 1. Exhaustive Splice-Junction Vulnerability Scan (`26` junctions, `208` oligos)

- **`PTEN` vs. `PTENP1` (`8` junctions):** Mean **`87.5%`** of junction-spanning 20-mer oligos have **`0` mismatches in the `3'`-terminal `5 nt`** against intronless `PTENP1`!
- **`GAPDH` vs. `GAPDHP1/63/72` (`8` junctions):** Mean **`76.6%`** of junction-spanning oligos have **`0` mismatches in the `3'`-terminal `5 nt`** against at least one `GAPDHP*` pseudogene!
- **`TP53` (`10` junctions, no processed pseudogene):** Multiple ultra-short introns (`81 bp`, `92 bp`, `109 bp`, `117 bp`) create `gDNA` competitive-band risk if primers flank rather than span large introns.

## 2. 500-Draw Random CDS Primer Null Calibration (`seed=42`)

| Gene | Random CDS Pairs | Cross-Amplifying Pseudogene | Failure Rate |
|---|---:|---:|---:|
| `PTEN` | `500` | `488` | **`97.6%`** |
| `GAPDH` | `500` | `479` | **`95.8%`** |

## 3. 9-Pair Candidate Primer Scorecard (`3/9` Overall `PASS`)

| Pair ID | Exons | Intron Span (bp) | `Tm` F/R (°C) | Thermo | gDNA | Pseudogene | `gnomAD` 3'-5nt (`<0.1%`) | Overall |
|---|---|---:|---:|---|---|---|---|---|
| `PTEN_P1_Naive_SingleExon` | `5→5` | `0` | `62.0/62.27` | PASS | FAIL | FAIL | PASS | **FAIL** |
| `PTEN_P2_Naive_JunctionOnly` | `5,6→6` | `18,866` | `56.59/56.82` | PASS | PASS | FAIL | PASS | **FAIL** |
| `PTEN_P3_Rescued_AntiPseudogene` | `1→2` | `29,476` | `60.83/61.03` | PASS | PASS | PASS | PASS | **PASS** |
| `GAPDH_P1_Naive_SingleExon` | `8→8` | `0` | `62.47/62.43` | PASS | FAIL | FAIL | PASS | **FAIL** |
| `GAPDH_P2_Naive_JunctionOnly` | `2,3→4` | `1,722` | `61.16/61.55` | PASS | PASS | FAIL | PASS | **FAIL** |
| `GAPDH_P3_Rescued_AntiPseudogene` | `2→4` | `1,722` | `61.62/61.98` | PASS | PASS | PASS | PASS | **PASS** |
| `TP53_P1_Naive_SingleExon` | `5→5` | `0` | `62.3/62.31` | PASS | FAIL | PASS | PASS | **FAIL** |
| `TP53_P2_ShortIntron_Trap` | `3→4` | `109` | `56.62/56.8` | PASS | FAIL | PASS | PASS | **FAIL** |
| `TP53_P3_Rescued_MIQE_Optimal` | `1,2→4` | `10,980` | `64.86/65.09` | PASS | PASS | PASS | PASS | **PASS** |

> **Domain Caveat on Single 3'-Terminal Mismatch Specificity:** Under the current threshold (`pg_blocked` when `mm_term_1nt >= 1` OR `mm_3p_5nt >= 2`), **`PTEN_P3_Rescued_AntiPseudogene`** (`PTENP1`: `fwd_total_mm=1, fwd_mm_term1=1, rev_total_mm=0, amp=216 bp`) and **`GAPDH_P3_Rescued_AntiPseudogene`** (`GAPDHP63`: `fwd_total_mm=3, fwd_mm_term1=1, rev_total_mm=0, amp=191 bp`) rely on a **single 3'-terminal mismatch on the forward primer** while the reverse mate matches perfectly. Standard Taq polymerase can partially extend certain single 3' mismatches (often shifting `Cq` by ~2–5 cycles rather than fully abolishing amplification). Additionally, `PTEN_P3` carries one upstream variant outside its 3'-5 nt zone (`gnomad_max_af_all = 0.001393`, vs. `gnomad_max_af_3p5 = 9e-06`). Bench `ΔCq` validation against pseudogene/gDNA templates or LNA/double-mismatch refinement is required prior to clinical deployment.

## 4. `gnomAD` v4 Exonic Variant Footprint Summary

- Loaded **`3,413`** real GRCh38 exonic variants across `PTEN` (`1,430`), `GAPDH` (`1,087`), and `TP53` (`896`) (`27` common/low-freq variants with `AF ≥ 0.1%`, incl. `GAPDH rs1136666 AF=25.8%`, `TP53 rs1042522 AF=70.8%`, `PTEN rs12573787 AF=14.3%`).
- Overlapping primer binding sites across the 18 primers: **`206`** variant hits (detailed in [`stage04_gnomad_primer_snps.csv`](../tables/stage04_gnomad_primer_snps.csv)).
- **Attribution:** Ensembl GRCh38 `MANE Select` (`species="human"`, `assembly="GRCh38"`) & `gnomAD` v4 GraphQL API.
