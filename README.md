# Wet-Lab Sanger & RT-qPCR Forensic Toolkit (`wetlab-sanger-qpcr-toolkit`)

![Status](https://img.shields.io/badge/Status-Complete%20%26%20Self--Audited-009E73)
![MIQE](https://img.shields.io/badge/qPCR-MIQE%20%7C%20Pfaffl%20%7C%20geNorm-0072B2)
![Sanger](https://img.shields.io/badge/Sanger-.ab1%20%7C%20Mott%20%7C%20Indel%20Phase--Shift-805AD5)
![Primers](https://img.shields.io/badge/Primers-Anti--Pseudogene%20%7C%20gnomAD%20v4-D97706)
![Tests](https://img.shields.io/badge/pytest-19%2F19%20Passing-2F855A)
![License](https://img.shields.io/badge/License-MIT-lightgrey)

An audit-first, MIQE-compliant Python toolkit validating the three wet-lab pillars that routinely break downstream confirmation of bulk RNA-seq and clinical variant studies: **(1) RT-qPCR (`MIQE`, `Pfaffl`, `geNorm`, `RDML`)**, **(2) Sanger `.ab1` chromatogram forensics (`Mott` trimming, heterozygous double peaks, `indel` phase-shift detection)**, and **(3) anti-pseudogene & `gnomAD v4` allelic-dropout primer auditing (`PTEN`/`PTENP1`, `GAPDH`/`GAPDHP*`, `TP53`)**.

Every result, figure, table, and standalone HTML report is 100% reproduced from **`30` checksum-locked public files (`16,685,683` bytes / `15.91 MB`)**, cross-validated against **GTEx v10** (54 human tissues), **Ensembl GRCh38 `MANE Select`**, **gnomAD v4** (`3,413` exonic variants), and **PubMed** (`7` DOI-verified primary citations), and protected by an **Audit-Runs-LAST SHA-256 reconciliation lock**.

---

## The "10% Biological & Technical Insight" — 6 Silent Wet-Lab Pitfalls Caught

1. **Silent `NTC` Inner-Join Loss in Vermeulen/Ruijter (`192` Wells):** In `ramiromagno/vermeulen`, all **`192` NTC (`water`) wells** (`64` plates × `3` wells: `P20/P22/P24`) carry `target = NaN` in `reactions.csv.gz`. A naive inner join against `targets.csv.gz` silently drops **100% of NTC controls** with exit code `0`. Deterministic recovery from `plate` (`0` mismatches across `24,384` non-NTC wells) preserves all `24,576` reactions, and explicitly identifies **`ALUsq`** as the sole `45`-cycle plate (`384 × 5 = 1,920` row difference).
2. **`ALUsq` Jumps to `geNorm` Rank #1 Under Naive `E = 2.0`:** Under real standard-curve OLS efficiency, repetitive normalizer **`ALUsq`** fails catastrophically (**`E = 568.75%`**, **`R² = 0.65455`**, **`NTC Cq = 22.94`** — amplifying `2.57` cycles earlier than `STD_15`, `ntc_minus_std15_cq = -2.57`) and is **eliminated first** by `geNorm` (`rank 5`, `M = 2.9154`). Under the naive `E = 2.0` assumption, `ALUsq` falsely climbs to **`geNorm` rank #1 (`M = 1.3171`)** — and `ALUsq`-only `2^(-ΔΔCt)` flips **`25.9%`** of gene fold-change signs (`74.1%` sign concordance vs. Pfaffl). *(Domain note: even the top mRNA pair `HPRT1`+`UBC` shows `M = 1.7519 > 1.5` in heterogeneous tumors, and `UBC` shifts mildly across `MYCN` quartiles [`ΔCq = +0.611`, `p = 0.00218`], reinforcing multi-reference geometric averaging.)*
3. **`GAPDH` Appears Stable by CV Only Because of High Abundance (`GTEx v10`):** Across 54 non-diseased human tissues, classic **`GAPDH`** shows a **`44.6×`** max/min dynamic range (`median = 1,481.90 TPM`, `SD = 0.8214`) and **`ACTB`** spans **`30.1×`** (`SD = 1.2762`), whereas Vermeulen mRNA references **`HMBS` (`5.7×`, `SD = 0.4832`)**, **`UBC` (`8.0×`, `SD = 0.7064`)**, **`SDHA` (`9.7×`, `SD = 0.6217`)**, and **`HPRT1` (`11.2×`, `SD = 0.8133`)** are substantially tighter.
4. **Naive Sanger `Q_med < 25` QC Discards Real Heterozygous Indels:** Median-Phred filtering falsely rejects **`donor_example_knockin.ab1`** (`Q_med = 17`) and **`heterozygous.ab1`** (`Q_med = 14`) alongside truly failed **`low_quality_control.ab1`** (`Q_med = 18`). Requiring a clean high-Q upstream plateau before an abrupt double-peak step cleanly isolates **`4` `INDEL_PHASE_SHIFT`** traces (Cas9 cut-site accuracy: **`-3 bp`** on `good_example_edited.ab1`, **`+4 bp`** on `donor_example_knockin.ab1`) from **`1` `GLOBAL_LOW_QUALITY_FAIL`** (`0.00%` false positives across `4,000` within-trace permutations).
5. **Exon-Junction-Only Primers Still Fail Against Processed Pseudogenes:** Across `26` Ensembl GRCh38 `MANE Select` splice junctions, **`87.5%`** of `PTEN` junction-spanning oligos and **`76.6%`** of `GAPDH` junction-spanning oligos retain **`0` mismatches in their `3'`-terminal `5 nt`** against intronless processed pseudogenes (`PTENP1`, `GAPDHP1/63/72`). In a 500-draw random CDS null, **`97.6%`** (`PTEN`) and **`95.8%`** (`GAPDH`) of blind primer pairs cross-amplify a pseudogene.
6. **Ultra-Short Introns & `gnomAD v4` SNPs Inside Primer Territory:** **`TP53`** harbors four ultra-short introns (`81`, `92`, `109`, `117 bp`) that defeat exon-flanking primers lacking a large intron span (`TP53_P2_ShortIntron_Trap` = `109 bp`), while `GAPDH` has only **one** intron `> 1 kb` (`E2–E3 = 1,632 bp`). Across `3,413` real `gnomAD v4` exonic variants (`27` with `AF ≥ 0.1%`, incl. `GAPDH rs1136666 AF = 25.8%`, `TP53 rs1042522 AF = 70.8%`), **`206`** overlaps were mapped across the 18 primers; all 3 rescued pairs maintain **`AF < 0.1%`** in their `3'`-terminal `5 nt` zone.

---

## Pipeline Architecture

```mermaid
flowchart LR
    A["30 Verified Raw & Ref Files\n(15.91 MB | SHA-256 Locked)"] --> B["01_verify_inputs_and_metadata.py\nSHA-256, NTC Target Recovery\n& RefSeq Exon Audit (Fig 0)"]
    B --> C["02_qpcr_miqe_pfaffl_audit.py\nMIQE/Pfaffl/geNorm + GTEx v10\n+ RDML + 500-iter Null (Fig 1)"]
    C --> D["03_sanger_ab1_forensics.py\nMott Trim, IUPAC Peaks, Cas9 Cut\n& tracy Alignment (Fig 2)"]
    D --> E["04_primer_pseudogene_audit.py\nprimer3, Ensembl MANE Select\n& gnomAD v4 Audit (Fig 3)"]
    E --> F["05_build_report.py\nUnified Audits, Fig 4 Triage\n& Standalone results/report.html"]
    F --> G["reconcile_numbers.py\nAST, Parity, Overclaim Check\n& Audit-Runs-LAST SHA-256 Lock"]
```

---

## Executed Results Summary

| Pillar | Benchmark Dataset | Key Verified Outcome | Hypothesis Verdict |
|---|---|---|---|
| **Stage 01 — Provenance** | `30` public files (`16,685,683` B / `15.91 MB`) | `0` magic-byte failures, `0` Blockers, `4/4` GB–FASTA `EXACT_MATCH`, `192` NTC `target=NaN` recovered | **`PASS`** |
| **Pillar 1 — RT-qPCR** | Vermeulen/Ruijter (`64` targets, `366` cDNA, `24,576` curves) + `5` RDML files + `GTEx v10` | `24,126/24,576` Cqs extracted (`r = 0.9981` Thr vs. SDM); **`MIQE pass = 51/64`** (`NTC_CLEAN=50`, `NTC_LATE_WARN=8`, `NTC_FAIL=6`); naive `2^(-ΔΔCt)` median p95 error **`11.88%`** (`24.49%` E-fail vs. `11.33%` E-pass; max **`44.79%`** `NTRK1`); 500-iter null FPR **`0.95%`**; `stepone_std.rdml` `RNase P`: **`E = 93.9%`**, `R² = 0.9995` | **`H1 = ROBUST`** |
| **Pillar 2 — Sanger `.ab1`** | `8` raw ABIF traces (Synthego ICE, `sangerseqR`, Galaxy `tracy`) | **`4` `INDEL_PHASE_SHIFT`** (`donor_example_knockin` `+4 bp`, `good_example_edited` `-3 bp` from Cas9 cut; `heterozygous`; `input1_r`), **`2` `CLEAN_WT_OR_HOMOZYGOUS`**, **`1` `GLOBAL_LOW_QUALITY_FAIL`** (`low_quality_control.ab1`), **`1` `MIXED_OR_TRAILING_NOISE`** (`input1_f.ab1`); `tracy` error drops **`1.91% → 0.20% → 0.00%`** (`input1_f`) and **`0.53% → 0.10% → 0.00%`** (`input1_r`); null FP **`0.00%`** | **`H2 = ROBUST`** |
| **Pillar 3 — Primers** | `9`-pair benchmark (`PTEN`/`PTENP1`, `GAPDH`/`GAPDHP1/63/72`, `TP53`), Ensembl `MANE Select`, `gnomAD v4` | **`3/9` rescued pairs PASS all 4 independent gates (+ composite Overall)** (`PTEN_P3_Rescued_AntiPseudogene`, `GAPDH_P3_Rescued_AntiPseudogene`, `TP53_P3_Rescued_MIQE_Optimal`); `6/9` naive/trap pairs caught; random CDS null cross-amps **`97.6%`** (`PTEN`) & **`95.8%`** (`GAPDH`); `206` `gnomAD v4` hits mapped | **`H3 = ROBUST`** |

- **Standalone Audited Report:** Open [`results/report.html`](./results/report.html).
- **Non-Robust Caveat Register:** Entities explicitly flagged as non-robust in [`results/audits/hypothesis_audit_report.json`](./results/audits/hypothesis_audit_report.json) — including `ALUsq` (`ARTIFACT_OR_CONFOUNDED`), `low_quality_control.ab1` (`ARTIFACT_OR_CONFOUNDED`), `input1_f.ab1` (`FRAGILE` trailing noise), and all 6 naive/trap primer pairs (`PTEN_P1/P2`, `GAPDH_P1/P2`, `TP53_P1/P2`) — are retained for diagnostic transparency and never recommended for wet-lab use.

---

## Key Generated Figures (`results/figures/`)

All figures are exported as **300 DPI PNG + 100% pure editable vector SVG** (`svg.fonttype = "none"`):

![Figure 4: Integrated Wet-Lab Forensic Triage Summary](results/figures/fig4_wetlab_triage_summary.png)
📄 **[Raw Editable Vector SVG](results/figures/fig4_wetlab_triage_summary.svg)**

![Figure 0: Stage 01 Input Integrity & Metadata Forensics](results/figures/fig0_stage01_input_forensics.png)
📄 **[Raw Editable Vector SVG](results/figures/fig0_stage01_input_forensics.svg)**

![Figure 1: RT-qPCR MIQE, Pfaffl & Reference Stability Audit](results/figures/fig1_qpcr_miqe_audit.png)
📄 **[Raw Editable Vector SVG](results/figures/fig1_qpcr_miqe_audit.svg)**

![Figure 2: Sanger .ab1 Chromatogram Forensics](results/figures/fig2_sanger_chromatogram_audit.png)
📄 **[Raw Editable Vector SVG](results/figures/fig2_sanger_chromatogram_audit.svg)**

![Figure 3: Anti-Pseudogene, Exon-Junction & gnomAD v4 Primer Audit](results/figures/fig3_primer_pseudogene_audit.png)
📄 **[Raw Editable Vector SVG](results/figures/fig3_primer_pseudogene_audit.svg)**

---

## Limitations, Blind Spots & Scope Boundaries

- **Missing clinical covariates & `No-RT` controls in Vermeulen:** The public Vermeulen fluorescence export omits per-patient survival/MYCN-FISH labels and `No-RT` control annotations; `MYCN` quartiles serve strictly as an expression-based stratification proxy (with `MYCN` excluded from non-anchor summaries to prevent circularity), and `gDNA` exclusion is audited in Pillar 3 via genomic intron spans.
- **Same-plate sample swaps & adult `GTEx v10` reference context:** SYBR fluorescence alone cannot detect same-plate well swaps among `366` unknown cDNA samples, and `GTEx v10` reflects non-diseased adult human tissues rather than pediatric neuroblastoma.
- **Decoupled benchmark cohorts & viral `tracy` reference:** Sanger `.ab1` traces come from public benchmarks (Synthego ICE, `sangerseqR`, Galaxy `tracy`) rather than matched `PTEN`/`GAPDH` clinical amplicons. Because `reference1.fasta` in `tracy` is viral (`MT121216.1`, Pangolin coronavirus), human `Ensembl`/`gnomAD` checks were applied solely to human `PTEN`/`GAPDH`/`TP53` loci.
- **Full-genome specificity, single 3'-terminal mismatch & ancestry-specific `AF`:** Local primer specificity covered RefSeq `PTEN`/`PTENP1` and `GAPDH`/`GAPDHP1/63/72`. Both `PTEN_P3` (`PTENP1`: `fwd_mm_term1=1, rev_mm=0, amp=216 bp`) and `GAPDH_P3` (`GAPDHP63`: `fwd_total_mm=3, fwd_mm_term1=1, rev_mm=0, amp=191 bp`) rely on a **single 3'-terminal mismatch on the forward primer** (and `PTEN_P3` carries one upstream variant outside its 3'-5 nt zone: `gnomad_max_af_all = 0.001393` vs. `gnomad_max_af_3p5 = 9e-06`). Before ordering clinical oligos, run full-genome NCBI Primer-BLAST, verify ancestry-specific `FAF95` in `gnomAD`, and confirm experimental `ΔCq` discrimination (or add LNA/double-mismatch selectivity).
- **No wet-lab bench confirmation:** All primer rescues and reference recommendations are in-silico validated audits requiring experimental standard-curve, melt-curve, and `No-RT`/`NTC` verification on the target instrument.

---

## Repository Structure

```text
wetlab-sanger-qpcr-toolkit/
├── data/
│   ├── raw/
│   │   ├── qpcr/vermeulen/      # Vermeulen/Ruijter curves & metadata (.csv.gz, gitignored)
│   │   ├── qpcr/rdml/           # 5 official RDML archives (.rdml, gitignored)
│   │   └── sanger/              # 8 .ab1 traces + batch_example.xlsx + reference1.fasta
│   ├── refs/                    # RefSeq GenBank (.gb) & FASTA (.fasta) for 7 loci
│   └── processed/               # Cleaned reactions CSV, Ensembl JSON, gnomAD exonic CSV
├── docs/
│   ├── STUDY_DESIGN.md          # Provenance lock, hypotheses H1–H3 & observed verdicts
│   └── PIPELINE_SPEC.md         # Modular Stage 01–05 specification & audit gates
├── results/
│   ├── audits/                  # Stage 01–04 audits, unified report & Reviewer #2 lock
│   ├── figures/                 # Fig 0–4 (300 DPI PNG + pure editable vector SVG)
│   ├── tables/                  # Checksums, MIQE, geNorm, Sanger, Primer & gnomAD CSVs
│   └── report.html              # Standalone audited HTML report
├── src/
│   ├── 01_verify_inputs_and_metadata.py
│   ├── 02_qpcr_miqe_pfaffl_audit.py
│   ├── 03_sanger_ab1_forensics.py
│   ├── 04_primer_pseudogene_audit.py
│   ├── 05_build_report.py
│   └── reconcile_numbers.py
├── tests/                       # Synthetic unit & report integrity pytest suites
├── environment.yml              # Conda environment specification (Python 3.14)
├── requirements.txt             # Exact == pinned dependencies (verified on Python 3.14.8)
├── LICENSE                      # MIT License
└── README.md
```

---

## Reproducibility & Quickstart

```bash
pip install -r requirements.txt
python src/01_verify_inputs_and_metadata.py
python src/02_qpcr_miqe_pfaffl_audit.py
python src/03_sanger_ab1_forensics.py
python src/04_primer_pseudogene_audit.py
python src/05_build_report.py
python -m pytest tests/ -v
python src/reconcile_numbers.py --strict
python src/reconcile_numbers.py --verify-lock
```

---

## Primary-Source Citations & Database Attributions

- Vermeulen J et al. (2009), *The Lancet Oncology* — [PMID 19515614](https://pubmed.ncbi.nlm.nih.gov/19515614/) (`10.1016/S1470-2045(09)70154-8`)
- Ruijter JM et al. (2013), *Methods* — [PMID 22975077](https://pubmed.ncbi.nlm.nih.gov/22975077/) (`10.1016/j.ymeth.2012.08.011`)
- Bustin SA et al. (2009), *Clinical Chemistry* (MIQE Guidelines) — [PMID 19246619](https://pubmed.ncbi.nlm.nih.gov/19246619/) (`10.1373/clinchem.2008.112797`)
- Pfaffl MW (2001), *Nucleic Acids Research* — [PMID 11328886](https://pubmed.ncbi.nlm.nih.gov/11328886/) (`10.1093/nar/29.9.e45`)
- Vandesompele J et al. (2002), *Genome Biology* (geNorm) — [PMID 12184808](https://pubmed.ncbi.nlm.nih.gov/12184808/) (`10.1186/gb-2002-3-7-research0034`)
- Hill JT et al. (2014), *Developmental Dynamics* (Poly Peak Parser) — [PMID 25160973](https://pubmed.ncbi.nlm.nih.gov/25160973/) (`10.1002/dvdy.24183`)
- Rausch T et al. (2020), *BMC Genomics* (Tracy) — [PMID 32171249](https://pubmed.ncbi.nlm.nih.gov/32171249/) (`10.1186/s12864-020-6635-8`)
- External databases: **NCBI PubMed** ([disclaimer](https://pubmed.ncbi.nlm.nih.gov/disclaimer/)), **GTEx v10** ([license](https://gtexportal.org/home/license)), **Ensembl GRCh38 `MANE Select`** ([terms](https://useast.ensembl.org/index.html)), and **gnomAD v4** ([policies](https://gnomad.broadinstitute.org/policies)).

## License

MIT License — see [`LICENSE`](./LICENSE).
